version 1.1

import "../wdl-common/wdl/structs.wdl"

# Task to check for loss of heterozygosity (LOH) around a CRISPR cut site
task check_loh {
  meta {
    description: "Call loss of heterozygosity in an edited sample against its parent from a joint-called small variant VCF. Filters to high-confidence parental heterozygous SNVs, segments the genome with a per-window binomial test against the sample's own het-retention background, and emits an explicit LOH call (on-target / segmental / arm-level / subclonal / none / indeterminate) alongside the per-window bedgraph used for plotting."
  }

  parameter_meta {
    sample_id: "Sample identifier (for output file naming)"
    parent_sample_idx: "0-based index of the parent sample in joint_vcf"
    sample_idx: "0-based index of the edited sample in joint_vcf"
    joint_vcf: "Joint-called, phased small variant VCF containing both parent and sample"
    joint_vcf_index: "Tabix index for joint_vcf"
    expected_cut_site: "Expected cut site in chr:pos format (e.g. chr15:65869582)"
    cut_strand: "Strand of the guide at the cut site (+ or -)"
    window_size: "Window size in bp upstream and downstream of the cut site (default 200000)"
    chrom_window_size: "Window size in bp for genome-wide segmentation and the het bedgraph (default 100000)"
    exclude_bed: "Optional BED of regions to exclude from informative sites (low complexity, segdups, blacklist)"
    centromere_bed: "Optional BED of centromere spans; enables p/q arm-level LOH calls instead of whole-chromosome only"
    min_dp: "Minimum read depth in both parent and sample for a site to be informative (default 10)"
    min_gq: "Minimum parental genotype quality for a site to be informative (default 20)"
    hom_maf_max: "Sample minor-allele fraction below which a site counts as LOH-consistent (default 0.10)"
    het_maf_min: "Sample minor-allele fraction at or above which a site counts as heterozygosity-retained (default 0.25). Sites between hom_maf_max and this are ambiguous and excluded from both numerator and denominator."
    min_sites_on_target: "Minimum informative sites in the cut-site windows below which the on-target call is indeterminate (default 20)"
    min_sites_window: "Minimum informative sites for a genome-wide window to be tested (default 10)"
    min_sites_segment: "Minimum pooled informative sites for a merged segment to be called (default 20)"
    fdr: "Benjamini-Hochberg FDR for the per-window binomial test (default 0.05)"
    report_segment_bp: "Merged segment length at or above which LOH is noted (default 1000000)"
    flag_segment_bp: "Merged segment length at or above which LOH is a reportable flag (default 5000000)"
  }

  input {
    String sample_id
    Int parent_sample_idx
    Int sample_idx
    File joint_vcf
    File joint_vcf_index
    String expected_cut_site
    String cut_strand
    Int window_size = 200000
    Int chrom_window_size = 100000
    File? exclude_bed
    File? centromere_bed
    Int min_dp = 10
    Int min_gq = 20
    Float hom_maf_max = 0.10
    Float het_maf_min = 0.25
    Int min_sites_on_target = 20
    Int min_sites_window = 10
    Int min_sites_segment = 20
    Float fdr = 0.05
    Int report_segment_bp = 1000000
    Int flag_segment_bp = 5000000
    Int mem_gb = 8
    RuntimeAttributes runtime_attributes
  }

  Int disk_size = ceil(size(joint_vcf, "GB")) + 10

  String exclude_bed_arg    = if defined(exclude_bed)    then select_first([exclude_bed])    else ""
  String centromere_bed_arg = if defined(centromere_bed) then select_first([centromere_bed]) else ""

  command <<<
    set -euo pipefail

    # Biallelic PASS SNVs only; one pass, all chromosomes.
    bcftools view \
      --apply-filters PASS,. \
      --types snps \
      --min-alleles 2 --max-alleles 2 \
      --output-type u \
      ~{joint_vcf} \
    | bcftools query -f '%CHROM\t%POS[\t%GT\t%DP\t%AD\t%GQ]\n' \
    > sites.tsv

    bcftools view -h ~{joint_vcf} > header.vcf

    python3 <<'PYEOF'
import math
import re
import sys
from collections import defaultdict, deque

sample_id           = "~{sample_id}"
parent_idx          = ~{parent_sample_idx}
child_idx           = ~{sample_idx}
cut_site            = "~{expected_cut_site}"
cut_strand          = "~{cut_strand}"
window_size         = ~{window_size}
chrom_window_size   = ~{chrom_window_size}
exclude_bed         = "~{exclude_bed_arg}"
centromere_bed      = "~{centromere_bed_arg}"
min_dp              = ~{min_dp}
min_gq              = ~{min_gq}
hom_maf_max         = ~{hom_maf_max}
het_maf_min         = ~{het_maf_min}
min_sites_on_target = ~{min_sites_on_target}
min_sites_window    = ~{min_sites_window}
min_sites_segment   = ~{min_sites_segment}
fdr                 = ~{fdr}
report_segment_bp   = ~{report_segment_bp}
flag_segment_bp     = ~{flag_segment_bp}

# Site-level filters follow Lombardi et al. (mSphere 2022) for Cas9-induced LOH
# (parental het sites at DP/GQ/allele-balance thresholds, SNP-cluster and repeat
# masking) and Alanis-Lobato et al. (PNAS 2021), which keeps a site homozygous
# only when the minor allele is a few percent of reads -- ambiguous sites drop
# out rather than becoming LOH evidence.
FIELDS_PER_SAMPLE = 4  # GT, DP, AD, GQ
CLUSTER_N  = 5         # >= this many raw SNVs ...
CLUSTER_BP = 100       # ... within this many bp -> masked as a cluster
# Pooled het retention across a segment. At or below CLEAN_RETENTION_MAX the tract
# is a clean LOH tract; above SUBCLONAL_RETENTION_MAX it is background noise, not
# LOH; in between it reads as subclonal.
CLEAN_RETENTION_MAX     = 0.10
SUBCLONAL_RETENTION_MAX = 0.65

# ---------------------------------------------------------------------------
# Contig order / lengths from the VCF header
# ---------------------------------------------------------------------------
contig_order = []
contig_len = {}
with open("header.vcf") as fh:
    for line in fh:
        if not line.startswith("##contig="):
            continue
        m_id = re.search(r"ID=([^,>]+)", line)
        if not m_id:
            continue
        cid = m_id.group(1)
        contig_order.append(cid)
        m_len = re.search(r"length=(\d+)", line)
        if m_len:
            contig_len[cid] = int(m_len.group(1))
print(f"Found {len(contig_order)} contigs in VCF header", file=sys.stderr)

# ---------------------------------------------------------------------------
# Optional exclusion / centromere BEDs
# ---------------------------------------------------------------------------
def load_bed(path):
    spans = defaultdict(list)
    if not path:
        return spans
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.split()
            spans[f[0]].append((int(f[1]), int(f[2])))
    for c in spans:
        spans[c].sort()
    return spans

exclude_spans = load_bed(exclude_bed)

def in_exclude(chrom, pos):
    # pos is 1-based; BED is 0-based half-open
    spans = exclude_spans.get(chrom)
    if not spans:
        return False
    lo, hi = 0, len(spans)
    while lo < hi:
        mid = (lo + hi) // 2
        s, e = spans[mid]
        if pos - 1 < s:
            hi = mid
        elif pos - 1 >= e:
            lo = mid + 1
        else:
            return True
    return False

centromere_mid = {}
for chrom, spans in load_bed(centromere_bed).items():
    centromere_mid[chrom] = (spans[0][0] + spans[-1][1]) // 2

def arm_of(chrom, pos):
    mid = centromere_mid.get(chrom)
    if mid is None:
        return ""
    return "p" if pos < mid else "q"

# ---------------------------------------------------------------------------
# Parse sites, classify each parental het site
#   retained  : sample minor-allele fraction >= het_maf_min
#   loh       : sample minor-allele fraction <  hom_maf_max
#   ambiguous : in between, or failing depth -> excluded from both counts
# ---------------------------------------------------------------------------
def field(vals, idx, k):
    j = idx * FIELDS_PER_SAMPLE + k
    return vals[j] if j < len(vals) else "."

def as_int(s):
    try:
        return int(s)
    except ValueError:
        return None

def ad_maf(ad):
    parts = [as_int(x) for x in ad.split(",")]
    if any(p is None for p in parts) or len(parts) < 2:
        return None, None
    tot = sum(parts)
    if tot <= 0:
        return None, None
    return min(parts) / tot, tot

def is_het_gt(gt):
    alleles = gt.replace("|", "/").split("/")
    return len(set(alleles)) > 1 and "." not in alleles

raw_by_chrom = defaultdict(list)   # chrom -> [pos] for cluster masking
records = []                       # (chrom, pos, state, parent_dp, child_dp)

n_raw = n_parent_het = n_ambiguous = n_excluded_bed = 0

with open("sites.tsv") as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) < 2 + FIELDS_PER_SAMPLE:
            continue
        chrom = f[0]
        pos = int(f[1])
        vals = f[2:]
        n_raw += 1
        raw_by_chrom[chrom].append(pos)

        p_gt, p_dp, p_ad, p_gq = (field(vals, parent_idx, k) for k in range(4))
        c_gt, c_dp, c_ad, c_gq = (field(vals, child_idx,  k) for k in range(4))

        if not is_het_gt(p_gt):
            continue
        p_depth = as_int(p_dp)
        p_qual  = as_int(p_gq)
        p_maf, p_ad_tot = ad_maf(p_ad)
        if p_depth is None or p_depth < min_dp:
            continue
        if p_qual is None or p_qual < min_gq:
            continue
        # Parental allele balance must look like a real het (0.25-0.75 on the
        # minor allele fraction scale means maf >= 0.25).
        if p_maf is None or p_maf < het_maf_min:
            continue
        if in_exclude(chrom, pos):
            n_excluded_bed += 1
            continue

        n_parent_het += 1

        c_depth = as_int(c_dp)
        c_maf, _ = ad_maf(c_ad)
        if c_depth is None or c_depth < min_dp or c_maf is None or "." in c_gt:
            state = "ambiguous"
        elif c_maf < hom_maf_max:
            state = "loh"
        elif c_maf >= het_maf_min:
            state = "retained"
        else:
            state = "ambiguous"
        if state == "ambiguous":
            n_ambiguous += 1
        records.append((chrom, pos, state, p_depth, c_depth or 0))

# SNP-cluster mask: drop informative sites sitting in dense raw-SNV clusters
cluster_masked = set()
for chrom, positions in raw_by_chrom.items():
    positions.sort()
    j = 0
    for i, p in enumerate(positions):
        while positions[i] - positions[j] > CLUSTER_BP:
            j += 1
        if i - j + 1 >= CLUSTER_N:
            for q in positions[j:i + 1]:
                cluster_masked.add((chrom, q))

sites = defaultdict(list)  # chrom -> [(pos, state, parent_dp, child_dp)]
n_cluster_dropped = 0
for chrom, pos, state, pdp, cdp in records:
    if (chrom, pos) in cluster_masked:
        n_cluster_dropped += 1
        continue
    sites[chrom].append((pos, state, pdp, cdp))
for chrom in sites:
    sites[chrom].sort()

n_informative = sum(1 for c in sites for s in sites[c] if s[1] != "ambiguous")
print(f"raw biallelic SNVs={n_raw} parent_het_pass={n_parent_het} "
      f"bed_excluded={n_excluded_bed} cluster_dropped={n_cluster_dropped} "
      f"ambiguous={n_ambiguous} informative={n_informative}", file=sys.stderr)

# ---------------------------------------------------------------------------
# Binomial tail probability P(X <= k | n, p) -- no scipy in the base image
# ---------------------------------------------------------------------------
def log_choose(n, k):
    return (math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1))

def binom_cdf(k, n, p):
    if n <= 0:
        return 1.0
    p = min(max(p, 1e-9), 1 - 1e-9)
    total = 0.0
    for i in range(0, k + 1):
        total += math.exp(log_choose(n, i) + i * math.log(p) + (n - i) * math.log1p(-p))
    return min(1.0, total)

def bh_significant(pvals, alpha):
    """Return the p-value cutoff under Benjamini-Hochberg, or None."""
    m = len(pvals)
    if m == 0:
        return None
    ordered = sorted(pvals)
    cutoff = None
    for i, p in enumerate(ordered, start=1):
        if p <= alpha * i / m:
            cutoff = p
    return cutoff

# ---------------------------------------------------------------------------
# Windowed counts (used for both the bedgraph and segmentation)
# ---------------------------------------------------------------------------
def window_counts():
    wc = defaultdict(lambda: defaultdict(lambda: [0, 0, [], []]))  # ret, loh, pdp, cdp
    for chrom, slist in sites.items():
        for pos, state, pdp, cdp in slist:
            if state == "ambiguous":
                continue
            w = wc[chrom][pos // chrom_window_size]
            if state == "retained":
                w[0] += 1
            else:
                w[1] += 1
            w[2].append(pdp)
            w[3].append(cdp)
    return wc

windows = window_counts()

# ---------------------------------------------------------------------------
# Segmentation. Background het-retention p_hat is estimated from the sample
# itself so that its own joint-calling error rate is absorbed rather than
# mistaken for LOH; a second pass re-estimates it with called segments removed.
# ---------------------------------------------------------------------------
def segment(p_hat):
    tested = []  # (chrom, win, ret, loh, pval)
    for chrom in windows:
        for win, (ret, loh, pdps, cdps) in windows[chrom].items():
            n = ret + loh
            if n < min_sites_window:
                continue
            tested.append((chrom, win, ret, loh, binom_cdf(ret, n, p_hat)))
    cutoff = bh_significant([t[4] for t in tested], fdr)
    sig = set()
    if cutoff is not None:
        for chrom, win, ret, loh, p in tested:
            if p <= cutoff:
                sig.add((chrom, win))

    # Merge significant windows, tolerating a single intervening window
    segs = []
    for chrom in windows:
        wins = sorted(w for (c, w) in sig if c == chrom)
        if not wins:
            continue
        run = [wins[0]]
        for w in wins[1:]:
            if w - run[-1] <= 2:
                run.append(w)
            else:
                segs.append((chrom, run[0], run[-1]))
                run = [w]
        segs.append((chrom, run[0], run[-1]))
    return segs, tested, cutoff

def seg_stats(chrom, w0, w1):
    lo = w0 * chrom_window_size
    hi = (w1 + 1) * chrom_window_size
    ret = loh = 0
    pdps = []
    cdps = []
    positions = []
    for pos, state, pdp, cdp in sites[chrom]:
        if pos < lo or pos >= hi or state == "ambiguous":
            continue
        positions.append(pos)
        pdps.append(pdp)
        cdps.append(cdp)
        if state == "retained":
            ret += 1
        else:
            loh += 1
    n = ret + loh
    if n == 0:
        return None
    span = positions[-1] - positions[0] + 1
    med = lambda xs: sorted(xs)[len(xs) // 2]
    dr = (med(cdps) / med(pdps)) if med(pdps) > 0 else 0.0
    return {
        "chrom": chrom, "start": positions[0], "end": positions[-1], "span": span,
        "n_sites": n, "retained": ret, "loh": loh, "retention": ret / n,
        "depth_ratio": dr,
    }

all_states = [s[1] for c in sites for s in sites[c]]
n_ret_all = all_states.count("retained")
n_loh_all = all_states.count("loh")
p_hat = (n_ret_all / (n_ret_all + n_loh_all)) if (n_ret_all + n_loh_all) else 1.0

segs, tested, cutoff = segment(p_hat)

# Re-estimate background excluding called segments, then re-segment
in_seg = set()
for chrom, w0, w1 in segs:
    for w in range(w0, w1 + 1):
        in_seg.add((chrom, w))
ret_bg = loh_bg = 0
for chrom, slist in sites.items():
    for pos, state, _, _ in slist:
        if state == "ambiguous" or (chrom, pos // chrom_window_size) in in_seg:
            continue
        if state == "retained":
            ret_bg += 1
        else:
            loh_bg += 1
if ret_bg + loh_bg >= 1000:
    p_hat = ret_bg / (ret_bg + loh_bg)
    segs, tested, cutoff = segment(p_hat)

print(f"background het retention p_hat={p_hat:.4f} "
      f"tested_windows={len(tested)} merged_segments={len(segs)}", file=sys.stderr)

# ---------------------------------------------------------------------------
# On-target call: run of LOH-consistent sites contiguous with the cut site,
# walking outward in both directions and tolerating <=1 retained site per 10
# informative sites examined (ROH-style maxOpp tolerance).
# ---------------------------------------------------------------------------
chrom, pos_str = cut_site.rsplit(":", 1)
cut_pos = int(pos_str)

if cut_strand == "+":
    up_start, up_end = max(1, cut_pos - window_size), cut_pos
    dn_start, dn_end = cut_pos, cut_pos + window_size
else:
    up_start, up_end = cut_pos, cut_pos + window_size
    dn_start, dn_end = max(1, cut_pos - window_size), cut_pos

upstream_region   = f"{chrom}:{up_start}-{up_end}"
downstream_region = f"{chrom}:{dn_start}-{dn_end}"
print(f"Cut site: {cut_site} (strand {cut_strand})", file=sys.stderr)
print(f"Upstream: {upstream_region}  Downstream: {downstream_region}", file=sys.stderr)

def count_region(start, end):
    ret = loh = 0
    for pos, state, _, _ in sites.get(chrom, []):
        if start <= pos <= end and state != "ambiguous":
            if state == "retained":
                ret += 1
            else:
                loh += 1
    return ret, loh

up_num, up_loh = count_region(up_start, up_end)
dn_num, dn_loh = count_region(dn_start, dn_end)
up_den = up_num + up_loh
dn_den = dn_num + dn_loh
up_pct = (up_num / up_den) if up_den else 0.0
dn_pct = (dn_num / dn_den) if dn_den else 0.0

cut_chrom_sites = [s for s in sites.get(chrom, []) if s[1] != "ambiguous"]
split = 0
while split < len(cut_chrom_sites) and cut_chrom_sites[split][0] < cut_pos:
    split += 1

OPP_WINDOW = 10  # ROH-style maxOppWindow: <=1 retained site per 10 examined

def walk(seq):
    """Extend from the cut outward; return (loh_sites, last_loh_pos).

    The tolerance is evaluated over a sliding window rather than cumulatively,
    so a low background hom rate cannot let the run creep indefinitely past the
    true tract boundary.
    """
    n_loh = 0
    last = None
    recent = deque(maxlen=OPP_WINDOW)
    for pos, state, _, _ in seq:
        recent.append(state)
        if state == "loh":
            n_loh += 1
            last = pos
        elif sum(1 for s in recent if s != "loh") >= 2:
            break
    return n_loh, last

left_loh,  left_last  = walk(list(reversed(cut_chrom_sites[:split])))
right_loh, right_last = walk(cut_chrom_sites[split:])

tract_lo = left_last if left_last is not None else cut_pos
tract_hi = right_last if right_last is not None else cut_pos
on_target_sites = left_loh + right_loh
on_target_span = tract_hi - tract_lo + 1 if on_target_sites else 0
on_target_hit = on_target_sites >= 5 and on_target_span >= 10000

# ---------------------------------------------------------------------------
# Classify segments and arms
# ---------------------------------------------------------------------------
seg_rows = []
for c, w0, w1 in segs:
    st = seg_stats(c, w0, w1)
    if st is None or st["n_sites"] < min_sites_segment:
        continue
    # A window can reach significance from a handful of background genotyping
    # errors; require the retention to actually be depressed before reporting.
    if st["retention"] > SUBCLONAL_RETENTION_MAX:
        continue
    if st["retention"] <= CLEAN_RETENTION_MAX:
        if st["span"] >= flag_segment_bp:
            cls = "LOH_SEGMENTAL_REPORTABLE"
        elif st["span"] >= report_segment_bp:
            cls = "LOH_SEGMENTAL_NOTED"
        else:
            cls = "LOH_SUBREPORTABLE"
    elif st["span"] >= report_segment_bp:
        cls = "LOH_PARTIAL_SUBCLONAL"
    else:
        cls = "LOH_PARTIAL_SUBREPORTABLE"
    st["classification"] = cls
    st["copy_state"] = ("copy_neutral" if st["depth_ratio"] >= 0.8
                        else "hemizygous_deletion" if st["depth_ratio"] <= 0.65
                        else "indeterminate")
    st["arm"] = arm_of(c, (st["start"] + st["end"]) // 2)
    # Telomere-proximal: reaches the last informative site of the chromosome
    chrom_sites = [s[0] for s in sites[c] if s[1] != "ambiguous"]
    st["terminal"] = "yes" if (st["end"] >= chrom_sites[-1] or st["start"] <= chrom_sites[0]) else "no"
    st["overlaps_cut_site"] = "yes" if (
        c == chrom
        and st["start"] - chrom_window_size <= cut_pos <= st["end"] + chrom_window_size
    ) else "no"
    seg_rows.append(st)

# Arm-level (or whole-chromosome when no centromere BED): >50% of informative
# sites LOH-consistent.
arm_counts = defaultdict(lambda: [0, 0])
for c, slist in sites.items():
    for pos, state, _, _ in slist:
        if state == "ambiguous":
            continue
        key = (c, arm_of(c, pos))
        arm_counts[key][0 if state == "retained" else 1] += 1
arm_calls = []
for (c, arm), (ret, loh) in sorted(arm_counts.items()):
    n = ret + loh
    if n >= 100 and loh / n > 0.5:
        arm_calls.append((c, arm, ret, loh, loh / n))

# ---------------------------------------------------------------------------
# Overall call
# ---------------------------------------------------------------------------
qc_fail = p_hat < 0.5
if qc_fail:
    overall = "QC_FAIL_LOW_GLOBAL_HET_RETENTION"
elif up_den + dn_den < min_sites_on_target:
    overall = "INDETERMINATE_INSUFFICIENT_INFORMATIVE_SNPS"
elif arm_calls:
    overall = "LOH_ARM_LEVEL"
elif on_target_hit:
    overall = "LOH_ON_TARGET"
elif any(r["classification"] == "LOH_SEGMENTAL_REPORTABLE" for r in seg_rows):
    overall = "LOH_SEGMENTAL_REPORTABLE"
elif any(r["classification"] == "LOH_SEGMENTAL_NOTED" for r in seg_rows):
    overall = "LOH_SEGMENTAL_NOTED"
elif any(r["classification"] == "LOH_PARTIAL_SUBCLONAL" for r in seg_rows):
    overall = "LOH_PARTIAL_SUBCLONAL"
else:
    overall = "NO_LOH_DETECTED"

print(f"LOH call: {overall}", file=sys.stderr)

# ---------------------------------------------------------------------------
# Outputs
# ---------------------------------------------------------------------------
with open(f"{sample_id}_loh_call.txt", "w") as fh:
    fh.write(overall + "\n")

SEG_COLS = ["chrom", "start", "end", "span", "arm", "n_sites", "retained", "loh",
            "retention", "depth_ratio", "copy_state", "terminal",
            "overlaps_cut_site", "classification"]
with open(f"{sample_id}_loh_segments.tsv", "w") as fh:
    fh.write("\t".join(SEG_COLS) + "\n")
    for r in sorted(seg_rows, key=lambda x: (x["chrom"], x["start"])):
        fh.write("\t".join(
            f"{r[c]:.6f}" if isinstance(r[c], float) else str(r[c]) for c in SEG_COLS
        ) + "\n")

up_ratio_str = f"{up_num}/{up_den}"
dn_ratio_str = f"{dn_num}/{dn_den}"
for name, val in (
    ("het_intact_upstream_ratio",   up_ratio_str),
    ("het_intact_downstream_ratio", dn_ratio_str),
    ("het_intact_upstream_pct",     f"{up_pct:.6f}"),
    ("het_intact_downstream_pct",   f"{dn_pct:.6f}"),
    ("global_het_retention",        f"{p_hat:.6f}"),
):
    with open(f"{sample_id}_loh_{name}.txt", "w") as fh:
        fh.write(val + "\n")

with open(f"{sample_id}_loh_summary.tsv", "w") as fh:
    fh.write("field\tvalue\n")
    for k, v in (
        ("loh_call", overall),
        ("cut_site", cut_site),
        ("cut_strand", cut_strand),
        ("upstream_region", upstream_region),
        ("downstream_region", downstream_region),
        ("upstream_parent_het_total", up_den),
        ("upstream_both_het", up_num),
        ("upstream_het_intact_ratio", up_ratio_str),
        ("upstream_het_intact_pct", f"{up_pct:.6f}"),
        ("downstream_parent_het_total", dn_den),
        ("downstream_both_het", dn_num),
        ("downstream_het_intact_ratio", dn_ratio_str),
        ("downstream_het_intact_pct", f"{dn_pct:.6f}"),
        ("on_target_loh_sites", on_target_sites),
        ("on_target_tract_start", tract_lo),
        ("on_target_tract_end", tract_hi),
        ("on_target_tract_span", on_target_span),
        ("global_het_retention", f"{p_hat:.6f}"),
        ("informative_sites_total", n_ret_all + n_loh_all),
        ("ambiguous_sites_excluded", n_ambiguous),
        ("bed_excluded_sites", n_excluded_bed),
        ("cluster_masked_sites", n_cluster_dropped),
        ("windows_tested", len(tested)),
        ("bh_pvalue_cutoff", "NA" if cutoff is None else f"{cutoff:.3e}"),
        ("segments_called", len(seg_rows)),
        ("arm_level_calls", ";".join(f"{c}{a}:{f:.3f}" for c, a, _, _, f in arm_calls) or "none"),
    ):
        fh.write(f"{k}\t{v}\n")

# Per-window bedgraph (het retention among informative sites) for plotting
seen = set(windows.keys())
ordered = [c for c in contig_order if c in seen] + sorted(seen - set(contig_order))
with open(f"{sample_id}_loh_chrom_het.bedgraph", "w") as fh:
    total = 0
    for c in ordered:
        clen = contig_len.get(c)
        for win in sorted(windows[c]):
            ret, loh, _, _ = windows[c][win]
            n = ret + loh
            if n == 0:
                continue
            start = win * chrom_window_size
            end = min((win + 1) * chrom_window_size, clen) if clen else (win + 1) * chrom_window_size
            fh.write(f"{c}\t{start}\t{end}\t{ret / n:.6f}\n")
            total += 1
print(f"Wrote bedgraph: {total} windows across {len(ordered)} chromosomes", file=sys.stderr)
PYEOF
  >>>

  output {
    String loh_call                    = read_string("~{sample_id}_loh_call.txt")
    Float  global_het_retention        = read_float("~{sample_id}_loh_global_het_retention.txt")
    String het_intact_upstream_ratio   = read_string("~{sample_id}_loh_het_intact_upstream_ratio.txt")
    String het_intact_downstream_ratio = read_string("~{sample_id}_loh_het_intact_downstream_ratio.txt")
    Float  het_intact_upstream_pct     = read_float("~{sample_id}_loh_het_intact_upstream_pct.txt")
    Float  het_intact_downstream_pct   = read_float("~{sample_id}_loh_het_intact_downstream_pct.txt")
    File   loh_segments                = "~{sample_id}_loh_segments.tsv"
    File   loh_summary                 = "~{sample_id}_loh_summary.tsv"
    File   loh_chrom_bedgraph          = "~{sample_id}_loh_chrom_het.bedgraph"
  }

  runtime {
    docker: "~{runtime_attributes.container_registry}/pb_wdl_base@sha256:4b889a1f21a6a7fecf18820613cf610103966a93218de772caba126ab70a8e87"
    cpu: 2
    memory: "~{mem_gb} GiB"
    disk: disk_size + " GB"
    preemptible: runtime_attributes.preemptible_tries
    maxRetries: runtime_attributes.max_retries
    awsBatchRetryAttempts: runtime_attributes.max_retries  # !UnknownRuntimeKey
    zones: runtime_attributes.zones
  }
}
