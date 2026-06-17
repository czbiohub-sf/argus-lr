version 1.1

import "../wdl-common/wdl/structs.wdl"

# ─────────────────────────────────────────────────────────────────────────────
# Exogenous sequence search.
#
# Two search paths, both emitting the same site schema with an `evidence_source`
# column:
#   - insertionome: blastn of the union query set against the sequence-resolved
#     insertions already present in the phased SV + small-variant VCFs. Runs after
#     the downstream scatter.
#   - reads: crispr_edit_qc recruits with the fused query (parts + union), realigns
#     the recruited subset for genomic anchors, and partitions on-target reads away
#     from everything else before classification.
#
# `shared_with_parent`, `n_samples_with_site`, and `asm_confirmed_hap` are always
# emitted as NA: cross-sample comparison and assembly confirmation are not
# implemented.
# ─────────────────────────────────────────────────────────────────────────────

task build_union_query_fasta {
  meta {
    description: "Build the run-wide union exogenous query set (design parts harvested from expected_edit JSONs, per-sample user FASTAs, and a family-wide extra FASTA), deduplicated by sequence, split by length tier for engine routing, and written with a query manifest"
  }

  parameter_meta {
    expected_edit_jsons: "Expected-edit JSONs for every sample that has one (already filtered — do not pass undefined entries)"
    expected_edit_owners: "Sample id owning each entry of expected_edit_jsons, same length/order"
    exogenous_sequences_fastas: "Sample-specific reagent FASTAs (Sample.exogenous_sequences_fasta) for every sample that supplied one (already filtered)"
    exogenous_sequences_owners: "Sample id owning each entry of exogenous_sequences_fastas, same length/order"
    exogenous_query_fasta: "Family-wide extra query FASTA (lab vector panel, mycoplasma, etc.); declared_for_samples = '*' (all samples)"
    include_homology_arms: "Include left_ha/right_ha as class=homology_arm queries (informational only; set false to drop entirely)"
    min_query_bp: "Floor on query length (bp); design-derived queries (payload_components, homology arms, donor context) shorter than this are dropped with a warning and listed in query_skipped_tsv, since they are not independently searchable. User-supplied FASTAs are still hard-rejected below this length at staging time"
    short_query_bp: "At or below this length (bp), a query is routed to the blastn-short engine instead of minimap2"
  }

  input {
    Array[File] expected_edit_jsons = []
    Array[String] expected_edit_owners = []
    Array[File] exogenous_sequences_fastas = []
    Array[String] exogenous_sequences_owners = []
    File? exogenous_query_fasta
    Boolean include_homology_arms = true
    Int min_query_bp = 25
    Int short_query_bp = 150
    RuntimeAttributes runtime_attributes
  }

  command <<<
    set -euo pipefail

    python3 <<'PYEOF'
import re
import sys

MIN_QUERY_BP   = ~{min_query_bp}
SHORT_QUERY_BP = ~{short_query_bp}
INCLUDE_HA     = ~{true="True" false="False" include_homology_arms}

edit_json_paths = """~{sep="\n" expected_edit_jsons}""".splitlines()
edit_json_owners = """~{sep="\n" expected_edit_owners}""".splitlines()
sample_fasta_paths = """~{sep="\n" exogenous_sequences_fastas}""".splitlines()
sample_fasta_owners = """~{sep="\n" exogenous_sequences_owners}""".splitlines()
extra_fasta = "~{if defined(exogenous_query_fasta) then exogenous_query_fasta else ''}"

edit_json_paths = [p for p in edit_json_paths if p.strip()]
sample_fasta_paths = [p for p in sample_fasta_paths if p.strip()]

if len(edit_json_paths) != len(edit_json_owners):
    sys.exit("expected_edit_jsons and expected_edit_owners length mismatch")
if len(sample_fasta_paths) != len(sample_fasta_owners):
    sys.exit("exogenous_sequences_fastas and exogenous_sequences_owners length mismatch")

CLASS_DEFAULT_CONCERN = {
    'payload':           'high',
    'payload_component': 'high',
    'backbone':          'critical',
    'homology_arm':      'informational',
    'user':              'high',
}

# by_seq: uppercase sequence -> record dict
by_seq = {}
skipped = []  # (name, length, source) below min_query_bp — logged, not fatal

def add_record(name, seq, klass, concern, source, description, owner_sample):
    seq = seq.strip().upper()
    if not seq:
        return
    if len(seq) < MIN_QUERY_BP:
        # Auto-harvested design parts are commonly annotated below the length floor
        # (linkers, protease sites); not independently searchable, so warn and drop
        # rather than fail. User FASTAs are still hard-rejected, at staging time.
        skipped.append((name, len(seq), source))
        return
    key = seq
    if key in by_seq:
        rec = by_seq[key]
        rec['declared_for_samples'].add(owner_sample)
        return
    by_seq[key] = {
        'name': name,
        'class': klass,
        'concern': concern,
        'length': len(seq),
        'seq': seq,
        'source': source,
        'description': description,
        'declared_for_samples': {owner_sample} if owner_sample else set(),
    }

# ── 1. Design-derived queries from expected_edit JSONs ────────────────────────
import json
for path, owner in zip(edit_json_paths, edit_json_owners):
    with open(path) as fh:
        data = json.load(fh)
    for edit in data.get('edits', []):
        edit_id = edit.get('id', 'edit').replace(' ', '_')
        e = edit.get('edit', {})
        left_ha  = e.get('left_ha', '')
        payload  = e.get('payload', '')
        right_ha = e.get('right_ha', '')
        ctx_before = e.get('donor_context_before', '')
        ctx_after  = e.get('donor_context_after', '')

        if payload:
            add_record(f"{owner}__{edit_id}__payload__payload", payload,
                       'payload', CLASS_DEFAULT_CONCERN['payload'],
                       'design', f"payload from {edit_id} ({owner})", owner)

        if INCLUDE_HA:
            if left_ha:
                add_record(f"{owner}__{edit_id}__homology_arm__left_ha", left_ha,
                           'homology_arm', CLASS_DEFAULT_CONCERN['homology_arm'],
                           'design', f"left_ha from {edit_id} ({owner})", owner)
            if right_ha:
                add_record(f"{owner}__{edit_id}__homology_arm__right_ha", right_ha,
                           'homology_arm', CLASS_DEFAULT_CONCERN['homology_arm'],
                           'design', f"right_ha from {edit_id} ({owner})", owner)

        if ctx_before:
            add_record(f"{owner}__{edit_id}__backbone__donor_context_before", ctx_before,
                       'backbone', CLASS_DEFAULT_CONCERN['backbone'],
                       'design', f"donor_context_before from {edit_id} ({owner})", owner)
        if ctx_after:
            add_record(f"{owner}__{edit_id}__backbone__donor_context_after", ctx_after,
                       'backbone', CLASS_DEFAULT_CONCERN['backbone'],
                       'design', f"donor_context_after from {edit_id} ({owner})", owner)

        for component in e.get('payload_components', []):
            comp_name = component.get('name', 'component').replace(' ', '_')
            comp_seq  = component.get('seq', '')
            if comp_seq:
                add_record(f"{owner}__{edit_id}__payload_component__{comp_name}", comp_seq,
                           'payload_component', CLASS_DEFAULT_CONCERN['payload_component'],
                           'design', f"payload_component {comp_name} from {edit_id} ({owner})", owner)

# ── 2. FASTA header attribute parser (class=/concern=/description=) ───────────
KNOWN_ATTRS = {'class', 'concern', 'description'}

def parse_fasta_records(path):
    name = None
    attrs = {}
    buf = []
    with open(path) as fh:
        for ln in fh:
            ln = ln.rstrip('\n')
            if ln.startswith('>'):
                if name is not None:
                    yield name, attrs, ''.join(buf)
                header = ln[1:]
                toks = header.split()
                name = toks[0]
                attrs = {}
                for tok in toks[1:]:
                    if '=' not in tok:
                        continue
                    k, v = tok.split('=', 1)
                    if k not in KNOWN_ATTRS:
                        print(f"[build_union_query_fasta] WARNING: unknown FASTA attribute "
                              f"'{k}' on record {name} in {path}; ignored", file=sys.stderr)
                        continue
                    attrs[k] = v
                buf = []
            else:
                buf.append(ln)
        if name is not None:
            yield name, attrs, ''.join(buf)

# ── 3. Sample-specific user FASTAs ─────────────────────────────────────────────
for path, owner in zip(sample_fasta_paths, sample_fasta_owners):
    for name, attrs, seq in parse_fasta_records(path):
        klass   = attrs.get('class', 'user')
        concern = attrs.get('concern', CLASS_DEFAULT_CONCERN.get(klass, 'high'))
        descr   = attrs.get('description', f"user-supplied sequence '{name}' ({owner})")
        add_record(f"{owner}__user__{klass}__{name}", seq, klass, concern,
                   'sample_fasta', descr, owner)

# ── 4. Family-wide extra FASTA (declared for every sample: '*') ──────────────
if extra_fasta:
    for name, attrs, seq in parse_fasta_records(extra_fasta):
        klass   = attrs.get('class', 'user')
        concern = attrs.get('concern', CLASS_DEFAULT_CONCERN.get(klass, 'high'))
        descr   = attrs.get('description', f"family-wide extra sequence '{name}'")
        add_record(f"extra__{klass}__{name}", seq, klass, concern,
                   'extra_fasta', descr, '*')

# ── 5. Log queries dropped below the length floor ─────────────────────────────
with open("query_skipped.tsv", 'w') as f:
    f.write("name\tlength\tsource\treason\n")
    for name, length, source in skipped:
        print(f"[build_union_query_fasta] WARNING: dropped '{name}' ({length} bp, "
              f"source={source}) — below min_query_bp={MIN_QUERY_BP}, not searchable",
              file=sys.stderr)
        f.write(f"{name}\t{length}\t{source}\tbelow_min_query_bp\n")

# ── 6. Assign stable query_ids, write FASTAs + manifest ──────────────────────
seen_ids = set()

def unique_id(name):
    base = re.sub(r'[^A-Za-z0-9_.-]', '_', name)
    qid = base
    n = 1
    while qid in seen_ids:
        n += 1
        qid = f"{base}_{n}"
    seen_ids.add(qid)
    return qid

records = []
for key in sorted(by_seq):
    rec = by_seq[key]
    rec['query_id'] = unique_id(rec['name'])
    rec['engine'] = 'blastn_short' if rec['length'] <= SHORT_QUERY_BP else 'minimap2'
    records.append(rec)

with open("query.fasta", 'w') as fasta_out, \
     open("query_long.fasta", 'w') as long_out, \
     open("query_short.fasta", 'w') as short_out:
    for rec in records:
        fasta_out.write(f">{rec['query_id']}\n{rec['seq']}\n")
        if rec['engine'] == 'minimap2':
            long_out.write(f">{rec['query_id']}\n{rec['seq']}\n")
        else:
            short_out.write(f">{rec['query_id']}\n{rec['seq']}\n")

with open("query_manifest.tsv", 'w') as m:
    m.write("query_id\tname\tclass\tconcern\tlength\tengine\tdeclared_for_samples\tsource\tdescription\n")
    for rec in records:
        declared = ",".join(sorted(rec['declared_for_samples'])) if rec['declared_for_samples'] else "*"
        m.write("\t".join([
            rec['query_id'], rec['name'], rec['class'], rec['concern'],
            str(rec['length']), rec['engine'], declared, rec['source'],
            rec['description'].replace('\t', ' '),
        ]) + "\n")

print(f"[build_union_query_fasta] {len(records)} unique queries "
      f"({sum(1 for r in records if r['engine']=='minimap2')} long / "
      f"{sum(1 for r in records if r['engine']=='blastn_short')} short)", file=sys.stderr)
PYEOF
  >>>

  output {
    File query_fasta          = "query.fasta"
    File query_long_fasta     = "query_long.fasta"
    File query_short_fasta    = "query_short.fasta"
    File query_manifest_tsv   = "query_manifest.tsv"
    File query_skipped_tsv    = "query_skipped.tsv"
  }

  runtime {
    docker: "~{runtime_attributes.container_registry}/pb_wdl_base@sha256:4b889a1f21a6a7fecf18820613cf610103966a93218de772caba126ab70a8e87"
    cpu: 2
    memory: "4 GiB"
    disk: 10 + " GB"
    preemptible: runtime_attributes.preemptible_tries
    maxRetries: runtime_attributes.max_retries
    awsBatchRetryAttempts: runtime_attributes.max_retries  # !UnknownRuntimeKey
    zones: runtime_attributes.zones
  }
}

task query_self_homology_long {
  meta {
    description: "Map the >short_query_bp query set against the reference genome (asm10, high sensitivity) to find native genomic homology (paralogs, segmental duplications, part-genomic payload segments) for the informative-segment computation"
  }

  parameter_meta {
    query_long_fasta: "Union query FASTA subset routed to minimap2 (length > short_query_bp)"
    ref_fasta: "Reference genome FASTA"
    ref_fasta_index: "Reference genome FASTA index (.fai)"
    threads: "Number of threads"
  }

  input {
    File query_long_fasta
    File ref_fasta
    File ref_fasta_index
    Int threads = 8
    Int mem_gb = 16
    RuntimeAttributes runtime_attributes
  }

  Int disk_size = ceil(size(ref_fasta, "GB") * 2) + 20

  command <<<
    set -euo pipefail

    if [ -s ~{query_long_fasta} ]; then
      minimap2 -x asm10 -c -N 200 -t ~{threads} ~{ref_fasta} ~{query_long_fasta} > self_homology_long.paf
    else
      : > self_homology_long.paf
    fi

    echo "Long-query self-homology records: $(wc -l < self_homology_long.paf)"
  >>>

  output {
    File self_homology_long_paf = "self_homology_long.paf"
  }

  runtime {
    docker: "quay.io/biocontainers/minimap2@sha256:fdc9ef8bfbd31bab59a61b2e90dd226647deed971556175a4cd004f0bcdc7608"
    cpu: threads
    memory: "~{mem_gb} GiB"
    disk: disk_size + " GB"
    preemptible: runtime_attributes.preemptible_tries
    maxRetries: runtime_attributes.max_retries
    awsBatchRetryAttempts: runtime_attributes.max_retries  # !UnknownRuntimeKey
    zones: runtime_attributes.zones
  }
}

task query_self_homology_short {
  meta {
    description: "blastn-short the <=short_query_bp query set against the reference genome to count native occurrences (the max_native_loci rule, which substitutes for the informative-fraction rule at short lengths)"
  }

  parameter_meta {
    query_short_fasta: "Union query FASTA subset routed to blastn-short (length <= short_query_bp)"
    ref_fasta: "Reference genome FASTA (a blast nucleotide DB is built from this)"
    threads: "Number of threads"
  }

  input {
    File query_short_fasta
    File ref_fasta
    Int threads = 8
    Int mem_gb = 16
    RuntimeAttributes runtime_attributes
  }

  Int disk_size = ceil(size(ref_fasta, "GB") * 5) + 30

  # Columns: qseqid qlen qstart qend sseqid slen sstart send nident mismatch
  #          gapopen gaps length sstrand pident
  String blastn_outfmt = "6 qseqid qlen qstart qend sseqid slen sstart send nident mismatch gapopen gaps length sstrand pident"

  command <<<
    set -euo pipefail

    if [ -s ~{query_short_fasta} ]; then
      makeblastdb -in ~{ref_fasta} -dbtype nucl -out refdb
      blastn \
        -query ~{query_short_fasta} \
        -db refdb \
        -task blastn-short \
        -word_size 7 \
        -evalue 1000 \
        -max_target_seqs 5000 \
        -outfmt "~{blastn_outfmt}" \
        -num_threads ~{threads} \
        > self_homology_short.tsv
    else
      : > self_homology_short.tsv
    fi

    echo "Short-query self-homology records: $(wc -l < self_homology_short.tsv)"
  >>>

  output {
    File self_homology_short_tsv = "self_homology_short.tsv"
  }

  runtime {
    docker: "quay.io/biocontainers/blast@sha256:9dfc69f990c0aeb936276ee591ed32919a79f46dfa34060055e05a050a17959c"
    cpu: threads
    memory: "~{mem_gb} GiB"
    disk: disk_size + " GB"
    preemptible: runtime_attributes.preemptible_tries
    maxRetries: runtime_attributes.max_retries
    awsBatchRetryAttempts: runtime_attributes.max_retries  # !UnknownRuntimeKey
    zones: runtime_attributes.zones
  }
}

task merge_self_homology {
  meta {
    description: "Combine the minimap2 (long) and blastn-short self-homology results into the native-loci BED, the informative-segment BED, and the annotated query manifest (native_loci_count, informative_bp, informative_fraction, low_discrimination)"
  }

  parameter_meta {
    query_manifest_tsv: "Query manifest from build_union_query_fasta"
    self_homology_long_paf: "minimap2 asm10 PAF from query_self_homology_long"
    self_homology_short_tsv: "blastn-short tabular output from query_self_homology_short"
    min_informative_bp: "Minimum length (bp) for a query subinterval with no genomic match to count as informative"
    min_informative_fraction: "Long queries with informative_fraction below this are flagged low_discrimination"
    max_native_loci: "Short queries with more than this many genome matches are flagged low_discrimination (substitutes for the fraction rule at short lengths)"
  }

  input {
    File query_manifest_tsv
    File self_homology_long_paf
    File self_homology_short_tsv
    Int min_informative_bp = 100
    Float min_informative_fraction = 0.20
    Int max_native_loci = 5
    RuntimeAttributes runtime_attributes
  }

  command <<<
    set -euo pipefail

    python3 <<'PYEOF'
from collections import defaultdict

MIN_INFORMATIVE_BP = ~{min_informative_bp}
MIN_INFORMATIVE_FRACTION = ~{min_informative_fraction}
MAX_NATIVE_LOCI = ~{max_native_loci}

manifest_rows = []
manifest_header = None
with open("~{query_manifest_tsv}") as fh:
    manifest_header = fh.readline().rstrip("\n").split("\t")
    for ln in fh:
        if not ln.strip():
            continue
        manifest_rows.append(ln.rstrip("\n").split("\t"))

idx = {c: i for i, c in enumerate(manifest_header)}
length_by_qid = {r[idx['query_id']]: int(r[idx['length']]) for r in manifest_rows}
engine_by_qid = {r[idx['query_id']]: r[idx['engine']] for r in manifest_rows}

# query_id -> list of (qstart, qend) genomic-match intervals in query coords (0-based half-open)
match_intervals = defaultdict(list)
# query_id -> list of (chrom, start, end, identity) genomic loci for the native-loci BED
native_loci = defaultdict(list)

# ── Long queries: minimap2 PAF ────────────────────────────────────────────────
with open("~{self_homology_long_paf}") as fh:
    for ln in fh:
        if not ln.strip():
            continue
        f = ln.rstrip("\n").split("\t")
        if len(f) < 12:
            continue
        qname, qlen, qstart, qend = f[0], int(f[1]), int(f[2]), int(f[3])
        tname, tstart, tend = f[5], int(f[7]), int(f[8])
        nmatch, alnlen = int(f[9]), int(f[10])
        identity = nmatch / alnlen if alnlen else 0.0
        match_intervals[qname].append((qstart, qend))
        native_loci[qname].append((tname, tstart, tend, round(identity, 4)))

# ── Short queries: blastn-short tabular ───────────────────────────────────────
# Columns: qseqid qlen qstart qend sseqid slen sstart send nident mismatch
#          gapopen gaps length sstrand pident
with open("~{self_homology_short_tsv}") as fh:
    for ln in fh:
        if not ln.strip():
            continue
        f = ln.rstrip("\n").split("\t")
        if len(f) < 15:
            continue
        qname = f[0]
        sseqid, sstart, send = f[4], int(f[6]), int(f[7])
        pident = float(f[14])
        lo, hi = sorted((sstart, send))
        native_loci[qname].append((sseqid, lo - 1, hi, round(pident / 100.0, 4)))

# ── Compute informative segments (long queries only) + native_loci_count ─────
informative_beds = []  # (query_id, start, end)
native_bed_rows = []   # (query_id, chrom, start, end, identity)
annotated_extra = {}   # query_id -> (native_loci_count, informative_bp, informative_fraction, low_discrimination)

all_qids = set(length_by_qid)
for qid in all_qids:
    qlen = length_by_qid[qid]
    engine = engine_by_qid[qid]
    loci = native_loci.get(qid, [])
    native_loci_count = len(loci)
    for chrom, s, e, ident in loci:
        native_bed_rows.append((qid, chrom, s, e, ident))

    if engine == 'minimap2':
        intervals = sorted(match_intervals.get(qid, []))
        merged = []
        for s, e in intervals:
            if merged and s <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
            else:
                merged.append((s, e))
        informative_bp = 0
        cursor = 0
        for s, e in merged:
            if s > cursor:
                seg_len = s - cursor
                if seg_len >= MIN_INFORMATIVE_BP:
                    informative_beds.append((qid, cursor, s))
                informative_bp += seg_len
            cursor = max(cursor, e)
        if qlen > cursor:
            seg_len = qlen - cursor
            if seg_len >= MIN_INFORMATIVE_BP:
                informative_beds.append((qid, cursor, qlen))
            informative_bp += seg_len
        informative_fraction = informative_bp / qlen if qlen else 0.0
        low_discrimination = informative_fraction < MIN_INFORMATIVE_FRACTION
        annotated_extra[qid] = (native_loci_count, informative_bp,
                                 round(informative_fraction, 4), low_discrimination)
    else:
        # Short queries: occurrence-count rule substitutes for informative fraction
        low_discrimination = native_loci_count > MAX_NATIVE_LOCI
        annotated_extra[qid] = (native_loci_count, qlen, 1.0, low_discrimination)

with open("query_native_loci.bed", 'w') as f:
    f.write("query_id\tchrom\tstart\tend\tidentity\n")
    for qid, chrom, s, e, ident in sorted(native_bed_rows):
        f.write(f"{qid}\t{chrom}\t{s}\t{e}\t{ident}\n")

with open("query_informative.bed", 'w') as f:
    f.write("query_id\tstart\tend\n")
    for qid, s, e in sorted(informative_beds):
        f.write(f"{qid}\t{s}\t{e}\n")

with open("query_manifest.annotated.tsv", 'w') as f:
    f.write("\t".join(manifest_header + [
        'native_loci_count', 'informative_bp', 'informative_fraction', 'low_discrimination'
    ]) + "\n")
    for r in manifest_rows:
        qid = r[idx['query_id']]
        nlc, ibp, ifrac, low = annotated_extra.get(qid, (0, 0, 0.0, True))
        f.write("\t".join(r + [str(nlc), str(ibp), str(ifrac), str(low)]) + "\n")

print(f"[merge_self_homology] annotated {len(manifest_rows)} queries; "
      f"{sum(1 for v in annotated_extra.values() if v[3])} low_discrimination", file=__import__('sys').stderr)
PYEOF
  >>>

  output {
    File query_native_loci_bed        = "query_native_loci.bed"
    File query_informative_bed        = "query_informative.bed"
    File query_manifest_annotated_tsv = "query_manifest.annotated.tsv"
  }

  runtime {
    docker: "~{runtime_attributes.container_registry}/pb_wdl_base@sha256:4b889a1f21a6a7fecf18820613cf610103966a93218de772caba126ab70a8e87"
    cpu: 2
    memory: "8 GiB"
    disk: 20 + " GB"
    preemptible: runtime_attributes.preemptible_tries
    maxRetries: runtime_attributes.max_retries
    awsBatchRetryAttempts: runtime_attributes.max_retries  # !UnknownRuntimeKey
    zones: runtime_attributes.zones
  }
}

task build_insertionome {
  meta {
    description: "Build a per-sample 'insertionome' FASTA from every resolved insertion allele in the (pre-parent-filter) phased SV and small-variant VCFs. Skips symbolic/breakend ALTs and anything shorter than min_query_bp; both are counted in insertionome_stats.tsv so downstream can report what fraction of insertions were searchable rather than implying exhaustiveness."
  }

  parameter_meta {
    phased_sv_vcf: "Sample's phased structural-variant VCF, pre-parent-filter (so shared-with-parent sites are annotated rather than removed)"
    phased_small_variant_vcf: "Sample's phased small-variant VCF, pre-parent-filter"
    sample_id: "Sample identifier; used to select the FORMAT (GT/GQ/AD) column when the VCF is multi-sample"
    min_query_bp: "Minimum inserted-sequence length (bp) to emit as an insertionome record"
  }

  input {
    File phased_sv_vcf
    File phased_small_variant_vcf
    String sample_id
    Int min_query_bp = 25
    RuntimeAttributes runtime_attributes
  }

  Int disk_size = ceil(size(phased_sv_vcf, "GB") + size(phased_small_variant_vcf, "GB")) * 3 + 20

  command <<<
    set -euo pipefail

    python3 <<'PYEOF'
import re
import subprocess
import sys

MIN_QUERY_BP = ~{min_query_bp}
SAMPLE_ID = "~{sample_id}"

def new_stats():
    return {"total_alt_alleles": 0, "symbolic_or_bnd": 0, "not_insertion": 0,
            "too_short": 0, "written": 0, "written_bp": 0, "record_ordinal": 0}

def process(vcf_path, caller_tag, fasta_out, stats):
    proc = subprocess.Popen(["bcftools", "view", vcf_path], stdout=subprocess.PIPE, text=True)
    sample_idx = None
    # Tag by VCF of origin ('sv' / 'small'), not by caller. These are merged VCFs
    # carrying calls from several callers, so a single ##source= header cannot be
    # attributed to an individual record and sniffing it produces a confidently
    # wrong label.
    source_tag = caller_tag
    for line in proc.stdout:
        line = line.rstrip("\n")
        if line.startswith("#CHROM"):
            cols = line.split("\t")
            samples = cols[9:]
            if SAMPLE_ID in samples:
                sample_idx = 9 + samples.index(SAMPLE_ID)
            elif len(samples) == 1:
                sample_idx = 9
            else:
                sys.stderr.write(
                    f"[build_insertionome] WARNING: sample '{SAMPLE_ID}' not found among "
                    f"{samples} in {vcf_path}; GT/AD will be blank for this VCF\n")
            continue
        if line.startswith("#") or not line.strip():
            continue
        f = line.split("\t")
        if len(f) < 8:
            continue
        chrom, pos, _vid, ref, alt_field, _qual, filt, info = f[0:8]
        fmt = f[8] if len(f) > 8 else ""
        sample_field = f[sample_idx] if (sample_idx is not None and len(f) > sample_idx) else ""

        svtype_m = re.search(r"(?:^|;)SVTYPE=([^;]+)", info)
        svtype_info = svtype_m.group(1) if svtype_m else ""

        fmt_keys = fmt.split(":") if fmt else []
        sample_vals = sample_field.split(":") if sample_field else []
        fmt_map = dict(zip(fmt_keys, sample_vals))
        gt = fmt_map.get("GT", "./.")
        gq = fmt_map.get("GQ", ".")
        ad = fmt_map.get("AD", ".")
        ad_vals = ad.split(",") if ad not in (".", "") else []

        alts = alt_field.split(",")
        for ai, alt in enumerate(alts):
            stats["total_alt_alleles"] += 1
            if alt.startswith("<") or "[" in alt or "]" in alt or alt == "*":
                stats["symbolic_or_bnd"] += 1
                continue
            if len(alt) <= len(ref):
                stats["not_insertion"] += 1
                continue
            if alt[:len(ref)].upper() == ref.upper():
                inserted = alt[len(ref):]
            else:
                inserted = alt
            alt_len = len(inserted)
            if alt_len < MIN_QUERY_BP:
                stats["too_short"] += 1
                continue
            ad_ref = ad_vals[0] if ad_vals else "."
            ad_alt = ad_vals[ai + 1] if len(ad_vals) > ai + 1 else "."
            svtype = svtype_info or "INS"
            # Trailing ordinal keeps ids unique: a merged SV VCF can carry two records
            # at the same chrom:pos with the same inserted length (e.g. sawfish and PAV
            # calling one insertion), and a collision would silently attach the wrong
            # GT/AD to a hit downstream.
            stats["record_ordinal"] += 1
            record_id = f"{chrom}:{pos}:{alt_len}:{source_tag}:{stats['record_ordinal']}"
            header = (f">{record_id} GT={gt} GQ={gq} AD={ad_ref},{ad_alt} "
                      f"FILTER={filt} SVTYPE={svtype}")
            fasta_out.write(header + "\n")
            fasta_out.write(inserted.upper() + "\n")
            stats["written"] += 1
            stats["written_bp"] += alt_len
    proc.wait()
    if proc.returncode != 0:
        sys.exit(f"bcftools view failed on {vcf_path} (exit {proc.returncode})")

sv_stats    = new_stats()
small_stats = new_stats()

with open("~{sample_id}_insertionome.fasta", "w") as fasta_out:
    process("~{phased_sv_vcf}", "sv", fasta_out, sv_stats)
    process("~{phased_small_variant_vcf}", "small", fasta_out, small_stats)

with open("~{sample_id}_insertionome_stats.tsv", "w") as f:
    f.write("source\ttotal_alt_alleles\tsymbolic_or_bnd\tnot_insertion\ttoo_short\twritten\twritten_bp\n")
    for tag, s in [("sv", sv_stats), ("small", small_stats)]:
        f.write(f"{tag}\t{s['total_alt_alleles']}\t{s['symbolic_or_bnd']}\t"
                f"{s['not_insertion']}\t{s['too_short']}\t{s['written']}\t{s['written_bp']}\n")

print(f"[build_insertionome] {SAMPLE_ID}: wrote {sv_stats['written'] + small_stats['written']} "
      f"records ({sv_stats['written_bp'] + small_stats['written_bp']} bp)", file=sys.stderr)
PYEOF
  >>>

  output {
    File insertionome_fasta      = "~{sample_id}_insertionome.fasta"
    File insertionome_stats_tsv  = "~{sample_id}_insertionome_stats.tsv"
  }

  runtime {
    docker: "~{runtime_attributes.container_registry}/pb_wdl_base@sha256:4b889a1f21a6a7fecf18820613cf610103966a93218de772caba126ab70a8e87"
    cpu: 2
    memory: "8 GiB"
    disk: disk_size + " GB"
    preemptible: runtime_attributes.preemptible_tries
    maxRetries: runtime_attributes.max_retries
    awsBatchRetryAttempts: runtime_attributes.max_retries  # !UnknownRuntimeKey
    zones: runtime_attributes.zones
  }
}

task search_insertionome_blastn {
  meta {
    description: "blastn the union query set (long queries via standard blastn, short queries via blastn-short) against a sample's insertionome FASTA. Classification is split into a separate pb_wdl_base task because no container has both blastn and python+samtools."
  }

  parameter_meta {
    query_long_fasta: "Union query FASTA subset for the minimap2/blastn-refine tier (length > short_query_bp)"
    query_short_fasta: "Union query FASTA subset for the blastn-short tier (length <= short_query_bp)"
    insertionome_fasta: "Sample's insertionome FASTA from build_insertionome"
    min_identity: "Minimum percent identity (0-1) for the long-query blastn pass"
  }

  input {
    File query_long_fasta
    File query_short_fasta
    File insertionome_fasta
    String sample_id
    Float min_identity = 0.90
    RuntimeAttributes runtime_attributes
  }

  Int disk_size = ceil(size(insertionome_fasta, "GB") * 2) + 10

  # Columns: qseqid qlen qstart qend sseqid slen sstart send nident mismatch
  #          gapopen gaps length pident evalue bitscore sstrand  (+ engine, appended by awk)
  String blastn_outfmt = "6 qseqid qlen qstart qend sseqid slen sstart send nident mismatch gapopen gaps length pident evalue bitscore sstrand"

  command <<<
    set -euo pipefail

    OUT="~{sample_id}_insertionome_hits.tsv"
    : > "${OUT}"

    if [ -s ~{query_long_fasta} ] && [ -s ~{insertionome_fasta} ]; then
      PERC_IDENTITY=$(awk -v v="~{min_identity}" 'BEGIN { print v * 100 }')
      blastn \
        -query ~{query_long_fasta} \
        -subject ~{insertionome_fasta} \
        -outfmt "~{blastn_outfmt}" \
        -task blastn \
        -word_size 16 \
        -perc_identity "${PERC_IDENTITY}" \
        -max_target_seqs 10000 \
        | awk -v OFS='\t' -v eng=minimap2 '{print $0, eng}' >> "${OUT}"
    fi

    if [ -s ~{query_short_fasta} ] && [ -s ~{insertionome_fasta} ]; then
      blastn \
        -query ~{query_short_fasta} \
        -subject ~{insertionome_fasta} \
        -outfmt "~{blastn_outfmt}" \
        -task blastn-short \
        -word_size 7 \
        -evalue 1000 \
        -max_target_seqs 10000 \
        | awk -v OFS='\t' -v eng=blastn_short '{print $0, eng}' >> "${OUT}"
    fi

    echo "Total insertionome hits: $(wc -l < "${OUT}")"
  >>>

  output {
    File insertionome_hits_tsv = "~{sample_id}_insertionome_hits.tsv"
  }

  runtime {
    docker: "quay.io/biocontainers/blast@sha256:9dfc69f990c0aeb936276ee591ed32919a79f46dfa34060055e05a050a17959c"
    cpu: 2
    memory: "8 GiB"
    disk: disk_size + " GB"
    preemptible: runtime_attributes.preemptible_tries
    maxRetries: runtime_attributes.max_retries
    awsBatchRetryAttempts: runtime_attributes.max_retries  # !UnknownRuntimeKey
    zones: runtime_attributes.zones
  }
}

task search_insertionome_classify {
  meta {
    description: "Classify insertionome blastn hits into exogenous-sequence sites: genotype/AD-based tiering (called/trace), locus classing against on-target/off-target/native windows, and the concern table. Emits the same exogenous_sites_tsv schema as anchor_and_classify, tagged evidence_source=insertionome."
  }

  parameter_meta {
    insertionome_hits_tsv: "blastn tabular hits from search_insertionome_blastn (query vs this sample's insertionome)"
    insertionome_fasta: "This sample's insertionome FASTA (for GT/GQ/AD/FILTER/SVTYPE header metadata)"
    query_manifest_annotated_tsv: "Annotated query manifest from merge_self_homology"
    query_native_loci_bed: "Native genomic loci per query from merge_self_homology (used for the native locus class)"
    query_informative_bed: "Informative subintervals per query, in query coordinates, from merge_self_homology"
    expected_edit_jsons: "Every sample's expected_edit JSON in the run (already filtered), used to build the on-target window list"
    offtarget_bed: "This sample's GuideScan2-predicted off-target BED, if available"
    ensembl_gff: "Ensembl GFF3 for gene/biotype annotation of genomic_other sites; optional. When omitted, gene/gene_biotype are reported as NA."
    on_target_window_bp: "A hit within this many bp of any edits[].target in the run is locus_class=on_target"
    offtarget_window_bp: "A hit within this many bp of an offtarget_bed interval is locus_class=predicted_offtarget"
    min_supporting_reads: "Minimum alt AD for a non-0/0 genotype to be tiered 'called' rather than 'trace'"
    min_hit_bp: "Minimum alignment length (bp) for a long-tier (engine=minimap2) hit to be retained"
    min_informative_bp: "Minimum overlap (bp) between a long-tier hit's query span and that query's informative subintervals. Without this a part-genomic payload (humanized cDNA, EF1a promoter) matching an unrelated resolved insertion is called at that locus; the insertion record's POS being non-native does not make the matched sequence non-native."
    short_max_mismatch: "Maximum absolute mismatch count for a short-tier (engine=blastn_short) hit to be retained"
  }

  input {
    File insertionome_hits_tsv
    File insertionome_fasta
    File query_manifest_annotated_tsv
    File query_native_loci_bed
    File query_informative_bed
    Array[File] expected_edit_jsons = []
    File? offtarget_bed
    File? ensembl_gff
    String sample_id
    Int on_target_window_bp = 10000
    Int offtarget_window_bp = 1000
    Int min_supporting_reads = 2
    Int min_hit_bp = 150
    Int min_informative_bp = 100
    Int short_max_mismatch = 2
    RuntimeAttributes runtime_attributes
  }

  Int disk_size = ceil(size(ensembl_gff, "GB")) * 2 + 20

  command <<<
    set -euo pipefail

    python3 <<'PYEOF'
import bisect
import gzip
import re
import sys
from collections import defaultdict

SAMPLE_ID = "~{sample_id}"
ON_TARGET_WINDOW_BP = ~{on_target_window_bp}
OFFTARGET_WINDOW_BP = ~{offtarget_window_bp}
MIN_SUPPORTING_READS = ~{min_supporting_reads}
MIN_HIT_BP = ~{min_hit_bp}
MIN_INFORMATIVE_BP = ~{min_informative_bp}
SHORT_MAX_MISMATCH = ~{short_max_mismatch}
NATIVE_SLOP_BP = 100

edit_json_paths = """~{sep="\n" expected_edit_jsons}""".splitlines()
edit_json_paths = [p for p in edit_json_paths if p.strip()]
offtarget_bed_path = "~{if defined(offtarget_bed) then offtarget_bed else ''}"
ensembl_gff_path = "~{if defined(ensembl_gff) then ensembl_gff else ''}"

# ── 1. Insertionome record metadata (chrom/pos/alt_len/caller + GT/GQ/AD/FILTER/SVTYPE) ──
records = {}
with open("~{insertionome_fasta}") as fh:
    for ln in fh:
        if not ln.startswith('>'):
            continue
        header = ln[1:].strip()
        toks = header.split()
        record_id = toks[0]
        chrom, pos, alt_len, caller, _ordinal = record_id.rsplit(':', 4)
        attrs = dict(t.split('=', 1) for t in toks[1:] if '=' in t)
        ad_parts = attrs.get('AD', '.,.').split(',')
        records[record_id] = {
            'chrom': chrom, 'pos': int(pos), 'alt_len': int(alt_len), 'caller': caller,
            'GT': attrs.get('GT', './.'), 'GQ': attrs.get('GQ', '.'),
            'AD_ref': ad_parts[0] if len(ad_parts) > 0 else '.',
            'AD_alt': ad_parts[1] if len(ad_parts) > 1 else '.',
            'FILTER': attrs.get('FILTER', '.'), 'SVTYPE': attrs.get('SVTYPE', '.'),
        }

# ── 2. Query manifest (annotated) ─────────────────────────────────────────────
manifest = {}
with open("~{query_manifest_annotated_tsv}") as fh:
    header = fh.readline().rstrip('\n').split('\t')
    hidx = {c: i for i, c in enumerate(header)}
    for ln in fh:
        if not ln.strip():
            continue
        f = ln.rstrip('\n').split('\t')
        qid = f[hidx['query_id']]
        manifest[qid] = {
            'name': f[hidx['name']], 'class': f[hidx['class']], 'concern': f[hidx['concern']],
            'declared_for_samples': f[hidx['declared_for_samples']],
            'informative_bp': f[hidx['informative_bp']],
            'low_discrimination': f[hidx['low_discrimination']].strip().lower() == 'true',
        }

# ── 3. Native loci per query ───────────────────────────────────────────────────
native_loci = defaultdict(list)
with open("~{query_native_loci_bed}") as fh:
    fh.readline()
    for ln in fh:
        if not ln.strip():
            continue
        qid, chrom, s, e, _ident = ln.rstrip('\n').split('\t')
        native_loci[qid].append((chrom, int(s), int(e)))

def is_native(qid, chrom, pos):
    for c, s, e in native_loci.get(qid, []):
        if c == chrom and (s - NATIVE_SLOP_BP) <= pos <= (e + NATIVE_SLOP_BP):
            return True
    return False

# Informative subintervals, in query coordinates. is_native tests where the insertion
# record sits, not whether the matched query sequence is genome-derived, so the
# informative-overlap rule is what keeps a part-genomic payload from being called at
# an unrelated resolved insertion.
informative = defaultdict(list)
with open("~{query_informative_bed}") as fh:
    fh.readline()
    for ln in fh:
        if not ln.strip():
            continue
        qid, s, e = ln.rstrip('\n').split('\t')
        informative[qid].append((int(s), int(e)))

def informative_overlap(qid, qstart, qend):
    """bp of a hit's query span that falls in that query's informative subintervals."""
    lo, hi = min(qstart, qend), max(qstart, qend)
    return sum(max(0, min(hi, e) - max(lo, s)) for s, e in informative.get(qid, []))

# ── 4. On-target windows from every sample's expected_edit JSON in the run ───
import json
on_target_windows = []  # (chrom, lo, hi, symbol)
for path in edit_json_paths:
    with open(path) as fh:
        data = json.load(fh)
    for edit in data.get('edits', []):
        t = edit.get('target', {})
        chrom = t.get('chr')
        if not chrom:
            continue
        lo = max(1, int(t.get('start', 0)) - ON_TARGET_WINDOW_BP)
        hi = int(t.get('end', 0)) + ON_TARGET_WINDOW_BP
        on_target_windows.append((chrom, lo, hi, t.get('symbol', '')))

def on_target_hit(chrom, pos):
    for c, lo, hi, symbol in on_target_windows:
        if c == chrom and lo <= pos <= hi:
            return symbol
    return None

# ── 5. Off-target BED (this sample) ───────────────────────────────────────────
offtarget_intervals = defaultdict(list)
if offtarget_bed_path:
    with open(offtarget_bed_path) as fh:
        for ln in fh:
            if not ln.strip() or ln.startswith('#'):
                continue
            f = ln.rstrip('\n').split('\t')
            if len(f) < 3:
                continue
            offtarget_intervals[f[0]].append((int(f[1]), int(f[2])))

def offtarget_hit(chrom, pos):
    for s, e in offtarget_intervals.get(chrom, []):
        if (s - OFFTARGET_WINDOW_BP) <= pos <= (e + OFFTARGET_WINDOW_BP):
            return True
    return False

# ── 6. Optional gene annotation from Ensembl GFF3 (type=='gene' only) ────────
# NOTE (deviation): exon-level overlap ('exonic' column) is not computed in v1;
# gene/gene_biotype come from whole-gene span overlap only. exonic is always "NA".
genes_by_chrom = defaultdict(list)  # chrom -> sorted [(start, end, name, biotype)]
if ensembl_gff_path:
    with open(ensembl_gff_path, 'rb') as fh:
        is_gzipped = fh.read(2) == b'\x1f\x8b'
    opener = gzip.open if is_gzipped else open
    with opener(ensembl_gff_path, 'rt') as fh:
        for ln in fh:
            if not ln.strip() or ln.startswith('#'):
                continue
            f = ln.rstrip('\n').split('\t')
            if len(f) < 9 or f[2] != 'gene':
                continue
            chrom, start, end, attr_str = f[0], int(f[3]), int(f[4]), f[8]
            name_m = re.search(r'(?:gene_name|Name)=([^;]+)', attr_str)
            biotype_m = re.search(r'(?:gene_biotype|biotype)=([^;]+)', attr_str)
            genes_by_chrom[chrom].append((start, end,
                                          name_m.group(1) if name_m else '.',
                                          biotype_m.group(1) if biotype_m else '.'))
    for chrom in genes_by_chrom:
        genes_by_chrom[chrom].sort()

gene_starts_by_chrom = {c: [g[0] for g in genes] for c, genes in genes_by_chrom.items()}

def gene_lookup(chrom, pos):
    genes = genes_by_chrom.get(chrom)
    if not genes:
        return '.', '.'
    starts = gene_starts_by_chrom[chrom]
    i = bisect.bisect_right(starts, pos) - 1
    # scan backwards a little to catch overlapping gene spans
    for j in range(i, max(-1, i - 20), -1):
        if j < 0:
            break
        s, e, name, biotype = genes[j]
        if s <= pos <= e:
            return name, biotype
    return '.', '.'

# ── 7. Parse blastn hits, apply engine-specific thresholds, keep best per (query,record) ──
# Columns: qseqid qlen qstart qend sseqid slen sstart send nident mismatch
#          gapopen gaps length pident evalue bitscore sstrand engine
best_hit = {}  # (query_id, record_id) -> hit dict
hit_rows = []  # all retained raw hits, for exogenous_hits_tsv

with open("~{insertionome_hits_tsv}") as fh:
    for ln in fh:
        if not ln.strip():
            continue
        f = ln.rstrip('\n').split('\t')
        if len(f) < 18:
            continue
        qid, qlen, qstart, qend = f[0], int(f[1]), int(f[2]), int(f[3])
        record_id = f[4]
        nident, mismatch, gapopen, gaps = int(f[8]), int(f[9]), int(f[10]), int(f[11])
        alnlen, pident, bitscore = int(f[12]), float(f[13]), float(f[15])
        engine = f[17]

        if record_id not in records or qid not in manifest:
            continue

        if engine == 'blastn_short':
            if mismatch > SHORT_MAX_MISMATCH or gapopen > 0:
                continue
            if alnlen < 0.9 * qlen:
                continue
        else:
            if alnlen < MIN_HIT_BP:
                continue
            if informative_overlap(qid, qstart, qend) < MIN_INFORMATIVE_BP:
                continue

        hit = {
            'query_id': qid, 'record_id': record_id, 'qstart': qstart, 'qend': qend,
            'alnlen': alnlen, 'pident': pident, 'mismatch': mismatch, 'gapopen': gapopen,
            'bitscore': bitscore, 'engine': engine,
        }
        hit_rows.append(hit)

        key = (qid, record_id)
        if key not in best_hit or bitscore > best_hit[key]['bitscore']:
            best_hit[key] = hit

# ── 8. Build sites ─────────────────────────────────────────────────────────────
CLASS_CONCERN_DEFAULT = {'payload': 'high', 'payload_component': 'high', 'backbone': 'critical'}

sites = []
site_ctr = 0
for (qid, record_id), hit in sorted(best_hit.items()):
    rec = records[record_id]
    q = manifest[qid]

    chrom, pos = rec['chrom'], rec['pos']
    gt = rec['GT'].replace('|', '/')
    is_hom_ref = gt in ('0/0',)
    def parse_int(v):
        try:
            return int(v)
        except (TypeError, ValueError):
            return None
    ad_ref = parse_int(rec['AD_ref'])
    ad_alt = parse_int(rec['AD_alt'])

    if not is_hom_ref and ad_alt is not None and ad_alt >= MIN_SUPPORTING_READS:
        tier = 'called'
    elif not is_hom_ref and (ad_alt is None or ad_alt < MIN_SUPPORTING_READS) and gt not in ('./.',):
        tier = 'trace'
    elif is_hom_ref and ad_alt is not None and ad_alt > 0:
        tier = 'trace'
    else:
        continue  # no signal: 0/0 with AD_alt in (0, None), or missing GT with no alt support

    on_target_symbol = on_target_hit(chrom, pos)
    if on_target_symbol is not None:
        locus_class = 'on_target'
    elif offtarget_hit(chrom, pos):
        locus_class = 'predicted_offtarget'
    elif is_native(qid, chrom, pos):
        locus_class = 'native'
    else:
        locus_class = 'genomic_other'

    gene, gene_biotype = ('.', '.')
    if locus_class == 'genomic_other':
        gene, gene_biotype = gene_lookup(chrom, pos)
    exonic = 'NA'

    klass = q['class']
    if locus_class == 'native':
        concern = 'suppressed'
    elif klass == 'backbone':
        concern = 'critical' if tier == 'called' else 'informational'
    elif klass in ('payload', 'payload_component'):
        if tier != 'called':
            concern = 'informational'
        elif locus_class == 'predicted_offtarget':
            concern = 'critical'
        elif locus_class == 'genomic_other':
            concern = 'high'
        elif locus_class == 'on_target':
            concern = 'informational'
        else:
            concern = 'medium'
    elif klass == 'homology_arm':
        concern = 'informational'
    else:  # user
        base_concern = q['concern'] or 'high'
        concern = base_concern if (tier == 'called' and locus_class != 'on_target') else 'informational'

    low_discrimination = q['low_discrimination']
    if low_discrimination and concern != 'suppressed':
        concern = 'informational'

    declared = q['declared_for_samples']
    declared_set = set(declared.split(',')) if declared else set()
    expected_for_sample = declared == '*' or SAMPLE_ID in declared_set
    foreign_payload = (klass in ('payload', 'payload_component', 'backbone', 'user')
                        and not expected_for_sample and locus_class != 'native')

    gt_alleles = re.findall(r'\d+', gt)
    est_copies = sum(1 for a in gt_alleles if a == '1') if gt_alleles else 'NA'

    local_depth = (ad_ref + ad_alt) if (ad_ref is not None and ad_alt is not None) else 'NA'
    supporting_fraction = (round(ad_alt / local_depth, 4)
                            if isinstance(local_depth, int) and local_depth > 0 else 'NA')

    notes = []
    if tier == 'trace' and is_hom_ref:
        notes.append("trace: GT=0/0 with AD_alt>0 — contamination/index-hopping signal, not filtered")
    elif tier == 'trace':
        notes.append("trace: alt AD below min_supporting_reads")
    if low_discrimination:
        notes.append("demoted to informational: query is low_discrimination "
                     "(largely genome-derived), so a call here is not evidence of integration")
    notes = '; '.join(notes)

    site_ctr += 1
    site_id = f"{SAMPLE_ID}_{site_ctr:04d}"
    sites.append({
        'site_id': site_id, 'sample_id': SAMPLE_ID, 'query_id': qid, 'query_name': q['name'],
        'class': klass, 'concern': concern, 'tier': tier,
        'locus_class': locus_class, 'chr': chrom, 'start': pos, 'end': pos + rec['alt_len'],
        'strand': '.', 'gene': gene, 'gene_biotype': gene_biotype, 'exonic': exonic,
        'junction_genomic': f"{chrom}:{pos}", 'junction_query': f"{hit['qstart']}-{hit['qend']}",
        'supporting_reads': ad_alt if ad_alt is not None else 'NA', 'local_depth': local_depth,
        'supporting_fraction': supporting_fraction, 'est_copies': est_copies,
        'hp_distribution': 'NA', 'concatemer': 'NA', 'concatemer_units': 'NA',
        'informative_bp': q['informative_bp'], 'identity_mean': round(hit['pident'], 2),
        'expected_for_sample': expected_for_sample, 'declared_for_samples': declared,
        'foreign_payload': foreign_payload,
        'shared_with_parent': 'NA', 'parent_supporting_reads': 'NA', 'parent_depth': 'NA',
        'n_samples_with_site': 'NA', 'asm_confirmed_hap': 'NA', 'notes': notes,
        'evidence_source': 'insertionome', 'record_id_source': rec['caller'],
    })

# The same physical insertion can be called in both the SV and the small-variant VCF
# (observed on real data: a 1131 bp payload present as 'sv' and 'small' records at one
# position). Collapse those so a single event is one site row and is counted once,
# keeping the strongest evidence and recording which sources saw it.
TIER_RANK = {'called': 2, 'trace': 1}
_by_event = {}
for s in sites:
    key = (s['query_id'], s['chr'], s['start'], s['end'])
    src = s['record_id_source']
    prev = _by_event.get(key)
    if prev is None:
        s['vcf_sources'] = {src}
        _by_event[key] = s
        continue
    prev['vcf_sources'].add(src)
    cur_ad = s['supporting_reads'] if isinstance(s['supporting_reads'], int) else -1
    prev_ad = prev['supporting_reads'] if isinstance(prev['supporting_reads'], int) else -1
    if (TIER_RANK.get(s['tier'], 0), cur_ad) > (TIER_RANK.get(prev['tier'], 0), prev_ad):
        s['vcf_sources'] = prev['vcf_sources']
        _by_event[key] = s
sites = sorted(_by_event.values(), key=lambda s: (s['chr'], s['start'], s['query_id']))
for i, s in enumerate(sites, start=1):
    s['site_id'] = f"{SAMPLE_ID}_{i:04d}"
    s['vcf_sources'] = ','.join(sorted(s['vcf_sources']))

SITE_COLS = [
    'site_id', 'sample_id', 'query_id', 'query_name', 'class', 'concern', 'tier',
    'locus_class', 'chr', 'start', 'end', 'strand', 'gene', 'gene_biotype', 'exonic',
    'junction_genomic', 'junction_query', 'supporting_reads', 'local_depth', 'supporting_fraction',
    'est_copies', 'hp_distribution', 'concatemer', 'concatemer_units',
    'informative_bp', 'identity_mean',
    'expected_for_sample', 'declared_for_samples', 'foreign_payload',
    'shared_with_parent', 'parent_supporting_reads', 'parent_depth', 'n_samples_with_site',
    'asm_confirmed_hap', 'notes', 'evidence_source', 'vcf_sources',
]

with open("~{sample_id}_exogenous_sites.tsv", 'w') as f:
    f.write('\t'.join(SITE_COLS) + '\n')
    for s in sites:
        f.write('\t'.join(str(s[c]) for c in SITE_COLS) + '\n')

with open("~{sample_id}_exogenous_sites.bed", 'w') as f:
    for s in sites:
        score = s['supporting_reads'] if isinstance(s['supporting_reads'], int) else 0
        f.write(f"{s['chr']}\t{s['start']-1}\t{s['end']}\t{s['site_id']}\t{score}\t.\n")

with open("~{sample_id}_exogenous_hits.tsv", 'w') as f:
    f.write("sample_id\tquery_id\tquery_name\trecord_id\tchr\tpos\talt_len\tcaller\t"
            "GT\tGQ\tAD_ref\tAD_alt\tFILTER\tSVTYPE\tengine\tpident\talnlen\tmismatch\t"
            "gapopen\tqstart\tqend\tbitscore\n")
    for hit in hit_rows:
        rec = records[hit['record_id']]
        q = manifest[hit['query_id']]
        f.write('\t'.join(str(v) for v in [
            SAMPLE_ID, hit['query_id'], q['name'], hit['record_id'], rec['chrom'], rec['pos'],
            rec['alt_len'], rec['caller'], rec['GT'], rec['GQ'], rec['AD_ref'], rec['AD_alt'],
            rec['FILTER'], rec['SVTYPE'], hit['engine'], round(hit['pident'], 2), hit['alnlen'],
            hit['mismatch'], hit['gapopen'], hit['qstart'], hit['qend'], round(hit['bitscore'], 1),
        ]) + '\n')

summary_counts = defaultdict(int)
for s in sites:
    summary_counts[(s['concern'], s['locus_class'], s['tier'])] += 1
n_called = sum(1 for s in sites if s['tier'] == 'called')
n_trace = sum(1 for s in sites if s['tier'] == 'trace')
trace_rate = round(n_trace / (n_called + n_trace), 4) if (n_called + n_trace) else 0.0

with open("~{sample_id}_exogenous_summary.tsv", 'w') as f:
    f.write("concern\tlocus_class\ttier\tcount\n")
    for (concern, locus_class, tier), count in sorted(summary_counts.items()):
        f.write(f"{concern}\t{locus_class}\t{tier}\t{count}\n")
    f.write(f"__meta__\ttrace_rate\tcalled={n_called}_trace={n_trace}\t{trace_rate}\n")

print(f"[search_insertionome_classify] {SAMPLE_ID}: {len(sites)} sites "
      f"({n_called} called, {n_trace} trace)", file=sys.stderr)
PYEOF
  >>>

  output {
    File exogenous_sites_tsv   = "~{sample_id}_exogenous_sites.tsv"
    File exogenous_hits_tsv    = "~{sample_id}_exogenous_hits.tsv"
    File exogenous_sites_bed   = "~{sample_id}_exogenous_sites.bed"
    File exogenous_summary_tsv = "~{sample_id}_exogenous_summary.tsv"
  }

  runtime {
    docker: "~{runtime_attributes.container_registry}/pb_wdl_base@sha256:4b889a1f21a6a7fecf18820613cf610103966a93218de772caba126ab70a8e87"
    cpu: 2
    memory: "8 GiB"
    disk: disk_size + " GB"
    preemptible: runtime_attributes.preemptible_tries
    maxRetries: runtime_attributes.max_retries
    awsBatchRetryAttempts: runtime_attributes.max_retries  # !UnknownRuntimeKey
    zones: runtime_attributes.zones
  }
}

task build_fused_recruit_fasta {
  meta {
    description: "Concatenate this sample's parts query FASTA with the run-wide union query FASTA into the single query minimap2 recruits with. Deduplicated by record name, parts records winning, so create_parts_query_fasta's names (incl. HDR_template / WT_template) survive untouched."
  }

  parameter_meta {
    parts_query_fasta: "This sample's create_parts_query_fasta output; absent for samples with no expected_edit"
    union_query_fasta: "Run-wide union exogenous query FASTA from build_union_query_fasta"
  }

  input {
    File? parts_query_fasta
    File union_query_fasta
    String sample_id
    RuntimeAttributes runtime_attributes
  }

  command <<<
    set -euo pipefail

    python3 <<'PYEOF'
import sys

parts_path = "~{if defined(parts_query_fasta) then parts_query_fasta else ''}"
union_path = "~{union_query_fasta}"

def read_fasta(path):
    name, buf = None, []
    with open(path) as fh:
        for ln in fh:
            ln = ln.rstrip('\n')
            if ln.startswith('>'):
                if name is not None:
                    yield name, ''.join(buf)
                name, buf = ln[1:].split()[0], []
            else:
                buf.append(ln)
    if name is not None:
        yield name, ''.join(buf)

seen = {}
order = []
# Legacy parts first: on a name collision the on-target chain's record must win,
# because blastn_pass1 and everything after it key on these exact names.
for path in [p for p in (parts_path, union_path) if p]:
    for name, seq in read_fasta(path):
        if name in seen:
            continue
        seen[name] = seq
        order.append(name)

with open("~{sample_id}_fused_recruit_query.fasta", 'w') as out:
    for name in order:
        out.write(f">{name}\n{seen[name]}\n")

print(f"[build_fused_recruit_fasta] ~{sample_id}: {len(order)} query records", file=sys.stderr)
PYEOF
  >>>

  output {
    File fused_recruit_fasta = "~{sample_id}_fused_recruit_query.fasta"
  }

  runtime {
    docker: "~{runtime_attributes.container_registry}/pb_wdl_base@sha256:4b889a1f21a6a7fecf18820613cf610103966a93218de772caba126ab70a8e87"
    cpu: 1
    memory: "4 GiB"
    disk: "10 GB"
    preemptible: runtime_attributes.preemptible_tries
    maxRetries: runtime_attributes.max_retries
    awsBatchRetryAttempts: runtime_attributes.max_retries  # !UnknownRuntimeKey
    zones: runtime_attributes.zones
  }
}

task realign_recruited_reads {
  meta {
    description: "Realign the recruited read subset to the reference with minimap2 -x map-hifi to get each read's genomic anchor. Emits raw primary-alignment fields; CIGAR is decomposed downstream in anchor_and_classify, since this container has neither samtools nor python."
  }

  parameter_meta {
    recruited_reads_fasta: "Reads recruited by minimap2_align_reads (extract_reads output)"
    ref_fasta: "Reference genome FASTA"
    ref_fasta_index: "Reference genome FASTA index (.fai)"
  }

  input {
    File recruited_reads_fasta
    File ref_fasta
    File ref_fasta_index
    String sample_id
    Int threads = 8
    Int mem_gb = 32
    RuntimeAttributes runtime_attributes
  }

  Int disk_size = ceil(size(ref_fasta, "GB") * 2 + size(recruited_reads_fasta, "GB") * 4) + 20

  command <<<
    set -euxo pipefail

    # Primary alignments only (exclude 0x100 secondary and 0x800 supplementary via the
    # flag test below); unmapped reads are kept with chrom "*" so the classifier can
    # still call them locus_class=unplaced rather than silently dropping them.
    minimap2 -a -x map-hifi -t ~{threads} ~{ref_fasta} ~{recruited_reads_fasta} \
      | grep -v "^@" \
      | awk -F'\t' 'BEGIN{OFS="\t"; print "read_name","flag","chrom","pos","mapq","cigar"}
                    { f=$2;
                      secondary     = int(f/256)  % 2;
                      supplementary = int(f/2048) % 2;
                      if (secondary == 0 && supplementary == 0) print $1,f,$3,$4,$5,$6 }' \
      > ~{sample_id}_read_anchors_raw.tsv

    echo "Primary alignments: $(( $(wc -l < ~{sample_id}_read_anchors_raw.tsv) - 1 ))"
  >>>

  output {
    File read_anchors_raw_tsv = "~{sample_id}_read_anchors_raw.tsv"
  }

  runtime {
    docker: "quay.io/biocontainers/minimap2@sha256:fdc9ef8bfbd31bab59a61b2e90dd226647deed971556175a4cd004f0bcdc7608"
    cpu: threads
    memory: "~{mem_gb} GB"
    disk: disk_size + " GB"
    preemptible: runtime_attributes.preemptible_tries
    maxRetries: runtime_attributes.max_retries
    awsBatchRetryAttempts: runtime_attributes.max_retries  # !UnknownRuntimeKey
    zones: runtime_attributes.zones
  }
}

task anchor_and_classify {
  meta {
    description: "Join exogenous query hits on the recruited reads to those reads' genomic anchors, partition the recruited set into on-target reads (which continue into the existing normalize_read_orientation chain) and everything else, then cluster the remainder into integration sites and classify them. Emits the same site schema as search_insertionome_classify, tagged evidence_source=reads. Depth- and haplotype-derived columns are left NA here and filled in later, where the haplotagged BAM and mosdepth bins exist."
  }

  parameter_meta {
    exogenous_hits_tsv: "blastn_remap_parts output for the union query FASTA against the recruited reads (15-column tabular)"
    read_anchors_raw_tsv: "Primary-alignment fields from realign_recruited_reads"
    recruited_reads_fasta: "The recruited read subset, used to write the on-target partition"
    query_manifest_annotated_tsv: "Annotated query manifest from merge_self_homology"
    query_native_loci_bed: "Native genomic loci per query from merge_self_homology"
    query_informative_bed: "Informative subintervals per query, in query coordinates, from merge_self_homology"
    expected_edit_jsons: "Every expected_edit JSON in the run, used to classify a site's locus as on_target"
    own_edit_json: "This sample's own expected_edit JSON, if it has one. Only its targets partition reads into the on-target set: a read carrying another clone's payload at that clone's locus must reach exogenous classification, since that is the cross-contamination / label-swap signal. Absent for parentals, whose on-target partition is therefore empty."
    offtarget_bed: "This sample's GuideScan2-predicted off-target BED, if available"
    ensembl_gff: "Ensembl GFF3 for gene/biotype annotation; when omitted gene/gene_biotype are NA"
    on_target_window_bp: "Window (bp) around a target within which an anchor is on_target, both for locus classing and for the read partition"
    offtarget_window_bp: "An anchor within this many bp of an offtarget_bed interval is locus_class=predicted_offtarget"
    site_merge_bp: "Anchored reads whose breakpoints fall within this distance are merged into one site"
    min_supporting_reads: "Minimum supporting reads for a site to be tiered 'called' rather than 'trace'"
    min_hit_bp: "Minimum alignment length (bp) for a hit to be retained"
    min_informative_bp: "Minimum overlap (bp) between a hit's query span and that query's informative subintervals"
    min_junction_ins_bp: "An insertion this long or longer inside a read's own alignment is taken as the junction position, instead of the clipped anchor end. Without this, a cassette carried entirely within one alignment (no soft clip) puts the breakpoint at the alignment end, kilobases away and varying per read, which fragments one integration into single-read clusters."
    anchor_min_mapq: "Anchors below this MAPQ are treated as unplaced rather than trusted for locus classing"
    min_anchor_bp: "Minimum contiguous genomic sequence (aligned read bp) a read must carry for its anchor to localize an integration. A read whose genomic portion is shorter than this cannot place the exogenous material it carries, whatever its MAPQ, so it is treated as unplaced."
  }

  input {
    File exogenous_hits_tsv
    File read_anchors_raw_tsv
    File recruited_reads_fasta
    File query_manifest_annotated_tsv
    File query_native_loci_bed
    File query_informative_bed
    Array[File] expected_edit_jsons = []
    File? own_edit_json
    File? offtarget_bed
    File? ensembl_gff
    String sample_id
    Int on_target_window_bp = 10000
    Int offtarget_window_bp = 1000
    Int site_merge_bp = 100
    Int min_supporting_reads = 2
    Int min_hit_bp = 150
    Int min_informative_bp = 100
    Int min_junction_ins_bp = 50
    Int anchor_min_mapq = 20
    Int min_anchor_bp = 500
    RuntimeAttributes runtime_attributes
  }

  Int disk_size = ceil(size(ensembl_gff, "GB") + size(recruited_reads_fasta, "GB") * 3) + 20

  command <<<
    set -euo pipefail

    python3 <<'PYEOF'
import bisect
import gzip
import json
import re
import sys
from collections import defaultdict

SAMPLE_ID = "~{sample_id}"
ON_TARGET_WINDOW_BP = ~{on_target_window_bp}
OFFTARGET_WINDOW_BP = ~{offtarget_window_bp}
SITE_MERGE_BP = ~{site_merge_bp}
MIN_SUPPORTING_READS = ~{min_supporting_reads}
MIN_HIT_BP = ~{min_hit_bp}
MIN_INFORMATIVE_BP = ~{min_informative_bp}
MIN_JUNCTION_INS_BP = ~{min_junction_ins_bp}
ANCHOR_MIN_MAPQ = ~{anchor_min_mapq}
MIN_ANCHOR_BP = ~{min_anchor_bp}
NATIVE_SLOP_BP = 100

edit_json_paths = [p for p in """~{sep="\n" expected_edit_jsons}""".splitlines() if p.strip()]
own_edit_json_path = "~{if defined(own_edit_json) then own_edit_json else ''}"
offtarget_bed_path = "~{if defined(offtarget_bed) then offtarget_bed else ''}"
ensembl_gff_path = "~{if defined(ensembl_gff) then ensembl_gff else ''}"

# ── 1. Anchors: decompose the CIGAR into reference span and clip structure ────
CIGAR_RE = re.compile(r'(\d+)([MIDNSHP=X])')

def parse_cigar(cigar):
    """Decompose a CIGAR.

    Returns (ref_span, left_clip, right_clip, aligned_query_bp, ins_bp,
    max_ins_bp, max_ins_ref_offset), where max_ins_* describe the single largest
    I operation: its length and its offset from the alignment start along the
    reference. minimap2 emits a read-internal cassette as one alignment carrying a
    large I rather than as a clipped pair, so that offset is the only place the
    junction can be read from.
    """
    ops = CIGAR_RE.findall(cigar) if cigar and cigar != '*' else []
    ref_span = sum(int(n) for n, op in ops if op in 'MDN=X')
    aligned_q = sum(int(n) for n, op in ops if op in 'MI=X')
    ins_bp = sum(int(n) for n, op in ops if op == 'I')
    max_ins_bp = 0
    max_ins_ref_offset = 0
    ref_offset = 0
    for n, op in ops:
        n = int(n)
        if op == 'I':
            if n > max_ins_bp:
                max_ins_bp = n
                max_ins_ref_offset = ref_offset
        elif op in 'MDN=X':
            ref_offset += n
    lead = [(int(n), op) for n, op in ops[:1]]
    tail = [(int(n), op) for n, op in ops[-1:]]
    left_clip = lead[0][0] if lead and lead[0][1] in 'SH' else 0
    right_clip = tail[0][0] if tail and tail[0][1] in 'SH' else 0
    return (ref_span, left_clip, right_clip, aligned_q, ins_bp,
            max_ins_bp, max_ins_ref_offset)

anchors = {}
with open("~{read_anchors_raw_tsv}") as fh:
    fh.readline()
    for ln in fh:
        if not ln.strip():
            continue
        f = ln.rstrip('\n').split('\t')
        if len(f) < 6:
            continue
        read_name, flag, chrom, pos, mapq, cigar = f[0], int(f[1]), f[2], int(f[3]), int(f[4]), f[5]
        # A read appears at most once here (primary alignments only); if minimap2
        # emitted no primary line for it the read is simply absent and is treated
        # as unplaced below.
        (ref_span, lclip, rclip, aligned_q, ins_bp,
         max_ins_bp, max_ins_ref_offset) = parse_cigar(cigar)
        mapped = chrom != '*' and (flag % 8) // 4 == 0
        anchors[read_name] = {
            'chrom': chrom if mapped else '*',
            'start': pos if mapped else 0,
            'end': (pos + ref_span - 1) if mapped else 0,
            'strand': '-' if (flag // 16) % 2 == 1 else '+',
            'mapq': mapq if mapped else 0,
            'anchor_bp': aligned_q,
            'left_clip': lclip,
            'right_clip': rclip,
            'ins_bp': ins_bp,
            'max_ins_bp': max_ins_bp,
            'max_ins_pos': (pos + max_ins_ref_offset) if mapped else 0,
            'mapped': mapped,
        }

def anchor_is_trusted(a):
    """An anchor localizes the exogenous material only with enough genomic sequence
    behind it. MAPQ alone is not enough: a 40 bp genomic tail can map uniquely and
    still not distinguish this locus from the read being a chimera."""
    return (a is not None and a['mapped'] and a['mapq'] >= ANCHOR_MIN_MAPQ
            and (a['anchor_bp'] - a['ins_bp']) >= MIN_ANCHOR_BP)

# ── 2. Query manifest, native loci, informative intervals ────────────────────
manifest = {}
with open("~{query_manifest_annotated_tsv}") as fh:
    header = fh.readline().rstrip('\n').split('\t')
    hidx = {c: i for i, c in enumerate(header)}
    for ln in fh:
        if not ln.strip():
            continue
        f = ln.rstrip('\n').split('\t')
        manifest[f[hidx['query_id']]] = {
            'name': f[hidx['name']], 'class': f[hidx['class']], 'concern': f[hidx['concern']],
            'engine': f[hidx['engine']],
            'declared_for_samples': f[hidx['declared_for_samples']],
            'informative_bp': f[hidx['informative_bp']],
            'low_discrimination': f[hidx['low_discrimination']].strip().lower() == 'true',
        }

native_loci = defaultdict(list)
with open("~{query_native_loci_bed}") as fh:
    fh.readline()
    for ln in fh:
        if not ln.strip():
            continue
        qid, chrom, s, e, _ident = ln.rstrip('\n').split('\t')
        native_loci[qid].append((chrom, int(s), int(e)))

def is_native(qid, chrom, start, end):
    """True when the read's anchor span overlaps a native locus of this query."""
    for c, s, e in native_loci.get(qid, []):
        if c == chrom and start <= (e + NATIVE_SLOP_BP) and end >= (s - NATIVE_SLOP_BP):
            return True
    return False

informative = defaultdict(list)
with open("~{query_informative_bed}") as fh:
    fh.readline()
    for ln in fh:
        if not ln.strip():
            continue
        qid, s, e = ln.rstrip('\n').split('\t')
        informative[qid].append((int(s), int(e)))

def informative_overlap(qid, qstart, qend):
    """bp of a hit's query span that falls in that query's informative subintervals."""
    lo, hi = min(qstart, qend), max(qstart, qend)
    return sum(max(0, min(hi, e) - max(lo, s)) for s, e in informative.get(qid, []))

# ── 3. On-target windows and predicted off-target intervals ──────────────────
# Two window lists:
#   - every target in the run, for locus classing, so a site is labelled on_target
#     whichever clone's locus it sits at;
#   - this sample's own targets, for the read partition. A read anchored at another
#     clone's target locus is not this sample's on-target material, and routing it
#     into the on-target chain would erase the cross-contamination / label-swap
#     signal the search exists to find.
def read_target_windows(paths):
    windows = []
    for path in paths:
        with open(path) as fh:
            data = json.load(fh)
        for edit in data.get('edits', []):
            t = edit.get('target', {})
            chrom = t.get('chr')
            if not chrom:
                continue
            lo = max(1, int(t.get('start', 0)) - ON_TARGET_WINDOW_BP)
            hi = int(t.get('end', 0)) + ON_TARGET_WINDOW_BP
            windows.append((chrom, lo, hi, t.get('symbol', '')))
    return windows

on_target_windows = read_target_windows(edit_json_paths)
own_target_windows = read_target_windows([own_edit_json_path] if own_edit_json_path else [])

def window_hit(windows, chrom, start, end):
    for c, lo, hi, symbol in windows:
        if c == chrom and start <= hi and end >= lo:
            return symbol
    return None

def on_target_hit(chrom, start, end):
    return window_hit(on_target_windows, chrom, start, end)

def own_target_hit(chrom, start, end):
    return window_hit(own_target_windows, chrom, start, end)

offtarget_intervals = defaultdict(list)
if offtarget_bed_path:
    with open(offtarget_bed_path) as fh:
        for ln in fh:
            if not ln.strip() or ln.startswith('#'):
                continue
            f = ln.rstrip('\n').split('\t')
            if len(f) < 3:
                continue
            offtarget_intervals[f[0]].append((int(f[1]), int(f[2])))

def offtarget_hit(chrom, start, end):
    """True when the read's anchor span overlaps a predicted off-target interval.

    Span-based rather than junction-based: a read carrying an integration at a
    predicted off-target site can have its clipped junction thousands of bases from
    the cut, depending on which side the reference-matching portion falls.
    """
    for s, e in offtarget_intervals.get(chrom, []):
        if start <= (e + OFFTARGET_WINDOW_BP) and end >= (s - OFFTARGET_WINDOW_BP):
            return True
    return False

# ── 4. Optional gene annotation (whole-gene span overlap; exon level not computed) ──
genes_by_chrom = defaultdict(list)
if ensembl_gff_path:
    with open(ensembl_gff_path, 'rb') as fh:
        is_gzipped = fh.read(2) == b'\x1f\x8b'
    opener = gzip.open if is_gzipped else open
    with opener(ensembl_gff_path, 'rt') as fh:
        for ln in fh:
            if not ln.strip() or ln.startswith('#'):
                continue
            f = ln.rstrip('\n').split('\t')
            if len(f) < 9 or f[2] != 'gene':
                continue
            name_m = re.search(r'(?:gene_name|Name)=([^;]+)', f[8])
            biotype_m = re.search(r'(?:gene_biotype|biotype)=([^;]+)', f[8])
            genes_by_chrom[f[0]].append((int(f[3]), int(f[4]),
                                         name_m.group(1) if name_m else '.',
                                         biotype_m.group(1) if biotype_m else '.'))
    for chrom in genes_by_chrom:
        genes_by_chrom[chrom].sort()

gene_starts_by_chrom = {c: [g[0] for g in genes] for c, genes in genes_by_chrom.items()}

def gene_lookup(chrom, pos):
    genes = genes_by_chrom.get(chrom)
    if not genes:
        return '.', '.'
    i = bisect.bisect_right(gene_starts_by_chrom[chrom], pos) - 1
    for j in range(i, max(-1, i - 20), -1):
        if j < 0:
            break
        s, e, name, biotype = genes[j]
        if s <= pos <= e:
            return name, biotype
    return '.', '.'

# ── 5. Hits: blastn_remap_parts 15-column tabular, query vs recruited reads ──
# qseqid qlen qstart qend sseqid slen sstart send nident mismatch gapopen gaps length sstrand bitscore
hits_by_read_query = defaultdict(list)
n_hits_total = n_hits_kept = 0

with open("~{exogenous_hits_tsv}") as fh:
    for ln in fh:
        if not ln.strip():
            continue
        f = ln.rstrip('\n').split('\t')
        if len(f) < 15:
            continue
        n_hits_total += 1
        qid, qlen, qstart, qend = f[0], int(f[1]), int(f[2]), int(f[3])
        read_name = f[4]
        sstart, send = int(f[6]), int(f[7])
        nident, mismatch, gapopen = int(f[8]), int(f[9]), int(f[10])
        alnlen, sstrand, bitscore = int(f[12]), f[13], float(f[14])

        q = manifest.get(qid)
        if q is None:
            continue  # a design-part record from the fused query; the on-target chain owns it

        # Only long queries reach this path: the recruitment and search FASTAs are the
        # long tier alone, since blastn at word_size 32 cannot seed a sub-150bp query
        # and minimap2 cannot recruit one. Short queries are covered by the
        # insertionome path only.
        if alnlen < MIN_HIT_BP:
            continue
        if informative_overlap(qid, qstart, qend) < MIN_INFORMATIVE_BP:
            continue

        n_hits_kept += 1
        hits_by_read_query[(read_name, qid)].append({
            'qstart': qstart, 'qend': qend, 'sstart': sstart, 'send': send,
            'alnlen': alnlen, 'pident': round(100.0 * nident / alnlen, 2) if alnlen else 0.0,
            'mismatch': mismatch, 'gapopen': gapopen, 'sstrand': sstrand,
            'bitscore': bitscore, 'engine': q['engine'],
        })

# ── 6. Partition the recruited set ────────────────────────────────────────────
# A read is on-target if its own genomic anchor lands in a window around one of THIS
# sample's targets. Reads with no trusted anchor stay out of the on-target partition:
# they cannot be shown to come from the target locus, so folding them in would absorb
# off-target integrations into the on-target categories.
# With no own_edit_json the partition is empty and every recruited read is classified
# as exogenous, which is the right answer for a parental sample.
recruited_read_names = []
with open("~{recruited_reads_fasta}") as fh:
    for ln in fh:
        if ln.startswith('>'):
            recruited_read_names.append(ln[1:].split()[0])

on_target_reads = set()
for read_name in recruited_read_names:
    a = anchors.get(read_name)
    if anchor_is_trusted(a) and own_target_hit(a['chrom'], a['start'], a['end']) is not None:
        on_target_reads.add(read_name)

with open("~{sample_id}_on_target_read_names.txt", 'w') as f:
    for read_name in recruited_read_names:
        if read_name in on_target_reads:
            f.write(read_name + '\n')

def write_partition(path, keep):
    kept = 0
    with open("~{recruited_reads_fasta}") as fh, open(path, 'w') as out:
        emit = False
        for ln in fh:
            if ln.startswith('>'):
                emit = (ln[1:].split()[0] in keep)
                kept += 1 if emit else 0
            if emit:
                out.write(ln)
    return kept

n_on_target = write_partition("~{sample_id}_on_target_reads.fasta", on_target_reads)

# FASTQ twin of the partition, with synthetic Q40, for the consumers that want FASTQ
# (matching what extract_reads emits for the unpartitioned set).
with open("~{sample_id}_on_target_reads.fasta") as fh, \
     gzip.open("~{sample_id}_on_target_reads.fastq.gz", 'wt') as out:
    name, buf = None, []
    for ln in fh:
        ln = ln.rstrip('\n')
        if ln.startswith('>'):
            if name is not None:
                seq = ''.join(buf)
                out.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")
            name, buf = ln[1:], []
        else:
            buf.append(ln)
    if name is not None:
        seq = ''.join(buf)
        out.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")

# ── 7. Cluster the non-on-target hits into sites ──────────────────────────────
CLASS_CONCERN_DEFAULT = {'payload': 'high', 'payload_component': 'high', 'backbone': 'critical'}

# (query_id, chrom) -> list of per-read observations, sorted by breakpoint
obs_by_query_chrom = defaultdict(list)
hit_rows = []

for (read_name, qid), hits in hits_by_read_query.items():
    a = anchors.get(read_name)
    trusted = anchor_is_trusted(a)
    if read_name in on_target_reads:
        # Still recorded in the hits drill-down, but the on-target chain owns these reads.
        for h in hits:
            hit_rows.append((read_name, qid, 'on_target_partition', a, h))
        continue

    if trusted:
        chrom = a['chrom']
        # The junction is the boundary between reference sequence and the exogenous
        # material on the same read. A cassette short enough to sit inside one
        # alignment appears as a large I operation with no soft clip, so when that
        # insertion dominates the clips its reference position is the junction;
        # otherwise the material runs off one end of the read and the clipped anchor
        # end is.
        if (a['max_ins_bp'] >= MIN_JUNCTION_INS_BP
                and a['max_ins_bp'] > a['left_clip']
                and a['max_ins_bp'] > a['right_clip']):
            breakpoint = a['max_ins_pos']
        else:
            breakpoint = a['end'] if a['right_clip'] >= a['left_clip'] else a['start']
    else:
        chrom = '*'
        breakpoint = 0

    best = max(hits, key=lambda h: h['bitscore'])
    # Head-to-tail / head-to-head repeats of one query on one read: count hits whose
    # spans along the READ do not overlap. Tandem copies share a query span and are
    # distinguished only by where they sit on the read, so this cannot use qstart/qend.
    spans = sorted((min(h['sstart'], h['send']), max(h['sstart'], h['send'])) for h in hits)
    units, last_end = 0, -1
    for s, e in spans:
        if s > last_end:
            units += 1
            last_end = e
        else:
            last_end = max(last_end, e)

    obs_by_query_chrom[(qid, chrom)].append({
        'read_name': read_name, 'breakpoint': breakpoint, 'trusted': trusted,
        'anchor': a, 'best': best, 'units': units, 'n_hits': len(hits),
    })
    for h in hits:
        hit_rows.append((read_name, qid, 'exogenous', a, h))

sites = []
for (qid, chrom), obs in sorted(obs_by_query_chrom.items()):
    obs.sort(key=lambda o: o['breakpoint'])
    clusters = []
    for o in obs:
        if clusters and (o['breakpoint'] - clusters[-1][-1]['breakpoint']) <= SITE_MERGE_BP:
            clusters[-1].append(o)
        else:
            clusters.append([o])

    q = manifest[qid]
    klass = q['class']

    for cluster in clusters:
        supporting = len(cluster)
        trusted_anchor = any(o['trusted'] for o in cluster)
        starts = [o['anchor']['start'] for o in cluster if o['trusted']]
        ends = [o['anchor']['end'] for o in cluster if o['trusted']]
        bp_positions = [o['breakpoint'] for o in cluster if o['trusted']]
        site_start = min(starts) if starts else 0
        site_end = max(ends) if ends else 0
        junction = min(bp_positions) if bp_positions else 0

        if not trusted_anchor:
            locus_class = 'unplaced'
        elif on_target_hit(chrom, site_start, site_end) is not None:
            locus_class = 'on_target'
        elif offtarget_hit(chrom, site_start, site_end):
            locus_class = 'predicted_offtarget'
        elif is_native(qid, chrom, site_start, site_end):
            locus_class = 'native'
        else:
            locus_class = 'genomic_other'

        tier = 'called' if supporting >= MIN_SUPPORTING_READS else 'trace'

        gene, gene_biotype = ('.', '.')
        if locus_class == 'genomic_other':
            gene, gene_biotype = gene_lookup(chrom, junction)

        if locus_class == 'native':
            concern = 'suppressed'
        elif klass == 'homology_arm':
            concern = 'informational'
        elif tier != 'called':
            concern = 'informational'
        elif klass == 'backbone':
            concern = 'critical'
        elif klass in ('payload', 'payload_component'):
            if locus_class == 'predicted_offtarget':
                concern = 'critical'
            elif locus_class == 'genomic_other':
                concern = 'high'
            elif locus_class == 'unplaced':
                concern = 'medium'
            else:
                concern = 'informational'
        else:  # user
            concern = (q['concern'] or 'high') if locus_class != 'on_target' else 'informational'

        low_discrimination = q['low_discrimination']
        if low_discrimination and concern != 'suppressed':
            concern = 'informational'

        declared = q['declared_for_samples']
        declared_set = set(declared.split(',')) if declared else set()
        expected_for_sample = declared == '*' or SAMPLE_ID in declared_set
        foreign_payload = (klass in ('payload', 'payload_component', 'backbone', 'user')
                           and not expected_for_sample and locus_class != 'native')

        max_units = max(o['units'] for o in cluster)
        identity_mean = round(sum(o['best']['pident'] for o in cluster) / supporting, 2)
        strands = {o['anchor']['strand'] for o in cluster if o['trusted']}

        notes = []
        if locus_class == 'unplaced':
            notes.append('no trusted genomic anchor: unanchored or episomal material, '
                         'or a read whose genomic portion is below min_anchor_bp '
                         'or anchored below anchor_min_mapq')
        elif tier == 'trace':
            notes.append('trace: supporting reads below min_supporting_reads')
        if low_discrimination:
            notes.append('demoted to informational: query is low_discrimination '
                         '(largely genome-derived), so a call here is not evidence of integration')
        notes = '; '.join(notes)

        sites.append({
            'sample_id': SAMPLE_ID, 'query_id': qid, 'query_name': q['name'],
            'class': klass, 'concern': concern, 'tier': tier,
            'locus_class': locus_class, 'chr': chrom, 'start': site_start, 'end': site_end,
            'strand': strands.pop() if len(strands) == 1 else '.',
            'gene': gene, 'gene_biotype': gene_biotype, 'exonic': 'NA',
            'junction_genomic': f"{chrom}:{junction}" if trusted_anchor else 'NA',
            'junction_query': f"{cluster[0]['best']['qstart']}-{cluster[0]['best']['qend']}",
            'supporting_reads': supporting,
            'local_depth': 'NA', 'supporting_fraction': 'NA', 'est_copies': 'NA',
            'hp_distribution': 'NA',
            'concatemer': 'true' if max_units > 1 else 'false',
            'concatemer_units': max_units if max_units > 1 else 'NA',
            'informative_bp': q['informative_bp'], 'identity_mean': identity_mean,
            'expected_for_sample': expected_for_sample, 'declared_for_samples': declared,
            'foreign_payload': foreign_payload,
            'shared_with_parent': 'NA', 'parent_supporting_reads': 'NA', 'parent_depth': 'NA',
            'n_samples_with_site': 'NA', 'asm_confirmed_hap': 'NA', 'notes': notes,
            'evidence_source': 'reads', 'vcf_sources': 'NA',
            'supporting_read_names': ','.join(o['read_name'] for o in cluster),
        })

sites.sort(key=lambda s: (s['chr'], s['start'], s['query_id']))
for i, s in enumerate(sites, start=1):
    s['site_id'] = f"{SAMPLE_ID}_r{i:04d}"

SITE_COLS = [
    'site_id', 'sample_id', 'query_id', 'query_name', 'class', 'concern', 'tier',
    'locus_class', 'chr', 'start', 'end', 'strand', 'gene', 'gene_biotype', 'exonic',
    'junction_genomic', 'junction_query', 'supporting_reads', 'local_depth', 'supporting_fraction',
    'est_copies', 'hp_distribution', 'concatemer', 'concatemer_units',
    'informative_bp', 'identity_mean',
    'expected_for_sample', 'declared_for_samples', 'foreign_payload',
    'shared_with_parent', 'parent_supporting_reads', 'parent_depth', 'n_samples_with_site',
    'asm_confirmed_hap', 'notes', 'evidence_source', 'vcf_sources',
]

with open("~{sample_id}_exogenous_reads_sites.tsv", 'w') as f:
    f.write('\t'.join(SITE_COLS) + '\n')
    for s in sites:
        f.write('\t'.join(str(s[c]) for c in SITE_COLS) + '\n')

with open("~{sample_id}_exogenous_reads_sites.bed", 'w') as f:
    for s in sites:
        if s['chr'] == '*':
            continue
        f.write(f"{s['chr']}\t{max(0, s['start']-1)}\t{s['end']}\t{s['site_id']}\t{s['supporting_reads']}\t{s['strand']}\n")

# Read names per site, so the supporting reads can be pulled for manual inspection.
with open("~{sample_id}_exogenous_reads_site_members.tsv", 'w') as f:
    f.write("site_id\tread_name\n")
    for s in sites:
        for read_name in s['supporting_read_names'].split(','):
            if read_name:
                f.write(f"{s['site_id']}\t{read_name}\n")

with open("~{sample_id}_exogenous_reads_hits.tsv", 'w') as f:
    f.write("sample_id\tread_name\tquery_id\tquery_name\tpartition\tanchor_chr\tanchor_start\t"
            "anchor_end\tanchor_strand\tanchor_mapq\tleft_clip\tright_clip\tins_bp\tengine\t"
            "pident\talnlen\tmismatch\tgapopen\tqstart\tqend\tsstart\tsend\tsstrand\tbitscore\n")
    for read_name, qid, partition, a, h in hit_rows:
        q = manifest[qid]
        f.write('\t'.join(str(v) for v in [
            SAMPLE_ID, read_name, qid, q['name'], partition,
            a['chrom'] if a else 'NA', a['start'] if a else 'NA', a['end'] if a else 'NA',
            a['strand'] if a else 'NA', a['mapq'] if a else 'NA',
            a['left_clip'] if a else 'NA', a['right_clip'] if a else 'NA',
            a['ins_bp'] if a else 'NA',
            h['engine'], h['pident'], h['alnlen'], h['mismatch'], h['gapopen'],
            h['qstart'], h['qend'], h['sstart'], h['send'], h['sstrand'], round(h['bitscore'], 1),
        ]) + '\n')

summary_counts = defaultdict(int)
for s in sites:
    summary_counts[(s['concern'], s['locus_class'], s['tier'])] += 1
n_called = sum(1 for s in sites if s['tier'] == 'called')
n_trace = sum(1 for s in sites if s['tier'] == 'trace')
trace_rate = round(n_trace / (n_called + n_trace), 4) if (n_called + n_trace) else 0.0

with open("~{sample_id}_exogenous_reads_summary.tsv", 'w') as f:
    f.write("concern\tlocus_class\ttier\tcount\n")
    for (concern, locus_class, tier), count in sorted(summary_counts.items()):
        f.write(f"{concern}\t{locus_class}\t{tier}\t{count}\n")
    f.write(f"__meta__\ttrace_rate\tcalled={n_called}_trace={n_trace}\t{trace_rate}\n")
    f.write(f"__meta__\tpartition\trecruited={len(recruited_read_names)}_on_target={n_on_target}\t"
            f"{len(recruited_read_names) - n_on_target}\n")

print(f"[anchor_and_classify] {SAMPLE_ID}: {len(recruited_read_names)} recruited reads, "
      f"{n_on_target} on-target, {n_hits_kept}/{n_hits_total} hits kept, {len(sites)} sites "
      f"({n_called} called, {n_trace} trace)", file=sys.stderr)
PYEOF
  >>>

  output {
    File on_target_reads_fasta      = "~{sample_id}_on_target_reads.fasta"
    File on_target_reads_fastq      = "~{sample_id}_on_target_reads.fastq.gz"
    File on_target_read_names       = "~{sample_id}_on_target_read_names.txt"
    File reads_sites_tsv            = "~{sample_id}_exogenous_reads_sites.tsv"
    File reads_sites_bed            = "~{sample_id}_exogenous_reads_sites.bed"
    File reads_site_members_tsv     = "~{sample_id}_exogenous_reads_site_members.tsv"
    File reads_hits_tsv             = "~{sample_id}_exogenous_reads_hits.tsv"
    File reads_summary_tsv          = "~{sample_id}_exogenous_reads_summary.tsv"
  }

  runtime {
    docker: "~{runtime_attributes.container_registry}/pb_wdl_base@sha256:4b889a1f21a6a7fecf18820613cf610103966a93218de772caba126ab70a8e87"
    cpu: 2
    memory: "16 GiB"
    disk: disk_size + " GB"
    preemptible: runtime_attributes.preemptible_tries
    maxRetries: runtime_attributes.max_retries
    awsBatchRetryAttempts: runtime_attributes.max_retries  # !UnknownRuntimeKey
    zones: runtime_attributes.zones
  }
}

workflow exogenous_search {
  meta {
    description: "Search the insertionome for exogenous sequence: per sample, build an insertionome FASTA from the (pre-parent-filter) phased SV and small-variant VCFs and blastn the run-wide union query set against it. Consumes the query set built by exogenous_query_build. Cross-sample comparison is not implemented."
  }

  parameter_meta {
    sample_ids: "Sample identifiers, in the same order as phased_sv_vcf / phased_small_variant_vcf / offtarget_beds"
    phased_sv_vcf: "Per-sample phased SV VCF, pre-parent-filter, one per sample_ids entry"
    phased_small_variant_vcf: "Per-sample phased small-variant VCF, pre-parent-filter, one per sample_ids entry"
    offtarget_beds: "Per-sample GuideScan2 off-target BED, one per sample_ids entry; may be undefined per sample"
    expected_edit_jsons: "expected_edit JSONs for every sample that has one (pre-filtered by the caller — do not include undefined entries), used to build the on-target window list"
    query_long_fasta: "Long-tier union query FASTA from exogenous_query_build"
    query_short_fasta: "Short-tier union query FASTA from exogenous_query_build"
    query_manifest_annotated_tsv: "Annotated query manifest from exogenous_query_build"
    query_native_loci_bed: "Native genomic loci per query from exogenous_query_build"
    query_informative_bed: "Informative subintervals per query from exogenous_query_build"
    ensembl_gff: "Optional Ensembl GFF3 for gene annotation of genomic_other sites"
  }

  input {
    Array[String] sample_ids
    Array[File] phased_sv_vcf
    Array[File] phased_small_variant_vcf
    Array[File?] offtarget_beds = []

    Array[File] expected_edit_jsons = []
    File query_long_fasta
    File query_short_fasta
    File query_manifest_annotated_tsv
    File query_native_loci_bed
    File query_informative_bed
    File? ensembl_gff

    Int   min_query_bp = 25
    Int   short_max_mismatch = 2
    Int   min_hit_bp = 150
    Int   min_informative_bp = 100
    Float min_identity = 0.90
    Int   min_supporting_reads = 2
    Int   on_target_window_bp = 10000
    Int   offtarget_window_bp = 1000

    RuntimeAttributes runtime_attributes
  }

  scatter (i in range(length(sample_ids))) {
    call build_insertionome {
      input:
        phased_sv_vcf = phased_sv_vcf[i],
        phased_small_variant_vcf = phased_small_variant_vcf[i],
        sample_id = sample_ids[i],
        min_query_bp = min_query_bp,
        runtime_attributes = runtime_attributes,
    }

    call search_insertionome_blastn {
      input:
        query_long_fasta = query_long_fasta,
        query_short_fasta = query_short_fasta,
        insertionome_fasta = build_insertionome.insertionome_fasta,
        sample_id = sample_ids[i],
        min_identity = min_identity,
        runtime_attributes = runtime_attributes,
    }

    call search_insertionome_classify {
      input:
        insertionome_hits_tsv = search_insertionome_blastn.insertionome_hits_tsv,
        insertionome_fasta = build_insertionome.insertionome_fasta,
        query_manifest_annotated_tsv = query_manifest_annotated_tsv,
        query_native_loci_bed = query_native_loci_bed,
        query_informative_bed = query_informative_bed,
        expected_edit_jsons = expected_edit_jsons,
        offtarget_bed = if length(offtarget_beds) > i then offtarget_beds[i] else None,
        ensembl_gff = ensembl_gff,
        sample_id = sample_ids[i],
        on_target_window_bp = on_target_window_bp,
        offtarget_window_bp = offtarget_window_bp,
        min_supporting_reads = min_supporting_reads,
        min_hit_bp = min_hit_bp,
        min_informative_bp = min_informative_bp,
        short_max_mismatch = short_max_mismatch,
        runtime_attributes = runtime_attributes,
    }
  }

  output {
    Array[File] insertionome_fasta         = build_insertionome.insertionome_fasta
    Array[File] insertionome_stats_tsv     = build_insertionome.insertionome_stats_tsv
    Array[File] exogenous_sites_tsv        = search_insertionome_classify.exogenous_sites_tsv
    Array[File] exogenous_hits_tsv         = search_insertionome_classify.exogenous_hits_tsv
    Array[File] exogenous_sites_bed        = search_insertionome_classify.exogenous_sites_bed
    Array[File] exogenous_summary_tsv      = search_insertionome_classify.exogenous_summary_tsv
  }
}
