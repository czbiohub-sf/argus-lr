# Exogenous sequence search: design

Status: design, not yet implemented.
Scope: `workflows/family.wdl` + `workflows/edit-qc/exogenous_search.wdl` (new), the expected-edit
JSON schema, `scripts/process_input_config.py`, and the `hifi-wgs-editing-qc-report` submodule.

## 1. What this is for

Today the pipeline validates the *intended* edit at the *intended* locus. Everything it does is
anchored on `edits[].target`. Nothing in the pipeline asks the complementary question:

> Is any engineered sequence present anywhere it should not be?

That question is what a cell line has to answer before it becomes a reagent other people build on.
The concrete failure modes:

| Observation | Interpretation | Consequence for the line |
|---|---|---|
| Payload at a non-target locus | Off-target integration (Cas9-mediated or random), or a mislabeled sample | Line is not isogenic; disrupted gene may confound every downstream experiment |
| Plasmid backbone anywhere, including at the on-target junction | Whole-plasmid / concatemer integration rather than clean HDR | AmpR/ori carriage, silencing-prone locus, unusable for most distribution |
| Payload present with no genomic anchor | Uncleared episomal donor, or free plasmid carryover | Transient, will dilute with passage, but inflates apparent edit rate now |
| Payload declared for a *different* sample in the run | Label swap or cross-contamination at library prep | Every conclusion about both samples is suspect |
| Payload in the parental/WT control | Index hopping, chimeric reads, or genuine contamination | Sets the noise floor for all of the above |
| Homology arm at a non-target locus | Almost always a paralog or a segmental duplication | No action; must not be allowed to generate alerts |
| User-supplied sequence (ssODN, selection marker, vector, mycoplasma) | Depends entirely on what the user supplied | User-defined |

The design goal is to detect the first five without drowning the report in the sixth.

## 2. Core concepts

### 2.1 Sequence classes

Every query sequence carries a class. Class determines default concern and determines whether an
on-target hit is expected.

| Class | Default source | On-target hit is | Default concern when off-target |
|---|---|---|---|
| `payload` | `edits[].edit.payload` | expected, suppressed | high |
| `payload_component` | `edits[].edit.payload_components[]` | expected, suppressed | high |
| `backbone` | `edits[].edit.donor_context_before` / `donor_context_after` | **not** expected, reported | critical |
| `homology_arm` | `edits[].edit.left_ha` / `right_ha` | expected, suppressed | informational only |
| `user` | user-supplied FASTA or `exogenous_sequences[]` | reported | user-specified, default high |

`backbone` is the class that justifies the whole feature independently of off-target integration.
Backbone sequence at the intended locus means the donor integrated as a plasmid rather than as a
cassette, and no existing pipeline output surfaces that: `crispr_edit_qc` only searches for
left_HA / payload / right_HA, so a read carrying `left_HA – payload – right_HA – ori – AmpR` is
categorized `HDR` today.

`homology_arm` never escalates on its own. See §2.3.

### 2.2 Informative segments (the paralog problem, solved structurally)

Homology arms are genomic sequence by construction, so they hit the target locus and every paralog
and segmental duplication. Less obviously, **payloads are frequently part-genomic too**: human
promoters (EF1α, UBC), human codon-usage ORFs of human genes, human polyA signals, and N-terminal
tagging cassettes that re-encode the first exons of the target gene. Post-hoc filtering of
"suspicious" loci does not fix this, because the hit is real; it is the inference that is wrong.

So: before searching reads, align every query to GRCh38 and compute, per query, the set of maximal
subintervals ≥ `min_informative_bp` that have **no** genomic match. Call these the query's
*informative segments*.

- Search uses the **full** query (sensitivity, and the full hit is needed to reconstruct junctions).
- A site is **called** only if the supporting reads' hits overlap informative segments by
  ≥ `min_informative_bp`.
- Queries whose informative fraction falls below `min_informative_fraction` (default 0.20) are
  emitted with a `low_discrimination` warning into the query manifest and their sites are demoted
  to informational. A GFP payload is ~100% informative. A "humanized" cDNA payload may be ~0%, and
  the report must say so rather than silently reporting nothing or reporting everything.

**Both rules apply on both substrates.** The informative-segment requirement is not a read-path
detail: an insertion record whose ALT is a human promoter or a re-encoded exon matches a part-genomic
payload for exactly the same reason a read does, so an insertionome hit is also called only when it
overlaps informative segments by ≥ `min_informative_bp`. `is_native` (§2.4) does not substitute for
this, because it tests the insertion record's `POS` against the query's native loci rather than
testing the matched ALT sequence: a genuine non-reference insertion sitting at a novel position can
still be matched entirely through the query's genomic portion, and the locus test will call that
site placed and non-native.

`low_discrimination` likewise demotes a site's concern to informational on both substrates. It is a
property of the query against the reference, computed once at family level, so it is
depth-independent and available wherever a hit is scored.

This is also what makes `homology_arm` searchable at all: an HA's informative segments are usually
empty, which is exactly the right answer, and the query manifest records *why* the class produced
no calls plus how many paralogous loci it hit.

### 2.3 Anchoring: integration vs. carryover

A site is an **integration** only if a single read contains both:

1. ≥ `min_informative_bp` of exogenous informative sequence, and
2. ≥ `min_anchor_bp` (default 500) of contiguous genomic sequence that aligns to one locus at
   MAPQ ≥ `anchor_min_mapq` (default 20), contiguous with the exogenous span.

Both halves of (2) are enforced, and the length half is the one that matters most: MAPQ alone
passes a read carrying 40 bp of genomic tail, which maps uniquely and still cannot distinguish a
real junction from a chimeric molecule. The genomic length measured is the read's reference-aligned
bases excluding the insertion it carries, not the whole alignment.

Reads that satisfy (1) but not (2) are `unplaced`: episomal donor, free plasmid, or a concatemer
long enough to fill the read. That distinction matters biologically. Unplaced payload at high read
count in an early-passage clone is expected and clears; the same signal in a banked line is not.

Long HiFi reads are what make this tractable. A 15–20 kb read carrying a 2 kb cassette still has
6+ kb of unique genomic sequence on each side, so junction resolution is base-level and the
anchor's MAPQ is trustworthy.

### 2.4 Locus classes

| Locus class | Definition |
|---|---|
| `on_target` | anchor within `on_target_window_bp` (default 10 kb) of any `edits[].target` **in the run** |
| `predicted_offtarget` | anchor within `offtarget_window_bp` (default 1 kb) of an interval in that sample's `offtarget_bed` |
| `genomic_other` | anchor elsewhere; annotated with gene / exon overlap from `ensembl_gff` |
| `native` | hit falls entirely inside the query's own genomic match intervals (§2.2) |
| `unplaced` | no confident anchor (§2.3) |

`predicted_offtarget` is the highest-value class: payload captured at a GuideScan2-predicted site
is mechanistically coherent (Cas9 cut → NHEJ capture of donor), and cross-referencing the two
analyses is much stronger evidence than either alone. The existing off-target section only looks
for SNVs/SVs at those sites and will miss a clean cassette capture entirely.

### 2.5 Trace tier

Single-read support, or support below `min_supporting_fraction` (default 0.02) of local depth, is
labeled `trace` and separated in the report. In a multiplexed PacBio run, index hopping and
chimeric molecules produce exactly this signal, and the parental sample is where it shows up.
Reporting a one-read payload hit in a WT control as an integration is the single most likely way
this feature generates false alarms, so the tier is not optional and the report must not merge it
into the headline count.

The parental sample doubles as the empirical noise floor: its trace rate is the run's hopping rate,
and the report should say so numerically rather than asserting a threshold.

## 2.6 Short queries

Short sequences have caused mapping trouble in this pipeline before, and the exogenous use case
invites them: ssODNs (60–200 nt), loxP (34), FRT (34), attB/attP (~40), barcodes, epitope tags
(3×HA is 27 nt at the DNA level ×3). The design has to handle them explicitly or refuse them
explicitly.

**Short queries are an insertionome-only capability.** The read mapping path does not search them,
and this is a permanent decision rather than a deferral. Two independent reasons:

1. **minimap2 cannot be used below ~150 bp.** `map-hifi` seeding will not reliably place a 34mer,
   and `minimap2_align_reads` is tuned for kilobase parts, so a short query recruits nothing.
2. **The read path's refinement blastn cannot seed on them either.** It runs `-task blastn -word_size
   32`, so a query below `short_query_bp` cannot produce a hit even on reads some other query
   recruited. Dropping to `blastn-short` over a ~50 GB read set is not an option (§8).

So query length decides which substrate can see a sequence at all, and that decision is made once,
in the query manifest, not per-task:

| Query length | Substrate | Handling |
|---|---|---|
| < `min_query_bp` (default 25) | none | dropped: design-derived gets a warning and lands in the skipped TSV (§3.5); user-supplied is rejected at config time |
| `min_query_bp` – `short_query_bp` (default 150) | insertionome only | blastn against the per-sample insertionome (§7a); **not searched on the read path at all** |
| ≥ `short_query_bp` | insertionome + reads | minimap2 recruit → blastn refine, plus the insertionome path |

What makes short elements workable on the insertionome path is that they never have to map: an
insertion record is already localized to a genomic `POS` and already genotyped, so a 34 bp loxP only
has to be *present* in an ALT sequence whose position is known. Two guards apply there:

1. **Edit distance, not identity fraction.** At 34 bp, `identity ≥ 0.90` means "up to 3 mismatches",
   which at HiFi error rates is nearly unconstrained. Absolute mismatch counts are the only stable
   criterion at this length.
2. **Empirical specificity, not theoretical.** 4²⁰ ≫ 3 Gb suggests a 20mer is unique; real genomes
   say otherwise. `query_self_homology_short` counts each query's genomic occurrences, so reuse
   that count directly: a short query with more than `max_native_loci` (default 5) genome matches
   is demoted to `low_discrimination` and its sites become informational. This is the short-query
   substitute for the informative-fraction rule (§2.2), where fractions are meaningless.

The consequence has to be stated plainly and the report has to carry it: **if the insertionome does
not contain a short element, this pipeline cannot detect it.** Anything the callers did not resolve
into an insertion record is invisible for short queries, with no second path to fall back on:
episomal loxP-bearing donor, a tag on a concatemer longer than the caller resolves, support below
caller thresholds. That is a known limitation of the design, not a gap to be filled later.

A second limit, which the report must state rather than bury: **an ssODN whose exogenous content
is a handful of bases is not detectable by sequence search at any locus.** An ssODN is homology arm
plus a few edited bases; its informative content is the edit itself. If a user supplies one, the
query manifest reports `informative_bp` in the single digits and `low_discrimination`, and the
correct tool is variant calling at the candidate locus, not this feature. What *is* detectable is
an ssODN or oligo carrying a real exogenous element: a loxP, a tag, a barcode, a PAM-disrupting
insert. Below `short_query_bp` those are insertionome-only, and as user-supplied queries they are
rejected at config time (§3.5). §6.2's query-set panel makes the distinction
visible on the page.

## 3. Input surface

### 3.1 Schema semantics: what belongs in `expected_edit` and what does not

The first draft of this design put an `exogenous_sequences[]` array at the top level of the
expected-edit JSON. That was wrong, and the reason is worth stating because it determines the whole
input surface.

`expected_edit` describes **a design**: a target and a donor architecture. It is referenced
per-sample, but it is not a property of a sample. Two clones built from the same design point at
the same file. Put per-sample reagents in that file and you get one of two bad outcomes: either
near-duplicate JSONs that differ only in an oligo, or a field that is silently wrong for every
sample but one.

So the split is by **ownership**, not by convenience:

| Sequence | Belongs to | Where it goes |
|---|---|---|
| payload, payload components, homology arms | the design | already in `edits[].edit.*`, harvested automatically |
| donor backbone / plasmid context | the design | already in `donor_context_before` / `donor_context_after` |
| an ssODN used to make a specific edit | the design | already expressible as `left_ha` / `payload` / `right_ha`; see the caveat below |
| the ssODN *this clone* got, when clones differ | the sample | `Sample.exogenous_sequences_fasta` |
| Cas9 / selection-marker / helper plasmids | the transfection, i.e. the sample | `Sample.exogenous_sequences_fasta` |
| lab-wide donor or vector panel, mycoplasma, etc. | the run | `exogenous_query_fasta` workflow input |

**Net effect: v1 adds no new field to the edit schema.** Every design-intrinsic query is already
derivable from fields that exist today. This is the answer to "are you encoding sample-varying
sequences in a design document" — no, and the earlier draft's top-level array is removed.

To your case directly: two lines with the *same* target but *different* oligos are two different
designs. They should have two `expected_edit` files even though `target` is identical, and each
sample points at its own. If you would rather not fork the JSON, put the differing oligo on the
sample instead. Both work; the union query set (§3.4) searches every sample for every sequence
either way, so label-swap detection is unaffected by which you pick.

One optional schema addition is still worth making, and it is a hint, not a sequence:

```jsonc
"donor_form": { "enum": ["plasmid", "ssODN", "dsDNA", "AAV", "unknown"], "default": "unknown" }
```

on `edits[].edit`. It changes interpretation rather than detection: `plasmid` makes backbone
carriage the expected failure mode, `AAV` makes ITR carryover the thing to look for, `ssODN`
triggers the §2.6 caveat in the report automatically instead of relying on a reader noticing a low
informative fraction. Cheap to add, and it lets the report say the right thing without guessing.

`genbank_to_crispr_json.py` needs no required change. It could optionally set `donor_form` from the
Benchling construct type, and should keep populating `donor_context_*` as it does now, since that
is the sole source of backbone queries.

### 3.2 Sample struct: `workflows/humanwgs_structs.wdl`

```wdl
struct Sample {
  ...
  File? expected_edit
  File? exogenous_sequences_fasta   # NEW: sample-specific reagent sequences
  ...
}
```

Per-sample because the oligo case is sample-varying by nature: clone A got ssODN-1, clone B got
ssODN-2, and attributing a hit to the wrong oligo is itself the bug being hunted.

A plain FASTA cannot carry class and concern, so records may declare them in the header as
attributes, defaulting to `class=user concern=high`:

```
>loxP_5prime class=user concern=high description=Cre site in the selection cassette
ATAACTTCGTATAATGTATGCTATACGAAGTTAT
>pX330_backbone class=backbone concern=critical
GGATC...
```

`description` is free text and consumes the rest of the header line, so it must come last.
Unknown attributes are ignored with a warning. This keeps one file per sample rather than a FASTA
plus a metadata sidecar, and it is parsed once in `build_union_query_fasta`.

### 3.3 Workflow inputs: `workflows/family.wdl`

```wdl
Boolean exogenous_search              = true
File?   exogenous_query_fasta                 # family-wide extras (lab vector panel, mycoplasma, ...)
Int     exogenous_min_query_bp        = 25       # hard floor; shorter is rejected at config time
Int     exogenous_short_query_bp      = 150      # below this, insertionome substrate only (§2.6)
Int     exogenous_short_max_mismatch  = 2        # short-query match criterion, insertionome path
Int     exogenous_max_native_loci     = 5
Int     exogenous_min_hit_bp          = 150
Float   exogenous_min_identity        = 0.90
Int     exogenous_min_informative_bp  = 100
Float   exogenous_min_informative_fraction = 0.20
Int     exogenous_min_anchor_bp       = 500
Int     exogenous_anchor_min_mapq     = 20
Int     exogenous_min_supporting_reads = 2
Float   exogenous_min_supporting_fraction = 0.02
Int     exogenous_on_target_window_bp = 10000
Int     exogenous_offtarget_window_bp = 1000
Boolean exogenous_include_homology_arms = true    # informational-only; set false to drop entirely
Boolean exogenous_confirm_in_assembly = true
```

### 3.4 The union query set (this is the important wiring decision)

The query FASTA searched in **every** sample is the union over the whole run:

```
union = ⋃ over samples s of parts(s.expected_edit)
      ∪ ⋃ over samples s of s.exogenous_sequences_fasta
      ∪ exogenous_query_fasta
```

Consequences, all of them desired:

- The parental/WT sample gets searched for the children's payloads. It is the negative control and
  the noise-floor estimator, and today it is searched for nothing because `expected_edit` is unset.
- Label swaps become directly observable: each site row carries `declared_for_sample`, and a hit in
  sample A of a sequence declared only for sample B is flagged `foreign_payload`.
- Parent subtraction works, because the same query hit the same locus in both samples or it did not.

Search therefore runs for **all samples**, gated on `exogenous_search && union is non-empty`, not on
`defined(sample.expected_edit)`.

To extend swap detection beyond one run, users should keep a lab-wide donor panel FASTA and pass it
as `exogenous_query_fasta`. Recommend this in `prepare-edit-inputs`.

### 3.5 Staging (guardrail 3)

`scripts/process_input_config.py` must copy `exogenous_sequences_fasta` and `exogenous_query_fasta`
into `<work_dir>/inputs/` and rewrite the paths, the same as it does for `expected_edit`. Without
this, apptainer cannot bind-mount them and the run fails at task start. Add a FASTA sanity check
while staging: non-empty, parseable, unique record names, ACGTN only, and every record
≥ `exogenous_short_query_bp`, failing loudly at config time rather than mid-run. The message names
the short-query limitation of §2.6 explicitly rather than silently dropping the record: user-supplied
queries below `exogenous_short_query_bp` are not searchable on the read path and are not accepted.

This hard check is deliberately scoped to **user-supplied** FASTAs only (`Sample.exogenous_sequences_fasta`,
`exogenous_query_fasta`): a human curated that file, so a sequence too short to search is a mistake
worth surfacing before the run starts. **Design-derived** queries — `payload_components`,
`homology_arm`, and `donor_context_before`/`_after` harvested automatically from the
`expected_edit` JSON — are treated differently: GenBank-style annotations routinely include
sub-25bp features (linkers, protease sites, tag junctions) that are real and worth keeping in the
design record even though they are not independently searchable. `build_union_query_fasta` filters
design-derived queries below `short_query_bp` out of the search set with a warning rather than
failing the task, and lists them in `exogenous_query_skipped_tsv` (name, length, source) so the
report and the user can see what was excluded without the run aborting over an annotation
granularity choice.

## 4. Implementation

### 4.0 Fusing with the existing minimap2 step

Your instinct is right, and it is a bigger simplification than trimming a task or two.

`crispr_edit_qc` already does the genome-wide search. `minimap2_align_reads`
(`crispr_edit_tasks.wdl:164`) maps the parts query against `upstream.fasta_output`, which is the
**whole read set**, and its own description says "identify ALL reads containing edit parts".
`extract_reads` then pulls them, `blastn_remap_parts` refines to base level, and
`normalize_read_orientation` orients them. That is exactly the recruit-then-refine core the first
draft proposed to build from scratch.

There is a consequence worth naming on its own, because it is a live correctness issue rather than
a performance one. In `family.wdl` the call to `crispr_edit_qc` passes no `haplotagged_bam`, so
`filter_offtarget_reads` is skipped and the off-target exclusion never runs. Reads recruited from
an off-target integration therefore flow into `structural_grouping` and `categorize_reads` as if
they came from the target locus. Today they are being absorbed into the on-target result, most
likely as `misintegration`. So the anchoring work in §2.3 is not only what the new feature needs;
it is what the existing categorization needs to stop conflating two different events.

**Fused design:** one recruitment pass over the read set, feeding both analyses.

1. `create_parts_query_fasta` is generalized into `build_union_query_fasta` (§3.4) and emits both
   the union FASTA and the manifest. The design parts keep their existing record names, so
   `blastn_remap_parts` and everything downstream of it are unchanged.
2. `minimap2_align_reads` runs once per sample with the union query, recruiting reads for both the
   on-target analysis and the exogenous search. Its only change is the query it is given.
3. `blastn_remap_parts` (pass 1) is unchanged and now covers exogenous queries for free.
4. A new anchor-and-partition step splits the recruited reads by locus. On-target reads continue
   into the existing `normalize_read_orientation` → … → `categorize_reads` chain; everything else
   goes to exogenous classification.

The clip-prefilter from the first draft is **dropped**. It was an optimization for a read-set pass
this design no longer adds: the pass already exists, and the prefilter cannot be applied to it
without changing existing on-target results.

Anchors then come from realigning the recruited subset rather than a second full BAM pass. The
recruited set is thousands of reads, not millions, so `minimap2 -x map-hifi` against `ref_fasta`
takes minutes and yields anchor position, MAPQ, strand, and clip structure directly. That is
cheaper than a name-filtered scan of the haplotagged BAM and it removes the dependency on
`downstream.merged_haplotagged_bam`, which matters for wiring (see below). HP tags still require
the BAM, so haplotype assignment is looked up only for reads at called sites, a small set.

### 4.1 What the container boundaries force

You guessed that containers might force splits. They do, and they set the floor on task count:

| Tool | Container | Tasks that must live there |
|---|---|---|
| `minimap2` | `quay.io/biocontainers/minimap2@sha256:fdc9ef8…` | recruit, self-homology (long), anchor realign |
| `blastn` | `quay.io/biocontainers/blast@sha256:9dfc69f9…` | refine, self-homology (short), insertionome search |
| `python3` + `samtools` | `pb_wdl_base` | query build, classification, cross-sample compare |

The minimap2 container has neither samtools nor the python environment; the blast container has
neither minimap2 nor samtools. So no task can both align and classify, and the self-homology step
inherently needs both engines (§2.6 routes long queries to minimap2 and short ones to blastn),
which splits it in two. Three containers is the irreducible floor for the search core.

### 4.2 Revised task list

Seven tasks becomes **four new tasks and two modified existing ones**, all in
`workflows/edit-qc/exogenous_search.wdl` except where noted, following the `knock_knock.wdl` /
`loh.wdl` single-file layout, all taking `RuntimeAttributes` and following the existing
`awsBatchRetryAttempts` / `# !UnknownRuntimeKey` convention.

| # | Task | Container | Scope | Status |
|---|---|---|---|---|
| 1 | `build_union_query_fasta` | `pb_wdl_base` | family, once | **modified** from `create_parts_query_fasta` |
| 2a | `query_self_homology_long` | minimap2 | family, once | new |
| 2b | `query_self_homology_short` | blast | family, once | new |
| 3 | `minimap2_align_reads` | minimap2 | per sample | **modified**: union query, unchanged otherwise |
| — | `blastn_remap_parts` | blast | per sample | unchanged, reused as-is |
| 4 | `anchor_and_classify` | `pb_wdl_base` (+ a minimap2 realign task, or fold the realign into 3 by also emitting the recruited FASTA aligned to ref) | per sample | new |
| 5 | `compare_across_samples` | `pb_wdl_base` | family, after scatter | new |
| 6 | `confirm_in_assembly` | minimap2 | per sample, optional | new, v2 |

Tasks 2a and 2b can merge only if a container carrying both aligners is acceptable; not worth
introducing one for two short-lived family-level tasks.

### Task 1: `build_union_query_fasta` (family-level, called once)

Inputs: `Array[File?] expected_edit_jsons`, `Array[String] sample_ids`,
`Array[File?] per_sample_fastas`, `File? extra_fasta`, `Boolean include_homology_arms`.

Emits:

- `exogenous_query.fasta`, record names `{source_sample}__{edit_id}__{class}__{name}`, deduplicated
  by sequence (identical sequences declared for several samples collapse to one record whose
  manifest row lists every declaring sample). Design-part record names are preserved exactly as
  `create_parts_query_fasta` writes them today, so `blastn_remap_parts` and the whole on-target
  chain downstream of it need no change.
- `query_manifest.tsv`: `query_id, name, class, concern, length, engine, declared_for_samples,
  source, description`, where `engine` records which substrates can see the query per the §2.6
  length tiers: `minimap2` for queries at or above `short_query_bp` (insertionome + reads), and
  `insertionome_only` below it.
- Filters design-derived queries below `short_query_bp` out of the read-path query with a warning,
  listing them in `query_skipped.tsv` (`name, length, source, reason`) rather than failing the task
  (§3.5). User-supplied sequences below that length are already rejected at the config-time check in
  §3.5 and never reach this task.

Cheap; 2 cpu / 4 GB. Also parses FASTA header attributes (§3.2).

### Tasks 2a / 2b: `query_self_homology_long` / `query_self_homology_short`

Inputs: query FASTA, `ref_fasta`, `ref_fasta_index`, manifest.

Split by container (§4.1) and by query length (§2.6). 2a runs `minimap2 -x asm10 -c -N 200` for
queries above `short_query_bp`; 2b runs `blastn -task blastn-short` for the rest. A small merge in
task 1's container (or folded into task 4's classifier) combines them into:

- `query_native_loci.bed` (query_id, genomic interval, identity) — the paralog/native map.
- `query_informative.bed` (query_id, informative subintervals in query coordinates); empty for
  short queries, which use the occurrence-count rule instead.
- `query_manifest.annotated.tsv` — manifest plus `native_loci_count`, `informative_bp`,
  `informative_fraction`, `low_discrimination`.

30 min, 8 cpu, 16 GB, family-level, once. This is the only place GRCh38 is aligned against, and it
does not scale with sample count.

### Task 3: recruitment — `minimap2_align_reads`, modified

Unchanged except that `parts_query_fasta` becomes the union query FASTA from task 1. Same
container, same command, same runtime. `blastn_remap_parts` (pass 1) then refines to base level
exactly as today and requires no change at all.

Queries below `short_query_bp` are excluded from the recruitment query and from the refinement
blastn. There is no short-query tier on this path (§2.6): minimap2 cannot recruit on them, the
refinement blastn runs `-word_size 32` and cannot seed on them, and a `blastn-short` pass over a
~50 GB read set is infeasible. Short elements are covered by the insertionome path only, and if the
insertionome has no record for one, it is not detected at all.

### Task 4: `anchor_and_classify` (per sample)

Inputs: `blastn_remap_parts` pass-1 output, recruited reads FASTA, annotated manifest, native loci,
`expected_edit` targets for the whole run, that sample's `offtarget_bed`, `ensembl_gff`,
`mosdepth_region_bed`, `merged_haplotagged_bam` (HP lookup only).

Anchors come from realigning the recruited reads to `ref_fasta` (`minimap2 -x map-hifi`, minutes on
a set this size) rather than a full BAM pass. That realign is a separate minimap2-container task or
a second output of task 3; either way it produces `read_anchors.tsv`:
`read_name, anchor_chr, anchor_start, anchor_end, anchor_strand, anchor_mapq, anchor_bp, clip_side,
clip_bp, ins_bp, read_length`.

Then, in `pb_wdl_base`:

1. Join hits to anchors by read name; drop hits whose informative overlap < `min_informative_bp`
   (long) or which fail the mismatch/occurrence rules (short); mark hits landing wholly in that
   query's native loci as `native`.
1b. **Partition.** Reads anchored `on_target` are written to `on_target_reads.fasta` and continue
   into the existing `normalize_read_orientation` → … → `categorize_reads` chain. Everything else
   goes to exogenous classification. This is the fix for the conflation described in §4.0, and it
   changes existing on-target numbers in both directions: reads from off-target integrations stop
   being counted as `misintegration`, and reads with no trusted anchor within
   `on_target_window_bp` leave the chain altogether, so category totals can shrink. Re-running a
   known cohort and diffing the categories TSV is mandatory before merging (§9).
2. Cluster anchored reads into sites by anchor breakpoint within `site_merge_bp` (default 100).
3. Per site: locus class (§2.4), gene / exon / strand from `ensembl_gff`, junction coordinates
   (genomic breakpoint and query breakpoint, base-level, from the blastn boundaries), supporting
   read count, HP tag distribution, and `est_copies = supporting_reads / local_mean_depth` from
   the mosdepth bins (with the caveat that a concatemer inflates this).
4. Detect head-to-tail or head-to-head repeats of the same query within one read →
   `concatemer` flag with estimated unit count.
5. Tier: `called` / `trace` per §2.5.
6. Set `expected_for_sample` and `foreign_payload` from `declared_for_samples`.
7. `homology_arm`-only sites are emitted with `concern = informational` and never escalate the
   sample-level status, whatever their locus class.

### Task 5: `compare_across_samples` (family-level, after the per-sample scatter)

Takes all samples' site tables plus their anchor/depth tables. For every site in every sample,
counts supporting reads for the same (query, locus ±`site_merge_bp`) in every other sample and
adds `shared_with_parent`, `parent_supporting_reads`, `parent_depth`, `n_samples_with_site`.
Emits the family-level roll-up and the run's trace-rate estimate from the samples with no
`expected_edit`.

### Task 6: `confirm_in_assembly` (per sample, optional)

Maps the query FASTA to `asm_1` / `asm_2`. A site confirmed in a phased contig is
haplotype-resolved and immune to the read-level chimera concern. Assembly may drop or collapse
non-reference sequence, so absence here **downgrades nothing**; it only ever upgrades confidence.
Adds `asm_confirmed_hap` to the site table.

### Wiring in `family.wdl`

Fusing with `crispr_edit_qc` changes where this lands, and the placement is now constrained by a
dependency the first draft did not have.

- Tasks 1, 2a, 2b go in the top-level section, before the per-sample scatters, alongside
  `guidescan_index`. They are family-level and run once regardless of sample count.
- Tasks 3 and 4 live **inside `crispr_edit_qc`**, not beside it, since task 3 *is*
  `minimap2_align_reads` and task 4 partitions its output before
  `normalize_read_orientation`. `crispr_edit_qc` gains the union query, the manifest, the native
  loci, and `ref_fasta` as inputs, and gains the exogenous outputs.
- That creates an ordering problem: `crispr_edit_qc` is called in the **first** scatter (line 184),
  where `offtarget_bed` does not exist yet (it is produced at line 216 in the same scatter, so it
  is usable) but `downstream.merged_haplotagged_bam` definitely does not. Two options:
  - **Preferred:** keep `anchor_and_classify` locus-agnostic about haplotype, emit sites without
    `hp_distribution`, and add HP in a small task in the second scatter. Anchors come from the
    realign, not the BAM (§4.0), so nothing else needs the haplotagged BAM.
  - Alternative: split `crispr_edit_qc` so recruitment stays in scatter 1 and classification moves
    to scatter 2. More faithful ordering, more plumbing, and it separates two steps that are
    conceptually one.
- Task 5 goes after the second scatter closes.
- Task 6 (v2) goes in the second scatter, where `asm_1` / `asm_2` are available.

Note that `crispr_edit_qc` is currently gated on `defined(sample.expected_edit)`, and §3.4 requires
the search to run on samples without one. So the gate becomes
`defined(sample.expected_edit) || union_query_is_nonempty`, with the on-target chain inside the
sub-workflow gated separately on `defined(crispr_edit_json)`. That is the single most invasive
change in this design, and it is the price of not adding a second pass over the read set.

### Concern scoring

Implemented in task 5 as a table, not as prose, so the report never re-derives it:

| Class | Locus | Tier | Concern |
|---|---|---|---|
| `backbone` | any (including `on_target`) | called | critical |
| `payload` / `payload_component` | `predicted_offtarget` | called | critical |
| `payload` / `payload_component` | `genomic_other`, exonic | called | critical |
| `payload` / `payload_component` | `genomic_other`, non-exonic | called | high |
| any | `unplaced` | called | medium |
| `user` | any off-target | called | from `concern` field, default high |
| any | any | trace | informational |
| `homology_arm` | any | any | informational |
| any | `native` | any | suppressed (counted only) |

## 5. Outputs

Per sample:

| Output | Content |
|---|---|
| `exogenous_sites_tsv` | one row per site; the primary result |
| `exogenous_hits_tsv` | one row per read-hit; drill-down |
| `exogenous_sites_bed` | junction intervals, IGV track |
| `exogenous_supporting_reads_fasta` | supporting reads per called site, for manual inspection |
| `exogenous_summary_tsv` | per-sample counts by concern × locus class, plus trace rate |

Family level:

| Output | Content |
|---|---|
| `exogenous_query_manifest_tsv` | every query with class, concern, informative fraction, native loci count, `low_discrimination` |
| `exogenous_query_skipped_tsv` | design-derived queries dropped below `short_query_bp` (name, length, source); not a failure, for visibility |
| `exogenous_family_sites_tsv` | all samples' sites with cross-sample support columns |
| `stat_exogenous_called_site_count` | per sample, headline number |
| `stat_exogenous_critical_site_count` | per sample |
| `stat_exogenous_trace_site_count` | per sample |

`exogenous_sites_tsv` columns:

```
site_id  sample_id  query_id  query_name  class  concern  tier
locus_class  chr  start  end  strand  gene  gene_biotype  exonic
junction_genomic  junction_query  supporting_reads  local_depth  supporting_fraction
est_copies  hp_distribution  concatemer  concatemer_units
informative_bp  identity_mean
expected_for_sample  declared_for_samples  foreign_payload
shared_with_parent  parent_supporting_reads  parent_depth  n_samples_with_site
asm_confirmed_hap  notes  evidence_source  vcf_sources
```

`evidence_source` is `insertionome` | `reads` | `both`. `vcf_sources` lists which VCFs called the event
(`sv`, `small`, or both): one physical insertion is frequently called in both, and those rows are
collapsed to a single site so summary counts do not double-count it.

## 6. Report handoff (`scripts/hifi-wgs-editing-qc-report`)

Give the report repo this section verbatim as the work order.

### 6.1 New outputs consumed

Add to the outputs table in that repo's `CLAUDE.md`:

| NAME | DESCRIPTION |
|---|---|
| `humanwgs_family.exogenous_sites_tsv` | per-sample exogenous sequence integration sites |
| `humanwgs_family.exogenous_hits_tsv` | per-read exogenous sequence hits |
| `humanwgs_family.exogenous_sites_bed` | junction intervals for IGV |
| `humanwgs_family.exogenous_summary_tsv` | per-sample counts by concern and locus class |
| `humanwgs_family.exogenous_supporting_reads_fasta` | supporting reads per called site |
| `humanwgs_family.exogenous_query_manifest_tsv` | query set with class, informative fraction, native loci |
| `humanwgs_family.exogenous_query_skipped_tsv` | design-derived queries dropped below `short_query_bp`, for the query set panel's transparency note |
| `humanwgs_family.exogenous_family_sites_tsv` | all-sample site table with cross-sample support |
| `humanwgs_family.stat_exogenous_called_site_count` | called (non-trace) site count |
| `humanwgs_family.stat_exogenous_critical_site_count` | critical-concern site count |
| `humanwgs_family.stat_exogenous_trace_site_count` | trace-tier site count |

All are optional. Every one of them can be absent (older runs, `exogenous_search = false`, empty
query set), and the report must degrade to omitting the page, not to an exception.

### 6.2 New page: `exogenous.html`

New template `templates/exogenous-template.html.jinja`, new module
`wgs_qc_report/exogenous_analysis.py`, reusing `table-interactive-shared.html.jinja` and the
`val-good` / `val-caution` / `val-bad` classes. Sections:

1. **Status banner.** `NO EXOGENOUS SEQUENCE DETECTED` (val-good) / `TRACE ONLY` (val-caution) /
   `N INTEGRATION SITE(S)` (val-bad). Driven by `stat_exogenous_critical_site_count` then
   `stat_exogenous_called_site_count`.
2. **Query set panel.** From `exogenous_query_manifest_tsv`: every sequence searched, its class,
   length, and informative fraction. Any `low_discrimination` query gets an explicit inline
   caution: *"this sequence is largely human-derived; absence of calls is not evidence of
   absence."* This panel is what makes a negative result interpretable, so it renders even when
   there are zero sites.
3. **Called sites table** (interactive, sortable). Columns: locus (with IGV link built from
   `exogenous_sites_bed`, same pattern as the off-target table), gene, class, concern,
   supporting reads, supporting fraction, est. copies, haplotype, parent support, assembly
   confirmation. Row highlight: critical → `val-bad`, high → `val-caution`.
4. **Trace tier table**, collapsed by default, below the called table, under a heading that states
   the run's trace rate from the control sample and names index hopping and chimeric reads as the
   expected cause.
5. **Unplaced / episomal panel.** Read count and fraction for `unplaced` sites, with the
   passage-dependence note (§2.3).
6. **Homology-arm findings**, collapsed, informational, with a fixed footnote: *"Homology arms are
   genomic sequence. Hits at non-target loci are expected at paralogs and segmental duplications
   and are not evidence of integration."* This section exists to stop a reader from
   re-discovering HA hits in the raw TSV and misreading them.
7. **Label-swap callout.** If any row has `foreign_payload`, render a prominent block naming the
   sample the sequence was declared for. This outranks everything else on the page: if the sample
   identity is wrong, no other QC result on the line means anything.

### 6.3 Changes to existing pages

- **`summary.html`**: new row `Exogenous sequence` with `NONE DETECTED` / `TRACE ONLY` /
  `INTEGRATION FOUND`, and `exogenous.html` added to the report-file table. If `foreign_payload` is
  set anywhere, add a sample-identity warning line above the QC rows.
- **`edit-validation.html`**, off-target section: for each off-target site already in the table,
  add an `Exogenous` column marking sites that also carry an integration call. A GuideScan2 site
  with a captured cassette is a far stronger finding than the same site with an indel, and the two
  analyses currently never meet.
- **`edit-validation.html`**, on-target section: if a `backbone` site is called at `on_target`, add
  a caution directly under the HDR/WT/misintegration counts. The categories TSV will read `HDR`
  and be wrong about what happened, and the report is where that gets caught.
- **`config.py`**: `EXOGENOUS_MIN_SUPPORTING_READS`, `EXOGENOUS_TRACE_FRACTION`,
  `EXOGENOUS_SHOW_HOMOLOGY_ARMS`, mirroring the workflow defaults so the report can re-tier without
  a re-run.

### 6.4 Report-side rules

- Never recompute tiering or concern from raw hits. The workflow owns that; the report renders it.
  The one exception is the config-driven re-tiering in §6.3, which must reuse the same table.
- Copy `exogenous_sites_tsv`, `exogenous_sites_bed`, and `exogenous_query_manifest_tsv` into
  `data/exogenous/`. Do not copy `exogenous_hits_tsv` (read-level, large); link it from the run
  directory the way other large artifacts are handled.
- Add a note in `project_report_updates_pending.md` in the memory dir, since this lands as a
  coordinated change across both repos.

## 7. Interpretation guidance to put in the report

Worth stating in the page footer, because these are the misreadings that will actually happen:

- Absence of calls for a low-discrimination query is not absence of the sequence.
- An unplaced payload signal in an early-passage clone is expected and clears with passage. In a
  banked line it does not.
- `est_copies` assumes uniform local depth and a single insertion unit; a concatemer inflates it.
- A site shared with the parent is not a new integration. It is either a pre-existing feature of
  the parental line or contamination affecting both, and which one it is cannot be determined from
  this data alone.
- Backbone at the on-target junction means the clone is not a clean knock-in even when the on-target
  category is `HDR`.
- On the insertionome substrate (v1), absence of `unplaced` findings is a property of the substrate,
  not of the sample: episomal and free-plasmid material produces no variant record and cannot
  appear. The page must say which substrates ran (`evidence_source` column, plus `insertionome_stats`)
  rather than implying the search was exhaustive.
- Short queries (below `short_query_bp`, default 150) are searched on the insertionome substrate
  only. The read path does not search them. If a short element is not present in a called,
  sequence-resolved insertion, it is not detected, so a negative result for a loxP, tag, or barcode
  says nothing about episomal material, unresolved concatemers, or support below caller thresholds.
  The page must name the short queries in the set and state this limit next to them.
- A `low_discrimination` query's sites are informational on either substrate. That flag is a
  query-vs-reference property, so it is not something more depth or a second substrate can rescue.
- `GT = 0/0` with a nonzero alt `AD` at another clone's integration site is the contamination /
  index-hopping signal, not a negative result. It is reported in the trace tier deliberately.

## 7a. Alternative substrate: the called-insertion path

Rather than searching reads, search the **inserted sequences the callers have already resolved**.
Every sequence-resolved insertion in the SV and small-variant VCFs is a non-reference sequence that
is already localized, already genotyped, and already quality-filtered. Concatenate them into a
per-sample "insertionome" FASTA and the entire exogenous search becomes one small blastn.

This was worth testing rather than reasoning about, so it was tested against
`publication_Ngn2-KOLF-may` (9 edited clones + 2 parentals, sample `czML1096_RAB11A`).

### 7a.1 What the callset actually contains

From that run's `phased_sv_vcf`:

```
SVTYPE counts: INS 26317, DEL 19870, BND 5070, DUP 770, INV 162, CNV 2
INS with symbolic/unresolved ALT: 0
resolved INS by size: <100bp 9787, <500 9638, <1k 2631, <2k 2240, <5k 1367, <10k 473, <20k 112, >=20k 69
total resolved INS ALT sequence: 19.5 MB
```

**Zero unresolved insertions**, and resolution holds well past 10 kb (654 insertions ≥ 5 kb, 181
≥ 10 kb, 69 ≥ 20 kb). That kills the main objection to this approach. The worry was that large
cassettes and plasmid concatemers would degrade to symbolic `<INS>` or BND pairs; in practice
sawfish+PAV resolve them.

From `phased_small_variant_vcf` (5.4 M records): 33,642 insertions ≥ 10 bp, 1.76 MB of ALT
sequence, including 1,923 at ≥ 200 bp.

So the complete per-sample insertionome is **~21 MB**. blastn against that is seconds, against a
substrate the pipeline already produced. Compare with ~100 GB of reads.

### 7a.2 Ground truth test

Searching that sample's SV callset for its own 1131 bp payload:

```
chr15:65869588  alt_len=1132  GT=1/1  AD=0,30   <- RAB11A, this sample's target (65869491)
chr5:151786623  alt_len=1132  GT=0/0
chr9:128275973  alt_len=1132  GT=0/0  AD=24,0
chr12:52073653  alt_len=1132  GT=0/0
chr12:92929062  alt_len=1132  GT=0/0
chr13:113322418 alt_len=1132  GT=0/0  AD=23,0
chr19:3207685   alt_len=1132  GT=0/0
```

The on-target edit is found cleanly, homozygous, 30 supporting reads, one base off the declared
target start. The six `0/0` records correspond **exactly** to the other clones' targets: G3BP1
(chr5), GOLGA2 (chr9), ATG101 (chr12), EEA1 (chr12), LAMP1 (chr13), NCLN (chr19). All nine clones
share the same mEGFP payload, and the SV VCF is merged across the family, so every clone's
integration site appears in every clone's VCF, genotyped.

### 7a.3 Two traps this test exposed

**GT is mandatory, and AD is better.** A naive search of this VCF reports seven integration sites
for a sample that has one. Any implementation must filter on genotype. But `AD` is the more useful
field: `AD=24,0` at GOLGA2 means 24 reference reads and **zero** payload reads, which is a rigorous
negative for cross-contamination at that locus, not merely an absence of a call. A nonzero alt
count at another clone's site is precisely the index-hopping / contamination / label-swap signal
from §2.5, recovered from the VCF rather than from reads. The joint genotyping the pipeline already
does turns the merged callset into a complete cross-contamination assay for free, and it makes
`compare_across_samples` (task 5) largely redundant when a merged VCF is available.

Caveat to confirm before relying on it: this behavior depends on the family merge forcing
genotypes at all sites. It held across this 11-sample run; it needs checking for a family with a
single edited sample, where there may be no other clone's site to genotype against.

**Exact matching is not sufficient.** The test used exact 60 bp substring seeds and matched 7 of 9
clones. TOMM70A (chr3) and SLC3A2 (chr11) were missed. SLC3A2 has a different payload length
(1104), but TOMM70A is 1131 like the rest, so a single base of divergence in the seed window is
enough to lose it. The real implementation must use blastn with the §2.6 thresholds, never string
matching, even though the ALT is caller-consensus sequence.

### 7a.4 Where each substrate wins

| | insertionome | reads |
|---|---|---|
| Short queries (loxP, tags, barcodes) | **strong**: localized, genotyped, no mapping needed | **NOT SEARCHED** (§2.6): neither minimap2 nor `-word_size 32` blastn can seed on them |
| Cassette-scale payload | **strong**: fully resolved to 20 kb+ | strong |
| Backbone / concatemer > read length | weak: may exceed what the caller resolves | **strong** |
| Unanchored / episomal donor | **blind**: no junction, no variant record | **strong** |
| Trace support below caller thresholds | partial: recovered via AD where the site is genotyped in another sample; invisible where no record exists at all | **strong** |
| Cost | ~free, ~21 MB blastn | one recruitment pass |
| Invasiveness | zero: purely additive | modifies `crispr_edit_qc` (§4.0) |

The two substrates fail in opposite directions, which is what makes the hybrid worth building
rather than picking one.

### 7a.5 Recommended structure

Your second framing is the right one, with one adjustment: route by **substrate availability**, not
purely by query length.

- **Insertionome path handles both short and long queries.** It is nearly free, so there is no
  reason to restrict it to short ones, and §7a.1 shows it resolves cassette-scale insertions.
- **Read path handles what the callset cannot represent**: unanchored/episomal material,
  insertions longer than the caller resolves, and trace-level support.
- Long queries found by both get a confidence upgrade, the same way assembly confirmation works in
  task 6: agreement upgrades, disagreement never downgrades.

The decisive practical point: **the insertionome path does not touch `crispr_edit_qc` at all.** It
adds tasks, consumes existing VCF outputs, and changes no existing number. The regression risk
called out in §4.0 and §9 (moving published `misintegration` counts) belongs entirely to the read
path and can be deferred with it.

### 7a.6 Implementation

Two tasks, both `pb_wdl_base`, both per sample, no new containers and no new reference data.

**Task V1: `build_insertionome`.** Inputs: `phased_sv_vcf`, `phased_small_variant_vcf` (pre-parent-
filter, so shared-with-parent sites are annotated rather than removed), `min_query_bp`. Streams both
VCFs, emits `insertionome.fasta` with one record per resolved insertion allele, named
`{chr}:{pos}:{alt_len}:{source}:{ordinal}` and carrying `GT`, `GQ`, `AD`, `FILTER`, `SVTYPE` in the
header. `source` is the VCF of origin (`sv` or `small`), **not** a caller name: these are merged
VCFs carrying several callers' calls, so the `##source=` header cannot be attributed to an
individual record. The trailing ordinal is required for uniqueness, since a merged SV VCF can hold
two records at one position with the same inserted length.
Skips symbolic and breakend ALTs and anything shorter than `min_query_bp`. Emits
`insertionome_stats.tsv` (counts, total bp, unresolved/symbolic count) so the report can state
coverage of the substrate rather than implying completeness. Minutes, 2 cpu, 8 GB.

**Task V2: `search_insertionome`.** blastn of the union query FASTA (task 1) against
`insertionome.fasta`, thresholds per §2.6, then classification reusing the §2.4 locus classes and
the §4.2 task 4 concern table, with these substitutions:

- anchor → the VCF `POS`; `anchor_mapq` → `GQ`.
- `supporting_reads` / `local_depth` → `AD` alt and ref counts; `est_copies` → `GT`, which is a
  real genotype rather than a depth-ratio estimate.
- `shared_with_parent` → parent sample's `AD` at the same record, or the existing truvari
  parent-filter status.
- tier → `called` when `GT != 0/0` and alt `AD` ≥ `min_supporting_reads`; `trace` when `GT == 0/0`
  but alt `AD` > 0. The second case is the contamination assay from §7a.3 and must be reported,
  not filtered.
- `locus_class = unplaced` is unreachable on this path by construction; the report must not read
  its absence as evidence of no episomal material (§7a.4).

Emits the same `exogenous_sites_tsv` schema as §5 with an `evidence_source` column (`insertionome` |
`reads` | `both`), so the report renders one table regardless of which paths ran.

Wiring: both tasks go in the **second** per-sample scatter, after `downstream`, where the phased
VCFs exist. No changes to `crispr_edit_qc`, no changes to the first scatter, no new gating on
`expected_edit` beyond the union query set being non-empty.

## 8. Phasing

Revised after §7a. The insertionome path is now v1 and the read path moves to v2, because the
insertionome path delivers most of §1 at a fraction of the cost and, decisively, without modifying
`crispr_edit_qc`.

- **v1 — insertionome path only.** Tasks 1, 2a/2b, V1, V2, plus `exogenous.html`. Classes
  `payload`, `payload_component`, `backbone`, `user`. This is the only path that searches short
  queries, and it does so for the whole length range, since §7a.1 shows the substrate carries both
  short and long. Genotype- and AD-based tiering, including the cross-sample
  contamination assay of §7a.3. Covers: payload at non-target locus, backbone integration,
  off-target capture at GuideScan2 sites, label swap, and parental contamination. Purely additive;
  no existing output changes.
- **v2 — read path. Implemented.** The fused recruitment of §4 (tasks 3, 4), the
  on-target/off-target partition and its correction to `misintegration` counts,
  unanchored/episomal detection, trace support below caller thresholds, and integrations larger
  than the callers resolve. This is where the regression risk and the re-run-and-diff cost live,
  and v1 does not depend on it.

  Three deviations from the design above, all deliberate:

  1. **Pass 1 is not reused for exogenous hits.** §4.0 step 3 has `blastn_remap_parts` (pass 1)
     cover the union query "for free". It does not: pass 1 keeps receiving the parts query alone,
     and a second `blastn_exogenous` call runs the union query over the same recruited reads. One
     extra cheap blastn buys keeping the validated on-target chain's input shape identical, so the
     only thing that can move existing numbers is the partition itself.
  2. **`build_union_query_fasta` does not preserve legacy part names.** §4.2 task 1 assumes it
     emits design parts under `create_parts_query_fasta`'s exact record names. It does not — it
     writes `{owner}__{edit_id}__{class}__{name}` and omits `HDR_template` / `WT_template`
     entirely, both of which the on-target chain depends on. Rather than rename (which would
     break the v1 insertionome manifest), `build_fused_recruit_fasta` concatenates the sample's
     parts FASTA with the union FASTA, deduplicating by record name with parts winning.
  3. **Short queries are NOT SEARCHED on the read path, permanently.** §4 (task 3) called for a
     whole-read-set `blastn-short` pass, on the grounds that a read carrying only a short element is
     never recruited by minimap2. blastn against a ~50 GB HiFi read set is not a second pass, it is
     infeasible. There is also no partial fallback: the refinement blastn runs `-task blastn
     -word_size 32`, so a sub-`short_query_bp` query cannot seed a hit even on an already-recruited
     read, and the short-tier branch that existed in that code was dead. Short queries are therefore
     excluded from this path's query set entirely, and the insertionome substrate is where they are
     read from. If the insertionome has no record for a short element, it is not detected.

  Also unimplemented on this path: `local_depth`, `supporting_fraction`, `est_copies`, and
  `hp_distribution` are emitted as `NA`. Anchors come from the realign rather than the haplotagged
  BAM (§4.0), so the read path runs in the first scatter, where neither the haplotagged BAM nor
  the mosdepth bins exist yet. Filling them needs the small second-scatter task of §4's
  "Preferred" wiring option, which is not written.
- **v3**: `homology_arm` class (informational panel), assembly confirmation, concatemer unit
  estimation, `donor_form`.
- **Out of scope**: cross-run donor registry (the user supplies a panel FASTA instead), integration
  site effect prediction beyond gene/exon overlap, ssODN edits whose informative content is a few
  bases (§2.6; use variant calling), and non-donor contaminant screening beyond whatever the user
  puts in the FASTA.

There is no phase in which the read path gains a short-query tier. It is the one capability assigned
to a single substrate, and the assignment follows from the aligner and seeding constraints of §2.6
rather than from sequencing of work. `exogenous_short_query_bp` and `exogenous_short_max_mismatch`
are therefore not read-path routing knobs: the first is the insertionome/read substrate boundary and
the config-time rejection threshold, the second is the insertionome path's match criterion.
`family.wdl`'s `parameter_meta` must describe them that way.

The two substrates are used as mutually reinforcing evidence where both are available: a long query
called on both gets a confidence upgrade, and disagreement never downgrades. The report does not
require both to flag a site, and it must not present a single-substrate call as weaker for that
reason alone. What it must present is which substrates could see each query at all, so a negative
result for a short query is never read as a negative result from the whole pipeline.

## 9. Cost

**v1 (insertionome path):** effectively free. Two per-sample tasks reading VCFs the run already
produced, one blastn against ~21 MB. Minutes per sample, no new containers, no new reference data,
and no change to any existing output. The only real cost is report work.

**v2 (read path):** close to free for samples that have an `expected_edit`, which is the main
argument for the fused design. There, recruitment is a step the pipeline already runs and the only
change is a slightly larger query FASTA. Added work is the recruited-subset realign (minutes),
classification (minutes), and two family-level self-homology tasks that run once for the whole run
regardless of sample count. Estimate well under an hour per such sample, against the 2–3 h the
unfused first draft would have added.

It is **not** free for samples without an `expected_edit`. §3.4 requires the union query to be
searched in the parental/WT negative control, so `crispr_edit_qc` is now called for those samples
too, and their recruitment pass over the full read set (tens of GB) is genuinely new work that no
existing step was doing. Budget one full recruitment pass per parental, on top of the per-clone cost
above. That is the price of having a negative control on this substrate, and it scales with the
number of parentals rather than with the number of clones.

No new reference data. Nothing in `resources/manifest.tsv` changes; `ensembl_gff` from the tertiary
map is the only annotation used and it is already fetched, and `ref_fasta` comes from the ref map.

The real cost is not compute. It is that fusing touches `crispr_edit_qc`, the validated core of the
on-target analysis, and that the partition in task 4 changes existing category counts (§4.0).

The change is larger than "reads previously absorbed as `misintegration` are now attributed
correctly". The partition is strictly narrower than the exclusion it replaces on two axes at once:

- The on-target window tightens from `offtarget_window_bp` (500000, what `filter_offtarget_reads`
  used) to `on_target_window_bp` (10000).
- A read must additionally carry a trusted primary anchor at MAPQ ≥ `anchor_min_mapq` to be called
  on-target at all.

So a read that is mostly cassette with only a short genomic flank no longer reaches the on-target
chain: it is anchor-less, lands `unplaced`, and leaves the categorization entirely. **Existing counts
can go down, not only move between categories.** `HDR`, `WT`, and `misintegration` totals can all
shrink, and the sum over categories is no longer the same read set it was.

Re-running a known cohort and diffing the categories TSV is therefore **mandatory before merging**,
not a precaution. A diff that only shows `misintegration` decreasing means the review is incomplete:
check the totals too, and account for every read that left the chain.
