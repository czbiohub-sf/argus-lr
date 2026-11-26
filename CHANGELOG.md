# Changelog

Versions follow `MAJOR.MINOR.PATCH`. Git tags are prefixed by implementation (`wdl-v1.0.0`).
"Upstream base" is the PacBio HiFi-human-WGS-WDL release this pipeline was last merged with, if applicable.

Releases before 1.0.0 were tagged retroactively from merges to `main`.

## Unreleased

- BREAKING: tertiary annotation (slivar gnotate, svpack match) no longer removes variants. Population allele frequency, `nhomalt`, pedigree segregation, SV size and SV population-match filters are gone; compound-heterozygous outputs and `slivar tsv` spreadsheets are removed. `slivar_*` keys in the tertiary map are unused and set to values that exclude nothing.
- BREAKING: output keys and stat names renamed to match the order of record-removing steps (annotated, parent subtracted, high quality, prioritized). See `docs/report-handoff.md` for the full list.
- High-quality filter VAF threshold is now >= 0.12 (was > 0.1).
- Per-sample stage counts all use non-reference genotype counts on per-sample VCFs.
- VEP output keeps the picked consequence with `PICK=1` populated (`--flag_pick_allele`, awk filter in the pipe).
- Sawfish updated to 2.3.1 through `workflows/edit-qc/sawfish.wdl`; empty inferred sex falls back to XX with a message.

## wdl-v1.0.1 - 2026-11-12

- Report submodule updated to v0.4.3: gene info links use HGNC instead of Ensembl, corrected omitted long variant lengths, misc. dependency security updates.

## wdl-v1.0.0 - 2026-10-06

First public release; the version described in the publication.
Upstream base: PacBio v3.2.0.

- Rebranded as Argus LR.
- Reference data is downloaded from its original hosts via `resources/manifest.tsv`; no redistribution. Third-party notice added.
- Knock-knock: resolve reference protospacer when it differs and is unambiguous.
- Repeat-length-aware indel collapsing in edit consensus MSA.
- Guidescan on-target predictions may contain mismatches and must fall inside the target region.
- `launch.sh` generates the HTML QC report automatically (`hifi-wgs-editing-qc-report` submodule).
- TP53 database prepared for the report; a stale database no longer fails the pipeline.
- Versioning: `VERSION`, `CHANGELOG.md`, `scripts/bump_version.sh`, `manifest_schema`/`manifest_version` in the resource manifest, with `versions.tsv` written to run output directories.

## wdl-v0.11.0 - 2026-07-24

Upstream base: PacBio v3.2.0.

- dbNSFP is optional; dbNSFP-dependent annotation (loss of function analysis) is skipped when unset.
- GenBank validator and converter updates; `CDS` accepted as a payload feature type.
- `launch.sh` resolves relative paths in input files against the input file location or the invocation directory.
- `scripts/archive.sh` keeps datestamped run names, per-run inputs/outputs JSON, and rewrites paths for report generation.
- Unsupported singleton workflow references removed; SNV/DEL edits documented as not supported.
- Agent guidance and documentation updates
- Provide `miniwdl.biohub.cfg` backend config.

## wdl-v0.10.0 - 2026-07-08

Upstream base: PacBio v3.2.0.

- Expand SNV LOH detection to genome-wide.
- Reworked resource setup and download; dead Severus code removed.
- Knock-knock install pins `hits` as well as knock-knock.

## wdl-v0.9.0 - 2026-06-16

Upstream base: PacBio v3.2.0.

- Variant quality filter step; additional variant annotation including SpliceAI for CCG genes.
- LOH bedgraph for the whole edit chromosome, not only the cut-site vicinity.
- Edit consensus: read direction canonicalized before grouping, fewer haplotype splits from noisy reads, MSA parameters adjusted for the expected insertion gap.
- PAV VCFs reheadered so PAV SVs are not lost.

## wdl-v0.8.0 - 2026-03-17

Upstream base: PacBio v3.2.0.

- LOH check by joint genotype concordance.
- Knock-knock results and annotated variants are quality filtered.
- Precomputed assembly GFA can be supplied to skip hifiasm; staged into the input directory.
- `launch.sh` and `setup.sh` fixes; `setup.sh` builds the knock-knock image.

## wdl-v0.7.1 - 2026-01-21

Upstream base: PacBio v3.2.0.

- Fix singularity cache directory handling in `launch.sh`.
- Revert passing unmerged aligned BAMs to DeepVariant.
- Fix PAV container references and the `--quiet reason` snakemake flag.

## wdl-v0.7.0 - 2026-01-16

Upstream base: PacBio v3.2.0.

- Merge PacBio v3.2.0.
- Add `scripts/archive.sh`.
- Rework `launch.sh`; document input formats and the expected-edit JSON.

## wdl-v0.6.0 - 2025-11-18

Upstream base: PacBio v3.1.0.

- Guidescan off-target search.
- Consensus GenBank annotation of the edited locus; optional sub-payload components in the expected-edit JSON.
- CNVpytor depth/CNV Manhattan plot.
- `launch.sh` merges input BAMs and strips kinetics tags to cut disk use.
- Fix dropped partial-missing genotypes in VCF splitting and annotation.

## wdl-v0.5.0 - 2025-10-11

Upstream base: PacBio v3.1.0.

- Expected-edit read analysis (HDR knock-in QC).
- Variant filter on `MAX_AF < 0.001`.
- Disable QUAST; reduce assembly disk use.

## wdl-v0.4.0 - 2025-09-10

Upstream base: PacBio v3.1.0.

- Merge PacBio v3.1.0.
- Remove sawfish CNVs before merging SV VCFs.

## wdl-v0.3.0 - 2025-09-02

Upstream base: PacBio v2.1.2.

- Somatic workflow ports; somatic reference inputs moved to a map file.
- Parent filtering of variants.
- AnnotSV and SV annotation fixes.

## wdl-v0.2.0 - 2025-04-01

Upstream base: PacBio v2.1.0.

- On-target variant reporting.

## wdl-v0.1.0 - 2025-02-03

Fork from PacBio v2.1.0 (with v2.0.7 workflow components).
