# Biohub HPC Setup Guide

Instructions for running Argus LR on the Biohub HPC cluster.

> **Using an AI coding agent?** This repo ships agent-facing docs: `AGENTS.md` (orientation +
> guardrails, also imported by `CLAUDE.md`) and two skills under `.claude/skills/` —
> `prepare-edit-inputs` (build/validate input configs and expected-edit JSONs) and
> `run-and-monitor` (launch, monitor logs, triage failures, archive outputs). Point your agent
> at those when onboarding a new run.

## Initial Setup

### 1. Clone repository with submodules

```bash
git clone --recurse-submodules \
  git@github.com:czbiohub-sf/argus-lr.git
cd argus-lr
```

### 2. Create conda environment

```bash
conda env create -f environment.yml
conda activate argus-lr-wdl
```

Keep this environment active for the rest of setup, and re-activate it in any new shell
**before** running `launch.sh` — its input-processing phase runs in your current shell and
needs the env's python, not the system one.

### 3. Configure miniwdl

`launch.sh` looks for its config at `<repo_root>/miniwdl.cfg` by default (not
`~/.config/miniwdl.cfg`). A biohub-tailored example is provided at
[`backends/hpc/miniwdl.biohub.cfg`](../backends/hpc/miniwdl.biohub.cfg); either copy it into
the repo root or keep your own persistent copy at `~/.config/miniwdl.cfg` and point
`launch.sh` at it with `--miniwdl-cfg`:

```bash
cp backends/hpc/miniwdl.biohub.cfg miniwdl.cfg
# or: cp backends/hpc/miniwdl.biohub.cfg ~/.config/miniwdl.cfg
#     ./scripts/launch.sh ... --miniwdl-cfg ~/.config/miniwdl.cfg
```

See [docs/backend-hpc.md](backend-hpc.md) for SLURM-specific configuration details.

### 4. Download reference data

Container images (including the locally-built `knock-knock` image, which has no prebuilt
container) are **not** built here — `launch.sh` Phase 1 prepulls/builds everything it needs
into `--cache-dir` automatically the first time you launch a run. A cold cache can take
**up to ~5 hours**; pass a shared `--cache-dir` (and `--tmp-dir`, see [Running the Pipeline](#using-launchsh-recommended)) so later runs reuse it instead of repeating
this (see step 5 of [scripts/README.md](../scripts/README.md#prerequisites)).

Before running setup, obtain dbNSFP (or decide to skip it for now):

#### 4a. Obtain dbNSFP (license-gated)

dbNSFP is required for somatic variant annotation but is license-gated and not downloaded by the setup script.
Request a licensed copy from [https://www.dbnsfp.org/download](https://www.dbnsfp.org/download).
You need the **GRCh38 BGZF files** listed under _"dbNSFP variants in BGZF format for VEP and
SnpEff annotation programs (sorted by GRCh38 and GRCh37 coordinates)"_:

- `dbNSFP5.3.1a_grch38.gz`
- `dbNSFP5.3.1a_grch38.gz.tbi`

Have the path to `dbNSFP5.3.1a_grch38.gz` ready before running setup — passing it via
`--dbnsfp` avoids having to re-run the full download a second time.

If you cannot obtain dbNSFP yet, setup will complete with the `dbnsfp_file`/`dbnsfp_file_index`
entries in the somatic map left blank, and the workflow will **skip** the dbNSFP-dependent
annotation steps (including BCOR loss-of-function reporting) rather than fail. Once you get
access, add it without re-downloading anything else:
`./scripts/fetch_resources.sh --dbnsfp /path/to/dbNSFP5.3.1a_grch38.gz`.

#### 4b. Run setup

Downloads ~46 GB from the original hosts in `resources/manifest.tsv` (resumable) and writes map files with
absolute paths:

```bash
# Recommended: pass dbNSFP in the same invocation
./scripts/setup.sh --dbnsfp /path/to/dbNSFP5.3.1a_grch38.gz

# Without dbNSFP (somatic map will have blank dbNSFP entries — patch later with fetch_resources.sh --dbnsfp):
./scripts/setup.sh
```

## Preparing Input Files

### Input configuration JSON

Create a JSON file describing your samples. Start from [example_input_config.json](../example_inputs/example_input_config.json):

```json
{
  "humanwgs_family.family": {
    "family_id": "my_experiment",
    "samples": [
      {
        "sample_id": "parent_wt",
        "hifi_reads": ["/path/to/parent.bam"],
        "sex": "FEMALE",
        "affected": false
      },
      {
        "sample_id": "clone_edited",
        "hifi_reads": ["/path/to/clone.bam"],
        "sex": "FEMALE",
        "affected": true,
        "mother_id": "parent_wt",
        "expected_edit": "/path/to/edits.json"
      }
    ]
  },
  "humanwgs_family.backend": "HPC",
  "humanwgs_family.ref_map_file": "GRCh38.ref_map.v3p1p0.template.tsv",
  "humanwgs_family.tertiary_map_file": "GRCh38.tertiary_map.v3p1p0.template.tsv",
  "humanwgs_family.somatic_map_file": "GRCh38.somatic_map.v3p1p0.template.tsv"
}
```

### Expected edits JSON (for CRISPR experiments)

Specify expected genomic changes for edited samples. See [example_expected_edit.json](../example_inputs/example_expected_edit.json) for format.

For complex knock-ins, use `genbank_to_crispr_json.py` to generate from GenBank files:

```bash
python3 genbank_to_crispr_json.py \
  -i my_plasmid.gb \
  -o my_edits.json \
  -e my_edit_name \
  -t ENST00000123456 \
  -g GGGCCACATCAGCGCGATCC \
  --type INS
```

Arguments:
- `-i`: Input GenBank file
- `-o`: Output JSON file
- `-e`: Edit identifier
- `-t`: Target Ensembl transcript ID
- `-g`: Guide RNA sequence
- `--type`: Edit type (INS, DEL, or SUB)

### CNV ploidy configuration (optional)

For non-standard ploidy expectations, set `sawfish_expected_bed_male` and/or `sawfish_expected_bed_female` in the ref_map TSV. See [sawfish expected CN files](https://github.com/PacificBiosciences/sawfish/tree/main/data/expected_cn).

## Trying it with demo data

A small demo family run (chr15-only, ~5x coverage) is available on Zenodo:
[10.5281/zenodo.21462042](https://zenodo.org/records/21462042). It's a good way to exercise
the full pipeline end to end without staging your own data first.

## Running the Pipeline

Activate your conda environment first — `launch.sh`'s input-processing phase runs in your
current shell and needs the env's python:

```bash
conda activate argus-lr-wdl
```

### Using launch.sh (recommended)

(Note: Always pass `--cache-dir` and `--tmp-dir`, pointing at a directory with enough free disk
(container images and temporary files will be hundreds of GB, larger than $HOME).
Reuse the same cache directory for every run.)

```bash
./scripts/launch.sh my_inputs.json --work-dir my_analysis_name \
  --cache-dir miniwdl_cache/ --tmp-dir miniwdl_cache/tmp/
```

This stages inputs, merges BAM files, strips tags, and creates a run script. Then:

```bash
bash my_analysis_name/run_workflow.sh
```

Or run everything at once with `--run` flag:

```bash
./scripts/launch.sh my_inputs.json --work-dir my_analysis_name \
  --cache-dir miniwdl_cache/ --tmp-dir miniwdl_cache/tmp/ --run
```

The workflow runs for ~24 hours depending on sample count and relatedness (plus, on a cold
container cache, up to ~5 hours the first time for `launch.sh` to prepull/build images).

### Manual execution

```bash
miniwdl run --verbose \
  --cfg miniwdl.cfg \
  --dir output_dir \
  workflows/family.wdl \
  -i my_inputs.json
```

## Archiving Results

Move completed analysis to archive storage:

```bash
./scripts/archive.sh <my_analysis_name> <archive_dir>
```

`archive.sh` rewrites the copied `outputs.json` (and `inputs.json`'s `expected_edit` paths) to
be relative to the archive dir, keeping the originals as `outputs.orig.json`/`inputs.orig.json`.
That means an archive is a self-contained, relocatable input for report generation below —
`--rewrite-base-path` is not needed for it.

## Generating Reports

QC reports are generated by a separate repository,
[hifi-wgs-editing-qc-report](https://github.com/czbiohub-sf/hifi-wgs-editing-qc-report)
(not part of this repo, not invoked by `launch.sh`/`archive.sh`). Clone it, install/activate its
own environment, then point it at an archived run (or a live `outputs/_LAST` dir):

```bash
cd /path/to/hifi-wgs-editing-qc-report

RUNNAME="my_analysis"
RESULTS="<archive_dir>/${RUNNAME}/outputs/_LAST/"  # from archive.sh above
REPORTDIR="/hpc/websites/onsite.czbiohub.org/compbio/hifi-wgs-qc-reports/${RUNNAME}_$(date +%Y%m%d)"

python generate_reports.py "${RESULTS}" -o "${REPORTDIR}" --verbose
```

- Pointing this at an **archive** (as above) needs no `--rewrite-base-path` — the paths in its
  `outputs.json` are already relative.
- Pointing it directly at a **live, unarchived** `<work_dir>/outputs/_LAST` also needs no flag,
  since its `outputs.json` paths are absolute but correct for that location.
- `--rewrite-base-path <path>` is only needed if you manually `cp`/`rsync` a pipeline output dir
  somewhere new **without** going through `archive.sh` — then the recorded absolute paths are
  stale and must be rebased onto `<path>`.
- The `-o` output dir is static HTML/assets — copy it anywhere (e.g. under a served website
  root) and open directly in a browser, no server needed.

## Troubleshooting

**Environment issues**: Verify conda environment installation and that miniwdl is available.

**Container cache issues or out of disk**: Set `--cache-dir` and `--tmp-dir` to a directory with enough free space, shared across runs (see [Using launch.sh](#using-launchsh-recommended)):

```bash
./scripts/launch.sh my_inputs.json --work-dir my_analysis \
  --cache-dir miniwdl_cache/ --tmp-dir miniwdl_cache/tmp/
```

**BAM merging failures**: Check that samtools is installed and input BAM files are accessible.

**Workflow failures**: Check logs in `work_dir/logs/` and miniwdl output for error details.
