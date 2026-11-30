# AGENTS.md — orientation for AI agents working in this repo

This file is loaded into context on every session. Keep it short and durable.
Procedures live in skills (see "Skills" below); this file is the map and the guardrails.

## What this pipeline is

WDL workflows for **QC of HiFi WGS CRISPR-editing experiments** (HDR knock-ins on
PacBio long reads). Primarily run via **miniwdl + apptainer/singularity on an HPC SLURM
cluster**.

- **Only the `family` workflow is supported** (`workflows/family.wdl`). Ignore singleton.
- Typical cohort: a parental (WT) line + one or more edited clones, optionally as a family.
- Edit-specific QC runs only when a sample has an `expected_edit` JSON.

## Hard guardrails (must hold even when no skill is invoked)

1. **Verify prerequisite reference data before doing anything that runs the workflow.**
   `scripts/setup.sh` (→ `scripts/fetch_resources.sh`) downloads every resource in
   `resources/manifest.tsv` **directly from its original host** (resumable, parallel) into `editing-qc-resources-v3.1.0/` and writes populated map
   files `GRCh38.{ref,tertiary,somatic}_map.v3p1p0.template.tsv` at the repo root with absolute
   paths (same filename as before, now holding substituted absolute paths).
   If the resource dir or the paths referenced inside the map files are **missing, STOP and tell
   the user to run `scripts/setup.sh`** — never fabricate or guess reference paths.
   - Versions are pinned in `resources/manifest.tsv` (the single source of truth).
   - **dbNSFP is license-gated and not downloaded by the script** — the user supplies it via
     `fetch_resources.sh --dbnsfp`; until then its somatic-map entries are left blank and
     the workflow *skips* dbNSFP-dependent annotation steps (incl. BCOR loss-of-function
     reporting) rather than failing. Re-running `fetch_resources.sh --dbnsfp` later patches
     the map in place without re-downloading anything else.
   - This repo does not redistribute third-party data; never add a mirror or upload of these
     resources.

2. **Never read pipeline logs in full.** `workflow.log` and task stderr are enormous and
   highly repetitive. Always `grep -E "ERROR|FAILED|failed"`, `tail`, or scope to one
   `call-<task>/` dir. Reading a full log wastes the entire context window.

   **Likewise, never run a broad `find`/`grep -r`.** This is an HPC tree: even a repo-scoped
   search descends into every existing pipeline work dir (`*_*/`, `workflow_run_*/`,
   `outputs/<run>/call-*/`), which hold hundreds of thousands of large intermediate files —
   such a search is slow, can hammer the shared filesystem, and floods context. Always scope
   to a known subdir (`workflows/`, `scripts/`, a single run's `out/`), prune work dirs
   (`-prune`), or use the project's structure (`outputs.json`, `out/`) instead of scanning.

3. **All workflow inputs must be staged under the run directory.** apptainer bind-mounts only
   paths under the cwd/run dir, which is why `scripts/launch.sh` → `process_input_config.py`
   copies, merges, and tag-strips input BAMs into `<work_dir>/inputs/`. **Do not hand
   `family.wdl` raw external BAM paths** — route new runs through `launch.sh`.

4. **Only large INS edits are currently supported** by the edit-QC analysis. The schema
   permits `SNV`/`DEL`, but those paths are not validated end-to-end — warn the user.

5. **`miniwdl.cfg` must exist before `launch.sh` will run.** `launch.sh` defaults to
   `<repo_root>/miniwdl.cfg` and aborts with "Default miniwdl.cfg not found" if it's missing —
   a very common first-run snag. There is **no repo-root cfg checked in**; templates live at
   `backends/hpc/miniwdl.cfg` (generic) and `backends/hpc/miniwdl.biohub.cfg` (biohub-tailored).
   Recommend the user keep their own at `~/.config/miniwdl.cfg`, but an agent can always point
   launch.sh at an in-repo template directly:
   `./scripts/launch.sh <config> --miniwdl-cfg backends/hpc/miniwdl.biohub.cfg`
   (or `cp backends/hpc/miniwdl.biohub.cfg <repo>/miniwdl.cfg`). `launch.sh` copies the chosen
   cfg into the work dir and rewrites its cache paths — don't hand-edit the work-dir copy.

6. **Don't run the workflow directly in the foreground, and don't skip the container build.**
   `launch.sh` Phase 1 prepulls/builds all container images (via `create_image_manifest.sh` +
   `populate_miniwdl_singularity_cache.sh`), including building the locally-built
   `knock-knock` and `report-generator` images (neither has a prebuilt/pullable container)
   into the same `--cache-dir` — never bypass it by calling `miniwdl run` on raw inputs. On a
   cold cache this phase can take **up to ~5 hours**; pass a shared `--cache-dir` across runs
   to avoid repeating it. A family run takes many hours on top of that, so launch it inside a
   **`screen`** (or `tmux`) session so it survives logout; don't background it in a way that
   dies with the shell. After a successful `--run`, `launch.sh` Phase 4 automatically
   generates the HTML QC report (`<work_dir>/reports/`) via the locally-built
   `report-generator` image — pass `--skip-report` to disable this.

7. **Activate the conda environment before invoking `launch.sh`, not after.**
   `launch.sh`'s input-processing phase (`process_input_config.py`) runs in the caller's
   current shell, so an unactivated environment means it silently uses the system python.
   `conda activate argus-lr-wdl` (see `environment.yml`) before running `launch.sh` or any
   manual `miniwdl run`.

## Disk & paths

- **The work dir must live under the cloned repo** (e.g. `<repo>/workflow_run_*`).
  apptainer bind-mounts only paths under the cwd/run dir, so inputs and outputs both have
  to sit there (see guardrail 3). `launch.sh --work-dir` accepts a name (created under the
  repo) or a full path — keep it inside the repo tree.
- **Plan for large disk.** Staged inputs are ~50 GB per sample (`<work_dir>/inputs/`), plus
  ~3 GB × 2 more per sample when a precomputed assembly haplotype is supplied (see
  `publication_Ngn2-KOLF-may/inputs/`). Outputs scale with sample count — budget **~2 TB**
  for a family run. The cache dirs (`miniwdl_cache/`, `miniwdl_tmp/`) add more on top.
- **Share the container cache across runs.** `launch.sh --cache-dir` defaults to a *per-run*
  `<work_dir>/miniwdl_cache`, so each new run re-pulls all SIFs. Point `--cache-dir` at a
  single repo-root location (e.g. `<repo>/miniwdl_cache`) so the singularity image cache is
  shared and phase 1 is a near-no-op after the first run.
- **Archive, then free space — but only after the run completes.**
  - The run dir's cached task outputs let miniwdl skip completed work on resubmit, so
    **do not delete the work dir while a run is in progress or may be resumed.**
  - Once a family run finishes, run `scripts/archive.sh <run_dir> [archive_base_dir]` to
    copy the final files out (archive storage can be **anywhere** — it is not bind-mounted).
    Staged inputs and full outputs are too large to leave in the repo tree after completion.
  - The archive is smaller than the live run dir: it omits intermediate files that are only
    needed for partial/resumed runs. Use `archive.sh -d` to delete source outputs after the
    copy verifies.

## File map

- `workflows/family.wdl` — entrypoint. Edit-QC sub-workflows under `workflows/edit-qc/`.
- `workflows/edit-qc/crispr_edit.schema.json` — **authoritative** schema for expected-edit JSON.
- `GRCh38.{ref,tertiary,somatic}_map.v3p1p0.template.tsv` — reference/resource map templates.
  - Note: tertiary annotation (slivar gnotate, svpack match) does not filter small
    variants; SV annotation removes only records under 50 bp. The `slivar_*` threshold keys in `GRCh38.tertiary_map.v3p1p0.template.tsv` are not read by the
    workflow and are set to values that exclude nothing; `scripts/fetch_resources.sh` rewrites
    them to those values. Record-removing steps are, in order: parent subtraction, high-quality
    filter, impact/frequency (small variants) or ACMG class (SVs) prioritization.
- `genbank_to_crispr_json.py` — Benchling GenBank → expected-edit JSON converter.
- `resources/manifest.tsv` — **single source of truth** for resource versions/URLs/checksums.
- `scripts/setup.sh` — one-time setup: download resources (delegates to fetch_resources.sh). Container images, including `knock-knock`, are built/prepulled separately by `launch.sh`.
- `scripts/fetch_resources.sh` — resumable parallel download of every resource in the manifest from its original host; writes the map files.
- `scripts/launch.sh` — stages inputs and (optionally `--run`) launches the workflow, then
  (unless `--skip-report`) auto-generates the HTML QC report on success.
- `scripts/process_input_config.py` — BAM merge/strip/stage, called by launch.sh.
- `scripts/create_image_manifest.sh` / `populate_miniwdl_singularity_cache.sh` — container prepull.
- `scripts/hifi-wgs-editing-qc-report/` — **submodule**: the `hifi-wgs-editing-qc-report` repo
  (separate dev cadence; `generate_reports.py` + its own `hifi-wgs-qc-report.def`). Built
  locally by `launch.sh` Phase 1 into a `report-generator` image, invoked in Phase 4.
- `my_inputs/` — real example input configs and expected-edit JSONs (use as references).
- `VERSION`, `CHANGELOG.md`, `scripts/bump_version.sh`, `scripts/lib_version.sh` — versioning (see "Versioning").
- `scripts/archive.sh` — copy a finished run's outputs to long-term archive storage.
- `docs/biohub-setup.md` — example HPC (SLURM) setup guide.

## Versioning

- **Pipeline version** lives in `VERSION` (`MAJOR.MINOR.PATCH`) and is independent of PacBio's
  numbering. Git tags are `wdl-vX.Y.Z`; a future Nextflow port will use `nf-vX.Y.Z`.
  `workflow_version` in `workflows/family.wdl` must match `VERSION`.
  - MAJOR: breaks existing input configs, outputs, or the expected-edit schema.
  - MINOR: new analyses or outputs. PATCH: fixes, container or report pin bumps.
- **Releases:** add entries under `## Unreleased` in `CHANGELOG.md` as part of each PR, then run
  `scripts/bump_version.sh {major|minor|patch}` on `main`. It edits `VERSION`, `family.wdl`, and
  the changelog, commits, and creates the tag. It does not push. Don't edit `VERSION` by hand.
- **Resources** are versioned separately in `resources/manifest.tsv`:
  - `manifest_version` (CalVer) names the resource set.
  - `manifest_schema` (integer) is bumped only when the pipeline must change to consume the
    resources (format/column change, new required resource, renamed map key). Update
    `REQUIRED_MANIFEST_SCHEMA` in `scripts/lib_version.sh` in the same change.
    `launch.sh` and `fetch_resources.sh` abort on a mismatch.
- **Report** (`scripts/hifi-wgs-editing-qc-report`) has its own tags. The submodule pointer must
  be on a tag at release time; `bump_version.sh` refuses otherwise.
- **Per-run record:** `launch.sh` writes `<work_dir>/versions.tsv` (pipeline, manifest, report,
  knock-knock, wdl-common versions).
- Releases before 1.0.0 were tagged retroactively and are 0.x. PacBio upstream base versions
  are recorded in `CHANGELOG.md` only.

## Keeping the pipeline up to date

This repo uses git submodules (`workflows/wdl-common`, `scripts/hifi-wgs-editing-qc-report`).
To check for and pull updates:

```bash
git -C <repo> fetch && git -C <repo> status   # see if behind the remote
git -C <repo> pull --recurse-submodules        # update, including submodules
git -C <repo> submodule update --init --recursive
```

After pulling, container image pins or reference versions may have changed — re-run
`scripts/create_image_manifest.sh` (launch.sh does this automatically) and check whether
`scripts/setup.sh` needs re-running for new reference files.

## Common failure: missing submodule

If a run immediately errors on an import like:

```
(workflows/family.wdl Ln 3 Col 1) Failed to import wdl-common/wdl/workflows/backend_configuration/backend_configuration.wdl
[Errno 2] No such file or directory: 'wdl-common/wdl/workflows/backend_configuration/backend_configuration.wdl'
```

the `workflows/wdl-common` submodule isn't checked out. Fix with:

```bash
git submodule update --init --recursive
```

Similarly, if `launch.sh` prints `scripts/hifi-wgs-editing-qc-report submodule not
initialized` and skips Phase 4, the report-generator submodule isn't checked out — same fix.
This one is non-fatal (the workflow run itself still proceeds), unlike the `wdl-common`
import failure above.

## Skills

- **`prepare-edit-inputs`** — build & validate a run's input config and expected-edit JSONs
  (GenBank conversion, ref-map placeholder fixes, dbNSFP licensing, assembly reuse). Invoke
  whenever a user is setting up a new run or preparing input data.
- **`run-and-monitor`** — launch via `launch.sh` (which now auto-generates the HTML QC report
  via the `hifi-wgs-editing-qc-report` submodule's `generate_reports.py` on success), monitor
  logs sanely, triage failures (when to auto-resubmit vs escalate), and re-run report
  generation manually when needed. Invoke when running, debugging, or reporting on a workflow.
