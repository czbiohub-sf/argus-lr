<h1 align="center"><img width="500px" src="images/pipeline-overview.svg" alt="Argus LR pipeline overview"/></h1>

<h1 align="center">Argus LR</h1>

<p align="center"><em>(formerly HiFi-human-WGS-editing-QC-WDL)</em></p>

QC pipeline for HiFi WGS CRISPR-editing experiments (HDR knock-ins on PacBio long reads), using [Workflow Description Language (WDL)](https://openwdl.org/).

## Provenance

Argus LR is built on top of PacBio's
[HiFi-human-WGS-WDL](https://github.com/PacificBiosciences/HiFi-human-WGS-WDL) pipeline, which
provides the underlying germline/somatic joint variant-calling workflow for PacBio HiFi WGS
data. Argus LR is an independently maintained pipeline purpose-built for QC of CRISPR-editing
experiments in a research cell-line engineering setting: validating HDR knock-ins, checking for
off-target edits and loss-of-heterozygosity around the cut site, and classifying edit outcomes (via
[knock-knock](https://github.com/jeffhussmann/knock-knock)), on top of the inherited
variant-calling core. Argus LR is not affiliated with or endorsed by Pacific Biosciences. 

- Most Docker images used by this workflow are defined in PacBio's [wdl-dockerfiles repo](https://github.com/PacificBiosciences/wdl-dockerfiles) and hosted in PacBio's [quay.io repo](https://quay.io/organization/pacbio). The `knock-knock` and `report-generator` images have no published equivalent and are built locally by `launch.sh` before the run starts; on a cold cache that build can take several hours.
- Common tasks that may be reused within or between workflows are defined in PacBio's [wdl-common repo](https://github.com/PacificBiosciences/wdl-common). Note: `wdl-common` is inherited from upstream and not actively maintained by Argus LR.

## Workflow

**Only the `family` workflow is supported.** It analyzes a cohort of related samples, the
shape of a typical CRISPR editing experiment:
- Parental (wild-type) samples
- Edited clones derived from the parent
- Optional additional family relationships

The workflow runs standard germline/somatic variant calling on the cohort, plus CRISPR
edit-specific QC for any sample with an `expected_edit` file in its input configuration:
on-target edit validation against the parental baseline, off-target and
loss-of-heterozygosity checks around the cut site, and outcome classification via knock-knock.

**Only large `INS` (knock-in) edits are supported end-to-end.** The schema also accepts `DEL`
and `SNV`, but those paths aren't validated. See
[docs/crispr_edit_schema.md](docs/crispr_edit_schema.md#edit-types).

**Workflow entrypoint**: [workflows/family.wdl](workflows/family.wdl)

## Setup

Argus LR uses git submodules for common tasks. To clone the repository with submodules:

```bash
git clone --recurse-submodules \
  git@github.com:czbiohub-sf/argus-lr.git
```

**For biohub-specific setup instructions** including conda environment setup, reference data download, and running the pipeline, see [docs/biohub-setup.md](docs/biohub-setup.md).

## Resource requirements

The most resource-heavy step in the workflow requires 64 cpu cores and 256 GB of RAM. Ensure that the backend environment you're using has enough quota to run the workflow.

On some backends, you may be able to make use of a GPU to accelerate the DeepVariant step.  The GPU is not required, but it can significantly speed up the workflow.  If you have access to a GPU, you can set the `gpu` parameter to `true` in the inputs JSON file.

## Reference datasets and associated workflow files

Reference datasets are distributed as a single frozen bundle fetched by `./scripts/setup.sh`; see
[Workflow inputs](#workflow-inputs) below.

## Setting up and executing the workflow

1. [Set up the execution environment](#execution-environment)
2. [Fill out the inputs JSON file for your cohort](#filling-out-the-inputs-json)
3. [Run the workflow](#running-the-workflow)

### Execution environment

Argus LR targets **[`miniwdl`](https://miniwdl.readthedocs.io/en/latest/getting_started.html) with
apptainer/singularity on an HPC SLURM cluster**, via the
[`miniwdl-slurm`](https://github.com/miniwdl-ext/miniwdl-slurm) plugin. That is the configuration
the pipeline is developed and tested against, and the one the documentation assumes. See
[docs/backend-hpc.md](./docs/backend-hpc.md) for cluster setup and
[docs/biohub-setup.md](./docs/biohub-setup.md) for a worked example.

A `miniwdl.cfg` is required before `launch.sh` will run. Templates live at
[backends/hpc/miniwdl.cfg](./backends/hpc/miniwdl.cfg) (generic) and
[backends/hpc/miniwdl.biohub.cfg](./backends/hpc/miniwdl.biohub.cfg); point `launch.sh` at one with
`--miniwdl-cfg`, or keep your own at `~/.config/miniwdl.cfg`.

Other (cloud) backends are inherited from upstream and **not maintained here**.  Expect some manual launch configuration.

### Filling out the inputs JSON

The input to a workflow run is defined in JSON format. Use [example_input_config.json](example_inputs/example_input_config.json) as a template.

Key steps:
1. Define your samples with their HiFi read BAM files
2. Specify family relationships (parent/child)
3. For CRISPR-edited samples, provide an `expected_edit` JSON file path
4. Point to your local reference map files (after running `./scripts/setup.sh`)

See [docs/biohub-setup.md](docs/biohub-setup.md) for detailed instructions.

**Automated workflow setup**: Argus LR includes a `launch.sh` script that automates file staging and workflow setup. See [scripts/README.md](scripts/README.md) for details.

### Running the workflow

**Recommended approach** using the automated launcher script:

```bash
# Activate the conda environment first: launch.sh's input-processing step
# (process_input_config.py) runs in this shell and needs the env's python.
conda activate argus-lr-wdl

# 1. Setup and stage inputs (with automatic workflow execution)
./scripts/launch.sh my_input_config.json --work-dir my_analysis_name --run

# Or setup only, run workflow manually later
./scripts/launch.sh my_input_config.json --work-dir my_analysis_name
bash my_analysis_name/run_workflow.sh
```

See [scripts/README.md](scripts/README.md) for detailed launcher script documentation.

#### Run directly using miniwdl (HPC with SLURM)

If not using the launcher script, you can run miniwdl directly, but note that inputs must
already be staged under the run directory, which is what `launch.sh` exists to do:

```bash
miniwdl run --verbose \
  --cfg miniwdl.cfg \
  --dir output_directory \
  workflows/family.wdl \
  -i input_config.json
```

A family run takes many hours, so launch it inside a `screen` or `tmux` session.

### Generating QC reports

After a successful `--run`, `launch.sh` generates the HTML QC report automatically into
`<work_dir>/reports/`. Pass `--skip-report` to disable it.

The report generator lives in a separate repository,
[hifi-wgs-editing-qc-report](https://github.com/czbiohub-sf/hifi-wgs-editing-qc-report), included
here as the `scripts/hifi-wgs-editing-qc-report` submodule and built into a `report-generator`
image alongside the workflow's other containers. If the submodule isn't checked out, `launch.sh`
says so and skips report generation while still running the workflow itself.

To regenerate a report later, or to build one from an archived run, invoke the generator directly:

```bash
python generate_reports.py <pipeline_output_dir> -o <report_output_dir>
```

`<pipeline_output_dir>` can be a live `<work_dir>/outputs/_LAST` or (recommended, once the run
is done) the output of `scripts/archive.sh <work_dir> <archive_dir>`. The archive script
rewrites recorded output paths to be relative, so the archive is a self-contained input for
report generation. The result is static HTML you can open directly in a browser. See
[docs/biohub-setup.md](docs/biohub-setup.md#generating-reports) for the full walkthrough.

## Workflow inputs

Workflow inputs for the family entrypoint are described in [family](./docs/family.md) documentation.

At a high level, we have two types of input files:

- **Map files** (TSV format) describe reference data and resources used for every workflow execution:
  - `ref_map_file`: Reference genome FASTA, indices, and core annotation files
  - `tertiary_map_file`: Population VCFs, SV databases, and tertiary analysis resources
  - `somatic_map_file`: Somatic variant calling resources

- **Input configuration JSON** describes the samples to analyze and their relationships:
  - Sample metadata (ID, sex, affected status, family relationships)
  - Paths to HiFi read BAM files
  - **For CRISPR editing experiments**: `expected_edit` field defining anticipated genomic changes

**Example input configuration**:
```json
{
  "humanwgs_family.family": {
    "family_id": "EXAMPLE_FAM",
    "samples": [
      {
        "sample_id": "parent",
        "hifi_reads": ["/path/to/parent.bam"],
        "sex": "FEMALE",
        "affected": false
      },
      {
        "sample_id": "edited_clone1",
        "hifi_reads": ["/path/to/clone1.bam"],
        "sex": "FEMALE",
        "affected": true,
        "mother_id": "parent",
        "expected_edit": "/path/to/edits.json"
      }
    ]
  },
  "humanwgs_family.backend": "HPC",
  "humanwgs_family.ref_map_file": "/path/to/GRCh38.ref_map.tsv",
  "humanwgs_family.tertiary_map_file": "/path/to/GRCh38.tertiary_map.tsv",
  "humanwgs_family.somatic_map_file": "/path/to/GRCh38.somatic_map.tsv"
}
```

See [example_expected_edit.json](example_inputs/example_expected_edit.json) for the expected edit file format, or use the provided `genbank_to_crispr_json.py` helper script to generate edit descriptions from GenBank files.

The resource bundle containing the GRCh38 reference and the other files used by this workflow is a
single frozen archive on Zenodo:

[<img src="https://zenodo.org/badge/DOI/10.5281/zenodo.20856447.svg" alt="10.5281/zenodo.20856447">](https://zenodo.org/records/20856447)

Run `./scripts/setup.sh` to fetch it. The download is resumable and checksum-verified, and on
completion it writes ready-to-use map files at the repository root —
`GRCh38.ref_map.v3p1p0.template.tsv`, `GRCh38.tertiary_map.v3p1p0.template.tsv`, and
`GRCh38.somatic_map.v3p1p0.template.tsv`.

One exception: dbNSFP is license-gated and cannot be redistributed in the bundle. Supply it
with `scripts/fetch_resources.sh --dbnsfp`, which patches the somatic map in place
without re-downloading anything else. Until then the workflow skips
the annotation steps that depend on them.

Resource versions, URLs, and checksums are pinned in [resources/manifest.tsv](resources/manifest.tsv).

# Tool versions and Docker images

Docker image definitions used by this workflow can be found in PacBio's [wdl-dockerfiles repository](https://github.com/PacificBiosciences/wdl-dockerfiles). Images are hosted in PacBio's [quay.io repo](https://quay.io/organization/pacbio). Docker images used in the workflow are pinned to specific versions by referring to their digests rather than tags. The exceptions are `knock-knock` and `report-generator`, which are built locally from `knock-knock.def` and the report submodule's `hifi-wgs-qc-report.def`.

The Docker image used by a particular step of the workflow can be identified by looking at the `docker` key in the `runtime` block for the given task. Images can be referenced in the following table by looking for the name after the final `/` character and before the `@sha256:...`. For example, the image referred to here is "align_hifiasm":
> ~{runtime_attributes.container_registry}/pb_wdl_base@sha256:4b889a1f ... b70a8e87

Tool versions and Docker images used in these workflows can be found in the [tools and containers](./docs/tools_containers.md) documentation.

---

## DISCLAIMER

TO THE GREATEST EXTENT PERMITTED BY APPLICABLE LAW, THIS SOFTWARE AND ITS CONTENT, INCLUDING ALL SOFTWARE, SOFTWARE CODE, AND DATA, ARE PROVIDED "AS IS," WITH ALL FAULTS, WITH NO REPRESENTATIONS OR WARRANTIES OF ANY KIND, EITHER EXPRESS OR IMPLIED, INCLUDING, BUT NOT LIMITED TO, ANY WARRANTIES OF MERCHANTABILITY, SATISFACTORY QUALITY, NON-INFRINGEMENT OR FITNESS FOR A PARTICULAR PURPOSE. ALL WARRANTIES ARE REJECTED AND DISCLAIMED. YOU ASSUME TOTAL RESPONSIBILITY AND RISK FOR YOUR USE OF THE FOREGOING. THE MAINTAINERS ARE NOT OBLIGATED TO PROVIDE ANY SUPPORT FOR ANY OF THE FOREGOING, AND ANY SUPPORT THAT IS PROVIDED IS SIMILARLY PROVIDED WITHOUT REPRESENTATION OR WARRANTY OF ANY KIND. NO ORAL OR WRITTEN INFORMATION OR ADVICE SHALL CREATE A REPRESENTATION OR WARRANTY OF ANY KIND. ANY REFERENCES TO SPECIFIC PRODUCTS OR SERVICES DO NOT CONSTITUTE OR IMPLY A RECOMMENDATION OR ENDORSEMENT.

See [NOTICE.md](NOTICE.md) for licensing and attribution details regarding code inherited from PacBio's HiFi-human-WGS-WDL pipeline.
