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

- Docker images used by this workflow are defined in [the wdl-dockerfiles repo](../../../wdl-dockerfiles). Images are hosted in PacBio's [quay.io repo](https://quay.io/organization/pacbio).
- Common tasks that may be reused within or between workflows are defined in [the wdl-common repo](../../../wdl-common). Note: `wdl-common` is inherited from upstream and not actively maintained by Argus LR.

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

Reference datasets are hosted publicly for use in the pipeline. For data locations, see the backend-specific documentation and template inputs files for each backend with paths to publicly hosted reference files filled out.

## Setting up and executing the workflow

1. [Select a backend environment](#selecting-a-backend)
2. [Configure a workflow execution engine in the chosen environment](#configuring-a-workflow-engine-and-container-runtime)
3. [Fill out the inputs JSON file for your cohort](#filling-out-the-inputs-json)
4. [Run the workflow](#running-the-workflow)

### Selecting a backend

The workflow can be run on Azure, AWS, GCP, or HPC. Your choice of backend will largely be determined by the location of your data.

For backend-specific configuration, see the relevant documentation:

- [Azure](./docs/backend-azure.md)
- [AWS](./docs/backend-aws-healthomics.md)
- [GCP](./docs/backend-gcp.md)
- [HPC](./docs/backend-hpc.md)

### Configuring a workflow engine and container runtime

An execution engine is required to run workflows. Two popular engines for running WDL-based workflows are [`miniwdl`](https://miniwdl.readthedocs.io/en/latest/getting_started.html) and [`Cromwell`](https://cromwell.readthedocs.io/en/stable/tutorials/FiveMinuteIntro/).

Because workflow dependencies are containerized, a container runtime is required. This workflow has been tested with [Docker](https://docs.docker.com/get-docker/) and [Singularity](https://docs.sylabs.io/guides/3.10/user-guide/) container runtimes.

See the backend-specific documentation for details on setting up an engine.

| Engine | [Azure](./docs/backend-azure.md) | [AWS](./docs/backend-aws-healthomics.md) | [GCP](./docs/backend-gcp.md) | [HPC](./docs/backend-hpc.md) |
| :- | :- | :- | :- | :- |
| [**miniwdl**](https://github.com/chanzuckerberg/miniwdl#scaling-up) | _Unsupported_ | Supported via [AWS HealthOmics](https://aws.amazon.com/healthomics/) | _Unsupported_ | (SLURM only) Supported via the [`miniwdl-slurm`](https://github.com/miniwdl-ext/miniwdl-slurm) plugin |
| [**Cromwell**](https://cromwell.readthedocs.io/en/stable/backends/Backends/) | Supported via [Cromwell on Azure](https://github.com/microsoft/CromwellOnAzure) | _Unsupported_ | Supported via Google's [Pipelines API](https://cromwell.readthedocs.io/en/stable/backends/Google/) | Supported - [Configuration varies depending on HPC infrastructure](https://cromwell.readthedocs.io/en/stable/tutorials/HPCIntro/) |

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

If not using the launcher script, you can run miniwdl directly:

```bash
miniwdl run --verbose \
  --cfg miniwdl.cfg \
  --dir output_directory \
  workflows/family.wdl \
  -i input_config.json
```

**Note**: Argus LR is primarily tested with miniwdl on HPC/SLURM environments. Support for other backends (Azure, GCP, AWS) may be limited.

### Generating QC reports

HTML QC reports are generated by a separate repository,
[hifi-wgs-editing-qc-report](https://github.com/czbiohub-sf/hifi-wgs-editing-qc-report); it is
not part of Argus LR and not invoked by `launch.sh`. Clone it and install/activate its own
environment, then point it at a finished run's output directory:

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

The resource bundle containing the GRCh38 reference and other files used in this workflow can be downloaded from Zenodo:

[<img src="https://zenodo.org/badge/DOI/10.5281/zenodo.17086906.svg" alt="10.5281/zenodo.17086906">](https://zenodo.org/records/17086906)

Template map files are provided at the repository root: `GRCh38.ref_map.v3p1p0.template.tsv`, `GRCh38.tertiary_map.v3p1p0.template.tsv`, and `GRCh38.somatic_map.v3p1p0.template.tsv`. After downloading the reference bundle, update the paths in these templates to point to your local copies.

# Tool versions and Docker images

Docker images definitions used by this workflow can be found in [the wdl-dockerfiles repository](../../../wdl-dockerfiles/). Images are hosted in PacBio's [quay.io repo](https://quay.io/organization/pacbio). Docker images used in the workflow are pinned to specific versions by referring to their digests rather than tags.

The Docker image used by a particular step of the workflow can be identified by looking at the `docker` key in the `runtime` block for the given task. Images can be referenced in the following table by looking for the name after the final `/` character and before the `@sha256:...`. For example, the image referred to here is "align_hifiasm":
> ~{runtime_attributes.container_registry}/pb_wdl_base@sha256:4b889a1f ... b70a8e87

Tool versions and Docker images used in these workflows can be found in the [tools and containers](./docs/tools_containers.md) documentation.

---

## DISCLAIMER

TO THE GREATEST EXTENT PERMITTED BY APPLICABLE LAW, THIS SOFTWARE AND ITS CONTENT, INCLUDING ALL SOFTWARE, SOFTWARE CODE, AND DATA, ARE PROVIDED "AS IS," WITH ALL FAULTS, WITH NO REPRESENTATIONS OR WARRANTIES OF ANY KIND, EITHER EXPRESS OR IMPLIED, INCLUDING, BUT NOT LIMITED TO, ANY WARRANTIES OF MERCHANTABILITY, SATISFACTORY QUALITY, NON-INFRINGEMENT OR FITNESS FOR A PARTICULAR PURPOSE. ALL WARRANTIES ARE REJECTED AND DISCLAIMED. YOU ASSUME TOTAL RESPONSIBILITY AND RISK FOR YOUR USE OF THE FOREGOING. THE MAINTAINERS ARE NOT OBLIGATED TO PROVIDE ANY SUPPORT FOR ANY OF THE FOREGOING, AND ANY SUPPORT THAT IS PROVIDED IS SIMILARLY PROVIDED WITHOUT REPRESENTATION OR WARRANTY OF ANY KIND. NO ORAL OR WRITTEN INFORMATION OR ADVICE SHALL CREATE A REPRESENTATION OR WARRANTY OF ANY KIND. ANY REFERENCES TO SPECIFIC PRODUCTS OR SERVICES DO NOT CONSTITUTE OR IMPLY A RECOMMENDATION OR ENDORSEMENT.

See [NOTICE.md](NOTICE.md) for licensing and attribution details regarding code inherited from PacBio's HiFi-human-WGS-WDL pipeline.
