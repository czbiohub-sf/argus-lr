version 1.1
import "humanwgs_structs.wdl"
import "wdl-common/wdl/workflows/backend_configuration/backend_configuration.wdl" as BackendConfiguration
import "process_trgt_catalog/process_trgt_catalog.wdl" as ProcessTrgtCatalog
import "upstream/upstream.wdl" as Upstream
import "joint/joint.wdl" as Joint
import "downstream/downstream.wdl" as Downstream
import "wdl-common/wdl/tasks/bcftools.wdl" as Bcftools
import "wdl-common/wdl/tasks/trgt.wdl" as Trgt
import "tertiary/tertiary.wdl" as TertiaryAnalysis
import "wdl-common/wdl/tasks/utilities.wdl" as Utilities
import "edit-qc/bcftools_aux.wdl" as Bcftools_aux
import "edit-qc/bcftools_norm.wdl" as Bcftools_norm
import "edit-qc/truvari_parent_filter.wdl" as TruvariParentFilter
import "edit-qc/crispr_edit_qc.wdl" as CrisprEditQC
import "edit-qc/crispr_edit_tasks.wdl" as CrisprEditTasks
import "edit-qc/crispr_edit_consensus.wdl" as CrisprEditConsensus
import "edit-qc/plot_cnv.wdl" as PlotCNV
import "edit-qc/offtarget.wdl" as OffTarget
import "edit-qc/knock_knock.wdl" as KnockKnock
import "edit-qc/loh.wdl" as LOH
import "edit-qc/exogenous_search.wdl" as ExogenousSearch
import "edit-qc/exogenous_query_build.wdl" as ExogenousQueryBuild
import "somatic_ports/somatic_annotation.wdl" as Somatic_annotation

workflow humanwgs_family {
  meta {
    description: "Argus LR: QC pipeline for HiFi human WGS CRISPR-editing experiments, built on PacBio's HiFi-human-WGS-WDL joint-calling pipeline."
  }

  parameter_meta {
    family: {
      name: "Family struct describing samples, relationships, and unaligned BAM paths"
    }
    phenotypes: {
      name: "Comma-delimited list of HPO codes for phenotypes"
    }
    ref_map_file: {
      name: "TSV containing reference genome file paths; must match backend"
    }
    tertiary_map_file: {
      name: "TSV containing tertiary analysis file paths and thresholds; must match backend"
    }
    somatic_map_file: {
      name: "TSV containing somatic analysis file paths; must match backend"
    }
    max_reads_per_alignment_chunk: {
      name: "Maximum reads per alignment chunk"
    }
    pharmcat_min_coverage: {
      name: "Minimum coverage for PharmCAT"
    }
    glnexus_mem_gb: {
      name: "Override GLnexus memory request (GB)"
    }
    gpu: {
      name: "Use GPU when possible"
    }
    backend: {
      name: "Backend where the workflow will be executed",
      choices: ["GCP", "Azure", "AWS-HealthOmics", "HPC"]
    }
    zones: {
      name: "Zones where compute will take place; required if backend is set to 'GCP'"
    }
    cpuPlatform: {
      help: "Optional minimum CPU platform to use for tasks on GCP"
    }
    gpuType: {
      name: "GPU type to use; required if gpu is set to `true` for cloud backends; must match backend"
    }
    container_registry: {
      name: "Container registry where workflow images are hosted. If left blank, PacBio's public Quay.io registry will be used. Must be set if backend is set to 'AWS-HealthOmics'"
    }
    preemptible: {
      name: "Where possible, run tasks preemptibly"
    }
    debug_version: {
      name: "Debug version for testing purposes"
    }
    exogenous_search: {
      name: "Run the exogenous sequence search; searches every sample, including parental/WT, for design payloads, backbone, and user-supplied reagent sequences"
    }
    exogenous_query_fasta: {
      name: "Family-wide extra exogenous query FASTA (lab vector panel, mycoplasma, etc.); searched in every sample alongside per-sample design/reagent sequences"
    }
    exogenous_min_query_bp: {
      name: "Hard floor on exogenous query length (bp); shorter queries fail at config time. Must match the same-named key read by scripts/process_input_config.py"
    }
    exogenous_short_query_bp: {
      name: "At or below this length (bp), an exogenous query is routed to the blastn-short engine instead of minimap2/blastn. Must match the same-named key read by scripts/process_input_config.py"
    }
    exogenous_short_max_mismatch: {
      name: "Maximum absolute mismatch count for a short-tier exogenous query hit to be retained"
    }
    exogenous_max_native_loci: {
      name: "Short exogenous queries with more genome matches than this are flagged low_discrimination"
    }
    exogenous_min_hit_bp: {
      name: "Minimum alignment length (bp) for a long-tier exogenous query hit to be retained"
    }
    exogenous_min_identity: {
      name: "Minimum percent identity (0-1) for the long-tier exogenous query blastn pass"
    }
    exogenous_min_informative_bp: {
      name: "Minimum length (bp) for an exogenous query subinterval with no genomic match to count as informative"
    }
    exogenous_min_informative_fraction: {
      name: "Long exogenous queries with informative_fraction below this are flagged low_discrimination"
    }
    exogenous_min_supporting_reads: {
      name: "Minimum alt AD for a non-0/0 genotype to be tiered 'called' rather than 'trace' in the exogenous search"
    }
    exogenous_on_target_window_bp: {
      name: "A hit within this many bp of any edits[].target in the run is locus_class=on_target"
    }
    exogenous_offtarget_window_bp: {
      name: "A hit within this many bp of a GuideScan2-predicted off-target site is locus_class=predicted_offtarget"
    }
    exogenous_min_anchor_bp: {
      name: "Read path: minimum contiguous genomic sequence a read must carry for its anchor to place the exogenous material it holds; below this the read is unplaced"
    }
    exogenous_anchor_min_mapq: {
      name: "Read path: minimum anchor MAPQ for a read to localize an integration; below this the read is unplaced"
    }
    exogenous_include_homology_arms: {
      name: "Include left_ha/right_ha as class=homology_arm exogenous queries (informational only; set false to drop entirely)"
    }
  }

  input {
    Family family

    String phenotypes = "HP:0000001"

    File ref_map_file
    File? tertiary_map_file
    File somatic_map_file

    Int max_reads_per_alignment_chunk = 500000
    Int pharmcat_min_coverage = 10
    Int? glnexus_mem_gb

    Boolean gpu = false

    # Exogenous sequence search
    Boolean exogenous_search = true
    File?   exogenous_query_fasta
    Int     exogenous_min_query_bp = 25
    Int     exogenous_short_query_bp = 150
    Int     exogenous_short_max_mismatch = 2
    Int     exogenous_max_native_loci = 5
    Int     exogenous_min_hit_bp = 150
    Float   exogenous_min_identity = 0.90
    Int     exogenous_min_informative_bp = 100
    Float   exogenous_min_informative_fraction = 0.20
    Int     exogenous_min_supporting_reads = 2
    Int     exogenous_on_target_window_bp = 10000
    Int     exogenous_offtarget_window_bp = 1000
    Int     exogenous_min_anchor_bp = 500
    Int     exogenous_anchor_min_mapq = 20
    Boolean exogenous_include_homology_arms = true

    # Backend configuration
    String backend
    String? zones
    String? cpuPlatform
    String? gpuType
    String? container_registry

    Boolean preemptible = true

    String? debug_version
  }

  call BackendConfiguration.backend_configuration {
    input:
      backend            = backend,
      zones              = zones,
      cpuPlatform        = cpuPlatform,
      gpuType            = gpuType,
      container_registry = container_registry
  }

  RuntimeAttributes default_runtime_attributes = if preemptible then backend_configuration.spot_runtime_attributes else backend_configuration.on_demand_runtime_attributes

  Map [String, String] ref_map = read_map(ref_map_file)

  call ProcessTrgtCatalog.process_trgt_catalog {
    input:
      trgt_catalog               = ref_map["trgt_tandem_repeat_bed"],  # !FileCoercion
      ref_fasta                  = ref_map["fasta"],                   # !FileCoercion
      ref_index                  = ref_map["fasta_index"],             # !FileCoercion
      default_runtime_attributes = default_runtime_attributes
  }

  # Generate guidescan index for off-target analysis
  call OffTarget.guidescan_index {
    input:
      ref_fasta          = ref_map["fasta"],              # !FileCoercion
      index_name         = "hg38",
      runtime_attributes = default_runtime_attributes
  }

  Boolean single_sample = length(family.samples) == 1

  Map[String, String] pedigree_sex = {
    "MALE": "1",
    "FEMALE": "2",
    "": "."
  }

  #############################################################
  # Exogenous sequence search: run-wide query set.
  # Not gated on defined(expected_edit): the union query set must include
  # parental/WT samples as the negative control / label-swap detector.
  # Built before the per-sample scatters because crispr_edit_qc recruits
  # reads with it.
  #############################################################

  # expected_edit_jsons/exogenous_sequences_fastas must be pre-filtered
  # (no None holes — WDL cannot interpolate Array[File?]) with a parallel
  # *_owners array giving the declaring sample_id at the same index.
  # Building both arrays from the same defined() check in the same scatter
  # keeps indices aligned; filtering them independently would silently
  # mis-attribute a payload to the wrong sample.
  scatter (exo_idx in range(length(family.samples))) {
    Array[File]   exogenous_edit_json_for_sample =
      if defined(family.samples[exo_idx].expected_edit)
      then [select_first([family.samples[exo_idx].expected_edit])]
      else []
    Array[String] exogenous_edit_owner_for_sample =
      if defined(family.samples[exo_idx].expected_edit)
      then [family.samples[exo_idx].sample_id]
      else []
    Array[File]   exogenous_sample_fasta_for_sample =
      if defined(family.samples[exo_idx].exogenous_sequences_fasta)
      then [select_first([family.samples[exo_idx].exogenous_sequences_fasta])]
      else []
    Array[String] exogenous_sample_fasta_owner_for_sample =
      if defined(family.samples[exo_idx].exogenous_sequences_fasta)
      then [family.samples[exo_idx].sample_id]
      else []
  }

  Array[File]   exogenous_expected_edit_jsons  = flatten(exogenous_edit_json_for_sample)
  Array[String] exogenous_expected_edit_owners = flatten(exogenous_edit_owner_for_sample)
  Array[File]   exogenous_sample_fastas        = flatten(exogenous_sample_fasta_for_sample)
  Array[String] exogenous_sample_fasta_owners  = flatten(exogenous_sample_fasta_owner_for_sample)

  # ensembl_gff comes from the tertiary map, only guaranteed to exist when
  # tertiary_map_file is supplied; gene annotation of genomic_other sites is
  # optional, so fall back to unset instead of requiring it here.
  File? exogenous_ensembl_gff =
    if defined(tertiary_map_file)
    then read_map(select_first([tertiary_map_file]))["ensembl_gff"]  # !FileCoercion
    else None

  # No-op rather than fail when the union query set would be empty: no
  # expected_edit, no sample reagent FASTA, and no family-wide extra FASTA.
  Boolean exogenous_union_nonempty =
    length(exogenous_expected_edit_jsons) > 0
    || length(exogenous_sample_fastas) > 0
    || defined(exogenous_query_fasta)

  if (exogenous_search && exogenous_union_nonempty) {
    call ExogenousQueryBuild.exogenous_query_build {
      input:
        expected_edit_jsons        = exogenous_expected_edit_jsons,
        expected_edit_owners       = exogenous_expected_edit_owners,
        exogenous_sequences_fastas = exogenous_sample_fastas,
        exogenous_sequences_owners = exogenous_sample_fasta_owners,
        exogenous_query_fasta      = exogenous_query_fasta,
        ref_fasta                  = ref_map["fasta"],        # !FileCoercion
        ref_fasta_index            = ref_map["fasta_index"],  # !FileCoercion
        include_homology_arms      = exogenous_include_homology_arms,
        min_query_bp               = exogenous_min_query_bp,
        short_query_bp             = exogenous_short_query_bp,
        max_native_loci            = exogenous_max_native_loci,
        min_informative_bp         = exogenous_min_informative_bp,
        min_informative_fraction   = exogenous_min_informative_fraction,
        runtime_attributes         = default_runtime_attributes
    }
  }

  ####################################
  # 1a) UPSTREAM: per‐sample calls  #
  ####################################
  scatter (sample in family.samples) {
    String sample_id = sample.sample_id
    Boolean is_trio_kid = defined(sample.father_id) && defined(sample.mother_id)  # !UnusedDeclaration
    Boolean is_duo_kid = defined(sample.father_id) != defined(sample.mother_id)   # !UnusedDeclaration

    call Upstream.upstream {
      input:
        sample_id                     = sample.sample_id,
        sex                           = sample.sex,
        hifi_reads                    = sample.hifi_reads,
        fail_reads                    = sample.fail_reads,
        fail_reads_bed             = process_trgt_catalog.include_fail_reads_bed,
        fail_reads_bait_fasta      = process_trgt_catalog.fail_reads_bait_fasta,
        fail_reads_bait_index      = process_trgt_catalog.fail_reads_bait_index,
        ref_map_file                  = ref_map_file,
        max_reads_per_alignment_chunk = max_reads_per_alignment_chunk,
        single_sample                 = single_sample,
        gpu                           = gpu,
        precomputed_asm_hap1          = sample.precomputed_asm_hap1,
        precomputed_asm_hap2          = sample.precomputed_asm_hap2,
        default_runtime_attributes    = default_runtime_attributes
    }

    # write sample metadata similar to pedigree format
    # family_id, sample_id, father_id, mother_id, sex, affected
    Array[String] sample_metadata = [
      family.family_id,
      sample.sample_id,
      select_first([sample.father_id, "."]),
      select_first([sample.mother_id, "."]),
      pedigree_sex[upstream.inferred_sex],
      if sample.affected then "2" else "1"
    ]

    if (defined(sample.expected_edit)) {
      # Off-target analysis using guidescan (3 steps). Runs before crispr_edit_qc
      # so the predicted off-target BED is available to the exogenous search's
      # locus classification inside it.
      # Step 1: Create kmer CSV
      call OffTarget.create_kmer_csv {
        input:
          sample_id = sample.sample_id,
          crispr_edit_json = select_first([sample.expected_edit]),
          runtime_attributes = default_runtime_attributes
      }

      # Step 2: Enumerate off-targets with guidescan
      call OffTarget.guidescan_enumerate {
        input:
          sample_id = sample.sample_id,
          kmer_csv = create_kmer_csv.kmer_csv,
          index_forward = guidescan_index.index_forward,
          index_gs = guidescan_index.index_gs,
          index_reverse = guidescan_index.index_reverse,
          index_prefix = "hg38",
          mismatches = 4,
          threads = 24,
          runtime_attributes = default_runtime_attributes
      }

      # Step 3: Convert to BED format
      call OffTarget.convert_offtarget_to_bed {
        input:
          sample_id = sample.sample_id,
          offtarget_csv = guidescan_enumerate.offtarget_csv,
          crispr_edit_json = select_first([sample.expected_edit]),
          runtime_attributes = default_runtime_attributes
      }
    }

    # CRISPR edit QC. The on-target analysis inside it still requires an
    # expected_edit, but the workflow also carries the recruited-read exogenous
    # search, which runs for every sample: parentals are the negative control.
    if (defined(sample.expected_edit) || (exogenous_search && exogenous_union_nonempty)) {
      call CrisprEditQC.crispr_edit_qc {
        input:
          sample_id = sample.sample_id,
          fasta_reads = upstream.fasta_output,
          crispr_edit_json = sample.expected_edit,

          # Long tier only: the read path cannot recruit or seed a short query, so
          # short queries are searched on the insertionome alone.
          union_query_fasta                     = exogenous_query_build.query_long_fasta,
          exogenous_query_manifest_annotated_tsv = exogenous_query_build.query_manifest_annotated_tsv,
          exogenous_query_native_loci_bed       = exogenous_query_build.query_native_loci_bed,
          exogenous_query_informative_bed       = exogenous_query_build.query_informative_bed,
          ref_fasta                             = ref_map["fasta"],        # !FileCoercion
          ref_fasta_index                       = ref_map["fasta_index"],  # !FileCoercion
          expected_edit_jsons                   = exogenous_expected_edit_jsons,
          offtarget_bed                         = convert_offtarget_to_bed.offtarget_bed,
          ensembl_gff                           = exogenous_ensembl_gff,
          exogenous_on_target_window_bp         = exogenous_on_target_window_bp,
          exogenous_offtarget_window_bp         = exogenous_offtarget_window_bp,
          exogenous_min_supporting_reads        = exogenous_min_supporting_reads,
          exogenous_min_hit_bp                  = exogenous_min_hit_bp,
          exogenous_min_informative_bp          = exogenous_min_informative_bp,
          exogenous_min_anchor_bp               = exogenous_min_anchor_bp,
          exogenous_anchor_min_mapq             = exogenous_anchor_min_mapq,
          exogenous_min_identity                = exogenous_min_identity,

          runtime_attributes = default_runtime_attributes
      }
    }

    # CNVpytor Manhattan plot generation for all samples
    call PlotCNV.cnvpytor_plot {
      input:
        sample_id = sample.sample_id,
        aligned_bam = upstream.aligned_hifi_reads,
        aligned_bam_index = upstream.aligned_hifi_reads_index,
        runtime_attributes = default_runtime_attributes
    }
  }

    ####################################
    # 1b)         JOINT:                #
    ####################################
    # after your upstream scatter and single_sample Boolean…
  if (!single_sample) {
    call Joint.joint {
      input:
        family_id                  = family.family_id,
        sample_ids                 = sample_id,
        gvcfs                      = upstream.small_variant_gvcf,
        gvcf_indices               = upstream.small_variant_gvcf_index,
        discover_tars              = upstream.discover_tar,
        aligned_bams               = upstream.aligned_hifi_reads,
        aligned_bam_indices        = upstream.aligned_hifi_reads_index,
        ref_map_file               = ref_map_file,
        glnexus_mem_gb             = glnexus_mem_gb,
        default_runtime_attributes = default_runtime_attributes
    }
  }

  scatter (sample_index in range(length(family.samples))) {
    call Bcftools_aux.bcftools_merge_assembly_align as merge_sv_vcfs_align_assembly {
      input:
      vcfs        = select_all([upstream.large_sv_filtered_vcf[sample_index], select_all(select_first([joint.split_joint_structural_variant_vcfs,upstream.sv_vcf]))[sample_index]]),
      sample_id   = sample_id[sample_index],
      out_prefix  = "~{sample_id[sample_index]}.merged_structural_variants",
      runtime_attributes = default_runtime_attributes
    }
  }

    ####################################
    # 1c) DOWNSTREAM: per‐sample calls  #
    ####################################
  scatter (sample_index in range(length(family.samples))) {
    call Downstream.downstream {
      input:
        sample_id                  = sample_id[sample_index],
        sex                        = upstream.inferred_sex[sample_index],
        aligned_hifi_reads         = upstream.aligned_hifi_reads[sample_index],
        aligned_hifi_reads_index   = upstream.aligned_hifi_reads_index[sample_index],
        aligned_fail_reads         = upstream.aligned_fail_reads[sample_index],
        aligned_fail_reads_index   = upstream.aligned_fail_reads_index[sample_index],
        trgt_catalog               = process_trgt_catalog.full_catalog,
        small_variant_vcf          = select_first([joint.split_joint_small_variant_vcfs, upstream.small_variant_vcf])[sample_index],
        small_variant_vcf_index    = select_first([joint.split_joint_small_variant_vcf_indices, upstream.small_variant_vcf_index])[sample_index],
        sv_vcf                     = merge_sv_vcfs_align_assembly.merged_vcf[sample_index],
        sv_vcf_index               = merge_sv_vcfs_align_assembly.merged_vcf_index[sample_index],
        pharmcat_min_coverage      = pharmcat_min_coverage,
        ref_map_file               = ref_map_file,
        default_runtime_attributes = default_runtime_attributes
    }
  }

    #############################################################
    #       MERGING SVs and small variants ACROSS SAMPLES       #
    #############################################################


    if (!single_sample) {
        call Bcftools.bcftools_merge as merge_small_variant_vcfs {
          input:
            vcfs               = downstream.phased_small_variant_vcf,
            vcf_indices        = downstream.phased_small_variant_vcf_index,
            out_prefix         = "~{family.family_id}.joint.~{ref_map['name']}.small_variants.phased",
            runtime_attributes = default_runtime_attributes
        }

        call Bcftools.bcftools_merge as merge_sv_vcfs {
          input:
            vcfs               = downstream.phased_sv_vcf,
            vcf_indices        = downstream.phased_sv_vcf_index,
            out_prefix         = "~{family.family_id}.joint.~{ref_map['name']}.structural_variants.phased",
            runtime_attributes = default_runtime_attributes
        }

        call Trgt.trgt_merge {
          input:
            vcfs               = downstream.trgt_vcf,
            vcf_indices        = downstream.trgt_vcf_index,
            ref_fasta          = ref_map["fasta"],                              # !FileCoercion
            ref_index          = ref_map["fasta_index"],                        # !FileCoercion
            out_prefix         = "~{family.family_id}.merged.~{ref_map['name']}.trgt",
            runtime_attributes = default_runtime_attributes
        }
  }


  #############################################################
  # 3) Resolve parent IDs (sex-matched) for downstream use   #
  #############################################################

  # Lookup maps for downstream BAM access by sample ID
  Map[String, Int] sidx_by_id = as_map(zip(sample_id, range(length(sample_id))))

  scatter (sample_index in range(length(family.samples))) {
    # Sex matching: prefer same-sex parent, fall back to opposite-sex parent
    String? resolved_parent_id =
      if (family.samples[sample_index].sex == "MALE") then
        if (defined(family.samples[sample_index].father_id)) then select_first([family.samples[sample_index].father_id])
        else if (defined(family.samples[sample_index].mother_id)) then select_first([family.samples[sample_index].mother_id])
        else None
      else if (family.samples[sample_index].sex == "FEMALE") then
        if (defined(family.samples[sample_index].mother_id)) then select_first([family.samples[sample_index].mother_id])
        else if (defined(family.samples[sample_index].father_id)) then select_first([family.samples[sample_index].father_id])
        else None
      else
        if (defined(family.samples[sample_index].father_id)) then select_first([family.samples[sample_index].father_id])
        else if (defined(family.samples[sample_index].mother_id)) then select_first([family.samples[sample_index].mother_id])
        else None
  }

  #############################################################
  # 4) Edit-QC consensus, knock-knock, LOH                   #
  #    No dependency on tertiary or somatic resources.         #
  #    Uses original phased VCFs for accurate consensus.       #
  #############################################################

  scatter (sample_index in range(length(family.samples))) {
    # Consensus-based CRISPR edit annotation - runs only if expected_edit is provided
    if (defined(family.samples[sample_index].expected_edit)) {
      # Annotate MSA group consensus sequences with edit parts
      call CrisprEditConsensus.crispr_edit_consensus {
        input:
          sample_id        = sample_id[sample_index],
          consensus_fasta  = select_first([crispr_edit_qc.consensus_fasta[sample_index]]),
          crispr_edit_json = select_first([family.samples[sample_index].expected_edit]),
          runtime_attributes = default_runtime_attributes
      }

      # knock-knock HDR outcome classification (uses edit-QC filtered reads, no BAM dependency)
      call KnockKnock.knock_knock {
        input:
          sample_id          = sample_id[sample_index],
          crispr_edit_json   = select_first([family.samples[sample_index].expected_edit]),
          region_reads_fastq = select_first([crispr_edit_qc.filtered_reads_fastq[sample_index]]),
          ref_fasta          = ref_map["fasta"],        # !FileCoercion
          ref_fasta_index    = ref_map["fasta_index"],  # !FileCoercion
          runtime_attributes = default_runtime_attributes
      }

      # Parent: run edit QC at same locus (child's edit JSON) then annotate consensus
      if (defined(resolved_parent_id[sample_index])) {
        Int parent_idx_for_consensus = sidx_by_id[select_first([resolved_parent_id[sample_index]])]

        # Extract parent reads overlapping the edit region from the haplotagged BAM —
        # much faster than running the full minimap2 filter on the whole-genome FASTA.
        call CrisprEditTasks.extract_region_reads_fasta as parent_region_reads {
          input:
            haplotagged_bam       = downstream.merged_haplotagged_bam[parent_idx_for_consensus],
            haplotagged_bam_index = downstream.merged_haplotagged_bam_index[parent_idx_for_consensus],
            crispr_edit_json      = select_first([family.samples[sample_index].expected_edit]),
            sample_id             = select_first([resolved_parent_id[sample_index]]),
            runtime_attributes    = default_runtime_attributes
        }

        call CrisprEditQC.crispr_edit_qc as parent_edit_qc {
          input:
            sample_id                = select_first([resolved_parent_id[sample_index]]),
            pre_filtered_reads_fasta = parent_region_reads.region_reads_fasta,
            crispr_edit_json         = select_first([family.samples[sample_index].expected_edit]),
            runtime_attributes       = default_runtime_attributes
        }
        call CrisprEditConsensus.crispr_edit_consensus as parent_consensus {
          input:
            sample_id        = select_first([resolved_parent_id[sample_index]]),
            consensus_fasta  = select_first([parent_edit_qc.consensus_fasta]),
            crispr_edit_json = select_first([family.samples[sample_index].expected_edit]),
            runtime_attributes = default_runtime_attributes
        }

        call CrisprEditTasks.align_consensus_msa {
          input:
            child_consensus_fasta  = select_first([crispr_edit_qc.consensus_fasta[sample_index]]),
            parent_consensus_fasta = select_first([parent_edit_qc.consensus_fasta]),
            child_sample_id        = sample_id[sample_index],
            parent_sample_id       = select_first([resolved_parent_id[sample_index]]),
            crispr_edit_json       = select_first([family.samples[sample_index].expected_edit]),
            runtime_attributes     = default_runtime_attributes
        }
      }
    }

    # LOH check around cut site - needs expected_edit, guidescan cut site, a parent, and joint VCF
    if (defined(family.samples[sample_index].expected_edit)
        && defined(convert_offtarget_to_bed.expected_cut_site[sample_index])
        && defined(resolved_parent_id[sample_index])
        && defined(merge_small_variant_vcfs.merged_vcf)) {
      Int parent_idx_for_loh = sidx_by_id[select_first([resolved_parent_id[sample_index]])]
      call LOH.check_loh {
        input:
          sample_id          = sample_id[sample_index],
          parent_sample_idx  = parent_idx_for_loh,
          sample_idx         = sample_index,
          joint_vcf          = select_first([merge_small_variant_vcfs.merged_vcf]),
          joint_vcf_index    = select_first([merge_small_variant_vcfs.merged_vcf_index]),
          expected_cut_site  = select_first([convert_offtarget_to_bed.expected_cut_site[sample_index]]),
          cut_strand         = select_first([convert_offtarget_to_bed.expected_cut_strand[sample_index], "+"]),
          runtime_attributes = default_runtime_attributes
      }
    }
  }

  #############################################################
  # 4b) Exogenous sequence search: insertionome path. The read path runs
  #     inside crispr_edit_qc in the first scatter; this call handles the
  #     insertionome and must come after the downstream scatter, since it
  #     needs phased_sv_vcf / phased_small_variant_vcf.
  #############################################################

  if (exogenous_search && exogenous_union_nonempty) {
    call ExogenousSearch.exogenous_search as run_exogenous_search {
      input:
        sample_ids                   = sample_id,
        phased_sv_vcf                = downstream.phased_sv_vcf,
        phased_small_variant_vcf     = downstream.phased_small_variant_vcf,
        offtarget_beds               = convert_offtarget_to_bed.offtarget_bed,
        expected_edit_jsons          = exogenous_expected_edit_jsons,
        query_long_fasta             = select_first([exogenous_query_build.query_long_fasta]),
        query_short_fasta            = select_first([exogenous_query_build.query_short_fasta]),
        query_manifest_annotated_tsv = select_first([exogenous_query_build.query_manifest_annotated_tsv]),
        query_native_loci_bed        = select_first([exogenous_query_build.query_native_loci_bed]),
        query_informative_bed        = select_first([exogenous_query_build.query_informative_bed]),
        ensembl_gff                  = exogenous_ensembl_gff,
        min_query_bp                 = exogenous_min_query_bp,
        short_max_mismatch           = exogenous_short_max_mismatch,
        min_hit_bp                   = exogenous_min_hit_bp,
        min_informative_bp           = exogenous_min_informative_bp,
        min_identity                 = exogenous_min_identity,
        min_supporting_reads         = exogenous_min_supporting_reads,
        on_target_window_bp          = exogenous_on_target_window_bp,
        offtarget_window_bp          = exogenous_offtarget_window_bp,
        runtime_attributes           = default_runtime_attributes
    }
  }

  #############################################################
  # 5)                  Tertiary Analysis                     #
  #    Quality filtering: PASS, GQ>=20, DP>=6, pop-AF<=0.03   #
  #############################################################

  if (defined(tertiary_map_file)) {
    call TertiaryAnalysis.tertiary_analysis {
      input:
      sample_metadata            = sample_metadata,
      phenotypes                 = phenotypes,
      is_trio_kid                = is_trio_kid,
      is_duo_kid                 = is_duo_kid,
      small_variant_vcf          = select_first([merge_small_variant_vcfs.merged_vcf, downstream.phased_small_variant_vcf[0]]),
      small_variant_vcf_index    = select_first([merge_small_variant_vcfs.merged_vcf_index, downstream.phased_small_variant_vcf_index[0]]),
      sv_vcf                     = select_first([merge_sv_vcfs.merged_vcf, downstream.phased_sv_vcf[0]]),
      sv_vcf_index               = select_first([merge_sv_vcfs.merged_vcf_index, downstream.phased_sv_vcf_index[0]]),
      ref_map_file               = ref_map_file,
      tertiary_map_file          = select_first([tertiary_map_file]),
      default_runtime_attributes = default_runtime_attributes
    }

    # Count per-sample variants after quality filtering (tertiary)
    scatter (sample_index in range(length(family.samples))) {
      call Bcftools_aux.count_vcf_variants as count_tertiary_snv {
        input:
          vcf = select_first([tertiary_analysis.small_variant_filtered_vcf]),
          sample_id = sample_id[sample_index],
          runtime_attributes = default_runtime_attributes
      }
      call Bcftools_aux.count_vcf_variants as count_tertiary_sv {
        input:
          vcf = select_first([tertiary_analysis.sv_filtered_vcf]),
          sample_id = sample_id[sample_index],
          runtime_attributes = default_runtime_attributes
      }
    }
  }

  #############################################################
  # 6) Annotation & parent filtering                          #
  #    Consumes tertiary-filtered VCFs (quality-filtered).     #
  #    NOTE: truvari parent-filtering may partially overlap    #
  #    with slivar's segregation filters in tertiary, but both #
  #    are kept intentionally for their distinct outputs.       #
  #############################################################

  if (defined(tertiary_map_file) && defined(somatic_map_file)) {
    Map [String, String] somatic_map = read_map(somatic_map_file)

    # Normalize tertiary-filtered variants (quality-filtered input)
    call Bcftools_norm.bcftools_norm_split_multiallelic as normalize_small_variants {
      input:
      input_vcf           = select_first([tertiary_analysis.small_variant_filtered_vcf]),
      ref_fasta           = ref_map["fasta"],
      ref_fasta_index     = ref_map["fasta_index"],
      out_prefix          = "~{family.family_id}.small_variants.normalized",
      runtime_attributes  = default_runtime_attributes
    }

    call Bcftools_norm.bcftools_norm_split_multiallelic as normalize_sv {
      input:
      input_vcf           = select_first([tertiary_analysis.sv_filtered_vcf]),
      input_vcf_index     = select_first([tertiary_analysis.sv_filtered_vcf_index]),
      ref_fasta           = ref_map["fasta"],
      ref_fasta_index     = ref_map["fasta_index"],
      out_prefix          = "~{family.family_id}.sv.normalized",
      runtime_attributes  = default_runtime_attributes
    }

    call Somatic_annotation.make_splice_region_bed as spliceRegionBed {
      input:
      ref_gff = somatic_map["ref_gff"]  # !FileCoercion
    }

    call Somatic_annotation.filter_vcf_by_regions as filterSpliceRegions {
      input:
      input_vcf       = normalize_small_variants.normalized_vcf,
      input_vcf_index = normalize_small_variants.normalized_vcf_index,
      regions_bed     = spliceRegionBed.regions_bed,
      out_prefix      = "~{family.family_id}.small_variants.splice_regions"
    }

    call Somatic_annotation.spliceai_annotate as spliceaiGermline {
      input:
      input_vcf       = filterSpliceRegions.filtered_vcf,
      input_vcf_index = filterSpliceRegions.filtered_vcf_index,
      ref_fasta       = ref_map["fasta"],
      ref_fasta_index = ref_map["fasta_index"]
    }

    call Somatic_annotation.bgzip_and_index_vcf as bgzipSpliceAI {
      input:
      input_vcf = spliceaiGermline.spliceai_vcf
    }

    call Somatic_annotation.vep_annotate as annotateGermline {
      input:
      input_vcf           = normalize_small_variants.normalized_vcf,
      vep_cache           = somatic_map["vep_cache"],                           # !FileCoercion
      ref_fasta           = ref_map["fasta"],
      ref_fasta_index     = ref_map["fasta_index"],
      # dbNSFP is license-gated and may be absent (blank map entry); pass None
      # rather than coercing an empty string, so annotation skips LoF-dependent
      # scoring (incl. BCOR loss-of-function) instead of failing on a missing file.
      dbnsfp_file         = if somatic_map["dbnsfp_file"] != "" then somatic_map["dbnsfp_file"] else None,             # !FileCoercion
      dbnsfp_file_index   = if somatic_map["dbnsfp_file_index"] != "" then somatic_map["dbnsfp_file_index"] else None, # !FileCoercion
      clinvar_vcf         = somatic_map["clinvar_vcf"],                         # !FileCoercion
      clinvar_vcf_index   = somatic_map["clinvar_vcf_index"],                   # !FileCoercion
      threads             = 16
    }

    call Somatic_annotation.bcftools_annotate_spliceai as annotateSpliceAI {
      input:
      input_vcf       = annotateGermline.annotated_vcf,
      input_vcf_index = annotateGermline.annotated_vcf_index,
      spliceai_vcf    = bgzipSpliceAI.vcf,
      spliceai_vcf_index = bgzipSpliceAI.vcf_index
    }

    call TruvariParentFilter.truvari_collapse as truvari_collapse_sv {
      input:
      merged_vcf         = normalize_sv.normalized_vcf,
      merged_vcf_index   = normalize_sv.normalized_vcf_index,
      out_prefix         = "~{family.family_id}.sv.parent_filter",
      runtime_attributes = default_runtime_attributes
    }

    call TruvariParentFilter.bcftools_split_for_truvari as bcftools_split_sv {
      input:
      truvari_merge_vcf  = truvari_collapse_sv.truvari_merge_vcf,
      out_suffix         = "_sv",
      runtime_attributes = default_runtime_attributes
    }

    call TruvariParentFilter.truvari_consistency as truvari_consistency_sv {
      input:
      split_vcfs         = bcftools_split_sv.split_vcfs,
      split_vcfs_index   = bcftools_split_sv.split_vcfs_index,
      sample_order_file  = bcftools_split_sv.sample_order_file,
      out_prefix         = "~{family.family_id}.sv.parent_filter",
      runtime_attributes = default_runtime_attributes
    }

    call TruvariParentFilter.truvari_collapse as truvari_collapse_small_variants {
      input:
      merged_vcf         = annotateSpliceAI.annotated_vcf,
      merged_vcf_index   = annotateSpliceAI.annotated_vcf_index,
      out_prefix         = "~{family.family_id}.small_variants.parent_filter",
      runtime_attributes = default_runtime_attributes
    }

    call TruvariParentFilter.bcftools_split_for_truvari as bcftools_split_small_variants {
      input:
      truvari_merge_vcf  = truvari_collapse_small_variants.truvari_merge_vcf,
      out_suffix         = "_small_variant",
      runtime_attributes = default_runtime_attributes
    }

    call TruvariParentFilter.truvari_consistency as truvari_consistency_small_variants {
      input:
      split_vcfs         = bcftools_split_small_variants.split_vcfs,
      split_vcfs_index   = bcftools_split_small_variants.split_vcfs_index,
      sample_order_file  = bcftools_split_small_variants.sample_order_file,
      out_prefix         = "~{family.family_id}.small_variants.parent_filter",
      runtime_attributes = default_runtime_attributes
    }

    scatter (sample_index in range(length(family.samples))) {
      Int parent_index = if defined(resolved_parent_id[sample_index]) then sidx_by_id[select_first([resolved_parent_id[sample_index]])] else 999

      call TruvariParentFilter.filter_parent_variants as parent_filter_small_variants {
        input:
        sample_vcf              = bcftools_split_small_variants.split_vcfs[sample_index],
        sample_vcf_index        = bcftools_split_small_variants.split_vcfs_index[sample_index],
        truvari_consistency_tsv = truvari_consistency_small_variants.truvari_consistency_tsv,
        sample_index            = sample_index,
        parent_index            = parent_index,
        family_merged_vcf       = if parent_index != 999 then truvari_collapse_small_variants.truvari_merge_vcf else None,
        parent_sample_id        = if parent_index != 999 then resolved_parent_id[sample_index] else None,
        runtime_attributes      = default_runtime_attributes
      }

      call TruvariParentFilter.filter_parent_variants as parent_filter_sv {
        input:
        sample_vcf              = bcftools_split_sv.split_vcfs[sample_index],
        sample_vcf_index        = bcftools_split_sv.split_vcfs_index[sample_index],
        truvari_consistency_tsv = truvari_consistency_sv.truvari_consistency_tsv,
        sample_index            = sample_index,
        parent_index            = parent_index,
        family_merged_vcf       = if parent_index != 999 then truvari_collapse_sv.truvari_merge_vcf else None,
        parent_sample_id        = if parent_index != 999 then resolved_parent_id[sample_index] else None,
        runtime_attributes      = default_runtime_attributes
      }

      # Quality filtering: GQ > 20 and FILTER=PASS, applied per-sample after parent filtering
      call Bcftools_aux.bcftools_qual_filter as qual_filter_small_variants {
        input:
          vcf                = parent_filter_small_variants.filtered_vcf,
          out_prefix         = "~{sample_id[sample_index]}.small_variants.qual_filtered",
          runtime_attributes = default_runtime_attributes
      }

      call Bcftools_aux.bcftools_qual_filter as qual_filter_sv {
        input:
          vcf                = parent_filter_sv.filtered_vcf,
          out_prefix         = "~{sample_id[sample_index]}.sv.qual_filtered",
          runtime_attributes = default_runtime_attributes
      }

      # AnnotSV after split because we need its tsv conversion
      call Somatic_annotation.annotsv as annotate_parent_filter_sv {
        input:
        sv_vcf        = qual_filter_sv.filtered_vcf,
        sv_vcf_index  = qual_filter_sv.filtered_vcf_index,
        annotsv_cache = somatic_map["annotsv_cache"],                             # !FileCoercion
        threads       = 2
      }

      call Somatic_annotation.prioritize_small_variants as prioritizeSomatic {
        input:
        vep_annotated_vcf   = qual_filter_small_variants.filtered_vcf,
        threads             = 2,
        sample              = family.samples[sample_index].sample_id
      }
      call Somatic_annotation.prioritize_sv_intogen as prioritize_sv {
        input:
        annotSV_tsv   = annotate_parent_filter_sv.annotated_tsv,
        threads       = 2
      }

      # Count variants after parent filtering
      call Bcftools_aux.count_vcf_variants as count_parent_filtered_snv {
        input:
          vcf = parent_filter_small_variants.filtered_vcf,
          runtime_attributes = default_runtime_attributes
      }
      call Bcftools_aux.count_vcf_variants as count_parent_filtered_sv {
        input:
          vcf = parent_filter_sv.filtered_vcf,
          runtime_attributes = default_runtime_attributes
      }

      # Count variants after GQ/VAF filtering
      call Bcftools_aux.count_vcf_variants as count_qual_filtered_small_variants {
        input:
          vcf = qual_filter_small_variants.filtered_vcf,
          runtime_attributes = default_runtime_attributes
      }
      call Bcftools_aux.count_vcf_variants as count_qual_filtered_sv {
        input:
          vcf = qual_filter_sv.filtered_vcf,
          runtime_attributes = default_runtime_attributes
      }

      # Count variants after concern annotation
      call Bcftools_aux.count_tsv_rows as count_concerning_snv {
        input:
          tsv = prioritizeSomatic.vep_annotated_filtered_tsv,
          runtime_attributes = default_runtime_attributes
      }
      call Bcftools_aux.count_tsv_rows as count_concerning_sv {
        input:
          tsv = prioritize_sv.annotSV_concerning_tsv,
          runtime_attributes = default_runtime_attributes
      }
    }
  }
  
    Array[Array[String]] stats = [
      flatten([['sample_id'], sample_id]),
      flatten([['read_count'], downstream.stat_read_count]),
      flatten([['read_length_mean'], downstream.stat_read_length_mean]),
      flatten([['read_length_median'], downstream.stat_read_length_median]),
      flatten([['read_length_n50'], downstream.stat_read_length_n50]),
      flatten([['read_quality_mean'], downstream.stat_read_quality_mean]),
      flatten([['read_quality_median'], downstream.stat_read_quality_median]),
      flatten([['mapped_read_count'], downstream.stat_mapped_read_count]),
      flatten([['mapped_read_percent'], downstream.stat_mapped_read_percent]),
      flatten([['gap_compressed_identity_mean'], downstream.stat_gap_compressed_identity_mean]),
      flatten([['gap_compressed_identity_median'], downstream.stat_gap_compressed_identity_median]),
      flatten([['depth_mean'], upstream.stat_depth_mean]),
      flatten([['inferred_sex'], upstream.inferred_sex]),
      flatten([['stat_phased_basepairs'], downstream.stat_phased_basepairs]),
      flatten([['phase_block_ng50'], downstream.stat_phase_block_ng50]),
      flatten([['cpg_combined_count'], downstream.stat_combined_cpg_count]),
      flatten([['cpg_hap1_count'], downstream.stat_hap1_cpg_count]),
      flatten([['cpg_hap2_count'], downstream.stat_hap2_cpg_count]),
      flatten([['methbat_methylated_count'], downstream.stat_methbat_methylated_count]),
      flatten([['methbat_unmethylated_count'], downstream.stat_methbat_unmethylated_count]),
      flatten([['methbat_asm_count'], downstream.stat_methbat_asm_count]),
      flatten([['SNV_count'], downstream.stat_SNV_count]),
      flatten([['TSTV_ratio'], downstream.stat_TSTV_ratio]),
      flatten([['HETHOM_ratio'], downstream.stat_HETHOM_ratio]),
      flatten([['INDEL_count'], downstream.stat_INDEL_count]),
      flatten([['sv_DUP_count'], downstream.stat_sv_DUP_count]),
      flatten([['sv_DEL_count'], downstream.stat_sv_DEL_count]),
      flatten([['sv_INS_count'], downstream.stat_sv_INS_count]),
      flatten([['sv_INV_count'], downstream.stat_sv_INV_count]),
      flatten([['sv_SWAP_count'], downstream.stat_sv_SWAP_count]),
      flatten([['sv_BND_count'], downstream.stat_sv_BND_count]),
      flatten([['trgt_genotyped_count'], downstream.stat_trgt_genotyped_count]),
      flatten([['trgt_uncalled_count'], downstream.stat_trgt_uncalled_count]),
      flatten([['quality_filtered_SNV_count'], select_first([count_tertiary_snv.variant_count, []])]),
      flatten([['quality_filtered_SV_count'], select_first([count_tertiary_sv.variant_count, []])]),
      flatten([['parent_filtered_SNV_count'], select_first([count_parent_filtered_snv.variant_count, []])]),
      flatten([['parent_filtered_SV_count'], select_first([count_parent_filtered_sv.variant_count, []])]),
      flatten([['qual_filtered_small_variant_count'], select_first([count_qual_filtered_small_variants.variant_count, []])]),
      flatten([['qual_filtered_SV_count'], select_first([count_qual_filtered_sv.variant_count, []])]),
      flatten([['concerning_SNV_count'], select_first([count_concerning_snv.row_count, []])]),
      flatten([['concerning_SV_count'], select_first([count_concerning_sv.row_count, []])])
  ]

  call Utilities.consolidate_stats {
    input:
      id                 = family.family_id,
      stats              = stats,
      msg_array          = flatten([process_trgt_catalog.msg, flatten(upstream.msg)]),
      runtime_attributes = default_runtime_attributes
  }
  
  output {
    # to maintain order of samples
    Array[String] sample_ids = sample_id
    File  stats_file         = consolidate_stats.output_tsv
    File  msg_file           = consolidate_stats.messages

    ## WT OUTPUTS
    # bam stats
    Array[File]   bam_statistics                      = downstream.bam_statistics
    Array[File]   read_length_plot                    = downstream.read_length_plot
    Array[File?]  read_quality_plot                   = downstream.read_quality_plot
    Array[File]   mapq_distribution_plot              = downstream.mapq_distribution_plot
    Array[File]   mg_distribution_plot                = downstream.mg_distribution_plot
    Array[String] stat_read_count                     = downstream.stat_read_count
    Array[String] stat_read_length_mean               = downstream.stat_read_length_mean
    Array[String] stat_read_length_median             = downstream.stat_read_length_median
    Array[String] stat_read_length_n50                = downstream.stat_read_length_n50
    Array[String] stat_read_quality_mean              = downstream.stat_read_quality_mean
    Array[String] stat_read_quality_median            = downstream.stat_read_quality_median
    Array[String] stat_mapped_read_count              = downstream.stat_mapped_read_count
    Array[String] stat_mapped_read_percent            = downstream.stat_mapped_read_percent
    Array[String] stat_gap_compressed_identity_mean   = downstream.stat_gap_compressed_identity_mean
    Array[String] stat_gap_compressed_identity_median = downstream.stat_gap_compressed_identity_median

    # merged, haplotagged alignments
    Array[File]   merged_haplotagged_bam       = downstream.merged_haplotagged_bam
    Array[File]   merged_haplotagged_bam_index = downstream.merged_haplotagged_bam_index

    # mosdepth outputs
    Array[File]   mosdepth_summary                 = upstream.mosdepth_summary
    Array[File]   mosdepth_region_bed              = upstream.mosdepth_region_bed
    Array[File]   mosdepth_region_bed_index        = upstream.mosdepth_region_bed_index
    Array[File]   mosdepth_depth_distribution_plot = upstream.mosdepth_depth_distribution_plot
    Array[String] stat_depth_mean                  = upstream.stat_depth_mean
    Array[String] inferred_sex                     = upstream.inferred_sex

    # mosdepth hg002 outputs
    # Array[File]   mosdepth_hg002_summary                 = upstream.mosdepth_hg002_summary
    # Array[File]   mosdepth_hg002_region_bed              = upstream.mosdepth_hg002_region_bed
    # Array[File]   mosdepth_hg002_region_bed_index        = upstream.mosdepth_hg002_region_bed_index
    # Array[File]   mosdepth_hg002_depth_distribution_plot = upstream.mosdepth_hg002_depth_distribution_plot
    # Array[String] stat_mean_depth_hg002                  = upstream.stat_mean_depth_hg002
    # Array[String] inferred_sex_hg002                     = upstream.inferred_sex_hg002

    # phasing stats
    Array[File]   phase_stats           = downstream.phase_stats
    Array[File]   phase_blocks          = downstream.phase_blocks
    Array[File]   phase_haplotags       = downstream.phase_haplotags
    Array[String] stat_phased_basepairs = downstream.stat_phased_basepairs
    Array[String] stat_phase_block_ng50 = downstream.stat_phase_block_ng50

    # methylation outputs and profile
    Array[File?]  cpg_combined_bed                 = downstream.cpg_combined_bed
    Array[File?]  cpg_combined_bed_index           = downstream.cpg_combined_bed_index
    Array[File?]  cpg_hap1_bed                     = downstream.cpg_hap1_bed
    Array[File?]  cpg_hap1_bed_index               = downstream.cpg_hap1_bed_index
    Array[File?]  cpg_hap2_bed                     = downstream.cpg_hap2_bed
    Array[File?]  cpg_hap2_bed_index               = downstream.cpg_hap2_bed_index
    Array[File?]  cpg_combined_bw                  = downstream.cpg_combined_bw
    Array[File?]  cpg_hap1_bw                      = downstream.cpg_hap1_bw
    Array[File?]  cpg_hap2_bw                      = downstream.cpg_hap2_bw
    Array[String] stat_cpg_hap1_count              = downstream.stat_hap1_cpg_count
    Array[String] stat_cpg_hap2_count              = downstream.stat_hap2_cpg_count
    Array[String] stat_cpg_combined_count          = downstream.stat_combined_cpg_count
    Array[File?]  methbat_profile                  = downstream.methbat_profile
    Array[String] stat_methbat_methylated_count   = downstream.stat_methbat_methylated_count
    Array[String] stat_methbat_unmethylated_count = downstream.stat_methbat_unmethylated_count
    Array[String] stat_methbat_asm_count          = downstream.stat_methbat_asm_count

    # sv outputs
    Array[File] phased_sv_vcf                 = downstream.phased_sv_vcf
    Array[File] phased_sv_vcf_index           = downstream.phased_sv_vcf_index
    File sv_supporting_reads                  = select_first([joint.sv_supporting_reads, upstream.sv_supporting_reads[0]])
    Array[File] sv_copynum_bedgraph           = select_first([joint.sv_copynum_bedgraph, select_all(upstream.sv_copynum_bedgraph)])
    Array[File] sv_depth_bw                   = select_first([joint.sv_depth_bw, select_all(upstream.sv_depth_bw)])
    Array[File] sv_gc_bias_corrected_depth_bw = select_first([joint.sv_gc_bias_corrected_depth_bw, select_all(upstream.sv_gc_bias_corrected_depth_bw)])
    Array[File] sv_maf_bw                     = select_first([joint.sv_maf_bw, select_all(upstream.sv_maf_bw)])
    Array[File] sv_copynum_summary            = select_first([joint.sv_copynum_summary, select_all(upstream.sv_copynum_summary)])

    # sv stats
    Array[String] stat_sv_DUP_count  = downstream.stat_sv_DUP_count
    Array[String] stat_sv_DEL_count  = downstream.stat_sv_DEL_count
    Array[String] stat_sv_INS_count  = downstream.stat_sv_INS_count
    Array[String] stat_sv_INV_count  = downstream.stat_sv_INV_count
    Array[String] stat_sv_SWAP_count = downstream.stat_sv_SWAP_count
    Array[String] stat_sv_BND_count  = downstream.stat_sv_BND_count

    # small variant outputs
    Array[File] phased_small_variant_vcf       = downstream.phased_small_variant_vcf
    Array[File] phased_small_variant_vcf_index = downstream.phased_small_variant_vcf_index
    Array[File] small_variant_gvcf             = upstream.small_variant_gvcf
    Array[File] small_variant_gvcf_index       = upstream.small_variant_gvcf_index

    # small variant stats
    Array[File]   small_variant_stats             = downstream.small_variant_stats
    Array[File]   bcftools_roh_out                = downstream.bcftools_roh_out
    Array[File]   bcftools_roh_bed                = downstream.bcftools_roh_bed
    Array[String] stat_small_variant_SNV_count    = downstream.stat_SNV_count
    Array[String] stat_small_variant_INDEL_count  = downstream.stat_INDEL_count
    Array[String] stat_small_variant_TSTV_ratio   = downstream.stat_TSTV_ratio
    Array[String] stat_small_variant_HETHOM_ratio = downstream.stat_HETHOM_ratio
    Array[File]   snv_distribution_plot           = downstream.snv_distribution_plot
    Array[File]   indel_distribution_plot         = downstream.indel_distribution_plot

    # trgt outputs
    Array[File]   phased_trgt_vcf           = downstream.trgt_vcf
    Array[File]   phased_trgt_vcf_index     = downstream.trgt_vcf_index
    Array[File]   trgt_spanning_reads       = downstream.trgt_spanning_reads
    Array[File]   trgt_spanning_reads_index = downstream.trgt_spanning_reads_index
    Array[File]   trgt_coverage_dropouts    = downstream.trgt_coverage_dropouts
    Array[String] stat_trgt_genotyped_count = downstream.stat_trgt_genotyped_count
    Array[String] stat_trgt_uncalled_count  = downstream.stat_trgt_uncalled_count

    # paraphase outputs
    Array[File?] paraphase_output_json         = upstream.paraphase_output_json
    Array[File?] paraphase_realigned_bam       = upstream.paraphase_realigned_bam
    Array[File?] paraphase_realigned_bam_index = upstream.paraphase_realigned_bam_index
    Array[File?] paraphase_vcfs                = upstream.paraphase_vcfs

    # per sample mitorsaw outputs
    Array[File] mitorsaw_vcf       = upstream.mitorsaw_vcf
    Array[File] mitorsaw_vcf_index = upstream.mitorsaw_vcf_index
    Array[File] mitorsaw_hap_stats = upstream.mitorsaw_hap_stats

    # PGx outputs
    Array[File]  pbstarphase_json        = downstream.pbstarphase_json
    Array[File?] pharmcat_match_json     = downstream.pharmcat_match_json
    Array[File?] pharmcat_phenotype_json = downstream.pharmcat_phenotype_json
    Array[File?] pharmcat_report_html    = downstream.pharmcat_report_html
    Array[File?] pharmcat_report_json    = downstream.pharmcat_report_json

    # Assembly outputs
    # hifiasm upstream outputs
    Array[File] asm_hap1 = upstream.asm_1
    Array[File] asm_hap2 = upstream.asm_2

    # liftover outputs
    Array[File?] asm_lifted_vcf = upstream.lifted_vcf
    Array[File?] asm_reject_vcf = upstream.reject_vcf

    # confusing with joint merge
    #Array[File] merged_assembly_aligned_sv_vcf = select_first([merge_sv_vcfs_align_assembly.merged_vcf])
    #Array[File] merged_assembly_aligned_sv_vcf_index = select_first([merge_sv_vcfs_align_assembly.merged_vcf_index])

    # joint call outputs
    File? joint_small_variants_vcf       = merge_small_variant_vcfs.merged_vcf
    File? joint_small_variants_vcf_index = merge_small_variant_vcfs.merged_vcf_index
    File? joint_sv_vcf                   = merge_sv_vcfs.merged_vcf
    File? joint_sv_vcf_index             = merge_sv_vcfs.merged_vcf_index
    File? joint_trgt_vcf                 = trgt_merge.merged_vcf
    File? joint_trgt_vcf_index           = trgt_merge.merged_vcf_index

    # Parent filtering outputs
    # sample consistency table
    File? truvari_small_variant_consistency_tsv        = truvari_consistency_small_variants.truvari_consistency_tsv
    File? truvari_small_variant_consistency_report_txt = truvari_consistency_small_variants.truvari_consistency_report_txt
    File? truvari_sv_consistency_tsv                   = truvari_consistency_sv.truvari_consistency_tsv
    File? truvari_sv_consistency_report_txt            = truvari_consistency_sv.truvari_consistency_report_txt

    # truvari-collapsed variants
    Array[File]? truvari_small_variant_vcf            = bcftools_split_small_variants.split_vcfs
    Array[File]? truvari_small_variant_vcf_index      = bcftools_split_small_variants.split_vcfs_index
    Array[File]? truvari_sv_vcf                       = bcftools_split_sv.split_vcfs
    Array[File]? truvari_sv_vcf_index                 = bcftools_split_sv.split_vcfs_index

    Array[File]? parent_filtered_small_variant_vcf       = parent_filter_small_variants.filtered_vcf
    Array[File]? parent_filtered_small_variant_vcf_index = parent_filter_small_variants.filtered_vcf_index
    Array[File]? parent_filtered_sv_vcf                  = parent_filter_sv.filtered_vcf
    Array[File]? parent_filtered_sv_vcf_index            = parent_filter_sv.filtered_vcf_index

    Array[File]? qual_filtered_small_variant_vcf       = qual_filter_small_variants.filtered_vcf
    Array[File]? qual_filtered_small_variant_vcf_index = qual_filter_small_variants.filtered_vcf_index
    Array[File]? qual_filtered_sv_vcf                  = qual_filter_sv.filtered_vcf
    Array[File]? qual_filtered_sv_vcf_index            = qual_filter_sv.filtered_vcf_index

    # Variant count summary stats at each filtering stage
    Array[String]? stat_quality_filtered_SNV_count              = count_tertiary_snv.variant_count
    Array[String]? stat_quality_filtered_SV_count               = count_tertiary_sv.variant_count
    Array[String]? stat_parent_filtered_SNV_count               = count_parent_filtered_snv.variant_count
    Array[String]? stat_parent_filtered_SV_count                = count_parent_filtered_sv.variant_count
    Array[String]? stat_qual_filtered_small_variant_count     = count_qual_filtered_small_variants.variant_count
    Array[String]? stat_qual_filtered_SV_count                = count_qual_filtered_sv.variant_count
    Array[String]? stat_concerning_SNV_count                    = count_concerning_snv.row_count
    Array[String]? stat_concerning_SV_count                     = count_concerning_sv.row_count

    # annotation analysis outputs
    File? merged_vep_annotated_vcf                            = annotateSpliceAI.annotated_vcf

    # SV annotations only come in tsv form.
    Array[File]? sv_annotated_tsv                             = annotate_parent_filter_sv.annotated_tsv
    Array[File]? sv_annotated_ranked_tsv                      = select_first([prioritize_sv.annotSV_ranked_tsv])
    Array[File]? sv_annotated_concerning_tsv                  = select_first([prioritize_sv.annotSV_concerning_tsv])
    Array[File]? sv_annotated_ccg_tsv                         = select_first([prioritize_sv.annotSV_ccg_tsv])
    Array[File]? sv_annotated_ccg_ranked_tsv                  = select_first([prioritize_sv.annotSV_ccg_ranked_tsv])

    Array[File]? small_variant_annotated_tsv                  = prioritizeSomatic.vep_annotated_tsv
    Array[File]? small_variant_annotated_ranked_tsv           = prioritizeSomatic.vep_annotated_ranked_tsv
    Array[File]? small_variant_annotated_filtered_tsv         = prioritizeSomatic.vep_annotated_filtered_tsv

    # tertiary analysis outputs
    File? tertiary_small_variant_filtered_vcf           = tertiary_analysis.small_variant_filtered_vcf
    File? tertiary_small_variant_filtered_vcf_index     = tertiary_analysis.small_variant_filtered_vcf_index
    File? tertiary_small_variant_filtered_tsv           = tertiary_analysis.small_variant_filtered_tsv
    File? tertiary_small_variant_compound_het_vcf       = tertiary_analysis.small_variant_compound_het_vcf
    File? tertiary_small_variant_compound_het_vcf_index = tertiary_analysis.small_variant_compound_het_vcf_index
    File? tertiary_small_variant_compound_het_tsv       = tertiary_analysis.small_variant_compound_het_tsv
    File? tertiary_sv_filtered_vcf                      = tertiary_analysis.sv_filtered_vcf
    File? tertiary_sv_filtered_vcf_index                = tertiary_analysis.sv_filtered_vcf_index
    File? tertiary_sv_filtered_tsv                      = tertiary_analysis.sv_filtered_tsv

    # CRISPR edit QC outputs (read-based)
    Array[File?] edit_qc_filtered_reads_fasta   = crispr_edit_qc.filtered_reads_fasta
    Array[File?] edit_qc_parts_alignment_tsv    = crispr_edit_qc.parts_alignment_tsv
    Array[File?] edit_qc_wide_faithful_tsv      = crispr_edit_qc.wide_faithful_table
    Array[File?] edit_qc_consensus_fasta        = crispr_edit_qc.consensus_fasta
    Array[File?] edit_qc_categories_tsv         = crispr_edit_qc.categories_tsv

    # CRISPR edit consensus annotation outputs
    Array[File?] edit_consensus_genbank          = crispr_edit_consensus.genbank_annotations
    Array[File?] edit_consensus_summary          = crispr_edit_consensus.annotation_summary

    # Parent edit QC outputs (WT at same locus, using child's edit JSON)
    Array[File?] parent_edit_qc_categories_tsv  = parent_edit_qc.categories_tsv
    Array[File?] parent_edit_qc_consensus_fasta = parent_edit_qc.consensus_fasta
    Array[File?] edit_consensus_msa_clustal     = align_consensus_msa.consensus_msa_clustal
    Array[File?] parent_consensus_genbank        = parent_consensus.genbank_annotations
    Array[File?] parent_consensus_summary        = parent_consensus.annotation_summary

    # knock-knock HDR outcome classification outputs
    Array[File?] knock_knock_outcome_list_txt              = knock_knock.outcome_list_txt
    Array[File?] knock_knock_edit_lengths_png              = knock_knock.edit_lengths_png
    Array[File?] knock_knock_outcome_counts_csv            = knock_knock.outcome_counts_csv
    Array[File?] knock_knock_outcome_diagrams_html_tarball = knock_knock.outcome_diagrams_html_tarball
    Array[File?] knock_knock_outcome_png_tarball           = knock_knock.outcome_png_tarball

    # LOH analysis outputs
    Array[String?] loh_call                        = check_loh.loh_call
    Array[Float?]  loh_global_het_retention        = check_loh.global_het_retention
    Array[File?]   loh_segments                    = check_loh.loh_segments
    Array[String?] loh_het_intact_upstream_ratio   = check_loh.het_intact_upstream_ratio
    Array[String?] loh_het_intact_downstream_ratio = check_loh.het_intact_downstream_ratio
    Array[Float?]  loh_het_intact_upstream_pct     = check_loh.het_intact_upstream_pct
    Array[Float?]  loh_het_intact_downstream_pct   = check_loh.het_intact_downstream_pct
    Array[File?]   loh_summary                     = check_loh.loh_summary
    Array[File?]   loh_chrom_bedgraph              = check_loh.loh_chrom_bedgraph

    # Off-target analysis outputs
    Array[String?] predicted_cut_site   = convert_offtarget_to_bed.expected_cut_site
    Array[String?] predicted_cut_strand = convert_offtarget_to_bed.expected_cut_strand
    Array[File?] offtarget_kmer_csv   = create_kmer_csv.kmer_csv
    Array[File?] offtarget_csv        = guidescan_enumerate.offtarget_csv
    Array[File?] offtarget_bed        = convert_offtarget_to_bed.offtarget_bed

    # Exogenous sequence search outputs
    # Run-wide query set
    File?        exogenous_query_fasta_out           = exogenous_query_build.query_fasta
    File?        exogenous_query_manifest_tsv        = exogenous_query_build.query_manifest_annotated_tsv
    File?        exogenous_query_skipped_tsv         = exogenous_query_build.query_skipped_tsv
    File?        exogenous_query_native_loci_bed     = exogenous_query_build.query_native_loci_bed
    File?        exogenous_query_informative_bed     = exogenous_query_build.query_informative_bed

    # Insertionome path
    Array[File]? exogenous_sites_tsv                 = run_exogenous_search.exogenous_sites_tsv
    Array[File]? exogenous_hits_tsv                  = run_exogenous_search.exogenous_hits_tsv
    Array[File]? exogenous_sites_bed                 = run_exogenous_search.exogenous_sites_bed
    Array[File]? exogenous_summary_tsv               = run_exogenous_search.exogenous_summary_tsv
    Array[File]? exogenous_insertionome_stats_tsv    = run_exogenous_search.insertionome_stats_tsv

    # Read path (from crispr_edit_qc's recruited-read partition)
    Array[File?] exogenous_reads_sites_tsv           = crispr_edit_qc.exogenous_reads_sites_tsv
    Array[File?] exogenous_reads_hits_tsv            = crispr_edit_qc.exogenous_reads_hits_tsv
    Array[File?] exogenous_reads_sites_bed           = crispr_edit_qc.exogenous_reads_sites_bed
    Array[File?] exogenous_reads_summary_tsv         = crispr_edit_qc.exogenous_reads_summary_tsv
    Array[File?] exogenous_reads_site_members_tsv    = crispr_edit_qc.exogenous_reads_site_members_tsv
    Array[File?] exogenous_read_anchors_tsv          = crispr_edit_qc.exogenous_read_anchors_tsv
    Array[File?] exogenous_on_target_read_names      = crispr_edit_qc.exogenous_on_target_read_names

    # CNVpytor outputs
    Array[File] cnvpytor_pytor_file      = cnvpytor_plot.pytor_file
    Array[File] cnvpytor_calls_tsv       = cnvpytor_plot.calls_tsv
    Array[File] cnvpytor_manhattan_plot  = cnvpytor_plot.manhattan_plot

    # qc messages
    Array[String] msg = flatten(
      [
        process_trgt_catalog.msg,
        flatten(upstream.msg),
        flatten(downstream.msg)
      ]
    )

    # workflow metadata
    String workflow_name    = "humanwgs_family"
    String workflow_version = "v3.2.0" + if defined(debug_version) then "~{"-" + debug_version}" else ""
  }
}
