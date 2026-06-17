version 1.1

import "../wdl-common/wdl/structs.wdl"
import "crispr_edit_tasks.wdl" as CrisprEditTasks
import "exogenous_search.wdl" as ExogenousSearch

workflow crispr_edit_qc {
  meta {
    description: "CRISPR edit QC workflow to identify and analyze edit genotypes from HiFi reads"
  }

  parameter_meta {
    sample_id: "Sample identifier"
    fasta_reads: "FASTA converted reads from upstream workflow (whole genome; mutually exclusive with pre_filtered_reads_fasta)"
    pre_filtered_reads_fasta: "Pre-filtered FASTA already restricted to the edit region (skips minimap2 filtering when provided)"
    haplotagged_bam: "Optional whole-genome aligned BAM. When provided, reads with high-confidence primary alignments >offtarget_window_bp from the edit site are excluded before edit-part search; unmapped and low-MAPQ reads are retained."
    haplotagged_bam_index: "Index for haplotagged_bam"
    offtarget_window_bp: "Distance (bp) from edit target interval within which on-target primary alignments are kept"
    offtarget_mapq_threshold: "Primary alignments with MAPQ <= this value are kept as low-confidence (not excluded as off-target)"
    crispr_edit_json: "JSON file describing expected CRISPR edit"
    min_identity: "Minimum alignment identity for initial filtering (0-1)"
    coverage_threshold: "Minimum coverage threshold for faithful alignments (0-1)"
    threads: "Number of threads for minimap2 (initial read filtering step)"
    clip_padding: "Flanking bases to retain around part-hit span when clipping reads for MSA"
    gap_merge_threshold: "Max gap difference (bp) between two reads to merge into the same structural group"
    wt_gap_threshold:    "Max gap (bp) between left_HA and right_HA to call WT_candidate (covers cut-site sequence)"
    min_flank_bp:        "Minimum flanking bases beyond part hits required to call HDR or WT (vs inconclusive)"
    min_part_hit_bp:     "Minimum query-span (bp) for a blastn hit to be counted; filters repetitive short matches"
  }

  input {
    String sample_id
    File? fasta_reads
    File? pre_filtered_reads_fasta
    File? haplotagged_bam
    File? haplotagged_bam_index
    File? crispr_edit_json

    # Exogenous sequence search over the recruited reads. When union_query_fasta is
    # supplied, recruitment uses parts + union and the recruited set is partitioned
    # into on-target reads (which feed the chain below) and everything else.
    # union_query_fasta must be the long-tier query set: minimap2 cannot recruit on a
    # sub-150bp query and blastn at word_size 32 cannot seed one, so short queries are
    # searched on the insertionome only.
    File? union_query_fasta
    File? exogenous_query_manifest_annotated_tsv
    File? exogenous_query_native_loci_bed
    File? exogenous_query_informative_bed
    File? ref_fasta
    File? ref_fasta_index
    Array[File] expected_edit_jsons = []
    File? offtarget_bed
    File? ensembl_gff
    Int exogenous_on_target_window_bp = 10000
    Int exogenous_offtarget_window_bp = 1000
    Int exogenous_site_merge_bp = 100
    Int exogenous_min_supporting_reads = 2
    Int exogenous_min_hit_bp = 150
    Int exogenous_min_informative_bp = 100
    Int exogenous_min_junction_ins_bp = 50
    Int exogenous_anchor_min_mapq = 20
    Int exogenous_min_anchor_bp = 500
    Float exogenous_min_identity = 0.90

    Float min_identity = 0.80
    Float coverage_threshold = 0.8
    Int offtarget_window_bp = 500000
    Int offtarget_mapq_threshold = 20
    Int threads = 8
    Int clip_padding = 100
    Int gap_merge_threshold = 5
    Int wt_gap_threshold    = 20
    Int min_flank_bp = 50
    Int min_part_hit_bp = 100
    RuntimeAttributes runtime_attributes
  }

  Boolean exogenous_enabled = defined(union_query_fasta) && defined(ref_fasta)

  # ── Build parts query FASTA from edit JSON ────────────────────────────────
  if (defined(crispr_edit_json)) {
    call CrisprEditTasks.create_parts_query_fasta {
      input:
      crispr_edit_json = select_first([crispr_edit_json]),
      runtime_attributes = runtime_attributes
    }
  }

  # ── Recruitment query: parts alone, or parts fused with the union query set ──
  if (exogenous_enabled) {
    call ExogenousSearch.build_fused_recruit_fasta {
      input:
      parts_query_fasta  = create_parts_query_fasta.parts_query_fasta,
      union_query_fasta  = select_first([union_query_fasta]),
      sample_id          = sample_id,
      runtime_attributes = runtime_attributes
    }
  }

  File recruit_query_fasta = select_first([build_fused_recruit_fasta.fused_recruit_fasta,
                                           create_parts_query_fasta.parts_query_fasta])

  # ── Optional off-target read exclusion using whole-genome BAM ─────────────
  # Skipped when the exogenous search is on: it discards reads by distance from the
  # edit site, which is exactly the material the search is looking for.
  if (!defined(pre_filtered_reads_fasta) && defined(haplotagged_bam)
      && defined(crispr_edit_json) && !exogenous_enabled) {
    call CrisprEditTasks.filter_offtarget_reads {
      input:
      haplotagged_bam       = select_first([haplotagged_bam]),
      haplotagged_bam_index = select_first([haplotagged_bam_index]),
      crispr_edit_json      = select_first([crispr_edit_json]),
      sample_id             = sample_id,
      window_bp             = offtarget_window_bp,
      mapq_threshold        = offtarget_mapq_threshold,
      runtime_attributes    = runtime_attributes
    }
  }

  # ── Initial read filter: minimap2 (skipped when pre_filtered_reads_fasta is supplied) ─
  if (!defined(pre_filtered_reads_fasta)) {
    File minimap2_input_fasta = select_first([filter_offtarget_reads.filtered_reads_fasta,
                                              fasta_reads])
    call CrisprEditTasks.minimap2_align_reads {
      input:
      fasta_reads = minimap2_input_fasta,
      parts_query_fasta = recruit_query_fasta,
      min_identity = min_identity,
      threads = threads,
      sample_id = sample_id,
      runtime_attributes = runtime_attributes
    }

    call CrisprEditTasks.extract_reads {
      input:
      fasta_reads = minimap2_input_fasta,
      matched_read_names = minimap2_align_reads.matched_read_names,
      sample_id = sample_id,
      runtime_attributes = runtime_attributes
    }
  }

  File actual_filtered_fasta = select_first([pre_filtered_reads_fasta,
                                             extract_reads.filtered_reads_fasta])

  # ── Exogenous search over the recruited reads, and the on-target partition ──
  if (exogenous_enabled) {
    call ExogenousSearch.realign_recruited_reads {
      input:
      recruited_reads_fasta = actual_filtered_fasta,
      ref_fasta             = select_first([ref_fasta]),
      ref_fasta_index       = select_first([ref_fasta_index]),
      sample_id             = sample_id,
      runtime_attributes    = runtime_attributes
    }

    # Separate from blastn_pass1, which searches the parts query alone. The query
    # set here is the long tier only; short queries are covered by the insertionome.
    call CrisprEditTasks.blastn_remap_parts as blastn_exogenous {
      input:
      filtered_reads_fasta = actual_filtered_fasta,
      parts_query_fasta    = select_first([union_query_fasta]),
      sample_id            = sample_id + "_exogenous",
      perc_identity        = "~{exogenous_min_identity * 100}",
      runtime_attributes   = runtime_attributes
    }

    call ExogenousSearch.anchor_and_classify {
      input:
      exogenous_hits_tsv           = blastn_exogenous.parts_alignment_tsv,
      read_anchors_raw_tsv         = realign_recruited_reads.read_anchors_raw_tsv,
      recruited_reads_fasta        = actual_filtered_fasta,
      query_manifest_annotated_tsv = select_first([exogenous_query_manifest_annotated_tsv]),
      query_native_loci_bed        = select_first([exogenous_query_native_loci_bed]),
      query_informative_bed        = select_first([exogenous_query_informative_bed]),
      expected_edit_jsons          = expected_edit_jsons,
      own_edit_json                = crispr_edit_json,
      offtarget_bed                = offtarget_bed,
      ensembl_gff                  = ensembl_gff,
      sample_id                    = sample_id,
      on_target_window_bp          = exogenous_on_target_window_bp,
      offtarget_window_bp          = exogenous_offtarget_window_bp,
      site_merge_bp                = exogenous_site_merge_bp,
      min_supporting_reads         = exogenous_min_supporting_reads,
      min_hit_bp                   = exogenous_min_hit_bp,
      min_informative_bp           = exogenous_min_informative_bp,
      min_junction_ins_bp          = exogenous_min_junction_ins_bp,
      anchor_min_mapq              = exogenous_anchor_min_mapq,
      min_anchor_bp                = exogenous_min_anchor_bp,
      runtime_attributes           = runtime_attributes
    }
  }

  # The on-target chain sees only the on-target partition when the search ran.
  File on_target_chain_fasta = select_first([anchor_and_classify.on_target_reads_fasta,
                                             actual_filtered_fasta])

  # FASTQ twin of the above. There is no pre-filtered FASTQ input, so when reads are
  # supplied pre-filtered and the search is off there is nothing to emit; the guard
  # keeps that case optional instead of failing in select_first.
  if (!defined(pre_filtered_reads_fasta) || exogenous_enabled) {
    File on_target_chain_fastq = select_first([anchor_and_classify.on_target_reads_fastq,
                                              extract_reads.filtered_reads_fastq])
  }

  # ── On-target analysis: only for samples that declared an expected edit ────
  if (defined(crispr_edit_json)) {
  # ── Pass-1 blastn: map parts to filtered reads ────────────────────────────
  call CrisprEditTasks.blastn_remap_parts as blastn_pass1 {
    input:
    filtered_reads_fasta = on_target_chain_fasta,
    parts_query_fasta = select_first([create_parts_query_fasta.parts_query_fasta]),
    sample_id = sample_id + "_pass1",
    runtime_attributes = runtime_attributes
  }

  # ── Normalize read orientation against edit parts ────────────────────────
  call CrisprEditTasks.normalize_read_orientation {
    input:
    filtered_reads_fasta = on_target_chain_fasta,
    parts_alignment_tsv  = blastn_pass1.parts_alignment_tsv,
    sample_id            = sample_id,
    min_part_hit_bp      = min_part_hit_bp,
    runtime_attributes   = runtime_attributes
  }

  # ── Clip reads to union of part-hit spans ─────────────────────────────────
  call CrisprEditTasks.clip_reads_to_parts {
    input:
    parts_alignment_tsv = normalize_read_orientation.normalized_parts_alignment_tsv,
    filtered_reads_fasta = normalize_read_orientation.normalized_reads_fasta,
    sample_id = sample_id,
    clip_padding = clip_padding,
    min_part_hit_bp = min_part_hit_bp,
    runtime_attributes = runtime_attributes
  }

  # ── Structural grouping: signature + prototype clustering ─────────────────
  call CrisprEditTasks.structural_grouping {
    input:
    parts_alignment_tsv = normalize_read_orientation.normalized_parts_alignment_tsv,
    sample_id = sample_id,
    gap_merge_threshold = gap_merge_threshold,
    min_part_hit_bp = min_part_hit_bp,
    runtime_attributes = runtime_attributes
  }

  # ── Per-group MSA and error-corrected consensus (three steps) ────────────
  call CrisprEditTasks.prepare_group_fastas {
    input:
    clipped_reads_fasta = clip_reads_to_parts.clipped_reads_fasta,
    groups_tsv = structural_grouping.groups_tsv,
    sample_id = sample_id,
    runtime_attributes = runtime_attributes
  }

  call CrisprEditTasks.run_group_msa {
    input:
    group_inputs_tarball = prepare_group_fastas.group_inputs_tarball,
    sample_id = sample_id,
    runtime_attributes = runtime_attributes
  }

  call CrisprEditTasks.build_group_consensus {
    input:
    msa_tarball = run_group_msa.msa_tarball,
    singletons_fasta = prepare_group_fastas.singletons_fasta,
    groups_tsv = structural_grouping.groups_tsv,
    sample_id = sample_id,
    runtime_attributes = runtime_attributes
  }

  # ── Wide per-part coverage table (backwards-compatible) ──────────────────
  call CrisprEditTasks.make_wide_coverage_table {
    input:
    parts_alignment_tsv = normalize_read_orientation.normalized_parts_alignment_tsv,
    coverage_threshold = coverage_threshold,
    min_part_hit_bp = min_part_hit_bp,
    sample_id = sample_id,
    runtime_attributes = runtime_attributes
  }

  # ── Final categorization ──────────────────────────────────────────────────
  call CrisprEditTasks.categorize_reads {
    input:
    filtered_reads_fasta = normalize_read_orientation.normalized_reads_fasta,
    groups_tsv = structural_grouping.groups_tsv,
    subhaps_tsv = build_group_consensus.subhaps_tsv,
    pass2_alignment_tsv = normalize_read_orientation.normalized_parts_alignment_tsv,
    sample_id = sample_id,
    gap_merge_threshold = gap_merge_threshold,
    wt_gap_threshold    = wt_gap_threshold,
    min_flank_bp = min_flank_bp,
    min_part_hit_bp = min_part_hit_bp,
    runtime_attributes = runtime_attributes
  }
  }

  output {
    # Intermediate / diagnostic
    File? parts_query_fasta      = create_parts_query_fasta.parts_query_fasta
    # The on-target partition when the exogenous search ran, so consumers of these
    # (knock-knock, consensus) keep seeing only reads from the target locus rather
    # than the wider set the fused recruitment query pulls in.
    File? filtered_reads_fasta   = select_first([anchor_and_classify.on_target_reads_fasta,
                                                 extract_reads.filtered_reads_fasta,
                                                 pre_filtered_reads_fasta])
    File? filtered_reads_fastq   = on_target_chain_fastq
    File? recruited_reads_fasta  = extract_reads.filtered_reads_fasta
    File? offtarget_filter_counts_tsv = filter_offtarget_reads.counts_tsv
    File? parts_alignment_tsv    = blastn_pass1.parts_alignment_tsv
    File? normalization_log      = normalize_read_orientation.normalization_log
    File? clipped_reads_fasta    = clip_reads_to_parts.clipped_reads_fasta

    # Per-part coverage table (wide faithful format, backwards-compatible)
    File? wide_faithful_table    = make_wide_coverage_table.wide_faithful_table

    # MSA outputs
    File? msa_tarball            = build_group_consensus.all_msa_tarball
    File? consensus_fasta        = build_group_consensus.consensus_fasta

    # Primary result
    File? categories_tsv         = categorize_reads.categories_tsv

    # Exogenous sequence search over the recruited reads
    File? exogenous_reads_sites_tsv        = anchor_and_classify.reads_sites_tsv
    File? exogenous_reads_sites_bed        = anchor_and_classify.reads_sites_bed
    File? exogenous_reads_hits_tsv         = anchor_and_classify.reads_hits_tsv
    File? exogenous_reads_summary_tsv      = anchor_and_classify.reads_summary_tsv
    File? exogenous_reads_site_members_tsv = anchor_and_classify.reads_site_members_tsv
    File? exogenous_on_target_read_names   = anchor_and_classify.on_target_read_names
    File? exogenous_read_anchors_tsv       = realign_recruited_reads.read_anchors_raw_tsv
  }
}
