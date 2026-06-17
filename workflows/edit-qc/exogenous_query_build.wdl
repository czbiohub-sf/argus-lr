version 1.1

import "../wdl-common/wdl/structs.wdl"
import "exogenous_search.wdl" as ExogenousTasks

workflow exogenous_query_build {
  meta {
    description: "Build the run-wide union exogenous query set and annotate it against the reference: harvest design parts and user FASTAs into one deduplicated query set, map it to the genome to find each query's native loci and informative subintervals, and emit the annotated manifest. Runs once per run, before the per-sample scatters, because the recruited-read path inside crispr_edit_qc needs the query set."
  }

  parameter_meta {
    expected_edit_jsons: "expected_edit JSONs for every sample that has one (pre-filtered by the caller — do not include undefined entries)"
    expected_edit_owners: "Sample id owning each entry of expected_edit_jsons, same length/order"
    exogenous_sequences_fastas: "Sample.exogenous_sequences_fasta for every sample that supplied one (pre-filtered)"
    exogenous_sequences_owners: "Sample id owning each entry of exogenous_sequences_fastas, same length/order"
    exogenous_query_fasta: "Family-wide extra query FASTA (lab vector panel, mycoplasma, ...)"
    ref_fasta: "Reference genome FASTA"
    ref_fasta_index: "Reference genome FASTA index (.fai)"
  }

  input {
    Array[File] expected_edit_jsons = []
    Array[String] expected_edit_owners = []
    Array[File] exogenous_sequences_fastas = []
    Array[String] exogenous_sequences_owners = []
    File? exogenous_query_fasta

    File ref_fasta
    File ref_fasta_index

    Boolean include_homology_arms = true
    Int   min_query_bp = 25
    Int   short_query_bp = 150
    Int   max_native_loci = 5
    Int   min_informative_bp = 100
    Float min_informative_fraction = 0.20

    RuntimeAttributes runtime_attributes
  }

  call ExogenousTasks.build_union_query_fasta {
    input:
      expected_edit_jsons = expected_edit_jsons,
      expected_edit_owners = expected_edit_owners,
      exogenous_sequences_fastas = exogenous_sequences_fastas,
      exogenous_sequences_owners = exogenous_sequences_owners,
      exogenous_query_fasta = exogenous_query_fasta,
      include_homology_arms = include_homology_arms,
      min_query_bp = min_query_bp,
      short_query_bp = short_query_bp,
      runtime_attributes = runtime_attributes,
  }

  call ExogenousTasks.query_self_homology_long {
    input:
      query_long_fasta = build_union_query_fasta.query_long_fasta,
      ref_fasta = ref_fasta,
      ref_fasta_index = ref_fasta_index,
      runtime_attributes = runtime_attributes,
  }

  call ExogenousTasks.query_self_homology_short {
    input:
      query_short_fasta = build_union_query_fasta.query_short_fasta,
      ref_fasta = ref_fasta,
      runtime_attributes = runtime_attributes,
  }

  call ExogenousTasks.merge_self_homology {
    input:
      query_manifest_tsv = build_union_query_fasta.query_manifest_tsv,
      self_homology_long_paf = query_self_homology_long.self_homology_long_paf,
      self_homology_short_tsv = query_self_homology_short.self_homology_short_tsv,
      min_informative_bp = min_informative_bp,
      min_informative_fraction = min_informative_fraction,
      max_native_loci = max_native_loci,
      runtime_attributes = runtime_attributes,
  }

  output {
    File query_fasta                  = build_union_query_fasta.query_fasta
    File query_long_fasta             = build_union_query_fasta.query_long_fasta
    File query_short_fasta            = build_union_query_fasta.query_short_fasta
    File query_skipped_tsv            = build_union_query_fasta.query_skipped_tsv
    File query_manifest_annotated_tsv = merge_self_homology.query_manifest_annotated_tsv
    File query_native_loci_bed        = merge_self_homology.query_native_loci_bed
    File query_informative_bed        = merge_self_homology.query_informative_bed
  }
}
