version 1.0

import "../humanwgs_structs.wdl"
import "../wdl-common/wdl/tasks/utilities.wdl" as Utilities

workflow tertiary_analysis {
  meta {
    description: "Annotate small and structural variants with population frequencies and consequences. No variants are removed."
  }

  parameter_meta {
    small_variant_vcf: {
      name: "Small variant VCF"
    }
    small_variant_vcf_index: {
      name: "Small variant VCF index"
    }
    sv_vcf: {
      name: "Structural variant VCF"
    }
    sv_vcf_index: {
      name: "Structural variant VCF index"
    }
    ref_map_file: {
      name: "Reference map file"
    }
    tertiary_map_file: {
      name: "Tertiary map file"
    }
    default_runtime_attributes: {
      name: "Runtime attribute structure"
    }
    annotated_small_variant_vcf: {
      name: "Small variant VCF annotated with population frequencies and consequences"
    }
    annotated_small_variant_vcf_index: {
      name: "Annotated small variant VCF index"
    }
    annotated_sv_vcf: {
      name: "Structural variant VCF annotated with population frequencies and consequences"
    }
    annotated_sv_vcf_index: {
      name: "Annotated structural variant VCF index"
    }
  }

  input {
    File small_variant_vcf
    File small_variant_vcf_index
    File sv_vcf
    File sv_vcf_index

    File ref_map_file
    File tertiary_map_file

    RuntimeAttributes default_runtime_attributes
  }

  Map[String, String] ref_map      = read_map(ref_map_file)
  Map[String, String] tertiary_map = read_map(tertiary_map_file)

  call Utilities.split_string as split_gnotate_files {
    input:
      concatenated_string = tertiary_map["slivar_gnotate_files"],
      delimiter           = ",",
      runtime_attributes  = default_runtime_attributes
  }

  call slivar_annotate_small_variant {
    input:
      vcf                = small_variant_vcf,
      vcf_index          = small_variant_vcf_index,
      reference          = ref_map["fasta"],               # !FileCoercion
      reference_index    = ref_map["fasta_index"],         # !FileCoercion
      gff                = tertiary_map["ensembl_gff"],    # !FileCoercion
      gnotate_files      = split_gnotate_files.array,      # !FileCoercion
      runtime_attributes = default_runtime_attributes
  }

  call Utilities.split_string as split_sv_vcfs {
    input:
      concatenated_string = tertiary_map["svpack_pop_vcfs"],
      delimiter           = ",",
      runtime_attributes  = default_runtime_attributes
  }

  call Utilities.split_string as split_sv_vcf_indices {
    input:
      concatenated_string = tertiary_map["svpack_pop_vcf_indices"],
      delimiter           = ",",
      runtime_attributes  = default_runtime_attributes
  }

  call svpack_annotate_sv {
    input:
      sv_vcf                 = sv_vcf,
      population_vcfs        = split_sv_vcfs.array,         # !FileCoercion
      population_vcf_indices = split_sv_vcf_indices.array,  # !FileCoercion
      gff                    = tertiary_map["ensembl_gff"], # !FileCoercion
      runtime_attributes     = default_runtime_attributes
  }

  output {
    File annotated_small_variant_vcf       = slivar_annotate_small_variant.annotated_vcf
    File annotated_small_variant_vcf_index = slivar_annotate_small_variant.annotated_vcf_index

    File annotated_sv_vcf       = svpack_annotate_sv.annotated_vcf
    File annotated_sv_vcf_index = svpack_annotate_sv.annotated_vcf_index
  }
}

task slivar_annotate_small_variant {
  meta {
    description: "Split multiallelic records, add gnomAD and CoLoRSdb frequency fields (gnomad_af, gnomad_nhomalt, gnomad_ac, colors_*) with slivar, and add consequences with bcftools csq. No records are removed."
  }
  parameter_meta {
    vcf: {
      name: "Small variant VCF"
    }
    vcf_index: {
      name: "Small variant VCF index"
    }
    reference: {
      name: "Reference genome FASTA"
    }
    reference_index: {
      name: "Reference genome FASTA index"
    }
    gff: {
      name: "Ensembl GFF annotation"
    }
    gnotate_files: {
      name: "Slivar gnotate files with Allele Frequency (AF), Allele Count (AC), and Number of Homozygotes (nhomalt)"
    }
    runtime_attributes: {
      name: "Runtime attribute structure"
    }
    annotated_vcf: {
      name: "Annotated small variant VCF"
    }
    annotated_vcf_index: {
      name: "Annotated small variant VCF index"
    }
  }

  input {
    File vcf
    File vcf_index

    File reference
    File reference_index

    File gff

    Array[File] gnotate_files

    RuntimeAttributes runtime_attributes
  }

  String vcf_basename = basename(vcf, ".vcf.gz")

  Int threads   = 8
  Int mem_gb    = 16
  Int disk_size = ceil((size(vcf, "GB") + size(reference, "GB") + size(gnotate_files, "GB") + size(gff, "GB")) * 2 + 20)

  command <<<
    set -euo pipefail

    bcftools --version

    bcftools norm \
      --threads ~{threads - 1} \
      --multiallelics \
      - \
      --output-type b \
      --fasta-ref ~{reference} \
      ~{vcf} \
    | bcftools sort \
      --output-type b \
      --output ~{vcf_basename}.norm.bcf

    bcftools index \
      --threads ~{threads - 1} \
      ~{vcf_basename}.norm.bcf

    # slivar has no version option
    slivar expr 2>&1 | grep -Eo 'slivar version: [0-9.]+ [0-9a-f]+'

    # With no --info, --family-expr or --sample-expr, pslivar writes every record and
    # only adds the gnotate fields. Any expression would drop records that fail it.
    # Sites absent from a gnotate database get -1 in its fields.
    pslivar \
      --processes ~{threads} \
      --fasta ~{reference} \
      ~{sep=" " prefix("--gnotate ", gnotate_files)} \
      --vcf ~{vcf_basename}.norm.bcf \
    | bcftools csq \
      --local-csq \
      --samples - \
      --ncsq 40 \
      --gff-annot ~{gff} \
      --fasta-ref ~{reference} \
      - \
      --output-type z \
      --output ~{vcf_basename}.norm.annotated.vcf.gz

    bcftools index \
      --threads ~{threads - 1} \
      --tbi ~{vcf_basename}.norm.annotated.vcf.gz
  >>>

  output {
    File annotated_vcf       = "~{vcf_basename}.norm.annotated.vcf.gz"
    File annotated_vcf_index = "~{vcf_basename}.norm.annotated.vcf.gz.tbi"
  }

  runtime {
    docker: "~{runtime_attributes.container_registry}/slivar@sha256:f71a27f756e2d69ec30949cbea97c54abbafde757562a98ef965f21a28aa8eaa"
    cpu: threads
    memory: mem_gb + " GiB"
    disk: disk_size + " GB"
    disks: "local-disk " + disk_size + " HDD"
    preemptible: runtime_attributes.preemptible_tries
    maxRetries: runtime_attributes.max_retries
    awsBatchRetryAttempts: runtime_attributes.max_retries
    zones: runtime_attributes.zones
    cpuPlatform: runtime_attributes.cpuPlatform
  }
}

task svpack_annotate_sv {
  meta {
    description: "Add gnomAD-SV and CoLoRSdb frequency fields (gnomad_sv_af, gnomad_sv_nhomalt, colors_sv_af, colors_sv_nhomalt) and consequences (BCSQ) with svpack. No records are removed."
  }

  parameter_meta {
    sv_vcf: {
      name: "Structural variant VCF"
    }
    population_vcfs: {
      name: "SV population VCFs: gnomAD-SV sites first, CoLoRSdb second"
    }
    population_vcf_indices: {
      name: "SV population VCF indices"
    }
    gff: {
      name: "Ensembl GFF annotation"
    }
    runtime_attributes: {
      name: "Runtime attribute structure"
    }
    annotated_vcf: {
      name: "Annotated structural variant VCF"
    }
    annotated_vcf_index: {
      name: "Annotated structural variant VCF index"
    }
  }

  input {
    File sv_vcf

    Array[File] population_vcfs
    Array[File] population_vcf_indices

    File gff

    RuntimeAttributes runtime_attributes
  }

  Int threads   = 2
  Int mem_gb    = 16
  Int disk_size = ceil(size(sv_vcf, "GB") * 2 + 20)

  String out_prefix = basename(sv_vcf, ".vcf.gz")

  command <<<
    set -euo pipefail

    echo "svpack version:"
    cat /opt/svpack/.git/HEAD

    # svpack match -i copies the named INFO fields from the best-matching population SV
    # onto every input record (unmatched records are kept without the fields).
    # It never overwrites an INFO key already on the record, and gnomAD and CoLoRSdb
    # both use AF, so each source's fields are renamed right after its match.
    printf 'INFO/AF\tINFO/gnomad_sv_af\nINFO/N_HOMALT\tINFO/gnomad_sv_nhomalt\n' > rename_gnomad.txt
    printf 'INFO/AF\tINFO/colors_sv_af\nINFO/nhomalt\tINFO/colors_sv_nhomalt\n' > rename_colors.txt

    # The population VCFs declare these fields Number=A. svpack match copies the
    # best match's single value onto the record; pysam rejects a 1-value tuple
    # for a Number=A field on a multi-ALT record. Declare as Number=.
    printf '##INFO=<ID=AF,Number=.,Type=Float,Description="Allele frequency of matched population SV">\n##INFO=<ID=N_HOMALT,Number=.,Type=Integer,Description="Homozygous alternate count of matched population SV">\n' > hdr_gnomad.txt
    printf '##INFO=<ID=AF,Number=.,Type=Float,Description="Allele frequency of matched population SV">\n##INFO=<ID=nhomalt,Number=.,Type=Integer,Description="Homozygous alternate count of matched population SV">\n' > hdr_colors.txt

    pop_vcfs=(~{sep=" " population_vcfs})

    # BND records have no SVLEN and are not in either population VCF, so they never match.
    bcftools annotate -h hdr_gnomad.txt ~{sv_vcf} \
    | svpack \
      match \
      -i AF -i N_HOMALT \
      - \
      "${pop_vcfs[0]}" \
    | bcftools annotate --rename-annots rename_gnomad.txt \
    | bcftools annotate -h hdr_colors.txt \
    | svpack \
      match \
      -i AF -i nhomalt \
      - \
      "${pop_vcfs[1]}" \
    | bcftools annotate --rename-annots rename_colors.txt \
    | svpack \
      consequence \
      - \
      <(zcat ~{gff} || cat ~{gff}) \
    > ~{out_prefix}.annotated.vcf

    bgzip --version

    bgzip ~{out_prefix}.annotated.vcf

    tabix --version

    tabix --preset vcf ~{out_prefix}.annotated.vcf.gz
  >>>

  output {
    File annotated_vcf       = "~{out_prefix}.annotated.vcf.gz"
    File annotated_vcf_index = "~{out_prefix}.annotated.vcf.gz.tbi"
  }

  runtime {
    docker: "~{runtime_attributes.container_registry}/svpack@sha256:628e9851e425ed8044a907d33de04043d1ef02d4d2b2667cf2e9a389bb011eba"
    cpu: threads
    memory: mem_gb + " GiB"
    disk: disk_size + " GB"
    disks: "local-disk " + disk_size + " HDD"
    preemptible: runtime_attributes.preemptible_tries
    maxRetries: runtime_attributes.max_retries
    awsBatchRetryAttempts: runtime_attributes.max_retries
    zones: runtime_attributes.zones
    cpuPlatform: runtime_attributes.cpuPlatform
  }
}
