version 1.1

import "../wdl-common/wdl/structs.wdl"

task truvari_collapse {
  meta {
    description: "Use truvari collapse to merge variants"
  }

  parameter_meta {
    merged_vcf: {
      name: "Merged family VCF with all samples"
    }
    merged_vcf_index: {
      name: "Merged family VCF index"
    }
    runtime_attributes: {
      name: "Runtime attribute structure"
    }
    truvari_collapsed_vcf: {
      name: "Truvari collapsed VCF"
    }
    truvari_merge_vcf: {
      name: "Truvari merge VCF for bcftools processing"
    }
  }

  input {
    File merged_vcf
    File merged_vcf_index
    String out_prefix = "family_merged"
    RuntimeAttributes runtime_attributes
  }

  Int threads = 4
  Int mem_gb = 8
  Int disk_size = ceil(size(merged_vcf, "GB") * 4 + 50)

  command <<<
    set -euxo pipefail

    # Check truvari version
    truvari version

    # Step 1: truvari collapse to merge variants
    truvari collapse \
      -i ~{merged_vcf} \
      -o ~{out_prefix}_truvari_merge.vcf \
      -c ~{out_prefix}_truvari_collapsed.vcf.gz
  >>>

  output {
    File truvari_collapsed_vcf = "~{out_prefix}_truvari_collapsed.vcf.gz"
    File truvari_merge_vcf = "~{out_prefix}_truvari_merge.vcf"
  }

  runtime {
    docker: "quay.io/biocontainers/truvari@sha256:022be7a2dfe5decf1aff8d007a914f56ed68d0bc224888e1764820922bc11935"
    cpu: threads
    memory: mem_gb + " GB"
    disk: disk_size + " GB"
    disks: "local-disk " + disk_size + " HDD"
    preemptible: runtime_attributes.preemptible_tries
    maxRetries: runtime_attributes.max_retries
    awsBatchRetryAttempts: runtime_attributes.max_retries  # !UnknownRuntimeKey
    zones: runtime_attributes.zones
  }
}

task bcftools_split_for_truvari {
  meta {
    description: "Use bcftools to split VCF into per-sample files for truvari consistency"
  }

  parameter_meta {
    truvari_merge_vcf: {
      name: "Truvari merge VCF from truvari collapse"
    }
    runtime_attributes: {
      name: "Runtime attribute structure"
    }
  }

  input {
    File truvari_merge_vcf
    String out_suffix = ""
    RuntimeAttributes runtime_attributes
  }

  Int threads = 2
  Int mem_gb = 8
  Int disk_size = ceil(size(truvari_merge_vcf, "GB") * 3 + 20)

  command <<<
    set -euxo pipefail

    # Step 2: bcftools split to create per-sample VCFs, excluding uncalled and reference genotypes
    mkdir -p truvari_merge_split
    bcftools sort \
      --max-mem "~{mem_gb/2}G" \
      -O z \
      ~{truvari_merge_vcf} \
      | \
    bcftools +split -W \
      -Oz \
      -o truvari_merge_split \
      -e 'GT=".|." || GT="./." || GT="." || GT="./0" || GT="0/." || GT="ref"'

		for file in truvari_merge_split/*.vcf.gz; do
    	mv "$file" "${file%.vcf.gz}~{out_suffix}.vcf.gz"
		done
		for file in truvari_merge_split/*.vcf.gz.csi; do
    	mv "$file" "${file%.vcf.gz.csi}~{out_suffix}.vcf.gz.csi"
		done

    # Step 3: need to pass exact input sample order to consistency
    bcftools query -l ~{truvari_merge_vcf} | sed 's/$/~{out_suffix}/g' > sample_order.txt
  >>>

  output {
    Array[File] split_vcfs = suffix(".vcf.gz", prefix("truvari_merge_split/", read_lines("sample_order.txt")))
    Array[File] split_vcfs_index = suffix(".vcf.gz.csi", prefix("truvari_merge_split/", read_lines("sample_order.txt")))
    File sample_order_file = "sample_order.txt"
  }

  runtime {
    docker: "~{runtime_attributes.container_registry}/pb_wdl_base@sha256:4b889a1f21a6a7fecf18820613cf610103966a93218de772caba126ab70a8e87"
    cpu: threads
    memory: mem_gb + " GiB"
    disk: disk_size + " GB"
    disks: "local-disk " + disk_size + " HDD"
    preemptible: runtime_attributes.preemptible_tries
    maxRetries: runtime_attributes.max_retries
    awsBatchRetryAttempts: runtime_attributes.max_retries  # !UnknownRuntimeKey
    zones: runtime_attributes.zones
  }
}

task truvari_consistency {
  meta {
    description: "Use truvari consistency to identify consistent variants across samples"
  }

  parameter_meta {
    split_vcfs: {
      name: "Array of per-sample VCF files"
    }
    sample_order_file: {
      name: "File containing sample order"
    }
    runtime_attributes: {
      name: "Runtime attribute structure"
    }
    truvari_consistency_tsv: {
      name: "Truvari consistency results TSV"
    }
  }

  input {
    Array[File] split_vcfs
    Array[File] split_vcfs_index
    File sample_order_file
    String out_prefix = "family_merged"
    RuntimeAttributes runtime_attributes
  }

  Int threads = 2
  Int mem_gb = 4
  Int disk_size = ceil(size(split_vcfs, "GB") * 2 + 20)

  command <<<
    set -euxo pipefail

    # Check truvari version
    truvari version

    vcfpath=$(dirname "~{split_vcfs[0]}")
    SPLIT_VCFS=()
    while IFS= read -r sample; do
      vcf_file="${vcfpath}/${sample}.vcf.gz"
      if [[ -f "$vcf_file" ]]; then
        SPLIT_VCFS+=("$vcf_file")
      fi
    done <<<$(tac ~{sample_order_file})
    # NOTE: truvari consistency orders flags in opposite of bit order. to avoid passing length we
    # reverse the sample order for consistency
    
    # Step 4: truvari consistency to identify consistent variants across samples
    truvari consistency \
      -d \
      -o truvari_consistency.tsv \
      "${SPLIT_VCFS[@]}"

    # sort by position
    (head -n1 "truvari_consistency.tsv" && tail -n+2 "truvari_consistency.tsv" | sort -k1,1 -k2,2g) > "~{out_prefix}_truvari_consistency.tsv"
  >>>

  output {
    File truvari_consistency_tsv = "~{out_prefix}_truvari_consistency.tsv"
    File truvari_consistency_report_txt = stdout()
  }

  runtime {
    docker: "quay.io/biocontainers/truvari@sha256:022be7a2dfe5decf1aff8d007a914f56ed68d0bc224888e1764820922bc11935"
    cpu: threads
    memory: mem_gb + " GB"
    disk: disk_size + " GB"
    disks: "local-disk " + disk_size + " HDD"
    preemptible: runtime_attributes.preemptible_tries
    maxRetries: runtime_attributes.max_retries
    awsBatchRetryAttempts: runtime_attributes.max_retries  # !UnknownRuntimeKey
    zones: runtime_attributes.zones
  }
}

task filter_parent_variants {
  meta {
    description: "Filter variants present in parent from sample using truvari consistency results"
  }

  parameter_meta {
    sample_vcf: {
      name: "Sample VCF to filter"
    }
    sample_vcf_index: {
      name: "Sample VCF index"
    }
    truvari_consistency_tsv: {
      name: "Truvari consistency results"
    }
    sample_index: {
      name: "Sample index in consistency table"
    }
    parent_index: {
      name: "Parent index in consistency table"
    }
    family_merged_vcf: {
      name: "Full multi-sample merged VCF (pre-split); when provided along with parent_sample_id, parent genotype fields are added as INFO annotations"
    }
    parent_sample_id: {
      name: "Parent sample ID to extract from family_merged_vcf for parent genotype annotations"
    }
    parent_gvcf: {
      name: "Parent DeepVariant gVCF (small variants only); used to explain parent no-calls in the tag parent_status"
    }
    parent_gvcf_index: {
      name: "Parent gVCF index"
    }
    parent_mosdepth_regions: {
      name: "Parent mosdepth region coverage BED (plain or gzip); used for parent_status low_cov on SVs"
    }
    runtime_attributes: {
      name: "Runtime attribute structure"
    }
    filtered_vcf: {
      name: "Parent-filtered VCF"
    }
    filtered_vcf_index: {
      name: "Parent-filtered VCF index"
    }
  }

  input {
    File sample_vcf
    File sample_vcf_index
    File truvari_consistency_tsv
    Int sample_index
    Int parent_index = 999
    File? family_merged_vcf
    String? parent_sample_id
    File? parent_gvcf
    File? parent_gvcf_index
    File? parent_mosdepth_regions
    RuntimeAttributes runtime_attributes
  }

  Int threads = 4
  Int mem_gb = 8
  Int disk_size = ceil(size(sample_vcf, "GB") * 2 + size(truvari_consistency_tsv, "GB") + size(family_merged_vcf, "GB") + size(parent_gvcf, "GB") + 20)
  String filtered_consistency_tsv = sub(basename(truvari_consistency_tsv), "\\.tsv$", "") + ".parent_subtracted.tsv"
  String filtered_vcf_file = sub(basename(sample_vcf), "\\.vcf.gz$", "") + ".parent_subtracted.vcf.gz"
  String filtered_vcf_index_file = "~{filtered_vcf_file}.tbi"

  command <<<
    set -euxo pipefail

    # Filter variants based on truvari consistency using variant IDs
    # truvari_consistency.tsv format: "CHROM    POS    ID    REF    ALT    FLAG    COUNT"
    echo sample "~{sample_index}" parent "~{parent_index}"
    if [[ "~{parent_index}" -ne 999 ]]; then
      # filter truvari_consistency.tsv to `(FLAG & sample_idx) && !(FLAG & parent_idx)
      sample_mask=$(( 1 << ~{sample_index} ))
      parent_mask=$(( 1 << ~{parent_index} ))
      flagcol=6
      awk -vflag="$flagcol" -vsample="$sample_mask" -vparent="$parent_mask" \
        'NR == 1 || (and($flag,sample) && !and($flag,parent))' \
        ~{truvari_consistency_tsv} > ~{filtered_consistency_tsv}
    
      # assume position-sorted truvari_consistency.tsv
      bgzip ~{filtered_consistency_tsv}
      tabix -S1 -s1 -b2 -e2 ~{filtered_consistency_tsv}.gz

      cat > truvari_consistency.hdr <<- EOF
##INFO=<ID=FLAG,Number=1,Type=Integer,Description="Bitmask of samples from family with the variant">
##INFO=<ID=COUNT,Number=1,Type=Integer,Description="Count of samples from family with the variant">
EOF

      bcftools annotate \
        -a ~{filtered_consistency_tsv}.gz \
        -c 'CHROM,POS,~ID,REF,ALT,=FLAG,=COUNT' \
        -h truvari_consistency.hdr \
        -Ob \
        ~{sample_vcf} | bcftools filter -i "FLAG>0" -Ob | bcftools sort -Oz -Wtbi -o ~{filtered_vcf_file}

      # Annotate with parent genotype fields if family merged VCF and parent sample ID are available
      if [[ -n "~{default="" parent_sample_id}" && -n "~{default="" family_merged_vcf}" ]]; then
        cat > parent_info.hdr <<-'EOF'
##INFO=<ID=parent_GT,Number=1,Type=String,Description="Genotype of parent sample at this site">
##INFO=<ID=parent_AD,Number=.,Type=String,Description="Allelic depths of parent sample (FORMAT/AD)">
##INFO=<ID=parent_AN,Number=1,Type=Integer,Description="Parent total allele number">
##INFO=<ID=parent_AC,Number=.,Type=Integer,Description="Parent alt allele count">
EOF

        bcftools view -s "~{default="" parent_sample_id}" "~{default="" family_merged_vcf}" | \
          bcftools +fill-tags -- -t AN,AC | \
          bcftools sort --max-mem "~{mem_gb/2}G" | \
          bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT]\t[%AD]\t%AN\t%AC\n' | \
          bgzip > parent_annotations.tsv.gz
        tabix -s1 -b2 -e2 parent_annotations.tsv.gz

        bcftools annotate \
          -a parent_annotations.tsv.gz \
          -c 'CHROM,POS,REF,ALT,INFO/parent_GT,INFO/parent_AD,INFO/parent_AN,INFO/parent_AC' \
          -h parent_info.hdr \
          ~{filtered_vcf_file} \
          -Oz -Wtbi -o tmp_parent_annotated.vcf.gz
        mv tmp_parent_annotated.vcf.gz ~{filtered_vcf_file}
        mv tmp_parent_annotated.vcf.gz.tbi ~{filtered_vcf_index_file}

        # parent_status explains the parent genotype. A joint-call no-call (./.) does not show
        # the variant is absent from the parent; the parent gVCF is checked for the same allele.
        #   ref          parent genotype 0/0
        #   ref_partial  one parent allele 0, the other missing
        #   alt          parent genotype carries an ALT allele
        #   gvcf_alt     joint no-call, but a PASS parent gVCF record carries this ALT
        #   gvcf_weak    joint no-call, parent gVCF has a record for this ALT that is not a PASS ALT call
        #   no_data      joint no-call, no matching parent gVCF record
        #   no_call      joint no-call or partial no-call, parent gVCF not available (SVs)
        # SVs (no parent gVCF) split the no-call case further, first match wins:
        #   near_parent_call  parent has a non-ref call of the same SVTYPE within 1 kb, size ratio >= 0.5
        #   low_cov           parent mosdepth window coverage < 10 at the record start
        #   pav_absent        PAV (assembly) record: the parent column is filled only from the parent's own PAV calls
        #   no_call           any other no-call (sawfish records)
        if [[ -n "~{default="" parent_gvcf}" ]]; then
          bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/parent_GT\n' ~{filtered_vcf_file} > parent_status_sites.tsv
        else
          bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/parent_GT\t%ID\t%INFO/SVTYPE\t%INFO/SVLEN\n' ~{filtered_vcf_file} > parent_status_sites.tsv
        fi
        : > parent_gvcf_hits.tsv
        if [[ -n "~{default="" parent_gvcf}" ]]; then
          ln -s "~{default="" parent_gvcf}" parent.g.vcf.gz
          ln -s "~{default="" parent_gvcf_index}" parent.g.vcf.gz.tbi
          awk -F'\t' '$5 ~ /^\.[\/|]\.$/ {print $1 "\t" $2}' parent_status_sites.tsv | sort -k1,1 -k2,2n -u > parent_status_targets.tsv
          if [[ -s parent_status_targets.tsv ]]; then
            bcftools query -R parent_status_targets.tsv \
              -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t[%GT]\n' parent.g.vcf.gz > parent_gvcf_hits.tsv
          fi
        fi
        if [[ -n "~{default="" parent_gvcf}" ]]; then
          awk -F'\t' -v OFS='\t' -v have_gvcf="~{if defined(parent_gvcf) then 1 else 0}" '
            FILENAME == ARGV[1] { k = $1 SUBSEP $2 SUBSEP $3; hit[k] = hit[k] "\n" $4 "\t" $5 "\t" $6; next }
            {
              gt = $5; split(gt, a, /[\/|]/)
              if (gt ~ /^\.[\/|]\.$/ || gt == ".") {
                if (!have_gvcf) { st = "no_call" }
                else {
                  st = "no_data"
                  n = split(hit[$1 SUBSEP $2 SUBSEP $3], rec, "\n")
                  for (r = 2; r <= n; r++) {
                    split(rec[r], f, "\t"); m = split(f[1], alts, ",")
                    for (i = 1; i <= m; i++) if (alts[i] == $4) {
                      if (st == "no_data") st = "gvcf_weak"
                      split(f[3], g, /[\/|]/)
                      if (f[2] == "PASS" && (g[1] == i || g[2] == i)) st = "gvcf_alt"
                    }
                  }
                }
              } else if (a[1] == "0" && a[2] == "0") st = "ref"
              else if (a[1] == "." || a[2] == ".") st = (a[1] == "0" || a[2] == "0") ? "ref_partial" : "no_call"
              else if (a[1] == "0" && a[2] == "") st = "ref"
              else st = "alt"
              print $1, $2, $3, $4, st
            }' parent_gvcf_hits.tsv parent_status_sites.tsv | bgzip > parent_status.tsv.gz
        else
          parent_cov_w=0
          : > parent_cov.bed
          if [[ -n "~{default="" parent_mosdepth_regions}" ]]; then
            parent_cov_w=$(zcat -f "~{default="" parent_mosdepth_regions}" | awk 'NR == 1 {w = $3 - $2} END {print w + 0}')
            zcat -f "~{default="" parent_mosdepth_regions}" > parent_cov.bed
          fi
          bcftools view -s "~{default="" parent_sample_id}" "~{default="" family_merged_vcf}" \
            | bcftools query -f '%CHROM\t%POS\t%INFO/SVTYPE\t%INFO/SVLEN\t[%GT]\n' \
            | awk -F'\t' -v OFS='\t' '$5 !~ /^[0.]([\/|][0.])?$/ {print $1, $2, $3, $4}' > parent_sv_calls.tsv
          cat > parent_sv_status.awk <<'AWK'
BEGIN { FS = OFS = "\t" }
FILENAME == ARGV[1] {
  n++; c[n] = $1; p[n] = $2; r[n] = $3; al[n] = $4; gt[n] = $5; id[n] = $6; ty[n] = $7; ln[n] = $8
  if (W > 0) need[$1 SUBSEP int(($2 - 1) / W)] = 1
  next
}
FILENAME == ARGV[2] {
  L = $4; sub(/,.*/, "", L); L += 0; if (L < 0) L = -L
  b = $1 SUBSEP $3 SUBSEP int($2 / 1000)
  calls[b] = calls[b] ";" $2 ":" L
  next
}
FILENAME == ARGV[3] && W > 0 {
  k = $1 SUBSEP int($2 / W)
  if (k in need) cov[k] = $4
  next
}
END {
  for (i = 1; i <= n; i++) {
    g = gt[i]; split(g, a, /[\/|]/)
    if (g ~ /^\.[\/|]\.$/ || g == ".") {
      st = "no_call"
      if (ty[i] != "BND") {
        L = ln[i]; sub(/,.*/, "", L); L += 0; if (L < 0) L = -L
        b0 = int(p[i] / 1000); near = 0
        for (b = b0 - 1; b <= b0 + 1 && !near; b++) {
          m = split(calls[c[i] SUBSEP ty[i] SUBSEP b], e, ";")
          for (j = 2; j <= m; j++) {
            split(e[j], f, ":"); f2 = f[2] + 0
            d = f[1] - p[i]; if (d < 0) d = -d
            if (d <= 1000 && L > 0 && f2 > 0 && (L < f2 ? L / f2 : f2 / L) >= 0.5) { near = 1; break }
          }
        }
        if (near) st = "near_parent_call"
      }
      if (st == "no_call" && W > 0) {
        k = c[i] SUBSEP int((p[i] - 1) / W)
        if ((k in cov) && cov[k] + 0 < 10) st = "low_cov"
      }
      if (st == "no_call" && id[i] !~ /^sawfish/) st = "pav_absent"
    } else if (a[1] == "0" && a[2] == "0") st = "ref"
    else if (a[1] == "." || a[2] == ".") st = (a[1] == "0" || a[2] == "0") ? "ref_partial" : "no_call"
    else st = "alt"
    print c[i], p[i], r[i], al[i], st
  }
}
AWK
          awk -v W="$parent_cov_w" -f parent_sv_status.awk parent_status_sites.tsv parent_sv_calls.tsv parent_cov.bed | bgzip > parent_status.tsv.gz
        fi
        tabix -s1 -b2 -e2 parent_status.tsv.gz
        cat > parent_status.hdr <<- 'EOF'
##INFO=<ID=parent_status,Number=1,Type=String,Description="Parent evidence: ref, ref_partial, alt, gvcf_alt, gvcf_weak, no_data, near_parent_call, low_cov, pav_absent or no_call">
EOF
        bcftools annotate \
          -a parent_status.tsv.gz \
          -c 'CHROM,POS,REF,ALT,INFO/parent_status' \
          -h parent_status.hdr \
          ~{filtered_vcf_file} \
          -Oz -Wtbi -o tmp_parent_status.vcf.gz
        mv tmp_parent_status.vcf.gz ~{filtered_vcf_file}
        mv tmp_parent_status.vcf.gz.tbi ~{filtered_vcf_index_file}
      fi
    else
      # No parent specified, copy original VCF
      cp ~{sample_vcf} ~{filtered_vcf_file}
      cp ~{sample_vcf_index} ~{filtered_vcf_index_file}
    fi
  >>>

  output {
    File filtered_vcf = "~{filtered_vcf_file}"
    File filtered_vcf_index = "~{filtered_vcf_index_file}"
  }

  runtime {
    docker: "~{runtime_attributes.container_registry}/pb_wdl_base@sha256:4b889a1f21a6a7fecf18820613cf610103966a93218de772caba126ab70a8e87"
    cpu: threads
    memory: mem_gb + " GB"
    disk: disk_size + " GB"
    disks: "local-disk " + disk_size + " HDD"
    preemptible: runtime_attributes.preemptible_tries
    maxRetries: runtime_attributes.max_retries
    awsBatchRetryAttempts: runtime_attributes.max_retries  # !UnknownRuntimeKey
    zones: runtime_attributes.zones
  }
}
