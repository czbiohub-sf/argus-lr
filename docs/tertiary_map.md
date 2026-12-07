# Tertiary Map File Specification

| Type | Key | Description | Notes |
| ---- | --- | ----------- | ----- |
| File | ensembl_gff | [Ensembl](https://useast.ensembl.org/index.html) GFF3 reference annotation | Used for `bcftools csq` and `svpack consequence` |
| File | slivar_gnotate_files | Comma-delimited array of population dataset allele frequencies in [`slivar gnotate`](https://github.com/brentp/slivar/wiki/gnotate) format | gnomAD v4.1 first, CoLoRSdb second |
| String | svpack_pop_vcfs | Comma-delimited array of structural variant population VCF paths | gnomAD-SV sites first, CoLoRSdb second; the workflow names the output fields by this order |
| String | svpack_pop_vcf_indices | Comma-delimited array of structural variant population VCF index paths | Same order as `svpack_pop_vcfs` |
| File, String | `slivar_js`, `lof_lookup`, `clinvar_lookup`, `slivar_gnotate_prefixes`, `slivar_max_af`, `slivar_max_nhomalt`, `slivar_max_ac`, `slivar_min_gq` | Not read by the workflow | Kept so older map files parse. Threshold keys are set to values that exclude nothing (`1.00`, `1000000000`, `1000000000`, `0`) |
