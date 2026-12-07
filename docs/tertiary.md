# tertiary.wdl annotation workflow

Annotates small variants and structural variants (SVs) with population frequencies and predicted consequences. **No variants are removed.** Filtering happens in later steps of `family.wdl` (see [family.md](./family.md)).

## Inputs

- Small variants and SVs as joint-called VCFs, one per variant type per family.
- Reference data from the [`ref_map_file`](./ref_map.md) input. GRCh38 only.
- Population data and the gene annotation from the [`tertiary_map_file`](./tertiary_map.md) input: gnomAD v4.1 and CoLoRSdb for small variants, gnomAD-SV and CoLoRSdb for SVs.

## Process

### Small variants

1. Split multiallelic records (`bcftools norm --multiallelics -`) and sort.
2. Add population fields with [`slivar`](https://github.com/brentp/slivar) gnotate (`pslivar --gnotate`, no expressions): `gnomad_af`, `gnomad_nhomalt`, `gnomad_ac`, `colors_af`, `colors_nhomalt`, `colors_ac`. Sites absent from a database get `-1`.
3. Add `INFO/BCSQ` predicted consequences from the Ensembl GFF3 gene set with `bcftools csq`.

Output: `annotated_small_variant_vcf` (file name `*.norm.annotated.vcf.gz`).

### Structural variants

1. For gnomAD-SV and then CoLoRSdb, `svpack match -i` copies allele frequency and homozygote count from the best matching population SV onto each record, then `bcftools annotate --rename-annots` renames them to `gnomad_sv_af`, `gnomad_sv_nhomalt`, `colors_sv_af`, `colors_sv_nhomalt`. "Match" means same type, position difference <= 100 bp, and similar size. Records without a match are kept without these fields. BND records are not in either population VCF and never get a match.
2. Add `INFO/BCSQ` predicted consequences with `svpack consequence`.
3. Add `INFO/hetalt` and `INFO/homalt` (samples with heterozygous or homozygous ALT genotypes) with `svpack tagzygosity`.

Before matching, multiallelic records are split and records with |SVLEN| < 50 are removed (`svpack filter --min-svlen`; records without a length, such as BND, are kept).

Output: `annotated_sv_vcf` (file name `*.annotated.vcf.gz`).

## Removed

Earlier versions filtered variants here (FILTER=PASS, population allele frequency, number of homozygotes in the population, SV match against population VCFs), tagged dominant/recessive/compound-heterozygous candidates against a pedigree, and wrote compound-heterozygous VCFs and `slivar tsv` spreadsheets. None of this runs now. The `slivar_*` threshold keys in the tertiary map are not read by the workflow and are set to values that exclude nothing.
