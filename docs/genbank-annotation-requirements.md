# 1. Purpose & Scope

- This document governs what genbank_to_crispr_json.py requires from a GenBank annotation file to produce a correct edit QC input JSON.
- Conventions:
  - MUST/MUST NOT = validator will block submission
  - SHOULD/SHOULD NOT = validator will warn, but not block
  - MAY = optional/informational
- Audience: donor plasmid annotators.  we want to catch annotation problems at design time, instead of at analysis time when required information for computational-side edit QC requires tracking someone down.

# 2. Required features
| Part | Label pattern | feature.type | Cardinality |
|------+---------------+--------------+-------------|
|Left HA|MUST match (case-insensitive) one of \ 5' Homology Arm \ 5’HA \ Left HA | MUST be misc_feature | MUST occur exactly once |
|Right HA|MUST match (case-insensitive) one of \ 3' Homology Arm \ 3’HA \ Right HA | MUST be misc_feature | MUST occur exactly once |
|Payload|MUST be labeled exactly “Payload” (case-insensitive)|MUST be misc_feature or CDS|MUST occur exactly once|
|optional payload sub-components (tags, linkers, fluorophores, etc.)|Any label pattern not interfering with other limited parts \ MUST NOT match label patterns used by other required features|SHOULD be misc_feature or CDS|MAY contain any number of annotations nested inside the Payload annotation|

# 3. Hard requirements (validation error)
  1. The file MUST contain exactly one feature matching each of:
    a. Left HA
    b. Right HA
    c. Payload
  2. The file MUST NOT contain more than one feature matching the same part’s label pattern.
  3. Features typed “primer” or “primer_bind” MUST NOT be counted as HA/Payload matches even if the label text contains “5’HA”/”3’HA”/”Payload” as a substring
  4. Left HA MUST end at or before Payload start.
    a. Left HA MUST NOT overlap Payload.
  6. Payload MUST end at or before Right HA start.
    a. Right HA MUST NOT overlap Payload.

# 4. Soft requirements (warning)
  1. HA features SHOULD be at least 250bp.
  2. Payload sub-components SHOULD be at least 5bp.
    a. Non-required annotations including Payload sub-components MAY be shorter than 60bp. Analysis MAY skip aligning optional annotations shorter than 60bp.
  3. Payload sub-components typed other than misc_feature or CDS (e.g. “protein linker”, “payload”) SHOULD trigger a warning identifying exactly which components will be included/excluded, even if tolerated.

# 5. Converter leniency 
  1. Converter SHOULD accept Payload sub-components typed “CDS”/”protein linker”/”payload”
  2. Converter SHOULD exclude Payload sub-components under 5bp, rather than including as extra annotations.
  3. Converter MUST exclude features typed “primer” or “primer_bind” from HA/Payload matching rules.
  4. Converter MUST emit a warning (on stderr) any time a sub-feature is included/excluded based on type or length, even on a lenient path.

# 6. Examples

## good: pML340_RAB11A-N-term_XT.gb
- 1x “3' Homology arm” at 555..1304
- 1x “Payload” at 1305..2435
- 1x “5' Homology arm” at 2436..3185
- optional Payload sub-component annotations 

```
LOCUS       pML340_RAB11A-N-term_XT 4893 bp ds-DNA     circular     24-SEP-2024
DEFINITION  .
FEATURES             Location/Qualifiers
     promoter        complement(247..351)
                     /label="AmpR promoter"
                     /ApEinfo_revcolor="#84b0dc"
                     /ApEinfo_fwdcolor="#84b0dc"
     misc_feature    512..533
                     /label="Uni_9 F"
                     /ApEinfo_revcolor="#75c6a9"
                     /ApEinfo_fwdcolor="#75c6a9"
     misc_feature    534..554
                     /label="A5.2"
                     /ApEinfo_revcolor="#84b0dc"
                     /ApEinfo_fwdcolor="#84b0dc"
     misc_feature    555..1304
                     /label="RAB11A 5' Homology arm"
                     /ApEinfo_revcolor="#75c6a9"
                     /ApEinfo_fwdcolor="#75c6a9"
     misc_feature    1305..1322
                     /label="5' Linker"
                     /ApEinfo_revcolor="#c6c9d1"
                     /ApEinfo_fwdcolor="#c6c9d1"
     misc_feature    1305..2435
                     /label="Payload"
                     /ApEinfo_revcolor="#75c6a9"
                     /ApEinfo_fwdcolor="#75c6a9"
     misc_feature    1323..1403
                     /label="3xHA"
                     /ApEinfo_revcolor="#ff9ccd"
                     /ApEinfo_fwdcolor="#ff9ccd"
     misc_feature    1416..2129
                     /label="mEGFP"
                     /ApEinfo_revcolor="#b1ff67"
                     /ApEinfo_fwdcolor="#b1ff67"
     misc_feature    2139..2162
                     /label="prescission"
                     /ApEinfo_revcolor="#c7b0e3"
                     /ApEinfo_fwdcolor="#c7b0e3"
     misc_feature    2178..2417
                     /label="XTEN80"
                     /ApEinfo_revcolor="#ff9ccd"
                     /ApEinfo_fwdcolor="#ff9ccd"
     misc_feature    2418..2435
                     /label="3' Linker"
                     /ApEinfo_revcolor="#c6c9d1"
                     /ApEinfo_fwdcolor="#c6c9d1"
     misc_feature    2436..3185
                     /label="RAB11A 3' Homology arm"
                     /ApEinfo_revcolor="#85dae9"
                     /ApEinfo_fwdcolor="#85dae9"
     misc_feature    complement(3186..3205)
                     /label="A3.2"
                     /ApEinfo_revcolor="#b7e6d7"
                     /ApEinfo_fwdcolor="#b7e6d7"
     source          3206..533
                     /label="source"
                     /ApEinfo_revcolor="#f8d3a9"
                     /ApEinfo_fwdcolor="#f8d3a9"
     misc_feature    3206..3226
                     /label="Uni_9 R"
                     /ApEinfo_revcolor="#d59687"
                     /ApEinfo_fwdcolor="#d59687"
     rep_origin      complement(3450..4038)
                     /label="ori"
                     /ApEinfo_revcolor="#84b0dc"
                     /ApEinfo_fwdcolor="#84b0dc"
     protein_bind    complement(4155..4179)
                     /label="attB1"
                     /ApEinfo_revcolor="#b7e6d7"
                     /ApEinfo_fwdcolor="#b7e6d7"
     CDS             complement(4279..246)
                     /label="AmpR"
                     /ApEinfo_revcolor="#ffef86"
                     /ApEinfo_fwdcolor="#ffef86"
```

## 3.2 violation: b9_pml327_tomm70a-c_ggassembled.gb
a stray annotation with label “payload” causes the exported genbank file to be invalid under requirement 3.2

- 1x “5' HA” 560..859
- 2x “Payload” 860..1990 “payload” 1819..1972 (error 3.2)
- 1x “3' HA” 1991..2290

```
LOCUS       B9_pML327_TOMM70A-C_GGA 3993 bp ds-DNA     circular     30-JAN-2026
DEFINITION  .
KEYWORDS    "#itworked"
FEATURES             Location/Qualifiers
     promoter        complement(252..356)
                     /label="AmpR promoter"
                     /ApEinfo_revcolor="#84b0dc"
                     /ApEinfo_fwdcolor="#84b0dc"
     primer_bind     470..486
                     /label="M13 fwd"
                     /ApEinfo_revcolor="#d6b295"
                     /ApEinfo_fwdcolor="#d6b295"
     misc_feature    517..538
                     /label="Uni_9 F"
                     /ApEinfo_revcolor="#75c6a9"
                     /ApEinfo_fwdcolor="#75c6a9"
     misc_feature    539..559
                     /label="A5.2"
                     /ApEinfo_revcolor="#84b0dc"
                     /ApEinfo_fwdcolor="#84b0dc"
     misc_feature    560..859
                     /label="TOMM70A 5' HA"
                     /ApEinfo_revcolor="#b7e6d7"
                     /ApEinfo_fwdcolor="#b7e6d7"
     misc_feature    860..1990
                     /label="Payload"
                     /ApEinfo_revcolor="#75c6a9"
                     /ApEinfo_fwdcolor="#75c6a9"
     misc_feature    878..1117
                     /label="XTEN80"
                     /ApEinfo_revcolor="#ff9ccd"
                     /ApEinfo_fwdcolor="#ff9ccd"
     misc_feature    1127..1150
                     /label="prescission"
                     /ApEinfo_revcolor="#84b0dc"
                     /ApEinfo_fwdcolor="#84b0dc"
     CDS             1166..1879
                     /label="mEGFP"
                     /ApEinfo_revcolor="#b1ff67"
                     /ApEinfo_fwdcolor="#b1ff67"
     misc_feature    1819..1972
                     /label="payload"
                     /ApEinfo_revcolor="#9eafd2"
                     /ApEinfo_fwdcolor="#9eafd2"
     misc_feature    1892..1972
                     /label="3x HA Tag"
                     /ApEinfo_revcolor="#ff9ccd"
                     /ApEinfo_fwdcolor="#ff9ccd"
     misc_feature    1991..2290
                     /label="TOMM70A 3' HA"
                     /ApEinfo_revcolor="#9eafd2"
                     /ApEinfo_fwdcolor="#9eafd2"
     misc_feature    complement(2291..2310)
                     /label="A3.2"
                     /ApEinfo_revcolor="#b7e6d7"
                     /ApEinfo_fwdcolor="#b7e6d7"
     source          2311..538
                     /label="source"
                     /ApEinfo_revcolor="#f8d3a9"
                     /ApEinfo_fwdcolor="#f8d3a9"
     misc_feature    2311..2331
                     /label="Uni_9 R"
                     /ApEinfo_revcolor="#d59687"
                     /ApEinfo_fwdcolor="#d59687"
     primer_bind     complement(2367..2383)
                     /label="M13 rev"
                     /ApEinfo_revcolor="#b1ff67"
                     /ApEinfo_fwdcolor="#b1ff67"
     rep_origin      complement(2555..3143)
                     /label="ori"
                     /ApEinfo_revcolor="#84b0dc"
                     /ApEinfo_fwdcolor="#84b0dc"
     protein_bind    complement(3260..3284)
                     /label="attB1"
                     /ApEinfo_revcolor="#b7e6d7"
                     /ApEinfo_fwdcolor="#b7e6d7"
     CDS             complement(3384..251)
                     /label="AmpR"
                     /ApEinfo_revcolor="#ffef86"
                     /ApEinfo_fwdcolor="#ffef86"
```


# 7. Enforcement

The validation script  is the enforcement mechanism, run when submitting new edited lines for tracking.
- Section 3 violations result in a validator exit and submission blocked with error.
- Section 4 violations result in a validator warning and accepted submission.
