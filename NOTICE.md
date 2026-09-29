# Notice

Argus LR is a fork of [PacBio's HiFi-human-WGS-WDL](https://github.com/PacificBiosciences/HiFi-human-WGS-WDL)
pipeline, retaining its history. Code inherited from that pipeline, and files derived from it,
remain Copyright (c) 2024, Pacific Biosciences of California, Inc., under the BSD 3-Clause Clear
License in [LICENSE.PacBio](LICENSE.PacBio).

New files and modifications authored for Argus LR are Copyright (c) 2025-2026 Chan Zuckerberg
Biohub San Francisco, under the BSD 3-Clause License in [LICENSE](LICENSE).

Third-party dependencies and downloaded resources (container images, PacBio reference resources,
AnnotSV annotations, Ensembl VEP cache, ClinVar, dbNSFP, and others) are not distributed with this
repository and are subject to their own license terms, which may include additional use
restrictions (for example, dbNSFP is free for academic use only). Users are responsible for
reviewing and complying with those terms. Sources are listed in
[resources/manifest.tsv](resources/manifest.tsv).

The `workflows/wdl-common` submodule is a separate PacBio repository under its own license.
The `scripts/hifi-wgs-editing-qc-report` submodule is a separate Biohub repository under the MIT License.
