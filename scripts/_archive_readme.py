#!/usr/bin/env python3
"""Render the README.md for an archived run. Invoked by archive.sh, not standalone."""

import json
import os
from datetime import datetime, timezone

dest = os.environ["DEST"]
runname = os.environ["RUNNAME"]
run_stamp = os.environ["RUN_STAMP"]
src = os.environ["SRC"]
genbank_matches = [line for line in os.environ.get("GENBANK_MATCHES_STR", "").splitlines() if line]

inputs_path = os.path.join(dest, "inputs.json")
family_id = None
samples = []
if os.path.isfile(inputs_path):
    with open(inputs_path) as f:
        inputs = json.load(f)
    family = inputs.get("humanwgs_family.family", {})
    family_id = family.get("family_id")
    for s in family.get("samples", []):
        samples.append(
            {
                "sample_id": s.get("sample_id"),
                "affected": s.get("affected"),
                "expected_edit": s.get("expected_edit"),
            }
        )

lines = []
lines.append(f"# Archived run: {runname} / {run_stamp}")
lines.append("")
lines.append(f"- Archived: {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')}")
lines.append(f"- Source run directory: `{src}`")
if family_id:
    lines.append(f"- Family ID: `{family_id}`")
lines.append("")

if samples:
    lines.append("## Samples")
    lines.append("")
    lines.append("| sample_id | affected | expected edit |")
    lines.append("|---|---|---|")
    for s in samples:
        edit = os.path.basename(s["expected_edit"]) if s["expected_edit"] else "—"
        lines.append(f"| {s['sample_id']} | {s['affected']} | {edit} |")
    lines.append("")

lines.append("## Contents")
lines.append("")
lines.append("- `inputs.json` / `outputs.json` — miniwdl input/output manifests, with paths")
lines.append("  rewritten relative to this directory (originals kept as `*.orig.json`)")
lines.append("- `out/` — final workflow outputs, one subdirectory per output name")
lines.append("- `wdl/` — WDL source used for this run, for provenance")
lines.append("- `workflow.log` — full miniwdl execution log")
lines.append("- `*_expected_edits.json` — copies of the expected-edit definitions used for this run")
if genbank_matches:
    lines.append("- `genbank/` — best-effort match of the source GenBank plasmid file(s):")
    for m in genbank_matches:
        lines.append(f"  - {m}")
else:
    lines.append(
        "- No source GenBank file could be matched automatically for the expected-edit "
        "JSON(s) above (no reliable link exists between them — check `my_inputs/genbank/` by hand if needed)"
    )
lines.append("")

lines.append("## Viewing the QC report")
lines.append("")
lines.append("From the separate `hifi-wgs-editing-qc-report` repo:")
lines.append("")
lines.append("```bash")
lines.append(f"python generate_reports.py {dest} -o <report_out_dir>")
lines.append("```")
lines.append("")
lines.append(
    "`--rewrite-base-path` should not be needed — `outputs.json` paths in this archive "
    "are already relative to this directory."
)
lines.append("")

print("\n".join(lines))
