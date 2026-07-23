#!/usr/bin/env python3
"""
Validate a Benchling GenBank export against the CRISPR edit-QC annotation
requirements (docs/genbank-annotation-requirements.md, sections 3-4).

Section 3 rules are hard errors (block submission, nonzero exit). Section 4
rules are warnings only (do not block). Patterns and accepted types are
imported from genbank_to_crispr_json.py so this validator can never drift
from what the converter actually does.
"""

import argparse
import glob
import os
import re
import sys
from typing import List, Tuple

from Bio import SeqIO
from Bio.SeqFeature import SeqFeature

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from genbank_to_crispr_json import (
    LEFT_HA_PATTERNS,
    RIGHT_HA_PATTERNS,
    PAYLOAD_PATTERNS,
    EXCLUDED_HA_PAYLOAD_TYPES,
    ACCEPTED_PAYLOAD_COMPONENT_TYPES,
    PREFERRED_PAYLOAD_COMPONENT_TYPES,
    MIN_PAYLOAD_COMPONENT_LENGTH,
)

MIN_HA_LENGTH = 250  # requirements doc 4.1
MIN_ALIGNABLE_COMPONENT_LENGTH = 60  # requirements doc 4.3


def find_all_matches(features: List[SeqFeature], patterns: List[str]) -> List[SeqFeature]:
    """All features whose label matches any pattern, excluding primer/primer_bind (doc 3.3)."""
    matches = []
    for feature in features:
        if feature.type in EXCLUDED_HA_PAYLOAD_TYPES:
            continue
        if 'label' not in feature.qualifiers:
            continue
        label = feature.qualifiers['label'][0]
        if any(re.search(p, label, re.IGNORECASE) for p in patterns):
            matches.append(feature)
    return matches


def excluded_primer_matches(features: List[SeqFeature], patterns: List[str]) -> List[SeqFeature]:
    """Primer/primer_bind features that matched a pattern but were excluded per doc 3.3."""
    return [
        f for f in features
        if f.type in EXCLUDED_HA_PAYLOAD_TYPES
        and 'label' in f.qualifiers
        and any(re.search(p, f.qualifiers['label'][0], re.IGNORECASE) for p in patterns)
    ]


def describe(feature: SeqFeature) -> str:
    label = feature.qualifiers.get('label', ['<no label>'])[0]
    start, end = int(feature.location.start), int(feature.location.end)
    return f"'{label}' ({feature.type}, {start}-{end}, {end - start}bp)"


def validate_file(path: str) -> Tuple[List[str], List[str], List[str]]:
    """Returns (errors, warnings, notes)."""
    errors, warnings, notes = [], [], []

    try:
        record = SeqIO.read(path, "genbank")
    except Exception as e:
        return [f"could not parse file: {e}"], [], []

    features = list(record.features)

    left_matches = find_all_matches(features, LEFT_HA_PATTERNS)
    right_matches = find_all_matches(features, RIGHT_HA_PATTERNS)
    payload_matches = find_all_matches(features, PAYLOAD_PATTERNS)

    for name, matches in (("left HA", left_matches), ("right HA", right_matches), ("payload", payload_matches)):
        if len(matches) == 0:
            errors.append(f"no feature matches {name} (requirements 3.1)")
        elif len(matches) > 1:
            errors.append(
                f"{len(matches)} features match {name}, expected exactly 1 (requirements 3.2): "
                + ", ".join(describe(m) for m in matches)
            )

    for name, patterns in (("left HA", LEFT_HA_PATTERNS), ("right HA", RIGHT_HA_PATTERNS), ("payload", PAYLOAD_PATTERNS)):
        excluded = excluded_primer_matches(features, patterns)
        if excluded:
            notes.append(
                f"{len(excluded)} primer/primer_bind feature(s) matched the {name} pattern "
                f"and were correctly excluded (requirements 3.3): "
                + ", ".join(describe(f) for f in excluded)
            )

    # Overlap/order checks (requirements 3.4-3.7) and length checks (4.1) only make
    # sense once each required feature has exactly one match.
    left_ha = left_matches[0] if len(left_matches) == 1 else None
    right_ha = right_matches[0] if len(right_matches) == 1 else None
    payload = payload_matches[0] if len(payload_matches) == 1 else None

    if left_ha and payload:
        lha_end = int(left_ha.location.end)
        payload_start = int(payload.location.start)
        if lha_end > payload_start:
            errors.append(
                f"left HA must end at or before payload start and must not overlap it "
                f"(requirements 3.4/3.4.a): left HA ends at {lha_end}, payload starts at {payload_start}"
            )

    if right_ha and payload:
        payload_end = int(payload.location.end)
        rha_start = int(right_ha.location.start)
        if payload_end > rha_start:
            errors.append(
                f"payload must end at or before right HA start and must not overlap it "
                f"(requirements 3.6/3.6.a): payload ends at {payload_end}, right HA starts at {rha_start}"
            )

    for name, ha in (("left HA", left_ha), ("right HA", right_ha)):
        if ha is not None:
            length = int(ha.location.end) - int(ha.location.start)
            if length < MIN_HA_LENGTH:
                warnings.append(
                    f"{name} is {length}bp, below the {MIN_HA_LENGTH}bp guideline (requirements 4.1): "
                    + describe(ha)
                )

    if payload is not None:
        payload_start = int(payload.location.start)
        payload_end = int(payload.location.end)
        for feature in features:
            if feature is payload or 'label' not in feature.qualifiers:
                continue
            label = feature.qualifiers['label'][0]
            if re.search(r'^payload$', label, re.IGNORECASE):
                continue
            fs, fe = int(feature.location.start), int(feature.location.end)
            if fs < payload_start or fe > payload_end:
                continue

            length = fe - fs
            if length < MIN_PAYLOAD_COMPONENT_LENGTH:
                warnings.append(
                    f"payload sub-component {describe(feature)} is shorter than "
                    f"{MIN_PAYLOAD_COMPONENT_LENGTH}bp (requirements 4.2) - likely a mutation "
                    f"marker; the converter will exclude it"
                )
            elif length < MIN_ALIGNABLE_COMPONENT_LENGTH:
                notes.append(
                    f"payload sub-component {describe(feature)} is shorter than "
                    f"{MIN_ALIGNABLE_COMPONENT_LENGTH}bp (requirements 4.2.a) - analysis may skip "
                    f"aligning it"
                )

            if feature.type not in PREFERRED_PAYLOAD_COMPONENT_TYPES:
                if feature.type in ACCEPTED_PAYLOAD_COMPONENT_TYPES and length >= MIN_PAYLOAD_COMPONENT_LENGTH:
                    warnings.append(
                        f"payload sub-component {describe(feature)} is typed '{feature.type}', "
                        f"not misc_feature or CDS (requirements 4.3) - the converter will include it "
                        f"but annotation should be fixed"
                    )
                elif length >= MIN_PAYLOAD_COMPONENT_LENGTH:
                    warnings.append(
                        f"payload sub-component {describe(feature)} has an unrecognized type "
                        f"'{feature.type}' (requirements 4.3) - the converter will EXCLUDE it"
                    )

    return errors, warnings, notes


USE_COLOR = sys.stderr.isatty()

_COLORS = {
    'red': '\033[31m',
    'yellow': '\033[33m',
    'green': '\033[32m',
    'cyan': '\033[36m',
    'bold': '\033[1m',
    'reset': '\033[0m',
}


def _c(text: str, *styles: str) -> str:
    if not USE_COLOR:
        return text
    return ''.join(_COLORS[s] for s in styles) + text + _COLORS['reset']


def main():
    parser = argparse.ArgumentParser(
        description="Validate GenBank exports against the CRISPR edit-QC annotation requirements"
    )
    parser.add_argument('paths', nargs='+', help='GenBank file(s) or glob pattern(s)')
    args = parser.parse_args()

    files = []
    for p in args.paths:
        matched = sorted(glob.glob(p))
        files.extend(matched if matched else [p])

    status_colors = {'FAIL': ('red', 'bold'), 'WARN': ('yellow', 'bold'), 'PASS': ('green', 'bold')}

    any_errors = False
    for path in files:
        errors, warnings, notes = validate_file(path)
        status = "FAIL" if errors else ("WARN" if warnings else "PASS")
        print(f"=== {path}: {_c(status, *status_colors[status])} ===", file=sys.stderr)
        for e in errors:
            print(f"  {_c('ERROR', 'red', 'bold')}: {e}", file=sys.stderr)
        for w in warnings:
            print(f"  {_c('WARNING', 'yellow')}: {w}", file=sys.stderr)
        for n in notes:
            print(f"  {_c('NOTE', 'cyan')}: {n}", file=sys.stderr)
        if errors:
            any_errors = True

    sys.exit(1 if any_errors else 0)


if __name__ == '__main__':
    main()
