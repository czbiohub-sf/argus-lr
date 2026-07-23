#!/usr/bin/env python3
"""
Convert GenBank format CRISPR edit plasmid files to CRISPR edit JSON format.

Extracts homology arms, payload sequence, and payload components from GenBank
annotation and fetches target gene location from Ensembl.
"""

import argparse
import json
import re
import sys
from typing import Dict, List, Optional, Tuple

try:
    from Bio import SeqIO
    from Bio.SeqFeature import SeqFeature
except ImportError as e:
    print(f"Error: Biopython not found. Please install it:", file=sys.stderr)
    print(f"  pip install biopython", file=sys.stderr)
    sys.exit(1)

import urllib.request
import urllib.error


# Shared with validate_genbank.py -- keep both in sync with
# docs/genbank-annotation-requirements.md (sections 3-5).
LEFT_HA_PATTERNS = [r"5['’']?[\s_]*(homology|ha)", r"left\s+ha\b", r"left\s+homology\s+arm"]
RIGHT_HA_PATTERNS = [r"3['’']?[\s_]*(homology|ha)", r"right\s+ha\b", r"right\s+homology\s+arm"]
PAYLOAD_PATTERNS = [r"^payload$"]

# Requirements doc 3.3 / 5.3: primer annotations must never be mistaken for HA/Payload
# just because their label text contains a substring like "5'HA".
EXCLUDED_HA_PAYLOAD_TYPES = {"primer", "primer_bind"}

# Requirements doc 2 / 5.1: payload sub-components typed as one of these are accepted.
# misc_feature/CDS are the preferred types (doc 2) and never warn; the rest are
# tolerated but trigger a warning per doc 4.3.
PREFERRED_PAYLOAD_COMPONENT_TYPES = {"misc_feature", "CDS"}
ACCEPTED_PAYLOAD_COMPONENT_TYPES = PREFERRED_PAYLOAD_COMPONENT_TYPES | {"protein linker", "payload"}

# Requirements doc 4.2 / 5.2: sub-components shorter than this are almost always
# point-mutation markers, not real payload components.
MIN_PAYLOAD_COMPONENT_LENGTH = 5


def find_feature_by_label(features: List[SeqFeature], patterns: List[str],
                          feature_name: str) -> Optional[SeqFeature]:
    """
    Find a feature by matching its label against a list of patterns (case-insensitive).

    Skips features typed "primer"/"primer_bind" (requirements doc 3.3) so a primer
    whose name happens to contain "5'HA"/"Payload" etc. is never mistaken for the
    real feature.

    Args:
        features: List of SeqFeature objects from the GenBank record
        patterns: List of regex patterns to match against the label
        feature_name: Name of the feature (for error messages)

    Returns:
        The matching SeqFeature or None if not found
    """
    for feature in features:
        if feature.type in EXCLUDED_HA_PAYLOAD_TYPES:
            continue
        if 'label' in feature.qualifiers:
            label = feature.qualifiers['label'][0]
            for pattern in patterns:
                if re.search(pattern, label, re.IGNORECASE):
                    return feature
    return None


def get_feature_sequence(feature: SeqFeature, record) -> str:
    """Extract the sequence for a feature from the record."""
    return str(feature.extract(record.seq))


def find_payload_components(features: List[SeqFeature], record, payload_start: int,
                            payload_end: int) -> List[Dict[str, str]]:
    """
    Find all sub-features within the payload region.

    Per requirements doc section 5: components typed misc_feature/CDS/protein linker/
    payload are accepted; anything shorter than MIN_PAYLOAD_COMPONENT_LENGTH or typed
    something else is excluded. Every inclusion/exclusion based on type or length is
    reported on stderr so a lenient pass never silently drops data.

    Args:
        features: List of all SeqFeature objects
        record: The SeqRecord object containing the sequence
        payload_start: Start position of payload (0-based)
        payload_end: End position of payload (0-based)

    Returns:
        List of NamedSequence dicts with 'name' and 'seq' keys
    """
    candidates = []  # (start, name, feature)

    for feature in features:
        if 'label' not in feature.qualifiers:
            continue
        label = feature.qualifiers['label'][0]

        # Skip the payload feature itself
        if re.search(r'^payload$', label, re.IGNORECASE):
            continue

        feat_start = int(feature.location.start)
        feat_end = int(feature.location.end)

        # Feature must be completely contained within payload
        if feat_start < payload_start or feat_end > payload_end:
            continue

        length = feat_end - feat_start
        if length < MIN_PAYLOAD_COMPONENT_LENGTH:
            print(f"Warning: excluding payload sub-feature '{label}' "
                  f"({length}bp, type={feature.type}) - shorter than "
                  f"{MIN_PAYLOAD_COMPONENT_LENGTH}bp, likely a mutation marker",
                  file=sys.stderr)
            continue

        if feature.type not in ACCEPTED_PAYLOAD_COMPONENT_TYPES:
            print(f"Warning: excluding payload sub-feature '{label}' "
                  f"- unrecognized type '{feature.type}' "
                  f"(accepted: {sorted(ACCEPTED_PAYLOAD_COMPONENT_TYPES)})",
                  file=sys.stderr)
            continue

        if feature.type not in PREFERRED_PAYLOAD_COMPONENT_TYPES:
            print(f"Warning: including payload sub-feature '{label}' "
                  f"despite non-standard type '{feature.type}' "
                  f"(expected misc_feature or CDS)", file=sys.stderr)

        candidates.append((feat_start, label, feature))

    candidates.sort(key=lambda c: c[0])

    return [
        {'name': name, 'seq': str(feature.extract(record.seq))}
        for _, name, feature in candidates
    ]


def fetch_gene_location(transcript_id: str) -> Dict[str, any]:
    """
    Fetch gene location from Ensembl REST API for a given transcript ID.

    Args:
        transcript_id: ENSEMBL transcript ID (e.g., ENST00000356245)

    Returns:
        Dict with keys: chr, start, end, symbol, strand

    Raises:
        Exception if the transcript cannot be found or API fails
    """
    # Use Ensembl REST API
    server = "https://rest.ensembl.org"
    ext = f"/lookup/id/{transcript_id}?expand=1"

    try:
        req = urllib.request.Request(
            server + ext,
            headers={"Content-Type": "application/json"}
        )
        with urllib.request.urlopen(req) as response:
            if response.status != 200:
                raise Exception(f"Failed to fetch transcript {transcript_id}: HTTP {response.status}")
            data = json.loads(response.read().decode())

        # Extract chromosome (remove 'chr' prefix if present, add it back)
        chrom = data['seq_region_name']
        if not chrom.startswith('chr'):
            chrom = f'chr{chrom}'

        # Get gene symbol from display_name or gene name
        symbol = None
        if 'display_name' in data:
            symbol = data['display_name']
        elif 'Parent' in data:
            # Fetch parent gene
            gene_id = data['Parent']
            gene_ext = f"/lookup/id/{gene_id}"
            gene_req = urllib.request.Request(
                server + gene_ext,
                headers={"Content-Type": "application/json"}
            )
            try:
                with urllib.request.urlopen(gene_req) as gene_response:
                    if gene_response.status == 200:
                        gene_data = json.loads(gene_response.read().decode())
                        symbol = gene_data.get('display_name', gene_id)
            except urllib.error.URLError:
                pass  # Continue without symbol

        return {
            'chr': chrom,
            'start': data['start'],
            'end': data['end'],
            'symbol': symbol,
            'strand': '+' if data['strand'] == 1 else '-'
        }

    except urllib.error.URLError as e:
        raise Exception(f"Network error fetching transcript {transcript_id}: {e}")
    except (KeyError, json.JSONDecodeError) as e:
        raise Exception(f"Error parsing Ensembl response for {transcript_id}: {e}")


def parse_genbank_to_crispr_json(genbank_path: str, edit_id: str,
                                  transcript_id: str, grna_seq: str,
                                  edit_type: str = "INS",
                                  strand: Optional[str] = None) -> Dict:
    """
    Parse GenBank file and generate CRISPR edit JSON.

    Args:
        genbank_path: Path to GenBank format file
        edit_id: Identifier for this edit
        transcript_id: ENSEMBL transcript ID (e.g., ENST00000356245)
        grna_seq: gRNA sequence
        edit_type: Type of edit (SNV, INS, or DEL), default INS
        strand: Strand of edit (+ or -), if None will use gene strand

    Returns:
        Dict matching the CRISPR edit JSON schema
    """
    # Parse GenBank file
    try:
        record = SeqIO.read(genbank_path, "genbank")
    except Exception as e:
        print(f"Error reading GenBank file {genbank_path}: {e}", file=sys.stderr)
        sys.exit(1)

    features = list(record.features)

    # Find left homology arm
    left_ha_feature = find_feature_by_label(features, LEFT_HA_PATTERNS, "left homology arm")
    if not left_ha_feature:
        print("Error: Could not find left homology arm feature", file=sys.stderr)
        print("  Expected label matching: 5' Homology, Left HA, or Left Homology Arm", file=sys.stderr)
        sys.exit(1)

    # Find right homology arm
    right_ha_feature = find_feature_by_label(features, RIGHT_HA_PATTERNS, "right homology arm")
    if not right_ha_feature:
        print("Error: Could not find right homology arm feature", file=sys.stderr)
        print("  Expected label matching: 3' Homology, Right HA, or Right Homology Arm", file=sys.stderr)
        sys.exit(1)

    # Find payload
    payload_feature = find_feature_by_label(features, PAYLOAD_PATTERNS, "payload")
    if not payload_feature:
        print("Error: Could not find payload feature", file=sys.stderr)
        print("  Expected label: Payload", file=sys.stderr)
        sys.exit(1)

    # Extract sequences
    left_ha_seq = get_feature_sequence(left_ha_feature, record)
    right_ha_seq = get_feature_sequence(right_ha_feature, record)
    payload_seq = get_feature_sequence(payload_feature, record)

    # Extract donor context (e.g. plasmid backbone) flanking the HDR cassette.
    # Taken linearly from the GenBank record: everything before left_ha and
    # after right_ha. For circular plasmids exported with backbone at the
    # record boundaries (the common case), this captures the full backbone.
    lha_start = int(left_ha_feature.location.start)
    rha_end = int(right_ha_feature.location.end)
    donor_context_before = str(record.seq[:lha_start])
    donor_context_after = str(record.seq[rha_end:])

    # Find payload components
    payload_start = int(payload_feature.location.start)
    payload_end = int(payload_feature.location.end)
    payload_components = find_payload_components(features, record, payload_start, payload_end)

    # Fetch gene location
    print(f"Fetching gene location for {transcript_id}...", file=sys.stderr)
    try:
        gene_info = fetch_gene_location(transcript_id)
    except Exception as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)

    # Use gene strand if not specified
    if strand is None:
        strand = gene_info['strand']

    # Build the JSON structure
    crispr_json = {
        "ref": "hg38",
        "edits": [
            {
                "id": edit_id,
                "target": {
                    "chr": gene_info['chr'],
                    "start": gene_info['start'],
                    "end": gene_info['end'],
                },
                "edit": {
                    "type": edit_type,
                    "strand": strand,
                    "guide": grna_seq,
                    "left_ha": left_ha_seq,
                    "payload": payload_seq,
                    "right_ha": right_ha_seq,
                }
            }
        ]
    }

    if donor_context_before:
        crispr_json['edits'][0]['edit']['donor_context_before'] = donor_context_before
    if donor_context_after:
        crispr_json['edits'][0]['edit']['donor_context_after'] = donor_context_after

    # Add optional symbol if available
    if gene_info.get('symbol'):
        crispr_json['edits'][0]['target']['symbol'] = gene_info['symbol']

    # Add payload components if found
    if payload_components:
        crispr_json['edits'][0]['edit']['payload_components'] = payload_components

    return crispr_json


def main():
    parser = argparse.ArgumentParser(
        description='Convert GenBank CRISPR plasmid to CRISPR edit JSON format',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Example usage:
  %(prog)s -i plasmid.gb -e g3bp1_n_term_tag -t ENST00000356245 \\
           -g CGCCCGACCAGCAGGGGACT -o g3bp1_edit.json

  %(prog)s -i plasmid.gb -e my_edit -t ENST00000356245 \\
           -g CGCCCGACCAGCAGGGGACT --type INS --strand +
        """
    )

    parser.add_argument('-i', '--input', required=True,
                       help='Input GenBank format file')
    parser.add_argument('-o', '--output', required=True,
                       help='Output JSON file')
    parser.add_argument('-e', '--edit-id', required=True,
                       help='Edit identifier (e.g., g3bp1_n_term_tag)')
    parser.add_argument('-t', '--transcript', required=True,
                       help='ENSEMBL transcript ID (e.g., ENST00000356245)')
    parser.add_argument('-g', '--grna', required=True,
                       help='gRNA sequence (e.g., CGCCCGACCAGCAGGGGACT)')
    parser.add_argument('--type', choices=['SNV', 'INS', 'DEL'], default='INS',
                       help='Edit type (default: INS)')
    parser.add_argument('--strand', choices=['+', '-'],
                       help='Edit strand (default: use gene strand)')

    args = parser.parse_args()

    # Generate JSON
    crispr_json = parse_genbank_to_crispr_json(
        args.input,
        args.edit_id,
        args.transcript,
        args.grna,
        args.type,
        args.strand
    )

    # Write output
    with open(args.output, 'w') as f:
        json.dump(crispr_json, f, indent=2)

    print(f"Successfully wrote CRISPR edit JSON to {args.output}", file=sys.stderr)
    print(f"  Edit ID: {args.edit_id}", file=sys.stderr)
    print(f"  Target: {crispr_json['edits'][0]['target']['chr']}:"
          f"{crispr_json['edits'][0]['target']['start']}-"
          f"{crispr_json['edits'][0]['target']['end']}", file=sys.stderr)
    if 'symbol' in crispr_json['edits'][0]['target']:
        print(f"  Gene: {crispr_json['edits'][0]['target']['symbol']}", file=sys.stderr)
    print(f"  Payload components: {len(crispr_json['edits'][0]['edit'].get('payload_components', []))}",
          file=sys.stderr)
    edit_out = crispr_json['edits'][0]['edit']
    if 'donor_context_before' in edit_out or 'donor_context_after' in edit_out:
        print(f"  Donor context: {len(edit_out.get('donor_context_before', ''))} bp before, "
              f"{len(edit_out.get('donor_context_after', ''))} bp after",
              file=sys.stderr)


if __name__ == '__main__':
    main()
