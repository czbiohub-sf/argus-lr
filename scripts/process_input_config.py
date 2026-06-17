#!/usr/bin/env python3
"""
process_input_config.py: Process workflow input config and copy files to work directory

This script processes a workflow input JSON file by:
- Merging multiple HiFi BAM files per sample into single files
- Stripping unnecessary tags from BAM files (fi,ri,fp,rp,ip,pw,HP,PS,PC)
- Copying reference map files to work directory
- Copying per-sample expected edit JSON files to work directory
- Generating a new inputs JSON with local file paths
"""

import json
import os
import re
import shutil
import sys
import tempfile
import filecmp
import subprocess
from pathlib import Path


ALLOWED_EXOGENOUS_CLASSES = {"payload", "payload_component", "backbone", "homology_arm", "user"}
ALLOWED_EXOGENOUS_CONCERNS = {"critical", "high", "medium", "informational"}


def parse_fasta_records(path):
    """Parse a FASTA file into a list of (header, sequence) tuples."""
    records = []
    header = None
    seq_chunks = []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(seq_chunks)))
                header = line[1:].strip()
                seq_chunks = []
            else:
                if header is None:
                    raise ValueError("sequence data before first header")
                seq_chunks.append(line.strip())
        if header is not None:
            records.append((header, "".join(seq_chunks)))
    return records


def parse_exogenous_header_attributes(header):
    """Split a FASTA header into (record_name, attributes dict).

    Header format (docs/exogenous-sequence-search.md §3.2):
    `name [class=...] [concern=...] [description=...]`

    `description` is free text and takes the rest of the line, so it must come
    last. Bare tokens (no `=`) before it are ignored.
    """
    parts = header.split()
    name = parts[0] if parts else ""
    attrs = {}
    for i, token in enumerate(parts[1:], start=1):
        if "=" not in token:
            continue
        key, _, value = token.partition("=")
        if key == "description":
            attrs[key] = " ".join(parts[i:]).partition("=")[2]
            break
        attrs[key] = value
    return name, attrs


def validate_exogenous_fasta(path, min_query_bp=25, short_query_bp=150):
    """Validate a sample- or family-level exogenous sequence FASTA (§3.5).

    Fails loudly at config time, before the run rather than hours in: file
    must exist, be non-empty, parse as FASTA, have unique record names,
    ACGTN-only sequence (case-insensitive; no IUPAC ambiguity codes, no
    whitespace embedded in the sequence), and every record must be
    >= min_query_bp. v1 has no short-query tier (see
    docs/exogenous-sequence-search.md §2.6), so records between min_query_bp
    and short_query_bp are also rejected, with a message that says so
    explicitly rather than silently dropping them. Also validates the
    optional class=/concern= header attributes and warns on unrecognized
    attribute keys.
    """
    if not os.path.exists(path):
        print(f"Error: exogenous sequence FASTA not found: {path}")
        sys.exit(1)

    if os.path.getsize(path) == 0:
        print(f"Error: exogenous sequence FASTA is empty: {path}")
        sys.exit(1)

    try:
        records = parse_fasta_records(path)
    except ValueError as e:
        print(f"Error: failed to parse exogenous sequence FASTA {path}: {e}")
        sys.exit(1)

    if not records:
        print(f"Error: exogenous sequence FASTA has no records: {path}")
        sys.exit(1)

    errors = []
    seen_names = set()
    dup_names = set()
    too_short = []
    short_tier = []
    bad_chars = []

    for header, seq in records:
        name, attrs = parse_exogenous_header_attributes(header)

        if name in seen_names:
            dup_names.add(name)
        seen_names.add(name)

        seq_len = len(seq)
        if seq_len < min_query_bp:
            too_short.append((name, seq_len))
        elif seq_len < short_query_bp:
            short_tier.append((name, seq_len))

        if not re.fullmatch(r"[ACGTNacgtn]*", seq):
            bad_chars.append(name)

        for key in attrs:
            if key not in ("class", "concern", "description"):
                print(f"Warning: unrecognized attribute '{key}' on record '{name}' in {path}, ignoring")

        seq_class = attrs.get("class", "user")
        if seq_class not in ALLOWED_EXOGENOUS_CLASSES:
            errors.append(
                f"record '{name}' has invalid class '{seq_class}' "
                f"(expected one of {sorted(ALLOWED_EXOGENOUS_CLASSES)})"
            )

        concern = attrs.get("concern", "high")
        if concern not in ALLOWED_EXOGENOUS_CONCERNS:
            errors.append(
                f"record '{name}' has invalid concern '{concern}' "
                f"(expected one of {sorted(ALLOWED_EXOGENOUS_CONCERNS)})"
            )

    if dup_names:
        errors.append(f"duplicate record names: {sorted(dup_names)}")

    if bad_chars:
        errors.append(
            "records contain characters other than ACGTN (no IUPAC ambiguity "
            f"codes, no whitespace in sequence): {bad_chars}"
        )

    if too_short:
        detail = ", ".join(f"{name} ({length} bp)" for name, length in too_short)
        errors.append(f"records shorter than the minimum {min_query_bp} bp: {detail}")

    if short_tier:
        detail = ", ".join(f"{name} ({length} bp)" for name, length in short_tier)
        errors.append(
            f"records between {min_query_bp} and {short_query_bp - 1} bp: {detail}. "
            f"v1 of exogenous sequence search only supports queries >= {short_query_bp} bp; "
            "the short-query tier is deferred to a later version "
            "(see docs/exogenous-sequence-search.md §2.6). These are NOT SUPPORTED."
        )

    if errors:
        print(f"Error: invalid exogenous sequence FASTA {path}:")
        for e in errors:
            print(f"  - {e}")
        sys.exit(1)


def should_copy_file(dest_path):
    """Check if file should be created (doesn't exist or has missing EOF block)"""
    if not dest_path.exists():
        return True

    # Run samtools quickcheck to verify BAM integrity
    result = subprocess.run(
        ["samtools", "quickcheck", str(dest_path)],
        capture_output=True,
        text=True
    )

    # Only regenerate if output mentions "missing EOF block"
    if result.returncode != 0 and "missing EOF block" in result.stderr:
        print(f"  File {dest_path} has missing EOF block, will regenerate")
        return True

    return False


def resolve_path(path, config_dir, orig_cwd):
    """Resolve a possibly-relative path.

    This script runs with cwd set to the work dir, not the config file's
    directory or the caller's invocation directory, so relative paths in the
    config must be resolved explicitly. A relative path is tried against the
    config file's directory first (the more common convention), falling back
    to the launch invocation's original cwd if not found there.
    """
    if not path or os.path.isabs(path):
        return path
    config_relative = os.path.normpath(os.path.join(config_dir, path))
    if os.path.exists(config_relative):
        return config_relative
    cwd_relative = os.path.normpath(os.path.join(orig_cwd, path))
    if os.path.exists(cwd_relative):
        return cwd_relative
    # Neither exists; return the config-relative candidate so downstream
    # existence checks report a sensible resolved path in warnings.
    return config_relative


def main():
    if len(sys.argv) not in (2, 3):
        print("Usage: python3 process_input_config.py <input_config_json> [orig_cwd]")
        sys.exit(1)

    config_dir = os.path.dirname(os.path.abspath(sys.argv[1]))
    orig_cwd = os.path.abspath(sys.argv[2]) if len(sys.argv) == 3 else os.getcwd()

    # Read input config
    with open(sys.argv[1], 'r') as f:
        config = json.load(f)

    # Length thresholds for exogenous sequence FASTA validation (§2.6, §3.5),
    # overridable via the same workflow inputs family.wdl exposes.
    exogenous_min_query_bp = config.get("humanwgs_family.exogenous_min_query_bp", 25)
    exogenous_short_query_bp = config.get("humanwgs_family.exogenous_short_query_bp", 150)

    # Create new config with local paths
    new_config = {}
    inputs_dir = Path("inputs")

    # Process family samples
    if "humanwgs_family.family" in config:
        family = config["humanwgs_family.family"]
        new_family = {
            "family_id": family["family_id"],
            "samples": []
        }

        for sample in family["samples"]:
            new_sample = sample.copy()

            sample["hifi_reads"] = [resolve_path(p, config_dir, orig_cwd) for p in sample["hifi_reads"]]

            # Merge all HiFi reads files into one BAM while stripping tags
            merged_filename = f"{sample['sample_id']}_hifi_reads_merged.bam"
            dest_path = inputs_dir / merged_filename

            # Check if all input files exist
            all_exist = all(os.path.exists(hifi_read_path) for hifi_read_path in sample["hifi_reads"])

            if all_exist and should_copy_file(dest_path):
                print(f"Merging {len(sample['hifi_reads'])} HiFi read files -> {dest_path} (stripping tags: fi,ri,fp,rp,ip,pw,HP,PS,PC)")

                # Write to a local /tmp file first to avoid slow NFS streaming writes,
                # then copy to NFS destination in one sequential transfer.
                # samtools cat stdout is piped directly into samtools reset (no temp BAM on disk).
                tmp_fd, tmp_out_str = tempfile.mkstemp(dir="/tmp", suffix=".bam")
                os.close(tmp_fd)
                tmp_out = Path(tmp_out_str)
                try:
                    # Step 1 + 2 (pipelined): cat BAMs from NFS | reset/strip tags -> local /tmp
                    print(f"  Step 1/2: Streaming cat | reset to local /tmp...")
                    cat_proc = subprocess.Popen(
                        ["samtools", "cat"] + sample["hifi_reads"],
                        stdout=subprocess.PIPE
                    )
                    reset_proc = subprocess.run([
                        "samtools", "reset",
                        "--thread", "15",
                        "--remove-tag", "fi,ri,fp,rp,ip,pw,HP,PS,PC",
                        "-o", str(tmp_out),
                        "-"
                    ], stdin=cat_proc.stdout, check=True)
                    cat_proc.stdout.close()
                    cat_proc.wait()
                    if cat_proc.returncode != 0:
                        raise subprocess.CalledProcessError(cat_proc.returncode, "samtools cat")

                    # Step 2/2: Copy finished BAM from local /tmp to NFS destination
                    print(f"  Step 2/2: Copying local /tmp result to NFS destination...")
                    shutil.copy2(str(tmp_out), str(dest_path))
                finally:
                    tmp_out.unlink(missing_ok=True)

                new_sample["hifi_reads"] = [str(dest_path.absolute())]
            elif all_exist:
                print(f"Skipping merge for {sample['sample_id']} -> {dest_path} (already exists)")
                new_sample["hifi_reads"] = [str(dest_path.absolute())]
            else:
                # Some files don't exist, keep original paths and warn
                print(f"Warning: Some HiFi reads files not found for {sample['sample_id']}")
                for hifi_read_path in sample["hifi_reads"]:
                    if not os.path.exists(hifi_read_path):
                        print(f"  Missing: {hifi_read_path}")
                new_sample["hifi_reads"] = sample["hifi_reads"]  # Keep original paths

            # Copy precomputed assembly GFA files if provided
            for gfa_key in ("precomputed_asm_hap1", "precomputed_asm_hap2"):
                if gfa_key in sample and sample[gfa_key]:
                    gfa_path = resolve_path(sample[gfa_key], config_dir, orig_cwd)
                    if os.path.exists(gfa_path):
                        num = gfa_key[-1]
                        filename = f"{sample['sample_id']}.asm.bp.hap{num}.p_ctg.gfa"
                        dest_path = inputs_dir / filename
                        if dest_path.exists():
                            print(f"Skipping {gfa_path} -> {dest_path} (already exists)")
                        else:
                            print(f"Copying {gfa_path} -> {dest_path}")
                            shutil.copy2(gfa_path, dest_path)
                        new_sample[gfa_key] = str(dest_path.absolute())
                    else:
                        print(f"Warning: {gfa_key} file not found for {sample['sample_id']}: {gfa_path}")

            # Process per-sample expected_edit files
            if "expected_edit" in sample and sample["expected_edit"]:
                expected_edit_path = resolve_path(sample["expected_edit"], config_dir, orig_cwd)
                if os.path.exists(expected_edit_path):
                    # Create unique filename based on sample ID
                    filename = f"{sample['sample_id']}_expected_edits.json"
                    dest_path = inputs_dir / filename

                    if dest_path.exists():
                        print(f"Skipping {expected_edit_path} -> {dest_path} (already exists)")
                    else:
                        print(f"Copying {expected_edit_path} -> {dest_path}")
                        shutil.copy2(expected_edit_path, dest_path)

                    new_sample["expected_edit"] = str(dest_path.absolute())
                else:
                    print(f"Warning: Expected edit file not found for {sample['sample_id']}: {expected_edit_path}")
                    new_sample["expected_edit"] = expected_edit_path

            # Process per-sample exogenous sequence FASTA (docs/exogenous-sequence-search.md §3.5)
            if "exogenous_sequences_fasta" in sample and sample["exogenous_sequences_fasta"]:
                exogenous_path = resolve_path(sample["exogenous_sequences_fasta"], config_dir, orig_cwd)
                if os.path.exists(exogenous_path):
                    validate_exogenous_fasta(
                        exogenous_path,
                        min_query_bp=exogenous_min_query_bp,
                        short_query_bp=exogenous_short_query_bp,
                    )

                    # Create unique filename based on sample ID
                    filename = f"{sample['sample_id']}_exogenous_sequences.fasta"
                    dest_path = inputs_dir / filename

                    if dest_path.exists():
                        print(f"Skipping {exogenous_path} -> {dest_path} (already exists)")
                    else:
                        print(f"Copying {exogenous_path} -> {dest_path}")
                        shutil.copy2(exogenous_path, dest_path)

                    new_sample["exogenous_sequences_fasta"] = str(dest_path.absolute())
                else:
                    print(f"Warning: Exogenous sequences FASTA not found for {sample['sample_id']}: {exogenous_path}")
                    new_sample["exogenous_sequences_fasta"] = exogenous_path

            new_family["samples"].append(new_sample)

        new_config["humanwgs_family.family"] = new_family

    # Copy reference files if they exist locally
    ref_files = ["ref_map_file", "somatic_map_file", "tertiary_map_file"]
    for ref_key in ref_files:
        full_key = f"humanwgs_family.{ref_key}"
        if full_key in config:
            ref_path = resolve_path(config[full_key], config_dir, orig_cwd)
            if os.path.exists(ref_path):
                filename = f"{ref_key}.tsv"
                dest_path = inputs_dir / filename

                if should_copy_file(dest_path):
                    print(f"Copying {ref_path} -> {dest_path}")
                    shutil.copy2(ref_path, dest_path)
                else:
                    print(f"Skipping {ref_path} -> {dest_path} (already exists)")

                new_config[full_key] = str(dest_path.absolute())
            else:
                print(f"Warning: Reference file not found: {ref_path}")
                new_config[full_key] = ref_path  # Keep original path

    # Copy family-wide exogenous query FASTA if provided (docs/exogenous-sequence-search.md §3.5)
    exogenous_query_key = "humanwgs_family.exogenous_query_fasta"
    if exogenous_query_key in config and config[exogenous_query_key]:
        exogenous_query_path = resolve_path(config[exogenous_query_key], config_dir, orig_cwd)
        if os.path.exists(exogenous_query_path):
            validate_exogenous_fasta(
                exogenous_query_path,
                min_query_bp=exogenous_min_query_bp,
                short_query_bp=exogenous_short_query_bp,
            )

            filename = "exogenous_query.fasta"
            dest_path = inputs_dir / filename

            if dest_path.exists():
                print(f"Skipping {exogenous_query_path} -> {dest_path} (already exists)")
            else:
                print(f"Copying {exogenous_query_path} -> {dest_path}")
                shutil.copy2(exogenous_query_path, dest_path)

            new_config[exogenous_query_key] = str(dest_path.absolute())
        else:
            print(f"Warning: Exogenous query FASTA not found: {exogenous_query_path}")
            new_config[exogenous_query_key] = exogenous_query_path

    # Copy other config values
    for key, value in config.items():
        if key not in new_config:
            new_config[key] = value

    # Write new inputs JSON
    with open("family.hpc.inputs.json", "w") as f:
        json.dump(new_config, f, indent=2)

    print("Generated family.hpc.inputs.json with local file paths")


if __name__ == "__main__":
    main()
