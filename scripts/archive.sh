#!/usr/bin/env bash
# Archive a finished family run's outputs (outputs/_LAST) to long-term storage.
#
# Usage: archive.sh [-d] [-i] <run_directory> [archive_base_dir]
#
# Mirrors the work dir's outputs/<datestamp> layout under ARCHIVE_BASEDIR, so
# the archive is a valid basedir for generate_reports.py. -d deletes the
# whole outputs/ tree (miniwdl cache spans all rundate dirs) and always
# prompts, regardless of -i.

set -euo pipefail

SCRIPT_DIR="$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")"
REPO_ROOT="$(dirname "$SCRIPT_DIR")"

DEFAULT_ARCHIVE_BASEDIR=""

DELETE_AFTER=false
INTERACTIVE=false
while getopts "di" opt; do
    case "$opt" in
        d) DELETE_AFTER=true ;;
        i) INTERACTIVE=true ;;
        *)
            echo "Usage: $0 [-d] [-i] <run_directory> [archive_base_dir]" >&2
            exit 1
            ;;
    esac
done
shift $((OPTIND-1))

if [[ $# -lt 1 ]]; then
    echo "Error: Run directory not specified" >&2
    echo "Usage: $0 [-d] [-i] <run_directory> [archive_base_dir]" >&2
    exit 1
fi

RUNNAME="${1}"
ARCHIVE_BASEDIR="${2:-$DEFAULT_ARCHIVE_BASEDIR}"
LAST_LINK="${RUNNAME}/outputs/_LAST"

if [[ ! -e "${LAST_LINK}" ]]; then
    echo "Error: _LAST symlink not found: ${LAST_LINK}" >&2
    exit 1
fi

# Follow _LAST to the real datestamped run dir so reruns each get their own
# archive instead of clobbering a single flat destination. Mirror the live
# work dir's outputs/<rundate> shape under the archive root so the two trees
# line up 1:1 (minus the call-*/inputs/ dirs the archive intentionally omits).
SRC="$(readlink -f "${LAST_LINK}")"
RUN_STAMP="$(basename "${SRC}")"
RUN_LABEL="$(basename "${RUNNAME%/}")"
DEST_ROOT="${ARCHIVE_BASEDIR}/${RUN_LABEL}/outputs"
DEST="${DEST_ROOT}/${RUN_STAMP}"

if [[ ! -d "${SRC}" ]]; then
    echo "Error: Resolved source directory does not exist: ${SRC}" >&2
    exit 1
fi

echo "Source:      ${SRC}"
echo "Destination: ${DEST}"
echo ""

if [[ "${INTERACTIVE}" == true ]]; then
    read -p "Proceed with archive? [y/N] " -n 1 -r
    echo
    if [[ ! $REPLY =~ ^[Yy]$ ]]; then
        echo "Aborted"
        exit 0
    fi
fi

if [[ -e "${DEST}" ]]; then
    echo "Note: destination already exists, files will be merged/overwritten: ${DEST}"
fi

mkdir -p "${DEST}"

for file in inputs.json outputs.json error.json workflow.log rerun; do
    [[ -f "${SRC}/${file}" ]] && cp "${SRC}/${file}" "${DEST}/"
done

# Mirror the live run layout (wdl/ and out/ as siblings of inputs.json/outputs.json)
# so DEST is itself a valid basedir for generate_reports.py.
rsync -aPK -L --copy-unsafe-links "${SRC}/wdl/" "${DEST}/wdl/"
rsync -aPK -L --copy-unsafe-links "${SRC}/out/" "${DEST}/out/"

# Extract and copy expected_edit JSON files referenced from inputs.json
EDIT_FILES=()
if [[ -f "${DEST}/inputs.json" ]]; then
    while IFS= read -r edit_file; do
        if [[ -n "${edit_file}" && -f "${edit_file}" ]]; then
            cp "${edit_file}" "${DEST}/$(basename "${edit_file}")"
            EDIT_FILES+=("$(basename "${edit_file}")")
        fi
    done < <(grep -Po '"expected_edit"\s*:\s*"\K[^"]+' "${DEST}/inputs.json" 2>/dev/null || true)
fi

# Backup original inputs.json and rewrite expected_edit paths as relative
if [[ -f "${DEST}/inputs.json" ]]; then
    cp "${DEST}/inputs.json" "${DEST}/inputs.orig.json"
    sed 's|"expected_edit"\s*:\s*"[^"]*\/\([^/]*\.json\)"|"expected_edit": "./\1"|g' \
        "${DEST}/inputs.orig.json" > "${DEST}/inputs.json"
fi

# Backup original outputs.json and rewrite absolute out/ paths as relative,
# so generate_reports.py works on the archive without --rewrite-base-path.
if [[ -f "${DEST}/outputs.json" ]]; then
    cp "${DEST}/outputs.json" "${DEST}/outputs.orig.json"
    ABS_SRC_ESCAPED=$(printf '%s' "${SRC}" | sed 's/[.[\*^$]/\\&/g')
    sed "s|${ABS_SRC_ESCAPED}|.|g" "${DEST}/outputs.orig.json" > "${DEST}/outputs.json"
fi

# Best-effort GenBank provenance: strict substring match against my_inputs/genbank/*.gb{,k}.
# No field links an expected_edit JSON back to its source GenBank file, so this is a
# heuristic guess, not a guarantee — ambiguous or absent matches are skipped, not forced.
GENBANK_SRC_DIR="${REPO_ROOT}/my_inputs/genbank"
GENBANK_MATCHES=()
if [[ ${#EDIT_FILES[@]} -gt 0 && -d "${GENBANK_SRC_DIR}" ]]; then
    for edit_file in "${EDIT_FILES[@]}"; do
        stem="${edit_file%.json}"
        stem_lc="${stem,,}"
        matches=()
        for gb in "${GENBANK_SRC_DIR}"/*.gb "${GENBANK_SRC_DIR}"/*.gbk; do
            [[ -f "${gb}" ]] || continue
            gb_stem="$(basename "${gb}")"
            gb_stem="${gb_stem%.*}"
            gb_stem_lc="${gb_stem,,}"
            if [[ "${stem_lc}" == *"${gb_stem_lc}"* || "${gb_stem_lc}" == *"${stem_lc}"* ]]; then
                matches+=("${gb}")
            fi
        done
        if [[ ${#matches[@]} -eq 1 ]]; then
            mkdir -p "${DEST}/genbank"
            cp "${matches[0]}" "${DEST}/genbank/"
            GENBANK_MATCHES+=("${edit_file} -> $(basename "${matches[0]}")")
            echo "GenBank match: ${edit_file} -> $(basename "${matches[0]}")"
        elif [[ ${#matches[@]} -gt 1 ]]; then
            echo "Warning: ${#matches[@]} ambiguous GenBank matches for ${edit_file}, skipping: $(basename -a "${matches[@]}" | tr '\n' ' ')" >&2
        fi
    done
fi

# Human-readable README summarizing this archived run
RUNNAME="${RUNNAME}" RUN_STAMP="${RUN_STAMP}" SRC="${SRC}" DEST="${DEST}" \
GENBANK_MATCHES_STR="$(printf '%s\n' "${GENBANK_MATCHES[@]:-}")" \
python3 "${SCRIPT_DIR}/_archive_readme.py" > "${DEST}/README.md"

# Keep ARCHIVE_BASEDIR/<run_directory>/_LAST pointing at the most recently archived run
ln -sfn "${RUN_STAMP}" "${DEST_ROOT}/_LAST"

if [[ "${DELETE_AFTER}" == true ]]; then
    SRC_OUTPUTS="${RUNNAME}/outputs"
    read -p "Delete entire ${SRC_OUTPUTS}/ (all rundates, not just this one)? [y/N] " -n 1 -r
    echo
    if [[ ! $REPLY =~ ^[Yy]$ ]]; then
        echo "Skipped deletion"
    else
        rm -rf "${SRC_OUTPUTS}"
        echo "Deleted: ${SRC_OUTPUTS}"
    fi
fi

echo "Archive complete: ${DEST}"
