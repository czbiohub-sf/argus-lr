#!/bin/bash
# fetch_resources.sh: download every reference resource listed in
# resources/manifest.tsv directly from its original host, lay them out under one
# tree, and write ready-to-use map files with absolute paths.
#
#   ./scripts/fetch_resources.sh [--dest DIR] [--dbnsfp FILE] [--jobs N]
#
#   --dest DIR    where to build the resource tree (default: repo root)
#   --dbnsfp FILE path to your licensed dbNSFP bgzip (+ .tbi alongside); the
#                 somatic map is patched to point at it. Omit to leave the
#                 dbNSFP-dependent fields blank; LoF-annotation steps that need
#                 dbNSFP (including BCOR loss-of-function reporting) are then
#                 skipped by the workflow rather than failing. Defaults to
#                 dbnsfp_path in resources/manifest.tsv when that is set.
#   --jobs N      concurrent downloads (default: 4)
#
# Downloads are resumable and each step is skipped when its output already
# exists, so an interrupted run can simply be re-run. The resulting tree is ~46 GB;
# the AnnotSV install downloads additional temporary files.
#
# Adding dbNSFP after the fact: if the tree already exists under DEST, re-running
# with only --dbnsfp patches the somatic map in place:
#   ./scripts/fetch_resources.sh --dbnsfp /path/to/dbNSFP_grch38.gz
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MANIFEST="${REPO_ROOT}/resources/manifest.tsv"
source "${REPO_ROOT}/scripts/lib_version.sh"
check_manifest_schema
DEST="${REPO_ROOT}"
DBNSFP=""
JOBS=4

while [[ $# -gt 0 ]]; do
	case "$1" in
		--dest) DEST="$2"; shift 2;;
		--dbnsfp) DBNSFP="$2"; shift 2;;
		--jobs) JOBS="$2"; shift 2;;
		-h|--help) sed -n '2,23p' "$0"; exit 0;;
		*) echo "Unknown arg: $1" >&2; exit 1;;
	esac
done

m() { # m KEY -> value (first match), errors if missing
	local v
	v=$(grep -vE '^[[:space:]]*#' "$MANIFEST" | awk -F'\t' -v k="$1" '$1==k {print $2; exit}')
	[[ -n "$v" ]] || { echo "manifest: key '$1' not found in $MANIFEST" >&2; exit 1; }
	printf '%s' "$v"
}

if [[ -z "${DBNSFP}" ]]; then
	DBNSFP=$(grep -vE '^[[:space:]]*#' "$MANIFEST" | awk -F'\t' '$1=="dbnsfp_path" {print $2; exit}')
fi

VER=$(m resource_tree_version)
VERp=${VER//./p}
HWR="hifi-wdl-resources-$(m hifi_wdl_resources_ver)"
VEP_TAR="homo_sapiens_refseq_vep_$(m vep_ver)_GRCh38.tar.gz"
TREE_NAME="editing-qc-resources-${VER}"

mkdir -p "${DEST}"
DEST="$(cd "${DEST}" && pwd)"
TREE="${DEST}/${TREE_NAME}"
mkdir -p "${TREE}"
cd "${TREE}"

fetch() { # fetch URL OUTPUT_PATH  (resumable)
	local url="$1" out="$2"
	mkdir -p "$(dirname "$out")"
	if command -v aria2c >/dev/null 2>&1; then
		aria2c -q -x8 -s8 -c --auto-file-renaming=false --allow-overwrite=true -o "$(basename "$out")" -d "$(dirname "$out")" "$url"
	else
		wget -q -c -O "$out" "$url"
	fi
}

verify() { # verify FILE SHA256_KEY  (no-op when the manifest has no checksum)
	local want
	want=$(grep -vE '^[[:space:]]*#' "$MANIFEST" | awk -F'\t' -v k="$2" '$1==k {print $2; exit}')
	[[ -n "$want" ]] || return 0
	echo "${want}  $1" | sha256sum -c --quiet - || {
		echo "ERROR: sha256 mismatch for $1 (manifest key $2). Delete it and re-run." >&2; exit 1; }
}

# Download queue: each entry is "URL<TAB>OUTPUT". Skipped when the final product of
# that step already exists in the tree.
DL="${TREE}/.downloads"
QUEUE=()
queue() { QUEUE+=("$1"$'\t'"$2"); }

[[ -d "${HWR}/GRCh38" ]] || queue "$(m hifi_wdl_resources_url)" "${DL}/${HWR}.tar"
[[ -f "${HWR}/hg002/hg002v1.1.fa.gz.gzi" ]] || {
	queue "$(m hg002_fasta_url)" "${DL}/hg002v1.1.fasta.gz"
	queue "$(m hg002_chain_url)" "${DL}/hg002v1.1_to_GRCh38.chain.gz"
}
SOM_GFF="hifisomatic_resources/Homo_sapiens.GRCh38.112.chr.reformatted.gff3"
[[ -f "$SOM_GFF" ]] || queue "$(m hifisomatic_resources_url)" "${DL}/hifisomatic_resources.tar.gz"
[[ -f "${VEP_TAR}" ]] || queue "$(m vep_cache_url)" "${DL}/${VEP_TAR}"
[[ -f clinvar.vcf.gz ]]     || queue "$(m clinvar_vcf_url)" "${DL}/clinvar.vcf.gz"
[[ -f clinvar.vcf.gz.tbi ]] || queue "$(m clinvar_tbi_url)" "${DL}/clinvar.vcf.gz.tbi"

if [[ ${#QUEUE[@]} -gt 0 ]]; then
	echo ">>> Downloading ${#QUEUE[@]} file(s) from original hosts (${JOBS} at a time)"
	printf '%s\n' "${QUEUE[@]}" | xargs -P "${JOBS}" -d '\n' -I{} bash -c '
		IFS=$'"'"'\t'"'"' read -r url out <<<"$1"; '"$(declare -f fetch)"'; fetch "$url" "$out"; echo "    done: $(basename "$out")"' _ {}
fi

# --- core reference suite (also brings in the ref/tertiary map templates) -----
if [[ ! -d "${HWR}/GRCh38" ]]; then
	echo ">>> Extracting ${HWR}"
	tar -xf "${DL}/${HWR}.tar"
	rm -f "${DL}/${HWR}.tar"
fi

# --- hg002 assembly + chain, indexed -----------------------------------------
if [[ ! -f "${HWR}/hg002/hg002v1.1.fa.gz.gzi" ]]; then
	echo ">>> Indexing hg002 assembly"
	mkdir -p "${HWR}/hg002"
	mv "${DL}/hg002v1.1_to_GRCh38.chain.gz" "${HWR}/hg002/"
	mv "${DL}/hg002v1.1.fasta.gz" "${HWR}/hg002/hg002v1.1.fa.gz"
	module load samtools 2>/dev/null || true
	samtools faidx "${HWR}/hg002/hg002v1.1.fa.gz"
	bgzip -r "${HWR}/hg002/hg002v1.1.fa.gz"
fi

# --- somatic annotation reference: extract only the GFF3 ----------------------
if [[ ! -f "$SOM_GFF" ]]; then
	echo ">>> Extracting hifisomatic GFF3"
	mkdir -p hifisomatic_resources
	GFF_BASE="$(basename "$SOM_GFF")"
	tar -xzf "${DL}/hifisomatic_resources.tar.gz" -C hifisomatic_resources --wildcards "*${GFF_BASE}"
	rm -f "${DL}/hifisomatic_resources.tar.gz"
	[[ -f "$SOM_GFF" ]] || find hifisomatic_resources -name "$GFF_BASE" -exec mv {} "$SOM_GFF" \;
	[[ -f "$SOM_GFF" ]] || { echo "ERROR: GFF3 not found in hifisomatic tarball" >&2; exit 1; }
fi

# --- VEP cache and ClinVar ----------------------------------------------------
[[ -f "${VEP_TAR}" ]] || mv "${DL}/${VEP_TAR}" .
if [[ ! -f clinvar.vcf.gz ]]; then
	mv "${DL}/clinvar.vcf.gz" "${DL}/clinvar.vcf.gz.tbi" .
fi
verify clinvar.vcf.gz clinvar_vcf_sha256
verify clinvar.vcf.gz.tbi clinvar_tbi_sha256

# --- AnnotSV annotation cache (pinned commit + version args) ------------------
if [[ ! -f annotsv_cache.tar.gz ]]; then
	echo ">>> AnnotSV annotations (install script commit $(m annotsv_install_commit))"
	EXO_VER=$(m annotsv_exomiser_ver)
	# Re-running INSTALL_annotations.sh re-downloads the ~12 GB Exomiser zip even
	# when the cache is already on disk, so only run it if the cache is incomplete.
	if [[ ! -d "AnnotSV_annotations/Annotations_Human" || ! -d "AnnotSV_annotations/Annotations_Exomiser/${EXO_VER}" ]]; then
		fetch "https://raw.githubusercontent.com/lgmgeo/AnnotSV/$(m annotsv_install_commit)/bin/INSTALL_annotations.sh" INSTALL_annotations.sh
		sed -i 's/rm -r AnnotSV/rm -rf AnnotSV/' INSTALL_annotations.sh
		# Upstream bug in this pinned commit: the Exomiser download block references
		# ${EXOMISERVERSION} (no underscore) while the version is stored in
		# ${EXOMISER_VERSION}. The empty expansion requests ".../data/_phenotype.zip"
		# (404) and unzip fails.
		sed -i 's/EXOMISERVERSION/EXOMISER_VERSION/g' INSTALL_annotations.sh
		chmod +x INSTALL_annotations.sh
		bash INSTALL_annotations.sh "$(m annotsv_annotation_ver)" "${EXO_VER}"
	else
		echo "    AnnotSV_annotations already complete, packaging existing cache"
	fi
	tar -czf annotsv_cache.tar.gz AnnotSV_annotations
	rm -rf AnnotSV_annotations INSTALL_annotations.sh
fi
rmdir "${DL}" 2>/dev/null || true

# --- map templates ------------------------------------------------------------
# ref/tertiary ship inside the hifi-wdl-resources tarball with "<prefix>/..." paths.
# somatic is a git-tracked repo file with bare paths; read it from git HEAD so a
# previous run (which overwrites the repo-root copy with a populated one) cannot
# feed back into this one.
TAB=$'\t'
REF_T="GRCh38.ref_map.${VERp}.template.tsv"
SOM_T="GRCh38.somatic_map.${VERp}.template.tsv"
for t in ref tertiary; do
	f="GRCh38.${t}_map.${VERp}.template.tsv"
	if [[ ! -f "$f" ]]; then
		[[ -f "${HWR}/$f" ]] || { echo "missing $f in ${HWR}/" >&2; exit 1; }
		cp "${HWR}/$f" "$f"
	fi
done
# Tertiary annotation does not filter variants. The slivar threshold keys are set to
# values that exclude nothing so the map matches the pipeline's behavior.
python3 - "GRCh38.tertiary_map.${VERp}.template.tsv" <<'PYEOF2'
import sys
noop = {"slivar_max_af": "1.00", "slivar_max_nhomalt": "1000000000",
        "slivar_max_ac": "1000000000", "slivar_min_gq": "0"}
f = sys.argv[1]
out = []
for line in open(f):
    k = line.split("\t", 1)[0]
    out.append(f"{k}\t{noop[k]}\n" if k in noop else line)
open(f, "w").writelines(out)
PYEOF2
if [[ ! -f "$SOM_T" ]]; then
	git -C "${REPO_ROOT}" show "HEAD:${SOM_T}" > "$SOM_T" 2>/dev/null \
		|| { echo "missing $SOM_T (not found in git HEAD of ${REPO_ROOT})" >&2; exit 1; }
fi
if ! grep -q '^hg002_name' "$REF_T"; then
	cat >> "$REF_T" <<EOF
hg002_name${TAB}HG002
hg002_fasta${TAB}<prefix>/${HWR}/hg002/hg002v1.1.fa.gz
hg002_fasta_index${TAB}<prefix>/${HWR}/hg002/hg002v1.1.fa.gz.fai
hg002_fasta_bgzf_index${TAB}<prefix>/${HWR}/hg002/hg002v1.1.fa.gz.gzi
hg002_chain${TAB}<prefix>/${HWR}/hg002/hg002v1.1_to_GRCh38.chain.gz
EOF
fi
python3 - "$SOM_T" <<'PYEOF'
import sys
path_keys = {"ref_gff","vep_cache","annotsv_cache","clinvar_vcf","clinvar_vcf_index"}
f = sys.argv[1]
out = []
for line in open(f):
    if "\t" in line and not line.startswith("#"):
        k, v = line.rstrip("\n").split("\t", 1)
        if k in path_keys and not v.startswith("<prefix>/"):
            v = "<prefix>/" + v
        out.append(f"{k}\t{v}\n")
    else:
        out.append(line)
open(f, "w").writelines(out)
PYEOF

# Repo-root output keeps the historical *.template.tsv name (now holding absolute
# paths) so existing input configs and docs that reference it keep working.
echo ">>> Writing map files (absolute paths -> ${TREE})"
for kind in ref tertiary somatic; do
	src="${TREE}/GRCh38.${kind}_map.${VERp}.template.tsv"
	dst="${DEST}/GRCh38.${kind}_map.${VERp}.template.tsv"
	sed "s|<prefix>|${TREE}|g" "$src" > "$dst"
	echo "    ${dst}"
done

# --- dbNSFP (license-gated, user-supplied) ------------------------------------
# dbnsfp_file/dbnsfp_file_index are left BLANK when no --dbnsfp is given, so
# family.wdl can detect "not provided" and skip the dbNSFP-dependent steps.
SOM="${DEST}/GRCh38.somatic_map.${VERp}.template.tsv"
if [[ -n "${DBNSFP}" ]]; then
	DBN_ABS="$(cd "$(dirname "${DBNSFP}")" && pwd)/$(basename "${DBNSFP}")"
	[[ -f "${DBN_ABS}" ]]       || { echo "ERROR: --dbnsfp file not found: ${DBN_ABS}" >&2; exit 1; }
	[[ -f "${DBN_ABS}.tbi" ]]   || echo "WARNING: ${DBN_ABS}.tbi not found next to dbNSFP file" >&2
	sed -i -E "s|^(dbnsfp_file)\t.*|\1\t${DBN_ABS}|; s|^(dbnsfp_file_index)\t.*|\1\t${DBN_ABS}.tbi|" "${SOM}"
	echo ">>> Patched dbNSFP path into ${SOM}"
else
	sed -i -E "s|^(dbnsfp_file)\t.*|\1\t|; s|^(dbnsfp_file_index)\t.*|\1\t|" "${SOM}"
	cat >&2 <<EOF

################################################################################
WARNING: dbNSFP was not provided. BCOR loss-of-function CANNOT be reported.
################################################################################
dbNSFP is license-gated, so somatic annotation will run WITHOUT the
dbNSFP-derived scores (BayesDel/REVEL/CADD/AlphaMissense), including the BCOR
loss-of-function assessment. The workflow skips these steps rather than fail,
but results will be incomplete.

Obtain dbNSFP $(m dbnsfp_ver) from $(m dbnsfp_download_page) (GRCh38 BGZF
files). To add it later without re-downloading anything:
    ./scripts/fetch_resources.sh --dbnsfp /path/to/dbNSFP_grch38.gz
EOF
fi

echo ">>> Done. Map files are in ${DEST}; resources under ${TREE}"
