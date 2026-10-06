# Sourced by launch.sh, fetch_resources.sh and bump_version.sh. Requires REPO_ROOT.

# Manifest schema this pipeline version can consume (see resources/manifest.tsv).
REQUIRED_MANIFEST_SCHEMA=1

pipeline_version() { tr -d '[:space:]' < "$REPO_ROOT/VERSION"; }

manifest_get() { # manifest_get KEY
	grep -vE '^[[:space:]]*#' "$REPO_ROOT/resources/manifest.tsv" |
		awk -F'\t' -v k="$1" '$1==k {print $2; exit}'
}

check_manifest_schema() {
	local have
	have=$(manifest_get manifest_schema)
	if [[ "$have" != "$REQUIRED_MANIFEST_SCHEMA" ]]; then
		echo "ERROR: resources/manifest.tsv has manifest_schema=${have:-<missing>}, this pipeline requires $REQUIRED_MANIFEST_SCHEMA." >&2
		return 1
	fi
}

# write_versions_tsv OUTFILE
write_versions_tsv() {
	local out="$1" report_dir="$REPO_ROOT/scripts/hifi-wgs-editing-qc-report"
	{
		printf 'component\tversion\n'
		printf 'pipeline\t%s\n' "$(pipeline_version)"
		printf 'pipeline_commit\t%s\n' "$(git -C "$REPO_ROOT" describe --tags --always --dirty 2>/dev/null || echo unknown)"
		printf 'manifest_schema\t%s\n' "$(manifest_get manifest_schema)"
		printf 'manifest_version\t%s\n' "$(manifest_get manifest_version)"
		printf 'report\t%s\n' "$(git -C "$report_dir" describe --tags --always 2>/dev/null || echo unknown)"
		printf 'knock_knock\t%s\n' "$(sed -nE 's|.*knock-knock\.git@([0-9a-f]+).*|\1|p' "$REPO_ROOT/knock-knock.def" | head -1)"
		printf 'wdl_common\t%s\n' "$(git -C "$REPO_ROOT/workflows/wdl-common" describe --tags --always 2>/dev/null || echo unknown)"
	} > "$out"
}
