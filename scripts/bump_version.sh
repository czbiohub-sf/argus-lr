#!/usr/bin/env bash
# Usage: scripts/bump_version.sh {major|minor|patch}
# Bumps VERSION, stamps the CHANGELOG, commits, and creates an annotated tag
# wdl-vX.Y.Z. Does not push.
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$REPO_ROOT/scripts/lib_version.sh"
cd "$REPO_ROOT"

level="${1:-}"
[[ "$level" =~ ^(major|minor|patch)$ ]] || { echo "Usage: $0 {major|minor|patch}" >&2; exit 2; }

die() { echo "ERROR: $*" >&2; exit 1; }

[[ "$(git rev-parse --abbrev-ref HEAD)" == "main" ]] || die "not on main"
[[ -z "$(git status --porcelain --untracked-files=no)" ]] || die "working tree has uncommitted changes to tracked files"
check_manifest_schema || exit 1

report_dir=scripts/hifi-wgs-editing-qc-report
report_tag=$(git -C "$report_dir" describe --tags --exact-match 2>/dev/null) ||
	die "$report_dir is not on a tag; tag the report repo and update the submodule pointer first"
git submodule status | grep -q '^[-+U]' && die "a submodule is uninitialised, modified, or conflicted"

# CHANGELOG.md must have entries under "## Unreleased".
unreleased=$(awk '/^## Unreleased/{f=1;next} /^## /{f=0} f' CHANGELOG.md | grep -vE '^[[:space:]]*$' || true)
[[ -n "$unreleased" ]] || die "CHANGELOG.md has no entries under '## Unreleased'"

old=$(pipeline_version)
IFS=. read -r maj min pat <<<"$old"
case "$level" in
	major) maj=$((maj + 1)); min=0; pat=0 ;;
	minor) min=$((min + 1)); pat=0 ;;
	patch) pat=$((pat + 1)) ;;
esac
new="$maj.$min.$pat"

# Warn when the diff since the last tag looks like it needs a larger bump.
last_tag=$(git describe --tags --abbrev=0 --match 'wdl-v*' 2>/dev/null || true)
if [[ -n "$last_tag" && "$level" != major ]]; then
	if git diff "$last_tag" -- workflows/edit-qc/crispr_edit.schema.json | grep -qE '^-[^-]'; then
		echo "WARNING: crispr_edit.schema.json has removed or changed lines since $last_tag; consider a major bump." >&2
	fi
	if git diff "$last_tag" -- workflows/family.wdl | grep -qE '^-[[:space:]]+[A-Z][A-Za-z_]*\??[[:space:]]+[a-z_]+( |$)'; then
		echo "WARNING: family.wdl inputs may have been removed or changed since $last_tag; consider a major bump." >&2
	fi
fi

read -r -p "Bump $old -> $new (report $report_tag)? [y/N] " ans
[[ "$ans" == y ]] || die "aborted"

echo "$new" > VERSION
sed -i "s|String workflow_version = \"[^\"]*\"|String workflow_version = \"$new\"|" workflows/family.wdl
sed -i "s|^## Unreleased\$|## Unreleased\n\n## wdl-v$new - $(date +%F)|" CHANGELOG.md

git add VERSION workflows/family.wdl CHANGELOG.md
git commit -m "release wdl-v$new"
git tag -a "wdl-v$new" -m "wdl-v$new (report $report_tag, manifest_version $(manifest_get manifest_version))"
echo "Created tag wdl-v$new. Push with: git push origin main wdl-v$new"
