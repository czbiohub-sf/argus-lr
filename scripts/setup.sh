#!/bin/bash
# setup.sh: one-time setup entry point.
#
# Downloads the reference resources listed in resources/manifest.tsv from their
# original hosts via scripts/fetch_resources.sh. Pass-through args (e.g.
# --dest DIR, --dbnsfp FILE) go to fetch_resources.sh.
#
# Container images (including the locally-built knock-knock image, which has no
# usable prebuilt container) are prepulled/built by scripts/launch.sh Phase 1,
# into the shared --cache-dir, not here, so there's only one container cache
# location to manage. See AGENTS.md guardrail 6.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

"${SCRIPT_DIR}/fetch_resources.sh" "$@"
