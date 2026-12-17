#!/usr/bin/env bash
# Install a non-intrusive post-merge hook inside a local JOREK checkout so every
# `git pull` automatically flags whether tracked JOREK-DEBUG bugs were touched.
#
# Usage:
#   bash scripts/install_jorek_watch_hook.sh /path/to/JOREK

set -euo pipefail

if [ "$#" -ne 1 ]; then
  echo "Usage: $0 /path/to/JOREK" >&2
  exit 1
fi

JOREK_DIR="$(cd "$1" && pwd)"
DOCS_DIR="$(cd "$(dirname "$0")/.." && pwd)"
HOOK_PATH="${JOREK_DIR}/.git/hooks/post-merge"

if [ ! -d "${JOREK_DIR}/.git/hooks" ]; then
  echo "Error: ${JOREK_DIR} does not look like a Git checkout." >&2
  exit 1
fi

MARKER="# JOREK-DEBUG-WATCH-HOOK"
if [ -f "${HOOK_PATH}" ] && grep -q "${MARKER}" "${HOOK_PATH}"; then
  echo "Hook already installed at ${HOOK_PATH}."
  exit 0
fi

if [ ! -f "${HOOK_PATH}" ]; then
  printf '#!/usr/bin/env bash\n' > "${HOOK_PATH}"
fi

cat >> "${HOOK_PATH}" <<EOF

${MARKER}
if [ -f "${DOCS_DIR}/scripts/sync_jorek.py" ]; then
  echo "[JOREK-DEBUG] Checking merged JOREK HEAD against jorek_baseline.json..."
  python3 "${DOCS_DIR}/scripts/sync_jorek.py" --jorek-root "${JOREK_DIR}" --target HEAD || true
fi
EOF

chmod +x "${HOOK_PATH}"
echo "Installed JOREK-DEBUG post-merge watch hook at ${HOOK_PATH}."
