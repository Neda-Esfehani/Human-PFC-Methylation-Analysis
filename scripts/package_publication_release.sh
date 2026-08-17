#!/usr/bin/env bash
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MANIFEST="${PROJECT_DIR}/publication_files.txt"
ARCHIVE="${PROJECT_DIR}/gtm_methylation_pipeline_source.tar.gz"

while IFS= read -r relative_path; do
  [[ -z "${relative_path}" ]] && continue
  if [[ ! -f "${PROJECT_DIR}/${relative_path}" ]]; then
    echo "Missing publication file: ${relative_path}" >&2
    exit 1
  fi
done < "${MANIFEST}"

tar -czf "${ARCHIVE}" -C "${PROJECT_DIR}" -T "${MANIFEST}"
sha256sum "${ARCHIVE}" > "${ARCHIVE}.sha256"

echo "Created ${ARCHIVE}"
echo "Created ${ARCHIVE}.sha256"
