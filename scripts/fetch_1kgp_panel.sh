#!/usr/bin/env bash
#
# Fetch the 1000 Genomes sample panel, which assigns each sample to a
# population and super-population.
#
# Usage: scripts/fetch_1kgp_panel.sh [destination_dir]

set -euo pipefail

DEST="${1:-data/panels}"
URL="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel"
OUT="${DEST}/integrated_call_samples_v3.20130502.ALL.panel"

mkdir -p "${DEST}"

if [ -f "${OUT}" ]; then
    echo "already present: ${OUT}"
else
    echo "fetching ${URL}"
    curl -fsSL -o "${OUT}" "${URL}"
fi

# Record what was fetched and when. The panel is an input to every
# figure, so it needs an identity beyond its path.
printf '%s\n' \
    "url: ${URL}" \
    "retrieved: $(date -u +%Y-%m-%dT%H:%M:%SZ)" \
    "sha256: $(shasum -a 256 "${OUT}" | cut -d' ' -f1)" \
    > "${OUT}.provenance"

echo
echo "wrote ${OUT}"
echo "samples: $(($(wc -l < "${OUT}") - 1))"
echo
echo "super-population counts:"
tail -n +2 "${OUT}" | awk '{print $3}' | sort | uniq -c | sort -rn
