#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

mkdir -p data/interim/extracted/charls data/interim/extracted/hrs data/interim/extracted/elsa

extract_from_zip() {
  local zip_path="$1"
  local pattern="$2"
  local out_path="$3"

  if [[ ! -f "$zip_path" ]]; then
    echo "ERROR: Missing zip: $zip_path" >&2
    return 1
  fi

  local member
  member="$(unzip -Z1 "$zip_path" | grep -iE "$pattern" | head -n 1 || true)"
  if [[ -z "$member" ]]; then
    echo "ERROR: Could not find member matching /$pattern/ inside: $zip_path" >&2
    return 1
  fi

  echo "Extracting: $member -> $out_path"
  unzip -p "$zip_path" "$member" > "$out_path"

  if [[ ! -s "$out_path" ]]; then
    echo "ERROR: Extracted file is empty: $out_path" >&2
    return 1
  fi
}

# CHARLS
CHARLS_ZIP="${CHARLS_ZIP:-data/raw/gateway/charls/H_CHARLS_D_Data.zip}"
extract_from_zip "$CHARLS_ZIP" "H_CHARLS_D_Data\\.dta$" "data/interim/extracted/charls/H_CHARLS_D_Data.dta"

# HRS (RAND)
HRS_ZIP="${HRS_ZIP:-data/raw/gateway/hrs/randhrs1992_2022v1_STATA.zip}"
extract_from_zip "$HRS_ZIP" "randhrs1992_2022v1\\.dta$" "data/interim/extracted/hrs/randhrs1992_2022v1.dta"

# ELSA (UKDS SN 5050; harmonized extract)
ELSA_ZIP="${ELSA_ZIP:-}"
if [[ -z "${ELSA_ZIP}" ]]; then
  ELSA_ZIP="$(ls -1 data/raw/gateway/elsa/*.zip 2>/dev/null | head -n 1 || true)"
fi
if [[ -z "${ELSA_ZIP}" ]]; then
  echo "ERROR: Missing ELSA zip. Place it under data/raw/gateway/elsa/ or set ELSA_ZIP=..." >&2
  exit 1
fi
extract_from_zip "$ELSA_ZIP" "gh_elsa_h\\.dta$" "data/interim/extracted/elsa/gh_elsa_h.dta"

echo "OK: extracted cohort files under data/interim/extracted/."

