#!/bin/bash
# Lists the files of expected_outputs.txt that are missing, with paths relative to the repository root.
# Run from the repository root.

set -euo pipefail
manifest=expected_outputs.txt
[[ -f "$manifest" && -s "$manifest" ]] || { echo "Missing $manifest" >&2; exit 1; }

expected=0; missing=0
while read -r line; do
  [[ -z "$line" || "$line" == \#* ]] && continue
  for path in $(eval "printf '%s\n' $line"); do
    expected=$((expected + 1))
    [[ -f "$path" && -s "$path" ]] || { echo "MISSING  ${path}"; missing=$((missing + 1)); }
  done
done < "$manifest"
echo "${expected} expected files, ${missing} missing"
