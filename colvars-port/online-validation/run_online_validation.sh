#!/usr/bin/env bash
set -euo pipefail

test_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source_dir="${1:-${test_dir}/..}"

python3 "${test_dir}/test_semantics.py"
python3 "${test_dir}/test_history_validator.py"
python3 "${test_dir}/audit_online_source.py" --source-dir "${source_dir}"

if [[ -n "${CZAR_HISTORY:-}" ]]; then
  python3 "${test_dir}/validate_czar_history.py" "${CZAR_HISTORY}"
fi

echo "PASS: FK online validation harness"
