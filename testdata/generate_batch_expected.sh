#!/usr/bin/env bash

set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

RESULTS_DIR="batch/dockq_results"
EXPECTED_JSON="batch/expected.json"

mkdir -p "$RESULTS_DIR"
shopt -s nullglob

for n in $(seq 1 75); do
  matches=(batch/models/model_"${n}".*)

  if (( ${#matches[@]} == 0 )); then
    echo "Missing model file for index ${n}" >&2
    exit 1
  fi

  if (( ${#matches[@]} > 1 )); then
    echo "Ambiguous model match for index ${n}: ${matches[*]}" >&2
    exit 1
  fi

  model_path="${matches[0]}"
  result_path="${RESULTS_DIR}/res_${n}.json"

  echo "Running DockQ for ${model_path}"
  DockQ "$model_path" batch/reference.cif --json "$result_path" --short
done

python <<'PY'
import json
from pathlib import Path


RESULTS_DIR = Path("batch/dockq_results")
OUTPUT_PATH = Path("batch/expected.json")


def combine(values):
    first = values[0]

    if all(isinstance(value, dict) for value in values):
        key_sets = [set(value.keys()) for value in values]
        if any(keys != key_sets[0] for keys in key_sets[1:]):
            raise ValueError("JSON result keys do not match across DockQ outputs")

        return {
            key: combine([value[key] for value in values])
            for key in values[0]
        }

    if all(value == first for value in values[1:]):
        return first

    return values


result_paths = [RESULTS_DIR / f"res_{n}.json" for n in range(1, 76)]
missing = [str(path) for path in result_paths if not path.is_file()]
if missing:
    raise FileNotFoundError(f"Missing DockQ results: {missing}")

records = []
for path in result_paths:
    with path.open() as handle:
        record = json.load(handle)

    if "model" in record:
        record["model"] = Path(record["model"]).name

    records.append(record)

combined = combine(records)

with OUTPUT_PATH.open("w") as handle:
    json.dump(combined, handle, indent=2)
    handle.write("\n")

print(f"Wrote {OUTPUT_PATH}")
PY
