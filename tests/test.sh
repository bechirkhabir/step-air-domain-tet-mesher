#!/usr/bin/env bash
# Stage 1 collects evidence (evaluate.py); stage 2 scores it (compute_reward.py).
set -u
mkdir -p /logs/verifier
chmod 700 /tests
cd /tests
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONPATH PYTHONHOME

write_collection_failure() {
    python3 -I - "$1" <<'PY'
import json, sys, pathlib
path = pathlib.Path("/logs/verifier/evidence.json")
tmp = path.with_name("evidence.json.tmp")
tmp.write_text(json.dumps({"gate_passed": False, "cases": [], "collection_error": sys.argv[1]}) + "\n")
tmp.replace(path)
PY
}

write_collection_failure "Evaluator did not publish evidence."
python3 -I /tests/evaluate.py || write_collection_failure "Evaluator exited with status $?."
exec python3 -I /tests/compute_reward.py --fail-on-zero
