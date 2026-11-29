"""Score the collected evidence and write the four verifier artifacts.

reward = (cases passed) / (cases), or 0 when an input file was modified. A case passes only if
every one of its checks passes. Infrastructure failures (missing, malformed or incomplete
evidence, or an exception here) give reward 0 with valid = 0. Every path writes evidence.json,
reward.txt, reward.json and details.json.
"""
import argparse
import json
import traceback
from pathlib import Path

CASES = Path(__file__).resolve().parent / "cases"


def expected_cases():
    return sorted(p.name for p in CASES.iterdir() if p.is_dir())


def load_evidence(logs):
    evidence = json.loads((logs / "evidence.json").read_text(encoding="utf-8"))
    if evidence.get("collection_error"):
        raise RuntimeError(f"evidence collection failed: {evidence['collection_error']}")
    cases, gate = evidence["cases"], evidence["gate_passed"]
    names = expected_cases()
    if type(gate) is not bool or not isinstance(cases, list) or len(cases) != len(names):
        raise ValueError("missing or incomplete evidence")
    for index, (case, name) in enumerate(zip(cases, names), start=1):
        if case.get("case") != index or case.get("name") != name or type(case.get("passed")) is not bool:
            raise ValueError(f"invalid evidence for case {index}")
    return evidence, cases, gate


def score(cases, gate):
    subscores = {c["name"]: int(c["passed"]) for c in cases}
    passed, total = sum(subscores.values()), len(cases)
    reward = passed / total if gate else 0.0
    if gate:
        reason = f"{passed} of {total} cases passed every check."
    else:
        reason = "An input file was modified during the run. Reward is zero."
    summary = {"reward": reward, "score": reward, "valid": 1, "gate_passed": int(gate),
               "passed_count": passed, "total_cases": total,
               **{f"case_{name}": value for name, value in subscores.items()}}
    failed_checks = {c["name"]: sorted(k for k, v in c.get("checks", {}).items() if not v.get("passed"))
                     for c in cases if not c["passed"]}
    details = {"subscores": subscores, "reason": reason,
               "additional_data": {"reason": reason, "gate_passed": gate, "failed_checks": failed_checks}}
    return summary, details


def write_atomic(path, text):
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(path)


def write_results(logs, summary, details):
    write_atomic(logs / "reward.json", json.dumps(summary, indent=2, allow_nan=False) + "\n")
    write_atomic(logs / "details.json", json.dumps(details, indent=2, allow_nan=False) + "\n")
    write_atomic(logs / "reward.txt", f"{summary['reward']:.12g}\n")


def failure(logs, error):
    reason = f"Verifier infrastructure failure while collecting or scoring evidence ({type(error).__name__}: {error})."
    try:
        current = json.loads((logs / "evidence.json").read_text(encoding="utf-8"))
        structured = isinstance(current, dict) and current.get("collection_error")
    except Exception:
        structured = False
    if not structured:
        write_atomic(logs / "evidence.json", json.dumps(
            {"gate_passed": False, "cases": [], "collection_error": reason}, indent=1) + "\n")
    summary = {"reward": 0.0, "score": 0.0, "valid": 0, "gate_passed": 0, "passed_count": 0,
               "total_cases": 0}
    details = {"subscores": {}, "reason": reason, "additional_data": {"reason": reason}}
    write_results(logs, summary, details)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("logs", nargs="?", type=Path, default=Path("/logs/verifier"))
    parser.add_argument("--fail-on-zero", action="store_true")
    args = parser.parse_args()
    logs = args.logs
    logs.mkdir(parents=True, exist_ok=True)
    try:
        _, cases, gate = load_evidence(logs)
        summary, details = score(cases, gate)
        write_results(logs, summary, details)
    except Exception as error:
        traceback.print_exc()
        summary = failure(logs, error)
    print(f"[verifier] reward {summary['reward']:.4f} valid {summary['valid']}", flush=True)
    return int(args.fail_on_zero and summary["reward"] == 0)


if __name__ == "__main__":
    raise SystemExit(main())
