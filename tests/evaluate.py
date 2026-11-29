"""Collect evidence: run the candidate tool on every case and record the mesh checks.

Runs as root. The candidate runs as the unprivileged user against read-only inputs.
Writes /logs/verifier/evidence.json atomically at the end; scoring is compute_reward.py's job.
"""
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import meshcheck  # noqa: E402

TESTS = Path(__file__).resolve().parent
CASES = TESTS / "cases"
LOGS = Path(os.environ.get("VERIFIER_LOGS", "/logs/verifier"))
WORK = Path("/tmp/verifier-run")
TOOL = Path(os.environ.get("TOOL_PATH", "/app/airmesh.py"))
RUN_UID = 61873
CASE_TIMEOUT = 840


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run_case(index, case_dir):
    name = case_dir.name
    truth = json.loads((case_dir / "truth.json").read_text())
    config = json.loads((case_dir / "config.json").read_text())
    base = WORK / name
    inp, out = base / "input", base / "output"
    inp.mkdir(parents=True)
    out.mkdir()
    for item in ("assembly.step", "config.json"):
        shutil.copy2(case_dir / item, inp / item)
        os.chmod(inp / item, 0o444)
    os.chmod(inp, 0o555)
    os.chown(out, RUN_UID, RUN_UID)
    home = base / "home"
    home.mkdir()
    os.chown(home, RUN_UID, RUN_UID)
    os.chmod(base, 0o755)
    before = sha256(inp / "assembly.step")
    env = {"PATH": "/usr/local/bin:/usr/bin:/bin", "HOME": str(home), "LANG": "C.UTF-8",
           "OMP_NUM_THREADS": str(os.cpu_count() or 1), "PYTHONDONTWRITEBYTECODE": "1"}
    command = ["setpriv", f"--reuid={RUN_UID}", f"--regid={RUN_UID}", "--clear-groups",
               "python3", str(TOOL), "--step", str(inp / "assembly.step"),
               "--config", str(inp / "config.json"), "--out", str(out)]
    start = time.monotonic()
    timed_out, code = False, None
    try:
        proc = subprocess.run(command, cwd=str(home), env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              timeout=CASE_TIMEOUT, start_new_session=True)
        code = proc.returncode
        tail = proc.stdout.decode("utf-8", "replace")[-2000:]
    except subprocess.TimeoutExpired as error:
        timed_out = True
        tail = (error.stdout or b"").decode("utf-8", "replace")[-2000:]
        subprocess.run(["pkill", "-KILL", "-u", str(RUN_UID)], check=False)
    runtime = time.monotonic() - start
    input_intact = sha256(inp / "assembly.step") == before == sha256(case_dir / "assembly.step")
    record = {"case": index, "name": name, "kind": truth["kind"], "exit_code": code, "timed_out": timed_out,
              "runtime_s": round(runtime, 2), "input_intact": input_intact, "log_tail": tail}
    if timed_out:
        record.update(passed=False, checks={"finished_in_time": {"passed": False, "limit_s": CASE_TIMEOUT}})
        return record
    try:
        checks = meshcheck.evaluate_case(out, truth, config)
        record.update(passed=checks.passed and input_intact, checks=checks.items)
    except Exception as error:  # malformed candidate output that slipped past the readers
        record.update(passed=False, checks={"checker_accepts_output": {
            "passed": False, "error": f"{type(error).__name__}: {error}"}})
    shutil.rmtree(base, ignore_errors=True)
    return record


def main():
    LOGS.mkdir(parents=True, exist_ok=True)
    shutil.rmtree(WORK, ignore_errors=True)
    WORK.mkdir(parents=True)
    os.chmod(WORK, 0o755)
    case_dirs = sorted(p for p in CASES.iterdir() if p.is_dir())
    records = []
    tool_present = TOOL.is_file()
    for index, case_dir in enumerate(case_dirs, start=1):
        if not tool_present:
            records.append({"case": index, "name": case_dir.name, "passed": False, "input_intact": True,
                            "checks": {"tool_present": {"passed": False, "path": str(TOOL)}}})
            continue
        records.append(run_case(index, case_dir))
        print(f"[verifier] {case_dir.name}: {'pass' if records[-1]['passed'] else 'fail'} "
              f"({records[-1].get('runtime_s', 0)} s)", flush=True)
    evidence = {"gate_passed": all(r["input_intact"] for r in records), "cases": records,
                "collection_error": None}
    tmp = LOGS / "evidence.json.tmp"
    tmp.write_text(json.dumps(evidence, indent=1, allow_nan=False) + "\n")
    tmp.replace(LOGS / "evidence.json")


if __name__ == "__main__":
    try:
        main()
    except Exception:
        traceback.print_exc()
        sys.exit(2)
