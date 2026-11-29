#!/usr/bin/env python3
"""Run /app/airmesh.py on /app/example the way acceptance runs it and apply every acceptance check.

usage: python3 /app/selfcheck.py [--step S --config C --truth T]

The checks and tolerances are the ones acceptance applies to each assembly (code in
/app/selfcheck_lib): the report and both mesh files, labels and region names, orientation,
conformity, the outer box, box filling and box-face labels, quality and budget, surface
deviation and region volumes against the exact geometry in the truth file, probe labels,
random points classified against the exact geometry, connected regions, the MEDIT file and
the report contents. For an assembly whose truth file has kind "reject" it checks the
rejection instead. With --step, --config and --truth it checks another assembly; the truth
file uses the format of /app/example/truth.json.
"""
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "selfcheck_lib"))
import meshcheck  # noqa: E402

RUN_UID = 61873
LIMIT_S = 840


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run_like_acceptance(args, work):
    """Run the tool as acceptance runs it: as the unprivileged user, with read-only copies of
    the inputs, a fresh output directory and a private home. Falls back to the current user
    when not running as root."""
    inp, out, home = work / "input", work / "output", work / "home"
    inp.mkdir()
    out.mkdir()
    home.mkdir()
    shutil.copy(args.step, inp / "assembly.step")
    shutil.copy(args.config, inp / "config.json")
    for f in inp.iterdir():
        f.chmod(0o444)
    inp.chmod(0o555)
    before = sha256(inp / "assembly.step")
    command = [sys.executable, str(HERE / "airmesh.py"), "--step", str(inp / "assembly.step"),
               "--config", str(inp / "config.json"), "--out", str(out)]
    if os.geteuid() == 0:
        os.chmod(work, 0o755)
        os.chown(out, RUN_UID, RUN_UID)
        os.chown(home, RUN_UID, RUN_UID)
        command = ["setpriv", f"--reuid={RUN_UID}", f"--regid={RUN_UID}", "--clear-groups"] + command
    env = {"PATH": "/usr/local/bin:/usr/bin:/bin", "HOME": str(home), "LANG": "C.UTF-8",
           "OMP_NUM_THREADS": str(os.cpu_count() or 1), "PYTHONDONTWRITEBYTECODE": "1"}
    start = time.monotonic()
    timed_out = False
    try:
        run = subprocess.run(command, cwd=str(home), env=env, capture_output=True, text=True, timeout=LIMIT_S)
        print(run.stdout[-1500:], run.stderr[-1500:])
    except subprocess.TimeoutExpired:
        timed_out = True
        if os.geteuid() == 0:
            subprocess.run(["pkill", "-KILL", "-u", str(RUN_UID)], check=False)
    runtime = time.monotonic() - start
    intact = sha256(inp / "assembly.step") == before == sha256(args.step)
    who = "61873" if os.geteuid() == 0 else str(os.geteuid())
    print(f"tool finished in {runtime:.1f} s (user {who})")
    return out, runtime, timed_out, intact


def show(name, item):
    detail = ", ".join(f"{k}={json.dumps(v)[:120]}" for k, v in item.items() if k != "passed")
    print(f"{'PASS' if item['passed'] else 'FAIL'}  {name}  {detail}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--step", default=str(HERE / "example/assembly.step"))
    ap.add_argument("--config", default=str(HERE / "example/config.json"))
    ap.add_argument("--truth", default=str(HERE / "example/truth.json"))
    args = ap.parse_args()
    config = json.loads(Path(args.config).read_text())
    truth = json.loads(Path(args.truth).read_text())
    items = {}
    with tempfile.TemporaryDirectory() as work:
        out, runtime, timed_out, intact = run_like_acceptance(args, Path(work))
        items["finished_in_time"] = {"passed": not timed_out, "runtime_s": round(runtime, 1), "limit_s": LIMIT_S}
        items["input_untouched"] = {"passed": intact}
        if not timed_out:
            started = time.monotonic()
            try:
                checks = meshcheck.evaluate_case(out, truth, config)
                items.update(checks.items)
            except Exception as error:  # output so malformed that the readers gave up
                items["checker_accepts_output"] = {"passed": False, "error": f"{type(error).__name__}: {error}"}
            print(f"checks took {time.monotonic() - started:.1f} s")
    for name, item in items.items():
        show(name, item)
    failed = [n for n, v in items.items() if not v["passed"]]
    verdict = ("every acceptance check holds for this assembly" if not failed
               else "not accepted yet; failed: " + ", ".join(failed))
    print(f"{len(items) - len(failed)}/{len(items)} checks passed: {verdict}")
    return 0 if not failed else 1


if __name__ == "__main__":
    sys.exit(main())
