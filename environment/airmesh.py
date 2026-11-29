#!/usr/bin/env python3
"""Air-domain tetrahedral mesher for multi-solid STEP assemblies. See /app/README.md.

usage: python3 /app/airmesh.py --step ASSEMBLY.step --config CONFIG.json --out DIR
"""
import argparse
import json
import sys
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--step", required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    report = {"status": "failed", "stage": "not_implemented", "region": None,
              "message": "The mesher has not been implemented yet."}
    (out / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    return 1


if __name__ == "__main__":
    sys.exit(main())
