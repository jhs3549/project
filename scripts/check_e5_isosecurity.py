#!/usr/bin/env python3
"""Check the paper-facing E5 iso-security table against the 128-bit gate.

This is the fast CSV consistency check. The Sage/lattice-estimator rerun for
the same table is scripted in `scripts/run_e5_lattice_estimator.sage`, with the
environment recorded in `environment.lock`.
"""

from __future__ import annotations

import csv
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
TABLE = ROOT / "results" / "paper_tables" / "e5_isosecurity_summary.csv"


def parse_lambda(value: str) -> float | None:
    value = value.strip()
    if not value or value.startswith("<"):
        return None
    return float(value)


def main() -> int:
    ok = True
    with TABLE.open(newline="") as f:
        for row in csv.DictReader(f):
            lam = parse_lambda(row["lambda_est"])
            mtype = row["measurement_type"]
            config = row["config"]
            used_for = row["used_for"]
            if mtype == "direct" and (lam is None or lam < 128.0):
                ok = False
                print(f"FAIL {config}: lambda_est={row['lambda_est']} used_for={used_for}")
            else:
                status = "ENGINEERING" if lam is None else "OK"
                print(f"{status} {config}: lambda_est={row['lambda_est']} used_for={used_for}")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
