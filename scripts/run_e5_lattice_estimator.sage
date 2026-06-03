#!/usr/bin/env sage -python
"""Rerun the E5 iso-security ledger with the pinned lattice-estimator.

Usage:
    sage -python scripts/run_e5_lattice_estimator.sage \
        --estimator third_party/lattice-estimator

The script reads results/paper_tables/e5_isosecurity_summary.csv by default
and emits one CSV row per estimator-direct configuration. It expects the
lattice-estimator checkout at commit 6019056 and SageMath 10.7, as recorded in
environment.lock.
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_TABLE = ROOT / "results" / "paper_tables" / "e5_isosecurity_summary.csv"
PINNED_ESTIMATOR_COMMIT = "6019056"


def _parse_float(value: str) -> float | None:
    value = value.strip()
    if not value or value.startswith("<"):
        return None
    return float(value)


def _rop_log2(value) -> float:
    if hasattr(value, "log2"):
        return float(value.log2())
    try:
        from sage.all import log

        return float(log(value, 2))
    except Exception:
        return math.log(float(value), 2.0)


def _check_estimator_path(path: Path) -> None:
    if not (path / "estimator").is_dir():
        raise SystemExit(
            f"missing lattice-estimator package at {path}; clone "
            f"https://github.com/malb/lattice-estimator and checkout "
            f"{PINNED_ESTIMATOR_COMMIT}"
        )
    git_dir = path / ".git"
    if git_dir.is_dir():
        commit = subprocess.check_output(
            ["git", "-C", str(path), "rev-parse", "--short=7", "HEAD"],
            text=True,
        ).strip()
        if commit != PINNED_ESTIMATOR_COMMIT:
            print(
                f"warning: estimator commit is {commit}, expected "
                f"{PINNED_ESTIMATOR_COMMIT}",
                file=sys.stderr,
            )


def _estimate_lambda(log_n: int, log_q: float, estimator_path: Path) -> float:
    sys.path.insert(0, str(estimator_path))

    from estimator import LWE, ND
    from estimator.lwe_parameters import LWEParameters

    n = 2 ** int(log_n)
    q = 2 ** int(round(float(log_q)))
    params = LWEParameters(
        n=n,
        q=q,
        Xs=ND.SparseTernary(96, 96, n=n),
        Xe=ND.DiscreteGaussian(3.19),
        m=n,
    )
    result = LWE.estimate(params)
    return min(_rop_log2(result[key]["rop"]) for key in result)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--table", type=Path, default=DEFAULT_TABLE)
    parser.add_argument(
        "--estimator",
        type=Path,
        default=ROOT / "third_party" / "lattice-estimator",
    )
    parser.add_argument(
        "--all",
        action="store_true",
        help="also run rows not tagged as direct measurement anchors",
    )
    args = parser.parse_args()

    _check_estimator_path(args.estimator)

    writer = csv.DictWriter(
        sys.stdout,
        fieldnames=[
            "config",
            "N",
            "logN",
            "logQ_or_logQLP",
            "lambda_est_rerun",
            "lambda_est_table",
            "status",
        ],
    )
    writer.writeheader()

    with args.table.open(newline="") as handle:
        for row in csv.DictReader(handle):
            if not args.all and row.get("measurement_type") != "direct":
                continue
            log_q = _parse_float(row["logQ_or_logQLP"])
            if log_q is None:
                writer.writerow(
                    {
                        "config": row["config"],
                        "N": row["N"],
                        "logN": row["logN"],
                        "logQ_or_logQLP": row["logQ_or_logQLP"],
                        "lambda_est_rerun": "",
                        "lambda_est_table": row["lambda_est"],
                        "status": "skipped-nonnumeric-logQ",
                    }
                )
                continue
            lam = _estimate_lambda(int(row["logN"]), log_q, args.estimator)
            table_lam = _parse_float(row["lambda_est"])
            status = "ok"
            if table_lam is not None and abs(lam - table_lam) > 1.0:
                status = "check-difference"
            writer.writerow(
                {
                    "config": row["config"],
                    "N": row["N"],
                    "logN": row["logN"],
                    "logQ_or_logQLP": row["logQ_or_logQLP"],
                    "lambda_est_rerun": f"{lam:.2f}",
                    "lambda_est_table": row["lambda_est"],
                    "status": status,
                }
            )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
