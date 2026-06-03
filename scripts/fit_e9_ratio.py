#!/usr/bin/env python3
"""Recompute the E9 log-ratio fit from the paper-facing E2 table.

The model is

    log(T_QAM / T_AKP) = alpha + beta * b.

By default the script reads `results/paper_tables/e2_wider_digit_latency.csv`
and compares the recomputed coefficients with
`results/paper_tables/e9_projection.csv`.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
E2 = ROOT / "results" / "paper_tables" / "e2_wider_digit_latency.csv"
E9 = ROOT / "results" / "paper_tables" / "e9_projection.csv"


def linear_fit(xs: list[float], ys: list[float]) -> tuple[float, float]:
    n = float(len(xs))
    sx = sum(xs)
    sy = sum(ys)
    sxx = sum(x * x for x in xs)
    sxy = sum(x * y for x, y in zip(xs, ys))
    den = n * sxx - sx * sx
    if den == 0:
        raise ValueError("degenerate fit")
    beta = (n * sxy - sx * sy) / den
    alpha = (sy - beta * sx) / n
    return alpha, beta


def read_e2() -> list[dict[str, str]]:
    with E2.open(newline="") as f:
        return list(csv.DictReader(f))


def read_e9_full_fit() -> dict[str, str]:
    with E9.open(newline="") as f:
        for row in csv.DictReader(f):
            if row["anchor"] == "full_fit":
                return row
    raise ValueError("full_fit row missing from e9_projection.csv")


def main() -> int:
    rows = [r for r in read_e2() if 3 <= int(r["b"]) <= 9]
    xs = [float(r["b"]) for r in rows]
    ys = [math.log(float(r["ratio_QAM_over_AKP"])) for r in rows]
    alpha, beta = linear_fit(xs, ys)
    mult = math.exp(beta)

    expected = read_e9_full_fit()
    exp_alpha = float(expected["alpha"])
    exp_beta = float(expected["beta"])
    exp_mult = float(expected["per_b_multiplier"])

    print(f"alpha={alpha:.6f} beta={beta:.6f} per_b_multiplier={mult:.6f}")
    print(
        "paper_table="
        f"alpha={exp_alpha:.6f} beta={exp_beta:.6f} "
        f"per_b_multiplier={exp_mult:.6f}"
    )
    print(
        "rounded_match="
        f"{round(alpha, 2) == round(exp_alpha, 2) and round(beta, 2) == round(exp_beta, 2)}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
