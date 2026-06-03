#!/usr/bin/env python3
"""Plain-arithmetic E6 heavy-tail stress harness.

The deterministic margin statement is distribution-independent once every
sample is inside |eta| < tau/2. This script replays that check for the four
distribution families summarized in `results/paper_tables/e6_heavytail_summary.csv`.
It writes a compact generated CSV to `results/raw/e6_heavytail_generated.csv`.
"""

from __future__ import annotations

import csv
import math
import random
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "raw" / "e6_heavytail_generated.csv"

SIGMA = 2.69e-11
TAU = 4.92e-9
N = 10000
SEED = 0xC0FFEE


def gaussian(rng: random.Random, sigma: float) -> float:
    return rng.gauss(0.0, sigma)


def student_t_df3(rng: random.Random, sigma: float) -> float:
    z = rng.gauss(0.0, 1.0)
    chi2 = sum(rng.gauss(0.0, 1.0) ** 2 for _ in range(3))
    t = z * math.sqrt(3.0 / max(chi2, 1e-12))
    return t * sigma / math.sqrt(3.0)


def cauchy_clipped(rng: random.Random, sigma: float) -> float:
    gamma = sigma / 1.16
    u = rng.uniform(-0.5 + 1e-9, 0.5 - 1e-9)
    v = gamma * math.tan(math.pi * u)
    clip = 5.0 * gamma
    return max(-clip, min(clip, v))


def uniform_ring(rng: random.Random, sigma: float) -> float:
    r = sigma * math.sqrt(3.0)
    return rng.uniform(-r, r)


SAMPLERS = {
    "gaussian": gaussian,
    "student_t_df3": student_t_df3,
    "cauchy": cauchy_clipped,
    "uniform_ring_occupancy": uniform_ring,
}


def main() -> int:
    threshold = TAU / 2.0
    rows: list[dict[str, object]] = []
    for i, (name, sampler) in enumerate(SAMPLERS.items()):
        rng = random.Random(SEED + i)
        samples = [abs(sampler(rng, SIGMA)) for _ in range(N)]
        failures = sum(1 for v in samples if v >= threshold)
        rows.append({
            "distribution": name,
            "samples": N,
            "sigma": SIGMA,
            "tau": TAU,
            "threshold_tau_over_2": threshold,
            "max_abs_eta": max(samples),
            "inside_bound_shape_failure": failures,
        })
    with OUT.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    for row in rows:
        print(
            f"{row['distribution']}: max_abs_eta={row['max_abs_eta']:.3e} "
            f"failures={row['inside_bound_shape_failure']}"
        )
    print(f"wrote {OUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
