"""Closed-tank runs scored against the exact equilibrium: each free shape's share
within its size, 3 to 6 cells, as a mean over seeds with a 95% t-interval; mass action with lambda fitted on dimers
and absolute, N_n / ((N1 + 1)...(N1 + n)) against (4k)^(n - 1) W_n; and how
often a complex grew past 6 cells, where holes can form and the 2.5D engine may part from strict 2D.

    nice -n 19 uv run python -m polysoup.benchmarks.compare RUNS.jsonl [RUNS.jsonl ...]
"""

import math
import statistics
import sys
from collections import Counter
from typing import Any

from polysoup.benchmarks.closed_tank import LARGEST, TANKS, read_runs
from polysoup.benchmarks.exact import Shape, fixed_weights, shape_name, shape_shares, size_weights

T_975 = {
    1: 12.706,
    3: 3.182,
    7: 2.365,
    15: 2.131,
    31: 2.040,
    63: 1.998,
}  # Student's t, 97.5%, by degrees of freedom (seeds - 1)
NAMES = {
    "000110": "L3",
    "000102": "I3",
    "00011011": "O4",
    "00010210": "L4",
    "00010211": "T4",
    "00011112": "S4",
    "00010203": "I4",
    "0001021011": "P5",
}
SHOWN_SHARE = 0.05  # shapes below this exact share are left out of the table

type Run = dict[str, Any]


def interval(values: list[float]) -> tuple[float, float, float]:
    """The mean and its 95% t-interval over seeds."""
    mean = statistics.mean(values)
    half = T_975[len(values) - 1] * statistics.stdev(values) / math.sqrt(len(values))
    return mean, mean - half, mean + half


def rising(monomers: int, size: int) -> int:
    """(N1 + 1)(N1 + 2)...(N1 + n): N_n over this is the unbiased mass-action term in a closed tank."""
    return math.prod(monomers + step for step in range(1, size + 1))


def run_sizes(run: Run) -> list[Counter[int]]:
    """Each sample's complexes by size."""
    return [Counter({int(size): count for size, count in sample["sizes"].items()}) for sample in run["samples"]]


def seed_shares(run: Run, size: int) -> tuple[dict[str, float], int]:
    """One seed's share of each free shape among its complexes of this size, over all samples, and their number."""
    counts: Counter[str] = Counter()
    for sample in run["samples"]:
        for shape, count in sample["shapes"].items():
            if len(shape) == 2 * size:
                counts[shape] += count
    total = sum(counts.values())
    return ({shape: count / total for shape, count in counts.items()} if total else {}), total


def verdict(low: float, expected: float, high: float) -> str:
    return "inside" if low <= expected <= high else "OUTSIDE"


def score_shares(runs: list[Run], exact: dict[int, dict[Shape, float]]) -> None:
    """Every free shape of 3 to LARGEST cells whose exact share is at least SHOWN_SHARE, against the runs."""
    for size in range(3, LARGEST + 1):
        per_seed = [seed_shares(run, size) for run in runs]
        seen = [total for _, total in per_seed]
        print(f"  n = {size}: complexes seen per seed {min(seen)}-{max(seen)}")
        if min(seen) == 0:
            print("    a seed saw none: skipped")
            continue
        for free, share in sorted(exact[size].items(), key=lambda item: -item[1]):
            if share < SHOWN_SHARE:
                continue
            key = shape_name(free)
            mean, low, high = interval([shares.get(key, 0.0) for shares, _ in per_seed])
            print(
                f"    {NAMES.get(key, key):>12}  exact {share:.4f}  measured {mean:.4f} [{low:.4f}, {high:.4f}]"
                f"  ratio {mean / share:.3f}  {verdict(low, share, high)}"
            )


def score_fitted_mass_action(runs: list[Run], weights: dict[int, float], volume: int) -> None:
    """Lambda fitted on dimers per seed, then trimers and tetramers predicted from it."""
    for size in (3, 4):
        ratios: list[float] = []
        for run in runs:
            samples = run_sizes(run)
            dimer_term = statistics.mean(sizes[2] / rising(sizes[1], 2) for sizes in samples)
            size_term = statistics.mean(sizes[size] / rising(sizes[1], size) for sizes in samples)
            fitted = dimer_term * volume / weights[2]
            ratios.append(size_term / ((fitted / volume) ** (size - 1) * weights[size]))
        mean, low, high = interval(ratios)
        print(f"  mass action, lambda from dimers, n = {size}: measured / predicted {mean:.3f} [{low:.3f}, {high:.3f}]")


def score_absolute_mass_action(runs: list[Run], weights: dict[int, float], volume: int) -> None:
    """Absolute mass action: N_n / ((N1 + 1)...(N1 + n)) against (4k)^(n - 1) W_n, k = 2 / V, nothing fitted."""
    meeting = 2 / volume
    for size in range(2, LARGEST + 1):
        predicted = (4 * meeting) ** (size - 1) * weights[size]
        ratios = [
            statistics.mean(sizes[size] / rising(sizes[1], size) for sizes in run_sizes(run)) / predicted
            for run in runs
        ]
        mean, low, high = interval(ratios)
        print(
            f"  absolute mass action, n = {size}: measured / predicted {mean:.3f} [{low:.3f}, {high:.3f}]"
            f"  {verdict(low, 1.0, high)}"
        )


def report_oversize(runs: list[Run]) -> None:
    """How often a complex grew past LARGEST cells (a hole could form), and how much material it held."""
    samples = [sizes for run in runs for sizes in run_sizes(run)]
    with_large = sum(1 for sizes in samples if max(sizes) > LARGEST)
    cells = sum(size * count for size, count in samples[0].items())
    held = statistics.mean(
        sum(size * count for size, count in sizes.items() if size > LARGEST) / cells for sizes in samples
    )
    largest = max(max(sizes) for sizes in samples)
    print(
        f"  complexes over {LARGEST} cells: in {with_large} of {len(samples)} samples"
        f" ({with_large / len(samples):.2e}),"
        f" holding {held:.2e} of the cells on average; largest seen {largest}"
    )


def score_tank(name: str, runs: list[Run]) -> None:
    """Every score for one tank's runs."""
    tank = TANKS[name]
    weights = fixed_weights(LARGEST, tank.temperature, tank.sides, tank.chemistry())
    seconds = sum(run["seconds"] for run in runs)
    print(
        f"\n=== {name}: sides {tank.sides}, T {tank.temperature}, V {tank.volume}, {tank.cells} cells,"
        f" alpha {runs[0]['settings']['alpha']},"
        f" {len(runs)} seeds x {runs[0]['settings']['sweeps']} sweeps ({len(runs[0]['samples'])} samples each),"
        f" commit {runs[0]['commit'][:8]}, {seconds / 3600:.2f} CPU-h"
    )
    score_shares(runs, shape_shares(weights))
    score_fitted_mass_action(runs, size_weights(weights), tank.volume)
    score_absolute_mass_action(runs, size_weights(weights), tank.volume)
    report_oversize(runs)


def main(paths: list[str]) -> None:
    by_tank: dict[str, list[Run]] = {}
    for path in paths:
        for run in read_runs(path):
            by_tank.setdefault(run["tank"], []).append(run)
    for name, runs in by_tank.items():
        score_tank(name, runs)


if __name__ == "__main__":
    main(sys.argv[1:])
