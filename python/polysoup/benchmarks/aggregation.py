"""Irreversible aggregation: a closed tank of sticky monomers so cold that
every meeting that does not clash sticks and nothing parts, each pair of exposed sides on different complexes meeting
k = 2 / V times a sweep. If every cluster stays a tree (2 n + 2 exposed sides) and nothing clashes, the sides
sum to 2 (N0 + N), dN/dt = -2 k (N0 + N)^2, and with tau = 4 k N0 t, N / N0 = (1 - tau) / (1 + tau) (mean field,
pre-gel). Kinetic, not equilibrium, and clusters soon pass 6 cells: in 2.5D a side facing a hole is exposed, in strict
2D it is not, so the two may part once holes form.

    nice -n 19 uv run python -m polysoup.benchmarks.aggregation OUT.jsonl SEEDS SWEEPS
    e.g.  ... aggregation runs/aggregation.jsonl 1-32 300
    nice -n 19 uv run python -m polysoup.benchmarks.aggregation --compare RUNS.jsonl
"""

import json
import os
import sys
import time
from multiprocessing import Pool
from typing import Any

from polysoup.benchmarks.closed_tank import WORKERS, Tank, filled_soup, provenance, read_runs, seeds_from
from polysoup.benchmarks.compare import interval
from polysoup.clock import Clock
from polysoup.mechanisms import Binding, Conditions, SwitchOff, SwitchOn
from polysoup.rng import Rng
from polysoup.soup import Outcome, Soup

TANK = Tank((0, 0, 0, 0), [(0, 0)], [], 0.05, 2_000_000, cells=1000)  # T 0.05, V 2 x 10^6, 1000 monomers
REPORTED_TAUS = (0.1, 0.2, 0.3, 0.4, 0.6)  # where N / N0 is reported against the tree prediction


def side_pairs(soup: Soup) -> tuple[int, int]:
    """Every exposed side in the tank, and the pairs of them on different complexes."""
    per_complex = [len(soup.exposed_sides(body)) for body in soup.complexes.values()]
    sides = sum(per_complex)
    return sides, (sides * sides - sum(count * count for count in per_complex)) // 2


def aggregate(job: tuple[int, int]) -> str:
    """One tank as a JSON line: each sweep's complexes, exposed sides, side pairs and the meetings that followed."""
    seed, sweeps = job
    os.nice(19)  # lowest priority: the machine is shared
    soup = filled_soup(TANK)
    clock = Clock(
        [Binding(TANK.chemistry()), SwitchOn(), SwitchOff()], Conditions(TANK.temperature, TANK.volume, 0.0, alpha=0.0)
    )
    rng = Rng(seed)
    started = time.time()
    rows: list[dict[str, int]] = []
    for sweep in range(sweeps + 1):
        complexes = len(soup.complexes)
        sides, pairs = side_pairs(soup)
        tally = clock.run(soup, rng, 1.0)
        meetings = tally[f"bind: {Outcome.BOUND}"] + tally[f"bind: {Outcome.CLASH}"]
        parted = tally[f"switch off: {Outcome.PARTED}"]
        row = {"sweep": sweep, "complexes": complexes, "sides": sides, "side pairs": pairs}
        rows.append(row | {"meetings": meetings, "parted": parted})
    record = {"seed": seed, "sweeps": sweeps, "seconds": time.time() - started}
    return json.dumps(record | provenance() | {"rows": rows})


def compare(paths: list[str]) -> None:
    """N / N0 against the tree prediction at the reported taus, the sides against the tree value, and the kernel."""
    runs = [run for path in paths for run in read_runs(path)]
    meeting = 2 / TANK.volume
    on_chance = Conditions(TANK.temperature, TANK.volume, 0.0, alpha=0.0).on_chance
    print(f"=== aggregation: {len(runs)} seeds x {runs[0]['sweeps']} sweeps, commit {runs[0]['commit'][:8]}")
    for tau in REPORTED_TAUS:
        sweep = round(tau / (4 * meeting * TANK.cells))
        measured = interval([run["rows"][sweep]["complexes"] / TANK.cells for run in runs])
        tree_sides = interval([row_tree_ratio(run["rows"][sweep]) for run in runs])
        predicted = (1 - tau) / (1 + tau)
        print(
            f"  tau {tau} (sweep {sweep}): N/N0 {measured[0]:.4f} [{measured[1]:.4f}, {measured[2]:.4f}]"
            f" against {predicted:.4f}, x{measured[0] / predicted:.3f}; sides over the tree value {tree_sides[0]:.3f}"
        )
    kernels = [kernel_ratio(run, meeting * on_chance) for run in runs]
    mean, low, high = interval(kernels)
    print(f"  meetings drawn / (k x on-chance x side pairs on different complexes): {mean:.4f} [{low:.4f}, {high:.4f}]")
    print(f"  partings in all runs: {sum(row['parted'] for run in runs for row in run['rows'])}")


def row_tree_ratio(row: dict[str, Any]) -> float:
    """Exposed sides over the tree value 2 (N0 + N)."""
    return row["sides"] / (2 * (TANK.cells + row["complexes"]))


def kernel_ratio(run: dict[str, Any], rate: float) -> float:
    """Meetings that could stick (bound or clashed) over those expected from the side pairs at each sweep's start."""
    rows = run["rows"]
    return sum(row["meetings"] for row in rows) / sum(rate * row["side pairs"] for row in rows)


def main(arguments: list[str]) -> None:
    if arguments[0] == "--compare":
        compare(arguments[1:])
        return
    out_path, seeds, sweeps = arguments[0], seeds_from(arguments[1]), int(arguments[2])
    with Pool(min(WORKERS, len(seeds))) as pool, open(out_path, "w") as out:
        for line in pool.imap(aggregate, [(seed, sweeps) for seed in seeds]):
            out.write(line + "\n")
            out.flush()


if __name__ == "__main__":
    main(sys.argv[1:])
