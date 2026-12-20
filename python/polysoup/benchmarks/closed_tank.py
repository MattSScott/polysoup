"""A closed tank of monomers held only by contacts, on the engine's clock (binding and the two switches, no fusion):
every so many sweeps, how many complexes of each size there are and which free shapes those of 3 to 6 cells have.

    nice -n 19 uv run python -m polysoup.benchmarks.closed_tank OUT.jsonl TANK ALPHA SEEDS SWEEPS
    e.g.  ... closed_tank runs/every-side.jsonl every-side 0 1-16 600000    (TANK one of TANKS, SEEDS as 1-16 or 1,2,5)
Mobility never moves the equilibrium, so every tank must pass at any ALPHA.
"""

import hashlib
import json
import os
import subprocess
import sys
import time
from collections import Counter
from dataclasses import asdict, dataclass
from itertools import combinations_with_replacement
from multiprocessing import Pool
from typing import Any

from polysoup.benchmarks.exact import free_shape, shape_name
from polysoup.chemistry import Chemistry, LabelPair, Sides
from polysoup.clock import Clock
from polysoup.entities.cell import Cell, CellChemistry
from polysoup.entities.complex import Complex
from polysoup.entities.molecule import Molecule
from polysoup.mechanisms import Binding, Conditions, SwitchOff, SwitchOn
from polysoup.rng import Rng
from polysoup.soup import Soup

LARGEST = 6  # complexes up to this size are classified by shape (no hole fits: the smallest holed polyomino has 7)
BURN = 2000  # sweeps before the first sample
EVERY = 20  # sweeps between samples
WORKERS = 32  # tanks at a time: the box is shared


def k_bit_codes() -> tuple[list[LabelPair], list[LabelPair]]:
    """Two pairs of codes as labels (code 0, 1, 2, 3 as 1, 2, -2, -1): each holds its complement, refuses the rest."""
    labels = (1, -1, 2, -2)
    hold: list[LabelPair] = [(1, -1), (2, -2)]
    refuse: list[LabelPair] = [
        (first, second) for first, second in combinations_with_replacement(labels, 2) if first != -second
    ]
    return hold, refuse


CODE_HOLD, CODE_REFUSE = k_bit_codes()


@dataclass(frozen=True, slots=True)
class Tank:
    """One benchmark condition: every monomer's printed sides, the chemistry, and the tank."""

    sides: Sides  # bind labels UP, RIGHT, DOWN, LEFT
    hold: list[LabelPair]
    refuse: list[LabelPair]
    temperature: float
    volume: int
    cells: int = 400

    def chemistry(self) -> Chemistry:
        return Chemistry(hold=self.hold, refuse=self.refuse)


TANKS = {
    "every-side": Tank((0, 0, 0, 0), [(0, 0)], [], 0.5, 300_000),  # every side sticky
    "every-side-T0.4": Tank((0, 0, 0, 0), [(0, 0)], [], 0.4, 300_000),
    "vdw-URD": Tank((0, 0, 0, None), [(0, 0)], [], 0.5, 300_000),  # sticky on three sides, the fourth inert
    "vdw-UR": Tank((0, 0, None, None), [(0, 0)], [], 0.5, 300_000),  # two adjacent sides sticky; no straight trimer
    "codes": Tank((1, -1, 1, None), CODE_HOLD, CODE_REFUSE, 0.5, 30_000),  # U0 R3 D0, L inert
    "codes-L1": Tank((1, -1, 1, 2), CODE_HOLD, CODE_REFUSE, 0.5, 30_000),  # L coded 1, refusing every side
}


def filled_soup(tank: Tank) -> Soup:
    """A tank of free monomers, all printed alike."""
    soup = Soup()
    chemistry = tank.chemistry()
    for cell_id in range(1, tank.cells + 1):
        soup.enter(Complex(Molecule(Cell(cell_id, CellChemistry(bind=tank.sides))), chemistry))
    return soup


def snapshot(soup: Soup) -> dict[str, dict[str, int]]:
    """How many complexes of each size, and of each free shape among those of 3 to LARGEST cells."""
    sizes: Counter[str] = Counter()
    shapes: Counter[str] = Counter()
    for body in soup.complexes.values():
        sizes[str(len(body))] += 1
        if 3 <= len(body) <= LARGEST:
            shapes[shape_name(free_shape([(site.x, site.y) for site in body.occupancy]))] += 1
    return {"sizes": dict(sizes), "shapes": dict(shapes)}


def provenance() -> dict[str, str]:
    """The code a run used: the commit, the files under polysoup/ that differ from it, and the hash of their diff."""

    def git(*arguments: str) -> str:
        return subprocess.run(["git", *arguments], capture_output=True, text=True, check=True).stdout.strip()

    diff_hash = hashlib.sha256(git("diff", "HEAD", "--", "polysoup").encode()).hexdigest()
    return {
        "commit": git("rev-parse", "HEAD"),
        "polysoup changes": git("status", "--porcelain", "polysoup"),
        "diff": diff_hash,
    }


def run_tank(job: tuple[str, float, int, int]) -> str:
    """One tank as a JSON line: its condition, seed, outcome tally and samples."""
    name, alpha, seed, sweeps = job
    os.nice(19)  # lowest priority: the machine is shared
    tank = TANKS[name]
    soup = filled_soup(tank)
    conditions = Conditions(tank.temperature, tank.volume, 0.0, alpha)
    clock = Clock([Binding(tank.chemistry()), SwitchOn(), SwitchOff()], conditions)
    rng = Rng(seed)
    started = time.time()
    tally = clock.run(soup, rng, BURN)
    samples = [snapshot(soup)]
    for _ in range(sweeps // EVERY):
        tally += clock.run(soup, rng, EVERY)
        samples.append(snapshot(soup))
    settings = asdict(tank) | {"alpha": alpha, "burn": BURN, "sweeps": sweeps, "every": EVERY}
    record = {"tank": name, "seed": seed, "settings": settings, "seconds": time.time() - started}
    return json.dumps(record | provenance() | {"tally": dict(tally), "samples": samples})


def seeds_from(text: str) -> list[int]:
    """Seeds written as a range, 1-16, or a list, 1,2,5."""
    if "-" in text:
        first, last = map(int, text.split("-"))
        return list(range(first, last + 1))
    return [int(seed) for seed in text.split(",")]


def main(arguments: list[str]) -> None:
    out_path, name, alpha = arguments[0], arguments[1], float(arguments[2])
    seeds, sweeps = seeds_from(arguments[3]), int(arguments[4])
    jobs = [(name, alpha, seed, sweeps) for seed in seeds]
    with Pool(min(WORKERS, len(jobs))) as pool, open(out_path, "w") as out:
        for line in pool.imap(run_tank, jobs):  # in seed order, whatever finishes first
            out.write(line + "\n")
            out.flush()


def read_runs(path: str) -> list[dict[str, Any]]:
    """The tanks written by main, one per line."""
    with open(path) as runs:
        return [json.loads(line) for line in runs]


if __name__ == "__main__":
    main(sys.argv[1:])
