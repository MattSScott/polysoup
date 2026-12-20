"""A template chain and a probe chain, each bonded, alone in a tank of 50 sites, contacts only: the share of bound time
at each register against exact.

Bound, the probe lies face to face on the template at a register: its first cell's x minus the template's, read in the
template's frame. A register where the probe's sides hold h template sides has weight (1 + f)^h - 1, f = e^(1/T) - 1,
and one where two refusing sides face has none. Time in each state is summed exactly between events.

    nice -n 19 uv run python -m polysoup.benchmarks.chains OUT.jsonl PAIR TEMPERATURE SEEDS SWEEPS
    e.g.  ... chains runs/two-chains-T0.5.jsonl two-chains 0.5 1-32 4000000       (PAIR one of PAIRS)
    nice -n 19 uv run python -m polysoup.benchmarks.chains --compare RUNS.jsonl [RUNS.jsonl ...]
"""

import json
import math
import os
import statistics
import sys
import time
from collections import defaultdict
from dataclasses import dataclass
from multiprocessing import Pool
from typing import Any

from polysoup.benchmarks.closed_tank import WORKERS, provenance, read_runs, seeds_from
from polysoup.benchmarks.compare import interval, verdict
from polysoup.benchmarks.exact import Meeting, meeting
from polysoup.chemistry import Chemistry, Label, LabelPair, Sides
from polysoup.clock import Clock
from polysoup.entities.cell import Cell, CellChemistry
from polysoup.entities.complex import Complex
from polysoup.entities.molecule import Molecule
from polysoup.lattice import UP, Pose, Vector
from polysoup.mechanisms import Binding, Conditions, SwitchOff, SwitchOn
from polysoup.rng import Rng
from polysoup.soup import Soup

VOLUME = 50  # sites in the tank
TEMPLATE_ID, PROBE_ID = 1, 101  # each chain's first cell, which names its molecule
FREE = "free"


@dataclass(frozen=True, slots=True)
class ChainPair:
    """A template labelled on its top face, a probe labelled on its bottom face, cell by cell, and their chemistry."""

    template: tuple[Label, ...]
    probe: tuple[Label, ...]
    hold: list[LabelPair]
    refuse: list[LabelPair]

    def chemistry(self) -> Chemistry:
        return Chemistry(hold=self.hold, refuse=self.refuse)


PAIRS = {
    "two-chains": ChainPair((0, 0), (0, 0), [(0, 0)], []),  # two sticky 2-chains
    # 01 10 01 01 under 10 10; 01 holds 10, and two unpaired attracting sides may not face
    "coloured-faces": ChainPair((1, -1, 1, 1), (-1, -1), [(1, -1)], [(1, 1), (-1, -1)]),
}


def face_sides(label: Label, top: bool) -> Sides:
    """A cell labelled on its top face (UP) or its bottom face (DOWN), inert elsewhere."""
    return (label, None, None, None) if top else (None, None, label, None)


def chain(first_id: int, labels: tuple[Label, ...], top: bool) -> Molecule:
    """A straight molecule along x, its cells bonded in a row, labelled on one face."""
    cells = [Cell(first_id + index, CellChemistry(bind=face_sides(label, top))) for index, label in enumerate(labels)]
    molecule = Molecule(cells[0])
    for index in range(1, len(cells)):
        molecule.absorb(Molecule(cells[index]), Pose(UP, Vector(index, 0)))
        molecule.bond(cells[index - 1].id, cells[index].id)
    return molecule


def register(soup: Soup) -> str:
    """Free, or the probe's register on the template, read in the template's frame."""
    if len(soup.complexes) == 2:
        return FREE
    (body,) = soup.complexes.values()
    probe = body.child_pose(TEMPLATE_ID).inverse().compose(body.child_pose(PROBE_ID))
    assert probe.facing == UP and probe.position.y == 1, f"the probe is not face to face on the template: {probe}"
    return str(probe.position.x)


def time_by_register(job: tuple[str, float, int, int]) -> str:
    """One tank as a JSON line: the time spent free and at each register."""
    name, temperature, seed, sweeps = job
    os.nice(19)  # lowest priority: the machine is shared
    pair = PAIRS[name]
    chemistry = pair.chemistry()
    soup = Soup()
    soup.enter(Complex(chain(TEMPLATE_ID, pair.template, top=True), chemistry))
    soup.enter(Complex(chain(PROBE_ID, pair.probe, top=False), chemistry))
    clock = Clock([Binding(chemistry), SwitchOn(), SwitchOff()], Conditions(temperature, VOLUME, alpha=0.0))
    rng = Rng(seed)
    started, now, events = time.time(), 0.0, 0
    time_at: defaultdict[str, float] = defaultdict(float)
    while now < sweeps:
        rates = clock.rates(soup)
        wait = min(rng.exponential(math.fsum(rates)), sweeps - now)
        time_at[register(soup)] += wait
        now += wait
        clock.fire(soup, rng, rates)
        events += 1
    record = {"pair": name, "temperature": temperature, "seed": seed, "sweeps": sweeps, "events": events}
    return json.dumps(record | {"seconds": time.time() - started} | provenance() | {"time": dict(time_at)})


def register_contacts(pair: ChainPair) -> dict[str, int]:
    """How many contacts hold the probe at each register; 0 where none holds or two refusing sides face."""
    chemistry = pair.chemistry()
    contacts: dict[str, int] = {}
    for offset in range(1 - len(pair.probe), len(pair.template)):
        verdicts = [
            meeting(chemistry, pair.template[offset + index], label)
            for index, label in enumerate(pair.probe)
            if 0 <= offset + index < len(pair.template)
        ]
        contacts[str(offset)] = 0 if Meeting.REFUSE in verdicts else verdicts.count(Meeting.HOLD)
    return contacts


def exact_shares(pair: ChainPair, temperature: float) -> dict[str, float]:
    """Each register's exact share of the bound time: (1 + f)^h - 1 for h contacts, normalised."""
    f = math.exp(1 / temperature) - 1  # the default contact, G = 1 (H 1, S 0)
    weights = {offset: (1 + f) ** held - 1 for offset, held in register_contacts(pair).items()}
    total = math.fsum(weights.values())
    return {offset: weight / total for offset, weight in weights.items()}


def bound_shares(run: dict[str, Any]) -> dict[str, float]:
    """One seed's share of its bound time at each register."""
    bound = {offset: spent for offset, spent in run["time"].items() if offset != FREE}
    total = math.fsum(bound.values())
    return {offset: spent / total for offset, spent in bound.items()}


def compare(paths: list[str]) -> None:
    """Every register's share of bound time against exact, per pair and temperature, with a 95% interval over seeds."""
    groups: dict[tuple[str, float], list[dict[str, Any]]] = {}
    for path in paths:
        for run in read_runs(path):
            groups.setdefault((run["pair"], run["temperature"]), []).append(run)
    for (name, temperature), runs in sorted(groups.items()):
        seconds = sum(run["seconds"] for run in runs)
        events = statistics.mean(run["events"] for run in runs)
        print(
            f"\n=== {name}, T {temperature}: {len(runs)} seeds x {runs[0]['sweeps']} sweeps ({events:.3g} events each),"
            f" commit {runs[0]['commit'][:8]}, {seconds / 3600:.2f} CPU-h"
        )
        per_seed = [bound_shares(run) for run in runs]
        exact = exact_shares(PAIRS[name], temperature)
        for offset, share in exact.items():
            mean, low, high = interval([shares.get(offset, 0.0) for shares in per_seed])
            if share == 0:
                held = "never held" if mean == 0 else "HELD"
                print(f"  register {offset:>2}: exact 0 (refused), measured {mean:.5f}  {held}")
                continue
            print(
                f"  register {offset:>2}: exact {share:.5f}  measured {mean:.5f} [{low:.5f}, {high:.5f}]"
                f"  ratio {mean / share:.4f}  {verdict(low, share, high)}"
            )
        one_contact = [offset for offset, held in register_contacts(PAIRS[name]).items() if held == 1]
        share = math.fsum(exact[offset] for offset in one_contact)
        mean, low, high = interval(
            [math.fsum(shares.get(offset, 0.0) for offset in one_contact) for shares in per_seed]
        )
        print(
            f"  held by one contact: exact {share:.5f}  measured {mean:.5f} [{low:.5f}, {high:.5f}]"
            f"  ratio {mean / share:.4f}  {verdict(low, share, high)}"
        )


def main(arguments: list[str]) -> None:
    if arguments[0] == "--compare":
        compare(arguments[1:])
        return
    out_path, name, temperature = arguments[0], arguments[1], float(arguments[2])
    jobs = [(name, temperature, seed, int(arguments[4])) for seed in seeds_from(arguments[3])]
    with Pool(min(WORKERS, len(jobs))) as pool, open(out_path, "w") as out:
        for line in pool.imap(time_by_register, jobs):
            out.write(line + "\n")
            out.flush()


if __name__ == "__main__":
    main(sys.argv[1:])
