"""Tests for the mechanisms and the clock: rates by hand, and a random soup checked after every event."""

import math
from collections import Counter

import pytest

from polysoup.chemistry import Chemistry, Label, Sides
from polysoup.clock import Clock
from polysoup.entities.cell import Cell, CellChemistry
from polysoup.entities.complex import Complex
from polysoup.entities.molecule import Molecule
from polysoup.lattice import Pose, Vector
from polysoup.mechanisms import Binding, Conditions, Fusion, SwitchOff, SwitchOn
from polysoup.rng import Rng
from polysoup.soup import Soup
from polysoup.tests.invariants import check_connected, check_soup

CONDITIONS = Conditions(temperature=0.6, volume=40, alpha=0.0)
BARRIER = 0.5  # every fusion site's barrier, before and after reacting: v1.0.0's uniform E_a


def fused_chemistry(bind: Sides, fuse: Sides) -> CellChemistry:
    """A chemistry whose fuse sides all fuse at the test conditions' barrier, before and after reacting."""
    barrier = (BARRIER, BARRIER)
    barriers = tuple(None if label is None else barrier for label in fuse)
    return CellChemistry(bind, fuse, barriers)  # type: ignore[arg-type]


def test_binding_rate_of_the_walkthrough_by_hand(complex_b: Complex, complex_p: Complex, chemistry: Chemistry):
    soup = Soup()
    soup.enter(complex_b)
    soup.enter(complex_p)
    # exposed: 3 sides 1 (B), 2 sides -1 (P); 1 holds -1: 3 x 2 unordered pairs, each meeting 2/40 x on-chance
    expected = 6 * (2 / 40) * CONDITIONS.on_chance
    assert abs(Binding(chemistry).rate(soup, CONDITIONS) - expected) < 1e-12


def random_soup(seed: int, monomers: int) -> tuple[Soup, Chemistry]:
    """Monomers with random sticky and bonding sides, each its own complex."""
    chemistry = Chemistry(hold=[(0, 0), (1, -1)], refuse=[(1, 1)], bond=[(0, 0)])
    rng = Rng(seed)
    soup = Soup()
    bind_options: list[Label] = [0, 1, -1, None]
    fuse_options: list[Label] = [0, None, None]

    def four(options: list[Label]) -> Sides:
        return (
            options[rng.below(len(options))],
            options[rng.below(len(options))],
            options[rng.below(len(options))],
            options[rng.below(len(options))],
        )

    for cell_id in range(1, monomers + 1):
        cell = Cell(cell_id, fused_chemistry(four(bind_options), four(fuse_options)))
        soup.enter(Complex(Molecule(cell), chemistry))
    return soup, chemistry


def test_a_random_soup_stays_sound_after_every_event():
    tally: Counter[str] = Counter()
    for seed in (1, 2, 3):
        soup, chemistry = random_soup(seed, monomers=24)
        clock = Clock([Binding(chemistry), SwitchOn(), SwitchOff(), Fusion(lowest_barrier=BARRIER)], CONDITIONS)
        rng = Rng(100 + seed)
        for _ in range(1500):
            rates = clock.rates(soup)
            if sum(rates) == 0:
                break
            tally[clock.fire(soup, rng, rates)] += 1
            check_soup(soup)
            for body in soup.complexes.values():
                check_connected(body)
    for outcome in ("bind: bound", "switch on: on", "switch off: off", "switch off: parted", "fuse: fused"):
        assert tally[outcome] > 0, f"never saw {outcome}: {tally}"


def test_the_same_seed_gives_the_same_run():
    tallies = []
    for _ in range(2):
        soup, chemistry = random_soup(5, monomers=20)
        clock = Clock([Binding(chemistry), SwitchOn(), SwitchOff(), Fusion(lowest_barrier=BARRIER)], CONDITIONS)
        tallies.append(clock.run(soup, Rng(9), duration=5.0))
    assert tallies[0] == tallies[1] and sum(tallies[0].values()) > 0


def fixed_pair(rows: tuple[list[int], list[int]], conditions: Conditions) -> tuple[Soup, Clock]:
    """Two complexes with every side sticky, each one bonded straight row of these cells, alone in a tank."""
    chemistry = Chemistry(hold=[(0, 0)])
    soup = Soup()
    for cell_ids in rows:
        molecule = Molecule(Cell(cell_ids[0], CellChemistry(bind=(0, 0, 0, 0))))
        for step, cell_id in enumerate(cell_ids[1:], start=1):
            molecule.absorb(Molecule(Cell(cell_id, CellChemistry(bind=(0, 0, 0, 0)))), Pose(0, Vector(step, 0)))
            molecule.bond(cell_id - 1, cell_id)
        soup.enter(Complex(molecule, chemistry))
    return soup, Clock([Binding(chemistry), SwitchOn(), SwitchOff()], conditions)


def time_bound_and_free(soup: Soup, clock: Clock, rng: Rng, events: int) -> tuple[float, float, Counter[str]]:
    """Time spent as one complex and as two, summed exactly between events, and the tally."""
    time_bound = time_free = 0.0
    tally: Counter[str] = Counter()
    for _ in range(events):
        rates = clock.rates(soup)
        wait = rng.exponential(sum(rates))
        if len(soup.complexes) == 1:
            time_bound += wait
        else:
            time_free += wait
        tally[clock.fire(soup, rng, rates)] += 1
    return time_bound, time_free, tally


@pytest.mark.parametrize("alpha", [0.0, 1.0])
def test_two_monomers_spend_the_exact_ratio_of_time_bound(alpha: float):
    # detailed balance: bound / free time = 32 f / V, f = e^(1/T) - 1 (16 side pairs, one contact each)
    conditions = Conditions(temperature=1.0, volume=40, alpha=alpha)
    soup, clock = fixed_pair(([1], [2]), conditions)
    time_bound, time_free, _ = time_bound_and_free(soup, clock, Rng(2026), 60_000)
    expected = 32 * (math.e - 1) / conditions.volume
    assert abs(time_bound / time_free / expected - 1) < 0.03, (time_bound / time_free, expected)


@pytest.mark.parametrize(("alpha", "enthalpy", "entropy"), [(0.0, 1.0, 0.0), (1.0, 1.0, 0.0), (1.0, 3.0, 1.0)])
def test_two_dominoes_spend_the_exact_ratio_of_time_bound(alpha: float, enthalpy: float, entropy: float):
    # B's places against A, by hand: 32 (8 per turn); 4 lie flush with 2 contacts, 28 have 1. A place with n contacts
    # weighs (1 + f)^n - 1, each times 2 / V, f = e^(G/T) - 1: mobility must not move it (meeting and leaving share the
    # same mobility), and a contact with entropy enters only through G = H - T S (H 3, S 1 at T 1: G 2, below T_0 = 3)
    conditions = Conditions(temperature=1.0, volume=40, alpha=alpha, enthalpy=enthalpy, entropy=entropy)
    soup, clock = fixed_pair(([1, 2], [3, 4]), conditions)
    time_bound, time_free, _ = time_bound_and_free(soup, clock, Rng(2027), 100_000)
    f = math.exp(conditions.contact_free_energy / conditions.temperature) - 1
    expected = 2 / conditions.volume * (28 * f + 4 * ((1 + f) ** 2 - 1))
    assert abs(time_bound / time_free / expected - 1) < 0.03, (time_bound / time_free, expected)


def test_two_dominoes_meet_at_their_mean_mobility():
    # alpha = 1: each domino moves 2^(-1/2) times a sweep, so 36 side pairs (all fit) each meet at 2/40 x 2^(-1/2)
    conditions = Conditions(temperature=1.0, volume=40, alpha=1.0)
    soup, clock = fixed_pair(([1, 2], [3, 4]), conditions)
    _, time_free, tally = time_bound_and_free(soup, clock, Rng(2028), 100_000)
    expected = 36 * conditions.side_meeting * conditions.mean_mobility(2, 2) * conditions.on_chance
    assert abs(tally["bind: bound"] / time_free / expected - 1) < 0.03, (tally["bind: bound"] / time_free, expected)
    assert tally["bind: missed"] > 0 and tally["switch off: stayed"] > 0


def test_mobility_is_one_for_a_monomer_and_falls_with_size():
    conditions = Conditions(temperature=1.0, volume=40, alpha=1.0)
    assert conditions.mobility(1) == 1 and conditions.mobility(4) == 0.5
    assert conditions.mean_mobility(1, 1) == 1 and conditions.mean_mobility(4, 4) == 0.5
    assert Conditions(temperature=1.0, volume=40, alpha=0.0).mean_mobility(1000, 7) == 1
    with pytest.raises(ValueError):
        Conditions(temperature=1.0, volume=40, alpha=-1.0)


@pytest.mark.parametrize(
    "settings", [{"temperature": 0.0}, {"enthalpy": -1.0}, {"entropy": -2.0}, {"fusion_prefactor": 0.0}]
)
def test_conditions_refuse_unphysical_settings(settings: dict[str, float]):
    with pytest.raises(ValueError):
        Conditions(**({"temperature": 1.0, "volume": 40, "alpha": 0.0} | settings))  # type: ignore[arg-type]


def test_contact_free_energy_below_and_above_its_zero_point() -> None:
    """Two-state contacts: G = H - T S below T_0 = H/S; at and above T_0 a contact never holds (G 0, on 0, off 1)."""
    below = Conditions(temperature=0.25, volume=40, alpha=1.0, enthalpy=11.0, entropy=40.0)
    above = Conditions(temperature=0.30, volume=40, alpha=1.0, enthalpy=11.0, entropy=40.0)
    assert below.contact_free_energy == pytest.approx(1.0)
    assert below.off_chance == pytest.approx(math.exp(-1.0 / 0.25))
    assert above.contact_free_energy == 0.0
    assert above.on_chance == 0.0
    assert above.off_chance == 1.0


def test_default_contact_and_fusion_are_v1_exactly() -> None:
    """H = 1, S = 0, A = 1 give v1.0.0's contact e^(-1/T) and fusion e^(-E_a/T) bit for bit."""
    conditions = Conditions(temperature=0.37, volume=40, alpha=1.0)
    assert conditions.off_chance == math.exp(-1 / 0.37)
    assert conditions.on_chance == 1 - math.exp(-1 / 0.37)
    assert conditions.fusion_chance(1.75) == math.exp(-1.75 / 0.37)


def test_above_its_zero_point_a_contact_never_holds():
    """At and above T_0 = H/S, G = 0: two dominoes stuck together fall apart and never meet again."""
    conditions = Conditions(temperature=1.0, volume=40, alpha=0.0, enthalpy=1.0, entropy=2.0)  # T_0 = 0.5
    soup, clock = fixed_pair(([1, 2], [3, 4]), conditions)
    first, second = soup.complexes.values()
    assert soup.bind(soup.exposed_sides(first)[0], soup.exposed_sides(second)[0]) == "bound"
    tally = clock.run(soup, Rng(3), duration=1000.0)
    assert len(soup.complexes) == 2 and tally == Counter({"switch off: parted": 1})  # then nothing can happen
    assert sum(clock.rates(soup)) == 0


def test_a_contact_with_entropy_runs_as_the_plain_contact_with_the_same_g_over_t():
    """The dynamics read H, S and T only through G / T: H 2, S 1 at T 0.5 (G / T = 3) replays H 1, S 0 at T 1/3."""
    tallies = []
    for conditions in (
        Conditions(temperature=0.5, volume=40, alpha=1.0, enthalpy=2.0, entropy=1.0),
        Conditions(temperature=1 / 3, volume=40, alpha=1.0),
    ):
        soup, chemistry = random_soup(11, monomers=24)
        clock = Clock([Binding(chemistry), SwitchOn(), SwitchOff()], conditions)
        tallies.append(clock.run(soup, Rng(12), duration=50.0))
    assert tallies[0] == tallies[1] and tallies[0]["switch off: parted"] > 0


def fused_pair(barrier: float) -> Soup:
    """Two cells stuck side by side whose facing sites fuse at this barrier."""
    chemistry = Chemistry(hold=[(1, -1)], bond=[(1, -1)])
    soup = Soup()
    for cell_id, side in ((1, 1), (2, 3)):
        labels: list[Label] = [None] * 4
        barriers: list[tuple[float, float] | None] = [None] * 4
        labels[side], barriers[side] = (1 if side == 1 else -1), (barrier, barrier)
        cell = Cell(cell_id, CellChemistry(tuple(labels), tuple(labels), tuple(barriers)))  # type: ignore[arg-type]
        soup.enter(Complex(Molecule(cell), chemistry))
    first, second = soup.complexes.values()
    assert soup.bind(soup.exposed_sides(first)[0], soup.exposed_sides(second)[0]) == "bound"
    return soup


def test_fusion_tries_at_the_easiest_fusion_and_keeps_a_harder_one_with_its_chance():
    conditions = Conditions(temperature=0.5, volume=40, alpha=0.0)
    fusion = Fusion(lowest_barrier=0.5)
    assert fusion.rate(fused_pair(1.0), conditions) == conditions.fusion_chance(0.5)  # one pair, at the ceiling
    fused = sum(fusion.attempt(fused_pair(1.0), conditions, Rng(seed)) == "fused" for seed in range(4000))
    assert abs(fused / 4000 - math.exp(-(1.0 - 0.5) / 0.5)) < 0.03  # kept with e^(-(E - E_lowest) / T)


def test_a_fusion_at_the_ceiling_draws_nothing_but_the_pair():
    """Chance exactly 1 rolls no dice, so a run whose barriers all equal the ceiling keeps v1.0.0's stream."""
    rng, twin = Rng(5), Rng(5)
    assert Fusion(lowest_barrier=0.5).attempt(fused_pair(0.5), CONDITIONS, rng) == "fused"
    twin.below(1)
    assert rng.next_u64() == twin.next_u64()


def test_fusion_refuses_a_barrier_below_its_ceiling():
    with pytest.raises(ValueError):
        Fusion(lowest_barrier=1.0).attempt(fused_pair(0.5), CONDITIONS, Rng(1))
