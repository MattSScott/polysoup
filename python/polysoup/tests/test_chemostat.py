"""Tests for the chemostat: an unreacting feed settles to Poisson(N_in); the ledger balances in a reacting tank."""

from statistics import mean, pvariance

from polysoup.chemistry import Chemistry
from polysoup.chemostat import Chemostat, Species, free_groups
from polysoup.clock import Clock
from polysoup.entities.cell import CellChemistry
from polysoup.mechanisms import Binding, Conditions, Fusion, SwitchOff, SwitchOn
from polysoup.rng import Rng
from polysoup.soup import Soup
from polysoup.tests.invariants import check_soup

INERT = Species("inert", CellChemistry(), supply=20)
STICKY = Species(
    "sticky", CellChemistry((0, 0, 0, None), (0, None, 0, None), ((0.5, 0.5), None, (0.5, 0.5), None)), supply=30
)


def test_poisson_draws_have_the_right_mean():
    rng = Rng(3)
    assert abs(mean(rng.poisson(2.5) for _ in range(20_000)) - 2.5) < 0.05


def test_an_unreacting_feed_settles_to_poisson_of_the_supply():
    soup = Soup()
    chemostat = Chemostat(0.05, [INERT], Chemistry(), first_cell_id=1)
    rng = Rng(8)
    counts = []
    for sweep in range(6000):
        chemostat.flow(soup, rng)
        if sweep >= 200:  # past the start-up, about 10 / D sweeps
            counts.append(len(soup.complexes))
    assert abs(mean(counts) - 20) < 1.5  # Poisson(20): mean 20
    assert 0.75 < pvariance(counts) / mean(counts) < 1.3  # and variance equal to the mean


def test_the_ledger_balances_in_a_reacting_tank():
    chemistry = Chemistry(hold=[(0, 0)], bond=[(0, 0)])
    soup = Soup()
    chemostat = Chemostat(0.02, [STICKY], chemistry, first_cell_id=1)
    clock = Clock(
        [Binding(chemistry), SwitchOn(), SwitchOff(), Fusion(lowest_barrier=0.5)], Conditions(0.5, 400, alpha=0.0)
    )
    rng = Rng(21)
    bonds_made = 0
    for _ in range(300):
        bonds_made += clock.run(soup, rng, duration=1.0)["fuse: fused"]
        chemostat.flow(soup, rng)
        held_cells = sum(len(body) for body in soup.complexes.values())
        held_groups = sum(free_groups(body) for body in soup.complexes.values())
        ledger = chemostat.ledger
        assert ledger["cells fed"] == ledger["cells washed"] + held_cells
        assert ledger["groups fed"] == 2 * bonds_made + ledger["groups washed"] + held_groups
        check_soup(soup)
    assert bonds_made > 0 and chemostat.ledger["cells washed"] > 0
