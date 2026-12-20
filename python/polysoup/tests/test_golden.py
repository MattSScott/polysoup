"""The golden run: one fixed soup and seed must give the same events on every machine and Python version.

Results are stored as recipes (commit, spec, seed) and regenerated from code, so a run must be reproducible bit for
bit. This test is the check: CI runs it on GitHub's Linux runners against a fingerprint recorded on the development
machine (30 Nov 2026, at alpha = 1 so that the mobility rolls are covered). If it fails, something nondeterministic
or platform-dependent has entered the engine (set order, an unrounded sum, a libm difference in exp, log or pow), and
stored recipes may no longer reproduce."""

from collections import Counter

from polysoup.clock import Clock
from polysoup.mechanisms import Binding, Conditions, Fusion, SwitchOff, SwitchOn
from polysoup.rng import Rng
from polysoup.tests.test_clock import random_soup

FINGERPRINT = (
    {
        "bind: bound": 332,
        "bind: clash": 144,
        "bind: missed": 621,
        "bind: same complex": 1022,
        "fuse: fused": 18,
        "switch off: off": 133,
        "switch off: parted": 293,
        "switch off: stayed": 311,
        "switch on: on": 126,
    },
    1,  # complexes left
    18,  # bonds made
    13908508673353653623,  # the generator's next draw
)


def test_the_golden_run_reproduces_its_fingerprint():
    soup, chemistry = random_soup(7, monomers=40)
    clock = Clock(
        [Binding(chemistry), SwitchOn(), SwitchOff(), Fusion(lowest_barrier=0.5)], Conditions(0.6, 40, alpha=1.0)
    )
    rng = Rng(2027)
    tally: Counter[str] = Counter()
    for _ in range(3000):
        tally[clock.fire(soup, rng, clock.rates(soup))] += 1
    bonds = sum(len(molecule.bonds) for body in soup.complexes.values() for molecule, _ in body.children.values())
    assert (dict(sorted(tally.items())), len(soup.complexes), bonds, rng.next_u64()) == FINGERPRINT
