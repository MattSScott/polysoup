"""What can happen in the soup, one Mechanism each: a total rate, and an attempt that draws a candidate and applies it.

Thinned: candidates at their rate times their chance; binding's same-complex pairs are null events."""

import math
from abc import ABC, abstractmethod
from dataclasses import dataclass

from polysoup.chemistry import Chemistry
from polysoup.rng import Rng
from polysoup.soup import Outcome, Soup


@dataclass(frozen=True, slots=True)
class Conditions:
    """The tank's settings: temperature T, volume V in places (squares times turns), and alpha, how fast a complex's
    mobility falls with its size (1 Stokes-Einstein, 0 every complex alike). Fusion barriers belong to cells, not
    here."""

    temperature: float
    volume: int
    alpha: float
    enthalpy: float = 1.0  # H: the energy a contact releases when it forms
    entropy: float = 0.0  # S: the freedom a contact costs; H = 1, S = 0 is v1.0.0's contact exactly
    fusion_prefactor: float = 1.0  # A: how often a fusion tries to cross its barrier; 1.0 is v1.0.0's fusion exactly

    def __post_init__(self) -> None:
        if self.alpha < 0:
            raise ValueError(f"alpha {self.alpha}: a complex would move more often than a monomer")
        if self.temperature <= 0:
            raise ValueError(f"temperature {self.temperature}: must be positive")
        if self.enthalpy < 0 or self.entropy < 0:
            raise ValueError(f"H {self.enthalpy}, S {self.entropy}: both are magnitudes, never negative")
        if self.fusion_prefactor <= 0:
            raise ValueError(f"fusion prefactor {self.fusion_prefactor}: must be positive")

    @property
    def contact_free_energy(self) -> float:
        """The contact's free energy at temperature T: G = H - T S, never negative (0 at and above T_0 = H/S, where a
        contact no longer holds). H and S are magnitudes, so G > 0 means a contact that wants to form."""
        return max(self.enthalpy - self.temperature * self.entropy, 0.0)

    @property
    def off_chance(self) -> float:
        """The chance one try switches a contact off: e^(-G/T)."""
        free_energy = self.contact_free_energy
        return math.exp(-free_energy / self.temperature)

    @property
    def on_chance(self) -> float:
        """The chance one try switches a contact on: 1 - e^(-G/T)."""
        return 1 - self.off_chance

    @property
    def side_meeting(self) -> float:
        """How often a pair of exposed sides on two monomers meets, per unit time: each moves once a sweep and lands
        where the two sides touch with chance 1 / V, so 2 / V (MANUAL section 3)."""
        return 2 / self.volume

    def mobility(self, cells: int) -> float:
        """How many times a sweep a complex of this many cells moves: cells^(-alpha/2). The unit is a monomer's: it
        moves once a sweep."""
        return cells ** (-self.alpha / 2)

    def mean_mobility(self, first_cells: int, second_cells: int) -> float:
        """How often two complexes move, as a share of how often two monomers do: (D_A + D_B) / 2, at most 1."""
        return (self.mobility(first_cells) + self.mobility(second_cells)) / 2

    def fusion_chance(self, barrier: float) -> float:
        """The chance one try crosses a fusion's barrier at this temperature (Arrhenius): A e^(-E / T). The barrier
        belongs to the pair of sites, min of the two (card per-site fusion barriers), not to the tank."""
        return self.fusion_prefactor * math.exp(-barrier / self.temperature)


class Mechanism(ABC):
    """One kind of event: how fast it happens in total, and how one happens."""

    name: str

    @abstractmethod
    def rate(self, soup: Soup, conditions: Conditions) -> float:
        """The total rate now: how many candidates, times each one's rate."""

    @abstractmethod
    def attempt(self, soup: Soup, conditions: Conditions, rng: Rng) -> Outcome:
        """Draw one candidate uniformly, apply the event, and return what happened."""


class Binding(Mechanism):
    """Two exposed sides whose labels hold meet and stick (the on-chance is in the rate).

    Every pair of sides is a candidate at two monomers' rate, the fastest any pair meets; a drawn pair is kept with
    its complexes' mean mobility."""

    name = "bind"

    def __init__(self, chemistry: Chemistry) -> None:
        self.label_pairs = sorted(chemistry.holding_pairs)  # both orders, (a, a) once; sorted for the port

    def pair_weights(self, soup: Soup) -> list[float]:
        """For each holding label pair (a, b), how many ordered pairs of sides carry it."""
        lists = soup.exposed_by_label
        return [len(lists[first]) * len(lists[second]) for first, second in self.label_pairs]

    def rate(self, soup: Soup, conditions: Conditions) -> float:
        """Each unordered pair of sides appears twice among ordered pairs, so half their count, times its rate."""
        return conditions.side_meeting * conditions.on_chance * sum(self.pair_weights(soup)) / 2

    def attempt(self, soup: Soup, conditions: Conditions, rng: Rng) -> Outcome:
        """A label pair by its weight, then one side of each label; kept with the two complexes' mean mobility."""
        first_label, second_label = self.label_pairs[rng.pick(self.pair_weights(soup))]
        first_list, second_list = soup.exposed_by_label[first_label], soup.exposed_by_label[second_label]
        first_side = first_list.at(rng.below(len(first_list)))
        second_side = second_list.at(rng.below(len(second_list)))
        first_body, second_body = soup.side_complex(first_side), soup.side_complex(second_side)
        if first_body is second_body:
            return Outcome.SAME_COMPLEX  # two sides of one complex, or one side twice: a null meeting
        mobility = conditions.mean_mobility(len(first_body), len(second_body))
        if not rng.chance(mobility):
            return Outcome.MISSED  # they move less often than two monomers: this meeting didn't happen
        return soup.bind(first_side, second_side)


class SwitchOn(Mechanism):
    """A switched-off contact takes hold."""

    name = "switch on"

    def rate(self, soup: Soup, conditions: Conditions) -> float:
        return len(soup.off_edges) * conditions.on_chance

    def attempt(self, soup: Soup, conditions: Conditions, rng: Rng) -> Outcome:
        return soup.switch_on(soup.off_edges.at(rng.below(len(soup.off_edges))))


class SwitchOff(Mechanism):
    """A switched-on contact lets go; a piece nothing else holds leaves with the mean mobility of piece and rest, or
    the contact switches back on (leaving is moving, so it is thinned like a meeting)."""

    name = "switch off"

    def rate(self, soup: Soup, conditions: Conditions) -> float:
        return len(soup.on_edges) * conditions.off_chance

    def attempt(self, soup: Soup, conditions: Conditions, rng: Rng) -> Outcome:
        """A contact lets go; a piece it frees leaves if it moves away in time, or the contact catches again."""
        edge = soup.on_edges.at(rng.below(len(soup.on_edges)))
        body = soup.edge_complex(edge)
        piece = soup.switch_off(edge)
        if piece is None:
            return Outcome.OFF  # something else still holds it
        piece_cells = body.molecules_size(piece)
        mobility = conditions.mean_mobility(piece_cells, len(body) - piece_cells)
        if rng.chance(mobility):
            return soup.part(body, piece)  # the piece moves away
        soup.switch_on(edge)  # it didn't move away in time: the contact catches again
        return Outcome.STAYED


class Fusion(Mechanism):
    """Two touching cells whose fuse labels bond cross the barrier."""

    name = "fuse"

    def __init__(self, lowest_barrier: float) -> None:
        self.lowest_barrier = lowest_barrier  # no pair in the run fuses more easily: the rate's ceiling

    def rate(self, soup: Soup, conditions: Conditions) -> float:
        """Every listed pair tries at the easiest fusion's rate; harder pairs are thinned in the attempt."""
        return len(soup.bondable) * conditions.fusion_chance(self.lowest_barrier)

    def attempt(self, soup: Soup, conditions: Conditions, rng: Rng) -> Outcome:
        """A pair uniformly; kept with its fusion's rate over the ceiling's, e^(-(E - E_lowest) / T)."""
        edge = soup.bondable.at(rng.below(len(soup.bondable)))
        body = soup.edge_complex(edge)
        barrier = body.touch_fusion_barrier(body.edge_touch(edge))
        if barrier < self.lowest_barrier:
            raise ValueError(f"barrier {barrier} is below the run's lowest, {self.lowest_barrier}")
        keep = math.exp(-(barrier - self.lowest_barrier) / conditions.temperature)
        if not rng.chance(keep):
            return Outcome.MISSED  # a harder fusion than the easiest: this try didn't cross
        first_cell, second_cell = edge
        return soup.fuse(first_cell, second_cell)
