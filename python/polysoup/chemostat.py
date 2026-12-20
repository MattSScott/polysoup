"""The open tank: a textbook chemostat (Novick and Szilard 1950; Monod 1950), and its ledger of cells and fuel.

Every sweep, after the soup's own events, the outflow takes each complex with chance D, whole (a stirred overflow takes
everything at the same rate, whatever its size); then fresh monomers flow in, a Poisson number with mean D x N_in per
species (fresh solution at a fixed concentration). With nothing reacting, each species settles to Poisson(N_in).

Fuel is explicit: a cell arrives with one activated group per fuse side; a bond spends one from each of its two cells;
a washed complex carries its unspent groups away. So groups fed = 2 x bonds made + groups washed + groups held."""

from dataclasses import dataclass

from polysoup.chemistry import Chemistry, Sides
from polysoup.entities.cell import Cell, CellChemistry, CellId
from polysoup.entities.complex import Complex
from polysoup.entities.molecule import Molecule
from polysoup.rng import Rng
from polysoup.soup import Soup


@dataclass(frozen=True, slots=True)
class Species:
    """A kind of monomer the feed supplies: its printed sides, how many the tank holds at steady state (N_in), and the
    weld barrier each fresh cell starts with on each side (None for a species that cannot weld)."""

    name: str
    bind_chemistry: Sides
    fuse_chemistry: Sides
    supply: float
    weld_barriers: tuple[float, float, float, float] | None = None


def free_groups(body: Complex) -> int:
    """The activated groups a complex holds: its cells' fuse sides, less two for every bond."""
    fuse_sides = 0
    for cell_id in body.cell_pose:
        fuse_sides += sum(label is not None for label in body.cell(cell_id).chemistry.fuse)
    bonds = sum(len(molecule.bonds) for molecule, _ in body.children.values())
    return fuse_sides - 2 * bonds


class Chemostat:
    """The flows in and out of the tank, once a sweep, and their ledger."""

    def __init__(self, dilution: float, species: list[Species], chemistry: Chemistry, first_cell_id: CellId) -> None:
        self.dilution = dilution  # D: the chance a complex leaves in a sweep
        self.species = species
        self.chemistry = chemistry
        self.next_cell_id = first_cell_id  # fresh cells get fresh ids
        self.ledger = {"cells fed": 0, "cells washed": 0, "groups fed": 0, "groups washed": 0}

    def flow(self, soup: Soup, rng: Rng) -> None:
        """One sweep's outflow, then inflow."""
        self.wash_out(soup, rng)
        self.feed_in(soup, rng)

    def wash_out(self, soup: Soup, rng: Rng) -> None:
        """Each complex leaves with chance D, whole, carrying its cells and unspent groups away."""
        for complex_id in list(soup.complexes):  # a copy: leaving changes the dict
            if rng.uniform() < self.dilution:
                body = soup.leave(complex_id)
                self.ledger["cells washed"] += len(body)
                self.ledger["groups washed"] += free_groups(body)

    def feed_in(self, soup: Soup, rng: Rng) -> None:
        """Fresh monomers of each species, a Poisson number with mean D x N_in."""
        for species in self.species:
            for _ in range(rng.poisson(self.dilution * species.supply)):
                chemistry = CellChemistry(species.bind_chemistry, species.fuse_chemistry)
                barriers = None if species.weld_barriers is None else list(species.weld_barriers)
                cell = Cell(self.next_cell_id, chemistry, barriers)
                self.next_cell_id += 1
                body = Complex(Molecule(cell), self.chemistry)
                soup.enter(body)
                self.ledger["cells fed"] += 1
                self.ledger["groups fed"] += free_groups(body)
