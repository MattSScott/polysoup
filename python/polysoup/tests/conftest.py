"""Shared test fixtures: the pieces of the binding walkthrough (MANUAL.md, section 3).

B is a five-cell molecule shaped like a Γ: B1 B2 B3 along the top, B4 and B5 down the left. P is a domino, P1 and P2,
turned once and shifted by (1, 1) so that P1 sits across B4's RIGHT side. Glues: 1 holds -1; 1 with 2 is neutral.
"""

import pytest

from polysoup.chemistry import Chemistry
from polysoup.entities.cell import Cell, CellChemistry
from polysoup.entities.complex import Complex
from polysoup.entities.molecule import Molecule
from polysoup.lattice import LEFT, ORIGIN, RIGHT, Pose, Vector, placement

WALKTHROUGH_P_POSE = Pose(1, Vector(1, 1))


@pytest.fixture
def chemistry() -> Chemistry:
    return Chemistry(hold=[(1, -1)], refuse=[(1, 1)], bond=[(1, -1)])


@pytest.fixture
def p1() -> Cell:
    return Cell(1, CellChemistry((None, None, -1, -1), (None, 1, None, None), (None, (1.0, 1.0), None, None)))


@pytest.fixture
def p2() -> Cell:
    return Cell(2, CellChemistry((None, None, 2, None), (None, None, None, -1), (None, None, None, (1.0, 1.0))))


@pytest.fixture
def domino(p1: Cell, p2: Cell) -> Molecule:
    """P, built by fusion like a binding: P2's LEFT fuse side placed against P1's RIGHT one."""
    molecule = Molecule(p1)
    molecule.absorb(Molecule(p2), placement(Pose(RIGHT, ORIGIN), Pose(LEFT, ORIGIN)))
    molecule.bond(p1.id, p2.id)
    return molecule


def molecule_from_cells(cells: list[tuple[Cell, Vector]]) -> tuple[Molecule, Pose]:
    """One unturned molecule from (cell, position) pairs, and the pose that puts every cell at its position."""
    (first_cell, origin), *other_cells = cells
    molecule = Molecule(first_cell)
    for cell, position in other_cells:
        molecule.absorb(Molecule(cell), Pose(0, position - origin))
    return molecule, Pose(0, origin)


@pytest.fixture
def complex_b(chemistry: Chemistry) -> Complex:
    molecule, pose = molecule_from_cells(
        [
            (Cell(101), Vector(0, 2)),
            (Cell(102, CellChemistry(bind=(None, None, 1, None))), Vector(1, 2)),
            (Cell(103), Vector(2, 2)),
            (Cell(104, CellChemistry(bind=(None, 1, None, None))), Vector(0, 1)),
            (Cell(105, CellChemistry(bind=(None, 1, None, None))), Vector(0, 0)),
        ]
    )
    return Complex(molecule, chemistry, pose)


@pytest.fixture
def complex_p(domino: Molecule, chemistry: Chemistry) -> Complex:
    return Complex(domino, chemistry, WALKTHROUGH_P_POSE)
