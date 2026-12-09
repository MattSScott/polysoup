"""A molecule: a frame of cells joined for good by covalent bonds."""

from polysoup.entities.cell import Cell, CellId
from polysoup.entities.frame import Frame, ordered_pair
from polysoup.lattice import IDENTITY

type MoleculeId = CellId  # a molecule takes the id of the cell it started from
type Bond = tuple[CellId, CellId]  # lower id first


class Molecule(Frame[Cell, "Molecule"]):
    """Cells joined by covalent bonds, which never break: a molecule only grows."""

    def __init__(self, cell: Cell) -> None:
        """A monomer: one cell, unturned at the origin; it takes the cell's id."""
        super().__init__()
        self.id: MoleculeId = cell.id
        self.children[cell.id] = (cell, IDENTITY)
        self.bonds: set[Bond] = set()

    def __len__(self) -> int:
        return len(self.children)

    def bond(self, first_cell_id: CellId, second_cell_id: CellId) -> None:
        """Bond two of its cells."""
        self.bonds.add(ordered_pair(first_cell_id, second_cell_id))

    def absorbed(self, other: "Molecule") -> None:
        """Take the other molecule's bonds."""
        self.bonds |= other.bonds
