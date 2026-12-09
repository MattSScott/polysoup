"""A cell: one monomer, its side chemistry written as it faces UP."""

from dataclasses import dataclass

from polysoup.chemistry import NO_LABELS, Label, Sides
from polysoup.lattice import Direction, Pose

type CellId = int


@dataclass(frozen=True, slots=True)
class Cell:
    """One monomer: a permanent id and the bind and fuse labels of its four sides."""

    id: CellId
    bind_chemistry: Sides = NO_LABELS
    fuse_chemistry: Sides = NO_LABELS

    def bind_label(self, direction: Direction, pose: Pose) -> Label:
        """The bind label of the side facing `direction` in the parent it is placed in by `pose`."""
        own_side = pose.to_local_direction(direction)  # which of its own sides now faces that way
        return self.bind_chemistry[own_side]

    def fuse_label(self, direction: Direction, pose: Pose) -> Label:
        """The fuse label of the side facing `direction` in the parent it is placed in by `pose`."""
        own_side = pose.to_local_direction(direction)
        return self.fuse_chemistry[own_side]


@dataclass(frozen=True, slots=True)
class Side:
    """A cell's side, named by what is fixed to the cell, so moving or turning its complex never renames it."""

    cell_id: CellId
    own_side: Direction  # which of its four sides, as printed (facing UP)
    label: Label  # the bind label printed there
