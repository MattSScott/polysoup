"""A cell: one monomer, its side chemistry written as it faces UP."""

from dataclasses import dataclass

from polysoup.chemistry import NO_LABELS, Label, Sides
from polysoup.lattice import Direction, Pose

type CellId = int


@dataclass(frozen=True, slots=True)
class CellChemistry:
    """What a cell's sides recognise and bond, printed as it faces UP: bind labels (contacts) and fuse labels (welds).
    Fixed for the cell's life, so the soup can list its sides once."""

    bind: Sides = NO_LABELS
    fuse: Sides = NO_LABELS

    @property
    def can_weld(self) -> bool:
        """Whether any side carries a fuse label."""
        return any(label is not None for label in self.fuse)


@dataclass(slots=True)
class Cell:
    """One monomer: a permanent id, its fixed chemistry, and its state, the weld barrier of each of its own sides."""

    id: CellId
    chemistry: CellChemistry = CellChemistry()
    weld_barriers: list[float] | None = None  # one per own side (UP, RIGHT, DOWN, LEFT); None only if it cannot weld

    def __post_init__(self) -> None:
        """A cell that can weld (any fuse label) must be given its barriers at construction, one per side."""
        if self.chemistry.can_weld and self.weld_barriers is None:
            raise ValueError(f"cell {self.id} can weld but was given no weld barriers")
        if self.weld_barriers is not None and len(self.weld_barriers) != 4:
            raise ValueError(f"cell {self.id}: {len(self.weld_barriers)} weld barriers, one per side needs 4")

    def bind_label(self, direction: Direction, pose: Pose) -> Label:
        """The bind label of the side facing `direction` in the parent it is placed in by `pose`."""
        own_side = pose.to_local_direction(direction)  # which of its own sides now faces that way
        return self.chemistry.bind[own_side]

    def fuse_label(self, direction: Direction, pose: Pose) -> Label:
        """The fuse label of the side facing `direction` in the parent it is placed in by `pose`."""
        own_side = pose.to_local_direction(direction)
        return self.chemistry.fuse[own_side]

    def weld_barrier(self, direction: Direction, pose: Pose) -> float:
        """The weld barrier of the side facing `direction` in the parent it is placed in by `pose`."""
        barriers = self.welding_barriers()
        own_side = pose.to_local_direction(direction)
        return barriers[own_side]

    def activate(self, side: Direction, barrier: float) -> None:
        """Set the weld barrier of one of its own sides. Which sides change after a weld is the caller's rule (the
        first-shell substitution rule, applied by Soup.fuse)."""
        barriers = self.welding_barriers()
        barriers[side] = barrier

    def welding_barriers(self) -> list[float]:
        """The cell's weld barriers; asking for them on a cell that cannot weld is a programming error."""
        if self.weld_barriers is None:
            raise ValueError(f"cell {self.id} cannot weld: it has no fuse labels")
        return self.weld_barriers


@dataclass(frozen=True, slots=True)
class Side:
    """A cell's side, named by what is fixed to the cell, so moving or turning its complex never renames it."""

    cell_id: CellId
    own_side: Direction  # which of its four sides, as printed (facing UP)
    label: Label  # the bind label printed there
