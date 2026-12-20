"""A cell: one monomer, its side chemistry written as it faces UP."""

from dataclasses import dataclass, field

from polysoup.chemistry import NO_BARRIERS, NO_LABELS, Barriers, Label, Sides
from polysoup.lattice import Direction, Pose

type CellId = int


@dataclass(frozen=True, slots=True)
class CellChemistry:
    """What a cell's sides recognise and bond, printed as it faces UP: bind labels (contacts) and fuse labels (bonds).
    Fixed for the cell's life, so the soup can list its sides once."""

    bind: Sides = NO_LABELS
    fuse: Sides = NO_LABELS
    barriers: Barriers = NO_BARRIERS  # per own side: (initial, post-fusion), None where it cannot fuse

    def __post_init__(self) -> None:
        """A side has barriers exactly when it has a fuse label: a side that can fuse needs them, others have none."""
        for side, (label, barrier) in enumerate(zip(self.fuse, self.barriers, strict=True)):
            if (label is None) != (barrier is None):
                raise ValueError(f"side {side}: fuse label {label} with barriers {barrier}; a side has both or neither")


@dataclass(slots=True)
class Cell:
    """One monomer: a permanent id, its fixed chemistry, and its state, the fusion barrier of each of its own sides."""

    id: CellId
    chemistry: CellChemistry = CellChemistry()
    fusion_barriers: list[float | None] = field(init=False)  # the state: per own side, None where it cannot fuse

    def __post_init__(self) -> None:
        """A fresh cell's barriers are its chemistry's initial ones (None on a side that cannot fuse)."""
        self.fusion_barriers = [None if barrier is None else barrier[0] for barrier in self.chemistry.barriers]

    def bind_label(self, direction: Direction, pose: Pose) -> Label:
        """The bind label of the side facing `direction` in the parent it is placed in by `pose`."""
        own_side = pose.to_local_direction(direction)  # which of its own sides now faces that way
        return self.chemistry.bind[own_side]

    def fuse_label(self, direction: Direction, pose: Pose) -> Label:
        """The fuse label of the side facing `direction` in the parent it is placed in by `pose`."""
        own_side = pose.to_local_direction(direction)
        return self.chemistry.fuse[own_side]

    def fusion_barrier(self, direction: Direction, pose: Pose) -> float:
        """The fusion barrier of the side facing `direction` in the parent it is placed in by `pose`."""
        own_side = pose.to_local_direction(direction)
        barrier = self.fusion_barriers[own_side]
        if barrier is None:
            raise ValueError(f"cell {self.id}: side {own_side} has no fuse label, so no fusion barrier")
        return barrier

    def apply_substitution_effect(self) -> None:
        """The cell has fused: its fuse sides take their post-fusion barriers (the first-shell substitution effect)."""
        for side, barrier in enumerate(self.chemistry.barriers):
            if barrier is not None:
                self.fusion_barriers[side] = barrier[1]


@dataclass(frozen=True, slots=True)
class Side:
    """A cell's side, named by what is fixed to the cell, so moving or turning its complex never renames it."""

    cell_id: CellId
    own_side: Direction  # which of its four sides, as printed (facing UP)
    label: Label  # the bind label printed there
