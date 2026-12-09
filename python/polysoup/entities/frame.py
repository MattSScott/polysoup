"""A frame: something with its own coordinates, holding children each placed in it by a pose."""

from typing import Any

from polysoup.lattice import Pose

type ChildId = int


def ordered_pair(first_id: ChildId, second_id: ChildId) -> tuple[ChildId, ChildId]:
    """Two ids as an order-free name, the lower first."""
    return min(first_id, second_id), max(first_id, second_id)


class Frame[Child, Kind: "Frame[Any, Any]"]:
    """Children, each posed relative to this frame. Child: what it holds; Kind: its own kind, what it absorbs."""

    def __init__(self) -> None:
        self.children: dict[ChildId, tuple[Child, Pose]] = {}  # child id -> (child, its pose relative to this frame)

    def child(self, child_id: ChildId) -> Child:
        return self.children[child_id][0]

    def child_pose(self, child_id: ChildId) -> Pose:
        return self.children[child_id][1]

    def absorb(self, other: Kind, placement: Pose) -> None:
        """Take in a frame of the same kind, its children re-posed by `placement` (the smaller into the larger)."""
        for child_id, (child, pose) in other.children.items():
            self.children[child_id] = (child, placement.compose(pose))
        self.absorbed(other)

    def absorbed(self, other: Kind) -> None:
        """Update what this level keeps beyond its children."""
        raise NotImplementedError("each kind of frame defines what it keeps beyond its children")
