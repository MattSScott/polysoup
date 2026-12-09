"""The square lattice: vectors, directions (clockwise, so turning is adding) and poses. Quarter turns only."""

from dataclasses import dataclass

type Direction = int  # 0 UP, 1 RIGHT, 2 DOWN, 3 LEFT

UP, RIGHT, DOWN, LEFT = 0, 1, 2, 3
DIRECTIONS = (UP, RIGHT, DOWN, LEFT)


@dataclass(frozen=True, slots=True)
class Vector:
    """A lattice point, or a step between two."""

    x: int
    y: int

    def __add__(self, other: "Vector") -> "Vector":
        return Vector(self.x + other.x, self.y + other.y)

    def __sub__(self, other: "Vector") -> "Vector":
        return Vector(self.x - other.x, self.y - other.y)

    def __neg__(self) -> "Vector":
        return Vector(-self.x, -self.y)

    def turned(self, quarter_turns: int) -> "Vector":
        """This vector after clockwise quarter turns about the origin: each takes (x, y) to (y, -x)."""
        x, y = self.x, self.y
        for _ in range(quarter_turns % 4):
            x, y = y, -x
        return Vector(x, y)


ORIGIN = Vector(0, 0)
STEP = (Vector(0, 1), Vector(1, 0), Vector(0, -1), Vector(-1, 0))  # the unit step towards each direction


def opposite(direction: Direction) -> Direction:
    return (direction + 2) % 4


def across(position: Vector, direction: Direction) -> Vector:
    """The site one step from a position towards a direction."""
    return position + STEP[direction]


@dataclass(frozen=True, slots=True)
class Pose:
    """A transform on the lattice, as in a game engine: turn to `facing` (quarter turns clockwise from UP), then sit at
    `position`. A child's pose is its transform in its parent's frame."""

    facing: Direction = UP
    position: Vector = ORIGIN

    @property
    def forward(self) -> Vector:
        """The unit vector this pose faces."""
        return STEP[self.facing]

    def to_parent(self, point: Vector) -> Vector:
        """A point in this pose's own frame, in its parent's coordinates."""
        return point.turned(self.facing) + self.position

    def to_parent_direction(self, direction: Direction) -> Direction:
        """A direction in this pose's own frame, in its parent's (turning is adding)."""
        return (direction + self.facing) % 4

    def to_local_direction(self, direction: Direction) -> Direction:
        """A direction in the parent's frame, in this pose's own."""
        return (direction - self.facing) % 4

    def compose(self, child: "Pose") -> "Pose":
        """The child's transform in this frame's parent (world = parent x local)."""
        return Pose((self.facing + child.facing) % 4, self.to_parent(child.position))

    def inverse(self) -> "Pose":
        """The transform that undoes this one: step back, then turn back (so the step back is turned too)."""
        back = -self.facing % 4
        return Pose(back, -self.position.turned(back))


IDENTITY = Pose()  # no move: a fresh monomer, or a frame placed in itself


def placement(target: Pose, mover: Pose) -> Pose:
    """The pose that brings the mover's side onto the site across the target's side, facing back at it.

    A side is a pose: its cell's position, turned to its facing. The goal is one step forward from the target, turned
    round; the placement takes the mover's side there."""
    goal = Pose(facing=opposite(target.facing), position=target.position + target.forward)
    return goal.compose(mover.inverse())  # placement . mover = goal, so placement = goal . mover^-1 (order matters)
