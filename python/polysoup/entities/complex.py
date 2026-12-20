"""A complex: a frame of molecules held together by switched-on contacts."""

from collections import defaultdict, deque
from collections.abc import Collection
from dataclasses import dataclass

from polysoup.chemistry import Chemistry, Label
from polysoup.entities.cell import Cell, CellId, Side
from polysoup.entities.frame import Frame, ordered_pair
from polysoup.entities.molecule import Molecule, MoleculeId
from polysoup.lattice import DIRECTIONS, IDENTITY, STEP, Direction, Pose, Vector, across, opposite

type Edge = tuple[CellId, CellId]  # a contact edge: ordered_pair of its two cell ids
type MoleculePair = tuple[MoleculeId, MoleculeId]  # ordered_pair of two molecule ids


@dataclass(frozen=True, slots=True)
class Touch:
    """Two touching cells of one complex: a cell, the way it faces its neighbour, and the neighbour."""

    cell_id: CellId
    direction: Direction
    neighbour_id: CellId

    @property
    def edge(self) -> Edge:
        """The pair as an edge name, the lower id first."""
        return ordered_pair(self.cell_id, self.neighbour_id)


class Complex(Frame[Molecule, "Complex"]):
    """Molecules held by contact edges, each switched on or off, with a spatial index written only when cells move."""

    def __init__(self, molecule: Molecule, chemistry: Chemistry, pose: Pose = IDENTITY) -> None:
        """A complex of one molecule at a pose, sharing the run's chemistry."""
        super().__init__()
        self.chemistry = chemistry
        self.cell_molecule: dict[CellId, MoleculeId] = {}
        self.cell_pose: dict[CellId, Pose] = {}  # each cell's pose relative to the complex
        self.occupancy: dict[Vector, CellId] = {}
        self.switched_on: set[Edge] = set()
        self.switched_off: set[Edge] = set()
        self.link_count: defaultdict[MoleculePair, int] = defaultdict(int)  # on-edges per pair; no zero entries
        self.linked: defaultdict[MoleculeId, set[MoleculeId]] = defaultdict(set)  # adjacency; no empty entries
        self.children[molecule.id] = (molecule, pose)
        self.index_molecule(molecule.id)

    # --- lookups: where a cell is, what it is, what faces it ---------------------------------------------------

    def __len__(self) -> int:
        return len(self.cell_pose)

    def cell_at(self, position: Vector) -> CellId | None:
        """The id of the cell filling a site, or None."""
        return self.occupancy.get(position)

    def cell_position(self, cell_id: CellId) -> Vector:
        """Where a cell sits in the complex."""
        return self.cell_pose[cell_id].position

    def molecules_size(self, molecules: Collection[MoleculeId]) -> int:
        """The number of cells in these molecules."""
        return sum(len(self.child(molecule_id)) for molecule_id in molecules)

    def cell_molecule_size(self, cell_id: CellId) -> int:
        """The number of cells in a cell's molecule."""
        return len(self.child(self.cell_molecule[cell_id]))

    def cell(self, cell_id: CellId) -> Cell:
        """The cell object with this id."""
        return self.child(self.cell_molecule[cell_id]).child(cell_id)

    def cell_bind_label(self, cell_id: CellId, direction: Direction) -> Label:
        """The bind label on a cell's side facing a direction."""
        return self.cell(cell_id).bind_label(direction, self.cell_pose[cell_id])

    def cell_fuse_label(self, cell_id: CellId, direction: Direction) -> Label:
        """The fuse label on a cell's side facing a direction."""
        return self.cell(cell_id).fuse_label(direction, self.cell_pose[cell_id])

    def touch_fusion_barrier(self, touch: Touch) -> float:
        """The barrier a fusion across this touch crosses: the lower of its two facing sites (card per-site fusion
        barriers)."""
        cell_barrier = self.cell(touch.cell_id).fusion_barrier(touch.direction, self.cell_pose[touch.cell_id])
        neighbour_pose = self.cell_pose[touch.neighbour_id]
        neighbour_barrier = self.cell(touch.neighbour_id).fusion_barrier(opposite(touch.direction), neighbour_pose)
        return min(cell_barrier, neighbour_barrier)

    def edge_touch(self, edge: Edge) -> Touch:
        """An edge as a touch: its first cell, the way that cell faces the second, and the second."""
        first_cell, second_cell = edge
        direction = STEP.index(self.cell_position(second_cell) - self.cell_position(first_cell))
        return Touch(first_cell, direction, second_cell)

    def cell_side(self, cell_id: CellId, direction: Direction) -> Side:
        """A cell's side facing a direction, named by what is fixed to the cell: (cell id, own side, bind label)."""
        own_side = self.cell_pose[cell_id].to_local_direction(direction)
        return Side(cell_id, own_side, self.cell(cell_id).chemistry.bind[own_side])

    def side_pose(self, side: Side) -> Pose:
        """A side as a pose in this complex: its cell's position, turned to the way the side faces."""
        cell_pose = self.cell_pose[side.cell_id]
        return Pose(cell_pose.to_parent_direction(side.own_side), cell_pose.position)

    def cell_neighbours(self, cell_id: CellId) -> list[tuple[Direction, CellId]]:
        """The cells on a cell's four sides, each with the direction it lies in; empty sites are left out."""
        position = self.cell_position(cell_id)
        neighbours: list[tuple[Direction, CellId]] = []
        for direction in DIRECTIONS:
            neighbour_id = self.cell_at(across(position, direction))
            if neighbour_id is not None:
                neighbours.append((direction, neighbour_id))
        return neighbours

    def index_molecule(self, molecule_id: MoleculeId) -> None:
        """Record a molecule's cells: poses in the complex, molecule and sites."""
        molecule, molecule_pose = self.children[molecule_id]
        for cell_id, (_, pose_in_molecule) in molecule.children.items():
            pose = molecule_pose.compose(pose_in_molecule)
            self.cell_molecule[cell_id] = molecule_id
            self.cell_pose[cell_id] = pose
            self.occupancy[pose.position] = cell_id

    def absorbed(self, other: "Complex") -> None:
        """Index the incoming cells, carry over the other's edges and counts, and find the new contacts."""
        for molecule_id in other.children:
            self.index_molecule(molecule_id)
        self.switched_on |= other.switched_on
        self.switched_off |= other.switched_off
        self.link_count.update(other.link_count)
        for molecule_id, neighbours in other.linked.items():
            self.linked[molecule_id] |= neighbours
        incoming_cells = other.cell_molecule.keys()  # ids only: the other's poses describe its old frame
        for cell_id in incoming_cells:
            self.add_new_contacts(cell_id, incoming_cells)

    def add_new_contacts(self, cell_id: CellId, incoming_cells: Collection[CellId]) -> None:
        """Add a switched-off edge for each side of a new cell whose bind label holds what now faces it."""
        for direction, neighbour_id in self.cell_neighbours(cell_id):
            if neighbour_id in incoming_cells:
                continue
            bind_label_self = self.cell_bind_label(cell_id, direction)
            bind_label_other = self.cell_bind_label(neighbour_id, opposite(direction))
            if self.chemistry.holds(bind_label_self, bind_label_other):
                self.switched_off.add(ordered_pair(cell_id, neighbour_id))

    def fits(self, other: "Complex", placement: Pose) -> bool:
        """Whether the other complex, placed into this one, lands on no filled site and faces no refusing side."""
        for cell_id, pose in other.cell_pose.items():
            cell_pose = placement.compose(pose)  # where the cell would sit here, and which way it would face
            if cell_pose.position in self.occupancy:
                return False  # two cells on one site
            cell = other.cell(cell_id)
            for direction in DIRECTIONS:
                neighbour_id = self.cell_at(across(cell_pose.position, direction))
                if neighbour_id is None:
                    continue  # an empty site, or another incoming cell: not in this complex yet
                neighbour = self.cell(neighbour_id)
                label_self = cell.bind_label(direction, cell_pose)
                label_other = neighbour.bind_label(opposite(direction), self.cell_pose[neighbour_id])
                if self.chemistry.refuses(label_self, label_other):
                    return False  # two refusing sides face to face
        return True

    # --- switching: bookkeeping of the seam weight e^(s/T); nothing physical moves -----------------------------

    def edge_molecules(self, edge: Edge) -> MoleculePair:
        """The ordered pair of molecules an edge joins: its link_count key."""
        cell_1, cell_2 = edge
        molecule_1, molecule_2 = self.cell_molecule[cell_1], self.cell_molecule[cell_2]
        return ordered_pair(molecule_1, molecule_2)

    def switch_on(self, edge: Edge) -> None:
        """Switch an off edge on and count it: the only way an edge becomes on."""
        assert edge in self.switched_off
        assert edge not in self.switched_on
        self.switched_off.remove(edge)
        self.switched_on.add(edge)
        pair = self.edge_molecules(edge)
        molecule_1, molecule_2 = pair
        self.linked[molecule_1].add(molecule_2)
        self.linked[molecule_2].add(molecule_1)
        self.link_count[pair] += 1

    def switch_off(self, edge: Edge) -> set[MoleculeId] | None:
        """Switch an on edge off; return the molecules of a piece no on-edge now holds to the rest, or None."""
        assert edge in self.switched_on
        assert edge not in self.switched_off
        self.switched_on.remove(edge)
        self.switched_off.add(edge)
        pair = self.edge_molecules(edge)
        self.link_count[pair] -= 1
        if self.link_count[pair] > 0:
            return None  # another on-edge still joins these two molecules
        del self.link_count[pair]
        molecule_1, molecule_2 = pair
        self.unlink(molecule_1, molecule_2)
        return self.loose_piece(molecule_1, molecule_2)

    def unlink(self, molecule_1: MoleculeId, molecule_2: MoleculeId) -> None:
        """Remove two molecules from each other's neighbours, deleting a neighbour set that empties."""
        for molecule, neighbour in ((molecule_1, molecule_2), (molecule_2, molecule_1)):
            self.linked[molecule].remove(neighbour)
            if not self.linked[molecule]:
                del self.linked[molecule]

    def loose_piece(self, first: MoleculeId, second: MoleculeId) -> set[MoleculeId] | None:
        """Search from both molecules, lighter side first: None if they meet, else the side that ran dry.

        The side returned is always the lighter piece in cells; on a tie, the first molecule's side."""
        reached_by = {first: 0, second: 1}  # which search reached each molecule
        frontiers = (deque([first]), deque([second]))
        cells_reached = [len(self.child(first)), len(self.child(second))]
        while True:
            side = 0 if cells_reached[0] <= cells_reached[1] else 1  # the lighter side grows; ties go to first
            if not frontiers[side]:
                return {molecule for molecule, owner in reached_by.items() if owner == side}  # ran dry: loose
            molecule = frontiers[side].popleft()
            for neighbour in self.linked.get(molecule, ()):
                owner = reached_by.get(neighbour)
                if owner is None:  # not reached by either search yet: claim it
                    reached_by[neighbour] = side
                    frontiers[side].append(neighbour)
                    cells_reached[side] += len(self.child(neighbour))
                elif owner == side:  # already reached by this search
                    continue
                else:  # reached by the other search: they met, still one piece
                    return None

    def release(self, piece: set[MoleculeId]) -> "Complex":
        """Move a loose piece out into a new complex in the same frame, dropping the edges between them; return it."""
        first, *rest = sorted(piece)  # sorted: reproducible
        on_edges = self.on_edges_within(piece)  # read before anything is forgotten
        freed = Complex(self.child(first), self.chemistry, self.child_pose(first))  # same pose, so the same frame
        self.forget_molecule(first)
        for molecule_id in rest:
            molecule, pose = self.children[molecule_id]
            self.forget_molecule(molecule_id)
            freed.absorb(Complex(molecule, self.chemistry), pose)  # finds the piece's contacts again, all off
        for edge in on_edges:  # so replay which of them were on
            freed.switch_on(edge)
        return freed

    def on_edges_within(self, piece: set[MoleculeId]) -> set[Edge]:
        """The switched-on edges joining two cells of the piece."""
        on_edges: set[Edge] = set()
        for molecule_id in piece:
            for cell_id in self.child(molecule_id).children:
                for _, neighbour_id in self.cell_neighbours(cell_id):
                    if self.cell_molecule[neighbour_id] not in piece:
                        continue
                    edge = ordered_pair(cell_id, neighbour_id)
                    if edge in self.switched_on:
                        on_edges.add(edge)
        return on_edges

    def forget_cell(self, cell_id: CellId) -> None:
        """Delete a cell's site, pose, molecule entry and every edge it is part of."""
        for _, neighbour_id in self.cell_neighbours(cell_id):
            edge = ordered_pair(cell_id, neighbour_id)
            self.switched_on.discard(edge)
            self.switched_off.discard(edge)
        del self.occupancy[self.cell_position(cell_id)]
        del self.cell_pose[cell_id]
        del self.cell_molecule[cell_id]

    def forget_molecule(self, molecule_id: MoleculeId) -> None:
        """Delete a molecule, its cells, its neighbours and its link counts (on a loose piece, links stay inside it)."""
        molecule = self.child(molecule_id)
        for cell_id in molecule.children:
            self.forget_cell(cell_id)
        for neighbour in self.linked.pop(molecule_id, ()):
            pair = ordered_pair(molecule_id, neighbour)
            self.link_count.pop(pair, None)  # already gone if the neighbour went first
        del self.children[molecule_id]

    # --- fusion: a bond forms inside the complex; nothing moves, molecules are redefined ---------------------

    def fuse(self, first_cell: CellId, second_cell: CellId) -> list[Edge]:
        """Bond two adjacent cells: close a ring in one molecule, or join their two molecules into the larger.
        Returns the contact edges that stopped being contacts (a join's seam; none for a ring)."""
        first_molecule, second_molecule = self.cell_molecule[first_cell], self.cell_molecule[second_cell]
        if first_molecule == second_molecule:  # a ring closes: one new bond, nothing else changes
            self.child(first_molecule).bond(first_cell, second_cell)
            return []

        smaller_cell, larger_cell = sorted((first_cell, second_cell), key=self.cell_molecule_size)  # ties: input order
        larger, smaller = self.cell_molecule[larger_cell], self.cell_molecule[smaller_cell]
        larger_molecule, smaller_molecule = self.child(larger), self.child(smaller)

        dropped = self.drop_seam(larger, smaller)  # reads cell_molecule, so before the cells are re-owned
        self.rekey_links(smaller, larger)
        pose = self.fusion_placement(larger_cell, smaller_cell)
        larger_molecule.absorb(smaller_molecule, pose)
        for cell_id in smaller_molecule.children:
            self.cell_molecule[cell_id] = larger
        larger_molecule.bond(first_cell, second_cell)
        del self.children[smaller]
        return dropped

    def fusion_placement(self, larger_cell: CellId, smaller_cell: CellId) -> Pose:
        """The pose that brings the smaller molecule into the larger's frame across the bonding edge."""
        larger_molecule, smaller_molecule = self.cell_molecule[larger_cell], self.cell_molecule[smaller_cell]
        larger_pose, smaller_pose = self.child_pose(larger_molecule), self.child_pose(smaller_molecule)
        return larger_pose.inverse().compose(smaller_pose)  # the smaller seen from the larger: SB - SA

    def drop_seam(self, larger: MoleculeId, smaller: MoleculeId) -> list[Edge]:
        """Remove every contact edge between two molecules that are becoming one, and their shared link; return them."""
        dropped: list[Edge] = []
        smaller_molecule = self.child(smaller)
        for cell_id in smaller_molecule.children:
            for _, neighbour_id in self.cell_neighbours(cell_id):
                if self.cell_molecule[neighbour_id] != larger:
                    continue
                edge = ordered_pair(cell_id, neighbour_id)
                if edge in self.switched_on or edge in self.switched_off:
                    dropped.append(edge)
                self.switched_on.discard(edge)
                self.switched_off.discard(edge)

        pair = ordered_pair(larger, smaller)
        if pair in self.link_count:
            del self.link_count[pair]
            self.unlink(larger, smaller)
        return dropped

    def rekey_links(self, smaller: MoleculeId, larger: MoleculeId) -> None:
        """Hand the smaller molecule's links to other molecules to the larger, merging counts."""
        for neighbour in self.linked.pop(smaller, ()):
            small_pair = ordered_pair(smaller, neighbour)
            large_pair = ordered_pair(larger, neighbour)
            small_count = self.link_count.pop(small_pair)
            self.link_count[large_pair] += small_count

            self.linked[neighbour].remove(smaller)
            self.linked[neighbour].add(larger)
            self.linked[larger].add(neighbour)
