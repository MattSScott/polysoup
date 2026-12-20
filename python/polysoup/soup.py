"""The soup: the tank's complexes, and the catalogue of exposed sides a meeting can reach (2.5D)."""

from collections import defaultdict
from collections.abc import Collection
from enum import StrEnum
from math import inf

from polysoup.chemistry import Label
from polysoup.entities.cell import CellId, Side
from polysoup.entities.complex import Complex, Edge, Touch
from polysoup.entities.frame import ordered_pair
from polysoup.entities.molecule import MoleculeId
from polysoup.indexed_set import IndexedSet
from polysoup.lattice import DIRECTIONS, across, opposite, placement

type ComplexId = int  # a complex's id in the tank, from the soup's counter


class Outcome(StrEnum):
    """What an event did: the fixed set a tally counts (and a port must reproduce)."""

    BOUND = "bound"
    CLASH = "clash"  # a landing refused: overlap or refusing sides
    SAME_COMPLEX = "same complex"  # a meeting of two sides of one complex: a null event
    MISSED = "missed"  # a try thinned away (a null event): slower complexes, or a fusion harder than the easiest
    ON = "on"
    OFF = "off"
    PARTED = "parted"
    STAYED = "stayed"  # a freed piece thinned away: it did not drift off, and the contact holds again (a null event)
    FUSED = "fused"


class Soup:
    """The well-mixed tank: keeps the catalogue of exposed sides by label, read from each complex's geometry."""

    def __init__(self) -> None:
        self.exposed_by_label: defaultdict[Label, IndexedSet[Side]] = defaultdict(IndexedSet)
        # the catalogue: one IndexedSet per label (empty sets may stay); inert sides are never listed
        self.complexes: dict[ComplexId, Complex] = {}
        self.cell_complex: dict[CellId, ComplexId] = {}  # which complex each cell is in
        self.next_complex_id: ComplexId = 0  # a fresh id for every complex that enters or is freed
        self.off_edges: IndexedSet[Edge] = IndexedSet()  # contacts that could switch on
        self.on_edges: IndexedSet[Edge] = IndexedSet()  # contacts that could switch off
        self.bondable: IndexedSet[Edge] = IndexedSet()  # touching, unbonded cells that could fuse (finite barrier)

    def enter(self, body: Complex) -> ComplexId:
        """A complex enters the tank: a fresh id, its cells mapped, its exposed sides listed."""
        complex_id = self.next_complex_id
        self.complexes[complex_id] = body
        self.next_complex_id += 1
        for cell_id in body.cell_pose:
            self.cell_complex[cell_id] = complex_id

        self.expose(self.exposed_sides(body))
        self.list_touches(body, self.body_touches(body))
        return complex_id

    def leave(self, complex_id: ComplexId) -> Complex:
        """A complex leaves the tank: its exposed sides unlisted, its cells unmapped, its id forgotten."""
        body = self.complexes.pop(complex_id)
        for cell_id in body.cell_pose:
            del self.cell_complex[cell_id]

        self.bury(self.exposed_sides(body))
        self.unlist_touches(self.body_touches(body))
        return body

    def side_complex(self, side: Side) -> Complex:
        """The complex a side belongs to."""
        return self.complexes[self.cell_complex[side.cell_id]]

    def edge_complex(self, edge: Edge) -> Complex:
        """The complex a contact edge belongs to (both its cells are in it)."""
        first_cell, _ = edge
        return self.complexes[self.cell_complex[first_cell]]

    # --- the events --------------------------------------------------------------------------------------------

    def bind(self, first_side: Side, second_side: Side) -> Outcome:
        """Two exposed sides whose labels hold meet: the smaller complex lands on the larger, if it fits."""
        first_id, second_id = self.cell_complex[first_side.cell_id], self.cell_complex[second_side.cell_id]
        if first_id == second_id:
            return Outcome.SAME_COMPLEX
        side_by_complex = {first_id: first_side, second_id: second_side}
        smaller_id, larger_id = sorted(side_by_complex, key=lambda complex_id: len(self.complexes[complex_id]))
        smaller, larger = self.complexes[smaller_id], self.complexes[larger_id]
        smaller_side, larger_side = side_by_complex[smaller_id], side_by_complex[larger_id]

        pose = placement(larger.side_pose(larger_side), smaller.side_pose(smaller_side))
        if not larger.fits(smaller, pose):
            return Outcome.CLASH

        larger.absorb(smaller, pose)
        larger.switch_on(ordered_pair(larger_side.cell_id, smaller_side.cell_id))
        seam = self.seam_touches(larger, smaller.children.keys())
        self.bury(self.touch_sides(larger, seam))
        self.list_touches(larger, seam)
        for cell_id in smaller.cell_pose:
            self.cell_complex[cell_id] = larger_id
        del self.complexes[smaller_id]
        return Outcome.BOUND

    def switch_off(self, edge: Edge) -> set[MoleculeId] | None:
        """A switched-on contact lets go; returns the molecules nothing else now holds (still in place), or None."""
        piece = self.edge_complex(edge).switch_off(edge)
        self.on_edges.remove(edge)
        self.off_edges.add(edge)
        return piece

    def part(self, body: Complex, piece: set[MoleculeId]) -> Outcome:
        """A loose piece lifts out of its complex as its own, and both faces of the break are exposed."""
        crack = self.seam_touches(body, piece)  # while the piece is still inside
        break_faces = self.touch_sides(body, crack)
        self.unlist_touches(crack)  # the contacts across the break cease to be contacts
        freed = body.release(piece)
        freed_id = self.next_complex_id
        self.next_complex_id += 1
        self.complexes[freed_id] = freed
        for cell_id in freed.cell_pose:
            self.cell_complex[cell_id] = freed_id
        self.expose(break_faces)
        return Outcome.PARTED

    def switch_on(self, edge: Edge) -> Outcome:
        """A switched-off contact takes hold."""
        first_cell, _ = edge
        self.complexes[self.cell_complex[first_cell]].switch_on(edge)
        self.off_edges.remove(edge)
        self.on_edges.add(edge)
        return Outcome.ON

    def fuse(self, first_cell: CellId, second_cell: CellId) -> Outcome:
        """Two touching cells whose fuse labels bond cross the barrier and become one molecule."""
        body = self.complexes[self.cell_complex[first_cell]]  # touching cells: always in one complex
        self.bondable.remove(ordered_pair(first_cell, second_cell))
        for edge in body.fuse(first_cell, second_cell):  # a join's seam: those contacts are inside one molecule now
            self.on_edges.discard(edge)
            self.off_edges.discard(edge)
        body.cell(first_cell).apply_substitution_effect()  # both partners have fused
        body.cell(second_cell).apply_substitution_effect()
        self.relist_fusions(body, first_cell)
        self.relist_fusions(body, second_cell)
        return Outcome.FUSED  # nothing moved, so the catalogue and cell map stay as they are

    def expose(self, sides: list[Side]) -> None:
        """List sides that now face empty space."""
        for side in sides:
            self.exposed_by_label[side.label].add(side)

    def bury(self, sides: list[Side]) -> None:
        """Unlist sides that no longer face empty space."""
        for side in sides:
            self.exposed_by_label[side.label].remove(side)

    def seam_touches(self, body: Complex, molecules: Collection[MoleculeId]) -> list[Touch]:
        """The touching cells where these molecules press against the rest of their complex."""
        touches: list[Touch] = []
        for molecule_id in sorted(molecules):  # sorted: the same order in a compiled port
            for cell_id in body.child(molecule_id).children:
                for direction, neighbour_id in body.cell_neighbours(cell_id):
                    if body.cell_molecule[neighbour_id] not in molecules:
                        touches.append(Touch(cell_id, direction, neighbour_id))
        return touches

    def body_touches(self, body: Complex) -> list[Touch]:
        """Every pair of touching cells in a complex, once each."""
        touches: list[Touch] = []
        for cell_id in body.cell_pose:
            for direction, neighbour_id in body.cell_neighbours(cell_id):
                if cell_id < neighbour_id:
                    touches.append(Touch(cell_id, direction, neighbour_id))
        return touches

    def touch_sides(self, body: Complex, touches: list[Touch]) -> list[Side]:
        """The labelled sides pressed together at these touches, both halves of each."""
        pressed: list[Side] = []
        for touch in touches:
            cell_side = body.cell_side(touch.cell_id, touch.direction)
            neighbour_side = body.cell_side(touch.neighbour_id, opposite(touch.direction))
            if cell_side.label is not None:  # an inert side never binds, so the soup never lists it
                pressed.append(cell_side)
            if neighbour_side.label is not None:
                pressed.append(neighbour_side)
        return pressed

    def list_touches(self, body: Complex, touches: list[Touch]) -> None:
        """Add these touches' contacts and bondable pairs to the draw lists."""
        for touch in touches:
            if touch.edge in body.switched_on:
                self.on_edges.add(touch.edge)
            elif touch.edge in body.switched_off:
                self.off_edges.add(touch.edge)
            if self.can_fuse(body, touch):
                self.bondable.add(touch.edge)

    def unlist_touches(self, touches: list[Touch]) -> None:
        """Take these touches' contacts and bondable pairs off the draw lists."""
        for touch in touches:
            self.on_edges.discard(touch.edge)
            self.off_edges.discard(touch.edge)
            self.bondable.discard(touch.edge)

    def relist_fusions(self, body: Complex, cell_id: CellId) -> None:
        """A cell has fused, so its pairs' barriers may have changed: list pairs that can now fuse, drop those that
        can't. Pairs already listed stay where they are, so the draw order (and the null's stream) is untouched."""
        for direction, neighbour_id in body.cell_neighbours(cell_id):
            touch = Touch(cell_id, direction, neighbour_id)
            if not self.can_fuse(body, touch):
                self.bondable.discard(touch.edge)
            elif touch.edge not in self.bondable:
                self.bondable.add(touch.edge)

    def can_fuse(self, body: Complex, touch: Touch) -> bool:
        """Whether two touching cells could fuse: their facing fuse labels bond, they are not bonded yet, and their
        barrier is finite (a dormant pair never fuses, card per-site fusion barriers)."""
        cell_label = body.cell_fuse_label(touch.cell_id, touch.direction)
        neighbour_label = body.cell_fuse_label(touch.neighbour_id, opposite(touch.direction))
        if not body.chemistry.bonds(cell_label, neighbour_label):
            return False
        molecule_id = body.cell_molecule[touch.cell_id]
        same_molecule = body.cell_molecule[touch.neighbour_id] == molecule_id
        if same_molecule and touch.edge in body.child(molecule_id).bonds:
            return False
        return body.touch_fusion_barrier(touch) < inf

    def exposed_sides(self, body: Complex) -> list[Side]:
        """Every labelled side of a complex facing an empty site."""
        exposed: list[Side] = []
        for cell_id, pose in body.cell_pose.items():
            for direction in DIRECTIONS:
                if body.cell_at(across(pose.position, direction)) is not None:
                    continue  # faces a cell of this complex
                side = body.cell_side(cell_id, direction)
                if side.label is not None:
                    exposed.append(side)
        return exposed
