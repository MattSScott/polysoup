"""Invariants of the engine's kept structures, shared by every test: each index must equal a rebuild from scratch."""

import math
from collections import deque

from polysoup.chemistry import Label
from polysoup.entities.cell import Side
from polysoup.entities.complex import Complex, Edge, Touch
from polysoup.entities.frame import ordered_pair
from polysoup.indexed_set import IndexedSet
from polysoup.lattice import DIRECTIONS, STEP, across, opposite
from polysoup.soup import Soup


def check_complex(body: Complex) -> None:
    """Fail unless every index the complex keeps equals one rebuilt from its molecules and contact edges."""
    rebuilt_cell_pose = {}
    rebuilt_cell_molecule = {}
    for molecule_id, (molecule, molecule_pose) in body.children.items():
        for cell_id, (_, pose_in_molecule) in molecule.children.items():
            rebuilt_cell_pose[cell_id] = molecule_pose.compose(pose_in_molecule)
            rebuilt_cell_molecule[cell_id] = molecule_id
    assert body.cell_pose == rebuilt_cell_pose, "net poses"
    assert body.cell_molecule == rebuilt_cell_molecule, "molecule of each cell"

    rebuilt_occupancy = {}
    for cell_id, cell_pose in rebuilt_cell_pose.items():
        assert cell_pose.position not in rebuilt_occupancy, "two cells on one site"
        rebuilt_occupancy[cell_pose.position] = cell_id
    assert body.occupancy == rebuilt_occupancy, "occupancy"

    assert not body.switched_on & body.switched_off, "an edge both on and off"
    rebuilt_link_count = {}
    for first_cell, second_cell in body.switched_on | body.switched_off:
        first_molecule = body.cell_molecule[first_cell]
        second_molecule = body.cell_molecule[second_cell]
        assert first_molecule != second_molecule, "a contact edge inside one molecule"
        step = body.cell_position(second_cell) - body.cell_position(first_cell)
        assert step in STEP, "a contact edge between cells that do not touch"
        if (first_cell, second_cell) in body.switched_on:
            molecule_pair = ordered_pair(first_molecule, second_molecule)
            rebuilt_link_count[molecule_pair] = rebuilt_link_count.get(molecule_pair, 0) + 1
    assert all(count > 0 for count in body.link_count.values()), "a zero link count left behind"
    kept_link_count = dict(body.link_count)
    assert kept_link_count == rebuilt_link_count, "link counts"

    rebuilt_linked: dict[int, set[int]] = {}
    for first_molecule, second_molecule in rebuilt_link_count:
        rebuilt_linked.setdefault(first_molecule, set()).add(second_molecule)
        rebuilt_linked.setdefault(second_molecule, set()).add(first_molecule)
    assert all(body.linked.values()), "an empty neighbour set left behind"
    assert dict(body.linked) == rebuilt_linked, "linked molecules"


def check_connected(body: Complex) -> None:
    """Fail unless switched-on edges hold every molecule to the rest (a loose piece never outlives its event).

    Holds between events, not inside one: binding absorbs, then switches on the met edge; a switch-off that frees a
    piece is followed by its release."""
    start = next(iter(body.children))
    reached = {start}
    queue = deque([start])
    while queue:
        molecule_id = queue.popleft()
        for neighbour in body.linked.get(molecule_id, ()):
            if neighbour not in reached:
                reached.add(neighbour)
                queue.append(neighbour)
    assert reached == set(body.children), "a molecule no switched-on edge holds to the rest"


def check_indexed_set[Item](indexed: IndexedSet[Item]) -> None:
    """Fail unless every item sits where its index says, and the list and the dict hold the same items."""
    assert len(indexed.items) == len(indexed.item_index), "list and dict differ in size"
    for item, position in indexed.item_index.items():
        assert indexed.items[position] == item, "an item is not where its index says"


def check_soup(soup: Soup) -> None:
    """Fail unless the soup's cell map and catalogue equal ones rebuilt from its complexes, each complex sound too."""
    rebuilt_cell_complex = {}
    rebuilt_catalogue: dict[Label, set[Side]] = {}
    for complex_id, body in soup.complexes.items():
        check_complex(body)
        for cell_id, pose in body.cell_pose.items():
            assert cell_id not in rebuilt_cell_complex, "a cell in two complexes"
            rebuilt_cell_complex[cell_id] = complex_id
            for direction in DIRECTIONS:
                if body.cell_at(across(pose.position, direction)) is not None:
                    continue  # faces a cell of its own complex
                side = body.cell_side(cell_id, direction)
                if side.label is not None:
                    rebuilt_catalogue.setdefault(side.label, set()).add(side)
    assert soup.cell_complex == rebuilt_cell_complex, "cell map"

    kept_catalogue = {label: set(listed.items) for label, listed in soup.exposed_by_label.items() if listed.items}
    assert kept_catalogue == rebuilt_catalogue, "catalogue of exposed sides"
    for listed in soup.exposed_by_label.values():
        check_indexed_set(listed)
    assert all(complex_id < soup.next_complex_id for complex_id in soup.complexes), "an id the counter has not issued"

    rebuilt_on: set[Edge] = set()
    rebuilt_off: set[Edge] = set()
    rebuilt_bondable: set[Edge] = set()
    for body in soup.complexes.values():
        rebuilt_on |= body.switched_on
        rebuilt_off |= body.switched_off
        for cell_id, pose in body.cell_pose.items():
            for direction in DIRECTIONS:
                neighbour_id = body.cell_at(across(pose.position, direction))
                if neighbour_id is None or neighbour_id < cell_id:
                    continue  # each touching pair once
                cell_label = body.cell_fuse_label(cell_id, direction)
                neighbour_label = body.cell_fuse_label(neighbour_id, opposite(direction))
                molecule_id = body.cell_molecule[cell_id]
                same_molecule = body.cell_molecule[neighbour_id] == molecule_id
                bonded = same_molecule and (cell_id, neighbour_id) in body.child(molecule_id).bonds
                if not body.chemistry.bonds(cell_label, neighbour_label) or bonded:
                    continue
                if body.touch_fusion_barrier(Touch(cell_id, direction, neighbour_id)) < math.inf:  # dormant: unlisted
                    rebuilt_bondable.add((cell_id, neighbour_id))
    assert set(soup.on_edges.items) == rebuilt_on, "on-edges"
    assert set(soup.off_edges.items) == rebuilt_off, "off-edges"
    assert set(soup.bondable.items) == rebuilt_bondable, "bondable pairs"
    check_indexed_set(soup.on_edges)
    check_indexed_set(soup.off_edges)
    check_indexed_set(soup.bondable)
