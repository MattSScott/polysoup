"""Tests for the soup: complexes entering and leaving, and the catalogue of exposed sides."""

import math
from itertools import pairwise, product

import pytest

from polysoup.chemistry import Chemistry
from polysoup.entities.cell import Cell, CellChemistry, Side
from polysoup.entities.complex import Complex
from polysoup.entities.molecule import Molecule
from polysoup.lattice import STEP, Pose, Vector, opposite
from polysoup.soup import Soup
from polysoup.tests.invariants import check_connected, check_soup


def test_exposed_sides_of_the_domino(complex_p: Complex):
    # P1 turned once: its own DOWN and LEFT (-1) face LEFT and UP; P2's own DOWN (2) faces LEFT; the rest inert
    exposed = {(side.cell_id, side.own_side, side.label) for side in Soup().exposed_sides(complex_p)}
    assert exposed == {(1, 2, -1), (1, 3, -1), (2, 2, 2)}


def test_sides_touching_in_the_walkthrough_binding(complex_b: Complex, complex_p: Complex):
    complex_b.absorb(complex_p, Pose())
    pressed = {
        (side.cell_id, side.own_side, side.label)
        for side in Soup().touch_sides(complex_b, Soup().seam_touches(complex_b, {1}))
    }  # P's one molecule
    assert pressed == {(1, 2, -1), (104, 1, 1), (1, 3, -1), (102, 2, 1), (2, 2, 2), (105, 1, 1)}


def listed(soup: Soup, label: int) -> set[tuple[int, int, int | None]]:
    return {(side.cell_id, side.own_side, side.label) for side in soup.exposed_by_label[label].items}


def test_entering_lists_the_exposed_sides_and_maps_the_cells(complex_p: Complex):
    soup = Soup()
    complex_id = soup.enter(complex_p)
    assert soup.complexes == {complex_id: complex_p} and soup.cell_complex == {1: complex_id, 2: complex_id}
    assert listed(soup, -1) == {(1, 2, -1), (1, 3, -1)} and listed(soup, 2) == {(2, 2, 2)}
    check_soup(soup)


def test_two_complexes_get_their_own_ids(complex_b: Complex, complex_p: Complex):
    soup = Soup()
    b_id, p_id = soup.enter(complex_b), soup.enter(complex_p)
    assert b_id != p_id and soup.cell_complex[104] == b_id and soup.cell_complex[1] == p_id
    assert listed(soup, 1) == {(102, 2, 1), (104, 1, 1), (105, 1, 1)}  # B's three sticky sides, all exposed
    check_soup(soup)


def test_leaving_unlists_everything_and_returns_the_complex(complex_b: Complex, complex_p: Complex):
    soup = Soup()
    b_id = soup.enter(complex_b)
    p_id = soup.enter(complex_p)
    assert soup.leave(p_id) is complex_p
    assert set(soup.complexes) == {b_id} and set(soup.cell_complex) == {101, 102, 103, 104, 105}
    assert listed(soup, -1) == set() and listed(soup, 2) == set()
    check_soup(soup)


def test_check_soup_catches_a_drifted_catalogue(complex_p: Complex):
    soup = Soup()
    soup.enter(complex_p)
    soup.bury(Soup().exposed_sides(complex_p)[:1])  # one side unlisted behind the soup's back
    with pytest.raises(AssertionError):
        check_soup(soup)


def test_binding_the_walkthrough(complex_b: Complex, complex_p: Complex):
    soup = Soup()
    b_id, p_id = soup.enter(complex_b), soup.enter(complex_p)
    b4_right, p1_left = Side(104, 1, 1), Side(1, 2, -1)  # B4's RIGHT meets P1's own DOWN
    assert soup.bind(b4_right, p1_left) == "bound"
    assert set(soup.complexes) == {b_id} and len(complex_b) == 7  # B, the larger, kept its id and frame
    assert all(soup.cell_complex[cell_id] == b_id for cell_id in (1, 2, 101, 105))
    assert complex_b.switched_on == {(1, 104)} and complex_b.switched_off == {(1, 102)}  # the met edge came on
    assert listed(soup, 1) == set() and listed(soup, -1) == set() and listed(soup, 2) == set()  # all buried
    assert p_id not in soup.complexes
    check_soup(soup)
    check_connected(complex_b)


def test_two_sides_of_one_complex_are_a_null_meeting(complex_b: Complex):
    soup = Soup()
    soup.enter(complex_b)
    assert soup.bind(Side(104, 1, 1), Side(105, 1, 1)) == "same complex"
    check_soup(soup)


def test_a_landing_facing_a_refusing_side_is_refused(complex_b: Complex, chemistry: Chemistry):
    soup = Soup()
    b_id = soup.enter(complex_b)
    monomer = Complex(Molecule(Cell(50, CellChemistry(bind=(1, None, None, -1)))), chemistry)  # UP 1, LEFT -1
    monomer_id = soup.enter(monomer)
    # its LEFT -1 holds B4's RIGHT 1, but landing there puts its UP 1 against B2's DOWN 1: a refuses a
    assert soup.bind(Side(104, 1, 1), Side(50, 3, -1)) == "clash"
    assert set(soup.complexes) == {b_id, monomer_id} and len(complex_b) == 5  # nothing changed
    check_soup(soup)


def bound_walkthrough(complex_b: Complex, complex_p: Complex) -> Soup:
    """B and P bound as in the walkthrough: the met edge B4-P1 on, B2-P1 off."""
    soup = Soup()
    soup.enter(complex_b)
    soup.enter(complex_p)
    assert soup.bind(Side(104, 1, 1), Side(1, 2, -1)) == "bound"
    return soup


def test_letting_go_of_one_of_two_holds_keeps_the_complex_whole(complex_b: Complex, complex_p: Complex):
    soup = bound_walkthrough(complex_b, complex_p)
    assert soup.switch_on((1, 102)) == "on"  # a second hold, B2-P1
    assert soup.switch_off((1, 104)) is None  # B2-P1 still holds P
    assert len(soup.complexes) == 1 and len(complex_b) == 7
    check_soup(soup)
    check_connected(complex_b)


def test_letting_go_of_the_last_hold_parts_and_exposes_the_break(complex_b: Complex, complex_p: Complex):
    soup = bound_walkthrough(complex_b, complex_p)
    piece = soup.switch_off((1, 104))
    assert piece is not None and piece == {1} and complex_b.molecules_size(piece) == 2  # P's molecule, still in place
    assert soup.part(complex_b, piece) == "parted"
    assert len(soup.complexes) == 2 and len(complex_b) == 5
    freed_id = soup.cell_complex[1]
    assert soup.cell_complex[2] == freed_id and soup.cell_complex[104] != freed_id
    # the catalogue is back to what it was before the binding
    assert listed(soup, 1) == {(102, 2, 1), (104, 1, 1), (105, 1, 1)}
    assert listed(soup, -1) == {(1, 2, -1), (1, 3, -1)} and listed(soup, 2) == {(2, 2, 2)}
    check_soup(soup)
    for body in soup.complexes.values():
        check_connected(body)


def test_binding_lists_a_bondable_pair_and_fusion_bonds_it(chemistry: Chemistry):
    soup = Soup()
    left = Complex(
        Molecule(Cell(60, CellChemistry((None, 1, None, None), (None, 1, None, None), (None, (1.0, 1.0), None, None)))),
        chemistry,
    )
    right = Complex(
        Molecule(
            Cell(61, CellChemistry((None, None, None, -1), (None, None, None, -1), (None, None, None, (1.0, 1.0))))
        ),
        chemistry,
    )
    soup.enter(left)
    soup.enter(right)
    assert soup.bind(Side(60, 1, 1), Side(61, 3, -1)) == "bound"  # RIGHT a meets LEFT a*; x faces x*
    assert soup.bondable.items == [(60, 61)] and soup.on_edges.items == [(60, 61)]
    (body,) = soup.complexes.values()
    catalogue_before = {label: set(listed.items) for label, listed in soup.exposed_by_label.items()}
    cell_map_before = dict(soup.cell_complex)
    assert soup.fuse(60, 61) == "fused"
    assert len(body.children) == 1 and not soup.bondable.items and not soup.on_edges.items  # a bond, not a contact
    assert {label: set(listed.items) for label, listed in soup.exposed_by_label.items()} == catalogue_before
    assert soup.cell_complex == cell_map_before  # nothing moved
    check_soup(soup)


# Per-site fusion barriers (card per_site_fusion_barriers.md): tiles whose sides are dormant (infinite barrier)
# until the tile fuses, one chemistry the engine allows; chain growth from the START follows.
CHAIN = Chemistry(hold=[(1, -1)], bond=[(1, -1)])
TILE_SIDES = (None, 1, None, -1)  # RIGHT 1, LEFT -1: sticks and bonds rightward


def start_cell(cell_id: int) -> Cell:
    """The initiator: one active site on its right."""
    return Cell(cell_id, CellChemistry((None, 1, None, None), (None, 1, None, None), (None, (0.5, 0.5), None, None)))


def tile_cell(cell_id: int) -> Cell:
    """A tile: both sites dormant, active once it has fused."""
    barriers = (None, (math.inf, 0.5), None, (math.inf, 0.5))
    return Cell(cell_id, CellChemistry(TILE_SIDES, TILE_SIDES, barriers))


def stop_cell(cell_id: int) -> Cell:
    """The cap: its left site dormant for good, so only an active chain end fuses to it."""
    sides = (None, None, None, -1)
    return Cell(cell_id, CellChemistry(sides, sides, (None, None, None, (math.inf, math.inf))))


def chain_soup(*cells: Cell) -> Soup:
    """Each cell its own complex, then each stuck to the next, left to right."""
    soup = Soup()
    for cell in cells:
        soup.enter(Complex(Molecule(cell), CHAIN))
    for left, right in pairwise(cells):
        assert soup.bind(Side(left.id, 1, 1), Side(right.id, 3, -1)) == "bound"
    return soup


def test_two_dormant_tiles_touch_but_never_list_a_fusion():
    soup = chain_soup(tile_cell(71), tile_cell(72))
    assert soup.on_edges.items == [(71, 72)] and not soup.bondable.items  # a contact, not a fusion
    check_soup(soup)


def test_a_fusion_moves_the_active_site_one_cell():
    soup = chain_soup(start_cell(70), tile_cell(71), tile_cell(72))
    assert soup.bondable.items == [(70, 71)]  # only the START's site is active
    assert soup.fuse(70, 71) == "fused"
    assert soup.bondable.items == [(71, 72)]  # tile 71 fused: its right site is the chain end now
    check_soup(soup)


def test_the_stop_fuses_only_to_an_active_chain_end():
    soup = chain_soup(tile_cell(71), stop_cell(79))
    assert not soup.bondable.items  # a lone tile beside the STOP: both sites dormant
    soup = chain_soup(start_cell(70), tile_cell(71), stop_cell(79))
    soup.fuse(70, 71)
    assert soup.bondable.items == [(71, 79)]  # the chain end is active: termination
    check_soup(soup)


def test_edge_touch_reads_the_direction_from_the_cells():
    soup = chain_soup(start_cell(70), tile_cell(71))
    (body,) = soup.complexes.values()
    touch = body.edge_touch((70, 71))
    assert body.cell_position(71) - body.cell_position(70) == STEP[touch.direction]
    assert body.touch_fusion_barrier(touch) == 0.5  # min(0.5, infinity)


def test_rotated_cells_fuse_across_the_sides_that_face_each_other():
    """Each side its own barrier (10 + side, 20 + side after fusing): every turn of both cells, every direction."""
    chemistry = CellChemistry((1, 2, 3, 4), (1, 2, 3, 4), ((10.0, 20.0), (11.0, 21.0), (12.0, 22.0), (13.0, 23.0)))
    for first_turns, second_turns, direction in product(range(4), range(4), range(4)):
        body = Complex(Molecule(Cell(1, chemistry)), CHAIN, Pose(first_turns, Vector(3, 3)))
        body.absorb(
            Complex(Molecule(Cell(2, chemistry)), CHAIN, Pose(second_turns, Vector(3, 3) + STEP[direction])), Pose()
        )
        touch = body.edge_touch((1, 2))
        first_side = next(side for side in range(4) if body.cell_pose[1].to_parent_direction(side) == direction)
        second_side = next(
            side for side in range(4) if body.cell_pose[2].to_parent_direction(side) == opposite(direction)
        )
        assert touch.direction == direction
        assert body.touch_fusion_barrier(touch) == 10.0 + min(first_side, second_side)
        body.cell(1).apply_substitution_effect()
        body.cell(2).apply_substitution_effect()
        assert body.touch_fusion_barrier(touch) == 20.0 + min(first_side, second_side)
