"""Tests for the lattice, the chemistry and the entities (cell, molecule, complex)."""

import math
from collections.abc import Callable

import pytest

from polysoup.chemistry import NO_LABELS, Chemistry
from polysoup.entities.cell import Cell, CellChemistry
from polysoup.entities.complex import Complex
from polysoup.entities.frame import ordered_pair
from polysoup.entities.molecule import Molecule
from polysoup.lattice import DOWN, LEFT, ORIGIN, RIGHT, UP, Direction, Pose, Vector, across, opposite, placement
from polysoup.tests.invariants import check_complex, check_connected

# lattice.py


def test_turned_is_a_clockwise_quarter_turn():
    assert Vector(0, 1).turned(1) == Vector(1, 0)
    assert Vector(1, 0).turned(1) == Vector(0, -1)


def test_across_is_the_neighbouring_site():
    assert across(Vector(0, 1), RIGHT) == Vector(1, 1)


def test_to_parent_turns_then_moves():
    pose = Pose(1, Vector(1, 1))
    assert pose.to_parent(ORIGIN) == Vector(1, 1)  # the origin lands on the offset
    assert pose.to_parent(Vector(1, 0)) == Vector(1, 0)  # turned to (0, -1), then shifted


@pytest.mark.parametrize("point", [ORIGIN, Vector(2, 1), Vector(-3, 4)])
def test_compose_places_by_the_child_then_the_parent(point: Vector):
    parent, child = Pose(3, Vector(5, -2)), Pose(1, Vector(2, 0))
    assert parent.compose(child).to_parent(point) == parent.to_parent(child.to_parent(point))


@pytest.mark.parametrize("pose", [Pose(), Pose(1, Vector(2, 0)), Pose(2, Vector(4, 4)), Pose(3, Vector(-1, 5))])
def test_inverse_undoes_a_pose(pose: Pose):
    assert pose.inverse().compose(pose) == Pose() and pose.compose(pose.inverse()) == Pose()
    for point in [ORIGIN, Vector(1, 0), Vector(2, -3)]:
        assert pose.inverse().to_parent(pose.to_parent(point)) == point


def test_forward_is_the_unit_vector_a_pose_faces():
    assert Pose(RIGHT).forward == Vector(1, 0) and Pose(DOWN, Vector(5, 5)).forward == Vector(0, -1)


def test_placement_of_the_walkthrough_binding():
    # B4 at (0, 1) offers its RIGHT side; P1 at (0, 0) in P's frame offers its DOWN side
    assert placement(Pose(RIGHT, Vector(0, 1)), Pose(DOWN, ORIGIN)) == Pose(1, Vector(1, 1))


@pytest.mark.parametrize(
    ("target", "target_direction", "mover", "mover_direction"),
    [
        (Vector(0, 1), RIGHT, ORIGIN, DOWN),
        (Vector(3, -2), UP, Vector(1, 4), LEFT),
        (ORIGIN, LEFT, Vector(2, 2), LEFT),
    ],
)
def test_placement_lands_across_and_faces_back(
    target: Vector, target_direction: Direction, mover: Vector, mover_direction: Direction
):
    placed = placement(Pose(target_direction, target), Pose(mover_direction, mover))
    assert placed.to_parent(mover) == across(target, target_direction)
    assert placed.to_parent_direction(mover_direction) == opposite(target_direction)


# chemistry.py


def test_chemistry_tables_are_order_free(chemistry: Chemistry):
    assert chemistry.holds(1, -1) and chemistry.holds(-1, 1)
    assert chemistry.bonds(-1, 1) and not chemistry.bonds(1, 1)
    assert chemistry.refuses(1, 1)


def test_pairs_in_no_table_are_neutral_and_inert_sides_do_nothing(chemistry: Chemistry):
    assert not chemistry.holds(1, 2) and not chemistry.refuses(1, 2)
    assert not chemistry.holds(None, 1)


def test_chemistry_refuses_inert_labels_and_contradictions():
    with pytest.raises(ValueError):
        Chemistry(hold=[(None, 1)])
    with pytest.raises(ValueError):
        Chemistry(hold=[(1, -1)], refuse=[(-1, 1)])


# entities/cell.py


def test_cell_reads_its_bind_labels_through_a_pose(p1: Cell):
    assert p1.bind_label(DOWN, Pose()) == -1 and p1.bind_label(UP, Pose()) is None
    turned_once = Pose(1, Vector(1, 1))  # as after binding to B: its own DOWN now faces LEFT
    assert p1.bind_label(LEFT, turned_once) == -1 and p1.bind_label(UP, turned_once) == -1
    assert p1.bind_label(DOWN, turned_once) is None  # its own RIGHT, a fuse side


def test_cells_compare_by_value():
    assert Cell(1) == Cell(1)
    assert Cell(1) != Cell(2)


# entities/molecule.py


def test_fusion_builds_the_domino(domino: Molecule):
    assert len(domino) == 2
    assert domino.bonds == {(1, 2)}
    assert domino.child_pose(2) == Pose(0, Vector(1, 0))  # P2 one step right of P1, unturned


# entities/complex.py


def test_complex_b_answers_queries(complex_b: Complex):
    assert len(complex_b) == 5
    assert complex_b.cell_at(Vector(0, 1)) == 104 and complex_b.cell_at(Vector(1, 1)) is None
    assert complex_b.cell_bind_label(104, RIGHT) == 1
    assert complex_b.cell_bind_label(102, DOWN) == 1
    check_complex(complex_b)


def test_complex_p_reads_through_two_poses(complex_p: Complex, p2: Cell):
    assert complex_p.cell_at(Vector(1, 1)) == 1 and complex_p.cell_at(Vector(1, 0)) == 2
    assert complex_p.cell_position(2) == Vector(1, 0)
    assert complex_p.cell_bind_label(1, LEFT) == -1  # the met side
    assert complex_p.cell_bind_label(1, UP) == -1  # touching B2
    assert complex_p.cell_bind_label(1, DOWN) is None  # P1's fuse side faces DOWN: no bind label
    assert complex_p.cell_bind_label(2, LEFT) == 2  # towards B5: neutral glue
    assert complex_p.cell(2) is p2
    check_complex(complex_p)


def fill_a_stray_site(body: Complex) -> None:
    body.occupancy[Vector(9, 9)] = 1


def add_an_edge_inside_one_molecule(body: Complex) -> None:
    body.switched_on.add((1, 2))


@pytest.mark.parametrize("corrupt", [fill_a_stray_site, add_an_edge_inside_one_molecule])
def test_check_complex_catches_a_corrupted_index(complex_p: Complex, corrupt: Callable[[Complex], None]):
    corrupt(complex_p)
    with pytest.raises(AssertionError):
        check_complex(complex_p)


def test_the_walkthrough_landing_fits(complex_b: Complex, complex_p: Complex):
    assert complex_b.fits(complex_p, Pose())  # two holding pairs and one neutral pair: nothing refuses


def test_a_landing_on_a_filled_site_does_not_fit(complex_b: Complex, domino: Molecule, chemistry: Chemistry):
    unturned_p = Complex(domino, chemistry)  # P1 at the origin, where B5 sits
    assert not complex_b.fits(unturned_p, Pose())


def test_a_landing_facing_a_refusing_side_does_not_fit(complex_b: Complex, chemistry: Chemistry):
    monomer = Complex(Molecule(Cell(50, CellChemistry(bind=(None, None, None, 1)))), chemistry, Pose(0, Vector(1, 1)))
    assert not complex_b.fits(monomer, Pose())  # its LEFT 1 faces B4's RIGHT 1: the chemistry refuses a with a


def test_binding_finds_two_contacts_and_skips_the_neutral_pair(complex_b: Complex, complex_p: Complex):
    complex_b.absorb(complex_p, Pose())  # P's frame already sits where the walkthrough put it
    assert len(complex_b) == 7
    assert complex_b.cell_at(Vector(1, 1)) == 1 and complex_b.cell_bind_label(1, LEFT) == -1
    assert complex_b.switched_off == {(1, 104), (1, 102)}  # B4-P1 and B2-P1 hold; B5-P2 is neutral
    assert complex_b.switched_on == set()
    check_complex(complex_b)


def test_switch_on_moves_one_edge_and_counts_it(complex_b: Complex, complex_p: Complex):
    complex_b.absorb(complex_p, Pose())  # two new contacts, both off: B4-P1 (the met edge) and B2-P1
    contacts_before = len(complex_b.switched_on) + len(complex_b.switched_off)
    complex_b.switch_on((1, 104))
    assert (1, 104) in complex_b.switched_on and (1, 104) not in complex_b.switched_off
    assert complex_b.link_count[(1, 101)] == 1  # P's molecule (id 1) and B's (id 101)
    assert len(complex_b.switched_on) + len(complex_b.switched_off) == contacts_before
    check_complex(complex_b)
    complex_b.switch_on((1, 102))  # the second contact of the same pair of molecules
    assert complex_b.link_count[(1, 101)] == 2
    check_complex(complex_b)
    check_connected(complex_b)


def test_switch_on_refuses_an_edge_that_is_not_off(complex_b: Complex, complex_p: Complex):
    complex_b.absorb(complex_p, Pose())
    complex_b.switch_on((1, 104))
    with pytest.raises(AssertionError):
        complex_b.switch_on((1, 104))  # already on


def test_switch_off_keeps_a_doubly_held_pair_whole(complex_b: Complex, complex_p: Complex):
    complex_b.absorb(complex_p, Pose())
    complex_b.switch_on((1, 104))
    complex_b.switch_on((1, 102))
    assert complex_b.switch_off((1, 104)) is None  # (1, 102) still joins P to B: no search needed
    assert complex_b.link_count[(1, 101)] == 1
    check_complex(complex_b)
    check_connected(complex_b)


def test_switch_off_of_the_last_link_frees_the_piece(complex_b: Complex, complex_p: Complex):
    complex_b.absorb(complex_p, Pose())
    complex_b.switch_on((1, 104))
    assert complex_b.switch_off((1, 104)) == {1}  # P's molecule: nothing holds it any more
    assert (1, 101) not in complex_b.link_count and not complex_b.linked
    check_complex(complex_b)
    with pytest.raises(AssertionError):
        check_connected(complex_b)  # mid-event: the loose piece is still here until release


def square_of_four(chemistry: Chemistry) -> Complex:
    """Four sticky monomers on a 2 x 2 square, ids 1-4 anticlockwise from (0, 0), every contact switched on."""
    sticky = (0, 0, 0, 0)
    square = Complex(Molecule(Cell(1, CellChemistry(bind=sticky))), chemistry)
    for cell_id, position in ((2, Vector(1, 0)), (3, Vector(1, 1)), (4, Vector(0, 1))):
        corner = Cell(cell_id, CellChemistry(bind=sticky))
        square.absorb(Complex(Molecule(corner), chemistry, Pose(0, position)), Pose())
    for edge in sorted(square.switched_off):
        square.switch_on(edge)
    return square


def test_loose_piece_meets_the_long_way_round():
    square = square_of_four(Chemistry(hold=[(0, 0)]))
    assert square.switched_on == {(1, 2), (2, 3), (3, 4), (1, 4)}
    assert square.switch_off((1, 2)) is None  # 1 and 2 are still joined through 4 and 3
    check_complex(square)
    check_connected(square)
    loose = square.switch_off((3, 4))  # now {1, 4} and {2, 3} are apart: the lighter side, ties to first
    assert loose in ({1, 4}, {2, 3})
    check_complex(square)


def test_release_splits_p_off_b(complex_b: Complex, complex_p: Complex):
    complex_b.absorb(complex_p, Pose())
    cells_before = set(complex_b.cell_pose)
    complex_b.switch_on((1, 104))
    piece = complex_b.switch_off((1, 104))
    assert piece is not None and piece == {1}
    freed = complex_b.release(piece)
    assert len(freed) == 2 and len(complex_b) == 5
    assert set(freed.cell_pose) | set(complex_b.cell_pose) == cells_before  # every cell kept, in exactly one complex
    assert freed.cell_at(Vector(1, 1)) == 1 and complex_b.cell_at(Vector(1, 1)) is None  # same frame, and gone from B
    assert not complex_b.switched_off and not freed.switched_off  # the off crossing edge (1, 102) is dropped
    check_complex(complex_b)
    check_connected(complex_b)
    check_complex(freed)
    check_connected(freed)


def test_an_enclosed_cell_lifts_out_of_the_block():
    sticky = (0, 0, 0, 0)
    chemistry = Chemistry(hold=[(0, 0)])
    block = Complex(Molecule(Cell(5, CellChemistry(bind=sticky))), chemistry)  # cell 5 in the middle of a 3 x 3 block
    ring = [(1, -1, -1), (2, 0, -1), (3, 1, -1), (4, -1, 0), (6, 1, 0), (7, -1, 1), (8, 0, 1), (9, 1, 1)]
    for cell_id, x, y in ring:
        neighbour = Cell(cell_id, CellChemistry(bind=sticky))
        block.absorb(Complex(Molecule(neighbour), chemistry, Pose(0, Vector(x, y))), Pose())
    check_complex(block)
    for edge in sorted(block.switched_off):
        block.switch_on(edge)
    for neighbour_id in (2, 4, 6, 8):  # let go of the middle: 2.5D, it lifts out
        piece = block.switch_off(ordered_pair(5, neighbour_id))
    assert piece is not None and piece == {5}
    freed = block.release(piece)
    assert len(block) == 8 and len(freed) == 1
    check_complex(block)
    check_connected(block)
    check_complex(freed)
    check_connected(freed)


def test_release_keeps_each_sides_own_edges():
    square = square_of_four(Chemistry(hold=[(0, 0)]))
    square.switch_off((1, 2))
    piece = square.switch_off((3, 4))
    assert piece is not None
    freed = square.release(piece)
    inside_piece = {(2, 3)} if piece == {2, 3} else {(1, 4)}
    assert freed.switched_on == inside_piece  # its own on-edge moves with it
    assert square.switched_on == {(1, 4), (2, 3)} - inside_piece
    assert not freed.switched_off and not square.switched_off  # (1, 2) and (3, 4) crossed: dropped
    check_complex(square)
    check_connected(square)
    check_complex(freed)
    check_connected(freed)


def test_fuse_joins_two_molecules_without_moving_anything():
    square = square_of_four(Chemistry(hold=[(0, 0)]))  # molecules 1-4, one cell each, a ring of on-edges
    net_pose_before = dict(square.cell_pose)
    assert square.fuse(1, 2) == [
        (1, 2)
    ]  # the seam it drops; equal sizes: the second argument's molecule keeps its frame (sorted is stable)
    assert sorted(square.children) == [2, 3, 4] and square.cell_molecule[1] == 2
    assert square.child(2).bonds == {(1, 2)}
    assert (1, 2) not in square.switched_on | square.switched_off  # the seam is gone: one molecule now
    assert dict(square.link_count) == {(2, 3): 1, (3, 4): 1, (2, 4): 1}  # (1, 4) re-keyed to (2, 4)
    assert dict(square.cell_pose) == net_pose_before  # nothing moved
    check_complex(square)
    check_connected(square)


def test_fuse_closes_a_ring_without_changing_the_molecule_count():
    square = square_of_four(Chemistry(hold=[(0, 0)]))
    for first_cell, second_cell in ((1, 2), (2, 3), (3, 4)):
        square.fuse(first_cell, second_cell)
    assert len(square.children) == 1 and not square.switched_on and not square.switched_off
    assert square.fuse(1, 4) == []  # both cells in the one molecule: a ring closes, no seam
    assert len(square.children) == 1
    assert square.child(2).bonds == {(1, 2), (2, 3), (3, 4), (1, 4)}  # molecule 2 kept its frame throughout
    check_complex(square)
    check_connected(square)


def test_fusion_inside_a_complex_moves_nothing(chemistry: Chemistry):
    big_molecule = Molecule(Cell(10))
    small_molecule = Molecule(Cell(11, CellChemistry(bind=(3, None, None, None))))
    body = Complex(big_molecule, chemistry, Pose(2, Vector(4, 4)))  # cell 10 at (4, 4), turned twice
    body.absorb(Complex(small_molecule, chemistry, Pose(1, Vector(3, 4))), Pose())  # cell 11 at (3, 4), to its LEFT
    check_complex(body)
    net_pose_before = body.cell_pose[11]
    big_pose, small_pose = body.child_pose(10), body.child_pose(11)
    towards_small = LEFT  # from cell 10 to cell 11, in the complex's frame
    big_side = big_pose.to_local_direction(towards_small)  # each molecule's own name for that side
    small_side = small_pose.to_local_direction(opposite(towards_small))
    bond_site = placement(
        Pose(big_side, big_molecule.child_pose(10).position), Pose(small_side, small_molecule.child_pose(11).position)
    )
    assert body.fusion_placement(10, 11) == bond_site == Pose(3, Vector(1, 0))  # the two routes agree: SB - SA
    big_molecule.absorb(small_molecule, bond_site)
    assert big_pose.compose(big_molecule.child_pose(11)) == net_pose_before


def test_a_cell_starts_at_its_initial_barriers_and_fusing_moves_it_to_post_fusion():
    """Substitution effect: initial barriers on construction; once fused, every fuse side takes its post-fusion
    barrier."""
    inert_tile = CellChemistry(
        (None, 1, None, -1), (None, 1, None, -1), (None, (math.inf, 1.75), None, (math.inf, 1.75))
    )
    cell = Cell(7, inert_tile)
    assert cell.fusion_barriers == [None, math.inf, None, math.inf]
    cell.apply_substitution_effect()
    assert cell.fusion_barriers == [None, 1.75, None, 1.75]


def test_a_chemistry_needs_barriers_exactly_on_its_fuse_sides():
    with pytest.raises(ValueError):
        CellChemistry((None, 1, None, None), (None, 1, None, None))  # a fuse side without barriers
    with pytest.raises(ValueError):
        CellChemistry((None, 1, None, None), NO_LABELS, (None, (1.0, 1.0), None, None))  # barriers without a fuse label
