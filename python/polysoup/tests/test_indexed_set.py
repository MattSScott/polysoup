"""Tests for IndexedSet: add, swap-remove and pick by position."""

import pytest

from polysoup.indexed_set import IndexedSet
from polysoup.tests.invariants import check_indexed_set


def filled(*items: int) -> IndexedSet[int]:
    indexed: IndexedSet[int] = IndexedSet()
    for item in items:
        indexed.add(item)
    return indexed


def test_removing_from_the_middle_moves_the_last_item_into_its_place():
    indexed = filled(10, 20, 30, 40)
    indexed.remove(20)
    assert indexed.items == [10, 40, 30] and 20 not in indexed
    check_indexed_set(indexed)


def test_removing_the_last_item():
    indexed = filled(10, 20, 30)
    indexed.remove(30)
    assert indexed.items == [10, 20] and 30 not in indexed
    check_indexed_set(indexed)
    indexed.remove(10)
    indexed.remove(20)
    assert len(indexed) == 0
    check_indexed_set(indexed)


def test_every_item_can_be_drawn_by_position():
    indexed = filled(10, 20, 30)
    indexed.remove(10)
    assert {indexed.at(position) for position in range(len(indexed))} == {20, 30}


def test_adding_an_item_twice_is_refused():
    indexed = filled(10)
    with pytest.raises(AssertionError):
        indexed.add(10)
