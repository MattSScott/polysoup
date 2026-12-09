"""A set with add, remove and pick-by-position, all O(1): what every random draw in the soup is made from."""

from collections.abc import Hashable


class IndexedSet[Item: Hashable]:
    """Items in a list, to pick one by position; a dict from each item to its position, to remove it."""

    def __init__(self) -> None:
        self.items: list[Item] = []
        self.item_index: dict[Item, int] = {}  # invariant: items[item_index[item]] == item for every item

    def __len__(self) -> int:
        return len(self.items)

    def __contains__(self, item: Item) -> bool:
        return item in self.item_index

    def add(self, item: Item) -> None:
        """Append an item that is not yet here."""
        assert item not in self, "already listed"
        self.items.append(item)
        self.item_index[item] = len(self.items) - 1

    def remove(self, item: Item) -> None:
        """Remove an item: the last item moves into its place, then the list shrinks by one."""
        position = self.item_index[item]
        last_item = self.items[-1]
        self.items[position] = last_item
        self.items.pop()
        self.item_index[last_item] = position  # before the del: when the item is the last one, the del must win
        del self.item_index[item]

    def discard(self, item: Item) -> None:
        """Remove an item if it is here."""
        if item in self:
            self.remove(item)

    def at(self, position: int) -> Item:
        """The item at a position: a random draw is `at` a random position below `len`."""
        return self.items[position]
