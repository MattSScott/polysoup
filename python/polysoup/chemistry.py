"""The run's side chemistry as data: which bind labels hold or refuse, which fuse labels bond."""

from collections.abc import Iterable

type Label = int | None  # None: an inert side; 0: sticky (its own complement); x and -x: a complementary pair
type Sides = tuple[Label, Label, Label, Label]  # one label per side, listed UP, RIGHT, DOWN, LEFT
type LabelPair = tuple[Label, Label]
type SideBarriers = tuple[float, float]  # a side's fusion barrier before and after its cell first reacts
type Barriers = tuple[SideBarriers | None, SideBarriers | None, SideBarriers | None, SideBarriers | None]

NO_BARRIERS: Barriers = (None, None, None, None)
NO_LABELS: Sides = (None, None, None, None)


class Chemistry:
    """Order-free tables of label pairs; a pair in neither bind table is neutral. One instance per run."""

    def __init__(
        self, hold: Iterable[LabelPair] = (), refuse: Iterable[LabelPair] = (), bond: Iterable[LabelPair] = ()
    ) -> None:
        self.holding_pairs = in_both_orders(hold)
        self.refusing_pairs = in_both_orders(refuse)
        self.bonding_pairs = in_both_orders(bond)
        every_pair = self.holding_pairs | self.refusing_pairs | self.bonding_pairs
        if any(label is None for pair in every_pair for label in pair):
            raise ValueError("an inert side (None) cannot hold, refuse or bond")
        if self.holding_pairs & self.refusing_pairs:
            raise ValueError(f"pairs both hold and refuse: {sorted(self.holding_pairs & self.refusing_pairs)}")

    def holds(self, first_label: Label, second_label: Label) -> bool:
        return (first_label, second_label) in self.holding_pairs

    def refuses(self, first_label: Label, second_label: Label) -> bool:
        return (first_label, second_label) in self.refusing_pairs

    def bonds(self, first_label: Label, second_label: Label) -> bool:
        return (first_label, second_label) in self.bonding_pairs


def complementary(labels: Iterable[int]) -> list[LabelPair]:
    """Each label with its complement, -x: the pairs that hold (or bond) by the rule; 0 pairs with itself."""
    return [(label, -label) for label in labels]


def in_both_orders(pairs: Iterable[LabelPair]) -> set[LabelPair]:
    """The pairs, each also written the other way round."""
    both_orders: set[LabelPair] = set()
    for first_label, second_label in pairs:
        both_orders.add((first_label, second_label))
        both_orders.add((second_label, first_label))
    return both_orders
