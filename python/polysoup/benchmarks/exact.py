"""The exact equilibrium of small clusters in a closed tank of identical monomers held only by contacts.

A cluster's weight is the Mayer cluster weight of its fixed polyomino (one placement up to translation): the sum, over
the subsets K of its holding edges that hold it together, of f^|K|, f = e^(1/T) - 1 (Mayer & Mayer 1940; Hill 1955).
With labelled sides, each monomer takes its four facings equally; an edge holds where the run's Chemistry says its two
facing labels hold, and a facing that puts two refusing labels together weighs 0 (the hard clash). By mass action,
N_n = N1^n (4k)^(n - 1) W_n with k = 2 / V and W_n the sum of the weights of the fixed n-ominoes; in a closed
tank the unbiased estimator divides N_n by (N1 + 1)...(N1 + n), not by N1^n.
Shares group fixed polyominoes by free shape, mirror images together.

    nice -n 19 uv run python -m polysoup.benchmarks.exact     (checks the enumeration and hand-worked weights)
"""

import math
from collections import Counter, defaultdict
from enum import StrEnum
from itertools import combinations, product

from polysoup.chemistry import Chemistry, Label, Sides
from polysoup.lattice import DIRECTIONS, STEP, Direction, opposite

type Site = tuple[int, int]
type Shape = tuple[Site, ...]  # sorted sites, the lowest x and lowest y at 0
type ShapeEdge = tuple[Site, Site]  # two touching sites, the lower first
type ShapeWeights = dict[int, dict[Shape, float]]  # size -> fixed polyomino -> its weight


class Meeting(StrEnum):
    """What two facing labels do."""

    HOLD = "hold"
    REFUSE = "refuse"
    NEUTRAL = "neutral"


def site_step(site: Site, direction: Direction) -> Site:
    """The site one step from this one towards a direction."""
    step = STEP[direction]
    return site[0] + step.x, site[1] + step.y


def normalised(sites: list[Site]) -> Shape:
    """The sites moved so their lowest x and lowest y are 0, sorted."""
    low_x = min(x for x, _ in sites)
    low_y = min(y for _, y in sites)
    return tuple(sorted((x - low_x, y - low_y) for x, y in sites))


def free_shape(sites: list[Site]) -> Shape:
    """The free polyomino: the least of its eight turns and reflections, moved to the origin."""
    forms: list[Shape] = []
    for flip in (False, True):
        points = [(-x, y) if flip else (x, y) for x, y in sites]
        for _ in range(4):
            points = [(y, -x) for x, y in points]
            forms.append(normalised(points))
    return min(forms)


def shape_name(shape: Shape) -> str:
    """A shape written as its digits: "000110" is the L tromino."""
    return "".join(f"{x}{y}" for x, y in shape)


def fixed_polyominoes(largest: int) -> dict[int, set[Shape]]:
    """Every fixed polyomino of 1 to `largest` cells, by size, grown a cell at a time."""
    by_size: dict[int, set[Shape]] = {1: {((0, 0),)}}
    for size in range(2, largest + 1):
        grown: set[Shape] = set()
        for shape in by_size[size - 1]:
            for site in shape:
                for direction in DIRECTIONS:
                    neighbour = site_step(site, direction)
                    if neighbour not in shape:
                        grown.add(normalised([*shape, neighbour]))
        by_size[size] = grown
    return by_size


def contact_edges(shape: Shape) -> list[tuple[ShapeEdge, Direction]]:
    """Every pair of touching sites, once each, with the direction from the first to the second."""
    sites = set(shape)
    edges: list[tuple[ShapeEdge, Direction]] = []
    for site in shape:
        for direction in DIRECTIONS:
            neighbour = site_step(site, direction)
            if neighbour in sites and site < neighbour:
                edges.append(((site, neighbour), direction))
    return edges


def holds_together(shape: Shape, edges: tuple[ShapeEdge, ...]) -> bool:
    """Whether these edges link every site of the shape (a search from its first site)."""
    linked: dict[Site, set[Site]] = {site: set() for site in shape}
    for first, second in edges:
        linked[first].add(second)
        linked[second].add(first)
    seen, stack = {shape[0]}, [shape[0]]
    while stack:
        for other in linked[stack.pop()]:
            if other not in seen:
                seen.add(other)
                stack.append(other)
    return len(seen) == len(shape)


def mayer_weight(shape: Shape, temperature: float, edges: frozenset[ShapeEdge]) -> float:
    """The sum over the subsets of these edges that hold the shape together of f^(edges in the subset)."""
    if len(shape) == 1:
        return 1.0
    f = math.exp(1 / temperature) - 1  # the default contact, G = 1 (H 1, S 0); at other G pass T / G
    ordered = sorted(edges)
    total = 0.0
    for size in range(len(shape) - 1, len(ordered) + 1):
        for subset in combinations(ordered, size):
            if holds_together(shape, subset):
                total += f**size
    return total


def meeting(chemistry: Chemistry, first_label: Label, second_label: Label) -> Meeting:
    """What two facing labels do under the run's chemistry; an inert side is neutral."""
    if chemistry.holds(first_label, second_label):
        return Meeting.HOLD
    if chemistry.refuses(first_label, second_label):
        return Meeting.REFUSE
    return Meeting.NEUTRAL


def holding_edges(
    edges: list[tuple[ShapeEdge, Direction]], facings: dict[Site, int], sides: Sides, chemistry: Chemistry
) -> frozenset[ShapeEdge] | None:
    """The edges that hold with the cells at these facings, or None if two refusing labels face."""
    holding: set[ShapeEdge] = set()
    for (first, second), direction in edges:
        first_label = sides[(direction - facings[first]) % 4]  # a cell at facing f shows own side d towards d + f
        second_label = sides[(opposite(direction) - facings[second]) % 4]
        verdict = meeting(chemistry, first_label, second_label)
        if verdict is Meeting.REFUSE:
            return None
        if verdict is Meeting.HOLD:
            holding.add((first, second))
    return frozenset(holding)


def cluster_weight(shape: Shape, temperature: float, sides: Sides, chemistry: Chemistry) -> float:
    """A fixed polyomino's weight: the mean over its cells' facings of the Mayer weight of the edges that hold."""
    edges = contact_edges(shape)
    facings_by_holding: Counter[frozenset[ShapeEdge]] = Counter()
    for facings in product(range(4), repeat=len(shape)):
        holding = holding_edges(edges, dict(zip(shape, facings, strict=True)), sides, chemistry)
        if holding is not None:
            facings_by_holding[holding] += 1
    total = math.fsum(
        count * mayer_weight(shape, temperature, holding) for holding, count in facings_by_holding.items()
    )
    return total / 4 ** len(shape)


def fixed_weights(largest: int, temperature: float, sides: Sides, chemistry: Chemistry) -> ShapeWeights:
    """Every fixed polyomino up to `largest` cells with its weight, by size."""
    return {
        size: {shape: cluster_weight(shape, temperature, sides, chemistry) for shape in shapes}
        for size, shapes in fixed_polyominoes(largest).items()
    }


def shape_shares(weights: ShapeWeights) -> dict[int, dict[Shape, float]]:
    """For each size, each free shape's exact share of the clusters of that size."""
    shares: dict[int, dict[Shape, float]] = {}
    for size, by_shape in weights.items():
        free_weights: defaultdict[Shape, float] = defaultdict(float)
        for shape, weight in by_shape.items():
            free_weights[free_shape(list(shape))] += weight
        total = math.fsum(free_weights.values())
        shares[size] = {free: weight / total for free, weight in free_weights.items()}
    return shares


def size_weights(weights: ShapeWeights) -> dict[int, float]:
    """For each size n, W_n: the sum of the weights of its fixed polyominoes."""
    return {size: math.fsum(by_shape.values()) for size, by_shape in weights.items()}


def check() -> None:
    """The enumeration against OEIS, and weights worked by hand ."""
    by_size = fixed_polyominoes(6)
    assert {size: len(shapes) for size, shapes in by_size.items()} == {
        1: 1,
        2: 2,
        3: 6,
        4: 19,
        5: 63,
        6: 216,
    }  # A001168
    free_counts = {size: len({free_shape(list(shape)) for shape in shapes}) for size, shapes in by_size.items()}
    assert free_counts == {1: 1, 2: 1, 3: 2, 4: 5, 5: 12, 6: 35}  # free polyominoes, OEIS A000105
    f = math.exp(2) - 1
    sticky = Chemistry(hold=[(0, 0)])
    square, domino = ((0, 0), (0, 1), (1, 0), (1, 1)), ((0, 0), (1, 0))
    assert abs(cluster_weight(domino, 0.5, (0, 0, 0, 0), sticky) - f) < 1e-9  # a domino: its one edge
    assert abs(cluster_weight(square, 0.5, (0, 0, 0, 0), sticky) - (f**4 + 4 * f**3)) < 1e-6  # all four edges, or three
    assert abs(cluster_weight(domino, 0.5, (0, None, None, None), sticky) - f / 16) < 1e-9  # one face: both must face
    codes = Chemistry(
        hold=[(1, -1)], refuse=[(1, 1), (-1, -1)]
    )  # U0 R3 D0 with two pairs of codes: 0 holds 3, 0-0 and 3-3 refuse
    assert abs(cluster_weight(domino, 0.5, (1, -1, 1, None), codes) - f / 4) < 1e-9  # 4 of 16 facings hold
    print("enumeration and Mayer weights check out")


if __name__ == "__main__":
    check()
