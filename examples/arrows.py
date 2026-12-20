"""Pinwheels: monomers whose sides read UP 1, RIGHT 2, DOWN -2, LEFT -1, where 1 sticks only to -1 and 2 only to -2.
Two monomers facing the same way never fit; each neighbour has to be turned a quarter, so they assemble into a
crystal of pinwheels. The largest assembly is drawn with an arrow per cell, showing which way it faces.
    cd python && uv run python ../examples/arrows.py"""

from polysoup.chemistry import Chemistry
from polysoup.clock import Clock
from polysoup.entities.cell import Cell, CellChemistry
from polysoup.entities.complex import Complex
from polysoup.entities.molecule import Molecule
from polysoup.mechanisms import Binding, Conditions, Fusion, SwitchOff, SwitchOn
from polysoup.rng import Rng
from polysoup.soup import Soup

ARROW = "↑→↓←"  # a cell's facing: UP 0, RIGHT 1, DOWN 2, LEFT 3

chemistry = Chemistry(hold=[(1, -1), (2, -2)], bond=[(0, 0)])  # 1 sticks to -1, 2 to -2
FUSION_BARRIERS = ((3.0, 3.0),) * 4  # each side's fusion barrier, before and after reacting
soup = Soup()
for cell_id in range(1, 201):
    cell = Cell(cell_id, CellChemistry((1, 2, -2, -1), (0, 0, 0, 0), FUSION_BARRIERS))
    soup.enter(Complex(Molecule(cell), chemistry))

conditions = Conditions(temperature=0.4, volume=4000, alpha=1.0)
clock = Clock([Binding(chemistry), SwitchOn(), SwitchOff(), Fusion(lowest_barrier=3.0)], conditions)
clock.run(soup, Rng(7), duration=400.0)

body = max(soup.complexes.values(), key=len)
positions = {cell_id: body.cell_position(cell_id) for cell_id in body.cell_pose}
xs = [p.x for p in positions.values()]
ys = [p.y for p in positions.values()]
grid = {(p.x, p.y): ARROW[body.cell_pose[c].facing] for c, p in positions.items()}
print(f"{len(soup.complexes)} complexes; the largest has {len(body)} cells:\n")
for y in range(max(ys), min(ys) - 1, -1):
    print(" ".join(grid.get((x, y), " ") for x in range(min(xs), max(xs) + 1)))
