"""A closed tank of 100 monomers whose sides all stick and bond: watch them clump and fuse.
cd python && uv run python ../examples/sticky_monomers.py"""

from polysoup.chemistry import Chemistry
from polysoup.clock import Clock
from polysoup.entities.cell import Cell, CellChemistry
from polysoup.entities.complex import Complex
from polysoup.entities.molecule import Molecule
from polysoup.mechanisms import Binding, Conditions, Fusion, SwitchOff, SwitchOn
from polysoup.rng import Rng
from polysoup.soup import Soup

# Label 0 holds label 0 (sticky) and bonds with label 0. Sides are listed UP, RIGHT, DOWN, LEFT.
chemistry = Chemistry(hold=[(0, 0)], bond=[(0, 0)])
FUSION_BARRIERS = ((2.0, 2.0),) * 4  # each side's fusion barrier, before and after reacting
soup = Soup()
for cell_id in range(1, 101):
    cell = Cell(cell_id, CellChemistry((0, 0, 0, 0), (0, 0, 0, 0), FUSION_BARRIERS))
    soup.enter(Complex(Molecule(cell), chemistry))

conditions = Conditions(temperature=0.5, volume=2000, alpha=1.0)
clock = Clock([Binding(chemistry), SwitchOn(), SwitchOff(), Fusion(lowest_barrier=2.0)], conditions)
rng = Rng(1)
for sweep in range(0, 200, 50):
    clock.run(soup, rng, duration=50.0)
    sizes = sorted((len(body) for body in soup.complexes.values()), reverse=True)
    print(f"after {sweep + 50} sweeps: {len(sizes)} complexes, largest {sizes[:5]}")
