"""A closed tank of 100 monomers whose sides all stick and bond: watch them clump and fuse.
cd python && uv run python ../examples/sticky_monomers.py"""

from polysoup.chemistry import Chemistry
from polysoup.clock import Clock
from polysoup.entities.cell import Cell
from polysoup.entities.complex import Complex
from polysoup.entities.molecule import Molecule
from polysoup.mechanisms import Binding, Conditions, Fusion, SwitchOff, SwitchOn
from polysoup.rng import Rng
from polysoup.soup import Soup

# Label 0 holds label 0 (sticky) and bonds with label 0. Sides are listed UP, RIGHT, DOWN, LEFT.
chemistry = Chemistry(hold=[(0, 0)], bond=[(0, 0)])
soup = Soup()
for cell_id in range(1, 101):
    cell = Cell(cell_id, bind_chemistry=(0, 0, 0, 0), fuse_chemistry=(0, 0, 0, 0))
    soup.enter(Complex(Molecule(cell), chemistry))

conditions = Conditions(temperature=0.5, volume=2000, activation=2.0, alpha=1.0)
clock = Clock([Binding(chemistry), SwitchOn(), SwitchOff(), Fusion()], conditions)
rng = Rng(1)
for sweep in range(0, 200, 50):
    clock.run(soup, rng, duration=50.0)
    sizes = sorted((len(body) for body in soup.complexes.values()), reverse=True)
    print(f"after {sweep + 50} sweeps: {len(sizes)} complexes, largest {sizes[:5]}")
