# polysoup 1.1: user manual

polysoup is a kinetic Monte Carlo engine for flat lattice molecules in a well-mixed tank: molecules meet, stick, let
go and bond, at rates that satisfy detailed balance. The package is `python/polysoup/`; a first run is in section 10.

**New in 1.1 (breaking).** Contacts carry a free energy $G = H - TS$, and fusion barriers belong to cells, not the tank.
- `Conditions` loses `activation` (the tank-wide $E_a$) and gains `enthalpy` $H$, `entropy` $S$ and `fusion_prefactor`
  $A$; the defaults $H = 1$, $S = 0$, $A = 1$ are 1.0's contact and fusion.
- A cell's chemistry is `CellChemistry(bind, fuse, barriers)`: each fuse side has an (initial, post-fusion) barrier
  pair; `Cell(id, chemistry)` replaces `Cell(id, bind_chemistry=…, fuse_chemistry=…)`. `Species(name, chemistry, supply)` carries a `CellChemistry`.
- `Fusion(lowest_barrier)` replaces `Fusion()`: the lowest barrier any pair in the run can ever have (section 5).
- Every barrier equal to `lowest_barrier`, with $H = 1$, $S = 0$, reproduces 1.0 bit for bit (the golden fingerprint).

## 1. What is simulated

Cells on a square lattice carry printed side chemistry; covalent bonds join cells into molecules; switched-on contacts
hold molecules together as complexes; complexes meet in a well-mixed tank at mass-action rates.

    soup        a bag of complexes, with no frame (well mixed: they sit nowhere relative to each other)
     └ complex    a Frame of molecules  ── absorbs a complex  = binding
        └ molecule   a Frame of cells     ── absorbs a molecule = fusion
           └ cell       a leaf: id + printed chemistry (bind and fuse labels per side, as it faces UP)

One pattern at every level. A Frame holds children, each with a pose relative to the Frame (the pose belongs to the
parent). Placement: two facing sides give a pose; the larger keeps its frame. Reading: compose poses on the way down;
a cell reads its chemistry through its net pose. Absorbing: re-pose the other's children into this frame, then each
level updates what it keeps. Every asymmetry is a fact of physics and lives in its own class:

| | complex | molecule |
|---|---|---|
| held together by | switched-on contacts | covalent bonds |
| can it come apart? | yes: parting is the inverse of absorb | no: bonds are permanent; absorb has no inverse |
| "still one piece?" | link counts + the interleaved search | nothing to check (merge only) |
| has a parent frame? | no: the soup is well mixed | yes: its complex |

Spatial questions (overlap, touching, adjacency) are asked only at the complex, so only the complex keeps a spatial
index; a cell never leaves its molecule, so a molecule's frame is a fixed rigid body.

**Assumptions**, each a physical simplification rather than a limit on what can be simulated:
- **Tiles.** Molecules are rigid lattice shapes; quarter turns only, no reflections, so a shape and its mirror image are
  different shapes.
- **2.5D.** Every empty site is reachable from above, and molecules land face down (section 6).
- **Sticky faces do not slide.** On a lattice, a one-step slide means every contact letting go at once, which is a
  parting and a new landing. A held pair rebinds only in the pose it is in.
- **Contacts add independently.** One energy per holding contact, whatever its neighbours do.
- **Well mixed and dilute.** Complexes sit nowhere relative to each other between meetings, and do not crowd each other.
- **Big complexes move less often.** A complex of $n$ cells moves $n^{-\alpha/2}$ times a sweep; $\alpha = 1$ is
  Stokes-Einstein (the default in examples), $\alpha = 0$ moves every complex alike. Mobility reads the cell count, not the
  shape.
- **Declared drives.** Bonds form one way over an Arrhenius barrier; anything else that keeps the tank out of
  equilibrium (a temperature cycle, a monomer supply, an outflow) is set by the user's protocol.

## 2. The chemistry

Each side of a cell carries a bind label (what it sticks with) and a fuse label (what it can bond with); `None` is an
inert side. A run declares three tables of label pairs, order-free: `hold`, `refuse` and `bond`. Two bind labels
**hold** (they stick), **refuse** (they cannot touch: the landing is turned away), or, in neither table, are **neutral**
(they touch without sticking). A pair cannot both hold and refuse. Two fuse labels bond if their pair is in `bond`. A
cell's valence is its number of fuse sides. One `Chemistry` instance per run, passed to every complex.

## 3. The four events

Each event is one soup method, drawn from one of the soup's lists (`IndexedSet`s kept up to date inside the events).
Rates are thinned: each kind counts candidates at their rate times their chance. Switching and fusion count only
candidates whose event changes the soup; binding also counts pairs of sides on one complex, drawn as null events
(exact under thinning). Conditions: temperature $T$, volume $V$, mobility exponent $\alpha$, and a contact's enthalpy $H$
and entropy $S$; a contact's free energy is $G = \max(H - TS, 0)$, so it never holds at or above $T_0 = H/S$, and
$f = e^{G/T} - 1$ is the Mayer weight of one contact. With $H = 1$, $S = 0$ (the default), $G = 1$. The contact
dynamics read $H$, $S$ and $T$ only through $G/T$ (tested: a contact with entropy replays the plain contact at the same
$G/T$); fusion reads $T$ directly, $A e^{-E/T}$.

**Mobility.** A complex of $n$ cells moves $D = n^{-\alpha/2}$ times a sweep: 1 for a monomer, less for bigger ones. A pair
of sides meets at $(D_A + D_B)/V$: two monomers' rate, `side_meeting` $= 2/V$, times the pair's `mean_mobility`
$= (D_A + D_B)/2$. Meetings and departures are both thinned by the mean mobility, so their ratio, and the equilibrium, do
not depend on $\alpha$.

| event | soup method | candidates (the list) | rate per candidate | what changes |
|---|---|---|---|---|
| binding | `bind(side, side)` | pairs of exposed sides whose bind labels hold (`exposed_by_label`) | $\frac{2}{V}\left(1 - e^{-G/T}\right)$, kept with the mean mobility | the smaller lands on the larger if it fits; the met edge on; seam buried; new contacts and bondable pairs listed |
| switch on | `switch_on(edge)` | off-edges | $1 - e^{-G/T}$ | one edge on |
| switch off | `switch_off(edge)`, then `part(body, piece)` | on-edges | $e^{-G/T}$ | one edge off; if nothing else holds the piece, it leaves with the mean mobility of piece and rest: break exposed, crossing contacts unlisted; otherwise the edge switches back on |
| fusion | `fuse(cell, cell)` | touching unbonded cells whose fuse labels bond at a finite barrier (`bondable`) | $A e^{-E_\mathrm{lowest}/T}$, kept with $e^{-(E - E_\mathrm{lowest})/T}$ | one bond; a join drops the contacts between the two molecules; both cells react |

**What $V$ means, and where $2/V$ comes from.** $V$ is the number of places a complex can be in the tank, counting each of
its four turns as a different place, so a tank of 500 squares has $V = 2000$. Pick one side on each of two complexes:
there is exactly one way to put one next to the other so those two sides touch, whatever their shapes. Each time one
of them moves (once a sweep for a monomer), it lands in that spot with chance about $1/V$, so two monomers' sides meet
$2/V$ times a sweep. The exact number of free places depends on both shapes; in a dilute tank they are all $V$ to within a
fraction of a percent, so one number serves every pair. If a complex lands overlapping its partner, or with a refusing
side against it, the fit check turns it away.

**Binding counts pairs of sides.** Every pair of exposed holding sides meets at the same rate, so a place of one
complex against another that lines up $n$ holding pairs is reached through any one of them: it is entered $n$ times as
often as a place with one, landing with the drawn edge on and the others off. This is the counting the other events
use: fusion has one candidate per bondable pair, and a place is left only when the last of its edges switches off.
Detailed balance holds place by place: each non-empty set $S$ of a place's switched-on edges weighs $\frac{2}{V} f^{\lvert S \rvert}$, so the place weighs

$$\frac{2}{V}\left[(1 + f)^n - 1\right] = \frac{2}{V}\left(e^{nG/T} - 1\right),$$

whatever the mobility.

**Binding's rate and draw.** The label pairs are listed in both orders ((a, a) once), so $W = \sum N_a N_b$ over the holding pairs
counts each unordered pair of sides twice; the rate is $\frac{2}{V}\left(1 - e^{-G/T}\right)\frac{W}{2}$. A draw picks an ordered
label pair by its weight, then one side from each list; two sides of one complex (or one side twice) are a meeting in
which nothing happens. A pair on two complexes is kept with their mean mobility; otherwise it is a miss. Material is
conserved: fusion turns contacts into a bond, release turns one complex into two.

## 4. Frames and poses

Directions are numbered clockwise, so turning is adding: UP 0, RIGHT 1, DOWN 2, LEFT 3. Points and steps are
`Vector(x, y)`, with `+`, `-` and `turned(quarter_turns)`. A `Pose(facing, position)` is a transform, as in a game
engine: it places a child in its parent, turned to `facing` and sitting at `position`; `pose.forward` is the unit vector
it faces. Vectors and poses are immutable values.

| operation | meaning |
|---|---|
| `pose.to_parent(point)` | a position in the child's frame, in the parent's |
| `parent.compose(child)` | the child's pose in the grandparent's frame (world = parent x local) |
| `placement(target, mover)` | sides are poses (a cell's position, turned to its facing); the goal is one unit step out along the target's facing, turned round; $\mathrm{placement} \circ \mathrm{mover} = \mathrm{goal}$, so $\mathrm{placement} = \mathrm{goal} \circ \mathrm{mover}^{-1}$ |
| `IDENTITY` | unturned at the origin: a fresh monomer |

Reading a side: the complex caches each cell's net pose (its molecule's pose composed with its own), written only when
cells move. A cell with facing `f` shows its own side `d` towards `d + f`, so the side facing `direction` is its own
side `direction - f` (mod 4): `cell.bind_label(direction, cell_pose)` returns that side's bind label by indexing. Only
`lattice.py` adds or subtracts turns: `pose.to_parent_direction(own side)` and `pose.to_local_direction(direction)`,
`compose`, `inverse`, `opposite`; the four directions are `DIRECTIONS`.

One rule for both absorbing events: **the larger side keeps its frame; the smaller side arrives "from afar".**
`placement` is computed from the two sides that meet, and every child of the smaller side is re-posed by it.

| event | mover | children re-posed | the two sides |
|---|---|---|---|
| binding | the smaller complex | its molecules, into the larger complex | the drawn pair |
| fusion | the smaller molecule | its cells, into the larger molecule | the two cells being bonded |
| parting | the piece that leaves | nothing: the new complex keeps the old frame | (none) |

"Larger keeps its frame" is union by size. Molecules only merge, so each cell is re-posed in its molecule at most
$O(\log n)$ times over a run; complexes also part and bind again, so binding's cost is per event: the smaller complex's
cells.

**Standard names.** A pose is a rigid motion: an element of $SE(2)$, here its lattice subgroup (quarter turns, whole
steps, no reflections), so shapes are one-sided polyominoes. Robotics calls it a pose, game engines a Transform,
physics libraries an isometry. `compose` is the product $(R_1, t_1)(R_2, t_2) = (R_1 R_2,\ R_1 t_2 + t_1)$ and `inverse` is
$(R^{-1}, -R^{-1} t)$. The frame tree is a scene graph, and the complex's `cell_pose` is its cached world transform.

**Poses are vectors that can turn.** A pose is a move of the plane: turn to `facing` about the origin, then move to
`position`. With shifts only, pose algebra is vector algebra:

| | vectors (shifts only) | poses (shift and turn) |
|---|---|---|
| combine | `a + b` | `A.compose(B)`: do B's move, then A's |
| undo | `-a` | the inverse of A: the move that undoes it |
| B seen from A | `SB - SA` | A undone, then B: subtract the turns; subtract the shifts, then turn the difference back by A's turn |

Example: A at `Pose(2, (4, 4))` (upside down), B at `Pose(1, (3, 4))`. The shift difference (-1, 0) is one step left
in the complex, which is A's own right, (1, 0); the turn difference is 1 - 2 = 3 (mod 4). B seen from A is
`Pose(3, (1, 0))`. Fusion uses exactly this: the smaller molecule's cells re-written from the larger molecule's origin
and facing, with nothing moving in the complex.

## 5. Contacts, switches and fusion

Bonds and contact edges are named by cell ids, (id, id) with the lower first, never by positions, so re-posing never
rewrites an edge. The complex keeps its contact edges in two sets, `switched_on` and `switched_off` (each edge in
exactly one), and `link_count[(molecule a, molecule b)]`, the switched-on edges between two molecules.

**The fit check** (`Complex.fits`, on the larger complex, read only): the landing is refused if any incoming cell would
sit on a filled site, or any of its sides would face a cell whose bind label the chemistry refuses. A refused landing
is a meeting in which nothing sticks.

**Binding** (`Complex.absorbed`, after the fit check): carry over the other complex's edges and link counts, then check
each incoming cell's four sides against whatever now sits across them. A pair whose bind labels hold becomes a contact
edge, switched off; a neutral pair merely touches. The binding event then switches the met edge on: its rate already
included the on-chance $1 - e^{-G/T}$.

**Switching.** The switches are Fortuin-Kasteleyn bookkeeping of a seam's weight $e^{sG/T}$; single-edge updates are
Sweeny's algorithm. Switching moves one edge between the two sets and changes one link count: O(1). A complex splits
only when a count reaches 0; then a search from both ends of the edge (a bidirectional search over the molecules'
`linked` adjacency, always growing the side with fewer cells reached; cf. Elçi & Weigel's interleaved search) either
meets (still one piece) or runs dry on one side (that side is the loose piece). `SwitchOff` rolls the mean mobility of
piece and rest, and `part` releases it (section 6).

**Release** (`Complex.release`): the piece's internal on-edges are read first; the piece is forgotten from the old
complex (its cells and every edge touching them; the crossing edges, all off, simply cease to be contacts); the new
complex is built in the same frame and the noted on-edges are replayed with `switch_on`. Physically, the release is the
parting: two independent bodies in the well-mixed tank.

**Fusion** (`Complex.fuse`): a bond forms inside one complex, and nothing moves. If both cells are in one molecule, a
ring closes: one new bond. Otherwise the larger molecule keeps its frame and absorbs the smaller: the contact edges
between the two are dropped, the smaller's links are handed to the larger, its cells are re-posed into the larger's
frame (section 4), re-owned and bonded. Cell positions and the occupancy map are untouched.

**Fusion barriers.** Reactivity belongs to a site, and reacting changes a unit's chemistry, so each fuse side of a cell
has a barrier $E$ before its cell first fuses and one after (the first-shell substitution effect; Gordon & Scantlebury
1964). A touching pair fuses across the lower of its two facing sites', $\min(E_1, E_2)$: one reactive partner is
enough (a modelling choice). A cell's barriers are species data, an (initial, post-fusion) pair per fuse side in
`CellChemistry.barriers`; the cell starts at the initial values (`Cell.fusion_barriers`, its only changing state). After
a fusion both partners `apply_substitution_effect()`: every fuse side takes its post-fusion barrier.
- **Equal pairs** are Flory's equal reactivity and 1.0's uniform $E_a$: the default.
- **$(\infty, E_a)$** is a dormant site that a fusion on its cell activates. Inert tiles plus an initiator whose site
  starts active then grow chains only from the initiator: one chemistry the rule allows, not a rule of its own.
- **Scope:** a site distinguishes only "its cell has never fused" from "has fused". The textbook general form lets
  reactivity depend on how many of the unit's sites have fused; the two agree for cells with two fuse sides.

A pair at an infinite barrier is never listed (`Soup.can_fuse`); after a fusion,
`Soup.relist_fusions` lists the partners' pairs that can now fuse and drops those that can't, leaving listed pairs in
place.

**Fusion's draw is thinned.** Every listed pair tries at the easiest fusion's rate, $A e^{-E_\mathrm{lowest}/T}$, with
$E_\mathrm{lowest}$ given to `Fusion`; a drawn pair reads its barrier now and is kept with $e^{-(E - E_\mathrm{lowest})/T}$,
else the try is `missed`. A chance of exactly 1 draws nothing, so a run whose barriers all equal $E_\mathrm{lowest}$
keeps 1.0's stream. Tries are wasted only when barriers in one tank differ by much more than $T$.

**Choosing the ceiling.** `lowest_barrier` must be the lowest barrier that can *ever* occur in the run: the minimum
over every species' initial and post-fusion values, which are all known before the first event. Barriers only ever
move between those values, so the ceiling never changes; setting it lower than needed is exact but wastes tries. Two
traps, neither checked until the pair is drawn:
- **A barrier below the ceiling** raises `ValueError` when that pair is drawn. By then the clock has been drawing
  waiting times from too low a rate, so it is a setup error, not something to adapt to.
- **Rounding.** A barrier that should equal the ceiling but was computed differently (0.1 + 0.2 against 0.3) gives a
  keep chance just under 1, which draws a random number and silently breaks bit-identity with a run whose barriers
  match exactly. Write barriers and the ceiling as the same literals.

## 6. Leaving and landing: 2.5D

**The rule.** A side is exposed when the site across it is empty, inside a hole or outside: every empty site is
reachable from above. Physical reading: flat molecules adsorbed on a surface, exchanging with the solution over it;
they can lift out of a hole or land in one. Assumption: the two faces differ (one face binds the surface, or the
molecule is tethered), so a molecule always lands the same face down and its mirror image never appears.

This is the standard tile-assembly convention: the two-handed model (2HAM; Cannon et al. 2012, arXiv:1201.1650) joins
assemblies that fit without overlap, with no path required, and planarity is an extra restriction when wanted (Fu,
Patitz, Schweller and Sheline 2011, arXiv:1104.2809). Host-guest networks on surfaces likewise take guests into their
pores from above (Theobald et al. 2003, Nature 424, 1029).

**What follows.** Binding draws pairs of exposed sides, so a piece may land in a hole (the fit check still applies).
A loose piece that moves away leaves the way it could have come. Leaving and landing use the same exposed sides, so
detailed balance holds pose by pose. A complex's link graph is connected after every event.

**Exposed sides.** An exposed side is `(cell id, own side, label)`: a labelled side facing an empty site, named by
what is fixed to the cell, so moving or turning a complex never renames it. Inert sides never bind and are never
listed. The soup keeps one indexed list per bind label; the complex stores nothing and reports changes. Only the seam
changes: binding covers the labelled sides on both halves of its new seam, release exposes both halves of the old one,
switching and fusion change nothing. `soup.seam_touches(body, molecules)` gives the touching cells where some of a
complex's molecules press against the rest and `soup.touch_sides(body, touches)` their labelled sides; binding buries
them right after absorbing, leaving exposes them right before release. A complex entering or leaving the tank:
`soup.exposed_sides(body)`.

## 7. The clock and determinism

Gillespie's direct method: every candidate event has its own exponential stopwatch, and the first to ring happens. The
earliest rings after an exponential wait at the total rate, and each kind wins with chance its rate over the total
(`Rng.pick`); within a kind every candidate has the same rate, so one is drawn uniformly from its list. After each
event the rates are read again. One unit of time is one sweep.

    while time < duration:
        rates = each mechanism's total rate;  time += exponential wait at sum(rates)
        kind = spin the wheel by rates;  candidate = uniform from that kind's list;  apply the event

**Determinism.** A run is fixed by its seed on every machine and Python version:
1. nothing random depends on set order: every draw is from an indexed list in a history-determined order;
2. every random number comes from polysoup's own SplitMix64 (`Rng`), never Python's `random`;
3. float sums that steer a draw (the clock's total, the wheel's weights) are exactly rounded (`math.fsum`).
A golden run's fingerprint is checked in the test suite. The same rules let a compiled port reproduce the reference
run event for event.

## 8. Open tanks: the chemostat

`chemostat.py` keeps a tank open. Once a sweep, after the clock, each complex leaves whole with chance $D$, then each
species flows in, a Poisson number with mean $D\,N_\mathrm{in}$. Its ledger keeps cells and fuel: a cell arrives with one
activated group per fuse side, a bond spends two, washing carries the unspent ones away. Checked: an unreacting feed
settles to $\mathrm{Poisson}(N_\mathrm{in})$ (mean and variance); in a reacting tank, cells fed = washed + held and groups fed = 2 x bonds
made + washed + held after every sweep.

## 9. Code, costs and checks

| file | contents |
|---|---|
| `lattice.py` | `Direction`, `Vector`, `STEP`; `opposite`, `across`; `Pose`, `IDENTITY`, `placement` |
| `chemistry.py` | `Label`, `Sides`; `Chemistry` |
| `entities/cell.py` | `CellId`; `CellChemistry` (bind, fuse, barriers: fixed); `Cell` (id, chemistry, `fusion_barriers`; `apply_substitution_effect`); `Side` (cell id, own side, label) |
| `entities/frame.py` | `Frame[Child, Kind]`: children with poses; `absorb` (template method) and the `absorbed` hook; `ordered_pair` |
| `entities/molecule.py` | `MoleculeId`, `Bond`; `Molecule(Frame[Cell, Molecule])` |
| `entities/complex.py` | `Edge`, `Touch`; `Complex(Frame[Molecule, Complex])`: net poses, occupancy, contact edges, link counts; `touch_fusion_barrier`, `edge_touch` |
| `soup.py` | `Soup`: complexes, the catalogue `exposed_by_label` and the draw lists `off_edges`, `on_edges`, `bondable`; the events `bind`, `switch_on`, `switch_off` and `part`, `fuse`; `enter`, `leave`; touches and exposed sides |
| `mechanisms.py` | `Conditions` (T, V, alpha, H, S, A; `contact_free_energy`, the chances they give, `fusion_chance`, `mobility`, `side_meeting`, `mean_mobility`); `Binding`, `SwitchOn`, `SwitchOff`, `Fusion`, each a `rate` and an `attempt` |
| `clock.py` | `Clock`: Gillespie's direct method, `rates`, `fire`, `run` |
| `rng.py` | `Rng`: SplitMix64; `uniform`, `below`, `exponential`, `pick` (the wheel), `poisson` |
| `chemostat.py` | `Species` (name, `CellChemistry`, supply $N_\mathrm{in}$); `Chemostat`: `flow` = `wash_out` then `feed_in`, and the ledger |
| `indexed_set.py` | `IndexedSet`: add, remove (swap with the last) and pick by position, all O(1) |
| `benchmarks/` | `exact` (enumeration), `closed_tank`, `compare` (shares, mass action), `chains`, `aggregation`; each docstring gives its command |
| `tests/` | the pytest suite; invariants `check_complex`, `check_connected`, `check_indexed_set`, `check_soup` (each kept structure equals a rebuild); `test_golden.py`, one fixed run's fingerprint |

**Costs.**

| operation | cost | why |
|---|---|---|
| `Pose.to_parent`, `compose`, `inverse`; `Cell.bind_label` | O(1) | a turn and a shift; a side is an index |
| `Complex.cell_bind_label`, `cell_at`, `cell_position`, `cell_neighbours` | O(1) | cached cell pose; occupancy map |
| `Frame.absorb` (binding, fusion) | O(children of the smaller frame) | only the mover is re-posed (union by size) |
| `Complex.fits`, `Complex.absorbed` | O(cells of the smaller complex) | each incoming cell's site and four sides |
| `IndexedSet.add`, `remove`, `at` | O(1) | a list for positions, a dict for each item's position |
| `Complex.switch_on` | O(1) | one set move, one counter |
| `Complex.switch_off` | O(1); when a link count reaches 0, O(molecules + links reached) | the search walks molecules and links, never cells, and stops at the lighter side if it splits |
| `Complex.release` | O(cells of the piece) | forget the piece here; rebuild it there |
| `Complex.fuse` | O(1) for a ring; O(cells of the smaller molecule) for a join | its cells' sides for the seam, its links |
| one event's draw | O(1), plus O(holding label pairs) for binding's wheel | `IndexedSet.at`; a short wheel |

The cost per event stays flat as clumps grow: in pure Python, a closed tank of sticky monomers at T 0.5 runs at about
83,000-104,000 events per second for 100 to 1,000 cells with clumps of up to about 900 cells.

**Names.** A lookup is named `<subject>_<what>`, so typing the subject lists everything about it:

| I want | call | gives |
|---|---|---|
| the cell on a site | `complex.cell_at(position)` | cell id, or None if empty |
| where a cell sits | `complex.cell_position(cell_id)` | `Vector` |
| a direction between a pose's frame and its parent's | `pose.to_parent_direction(d)`, `pose.to_local_direction(d)` | direction |
| the cells around a cell | `complex.cell_neighbours(cell_id)` | [(direction, cell id)] |
| the site next door, the way back | `across(position, direction)`, `opposite(direction)` | `Vector`, direction |
| a cell's molecule, its pose, the object | `complex.cell_molecule[cell_id]`, `complex.cell_pose[cell_id]`, `complex.cell(cell_id)` | id, `Pose`, `Cell` |
| a side's bind label | `complex.cell_bind_label(cell_id, direction)` | label |
| a child and its pose (any frame) | `frame.child(child_id)`, `frame.child_pose(child_id)` | child, `Pose` |
| which molecules an edge joins; a molecule's neighbours | `complex.edge_molecules(edge)`, `complex.linked[molecule_id]` | pair, set |
| a cell's side as the soup names it; as a pose | `complex.cell_side(cell_id, direction)`, `complex.side_pose(side)` | `Side`, `Pose` |
| every exposed labelled side | `soup.exposed_sides(body)` | [Side] |

Design patterns: composite (`Frame`), template method (`absorb` / `absorbed`), the self-type parameter (`Kind`: a
molecule absorbs molecules and a complex complexes, checked statically), value objects (`Vector`, `Pose`, `Cell`),
dependency injection (`Chemistry`). No type-check suppressions.

**Checks.** From `python/`: `uv run --extra dev python -m polysoup.tests` runs ruff lint and format, strict pyright on
the source and the pytest suite, and exits non-zero on the first failure.

**Validation.** In the suite, at $\alpha = 0$ and $1$: two monomers with every side sticky spend bound/free time $= 32 f / V$ (16 side pairs meeting at $2/V$); two dominoes spend

$$\frac{2}{V}\left[28 f + 4\left((1 + f)^2 - 1\right)\right]$$

(32 places, 4 flush with two contacts); and two dominoes meet at $\alpha = 1$ at $36 \times$ `side_meeting` $\times$ `mean_mobility(2, 2)` $\times$ the on-chance. Half of
binding's draws pair two sides of one monomer, so these also check that null events are exact. A random soup is
checked after every event, with every kept structure rebuilt and compared. The benchmarks compare closed tanks with
exact enumeration (complexes of up to 6 cells, where no hole can form; T 0.5 and 0.4; several chemistries; 32-64
seeds): 107 of 113 interval tests fall inside on a first pass (about 6 misses are expected at 95%), and every miss
falls inside on fresh seeds; shares and absolute mass action match to within 0.2% up to 4 cells and 1% at 5-6. Two
chains, coloured faces and aggregation (the tree law, to 0.5% up to $\tau = 0.2$) also agree.

## 10. Running a simulation

A soup holds complexes; a clock holds the four mechanisms and the conditions; a seed fixes the run.
`examples/sticky_monomers.py` is a complete example, and `examples/arrows.py` shows chemistry steering geometry:
monomers whose codes only fit when a neighbour is turned a quarter assemble into a crystal of pinwheels, drawn with an
arrow per cell. The first example:

```python
from polysoup.chemistry import Chemistry
from polysoup.clock import Clock
from polysoup.entities.cell import Cell, CellChemistry
from polysoup.entities.complex import Complex
from polysoup.entities.molecule import Molecule
from polysoup.mechanisms import Binding, Conditions, Fusion, SwitchOff, SwitchOn
from polysoup.rng import Rng
from polysoup.soup import Soup

chemistry = Chemistry(hold=[(0, 0)], bond=[(0, 0)])       # label 0 sticks to and bonds with label 0
FUSION_BARRIERS = ((2.0, 2.0),) * 4  # each side's fusion barrier, before and after fusing
soup = Soup()
for cell_id in range(1, 101):                              # sides listed UP, RIGHT, DOWN, LEFT
    cell = Cell(cell_id, CellChemistry((0, 0, 0, 0), (0, 0, 0, 0), FUSION_BARRIERS))
    soup.enter(Complex(Molecule(cell), chemistry))

conditions = Conditions(temperature=0.5, volume=2000, alpha=1.0)
clock = Clock([Binding(chemistry), SwitchOn(), SwitchOff(), Fusion(lowest_barrier=2.0)], conditions)
tally = clock.run(soup, Rng(1), duration=50.0)               # events by outcome
```

A protocol is a loop around `clock.run`: change `clock.conditions` for a temperature cycle (a cold phase, then a short
hot melt), top up monomers with `soup.enter` or a `Chemostat`, and read the tank between phases from
`soup.complexes`. Multi-cell molecules are built by absorbing molecules and bonding their cells (`Molecule.absorb`,
`Molecule.bond`), as the tests' fixtures show.
