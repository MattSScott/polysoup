# polysoup 1.0

A deterministic kinetic simulator of flat lattice molecules: rigid polyominoes that meet in a well-mixed tank, stick
along matching sides, let go, and bond into larger molecules.

- **Two channels.** Contacts are reversible and obey detailed balance: each side pair holds, stays neutral or refuses,
  by declared chemistry tables, and contacts switch on and off at Boltzmann odds. Bonds form one way, over an Arrhenius
  barrier.
- **Declared drives.** Anything that keeps the system out of equilibrium (a temperature cycle, a monomer supply, an
  outflow) is stated as a drive, not hidden in the rules.
- **Size-dependent mobility.** A complex of n cells moves n^(-1/2) times as often as a monomer (Stokes-Einstein).
- **Deterministic.** Every random draw comes from the engine's own SplitMix64, sums that steer a draw are exactly
  rounded, and nothing depends on set order; a golden run's fingerprint is checked in CI.

The model, its events and rates, the algorithms and the validation are described in [MANUAL.md](MANUAL.md); a
first run is in [examples/](examples/): `sticky_monomers.py` (clumping and fusion) and `arrows.py`, where monomers
whose codes only fit when turned a quarter build a crystal of pinwheels:

```
  ← ↓ ← ↓ ← ↓ ← ↓ ←
  ↑ → ↑ → ↑ → ↑ → ↑
      ← ↓ ← ↓ ← ↓ ←
        → ↑ → ↑ → ↑ → ↑
          ← ↓ ← ↓ ← ↓ ← ↓ ←
        → ↑ → ↑ → ↑ → ↑ → ↑
```

## Install and check

Python 3.13, no runtime dependencies. With [uv](https://docs.astral.sh/uv/):

```bash
cd python
uv run --extra dev python -m polysoup.tests    # lint, format, strict types and the test suite
```

## Background

polysoup was designed by Matthew Scott (architecture, algorithms and model) and written by Matthew Scott and Claude
(Anthropic) together, roughly half of the core code each. It was developed alongside research at the
[Artificial Life Institute](https://github.com/alife-institute) on how shape and surface chemistry govern self-assembly
and templated copying; the experiments built on polysoup live in the institute's research repository.

## Citing

See [CITATION.cff](CITATION.cff). MIT licensed ([LICENSE](LICENSE)).
