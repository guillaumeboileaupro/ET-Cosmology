# ET-Cosmology - Development guide

## Scope

Einstein Telescope adapters for detector-independent cosmological stochastic backgrounds.

## Ownership and interface boundaries

Own ET cosmological background observations and forecast inputs. Physical spectra and instrument properties are supplied via documented interfaces.

## Working on this repository

- Keep domain responsibilities and interface contracts explicit.
- Maintain documented units, parameter conventions, error handling and validation fixtures.
- Add tests for changed behavior and boundary conditions.
- For numerical changes, record reference comparisons and tolerances.
- For optimization changes, compare elapsed time, peak memory and numerical agreement.
- Keep dependency releases and contracts compatible with their documented versions.

## Development sequence

1. Select a task and checkpoint in [TODO.md](TODO.md); read its acceptance criteria in [DEV_PLAN.md](DEV_PLAN.md).
2. Define input/output contracts, units, supported domain, failure states and the smallest independent fixture before implementing behavior.
3. Keep optional backends independently installable. Compare scientifically meaningful outputs using an independently justified tolerance; record runtime and peak memory for performance changes.
4. Extend tests for normal, boundary and invalid cases. Distinguish contract fixtures from physical reference results. Update the matching task only when evidence exists.

## Domain priorities

- ETC-02.1: Define overlap and spectral normalization.
- ETC-03.1: Build correlated-noise background mixtures.
- ETC-04.1: Validate stochastic sensitivity diagnostics.
- ETC-05.1: Expose model comparison inputs.

## Checks

```bash
python3 scripts/check_specification.py
```

See [requirements](SPECIFICATIONS.md), [architecture](ARCHITECTURE.md) and [validation](docs/VALIDATION.md).
