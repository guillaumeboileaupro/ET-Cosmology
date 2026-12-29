# ET-Cosmology - Architecture

## Responsibilities

Einstein Telescope adapters for detector-independent cosmological stochastic backgrounds.

ET-projected cosmological spectra and simulated observation contracts.

## Component boundary

Own ET cosmological background observations and forecast inputs. Physical spectra and instrument properties are supplied via documented interfaces.

The scientific or technical implementation owns its domain contracts and exposes tested interfaces. Data formats may vary by workload but shared schema versions, units, axes and provenance remain explicit. Native implementations use stable data interfaces and are independently validated. Release dependencies are versioned only when compatible artifacts exist; the initial integration contracts do not imply that dependencies have already been released.

## Dependencies

| Repository | Integration role |
| --- | --- |
| [GW-Core](https://github.com/guillaumeboileaupro/GW-Core) | Planned required integration dependency |
| [GW-Cosmology](https://github.com/guillaumeboileaupro/GW-Cosmology) | Planned required integration dependency |
| [ET-Instrument](https://github.com/guillaumeboileaupro/ET-Instrument) | Planned required integration dependency |

```mermaid
flowchart TD
  USER[User workflow] --> API[Public or local interface]
  API --> IMPL[ET-Cosmology implementation]
  IMPL --> OUT[ET-Cosmology results and diagnostics]
  IMPL --> DEP0[GW-Core]
  IMPL --> DEP1[GW-Cosmology]
  IMPL --> DEP2[ET-Instrument]

```

## Execution

Rust-first production on Linux; independent C++20 scientific and CUDA/ROCm backends where justified. Python is a reference, notebook/CLI interface or framework-specific adapter, not the sole production engine. PyO3 binds Rust and pybind11 binds C++; common versioned data contracts, parallel CPU and distributed Slurm/HTCondor task design are required from the start. No unconditional CUDA dependency or silent backend fallback.

Consume GW-Cosmology and ET-Instrument native model/response contracts; implement bounded Rust composition and validation of full network covariance without duplicating equations.

## Versioning

- Independent semantic-versioned releases.
- Version constraints and schema compatibility tests before adding runtime dependencies.
- Native bindings are optional until their platform builds and numerical checks pass.
- No circular dependency between implementation packages.


## Shared physical constants

Consume [GW-Constants](https://github.com/guillaumeboileaupro/GW-Constants) at a pinned compatible catalog version when physical or detector reference values are needed. Do not introduce local duplicates. Keep explicit model parameters, actual orbits, and historical reproduction fixtures distinct from the universal catalog.

## Owned projection boundary

The native `et-cosmology-kernels` crate composes the pinned
`gw-cosmology-kernels` source spectrum with the pinned
`et-instrument-kernels` isotropic geometric response. It owns only the
physical multiplication C=S_h R, input/admission checks and bounded result
records. It does not duplicate any cosmological model or detector equation.
The PyO3 extension releases the GIL, returns packed little-endian binary64
records, and Python exposes a frame- and geometry-identified response and
GW-Core SpectralMatrix in strain. No optical model, noise calibration or
likelihood is introduced by this adapter.

## Owned calibrated mixture boundary

`MixedObservation` owns the observation and model identity contract,
not the detector noise calibration or estimator. It consumes caller
supplied strain ASD modes and independent detector PSD on the exact
source interior FFT subset; basis rotation precedes the native Rust
noise covariance and Fourier contraction. Root namespaces (1, component)
and (2, component, realization, population) distinguish sky and noise.
The Rust bindings use checked packed binary64 inputs and bounded result
buffers; the Python adapter uses compiled NumPy RNG and FFT operations.
ET-Classical and ET-ML may consume separately retained components and
the shared calibrated mixed observation. Cropped frequency bins must
not be admitted as independent proper-complex likelihood samples.
