# ET-Cosmology - Development plan

## 1. ETC-01 - Define background observation contracts

Specify detector projections, spectral conventions, channel responses and noise assumptions.

**Deliverable:** implementation, documented interface, reproducible tests and validation evidence for this capability.

**Completion:** unit and integration checks pass; any applicable numerical accuracy and resource measurements are recorded.

## 2. ETC-02 - Implement reference projections

Integrate validated cosmological spectra with ET detector response and network conventions.

**Deliverable:** implementation, documented interface, reproducible tests and validation evidence for this capability.

**Completion:** unit and integration checks pass; any applicable numerical accuracy and resource measurements are recorded.

## 3. ETC-03 - Generate controlled simulation fixtures

Construct reproducible signal and noise scenarios with explicit physical parameter sets.

**Deliverable:** implementation, documented interface, reproducible tests and validation evidence for this capability.

**Completion:** unit and integration checks pass; any applicable numerical accuracy and resource measurements are recorded.

## 4. ETC-04 - Validate projected spectra

Check normalizations, units, reference comparisons, covariance consistency and limits.

**Deliverable:** implementation, documented interface, reproducible tests and validation evidence for this capability.

**Completion:** unit and integration checks pass; any applicable numerical accuracy and resource measurements are recorded.

## 5. ETC-05 - Deliver analysis adapters

Provide independent CLI and notebook workflows for configuring and inspecting observations.

**Deliverable:** implementation, documented interface, reproducible tests and validation evidence for this capability.

**Completion:** unit and integration checks pass; any applicable numerical accuracy and resource measurements are recorded.

## Release sequence

1. Qualify the initial interface and independent synthetic fixtures.
2. Implement the domain-specific functionality and compare against documented references.
3. Integrate compatible dependency releases with contract tests.
4. Qualify Linux distribution artifacts and document limitations.

## Implementation sequence and acceptance

Own ET cosmological background observations and forecast inputs. Physical spectra and instrument properties are supplied via documented interfaces.

Start with contracts and independently runnable synthetic fixtures. Implement model families in isolation; integrate only compatible interfaces. Run scientific reference comparisons separately from software checks.

| Checkpoint | Parent | Work | Acceptance evidence |
| --- | --- | --- | --- |
| ETC-02.1 | ETC-02 | Define overlap and spectral normalization | Test detector orientation and separation dependence, aligned/co-located limits and sign handling; document the applicable approximation. |
| ETC-03.1 | ETC-03 | Build correlated-noise background mixtures | Generate disjoint signal/noise cases and mixtures with explicit CSD phase, noise model and projection metadata. |
| ETC-04.1 | ETC-04 | Validate stochastic sensitivity diagnostics | Compare spectral uncertainty and power-law-integrated sensitivity under stated integration and covariance assumptions; separate detector response and physical energy density. |
| ETC-05.1 | ETC-05 | Expose model comparison inputs | Support qualified cosmological spectra and compatible source foregrounds without bundling an estimator. Report frequency-domain and model limitations. |

Record the exact test command, input/model versions, expected quantities and tolerance rationale in the validation documentation. Mark a checkpoint complete only when its required evidence exists.

## Next cross-repository qualification gate

Execute the new domain-specific milestones listed in TODO.md in their
declared dependency order. Require numerical reference comparisons,
explicit observation/calibration/geometry metadata, and independent
simulation realizations before closing a parent milestone. Do not
treat the deterministic harmonic or illustrative correlated-noise
pilot as a qualified broadband astrophysical dataset.

## Native production gate

Rust-first production on Linux; independent C++20 scientific and CUDA/ROCm backends where justified. Python is a reference, notebook/CLI interface or framework-specific adapter, not the sole production engine. PyO3 binds Rust and pybind11 binds C++; common versioned data contracts, parallel CPU and distributed Slurm/HTCondor task design are required from the start. No unconditional CUDA dependency or silent backend fallback.

Consume GW-Cosmology and ET-Instrument native model/response contracts; implement bounded Rust composition and validation of full network covariance without duplicating equations.

1. Inventory validated reference kernels and boundary contracts.
2. Implement independent Rust production libraries and C++ scientific/GPU kernels by demonstrated need; expose safe PyO3/pybind11 adapters.
3. Compare against Python/reference physics using versioned constants, data, seeds and tolerances.
4. Measure parallel scaling, memory, deterministic CPU behavior and supported GPU/HPC execution through GW-Compute; preserve Linux-only qualification.

Python-only implementation is not production completion.

### ETC-02.2a: native finite-arm signal projection acceptance

- Use the exact same pinned Rust response and cosmological spectral
  equations owned by ET-Instrument and GW-Cosmology, respectively.
  The native adapter multiplies total one-sided strain PSD by the
  dimensionless physical response; never use the normalized overlap
  as a power transfer. Use explicit positive-frequency H0/Omega and
  reject axis, frame, budget or basis mismatches.
- Return the Omega and total strain grid, dimensionless response
  and GW-Core complex strain spectral matrix with model and geometry/sky
  identities. Zero Omega yields exactly zero detector CSD.
- Independently check the historic ideal equilateral triangle
  long-wavelength normalization, unequal-arm/separated geometry
  path-integral reference, native phase-transition spectrum against
  GW-Cosmology Python scalar reference, and direct null power.
- Compare 1/4-worker output and report bounded 128-frequency, 24x48
  quadrature pilot errors and process memory. Signal-only covariance
  is not an empirically estimated PSD, noise mixture or a forecast.

### ETC-03.2a.1: independent full and finite-window observation

- Use the common GW-Core IndependentSkySampler with total strain PSD from
  pinned native GW-Cosmology projection and explicit ordered sky fractions.
  Signal namespace (1, component_id) is disjoint from subsequent noise
  namespaces; realization/node streams are separately identified.
- Require the source projection frequency axis to be an exact subset of
  the positive interior latent rFFT grid (no resampling, zero DC/even
  Nyquist, odd highest bin supported). Verify physical strain/geometry/
  sky identity and native C=S_h R. Contract actual independent coefficients
  with the pinned Rust ET frozen transfer, never factor the projected CSD.
- Select a supported contiguous same-rate observation crop and compare
  independent ensemble empirical periodograms to the common exact
  finite-window expectation including both frequency signs. Retain window
  and crop provenance, compare Parseval, direct independent photon-path
  reference, zero signal and worker identity.
- Pilot: 256 independent latent realizations, 4096 samples at 4096 Hz,
  8-1500 Hz active band, 6x12 bounded quadrature, paired 1536-sample crop.
  Score full complex errors normalized by per-channel auto power. Record
  empirical sampling uncertainty, cache/latent bytes, RSS, and timing.
  No effective independent count for cropped bins or measured site claim.
