# Notebook interface

This page lists the ET-Cosmology interfaces that scientific notebooks can use, the evidence available for them and what remains unqualified. Notebooks call these functions; they do not reimplement them.

## Installation

ET-Cosmology has no published release. Pin a full commit SHA and record it with the notebook output:

```bash
git clone https://github.com/guillaumeboileaupro/ET-Cosmology.git && cd ET-Cosmology
git checkout <commit>
python -m pip install -r requirements-test.txt . ./native/python
```

This installs the pinned GW-Core, GW-Cosmology and ET-Instrument commits and builds two Rust extensions, so a Rust toolchain is required. Projection and mixture have no Python fallback.

## Reproducible evidence

```bash
python -m et_cosmology.observation_evidence results/et-cosmology --seed 20270101
```

The command creates a new directory, prints the evidence and exits with status 1 if a check fails. It needs no network, about two seconds and 50 MB of memory.

| File | Content |
| --- | --- |
| `evidence.json` | Configuration, seed, software versions, mixture manifest, check values with limits, file digests; schema `et-cosmology/observation-evidence/1` |
| `spectra.npz` | `frequency_hz`, `omega`, `total_strain_psd`; `physical_response`; `detector_response` and `normalized_overlap` for ET1, ET2, ET3; `sgwb_csd`, `instrument_csd`, `environment_csd`, `measured_mean_csd` (frequency, channel, channel) |
| `samples.npz` | First realization of `sgwb`, `instrument` and `environment`, strain (sample, channel) |

All spectra without another label use the channels D12, D123, N. The three components are never merged in the files; their sum is the observation.

| Check | Limit | Meaning |
| --- | --- | --- |
| Signal covariance oracle | 1e-12 | The Rust projection equals 3 H0^2 Omega/(2 pi^2 f^3) times a direct photon-path response |
| Instrument and environment oracles | 1e-12 | Both noise CSDs equal their elementwise expressions, including delays and signs |
| Component sum | 1e-12 relative | The observed record is the sum of its components |
| Measured component autos | 5 standard errors | Each component record has its expected power, including the small signal power in N; 128 realizations |
| Measured component cross | 5 standard errors | Cross spectra between components average to zero |
| Measured total | 5 standard errors | The mean periodogram of the observation reproduces the complex total CSD |
| Measured environment delay | 5 standard errors | The Gaussian score of each delay is zero; this detects a wrong cross phase |
| Measured short record | 5 standard errors | A 200-sample crop has the expected boxcar-window power |

Covariance errors are relative to the largest element at each frequency. Records are compared with the independent expressions, not with the package output. Signal and noise use disjoint random streams derived from one seed. Repeated runs in the same environment give identical files. Other NumPy, CPU or FFT versions can change the last digits, so compare values with tolerances and digests only within one environment.

## Supported interfaces

| Interface | Input | Output |
| --- | --- | --- |
| `projection.project_omega` | ET-Instrument geometry, positive frequencies in Hz, GW-Core sky nodes, Omega on the same grid, H0 in s^-1 | `ProjectedBackground` with response, strain CSD and manifest |
| `projection.project_phase_transition` | The same with double-break model parameters | `ProjectedBackground` |
| `stochastic_sky.IndependentSkyObservation` | Projected background, geometry, sky, sample axis, seed | Signal records from independent sky and polarization draws |
| `mixture.MixedObservation` | Signal observation; detector PSD (frequency, 3); complex environmental ASD (frequency, 3, field); identities | Separate component records, their sum, component CSDs and manifest |

Every input uses the exact signal frequency grid; nothing is interpolated. `expected_periodogram` gives the expectation for a full record or a contiguous crop. Conventions: spectra are one-sided per Hz with S_ij = E[X_i X_j*]; Omega is dimensionless energy density per ln(f); a positive delay multiplies X by exp(-2 pi i f delay).

**Physical response and normalized overlap are different quantities.** Strain power times `physical_response` gives detector power. For this geometry the overlap is 6.67 times larger than the physical response, so using it as a transfer function overestimates the signal power by that factor.

Invalid input raises `ValueError`; a missing extension raises `RuntimeError`.

## Qualification status and blockers

The evidence level is **numerical fixture**. The geometry is the ideal static 10 km triangle with bare Michelsons. The signal level, unequal detector noise and two environmental fields are assumed values. No sensitivity, detection or ET design claim is supported. All content is generated under GPL-3.0-only; no external data are used.

| Open item | Consequence for notebooks |
| --- | --- |
| ETC-03.2b.2, calibrated noise inputs | Do not present the noise as ET-D, ET2026a or a site measurement |
| ETC-02.1, other geometries | Separated or aligned detectors are not qualified |
| ETC-04.1, sensitivity | No power-law-integrated curve or forecast is available |
| ETC-05.1, foregrounds | No compact-binary foreground is included |
| ETC-05, packaging | Pin commits; no wheel is published |

The larger [mixture pilot](../scripts/mixture_pilot.py) also compares the environmental input with the C++ Newtonian-noise model. See [validation](VALIDATION.md).
