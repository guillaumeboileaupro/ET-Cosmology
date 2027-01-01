# ET-Cosmology

Einstein Telescope adapters for detector-independent cosmological stochastic backgrounds.

## Scope

ET-projected cosmological spectra and simulated observation contracts.

## Development status

The scientific requirements and interface design are defined. Model implementations and physical validation are planned.

## Technology

Rust-first production on Linux; independent C++20 scientific and CUDA/ROCm backends where justified. Python is a reference, notebook/CLI interface or framework-specific adapter, not the sole production engine. PyO3 binds Rust and pybind11 binds C++; common versioned data contracts, parallel CPU and distributed Slurm/HTCondor task design are required from the start. No unconditional CUDA dependency or silent backend fallback.

Consume GW-Cosmology and ET-Instrument native model/response contracts; implement bounded Rust composition and validation of full network covariance without duplicating equations.

## Dependencies

| Repository | Integration role |
| --- | --- |
| [GW-Core](https://github.com/guillaumeboileaupro/GW-Core) | Planned required integration dependency |
| [GW-Cosmology](https://github.com/guillaumeboileaupro/GW-Cosmology) | Planned required integration dependency |
| [ET-Instrument](https://github.com/guillaumeboileaupro/ET-Instrument) | Planned required integration dependency |

## Development

```bash
python3 scripts/check_specification.py
```

- [Requirements](SPECIFICATIONS.md)
- [Architecture](ARCHITECTURE.md)
- [Development plan](DEV_PLAN.md)
- [Tasks](TODO.md)
- [Validation](docs/VALIDATION.md)
- [User workflows](docs/USER_EXPERIENCE.md)
- [Notebook interface](docs/NOTEBOOK_INTERFACE.md)

## Licence

GPL-3.0-only. See [LICENSE](LICENSE).

### Native signal-only background projection

```bash
python -m pip install -r requirements-test.txt -e . ./native/python
```

```python
from et_instrument.finite_arm import historical_triangle
from gw_core.sky import gauss_legendre_sky
from et_cosmology.projection import project_omega

geometry = historical_triangle()
sky = gauss_legendre_sky(24, 48, frame_id=geometry.frame_id)
result = project_omega(geometry, [1., 10., 100., 1000.], sky,
                       [1e-10]*4, hubble_s_inv=2.2e-18,
                       basis="null", workers=4)
print(result.spectrum.channels, result.spectrum.values)
print(result.manifest())
```

The adapter uses the physical strain response, not the normalized ORF.
The geometry is the historical ideal static bare-Michelson model; no
optical cavity, real ET site, measured noise or forecast is implied.

### Independent SGWB observations

Generate a signal by projecting independently seeded sky/polarization
Fourier coefficients with the pinned native ET response, not by drawing
already-projected detector covariance. Use the exact latent sample-grid
positive interior bins and explicit finite observation crop. See
[validation](docs/VALIDATION.md) and `scripts/stochastic_sky_pilot.py`.
The native frozen sky extension is installed by `requirements-test.txt`.

### Controlled signal and noise mixtures

`et_cosmology.mixture.MixedObservation` composes an
`IndependentSkyObservation` with matched one-sided detector strain PSD
`(frequency, 3)` and calibrated complex environmental strain ASD columns
`(frequency, 3, independent_mode)`. Supply explicit noise model,
geometry and calibration IDs. The input channels are cyclic ET1/ET2/ET3;
the signal determines the output basis. Native Rust contracts the
independent noise amplitudes and their CSD, preserving complex phase.

```python
from et_cosmology.mixture import MixedObservation, CALIBRATION

# signal: IndependentSkyObservation on exact interior rFFT frequencies
# instrument_psd: supplied strain^2/Hz; environment_asd: strain/sqrt(Hz)
mix = MixedObservation(signal, signal.background.spectrum.frequencies,
                       instrument_psd, environment_asd,
                       signal.geometry.identity(), CALIBRATION,
                       instrument_model_id, environment_model_id)
components, total = mix.draw_observation(0, workers=4)
theory_components, theory_total = mix.expected_periodogram()
manifest = mix.manifest(0)
```

Component order is SGWB, instrument and environment. The theoretical
CSD sum does not discard finite-record cross terms: empirical spectra
are formed from the actual total samples. For contiguous crops use
the same `start_sample` and `sample_count` in the observation, expectation
and manifest. See [validation](docs/VALIDATION.md) for conditional C++
witness parity and finite-window results. The example is not a measured
ET design or site sensitivity model.
