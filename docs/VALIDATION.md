# Validation

The scientific requirements and interface design are defined. Model implementations and physical validation are planned.

| Qualification | Evidence |
| --- | --- |
| Contract tests | Valid and invalid inputs, units, dimensions and schema compatibility. |
| Numerical checks | Explicit reference equations or calculations, independent fixtures and tolerances. |
| Integration | Versioned dependencies and reproducible end-to-end examples. |
| Performance | Input size, CPU/GPU model, wall time, peak memory, precision and scaling. |
| Release | Linux installation, artifact integrity and documented limitations. |

## Domain-specific checks

- ETC-01: Specify detector projections, spectral conventions, channel responses and noise assumptions.
- ETC-02: Integrate validated cosmological spectra with ET detector response and network conventions.
- ETC-03: Construct reproducible signal and noise scenarios with explicit physical parameter sets.
- ETC-04: Check normalizations, units, reference comparisons, covariance consistency and limits.
- ETC-05: Provide independent CLI and notebook workflows for configuring and inspecting observations.

Scientific results and performance targets are not established by documentation or contract tests alone.

## Native finite-arm signal-only projection

For positive frequency f, explicit H0 in s^-1 and dimensionless energy
density Omega, GW-Cosmology owns the total one-sided strain spectrum
S_h=3*H0^2*Omega/(2*pi^2*f^3). ET-Instrument owns the dimensionless
isotropic R_ij, with convention C_ij=E[X_i conj(X_j)] per Hz and
physical C_ij=S_h*R_ij. Its historical triangle model has long-wavelength
R_ii=3/20, R_ij=-3/40 for cyclic signs, recovering
[Janssens et al., arXiv:2205.00416v3](https://arxiv.org/abs/2205.00416v3)
Eq. 11. The normalized overlap is deliberately not used in the projection.

Input is a shared ordered positive-frequency grid, a nonnegative Omega
array (no interpolation), or the pinned phenomenological phase-transition
double-break model of GW-Cosmology with explicit parameters. The
geometry is an explicitly identified static bare Michelson network and
the isotropic sky shares its Cartesian frame. DC is not admitted for
Omega-to-strain conversion. The output is signal-only theoretical CSD,
not time-series data, and the optional null basis is synthesized before
forming directional covariance. Finite-frequency null leakage is retained.

Reproduce:

```bash
cargo test --manifest-path native/rust/Cargo.toml
python -m pip install -r requirements-test.txt -e . ./native/python
ET_COSMOLOGY_REQUIRE_NATIVE=1 python -m unittest discover -s tests -v
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python scripts/projection_pilot.py
```

The independent checks use the long-wavelength ET covariance, explicit
total-strain normalization, numerical integration along each photon path
and the GW-Cosmology scalar double-break Python reference. Test exact zero
signal, explicit H0 scaling, mismatched arrays/frames, invalid model parameters,
nonzero null leakage, complex CSD agreement with auto-scaled absolute
errors and bitwise 1/4-worker parity. The bounded pilot uses 128 frequencies
1-3000 Hz and a 24x48 sky grid. The numeric result/serialization budget is
608 bytes per bin; source and response intermediate vectors fit inside that
peak numeric buffer bound. Python copies, sky tuples, caller-owned arrays
and thread stacks are excluded; report whole-process RSS separately.

The phenomenological test parameters are illustrative, not inferred
cosmology. No current ET design, real optical calibration, noise, site
covariance, measured power spectral density, component separation or
sensitivity forecast is qualified by this test.

### Bounded measured evidence - 2026-12-29

[Repository checks 52543570383](https://github.com/guillaumeboileaupro/ET-Cosmology/actions/runs/52543570383)
passed on PR head `541a6ef549bbfda19473fee9fd622d01acf82407`:
standalone native composition, independent reference/invalid-input
tests and the projection pilot. The ideal-triangle fixture evaluated
128 strictly positive log-spaced frequency bins from 1 to 3,000 Hz
and 1,152 angular nodes. H0=2.2e-18 s^-1, peak frequency 30 Hz,
peak Omega=1e-10, break ratio 0.3 and intermediate slope 1.

- Maximum auto-scaled complex CSD discrepancy against independent
  direct photon-path reference: 7.433e-15.
- Maximum relative total strain PSD difference against GW-Cosmology
  scalar reference: 0.0 on this grid.
- Bitwise identical 1/4-worker output.
- Numeric result+serialization budget 77,824 bytes.
- Native call incl. Python adapter: 0.04882 s (1 worker), 0.02976 s (4).
  Whole pilot 1.577 s, peak process RSS 52,348 KiB.

Full manifest (model, geometry, sky, frequency and source digests) is in
the CI log. These are bounded single-process measurements, not general
scaling evidence or a sensitivity forecast. The signal-only checkpoint
is complete; empirical CSD, noise/source mixture and real optical/site
conditions are separate.

## Independent periodic SGWB sky observations

The source is a real finite periodic latent strain field defined at t=0
in the declared Cartesian frame. The GW-Core independent sampler splits
total strain PSD into w/(8*pi) per polarization/cell. A root seed and
spawn key (1, component_id, realization_id, node) select independent
PCG64 streams. The two polarizations are independent within each node.
The explicit source frequency array must exactly match a positive
interior subset of the latent real FFT grid; omitted bins, DC and even
Nyquist have zero power. Odd highest bins may be complex. No extrapolation,
covariance eigenfactorization or projected-channel random draw is used.

ET-Instrument's Rust FrozenSkyTransfer contracts the actual weighted
complex coefficients with its static finite-arm directional response,
with no additional weight or gain. Null amplitudes are directly
projected before squaring. NumPy compiled RNG and real FFT provide the
host interface; the detector physics and complex contraction are Rust.
A same-rate observation crops the actual latent record at explicit
integer start/count without padding, wrap or resampling.

Use the GW-Core exact rectangular periodogram expectation for a finite
record, including both positive and negative latent frequency leakage.
Within a crop, Fourier bins generally have nonzero covariance and
pseudo-covariance; this test does not qualify independent likelihood bins.
Compare full-grid and cropped empirical averages with the corresponding
expectations, including complex CSDs and direct null powers; preserve
finite ensemble errors and discrete Parseval for each realization.

```bash
python -m pip install -r requirements-test.txt -e . ./native/python
ET_COSMOLOGY_REQUIRE_NATIVE=1 python -m unittest discover -s tests -v
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python scripts/stochastic_sky_pilot.py
```

The 256 paired frozen latent/full and cropped observations use 4096
samples at 4096 Hz, active 8-1500 Hz, and a 6x12 shared sky quadrature;
the 1536-sample crop starts at sample 173. Model parameters match the
illustrative double-break fixture. This is a bounded grid experiment,
not an astrophysical or quadrature-convergence claim. Numeric transfer,
latent/projection and full Fourier/time record budgets are separate;
compiled backend workspace, Python objects and caller arrays are not
included. Whole-process peak RSS is reported. Actual optical calibration,
environmental noise and mixed observations remain open.

For the individual complex realization oracle, the error bound uses the
independently integrated sum of absolute detector/polarization contributions
at each frequency (128 binary64 eps). The active channels also have a
separate relative check. The N amplitude has a cancellation condition
number that grows at low frequency, so dividing deterministic residuals
by N alone is not a justified binary64 tolerance. Ensemble CSD residuals
are separately normalized by each channel's auto power.

### Measured independent sky observation pilot - 2026-12-29

[CI 52575302061](https://github.com/guillaumeboileaupro/ET-Cosmology/actions/runs/52575302061)
passed both jobs, including seven Python/native tests and the independent
ensemble on commit `b8205c6c27287442cac550e70df03ce079cb64b0`.
For the 256 paired one-second parent records and same-realization
1536-sample crops, the grid contains 1,493 active bins and 72 sky nodes.

| Comparison | RMS auto-scaled CSD error | Max auto-scaled CSD error | Mean auto ratios D12/D123/N |
| --- | ---: | ---: | --- |
| Full grid | 0.0626677 | 0.247202 | 1.000786 / 0.997912 / 0.997761 |
| Cropped grid | 0.0893390 | 0.206156 | 0.909490 / 0.918603 / 0.975950 |

The full-grid RMS is consistent with the scale 1/sqrt(256) = 0.0625.
The cropped means are not treated as an average over independent bins:
the diagnostic additionally computes the standard error of the
frequency-averaged auto ratio across the 256 independent latent records.
The full and cropped comparisons are paired, not disjoint ensembles.
The maximum relative discrete Parseval discrepancy was 7.883e-15.
The native cache and one coefficient cube used 10,319,616 and 3,439,872
bytes respectively. The complete pilot took 6.464 s, peak process RSS
72,084 KiB. See CI for manifests and all model/grid/sky identities.
These are bounded static signal-only measurements and do not establish
site/cavity response, anisotropic convergence, noise or likelihood.

### Independent-record uncertainty of the crop

[CI 52575862700](https://github.com/guillaumeboileaupro/ET-Cosmology/actions/runs/52575862700)
passed on `c85f0d1cb30a60ae0287ae6d9508eb83580c0f6b`. Compute one
frequency-averaged normalized auto ratio per independent latent record,
then its mean and standard error SE = sample_std/sqrt(256) across
records, not across frequency bins. Full and crop remain paired.

| Record | Channel | Mean ratio | Independent-record SE | (mean-1)/SE |
| --- | --- | ---: | ---: | ---: |
| Full | D12 | 1.000786 | 0.001661 | 0.4732 |
| Full | D123 | 0.997912 | 0.001613 | -1.2945 |
| Full | N | 0.997761 | 0.001731 | -1.2936 |
| Crop | D12 | 0.909490 | 0.069262 | -1.3068 |
| Crop | D123 | 0.918603 | 0.066311 | -1.2275 |
| Crop | N | 0.975950 | 0.018287 | -1.3152 |

The crop mean departures are within 1.316 independent-record SE,
consistent with finite sample variation for this fixture. The crop has
much higher uncertainty despite many frequency bins, owing to shared
source contributions/window leakage. This diagnostic is not a
general likelihood independence test or proof of zero model bias.
Rerun whole pilot 6.583 s, peak process RSS 72,276 KiB.

### Controlled calibrated strain mixture (ETC-03.2b.1)

The mixed-observation API consumes supplied detector strain PSD and
complex environment ASD columns, not a measured site or design curve.
The C++ body-wave witness test and synthetic unequal instrument PSD are
explicitly conditional. Three independent population streams share the
record axis and root seed but have disjoint namespaces. Native Rust
contracts each noise population at the amplitude level and constructs
its own complex Hermitian CSD. The total is the sum of population CSDs
only in expectation; each finite realization includes three Hermitian
cross terms. The pilot compares exact windowed theoretical expectations
with empirical periodograms for each component and their sum. For the
paired crop, uncertainty is measured across independent latent records,
never by treating cropped bins as independent. See
`scripts/mixture_pilot.py` for fixture, tolerances and resource reporting.

[CI 52596061921](https://github.com/guillaumeboileaupro/ET-Cosmology/actions/runs/52596061921),
head `aa3b0c6c183b065c6da163a2137cf94d37e36bab`, passed the two Rust
tests, ten Python integration tests, the independent C++ test and all
three projection/observation pilots. The controlled mixture uses 256
independent latent 2048-sample records at 2048 Hz, 793 interior 8-800 Hz
bins, 72 sky nodes, two environment modes, and paired 768-sample crops
starting at sample 173.

| Normalized empirical complex CSD RMS | Full | Crop |
| --- | ---: | ---: |
| Cosmological SGWB | 0.0624842 | 0.0661700 |
| Independent instrumental strain | 0.0639027 | 0.0627080 |
| Conditional environment | 0.0613815 | 0.0792348 |
| Total mixture | 0.0642631 | 0.0731865 |

Full-grid finite-ensemble errors are on the 1/sqrt(256) scale.
The C++ conditional covariance and directly projected native Rust
noise covariance agree to 4.253e-16 relative to each frequency's largest
environment CSD entry. Max absolute standardized cross-term means,
based on independent-record SE and total theoretical channel auto scales,
are 3.598 (full) and 2.839 (crop); these are multiple comparisons and not
proof that the population model is universally independent. Maximum
relative finite-record CSD closure is 7.115e-16 (full), 6.857e-16 (crop);
Parseval discrepancies are 8.438e-15 and 5.329e-15 respectively. Whole
pilot 5.583 s, peak process RSS 70,088 KiB. No measured site calibration,
optical readout, current ET-D verification, estimator or likelihood
independence claim is implied. Only the controlled mixture subgate is closed.
