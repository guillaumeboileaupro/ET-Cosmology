# ET-Cosmology - Backlog

- [ ] **ETC-01 - Define background observation contracts**: Specify detector projections, spectral conventions, channel responses and noise assumptions.
- [ ] **ETC-02 - Implement reference projections**: Integrate validated cosmological spectra with ET detector response and network conventions.
- [ ] **ETC-03 - Generate controlled simulation fixtures**: Construct reproducible signal and noise scenarios with explicit physical parameter sets.
- [ ] **ETC-04 - Validate projected spectra**: Check normalizations, units, reference comparisons, covariance consistency and limits.
- [ ] **ETC-05 - Deliver analysis adapters**: Provide independent CLI and notebook workflows for configuring and inspecting observations.

## Implementation checkpoints

Complete these checkpoints within their parent tasks; keep the parent open until its acceptance checks are satisfied.

- [ ] **ETC-02.1 - Define overlap and spectral normalization**: Test detector orientation and separation dependence, aligned/co-located limits and sign handling; document the applicable approximation.
- [ ] **ETC-03.1 - Build correlated-noise background mixtures**: Generate disjoint signal/noise cases and mixtures with explicit CSD phase, noise model and projection metadata.
- [ ] **ETC-04.1 - Validate stochastic sensitivity diagnostics**: Compare spectral uncertainty and power-law-integrated sensitivity under stated integration and covariance assumptions; separate detector response and physical energy density.
- [ ] **ETC-05.1 - Expose model comparison inputs**: Support qualified cosmological spectra and compatible source foregrounds without bundling an estimator. Report frequency-domain and model limitations.

## Observation and spectral qualification checkpoints

- [ ] Establish one strain-normalized isotropic background fixture with overlap conventions for an explicit ET geometry and finite-separation/long-wavelength domain. Verify zero signal and co-located limits independently.
- [ ] Combine with qualified ET strain noise and evaluate auto/CSD and null leakage before stochastic sensitivity or component separation.

### Network projection and correlated-background milestones

- [ ] **ETC-02.2**: Wrap the qualified ET-Instrument isotropic long-wavelength response with explicit H0, total one-sided strain PSD and Omega convention from GW-Cosmology. Verify arXiv:2205.00416v3 Eq. 11 and the normalized ORF separately; check null and finite-separation limits without implicit geometry scaling.
- [ ] **ETC-03.2**: Extract the observation-generation interface from the controlled ET-Classical correlated-SGWB pilot so the adapter, not the estimator, owns signal/noise composition. Use independently seeded components and finite-record cross terms; retain the illustrative environment template as a fixture, not a site prediction.
- [ ] **ETC-04.2**: Compare projected theoretical CSD and ensemble empirical CSD on matched frequency/segment metadata via GW-Core. Distinguish historical ET-D mirror, verified current design, and finite-arm alternatives. Only then derive correlated stochastic-sensitivity forecasts.

## Native-first architecture correction

- [ ] **Native production gate**: Consume GW-Cosmology and ET-Instrument native model/response contracts; implement bounded Rust composition and validation of full network covariance without duplicating equations. Record owned native API, shared data schema, independent scientific parity, Linux build, parallel CPU and bounded-memory measurements. Qualify CUDA/ROCm and distributed execution by workload; do not close this gate on documentation or Python-only tests.
- [ ] **Constants and configuration gate**: Audit all physical literals and consume versioned GW-Constants where applicable; retain explicit configuration, reference fixtures and historical parameter sets; test unit and binary64 parity.

### Native physical signal projection

- [x] **ETC-02.2a / ETC-04.2a**: Compose the pinned Rust GW-Cosmology positive-frequency total-strain conversion and double-break model with pinned ET-Instrument finite-arm response. Explicit H0, tabulated Omega or model parameters, exact axes, geometry/sky identities and distinct detector/null bases; verify the long-wavelength published ET normalization, zero signal, unequal-arm finite-separation independent path-integral oracle and deterministic workers. Measure a bounded signal-only pilot.
Evidence: [CI 52543570383](https://github.com/guillaumeboileaupro/ET-Cosmology/actions/runs/52543570383) passed both jobs; maximum per-frequency auto-scaled CSD discrepancy 7.433e-15, bitwise 1/4-worker identity, 128 positive frequencies and 1,152 directions. See [validation](docs/VALIDATION.md). Full observation mixture, current detector design and estimator qualification remain open.

- [x] **ETC-03.2a**: Extend the validated signal-only projection to independent sky Fourier draws and time-domain ET signal-only ensembles. Retain the source band and sampling convention, direct amplitude-basis null response and phase. Compare empirical complex periodograms to the finite-window expectation before any likelihood.
- [ ] **ETC-03.2b / ETC-04.2b**: Independently compose the strain signal and qualified ET instrument noise records using distinct RNG streams, record finite-realization cross terms and calibrated observable identities. Keep measured site/current-design qualification and inference outside this signal-only milestone.

- [x] **ETC-03.2a.1 / ETC-04.2a.1**: Qualify the common independent sky sampler and pinned native frozen ET transfer on an exact interior FFT grid. Retain the source PSD and ordered sky digest, root/component/realization/node seeds, direct null basis and finite contiguous crop. Compare independent photon path projection for a controlled realization, full-grid and exact finite-window empirical CSD expectations, Parseval and memory budgets. Finite cropped bins are not independent likelihood observations.

- [x] **ETC-03.2a.2**: Diagnose the frequency-averaged auto-power residual of the finite crop using standard errors across independent latent records rather than across correlated bins. Record measured full/cropped means, standard errors and resource evidence; close only the bounded signal-only ensemble milestone after CI.

Evidence: [CI 52575302061](https://github.com/guillaumeboileaupro/ET-Cosmology/actions/runs/52575302061) passed. 256 paired realizations, 1,493 active bins, 72 directions; full/cropped normalized RMS CSD errors 0.0626677/0.0893390 and max relative Parseval error 7.883e-15. The crop has correlated bins; the independent-record mean diagnostic is separate.

Evidence: [CI 52575862700](https://github.com/guillaumeboileaupro/ET-Cosmology/actions/runs/52575862700), both jobs passed. Full and cropped mean auto-ratio discrepancies are within 1.295 and 1.316 independent-record standard errors, respectively. Signal-only static bounded milestone complete. ETC-03.2b / ETC-04.2b (independent calibrated noise mixture), finite optical/site response and inference remain open.

- [x] **ETC-03.2b.1 / ETC-04.2b.1**: Qualify controlled synthetic calibrated strain mixture, with independent native SGWB, instrumental modes and conditional C++ environmental witness modes. Verify complex phase, native factor projection and covariance, disjoint RNG streams, exact finite observation windows, per-component CSD, finite-realization cross-term closure and independent-record uncertainty.
- [ ] **ETC-03.2b.2 / ETC-04.2b.2**: Replace conditional synthetic strain inputs with explicitly qualified ET design/readout and environmental calibration where available; retain separate provenance and qualification limits. Do not equate historical ET-D mirror or synthetic witness transfers with the current design or measured site.

Evidence: [CI 52596061921](https://github.com/guillaumeboileaupro/ET-Cosmology/actions/runs/52596061921), both jobs passed; two Rust unit tests, ten Python integration tests and independent C++ tests. 256 paired records, 793 active bins, full/cropped total CSD RMS 0.0642631/0.0731865, C++/Rust conditional environmental covariance relative discrepancy 4.253e-16, max relative finite-record closure 7.115e-16. See [validation](docs/VALIDATION.md). ETC-03.2b.2 remains open; no current ET design or measured site qualification.
