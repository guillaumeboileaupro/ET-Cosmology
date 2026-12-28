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
