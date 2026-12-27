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
