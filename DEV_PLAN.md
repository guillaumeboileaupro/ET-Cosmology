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
