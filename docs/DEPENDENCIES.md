# Dependency contracts

| Repository | Integration role |
| --- | --- |
| [GW-Core](https://github.com/guillaumeboileaupro/GW-Core) | Planned required integration dependency |
| [GW-Cosmology](https://github.com/guillaumeboileaupro/GW-Cosmology) | Planned required integration dependency |
| [ET-Instrument](https://github.com/guillaumeboileaupro/ET-Instrument) | Planned required integration dependency |

Each integration records the compatible release and shared schema version in its manifest. Package dependency constraints are added only after the referenced artifacts and their interfaces are available. Optional GPU, scheduler, model and framework adapters do not prevent basic independent installation.

## Native signal-only projection pins

- GW-Core: `94d44ba8925520b22dd7c8540710cd416851194c`, shared sky and SpectralMatrix schema 1.
- GW-Cosmology: `25d1b45346400047fc9fb481d220d900e848bc03`, native total strain and double-break spectrum.
- ET-Instrument: `bf4078626bf3efceccbbd6eeedb034f194e69660`, native static finite-arm geometric response.
- GW-Constants: transitive pinned catalog through ET-Instrument. H0 remains an explicit cosmological parameter.

The shared GW-Core independent sky sampler owns the RNG/grid/strain
normalization contract. ET-Instrument's pinned Rust binding is required
for the frozen sky transfer/complex coefficient contraction. No detector
response or random convention is duplicated in ET-Cosmology.

For the mixed-observation qualification only, CI checks out the same pinned
ET-Instrument revision used by the Rust projection and the GW-Constants
revision `9fe32be3d39e883388903c8738179a75d7972c1c`, compiles the independent
C++20 witness model with pybind11 2.13.6, and compares it against the native
Rust mixture CSD. The library accepts already calibrated ASD factors and
does not require a C++ installation to simulate supplied noise modes.
