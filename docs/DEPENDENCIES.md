# Dependency contracts

| Repository | Integration role |
| --- | --- |
| [GW-Core](https://github.com/guillaumeboileaupro/GW-Core) | Planned required integration dependency |
| [GW-Cosmology](https://github.com/guillaumeboileaupro/GW-Cosmology) | Planned required integration dependency |
| [ET-Instrument](https://github.com/guillaumeboileaupro/ET-Instrument) | Planned required integration dependency |

Each integration records the compatible release and shared schema version in its manifest. Package dependency constraints are added only after the referenced artifacts and their interfaces are available. Optional GPU, scheduler, model and framework adapters do not prevent basic independent installation.

## Native signal-only projection pins

- GW-Core: `5e52c937f51f837f52843829ce6cf7f32748d230`, shared sky and SpectralMatrix schema 1.
- GW-Cosmology: `25d1b45346400047fc9fb481d220d900e848bc03`, native total strain and double-break spectrum.
- ET-Instrument: `a93f8e991fb4e03139c408c6bbf450bea7bdd9c5`, native static finite-arm geometric response.
- GW-Constants: transitive pinned catalog through ET-Instrument. H0 remains an explicit cosmological parameter.
