# SPDX-License-Identifier: GPL-3.0-only
"""Deterministic ET signal and noise mixture with machine-readable evidence.

    python -m et_cosmology.observation_evidence OUTPUT_DIRECTORY [--seed SEED]

A synthetic numerical fixture for notebooks. The geometry is the ideal
historical triangle; signal level, detector noise and environmental noise are
assumed. It is not a forecast, a site study or a current ET design.
"""
import argparse
import hashlib
from importlib.metadata import PackageNotFoundError, version
import json
from math import sqrt
from pathlib import Path
import platform

import numpy as np

from gw_core.contracts import SampleAxis
from gw_core.sky import gauss_legendre_sky
from et_instrument.finite_arm import historical_triangle, isotropic_response, normalized_overlap
from et_instrument.finite_arm_reference import isotropic_reference
from et_instrument.network_basis import triangle_basis_matrix

from .mixture import CALIBRATION, COMPONENTS, MixedObservation
from .projection import project_phase_transition
from .stochastic_sky import IndependentSkyObservation

SCHEMA = "et-cosmology/observation-evidence/1"
AXIS = SampleAxis(512., 512)
BAND_HZ = (8., 200.)
CROP = (37, 200)  # start sample and length of a shorter observation
SKY_NODES, PATH_NODES, REALIZATIONS = (6, 12), 48, 128
HUBBLE_S_INV = 2.2e-18
SIGNAL = dict(peak_hz=30., omega_peak=1e-8, break_ratio=.3, intermediate_slope=1.)
INSTRUMENT_PSD = (2e-50, 3e-50, 5e-50)  # strain^2/Hz below 100 Hz, per detector
# Two assumed environmental fields: strain ASD at 30 Hz per detector, and delays.
ENVIRONMENT_ASD_30HZ = ((1e-25, -.8e-25, .6e-25), (.5e-25, .9e-25, 1.1e-25))
ENVIRONMENT_DELAY_S = ((0., .004, .009), (.003, 0., -.005))
# Acceptance limits, chosen before evaluation: the finite-arm oracle
# tolerance, and five standard errors for sampled statistics.
ORACLE, STANDARD_ERRORS = 1e-12, 5.


def _environment_modes(f):
    """Complex strain ASD, shape (frequency, detector, field)."""
    delay = np.array(ENVIRONMENT_DELAY_S).T
    return ((30/f)[:, None, None]*np.array(ENVIRONMENT_ASD_30HZ).T
            * np.exp(-2j*np.pi*f[:, None, None]*delay))


def _scaled(values, reference):
    scale = np.max(np.abs(reference), axis=(1, 2), keepdims=True)
    return float(np.max(np.abs(values-reference)/scale))


def _autos(values):
    return np.einsum("fii->fi", values).real


def _cross(x, y, axis):
    """One-sided X Y^H per Hz; used at interior frequencies only."""
    return 2*x[:, :, None]*y[:, None, :].conj()/(axis.sample_rate_hz*axis.sample_count)


def _whitened_errors(mean, model):
    """Whitened mean periodogram minus identity, in standard errors."""
    scale = np.sqrt(_autos(model))
    norm = scale[:, :, None]*scale[:, None, :]
    lower = np.linalg.cholesky(model/norm)
    half = np.linalg.solve(lower, mean/norm)
    white = np.linalg.solve(lower, half.conj().swapaxes(1, 2)).mean(axis=0)
    return float(np.max(np.abs(white-np.eye(3)))*sqrt(REALIZATIONS*len(model)))


def _delay_errors(mean, model, modes, f):
    """Largest Gaussian score of the environmental delays, in standard errors.

    A frequency average can hide a phase error. The score weights each bin
    by its sensitivity to the delay of one detector in one field.
    """
    w, unit, scores = triangle_basis_matrix(), model.real.max(), []
    inverse, residual = np.linalg.inv(model/unit), (mean-model)/unit
    for detector in range(3):
        for field in range(modes.shape[2]):
            slope = np.zeros_like(model)
            slope[:, detector] = ((-2j*np.pi*f*modes[:, detector, field])[:, None]
                                  * modes[:, :, field].conj())
            slope = w @ (slope+slope.conj().swapaxes(1, 2)) @ w.T/unit
            weight = inverse @ slope
            score = REALIZATIONS*np.einsum("fab,fbc,fca->", weight, inverse, residual).real
            scores.append(abs(score)/sqrt(
                REALIZATIONS*np.einsum("fab,fba->", weight, weight).real))
    return float(max(scores))


def _version(name):
    try:
        return version(name)
    except PackageNotFoundError:
        return "not installed"


def build(seed: int):
    """Return (arrays by file name, evidence dictionary)."""
    if type(seed) is not int or not 0 <= seed < 2**53:
        raise ValueError("nonnegative integer seed below 2^53 required")
    geometry = historical_triangle()
    sky = gauss_legendre_sky(*SKY_NODES, frame_id=geometry.frame_id)
    grid = np.fft.rfftfreq(AXIS.sample_count, 1/AXIS.sample_rate_hz)
    inside = np.flatnonzero((grid >= BAND_HZ[0]) & (grid <= BAND_HZ[1]))
    f = grid[inside]
    background = project_phase_transition(geometry, f, sky, hubble_s_inv=HUBBLE_S_INV,
                                          basis="null", **SIGNAL)
    signal = IndependentSkyObservation(background, geometry, sky, AXIS, seed)
    detector_psd = (1+(f/100)**2)[:, None]*np.array(INSTRUMENT_PSD)
    modes = _environment_modes(f)
    mixture = MixedObservation(signal, background.spectrum.frequencies, detector_psd, modes,
                               geometry.identity(), CALIBRATION,
                               "assumed-unequal-strain-psd", "assumed-two-delayed-fields")
    components = np.stack([s.values for s in mixture.component_spectra])

    # Independent expressions for the three components in the null basis.
    w = triangle_basis_matrix()
    strain_psd = 3*HUBBLE_S_INV**2*np.array(background.omega)/(2*np.pi**2*f**3)
    environment = np.zeros((len(f), 3, 3), complex)
    for asd, delay in zip(ENVIRONMENT_ASD_30HZ, ENVIRONMENT_DELAY_S):
        for i in range(3):
            for j in range(3):
                environment[:, i, j] += (asd[i]*asd[j]*(30/f)**2
                                         * np.exp(2j*np.pi*f*(delay[j]-delay[i])))
    expected = (strain_psd[:, None, None]*isotropic_reference(
                    geometry, f, sky, basis="null", n_path=PATH_NODES),
                w @ (detector_psd[:, :, None]*np.eye(3)) @ w.T, w @ environment @ w.T)
    total = sum(expected)  # records are compared with these, not with the package output
    checks = {f"{name}_covariance_oracle_error": (_scaled(values, oracle), ORACLE)
              for name, values, oracle in zip(COMPONENTS, components, expected)}

    # Component records use disjoint random streams and are kept separate.
    start, count = CROP
    short = SampleAxis(AXIS.sample_rate_hz, count)
    short_expected = _autos(mixture.expected_periodogram(
        start_sample=start, sample_count=count)[1].values)[1:-1]
    mean = np.zeros_like(total)
    component_autos = np.zeros((3, len(f), 3))
    pairs = ((0, 1), (0, 2), (1, 2))
    crosses = np.zeros((3, 3, 3), complex)
    scale = np.sqrt(np.stack([_autos(c) for c in components]))
    closure, short_ratio, first = 0., [], None
    for k in range(REALIZATIONS):
        parts, x = mixture.draw_observation(k)
        closure = max(closure, float(np.max(np.abs(x-sum(parts)))/np.max(np.abs(x))))
        z = [np.fft.rfft(p, axis=0)[inside] for p in parts]
        y = sum(z)
        mean += _cross(y, y, AXIS)/REALIZATIONS
        for c in range(3):
            component_autos[c] += _autos(_cross(z[c], z[c], AXIS))/REALIZATIONS
        for p, (a, b) in enumerate(pairs):
            crosses[p] += (_cross(z[a], z[b], AXIS)/scale[a][:, :, None]
                           / scale[b][:, None, :]).mean(axis=0)/REALIZATIONS
        y = np.fft.rfft(x[start:start+count], axis=0)[1:-1]
        short_ratio.append(float(np.mean(_autos(_cross(y, y, short))/short_expected)))
        if first is None:
            first = dict(zip(COMPONENTS, parts))
    root = sqrt(REALIZATIONS*len(f))
    checks["component_sum_error"] = (closure, ORACLE)
    for c, name in enumerate(COMPONENTS):
        checks[f"measured_{name}_autos_max_standard_errors"] = (float(np.max(np.abs(
            (component_autos[c]/_autos(components[c])).mean(axis=0)-1))*root), STANDARD_ERRORS)
    checks["measured_component_cross_max_standard_errors"] = (
        float(np.max(np.abs(crosses))*root), STANDARD_ERRORS)
    checks["measured_total_max_standard_errors"] = (_whitened_errors(mean, total), STANDARD_ERRORS)
    checks["measured_environment_delay_max_standard_errors"] = (
        _delay_errors(mean, total, modes, f), STANDARD_ERRORS)
    checks["measured_short_record_standard_errors"] = (float(
        abs(np.mean(short_ratio)-1)/(np.std(short_ratio, ddof=1)/sqrt(REALIZATIONS))),
        STANDARD_ERRORS)

    # Physical response and normalized overlap are different quantities.
    detector = isotropic_response(geometry, f, sky)
    overlap = normalized_overlap(detector, geometry)
    config = {"seed": seed, "realizations": REALIZATIONS, "components": list(COMPONENTS),
              "channels": list(mixture.signal.channels), "sample_rate_hz": AXIS.sample_rate_hz,
              "sample_count": AXIS.sample_count, "band_hz": list(BAND_HZ),
              "short_record_start_and_count": list(CROP), "sky_nodes": list(SKY_NODES),
              "path_nodes": PATH_NODES, "signal": SIGNAL, "hubble_s_inv": HUBBLE_S_INV,
              "instrument_psd_per_hz": list(INSTRUMENT_PSD),
              "environment_asd_30hz_rthz": [list(x) for x in ENVIRONMENT_ASD_30HZ],
              "environment_delay_s": [list(x) for x in ENVIRONMENT_DELAY_S]}
    evidence = {
        "schema": SCHEMA, "qualification": "numerical fixture", "configuration": config,
        "configuration_sha256": hashlib.sha256(
            json.dumps(config, sort_keys=True).encode()).hexdigest(),
        "environment": {**{name: _version(name) for name in (
            "et-cosmology", "et-cosmology-native", "et-instrument", "et-instrument-rust-native",
            "gw-core", "gw-cosmology", "gw-constants")},
            "numpy": np.__version__, "python": platform.python_version(),
            "machine": platform.machine()},
        "provenance": mixture.manifest(0),
        "checks": {name: {"value": value, "limit": limit, "passed": bool(value <= limit)}
                   for name, (value, limit) in checks.items()},
        "measurements": {
            "overlap_to_physical_auto_response": float(
                overlap[0, 0, 0].real/detector.values[0, 0, 0].real),
            "in_band_mean_square_strain": {
                name: float(_autos(components[c]).sum()*AXIS.sample_rate_hz/AXIS.sample_count)
                for c, name in enumerate(COMPONENTS)}},
    }
    evidence["passed"] = all(c["passed"] for c in evidence["checks"].values())
    arrays = {
        "spectra.npz": {
            "frequency_hz": f, "omega": np.array(background.omega),
            "total_strain_psd": np.array(background.total_strain_psd),
            "physical_response": np.array(background.response.values),
            "detector_response": np.array(detector.values), "normalized_overlap": overlap,
            **{f"{name}_csd": components[c] for c, name in enumerate(COMPONENTS)},
            "measured_mean_csd": mean},
        "samples.npz": first,
    }
    return arrays, evidence


def write(directory: Path, seed: int) -> dict:
    """Write into a new directory; an existing one is never modified."""
    arrays, evidence = build(seed)
    directory = Path(directory)
    directory.mkdir(parents=True)
    evidence["files_sha256"] = {}
    for name, items in arrays.items():
        np.savez(directory/name, **items)
        evidence["files_sha256"][name] = hashlib.sha256((directory/name).read_bytes()).hexdigest()
    (directory/"evidence.json").write_text(
        json.dumps(evidence, indent=2, sort_keys=True, allow_nan=False)+"\n", encoding="ascii")
    return evidence


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Write a synthetic ET signal and noise mixture.")
    parser.add_argument("directory", type=Path)
    parser.add_argument("--seed", type=int, default=20270101)
    args = parser.parse_args(argv)
    evidence = write(args.directory, args.seed)
    print(json.dumps(evidence, indent=2, sort_keys=True))
    return 0 if evidence["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
