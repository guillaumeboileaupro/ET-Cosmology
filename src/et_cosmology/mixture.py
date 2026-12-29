# SPDX-License-Identifier: GPL-3.0-only
"""Controlled ET mixtures of independent signal, detector and environmental drivers.

All noise spectra are caller-supplied calibrated strain in cyclic ET1/ET2/ET3.
Environmental columns are independent coherent strain ASDs, not scalar
witness PSDs assumed coherent. No site or optical calibration is inferred.
"""
from dataclasses import dataclass, field
import hashlib

import numpy as np
from gw_core.contracts import FrequencyAxis, SampleAxis
from gw_core.periodogram import expected_boxcar_from_interior_modes
from gw_core.spectral_matrix import SpectralMatrix
from gw_core.stochastic import IndependentSpectrumSampler
from et_instrument.finite_arm import NULL_BASIS_CHANNELS, DETECTOR_CHANNELS
from et_instrument.network_basis import triangle_basis_matrix

from .stochastic_sky import IndependentSkyObservation
from .projection import _native

CALIBRATION = "ideal-static-bare-michelson-fractional-arm-strain"
NOISE_STREAM = 2
COMPONENTS = ("sgwb", "instrument", "environment")
DEFAULT_NOISE_BYTES = 64 * 1024**2


def _immutable(value, dtype):
    a = np.ascontiguousarray(value, dtype=dtype)
    return np.frombuffer(a.tobytes(), dtype=dtype).reshape(a.shape)


def _digest(value):
    return hashlib.sha256(value.tobytes()).hexdigest()


@dataclass(frozen=True, eq=False)
class MixedObservation:
    """One finite, periodic source grid; same-rate contiguous record crops.

    The noise inputs are on the *exact* signal frequency axis, in detector
    basis. Omitted bins, DC and even Nyquist have zero latent power.
    Instrumental PSD has shape (frequency,3), and environmental mode ASD
    (frequency,3,mode). They describe independent Gaussian drivers.
    All three populations share a root seed but have disjoint namespaces.
    Native Rust physical signal transfer and noise contraction are retained;
    NumPy supplies seeded draws, basis rotations and FFTs.
    """
    signal: IndependentSkyObservation
    frequencies: FrequencyAxis
    independent_strain_psd: np.ndarray
    environmental_strain_asd: np.ndarray
    geometry_id: str
    calibration_id: str
    instrument_model_id: str
    environment_model_id: str
    component_id: int = 0
    max_noise_bytes: int = DEFAULT_NOISE_BYTES
    _instrument: IndependentSpectrumSampler = field(init=False, repr=False)
    _environment: IndependentSpectrumSampler = field(init=False, repr=False)
    _instrument_factor: np.ndarray = field(init=False, repr=False)
    _environment_factor: np.ndarray = field(init=False, repr=False)
    _indices: np.ndarray = field(init=False, repr=False)
    component_spectra: tuple[SpectralMatrix, ...] = field(init=False)
    spectrum: SpectralMatrix = field(init=False)

    def __post_init__(self):
        s = self.signal
        if (not isinstance(s, IndependentSkyObservation)
                or not isinstance(self.frequencies, FrequencyAxis)
                or self.frequencies != s.background.spectrum.frequencies
                or self.geometry_id != s.geometry.identity()
                or self.calibration_id != CALIBRATION
                or not all(isinstance(v, str) and v.strip() for v in
                           (self.instrument_model_id, self.environment_model_id))
                or type(self.component_id) is not int or not 0 <= self.component_id < 2**32
                or np.iscomplexobj(self.independent_strain_psd)):
            raise ValueError("compatible signal, detector strain calibration, noise axis and model IDs required")
        p = np.asarray(self.independent_strain_psd)
        b = np.asarray(self.environmental_strain_asd)
        nf = len(self.frequencies.frequencies_hz)
        n = s.sample_axis.sample_count
        grid = n//2 + 1
        if p.shape != (nf, 3) or b.ndim != 3 or b.shape[:2] != (nf, 3) or not b.shape[2]:
            raise ValueError("expected detector PSD (frequency,3) and ASD (frequency,3,mode)")
        q = b.shape[2]
        # Conservative numeric array bound: copied inputs, factors, full-grid
        # sampler templates, CSD arithmetic, draws and simultaneous records.
        # Caller arrays, signal workspace, Python and vendor FFT/BLAS scratch
        # are separate, as in IndependentSkyObservation.
        required = (2048+512*q)*grid + 192*n
        if type(self.max_noise_bytes) is not int or self.max_noise_bytes < required:
            raise ValueError("noise templates, draws and records exceed budget")
        p = _immutable(p, "<f8")
        b = _immutable(b, "<c16")
        if not np.isfinite(p).all() or np.any(p < 0) or not np.isfinite(b).all():
            raise ValueError("finite nonnegative detector PSD and finite complex mode ASD required")
        f = np.fft.rfftfreq(n, 1/s.sample_axis.sample_rate_hz)
        indices = np.searchsorted(f, self.frequencies.frequencies_hz)
        # Signal already verified the exact positive interior subset.
        ix = _immutable(indices, "<i8")
        w = triangle_basis_matrix() if s.channels == NULL_BASIS_CHANNELS else np.eye(3)
        if s.channels not in (NULL_BASIS_CHANNELS, DETECTOR_CHANNELS):
            raise ValueError("unknown ET network basis")
        # Work at the amplitude level, including the null basis. Never
        # factorize a summed CSD or erase the supplied cross phase.
        instrument = w[None, :, :] * np.sqrt(p)[:, None, :]
        environment = w @ b
        factors = tuple(_immutable(x, "<c16") for x in (instrument, environment))
        spectra = (s.background.spectrum,) + tuple(
            SpectralMatrix(self.frequencies, s.channels, "strain",
                           np.frombuffer(_native().noise_covariance(a.tobytes(), nf, a.shape[2],
                               self.max_noise_bytes), dtype="<c16").reshape(nf,3,3)) for a in factors)
        total = SpectralMatrix(self.frequencies, s.channels, "strain",
                               spectra[0].values + spectra[1].values + spectra[2].values)
        # Unit one-sided drivers on the selected bins, with distinct streams.
        # Physical units and all couplings are carried by the ASD factors.
        frequency_axis = FrequencyAxis(tuple(f))
        def sampler(count):
            psd = np.zeros((grid, count))
            psd[ix] = 1.
            return IndependentSpectrumSampler(frequency_axis, tuple(f"mode-{j}" for j in range(count)),
                                              "normalized_driver", psd, s.sample_axis)
        for name, value in (("independent_strain_psd", p), ("environmental_strain_asd", b),
                            ("_indices", ix), ("_instrument_factor", factors[0]),
                            ("_environment_factor", factors[1]), ("_instrument", sampler(3)),
                            ("_environment", sampler(q)), ("component_spectra", spectra),
                            ("spectrum", total)):
            object.__setattr__(self, name, value)

    def _seed(self, realization_id, population):
        if type(realization_id) is not int or not 0 <= realization_id < 2**32:
            raise ValueError("invalid realization ID")
        return np.random.SeedSequence(self.signal.root_seed,
                spawn_key=(NOISE_STREAM, self.component_id, realization_id, population))

    def _noise_fourier(self, realization_id, population, sampler, factor):
        rng = np.random.Generator(np.random.PCG64(self._seed(realization_id, population)))
        latent = sampler.draw_fourier(rng)[self._indices]
        out = np.zeros((self.signal.sample_axis.sample_count//2+1, 3), complex)
        raw = _native().project_noise(factor.tobytes(), np.ascontiguousarray(latent, dtype="<c16").tobytes(),
                                      len(self._indices), factor.shape[2], self.max_noise_bytes)
        out[self._indices] = np.frombuffer(raw, dtype="<c16").reshape(-1,3)
        if not np.isfinite(out).all():
            raise ValueError("noise Fourier record outside numerical range")
        return out

    def draw_components_fourier(self, realization_id, *, workers=1):
        """Return (SGWB, independent instrumental, correlated environment)."""
        return (self.signal.draw_fourier(realization_id, workers=workers),
                self._noise_fourier(realization_id, 0, self._instrument, self._instrument_factor),
                self._noise_fourier(realization_id, 1, self._environment, self._environment_factor))

    def _axis(self, start_sample, sample_count):
        n = self.signal.sample_axis.sample_count
        if sample_count is None:
            sample_count = n-start_sample if type(start_sample) is int else 0
        if (type(start_sample) is not int or type(sample_count) is not int
                or start_sample < 0 or sample_count < 2 or start_sample+sample_count > n):
            raise ValueError("observation must be a contiguous supported subrecord")
        return SampleAxis(self.signal.sample_axis.sample_rate_hz, sample_count)

    def draw_observation(self, realization_id, *, start_sample=0, sample_count=None, workers=1):
        """Return separate real records and their sum; no cross term is dropped."""
        axis = self._axis(start_sample, sample_count)
        n = self.signal.sample_axis.sample_count
        parts = tuple(np.fft.irfft(x, n=n, axis=0)[start_sample:start_sample+axis.sample_count].copy()
                      for x in self.draw_components_fourier(realization_id, workers=workers))
        total = parts[0] + parts[1] + parts[2]
        if not all(np.isfinite(x).all() for x in (*parts, total)):
            raise ValueError("mixed observation outside numerical range")
        return parts, total

    def expected_periodogram(self, *, start_sample=0, sample_count=None, frequency_chunk=32):
        """Return component expectations and total on the matched crop grid.

        Population cross expectations vanish by independence, not in an
        individual periodogram. Cropped frequency bins are not independent.
        """
        axis = self._axis(start_sample, sample_count)
        spectra = tuple(expected_boxcar_from_interior_modes(
            c, self.signal.sample_axis, axis, frequency_chunk=frequency_chunk)
            for c in self.component_spectra)
        summed = SpectralMatrix(spectra[0].frequencies, self.signal.channels, "strain",
                                spectra[0].values+spectra[1].values+spectra[2].values)
        return spectra, summed

    def manifest(self, realization_id, *, start_sample=0, sample_count=None):
        self._seed(realization_id, 0)
        axis = self._axis(start_sample, sample_count)
        return {"schema": "et-independent-population-mixture-v1",
                "signal": self.signal.manifest(realization_id, start_sample=start_sample,
                                               sample_count=axis.sample_count),
                "components": list(COMPONENTS), "geometry_id": self.geometry_id,
                "noise_input_channels": list(DETECTOR_CHANNELS),
                "output_channels": list(self.signal.channels), "calibration_id": self.calibration_id,
                "instrument_model_id": self.instrument_model_id,
                "environment_model_id": self.environment_model_id,
                "independent_psd_sha256": _digest(self.independent_strain_psd),
                "environment_asd_sha256": _digest(self.environmental_strain_asd),
                "environment_modes": self.environmental_strain_asd.shape[2],
                "noise_spawn_keys": [[NOISE_STREAM, self.component_id, realization_id, k] for k in (0, 1)],
                "noise_input_units": ["strain^2/Hz", "strain/sqrt(Hz)"],
                "independence_assumption": "disjoint proper-complex Gaussian latent populations",
                "calibration_scope": "caller-supplied conditional fixture; no site inference"}
