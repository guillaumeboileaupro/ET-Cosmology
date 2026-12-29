# SPDX-License-Identifier: GPL-3.0-only
"""Native physical strain projection; no ORF rescaling, noise or inference."""
from dataclasses import dataclass
import hashlib

import numpy as np
from gw_core.contracts import FrequencyAxis
from gw_core.spectral_matrix import SpectralMatrix
from gw_core.sky import SkyQuadrature
from et_instrument.finite_arm import (
    StaticNetworkGeometry, IsotropicResponse, DETECTOR_CHANNELS, NULL_BASIS_CHANNELS,
)

DEFAULT_OUTPUT_BYTES=64*1024**2
RESPONSE_BYTES_PER_BIN=304
MAX_SKY_NODES=1_000_000
UPSTREAM_REVISIONS={
    "GW-Core":"94d44ba8925520b22dd7c8540710cd416851194c",
    "GW-Cosmology":"25d1b45346400047fc9fb481d220d900e848bc03",
    "ET-Instrument":"bf4078626bf3efceccbbd6eeedb034f194e69660",
}


def _real(a):
    if np.iscomplexobj(a):
        raise ValueError("real input required")
    x=np.asarray(a,dtype=float)
    if not np.isfinite(x).all():
        raise ValueError("finite input required")
    return x


def _positive_scalar(x,name):
    x=_real(x)
    if x.ndim!=0 or x<=0:
        raise ValueError(f"{name} must be a positive scalar")
    return float(x)


def _digest(a):
    return hashlib.sha256(np.ascontiguousarray(a,dtype="<f8").tobytes()).hexdigest()


def _prepare(geometry, frequencies_hz, sky, basis, workers, max_output_bytes):
    if (not isinstance(geometry,StaticNetworkGeometry) or not isinstance(sky,SkyQuadrature)
            or sky.frame_id!=geometry.frame_id or len(sky.k)>MAX_SKY_NODES):
        raise ValueError("compatible shared sky and geometry required")
    if basis not in ("detector","null"):
        raise ValueError("basis must be detector or null")
    f=_real(frequencies_hz)
    if f.ndim!=1 or not len(f) or np.any(f<=0) or np.any(np.diff(f)<=0):
        raise ValueError("strictly increasing positive frequency grid required")
    if type(workers) is not int or not 1<=workers<=32:
        raise ValueError("workers outside [1,32]")
    if type(max_output_bytes) is not int or max_output_bytes<2*RESPONSE_BYTES_PER_BIN*len(f):
        raise ValueError("native output and serialization exceed budget")
    return f


def _nodes(sky):
    return list(zip(sky.k.tolist(),sky.u.tolist(),sky.v.tolist(),sky.weights.tolist()))


def _native():
    try:
        import et_cosmology_native
    except ImportError as exc:
        raise RuntimeError("Rust projection unavailable; install native/python explicitly") from exc
    return et_cosmology_native


@dataclass(frozen=True,eq=False)
class ProjectedBackground:
    """Signal-only one-sided detector strain density on the response frequency grid."""
    response: IsotropicResponse
    spectrum: SpectralMatrix
    omega: np.ndarray
    total_strain_psd: np.ndarray
    hubble_s_inv: float
    model_id: str
    model_parameters: tuple[tuple[str,float],...]

    def manifest(self):
        return {
            "schema":"et-cosmology-projection-v1",
            "model_id":self.model_id,"model_parameters":dict(self.model_parameters),
            "upstream_revisions":dict(UPSTREAM_REVISIONS),
            "hubble_s_inv":self.hubble_s_inv,
            "geometry_id":self.response.geometry_id,"sky_id":self.response.sky_id,
            "frame_id":self.response.frame_id,"design_id":self.response.design_id,
            "response_model":self.response.model_id,
            "channels":list(self.spectrum.channels),"observable":"strain",
            "spectral_sidedness":"one-sided",
            "omega_convention":"dimensionless energy density per ln(f)",
            "total_strain_psd_convention":"one-sided, summed over sky and both polarizations",
            "frequency_sha256":_digest(self.response.frequencies_hz),
            "omega_sha256":_digest(self.omega),"total_strain_psd_sha256":_digest(self.total_strain_psd),
            "frequency_count":len(self.omega),
        }


def _decode(raw,geometry,f,sky,basis,h,model_id,params):
    rows=np.frombuffer(raw,dtype="<f8").reshape(len(f),38)
    omega,sh=rows[:,0],rows[:,1]
    if not np.isfinite(omega).all() or not np.isfinite(sh).all() or np.any(omega<0) or np.any(sh<0):
        raise ValueError("invalid native source grid")
    labels=NULL_BASIS_CHANNELS if basis=="null" else DETECTOR_CHANNELS
    r=IsotropicResponse(f,labels,rows[:,2:20].view("<c16").reshape(len(f),3,3),
                        geometry.identity(),sky.identity(),geometry.frame_id,geometry.design_id)
    c=SpectralMatrix(FrequencyAxis(tuple(f)),labels,"strain",
                     rows[:,20:].view("<c16").reshape(len(f),3,3))
    return ProjectedBackground(r,c,omega,sh,h,model_id,tuple(params))


def project_omega(geometry,frequencies_hz,sky,omega,*,hubble_s_inv,basis="detector",
                  workers=1,max_output_bytes=DEFAULT_OUTPUT_BYTES):
    """Project a caller-supplied Omega grid. No interpolation or extrapolation."""
    f=_prepare(geometry,frequencies_hz,sky,basis,workers,max_output_bytes)
    h=_positive_scalar(hubble_s_inv,"H0")
    omega=_real(omega)
    if omega.shape!=f.shape or np.any(omega<0):
        raise ValueError("nonnegative Omega required on the exact frequency grid")
    raw=_native().project_omega(geometry.positions_m.tolist(),f.tolist(),_nodes(sky),
                               omega.tolist(),h,basis=="null",workers,max_output_bytes)
    return _decode(raw,geometry,f,sky,basis,h,"tabulated-omega-v1",())


def project_phase_transition(geometry,frequencies_hz,sky,*,peak_hz,omega_peak,break_ratio,
                             intermediate_slope,hubble_s_inv,basis="detector",
                             workers=1,max_output_bytes=DEFAULT_OUTPUT_BYTES):
    """Use the pinned GW-Cosmology phenomenological double-break model in Rust."""
    f=_prepare(geometry,frequencies_hz,sky,basis,workers,max_output_bytes)
    h=_positive_scalar(hubble_s_inv,"H0")
    peak=_positive_scalar(peak_hz,"peak frequency")
    amplitude=_positive_scalar(omega_peak,"peak Omega")
    ratio=_positive_scalar(break_ratio,"break ratio")
    slope=_real(intermediate_slope)
    if slope.ndim!=0:
        raise ValueError("intermediate slope must be scalar")
    slope=float(slope)
    raw=_native().project_phase_transition(geometry.positions_m.tolist(),f.tolist(),_nodes(sky),
        peak,amplitude,ratio,slope,h,basis=="null",workers,max_output_bytes)
    params=(("peak_hz",peak),("omega_peak",amplitude),("break_ratio",ratio),("intermediate_slope",slope))
    return _decode(raw,geometry,f,sky,basis,h,"phase-transition-double-break-v1",params)
