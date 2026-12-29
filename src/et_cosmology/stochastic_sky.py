# SPDX-License-Identifier: GPL-3.0-only
"""Independent finite periodic ET signal realizations and exact observation window."""
from dataclasses import dataclass,field

import numpy as np
from gw_core.contracts import SampleAxis
from gw_core.sky import SkyQuadrature
from gw_core.sky_stochastic import IndependentSkySampler, DEFAULT_GRID_BYTES, DEFAULT_LATENT_BYTES
from gw_core.periodogram import expected_boxcar_from_interior_modes
from et_instrument.finite_arm import StaticNetworkGeometry, DETECTOR_CHANNELS, NULL_BASIS_CHANNELS
from et_instrument.frozen_sky import FrozenSkyTransfer, DEFAULT_TRANSFER_BYTES
from .projection import ProjectedBackground

DEFAULT_RECORD_BYTES=64*1024**2
SIGNAL_STREAM=1


def _positive_budget(value,required,name):
    if type(value) is not int or value<required:
        raise ValueError(f"{name} budget exceeded")


@dataclass(frozen=True,eq=False)
class IndependentSkyObservation:
    """Static ET signal-only observation from physically independent sky draws.

    The latent source is a periodic real record starting at t=0 at the
    declared frame origin. Source projection is exact on its interior rFFT
    bins. An observation can crop a contiguous subrecord at the same sample
    rate; it is not periodic-wrapped, interpolated or independently redrawn.
    """
    background: ProjectedBackground
    geometry: StaticNetworkGeometry
    sky: SkyQuadrature
    sample_axis: SampleAxis
    root_seed: int
    component_id: int=0
    workers: int=1
    max_transfer_bytes: int=DEFAULT_TRANSFER_BYTES
    max_latent_bytes: int=DEFAULT_LATENT_BYTES
    max_grid_bytes: int=DEFAULT_GRID_BYTES
    max_record_bytes: int=DEFAULT_RECORD_BYTES
    _sampler: IndependentSkySampler=field(init=False,repr=False)
    _transfer: FrozenSkyTransfer=field(init=False,repr=False)
    _indices: np.ndarray=field(init=False,repr=False)

    def __post_init__(self):
        b=self.background
        if (not isinstance(b,ProjectedBackground) or not isinstance(self.geometry,StaticNetworkGeometry)
                or not isinstance(self.sky,SkyQuadrature)
                or b.response.geometry_id!=self.geometry.identity()
                or b.response.sky_id!=self.sky.identity()
                or b.response.frame_id!=self.geometry.frame_id
                or self.sky.frame_id!=self.geometry.frame_id
                or b.spectrum.channels!=b.response.channels
                or b.spectrum.amplitude_unit!="strain"
                or not isinstance(self.sample_axis,SampleAxis) or self.sample_axis.sample_count<3
                or type(self.component_id) is not int or not 0<=self.component_id<2**32
                or type(self.workers) is not int or not 1<=self.workers<=32):
            raise ValueError("compatible physical background, geometry, sky, axes and namespace required")
        n=self.sample_axis.sample_count
        nf=n//2+1
        _positive_budget(self.max_grid_bytes,160*nf,"grid/template")
        _positive_budget(self.max_record_bytes,48*nf+24*n,"Fourier/time record")
        f=np.fft.rfftfreq(n,1/self.sample_axis.sample_rate_hz)
        source_f=b.response.frequencies_hz
        last=(n-1)//2
        if (len(source_f)>last or source_f[0]<f[1]
                or source_f[-1]>f[last]
                or not np.array_equal(np.asarray(b.spectrum.frequencies.frequencies_hz),source_f)):
            raise ValueError("background must lie on positive interior latent grid")
        ix=np.searchsorted(f,source_f)
        if np.any(ix>last) or not np.array_equal(f[ix],source_f):
            raise ValueError("background frequencies must be an exact subset of the latent rFFT grid")
        sh=np.asarray(b.total_strain_psd)
        if (np.iscomplexobj(sh) or sh.shape!=source_f.shape or not np.isfinite(sh).all()
                or np.any(sh<0)
                or not np.array_equal(b.spectrum.values,b.response.values*sh[:,None,None])):
            raise ValueError("background CSD must match physical total-strain response")
        # Count the complex cube, packed input and both projected output
        # buffers. Per-node scratch and full record are separately budgeted.
        projection_bytes=96*len(ix)
        latent_bytes=32*len(ix)*len(self.sky.k)
        _positive_budget(self.max_latent_bytes,2*latent_bytes+projection_bytes,"latent/projection")
        psd=np.zeros(nf)
        psd[ix]=sh
        sampler=IndependentSkySampler(self.sample_axis,psd,self.sky,self.root_seed,
                                      (SIGNAL_STREAM,self.component_id),self.max_grid_bytes)
        basis="null" if b.response.channels==NULL_BASIS_CHANNELS else "detector"
        if b.response.channels not in (NULL_BASIS_CHANNELS,DETECTOR_CHANNELS):
            raise ValueError("unknown ET network basis")
        transfer=FrozenSkyTransfer(self.geometry,source_f,self.sky,basis,
                                   self.workers,self.max_transfer_bytes)
        object.__setattr__(self,"_sampler",sampler)
        object.__setattr__(self,"_transfer",transfer)
        object.__setattr__(self,"_indices",np.frombuffer(ix.astype("<i8").tobytes(),dtype="<i8"))

    @property
    def channels(self):
        return self._transfer.channels

    @property
    def transfer_bytes(self):
        return self._transfer.transfer_bytes

    @property
    def coefficient_cube_bytes(self):
        return 32*len(self._indices)*len(self.sky.k)

    def draw_fourier(self,realization_id,*,workers=1):
        if type(workers) is not int or not 1<=workers<=32:
            raise ValueError("workers outside [1,32]")
        latent=self._sampler.draw_selected(realization_id,self._indices,max_latent_bytes=self.max_latent_bytes)
        values=self._transfer.project(latent,workers=workers,max_projection_bytes=self.max_latent_bytes)
        out=np.zeros((self.sample_axis.sample_count//2+1,3),complex)
        out[self._indices]=values
        return out

    def draw_time_series(self,realization_id,*,workers=1):
        x=np.fft.irfft(self.draw_fourier(realization_id,workers=workers),
                       n=self.sample_axis.sample_count,axis=0)
        if not np.isfinite(x).all():
            raise ValueError("time series outside numerical range")
        return x

    def _crop(self,start_sample,sample_count):
        n=self.sample_axis.sample_count
        if sample_count is None:
            sample_count=n-start_sample if type(start_sample) is int else 0
        if (type(start_sample) is not int or type(sample_count) is not int
                or start_sample<0 or sample_count<2 or start_sample+sample_count>n):
            raise ValueError("observation must be a contiguous supported subrecord")
        return start_sample,SampleAxis(self.sample_axis.sample_rate_hz,sample_count)

    def draw_observation(self,realization_id,*,start_sample=0,sample_count=None,workers=1):
        start,axis=self._crop(start_sample,sample_count)
        return self.draw_time_series(realization_id,workers=workers)[start:start+axis.sample_count]

    def expected_periodogram(self,*,start_sample=0,sample_count=None,frequency_chunk=32):
        """Exact theoretical boxcar expectation; cropped bins need not be independent."""
        _,axis=self._crop(start_sample,sample_count)
        return expected_boxcar_from_interior_modes(self.background.spectrum,self.sample_axis,
                                                    axis,frequency_chunk=frequency_chunk)

    def manifest(self,realization_id,*,start_sample=0,sample_count=None):
        start,axis=self._crop(start_sample,sample_count)
        return {"schema":"et-independent-sky-observation-v1",
                "background":self.background.manifest(),"latent":self._sampler.manifest(realization_id),
                "source_time_origin":"t=0 at declared frame origin",
                "observation_start_sample":start,"observation_samples":axis.sample_count,
                "observation_sample_rate_hz":axis.sample_rate_hz,
                "window":"boxcar","detrend_mean":False,
                "calibration":"ideal-static-bare-michelson-fractional-arm-strain",
                "latent_periodic":True,"native_transfer_bytes":self.transfer_bytes}
