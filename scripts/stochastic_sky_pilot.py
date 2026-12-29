# SPDX-License-Identifier: GPL-3.0-only
"""Independent SGWB periodograms on full and finite cropped ET records."""
import json
import resource
import time

import numpy as np
from gw_core.contracts import SampleAxis
from gw_core.sky import gauss_legendre_sky
from gw_core.periodogram import periodogram,Observable
from et_instrument.finite_arm import historical_triangle
from et_cosmology.projection import project_phase_transition
from et_cosmology.stochastic_sky import IndependentSkyObservation


def error(empirical,theory):
    auto=np.diagonal(theory,axis1=1,axis2=2).real
    if np.any(auto<=0):
        raise AssertionError("positive auto powers required in scored band")
    a=np.sqrt(auto)
    delta=(empirical-theory)/a[:,:,None]/a[:,None,:]
    return {"rms_auto_scaled":float(np.sqrt(np.mean(abs(delta)**2))),
            "max_auto_scaled":float(np.max(abs(delta))),
            "per_channel_auto_mean_ratio":np.mean(
                np.diagonal(empirical,axis1=1,axis2=2).real/auto,axis=0).tolist()}


def realization_mean_diagnostic(record_ratios):
    """Estimate mean uncertainty across independent records, not across bins."""
    values=np.asarray(record_ratios)
    mean=values.mean(axis=0)
    se=values.std(axis=0,ddof=1)/np.sqrt(len(values))
    if np.any(se<=0):
        raise AssertionError("independent-record variance required")
    z=(mean-1)/se
    assert np.max(abs(z))<6.
    return {"mean_ratio":mean.tolist(),"standard_error":se.tolist(),
            "standardized_mean_error":z.tolist()}


def main():
    begin=time.perf_counter()
    g=historical_triangle()
    sky=gauss_legendre_sky(6,12,frame_id=g.frame_id)
    axis=SampleAxis(4096.,4096)
    f=np.fft.rfftfreq(axis.sample_count,1/axis.sample_rate_hz)
    active=np.flatnonzero((f>=8)&(f<=1500))
    params=dict(peak_hz=30.,omega_peak=1e-10,break_ratio=.3,intermediate_slope=1.)
    b=project_phase_transition(g,f[active],sky,**params,hubble_s_inv=2.2e-18,basis="null",workers=4)
    t=time.perf_counter()
    sampler=IndependentSkyObservation(b,g,sky,axis,20261229,workers=4)
    preparation=time.perf_counter()-t
    assert np.array_equal(sampler.draw_fourier(0,workers=1),sampler.draw_fourier(0,workers=4))
    cropped_axis=SampleAxis(axis.sample_rate_hz,1536)
    start_sample=173
    full_expected=b.spectrum.values
    cropped_expected=sampler.expected_periodogram(start_sample=start_sample,
                                                   sample_count=cropped_axis.sample_count).values
    nreal=256
    full=np.zeros_like(full_expected)
    cropped=np.zeros_like(cropped_expected)
    full_ratios=[]
    cropped_ratios=[]
    full_auto=np.diagonal(full_expected,axis1=1,axis2=2).real
    cropped_auto=np.diagonal(cropped_expected,axis1=1,axis2=2).real
    max_parseval=0.
    t=time.perf_counter()
    for i in range(nreal):
        values=sampler.draw_time_series(i,workers=4)
        p=periodogram(values,axis,sampler.channels,Observable.STRAIN).spectrum.values
        full+=p[active]
        x=values[start_sample:start_sample+cropped_axis.sample_count]
        q=periodogram(x,cropped_axis,sampler.channels,Observable.STRAIN).spectrum.values
        cropped+=q
        full_ratios.append(np.mean(np.diagonal(p[active],axis1=1,axis2=2).real/full_auto,axis=0))
        cropped_ratios.append(np.mean(np.diagonal(q,axis1=1,axis2=2).real/cropped_auto,axis=0))
        for data,csd,a in ((values,p,axis),(x,q,cropped_axis)):
            ms=np.mean(data**2,axis=0)
            integrated=np.sum(np.diagonal(csd,axis1=1,axis2=2).real,axis=0)*a.sample_rate_hz/a.sample_count
            max_parseval=max(max_parseval,float(np.max(abs(integrated/ms-1))))
    ensemble_s=time.perf_counter()-t
    ef=error(full/nreal,full_expected)
    ec=error(cropped/nreal,cropped_expected)
    # Finite Gaussian-ensemble errors, not deterministic response tolerance.
    # Many correlated cropped bins are scored but not counted as independent.
    assert ef["rms_auto_scaled"]<.105 and ef["max_auto_scaled"]<.48
    assert ec["rms_auto_scaled"]<.11 and ec["max_auto_scaled"]<.55
    assert max_parseval<1e-12
    print(json.dumps({
        "manifest":sampler.manifest(0,start_sample=start_sample,sample_count=cropped_axis.sample_count),
        "realization_ids":[0,nreal-1],"active_bins":len(active),
        "active_band_hz":[float(f[active[0]]),float(f[active[-1]])],
        "sky_nodes":len(sky.k),"coefficient_cube_bytes":sampler.coefficient_cube_bytes,
        "transfer_bytes":sampler.transfer_bytes,"full_grid_error":ef,"cropped_grid_error":ec,
        "independent_full_record_mean_diagnostic":realization_mean_diagnostic(full_ratios),
        "independent_cropped_record_mean_diagnostic":realization_mean_diagnostic(cropped_ratios),
        "max_relative_parseval_error":max_parseval,"preparation_s":preparation,
        "ensemble_s":ensemble_s,"whole_pilot_s":time.perf_counter()-begin,
        "peak_rss_kib":resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "scope":"periodic Gaussian latent source, static ideal bare Michelson; no site/cavity/noise or general independent cropped frequency bins"
    },indent=2))


if __name__=="__main__":
    main()
