# SPDX-License-Identifier: GPL-3.0-only
"""Controlled finite-arm background projection, not a sensitivity forecast."""
import json
import resource
import time
import numpy as np
from gw_core.sky import gauss_legendre_sky
from gw_cosmology.spectra import phase_transition_omega,omega_to_strain_psd
from et_instrument.finite_arm import historical_triangle
from et_instrument.finite_arm_reference import isotropic_reference
from et_cosmology.projection import project_phase_transition


def main():
    start=time.perf_counter()
    g=historical_triangle()
    sky=gauss_legendre_sky(24,48,frame_id=g.frame_id)
    f=np.geomspace(1.,3000.,128)
    params=dict(peak_hz=30.,omega_peak=1e-10,break_ratio=.3,intermediate_slope=1.)
    h=2.2e-18
    t=time.perf_counter()
    p=project_phase_transition(g,f,sky,**params,hubble_s_inv=h,basis="null",workers=1)
    elapsed1=time.perf_counter()-t
    t=time.perf_counter()
    q=project_phase_transition(g,f,sky,**params,hubble_s_inv=h,basis="null",workers=4)
    elapsed4=time.perf_counter()-t
    assert np.array_equal(p.spectrum.values,q.spectrum.values)
    omega=np.array([phase_transition_omega(hz,**params) for hz in f])
    sh=np.array([omega_to_strain_psd(hz,om,h) for hz,om in zip(f,omega)])
    ref=sh[:,None,None]*isotropic_reference(g,f,sky,basis="null",n_path=32)
    scale=np.max(np.abs(ref),axis=(1,2))
    error=float(np.max(np.abs(ref-p.spectrum.values)/scale[:,None,None]))
    source_error=float(np.max(np.abs(p.total_strain_psd/sh-1)))
    assert error<1e-12 and source_error<1e-12
    print(json.dumps({
        "manifest":p.manifest(),"frequency_bounds_hz":[float(f[0]),float(f[-1])],
        "sky_nodes":len(sky.k),"max_auto_scaled_independent_csd_error":error,
        "max_relative_total_strain_psd_error":source_error,
        "native_output_serialization_budget_bytes":2*304*len(f),
        "native_1_worker_s":elapsed1,"native_4_workers_s":elapsed4,
        "whole_pilot_s":time.perf_counter()-start,
        "peak_rss_kib":resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "scope":"signal-only phenomenological spectrum, historical ideal bare Michelson; not forecast or measured noise"
    },indent=2))


if __name__=="__main__":
    main()
