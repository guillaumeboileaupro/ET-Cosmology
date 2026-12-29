# SPDX-License-Identifier: GPL-3.0-only
"""Controlled native signal + independent instrument + conditional C++ noise pilot."""
import json
import resource
import time

import numpy as np
from gw_core.contracts import SampleAxis
from gw_core.sky import gauss_legendre_sky
from gw_core.periodogram import periodogram, Observable
from et_instrument.finite_arm import historical_triangle
from et_instrument.network_basis import triangle_basis_matrix
from et_instrument.native_newtonian import body_wave_strain_csd_native
from et_instrument.witness_covariance import newtonian_network
from et_cosmology.projection import project_phase_transition
from et_cosmology.stochastic_sky import IndependentSkyObservation
from et_cosmology.mixture import MixedObservation, CALIBRATION


def main():
    begin=time.perf_counter()
    g=historical_triangle()
    sky=gauss_legendre_sky(6,12,frame_id=g.frame_id)
    axis=SampleAxis(2048.,2048)
    f=np.fft.rfftfreq(axis.sample_count,1/axis.sample_rate_hz)
    ix=np.flatnonzero((f>=8)&(f<=800))
    f=f[ix]
    b=project_phase_transition(g,f,sky,peak_hz=30.,omega_peak=1e-9,
        break_ratio=.3,intermediate_slope=1.,hubble_s_inv=2.2e-18,basis="null",workers=4)
    signal=IndependentSkyObservation(b,g,sky,axis,20261229,workers=4)
    # Explicit illustrative unequal, smooth detector power. Not ET-D.
    p=(1.+(f/100.)**2)[:,None]*np.array([2.,3.,5.])[None,:]*1e-52
    # Calibrated conditional synthetic velocity witness factors; two drivers,
    # nontrivial complex phase and signed relative transfer. Not site data.
    velocity=1e-8*(30./f)[:,None,None]*np.broadcast_to(
        [[1.,.3j],[.2+.4j,.7],[-.5,1.]],(len(f),3,2))
    transfer=np.broadcast_to(np.eye(3,dtype=complex),(len(f),3,3)).copy()
    transfer[:,1,1]=np.exp(2j*np.pi*f*.003)
    transfer[:,2,2]=-.8*np.exp(-2j*np.pi*f*.001)
    params=dict(density_kg_m3=2500.,p_fraction=.25)
    power=body_wave_strain_csd_native(f,np.ones(len(f)),**params).real
    modes=transfer @ (np.sqrt(power)[:,None,None]*velocity)
    mix=MixedObservation(signal,b.spectrum.frequencies,p,modes,g.identity(),CALIBRATION,
        "controlled-unequal-strain-psd-v1","conditional-cpp-body-wave-witness-v1")
    expected_cpp=newtonian_network(b.spectrum.frequencies,velocity,transfer,model="body",
                                  backend="cpp",**params).values
    w=triangle_basis_matrix()
    expected_cpp=w @ expected_cpp @ w.T
    scale=np.max(abs(expected_cpp),axis=(1,2))
    parity=float(np.max(abs(expected_cpp-mix.component_spectra[2].values)/scale[:,None,None]))
    assert parity<5e-14
    assert np.max(abs(mix.component_spectra[2].values.imag))>0.
    nreal=256
    crops=((0,2048,ix),(173,768,slice(None)))
    reports=[]
    expected=[]
    for start,n,index in crops:
        parts,total=mix.expected_periodogram(start_sample=start,sample_count=n)
        # Component and total expectations are evaluated on the matched
        # window, with both signs of frequency in the common reference.
        theory=np.array([v.values[index] for v in (*parts,total)])
        auto=np.diagonal(theory,axis1=-2,axis2=-1).real
        expected.append((theory,np.sqrt(auto)))
        reports.append(dict(sum=np.zeros_like(theory),cross=[],closure=0.,parseval=0.))
    for k in range(nreal):
        parts,x=mix.draw_observation(k,workers=4)
        for j,(start,n,index) in enumerate(crops):
            a=SampleAxis(axis.sample_rate_hz,n)
            samples=tuple(v[start:start+n] for v in (*parts,x))
            csd=np.array([periodogram(v,a,signal.channels,Observable.STRAIN).spectrum.values
                          for v in samples])
            r=reports[j]
            r["sum"]+=csd[:,index]
            # Three finite-record inter-population terms calculated directly
            # from FFT amplitudes, not by subtracting auto CSDs.
            z=np.fft.rfft(np.array(samples[:3]),axis=1)
            gfactor=np.full(z.shape[1],2/(a.sample_rate_hz*n))
            gfactor[0]/=2
            if n%2==0: gfactor[-1]/=2
            terms=[]
            for l,m in ((0,1),(0,2),(1,2)):
                c=z[l,:,:,None]*z[m,:,None,:].conj()
                terms.append((c+c.conj().swapaxes(1,2))*gfactor[:,None,None])
            cross=np.array(terms)
            total_scale=np.max(abs(csd[3]))
            r["closure"]=max(r["closure"],float(np.max(abs(csd[3]-csd[:3].sum(axis=0)
                                        -cross.sum(axis=0)))/total_scale))
            # Estimate residual cross-term expectation per independent record,
            # normalizing by total *theory* auto scales, never counting bins.
            root=expected[j][1][-1]
            norm=cross[:,index]/root[None,:,:,None]/root[None,:,None,:]
            r["cross"].append(norm.mean(axis=1))
            for v,c in zip(samples,csd):
                ms=np.mean(v*v,axis=0)
                inte=np.sum(np.diagonal(c,axis1=1,axis2=2).real,axis=0)*a.sample_rate_hz/n
                r["parseval"]=max(r["parseval"],float(np.max(abs(inte/ms-1))))
    results=[]
    for r,(theory,root) in zip(reports,expected):
        delta=(r["sum"]/nreal-theory)/root[:,:,:,None]/root[:,:,None,:]
        rms=np.sqrt(np.mean(abs(delta)**2,axis=(1,2,3)))
        # Every record provides one complex, frequency-averaged cross term.
        # Test real and imaginary means separately, excluding structurally
        # zero imaginary diagonal terms (and exact zeros).
        c=np.array(r["cross"])
        zscores=[]
        for v in (c.real,c.imag):
            se=v.std(axis=0,ddof=1)/np.sqrt(nreal)
            valid=se>0
            zscores.extend((v.mean(axis=0)[valid]/se[valid]).tolist())
        zmax=float(max(abs(np.array(zscores))))
        assert np.max(rms)<.14 and zmax<6.
        assert r["closure"]<3e-14 and r["parseval"]<2e-12
        results.append({"rms_auto_scaled":rms.tolist(),"max_cross_mean_se":zmax,
                        "max_relative_csd_closure":r["closure"],
                        "max_relative_parseval":r["parseval"]})
    print(json.dumps({"manifest":mix.manifest(0,start_sample=173,sample_count=768),
        "cpp_environment_parity":parity,"realizations":nreal,"active_bins":len(ix),
        "full":results[0],"crop":results[1],"elapsed_s":time.perf_counter()-begin,
        "peak_rss_kib":resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "scope":"synthetic instrument PSD and conditional C++ body-wave witnesses; no site/design qualification"},indent=2))


if __name__=="__main__":
    main()
