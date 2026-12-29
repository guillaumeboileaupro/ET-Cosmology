# SPDX-License-Identifier: GPL-3.0-only
import importlib.util
import os
import unittest

import numpy as np
from gw_core.contracts import SampleAxis
from gw_core.sky import gauss_legendre_sky
from gw_core.sky_stochastic import IndependentSkySampler
from gw_core.periodogram import periodogram, Observable
from et_instrument.finite_arm import historical_triangle
from et_instrument.finite_arm_reference import directional_reference
from et_cosmology.projection import project_omega
from et_cosmology.stochastic_sky import IndependentSkyObservation

NATIVE=(importlib.util.find_spec("et_cosmology_native") is not None
        and importlib.util.find_spec("et_instrument_rust_native") is not None)


class SkyObservationTests(unittest.TestCase):
    def setUp(self):
        if not NATIVE:
            if os.environ.get("ET_COSMOLOGY_REQUIRE_NATIVE")=="1":
                self.fail("both Rust projection and frozen sky binding required")
            self.skipTest("native ET/cosmology extensions unavailable")
        self.g=historical_triangle()
        self.sky=gauss_legendre_sky(3,8,frame_id=self.g.frame_id)
        self.axis=SampleAxis(4096.,257)
        self.f=np.fft.rfftfreq(self.axis.sample_count,1/self.axis.sample_rate_hz)
        self.idx=np.array([1,4,50,100,128])
        self.omega=np.array([1e-8,0.,1e-9,2e-9,1e-10])
        self.b=project_omega(self.g,self.f[self.idx],self.sky,self.omega,
                             hubble_s_inv=2.2e-18,basis="null")
        self.s=IndependentSkyObservation(self.b,self.g,self.sky,self.axis,42,workers=4)

    def test_exact_independent_realization_and_odd_grid(self):
        psd=np.zeros(len(self.f));psd[self.idx]=self.b.total_strain_psd
        drivers=IndependentSkySampler(self.axis,psd,self.sky,42,(1,0))
        expected=np.zeros((len(self.f),3),complex)
        absolute_scale=np.zeros(len(self.f))
        from et_instrument.network_basis import triangle_basis_matrix
        w=triangle_basis_matrix()
        for node,(k,u,v) in enumerate(zip(self.sky.k,self.sky.u,self.sky.v)):
            r=directional_reference(self.g,self.f[self.idx],k=k,u=u,v=v,
                                    frame_id=self.g.frame_id,basis="detector")
            z=drivers.draw_node(5,node)[self.idx]
            expected[self.idx]+=np.einsum("fcp,fp->fc",w@r,z)
            # Condition the cancellation error on the independently computed
            # sum of absolute detector/polarization contributions, not on
            # the nearly vanishing N amplitude (which scales as f^3).
            absolute_scale[self.idx]+=np.einsum("fcp,fp->f",abs(r),abs(z))
        actual=self.s.draw_fourier(5,workers=4)
        scale=absolute_scale>0
        residual=np.max(abs(actual-expected),axis=1)
        self.assertTrue(np.all(residual[~scale]==0.))
        self.assertLess(float(np.max(residual[scale]/absolute_scale[scale])),
                        128*np.finfo(float).eps)
        # Keep a relative active-channel check independently of the null.
        active_scale=np.max(abs(expected[:,:2]),axis=0)
        self.assertLess(float(np.max(abs(actual[:,:2]-expected[:,:2])/active_scale)),5e-13)
        self.assertTrue(np.array_equal(actual,self.s.draw_fourier(5,workers=1)))
        self.assertFalse(np.array_equal(actual,self.s.draw_fourier(6)))
        self.assertTrue(np.all(actual[0]==0.))
        self.assertTrue(np.any(actual[-1]!=0.)) # odd highest bin is complex
        self.assertTrue(np.all(actual[self.idx[1]]==0.))
        record=self.s.draw_time_series(5)
        np.testing.assert_allclose(np.fft.rfft(record,axis=0),actual,atol=2e-13*np.max(abs(actual)),rtol=2e-13)
        np.testing.assert_array_equal(self.s.draw_observation(5,start_sample=17,sample_count=91),record[17:108])
        manifest=self.s.manifest(5,start_sample=17,sample_count=91)
        self.assertEqual(manifest["latent"]["spawn_prefix"],[1,0])
        self.assertEqual(manifest["observation_samples"],91)

    def test_expected_window_and_zero_signal(self):
        full=self.s.expected_periodogram()
        actual=full.values[self.idx]
        expected=self.b.spectrum.values
        scale=np.max(abs(expected),axis=(1,2))
        np.testing.assert_allclose(actual,expected,rtol=2e-12,atol=2e-14*np.max(scale))
        # Nonzero out-of-band leakage on a shorter observation; compare an
        # exact direct DFT expectation on this deliberately sparse grid.
        n=91
        t=np.arange(n)/self.axis.sample_rate_hz
        f=np.fft.rfftfreq(n,1/self.axis.sample_rate_hz)
        pos=np.exp(2j*np.pi*(self.f[self.idx][None,:]-f[:,None])[:,:,None]*t).sum(axis=-1)
        neg=np.exp(2j*np.pi*(-self.f[self.idx][None,:]-f[:,None])[:,:,None]*t).sum(axis=-1)
        df=self.axis.sample_rate_hz/self.axis.sample_count
        oracle=df/2*(np.einsum("kl,lij->kij",abs(pos)**2,expected)
                     +np.einsum("kl,lij->kij",abs(neg)**2,expected.conj()))
        factors=np.full(len(f),2/(self.axis.sample_rate_hz*n));factors[0]/=2
        oracle*=factors[:,None,None]
        observed=self.s.expected_periodogram(start_sample=17,sample_count=n).values
        np.testing.assert_allclose(observed,oracle,rtol=3e-11,atol=1e-14*np.max(abs(oracle)))
        z=project_omega(self.g,self.f[self.idx],self.sky,np.zeros(len(self.idx)),
                        hubble_s_inv=2.2e-18,basis="null")
        zero=IndependentSkyObservation(z,self.g,self.sky,self.axis,42)
        np.testing.assert_array_equal(zero.draw_time_series(1),0.)

    def test_mismatch_budget_namespace_and_crop(self):
        with self.assertRaises(ValueError):
            IndependentSkyObservation(self.b,self.g,self.sky,SampleAxis(4096.,258),42)
        with self.assertRaises(ValueError):
            IndependentSkyObservation(self.b,self.g,gauss_legendre_sky(4,8,frame_id=self.g.frame_id),self.axis,42)
        with self.assertRaises(ValueError):
            IndependentSkyObservation(self.b,self.g,self.sky,self.axis,42,max_latent_bytes=1)
        with self.assertRaises(ValueError):
            IndependentSkyObservation(self.b,self.g,self.sky,self.axis,42,max_record_bytes=1)
        with self.assertRaises(ValueError):
            self.s.draw_observation(1,start_sample=250,sample_count=10)
        other=IndependentSkyObservation(self.b,self.g,self.sky,self.axis,42,component_id=1)
        self.assertFalse(np.array_equal(self.s.draw_fourier(1),other.draw_fourier(1)))
