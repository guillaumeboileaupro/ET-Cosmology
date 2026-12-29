# SPDX-License-Identifier: GPL-3.0-only
import importlib.util
import os
import unittest
from dataclasses import replace

import numpy as np
from gw_core.contracts import FrequencyAxis, SampleAxis
from gw_core.sky import gauss_legendre_sky
from gw_core.periodogram import periodogram, Observable
from et_instrument.finite_arm import historical_triangle
from et_instrument.network_basis import triangle_basis_matrix
from et_cosmology.projection import project_omega
from et_cosmology.stochastic_sky import IndependentSkyObservation
from et_cosmology.mixture import MixedObservation, CALIBRATION

NATIVE = all(importlib.util.find_spec(m) is not None for m in
             ("et_cosmology_native", "et_instrument_rust_native"))


class MixtureTests(unittest.TestCase):
    def setUp(self):
        if not NATIVE:
            if os.environ.get("ET_COSMOLOGY_REQUIRE_NATIVE") == "1":
                self.fail("native ET and cosmology extensions required")
            self.skipTest("native extensions unavailable")
        self.g = historical_triangle()
        self.sky = gauss_legendre_sky(3, 8, frame_id=self.g.frame_id)
        self.axis = SampleAxis(256., 128)
        self.idx = np.array([4, 8, 24, 49])
        self.f = np.fft.rfftfreq(128, 1/256.)[self.idx]
        self.p = np.broadcast_to(np.array([1., 2., 4.])*1e-49, (4,3)).copy()
        self.mode = 1e-25*np.broadcast_to([[1., 2j], [1j, 0.], [-1., 3.]], (4,3,2)).copy()
        self.m = self.make()

    def make(self, basis="null"):
        b = project_omega(self.g, self.f, self.sky, np.full(4,1e-8),
                          hubble_s_inv=2.2e-18, basis=basis)
        s = IndependentSkyObservation(b, self.g, self.sky, self.axis, 42)
        return MixedObservation(s, b.spectrum.frequencies, self.p, self.mode,
                                self.g.identity(), CALIBRATION, "synthetic-p", "synthetic-b")

    def test_native_factors_covariance_and_phase(self):
        w = triangle_basis_matrix()
        detector = self.make("detector")
        for m, rotation in ((detector, np.eye(3)), (self.m, w)):
            p = np.eye(3)[None,:,:]*self.p[:,None,:]
            b = self.mode @ self.mode.conj().swapaxes(1,2)
            for i, a in enumerate((p, b),1):
                expected = rotation @ a @ rotation.T
                np.testing.assert_allclose(m.component_spectra[i].values, expected,
                                           rtol=2e-14, atol=1e-62)
            self.assertGreater(abs(m.component_spectra[2].values.imag).max(), 0.)
        # Same latent RNG calls in the two bases; compare projected noise
        # amplitudes, not a basis-specific covariance factorization.
        x = detector.draw_components_fourier(7)
        y = self.m.draw_components_fourier(7)
        for a,b in zip(x[1:],y[1:]):
            np.testing.assert_allclose(a @ w.T,b,rtol=3e-14,atol=2e-36)
        for a,b in zip(y,self.m.draw_components_fourier(7,workers=4)):
            np.testing.assert_array_equal(a,b)
        np.testing.assert_array_equal(y[0],self.m.signal.draw_fourier(7))
        for a in y:
            self.assertTrue(np.all(a[np.setdiff1d(np.arange(65),self.idx)] == 0))
        self.assertFalse(np.array_equal(y[1], self.m.draw_components_fourier(8)[1]))
        self.assertFalse(np.array_equal(y[1],replace(self.m,component_id=1).draw_components_fourier(7)[1]))

    def test_additive_closure_and_exact_crop(self):
        m=self.m
        parts,x=m.draw_observation(5)
        crop_parts,crop=m.draw_observation(5,start_sample=13,sample_count=63)
        for a,b in zip((*parts,x),(*crop_parts,crop)):
            np.testing.assert_array_equal(a[13:76],b)
        np.testing.assert_array_equal(x,parts[0]+parts[1]+parts[2])
        for series, axis in ((parts,self.axis),(crop_parts,SampleAxis(256.,63))):
            csd=lambda v:periodogram(v,axis,m.signal.channels,Observable.STRAIN).spectrum.values
            total=csd(sum(series))
            f=np.fft.rfft(np.array(series),axis=1)
            w=np.full(f.shape[1],2/(axis.sample_rate_hz*axis.sample_count))
            w[0]/=2
            if axis.sample_count%2==0: w[-1]/=2
            pair=np.zeros_like(total)
            for i,j in ((0,1),(0,2),(1,2)):
                c=f[i,:,:,None]*f[j,:,None,:].conj()
                pair+=w[:,None,None]*(c+c.conj().swapaxes(1,2))
            np.testing.assert_allclose(total,sum(csd(a) for a in series)+pair,
                                       rtol=1e-12,atol=1e-61)
            self.assertGreater(np.max(abs(pair)),0.)
        _,full=m.expected_periodogram()
        np.testing.assert_allclose(full.values[self.idx],m.spectrum.values,
                                   rtol=2e-12,atol=1e-61)
        _,cropped=m.expected_periodogram(start_sample=13,sample_count=63)
        self.assertEqual(len(cropped.values),32)

    def test_invalid_zero_and_identity(self):
        for kwargs in (dict(geometry_id="another"),dict(calibration_id="other"),
                       dict(frequencies=FrequencyAxis(tuple(self.f+1))),
                       dict(independent_strain_psd=-self.p),
                       dict(environmental_strain_asd=self.mode[:,:,:0]),
                       dict(max_noise_bytes=1),dict(component_id=-1)):
            with self.assertRaises(ValueError): replace(self.m,**kwargs)
        zero=replace(self.m,independent_strain_psd=np.zeros_like(self.p),
                     environmental_strain_asd=np.zeros_like(self.mode))
        parts,total=zero.draw_observation(3)
        np.testing.assert_array_equal(parts[1],0.)
        np.testing.assert_array_equal(parts[2],0.)
        np.testing.assert_array_equal(total,parts[0])
        manifest=self.m.manifest(7,start_sample=13,sample_count=63)
        self.assertEqual(manifest["noise_spawn_keys"],[[2,0,7,0],[2,0,7,1]])
        self.assertEqual(manifest["signal"]["latent"]["spawn_prefix"],[1,0])
        with self.assertRaises(ValueError): self.m.draw_observation(1,start_sample=100,sample_count=29)
        with self.assertRaises(ValueError): self.m.manifest(-1)
