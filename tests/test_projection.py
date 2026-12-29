# SPDX-License-Identifier: GPL-3.0-only
import importlib.util
import os
import unittest

import numpy as np
from gw_core.sky import gauss_legendre_sky
from gw_cosmology.spectra import phase_transition_omega, omega_to_strain_psd
from et_instrument.finite_arm import historical_triangle, StaticNetworkGeometry
from et_instrument.finite_arm_reference import isotropic_reference
from et_instrument.newtonian_reference import isotropic_triangle_sgwb_csd
from et_cosmology.projection import project_omega, project_phase_transition

HAS_NATIVE=importlib.util.find_spec("et_cosmology_native") is not None
H0=2.2e-18


class ContractTest(unittest.TestCase):
    def setUp(self):
        self.g=historical_triangle()
        self.sky=gauss_legendre_sky(12,24,frame_id=self.g.frame_id)

    def test_bad_grid_scalar_source_and_budget_before_native(self):
        for f,omega in (([0.],[1e-8]),([2.,1.],[1.,1.]),([1.],[1.,2.]),([1.],[-1.]),([1.],[complex(1,1)])):
            with self.assertRaises(ValueError):
                project_omega(self.g,f,self.sky,omega,hubble_s_inv=H0)
        with self.assertRaises(ValueError):
            project_omega(self.g,[1.],self.sky,[1e-8],hubble_s_inv=0.)
        with self.assertRaises(ValueError):
            project_omega(self.g,[1.],self.sky,[1e-8],hubble_s_inv=H0,max_output_bytes=607)
        with self.assertRaises(ValueError):
            project_omega(self.g,[1.],gauss_legendre_sky(4,8),[1e-8],hubble_s_inv=H0)
        with self.assertRaises(ValueError):
            project_omega(self.g,[1.],self.sky,[1e-8],hubble_s_inv=H0,basis="AET")


class NativeTest(unittest.TestCase):
    def setUp(self):
        if not HAS_NATIVE:
            if os.environ.get("ET_COSMOLOGY_REQUIRE_NATIVE")=="1":
                self.fail("native ET cosmology projection required")
            self.skipTest("Rust extension unavailable")
        self.g=historical_triangle()
        self.sky=gauss_legendre_sky(12,24,frame_id=self.g.frame_id)

    def test_zero_and_long_wavelength_normalization(self):
        f=np.array([.001,.002,.003])
        omega=np.array([0.,1e-8,3e-8])
        p=project_omega(self.g,f,self.sky,omega,hubble_s_inv=H0)
        expected=isotropic_triangle_sgwb_csd(f,omega,hubble_s_inv=H0)
        self.assertTrue(np.all(p.spectrum.values[0]==0.))
        self.assertTrue(np.all(p.spectrum.values[1:,0,0].real>0.))
        scale=np.max(np.abs(expected[1:]),axis=(1,2))
        self.assertLess(np.max(np.abs(p.spectrum.values[1:]-expected[1:])/scale[:,None,None]),2e-12)
        self.assertEqual(p.spectrum.amplitude_unit,"strain")
        self.assertEqual(p.spectrum.channels,("ET1","ET2","ET3"))
        self.assertEqual(p.manifest()["geometry_id"],self.g.identity())
        self.assertFalse(p.omega.flags.writeable)
        doubled=project_omega(self.g,f,self.sky,omega,hubble_s_inv=2*H0)
        np.testing.assert_allclose(doubled.spectrum.values,4*p.spectrum.values,rtol=3e-13,atol=1e-55)

    def test_finite_arm_oracle_and_native_null_power(self):
        f=np.array([1.,10.,100.,1000.,3000.])
        omega=np.geomspace(1e-10,1e-7,len(f))
        # Unequal arm and translated beam splitter, not a nominal design substitution.
        positions=self.g.positions_m.copy()
        positions[0,1]=positions[0,0]+.8*(positions[0,1]-positions[0,0])
        positions[1]+=np.array([1200.,-50.,370.])
        g=StaticNetworkGeometry(positions,self.g.frame_id,"controlled-unequal-geometry")
        expected_sh=3*H0**2*omega/(2*np.pi**2*f**3)
        for basis in ("detector","null"):
            p=project_omega(g,f,self.sky,omega,hubble_s_inv=H0,basis=basis,workers=1)
            q=project_omega(g,f,self.sky,omega,hubble_s_inv=H0,basis=basis,workers=4)
            self.assertTrue(np.array_equal(p.spectrum.values,q.spectrum.values))
            self.assertTrue(np.array_equal(p.response.values,q.response.values))
            r=isotropic_reference(g,f,self.sky,basis=basis,n_path=48)
            ref=expected_sh[:,None,None]*r
            scale=np.max(np.abs(ref),axis=(1,2))
            self.assertLess(np.max(np.abs(p.spectrum.values-ref)/scale[:,None,None]),1e-12)
            np.testing.assert_allclose(p.total_strain_psd,expected_sh,rtol=3e-13,atol=0.)
            self.assertEqual(p.manifest()["sky_id"],self.sky.identity())
        p=project_omega(self.g,f,self.sky,omega,hubble_s_inv=H0,basis="null")
        self.assertGreater(p.spectrum.values[-1,2,2].real,0.)
        self.assertLess(p.spectrum.values[0,2,2].real/p.spectrum.values[0,0,0].real,1e-23)

    def test_double_break_pinned_reference(self):
        f=np.geomspace(1.,1000.,13)
        params=dict(peak_hz=30.,omega_peak=1e-10,break_ratio=.3,intermediate_slope=1.)
        p=project_phase_transition(self.g,f,self.sky,**params,hubble_s_inv=H0,workers=4)
        expected=np.array([phase_transition_omega(x,**params) for x in f])
        sh=np.array([omega_to_strain_psd(x,y,H0) for x,y in zip(f,expected)])
        np.testing.assert_allclose(p.omega,expected,rtol=2e-13,atol=0.)
        np.testing.assert_allclose(p.total_strain_psd,sh,rtol=2e-13,atol=0.)
        self.assertEqual(p.manifest()["model_parameters"],params)
        with self.assertRaises(ValueError):
            project_phase_transition(self.g,f,self.sky,**(params|{"break_ratio":2.}),hubble_s_inv=H0)
