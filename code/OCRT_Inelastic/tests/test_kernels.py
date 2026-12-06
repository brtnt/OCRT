"""Independent analytic/reference checks for the inelastic kernels."""
import csv
import json
import unittest
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose as close
from scipy.integrate import quad
from scipy.interpolate import lagrange
from scipy.special import ndtr

from ocrt_inelastic import Options, make_plan, kernels as k
from ocrt_inelastic.units import wavelength_to_nm, density_to_per_nm, energy_to_photons, photons_to_energy

FIX = Path(__file__).resolve().parent / "fixtures"


def rows(name):
    with (FIX / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def rotation(dir_in, dir_out):
    # Independent basis projection, using dot products of transverse axes.
    def frame(d):
        mu, phi = d
        kvec = np.array([np.sqrt(1-mu**2)*np.cos(phi), np.sqrt(1-mu**2)*np.sin(phi), mu])
        return kvec, np.array([-np.sin(phi), np.cos(phi), 0])
    a, ei = frame(dir_in)
    b, eo = frame(dir_out)
    n = np.cross(a, b)
    n = ei if np.linalg.norm(n) < 1e-13 else n/np.linalg.norm(n)
    def basis(e, v):
        c, s = n @ e, n @ np.cross(v, e)
        return np.array([[1,0,0],[0,c*c-s*s,2*c*s],[0,-2*c*s,c*c-s*s]])
    u = np.clip(a @ b, -1., 1.)
    rho = .17
    scale = 3/(4*(1+2*rho))
    p = scale*np.array([[1+3*rho+(1-rho)*u*u, (1-rho)*(u*u-1), 0],
                        [(1-rho)*(u*u-1), (1-rho)*(1+u*u), 0], [0,0,2*(1-rho)*u]])
    return basis(eo,b).T @ p @ basis(ei,a)


class KernelTests(unittest.TestCase):
    def test_U01_units(self):
        close(wavelength_to_nm([.4,.55],"um"), [400.,550.])
        close(density_to_per_nm([1000.,500.],"um"), [1.,.5])
        p = energy_to_photons([1.,2.], [400.,600.])
        close(p, np.array([400e-9,1200e-9])/(6.62607015e-34*299792458.), rtol=2e-15)
        close(photons_to_energy(p,[400.,600.]), [1.,2.], rtol=2e-15)
        with self.assertRaises(ValueError): wavelength_to_nm([410.],"m")

    def test_U02_chl_gaussian(self):
        for lo, hi in [(330,1100),(675,699),(685,700)]:
            actual = quad(k.chl_density, lo, hi, epsabs=1e-13)[0]
            close(actual, ndtr((hi-685)/10.6)-ndtr((lo-685)/10.6), atol=1e-13)
        self.assertGreater(k.chl_density(680), 0)

    def test_U03_morrison_fixture(self):
        fixture = rows("CHL_MORRISON_FIXTURES.csv")
        self.assertEqual(len(fixture), 8)
        for row in fixture:
            fields = list(row.values())
            close(k.morrison(*map(float, fields[:6])), float(fields[6]), rtol=1e-10, atol=1e-14)
        self.assertLess(k.morrison(2000,.03,.09,55,634,.35), .03)

    def test_U05_cdom_knots(self):
        fixture = rows("CDOM_KERNEL_KNOT_FIXTURES.csv")
        self.assertEqual(len(fixture), 40)
        for r in fixture:
            ex, em, eta, energy = map(float, r.values())
            v = k.cdom_eta(ex, em)
            close([v,v*ex/em], [eta,energy], rtol=1e-10, atol=1e-14)

    def test_U06_linear_interpolation(self):
        ref = json.loads((FIX/"CDOM_REFERENCE_PARAMETERS.json").read_text(encoding="utf-8-sig"))
        knots = ref["excitation_wavelength_nm"]
        for ex, em in [(340.,421.),(420.,601.),(480.,620.)]:
            linear = quad_interp = 0.
            for sample in ref["samples"].values():
                shape = sample["weight"]*np.exp(-((1/em-sample["A1"]/ex-sample["B1"])/
                        (.6*(sample["A2"]/ex+sample["B2"])))**2)
                linear += shape*np.interp(ex, knots, sample["A0"])
                near = np.sort(np.argsort(abs(np.asarray(knots)-ex), kind="stable")[:3])
                quad_interp += shape*lagrange(np.array(knots)[near],np.array(sample["A0"])[near])(ex)
            close(k.cdom_eta(ex,em),linear,rtol=1e-10,atol=1e-14)
            self.assertGreater(abs(quad_interp-linear), 1e-10)
        self.assertTrue(np.isnan(k.cdom_eta(310,450)))
        self.assertGreater(k.cdom_eta(450,400),0)  # no emission Stokes gate

    def test_U07_raman_mass_and_phase(self):
        low, high = k.SHIFT_LIMITS
        full = quad(k.shift_density, low, high, epsabs=1e-13)[0]
        missed = k.shift_mass(0.,low)+k.shift_mass(high,np.inf)
        self.assertLess(missed,1e-10)
        close(full+missed, 1., rtol=0, atol=1e-13)
        close(k.shift_mass(2960.,3800.), .9996023745, atol=1e-10, rtol=0)
        close(quad(lambda u: 2*np.pi*k.phase(u)[0,0],-1,1)[0],4*np.pi,rtol=2e-15)
        close(k.raman_removal(488.),2.9075314265014597e-4,rtol=0,atol=1e-18)
        # Bray et al. measured photons emitted at 620-700 nm for a 532 nm pump.
        detected = k.shift_mass(1e7*(1/532.-1/620.), 1e7*(1/532.-1/700.))
        close(k.raman_removal(532.)*detected,1.84e-4,rtol=1e-12,atol=0)

    def test_U08_single_photon_budget(self):
        lo, hi = k.SHIFT_LIMITS
        for ex in (330.,488.,750.,900.):
            out_min,out_max=1/(1/ex-np.array([lo,hi])/1e7)
            b = k.raman_removal(ex)
            photon = quad(lambda em:k.raman_photon_density(ex,em),out_min,out_max,epsabs=1e-12)[0]
            energy = quad(lambda em:k.raman_photon_density(ex,em)*ex/em,out_min,out_max,epsabs=1e-12)[0]
            close(photon,k.shift_mass(lo,hi),rtol=1e-10)
            emitted = quad(lambda em: energy_to_photons(b*k.raman_photon_density(ex,em)*ex/em,em),
                           out_min,out_max,epsabs=1.)[0]
            close(emitted,b*energy_to_photons(1.,ex)*k.shift_mass(lo,hi),rtol=1e-10)
            self.assertGreater(energy,0); self.assertLess(energy,photon)
            close(energy,quad(lambda t:k.shift_density(t)*(1-ex*t/1e7),lo,hi)[0],rtol=1e-10)

    def test_U09_wavelength_vs_shift(self):
        p = make_plan([330.,350.,370.,443.,685.,1100.],Options(raman="water"))
        # A linearly changing incident spectrum is reproduced exactly by interpolation.
        vals = p.raman_weights @ (1+.001*p.excitation_nm)
        low, high = k.SHIFT_LIMITS
        for em, measured in zip(p.output_nm, vals):
            def f(t):
                x = 1/(1/em+t/1e7)
                return k.shift_density(t)*k.raman_removal(x)*(x/em)**3*(1+.001*x)
            close(measured,quad(f,low,high,epsabs=1e-15)[0],rtol=1e-9,atol=1e-16)

    def test_U10_rotated_matrix(self):
        close(k.phase(-1)[0,1],0); close(k.phase(1)[0,1],0)
        self.assertLess(k.phase(0)[0,1],0); self.assertNotEqual(k.phase(0)[1,1],k.phase(0)[0,0])
        rng = np.random.default_rng(65)
        pairs = [([-.8,.25],[1.,1.35]),([1.,0.],[1.,.35]),([1.,.8],[-1.,1.1]),
                 ([.4,.3],[.4,.3]),([-.4,.3],[.4,np.pi+.3])]
        pairs += [([rng.uniform(-1,1),rng.uniform(-4,4)],[rng.uniform(-1,1),rng.uniform(-4,4)])
                  for _ in range(20)]
        for a,b in pairs:
            close(k.matrix(a,b),rotation(a,b),rtol=1e-10,atol=1e-14)

    def test_reference_excitation_examples(self):
        fixture = rows("RAMAN_EXCITATION_EXAMPLES.csv")
        for r in fixture:
            em, l, h, xmin, xmax = map(float, list(r.values())[:5])
            close(1/(1/em+np.array([h,l])/1e7),[xmin,xmax],rtol=1e-12)

