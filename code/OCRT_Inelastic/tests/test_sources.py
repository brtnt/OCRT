import unittest
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from numpy.testing import assert_allclose as close
from scipy.integrate import quad

from ocrt_inelastic import (ElasticField, SI, YieldProfile, Morrison, Options, compute_sources,
                             make_plan, raman_budget)
from ocrt_inelastic import kernels as k
from ocrt_inelastic.spectral import trap_weights
from ocrt_inelastic.units import PHOTONS_PER_J_NM, PAR_FACTOR


Z = np.array([0., 4.])
OUT = [[.6,.25], [1.,0.], [1.,.8], [-.4,2.1]]


def beam_field(x):
    x = np.asarray(x)
    e = (1.-.07*Z[:,None])*(1.+.0003*x[None,:])
    beam = e[...,None]*np.array([1.,.13,-.07])
    return ElasticField(Z,x,SI,beam_stokes=beam,beam_direction=(-.7,.23),
                        a_phyto=.03,a_cdom=.016,water_absorption=.02,
                        water_elastic_scattering=.005,water_absorption_class="true_absorption_excludes_raman")


def scalar(plan):
    x = plan.excitation_nm
    return ElasticField(Z,x,SI,scalar_irradiance=np.ones((len(Z),len(x))),a_phyto=.03,a_cdom=.016)


class SourceTests(unittest.TestCase):
    def test_U04_prescribed_matches_constant_and_depth(self):
        opt = Options(chl="constant",constant_yield=.017)
        p, q = make_plan([685.],opt), make_plan([685.],Options(chl="prescribed"))
        f = beam_field(p.excitation_nm)
        z = np.array([.5,2.,4.])
        with TemporaryDirectory() as d:
            path = Path(d)/"profile.csv"
            path.write_text("depth_m,yield\n0,.017\n2,.017\n4,.017\n",encoding="utf-8")
            profile = YieldProfile.from_csv(path)
            a = compute_sources(p,z,OUT,f)
            b = compute_sources(q,z,OUT,f,yield_profile=profile)
        close(a.chl,b.chl,rtol=0,atol=0)
        close(a.chl[:,0,0,0]/a.chl[0,0,0,0],(1.-.07*z)/(1.-.07*z[0]),rtol=1e-13)
        close(YieldProfile([0,4],[0,.4]).at(z),[.05,.2,.4])
        with self.assertRaises(ValueError): compute_sources(q,[0.,5.],OUT,f,yield_profile=profile)
        with self.assertRaises(ValueError): compute_sources(q,Z,OUT,f,yield_profile=YieldProfile([0,2],[.1,.1]))

    def test_U11_absolute_fluorescence(self):
        em = np.arange(330.,1101.)
        p = make_plan(em,Options(chl="constant",cdom="hawes"))
        f = scalar(p)
        x = p.excitation_nm
        f.scalar_irradiance[:] = 0.
        f.scalar_irradiance[:,x==440.] = 1.
        s = compute_sources(p,Z,OUT,f)
        w = trap_weights(em)
        inc = .03*440*PHOTONS_PER_J_NM
        close(s.chl[0,em==685,0,0],.03*.02*(440/685)*k.chl_density(685)/(4*np.pi),rtol=1e-13)
        close((4*np.pi*s.chl[0,:,0,0]*em*PHOTONS_PER_J_NM)@w,inc*.02,rtol=1e-12)
        close(s.cdom[0,em==400,0,0],.016*k.cdom_eta(440.,400.)*(440/400)/(4*np.pi),rtol=1e-13)
        for name in ("chl","cdom"):
            src = getattr(s,name)
            self.assertEqual(np.count_nonzero(src[...,1:]),0)
            close(src[:,:,0],src[:,:,3],rtol=0,atol=0)
            budget = s.diagnostics[name+"_budget"]
            direct = quad(lambda v: k.chl_density(v)*.03*.02*440/v if name=="chl" else
                          .016*k.cdom_eta(440.,v)*440/v,330,1100,epsabs=1e-13)[0]
            close(budget["emitted_energy_W_m3"][0],direct,rtol=1e-6)
            self.assertLess(direct,budget["absorbed_energy_W_m3"][0])
        with self.assertRaises(ValueError): make_plan([1090],Options(cdom="hawes",efficiency_scale=10000.))
        # Emitted photon count alone is insufficient for an energy audit near band overlap.
        p = make_plan([685],Options(chl="constant",constant_yield=1.))
        f = scalar(p)
        f.scalar_irradiance[:]=0.
        f.scalar_irradiance[:,p.excitation_nm==690.]=1.
        with self.assertRaisesRegex(ValueError,"energy budget"): compute_sources(p,Z,OUT,f)

    def test_U12_reject_invalid_inputs(self):
        p = make_plan([440.,685.],Options(chl="constant"))
        f = beam_field(p.excitation_nm)
        bad_fields = [replace(f,convention=replace(SI,normalization="unit_sun")),
                      replace(f,convention=replace(SI,radiance="W m-2 sr-1 um-1")),
                      replace(f,convention=replace(SI,origin="total_with_inelastic")),
                      replace(f,a_phyto=None),replace(f,a_phyto=-.1),replace(f,beam_direction=(1.1,0)),
                      replace(f,beam_stokes=f.beam_stokes*np.array([1,100,0])),
                      replace(f,wavelength_nm=p.excitation_nm[1:])]
        for bad in bad_fields:
            with self.subTest(bad=type(bad)), self.assertRaises(ValueError):
                compute_sources(p,Z,OUT,bad)
        for fun in (lambda: make_plan([290]),lambda: make_plan([1101]),
                    lambda: Options(raman="fluorescence"),lambda: Options(chl="morrison",constant_yield=.02),
                    lambda: Options(cdom="hawes",efficiency_scale=-1.),
                    lambda: Morrison(Ek=0),lambda: Morrison(qI=2),lambda: Morrison(phi_min=float("nan")),
                    lambda: compute_sources(p,Z,OUT,f,backend="automatic"),
                    lambda: compute_sources(p,Z,OUT,f,yield_profile=YieldProfile([0],[.02])),
                    lambda: YieldProfile([0,1,1],[.1,.2,.3]).at(Z),
                    lambda: YieldProfile([1,4],[.1,.2]).at(Z)):
            with self.assertRaises(ValueError): fun()
        rp = make_plan([555.],Options(raman="water"))
        with self.assertRaisesRegex(ValueError,"Scalar-only"): compute_sources(rp,Z,OUT,scalar(rp))
        with self.assertRaisesRegex(ValueError,"classification"):
            compute_sources(rp,Z,OUT,replace(beam_field(rp.excitation_nm),water_absorption_class="unknown"))

    def test_380_excites_chl_but_is_outside_PAR(self):
        p = make_plan([685.],Options(chl="morrison"))
        f = scalar(p)
        f.scalar_irradiance[:] = 0.
        f.scalar_irradiance[:,p.excitation_nm==380.] = 1.
        s = compute_sources(p,Z,OUT,f)
        close(s.diagnostics["scalar_PAR_umol_m2_s"],0,atol=0)
        close(s.diagnostics["chl_yield"],.0105,rtol=1e-14)
        self.assertGreater(s.chl[0,0,0,0],0)
        f.scalar_irradiance[:]=1.
        s=compute_sources(p,Z,OUT,f)
        close(s.diagnostics["scalar_PAR_umol_m2_s"],PAR_FACTOR*(700**2-400**2)/2,rtol=1e-14)
        f.scalar_irradiance[:]=2.
        t=compute_sources(p,Z,OUT,f)
        self.assertLess(t.chl[0,0,0,0],2*s.chl[0,0,0,0])

    def test_absorption_ledger_and_red_escape(self):
        x = np.array([330.,488.,810.,1100.])
        b = np.array([k.raman_removal(v) for v in x])
        a = np.array([.02,.012,.2,2.])
        first = raman_budget(x,a,.004,"true_absorption_excludes_raman")
        second = raman_budget(x,a+b,.004,"absorption_includes_raman_loss")
        for name in first:
            close(first[name],second[name],rtol=1e-14,atol=1e-16)
        close(first["elastic_scattering"],.004)
        close(first["extinction"],a+.004+b)
        red = first["emission_above_1100_kernel_mass"]
        close(red[0],0); self.assertGreater(red[2],0); self.assertLess(red[2],1); close(red[-1],1,atol=1e-10)
        for mode,absorption in [("unknown",a),("absorption_includes_raman_loss",b*.5)]:
            with self.assertRaises(ValueError): raman_budget(x,absorption,.004,mode)

    def test_coverage_and_sparse_independence(self):
        opt = Options(raman="water")
        p = make_plan([330,350,370,443,1100],opt)
        d = p.raman_coverage
        self.assertTrue(all(r["status"] == "COMPLETE" for r in d))
        self.assertTrue(0 < d[2]["excitation_below_330_kernel_mass"] < 1)
        self.assertTrue(d[-1]["excitation_above_500_model_extension"])
        for v in d:
            close(v["retained_shift_kernel_mass"]+p.shift_cutoff_mass,1.,rtol=0,atol=2e-15)
            self.assertEqual(v["missing_shift_kernel_mass"],0.)
        close(d[0]["excitation_below_330_kernel_mass"],d[0]["retained_shift_kernel_mass"])
        f=beam_field(p.excitation_nm)
        s=compute_sources(p,Z,OUT,f)
        self.assertTrue((s.raman[:,:2,:,0]>0).all())
        for i in range(len(d)):
            sparse=make_plan([p.output_nm[i]],opt)
            one=compute_sources(sparse,Z,OUT,f)
            close(one.raman[:,0],s.raman[:,i],rtol=1e-13,atol=1e-18)
        self.assertGreater(s.raman[0,-1,0,0],0)
        self.assertGreater(p.excitation_nm.max(),800.)

    def test_fixed_bands_and_unique_elastic_samples(self):
        for mode in ("constant", "prescribed", "morrison"):
            p=make_plan([330.],Options(chl=mode))
            np.testing.assert_array_equal(p.excitation_nm,np.arange(370.,701.))
            np.testing.assert_array_equal(p.excitation_nm[p.chl_interval>0],np.arange(370.,691.))
            if mode=="morrison":
                np.testing.assert_array_equal(p.excitation_nm[p.par_weights>0],np.arange(400.,701.))
            else:
                self.assertFalse(p.par_weights.any())
        p=make_plan([1100.],Options(cdom="hawes"))
        np.testing.assert_array_equal(p.excitation_nm,np.arange(330.,491.))
        opt=Options(chl="constant",cdom="hawes",raman="water")
        np.testing.assert_array_equal(make_plan([443.],opt).elastic_solve_nm,np.arange(330.,701.))
        p=make_plan(np.arange(330.,1101.),opt)
        np.testing.assert_array_equal(p.excitation_nm,np.arange(291.,855.))
        np.testing.assert_array_equal(p.elastic_solve_nm,np.arange(291.,1101.))
        with self.assertRaisesRegex(ValueError,r"39 required excitation sample.*291 nm.*329 nm"):
            compute_sources(p,Z,OUT,beam_field(np.arange(330.,1101.)))

    def test_isolated_raman_intervals_and_irregular_outputs(self):
        opt=Options(raman="water")
        em=[1100.,330.,685.]
        p=make_plan(em,opt)
        np.testing.assert_array_equal(p.output_nm,em)
        expected=np.r_[291.:305.,536.:582.,761.:855.]
        np.testing.assert_array_equal(p.excitation_nm,expected)
        np.testing.assert_array_equal(p.elastic_solve_nm,np.unique(np.r_[expected,em]))
        s=compute_sources(p,Z,OUT,beam_field(p.excitation_nm))
        for i, wavelength in enumerate(em):
            q=make_plan([wavelength],opt)
            separate=compute_sources(q,Z,OUT,beam_field(q.excitation_nm))
            close(s.raman[:,i],separate.raman[:,0],rtol=1e-13,atol=1e-18)
        em=[443.3,330.1,601.7]
        p=make_plan(em,opt,step_nm=.7)
        separate=np.unique(np.concatenate([make_plan([v],opt,.7).excitation_nm for v in em]))
        np.testing.assert_array_equal(p.excitation_nm,separate)

    def test_duplicate_and_fractional_grid_samples_are_reused(self):
        opt=Options(cdom="hawes")
        request=np.array([443.1+2e-12,400.,443.1+2e-12])
        p=make_plan(request,opt,step_nm=.1)
        np.testing.assert_array_equal(p.output_nm,request[:2])
        np.testing.assert_array_equal(p.elastic_solve_nm,p.excitation_nm)
        supplied=np.arange(330.,490.05,.1)
        s=compute_sources(p,Z,OUT,beam_field(supplied))
        ref=compute_sources(p,Z,OUT,beam_field(p.excitation_nm))
        close(s.cdom,ref.cdom,rtol=1e-12,atol=1e-18)

    def test_fluorescence_absorption_only_inside_its_band(self):
        opt=Options(chl="constant",cdom="hawes",raman="water")
        p=make_plan([330.,443.,685.,1100.],opt)
        x=p.excitation_nm
        f=beam_field(x)
        ref=compute_sources(p,Z,OUT,f)
        phyto=np.where((x>=370.)&(x<=690.),f.a_phyto,np.nan)
        cdom=np.where((x>=330.)&(x<=490.),f.a_cdom,np.nan)
        same=compute_sources(p,Z,OUT,replace(f,a_phyto=phyto,a_cdom=cdom))
        close(same.total,ref.total,rtol=0,atol=0)
        phyto[x==370.]=np.nan
        with self.assertRaisesRegex(ValueError,"a_phyto"):
            compute_sources(p,Z,OUT,replace(f,a_phyto=phyto))

    def test_uv_raman_window_budget(self):
        x=np.array([291.,298.,304.,370.,800.,1100.])
        b=raman_budget(x,.02,.004,"true_absorption_excludes_raman")
        below,inside,above=[b[key] for key in ("emission_below_330_kernel_mass",
                            "emission_in_window_kernel_mass","emission_above_1100_kernel_mass")]
        low,high=k.SHIFT_LIMITS
        close(below+inside+above,k.shift_mass(low,high),rtol=0,atol=2e-15)
        self.assertEqual(inside[0],0.)
        self.assertTrue(0 < below[1] < 1)
        self.assertEqual(below[2],0.)
        self.assertEqual(inside[-1],0.)

    def test_diffuse_direct_additivity_and_meridian(self):
        p=make_plan([555.,685.],Options(chl="constant",cdom="hawes",raman="water"))
        f=beam_field(p.excitation_nm)
        dirs=[[u,a] for u in [-1/np.sqrt(3),1/np.sqrt(3)] for a in np.arange(4)*np.pi/2]
        vals=np.zeros((len(Z),len(p.excitation_nm),len(dirs),3))
        vals[...,0]=.2
        g=replace(f,beam_direction=None,beam_stokes=None,directions=dirs,solid_angle_sr=np.full(8,np.pi/2),
                  scattered_diffuse=.75*vals,boundary_diffuse=.25*vals)
        mixed=replace(g,beam_direction=f.beam_direction,beam_stokes=f.beam_stokes)
        rb,rd,r=map(lambda field:compute_sources(p,Z,OUT,field),(f,g,mixed))
        for tag in ("chl","cdom","raman"):
            close(getattr(r,tag),getattr(rb,tag)+getattr(rd,tag),rtol=1e-12,atol=1e-18)
        close(rd.diagnostics["scalar_irradiance_W_m2_nm"],.2*4*np.pi,rtol=1e-14)
        close(rd.raman[...,1:],0.,atol=1e-18)
        close(rd.raman[0,:,0,0],.2*p.raman_weights.sum(axis=1),rtol=1e-12)
        u,v=rb.raman[0,0,1],rb.raman[0,0,2]
        close(u[0],v[0],rtol=1e-14); close(np.hypot(*u[1:]),np.hypot(*v[1:]),rtol=1e-14)
        changed=replace(mixed,beam_direction=np.c_[np.full(len(p.excitation_nm),-.7),
                                                    .001*p.excitation_nm])
        self.assertGreater(np.max(abs(compute_sources(p,Z,OUT,changed).raman-r.raman)),1e-8)
        with self.assertRaisesRegex(ValueError,"solid-angle"): compute_sources(p,Z,OUT,replace(g,solid_angle_sr=np.ones(8)))

    def test_zero_scaling_and_components(self):
        em=[443.,685.]
        opt=Options(chl="constant",cdom="hawes",raman="water")
        p=make_plan(em,opt)
        f=beam_field(p.excitation_nm)
        s=compute_sources(p,Z,OUT,f)
        blank=compute_sources(make_plan(em),Z,OUT)
        self.assertFalse(blank.total.any())
        zero=compute_sources(p,Z,OUT,replace(f,beam_stokes=f.beam_stokes*0))
        self.assertFalse(zero.total.any())
        zero=compute_sources(p,Z,OUT,replace(f,a_phyto=0.,a_cdom=0.))
        self.assertFalse(zero.chl.any() or zero.cdom.any()); self.assertTrue(zero.raman.any())
        double=compute_sources(p,Z,OUT,replace(f,beam_stokes=2*f.beam_stokes))
        close(double.total,2*s.total,rtol=1e-14)
        for tag,mode in (("chl","constant"),("cdom","hawes"),("raman","water")):
            one=compute_sources(make_plan(em,Options(**{tag:mode})),Z,OUT,f)
            close(one.total,getattr(s,tag),rtol=1e-13,atol=1e-19)
        doubled=make_plan(em,replace(opt,constant_yield=.04,efficiency_scale=2))
        v=compute_sources(doubled,Z,OUT,f)
        close(v.chl,2*s.chl,rtol=1e-14); close(v.cdom,2*s.cdom,rtol=1e-14)
        zero=compute_sources(make_plan(em,replace(opt,constant_yield=0.,efficiency_scale=0.)),Z,OUT,f)
        self.assertFalse(zero.chl.any() or zero.cdom.any())

