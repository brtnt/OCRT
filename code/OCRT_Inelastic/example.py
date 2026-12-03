"""Standalone example with a synthetic absolute elastic beam and two diffuse fields."""
import numpy as np
from ocrt_inelastic import ElasticField, SI, Options, compute_sources, make_plan


def example(backend="cpu", output_nm=None, step_nm=1.):
    wavelengths = [330., 370., 443., 555., 685., 865., 1100.] if output_nm is None else output_nm
    plan = make_plan(wavelengths, Options(chl="morrison", cdom="hawes", raman="water"), step_nm)
    z = np.array([0., 2., 6.])
    ex = plan.excitation_nm
    mu = np.array([-1., 1.]) / np.sqrt(3.)
    az = np.arange(4) * np.pi/2
    dirs = [[v, a] for v in mu for a in az]
    envelope = np.exp(-z[:, None]/8) * np.exp(-((ex[None, :]-520.)/320.)**2)
    diffuse = np.zeros((len(z), len(ex), len(dirs), 3))
    diffuse[..., 0] = .01 * envelope[:, :, None]
    beam = np.zeros((len(z), len(ex), 3))
    beam[..., 0] = .7 * envelope
    beam[..., 1] = .05 * envelope
    field = ElasticField(z, ex, SI, directions=dirs, solid_angle_sr=np.full(8,np.pi/2),
                         scattered_diffuse=diffuse, boundary_diffuse=.25*diffuse,
                         beam_stokes=beam, beam_direction=(-.8, .2),
                         a_phyto=.05*np.exp(-((ex-450.)/90.)**2),
                         a_cdom=.03*np.exp(-.015*(ex-440.)), water_absorption=.02,
                         water_elastic_scattering=.004,
                         water_absorption_class="true_absorption_excludes_raman")
    return compute_sources(plan, z, [[.6, 1.], [1., 0.]], field, backend=backend)


if __name__ == "__main__":
    r = example()
    print("Synthetic example | depth 2 m | outgoing (mu,phi) = (0.6,1 rad)")
    print("nm       Raman I        Chl I       CDOM I       total Q       total U  [W m-3 sr-1 nm-1]")
    for i, nm in enumerate(r.output_nm):
        print(f"{nm:4.0f} " + " ".join(f"{v:12.5e}" for v in (
            r.raman[1,i,0,0], r.chl[1,i,0,0], r.cdom[1,i,0,0], *r.total[1,i,0,1:])))

