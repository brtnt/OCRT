#ifndef OCRT_INELASTIC_H
#define OCRT_INELASTIC_H
#include <stddef.h>
#ifdef _WIN32
# ifdef OI_BUILD
#  define OI_API __declspec(dllexport)
# else
#  define OI_API __declspec(dllimport)
# endif
#else
# define OI_API
#endif
#ifdef __cplusplus
extern "C" {
#endif

/* ABI v1. Vacuum nm, Raman shifts in cm^-1, absorption/removal in m^-1.
   Point spectral kernels exclude quadrature weights and angular factor 1/(4*pi).
   Invalid physical inputs produce NaN for scalar functions. */
OI_API int oi_abi_version(void);
OI_API double oi_chl_density(double emission_nm);
OI_API double oi_morrison(double par, double phi_min, double phi_max,
                           double ek, double et, double qi);
OI_API double oi_cdom_eta(double excitation_nm, double emission_nm);
OI_API double oi_raman_removal(double excitation_nm);
OI_API double oi_shift_density(double shift);
OI_API double oi_shift_mass(double lower, double upper);
OI_API void oi_shift_limits(double limits[2]);
/* Exact excitation interval for one output, including the finite Raman tails.
   Output in [330,1100] nm. Round outward on the elastic sampling grid. */
OI_API int oi_raman_excitation_bounds(double emission_nm, double bounds[2]);
OI_API double oi_raman_photon_density(double excitation_nm, double emission_nm);
/* Each row uses arrays of length count; CDOM outputs photons/absorbed photon/nm.
   Raman outputs energy redistribution per incident energy, per m per emitted nm. */
OI_API void oi_cdom_row(double excitation_nm, const double *emission_nm,
                        size_t count, double *eta);
OI_API void oi_raman_row(double emission_nm, const double *excitation_nm,
                         size_t count, double *energy_kernel);
enum oi_component { OI_CHL=1, OI_CDOM=2, OI_RAMAN=4 };
/* Assemble integration weights on the unique increasing excitation grid.
   Cover each enabled Raman interval in full. For Chl, include 370, 400,
   690 and 700 nm. For CDOM, include 330 and 490 nm.
   Supply a count-element row per enabled component (NULL allowed if off).
   Chl weights exclude the yield. Fluorescence rows include 1/(4*pi).
   Raman weights multiply projected directional Stokes from oi_project.
   Returns 0 on success, -1 on a grid/option error. */
OI_API int oi_source_row(const double *excitation_nm, size_t count,
                         double emission_nm, unsigned flags, double cdom_scale,
                         double *chl, double *cdom, double *raman);
/* classification: 0 = true absorption excludes Raman, 1 = already included.
   Returns -1 on invalid convention or negative nonradiative absorption. */
OI_API int oi_water_loss(double excitation_nm, double absorption, double elastic,
                         int classification, double *nonradiative, double *extinction);
/* Row-major matrices on (I,Q,U). Angles use propagation cosine to +z (up)
   and azimuth in radians. The pole retains its specified meridian. */
OI_API void oi_raman_phase(double scattering_cosine, double phase[9]);
OI_API int oi_raman_matrix(double mu_in, double phi_in, double mu_out,
                           double phi_out, double matrix[9]);
/* For each independent row, apply solid angle weights and rotated Mueller
   matrices to diffuse Stokes radiance. For a beam, use a single row with
   weight one and its direction-integrated Stokes; includes 1/(4*pi).
   matrices[out,in,3,3], incident[batch,in,3], result[batch,out,3]. */
OI_API void oi_project(size_t batch, size_t nin, size_t nout,
                       const double *weights, const double *matrices,
                       const double *incident, double *result);
/* Common spectral source integral: D[depth,excitation,channel],
   W[emission,excitation] already includes d(lambda_ex), returns
   result[depth,emission,channel]. Channels may contain directions and I/Q/U.
   Use distinct, sufficiently sized arrays for all bulk functions. */
OI_API void oi_integrate(size_t depth, size_t excitation, size_t emission,
                         size_t channels, const double *weights,
                         const double *data, double *result);
#ifdef __cplusplus
}
#endif
#endif
