/*============================================================================
 * Operators for compressible flows
 *============================================================================*/

/*
  This file is part of code_saturne, a general-purpose CFD tool.

  Copyright (C) 1998-2026 EDF S.A.

  This program is free software; you can redistribute it and/or modify it under
  the terms of the GNU General Public License as published by the Free Software
  Foundation; either version 2 of the License, or (at your option) any later
  version.

  This program is distributed in the hope that it will be useful, but WITHOUT
  ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
  FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
  details.

  You should have received a copy of the GNU General Public License along with
  this program; if not, write to the Free Software Foundation, Inc., 51 Franklin
  Street, Fifth Floor, Boston, MA 02110-1301, USA.
*/

/*----------------------------------------------------------------------------*/

#include "base/cs_defs.h"

/*----------------------------------------------------------------------------
 * Standard C library headers
 *----------------------------------------------------------------------------*/

#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <math.h>

#if defined(HAVE_MPI)
#include <mpi.h>
#endif

/*----------------------------------------------------------------------------
 * Local headers
 *----------------------------------------------------------------------------*/

#include "bft/bft_printf.h"

#include "base/cs_array.h"
#include "alge/cs_balance.h"
#include "alge/cs_blas.h"
#include "base/cs_boundary_conditions_set_coeffs.h"
#include "cfbl/cs_cf_boundary_conditions.h"
#include "cfbl/cs_cf_thermo.h"
#include "alge/cs_convection_diffusion.h"
#include "alge/cs_divergence.h"
#include "base/cs_equation_iterative_solve.h"
#include "alge/cs_face_viscosity.h"
#include "base/cs_field_default.h"
#include "base/cs_field_operator.h"
#include "base/cs_field_pointer.h"
#include "base/cs_mem.h"
#include "base/cs_volume_mass_injection.h"
#include "base/cs_mass_source_terms.h"
#include "alge/cs_matrix_building.h"
#include "mesh/cs_mesh.h"
#include "mesh/cs_mesh_quantities.h"
#include "base/cs_parall.h"
#include "pprt/cs_physical_model.h"
#include "base/cs_porous_model.h"
#include "base/cs_prototypes.h"
#include "base/cs_timer_stats.h"
#include "turb/cs_turbulence_model.h"
#include "base/cs_velocity_pressure.h"

/*----------------------------------------------------------------------------
 *  Header for the current file
 *----------------------------------------------------------------------------*/

#include "cfbl/cs_cf_compute.h"

/*=============================================================================
 * Additional doxygen documentation
 *============================================================================*/

/*!
 *! \file cs_cf_compute.cpp
 *
 * \brief Computations for compressible flows.
*/

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*=============================================================================
 * Local Macro Definitions
 *============================================================================*/

/*=============================================================================
 * Local Structure Definitions
 *============================================================================*/

/*============================================================================
 * Static global variables
 *============================================================================*/

/*============================================================================
 * Private function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Basic functions used to compute polynomials for local Mach number
 *        at the interface (AUSM+up scheme)
 *
 * \param[in]   mach   Cell Mach number
 * \param[in]   sgn    Indicator for left/right state
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE static inline cs_real_t
_mach_poly1(const cs_real_t   mach,
            const int         sgn)
{
  return 1./2.*(mach + sgn*fabs(mach));
}

CS_F_HOST_DEVICE static inline cs_real_t
_mach_poly2(const cs_real_t   mach,
            const int         sgn)
{
  return sgn*1./4.*cs_math_pow2(mach + sgn*1.0);
}

CS_F_HOST_DEVICE static inline cs_real_t
_mach_poly4(const cs_real_t   mach,
            const int         sgn)
{
  if (fabs(mach) >= 1)
    return _mach_poly1(mach, sgn);
  else
    return _mach_poly2(mach, sgn)*(1 + (-sgn)*16.0*1./8.*_mach_poly2(mach, -sgn));
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Smoother for local Mach number at the interface (AUSM+up scheme)
 *        to avoid ocilliations
 *
 * \param[in]   machl    face left Mach number
 * \param[in]   machr    face right Mach number
 * \param[in]   mach_ref reference Mach number
 * \param[in]   pl       face left pressure
 * \param[in]   pr       face right pressure
 * \param[in]   rhof     face density
 * \param[in]   af       face sound speed
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE static inline cs_real_t
_mach_p(const cs_real_t    machl,
        const cs_real_t    machr,
        const cs_real_t    mach_ref,
        const cs_real_t    pl,
        const cs_real_t    pr,
        const cs_real_t    rhof,
        const cs_real_t    af)
{
  const cs_real_t kp = 0.1;
  cs_real_t mach_avg_square, machp, m0, fa;

  mach_avg_square = 1./2.*(machl*machl + machr*machr);

  m0 = sqrt(cs::min(1, cs::max(mach_avg_square, mach_ref*mach_ref)));
  fa = m0*(2.0 - m0);
  machp = - kp/fa*cs::max(1.0 - mach_avg_square, 0.0)*(pr - pl)/(rhof*af*af);

  return machp;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the "mass flux" at the faces for the CFL restriction
 *        computation and the solving of the pressure (Centered scheme)
 *
 * \param[in]   iterns            Navier-Stokes iteration number
 * \param[out]  i_mass_flux       Internal faces mass flux
 * \param[out]  b_mass_flux       Boundary faces mass flux
 */
/*----------------------------------------------------------------------------*/

static void
_compressible_pressure_centered_mass_flux(cs_dispatch_context &ctx,
                                          int                  iterns,
                                          cs_real_t            i_mass_flux[],
                                          cs_real_t            b_mass_flux[])
{
  const cs_mesh_t *mesh = cs_glob_mesh;
  const cs_mesh_quantities_t *fvq = cs_glob_mesh_quantities;
  const cs_lnum_t n_cells     = mesh->n_cells;
  const cs_lnum_t n_cells_ext = mesh->n_cells_with_ghosts;
  const cs_lnum_t n_b_faces   = mesh->n_b_faces;
  const cs_lnum_t n_i_faces   = mesh->n_i_faces;
  const cs_real_t *cell_f_vol = fvq->cell_vol;

  cs_real_t *dt = CS_F_(dt)->val;

  const cs_real_t gxyz[3] = {cs_glob_physical_constants->gravity[0],
                             cs_glob_physical_constants->gravity[1],
                             cs_glob_physical_constants->gravity[2]};

  const bool is_rij = cs_turb_model_is_rij(cs_glob_turb_model->model);
  const cs_velocity_pressure_model_t *vp_model = cs_glob_velocity_pressure_model;
  const int idtvar = cs_glob_time_step_options->idtvar;

  /* Initialization
     -------------- */

  cs_field_t *vel = CS_F_(vel);
  cs_real_3_t *vela = (cs_real_3_t *)vel->val_pre;

  cs_field_bc_coeffs_t *bc_coeffs_vel = vel->bc_coeffs;

  /* Allocate work arrays */
  cs_array<cs_real_t> w1(n_cells_ext, cs_alloc_mode);
  cs_array_2d<cs_real_t> tsexp(n_cells_ext, 3, cs_alloc_mode);
  cs_array_2d<cs_real_t> vel0(n_cells_ext, 3, cs_alloc_mode);
  cs_array_3d<cs_real_t> tsimp(n_cells_ext, 3, 3, cs_alloc_mode);

  cs_equation_param_t *eqp_vel = cs_field_get_equation_param(vel);
  cs_equation_param_t *eqp_p = cs_field_get_equation_param(CS_F_(p));

  cs_array<cs_real_t> i_visc;
  cs_array<cs_real_t> b_visc;
  cs_array_2d<cs_real_t> viscce;
  if (eqp_vel->idften & CS_ISOTROPIC_DIFFUSION) {
    i_visc = cs_array<cs_real_t>(n_i_faces, cs_alloc_mode);
    b_visc = cs_array<cs_real_t>(n_b_faces, cs_alloc_mode);
  }
  else if (eqp_vel->idften & CS_ANISOTROPIC_LEFT_DIFFUSION) {
    i_visc = cs_array<cs_real_t>(9*n_i_faces, cs_alloc_mode);
    b_visc = cs_array<cs_real_t>(n_b_faces, cs_alloc_mode);
    viscce = cs_array_2d<cs_real_t>(n_cells_ext, 6, cs_alloc_mode);
  }

  cs_array<cs_real_t> secvib;
  cs_array<cs_real_t> secvif;
  if (vp_model->ivisse == 1) {
    secvib = cs_array<cs_real_t>(n_i_faces, cs_alloc_mode);
    secvif = cs_array<cs_real_t>(n_b_faces, cs_alloc_mode);
  }

  /* Density */

  const cs_real_t *crom = CS_F_(rho)->val;
  const cs_real_t *brom = CS_F_(rho_b)->val;

  /* Mass flux at the faces
     ---------------------- */

  /* Source terms of the momentum equations
     -------------------------------------- */

  /* Some first tests (double expansion waves in a shock tube)
     has shown that taking into account all the
     momentum equation terms in the mass equation seems to be a
     bad idea (in particular the convective term, but the diffusive
     term, the transposed gradient, the mass and user source terms
     were all null in the considered tests).
     However, it may be due to a bug at that early stage of implementation
     of the algorithm (but we didn't find it).
     We thus recommand not to take into account the momentum source terms,
     except the gravity term (because it is in balance with the pressure
     gradient and because its effect is visible at equilibrium).
     However, we keep here the implementation of the preliminary tests
     (1.1.0.h version) with an overall test so that the correction is not
     active (thus, there is no user question and there is always the
     possibility to perform other tests in the future).
     Note that, with these terms, the thoeretical analysis is harder
     (Without these terms we are in the configuration Euler + gravity) */

  /* Initialization */
  tsexp.zero(ctx);
  tsimp.zero(ctx);
  ctx.wait();

  /* Test on momentum source terms */
  int itsqdm = 0;

  if (itsqdm != 0) { /* we never enter here since itsqdm is fixed above */

    if (vp_model->ivisse == 1)
      cs_face_viscosity_secondary(secvif, secvib);

    int t_st_id = cs_timer_stats_id_by_name("user_source_terms");
    int t_top_id = cs_timer_stats_switch(t_st_id);

    cs_user_source_terms(cs_glob_domain,
                         vel->id,
                         tsexp,
                         tsimp);

    cs_timer_stats_switch(t_top_id);

    /* Mass flux computation */

    cs_mass_flux(mesh,
                 fvq,
                 vel->id,
                 1,       /* itypfl */
                 1,       /* iflum0 */
                 1,       /* init */
                 1,       /* inc */
                 eqp_vel->imrgra,
                 eqp_vel->nswrgr,
                 (cs_gradient_limit_t)(eqp_vel->imligr),
                 eqp_vel->verbosity,
                 eqp_vel->epsrgr,
                 eqp_vel->climgr,
                 crom,
                 brom,
                 vela,
                 bc_coeffs_vel,
                 i_mass_flux,
                 b_mass_flux);

    /* Face diffusivity for the velocity */
    int imvisp = eqp_vel->imvisf;

    if (eqp_vel->idiff >= 1) {

      const cs_real_t *viscl = CS_F_(mu)->val;
      const cs_real_t *visct = CS_F_(mu_t)->val;

      if (is_rij) {
        for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++)
          w1[c_id] = viscl[c_id];
      }
      else {
        for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++)
          w1[c_id] = viscl[c_id] + eqp_vel->idifft * visct[c_id];
      }

      /* Scalar diffusivity (Default) */
      if (eqp_vel->idften & CS_ISOTROPIC_DIFFUSION) {

        cs_face_viscosity(mesh,
                          fvq,
                          imvisp, // a voir avec Thomas
                          w1,
                          i_visc,
                          b_visc);
      }
      /* Tensorial diffusion of the velocity (in case of tensorial porosity) */
      else if (eqp_vel->idften & CS_ANISOTROPIC_LEFT_DIFFUSION) {

        for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {

          for (cs_lnum_t i = 0; i < 3; i++)
            viscce(c_id, i) = w1[c_id];

          for (cs_lnum_t i = 3; i < 6; i++)
            viscce(c_id, i) = 0.0;

        }

        cs_face_anisotropic_viscosity_vector(mesh,
                                             fvq,
                                             imvisp,
                                             viscce.data<cs_real_6_t>(),
                                             i_visc.data<cs_real_33_t>(),
                                             b_visc);
      }

    }

    /* If no diffusion, viscosity is set to 0. */
    else {
      i_visc.zero(ctx);
      b_visc.zero(ctx);
      ctx.wait();
    }

    /* The added convective scalar mass flux is:
       (thetap*Y_\face-imasac*Y_\celli)*mf.
       When building the implicit part of the rhs, one
       has to impose 1 on mass accumulation. */

    cs_equation_param_t eqp_vel_loc = *eqp_vel;

    eqp_vel_loc.istat  = -1;
    eqp_vel_loc.idifft = -1;
    eqp_vel_loc.iswdyn = -1;
    eqp_vel_loc.nswrsm = -1;
    eqp_vel_loc.iwgrec = 0;
    eqp_vel_loc.blend_st = 0; // Warning, may be overwritten if a field
    eqp_vel_loc.epsilo = -1;
    eqp_vel_loc.epsrsm = -1;

    int *icvfli = cs_cf_boundary_conditions_get_icvfli();

    cs_balance_vector(idtvar,
                      vel->id,
                      1, /* imasac */
                      1, /* inc */
                      vp_model->ivisse,
                      &eqp_vel_loc,
                      vela,
                      (const cs_real_3_t *)vela,
                      bc_coeffs_vel,
                      i_mass_flux,
                      b_mass_flux,
                      i_visc,
                      b_visc,
                      secvif,
                      secvib,
                      nullptr,   /* viscel */
                      nullptr,   /* weighf */ // rvoid a voir
                      nullptr,   /* weighb */
                      icvfli,
                      nullptr, /* i_pvar */
                      nullptr, /* b_pvar */
                      tsexp.data<cs_real_3_t>());

  }

  /* End of the test on momentum source terms */

  /* Mass source term */

  if (eqp_vel->n_volume_mass_injections > 0) {
    /* The momentum balance is used in its conservative form here
       so the mass source term is only composed of gamma*uinj
       => array of previous velocity has to be set to zero */

    vel0.zero(ctx);
    ctx.wait();

    int *itypsm = nullptr;
    cs_lnum_t ncetsm = 0;
    const cs_lnum_t *icetsm = nullptr;
    cs_real_t *smacel_vel, *smacel_p = nullptr;

    cs_volume_mass_injection_get_arrays(vel,
                                        &ncetsm,
                                        &icetsm,
                                        &itypsm,
                                        &smacel_vel,
                                        &smacel_p);

    cs_mass_source_terms(iterns,
                         3,
                         ncetsm,
                         icetsm,
                         itypsm,
                         cell_f_vol,
                         vel0,
                         smacel_vel,
                         smacel_p,
                         tsexp,
                         tsimp,
                         tsexp);
  }

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {

    /* Volumic forces term (gravity) */
    const cs_real_t rom = crom[c_id];
    for (cs_lnum_t i = 0; i < 3; i++)
      tsexp(c_id, i) = gxyz[i] + tsexp(c_id, i)/rom;

    /* Calculation of the convective "velocities at the cell centers
       (Calculation of u^n+dt*f^n) */
    for (cs_lnum_t i = 0; i < 3; i++)
      tsexp(c_id, i) *= dt[c_id];

  });
  ctx.wait();

  /* Computation of the flux
     Volumic flux part based on dt*f^n */

  /* No contribution of f to the boundary mass flux */
  cs_field_bc_coeffs_t bc_coeffs_v_loc;
  cs_field_bc_coeffs_shallow_copy(bc_coeffs_vel, &bc_coeffs_v_loc);
  CS_MALLOC_HD(bc_coeffs_v_loc.b, 9*n_b_faces, cs_real_t, cs_alloc_mode);

  cs_real_33_t *coefbv = (cs_real_33_t *)bc_coeffs_v_loc.b;
  cs_array_real_fill_zero(9*n_b_faces, (cs_real_t *)coefbv);

  cs_mass_flux(mesh,
               fvq,
               -1,      /* field_id */
               0,       /* itypfl, Velocity flux (crom, brom not used) */
               1,       /* iflum0 */
               1,       /* init */
               0,       /* inc */
               eqp_p->imrgra,
               0,       /* nswrgp */
               (cs_gradient_limit_t)(eqp_p->imligr),
               eqp_p->verbosity,
               eqp_p->epsrgr,
               eqp_p->climgr,
               crom,
               brom,
               tsexp.data<cs_real_3_t>(),
               &bc_coeffs_v_loc,
               i_mass_flux,
               b_mass_flux);

  /* Volumic flux part based on velocity u^n
     take into account Dirichlet velocity boundary conditions */

  cs_mass_flux(mesh,
               fvq,
               vel->id,
               0,       /* itypfl, Velocity flux (crom, brom not used) */
               1,       /* iflum0 */
               0,       /* init */
               1,       /* inc */
               eqp_p->imrgra,
               0,       /* nswrgp */
               (cs_gradient_limit_t)(eqp_p->imligr),
               eqp_p->verbosity,
               eqp_p->epsrgr,
               eqp_p->climgr,
               crom,
               brom,
               vela,
               bc_coeffs_vel,
               i_mass_flux,
               b_mass_flux);

  /* Free memory */
  coefbv = nullptr;
  cs_field_bc_coeffs_free_copy(bc_coeffs_vel, &bc_coeffs_v_loc);
}

/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*============================================================================
 * Public function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the "mass flux" at the faces for the CFL restriction
 *        computation and the solving of the pressure (AUSM+up scheme)
 *
 * \param[in]   ctx            dispatch context
 * \param[in]   vel            velocity vector
 * \param[in]   crom           cell density
 * \param[in]   brom           density at boundary faces
 * \param[in]   p              thermodynamic pressure
 * \param[in]   bc_coeffs_v    BC structure for velocity vector
 * \param[in]   bc_coeffs_p    BC structure for pressure
 * \param[out]  imasfl         Internal faces mass flux
 * \param[out]  bmasfl         Boundary faces mass flux
 */
/*----------------------------------------------------------------------------*/

void
cs_compressible_pressure_ausm_mass_flux(cs_dispatch_context  &ctx,
                                        const cs_real_3_t    *vel,
                                        const cs_real_t      *crom,
                                        const cs_real_t      *brom,
                                        const cs_real_t      *p,
                                        cs_field_bc_coeffs_t *bc_coeffs_v,
                                        cs_field_bc_coeffs_t *bc_coeffs_p,
                                        cs_real_t            *imasfl,
                                        cs_real_t            *bmasfl)
{
  const cs_mesh_t *m = cs_glob_mesh;
  const cs_mesh_quantities_t *fvq = cs_glob_mesh_quantities;
  const cs_lnum_t n_cells     = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;
  const cs_lnum_t n_b_faces   = m->n_b_faces;
  const cs_lnum_t n_i_faces   = m->n_i_faces;

  const cs_lnum_2_t *restrict i_face_cells = m->i_face_cells;
  const cs_lnum_t *restrict b_face_cells = m->b_face_cells;

  const cs_nreal_3_t *restrict i_face_u_normal = fvq->i_face_u_normal;
  const cs_nreal_3_t *restrict b_face_u_normal = fvq->b_face_u_normal;

  const cs_real_t *restrict b_face_surf = fvq->b_face_surf;
  const cs_real_t *restrict i_face_surf = fvq->i_face_surf;

  const cs_real_t mach_ref = 1.0;

  /* Initialization
     -------------- */

  cs_real_3_t *coefav = (cs_real_3_t *)bc_coeffs_v->a;
  cs_real_33_t *coefbv = (cs_real_33_t *)bc_coeffs_v->b;

  cs_real_t *coefa_p = bc_coeffs_p->a;
  cs_real_t *coefb_p = bc_coeffs_p->b;

  /* Allocate work arrays */
  cs_array<cs_real_t> c2star(n_cells_ext, cs_alloc_mode);
  cs_array<cs_real_t> i_machl(n_i_faces, cs_alloc_mode);
  cs_array<cs_real_t> i_machr(n_i_faces, cs_alloc_mode);
  cs_array<cs_real_t> i_machf(n_i_faces, cs_alloc_mode);
  cs_array<cs_real_t> i_af(n_i_faces, cs_alloc_mode);

  cs_array<cs_real_t> b_machl(n_b_faces, cs_alloc_mode);
  cs_array<cs_real_t> b_machr(n_b_faces, cs_alloc_mode);
  cs_array<cs_real_t> b_machf(n_b_faces, cs_alloc_mode);
  cs_array<cs_real_t> b_af(n_b_faces, cs_alloc_mode);

  cs_field_t *f_ener = cs_field_by_name_try("total_energy");

  cs_real_t *cvar_ener = f_ener->val;
  const cs_real_t cp0 = cs_glob_fluid_properties->cp0;
  const cs_real_t cv0 = cs_glob_fluid_properties->cv0;
  const cs_real_t gamma0 = cp0/cv0;

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
    cs_real_t htot = cvar_ener[c_id] + p[c_id]/crom[c_id];
    c2star[c_id] = 2.*(gamma0 - 1.0)/(gamma0 + 1.0)*htot;
  });

  ctx.wait();

  /* ---> Periodicity and parallelism treatment */

  cs_halo_sync(m->halo, CS_HALO_STANDARD, ctx.use_gpu(), c2star);

  ctx.parallel_for(n_i_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t f_id) {
    cs_lnum_t ii = i_face_cells[f_id][0];
    cs_lnum_t jj = i_face_cells[f_id][1];

    cs_real_t ul[3] = {0., 0., 0.}, ur[3] = {0., 0., 0.};

    for (cs_lnum_t isou = 0; isou < 3; isou++) {
      ul[isou] = vel[ii][isou], ur[isou] = vel[jj][isou];
    }

    cs_real_t uln = cs_math_3_dot_product(ul, i_face_u_normal[f_id]);
    cs_real_t urn = cs_math_3_dot_product(ur, i_face_u_normal[f_id]);

    cs_real_t al = c2star[ii]/(cs::max(sqrt(c2star[ii]), fabs(uln)));
    cs_real_t ar = c2star[jj]/(cs::max(sqrt(c2star[jj]), fabs(urn)));

    i_af[f_id] = cs::min(al, ar);

    i_machl[f_id] = uln/i_af[f_id], i_machr[f_id] = urn/i_af[f_id];

    const cs_real_t pl = p[ii];
    const cs_real_t pr = p[jj];

    cs_real_t rhol = crom[ii], rhor = crom[jj];

    cs_real_t rhof = (imasfl[f_id] >= 0.) ? rhol:rhor;
    i_machf[f_id] =   _mach_poly4(i_machl[f_id], 1)
                    + _mach_poly4(i_machr[f_id],-1)
                    + _mach_p(i_machl[f_id],
                              i_machr[f_id],
                              mach_ref,
                              pl,
                              pr,
                              rhof,
                              i_af[f_id]);

    imasfl[f_id] = i_machf[f_id]*i_af[f_id]*rhof*i_face_surf[f_id];
  }); /* end for f_id */

  ctx.parallel_for(n_b_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t f_id) {
    cs_lnum_t ii = b_face_cells[f_id];

    cs_real_t ul[3] = {0.0, 0.0, 0.0}, ur[3] = {0.0, 0.0, 0.0};
    for (cs_lnum_t isou = 0; isou < 3; isou++) {
      ul[isou] = vel[ii][isou];
      ur[isou] = coefav[f_id][isou];

      for (int jsou = 0; jsou < 3; jsou++) {
        ur[isou] += vel[ii][jsou]*coefbv[f_id][jsou][isou];
      }
    }

    cs_real_t uln = cs_math_3_dot_product(ul, b_face_u_normal[f_id]);
    cs_real_t urn = cs_math_3_dot_product(ur, b_face_u_normal[f_id]);

    cs_real_t al = c2star[ii]/(cs::max(sqrt(c2star[ii]), fabs(uln)));
    cs_real_t ar = c2star[ii]/(cs::max(sqrt(c2star[ii]), fabs(urn)));

    b_af[f_id] = cs::min(al, ar);

    b_machl[f_id] = uln/b_af[f_id], b_machr[f_id] = urn/b_af[f_id];

    const cs_real_t pl = p[ii];
    const cs_real_t pr = coefa_p[f_id] + p[ii]*coefb_p[f_id];

    cs_real_t rhol = crom[ii], rhor = brom[f_id];

    cs_real_t rhof = (bmasfl[f_id] >= 0.) ? rhol:rhor;
    b_machf[f_id] =   _mach_poly4(b_machr[f_id], 1)
                    + _mach_poly4(b_machr[f_id],-1)
                    + _mach_p(b_machl[f_id],
                              b_machr[f_id],
                              mach_ref,
                              pl,
                              pr,
                              rhof,
                              b_af[f_id]);

    bmasfl[f_id] = b_machf[f_id]*b_af[f_id]*rhof*b_face_surf[f_id];
  });
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Update the convective mass flux before the velocity prediction step.
 *        It is the first step of the compressible algorithm at each time
          iteration.
 *
 * This function solves the continuity equation in pressure formulation and then
 * updates the density and the mass flux.
 *
 * \param[in]     iterns        Navier-Stokes iteration number
*/
/*----------------------------------------------------------------------------*/

void
cs_cf_convective_mass_flux(int  iterns)
{
  const cs_mesh_t *mesh = cs_glob_mesh;
  cs_mesh_quantities_t *fvq = cs_glob_mesh_quantities;
  const cs_fluid_properties_t *fluid_props = cs_glob_fluid_properties;

  const cs_lnum_t n_cells     = mesh->n_cells;
  const cs_lnum_t n_cells_ext = mesh->n_cells_with_ghosts;
  const cs_lnum_t n_b_faces   = mesh->n_b_faces;
  const cs_lnum_t n_i_faces   = mesh->n_i_faces;

  const cs_lnum_t *b_face_cells = mesh->b_face_cells;
  const cs_lnum_2_t *i_face_cells = mesh->i_face_cells;
  const cs_real_t *b_dist = fvq->b_dist;
  const cs_real_t *cell_f_vol = fvq->cell_vol;

  cs_real_t *dt = CS_F_(dt)->val;
  int idtvar = cs_glob_time_step_options->idtvar;

  cs_dispatch_context ctx;

  /* Initialization
     -------------- */

  /* Allocate temporary arrays for the mass resolution */

  cs_array<cs_real_t> i_visc(n_i_faces, cs_alloc_mode);
  cs_array<cs_real_t> wflmas(n_i_faces, cs_alloc_mode);
  cs_array<cs_real_t> ivolfl(n_i_faces, cs_alloc_mode);

  cs_array<cs_real_t> b_visc(n_b_faces, cs_alloc_mode);
  cs_array<cs_real_t> wflmab(n_b_faces, cs_alloc_mode);
  cs_array<cs_real_t> bvolfl(n_b_faces, cs_alloc_mode);

  cs_array<cs_real_t> smbrs(n_cells_ext, cs_alloc_mode);
  cs_array<cs_real_t> rovsdt(n_cells_ext, cs_alloc_mode);

  /* Allocate work arrays */

  cs_array<cs_real_t> dpvar(n_cells_ext, cs_alloc_mode);

  cs_field_t *f_p = CS_F_(p);
  cs_field_t *e_tot = CS_F_(e_tot);

  /* Mass flux associated to energy */

  int iflmas_e = e_tot->get_key_int("inner_mass_flux_id");
  cs_real_t *i_mass_flux_e = cs_field(iflmas_e)->val;

  int iflmab_e = e_tot->get_key_int("boundary_mass_flux_id");
  cs_real_t *b_mass_flux_e = cs_field(iflmab_e)->val;

  cs_real_t *crom = CS_F_(rho)->val;
  const cs_real_t *brom = CS_F_(rho_b)->val;

  cs_real_t *cvar_pr = f_p->val;
  cs_real_t *cvar_pr_pre = f_p->val_pre;

  cs_equation_param_t *eqp_p = cs_field_get_equation_param(f_p);

  cs_real_t *cvar_fracv, *cvar_fracm, *cvar_frace;
  cvar_fracv = nullptr;
  cvar_fracm = nullptr;
  cvar_frace = nullptr;

  if (cs_glob_physical_model_flag[CS_COMPRESSIBLE] > 1) {
    cvar_fracv = CS_F_(volume_f)->val;
    cvar_fracm = CS_F_(mass_f)->val;
    cvar_frace = CS_F_(energy_f)->val;
  }

  if (eqp_p->verbosity >= 1)
    cs_log_printf
      (CS_LOG_DEFAULT,
       _(" ** RESOLUTION FOR THE PRESSURE VARIABLE\n"
         "    ------------------------------------\n"));

  cs_field_bc_coeffs_t bc_coeffs_loc;
  cs_field_bc_coeffs_shallow_copy(f_p->bc_coeffs, &bc_coeffs_loc);
  CS_MALLOC_HD(bc_coeffs_loc.a, n_b_faces, cs_real_t, cs_alloc_mode);
  CS_MALLOC_HD(bc_coeffs_loc.b, n_b_faces, cs_real_t, cs_alloc_mode);

  cs_real_t *wbfa  = bc_coeffs_loc.a;
  cs_real_t *wbfb  = bc_coeffs_loc.b;
  cs_real_t *cofaf_p = f_p->bc_coeffs->af;

  const int icp = fluid_props->icp;
  const int icv = fluid_props->icv;
  cs_real_t *cpro_cp = nullptr, *cpro_cv = nullptr;

  if (icp >= 0)
    cpro_cp = CS_F_(cp)->val;

  if (icv >= 0)
    cpro_cv = cs_field(icv)->val;

  /* Computation of the boundary coefficients for the pressure
     gradient recontruction in accordance with the diffusion
     boundary coefficients (coefaf_p, coefbf_p) */

  for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {
    const cs_lnum_t c_id = b_face_cells[f_id];
    const cs_real_t hint = dt[c_id] / b_dist[f_id];

    /* TODO check this: cofaf_p both input and output here...
       alternative:
    */

    const cs_real_t qimp = cofaf_p[f_id];
    wbfa[f_id] = -qimp / cs::max(hint, 1e-300);
    wbfb[f_id] = 1.0;
  }

  /* Source terms
     ------------ */

  /* Initialization */
  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
    smbrs[c_id] = 0.0;
    rovsdt[c_id] = 0.0;
  });
  ctx.wait();

  /* Mass source term
     ---------------- */

  if (eqp_p->n_volume_mass_injections > 0) {
    cs_lnum_t ncetsm = 0;
    const cs_lnum_t *icetsm = nullptr;
    int *itpsm_p = nullptr;
    cs_real_t *smcel_p = nullptr; //, *gamma = nullptr;

    cs_volume_mass_injection_get_arrays(f_p,
                                        &ncetsm,
                                        &icetsm,
                                        &itpsm_p,
                                        &smcel_p,
                                        nullptr);

    for (cs_lnum_t ii = 0; ii < ncetsm; ii++) {
      const cs_lnum_t c_id = icetsm[ii];
      smbrs[c_id] = smbrs[c_id] + smcel_p[ii]*cell_f_vol[c_id];
    }
  }

  /* Unsteady term
     ------------- */

  /* Computation of the square of sound velocity c2.
     Pressure is an unsteady variable in this algorithm
     Varpos has been modified for that. */

  cs_array<cs_real_t> c2(n_cells_ext, cs_alloc_mode);

  cs_cf_thermo_c_square(cpro_cp,
                        cpro_cv,
                        cvar_pr,
                        crom,
                        cvar_fracv,
                        cvar_fracm,
                        cvar_frace,
                        c2,
                        n_cells);

  if (eqp_p->istat) {
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      rovsdt[c_id] += (cell_f_vol[c_id]/(dt[c_id]*c2[c_id]));
    });
  }

  /* "Mass flux" and face "viscosity" computation
     -------------------------------------------- */

  /* Computation of the "convective flux" for the density */

  /* Volumic flux (u + dt f) */
  _compressible_pressure_centered_mass_flux(ctx,
                                            iterns,
                                            ivolfl,
                                            bvolfl);

  /* Mass flux at internal faces (upwind scheme for the density)
     (negative because added to RHS) */

  ctx.parallel_for(n_i_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t f_id) {
    const cs_lnum_t c_id1 = i_face_cells[f_id][0];
    const cs_lnum_t c_id2 = i_face_cells[f_id][1];

    // signbit true if negative
    cs_real_t &volfl = ivolfl[f_id];

    wflmas[f_id] = (signbit(volfl)) ?
      -crom[c_id2] * volfl : -crom[c_id1] * volfl;
  });

  /* Mass flux at boundary faces
     (negative because added to RHS) */

  ctx.parallel_for(n_b_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t f_id) {
    wflmab[f_id] = -brom[f_id] * bvolfl[f_id];
  });

  ctx.wait();

  cs_divergence(mesh,
                0, /* init */
                wflmas,
                wflmab,
                smbrs);

  cs_field_t *f_divu
    = cs_field_try("algo:predicted_velocity_divergence");

  if (f_divu != nullptr) {
    cs_real_t * cpro_divu = f_divu->val;
    cs_array_real_copy(n_cells, smbrs, cpro_divu);
  }

  /* (Delta t)_ij is calculated as the "viscosity" associated to the pressure */

  cs_face_viscosity(mesh,
                    fvq,
                    1, /* harmonic visc_mean_type */
                    dt,
                    i_visc,
                    b_visc);

  cs_equation_param_t eqp_p_loc = *eqp_p;

  eqp_p_loc.istat  = -1;
  eqp_p_loc.icoupl = -1;
  eqp_p_loc.idifft = -1;
  eqp_p_loc.iwgrec = 0;   /* Warning, may be overwritten if a field */
  eqp_p_loc.blend_st = 0; /* Warning, may be overwritten if a field */

  cs_equation_iterative_solve_scalar(idtvar,
                                     0, /* init */
                                     f_p->id,
                                     nullptr,
                                     0,      /* iescap */
                                     0,      /* imucpp */
                                     -1.0,   /* normp */
                                     &eqp_p_loc,
                                     cvar_pr_pre, cvar_pr_pre,
                                     &bc_coeffs_loc,
                                     wflmas, wflmab,
                                     i_visc, b_visc,
                                     i_visc, b_visc,
                                     nullptr,   /* viscel */
                                     nullptr, nullptr, /* weighf, weighb */
                                     nullptr,   /* icvfli */
                                     rovsdt,
                                     smbrs,
                                     cvar_pr, dpvar,
                                     nullptr,   /* xcpp */
                                     nullptr);  /* eswork */

  /* Printings and clippings
     ----------------------- */

  /* User intervention for a finer management of the bounds and possible
     corrective processing. */

  cs_cf_check_pressure(cvar_pr, n_cells);

  /* Explicit balance (see cs_equation_iterative_solve_scalar:
     the increment is removed) */

  if (eqp_p->verbosity >= 2) {
    int mult = eqp_p->istat * cs::max(0, cs::min(eqp_p->nswrsm-2, 1));
    double sclnor = 0;

    ctx.parallel_for_reduce_sum(n_cells, sclnor, [=] CS_F_HOST_DEVICE
                                (cs_lnum_t c_id,
                                 CS_DISPATCH_REDUCER_TYPE(double) &sum) {
      cs_real_t c_rhs = smbrs[c_id] - mult * (cell_f_vol[c_id] / dt[c_id])
                                           * (cvar_pr[c_id] - cvar_pr_pre[c_id]);
      sum += c_rhs * c_rhs;
    });

    ctx.wait();
    cs_parall_sum(1, CS_DOUBLE, &sclnor);
    sclnor = sqrt(sclnor);

    cs_log_printf(CS_LOG_DEFAULT,
                  _("\n Pressure: explicit balance = %14.5e\n"),
                  sclnor);
  }

  /* Communication of P
     ------------------ */

  if (mesh->halo != nullptr)
    cs_halo_sync_var(mesh->halo, CS_HALO_STANDARD, cvar_pr);

  /* Acoustic mass flux computation at the faces
     ------------------------------------------- */

  /* Mass flux = [dt (grad P).n] + [rho (u + dt f)] */

  /* Computation of [dt (grad P).n] by cs_face_diffusion_potential */

  /* festx,y,z    = rvoid
     i_visc, b_visc = arithmetic mean at faces
     viscelx,y,z  = dt
     This flux is stored as the mass flux of the energy */

  cs_equation_param_t eqp_p_pot_loc = *eqp_p;
  eqp_p_pot_loc.iwgrec = 0;

  cs_face_diffusion_potential(nullptr, /*field */
                              &eqp_p_pot_loc,
                              mesh,
                              fvq,
                              1,  /* init */
                              1,  /* inc */
                              0,  /* iphydp */
                              nullptr, /* frcxt */
                              cvar_pr,
                              &bc_coeffs_loc,
                              i_visc, b_visc,
                              dt,
                              i_mass_flux_e, b_mass_flux_e);

  /* Incrementation of the flux with [rho (u + dt f)].n = wflmas
     (added with a negative sign since wflmas,wflmab was used above
     in the right hand side). */

  ctx.parallel_for(n_i_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t f_id) {
    i_mass_flux_e[f_id] -= wflmas[f_id];
  });

  ctx.parallel_for(n_b_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t f_id) {
    b_mass_flux_e[f_id] -= wflmab[f_id];
  });

  /* Updating of the density
     ----------------------- */

  if (cs_glob_velocity_pressure_param->igrdpp > 0) {

    cs_real_t *crom_pre = CS_F_(rho)->val_pre;

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      /* Backup of the current density values
         FIXME: should be done only if iterns = 1 */
      crom_pre[c_id] = crom[c_id];

      /* Update of density values */
      crom[c_id] += (cvar_pr[c_id] - cvar_pr_pre[c_id]) / c2[c_id];
    });

    /* Density communication */

    if (mesh->halo != nullptr) {
      ctx.wait();
      cs_halo_sync(mesh->halo, CS_HALO_STANDARD, ctx.use_gpu(), crom);
      cs_halo_sync(mesh->halo, CS_HALO_STANDARD, ctx.use_gpu(), crom_pre);
    }

  }

  ctx.wait();

  wbfa = nullptr;
  wbfb = nullptr;
  cs_field_bc_coeffs_free_copy(f_p->bc_coeffs, &bc_coeffs_loc);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Computation of the constraint for the CFL (compressible algorithm)
 *
 * \param[in]  wcf  compressible constraint
 */
/*----------------------------------------------------------------------------*/

void
cs_cf_cfl_compute(cs_real_t wcf[]) // before : cfdttv
{
  const cs_mesh_t *mesh = cs_glob_mesh;
  const cs_mesh_quantities_t *fvq = cs_glob_mesh_quantities;
  const cs_fluid_properties_t *fluid_props = cs_glob_fluid_properties;
  const cs_lnum_t n_cells     = mesh->n_cells;
  const cs_lnum_t n_cells_ext = mesh->n_cells_with_ghosts;
  const cs_lnum_t n_b_faces   = mesh->n_b_faces;
  const cs_lnum_t n_i_faces   = mesh->n_i_faces;
  const cs_real_t *cell_f_vol = fvq->cell_vol;

  const int *c_disable_flag = fvq->c_disable_flag;
  cs_lnum_t has_dc = fvq->has_disable_flag;

  const int icp = fluid_props->icp;
  const int icv = fluid_props->icv;

  cs_dispatch_context ctx;

  /* Map field arrays */

  cs_real_t *crom = CS_F_(rho)->val;
  cs_real_t *cvar_pr = CS_F_(p)->val;

  cs_real_t *cvar_fracv = nullptr;
  cs_real_t *cvar_fracm = nullptr;
  cs_real_t *cvar_frace = nullptr;

  if (cs_glob_physical_model_flag[CS_COMPRESSIBLE] == 2) {
    cvar_fracv = (cs_real_t *)CS_F_(volume_f)->val;
    cvar_fracm = (cs_real_t *)CS_F_(mass_f)->val;
    cvar_frace = (cs_real_t *)CS_F_(energy_f)->val;
  }

  /* Initialization
     -------------- */

  /* Allocate temporary arrays */
  cs_array<cs_real_t> i_visc(n_i_faces, cs_alloc_mode);
  cs_array<cs_real_t> i_mass_flux(n_i_faces, cs_alloc_mode);

  cs_array<cs_real_t> b_mass_flux(n_b_faces, cs_alloc_mode);
  cs_array<cs_real_t> b_visc(n_b_faces, cs_alloc_mode);

  cs_field_bc_coeffs_t bc_coeffs_loc(1);
  CS_MALLOC_HD(bc_coeffs_loc.b,  n_b_faces, cs_real_t, cs_alloc_mode);
  CS_MALLOC_HD(bc_coeffs_loc.bf, n_b_faces, cs_real_t, cs_alloc_mode);
  cs_real_t *coefbt = bc_coeffs_loc.b;
  cs_real_t *cofbft = bc_coeffs_loc.bf;

  /* Allocate work arrays */
  cs_array<cs_real_t> w1(n_cells_ext, cs_alloc_mode);

  /* Compute CFL condition associated to the pressure equation
     --------------------------------------------------------- */

  /* Map specific heats fields for sound celerity computation */

  cs_real_t *cpro_cp = nullptr, *cpro_cv = nullptr;
  if (icp >= 0)
    cpro_cp = CS_F_(cp)->val;

  if (icv >= 0)
    cpro_cv = cs_field(icv)->val;

  /* Computation of the convective flux associated to the density */
  i_mass_flux.zero(ctx);
  b_mass_flux.zero(ctx);
  ctx.wait();

  int iterns = 1;
  _compressible_pressure_centered_mass_flux(ctx,
                                            iterns,
                                            i_mass_flux,
                                            b_mass_flux);

  /* Summation at each cell taking only outward flux */
  i_visc.zero(ctx);
  b_visc.zero(ctx);
  ctx.wait();
  cs_array_real_set_scalar(n_b_faces, 0.0, coefbt);
  cs_array_real_set_scalar(n_b_faces, 0.0, cofbft);

  cs_matrix_time_step(mesh,
                      1, // iconvp,
                      0, // idiffp,
                      2,
                      &bc_coeffs_loc,
                      i_mass_flux,
                      b_mass_flux,
                      i_visc,
                      b_visc,
                      w1);

  /* Compute the square of the sound celerity */
  cs_array<cs_real_t> c2(n_cells_ext, cs_alloc_mode);

  cs_cf_thermo_c_square(cpro_cp,
                        cpro_cv,
                        cvar_pr,
                        crom,
                        cvar_fracv,
                        cvar_fracm,
                        cvar_frace,
                        c2,
                        n_cells);

  /* Compute the coefficient CFL/dt */
  cs_real_t psginf = cs_glob_cf_model->psginf;
  if (cs_glob_porous_model >= 1) {
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      if (has_dc * c_disable_flag[has_dc * c_id] != 0) {
        wcf[c_id] = cs_math_epzero;
      }
      else {
        wcf[c_id] =  w1[c_id] * c2[c_id] * crom[c_id]
                  / ((cvar_pr[c_id] + psginf)*cell_f_vol[c_id]);
      }
    });
  }
  else {
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      wcf[c_id] = w1[c_id] * c2[c_id] * crom[c_id]
                / ((cvar_pr[c_id] + psginf)*cell_f_vol[c_id]);
    });
  }
    /* Free memory */
    cs_field_bc_coeffs_clear(&bc_coeffs_loc);
}

/*---------------------------------------------------------------------------- */
