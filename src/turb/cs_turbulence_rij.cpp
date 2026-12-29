/*============================================================================
 * Rij-epsilon turbulence model.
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

#include "base/cs_defs.h"

/*----------------------------------------------------------------------------
 * Standard C library headers
 *----------------------------------------------------------------------------*/

#include <chrono>

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string>

#if defined(HAVE_MPI)
#include <mpi.h>
#endif

/*----------------------------------------------------------------------------
 * Local headers
 *----------------------------------------------------------------------------*/

#include "bft/bft_error.h"
#include "bft/bft_printf.h"

#include "base/cs_array.h"
#include "base/cs_base.h"
#include "alge/cs_blas.h"
#include "base/cs_boundary_conditions.h"
#include "base/cs_dispatch.h"
#include "cdo/cs_domain.h"
#include "base/cs_equation_iterative_solve.h"
#include "cdo/cs_equation_param.h"
#include "alge/cs_face_viscosity.h"
#include "base/cs_field.h"
#include "base/cs_field_default.h"
#include "base/cs_field_operator.h"
#include "base/cs_field_pointer.h"
#include "atmo/cs_atmo.h"
#include "alge/cs_gradient.h"
#include "lagr/cs_lagr.h"
#include "base/cs_log_iteration.h"
#include "base/cs_mass_source_terms.h"
#include "base/cs_math.h"
#include "base/cs_mem.h"
#include "mesh/cs_mesh.h"
#include "mesh/cs_mesh_quantities.h"
#include "base/cs_parall.h"
#include "base/cs_physical_constants.h"
#include "pprt/cs_physical_model.h"
#include "base/cs_porous_model.h"
#include "base/cs_prototypes.h"
#include "base/cs_reducers.h"
#include "base/cs_rotation.h"
#include "base/cs_solid_zone.h"
#include "base/cs_thermal_model.h"
#include "base/cs_time_step.h"
#include "base/cs_timer.h"
#include "base/cs_timer_stats.h"
#include "base/cs_turbomachinery.h"
#include "turb/cs_turbulence_bc.h"
#include "turb/cs_turbulence_model.h"
#include "turb/cs_turbulence_rij_projection.h"
#include "turb/cs_turbulence_rit.h"
#include "base/cs_volume_mass_injection.h"
#include "base/cs_velocity_pressure.h"
#include "base/cs_wall_functions.h"

/*----------------------------------------------------------------------------
 *  Header for the current file
 *----------------------------------------------------------------------------*/

#include "turb/cs_turbulence_rij.h"

/*----------------------------------------------------------------------------*/

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*=============================================================================
 * Local Macro Definitions
 *============================================================================*/

/* Tensor to vector (t2v) and vector to tensor (v2t) mask arrays */

#undef _T2V
#undef _IV2T
#undef _JV2T
#define _T2V {{0, 3, 5}, {3, 1, 4}, {5, 4, 2}};
#define _IV2T {0, 1, 2, 0, 1, 0};
#define _JV2T {0, 1, 2, 1, 2, 2};

/*=============================================================================
 * Local Structure Definitions
 *============================================================================*/

/* Exact source step: start state (projected state with the Godunov-type
   projection, state at the beginning of the time step otherwise) and rates
   of the increments over the time step */

typedef struct {

  const cs_real_6_t  *rij;      /* Reynolds stresses */
  const cs_real_t    *eps;      /* dissipation */
  const cs_real_3_t  *ut;       /* thermal turbulent flux, or nullptr */
  const cs_real_t    *tv;       /* thermal variance, or nullptr */
  const cs_real_t    *beta;     /* thermal expansion, or nullptr */
  const cs_real_t    *dt;       /* time step */

  cs_real_6_t        *rij_inc;  /* (R(dt) - R) / dt */
  cs_real_t          *eps_inc;  /* (eps(dt) - eps) / dt */
  cs_real_3_t        *ut_inc;   /* (u'T'(dt) - u'T') / dt, or nullptr */
  cs_real_t          *tv_inc;   /* (T'^2(dt) - T'^2) / dt, or nullptr */

  cs_real_t           inv_r;    /* inverse of the time scale ratio of the
                                   variance dissipation */

} _source_step_t;

/*============================================================================
 * Static global variables
 *============================================================================*/

/* Static option to select BFH slow return-to-isotropy model:
 * 0: baseline Rotta with wall damping alpha3 (Lai & So)
 * 1: Chung & Kim (1995) nonlinear model
 */
void
cs_turb_bfh_set_slow_model(int model)
{
  cs_get_glob_turb_rans_model()->bfh_slow_model = model;
}

int
cs_turb_bfh_get_slow_model(void)
{
  return cs_glob_turb_rans_model->bfh_slow_model;
}

void
cs_turb_bfh_set_c2_prime_inf(cs_real_t c2_prime_inf)
{
  cs_get_glob_turb_rans_model()->bfh_c2_prime_inf = c2_prime_inf;
}

cs_real_t
cs_turb_bfh_get_c2_prime_inf(void)
{
  return cs_glob_turb_rans_model->bfh_c2_prime_inf;
}

cs_real_t
cs_turb_bfh_get_beta2_iso(void)
{
  const cs_turb_rans_model_t *rans_mdl = cs_glob_turb_rans_model;
  if (rans_mdl->bfh_beta2_form == 1 || rans_mdl->bfh_beta2_form == 2)
    return 0.5 * rans_mdl->bfh_beta2_coef;
  return 0.5 * cs_turb_crij2;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Algebraic equilibrium of the BFH closure in a stationary,
 *        horizontally homogeneous and stably stratified surface layer.
 *
 * Weak equilibrium and P + B = eps give, in the local shear frame (s, t, z),
 * the normalized stresses r_s, r_t, r_z, the closed form of r_sz^2 and
 * Pr_t as functions of beta2. beta2 = 3/4 C_2 lambda_min(R/k) (C_2 = crij2,
 * beta2 = 0 without rapid term) is the root of
 * g(beta2) = 3/4 C_2 min(r_t, lambda_-) - beta2, sought by bisection on the
 * realizable values of beta2 (a relaxed fixed point may start from a
 * non-realizable state and miss the solution, e.g. for low C_R); the
 * smallest root is retained.
 * C_B follows bfh_cb_model, and the thermal closure uses
 * C_theta1 = c1trit and the time-scale ratio R of the thermal variance
 * (0.5 if there is none).
 *
 * \param[in]   rif  flux Richardson number (>= 0)
 * \param[out]  st   beta2, r_s, r_t, r_z, r_sz (< 0), Pr_t
 *
 * \return  true if a realizable solution exists
 */
/*----------------------------------------------------------------------------*/

bool
cs_turbulence_rij_bfh_equilibrium(cs_real_t  rif,
                                  cs_real_t  st[6])
{
  const cs_real_t c_r = cs_turb_crij1;
  const cs_real_t c_b_ref = cs_turb_crij3;
  const int cb_model = cs_glob_turb_rans_model->bfh_cb_model;
  const cs_real_t c_t1 = cs_turb_c1trit;

  cs_real_t r = 0.5;
  const cs_field_t *f_th = cs_thermal_model_field();
  if (f_th != nullptr) {
    const cs_field_t *f_tv
      = cs_field_by_composite_name_try(f_th->name, "variance");
    if (f_tv != nullptr)
      r = f_tv->get_key_double("variance_dissipation");
  }

  const cs_real_t om = 1. - rif;
  const cs_real_t c_l = 0.75 * cs_turb_crij2;
  /* beta2 of form 0 here, so that its isotropic value is C_2 / 2 */
  const cs_real_t beta2_iso = 0.5 * cs_turb_crij2;

  /* State for a given beta2 and g(beta2); false if not realizable */
  auto state = [&](cs_real_t  beta2,
                   cs_real_t  s_b[6],
                   cs_real_t &g) -> bool
  {
    const cs_real_t c_b
      = (cb_model == 1) ? c_b_ref * beta2 / beta2_iso : c_b_ref;
    const cs_real_t a_r = c_r*om - 2.*beta2 + c_b*rif;
    const cs_real_t iso = 2./3.*(c_r - 1.)*om;
    if (a_r <= 0.)
      return false;
    const cs_real_t r_s = (iso + 2.*(1. - beta2)) / a_r;
    const cs_real_t r_t = iso / a_r;
    const cs_real_t r_z = (iso - 2.*beta2 - 2.*(1. - c_b)*rif) / a_r;

    const cs_real_t a_t = c_t1*om - beta2 + 0.5*c_b*rif;
    const cs_real_t d_z = r_z - 2.*r*(1. - c_b)*rif/om;
    const cs_real_t m_r = r_z - beta2*(r_s + r_z);
    const cs_real_t b_t = (1. - c_b)*rif / a_t;
    const cs_real_t k_0 = m_r - b_t*(1. - beta2);
    const cs_real_t e = a_t*d_z - beta2;
    const cs_real_t den = a_r*e + b_t*a_t*a_t;
    if (r_z <= 0. || e <= 0. || !(cs::abs(den) > 0.))
      return false;

    const cs_real_t r_sz2 = (k_0*e - b_t*beta2*(1. - beta2)) / den;
    if (!(r_sz2 > 0.))
      return false;

    const cs_real_t lambda_m
      = 0.5*(r_s + r_z - sqrt(cs_math_pow2(r_s - r_z) + 4.*r_sz2));
    g = c_l*cs::min(r_t, lambda_m) - beta2;

    s_b[0] = beta2;
    s_b[1] = r_s;
    s_b[2] = r_t;
    s_b[3] = r_z;
    s_b[4] = -sqrt(r_sz2);
    s_b[5] = (a_t*a_t*r_sz2 + beta2*(1. - beta2)) / e;
    return true;
  };

  cs_real_t g = 0.;

  /* No rapid term */
  if (!(c_l > 0.))
    return state(0., st, g);

  /* Bracketing on [0, C_2 / 2] (lambda_min(R/k) <= 2/3), then bisection */
  const int n_samples = 200;
  const cs_real_t beta2_max = 0.5 * cs_turb_crij2;
  int n_roots = 0;
  cs_real_t b_lo = -1., b_hi = -1.;
  cs_real_t s_p[6], g_p = 0.;
  bool ok_p = state(0., s_p, g_p);
  for (int j = 1; j <= n_samples; j++) {
    const cs_real_t beta2 = beta2_max * j / n_samples;
    cs_real_t s_j[6], g_j = 0.;
    const bool ok_j = state(beta2, s_j, g_j);
    if (ok_p && ok_j && g_p*g_j <= 0.) {
      if (n_roots == 0) {
        b_lo = beta2 - beta2_max / n_samples;
        b_hi = beta2;
      }
      n_roots++;
    }
    ok_p = ok_j;
    g_p = g_j;
  }

  const int verbosity
    = cs_field_get_equation_param_const(CS_F_(rij))->verbosity;

  if (n_roots == 0) {
    if (verbosity >= 2)
      bft_printf(_(" %s: no realizable solution (Ri_f = %g)\n"),
                 __func__, rif);
    return false;
  }
  if (n_roots > 1 && verbosity >= 2)
    bft_printf(_(" %s: %d roots for beta2 (Ri_f = %g), the smallest is"
                 " retained\n"), __func__, n_roots, rif);

  cs_real_t g_lo = 0.;
  state(b_lo, st, g_lo);
  for (int it = 0; it < 60; it++) {
    const cs_real_t b_mid = 0.5*(b_lo + b_hi);
    cs_real_t s_m[6], g_m = 0.;
    if (!state(b_mid, s_m, g_m))
      break;
    if (g_lo*g_m <= 0.)
      b_hi = b_mid;
    else {
      b_lo = b_mid;
      g_lo = g_m;
    }
  }

  return state(0.5*(b_lo + b_hi), st, g);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Algebraic equilibrium of the LRR closure with a simple gradient
 *        (SGDH) heat flux in a stationary, horizontally homogeneous and
 *        stratified surface layer.
 *
 * Weak equilibrium and P + B = eps, with
 * Phi = -C_1 eps (r - 2/3 I) - C_2 (P - 2/3 P_k I) - C_3 (G - 2/3 G_k I)
 * (C_1 = crij1, C_2 = crij2, C_3 = crij3); the horizontal heat flux is zero
 * with SGDH. With p = P_k / eps = 1 / (1 - Ri_f), q = p - 1:
 *   r_z = 2/3 + (2/3 C_2 p - 2 (1 - 2/3 C_3) q - 2/3) / C_1,
 *   r_sz^2 = (1 - C_2) r_z p / C_1,
 * and Pr_t = sigma_t |r_sz| / (C_mu sigma), sigma = S k / eps = p / |r_sz|,
 * sigma_t being the turbulent Schmidt number of the thermal scalar.
 *
 * \param[in]   rif  flux Richardson number (< 1)
 * \param[out]  st   0, r_s, r_t, r_z, r_sz (< 0), Pr_t
 *
 * \return  true if a realizable solution exists
 */
/*----------------------------------------------------------------------------*/

bool
cs_turbulence_rij_lrr_equilibrium(cs_real_t  rif,
                                  cs_real_t  st[6])
{
  const cs_real_t c_1 = cs_turb_crij1;
  const cs_real_t c_2 = cs_turb_crij2;
  const cs_real_t c_3 = cs_turb_crij3;

  cs_real_t sig_t = 1.;
  const cs_field_t *f_th = cs_thermal_model_field();
  if (f_th != nullptr)
    sig_t = f_th->get_key_double("turbulent_schmidt");

  if (!(rif < 1.))
    return false;

  const cs_real_t p = 1. / (1. - rif);
  const cs_real_t q = p - 1.;
  const cs_real_t c23 = 2./3.;

  const cs_real_t r_z = c23 + (c23*c_2*p - 2.*(1. - c23*c_3)*q - c23) / c_1;
  const cs_real_t r_s
    = c23 + (2.*(1. - c_2)*p + c23*c_2*p - c23*c_3*q - c23) / c_1;
  const cs_real_t r_t = c23 + (c23*c_2*p - c23*c_3*q - c23) / c_1;
  const cs_real_t r_sz2 = (1. - c_2)*r_z*p / c_1;

  if (!(r_z > 0.) || !(r_t > 0.) || !(r_sz2 > 0.) || !(r_s*r_z > r_sz2))
    return false;

  const cs_real_t r_sz = sqrt(r_sz2);
  const cs_real_t sigma = p / r_sz;

  st[0] = 0.;
  st[1] = r_s;
  st[2] = r_t;
  st[3] = r_z;
  st[4] = -r_sz;
  st[5] = sig_t * r_sz / (cs_turb_cmu * sigma);

  return true;
}

void
cs_turb_bfh_set_aw(cs_real_t aw)
{
  cs_get_glob_turb_rans_model()->bfh_aw = aw;
}

cs_real_t
cs_turb_bfh_get_aw(void)
{
  return cs_glob_turb_rans_model->bfh_aw;
}

void
cs_turb_bfh_set_pw(cs_real_t pw)
{
  cs_get_glob_turb_rans_model()->bfh_pw = pw;
}

cs_real_t
cs_turb_bfh_get_pw(void)
{
  return cs_glob_turb_rans_model->bfh_pw;
}

/*============================================================================
 * Private function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute all eigenvalues of a 3x3 symmetric matrix
 *        with symmetric storage.
 *
 * Based on: Oliver K. Smith "eigenvalues of a symmetric 3x3 matrix",
 *           Communication of the ACM (April 1961)
 *           (Wikipedia article entitled "Eigenvalue algorithm")
 *
 * \param[in]  m          3x3 symmetric matrix (m11, m22, m33, m12, m23, m13)
 * \param[out] eig_vals   size 3 vector
 */
/*----------------------------------------------------------------------------*/

static CS_F_HOST_DEVICE void
_sym_33_eigen(const cs_real_t  m[6],
              cs_real_t        eig_vals[3])
{
  constexpr cs_real_t c_1ov3 = 1./3.;
  constexpr cs_real_t c_1ov6 = 1./6.;

  cs_real_t  e, e1, e2, e3;

  cs_real_t  p1 = cs_math_3_square_norm((const cs_real_t *)(m+3));
  cs_real_t  d2 = cs_math_3_square_norm((const cs_real_t *)m);

  cs_real_t  tr = (m[0] + m[1] + m[2]);
  cs_real_t  tr_third = c_1ov3 * tr;

  e1 = m[0] - tr_third, e2 = m[1] - tr_third, e3 = m[2] - tr_third;
  cs_real_t  p2 = e1*e1 + e2*e2 + e3*e3 + 2.*p1;

  cs_real_t  p = sqrt(p2*c_1ov6);

  if (p1 > cs_math_epzero*d2 && p > 0.) { /* m is not diagonal */

    cs_real_6_t  n;
    cs_real_t  ovp = 1./p;

    for (int  i = 0; i < 3; i++) {
      /* Diagonal */
      n[i] = ovp * (m[i] - tr_third);
      /* Extra diagonal */
      n[3 + i] = ovp * m[3 + i];
    }

    /* r should be between -1 and 1 but truncation error and bad conditioning
       can lead to slightly under/over-shoot */
    cs_real_t  r = 0.5 * cs_math_sym_33_determinant(n);

    cs_real_t  cos_theta, cos_theta_2pi3;
    if (r <= -1.) {
      cos_theta = 0.5; /* theta = pi/3; */
      cos_theta_2pi3 = -1.;
    }
    else if (r >= 1.) {
      cos_theta = 1.; /* theta = 0.; */
      cos_theta_2pi3 = -0.5;
    }
    else {
      cos_theta = cos(c_1ov3*acos(r));
      cos_theta_2pi3 = cos(c_1ov3*(acos(r) + 2.*cs_math_pi));
    }

    /* eigenvalues computed should satisfy e1 < e2 < e3 */
    e3 = tr_third + 2.*p*cos_theta;
    e1 = tr_third + 2.*p*cos_theta_2pi3;
    e2 = tr - e1 -e3; // since tr(m) = e1 + e2 + e3

  }
  else { /* m is diagonal */

    e1 = m[0], e2 = m[1], e3 = m[2];

  } /* diagonal or not */

  if (e3 < e2) e = e3, e3 = e2, e2 = e;
  if (e3 < e1) e = e3, e3 = e1, e1 = e2, e2 = e;
  else {
    if (e2 < e1) e = e2, e2 = e1, e1 = e;
  }

  /* Return values */
  eig_vals[0] = e1;
  eig_vals[1] = e2;
  eig_vals[2] = e3;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief returns the value of A with the sign of B.
 *
 *  \param[in]  a  real A
 *  \param[in]  b  real B
 */
/*----------------------------------------------------------------------------*/

static CS_F_HOST_DEVICE cs_real_t
_sign(cs_real_t  a,
      cs_real_t  b)

{
  cs_real_t sgn = (b < 0) ? - 1 : 1;

  return (sgn * cs::abs(a));
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Clipping of alpha in the framwork of the Rij-EBRSM model.
 *
 *  \param[in, out]  ctx         reference to dispatch context
 *  \param[in]       f_id        field id of alpha variable
 *  \param[in]       n_cells     number of cells
 *  \param[in]       alpha_min   minimum acceptable value for alpha
 */
/*----------------------------------------------------------------------------*/

static void
_clip_alpha(cs_dispatch_context  &ctx,
            int                   f_id,
            cs_lnum_t             n_cells,
            const cs_real_t       alpha_min[])
{
  cs_real_t *cvar_al = cs_field(f_id)->val;

  int kclipp = cs_field_key_id("clipping_id");

  /* Postprocess clippings ? */
  cs_real_t *cpro_a_clipped = nullptr;
  int clip_a_id = cs_field(f_id)->get_key_int(kclipp);
  if (clip_a_id > -1) {
    cpro_a_clipped = cs_field(clip_a_id)->val;
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      cpro_a_clipped[c_id] = 0.;
    });
  }

  /* Min, max, and clipping (edit to avoid exactly zero values) */

  struct cs_data_2int_2float rd;
  struct cs_reduce_min1float_max1float_sum2int reducer;

  ctx.parallel_for_reduce
    (n_cells, rd, reducer,
     [=] CS_F_HOST_DEVICE (cs_lnum_t c_id, cs_data_2int_2float &res) {
       res.r[0] = cvar_al[c_id];
       res.r[1] = cvar_al[c_id];
       res.i[0] = 0;
       res.i[1] = 0;

       if (cvar_al[c_id] < alpha_min[c_id]) {
         if (clip_a_id > -1)
           cpro_a_clipped[c_id] = alpha_min[c_id]-cvar_al[c_id];
         res.i[0] = 1;
         cvar_al[c_id] = alpha_min[c_id];
       }
       else if (cvar_al[c_id] >= 1) {
         if (clip_a_id > -1)
           cpro_a_clipped[c_id] = cvar_al[c_id]-1.0;
         res.i[1] = 1;
         cvar_al[c_id] = 1.0;
       }
     });

  ctx.wait();

  cs_lnum_t iclpmn[1] = {rd.i[0]}, iclpmx[1] = {rd.i[1]};
  cs_real_t vmin[1] = {rd.r[0]}, vmax[1] = {rd.r[1]};
  cs_log_iteration_clipping_field(f_id,
                                  iclpmn[0], iclpmx[0],
                                  vmin, vmax,
                                  iclpmn, iclpmx);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Arrays of the exact source step (see _source_step_t).
 *
 * \param[in]  f_rij  Reynolds stress field
 * \param[in]  f_eps  dissipation field
 *
 * \return  start state and increment arrays
 */
/*----------------------------------------------------------------------------*/

static _source_step_t
_source_step_arrays(const cs_field_t  *f_rij,
                    const cs_field_t  *f_eps)
{
  _source_step_t ss = {nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
                       nullptr, nullptr, nullptr, nullptr, 0.};

  const cs_field_t *f_t = cs_thermal_model_field();
  const cs_field_t *f_ut = nullptr, *f_tv = nullptr;
  if (f_t != nullptr) {
    f_ut = cs_field_by_composite_name_try(f_t->name, "turbulent_flux");
    f_tv = cs_field_get_variance(f_t);
  }
  if (f_ut == nullptr || f_tv == nullptr)
    f_ut = f_tv = nullptr;

  const cs_field_t *f_ss[4] = {f_rij, f_eps, f_ut, f_tv};
  cs_real_t *s_val[4] = {nullptr, nullptr, nullptr, nullptr};
  cs_real_t *i_val[4] = {nullptr, nullptr, nullptr, nullptr};

  for (int i = 0; i < 4; i++) {
    if (f_ss[i] == nullptr)
      continue;
    /* With the projection, the second moments, epsilon and the DFM
       scalars all follow their equations from the beginning of the time
       step (the projection only gives their production) */
    s_val[i] = f_ss[i]->val_pre;
    i_val[i] = cs_field_by_double_composite_name_try("algo:", f_ss[i]->name,
                                                     "_source_step")->val;
  }

  ss.rij = (const cs_real_6_t *)s_val[0];
  ss.eps = s_val[1];
  ss.ut = (const cs_real_3_t *)s_val[2];
  ss.tv = s_val[3];
  ss.rij_inc = (cs_real_6_t *)i_val[0];
  ss.eps_inc = i_val[1];
  ss.ut_inc = (cs_real_3_t *)i_val[2];
  ss.tv_inc = i_val[3];

  const cs_field_t *f_beta = cs_field_try("thermal_expansion");
  if (   f_beta != nullptr && f_ut != nullptr
      && cs_glob_turb_rans_model->has_buoyant_term == 1)
    ss.beta = f_beta->val;

  if (f_tv != nullptr)
    ss.inv_r = 1. / f_tv->get_key_double("variance_dissipation");

  ss.dt = CS_F_(dt)->val;

  return ss;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Exact source step in a cell: relaxation, dissipation and buoyancy
 *        of Rij, epsilon, the thermal turbulent flux and variance, with
 *        rates frozen over the time step.
 *
 * The rates are the given coefficients times eps / k of the start state.
 *
 * \param[in]  ss      source step arrays
 * \param[in]  c_id    cell id
 * \param[in]  a_o     damping rate of R, in units of eps / k
 * \param[in]  a_s     isotropic source rate of R (2/3 sigma k I), in units
 *                     of eps / k
 * \param[in]  a_e     destruction rate of epsilon, in units of eps / k
 * \param[in]  ce3     buoyancy constant of epsilon
 * \param[in]  c_b     buoyancy redistribution constant
 * \param[in]  grav    gravity
 */
/*----------------------------------------------------------------------------*/

static inline CS_F_HOST_DEVICE void
_source_step_cell(const _source_step_t  &ss,
                  cs_lnum_t              c_id,
                  cs_real_t              a_o,
                  cs_real_t              a_s,
                  cs_real_t              a_e,
                  cs_real_t              ce3,
                  cs_real_t              c_b,
                  const cs_real_t        grav[3])
{
  const cs_real_t dt = ss.dt[c_id];
  const cs_real_t q0[3]
    = {(ss.ut != nullptr) ? ss.ut[c_id][0] : 0.,
       (ss.ut != nullptr) ? ss.ut[c_id][1] : 0.,
       (ss.ut != nullptr) ? ss.ut[c_id][2] : 0.};
  const cs_real_t v0 = (ss.tv != nullptr) ? ss.tv[c_id] : 0.;
  const cs_real_t beta = (ss.beta != nullptr) ? ss.beta[c_id] : 0.;

  const cs_real_t *r0 = ss.rij[c_id];
  const cs_real_t k0 = 0.5*(r0[0] + r0[1] + r0[2]);
  const cs_real_t inv_tau = (k0 > 0.) ? ss.eps[c_id] / k0 : 0.;

  cs_real_t r1[6], q1[3], v1, e1;
  cs_turbulence_rit_source_step(a_o*inv_tau, a_s*inv_tau, ss.inv_r*inv_tau,
                                a_e*inv_tau, ce3, c_b,
                                beta, grav, dt,
                                ss.rij[c_id], q0, v0, ss.eps[c_id],
                                r1, q1, &v1, &e1);

  for (int ij = 0; ij < 6; ij++)
    ss.rij_inc[c_id][ij] = (r1[ij] - ss.rij[c_id][ij]) / dt;
  ss.eps_inc[c_id] = (e1 - ss.eps[c_id]) / dt;
  if (ss.ut_inc != nullptr) {
    for (int i = 0; i < 3; i++)
      ss.ut_inc[c_id][i] = (q1[i] - q0[i]) / dt;
    ss.tv_inc[c_id] = (v1 - v0) / dt;
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute \f$ \overline{\vect{u}' \rho'}\f$
 *
 * \param[in]   phase_id  turbulent phase id (-1 for single phase flow)
 * \param[out]  up_rhop   correlation fluctuation of velocity and density
 */
/*----------------------------------------------------------------------------*/

static void
_compute_up_rhop(int                 phase_id,
                 cs_real_t           up_rhop[][3])
{
  const cs_lnum_t n_cells = cs_glob_mesh->n_cells;
  const cs_lnum_t n_cells_ext = cs_glob_mesh->n_cells_with_ghosts;
  const cs_lnum_t n_b_faces = cs_glob_mesh->n_b_faces;

  cs_dispatch_context ctx;

  cs_field_t *f_rij = CS_F_(rij);
  cs_field_t *f_eps = CS_F_(eps);
  cs_field_t *f_omg = CS_F_(omg);
  cs_field_t *f_rho = CS_F_(rho);
  cs_field_t *f_rho_b = CS_F_(rho_b);

  if (phase_id >= 0) {
    f_rij = CS_FI_(rij, phase_id);
    f_eps = CS_FI_(eps, phase_id);
    f_omg = CS_FI_(omg, phase_id);
    f_rho = CS_FI_(rho, phase_id);
    f_rho_b = CS_FI_(rho_b, phase_id);
  }

  const cs_real_6_t *cvara_rij = (const cs_real_6_t *)f_rij->val_pre;
  cs_real_t *rho = f_rho->val;
  cs_real_t *rho_b = f_rho_b->val;

  const cs_equation_param_t *eqp
    = cs_field_get_equation_param_const(f_rij);

  cs_real_t cons = -1.5 * cs_turb_cmu;

  const cs_field_t *thf = cs_thermal_model_field();
  if (thf != nullptr) {
    const cs_real_t turb_schmidt = thf->get_key_double("turbulent_schmidt");
    cons = -1.5 * cs_turb_cmu / turb_schmidt;
  }
  const cs_velocity_pressure_model_t  *vp_model
    = cs_glob_velocity_pressure_model;
  const int idilat = vp_model->idilat;

  if (phase_id >= 0)
    thf = CS_FI_(h_tot, phase_id);

  const int kturt = cs_field_key_id("turbulent_flux_model");
  int turb_flux_model = 0;
  if (thf != nullptr)
    turb_flux_model = thf->get_key_int(kturt);
  const int turb_flux_model_type = turb_flux_model / 10;

  cs_field_t *f_hf = nullptr;
  if (thf != nullptr)
    f_hf = cs_field_by_composite_name_try(thf->name, "turbulent_flux");

  /* We want to use the computed turbulent heat fluxes (when they exist)
     when we are not dealing with atmo cases */
  if (   (f_hf != nullptr && cs_glob_physical_model_flag[CS_ATMOSPHERIC] < 1)
      || cs::any_eq(turb_flux_model_type, 3, 2) ) {

    /* Using thermal fluxes
     * (only for thermal scalar for the moment) */
    cs_field_t *f_beta = cs_field_try("thermal_expansion");

    if (f_beta != nullptr) {
      /* Value of the corresponding turbulent flux */
      cs_real_3_t *xut = (cs_real_3_t *)f_hf->val;

      const cs_real_t *beta = f_beta->val;

      /* finalize rho'u' = -rho beta T'u' = -rho beta C k/eps R.gradT */
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {

        const cs_real_t factor = - beta[c_id] * rho[c_id];

        for (cs_lnum_t i = 0; i < 3; i++)
          up_rhop[c_id][i] = factor * xut[c_id][i];

      });
    }
    else { // beta = 0
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        up_rhop[c_id][0] = 0.;
        up_rhop[c_id][1] = 0.;
        up_rhop[c_id][2] = 0.;
      });
    }
    ctx.wait();
  }

  /* Note that the buoyant term is normally expressed in term of
   * (u'T') or (u'rho') here modelled with a GGDH:
   *   (u'rho') = C * k/eps * R_ij Grad_j(rho)
   */

  else {

    /* Boussinesq or anelastic approximation:
     * buoyant terms in function of gradT */
    if (   idilat == 0
        || cs_glob_physical_model_flag[CS_ATMOSPHERIC] >= 1) {

      /* TODO take all buoyant scalars */

      if (thf != nullptr) {

        /* Using thermal fluxes
         * (only for thermal scalar for the moment) */
        cs_field_t *f_beta = cs_field_try("thermal_expansion");

        if (f_beta != nullptr) {

          /* finalize rho'u' = -rho beta T'u' = -rho beta C k/eps R.gradT */
          const cs_real_t *beta = f_beta->val;

          cs_array_2d<cs_real_t> gradt(n_cells_ext, 3, cs_alloc_mode);

          cs_field_gradient_scalar(thf,
                                   false,  /* use current (not previous) value */
                                   1,      /* inc */
                                   gradt.data<cs_real_3_t>());

          if (f_eps != nullptr) {
            const cs_real_t *cvara_ep = f_eps->val_pre;
            ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
              cs_real_t rit[3];
              cs_math_sym_33_3_product(cvara_rij[c_id],
                                       gradt.sub_array(c_id),
                                       rit);

              /* factor = - rho beta C k/eps */
              const cs_real_t factor = - beta[c_id] * rho[c_id] * cons
                                         * cs_math_6_trace(cvara_rij[c_id])
                                         / (2. * cvara_ep[c_id]);

              for (cs_lnum_t i = 0; i < 3; i++)
                up_rhop[c_id][i] = factor * rit[i];
            });
          }
          else {
            assert(f_omg != nullptr);
            const cs_real_t *cvara_omg = f_omg->val_pre;
            const cs_real_t cmu = cs_turb_cmu;

            ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
              cs_real_t rit[3];
              cs_math_sym_33_3_product(cvara_rij[c_id],
                                       gradt.sub_array(c_id),
                                       rit);

              /* factor = - rho beta C 1/( Cmu ome) */
              const cs_real_t factor = - beta[c_id] * rho[c_id] * cons
                                         * cs_math_6_trace(cvara_rij[c_id])
                                         / (cmu * cvara_omg[c_id]);

              for (cs_lnum_t i = 0; i < 3; i++)
                up_rhop[c_id][i] = factor * rit[i];
            });
          }

          ctx.wait();

        }

        else { // beta = 0
          ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
            up_rhop[c_id][0] = 0.;
            up_rhop[c_id][1] = 0.;
            up_rhop[c_id][2] = 0.;
          });
          ctx.wait();
        }
      }

    }

    /* Not Boussinesq nor anelastic */
    else {

      cs_array_2d<cs_real_t> gradro(n_cells_ext, 3, cs_alloc_mode);

      /* Boundary conditions: Dirichlet romb
       * We impose in Dirichlet (coefa) the value romb */
      cs_array<cs_real_t> coefb(n_b_faces, cs_alloc_mode);

      cs_field_bc_coeffs_t bc_coeffs_loc(1);
      bc_coeffs_loc.a = rho_b;
      bc_coeffs_loc.b = coefb.data();

      cs_arrays_set_zero<cs_real_t, 1>(ctx, n_b_faces, bc_coeffs_loc.b);
      ctx.wait();

      /* Compute gradient */
      cs_halo_type_t halo_type = CS_HALO_STANDARD;
      cs_gradient_type_t gradient_type = CS_GRADIENT_GREEN_ITER;
      cs_gradient_type_by_imrgra(eqp->imrgra,
                                 &gradient_type,
                                 &halo_type);

      cs_gradient_scalar("density",
                         gradient_type,
                         halo_type,
                         1,             /* inc */
                         eqp->nswrgr,
                         0,             /* iphydp */
                         1,             /* w_stride */
                         eqp->verbosity,
                         (cs_gradient_limit_t)(eqp->imligr),
                         eqp->epsrgr,
                         eqp->climgr,
                         nullptr,          /* f_ext */
                         &bc_coeffs_loc,
                         rho,
                         nullptr,         /* c_weight */
                         nullptr,         /* cpl */
                         gradro.data<cs_real_3_t>());

      bc_coeffs_loc.a = nullptr;
      bc_coeffs_loc.b = nullptr;
      cs_field_bc_coeffs_clear(&bc_coeffs_loc);

      /* finalize rho'u' */
      if (f_eps != nullptr) {
        const cs_real_t *cvara_ep = f_eps->val_pre;
        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {

          cs_real_t rit[3];
          cs_math_sym_33_3_product(cvara_rij[c_id], gradro.sub_array(c_id), rit);

          const cs_real_t k_ov_eps =   cs_math_6_trace(cvara_rij[c_id])
                                     / (2.*cvara_ep[c_id]);

          for (cs_lnum_t i = 0; i < 3; i++)
            up_rhop[c_id][i] = cons * k_ov_eps * rit[i];

        });
      }
      else {
        assert(f_omg != nullptr);
        const cs_real_t *cvara_omg = f_omg->val_pre;
        const cs_real_t cmu = cs_turb_cmu;
        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {

          cs_real_t rit[3];
          cs_math_sym_33_3_product(cvara_rij[c_id], gradro.sub_array(c_id), rit);

          const cs_real_t k_ov_eps = 1./ (cmu * cvara_omg[c_id]);

          for (cs_lnum_t i = 0; i < 3; i++)
            up_rhop[c_id][i] = cons * k_ov_eps * rit[i];

        });
      }


      ctx.wait();

    }
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Terms of wall echo for \f$ R_{ij} \f$
 *        \f$var  = R_{11} \: R_{22} \: R_{33} \: R_{12} \: R_{13} \: R_{23}\f$
 *        \f$comp =  1 \:  2 \:  3 \:  4 \:  5 \:  6\f$
 *
 * \param[in]     phase_id    turbulent phase id (-1 for single phase flow)
 * \param[in]     prod        production
 * \param[in,out] rhs         work array for right-hand-side
 */
/*----------------------------------------------------------------------------*/

static void
_rij_echo(int              phase_id,
          const cs_real_t  prod[][6],
          cs_real_t        rhs[][6])
{
  const cs_lnum_t n_cells = cs_glob_mesh->n_cells;
  const cs_lnum_t n_cells_ext = cs_glob_mesh->n_cells_with_ghosts;

  const cs_real_t *cell_f_vol = cs_glob_mesh_quantities->cell_vol;

  cs_dispatch_context ctx;

  cs_field_t *f_rij = CS_F_(rij);
  cs_field_t *f_eps = CS_F_(eps);
  cs_field_t *f_rho = CS_F_(rho);

  if (phase_id >= 0) {
    f_rij = CS_FI_(rij, phase_id);
    f_eps = CS_FI_(eps, phase_id);
    f_rho = CS_FI_(rho, phase_id);
  }

  const cs_real_t *cvara_ep = (const cs_real_t *)f_eps->val_pre;
  const cs_real_6_t *cvara_rij = (const cs_real_6_t *)f_rij->val_pre;

  cs_real_t *cromo = nullptr;
  int iroext = f_rho->get_key_int("time_extrapolated");
  if ((cs_glob_time_scheme->isto2t > 0) && (iroext > 0))
    cromo = f_rho->val_pre;
  else
    cromo = f_rho->val;

  const cs_real_t d2s3 = 2./3;
  const cs_real_t cmu075 = cs::pow3ov4(cs_turb_cmu);

  /* Calculation in the orthogonal straight cells in corresponding walls
   * ------------------------------------------------------------------- */

  const cs_real_t *w_dist = cs_field("wall_distance")->val;

  cs_array_2d<cs_real_t> grad(n_cells_ext, 3, cs_alloc_mode);

  /* Current gradient */
  cs_field_gradient_scalar(cs_field("wall_distance"),
                           false,  /* use_previous_t */
                           1,      /* inc */
                           grad.data<cs_real_3_t>());

  /* Tensor indexing */

  const cs_real_t crijp1 = cs_turb_crijp1;
  const cs_real_t crijp2 = cs_turb_crijp2;
  const cs_real_t crij2 = cs_turb_crij2;
  const cs_real_t xkappa = cs_turb_xkappa;

  const int t2v[3][3] = _T2V;
  const int iv2t[6] = _IV2T;
  const int jv2t[6] = _JV2T;
  const cs_real_t m_deltaij[3][3] = {{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}};

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {

    cs_real_t w6[6] = {0., 0., 0., 0., 0., 0.};

    cs_real_t n[3];
    cs_math_3_normalize(grad.sub_array(c_id), n);
    /* Production and k */
    cs_real_t prod_k = 0.5 * cs_math_6_trace(prod[c_id]);

    const cs_real_t xk = 0.5 * cs_math_6_trace(cvara_rij[c_id]);
    cs_real_t epsk = cvara_ep[c_id] / xk;

    for (cs_lnum_t k = 0; k < 3; k++) {
      for (cs_lnum_t l = 0; l < 3; l++) {

        const cs_lnum_t kl = t2v[k][l];

        /* Terms with R km and Phi km;

           nk * nl * deltij[jj] in original expression,
           with deltij Kronecker delta so 1 for terms 0-2, 0 for terms 3-6.
           (we only have diagonal contributions) */

        const cs_real_t c_tr
          = n[k] * n[l]
            * (crijp1 * cvara_rij[c_id][kl] * epsk
               - (  crijp2 * crij2
                  * (prod[c_id][kl] - d2s3 * prod_k * m_deltaij[k][l])));

        w6[0] += c_tr;
        w6[1] += c_tr;
        w6[2] += c_tr;

      } /* End of loop on l */

      for (cs_lnum_t ij = 0; ij < 6; ij++) {

        cs_lnum_t i = iv2t[ij];
        cs_lnum_t j = jv2t[ij];

        const cs_lnum_t ki = t2v[k][i];
        const cs_lnum_t kj = t2v[k][j];

        w6[ij] +=   1.5 * n[k]
                    * (- (  crijp1
                           * (  cvara_rij[c_id][ki] * n[j]
                              + cvara_rij[c_id][kj] * n[i])
                           * epsk)
                       + (  crijp2 * crij2
                          * (  ( prod[c_id][ki]
                                -d2s3 * prod_k * m_deltaij[k][i]) * n[j]
                             + ( prod[c_id][kj]
                                -d2s3 * prod_k * m_deltaij[k][j]) * n[i])));

      } /* End of loop on ij */

    } /* End of loop on k */

    /* Distance to the wall and amortization function:
     *   For each calculation mode: same code, test
     *   Apart from the loop */

    const cs_real_t distxn = cs::max(w_dist[c_id], cs_math_epzero); //FIXME
    const cs_real_t tke = 0.5 * cs_math_6_trace(cvara_rij[c_id]);
    cs_real_t bb =   cmu075 * cs::pow3ov2(tke)
                   / (xkappa * cvara_ep[c_id] * distxn);
    bb = cs::min(bb, 1.0);

    for (cs_lnum_t ij = 0; ij < 6; ij++)
      rhs[c_id][ij] += cromo[c_id] * cell_f_vol[c_id] * w6[ij] * bb;

  }); /* End of loop on cells */

  ctx.wait();
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Gravity terms for \f$R_{ij}\f$
 *
 * \param[in]   f_rij     pointer to Rij field
 * \param[in]   up_rhop   work array for \f$ \vect{u}'\rho' \f$
 * \param[in]   gravity   gravity
 * \param[in]   st_prv_id id of the previous source term in case of
 *                        time extrapolation
 * \param[in]   c_st_prv  pointer to the previous source term id
 * \param[out]  fimp      implicit contribution
 * \param[out]  rhs       explicit right-hand side
 */
/*----------------------------------------------------------------------------*/

static void
_gravity_st_rij(const cs_field_t  *f_rij,
                const cs_real_t    up_rhop[][3],
                const cs_real_t    gravity[],
                int                st_prv_id,
                cs_real_6_t       *c_st_prv,
                cs_real_66_t      *fimp,
                cs_real_6_t       *rhs)
{
  const cs_mesh_t *m = cs_glob_mesh;
  const cs_mesh_quantities_t *fvq = cs_glob_mesh_quantities;
  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;

  const cs_real_t *cell_f_vol = fvq->cell_vol;

  const int coupled_components = cs_glob_turb_rans_model->irijco;

  const cs_real_t grav[3] = {gravity[0], gravity[1], gravity[2]};
  const cs_real_t g = cs_math_3_norm(grav);
  const cs_real_t o_m_crij3 = (1. - cs_turb_crij3);
  const cs_real_t crij3 = cs_turb_crij3;

  /* BFH: redistribution - C_B (G_ij - G_k R_ij / k), G_k = tr(G) / 2;
     other models: - C_3 (G_ij - 2/3 G_k delta_ij) */
  const bool is_bfh = (cs_glob_turb_model->model == CS_TURB_RIJ_EPSILON_BFH);
  const cs_real_6_t *cvara_rij = (const cs_real_6_t *)f_rij->val_pre;

  /* BFH state-dependent C_B = crij3 beta2 / beta2_iso */
  const cs_real_t *cpro_beta2 = nullptr;
  if (is_bfh && cs_glob_turb_rans_model->bfh_cb_model == 1)
    cpro_beta2 = cs_field("algo:rij_beta2")->val;
  const cs_real_t oo_beta2_iso
    = (cpro_beta2 != nullptr) ? 1. / cs_turb_bfh_get_beta2_iso() : 0.;

  const int t2v[3][3] = _T2V;
  const int iv2t[6] = _IV2T;
  const int jv2t[6] = _JV2T;

  cs_field_t *f_buo = cs_field_try("algo:rij_buoyancy");
  cs_array_2d<cs_real_t> cpro_buoyancy;

  if (f_buo != nullptr) {
    assert(f_buo->dim == 6);
    cpro_buoyancy = cs_array_2d<cs_real_t>(f_buo->val, n_cells_ext, 6);
  }
  else {
    cpro_buoyancy = cs_array_2d<cs_real_t>(n_cells_ext, 6, cs_alloc_mode);
  }
  cs_dispatch_context ctx;

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {

     cs_real_t gij[3][3];
     for (cs_lnum_t i = 0; i < 3; i++) {
       for (cs_lnum_t j = 0; j < 3; j++)
         gij[i][j] = up_rhop[c_id][i]*grav[j] + up_rhop[c_id][j]*grav[i];
     }

     const cs_real_t gkks3 = cs_math_33_trace(gij) / 3.;

     if (is_bfh) {
       const cs_real_t tke = 0.5 * cs_math_6_trace(cvara_rij[c_id]);
       const cs_real_t gk_ov_k = 0.5 * cs_math_33_trace(gij) / tke;
       const cs_real_t c_b = (cpro_beta2 != nullptr) ?
         crij3 * cpro_beta2[c_id] * oo_beta2_iso : crij3;
       for (cs_lnum_t ij = 0; ij < 6; ij++) {
         const cs_lnum_t i = iv2t[ij];
         const cs_lnum_t j = jv2t[ij];
         cpro_buoyancy(c_id, ij) =   gij[i][j] * (1. - c_b)
                                   + c_b * gk_ov_k * cvara_rij[c_id][ij];
       }
     }
     else {
       cpro_buoyancy(c_id, 0) = gij[0][0] * o_m_crij3 + crij3*gkks3;
       cpro_buoyancy(c_id, 1) = gij[1][1] * o_m_crij3 + crij3*gkks3;
       cpro_buoyancy(c_id, 2) = gij[2][2] * o_m_crij3 + crij3*gkks3;
       cpro_buoyancy(c_id, 3) = gij[0][1] * o_m_crij3;
       cpro_buoyancy(c_id, 4) = gij[1][2] * o_m_crij3;
       cpro_buoyancy(c_id, 5) = gij[0][2] * o_m_crij3;
     }

     /* If we extrapolate the source terms: previous ST */
     if (st_prv_id > -1) {
       for (cs_lnum_t ij = 0; ij < 6; ij++)
         c_st_prv[c_id][ij] += cpro_buoyancy(c_id, ij) * cell_f_vol[c_id];
     }
     /* Otherwise RHS */
     else {
       for (cs_lnum_t ij = 0; ij < 6; ij++)
        rhs[c_id][ij] += cpro_buoyancy(c_id, ij) * cell_f_vol[c_id];
     }

  });

  /* BFH: the sink part of C_B G_k R_ij / k (G_k < 0) is implicited
     exactly, with the same value on the six components */

  if (is_bfh) {
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      const cs_real_t tke = 0.5 * cs_math_6_trace(cvara_rij[c_id]);
      const cs_real_t gk = cs_math_3_dot_product(up_rhop[c_id], grav);
      const cs_real_t c_b = (cpro_beta2 != nullptr) ?
        crij3 * cpro_beta2[c_id] * oo_beta2_iso : crij3;
      const cs_real_t imp = - c_b * cs::min(gk, 0.) / tke;
      for (cs_lnum_t ij = 0; ij < 6; ij++)
        fimp[c_id][ij][ij] += cell_f_vol[c_id] * imp;
    });
    ctx.wait();
  }

  /* Partial implicitation in case of coupled component solver */

  if (coupled_components != 0) {

    const cs_real_6_t *cvara_var = (const cs_real_6_t *)f_rij->val_pre;

    cs_lnum_t solid_stride = 1;
    int *c_is_solid_zone_flag = cs_solid_zone_flag(cs_glob_mesh);
    const int c_is_solid_ref[1] = {0};
    if (c_is_solid_zone_flag == nullptr) {
      if (cs_alloc_mode > CS_ALLOC_HOST) {
        CS_MALLOC_HD(c_is_solid_zone_flag, 1, int, cs_alloc_mode);
        c_is_solid_zone_flag[0] = 0;
      }
      solid_stride = 0;
    }
    const int *c_is_solid = c_is_solid_zone_flag;
    if (c_is_solid == nullptr)
      c_is_solid = c_is_solid_ref;

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {

      const cs_lnum_t ind = solid_stride*c_id;
      if (c_is_solid[ind])
        return;  /* return from lambda function == continue in loop */

      cs_real_t implmat2add[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};

      const cs_real_t gkks3 = cs_math_3_dot_product(up_rhop[c_id], grav) / 3.;

      /* Compute inverse matrix of R^n
         (scaling by tr(R) for numerical stability) */
      cs_real_t matrn[6];
      const cs_real_t tke = 0.5 * cs_math_6_trace(cvara_var[c_id]);
      for (int ij = 0; ij < 6; ij++)
        matrn[ij] = cvara_var[c_id][ij] / tke;

      cs_real_t oo_matrn[6];
      cs_math_sym_33_inv_cramer(matrn, oo_matrn);
      for (int ij = 0; ij < 6; ij++)
        oo_matrn[ij] /= tke;

      if (gkks3 <= 0 && !is_bfh) {
        /* Term "C3 tr(G) Id"
           Compute inverse matrix of R^n
           (scaling by tr(R) for numerical stability) */

        for (cs_lnum_t i = 0; i < 3; i++) {
          for (cs_lnum_t j = 0; j < 3; j++) {
            cs_lnum_t ij = t2v[i][j];
            implmat2add[i][j] = -0.5 * gkks3 * oo_matrn[ij];
          }
        }
      }

      /* Identity constant, remove the negative eigen value of Gij
       * which is:
       * g.rho'u' - g ||rho'u'||
       */
      cs_real_t impl_id_cst =   g * cs_math_3_norm(up_rhop[c_id])
                              - cs_math_3_dot_product(grav, up_rhop[c_id]);
      if (is_bfh) {
        const cs_real_t c_b = (cpro_beta2 != nullptr) ?
          crij3 * cpro_beta2[c_id] * oo_beta2_iso : crij3;
        impl_id_cst *= cs::abs(1. - c_b);
      }

      for (cs_lnum_t i = 0; i < 3; i++) {
        for (cs_lnum_t j = 0; j < 3; j++) {
          cs_lnum_t ij = t2v[i][j];
          implmat2add[i][j] += 0.5 * impl_id_cst * oo_matrn[ij];
        }
      }

      /* Compute the 6x6 matrix A which verifies
       * A.R = M.R + R.M^t */
      cs_real_t impl_drsm[6][6];
      cs_math_reduce_sym_prod_33_to_66(implmat2add, impl_drsm);

      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        for (cs_lnum_t kl = 0; kl < 6; kl++)
          fimp[c_id][ij][kl] += cell_f_vol[c_id] * impl_drsm[ij][kl];
      }

    }); /* End of loop on cells */

    ctx.wait();

    CS_FREE(c_is_solid_zone_flag);
  } /* End of test on coupled components */

  ctx.wait();
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Gravity terms for \f$\epsilon\f$.
 *
 *  Terms for epsilon:
 *      rom*volumr*deps/dt =
 *                     ... + CEPS1*(EPS/K)*Max(0,(Gkk/2))*volume
 *
 * \param[in]       phase_id    turbulent phase id (-1 for single phase flow)
 * \param[in]       up_rhop     work array for \f$ \vect{u}'\rho' \f$
 * \param[in]       cell_f_vol  cell fluid volume
 * \param[in]       gravity     gravity
 * \param[in, out]  fimp        work array for implicite contribution
 * \param[in, out]  rhs         work array for right-hand side
 */
/*----------------------------------------------------------------------------*/

static void
_gravity_st_epsilon(int              phase_id,
                    const cs_real_t  up_rhop[][3],
                    const cs_real_t  cell_f_vol[],
                    const cs_real_t  gravity[],
                    cs_real_t        fimp[],
                    cs_real_t        rhs[])
{
  const cs_lnum_t n_cells = cs_glob_mesh->n_cells;
  const int kturt = cs_field_key_id("turbulent_flux_model");
  const int krvarfl = cs_field_key_id("variance_dissipation");

  const cs_real_t grav[3] = {gravity[0], gravity[1], gravity[2]};

  cs_dispatch_context ctx;

  cs_field_t *f_rij = CS_F_(rij);
  cs_field_t *f_eps = CS_F_(eps);
  cs_field_t *f_rho = CS_F_(rho);
  cs_field_t *f_mu = CS_F_(mu);
  if (phase_id >= 0) {
    f_rij = CS_FI_(rij, phase_id);
    f_eps = CS_FI_(eps, phase_id);
    f_rho = CS_FI_(rho, phase_id);
    f_mu = CS_FI_(mu, phase_id);
  }

  cs_fluid_properties_t *fp = cs_get_glob_fluid_properties();
  cs_real_t cp0 = fp->cp0;

  /* Specific heat for Prandtl calculation */
  const cs_field_t *f_cp = cs_field_try("specific_heat");
  cs_real_t *cpro_cp = nullptr;
  if (f_cp != nullptr)
    cpro_cp = f_cp->val;

  /* Internal coupling */
  cs_lnum_t solid_stride = 1;
  int *c_is_solid_zone_flag = cs_solid_zone_flag(cs_glob_mesh);
  const int c_is_solid_ref[1] = {0};
  if (c_is_solid_zone_flag == nullptr) {
    if (cs_alloc_mode > CS_ALLOC_HOST) {
      CS_MALLOC_HD(c_is_solid_zone_flag, 1, int, cs_alloc_mode);
      c_is_solid_zone_flag[0] = 0;
    }
    solid_stride = 0;
  }
  const int *c_is_solid = c_is_solid_zone_flag;
  if (c_is_solid == nullptr)
    c_is_solid = c_is_solid_ref;

  const cs_real_6_t *cvara_rij = (const cs_real_6_t *)f_rij->val_pre;
  const cs_real_t *cvara_ep = f_eps->val_pre;
  const cs_real_t *crom = f_rho->val;
  const cs_real_t *viscl = f_mu->val;

  const cs_turb_model_type_t model
    = (cs_turb_model_type_t)cs_glob_turb_model->model;
  const int dissip_buo_mdl = cs_glob_turb_rans_model->dissip_buo_mdl;

  const cs_real_t xct = cs_turb_xct;
  const cs_real_t ce3 = cs_turb_ce3;

  cs_field_t *f_alpha_theta = nullptr;

  cs_real_t rvarfl = 0.0;
  int turb_flux_model =  -1;

  cs_real_t _visls_0 = -1;
  cs_real_t *viscls = nullptr;

  cs_field_t *f_t = cs_thermal_model_field();
  if (f_t != nullptr) {
    turb_flux_model = f_t->get_key_int(kturt);

    cs_field_t *f_t_var = cs_field_get_variance(f_t);
    if (f_t_var != nullptr)
      rvarfl = f_t_var->get_key_double(krvarfl);

    int ifcvsl = f_t->get_key_int("diffusivity_id");
    if (ifcvsl > -1) {
      viscls = cs_field(ifcvsl)->val;
    }
    else {
      _visls_0 = f_t->get_key_double("diffusivity_ref");
    }

    f_alpha_theta = cs_field_by_composite_name_try(f_t->name, "alpha");
  }

  cs_real_t *alpha_theta = nullptr;
  if (f_alpha_theta != nullptr)
    alpha_theta = f_alpha_theta->val;

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {

    const cs_lnum_t ind = solid_stride*c_id;
    if (c_is_solid[ind])
      return;  /* return from lambda function == continue in loop */

    cs_real_t xcp = cp0;
    if (cpro_cp != nullptr)
      xcp = cpro_cp[c_id];

    const cs_real_t g_up_rhop = cs_math_3_dot_product(grav, up_rhop[c_id]);

    const cs_real_t tke = 0.5 * cs_math_6_trace(cvara_rij[c_id]);

    cs_real_t time_scale = tke / cvara_ep[c_id];

    if (model == CS_TURB_RIJ_EPSILON_EBRSM) {

      /* Calculation of the Durbin time scale */
      const cs_real_t xttkmg
        = xct*sqrt(viscl[c_id] / crom[c_id] / cvara_ep[c_id]);

      time_scale = cs::max(time_scale, xttkmg);

      /* Calculation of the mixed time scale for EB thermal
       *  flux models (Dehoux, 2017)
       *  Done for EB-GGDG (11), EB-AFM (21) and EB-DFM (31)
       *  */

      if (cs::any_eq(turb_flux_model,11, 21, 31)) {
        cs_real_t prdtl = viscl[c_id]*xcp;
        if (viscls != nullptr)
          prdtl /= viscls[c_id];
        else
          prdtl /= _visls_0;

        cs_real_t xr
          = (1.0 - alpha_theta[c_id])*prdtl + alpha_theta[c_id]*rvarfl;

        time_scale = time_scale * sqrt(xr)/sqrt(prdtl);
      }
    }

    if (dissip_buo_mdl == 1) {
      fimp[c_id] +=  ce3 * g_up_rhop/time_scale
                     / cvara_ep[c_id] * cell_f_vol[c_id];
      rhs[c_id] +=   ce3
                   * g_up_rhop/time_scale * cell_f_vol[c_id];
    }
    else {
      rhs[c_id] +=   ce3
                   * cs::max(0., g_up_rhop/time_scale) * cell_f_vol[c_id];
    }
  });

  ctx.wait();
  CS_FREE(c_is_solid_zone_flag);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Prepare the resolution of the coupled Reynolds stress components
 *        for the \f$ R_{ij} - \varepsilon \f$ RANS (LRR) turbulence model.
 *
 * \param[in]   f_rij     pointer to Rij field
 * \param[in]   phase_id  turbulent phase id (-1 for single phase flow)
 * \param[in]   gradv     work array for the velocity grad term
 * \param[in]   prod      work array for production
 * \param[in]   up_rhop   work array for \f$ \vect{u}'\rho' \f$
 * \param[in]   grav      gravity
 * \param[out]  viscf     visc*surface/dist at internal faces
 * \param[out]  viscb     visc*surface/dist at edge faces
 * \param[out]  viscce    Daly Harlow diffusion term
 * \param[out]  rhs       right hand side
 * \param[out]  fimp      Implicit term (containing unsteady term)
 * \param[out]  weighf    working array
 * \param[out]  weighb    working array
 */
/*----------------------------------------------------------------------------*/

static void
_pre_solve_lrr(const cs_field_t  *f_rij,
               int                phase_id,
               const cs_real_t    gradv[][3][3],
               const cs_real_t    prod[][6],
               const cs_real_t    up_rhop[][3],
               const cs_real_t    grav[],
               cs_real_t          viscf[],
               cs_real_t          viscb[],
               cs_real_t          viscce[][6],
               cs_real_t          rhs[][6],
               cs_real_t          fimp[][6][6],
               cs_real_t          weighf[][2],
               cs_real_t          weighb[])
{
  const cs_mesh_t *m = cs_glob_mesh;
  const cs_mesh_quantities_t *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;

  const cs_real_t *cell_f_vol = fvq->cell_vol;

  cs_dispatch_context ctx;

  cs_field_t *f_eps = CS_F_(eps);
  cs_field_t *f_rho = CS_F_(rho);
  cs_field_t *f_mu = CS_F_(mu);

  if (phase_id >= 0) {
    f_eps = CS_FI_(eps, phase_id);
    f_rho = CS_FI_(rho, phase_id);
    f_mu = CS_FI_(mu, phase_id);
  }

  const cs_real_t *crom = f_rho->val;
  const cs_real_t *viscl = f_mu->val;
  const cs_real_t *cvara_ep = f_eps->val_pre;
  const cs_real_6_t *cvara_var = (const cs_real_6_t *)f_rij->val_pre;

  const cs_equation_param_t *eqp
    = cs_field_get_equation_param_const(f_rij);

  if (eqp->verbosity >= 1) {
    bft_printf(" Solving the variable %s\n",
               cs_field_get_label(f_rij));
  }

  const int coupled_components = cs_glob_turb_rans_model->irijco;


  cs_real_6_t *c_st_prv = nullptr;
  int kstprv = cs_field_key_id("source_term_prev_id");
  int st_prv_id = f_rij->get_key_int(kstprv);
  if (st_prv_id > -1)
    c_st_prv = (cs_real_6_t *)cs_field(st_prv_id)->val;

  cs_real_6_t *cpro_press_correl = nullptr;
  {
    cs_field_t *f_psc = cs_field_try("algo:rij_pressure_strain_correlation");
    if (f_psc != nullptr) {
      assert(f_psc->dim == 6);
      cpro_press_correl = (cs_real_6_t *)f_psc->val;
    }
  }

  /* Time extrapolation ? */
  cs_real_t *cromo = nullptr;
  int iroext = f_rho->get_key_int("time_extrapolated");
  if ((iroext > 0) && (st_prv_id > -1))
    cromo = f_rho->val_pre;
  else
    cromo = f_rho->val;

  /* Coefficient of the "Coriolis-type" term */
  const int icorio = cs_glob_physical_constants->icorio;
  const cs_turbomachinery_model_t tm_model = cs_turbomachinery_get_model();
  cs_real_t ccorio = 0;
  if (icorio == 1)
    ccorio = 2; /* Relative velocity formulation */
  else if (tm_model == CS_TURBOMACHINERY_FROZEN)
    ccorio = 1; /* Mixed relative/absolute velocity formulation */

  const cs_real_t d1s2 = 0.5;
  const cs_real_t d1s3 = 1./3;
  const cs_real_t d2s3 = 2./3;

  const cs_real_t crij1 = cs_turb_crij1;
  const cs_real_t crij2 = cs_turb_crij2;
  const cs_real_t crijeps = cs_turb_crij_eps;
  const cs_real_t csrij  = cs_turb_csrij;
  const cs_real_t ce3 = cs_turb_ce3;

  const int t2v[3][3] = _T2V;
  const int iv2t[6] = _IV2T;
  const int jv2t[6] = _JV2T;
  const cs_real_t m_deltaij[3][3] = {{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}};
  const cs_real_t st_deltaij[6] = {1, 1, 1, 0, 0, 0};

  const int *c_is_solid = cs_solid_zone_flag(cs_glob_mesh);

  /* Exact source step of the Rotta, dissipation and buoyancy terms */

  const int st_scheme = cs_glob_turb_rans_model->source_time_stepping;
  const bool is_source_step
    = (st_scheme == CS_TURB_RIJ_SOURCE_TS_EXPONENTIAL);

  _source_step_t ss = {nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
                       nullptr, nullptr, nullptr, nullptr, 0.};
  if (is_source_step)
    ss = _source_step_arrays(f_rij, f_eps);

  const cs_real_t ce2 = cs_turb_ce2;
  const cs_real_t crij3 = cs_turb_crij3;
  const cs_real_t g3[3] = {grav[0], grav[1], grav[2]};

  /* Production, Pressure-Strain correlation, dissipation
   * ---------------------------------------------------- */

  const cs_rotation_t *rotation = cs_glob_rotation;

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {

    if (c_is_solid != nullptr) {
      if (c_is_solid[c_id])
        return;  /* return from lambda function == continue in loop */
    }

    cs_real_t impl_drsm[6][6] = {0};

    /* Production (with the Godunov-type projection, rebuilt from it) */
    cs_real_t p_ij[6];
    for (cs_lnum_t ij = 0; ij < 6; ij++)
      p_ij[ij] = prod[c_id][ij];

    const cs_real_t k_prod = 0.5 * cs_math_6_trace(p_ij);
    const cs_real_t tke = 0.5 * cs_math_6_trace(cvara_var[c_id]);

    /* Exact source step of the Rotta term
     *   - C_R eps/k (R - 2/3 k I) - 2/3 eps I,
     * of the dissipation of epsilon and of the buoyancy terms */
    if (is_source_step)
      _source_step_cell(ss, c_id, crij1, crij1 - crijeps, ce2,
                        ce3, crij3, g3);

    cs_real_t m_aij[3][3], m_sij[3][3], m_omij[3][3];

    /* aij */
    for (cs_lnum_t i = 0; i < 3; i++) {
      for (cs_lnum_t j = 0; j < 3; j++) {
        m_aij[i][j] =   cvara_var[c_id][t2v[i][j]] / tke
                       - d2s3 * m_deltaij[i][j];
      }
    }

    /* Sij */
    m_sij[0][0] = gradv[c_id][0][0];
    m_sij[0][1] = d1s2 * (gradv[c_id][0][1] + gradv[c_id][1][0]);
    m_sij[0][2] = d1s2 * (gradv[c_id][0][2] + gradv[c_id][2][0]);
    m_sij[1][0] = m_sij[0][1];
    m_sij[1][1] = gradv[c_id][1][1];
    m_sij[1][2] = d1s2 * (gradv[c_id][1][2] + gradv[c_id][2][1]);
    m_sij[2][0] = m_sij[0][2];
    m_sij[2][1] = m_sij[1][2];
    m_sij[2][2] = gradv[c_id][2][2];

    /* omegaij */
    m_omij[0][0] = 0;
    m_omij[0][1] = d1s2 * (gradv[c_id][0][1] - gradv[c_id][1][0]);
    m_omij[0][2] = d1s2 * (gradv[c_id][0][2] - gradv[c_id][2][0]);
    m_omij[1][0] = -m_omij[0][1];
    m_omij[1][1] = 0;
    m_omij[1][2] = d1s2 * (gradv[c_id][1][2] - gradv[c_id][2][1]);
    m_omij[2][0] = -m_omij[0][2];
    m_omij[2][1] = -m_omij[1][2];
    m_omij[2][2] = 0;

    /* Computation of implicit components */
    cs_real_t st_sij[6] = {m_sij[0][0],
                               m_sij[1][1],
                               m_sij[2][2],
                               m_sij[1][0],
                               m_sij[2][1],
                               m_sij[2][0]};

    cs_real_t matrot[3][3] = {0.};
    /* Rotating frame of reference => "absolute" vorticity */
    if (icorio == 1) {
      /* global rotation: entry 0, as for the momentum equation */
      const cs_rotation_t *r = rotation;
      cs_rotation_add_coriolis_t(r, 1., matrot);
      for (cs_lnum_t i = 0; i < 3; i++) {
        for (cs_lnum_t j = 0; j < 3; j++)
          m_omij[i][j] += matrot[i][j];
      }
    }

    if (coupled_components != 0 && st_scheme != CS_TURB_RIJ_SOURCE_TS_CONVEXP) {
      /* Compute inverse matrix of R^n
         (scaling by tr(R) for numerical stability) */
      cs_real_t matrn[6];
      for (cs_lnum_t ij = 0; ij < 6; ij++)
        matrn[ij] = cvara_var[c_id][ij] / tke;

      cs_real_t oo_matrn[6];
      cs_math_sym_33_inv_cramer(matrn, oo_matrn);
      for (cs_lnum_t ij = 0; ij < 6; ij++)
        oo_matrn[ij] /= tke;

      /* Compute the maximal eigenvalue (in terms of norm!) of S */
      cs_real_t eigen_vals[3];
      _sym_33_eigen(st_sij, eigen_vals);
      cs_real_t eigen_max = cs::abs(eigen_vals[0]);
      for (cs_lnum_t i = 1; i < 3; i++)
        eigen_max = cs::max(cs::abs(eigen_max),
                            cs::abs(eigen_vals[i]));

      /* Constant for the dissipation (in the source step otherwise) */
      cs_real_t ceps_impl
        = (is_source_step) ? 0. : d1s3 * crijeps * cvara_ep[c_id];

      /* Identity constant */
      cs_real_t impl_id_cst = -d1s3 * crij2 * cs::min(k_prod, 0);

      /* Linear constant */
      /* Production (absent with the projection) + Phi2 */
      cs_real_t impl_lin_cst = eigen_max * cs::abs(1.0 - crij2);

      cs_real_t implmat2add[3][3];
      for (cs_lnum_t i = 0; i < 3; i++) {
        for (cs_lnum_t j = 0; j < 3; j++) {
          cs_lnum_t ij = t2v[i][j];
          implmat2add[i][j] =   (1.0 - crij2) * gradv[c_id][i][j]
                                - ccorio * matrot[i][j]
                                + impl_lin_cst * st_deltaij[ij]
                                + impl_id_cst * d1s2 * oo_matrn[ij]
                                + ceps_impl * oo_matrn[ij];
        }
      }

      /* Compute the 6x6 matrix A which verifies
       * A.R = M.R + R.M^t */
      cs_math_reduce_sym_prod_33_to_66(implmat2add, impl_drsm);
    }

    for (cs_lnum_t ij = 0; ij < 6; ij++) {
      cs_lnum_t i = iv2t[ij];
      cs_lnum_t j = jv2t[ij];

      /* Explicit terms */
      cs_real_t pij = (1.0 - crij2) * p_ij[ij];

      /* Rotta term and dissipation, in the source step if active */
      cs_real_t phiij1, epsij;
      if (is_source_step) {
        phiij1 = ss.rij_inc[c_id][ij];
        epsij = 0.;
      }
      else {
        phiij1 = -cvara_ep[c_id]*crij1*m_aij[j][i];
        epsij = -d2s3*crijeps*cvara_ep[c_id]*st_deltaij[ij];
      }
      cs_real_t phiij2 = d2s3*crij2*k_prod*st_deltaij[ij];

      /* save the pressure correlation  term for Rij
       * ----------------------------------------------
       * Phi,ij = Phi1,ij+Phi2,ij
       * Phi,ij = -C1 k/eps (Rij-2/3k dij) - C2 (Pij-2/3P dij)
       */

      if (cpro_press_correl != nullptr)
        cpro_press_correl[c_id][ij] = phiij1 + phiij2;

      if (st_prv_id > -1) {
        c_st_prv[c_id][ij] +=   cromo[c_id] * cell_f_vol[c_id]
                              * (pij + phiij1 + phiij2 + epsij);
      }
      else {
        rhs[c_id][ij] +=   cromo[c_id] * cell_f_vol[c_id]
                         * (pij + phiij1 + phiij2 + epsij);

        /* Implicit terms */
        if (!is_source_step)
          fimp[c_id][ij][ij] +=   crom[c_id] * cell_f_vol[c_id] / tke
                                * (crij1 * cvara_ep[c_id]);

        if (coupled_components != 0)
          for (cs_lnum_t kl = 0; kl < 6; kl++)
            fimp[c_id][ij][kl] +=   crom[c_id] * cell_f_vol[c_id]
                                  * impl_drsm[ij][kl];
      }
    }

  }); /* End of loop on cells */

  ctx.wait();

  /* Coriolis terms in the Phi1 and production
   * ----------------------------------------- */

  cs_array_2d<cs_real_t> w2(n_cells_ext, 6, cs_alloc_mode);

  if (icorio == 1 || tm_model == CS_TURBOMACHINERY_FROZEN) {
    const int *irotce = cs_turbomachinery_get_cell_rotor_num();

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {

      /* global rotation: entry 0, as for the momentum equation */
      int rot_id = 0;
      if (tm_model == CS_TURBOMACHINERY_FROZEN) {
        rot_id = irotce[c_id];
        if (rot_id < 1)
          return;  /* return from lambda function == continue in loop */
      }

      cs_real_t matrot[3][3];
      const cs_rotation_t *r = rotation + rot_id;
      cs_rotation_coriolis_t(r, 1., matrot);

      /* Compute Gij: (i,j) component of the Coriolis production */
      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cs_lnum_t i = iv2t[ij];
        cs_lnum_t j = jv2t[ij];

        w2(c_id, ij) = 0.;
        for (cs_lnum_t k = 0; k < 3; k++)
          w2(c_id, ij) +=   ccorio
                           * (  matrot[k][i] * cvara_var[c_id][t2v[k][j]]
                              + matrot[k][j] * cvara_var[c_id][t2v[k][i]]);
      }

      /* Coriolis contribution in the Phi1 term: (1-C2/2)Gij */
      if (icorio == 1) {
        // FIXME why this multiplication is not done if icorio != 1
        // the result of w2 is therefore not homogeneous to rhs...
        for (cs_lnum_t ij = 0; ij < 6; ij++)
          w2(c_id, ij) *= crom[c_id] * cell_f_vol[c_id] * (1.-0.5*crij2);
      }

      /* If source terms are extrapolated */
      if (st_prv_id > -1) {
        for (cs_lnum_t ij = 0; ij < 6; ij++)
          c_st_prv[c_id][ij] += w2(c_id, ij);
      }
      /* Otherwise, directly in RHS */
      else {
        for (cs_lnum_t ij = 0; ij < 6; ij++)
          rhs[c_id][ij] += w2(c_id, ij);
      }

    }); /* End of loop on cells */

    ctx.wait();

  } /* End for Coriolis */

  /* Wall echo terms
   * --------------- */

  if (cs_glob_turb_rans_model->irijec == 1) { // todo

    cs_real_6_t *p_rhs = rhs;

    /* If we extrapolate the source terms: c_st_prv */
    if (st_prv_id > -1)
      p_rhs = c_st_prv;

    _rij_echo(phase_id, prod, p_rhs);

  }

  /* Buoyancy source term
   * -------------------- */

  /* In the source step if active */
  if (cs_glob_turb_rans_model->has_buoyant_term == 1 && !is_source_step)
    _gravity_st_rij(f_rij, up_rhop, grav, st_prv_id, c_st_prv, fimp, rhs);

  /* Diffusion term (Daly Harlow: generalized gradient hypothesis method)
   * -------------------------------------------------------------------- */

  /* Symmetric tensor diffusivity (GGDH) */
  if (eqp->idften & CS_ANISOTROPIC_RIGHT_DIFFUSION) {

    const cs_field_t *f_a_t_visc
      = cs_field("anisotropic_turbulent_viscosity");
    const cs_real_6_t *visten = (const cs_real_6_t *)f_a_t_visc->val;

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      for (cs_lnum_t i = 0; i < 3; i++)
        viscce[c_id][i] = visten[c_id][i] + viscl[c_id];
      for (cs_lnum_t i = 3; i < 6; i++)
        viscce[c_id][i] = visten[c_id][i];
    });
    ctx.wait();

    cs_face_anisotropic_viscosity_scalar(m,
                                         fvq,
                                         viscce,
                                         eqp->verbosity,
                                         weighf,
                                         weighb,
                                         viscf,
                                         viscb);

  }

  /* Scalar diffusivity */
  else {

    cs_array<cs_real_t> w1(n_cells_ext, cs_alloc_mode);

    if (eqp->idifft == 1) {
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        const cs_real_t tke = .5 * cs_math_6_trace(cvara_var[c_id]);

        const cs_real_t rctse =   crom[c_id] * csrij
                                * cs_math_pow2(tke) / cvara_ep[c_id];

        w1[c_id] = viscl[c_id] + rctse;
      });
      ctx.wait();
    }
    else {
      w1.copy_data(ctx, viscl, n_cells);
      ctx.wait();
    }

    cs_face_viscosity(m,
                      fvq,
                      eqp->imvisf,
                      w1,
                      viscf,
                      viscb);
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Prepare the resolution ofthe coupled Reynolds stress components
 *        in the \f$ R_{ij} - \varepsilon \f$ RANS (SSG) turbulence model.
 *
 * \param[in]   f_rij     pointer to Rij field
 * \param[in]   phase_id  turbulent phase id (-1 for single phase flow)
 * \param[in]   gradv     work array for the velocity grad term
 * \param[in]   prod      work array for production
 * \param[in]   up_rhop   work array for \f$ \vect{u}'\rho' \f$
 * \param[in]   grav      gravity
 * \param[out]  viscf     visc*surface/dist at internal faces
 * \param[out]  viscb     visc*surface/dist at edge faces
 * \param[out]  viscce    Daly Harlow diffusion term
 * \param[out]  rhs       right hand side
 * \param[out]  fimp      Implicit term (containing unsteady term)
 * \param[out]  weighf    working array
 * \param[out]  weighb    working array
 */
/*----------------------------------------------------------------------------*/

static void
_pre_solve_ssg(const cs_field_t  *f_rij,
               int                phase_id,
               const cs_real_t    gradv[][3][3],
               const cs_real_t    prod[][6],
               const cs_real_t    up_rhop[][3],
               const cs_real_t    grav[],
               cs_real_t          viscf[],
               cs_real_t          viscb[],
               cs_real_t          viscce[][6],
               cs_real_t          rhs[][6],
               cs_real_t          fimp[][6][6],
               cs_real_t          weighf[][2],
               cs_real_t          weighb[])
{
  const cs_mesh_t *m = cs_glob_mesh;
  const cs_mesh_quantities_t *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;

  const cs_real_t *cell_f_vol = fvq->cell_vol;

  cs_dispatch_context ctx;

  cs_field_t *f_eps = CS_F_(eps);
  cs_field_t *f_alpbl = CS_F_(alp_bl);
  cs_field_t *f_rho = CS_F_(rho);
  cs_field_t *f_mu = CS_F_(mu);
  cs_field_t *f_mut = CS_F_(mu_t);

  if (phase_id >= 0) {
    f_eps = CS_FI_(eps, phase_id);
    f_alpbl = CS_FI_(alp_bl, phase_id);
    f_rho = CS_FI_(rho, phase_id);
    f_mu = CS_FI_(mu, phase_id);
    f_mut = CS_FI_(mu_t, phase_id);
  }

  const cs_real_t *crom = f_rho->val;
  const cs_real_t *viscl = f_mu->val;
  const cs_real_t *visct = f_mut->val;
  const cs_real_t *cvara_ep = f_eps->val_pre;
  const cs_real_6_t *cvara_var = (const cs_real_6_t *)f_rij->val_pre;

  cs_real_t *cvar_al = nullptr;
  if (cs_glob_turb_model->model != CS_TURB_RIJ_EPSILON_SSG)
    cvar_al = f_alpbl->val;

  const cs_equation_param_t *eqp
    = cs_field_get_equation_param_const(f_rij);

  if (eqp->verbosity >= 1) {
    bft_printf(" Solving the variable %s\n ",
               cs_field_get_label(f_rij));
  }

  const int coupled_components = cs_glob_turb_rans_model->irijco;


  cs_real_6_t *c_st_prv = nullptr;
  int st_prv_id = f_rij->get_key_int("source_term_prev_id");
  if (st_prv_id > -1)
    c_st_prv = (cs_real_6_t *)cs_field(st_prv_id)->val;

  cs_real_6_t *cpro_press_correl = nullptr;
  {
    cs_field_t *f_psc = cs_field_try("algo:rij_pressure_strain_correlation");
    if (f_psc != nullptr) {
      assert(f_psc->dim == 6);
      cpro_press_correl = (cs_real_6_t *)f_psc->val;
    }
  }

 /* Time extrapolation ? */
  cs_real_t *cromo = nullptr;
  int iroext = f_rho->get_key_int("time_extrapolated");
  if ((st_prv_id > -1) && (iroext > 0))
    cromo = f_rho->val_pre;
  else
    cromo = f_rho->val;

  /* Coefficient of the "Coriolis-type" term */
  const int icorio = cs_glob_physical_constants->icorio;
  cs_turbomachinery_model_t tm_model = cs_turbomachinery_get_model();
  cs_real_t ccorio = 0;
  if (icorio == 1)
    ccorio = 2; // Relative velocity formulation
  else if (tm_model == CS_TURBOMACHINERY_FROZEN)
    ccorio = 1;

  const cs_real_t d1s2 = 0.5;
  const cs_real_t d1s3 = 1./3;
  const cs_real_t d2s3 = 2./3;

  const cs_real_t cebmr1 = cs_turb_cebmr1;
  const cs_real_t cebmr2 = cs_turb_cebmr2;
  const cs_real_t cebmr3 = cs_turb_cebmr3;
  const cs_real_t cebmr4 = cs_turb_cebmr4;
  const cs_real_t cebmr5 = cs_turb_cebmr5;

  const cs_real_t cebms1 = cs_turb_cebms1;

  const cs_real_t cmu = cs_turb_cmu;

  const cs_real_t csrij  = cs_turb_csrij;
  const cs_real_t crijeps = cs_turb_crij_eps;

  const cs_real_t cssgr1 = cs_turb_cssgr1;
  const cs_real_t cssgr2 = cs_turb_cssgr2;
  const cs_real_t cssgr3 = cs_turb_cssgr3;
  const cs_real_t cssgr4 = cs_turb_cssgr4;
  const cs_real_t cssgr5 = cs_turb_cssgr5;

  const cs_real_t cssgs1 = cs_turb_cssgs1;
  const cs_real_t cssgs2 = cs_turb_cssgs2;

  const cs_turb_model_type_t model
    = (cs_turb_model_type_t)cs_glob_turb_model->model;

  const int st_scheme = cs_glob_turb_rans_model->source_time_stepping;

  const int t2v[3][3] = _T2V;
  const int iv2t[6] = _IV2T;
  const int jv2t[6] = _JV2T;
  const cs_real_t m_deltaij[3][3] = {{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}};
  const cs_real_t st_deltaij[6] = {1, 1, 1, 0, 0, 0};

  /* Production, Pressure-Strain correlation, dissipation, Coriolis
   * -------------------------------------------------------------- */

  /* Source term
   *  -rho*epsilon*( Cs1*aij + Cs2*(aikajk -1/3*aijaij*deltaij))
   *  -Cr1*P*aij + Cr2*rho*k*sij - Cr3*rho*k*sij*sqrt(aijaij)
   *  +Cr4*rho*k(aik*sjk+ajk*sik-2/3*akl*skl*deltaij)
   *  +Cr5*rho*k*(aik*rjk + ajk*rik)
   *  -2/3*epsilon*deltaij */

  cs_array_2d<cs_real_t> grad_al;
  if (cs_glob_turb_model->model == CS_TURB_RIJ_EPSILON_EBRSM) {
    grad_al.set_alloc_mode(cs_alloc_mode);
    grad_al.reshape(n_cells_ext, 3);
    cs_field_gradient_scalar(f_alpbl, true, 1, grad_al.data<cs_real_3_t>());
  }

  const int *irotce = cs_turbomachinery_get_cell_rotor_num();

  cs_array<cs_real_t> w1(n_cells_ext, cs_alloc_mode);
  cs_array<cs_real_t> w2(n_cells_ext, cs_alloc_mode);

  cs_lnum_t solid_stride = 1;
  int *c_is_solid_zone_flag = cs_solid_zone_flag(cs_glob_mesh);
  const int c_is_solid_ref[1] = {0};
  if (c_is_solid_zone_flag == nullptr) {
    if (cs_alloc_mode > CS_ALLOC_HOST) {
      CS_MALLOC_HD(c_is_solid_zone_flag, 1, int, cs_alloc_mode);
      c_is_solid_zone_flag[0] = 0;
    }
    solid_stride = 0;
  }
  const int *c_is_solid = c_is_solid_zone_flag;
  if (c_is_solid == nullptr)
    c_is_solid = c_is_solid_ref;

  const cs_rotation_t *rotation = cs_glob_rotation;

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {

    const cs_lnum_t ind = solid_stride*c_id;
    if (c_is_solid[ind])
      return; // return from lambda function == continue in loop

    cs_real_t xnal[3] = {0, 0, 0};
    cs_real_t alpha3 = 1.;

    cs_real_t matrot[3][3] = {{0., 0., 0.}, {0., 0., 0.}, {0., 0., 0.}};
    cs_real_t impl_drsm[6][6] = {0};

    /* EBRSM: compute the magnitude of the Alpha gradient */

    if (model == CS_TURB_RIJ_EPSILON_EBRSM) {
      cs_math_3_normalize(grad_al.sub_array(c_id), xnal);
      alpha3 = cs_math_pow3(cvar_al[c_id]);
    }

    cs_real_t m_rij[3][3], xprod[3][3];
    cs_real_t m_aij[3][3], m_sij[3][3], m_omij[3][3];

    const cs_real_t tke = 0.5 * cs_math_6_trace(cvara_var[c_id]);

    /* Rij */
    for (cs_lnum_t i = 0; i < 3; i++) {
      for (cs_lnum_t j = 0; j < 3; j++) {
        m_rij[i][j] = cvara_var[c_id][t2v[i][j]];
      }
    }

    /* Pij */
    for (cs_lnum_t i = 0; i < 3; i++) {
      for (cs_lnum_t j = 0; j < 3; j++) {
        xprod[i][j] = prod[c_id][t2v[i][j]];
      }
    }

    /* aij */
    for (cs_lnum_t i = 0; i < 3; i++) {
      for (cs_lnum_t j = 0; j < 3; j++) {
        m_aij[i][j] =   m_rij[i][j] / tke
                       - d2s3 * m_deltaij[i][j];
      }
    }

    /* Sij */
    m_sij[0][0] = gradv[c_id][0][0];
    m_sij[0][1] = d1s2 * (gradv[c_id][0][1] + gradv[c_id][1][0]);
    m_sij[0][2] = d1s2 * (gradv[c_id][0][2] + gradv[c_id][2][0]);
    m_sij[1][0] = m_sij[0][1];
    m_sij[1][1] = gradv[c_id][1][1];
    m_sij[1][2] = d1s2 * (gradv[c_id][1][2] + gradv[c_id][2][1]);
    m_sij[2][0] = m_sij[0][2];
    m_sij[2][1] = m_sij[1][2];
    m_sij[2][2] = gradv[c_id][2][2];

    /* omegaij */
    m_omij[0][0] = 0;
    m_omij[0][1] = d1s2 * (gradv[c_id][0][1] - gradv[c_id][1][0]);
    m_omij[0][2] = d1s2 * (gradv[c_id][0][2] - gradv[c_id][2][0]);
    m_omij[1][0] = -m_omij[0][1];
    m_omij[1][1] = 0;
    m_omij[1][2] = d1s2 * (gradv[c_id][1][2] - gradv[c_id][2][1]);
    m_omij[2][0] = -m_omij[0][2];
    m_omij[2][1] = -m_omij[1][2];
    m_omij[2][2] = 0;

    /* global rotation: entry 0, as for the momentum equation */
    int rot_id = (icorio == 1) ? 0 : -1;
    if (tm_model == CS_TURBOMACHINERY_FROZEN)
      rot_id = (irotce[c_id] >= 1) ? irotce[c_id] : -1;

    /* Rotating frame of reference => "absolute" vorticity */

    if (rot_id >= 0) {
      const cs_rotation_t *r = rotation + rot_id;

      cs_rotation_coriolis_t(r, 1., matrot);
      for (cs_lnum_t i = 0; i < 3; i++) {
        for (cs_lnum_t j = i; j < 3; j++) {
          for (cs_lnum_t k = 0; k < 3; k++)
              xprod[j][i] += ccorio * (  matrot[k][i] * m_rij[k][j]
                                       + matrot[k][j] * m_rij[k][i]);
        }
      }

      xprod[0][1] = xprod[1][0]; /* Ensure symmetry (j<i not computed) */
      xprod[0][2] = xprod[2][0];
      xprod[1][2] = xprod[2][1];

    }

    const cs_real_t k_prod = 0.5 * cs_math_6_trace(prod[c_id]);

    /* aii = aijaij */
    cs_real_t aii = 0, aklskl = 0;

    for (cs_lnum_t j = 0; j < 3; j++) {
      for (cs_lnum_t i = 0; i < 3; i++) {
        aii += cs_math_pow2(m_aij[j][i]);       /* aij.aij */
        aklskl += m_aij[j][i] * m_sij[j][i];   /* aij.Sij */
      }
    }

    if (coupled_components != 0 && st_scheme != CS_TURB_RIJ_SOURCE_TS_CONVEXP) {

      /* Computation of implicit components */
      cs_real_t st_sij[6] = {m_sij[0][0],
                             m_sij[1][1],
                             m_sij[2][2],
                             m_sij[1][0],
                             m_sij[2][1],
                             m_sij[2][0]};

      /* Compute inverse matrix of R^n
         (scaling by tr(R) for numerical stability) */
      cs_real_t matrn[6];
      for (cs_lnum_t ij = 0; ij < 6; ij++)
        matrn[ij] = cvara_var[c_id][ij] / tke;

      cs_real_t oo_matrn[6];
      cs_math_sym_33_inv_cramer(matrn, oo_matrn);
      for (cs_lnum_t ij = 0; ij < 6; ij++)
        oo_matrn[ij] /= tke;

      cs_real_t impl_lin_cst = 0;
      cs_real_t impl_id_cst = 0;

      /* Compute the maximal eigenvalue (in terms of norm!) of S */
      cs_real_t eigen_vals[3];
      _sym_33_eigen(st_sij, eigen_vals);
      cs_real_t eigen_max = cs::abs(eigen_vals[0]);
      for (cs_lnum_t i = 1; i < 3; i++)
        eigen_max = cs::max(cs::abs(eigen_max),
                            cs::abs(eigen_vals[i]));

      /* Constant for the dissipation */
      const cs_real_t ceps_impl = d1s3 * crijeps * cvara_ep[c_id];

      if (model == CS_TURB_RIJ_EPSILON_SSG) {

        /* Identity constant for phi3 */
        const cs_real_t cphi3impl = cs::abs(cssgr2 - cssgr3*sqrt(aii));

        /* Identity constant */
        impl_id_cst = - d2s3 * cssgr1 * cs::min(k_prod, 0)
                      - d1s3 * cssgs2 * cvara_ep[c_id] * aii
                      + cphi3impl * tke * eigen_max
                      + 2. * d2s3 * cssgr4 * tke * eigen_max
                      + d2s3 * tke * cssgr4 * cs::max(aklskl, 0);

        /* Linear constant */
        impl_lin_cst = eigen_max * (1.0 + cssgr4 + cssgr5);

        cs_real_t implmat2add[3][3];
        for (cs_lnum_t i = 0; i < 3; i++) {
          for (cs_lnum_t j = 0; j < 3; j++) {
            const cs_lnum_t _ij = t2v[i][j];
            implmat2add[i][j] =   gradv[c_id][i][j]
                                - ccorio * matrot[i][j]
                                + impl_lin_cst * st_deltaij[_ij]
                                + impl_id_cst * d1s2 * oo_matrn[_ij]
                                + ceps_impl * oo_matrn[_ij];
          }
        }
        /* Compute the 6x6 matrix A which verifies
         * A.R = M.R + R.M^t */
        cs_math_reduce_sym_prod_33_to_66(implmat2add, impl_drsm);

      }
      else { /* model == CS_TURB_RIJ_EPSILON_EBRSM */

        /* Phi3 constant */
        const cs_real_t cphi3impl = cs::abs(cebmr2 - cebmr3*sqrt(aii));

        /* PhiWall for EBRSM  implicited afterwards */
        cs_real_t cphiw_impl = 5. * (1 - alpha3) * cvara_ep[c_id] / tke;

        /* The implicit components of Phi (pressure-velocity fluctuations)
         * are split into the linear part (A*R) and Id part (A*Id). */

        /* Identity constant */
        impl_id_cst =   alpha3*(-d2s3 * cebmr1 * cs::min(k_prod, 0)
                      + cphi3impl * tke * eigen_max
                      + 2 * d2s3 * cebmr4 * tke * eigen_max
                      + d2s3 * tke * cebmr4 * cs::max(aklskl, 0));

        /* Linear constant, of type -R^(n+1)/tau */
        impl_lin_cst
          = eigen_max * (1.0 + cebmr4*alpha3 + cebmr5*alpha3);

        cs_real_t implmat2add[3][3];
        for (cs_lnum_t i = 0; i < 3; i++) {
          for (cs_lnum_t j = 0; j < 3; j++) {
            const cs_lnum_t _ij = t2v[i][j];
            implmat2add[i][j] =   gradv[c_id][i][j]
                                - ccorio * matrot[i][j]
            /* time stepping of version 9 and before*/
#if 1
                                + (impl_lin_cst + cphiw_impl) * st_deltaij[_ij]
            /* time stepping with lesses implicit terms */
#else
                                + impl_lin_cst * st_deltaij[_ij]
                                /* 5/tau * (1-alpha3) n x n  */
                                + xnal[i] * xnal[j] * cphiw_impl
#endif
                                + (  impl_id_cst * d1s2
                                   + alpha3 * ceps_impl) * oo_matrn[_ij];
          }
        }
        /* Compute the 6x6 matrix A which verifies
         * A.R = M.R + R.M^t */
        cs_math_reduce_sym_prod_33_to_66(implmat2add, impl_drsm);
      }

    } /* end if coupled_components != 0 && ... */

    /* Rotating frame of reference => "absolute" vorticity */

    if (icorio == 1) {
      for (cs_lnum_t i = 0; i < 3; i++)
        for (cs_lnum_t j = 0; j < 3; j++) {
          m_omij[i][j] -= matrot[i][j];
      }
    }

    for (cs_lnum_t ij = 0; ij < 6; ij++) {
      cs_lnum_t i = iv2t[ij];
      cs_lnum_t j = jv2t[ij];

      cs_real_t aiksjk = 0, aikrjk = 0, aikakj = 0;

      for (cs_lnum_t k = 0; k < 3; k++) {
        // aiksjk = aik.Sjk+ajk.Sik
        aiksjk +=   m_aij[i][k] * m_sij[j][k]
                  + m_aij[j][k] * m_sij[i][k];
        // aikrjk = aik.Omega_jk + ajk.omega_ik
        aikrjk +=   m_aij[i][k] * m_omij[j][k]
                  + m_aij[j][k] * m_omij[i][k];
        // aikakj = aik*akj
        aikakj += m_aij[i][k] * m_aij[j][k];
      }

      /* If we extrapolate the source terms (rarely), we put everything
       * in the previous ST.
       * We do not implicit the term with Cs1*aij or Cr1*P*aij.
       * Otherwise, we put all in rhs and we can implicit Cs1*aij
       * and Cr1*P*aij. Here we store the right-hand-side and the
       * implicit term in w1 and w2, to avoid the test (st_prv_id >= 0)
       * in the loop on cells.
       * In the term with w1, which is set to be extrapolated, we use cromo.
       * The implicitation of the two terms can also be done in the case of
       * extrapolation, by isolating those two terms and by putting it in
       * the RHS but not in the prev. ST and by using ipcrom ....
       * to be modified if needed. */

      if (model == CS_TURB_RIJ_EPSILON_SSG) {

        /* Explicit terms */
        const cs_real_t pij = xprod[i][j];
        const cs_real_t phiij1 =   -cvara_ep[c_id]
                                 * (  cssgs1 * m_aij[i][j]
                                    + cssgs2 * (aikakj - d1s3*st_deltaij[ij]*aii));
        const cs_real_t phiij2 =   -cssgr1 * k_prod * m_aij[i][j]
                                 +   tke * m_sij[i][j]
                                   * (cssgr2 - cssgr3*sqrt(aii))
                                 + cssgr4*tke * (  aiksjk
                                                   - d2s3 * st_deltaij[ij] * aklskl)
                                 + cssgr5*tke * aikrjk;
        const cs_real_t epsij = -d2s3*crijeps * cvara_ep[c_id] * st_deltaij[ij];

        /* save the pressure correlation  term for Rij
         * ----------------------------------------------
         * Phi,ij = Phi1,ij+Phi2,ij
         * Phi1 is the socalled slow term, Phi2, the rapid term
         */

        if (cpro_press_correl != nullptr)
          cpro_press_correl[c_id][ij] = phiij1 + phiij2;

        w1[c_id] =   cromo[c_id] * cell_f_vol[c_id]
                   * (pij + phiij1 + phiij2 + epsij);

        /* Implicit terms */
        w2[c_id] =  crom[c_id] * cell_f_vol[c_id] / tke
                  * (  cssgs1 * cvara_ep[c_id]
                     + cssgr1 * cs::max(k_prod, 0));

      }
      else { /* cs_glob_turb_model->model == CS_TURB_RIJ_EPSILON_EBRSM */

        /* Compute the explicit term
         * Compute the terms near the walls and almost homogeneous
         * to phi and epsilon.
         * Compute the term near the wall \f$ \Phi_{ij}^w \f$ --> w3
         *
         * Phiw = -5.0 (eps/k) * [R*n(x)n + n(x)n^T*R - 0.5*Rnn)*(n(x)n+Id)] */
        const cs_real_t xnnd = d1s2 * (xnal[i]*xnal[j] + st_deltaij[ij]);

        cs_real_t phiijw = 0;
        for (cs_lnum_t k = 0; k < 3; k++) {
          phiijw += m_rij[i][k] * xnal[j] * xnal[k];
          phiijw += m_rij[k][j] * xnal[i] * xnal[k];
          for (cs_lnum_t l = 0; l < 3; l++)
            phiijw -= m_rij[l][k] * xnal[k] * xnal[l] * xnnd;
        }
        phiijw = -5. * cvara_ep[c_id] / tke * phiijw;

        /* Compute the almost homogeneous term \f$ \phi_{ij}^h \f$ */
        const cs_real_t phiij1 = -cvara_ep[c_id] * cebms1 * m_aij[j][i];
        const cs_real_t phiij2
          =   -cebmr1 * k_prod * m_aij[i][j]
            +   tke * (  m_sij[j][i] * (cebmr2 - cebmr3 * sqrt(aii))
                         + cebmr4 * (aiksjk - d2s3 * st_deltaij[ij] * aklskl)
                         + cebmr5 * aikrjk);

        /* Compute \f $\e_{ij}^w \f$ (Rotta model)
         * Rij/k*epsilon */
        const cs_real_t epsijw = crijeps * m_rij[i][j] / tke * cvara_ep[c_id];

        /* Compute \e_{ij}^h */
        const cs_real_t epsij = crijeps * d2s3 * cvara_ep[c_id] * st_deltaij[ij];

        /* Compute explicit ST of the Rij equation
         *  \f[ P_{ij} + (1-\alpha^3)\Phi_{ij}^w + \alpha^3\Phi_{ij}^h
         * - (1-\alpha^3)\e_{ij}^w   - \alpha^3\e_{ij}^h  ]\f$ --> W1 */

        /* save the pressure correlation  term for Rij
         * ----------------------------------------------
         * Phi,ij = Phi1,ij+Phi2,ij
         * Phi1 is the so-called slow term, Phi2, the rapid term
         */

        if (cpro_press_correl != nullptr)
          cpro_press_correl[c_id][ij] =
            (1-alpha3) * phiijw + alpha3 * (phiij1+phiij2);

        w1[c_id] =    crom[c_id] * cell_f_vol[c_id]
                   * (  xprod[i][j]
                      + (1-alpha3) * phiijw + alpha3 * (phiij1+phiij2)
                      - (1-alpha3) * epsijw - alpha3 * epsij);

        /* Implicit terms */
        cs_real_t  epsijw_imp = 0;

        /* Tke eps_w and Phi_w */
        if (coupled_components == 0)
          epsijw_imp = (5. + crijeps) * (1.-alpha3) * cvara_ep[c_id] / tke;
        /* Only esp_w */
        else
          epsijw_imp = crijeps * (1.-alpha3) * cvara_ep[c_id] / tke;

        /* The term below corresponds to the implicit part of SSG
         * in the context of elliptical weighting, it is multiplied by
         * \f$ \alpha^3 \f$*/
        w2[c_id] = crom[c_id] * cell_f_vol[c_id]
                   * (  cebms1 * cvara_ep[c_id] / tke * alpha3
                      + cebmr1 * cs::max(k_prod/tke, 0) * alpha3
                      + epsijw_imp);

      } /* End of test on turbulence model */

      if (st_prv_id > -1) {
        c_st_prv[c_id][ij] += w1[c_id];
      }
      else {
        rhs[c_id][ij] += w1[c_id];
        fimp[c_id][ij][ij] += w2[c_id];

        if (coupled_components != 0) {
          for (cs_lnum_t jj = 0; jj < 6; jj++)
            fimp[c_id][ij][jj] +=   crom[c_id] * cell_f_vol[c_id]
                                    * impl_drsm[ij][jj];
        }
      }
    } /* End of loop on ij */

  }); /* end loop on cells */
  ctx.wait();

  /* Buoyancy source term
   * -------------------- */

  if (cs_glob_turb_rans_model->has_buoyant_term == 1)
    _gravity_st_rij(f_rij, up_rhop, grav, st_prv_id, c_st_prv, fimp, rhs);

  CS_FREE(c_is_solid_zone_flag);

  /* Diffusion term (Daly Harlow: generalized gradient hypothesis method)
   * -------------------------------------------------------------------- */

  /* Symmetric tensor diffusivity (GGDH) */
  if (eqp->idften & CS_ANISOTROPIC_RIGHT_DIFFUSION) {

    const cs_field_t *f_a_t_visc
      = cs_field("anisotropic_turbulent_viscosity");
    const cs_real_6_t *visten = (const cs_real_6_t *)f_a_t_visc->val;

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      for (cs_lnum_t i = 0; i < 3; i++)
        viscce[c_id][i] = visten[c_id][i] + viscl[c_id];
      for (cs_lnum_t i = 3; i < 6; i++)
        viscce[c_id][i] = visten[c_id][i];
    });
    ctx.wait();

    cs_face_anisotropic_viscosity_scalar(m,
                                         fvq,
                                         viscce,
                                         eqp->verbosity,
                                         weighf,
                                         weighb,
                                         viscf,
                                         viscb);

  }

  /* Scalar diffusivity */
 else {

    if (eqp->idifft == 1) {
      /* TODO FIXME:
       * Dividing visct by the global constant cmu assumes standard high-Re
       * isotropic viscosity mu_t = rho * C_mu * k^2 / eps (yielding Shir's
       * scalar diffusion model Cs * rho * k^2 / eps).
       * In near-wall / low-Re models like EBRSM where visct is wall-damped
       * via the normal stress Rnn, or in models with a variable C_mu, this
       * introduces an unintended spatial damping or inconsistency in the Rij
       * diffusion tensor. A more consistent formulation would compute
       * rho * csrij * k^2 / eps directly from local cell quantities. */
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        w1[c_id] = viscl[c_id] + (csrij * visct[c_id] / cmu);
      });
      ctx.wait();
    }
    else {
      w1.copy_data(ctx, viscl, n_cells);
      ctx.wait();
    }

    cs_face_viscosity(m,
                      fvq,
                      eqp->imvisf,
                      w1,
                      viscf,
                      viscb);
  }

}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add the buoyancy source term for the Wilcox
 *        \f$R_{ij}-\omega\f$ model.
 *
 * The reference model uses \f$\tau_{ij}=-R_{ij}\f$, so its buoyancy
 * source changes sign in the positive Reynolds-stress convention used here.
 */
/*----------------------------------------------------------------------------*/
/*!
 * \brief Prepare the resolution of the coupled Reynolds stress components
 *        in the \f$ R_{ij} - \omega \f$ RANS (Wilcox 2006) turbulence model.
 *
 * \param[in]   f_rij     pointer to Rij field
 * \param[in]   phase_id  turbulent phase id (-1 for single phase flow)
 * \param[in]   gradv     work array for the velocity grad term
 * \param[in]   prod      work array for production
 * \param[in]   up_rhop   correlation fluctuation of velocity and density
 * \param[in]   grav      gravity
 * \param[out]  viscf     visc*surface/dist at internal faces
 * \param[out]  viscb     visc*surface/dist at edge faces
 * \param[out]  viscce    Daly Harlow diffusion term
 * \param[out]  rhs       right hand side
 * \param[out]  fimp      Implicit term (containing unsteady term)
 * \param[out]  weighf    working array
 * \param[out]  weighb    working array
 */
/*----------------------------------------------------------------------------*/

static void
_pre_solve_rij_omega(const cs_field_t  *f_rij,
                     int                phase_id,
                     const cs_real_t    gradv[][3][3],
                     const cs_real_t    prod[][6],
                     const cs_real_t    up_rhop[][3],
                     const cs_real_t    grav[],
                     cs_real_t          viscf[],
                     cs_real_t          viscb[],
                     cs_real_t          viscce[][6],
                     cs_real_t          rhs[][6],
                     cs_real_t          fimp[][6][6],
                     cs_real_t          weighf[][2],
                     cs_real_t          weighb[])
{
  const cs_mesh_t *m = cs_glob_mesh;
  const cs_mesh_quantities_t *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;

  const cs_real_t *cell_f_vol = fvq->cell_vol;

  cs_dispatch_context ctx;

  cs_field_t *f_omg = CS_F_(omg);
  cs_field_t *f_rho = CS_F_(rho);
  cs_field_t *f_mu = CS_F_(mu);
  cs_field_t *f_mut = CS_F_(mu_t);

  if (phase_id >= 0) {
    f_omg = CS_FI_(omg, phase_id);
    f_rho = CS_FI_(rho, phase_id);
    f_mu = CS_FI_(mu, phase_id);
    f_mut = CS_FI_(mu_t, phase_id);
  }

  const cs_real_t *crom = f_rho->val;
  const cs_real_t *viscl = f_mu->val;
  const cs_real_t *visct = f_mut->val;
  const cs_real_t *cvara_omg = f_omg->val_pre;
  const cs_real_6_t *cvara_var = (const cs_real_6_t *)f_rij->val_pre;

  const cs_equation_param_t *eqp
    = cs_field_get_equation_param_const(f_rij);

  if (eqp->verbosity >= 1) {
    bft_printf(" Solving the variable %s\n ",
               cs_field_get_label(f_rij));
  }

  const int coupled_components = cs_glob_turb_rans_model->irijco;

  const int st_scheme = cs_glob_turb_rans_model->source_time_stepping;

  cs_real_6_t *c_st_prv = nullptr;
  int st_prv_id = f_rij->get_key_int("source_term_prev_id");
  if (st_prv_id > -1)
    c_st_prv = (cs_real_6_t *)cs_field(st_prv_id)->val;

  cs_real_6_t *cpro_press_correl = nullptr;
  {
    cs_field_t *f_psc = cs_field_try("algo:rij_pressure_strain_correlation");
    if (f_psc != nullptr) {
      assert(f_psc->dim == 6);
      cpro_press_correl = (cs_real_6_t *)f_psc->val;
    }
  }

  /* Time extrapolation ? */
  cs_real_t *cromo = nullptr;
  int iroext = f_rho->get_key_int("time_extrapolated");
  if ((st_prv_id > -1) && (iroext > 0))
    cromo = f_rho->val_pre;
  else
    cromo = f_rho->val;

  /* Coefficient of the "Coriolis-type" term */
  const int icorio = cs_glob_physical_constants->icorio;
  cs_turbomachinery_model_t tm_model = cs_turbomachinery_get_model();
  cs_real_t ccorio = 0;
  if (icorio == 1)
    ccorio = 2; // Relative velocity formulation
  else if (tm_model == CS_TURBOMACHINERY_FROZEN)
    ccorio = 1;

  const cs_real_t d1s2 = 0.5;
  const cs_real_t d1s3 = 1./3;
  const cs_real_t d2s3 = 2./3;

  const cs_real_t cmu = cs_turb_cmu;

  const cs_real_t csrij   = cs_turb_csrij;
  const cs_real_t crijeps = cs_turb_crij_eps;

  const cs_real_t crij1 = cs_turb_crij1;
  const cs_real_t crij2 = cs_turb_crij2;
  const cs_real_t alpha_hat = (8. + crij2) / 11.;
  const cs_real_t beta_hat = (8.*crij2 - 2.) / 11.;
  const cs_real_t gamma_hat = (60.*crij2 - 4.) / 55.;

  const int t2v[3][3] = _T2V;
  const int iv2t[6] = _IV2T;
  const int jv2t[6] = _JV2T;
  const cs_real_t st_deltaij[6] = {1, 1, 1, 0, 0, 0};

  /* Production, Pressure-Strain correlation, dissipation, Coriolis
   * -------------------------------------------------------------- */

  const int *irotce = cs_turbomachinery_get_cell_rotor_num();

  cs_array<cs_real_t> w1(n_cells_ext, cs_alloc_mode);
  cs_array<cs_real_t> w2(n_cells_ext, cs_alloc_mode);

  cs_lnum_t solid_stride = 1;
  int *c_is_solid_zone_flag = cs_solid_zone_flag(cs_glob_mesh);
  const int c_is_solid_ref[1] = {0};
  if (c_is_solid_zone_flag == nullptr) {
    if (cs_alloc_mode > CS_ALLOC_HOST) {
      CS_MALLOC_HD(c_is_solid_zone_flag, 1, int, cs_alloc_mode);
      c_is_solid_zone_flag[0] = 0;
    }
    solid_stride = 0;
  }
  const int *c_is_solid = c_is_solid_zone_flag;
  if (c_is_solid == nullptr)
    c_is_solid = c_is_solid_ref;

  const cs_rotation_t *rotation = cs_glob_rotation;

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {

    const cs_lnum_t ind = solid_stride*c_id;
    if (c_is_solid[ind])
      return; // return from lambda function == continue in loop

    cs_real_t matrot[3][3] = {{0., 0., 0.}, {0., 0., 0.}, {0., 0., 0.}};
    cs_real_t impl_drsm[6][6] = {0};
    cs_real_t m_rij[3][3], xprod[3][3], m_dij[3][3], m_sij[3][3];

    const cs_real_t tke = 0.5 * cs_math_6_trace(cvara_var[c_id]);
    const cs_real_t cvara_ep_c = cmu * tke * cs::max(cvara_omg[c_id], 1.e-10);

    /* Rij and Pij */
    for (cs_lnum_t i = 0; i < 3; i++) {
      for (cs_lnum_t j = 0; j < 3; j++) {
        const cs_lnum_t _ij = t2v[i][j];
        m_rij[i][j] = cvara_var[c_id][_ij];
        xprod[i][j] = prod[c_id][_ij];
      }
    }

    /* Sij */
    m_sij[0][0] = gradv[c_id][0][0];
    m_sij[0][1] = d1s2 * (gradv[c_id][0][1] + gradv[c_id][1][0]);
    m_sij[0][2] = d1s2 * (gradv[c_id][0][2] + gradv[c_id][2][0]);
    m_sij[1][0] = m_sij[0][1];
    m_sij[1][1] = gradv[c_id][1][1];
    m_sij[1][2] = d1s2 * (gradv[c_id][1][2] + gradv[c_id][2][1]);
    m_sij[2][0] = m_sij[0][2];
    m_sij[2][1] = m_sij[1][2];
    m_sij[2][2] = gradv[c_id][2][2];

    /* global rotation: entry 0, as for the momentum equation */
    int rot_id = (icorio == 1) ? 0 : -1;
    if (tm_model == CS_TURBOMACHINERY_FROZEN)
      rot_id = (irotce[c_id] >= 1) ? irotce[c_id] : -1;

    /* Rotating frame of reference => "absolute" vorticity */

    if (rot_id >= 0) {
      const cs_rotation_t *r = rotation + rot_id;

      cs_rotation_coriolis_t(r, 1., matrot);
      for (cs_lnum_t i = 0; i < 3; i++) {
        for (cs_lnum_t j = i; j < 3; j++) {
          for (cs_lnum_t k = 0; k < 3; k++)
            xprod[j][i] += ccorio * (  matrot[k][i] * m_rij[k][j]
                                     + matrot[k][j] * m_rij[k][i]);
        }
      }

      xprod[0][1] = xprod[1][0]; /* Ensure symmetry (j<i not computed) */
      xprod[0][2] = xprod[2][0];
      xprod[1][2] = xprod[2][1];

    }

    const cs_real_t k_prod = 0.5 * cs_math_33_trace(xprod);
    const cs_real_t divu = cs_math_33_trace(m_sij);

    /* D_ij in Wilcox's negative Reynolds-stress convention,
     * tau_ij = -R_ij. */
    for (cs_lnum_t i = 0; i < 3; i++) {
      for (cs_lnum_t j = 0; j < 3; j++) {
        m_dij[i][j] = 0.;
        for (cs_lnum_t k = 0; k < 3; k++)
          m_dij[i][j] -=   m_rij[i][k] * gradv[c_id][k][j]
                         + m_rij[j][k] * gradv[c_id][k][i];
      }
    }

    if (coupled_components != 0
        && st_scheme != CS_TURB_RIJ_SOURCE_TS_CONVEXP) {
      /* Computation of implicit components */
      cs_real_t st_sij[6] = {m_sij[0][0],
                             m_sij[1][1],
                             m_sij[2][2],
                             m_sij[1][0],
                             m_sij[2][1],
                             m_sij[2][0]};

      /* Compute inverse matrix of R^n
         (scaling by tr(R) for numerical stability) */
      cs_real_t matrn[6];
      for (cs_lnum_t ij = 0; ij < 6; ij++)
        matrn[ij] = cvara_var[c_id][ij] / cs::max(tke, 1.e-10);

      cs_real_t oo_matrn[6];
      cs_math_sym_33_inv_cramer(matrn, oo_matrn);
      for (cs_lnum_t ij = 0; ij < 6; ij++)
        oo_matrn[ij] /= cs::max(tke, 1.e-10);

      /* Compute the maximal eigenvalue (in terms of norm!) of S */
      cs_real_t eigen_vals[3];
      _sym_33_eigen(st_sij, eigen_vals);
      cs_real_t eigen_max = cs::abs(eigen_vals[0]);
      for (cs_lnum_t i = 1; i < 3; i++)
        eigen_max = cs::max(cs::abs(eigen_max),
                            cs::abs(eigen_vals[i]));

      /* Constant for the dissipation */
      const cs_real_t ceps_impl = d1s3 * crijeps * cvara_ep_c;

      /* Identity constant */
      cs_real_t impl_id_cst = - d2s3 * crij1 * cs::min(k_prod, 0.)
                              + ccorio * cs::max(k_prod, 0.);

      /* Linear constant */
      cs_real_t impl_lin_cst = eigen_max * (1.0 - crij2);

      cs_real_t implmat2add[3][3];
      for (cs_lnum_t i = 0; i < 3; i++) {
        for (cs_lnum_t j = 0; j < 3; j++) {
          cs_lnum_t _ij = t2v[i][j];
          implmat2add[i][j] = (1.0 - crij2) * gradv[c_id][i][j]
                              - ccorio * matrot[i][j]
                              + impl_lin_cst * st_deltaij[_ij]
                              + impl_id_cst * d1s2 * oo_matrn[_ij]
                              + ceps_impl * oo_matrn[_ij];
        }
      }
      /* Compute the 6x6 matrix A which verifies
       * A.R = M.R + R.M^t */
      cs_math_reduce_sym_prod_33_to_66(implmat2add, impl_drsm);
    }

    for (cs_lnum_t ij = 0; ij < 6; ij++) {
      cs_lnum_t i = iv2t[ij];
      cs_lnum_t j = jv2t[ij];

      /* Explicit terms */
      const cs_real_t pij = xprod[i][j];
      const cs_real_t phiij1
        = -crij1 * cvara_ep_c
          * (  m_rij[i][j] / cs::max(tke, 1.e-10)
             - d2s3 * st_deltaij[ij]);
      const cs_real_t phiij2
        = -alpha_hat * (pij - d2s3*k_prod*st_deltaij[ij])
          -beta_hat * (m_dij[i][j] - d2s3*k_prod*st_deltaij[ij])
          -gamma_hat * tke
           * (m_sij[i][j] - d1s3*divu*st_deltaij[ij]);
      const cs_real_t epsij = -d2s3*crijeps * cvara_ep_c * st_deltaij[ij];

      /* save the pressure correlation term for Rij
         post processing purposes */
      if (cpro_press_correl != nullptr)
        cpro_press_correl[c_id][ij] = phiij1 + phiij2;

      w1[c_id] =   cromo[c_id] * cell_f_vol[c_id]
                 * (pij + phiij1 + phiij2 + epsij);

      /* Implicit terms */
      w2[c_id] =  crom[c_id] * cell_f_vol[c_id] / cs::max(tke, 1.e-10)
                * crij1 * cvara_ep_c;

      if (st_prv_id > -1) {
        c_st_prv[c_id][ij] += w1[c_id];
      }
      else {
        rhs[c_id][ij] += w1[c_id];
        fimp[c_id][ij][ij] += w2[c_id];

        if (coupled_components != 0) {
          for (cs_lnum_t kl = 0; kl < 6; kl++)
            fimp[c_id][ij][kl] +=   crom[c_id] * cell_f_vol[c_id]
                                  * impl_drsm[ij][kl];
        }
      }
    } /* End of loop on ij */

  }); /* end loop on cells */
  ctx.wait();

  /* Buoyancy source term
   * -------------------- */

  if (cs_glob_turb_rans_model->has_buoyant_term == 1)
    _gravity_st_rij(f_rij, up_rhop, grav, st_prv_id, c_st_prv, fimp, rhs);

  CS_FREE(c_is_solid_zone_flag);

  /* Diffusion term (Daly Harlow: generalized gradient hypothesis method)
   * -------------------------------------------------------------------- */

  /* Symmetric tensor diffusivity (GGDH) */
  if (eqp->idften & CS_ANISOTROPIC_RIGHT_DIFFUSION) {

    const cs_field_t *f_a_t_visc
      = cs_field("anisotropic_turbulent_viscosity");
    const cs_real_6_t *visten = (const cs_real_6_t *)f_a_t_visc->val;

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      for (cs_lnum_t i = 0; i < 3; i++)
        viscce[c_id][i] = visten[c_id][i] + viscl[c_id];
      for (cs_lnum_t i = 3; i < 6; i++)
        viscce[c_id][i] = visten[c_id][i];
    });
    ctx.wait();

    cs_face_anisotropic_viscosity_scalar(m,
                                         fvq,
                                         viscce,
                                         eqp->verbosity,
                                         weighf,
                                         weighb,
                                         viscf,
                                         viscb);

  }

  /* Scalar diffusivity (Shir) */
  else {

    if (eqp->idifft == 1) {
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        w1[c_id] = viscl[c_id] + (csrij * visct[c_id] / cmu);
      });
      ctx.wait();
    }
    else {
      w1.copy_data(ctx, viscl, n_cells);
      ctx.wait();
    }

    cs_face_viscosity(m,
                      fvq,
                      eqp->imvisf,
                      w1,
                      viscf,
                      viscb);
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Prepare the resolution ofthe coupled Reynolds stress components
 *        in the \f$ R_{ij} - \varepsilon \f$ RANS (BFH) turbulence model.
 *
 * \param[in]   f_rij     pointer to Rij field
 * \param[in]   phase_id  turbulent phase id (-1 for single phase flow)
 * \param[in]   gradv     work array for the velocity grad term
 * \param[in]   prod      So called production term
 * \param[in]   up_rhop   work array for \f$ \vect{u}'\rho' \f$
 * \param[in]   grav      gravity
 * \param[out]  viscf     visc*surface/dist at internal faces
 * \param[out]  viscb     visc*surface/dist at edge faces
 * \param[out]  viscce    Daly Harlow diffusion term
 * \param[out]  rhs       right hand side
 * \param[out]  fimp      Implicit term (containing unsteady term)
 * \param[out]  weighf    working array
 * \param[out]  weighb    working array
 */
/*----------------------------------------------------------------------------*/

static void
_pre_solve_bfh(const cs_field_t  *f_rij,
               int                phase_id,
               const cs_real_t    gradv[][3][3],
               const cs_real_t    prod[][6],
               const cs_real_t    up_rhop[][3],
               const cs_real_t    grav[],
               cs_real_t          viscf[],
               cs_real_t          viscb[],
               cs_real_t          viscce[][6],
               cs_real_t          rhs[][6],
               cs_real_t          fimp[][6][6],
               cs_real_t          weighf[][2],
               cs_real_t          weighb[])
{
  const cs_mesh_t *m = cs_glob_mesh;
  const cs_mesh_quantities_t *mq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;

  const cs_real_t *cell_f_vol = mq->cell_vol;

  cs_dispatch_context ctx;

  cs_field_t *f_eps = CS_F_(eps);
  cs_field_t *f_rho = CS_F_(rho);
  cs_field_t *f_mu = CS_F_(mu);
  cs_field_t *f_mut = CS_F_(mu_t);

  if (phase_id >= 0) {
    f_eps = CS_FI_(eps, phase_id);
    f_rho = CS_FI_(rho, phase_id);
    f_mu = CS_FI_(mu, phase_id);
    f_mut = CS_FI_(mu_t, phase_id);
  }

  const cs_real_t *crom = f_rho->val;
  const cs_real_t *viscl = f_mu->val;
  const cs_real_t *visct = f_mut->val;
  const cs_real_t *cvara_ep = f_eps->val_pre;
  const cs_real_6_t *cvara_var = (const cs_real_6_t *)f_rij->val_pre;

  const cs_equation_param_t *eqp
    = cs_field_get_equation_param_const(f_rij);

  if (eqp->verbosity >= 1) {
    bft_printf(" solving the variable %s\n ",
               cs_field_get_label(f_rij));
  }

  const int coupled_components = cs_glob_turb_rans_model->irijco;


  cs_real_6_t *c_st_prv = nullptr;
  int st_prv_id = f_rij->get_key_int("source_term_prev_id");
  if (st_prv_id > -1)
    c_st_prv = (cs_real_6_t *)cs_field(st_prv_id)->val;

  /* time extrapolation ? */
  cs_real_t *cromo = nullptr;
  int iroext = f_rho->get_key_int("time_extrapolated");
  if ((st_prv_id > -1) && (iroext > 0))
    cromo = f_rho->val_pre;
  else
    cromo = f_rho->val;

  cs_real_6_t *cpro_press_correl = nullptr;
  {
    cs_field_t *f_psc = cs_field_try("algo:rij_pressure_strain_correlation");
    if (f_psc != nullptr) {
      assert(f_psc->dim == 6);
      cpro_press_correl = (cs_real_6_t *)f_psc->val;
    }
  }

  cs_real_t *cpro_beta2 = cs_field("algo:rij_beta2")->val;
  cs_field_t *f_ret = cs_field_try("algo:ret");
  cs_field_t *f_a3 = cs_field_try("algo:alpha3");

  cs_real_t *ret = (f_ret != nullptr) ? f_ret->val : nullptr;
  cs_real_t *a3 = (f_a3 != nullptr) ? f_a3->val : nullptr;

  const cs_field_t *f_wd = cs_field("wall_distance");
  const cs_real_t *w_dist = f_wd->val;

  cs_array_2d<cs_real_t> grad_wd(n_cells_ext, 3, cs_alloc_mode);
  cs_field_gradient_scalar(f_wd,
                           false,  /* use_previous_t */
                           1,      /* inc */
                           grad_wd.data<cs_real_3_t>());

  /* coefficient of the "Coriolis-type" term */
  const int icorio = cs_glob_physical_constants->icorio;
  cs_turbomachinery_model_t tm_model = cs_turbomachinery_get_model();
  cs_real_t ccorio = 0;
  if (icorio == 1)
    ccorio = 2; // relative velocity formulation
  else if (tm_model == CS_TURBOMACHINERY_FROZEN)
    ccorio = 1;

  const cs_real_t d1s2 = 0.5;
  const cs_real_t d2s3 = 2./3.;

  const cs_real_t csrij  = cs_turb_csrij;
  const cs_real_t crijeps = cs_turb_crij_eps;

  const cs_real_t crij2 = cs_turb_crij2;

  const cs_real_t crij1 = cs_turb_crij1;

  const cs_real_t cssgs1 = cs_turb_cssgs1;
  const cs_real_t cssgs2 = cs_turb_cssgs2;
  const cs_real_t d1s3 = 1.0 / 3.0;

  const cs_turb_rans_model_t *rans_mdl = cs_glob_turb_rans_model;
  const int slow_model = rans_mdl->bfh_slow_model;
  const cs_real_t c2_prime_inf = rans_mdl->bfh_c2_prime_inf;
  const cs_real_t aw = rans_mdl->bfh_aw;
  const cs_real_t pw = rans_mdl->bfh_pw;
  const int beta2_form = rans_mdl->bfh_beta2_form;
  const cs_real_t beta2_coef = rans_mdl->bfh_beta2_coef;
  const cs_real_t beta2_coef_2c = rans_mdl->bfh_beta2_coef_2c;
  const int ck_damping = rans_mdl->bfh_ck_damping;
  const int use_drb_time = rans_mdl->bfh_use_durbin_time;
  const cs_real_t tred_ct = (rans_mdl->bfh_tred_ct > 0.) ? rans_mdl->bfh_tred_ct
                                                     : cs_turb_xct;
  const cs_real_t tred_pow = rans_mdl->bfh_tred_pow;
  const cs_real_t tred_n = cs::max(rans_mdl->bfh_tred_n, cs_math_epzero);
  const cs_real_t tred_ystar = cs::max(rans_mdl->bfh_tred_ystar, cs_math_epzero);
  const int c2_mod = rans_mdl->bfh_c2_mod;
  const cs_real_t ck_cr_add = rans_mdl->bfh_ck_cr_add;
  /* Unequal tangential split of the wall tensor, - R_nn [(5/2 + d) t.t
     + (5/2 - d) s.s] with d = -5/2: the whole tangential redistribution goes
     to the direction s normal to the shear-aligned one t */
  const cs_real_t w_split = -2.5;
  const cs_real_t w_eta
    = cs::max(rans_mdl->bfh_wall_split_eta, 1.e-12);
  const cs_real_t w_transfer = rans_mdl->bfh_wall_transfer;
  const cs_real_t r_target = rans_mdl->bfh_return_target;

  const int t2v[3][3] = _T2V;
  const int iv2t[6] = _IV2T;
  const int jv2t[6] = _JV2T;
  const cs_real_t st_deltaij[6] = {1, 1, 1, 0, 0, 0};

  /* production, pressure-strain correlation, dissipation, coriolis
   * -------------------------------------------------------------- */

  const int *irotce = cs_turbomachinery_get_cell_rotor_num();

  cs_array<cs_real_t> w1(n_cells_ext, cs_alloc_mode);

  cs_lnum_t solid_stride = 1;
  int *c_is_solid_zone_flag = cs_solid_zone_flag(cs_glob_mesh);
  const int c_is_solid_ref[1] = {0};
  if (c_is_solid_zone_flag == nullptr) {
    if (cs_alloc_mode > CS_ALLOC_HOST) {
      CS_MALLOC_HD(c_is_solid_zone_flag, 1, int, cs_alloc_mode);
      c_is_solid_zone_flag[0] = 0;
    }
    solid_stride = 0;
  }
  const int *c_is_solid = c_is_solid_zone_flag;
  if (c_is_solid == nullptr)
    c_is_solid = c_is_solid_ref;

  const cs_rotation_t *rotation = cs_glob_rotation;

  /* Exact source step of the Rotta, dissipation and buoyancy terms */

  const bool is_source_step
    = (   rans_mdl->source_time_stepping == CS_TURB_RIJ_SOURCE_TS_EXPONENTIAL
       && slow_model == CS_TURB_BFH_SLOW_ROTTA);

  _source_step_t ss = {nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
                       nullptr, nullptr, nullptr, nullptr, 0.};
  if (is_source_step)
    ss = _source_step_arrays(f_rij, f_eps);

  const cs_real_t ce2 = cs_turb_ce2;
  const cs_real_t ce3 = cs_turb_ce3;
  const cs_real_t crij3 = cs_turb_crij3;
  const cs_real_t xct = cs_turb_xct;
  const cs_real_t g3[3] = {grav[0], grav[1], grav[2]};

  /* cs_math_33_eig_val_vec is not ported to device, and it is not sure
   * that it can be simply done. Hence we use a host context here.
   * Not doing so leads to compiling errors (AMD) or crashes during runtime
   * when combining both (NVIDIA).
   */
  cs_host_context h_ctx;
  h_ctx.parallel_for(n_cells, [=] CS_F_HOST (cs_lnum_t c_id) {

    const cs_lnum_t ind = solid_stride*c_id;
    if (c_is_solid[ind])
      return; // return from lambda function == continue in loop

    cs_real_t matrot[3][3] = {{0., 0., 0.}, {0., 0., 0.}, {0., 0., 0.}};
    cs_real_t impl_drsm[6][6];

    /* Coriolis term stored as a symmetric tensor, and its Jacobian
       (implicit part, Lyapunov form M R + R M^T with M = c Om) */
    cs_real_6_t st_corio = {0., 0., 0., 0., 0., 0.};
    cs_real_t jac_corio[6][6];
    for (int ij = 0; ij < 6; ij++)
      for (int kl = 0; kl < 6; kl++)
        jac_corio[ij][kl] = 0.;
    cs_real_t m_rij[3][3];
    cs_real_t m_sij[3][3], m_omij[3][3];

    const cs_real_t tke  = 0.5 * cs_math_6_trace(cvara_var[c_id]);

    /* Rij */
    for (cs_lnum_t i = 0; i < 3; i++) {
      for (cs_lnum_t j = 0; j < 3; j++) {
        m_rij[i][j] = cvara_var[c_id][t2v[i][j]];
      }
    }

    /* Calculation of the turbulent time scale */
    const cs_real_t xttke = tke / cvara_ep[c_id];

    // Definition of Re_t of Moore and Moore,
    // without the factor 4./9.
    // Also definition of Lai and So 1990
    const cs_real_t ret_c = tke * tke / (cvara_ep[c_id] * viscl[c_id] / crom[c_id]);
    if (ret != nullptr)
      ret[c_id] = ret_c;

    /* Amplitude of the slow term. Only the Rotta branch uses the value
     * set here; the other slow models recompute f_w in their own branch.
     * Rotta needs no damping function: with p >= 1 the two-scale tau_red
     * already makes the deviatoric return vanish as z^(4p) at a wall. */
    cs_real_t f_w = 1.0;

    /* Sij */
    m_sij[0][0] = gradv[c_id][0][0];
    m_sij[0][1] = d1s2 * (gradv[c_id][0][1] + gradv[c_id][1][0]);
    m_sij[0][2] = d1s2 * (gradv[c_id][0][2] + gradv[c_id][2][0]);
    m_sij[1][0] = m_sij[0][1];
    m_sij[1][1] = gradv[c_id][1][1];
    m_sij[1][2] = d1s2 * (gradv[c_id][1][2] + gradv[c_id][2][1]);
    m_sij[2][0] = m_sij[0][2];
    m_sij[2][1] = m_sij[1][2];
    m_sij[2][2] = gradv[c_id][2][2];

    /* Computation of implicit components */
    cs_real_t st_sij[6] = {m_sij[0][0],
                           m_sij[1][1],
                           m_sij[2][2],
                           m_sij[1][0],
                           m_sij[2][1],
                           m_sij[2][0]};
    /* Omegaij */
    m_omij[0][0] = 0;
    m_omij[0][1] = d1s2 * (gradv[c_id][0][1] - gradv[c_id][1][0]);
    m_omij[0][2] = d1s2 * (gradv[c_id][0][2] - gradv[c_id][2][0]);
    m_omij[1][0] = -m_omij[0][1];
    m_omij[1][1] = 0;
    m_omij[1][2] = d1s2 * (gradv[c_id][1][2] - gradv[c_id][2][1]);
    m_omij[2][0] = -m_omij[0][2];
    m_omij[2][1] = -m_omij[1][2];
    m_omij[2][2] = 0;

    /* global rotation: entry 0, as for the momentum equation */
    int rot_id = (icorio == 1) ? 0 : -1;
    if (tm_model == CS_TURBOMACHINERY_FROZEN)
      rot_id = (irotce[c_id] >= 1) ? irotce[c_id] : -1;

    /* rotating frame of reference => "absolute" vorticity */

    /* Coriolis term of the fluctuations, du'/dt = - c Om x u' (c = ccorio):
       dR/dt = - c (Om R + R Om^T), Om_ik u_k = (Om x u)_i. Fully implicit,
       increment form: explicit value at R^n in the right-hand side and
       Jacobian c (Om E + E Om^T) in the implicit matrix, a Lyapunov form
       M R + R M^T with M = c Om (decomposition theorem) */
    if (rot_id >= 0) {
      const cs_rotation_t *r = rotation + rot_id;

      cs_rotation_coriolis_t(r, 1., matrot);
      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cs_lnum_t i = iv2t[ij];
        cs_lnum_t j = jv2t[ij];
        for (cs_lnum_t k = 0; k < 3; k++)
          st_corio[ij] -= ccorio * (  matrot[i][k] * m_rij[k][j]
                                    + matrot[j][k] * m_rij[k][i]);
      }
      for (cs_lnum_t kl = 0; kl < 6; kl++) {
        cs_real_t e[3][3] = {{0., 0., 0.}, {0., 0., 0.}, {0., 0., 0.}};
        e[iv2t[kl]][jv2t[kl]] = 1.;
        e[jv2t[kl]][iv2t[kl]] = 1.;
        for (cs_lnum_t ij = 0; ij < 6; ij++) {
          cs_lnum_t i = iv2t[ij];
          cs_lnum_t j = jv2t[ij];
          cs_real_t s = 0.;
          for (cs_lnum_t k = 0; k < 3; k++)
            s += matrot[i][k] * e[k][j] + matrot[j][k] * e[k][i];
          jac_corio[ij][kl] = ccorio * s;
        }
      }
    }

    /* Production term in TKE budget */
    const cs_real_t k_prod = 0.5 * cs_math_6_trace(prod[c_id]);

    /* compute inverse matrix of R^n/k
       (scaling numerical stability) */
    cs_real_t matrn[6];
    for (cs_lnum_t ij = 0; ij < 6; ij++)
      matrn[ij] = cvara_var[c_id][ij] / tke;

    cs_real_t eig_vals[3];
    _sym_33_eigen(matrn, eig_vals);
    cs_real_t lambda_min = eig_vals[0]; /* lambda^min(R)/k */
    cs_real_t lambda_max = eig_vals[2]; /* lambda^max(R)/k */

    /* Rapid coefficient. All forms give beta2 = 3/10 in isotropic
     * turbulence, where lambda_min = lambda_max = tr(R)/3, and remain
     * below the stability bound beta2 <= lambda_min / (lambda_min
     * + lambda_max):
     *   form 0: beta2 = 9/10 lambda_min / tr(R);
     *   form 1: beta2 = c lambda_min / (lambda_max + lambda_min);
     *   form 2: as form 1 with c A + c_2c (1 - A) instead of c, where
     *           A = 27 det(R) / tr(R)^3 is 1 in isotropic turbulence and 0
     *           in two-component states, and c_2c < 1. */
    cs_real_t beta2;
    if (beta2_form == 1 || beta2_form == 2) {
      cs_real_t c_b2 = beta2_coef;
      if (beta2_form == 2) {
        const cs_real_t flat
          = 3.375 * eig_vals[0] * eig_vals[1] * eig_vals[2];
        c_b2 = beta2_coef * flat + beta2_coef_2c * (1. - flat);
      }
      beta2 = c_b2 * lambda_min / cs::max(lambda_max + lambda_min,
                                          cs_math_epzero);
    }
    else
      beta2 = 0.75 * crij2 * lambda_min;

    /* Wall-normal unit vector from wall distance gradient */
    cs_real_t xnal[3];
    cs_math_3_normalize(grad_wd.sub_array(c_id), xnal);

    cs_real_t r_n[3] = {0., 0., 0.};
    cs_real_t rnn = 0.;
    for (cs_lnum_t i = 0; i < 3; i++) {
      for (cs_lnum_t k = 0; k < 3; k++)
        r_n[i] += m_rij[i][k] * xnal[k];
      rnn += r_n[i] * xnal[i];
    }
    /* Wall distance and viscous time scale */
    const cs_real_t y = cs::max(w_dist[c_id], cs_math_epzero);
    const cs_real_t dtvisc = 2. * viscl[c_id] / (crom[c_id] * y * y);
    const cs_real_t inv_twall = cs::max(1. / xttke, dtvisc);
    const cs_real_t fact_trace = 1.;

    const cs_real_t imp_phiw = dtvisc * fact_trace;

    /* Realizability of the wall term (decomposition theorem, increment
     * form). With 2 imp_phiw N implicited exactly, the remainder left in
     * the explicit balance is imp_phiw Rnn (5/2 P - N), whose -Rnn N part
     * is not positive. It is compensated by the implicit-only term
     *
     *   - c_w R / T_visc,      1 / T_visc = 2 nu / z^2,
     *
     * which adds c_w R^n / T_visc to the explicit balance of the theorem
     * and is therefore admissible for any c_w >= 0; only the convergence
     * path is affected, not the converged state.
     *
     * Each term of the source is implicited with its own time scale: the
     * dissipation with tau = k / eps, the deviatoric return to isotropy
     * with tau_red, and the wall block with the wall scale
     *
     *   1 / T_wall = max(eps / k, 2 nu / z^2),
     *
     * rather than with eps / k. The two coincide at a wall in RANS, where
     * eps / k -> 2 nu / z^2, which is why c_w / tau worked there; they do
     * not coincide in the first cell of a fine mesh, where 2 nu / z^2 is
     * the larger, nor for a subgrid closure whose dissipation is
     * algebraic. Taking the larger of the two covers the remainder where
     * the viscous scale dominates, and keeps eps / k in the core, where
     * 2 nu / z^2 vanishes but the implicit operator still needs the
     * diagonal dominance that this term provides: scaling on 2 nu / z^2
     * alone destroys the convergence away from the wall.
     * The sufficient condition c_w / T_wall >= imp_phiw (n.R.n)(n.R^-1.n)
     * is not a bound valid for every realizable state (bfh_wall_stab).
     * The 2C-3C slow model has no explicit wall term, so neither the wall
     * implicitation nor the stabilisation apply to it. */
    const bool has_wall_term
      = (slow_model != CS_TURB_BFH_SLOW_UNIVERSAL_2C3C);
    const cs_real_t c_w
      = (rans_mdl->bfh_wall_stab > 0.) ? rans_mdl->bfh_wall_stab
      : ((coupled_components != 0) ? 2.0 : 6.0);
    const cs_real_t imp_phiw_n = (has_wall_term) ? imp_phiw : 0.;
    const cs_real_t inv_tau_w
      = (has_wall_term) ? c_w * inv_twall * fact_trace : 0.;

    /* Shear-aligned tangential frame for the unequal split of the wall
     * tensor. t is the unit vector along the tangential part of R.n, which
     * in a plane channel is the streamwise direction, and s = n x t is the
     * spanwise one. The decomposition is only used when the tangential part
     * of R.n is large enough to define a direction; otherwise the split
     * falls back to the isotropic tangential projector. */
    cs_real_t rt_v[3] = {0., 0., 0.};
    cs_real_t w_lambda = 0., rt_sq = 0.;
    const bool has_transfer
      = (   slow_model == CS_TURB_BFH_SLOW_ROTTA
         && (cs::abs(w_transfer) > 0. || cs::abs(r_target) > 0.));
    const bool has_split = (cs::abs(w_split) > 0. || has_transfer);
    if (has_split) {
      for (cs_lnum_t i = 0; i < 3; i++)
        rt_v[i] = r_n[i] - rnn * xnal[i];
      rt_sq = cs_math_3_square_norm(rt_v);
      /* t.t - s.s = 2 t.t - P with t = rt / |rt|. The regularisation below
       * replaces 1 / |rt|^2 by 1 / (|rt|^2 + (eta k)^2) on both terms, so
       * that the split switches itself off smoothly where the tangential
       * part of R.n no longer defines a direction, such as at the centre of
       * a channel. There the wall tensor itself is already negligible. */
      const cs_real_t eta_k = w_eta * cs::max(tke, cs_math_epzero);
      w_lambda = 1. / (rt_sq + eta_k * eta_k);
    }

    /* Rotta redistribution time scale tau_red. The integral scale tau = k/eps
     * and the near-wall scale T_v = tau (Re_s/Re_t)^p, with Re_s = C_red^2,
     * are combined through a power mean of order n:
     *
     *   tau_red = tau (1 + X^n)^(1/n),      X = (Re_s/Re_t)^p.
     *
     * n = 1 is the harmonic blend of the two rates (tau_red = tau + T_v) and
     * n -> infinity gives max(tau, T_v); n only sets the sharpness of the
     * transition, which is smooth for any finite n, whereas max is not
     * differentiable. The activation of the deviatoric term,
     *
     *   tau / tau_red = [ Re_t^q / (Re_t^q + Re_s^q) ]^(1/n),   q = p n,
     *
     * is the form evaluated below, using a base of modulus at most one so
     * that no overflow occurs at either end of the Re_t range.
     * The asymptotics depend on p only: near a wall tau = O(z^2) and
     * Re_t = O(z^4), hence tau_red = O(z^(2-4p)) and the isotropic Rotta source
     * (2/3) (C_R - 1) k / tau_red = O(z^(4p)). p = 1/2 is resonant with the
     * 12 nu / z^2 sink of R_nn, which then behaves as z^4 ln(1/z);
     * p >= 1 preserves R_nn = O(z^4) without any damping function.
     *
     * Two variables may carry the switch, selected by bfh_tred_var: Re_t,
     * or the wall distance in Kolmogorov units y* = z / eta with
     * eta = (nu^3 / eps)^(1/4). Both switch the deviatoric return off at
     * a wall; y* does so without depending on k, which Re_t does
     * quadratically.
     *
     * They cannot be made equivalent everywhere: Re_t = O(z^4) and
     * y* = O(z) in the sublayer, Re_t = O(y+) and y* = O(y+^(3/4)) in the
     * log layer. The effective power 4 p / 3 matches the log layer, which
     * sets the mean velocity profile, and leaves the sublayer source at
     * O(z^(4 p / 3)), still clear of the resonance at exponent 2.
     *
     * The default threshold matches the two switches in an equilibrium
     * log layer, where Re_t = kappa y+ / C_mu and
     * y* = (y+)^(3/4) kappa^(-1/4). Elsewhere it must be recalibrated. */

    cs_real_t tred_s, tred_q;

    if (rans_mdl->bfh_tred_var == 1) {
      const cs_real_t nu_l = viscl[c_id] / crom[c_id];
      const cs_real_t eta_k
        = pow(cs_math_pow3(nu_l) / cs::max(cvara_ep[c_id], cs_math_epzero),
              0.25);
      tred_s = y / (cs::max(eta_k, cs_math_epzero) * tred_ystar);
      tred_q = (4. / 3.) * tred_pow * tred_n;
    }
    else {
      tred_s = cs::max(ret_c, 0.) / (tred_ct * tred_ct);
      tred_q = tred_pow * tred_n;
    }

    cs_real_t f_tred;
    if (tred_s >= 1.) {
      const cs_real_t xn = pow(1. / tred_s, tred_q);
      f_tred = pow(1. / (1. + xn), 1. / tred_n);
    }
    else {
      const cs_real_t xn = pow(tred_s, tred_q);
      f_tred = pow(xn / (1. + xn), 1. / tred_n);
    }

    const cs_real_t inv_tdrb = f_tred / xttke;

    /* Near-wall transfer and anisotropic target of the return: R_tt in the
     * shear direction and implicit-only stabilisation of their rank-one
     * losses, l t.t and m n.n, by gamma R with
     * gamma >= l (t.R^-1.t) + m (n.R^-1.n) (Cauchy-Schwarz), which keeps
     * the explicit balance positive and leaves the converged state
     * unchanged */
    cs_real_t r_tt = 0., inv_tau_t = 0.;
    if (has_transfer) {
      cs_real_t r_6[6], ri_6[6];
      for (int ij = 0; ij < 6; ij++)
        r_6[ij] = cvara_var[c_id][ij] / tke;
      cs_math_sym_33_inv_cramer(r_6, ri_6);
      cs_real_t m_ri[3][3];
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
          m_ri[i][j] = ri_6[t2v[i][j]] / tke;
      cs_real_t rt_r_rt = 0., rt_ri_rt = 0., n_ri_n = 0.;
      for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
          rt_r_rt += rt_v[i] * m_rij[i][j] * rt_v[j];
          rt_ri_rt += rt_v[i] * m_ri[i][j] * rt_v[j];
          n_ri_n += xnal[i] * m_ri[i][j] * xnal[j];
        }
      }
      const cs_real_t phi_t = w_lambda * rt_sq;
      r_tt = (rt_sq > 0.) ? rt_r_rt / rt_sq : 0.;
      const cs_real_t t_ri_t = (rt_sq > 0.) ? rt_ri_rt / rt_sq : 0.;
      const cs_real_t eps_c = cvara_ep[c_id];
      const cs_real_t loss_t
        = cs::abs(w_transfer) * (1. - f_tred) * eps_c / tke * r_tt * phi_t;
      const cs_real_t loss_n = cs::abs(r_target) * f_tred * eps_c;
      inv_tau_t = loss_t * t_ri_t + loss_n * n_ri_n;
    }

    cpro_beta2[c_id] = beta2;

    /* Chung & Kim (1995) symmetric tensor Q */
    cs_real_t q_mat[3][3] = {{0., 0., 0.},
                             {0., 0., 0.},
                             {0., 0., 0.}};

    /* Shift keeping the implicit operator 2 f_w (Q + q_shift I) positive
       (decomposition theorem): q_shift = max(0, -lambda_min(Q)). */
    cs_real_t q_shift = 0.;

    if (slow_model == 1) {
      /* M = 1.5 * R / k */
      const cs_real_t fact_m = 1.5 / tke;
      cs_real_t m_mat[3][3];
      for (cs_lnum_t i = 0; i < 3; i++) {
        for (cs_lnum_t j = 0; j < 3; j++)
          m_mat[i][j] = fact_m * m_rij[i][j];
      }

      /* M^2 = M * M */
      cs_real_t m2[3][3];
      for (cs_lnum_t i = 0; i < 3; i++) {
        for (cs_lnum_t j = 0; j < 3; j++) {
          m2[i][j] = 0.;
          for (cs_lnum_t k = 0; k < 3; k++)
            m2[i][j] += m_mat[i][k] * m_mat[k][j];
        }
      }

      /* Q_2 = tr(M^2) */
      const cs_real_t q2 = m2[0][0] + m2[1][1] + m2[2][2];

      /* M^3 = M^2 * M */
      cs_real_t m3[3][3];
      for (cs_lnum_t i = 0; i < 3; i++) {
        for (cs_lnum_t j = 0; j < 3; j++) {
          m3[i][j] = 0.;
          for (cs_lnum_t k = 0; k < 3; k++)
            m3[i][j] += m2[i][k] * m_mat[k][j];
        }
      }

      /* Q_3 = tr(M^3) */
      const cs_real_t q3 = m3[0][0] + m3[1][1] + m3[2][2];

      /* Turbulent Reynolds number Rt = (4/9) * ret_c */
      const cs_real_t r_t = (4.0 / 9.0) * ret_c;

      /* Coherent scaling of beta(Rt) constants with C2'_inf */
      const cs_real_t c2_ratio = cs::abs(c2_prime_inf) / 15.5;
      const cs_real_t c_beta = 2.7 * c2_ratio;
      const cs_real_t d_beta = 90.0 * c2_ratio;

      /* 1 / beta(Rt) = Rt^2 / (Rt^2 + c_beta * Rt^(3/2) + d_beta) */
      const cs_real_t r_t_sqrt = sqrt(cs::max(r_t, 0.0));
      const cs_real_t r_t_3s2 = r_t * r_t_sqrt;
      const cs_real_t r_t_sq = r_t * r_t;
      const cs_real_t den_beta = r_t_sq + c_beta * r_t_3s2 + d_beta;
      const cs_real_t inv_beta = (den_beta > 0.0) ? (r_t_sq / den_beta) : 0.0;

      /* C'_{2, infinity} (default: 15.5), carried by its own
       * Reynolds-number function. Chung & Kim calibrated 1 / beta(R_t) on
       * homogeneous decaying turbulence; it is kept as mode 0, but the
       * quadratic block can also be driven by the tau / tau_red sigmoid of the
       * power mean (mode 1) or left undamped (mode 2). */
      const cs_real_t f_c2
        = (c2_mod == 1) ? f_tred : (c2_mod == 2) ? 1.0 : inv_beta;
      const cs_real_t c2_prime = c2_prime_inf * f_c2;

      /* Polynomial coefficients L_1, L_2, L_3 */
      const cs_real_t l1 = d2s3 - (c2_prime / 378.0)
                                  * (5.0 * q2 * q2 + 17.0 * q2 - 18.0 * q3);
      const cs_real_t l2 = (c2_prime / 378.0) * (15.0 * q2 - 4.0 * q3 + 51.0);
      const cs_real_t l3 = (c2_prime / 189.0) * (2.0 * q2 - 27.0);

      /* Symmetric tensor Q = (3 eps / (4 k)) * (L1 * I + L2 * M + L3 * M^2) */
      const cs_real_t ep_c = cvara_ep[c_id];
      const cs_real_t fact_q = 0.75 * ep_c / tke;
      for (cs_lnum_t i = 0; i < 3; i++) {
        for (cs_lnum_t j = 0; j < 3; j++) {
          const cs_real_t delta = (i == j) ? 1.0 : 0.0;
          q_mat[i][j] = fact_q * (l1 * delta
                                  + l2 * m_mat[i][j]
                                  + l3 * m2[i][j]);
        }
      }

      /* Q is a polynomial in M = 1.5 R/k: same eigenvectors, and its
         eigenvalues follow from those of R/k. L1 < 0 makes Q indefinite
         in two-component states. */
      for (cs_lnum_t e = 0; e < 3; e++) {
        const cs_real_t mu = 1.5 * eig_vals[e];
        q_shift = cs::max(q_shift, -fact_q * (l1 + l2 * mu + l3 * mu * mu));
      }

      /* Reynolds-number function of the slow term. The original
       * 1 / beta(R_t) was calibrated on homogeneous decaying turbulence
       * and activates far too early in a wall layer; the tau / tau_red
       * activation of the power mean is available as an alternative, so
       * that the tensor structure of Chung & Kim can be tested
       * independently of its Reynolds-number function. */
      f_w = (ck_damping != 0) ? inv_beta : f_tred;
    }
    else if (slow_model == CS_TURB_BFH_SLOW_SPEZIALE_SARKAR) {
      /* Speziale & Sarkar (1990) quadratic slow model (SSG) */
      const cs_real_t c_lin = cssgs1 - (4.0 / 3.0) * cssgs2; /* 3.10 */
      const cs_real_t fact_q = 0.5 * cvara_ep[c_id] / tke;
      for (cs_lnum_t i = 0; i < 3; i++) {
        for (cs_lnum_t j = 0; j < 3; j++) {
          const cs_real_t delta = (i == j) ? 1.0 : 0.0;
          q_mat[i][j] = fact_q * (c_lin * delta
                                  + (cssgs2 / tke) * m_rij[i][j]);
        }
      }

      /* Eigenvalues of Q from those of R/k (positive for the standard
         constants, kept as a safeguard) */
      for (cs_lnum_t e = 0; e < 3; e++)
        q_shift = cs::max(q_shift,
                          -fact_q * (c_lin + cssgs2 * eig_vals[e]));
      /* Damping function: Lai & So wall damping f_w */
      f_w = (cs::abs(pw - 2.0) < 1.e-12)
            ? (1.0 - exp(- cs_math_pow2(ret_c / aw)))
            : (1.0 - exp(- pow(ret_c / aw, pw)));
    }
    else if (slow_model == CS_TURB_BFH_SLOW_UNIVERSAL_2C3C) {
      /* Universal 2C-to-3C target transition: Q = 0.5 * (c1 * eps / k) * I */
      const cs_real_t fact_q = 0.5 * crij1 * cvara_ep[c_id] / tke;
      for (cs_lnum_t i = 0; i < 3; i++) {
        for (cs_lnum_t j = 0; j < 3; j++) {
          q_mat[i][j] = (i == j) ? fact_q : 0.0;
        }
      }
      f_w = (cs::abs(pw - 2.0) < 1.e-12)
            ? (1.0 - exp(- cs_math_pow2(ret_c / aw)))
            : (1.0 - exp(- pow(ret_c / aw, pw)));
    }

    if (a3 != nullptr)
      a3[c_id] = f_w;

    /* Time scales of the Rotta term and of the dissipation. The dissipation
       is R / T, so that the slow coefficient is C_R - 1 for both time
       scales (C_R: Rotta constant with an isotropic dissipation) */
    const cs_real_t c_slow = crij1 - 1.0;
    const cs_real_t inv_t_rotta = (use_drb_time != 0) ? inv_tdrb : inv_twall;
    const cs_real_t inv_t_eps
      = (use_drb_time != 0) ? (1.0 / xttke) : inv_twall;

    /* Exact source step of the Rotta term and of the dissipation
     *   - c_slow f_w / T_2 (R - 2/3 k I) - C_eps R / T,
     * of the dissipation of epsilon and of the buoyancy terms. The wall
     * term stays in the semi-implicit balance. The rates are scaled by
     * eps / k of the start state of the step, the ratios of the time
     * scales being taken at the beginning of the time step. */
    if (is_source_step) {
      const cs_real_t a_s = c_slow * inv_t_rotta * f_w * xttke;
      const cs_real_t xttdrb
        = cs::max(xttke,
                  xct * sqrt(viscl[c_id] / crom[c_id] / cvara_ep[c_id]));
      _source_step_cell(ss, c_id,
                        a_s + crijeps * inv_t_eps * fact_trace * xttke,
                        a_s,
                        ce2 * xttke / xttdrb,
                        ce3,
                        (rans_mdl->bfh_cb_model == 1) ?
                          crij3 * beta2 / cs_turb_bfh_get_beta2_iso() : crij3,
                        g3);
    }

    // Implicitation
    if (coupled_components != 0) {

      /* Compute the maximal eigenvalue (in terms of norm!) of S */
      //MF pourquoi max val abs...?
      cs_real_t eigen_vals[3];
      _sym_33_eigen(st_sij, eigen_vals);//FIXME make it dimensionless
      cs_real_t eigen_max = cs::abs(eigen_vals[0]);
      for (cs_lnum_t i = 1; i < 3; i++)
        eigen_max = cs::max(cs::abs(eigen_max),
                            cs::abs(eigen_vals[i]));

      /* Linear constant */
      /* Production (absent with the projection) + Phi2: shift of
         G - 2 beta2 S */
      cs_real_t impl_lin_cst = eigen_max * cs::abs(1.0 - 2. * beta2);


      cs_real_t implmat2add[3][3] = {0., 0., 0.,
                                     0., 0., 0.,
                                     0., 0., 0.};

      for (cs_lnum_t i = 0; i < 3; i++) {
        for (cs_lnum_t j = 0; j < 3; j++) {
          const cs_lnum_t ij = t2v[i][j];

          /* Rotation in Pij and Coriolis is implicited.
           *
           * Wall term: the explicit contribution is
           *   - imp_phiw [2 (R N + N R) + Rnn N - 5/2 Rnn (I - N)].
           * Only its sink part is implicited, exactly, through
           * M_w = 2 imp_phiw N, since M_w R + R M_w^t = 2 imp_phiw (N R
           * + R N). The Rnn N part would require R^-1 to be linearised
           * (ill-conditioned near two-component states) and only carries
           * 1/5 of the wall-normal sink, so it stays explicit.
           * The -5/2 Rnn (I - N) part is a *source* on the tangential
           * components, proportional to Rnn and not to R11 or R22:
           * implicitating it as an isotropic sink 5/2 delta_ij adds a
           * spurious damping of order 2 nu / y^2 on the tangential
           * components, with no counterpart in the right-hand side. */
          implmat2add[i][j] =   gradv[c_id][i][j]
                           - ccorio * matrot[i][j]
                           // 2 beta2 (S R + R S)
                           - 2. * beta2 * st_sij[ij]
                           // 2 imp_phiw N
                           + 2. * xnal[i] * xnal[j] * imp_phiw_n
                           + impl_lin_cst * st_deltaij[ij] //NBF2023
                           ;

          if (slow_model == CS_TURB_BFH_SLOW_CHUNG_KIM
              || slow_model == CS_TURB_BFH_SLOW_SPEZIALE_SARKAR)
            implmat2add[i][j] += (q_mat[i][j] + q_shift * st_deltaij[ij])
                                 * f_w;
          else if (slow_model == CS_TURB_BFH_SLOW_UNIVERSAL_2C3C)
            implmat2add[i][j] += q_mat[i][j];
        }
      }
      /* compute the 6x6 matrix a which verifies
       * A.R = M.R + R.M^t
       * where M is implmat2add
       * */
      cs_math_reduce_sym_prod_33_to_66(implmat2add, impl_drsm);

    } /* end if irijco != 0 */

    /* Anisotropy tensor for Speziale & Sarkar model */
    cs_real_t m_aij[3][3];
    cs_real_t aii = 0.;
    if (slow_model == CS_TURB_BFH_SLOW_SPEZIALE_SARKAR) {
      for (cs_lnum_t i = 0; i < 3; i++) {
        for (cs_lnum_t j = 0; j < 3; j++) {
          const cs_real_t delta = (i == j) ? 1.0 : 0.0;
          m_aij[i][j] = m_rij[i][j] / tke - d2s3 * delta;
          aii += m_aij[i][j] * m_aij[i][j];
        }
      }
    }

    for (cs_lnum_t ij = 0; ij < 6; ij++) {
      cs_lnum_t i = iv2t[ij];
      cs_lnum_t j = jv2t[ij];

      cs_real_t riksjk = 0.;

      for (cs_lnum_t k = 0; k < 3; k++) {
        // riksjk = Rik.Sjk+Rjk.Sik
        // Note: should be reviewed using prod and its corresponding term
        // with (gradu)^t
        riksjk +=   m_rij[i][k] * m_sij[k][j]
                  + m_rij[j][k] * m_sij[k][i];
      }

      /* explicit terms */
      const cs_real_t pij = prod[c_id][ij];
      /* Coriolis */
      const cs_real_t omij = st_corio[ij];

      /* BFH slow and wall terms */
      cs_real_t phiijw = 2.0 * (r_n[i] * xnal[j] + r_n[j] * xnal[i])
                         + rnn * xnal[i] * xnal[j]
                         - 2.5 * rnn * (st_deltaij[ij]
                                        - xnal[i] * xnal[j]);

      /* Unequal tangential split: the sum of the two coefficients is kept
       * at 5, so the trace of W and the wall asymptotics are unchanged. */
      if (has_split) {
        const cs_real_t p_ij = st_deltaij[ij] - xnal[i] * xnal[j];
        const cs_real_t lam_ij
          = w_lambda * (2. * rt_v[i] * rt_v[j] - rt_sq * p_ij);
        phiijw -= w_split * rnn * lam_ij;
      }

      cs_real_t phiij1 = 0.;

      if (slow_model == CS_TURB_BFH_SLOW_ROTTA) {
        /* Dual time scale decomposition:
         *   R_ij / T + (C_R - 1) / T_2 * (R_ij - (2/3)*k*delta_ij)
         * with T = k/eps (exact trace 2*eps) and T_2 = T_drb (T_2 = T
         * otherwise); far from walls, the sum is the classical Rotta term
         * with the constant C_R and an isotropic dissipation. */
        if (is_source_step)
          phiij1 = ss.rij_inc[c_id][ij] - phiijw * imp_phiw;
        else
          phiij1 = - (c_slow * inv_t_rotta) * f_w
                   * (m_rij[i][j] - d2s3 * st_deltaij[ij] * tke)
                   - phiijw * imp_phiw;

        /* Near-wall transfer t -> s on the complementary activation, and
         * anisotropic target of the return on tau_red, with
         * s.s - t.t = -lam and s.s = (P - lam) / 2 in the regularised
         * shear-aligned frame (lam = phi (t.t - s.s)) */
        if (has_transfer) {
          const cs_real_t p_ij = st_deltaij[ij] - xnal[i] * xnal[j];
          const cs_real_t lam_ij
            = w_lambda * (2. * rt_v[i] * rt_v[j] - rt_sq * p_ij);
          const cs_real_t eps_c = cvara_ep[c_id];
          phiij1 -= w_transfer * (1. - f_tred) * eps_c / tke * r_tt * lam_ij;
          phiij1 +=   r_target * f_tred * eps_c
                    * (0.5 * (p_ij - lam_ij) - xnal[i] * xnal[j]);
        }
      }
      else if (slow_model == CS_TURB_BFH_SLOW_CHUNG_KIM) {
        /* Chung & Kim: (Q R + R Q)_{ij} */
        cs_real_t qr_rq_ij = 0.;
        for (cs_lnum_t k = 0; k < 3; k++)
          qr_rq_ij += q_mat[i][k] * m_rij[k][j] + m_rij[i][k] * q_mat[k][j];

        /* Traceless slow term: Phi^(s) = - (Q R + R Q) + (2/3) eps I */
        const cs_real_t phi_s_ck_ij
          = - qr_rq_ij + d2s3 * cvara_ep[c_id] * st_deltaij[ij];

        phiij1 = phi_s_ck_ij * f_w - phiijw * imp_phiw;

        /* The Schumann two-component constraint locks the linear
         * coefficient of the Chung & Kim block at A_1 = 2 in a
         * three-component state, i.e. at the equivalent of C_R - 1 = 1,
         * well below the value 1.8 that the channel calls for. The extra
         * return below is weighted by the flatness F, which vanishes on the
         * two-component surface, so it lifts the linear rate in the core
         * without touching the constrained limit. */
        if (cs::abs(ck_cr_add) > 0.) {
          const cs_real_t flat
            = 3.375 * eig_vals[0] * eig_vals[1] * eig_vals[2];
          phiij1 -=   ck_cr_add * flat * inv_tdrb
                    * (m_rij[i][j] - d2s3 * st_deltaij[ij] * tke);
        }
      }
      else if (slow_model == CS_TURB_BFH_SLOW_SPEZIALE_SARKAR) {
        /* Speziale & Sarkar (1990) SSG quadratic slow term */
        cs_real_t aikakj = 0.;
        for (cs_lnum_t k = 0; k < 3; k++)
          aikakj += m_aij[i][k] * m_aij[k][j];

        const cs_real_t phi_s_ssg_ij
          = - cvara_ep[c_id]
            * (  cssgs1 * m_aij[i][j]
               + cssgs2 * (aikakj - d1s3 * st_deltaij[ij] * aii));

        phiij1 = phi_s_ssg_ij * f_w - phiijw * imp_phiw;
      }
      else if (slow_model == CS_TURB_BFH_SLOW_UNIVERSAL_2C3C) {
        /* Universal 2C-to-3C target anisotropy */
        const cs_real_t nn_ij = xnal[i] * xnal[j];
        const cs_real_t delta_ij = st_deltaij[ij];
        const cs_real_t a_target_ij
          = m_rij[i][j] / tke
            - (1.0 - d1s3 * f_w) * delta_ij
            + (1.0 - f_w) * nn_ij;

        phiij1 = - crij1 * cvara_ep[c_id] * a_target_ij;
      }

      cs_real_t phiij2 = 2.0 * beta2 * (riksjk + k_prod * m_rij[i][j] / tke);

      /* Dissipation term (in the source step if active):
       * - If use_drb_time != 0: dissipation retains T_eps = k/eps (1.0 / xttke)
       * - Otherwise: classical inv_twall with wall viscous time scale */
      const cs_real_t epsij = (is_source_step) ? 0.
        : - crijeps * m_rij[i][j] * inv_t_eps * fact_trace;

      w1[c_id] =   cromo[c_id] * cell_f_vol[c_id]
                   * (pij + omij + phiij1 + phiij2 + epsij);

      if (cpro_press_correl != nullptr)
        cpro_press_correl[c_id][ij] = phiij1 + phiij2;

      if (st_prv_id > -1) {
        c_st_prv[c_id][ij] += w1[c_id];
      }
      else {
        rhs[c_id][ij] += w1[c_id];

        const cs_real_t imp_slow
          = (is_source_step) ? 0.
          : (slow_model == CS_TURB_BFH_SLOW_ROTTA)
          ? (c_slow * inv_t_rotta * f_w + crijeps * inv_t_eps * fact_trace)
          : (slow_model == CS_TURB_BFH_SLOW_UNIVERSAL_2C3C)
          ? ( (coupled_components == 0 ? 2.0 * q_mat[i][i] : 0.0)
             + crijeps * inv_t_eps * fact_trace)
          : ( (coupled_components == 0 ? 2.0 * q_mat[i][i] * f_w : 0.0)
             + crijeps * inv_t_eps * fact_trace
             + ((slow_model == CS_TURB_BFH_SLOW_CHUNG_KIM && ck_cr_add > 0.)
                ? ck_cr_add * 3.375 * eig_vals[0] * eig_vals[1] * eig_vals[2]
                  * inv_tdrb
                : 0.0));

        /* Same value on the six components: equivalent to an isotropic
           M = c/2 I in M.R + R.M^t, as required by the theorem */
        fimp[c_id][ij][ij] += crom[c_id] * cell_f_vol[c_id]
          * (  imp_slow - 2.0 * beta2 * (cs::min(k_prod, 0.0) / tke)
             + inv_tau_w + inv_tau_t);

        if (coupled_components != 0) {
          for (cs_lnum_t kl = 0; kl < 6; kl++)
            fimp[c_id][ij][kl] +=   crom[c_id] * cell_f_vol[c_id]
                                    * impl_drsm[ij][kl];
        }

        /* Coriolis term, fully implicit */
        for (cs_lnum_t kl = 0; kl < 6; kl++)
          fimp[c_id][ij][kl] +=   crom[c_id] * cell_f_vol[c_id]
                                  * jac_corio[ij][kl];
      }
    } /* end of loop on ij */

  }); /* end loop on cells */
  h_ctx.wait();

  /* buoyancy source term (in the source step if active)
   * -------------------- */

  if (cs_glob_turb_rans_model->has_buoyant_term == 1 && !is_source_step)
    _gravity_st_rij(f_rij, up_rhop, grav, st_prv_id, c_st_prv, fimp, rhs);

  CS_FREE(c_is_solid_zone_flag);

  /* diffusion term (daly harlow: generalized gradient hypothesis method)
   * -------------------------------------------------------------------- */

  /* symmetric tensor diffusivity (ggdh) */
  if (eqp->idften & CS_ANISOTROPIC_RIGHT_DIFFUSION) {

    const cs_field_t *f_a_t_visc
      = cs_field("anisotropic_turbulent_viscosity");
    const cs_real_6_t *visten = (const cs_real_6_t *)f_a_t_visc->val;

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      for (cs_lnum_t i = 0; i < 3; i++)
        viscce[c_id][i] = visten[c_id][i] + viscl[c_id];
      for (cs_lnum_t i = 3; i < 6; i++)
        viscce[c_id][i] = visten[c_id][i];
    });
    ctx.wait();

    cs_face_anisotropic_viscosity_scalar(m,
                                         mq,
                                         viscce,
                                         eqp->verbosity,
                                         weighf,
                                         weighb,
                                         viscf,
                                         viscb);

  }

  /* scalar diffusivity */
  else {

    if (eqp->idifft == 1) {
      const cs_real_t cmu_ref = cs_turb_cmu;
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        w1[c_id] = viscl[c_id] + (csrij * visct[c_id] / cmu_ref);
      });
      ctx.wait();
    }
    else {
      w1.copy_data(ctx, viscl, n_cells);
      ctx.wait();
    }

    cs_face_viscosity(m,
                      mq,
                      eqp->imvisf,
                      w1,
                      viscf,
                      viscb);
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Solve omega for the \f$ R_{ij} - \omega \f$ RANS (Wilcox 2006)
 *        turbulence model.
 *
 * \param[in]   phase_id  turbulent phase id (-1 for single phase flow)
 * \param[in]   gradv     velocity gradient
 * \param[in]   prod      work array for production (without
 *                        rho volume)
 * \param[in]   viscf     visc*surface/dist at internal faces
 * \param[in]   viscb     visc*surface/dist at edge faces
 * \param[out]  rhs       right hand side
 * \param[out]  fimp      Implicit term (containing unsteady term)
 */
/*----------------------------------------------------------------------------*/

static void
_solve_omega(int              phase_id,
             const cs_real_t  gradv[][3][3],
             const cs_real_t  prod[][6],
             cs_real_t        viscf[],
             cs_real_t        viscb[],
             cs_real_t        rhs[],
             cs_real_t        fimp[])
{
  const cs_mesh_t *m = cs_glob_mesh;
  const cs_mesh_quantities_t *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_b_faces = m->n_b_faces;
  const cs_lnum_t n_i_faces = m->n_i_faces;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;

  cs_dispatch_context ctx;

  const cs_real_t *cell_f_vol = fvq->cell_vol;

  cs_field_t *f_rij = CS_F_(rij);
  cs_field_t *f_omg = CS_F_(omg);
  cs_field_t *f_vel = CS_F_(vel);
  cs_field_t *f_rho = CS_F_(rho);
  cs_field_t *f_mu = CS_F_(mu);
  cs_field_t *f_mut = CS_F_(mu_t);

  if (phase_id >= 0) {
    f_rij = CS_FI_(rij, phase_id);
    f_omg = CS_FI_(omg, phase_id);
    f_vel = CS_FI_(vel, phase_id);
    f_rho = CS_FI_(rho, phase_id);
    f_mu = CS_FI_(mu, phase_id);
    f_mut = CS_FI_(mu_t, phase_id);
  }

  const cs_real_t *dt = CS_F_(dt)->val;
  const cs_real_t thets = cs_glob_time_scheme->thetst;
  const cs_real_t *crom = f_rho->val;
  const cs_real_t *viscl = f_mu->val;
  const cs_real_t *visct = f_mut->val;
  const cs_real_t *cvara_omg = f_omg->val_pre;
  const cs_real_6_t *cvara_rij = (const cs_real_6_t *)f_rij->val_pre;

  cs_real_t *cvar_omg = f_omg->val;

  const int kimasf = cs_field_key_id("inner_mass_flux_id");
  const int kbmasf = cs_field_key_id("boundary_mass_flux_id");
  int iflmas =  f_vel->get_key_int(kimasf);
  int iflmab =  f_vel->get_key_int(kbmasf);

  const cs_real_t *imasfl = cs_field(iflmas)->val;
  const cs_real_t *bmasfl = cs_field(iflmab)->val;

  const cs_real_t cmu = cs_turb_cmu;
  const cs_real_t alpha = cs_turb_rij_omega_alpha;
  const cs_real_t beta0 = cs_turb_rij_omega_beta0;
  const cs_real_t sigma_d0 = cs_turb_rij_omega_sigma_d0;

  cs_equation_param_t *eqp
    = cs_field_get_equation_param(f_omg);
  const cs_real_t sigma
    = 1. / f_omg->get_key_double("turbulent_schmidt");

  cs_equation_param_t eqp_loc = *eqp;
  eqp_loc.idften = CS_ISOTROPIC_DIFFUSION;

  if (eqp_loc.verbosity >= 1) {
    bft_printf(" Solving the variable %s\n",
               cs_field_get_label(f_omg));
  }

  /* Internal coupling */
  int *c_is_solid_zone_flag = cs_solid_zone_flag(cs_glob_mesh);
  const int c_is_solid_ref[1] = {0};
  if (c_is_solid_zone_flag == nullptr) {
    if (cs_alloc_mode > CS_ALLOC_HOST) {
      CS_MALLOC_HD(c_is_solid_zone_flag, 1, int, cs_alloc_mode);
      c_is_solid_zone_flag[0] = 0;
    }
  }
  const int *c_is_solid = c_is_solid_zone_flag;
  if (c_is_solid == nullptr)
    c_is_solid = c_is_solid_ref;

  int st_prv_id = f_omg->get_key_int("source_term_prev_id");
  cs_real_t *c_st_prv = nullptr, *cromo = nullptr;
  if (st_prv_id > -1)
    c_st_prv = cs_field(st_prv_id)->val;

  int iroext = f_rho->get_key_int("time_extrapolated");
  if ((iroext > 0) && (st_prv_id > -1))
    cromo = f_rho->val_pre;
  else
    cromo = f_rho->val;

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
    rhs[c_id] = 0.;
    fimp[c_id] = 0.;
  });
  ctx.wait();

  /* User source terms */
  int t_st_id = cs_timer_stats_id_by_name("user_source_terms");
  int t_top_id = cs_timer_stats_switch(t_st_id);

  cs_user_source_terms(cs_glob_domain,
                       f_omg->id,
                       rhs,
                       fimp);

  cs_timer_stats_switch(t_top_id);

  /* If we extrapolate the source terms */
  if (st_prv_id > -1) {
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      const cs_real_t tuexpw = c_st_prv[c_id];
      c_st_prv[c_id] = rhs[c_id];
      rhs[c_id] = fimp[c_id]*cvara_omg[c_id] - thets*tuexpw;
      fimp[c_id] = -eqp_loc.theta*fimp[c_id];
    });
  }
  else {
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      rhs[c_id]  += fimp[c_id]*cvara_omg[c_id];
      fimp[c_id]  = cs::max(-fimp[c_id], 0.);
    });
  }
  ctx.wait();

  /* Compute dk/dxj.dw/dxj stored in gdkgdw */
  cs_array_2d<cs_real_t> gradk(n_cells_ext, 3, cs_alloc_mode);
  cs_array_2d<cs_real_t> grado(n_cells_ext, 3, cs_alloc_mode);
  cs_array<cs_real_t> gdkgdw(n_cells_ext, cs_alloc_mode);

  cs_array<cs_real_t> prev_k(n_cells_ext, cs_alloc_mode);
  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
    prev_k[c_id] = 0.5 * cs_math_6_trace(cvara_rij[c_id]);
  });
  ctx.wait();

  cs_field_bc_coeffs_t *bc_coeffs_k = nullptr;
  int imrgrp = eqp_loc.imrgra;
  cs_halo_type_t halo_type = CS_HALO_STANDARD;
  cs_gradient_type_t gradient_type = CS_GRADIENT_GREEN_ITER;
  cs_gradient_type_by_imrgra(imrgrp,
                             &gradient_type,
                             &halo_type);

  cs_gradient_scalar("tke",
                     gradient_type,
                     halo_type,
                     1, /* inc */
                     eqp_loc.nswrgr,
                     0, /* iphydp */
                     1, /* w_stride */
                     eqp_loc.verbosity,
                     static_cast<cs_gradient_limit_t>(eqp_loc.imligr),
                     eqp_loc.epsrgr,
                     eqp_loc.climgr,
                     nullptr, /* f_ext */
                     bc_coeffs_k,
                     prev_k.data(),    /* pvar */
                     nullptr, /* c_weight */
                     nullptr, /* cpl */
                     gradk.data<cs_real_3_t>());

  cs_field_gradient_scalar(f_omg, true, 1, grado.data<cs_real_3_t>());

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
    gdkgdw[c_id] = cs_math_3_dot_product(gradk.sub_array(c_id),
                                         grado.sub_array(c_id));
  });
  ctx.wait();

  gradk.clear();
  grado.clear();

  /* Compute unsteady, production, and dissipation terms */
  cs_array<cs_real_t> w1(n_cells_ext, cs_alloc_mode);

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
    cs_real_t ro = cromo[c_id];
    cs_real_t xk = 0.5 * cs_math_6_trace(cvara_rij[c_id]);
    cs_real_t xw = cvara_omg[c_id];

    /* Unsteady term */
    fimp[c_id] += (crom[c_id]/dt[c_id])*cell_f_vol[c_id];

    /* Production and Dissipation */
    cs_real_t k_prod = 0.5 * cs_math_6_trace(prod[c_id]);

    cs_real_t sij[3][3], omegaij[3][3];
    cs_real_t divu = 0.;
    for (cs_lnum_t i = 0; i < 3; i++) {
      divu += gradv[c_id][i][i];
      for (cs_lnum_t j = 0; j < 3; j++) {
        sij[i][j] = 0.5 * (gradv[c_id][i][j] + gradv[c_id][j][i]);
        omegaij[i][j] = 0.5 * (gradv[c_id][i][j] - gradv[c_id][j][i]);
      }
    }

    cs_real_t chi_omega_num = 0.;
    for (cs_lnum_t i = 0; i < 3; i++) {
      for (cs_lnum_t j = 0; j < 3; j++) {
        for (cs_lnum_t k = 0; k < 3; k++) {
          const cs_real_t s_hat_ki
            = sij[k][i] - 0.5*divu*(k == i ? 1. : 0.);
          chi_omega_num += omegaij[i][j] * omegaij[j][k] * s_hat_ki;
        }
      }
    }

    const cs_real_t cmu_omega = cmu * cs::max(xw, 1.e-10);
    const cs_real_t chi_omega
      = cs::min(cs::abs(chi_omega_num) / pow(cmu_omega, 3), 1.e20);
    const cs_real_t f_beta
      = (1. + 85.*chi_omega) / (1. + 100.*chi_omega);
    const cs_real_t xbeta = beta0 * f_beta;

    /* Explicit part of production.
     * The source is kept in the explicit balance even when negative: it
     * must appear there, otherwise it vanishes from the converged
     * equation, where the increment is zero and only rhs survives. */
    w1[c_id] =   cell_f_vol[c_id] * ro * alpha * k_prod * xw
               / cs::max(xk, 1.e-10);

    /* Implicit part of production if negative */
    if (w1[c_id] < 0.)
      fimp[c_id] -= w1[c_id] / cs::max(xw, 1.e-10);

    /* Dissipation. The source is - beta rho omega^2, whose linearisation
     * about omega^n has slope - 2 beta rho omega^n: the implicit
     * coefficient is twice the explicit rate, not once. */
    w1[c_id] -= cell_f_vol[c_id] * xbeta * ro * cs_math_pow2(xw);
    fimp[c_id] += 2. * cell_f_vol[c_id] * xbeta * ro * xw;

    /* Cross-diffusion */
    if (gdkgdw[c_id] > 0.) {
      const cs_real_t cross_diff
        =   sigma_d0 * ro * gdkgdw[c_id]
          / cs::max(xw, 1.e-10);
      w1[c_id] += cell_f_vol[c_id] * cross_diff;
    }
  });
  ctx.wait();

  /* Extrapolation of source terms (2nd order in time) */
  if (st_prv_id > -1) {
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      c_st_prv[c_id] += w1[c_id];
    });
  }
  else {
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      rhs[c_id] += w1[c_id];
    });
  }
  ctx.wait();

  /* Mass source term */
  if (eqp->n_volume_mass_injections > 0) {
    int *mst_type = nullptr;
    cs_lnum_t n_elts = 0;
    const cs_lnum_t *elt_ids = nullptr;
    cs_real_t *mst_val = nullptr, *mst_val_p = nullptr;
    cs_real_t *gapinj = (st_prv_id > -1) ? c_st_prv : rhs;

    cs_volume_mass_injection_get_arrays(f_omg,
                                        &n_elts,
                                        &elt_ids,
                                        &mst_type,
                                        &mst_val,
                                        &mst_val_p);
    cs_mass_source_terms(1, 1, n_elts, elt_ids, mst_type,
                         cell_f_vol, cvara_omg, mst_val, mst_val_p,
                         rhs, fimp, gapinj);
  }

  gdkgdw.clear();

  /* Diffusion terms (Isotropic) */
  if (eqp->idiff >= 1) {
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      w1[c_id] = viscl[c_id] + sigma*visct[c_id];
    });
    ctx.wait();
    cs_face_viscosity(m, fvq, eqp->imvisf, w1, viscf, viscb);
  }
  else {
    cs_arrays_set_zero<cs_real_t, 1>(ctx, n_i_faces, viscf);
    cs_arrays_set_zero<cs_real_t, 1>(ctx, n_b_faces, viscb);
    ctx.wait();
  }

  /* Solving */
  if (st_prv_id > -1) {
    const cs_real_t thetp1 = 1.+cs_glob_time_scheme->thetst;
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      rhs[c_id] += thetp1*c_st_prv[c_id];
    });
    ctx.wait();
  }

  cs_solid_zone_set_zero_on_cells(1, rhs);

  cs_field_bc_coeffs_t *bc_coeffs_omg = f_omg->bc_coeffs;

  eqp_loc.istat  = -1;
  eqp_loc.icoupl = -1;
  eqp_loc.idifft = -1;
  eqp_loc.iwgrec = 0;
  eqp_loc.blend_st = 0;

  cs_array<cs_real_t> dpvar(n_cells_ext, cs_alloc_mode);

  cs_equation_iterative_solve_scalar(cs_glob_time_step_options->idtvar,
                                     1,   /* init */
                                     f_omg->id,
                                     nullptr,
                                     0,   /* iescap */
                                     0,   /* imucpp */
                                     -1,  /* normp  */
                                     &eqp_loc,
                                     cvara_omg,
                                     cvara_omg,
                                     bc_coeffs_omg,
                                     imasfl,
                                     bmasfl,
                                     viscf,
                                     viscb,
                                     viscf,
                                     viscb,
                                     nullptr,
                                     nullptr,
                                     nullptr,
                                     nullptr, /* icvfli */
                                     fimp,
                                     rhs,
                                     cvar_omg,
                                     dpvar,
                                     nullptr,
                                     nullptr);

  CS_FREE(c_is_solid_zone_flag);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Solve the dissipation of BFH or LRR through the turbulent time scale
 *        tau = k / eps (bfh_tau_eq = 1), epsilon = k / tau being stored.
 *
 * With nu_e the diffusivity of epsilon, the epsilon and k equations give
 *   D tau / Dt = (1 - C_e1) tau P / k + tau (B - C_e3 B+) / k + (C_e2 - 1)
 *              + div(nu_e grad tau) - 2 nu_e |grad tau|^2 / tau
 *              + 2 nu_e grad k . grad tau / k,
 * the term (tau / k) div((nu_k - nu_e) grad k), which vanishes for a
 * uniform k, being neglected. tau is linear in a log layer, so its
 * equilibrium is exact on coarse wall cells. At walls, tau is extrapolated
 * linearly in y = z + z0 (tau_F = tau_I z0 / (d + z0)) with the face
 * diffusivity scaled likewise; elsewhere, tau = k / eps where epsilon has
 * a Dirichlet condition, zero gradient otherwise.
 *
 * \param[in]   phase_id  turbulent phase id (-1 for single phase flow)
 * \param[in]   prod      production (without rho volume)
 * \param[in]   up_rhop   work array for \f$ \vect{u}'\rho' \f$
 * \param[in]   grav      gravity
 * \param[out]  viscf     visc*surface/dist at internal faces
 * \param[out]  viscb     visc*surface/dist at boundary faces
 */
/*----------------------------------------------------------------------------*/

static void
_solve_tau(int              phase_id,
           const cs_real_t  prod[][6],
           const cs_real_t  up_rhop[][3],
           const cs_real_t  grav[],
           cs_real_t        viscf[],
           cs_real_t        viscb[])
{
  const cs_mesh_t *m = cs_glob_mesh;
  const cs_mesh_quantities_t *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_b_faces = m->n_b_faces;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;
  const cs_lnum_t *b_face_cells = m->b_face_cells;
  const cs_real_t *cell_f_vol = fvq->cell_vol;
  const cs_real_t *b_dist = fvq->b_dist;

  cs_field_t *f_rij = CS_F_(rij);
  cs_field_t *f_eps = CS_F_(eps);
  cs_field_t *f_vel = CS_F_(vel);
  cs_field_t *f_rho = CS_F_(rho);
  cs_field_t *f_mu = CS_F_(mu);
  cs_field_t *f_mut = CS_F_(mu_t);
  if (phase_id >= 0) {
    f_rij = CS_FI_(rij, phase_id);
    f_eps = CS_FI_(eps, phase_id);
    f_vel = CS_FI_(vel, phase_id);
    f_rho = CS_FI_(rho, phase_id);
    f_mu = CS_FI_(mu, phase_id);
    f_mut = CS_FI_(mu_t, phase_id);
  }

  const cs_real_t *dt = CS_F_(dt)->val;
  const cs_real_t *crom = f_rho->val;
  const cs_real_t *viscl = f_mu->val;
  const cs_real_t *visct = f_mut->val;
  const cs_real_t *cvara_ep = f_eps->val_pre;
  cs_real_t *cvar_ep = f_eps->val;
  const cs_real_6_t *cvara_rij = (const cs_real_6_t *)f_rij->val_pre;
  const cs_real_6_t *cvar_rij = (const cs_real_6_t *)f_rij->val;

  const int kimasf = cs_field_key_id("inner_mass_flux_id");
  const int kbmasf = cs_field_key_id("boundary_mass_flux_id");
  const cs_real_t *imasfl = cs_field(f_vel->get_key_int(kimasf))->val;
  const cs_real_t *bmasfl = cs_field(f_vel->get_key_int(kbmasf))->val;

  const cs_real_t sigmae = f_eps->get_key_double("turbulent_schmidt");
  cs_equation_param_t *eqp = cs_field_get_equation_param(f_eps);

  /* Daly-Harlow diffusivity K = C_s rho (k / eps) R / sigma_eps of
     epsilon (idirsm = 1): tensorial diffusion of tau and cross terms
     2 (grad k . K grad tau / k - grad tau . K grad tau / tau) */
  const bool is_dh = (eqp->idften & CS_ANISOTROPIC_DIFFUSION);
  const cs_real_6_t *visten = (is_dh) ?
    (const cs_real_6_t *)cs_field("anisotropic_turbulent_viscosity")->val
    : nullptr;
  const cs_nreal_3_t *b_face_u_normal = fvq->b_face_u_normal;

  const cs_real_t ce1 = cs_turb_ce1;
  const cs_real_t ce2 = cs_turb_ce2;
  const cs_real_t ce3 = cs_turb_ce3;
  const int dissip_buo_mdl = cs_glob_turb_rans_model->dissip_buo_mdl;
  const int has_buoyant_term = cs_glob_turb_rans_model->has_buoyant_term;

  if (eqp->verbosity >= 1)
    bft_printf(" Solving %s through tau = k / eps\n",
               cs_field_get_label(f_eps));

  /* tau and k at the beginning of the time step */

  cs_real_t *tau_a, *tau, *dpvar, *k_a, *rhs, *fimp, *w1;
  CS_MALLOC_HD(tau_a, n_cells_ext, cs_real_t, cs_alloc_mode);
  CS_MALLOC_HD(tau, n_cells_ext, cs_real_t, cs_alloc_mode);
  CS_MALLOC_HD(dpvar, n_cells_ext, cs_real_t, cs_alloc_mode);
  CS_MALLOC_HD(k_a, n_cells_ext, cs_real_t, cs_alloc_mode);
  CS_MALLOC_HD(rhs, n_cells_ext, cs_real_t, cs_alloc_mode);
  CS_MALLOC_HD(fimp, n_cells_ext, cs_real_t, cs_alloc_mode);
  CS_MALLOC_HD(w1, n_cells_ext, cs_real_t, cs_alloc_mode);

  const cs_real_t tau_min = 1.e-12;

  /* Turbulent diffusivity of epsilon, if its turbulent diffusion is on */
  const cs_real_t c_e = (eqp->idifft == 0) ? 0. : 1. / sigmae;

  /* Exact source step: its dissipation and buoyancy terms are replaced by
     the increment of tau = k / eps over the step */
  const cs_field_t *f_eps_ss
    = cs_field_by_double_composite_name_try("algo:", f_eps->name,
                                            "_source_step");
  const cs_field_t *f_rij_ss
    = cs_field_by_double_composite_name_try("algo:", f_rij->name,
                                            "_source_step");
  const bool is_source_step = (f_eps_ss != nullptr && f_rij_ss != nullptr);
  const cs_real_6_t *p_rij = cvara_rij;
  const cs_real_t *p_eps = cvara_ep;
  const cs_real_6_t *rij_inc = (is_source_step) ?
    (const cs_real_6_t *)f_rij_ss->val : nullptr;
  const cs_real_t *eps_inc = (is_source_step) ? f_eps_ss->val : nullptr;

  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
    k_a[c_id] = cs::max(0.5 * cs_math_6_trace(cvara_rij[c_id]), 1.e-30);
    tau_a[c_id] = cs::max(k_a[c_id] / cs::max(cvara_ep[c_id], 1.e-30),
                          tau_min);
    tau[c_id] = tau_a[c_id];
    w1[c_id] = viscl[c_id] + visct[c_id] * c_e;
  }
  if (m->halo != nullptr) {
    cs_halo_sync_var(m->halo, CS_HALO_STANDARD, tau_a);
    cs_halo_sync_var(m->halo, CS_HALO_STANDARD, tau);
    cs_halo_sync_var(m->halo, CS_HALO_STANDARD, k_a);
  }

  /* Face diffusivity of epsilon (Daly-Harlow: tensorial) */
  cs_real_6_t *viscce = nullptr;
  cs_real_2_t *weighf = nullptr;
  cs_real_t *weighb = nullptr;
  if (is_dh) {
    CS_MALLOC_HD(viscce, n_cells_ext, cs_real_6_t, cs_alloc_mode);
    CS_MALLOC_HD(weighf, m->n_i_faces, cs_real_2_t, cs_alloc_mode);
    CS_MALLOC_HD(weighb, n_b_faces, cs_real_t, cs_alloc_mode);
    for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
      for (int i = 0; i < 3; i++)
        viscce[c_id][i] = viscl[c_id] + visten[c_id][i]*c_e;
      for (int i = 3; i < 6; i++)
        viscce[c_id][i] = visten[c_id][i]*c_e;
    }
    if (m->halo != nullptr)
      cs_halo_sync_r(m->halo, CS_HALO_STANDARD, false, viscce);
    cs_face_anisotropic_viscosity_scalar(m, fvq, viscce, eqp->verbosity,
                                         weighf, weighb, viscf, viscb);
  }
  else
    cs_face_viscosity(m, fvq, eqp->imvisf, w1, viscf, viscb);

  /* Normal turbulent diffusivity of the boundary cells */
  auto mu_t_n = [&](cs_lnum_t f_id, cs_lnum_t c_id) {
    if (!is_dh)
      return visct[c_id] * c_e;
    const cs_nreal_t *n = b_face_u_normal[f_id];
    const cs_real_t *v = visten[c_id];
    return c_e * (  v[0]*n[0]*n[0] + v[1]*n[1]*n[1] + v[2]*n[2]*n[2]
                  + 2.*(v[3]*n[0]*n[1] + v[4]*n[1]*n[2] + v[5]*n[0]*n[2]));
  };

  /* Boundary conditions on tau */

  const cs_field_bc_coeffs_t *bc_eps = f_eps->bc_coeffs;
  const int *bc_type = cs_glob_bc_type;
  const cs_field_t *f_rough = cs_field_by_name_try("boundary_roughness");

  cs_field_bc_coeffs_t bc_tau;
  cs_field_bc_coeffs_init(&bc_tau);
  CS_MALLOC_HD(bc_tau.a, n_b_faces, cs_real_t, cs_alloc_mode);
  CS_MALLOC_HD(bc_tau.b, n_b_faces, cs_real_t, cs_alloc_mode);
  CS_MALLOC_HD(bc_tau.af, n_b_faces, cs_real_t, cs_alloc_mode);
  CS_MALLOC_HD(bc_tau.bf, n_b_faces, cs_real_t, cs_alloc_mode);
  CS_MALLOC_HD(bc_tau.val_f, n_b_faces, cs_real_t, cs_alloc_mode);
  CS_MALLOC_HD(bc_tau.flux_diff, n_b_faces, cs_real_t, cs_alloc_mode);

  for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {
    const cs_lnum_t c_id = b_face_cells[f_id];
    const cs_real_t d = b_dist[f_id];
    const bool is_wall =    bc_type != nullptr
                         && (   bc_type[f_id] == CS_SMOOTHWALL
                             || bc_type[f_id] == CS_ROUGHWALL);
    if (is_wall) {
      const cs_real_t z0
        = (f_rough != nullptr) ? cs::max(f_rough->val[f_id], 0.) : 0.;
      const cs_real_t r = z0 / (d + z0);
      const cs_real_t hint = (viscl[c_id] + mu_t_n(f_id, c_id) * r) / d;
      bc_tau.a[f_id] = 0.;
      bc_tau.b[f_id] = r;
      bc_tau.af[f_id] = 0.;
      bc_tau.bf[f_id] = hint * (1. - r);
    }
    else if (cs::abs(bc_eps->b[f_id]) < 1.e-12 && bc_eps->a[f_id] > 0.) {
      const cs_real_t hint = (viscl[c_id] + mu_t_n(f_id, c_id)) / d;
      const cs_real_t tau_f = cs::max(k_a[c_id] / bc_eps->a[f_id], tau_min);
      bc_tau.a[f_id] = tau_f;
      bc_tau.b[f_id] = 0.;
      bc_tau.af[f_id] = -hint * tau_f;
      bc_tau.bf[f_id] = hint;
    }
    else {
      bc_tau.a[f_id] = 0.;
      bc_tau.b[f_id] = 1.;
      bc_tau.af[f_id] = 0.;
      bc_tau.bf[f_id] = 0.;
    }
    bc_tau.val_f[f_id] = bc_tau.a[f_id] + bc_tau.b[f_id] * tau_a[c_id];
    bc_tau.flux_diff[f_id]
      = bc_tau.af[f_id] + bc_tau.bf[f_id] * tau_a[c_id];
  }

  /* Gradients of tau and k */

  cs_halo_type_t halo_type = CS_HALO_STANDARD;
  cs_gradient_type_t gradient_type = CS_GRADIENT_GREEN_ITER;
  cs_gradient_type_by_imrgra(eqp->imrgra, &gradient_type, &halo_type);

  cs_real_3_t *grad_tau, *grad_k;
  CS_MALLOC_HD(grad_tau, n_cells_ext, cs_real_3_t, cs_alloc_mode);
  CS_MALLOC_HD(grad_k, n_cells_ext, cs_real_3_t, cs_alloc_mode);

  cs_gradient_scalar("tau", gradient_type, halo_type, 1,
                     eqp->nswrgr, 0, 1, eqp->verbosity,
                     static_cast<cs_gradient_limit_t>(eqp->imligr),
                     eqp->epsrgr, eqp->climgr, nullptr,
                     &bc_tau, tau_a, nullptr, nullptr, grad_tau);
  cs_gradient_scalar("tke", gradient_type, halo_type, 1,
                     eqp->nswrgr, 0, 1, eqp->verbosity,
                     static_cast<cs_gradient_limit_t>(eqp->imligr),
                     eqp->epsrgr, eqp->climgr, nullptr,
                     nullptr, k_a, nullptr, nullptr, grad_k);

  /* Source terms (rho volume), sinks implicit */

  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
    const cs_real_t rv = crom[c_id] * cell_f_vol[c_id];
    const cs_real_t k = k_a[c_id];
    const cs_real_t t = tau_a[c_id];
    const cs_real_t pk = 0.5 * cs_math_6_trace(prod[c_id]);

    cs_real_t bk = 0.;
    if (has_buoyant_term == 1 && !is_source_step) {
      bk = cs_math_3_dot_product(grav, up_rhop[c_id]) / crom[c_id];
      bk -= (dissip_buo_mdl == 1) ? ce3 * bk : ce3 * cs::max(bk, 0.);
    }

    /* linear in tau: (1 - C_e1) P / k + B / k */
    const cs_real_t c_lin = ((1. - ce1) * pk + bk) / k;
    /* mu_e g2 = grad tau . K grad tau, mu_e gkt = grad k . K grad tau */
    const cs_real_t mu_e = (is_dh) ? 1. : visct[c_id] * c_e;
    cs_real_t g2 = cs_math_3_square_norm(grad_tau[c_id]);
    cs_real_t gkt = cs_math_3_dot_product(grad_k[c_id], grad_tau[c_id]);
    if (is_dh) {
      cs_real_t kg[3];
      cs_math_sym_33_3_product(visten[c_id], grad_tau[c_id], kg);
      g2 = c_e*cs_math_3_dot_product(grad_tau[c_id], kg);
      gkt = c_e*cs_math_3_dot_product(grad_k[c_id], kg);
    }

    rhs[c_id] =   rv * c_lin * t
                + cell_f_vol[c_id] * 2. * mu_e * (gkt / k - g2 / t);
    if (!is_source_step)
      rhs[c_id] += rv * (ce2 - 1.);

    /* Source step: increment of tau = k / eps over the step, from the
       state it starts from (projected state with the projection) */
    if (is_source_step) {
      const cs_real_t k_p = 0.5 * cs_math_6_trace(p_rij[c_id]);
      const cs_real_t e_p = p_eps[c_id];
      const cs_real_t k_s = k_p + dt[c_id]*0.5*cs_math_6_trace(rij_inc[c_id]);
      const cs_real_t e_s = e_p + dt[c_id]*eps_inc[c_id];
      const cs_real_t t_p = cs::max(k_p, 0.) / cs::max(e_p, 1.e-30);
      const cs_real_t t_s = cs::max(k_s, 0.) / cs::max(e_s, 1.e-30);
      rhs[c_id] += rv / dt[c_id] * (t_s - t_p);
    }

    /* Sinks linear in tau are implicit to keep tau positive */
    fimp[c_id] =   rv / dt[c_id] + cs::max(-c_lin * rv, 0.)
                 + cell_f_vol[c_id] * 2. * mu_e
                   * (g2 / (t * t) + cs::max(-gkt / (k * t), 0.));
  }

  cs_solid_zone_set_zero_on_cells(1, rhs);

  /* Solve */

  cs_equation_param_t eqp_loc = *eqp;
  eqp_loc.istat  = -1;
  eqp_loc.icoupl = -1;
  eqp_loc.idifft = -1;
  eqp_loc.iwgrec = 0;
  eqp_loc.blend_st = 0;
  /* Limiters need a field: fall back to the slope test */
  if (eqp_loc.isstpc > 1)
    eqp_loc.isstpc = 0;

  cs_equation_iterative_solve_scalar(cs_glob_time_step_options->idtvar,
                                     1,   /* init */
                                     -1,  /* f_id */
                                     "tau",
                                     0,   /* iescap */
                                     0,   /* imucpp */
                                     -1,  /* normp  */
                                     &eqp_loc,
                                     tau_a,
                                     tau_a,
                                     &bc_tau,
                                     imasfl,
                                     bmasfl,
                                     viscf,
                                     viscb,
                                     viscf,
                                     viscb,
                                     viscce,
                                     weighf,
                                     weighb,
                                     nullptr, /* icvfli */
                                     fimp,
                                     rhs,
                                     tau,
                                     dpvar,
                                     nullptr,
                                     nullptr);

  /* epsilon = k / tau with k at the end of the time step */

  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
    const cs_real_t k = 0.5 * cs_math_6_trace(cvar_rij[c_id]);
    cvar_ep[c_id] = cs::max(k, 0.) / cs::max(tau[c_id], tau_min);
  }

  CS_FREE(tau_a);
  CS_FREE(tau);
  CS_FREE(dpvar);
  CS_FREE(k_a);
  CS_FREE(rhs);
  CS_FREE(fimp);
  CS_FREE(w1);
  CS_FREE(grad_tau);
  CS_FREE(grad_k);
  CS_FREE(viscce);
  CS_FREE(weighf);
  CS_FREE(weighb);
  CS_FREE(bc_tau.a);
  CS_FREE(bc_tau.b);
  CS_FREE(bc_tau.af);
  CS_FREE(bc_tau.bf);
  CS_FREE(bc_tau.val_f);
  CS_FREE(bc_tau.flux_diff);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Solve epsilon for the \f$ R_{ij} - \varepsilon \f$ RANS
 *        turbulence model.
 *
 * \param[in]   phase_id  turbulent phase id (-1 for single phase flow)
 * \param[in]   prod      work array for production (without
 *                        rho volume) only for model=30
 * \param[in]   up_rhop   work array for \f$ \vect{u}'\rho' \f$
 *                        source terms or mass rate
 * \param[in]   grav      gravity
 * \param[in]   viscf     visc*surface/dist at internal faces
 * \param[in]   viscb     visc*surface/dist at edge faces
 * \param[out]  rhs       right hand side
 * \param[out]  fimp      Implicit term (containing unsteady term)
 !*/
/*----------------------------------------------------------------------------*/

static void
_solve_epsilon(int              phase_id,
               const cs_real_t  prod[][6],
               const cs_real_t  up_rhop[][3],
               const cs_real_t  grav[],
               cs_real_t        viscf[],
               cs_real_t        viscb[],
               cs_real_t        rhs[],
               cs_real_t        fimp[])
{
  /* BFH or LRR: dissipation solved through tau = k / eps */
  if (   (   cs_glob_turb_model->model == CS_TURB_RIJ_EPSILON_BFH
          || cs_glob_turb_model->model == CS_TURB_RIJ_EPSILON_LRR)
      && cs_glob_turb_rans_model->bfh_tau_eq == 1) {
    _solve_tau(phase_id, prod, up_rhop, grav, viscf, viscb);
    return;
  }

  const cs_mesh_t *m = cs_glob_mesh;
  const cs_mesh_quantities_t *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_b_faces = m->n_b_faces;
  const cs_lnum_t n_i_faces = m->n_i_faces;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;

  cs_dispatch_context ctx;

  const cs_real_t *cell_f_vol = fvq->cell_vol;

  cs_field_t *f_rij = CS_F_(rij);
  cs_field_t *f_eps = CS_F_(eps);
  cs_field_t *f_alpbl = CS_F_(alp_bl);
  cs_field_t *f_vel = CS_F_(vel);
  cs_field_t *f_rho = CS_F_(rho);
  cs_field_t *f_mu = CS_F_(mu);
  cs_field_t *f_mut = CS_F_(mu_t);

  if (phase_id >= 0) {
    f_rij = CS_FI_(rij, phase_id);
    f_eps = CS_FI_(eps, phase_id);
    f_alpbl = CS_FI_(alp_bl, phase_id);
    f_vel = CS_FI_(vel, phase_id);
    f_rho = CS_FI_(rho, phase_id);
    f_mu = CS_FI_(mu, phase_id);
    f_mut = CS_FI_(mu_t, phase_id);
  }

  const cs_real_t *dt = CS_F_(dt)->val;
  const cs_real_t *crom = f_rho->val;
  const cs_real_t *viscl = f_mu->val;
  const cs_real_t *visct = f_mut->val;
  const cs_real_t *cvara_ep = f_eps->val_pre;
  const cs_real_6_t *cvara_rij = (const cs_real_6_t *)f_rij->val_pre;

  const cs_real_t *cvar_al = nullptr;
  if (cs_glob_turb_model->model == CS_TURB_RIJ_EPSILON_EBRSM)
    cvar_al = (const cs_real_t *)(f_alpbl->val);

  cs_real_t *cvar_ep = f_eps->val;

  /* Exact source step of the dissipation and buoyancy terms */
  const cs_field_t *f_eps_ss
    = cs_field_by_double_composite_name_try("algo:", f_eps->name,
                                            "_source_step");
  const cs_real_t *eps_inc = (f_eps_ss != nullptr) ? f_eps_ss->val : nullptr;
  const bool is_source_step = (eps_inc != nullptr);

  const int kimasf = cs_field_key_id("inner_mass_flux_id");
  const int kbmasf = cs_field_key_id("boundary_mass_flux_id");
  int iflmas =  f_vel->get_key_int(kimasf);
  int iflmab =  f_vel->get_key_int(kbmasf);

  const cs_real_t *imasfl = cs_field(iflmas)->val;
  const cs_real_t *bmasfl = cs_field(iflmab)->val;

  const cs_real_t sigmae = f_eps->get_key_double("turbulent_schmidt");

  cs_equation_param_t *eqp
    = cs_field_get_equation_param(f_eps);

  if (eqp->verbosity >= 1) {
    bft_printf(" Solving the variable %s\n",
               cs_field_get_label(f_eps));
  }

  /* Internal coupling */
  cs_lnum_t solid_stride = 1;
  int *c_is_solid_zone_flag = cs_solid_zone_flag(cs_glob_mesh);
  const int c_is_solid_ref[1] = {0};
  if (c_is_solid_zone_flag == nullptr) {
    if (cs_alloc_mode > CS_ALLOC_HOST) {
      CS_MALLOC_HD(c_is_solid_zone_flag, 1, int, cs_alloc_mode);
      c_is_solid_zone_flag[0] = 0;
    }
    solid_stride = 0;
  }
  const int *c_is_solid = c_is_solid_zone_flag;
  if (c_is_solid == nullptr)
    c_is_solid = c_is_solid_ref;

  int st_prv_id = f_eps->get_key_int("source_term_prev_id");
  cs_real_t *c_st_prv = nullptr;
  if (st_prv_id > -1)
    c_st_prv = cs_field(st_prv_id)->val;

  const cs_real_t ce1 = cs_turb_ce1;
  const cs_real_t ceps2 = cs_turb_ce2;
  const cs_real_t xct = cs_turb_xct;

  /* S as Source, V as Variable */
  const cs_time_scheme_t *time_scheme = cs_glob_time_scheme;
  const cs_real_t thets = time_scheme->thetst;
  const cs_real_t thetv = eqp->theta;

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
    rhs[c_id] = 0.;
    fimp[c_id] = 0.;
  });
  ctx.wait();

  /* Work arrays */
  cs_array<cs_real_t> w1(n_cells_ext, cs_alloc_mode);

  /* User source terms
   * ----------------- */

  int t_st_id = cs_timer_stats_id_by_name("user_source_terms");
  int t_top_id = cs_timer_stats_switch(t_st_id);

  cs_user_source_terms(cs_glob_domain,
                       f_eps->id,
                       rhs,
                       fimp);

  cs_timer_stats_switch(t_top_id);

  /* If we extrapolate the source terms */
  if (st_prv_id > -1) {
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      /* Save for exchange */
      const cs_real_t tuexpe = c_st_prv[c_id];
      /* For the continuation and the next time step */
      c_st_prv[c_id] = rhs[c_id];
      /* RHS of previous time step
       *   We assume -fimp > 0: we implicit
       *   the user source term (the rest)  */
      rhs[c_id] = fimp[c_id]*cvara_ep[c_id] - thets*tuexpe;
      /* Diagonal */
      fimp[c_id] = -thetv*fimp[c_id];
    });
  }
  else {
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      rhs[c_id]  += fimp[c_id]*cvara_ep[c_id];
      fimp[c_id]  = cs::max(-fimp[c_id], 0.);
    });
  }

  /* Lagrangian source terms
   * ----------------------- */

  /* Second order is not taken into account  */

  if (   cs_glob_lagr_time_scheme->iilagr == CS_LAGR_TWOWAY_COUPLING
      && (cs_glob_lagr_source_terms->has_twoway_dyn == 1)) {

    const cs_real_t ce4 = cs_turb_ce4;

    const cs_real_6_t *lagr_st_rij
      = (const cs_real_6_t *)cs_field("lagr_st_rij")->val;

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      /* Source terms with epsilon */

      const cs_lnum_t ind = solid_stride*c_id;
      if (c_is_solid[ind])
        return;  /* return from lambda function == continue in loop */

      const cs_real_t st_eps
        = -0.5 * cell_f_vol[c_id] * cs_math_6_trace(lagr_st_rij[c_id]);

      /* k */
      const cs_real_t k = 0.5 * cs_math_6_trace(cvara_rij[c_id]);

      /* equiv:       cs_turb_ce4 * st_eps * eps / (k / eps) */
      rhs[c_id]  += ce4 * st_eps / k;

      /* equiv:                    -cs_turb_ce4 * st_eps * / (k/eps) */
      fimp[c_id] += cs::max(-ce4 * st_eps / k * cvara_ep[c_id],
                            0.);
    });
  }
  ctx.wait();

  /* Mass source term
   * ---------------- */

  if (eqp->n_volume_mass_injections > 0) {

    int *mst_type = nullptr;
    cs_lnum_t n_elts = 0;
    const cs_lnum_t *elt_ids = nullptr;
    cs_real_t *mst_val = nullptr, *mst_val_p = nullptr;

    /* If we extrapolate the source terms, we put Gamma Pinj in c_st_prv;
        Otherwise we put it directly in rhs */
    cs_real_t *gapinj = (st_prv_id > -1) ? c_st_prv : rhs;

    /* We increment rhs with -Gamma.var_prev. and fimp with Gamma */

    cs_volume_mass_injection_get_arrays(f_eps,
                                        &n_elts,
                                        &elt_ids,
                                        &mst_type,
                                        &mst_val,
                                        &mst_val_p);
    cs_mass_source_terms(1, /* iterns*/
                         1, /* dim */
                         n_elts,
                         elt_ids,
                         mst_type,
                         cell_f_vol,
                         cvara_ep,
                         mst_val,
                         mst_val_p,
                         rhs,
                         fimp,
                         gapinj);

  }

  /* Unsteady term
   * ------------- */

  if (eqp->istat == 1) {
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      fimp[c_id] += (crom[c_id] / dt[c_id]) * cell_f_vol[c_id];
    });
  }

  /* Production (rho * Ce1 * epsilon / k * P)
   *    Dissipation (rho*Ce2.epsilon/k*epsilon)
   * ------------------------------------------ */

  cs_real_t thetap = (st_prv_id > -1) ? thetv : 1.;
  cs_field_t *f_pe = cs_field_try("algo:epsilon_production");
  cs_field_t *f_de = cs_field_try("algo:epsilon_dissipation");

  cs_real_t *cpro_pe = (f_pe != nullptr) ? f_pe->val : nullptr;
  cs_real_t *cpro_de = (f_de != nullptr) ? f_de->val : nullptr;

  /* EBRSM */
  if (cs_glob_turb_model->model == CS_TURB_RIJ_EPSILON_EBRSM) {

    const cs_real_t xa1 = cs_turb_xa1;

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      /* Half-traces */
      const cs_real_t k_prod = 0.5 * cs_math_6_trace(prod[c_id]);
      const cs_real_t tke = 0.5 * cs_math_6_trace(cvara_rij[c_id]);

      /* Calculation of the Durbin time scale */
      const cs_real_t xttke = tke / cvara_ep[c_id];
      const cs_real_t xttkmg
        = xct*sqrt(viscl[c_id] / crom[c_id] / cvara_ep[c_id]);
      const cs_real_t xttdrb = cs::max(xttke, xttkmg);

      const cs_real_t prdeps = k_prod / cvara_ep[c_id];
      const cs_real_t alpha3 = cs_math_pow3(cvar_al[c_id]);
      const cs_real_t crom_vol = crom[c_id] * cell_f_vol[c_id];

      /* Production (explicit) */
      /* Compute of C_eps_1' */
      w1[c_id] =   crom_vol * ce1
                 * (1.+xa1*(1-alpha3)*prdeps) * k_prod / xttdrb;

      /* If Pk < 0, implicit it */
      if (w1[c_id] < 0.)
        fimp[c_id] -= w1[c_id] / cvara_ep[c_id];

      /* Dissipation (implicit) */
      rhs[c_id] -= crom_vol * ceps2 * cvara_ep[c_id] / xttdrb;
      fimp[c_id] += ceps2 * crom_vol * thetap / xttdrb;
    });

  }

  else if (cs_glob_turb_model->model == CS_TURB_RIJ_EPSILON_BFH) {
    const cs_real_t xa1 = cs_turb_xa1;
    const int eps_time_mean = cs_glob_turb_rans_model->bfh_eps_time_mean;
    const int ceps2_low_re = cs_glob_turb_rans_model->bfh_ceps2_low_re;
    const cs_real_t eps_n
      = cs::max(cs_glob_turb_rans_model->bfh_tred_n, cs_math_epzero);

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {

      const cs_lnum_t ind = solid_stride*c_id;
      if (c_is_solid[ind])
        return;  /* return from lambda function == continue in loop */

      /* Half-traces */
      const cs_real_t k_prod = 0.5 * cs_math_6_trace(prod[c_id]);
      const cs_real_t tke = 0.5 * cs_math_6_trace(cvara_rij[c_id]);

      /* Time scale: Durbin maximum, or power mean of the same two scales */
      const cs_real_t xttke = tke / cvara_ep[c_id];
      const cs_real_t xttkmg
        = xct*sqrt(viscl[c_id] / crom[c_id] / cvara_ep[c_id]);
      const cs_real_t xttdrb
        = (eps_time_mean != 0)
        ? pow(pow(xttke, eps_n) + pow(xttkmg, eps_n), 1. / eps_n)
        : cs::max(xttke, xttkmg);

      /* Definition of Re_t of Lai and So 1990 */
      const cs_real_t ret_c = tke * tke / (cvara_ep[c_id] * viscl[c_id] / crom[c_id]);

      // Moore and Moore
      const cs_real_t f_e = 1.0 - exp(- 0.0138 * pow(ret_c, 0.75));
      const cs_real_t prdeps = k_prod / cvara_ep[c_id];

      /* Production (explicit) */
      const cs_real_t cromo_vol = crom[c_id] * cell_f_vol[c_id];
      const cs_real_t _ce1 =   ce1
                             * cs::min(cs::max(1.0 + xa1 * (1.0 - f_e)
                                                     * prdeps, 0.0), 3.0);

      const cs_real_t _rhs = cromo_vol * _ce1 / xttdrb * k_prod;

      if (cpro_pe != nullptr)
        cpro_pe[c_id] = _ce1 / xttdrb * k_prod;

      fimp[c_id] += cs::max(-_rhs / cvara_ep[c_id], 0.0);
      w1[c_id] = _rhs;

      /* Dissipation (implicit, in the source step if active), with the
         low-Reynolds-number reduction of C_eps2 towards the final
         period of decay if requested */
      cs_real_t _ce2 = ceps2;
      if (ceps2_low_re == 1)
        _ce2 *= 1. - 0.3 * exp(- ret_c * ret_c);
      else if (ceps2_low_re == 2)
        _ce2 *= 1. - 2. / 9. * exp(- cs_math_pow2(ret_c / 6.));

      const cs_real_t crom_vol = crom[c_id] * cell_f_vol[c_id];
      if (cpro_de != nullptr)
        cpro_de[c_id] = -_ce2 / xttdrb * cvara_ep[c_id];

      if (is_source_step)
        rhs[c_id] += crom_vol * eps_inc[c_id];
      else {
        rhs[c_id]  -= crom_vol * _ce2 * cvara_ep[c_id] / xttdrb;
        fimp[c_id] += _ce2 * crom_vol / xttdrb;
      }
    });

  }
  /* SSG and LRR */
  else {

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {

      const cs_lnum_t ind = solid_stride*c_id;
      if (c_is_solid[ind])
        return;  /* return from lambda function == continue in loop */

      /* Half-traces */
      const cs_real_t k_prod = 0.5 * cs_math_6_trace(prod[c_id]);
      const cs_real_t tke = 0.5 * cs_math_6_trace(cvara_rij[c_id]);
      const cs_real_t xttke = tke / cvara_ep[c_id];

      /* Production (explicit, a part might be implicit) */
      const cs_real_t crom_vol = crom[c_id] * cell_f_vol[c_id];
      w1[c_id] = crom_vol * ce1 / xttke * k_prod;
      /* If Pk < 0, implicit it */
      if (w1[c_id] < 0.)
        fimp[c_id] -= w1[c_id] / cvara_ep[c_id];

      /* Dissipation (implicit, in the source step if active) */
      if (is_source_step)
        rhs[c_id] += crom_vol * eps_inc[c_id];
      else {
        rhs[c_id]  -= crom_vol * ceps2 * cs_math_pow2(cvara_ep[c_id]) / tke;
        fimp[c_id] += ceps2 * crom_vol / xttke * thetap;
      }
    });

  }

  /* Extrapolation of source terms (2nd order in time) */
  if (st_prv_id > -1) {
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      c_st_prv[c_id] += w1[c_id];
    });
  }
  else {
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      rhs[c_id] += w1[c_id];
    });
  }

  ctx.wait();

  /* Buoyancy term
   * ------------- */

  /* FIXME use beta ... WARNING */
  /* In the source step if active */
  if (cs_glob_turb_rans_model->has_buoyant_term == 1 && !is_source_step) {

    /* Extrapolation of source terms (2nd order in time) */
    if (st_prv_id > -1)
      _gravity_st_epsilon(phase_id, up_rhop, cell_f_vol, grav, fimp, c_st_prv);

    else
      _gravity_st_epsilon(phase_id, up_rhop, cell_f_vol, grav, fimp, rhs);

  }

  /* Diffusion term (Daly Harlow: generalized gradient hypothesis method)
   * -------------------------------------------------------------------- */

  cs_array<cs_real_t> weighb(n_b_faces, cs_alloc_mode);
  cs_array_2d<cs_real_t> weighf(n_i_faces, 2, cs_alloc_mode);
  cs_array_2d<cs_real_t> viscce(n_cells_ext, 6, cs_alloc_mode);

  /* Symmetric tensor diffusivity (GGDH) */
  if (eqp->idften & CS_ANISOTROPIC_DIFFUSION) {

    const cs_field_t *f_a_t_visc
      = cs_field("anisotropic_turbulent_viscosity");
    const cs_real_6_t *visten = (const cs_real_6_t *)f_a_t_visc->val;

    const cs_real_t dsigmae = 1.0 / sigmae;

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      for (cs_lnum_t i = 0; i < 3; i++)
        viscce(c_id, i) = visten[c_id][i] * dsigmae + viscl[c_id];
      for (cs_lnum_t i = 3; i < 6; i++)
        viscce(c_id, i) = visten[c_id][i] * dsigmae;
    });
    ctx.wait();

    cs_face_anisotropic_viscosity_scalar(m,
                                         fvq,
                                         viscce.data<cs_real_6_t>(),
                                         eqp->verbosity,
                                         weighf.data<cs_real_2_t>(),
                                         weighb,
                                         viscf,
                                         viscb);

  }

  /* Scalar diffusivity */
  else {

    if (eqp->idifft == 1) {
      const cs_real_t dsigmae = 1.0 / sigmae;

      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        w1[c_id] = viscl[c_id] + visct[c_id] * dsigmae;
      });
      ctx.wait();
    }
    else {
      w1.copy_data(ctx, viscl, n_cells);
      ctx.wait();
    }

    cs_face_viscosity(m,
                      fvq,
                      eqp->imvisf,
                      w1,
                      viscf,
                      viscb);
  }

  /* Solving
   * ------- */

  if (st_prv_id > -1) {
    const cs_real_t thetp1 = 1.+thets;
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      rhs[c_id] += thetp1*c_st_prv[c_id];
    });
    ctx.wait();
  }

  /* Godunov-type projection: prod holds the production rebuilt from the
     projected Reynolds stresses, so that epsilon keeps its standard
     production and convection terms */

  cs_solid_zone_set_zero_on_cells(1, rhs);

  /* Get boundary conditions coefficients */

  cs_field_bc_coeffs_t *bc_coeffs_eps = f_eps->bc_coeffs;

  cs_equation_param_t eqp_loc = *eqp;

  eqp_loc.istat  = -1;
  eqp_loc.icoupl = -1;
  eqp_loc.idifft = -1;
  eqp_loc.iwgrec = 0;     /* Warning, may be overwritten if a field */
  eqp_loc.theta = thetv;
  eqp_loc.blend_st = 0;   /* Warning, may be overwritten if a field */

  cs_array<cs_real_t> dpvar(n_cells_ext, cs_alloc_mode);

  cs_equation_iterative_solve_scalar(cs_glob_time_step_options->idtvar,
                                     1,   /* init */
                                     f_eps->id,
                                     nullptr,
                                     0,   /* iescap */
                                     0,   /* imucpp */
                                     -1,  /* normp  */
                                     &eqp_loc,
                                     cvara_ep,
                                     cvara_ep,
                                     bc_coeffs_eps,
                                     imasfl,
                                     bmasfl,
                                     viscf,
                                     viscb,
                                     viscf,
                                     viscb,
                                     viscce.data<cs_real_6_t>(),
                                     weighf.data<cs_real_2_t>(),
                                     weighb,
                                     nullptr, /* icvfli */
                                     fimp,
                                     rhs,
                                     cvar_ep,
                                     dpvar,
                                     nullptr,
                                     nullptr);

  /* Free memory */

  CS_FREE(c_is_solid_zone_flag);
}

/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*=============================================================================
 * Public function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*! \brief Solve the \f$ R_{ij} - \epsilon \f$ for incompressible flows or
 *         slightly compressible flows for one time step.
 *
 * Please refer to the
 * <a href="../../theory.pdf#rijeps"><b>\f$ R_{ij} - \epsilon \f$ model</b></a>
 * section of the theory guide for more informations, as well as the
 * <a href="../../theory.pdf#turrij"><b>turrij</b></a> section.
 *
 * \param[in]     phase_id     turbulent phase id (-1 for single phase flow)
 !*/
/*-----------------------------------------------------------------------------*/

void
cs_turbulence_rij(int phase_id)
{
  const cs_mesh_t *m = cs_glob_mesh;
  const cs_mesh_quantities_t *fvq = cs_glob_mesh_quantities;

  const cs_turb_model_t *turb_model = cs_glob_turb_model;
  const cs_turb_rans_model_t *turb_rans_model = cs_glob_turb_rans_model;
  const int rij_scheme = cs_glob_turb_rans_model->rij_discretization_scheme;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_b_faces = m->n_b_faces;
  const cs_lnum_t n_i_faces = m->n_i_faces;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;

  cs_dispatch_context ctx;
  std::chrono::high_resolution_clock::time_point t_start;
  if (cs_glob_timer_kernels_flag > 0)
    t_start = std::chrono::high_resolution_clock::now();

  const cs_real_t *grav = cs_glob_physical_constants->gravity;

  const cs_real_t *cell_f_vol = fvq->cell_vol;

  cs_field_t *f_rij = CS_F_(rij);
  cs_field_t *f_eps = CS_F_(eps);
  cs_field_t *f_alpbl = CS_F_(alp_bl);
  cs_field_t *f_vel = CS_F_(vel);
  cs_field_t *f_rho = CS_F_(rho);

  if (phase_id >= 0) {
    f_rij = CS_FI_(rij, phase_id);
    f_eps = CS_FI_(eps, phase_id);
    f_alpbl = CS_FI_(alp_bl, phase_id);
    f_vel = CS_FI_(vel, phase_id);
    f_rho = CS_FI_(rho, phase_id);
  }

  cs_real_6_t *cvar_rij = (cs_real_6_t *)f_rij->val;

  const cs_real_t *dt = CS_F_(dt)->val;
  const cs_real_t *crom = f_rho->val;
  const cs_real_6_t *cvara_rij = (const cs_real_6_t *)f_rij->val_pre;

  const int t2v[3][3] = _T2V;
  const int iv2t[6] = _IV2T;
  const int jv2t[6] = _JV2T;
  const cs_real_t m_deltaij[3][3] = {{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}};
  const cs_real_t st_deltaij[6] = {1, 1, 1, 0, 0, 0};

  cs_array_2d<cs_real_t> rhs(n_cells_ext, 6, cs_alloc_mode);
  cs_array_3d<cs_real_t> fimp( n_cells_ext, 6, 6, cs_alloc_mode);

  /* Source terms for Rij
   * -------------------- */
  ctx.parallel_for(n_cells_ext, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
    for (int ij = 0; ij < 6; ij++) {
      rhs(c_id, ij) = 0.;
      for (int kl = 0; kl < 6; kl++) {
        fimp(c_id, ij, kl) = 0.;
      }
    }
  });
  ctx.wait();

  int t_st_id = cs_timer_stats_id_by_name("user_source_terms");
  int t_top_id = cs_timer_stats_switch(t_st_id);

  cs_user_source_terms(cs_glob_domain,
                       f_rij->id,
                       rhs,
                       fimp);

  cs_timer_stats_switch(t_top_id);

  /* Time extrapolation ? */
  cs_real_6_t *c_st_prv = nullptr;
  int st_prv_id = f_rij->get_key_int("source_term_prev_id");
  if (st_prv_id > -1)
    c_st_prv = (cs_real_6_t *)cs_field(st_prv_id)->val;

  cs_equation_param_t *eqp
    = cs_field_get_equation_param(f_rij);

  const cs_time_step_t *time_step = cs_glob_time_step;
  const cs_time_scheme_t *time_scheme = cs_glob_time_scheme;

  const cs_real_t thets = time_scheme->thetst;
  const cs_real_t thetv = eqp->theta;

  if (c_st_prv != nullptr) {

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        const cs_real_t tuexpr = c_st_prv[c_id][ij];
        /* For continuation and the next time step */
        c_st_prv[c_id][ij] = rhs(c_id, ij);

        rhs(c_id, ij) = -thets*tuexpr;
        /* Right hand side of the previous time step
         * We suppose -fimp > 0: we implicit
         * the user source term (the rest) */
        for (cs_lnum_t kl = 0; kl < 6; kl++) {
          rhs(c_id, ij) += fimp(c_id, ij, kl) * cvara_rij[c_id][kl];
          /* Diagonal */
          fimp(c_id, ij, kl) *= -thetv;
        }
      }
    });

  }
  else {

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        for (cs_lnum_t kl = 0; kl < 6; kl++) {
          rhs(c_id, ij) += fimp(c_id, ij, kl) * cvara_rij[c_id][kl];
          // Read Norddine Ferrand Benhamadouche 2022 to know
          // which part can be implicit. We take what is given by the user
          // without check.
          fimp(c_id, ij, kl) = -fimp(c_id, ij, kl);
        }
      }
    });

  }

  const int kimasf = cs_field_key_id("inner_mass_flux_id");
  const int kbmasf = cs_field_key_id("boundary_mass_flux_id");
  const int iflmas =  f_vel->get_key_int(kimasf);
  const int iflmab =  f_vel->get_key_int(kbmasf);

  const cs_real_t *imasfl = cs_field(iflmas)->val;
  const cs_real_t *bmasfl = cs_field(iflmab)->val;

  const cs_real_t ro0 = cs_glob_fluid_properties->ro0;
  const cs_real_t viscl0 = cs_glob_fluid_properties->viscl0;

  if (eqp->verbosity >= 1) {
    const char *f_label = cs_field_get_label(f_rij);
    switch(turb_model->model) {
      case CS_TURB_RIJ_EPSILON_LRR:
        bft_printf(" ** Solving Rij-EPSILON LRR %s\n"
                   "    -----------------------\n", f_label);
        break;
    case CS_TURB_RIJ_EPSILON_SSG:
      bft_printf(" ** Solving Rij-EPSILON SSG %s\n"
                 "    -----------------------\n", f_label);
        break;
    case CS_TURB_RIJ_EPSILON_BFH:
      bft_printf(" ** Solving Rij-EPSILON BFH %s\n"
                 "    -----------------------\n", f_label);
        break;
    case CS_TURB_RIJ_EPSILON_EBRSM:
      bft_printf(" ** Solving Rij-EPSILON EBRSM %s\n"
                 "    -------------------------\n", f_label);
      break;
    case CS_TURB_RIJ_OMEGA:
      bft_printf(" ** Solving Rij-OMEGA (Wilcox 2006) %s\n"
                 "    --------------------------------\n", f_label);
      break;
    default:
      assert(0);
    }
  }

  /* Allocate or map temporary arrays for the turbulence resolution,
     depending on user options */

  cs_array_2d<cs_real_t> up_rhop;

  cs_array_2d<cs_real_t> prod;
  {
    cs_field_t *f_rij_p = cs_field_try("algo:rij_production");
    if (f_rij_p != nullptr) {
      assert(f_rij_p->dim == 6);
      prod = cs_array_2d<cs_real_t>(f_rij_p->val, n_cells_ext, 6);
    }
    else {
      prod = cs_array_2d<cs_real_t>(n_cells_ext, 6, cs_alloc_mode);
    }
  }

  cs_array<cs_real_t> viscf(n_i_faces, cs_alloc_mode);
  cs_array<cs_real_t> viscb(n_b_faces, cs_alloc_mode);

  cs_array_3d<cs_real_t> gradv;
  {
    cs_field_t *f_vg = cs_field_try("algo:velocity_gradient");

    if (f_vel->grad != nullptr)
      gradv = cs_array_3d<cs_real_t>(f_vel->grad, n_cells_ext, 3, 3);
    else if (f_vg != nullptr) {
      assert(f_vg->dim == 9);
      gradv = cs_array_3d<cs_real_t>(f_vg->val, n_cells_ext, 3, 3);
    }
    else {
      gradv = cs_array_3d<cs_real_t>(n_cells_ext, 3, 3, cs_alloc_mode);
    }
  }

  /* Advanced initialization for EBRSM
   * -------------------------------- */

  /* Automatic reinitialization at the end of the first iteration:
   * wall distance y^+ is computed with -C log(1-alpha), where C=CL*Ceta*L*kappa,
   * then y so we have an idea of the wall distance in complex geometries.
   * Then U is initialized with a Reichard layer,
   * Epsilon by 1/(kappa y), clipped next to the wall at its value for y^+=15
   * k is given by a blending between eps/(2 nu)*y^2 and utau/sqrt(Cmu).
   * The blending function is chosen so that the asymptotic behavior
   * and give the correct peak of k. */

  /* TODO FIXME Are the BCs uncompatible ? */
  if (   time_step->nt_cur == 1
      && turb_rans_model->reinit_turb == 1
      && turb_model->model == CS_TURB_RIJ_EPSILON_EBRSM) {
    cs_real_t *cvar_al = f_alpbl->val;
    cs_real_3_t *vel = (cs_real_3_t *)f_vel->val;

    const cs_real_t uref = cs_glob_turb_ref_values->uref;
    const cs_real_t utaurf = 0.05 * uref;
    const cs_real_t nu0 = viscl0 / ro0;
    const cs_real_t xkappa = cs_turb_xkappa;
    cs_real_t *cvar_ep = f_eps->val;

    cs_array_2d<cs_real_t> grad(n_cells_ext, 3, cs_alloc_mode);

    /* Compute the gradient of Alpha */
    cs_field_gradient_scalar(f_alpbl,
                             false,  /* use_previous_t */
                             1,      /* inc */
                             grad.data<cs_real_3_t>());

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {

      /* Velocity magnitude */
      cs_real_t xunorm = cs_math_3_norm(vel[c_id]);

      /* y+ is bounded by 400, because in the Reichard profile,
       * it corresponds to saturation (u>uref) */
      cvar_al[c_id] = cs::max(cs_math_fmin(cvar_al[c_id], (1.-exp(-8.))),
                              0.);
      /* Magnitude and unit vector of the Alpha gradient */
      cs_real_t xnal[3];
      cs_real_t xnoral = cs_math_3_norm(grad.sub_array(c_id));
      if (xnoral <= cs_math_epzero / cbrt(cell_f_vol[c_id])) {
        for (int i = 0; i < 3; i++)
          xnal[i] = 0.;
      }
      else {
        for (int i = 0; i < 3; i++)
          xnal[i] = grad(c_id, i)/xnoral;
      }

      const cs_real_t alpha3 = cs_math_pow3(cvar_al[c_id]);

      /* Compute YA, therefore alpha is given by 1-exp(-YA/(50 nu/utau))
       * NB: y^+ = 50 give the best compromise */
      const cs_real_t ya = -log(1.-cvar_al[c_id]) * 50 * nu0 / utaurf;
      const cs_real_t ypa = ya / (nu0 / utaurf);
      /* Velocity magnitude is imposed (limited only), the direction is
       * conserved */
      cs_real_t limiter = 1.0;
      if (xunorm > 1.e-12 * uref)
        limiter = cs::min(   utaurf / xunorm
                          * (  2.5 * log(1.+0.4*ypa)
                             + 7.80*(  1. - exp(-ypa/11.0)
                                          - (ypa/11.)*exp(-0.33*ypa))),
                          1.0);

      for (cs_lnum_t i = 0; i < 3; i++)
        vel[c_id][i] = limiter * vel[c_id][i];

      const cs_real_t ut2 = 0.050 * uref;
      cvar_ep[c_id] =   cs_math_pow3(utaurf)
                      * cs::min(1. / (xkappa * 15.0 * nu0 / utaurf),
                                1. / (xkappa * ya));
      const cs_real_t tke =     cvar_ep[c_id] * 0.5 / nu0*cs_math_pow2(ya)
                              * cs_math_pow2(exp(-ypa/25.))
                            +   cs_math_pow2(ut2) / 0.3
                              * cs_math_pow2((1.-exp(-ypa/25.)));

      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cs_lnum_t i = iv2t[ij];
        cs_lnum_t j = jv2t[ij];
        cvar_rij[c_id][ij] =      alpha3  * 2./3 * tke * st_deltaij[ij]
                            + (1.-alpha3)*(st_deltaij[ij] - xnal[i]*xnal[j])*tke;
      }

    }); /* End of loop on cells */

    ctx.wait();

    cs_field_current_to_previous(f_vel);
    cs_field_current_to_previous(f_rij);
  }

  /* Same advanced re-initialization for BFH, which has no elliptic blending
   * field: the blending alpha = 1 - exp(-y+/50) assumed above is evaluated
   * directly from the wall distance, and the wall-normal direction from its
   * gradient. Without it, the start from a uniform velocity and an isotropic
   * R up to the wall gives a wall value eps = 2 nu k / y^2 several orders of
   * magnitude too large, which destroys k in the buffer layer within a few
   * time steps (cells then pinned at the clipping floor). */

  if (   time_step->nt_cur == 1
      && turb_rans_model->reinit_turb == 1
      && turb_model->model == CS_TURB_RIJ_EPSILON_BFH) {

    const cs_field_t *f_wd = cs_field("wall_distance");
    const cs_real_t *w_dist = f_wd->val;
    cs_real_3_t *vel = (cs_real_3_t *)f_vel->val;
    cs_real_t *cvar_ep = f_eps->val;

    const cs_real_t uref = cs_glob_turb_ref_values->uref;
    const cs_real_t utaurf = 0.05 * uref;
    const cs_real_t nu0 = viscl0 / ro0;
    const cs_real_t xkappa = cs_turb_xkappa;

    cs_array_2d<cs_real_t> grad_wd(n_cells_ext, 3, cs_alloc_mode);
    cs_array<cs_real_t> k_ratio(n_cells_ext, cs_alloc_mode);

    cs_field_gradient_scalar(f_wd,
                             false,  /* use_previous_t */
                             1,      /* inc */
                             grad_wd.data<cs_real_3_t>());

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {

      const cs_real_t xunorm = cs_math_3_norm(vel[c_id]);

      /* y+ bounded by 400 (saturation of the Reichard profile), as the
         alpha <= 1 - exp(-8) bound does for EBRSM */
      const cs_real_t ya
        = cs::min(cs::max(w_dist[c_id], 0.), 400. * nu0 / utaurf);
      const cs_real_t ypa = ya / (nu0 / utaurf);
      const cs_real_t alpha3 = cs_math_pow3(1. - exp(-ypa / 50.));

      cs_real_t xnal[3] = {0., 0., 0.};
      const cs_real_t xnoral = cs_math_3_norm(grad_wd.sub_array(c_id));
      if (xnoral > cs_math_epzero / cbrt(cell_f_vol[c_id])) {
        for (int i = 0; i < 3; i++)
          xnal[i] = grad_wd(c_id, i) / xnoral;
      }

      cs_real_t limiter = 1.0;
      if (xunorm > 1.e-12 * uref)
        limiter = cs::min(   utaurf / xunorm
                          * (  2.5 * log(1. + 0.4 * ypa)
                             + 7.80 * (  1. - exp(-ypa / 11.0)
                                       - (ypa / 11.) * exp(-0.33 * ypa))),
                          1.0);

      for (cs_lnum_t i = 0; i < 3; i++)
        vel[c_id][i] = limiter * vel[c_id][i];

      const cs_real_t ut2 = 0.050 * uref;
      cvar_ep[c_id] =   cs_math_pow3(utaurf)
                      * cs::min(1. / (xkappa * 15.0 * nu0 / utaurf),
                                1. / (xkappa * cs::max(ya, cs_math_epzero)));
      const cs_real_t tke =     cvar_ep[c_id] * 0.5 / nu0 * cs_math_pow2(ya)
                              * cs_math_pow2(exp(-ypa / 25.))
                            +   cs_math_pow2(ut2) / 0.3
                              * cs_math_pow2((1. - exp(-ypa / 25.)));

      const cs_real_t tke_prev = 0.5 * cs_math_6_trace(cvar_rij[c_id]);
      k_ratio[c_id] = tke / cs::max(tke_prev, cs_math_epzero * tke);

      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cs_lnum_t i = iv2t[ij];
        cs_lnum_t j = jv2t[ij];
        cvar_rij[c_id][ij] =        alpha3  * 2./3 * tke * st_deltaij[ij]
                            + (1. - alpha3) * (st_deltaij[ij] - xnal[i]*xnal[j])
                                            * tke;
      }

    }); /* End of loop on cells */

    ctx.wait();

    /* The wall Dirichlet value of eps (2 nu k_I' / d^2, see
       cs_boundary_conditions_set_coeffs_turb) was computed at the beginning
       of the time step, i.e. from the k preceding this re-initialization.
       For a Dirichlet condition both a = eps_w and af = -h_int eps_w are
       proportional to eps_w: rescale them with the re-initialized k, so that
       the first resolution of eps is not driven by the initial k. */
    {
      const cs_mesh_t *m_r = cs_glob_mesh;
      const cs_lnum_t *b_face_cells = m_r->b_face_cells;
      const int *bc_type = cs_glob_bc_type;
      cs_real_t *coefa_ep = f_eps->bc_coeffs->a;
      cs_real_t *cofaf_ep = f_eps->bc_coeffs->af;

      ctx.parallel_for(m_r->n_b_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t f_id) {
        if (   bc_type[f_id] == CS_SMOOTHWALL
            || bc_type[f_id] == CS_ROUGHWALL) {
          const cs_real_t ratio = k_ratio[b_face_cells[f_id]];
          coefa_ep[f_id] *= ratio;
          cofaf_ep[f_id] *= ratio;
        }
      });
      ctx.wait();
    }

    cs_field_current_to_previous(f_vel);
    cs_field_current_to_previous(f_rij);
    cs_field_current_to_previous(f_eps);
  }

  /* Compute the velocity gradient */

  if (f_vel->grad == nullptr) {
    cs_field_gradient_vector(f_vel, true, 1, gradv.data<cs_real_33_t>());
    if (   cs_glob_turb_model->model == CS_TURB_RIJ_EPSILON_BFH
        && cs_glob_turb_rans_model->bfh_wall_grad == 1)
      cs_atmo_wall_gradient_correct(0, 3, gradv.data<cs_real_t>());
    /* Godunov-type projection: the gradient of the other terms (rapid
       pressure-strain D_ij, ...) is that of the log-law reconstruction,
       as the production (proj_wb_gradient) */
    cs_turbulence_rij_projection_wb_gradient(f_vel, 3, f_vel->val_pre,
                                             gradv.data<cs_real_t>());
  }

  /* Compute the production term for Rij
   * ----------------------------------- */

  if (   rij_scheme != CS_RIJ_SCHEME_GODUNOV
      && rij_scheme != CS_RIJ_SCHEME_GODUNOV_PROJECTION) {

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {

      /* Pij = - (Rik dUj/dXk + dUi/dXk Rkj)
       * Pij is stored as (P11, P22, P33, P12, P23, P13) */
      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cs_lnum_t i = iv2t[ij];
        cs_lnum_t j = jv2t[ij];

        prod(c_id, ij) = - (  cvara_rij[c_id][t2v[i][0]] * gradv(c_id, j, 0)
                            + cvara_rij[c_id][t2v[i][1]] * gradv(c_id, j, 1)
                            + cvara_rij[c_id][t2v[i][2]] * gradv(c_id, j, 2)
                            + gradv(c_id, i, 0) * cvara_rij[c_id][t2v[0][j]]
                            + gradv(c_id, i, 1) * cvara_rij[c_id][t2v[1][j]]
                            + gradv(c_id, i, 2) * cvara_rij[c_id][t2v[2][j]]);
      }

    });
    ctx.wait();
  }

  /* Godunov-type projection: exact production of the projection, sum
     over the faces of the waves of their Riemann problems,
       -(1/|K|) sum_f |f| sum_w (Rbar_w n) (x) du_w + du_w (x) (Rbar_w n),
     plus the in-cell term of the second-order reconstruction (computed by
     cs_turbulence_rij_projection). It is used through prod as with the
     other schemes (Rij and epsilon or tau equations), the Rij equation
     keeping its standard convection; realizability is left to the exact
     source step. proj_exact_production = 0 rebuilds it from the
     increment to the projected Reynolds stresses minus the upwind
     material convection. */

  else if (   rij_scheme == CS_RIJ_SCHEME_GODUNOV_PROJECTION
           && cs_glob_turb_rans_model->proj_exact_production == 1) {

    const cs_real_6_t *p_ex = (const cs_real_6_t *)
      cs_field_by_name("algo:proj_rij_production")->val;
    cs_real_6_t *_prod = prod.data<cs_real_6_t>();
    cs_array_real_fill_zero(6*n_cells_ext, (cs_real_t *)_prod);
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      for (cs_lnum_t ij = 0; ij < 6; ij++)
        _prod[c_id][ij] = p_ex[c_id][ij];
    });
    ctx.wait();
  }

  /* Godunov-type projection, previous form: the production is rebuilt from
     the increment from the beginning of the time step to the projected
     Reynolds stresses, minus the material convection by the mass flux
     (first-order upwind, as the frozen advection of the projection) */

  else if (rij_scheme == CS_RIJ_SCHEME_GODUNOV_PROJECTION) {

    const cs_real_6_t *p_rij
      = (const cs_real_6_t *)cs_field_by_name("algo:proj_rij")->val;

    cs_real_6_t *_prod = prod.data<cs_real_6_t>();
    cs_array_real_fill_zero(6*n_cells_ext, (cs_real_t *)_prod);

    /* Material convection rho V dR/dt (upwind), accumulated in _prod */
    {
      const cs_lnum_2_t *i_face_cells = m->i_face_cells;
      const cs_lnum_t *b_face_cells = m->b_face_cells;
      const cs_real_6_t *coefa_r = (const cs_real_6_t *)f_rij->bc_coeffs->a;
      const cs_real_66_t *coefb_r
        = (const cs_real_66_t *)f_rij->bc_coeffs->b;

      for (cs_lnum_t f_id = 0; f_id < n_i_faces; f_id++) {
        const cs_lnum_t i = i_face_cells[f_id][0];
        const cs_lnum_t j = i_face_cells[f_id][1];
        const cs_real_t q = imasfl[f_id];
        for (cs_lnum_t ij = 0; ij < 6; ij++) {
          const cs_real_t d = cvara_rij[j][ij] - cvara_rij[i][ij];
          if (q > 0. && j < n_cells)       /* from i into j */
            _prod[j][ij] -= q*d;
          else if (q < 0. && i < n_cells)  /* from j into i */
            _prod[i][ij] -= q*d;
        }
      }
      for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {
        const cs_real_t q = bmasfl[f_id];
        if (!(q < 0.))
          continue;
        const cs_lnum_t c_id = b_face_cells[f_id];
        for (cs_lnum_t ij = 0; ij < 6; ij++) {
          cs_real_t r_b = coefa_r[f_id][ij];
          for (cs_lnum_t kl = 0; kl < 6; kl++)
            r_b += coefb_r[f_id][ij][kl]*cvara_rij[c_id][kl];
          _prod[c_id][ij] -= q*(r_b - cvara_rij[c_id][ij]);
        }
      }
    }

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      const cs_real_t rv = crom[c_id]*cell_f_vol[c_id];
      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        const cs_real_t inc = p_rij[c_id][ij] - cvara_rij[c_id][ij];
        /* production = increment / dt - material convection */
        _prod[c_id][ij] = inc/dt[c_id] - _prod[c_id][ij]/rv;
      }
    });
    ctx.wait();
  }

  /* GODUNOV scheme: exact Riemann solver.
   *
   * Both the convective term (added to rhs at the end of this block)
   * and the "displaced" interfacial production term (overwriting prod,
   * replacing the standard gradient-based formula above) are built
   * from the SAME precomputed Riemann interface state (fields
   * "i_velocity"/"i_reynolds_stress"/"b_velocity"/"b_reynolds_stress",
   * filled once per time step by
   * cs_turbulence_rij_godunov_interface_states, called from
   * cs_solve_all.cpp before cs_solve_navier_stokes()). The Riemann
   * problem itself is NOT recomputed here -- only read -- so that this
   * equation's production/convection and the momentum equation's
   * div(R) term (cs_solve_navier_stokes.cpp, _div_rij) are guaranteed
   * to use the same discrete interface value.
   *
   * GODUNOV scheme notes (mandatory companion change, a few dozen lines below,
   * where eqp_loc is built for the tensor equation solve): iconv MUST
   * be set to 0, or the standard convective operator will be
   * assembled a second time on top of the explicit contribution added
   * to rhs here.
   */
  else {

    cs_array_real_fill_zero(6 * n_cells_ext, (cs_real_t *)prod.data<cs_real_6_t>());

    cs_real_6_t *divru;
    CS_MALLOC(divru, n_cells_ext, cs_real_6_t);
    cs_array_real_fill_zero(6 * n_cells_ext, (cs_real_t *)divru);

    /* Read the Riemann interface state precomputed once, before both
     * consumers, by cs_turbulence_rij_godunov_interface_states (see
     * cs_solve_all.cpp) -- NOT recomputed here. This guarantees
     * consistency between this equation's own convection/production
     * and the momentum equation's div(R) term, which reads the same
     * fields (see _div_rij / _rij_godunov_div_rij_flux in
     * cs_solve_navier_stokes.cpp). */
    const cs_real_3_t *c_vel = (const cs_real_3_t *)CS_F_(vel)->val;
    const cs_real_6_t *c_rij = (const cs_real_6_t *)CS_F_(rij)->val;

    const cs_real_3_t *i_vel_g =
      (const cs_real_3_t *) cs_field("i_velocity")->val;
    const cs_real_6_t *i_rij_g =
      (const cs_real_6_t *) cs_field("i_reynolds_stress")->val;
    const cs_real_3_t *b_vel_g =
      (const cs_real_3_t *) cs_field("b_velocity")->val;
    const cs_real_6_t *b_rij_g =
      (const cs_real_6_t *) cs_field("b_reynolds_stress")->val;

    const cs_lnum_2_t *restrict i_face_cells
      = (const cs_lnum_2_t *)m->i_face_cells;
    const cs_lnum_t *restrict b_face_cells
      = (const cs_lnum_t *)m->b_face_cells;
    const cs_real_3_t *restrict i_face_normal_g
      = (const cs_real_3_t *restrict)fvq->i_face_normal;
    const cs_real_3_t *restrict b_face_normal_g
      = (const cs_real_3_t *restrict)fvq->b_face_normal;

    const int has_disable_flag_g = fvq->has_disable_flag;
    int *c_disable_flag_g = fvq->c_disable_flag;

    cs_real_6_t *pij_g = prod.data<cs_real_6_t>();

    cs_dispatch_sum_type_t i_sum_type = ctx.get_parallel_for_i_faces_sum_type(m);
    cs_dispatch_sum_type_t b_sum_type = ctx.get_parallel_for_b_faces_sum_type(m);

    ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {

      const cs_lnum_t c_id_l = i_face_cells[face_id][0];
      const cs_lnum_t c_id_r = i_face_cells[face_id][1];

      cs_real_t dvol_l = 0;
      int ind = has_disable_flag_g * c_id_l;
      if (1 - (has_disable_flag_g * c_disable_flag_g[ind]) == 1)
        dvol_l = 1.0/cell_f_vol[c_id_l];

      cs_real_t dvol_r = 0;
      ind = has_disable_flag_g * c_id_r;
      if (1 - (has_disable_flag_g * c_disable_flag_g[ind]) == 1)
        dvol_r = 1.0/cell_f_vol[c_id_r];

      const cs_real_3_t &vel_face = i_vel_g[face_id];
      const cs_real_6_t &rij_face = i_rij_g[face_id];

      /* Interfacial ("displaced") production:
       * (u_f - u_c) x (Rf.S) + (Rf.S) x (u_f - u_c), S not normalized. */
      cs_real_3_t ris;
      cs_math_sym_33_3_product(rij_face, i_face_normal_g[face_id], ris);

      cs_real_6_t pflux_l, pflux_r;
      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cs_lnum_t i = iv2t[ij];
        cs_lnum_t j = jv2t[ij];
        pflux_l[ij] = - dvol_l * ( (vel_face[i] - c_vel[c_id_l][i]) * ris[j]
                                  + ris[i] * (vel_face[j] - c_vel[c_id_l][j]));
        pflux_r[ij] =   dvol_r * ( (vel_face[i] - c_vel[c_id_r][i]) * ris[j]
                                  + ris[i] * (vel_face[j] - c_vel[c_id_r][j]));
      }
      if (c_id_l < n_cells)
        cs_dispatch_sum<6>(pij_g[c_id_l], pflux_l, i_sum_type);
      if (c_id_r < n_cells)
        cs_dispatch_sum<6>(pij_g[c_id_r], pflux_r, i_sum_type);

      /* Convective correction (deferred-correction form, driven by the
       * actual physical mass flux imasfl, consistent with how any
       * other transported quantity is convected in code_saturne):
       * (R_f - R_c) x mass_flux. */
      cs_real_6_t cflux_l, cflux_r;
      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cflux_l[ij] =   (rij_face[ij] - c_rij[c_id_l][ij]) * imasfl[face_id];
        cflux_r[ij] = - (rij_face[ij] - c_rij[c_id_r][ij]) * imasfl[face_id];
      }
      if (c_id_l < n_cells)
        cs_dispatch_sum<6>(divru[c_id_l], cflux_l, i_sum_type);
      if (c_id_r < n_cells)
        cs_dispatch_sum<6>(divru[c_id_r], cflux_r, i_sum_type);
    });

    ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {

      const cs_lnum_t c_id_l = b_face_cells[face_id];

      cs_real_t dvol_l = 0;
      int ind = has_disable_flag_g * c_id_l;
      if (1 - (has_disable_flag_g * c_disable_flag_g[ind]) == 1)
        dvol_l = 1.0/cell_f_vol[c_id_l];

      const cs_real_3_t &vel_face = b_vel_g[face_id];
      const cs_real_6_t &rij_face = b_rij_g[face_id];

      cs_real_3_t ris;
      cs_math_sym_33_3_product(rij_face, b_face_normal_g[face_id], ris);

      cs_real_6_t pflux_l;
      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cs_lnum_t i = iv2t[ij];
        cs_lnum_t j = jv2t[ij];
        pflux_l[ij] = - dvol_l * ( (vel_face[i] - c_vel[c_id_l][i]) * ris[j]
                                  + ris[i] * (vel_face[j] - c_vel[c_id_l][j]));
      }
      if (c_id_l < n_cells)
        cs_dispatch_sum<6>(pij_g[c_id_l], pflux_l, b_sum_type);

      cs_real_6_t cflux_l;
      for (cs_lnum_t ij = 0; ij < 6; ij++)
        cflux_l[ij] = (rij_face[ij] - c_rij[c_id_l][ij]) * bmasfl[face_id];
      if (c_id_l < n_cells)
        cs_dispatch_sum<6>(divru[c_id_l], cflux_l, b_sum_type);
    });

    ctx.wait();

    /* rhs -= div(R⊗u) */
    cs_axpy(n_cells*6, -1, (cs_real_t *)divru, (cs_real_t *)rhs.data());

    CS_FREE(divru);
  }


  /* Compute the density gradient for buoyant terms
   * ---------------------------------------------- */

  if (turb_rans_model->has_buoyant_term == 1) {
    up_rhop = cs_array_2d<cs_real_t>(n_cells_ext, 3, cs_alloc_mode);
    _compute_up_rhop(phase_id, up_rhop.data<cs_real_3_t>());
  }

  /* Prepare to solve Rij, in a manner similar
     to that of cs_solve_equation_scalar.
   * ========================================= */

  /* Lagrangian source terms
   * ----------------------- */

  /* Second order is not taken into account  */

  if (   cs_glob_lagr_time_scheme->iilagr == CS_LAGR_TWOWAY_COUPLING
      && cs_glob_lagr_source_terms->has_twoway_dyn == 1) {
    const cs_real_6_t *lagr_st_rij
      = (const cs_real_6_t *)cs_field("lagr_st_rij")->val;

    cs_real_t *lag_st_i = cs_field("lagr_st_imp_velocity")->val;

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      cs_real_t st_i = cell_f_vol[c_id] * lag_st_i[c_id];
      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        rhs(c_id, ij) += cell_f_vol[c_id] * lagr_st_rij[c_id][ij];
        fimp(c_id, ij, ij) += cs::max(-st_i, 0.);
      }
    });
    ctx.wait();
  }

  /* Mass source terms
   *------------------ */

  if (eqp->n_volume_mass_injections > 0) {
    int *mst_type = nullptr;
    cs_lnum_t n_elts = 0;
    const cs_lnum_t *elt_ids = nullptr;
    cs_real_t *mst_val = nullptr, *mst_val_p = nullptr;

    cs_volume_mass_injection_get_arrays(f_rij,
                                        &n_elts,
                                        &elt_ids,
                                        &mst_type,
                                        &mst_val,
                                        &mst_val_p);

    /* If we extrapolate the source terms, we put Gamma Pinj in c_st_prv;
        Otherwise we put it directly in rhs */
    cs_real_6_t *gatinj = (st_prv_id > -1) ? c_st_prv : rhs.data<cs_real_6_t>();

    /* We increment rhs with -Gamma.var_prev. and rovsdr with Gamma */

    cs_mass_source_terms(1, /* iterns*/
                         6, /* dim */
                         n_elts,
                         elt_ids,
                         mst_type,
                         cell_f_vol,
                         (const cs_real_t*)cvara_rij,
                         mst_val,
                         mst_val_p,
                         rhs,
                         fimp,
                         (cs_real_t*)gatinj);
  }

  /* Unsteady term
   * ------------- */
  if (eqp->istat == 1) {
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      for (int ij = 0; ij < 6; ij++)
        fimp(c_id, ij, ij) += (crom[c_id]/dt[c_id])*cell_f_vol[c_id];
    });
    ctx.wait();
  }

  /* Terms specific to Rij-epsilon model
   * ----------------------------------- */

  cs_array<cs_real_t> weighb(n_b_faces, cs_alloc_mode);
  cs_array_2d<cs_real_t> weighf(n_i_faces, 2, cs_alloc_mode);
  cs_array_2d<cs_real_t> viscce(n_cells_ext, 6, cs_alloc_mode);

  if (turb_model->model == CS_TURB_RIJ_EPSILON_LRR) {
    _pre_solve_lrr(f_rij, phase_id,
                   gradv.data<cs_real_33_t>(),
                   prod.data<cs_real_6_t>(),
                   up_rhop.data<cs_real_3_t>(),
                   grav,
                   viscf,
                   viscb,
                   viscce.data<cs_real_6_t>(),
                   rhs.data<cs_real_6_t>(),
                   fimp.data<cs_real_66_t>(),
                   weighf.data<cs_real_2_t>(),
                   weighb);
  }
  else if (turb_model->model == CS_TURB_RIJ_EPSILON_BFH
      || turb_model->model == CS_TURB_LES_TAUSGS)
    _pre_solve_bfh(f_rij, phase_id,
                   gradv.data<cs_real_33_t>(),
                   prod.data<cs_real_6_t>(),
                   up_rhop.data<cs_real_3_t>(),
                   grav,
                   viscf,
                   viscb,
                   viscce.data<cs_real_6_t>(),
                   rhs.data<cs_real_6_t>(),
                   fimp.data<cs_real_66_t>(),
                   weighf.data<cs_real_2_t>(),
                   weighb);
  else if (turb_model->model == CS_TURB_RIJ_OMEGA)
    _pre_solve_rij_omega(f_rij, phase_id,
                         gradv.data<cs_real_33_t>(),
                         prod.data<cs_real_6_t>(),
                         up_rhop.data<cs_real_3_t>(),
                         grav,
                         viscf,
                         viscb,
                         viscce.data<cs_real_6_t>(),
                         rhs.data<cs_real_6_t>(),
                         fimp.data<cs_real_66_t>(),
                         weighf.data<cs_real_2_t>(),
                         weighb);
  else { /* if (   turb_model->model == CS_TURB_RIJ_EPSILON_SSG
                || turb_model->model == CS_TURB_RIJ_EPSILON_EBRSM) */
    _pre_solve_ssg(f_rij, phase_id,
                   gradv.data<cs_real_33_t>(),
                   prod.data<cs_real_6_t>(),
                   up_rhop.data<cs_real_3_t>(),
                   grav,
                   viscf,
                   viscb,
                   viscce.data<cs_real_6_t>(),
                   rhs.data<cs_real_6_t>(),
                   fimp.data<cs_real_66_t>(),
                   weighf.data<cs_real_2_t>(),
                   weighb);
  }

  cs_real_6_t  *coefap = (cs_real_6_t *)f_rij->bc_coeffs->a;
  cs_real_6_t  *cofafp = (cs_real_6_t *)f_rij->bc_coeffs->af;
  cs_real_66_t *cofbfp = (cs_real_66_t *)f_rij->bc_coeffs->bf;

  /* Add Rusanov fluxes */
  if (rij_scheme == CS_RIJ_SCHEME_RUSANOV) {
    cs_real_t *ipro_rusanov = cs_field("i_rusanov_diff")->val;
    ctx.parallel_for(n_i_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
      viscf[face_id] = cs::max(0.5 * ipro_rusanov[face_id],
                               viscf[face_id]);
    });

    const cs_nreal_3_t *restrict b_face_u_normal = fvq->b_face_u_normal;
    cs_real_t *b_lam = cs_field("b_rusanov_diff")->val;

    ctx.parallel_for(n_b_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
      const cs_nreal_t *n = b_face_u_normal[face_id];
      cs_real_t bf[6][6];

      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cs_lnum_t i = iv2t[ij];
        cs_lnum_t j = jv2t[ij];
        for (cs_lnum_t kl = 0; kl < 6; kl++) {
          cs_lnum_t k = iv2t[kl];
          cs_lnum_t l = jv2t[kl];
          bf[ij][kl] = b_lam[face_id] * n[l]
                       * (  n[i] * (m_deltaij[j][k] - n[j]*n[k])
                          + n[j] * (m_deltaij[i][k] - n[i]*n[k]));
        }
      }

      for (cs_lnum_t i = 0; i < 6; i++) {
        for (cs_lnum_t j = 0; j < 6; j++) {
          cofbfp[face_id][i][j] += bf[i][j];
          cofafp[face_id][i] -= bf[i][j] * coefap[face_id][j];
        }
      }

    });

  }

  /* Solve Rij
   * --------- */

  if (c_st_prv != nullptr) {
    const cs_real_t thetp1 = 1. + thets;
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      for (cs_lnum_t ij = 0; ij < 6; ij++)
        rhs(c_id, ij) += thetp1 * c_st_prv[c_id][ij];
    });
  }

  ctx.wait();

  cs_solid_zone_set_zero_on_cells(6, rhs);

  cs_equation_param_t eqp_loc = *eqp;
  eqp_loc.istat  = -1;
  eqp_loc.iwgrec = 0;     /* Warning, may be overwritten if a field */
  eqp_loc.theta = thetv;
  eqp_loc.blend_st = 0;   /* Warning, may be overwritten if a field */

  /* GODUNOV scheme notes: the explicit convective contribution has already
   * been added to rhs above (Riemann-based divru). The standard
   * convective operator MUST be disabled here, or convection would be
   * assembled twice (once explicitly above, once implicitly/explicitly
   * here) -- this exact double-counting was the cause of a real
   * regression (reduced mixing-layer growth rate) in a previous
   * iteration of this scheme. */
  if (rij_scheme == CS_RIJ_SCHEME_GODUNOV)
    eqp_loc.iconv = 0;

  cs_equation_iterative_solve_tensor(cs_glob_time_step_options->idtvar,
                                     f_rij->id,
                                     nullptr,
                                     &eqp_loc,
                                     cvara_rij,
                                     cvara_rij,
                                     f_rij->bc_coeffs,
                                     imasfl,
                                     bmasfl,
                                     viscf,
                                     viscb,
                                     viscf,
                                     viscb,
                                     viscce.data<cs_real_6_t>(),
                                     weighf.data<cs_real_2_t>(),
                                     weighb,
                                     nullptr, /* icvfli */
                                     fimp.data<cs_real_66_t>(),
                                     rhs.data<cs_real_6_t>(),
                                     cvar_rij);

  /* Solve Scale Variable (Epsilon or Omega)
   * --------------------------------------- */

  if (turb_model->model != CS_TURB_LES_TAUSGS) {
    if (turb_model->model == CS_TURB_RIJ_OMEGA) {
      cs_array<cs_real_t> _rhs(n_cells_ext, cs_alloc_mode);
      cs_array<cs_real_t> _fimp(n_cells_ext, cs_alloc_mode);

      _solve_omega(phase_id,
                   gradv.data<cs_real_33_t>(),
                   prod.data<cs_real_6_t>(),
                   viscf,
                   viscb,
                   _rhs,
                   _fimp);
    }
    else {
      cs_array<cs_real_t> _rhs(n_cells_ext, cs_alloc_mode);
      cs_array<cs_real_t> _fimp(n_cells_ext, cs_alloc_mode);

      _solve_epsilon(phase_id,
                     prod.data<cs_real_6_t>(),
                     up_rhop.data<cs_real_3_t>(),
                     grav,
                     viscf,
                     viscb,
                     _rhs,
                     _fimp);
    }

    /* Clipping
     * -------- */

    cs_turbulence_rij_clip(phase_id, n_cells);

  }
  else {

    /* Clipping (before algebraic computation of epsilon)
     * -------- */

    cs_turbulence_rij_clip(phase_id, n_cells);

    const cs_real_t ales = cs_turb_ales;
    const cs_real_t bles = cs_turb_bles;
    const cs_real_t xlesfl = cs_turb_xlesfl;
    const cs_real_t xkappa = cs_turb_xkappa;

    const cs_real_t *cell_vol = fvq->cell_vol;
    const cs_real_t *w_dist = cs_field("wall_distance")->val;
    const cs_real_t *viscl_e = CS_F_(mu)->val;
    const cs_real_t *crom_e = CS_F_(rho)->val;
    cs_real_t *cvar_ep = f_eps->val;
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      /* Calculation of epsilon.
       *
       * The near-wall closure of the source term assumes that the
       * dissipation tends to the exact viscous dissipation of the
       * tangential stresses, eps -> 2 nu a with k ~ a z^2, so that
       * eps / k -> 2 nu / z^2 = 1 / T_visc. That limit is what gives
       * tau = O(z^2) and Re_t = O(z^4), hence the asymptotics of the
       * redistribution time scale tau_red and the factors of the wall tensor.
       *
       * The algebraic form k^(3/2) / delta does not have it: even with
       * delta damped as kappa z, it gives eps / k = sqrt(k) / (kappa z)
       * = O(z), which vanishes at the wall instead of diverging, and
       * leaves Re_t = O(z^2). Adding the viscous rate 2 nu / z^2 restores
       * the correct limit. The added term is negligible as soon as
       * z^2 sqrt(k) / kappa >> 2 nu, that is outside the viscous
       * sublayer, so the subgrid behaviour away from the wall is
       * unchanged. */

      const cs_real_t delta = xlesfl * cs::min(pow(ales*cell_vol[c_id], bles),
                                               xkappa * w_dist[c_id]);
      const cs_real_t tke = 0.5 * cs_math_6_trace(cvar_rij[c_id]);
      const cs_real_t y = cs::max(w_dist[c_id], cs_math_epzero);
      const cs_real_t nu = viscl_e[c_id] / crom_e[c_id];

      cvar_ep[c_id] =   cs::pow3ov2(tke) / delta  //TODO: add constant ?
                      + 2. * nu * tke / (y * y);
    });
    ctx.wait();

    if (m->halo != nullptr)
      cs_field_synchronize(CS_F_(eps), CS_HALO_STANDARD);

    // FIXME: using current to previous inside a time step
    // is bad practice, as it drops info on the previous time step.
    // This trick is done because here epsilon is a property
    // and no current to previous is called elsewhere
    cs_field_current_to_previous(CS_F_(eps));
  }

  if (cs_glob_timer_kernels_flag > 0) {
    ctx.wait();
    std::chrono::high_resolution_clock::time_point
      t_stop = std::chrono::high_resolution_clock::now();

    std::chrono::microseconds elapsed;
    printf("%d: %s", cs_glob_rank_id, __func__);

    elapsed = std::chrono::duration_cast
      <std::chrono::microseconds>(t_stop - t_start);
    printf(", total = %ld\n", elapsed.count());
  }
}

/*----------------------------------------------------------------------------*/
/*! \brief Solve the equation on alpha in the framework of the Rij-EBRSM model.
 *
 * Also called for alpha of scalars for EB-DFM.
 *
 * \param[in]  f_id          field id of alpha variable
 * \param[in]  phase_id      turbulent phase id (-1 for single phase flow)
 * \param[in]  c_durbin_l    constant for the Durbin length
 !*/
/*----------------------------------------------------------------------------*/

void
cs_turbulence_rij_solve_alpha(int        f_id,
                              int        phase_id,
                              cs_real_t  c_durbin_l)
{
  const cs_mesh_t *m = cs_glob_mesh;
  const cs_mesh_quantities_t *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_b_faces = m->n_b_faces;
  const cs_lnum_t n_i_faces = m->n_i_faces;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;

  cs_dispatch_context ctx;
  cs_dispatch_sum_type_t i_sum_type = ctx.get_parallel_for_i_faces_sum_type(m);
  cs_dispatch_sum_type_t b_sum_type = ctx.get_parallel_for_b_faces_sum_type(m);

  const cs_real_t *distb = fvq->b_dist;
  const cs_real_t *cell_f_vol = fvq->cell_vol;
  const cs_lnum_t *b_face_cells = m->b_face_cells;
  const cs_lnum_2_t *i_face_cells = m->i_face_cells;

  cs_real_t *cvar_al = cs_field(f_id)->val;

  cs_field_t *f_rho = CS_F_(rho);
  cs_field_t *f_mu = CS_F_(mu);
  cs_field_t *f_rij = CS_F_(rij);
  cs_field_t *f_eps = CS_F_(eps);
  cs_field_t *f_vel = CS_F_(vel);

  if (phase_id >= 0) {
    f_rho = CS_FI_(rho, phase_id);
    f_mu = CS_FI_(mu, phase_id);
    f_rij = CS_FI_(rij, phase_id);
    f_eps = CS_FI_(eps, phase_id);
    f_vel = CS_FI_(vel, phase_id);
  }

  const cs_real_t *crom = f_rho->val;
  const cs_real_t *viscl = f_mu->val;
  const cs_real_t *cvara_ep = f_eps->val_pre;
  const cs_real_t *cvara_al = cs_field(f_id)->val_pre;
  const cs_real_6_t *cvara_rij = (const cs_real_6_t *)f_rij->val_pre;

  const int kimasf = cs_field_key_id("inner_mass_flux_id");
  const int kbmasf = cs_field_key_id("boundary_mass_flux_id");
  int iflmas =  f_vel->get_key_int(kimasf);
  int iflmab =  f_vel->get_key_int(kbmasf);

  const cs_real_t *imasfl = cs_field(iflmas)->val;
  const cs_real_t *bmasfl = cs_field(iflmab)->val;

  const cs_real_t d1s2 = 0.50;
  const cs_real_t uref = cs_glob_turb_ref_values->uref;

  /* Resolving the equation of alpha
     =============================== */

  cs_equation_param_t *eqp
    = cs_field_get_equation_param(cs_field(f_id));

  if (eqp->verbosity == 1) {
    cs_log_printf(CS_LOG_DEFAULT,
                  _(" Solving the variable %s\n"),
                  cs_field_get_label(cs_field(f_id)));
  }

  /* Allocate temporary arrays */
  cs_array<cs_real_t> rhs(n_cells_ext, cs_alloc_mode);
  cs_array<cs_real_t> fimp(n_cells_ext, cs_alloc_mode);

  /* Source term of alpha
   *  \f$ rhs = \dfrac{1}{L^2 (\alpha)} - \dfrac{1}{L^2}\f$
   * In fact there is a mark "-" because the solved equation is
   *   \f$-\div{\grad {alpha}} = rhs \f$
   *================================================================*/

  /* Matrix */

  const cs_real_t thetv = eqp->theta;
  cs_real_t thetap = (cs_glob_time_scheme->isto2t > 0) ? thetv : 1.0;

  // FIXME the source term extrapolation is not well done!!!!

  /* For automatic initialization, the length scale is fixed at L^+ =50 */

  if (   cs_glob_time_step->nt_cur == 1
      && cs_glob_turb_rans_model->reinit_turb == 1) {

    const cs_real_t ro0 = cs_glob_fluid_properties->ro0;
    const cs_real_t viscl0 = cs_glob_fluid_properties->viscl0;
    const cs_real_t xlldrb = 50.0 * viscl0 / ro0 / (0.050*uref);
    const cs_real_t l2 = cs_math_pow2(xlldrb);

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      /* Explicit term */
      rhs[c_id] = cell_f_vol[c_id]*(1.0-cvara_al[c_id]) / l2;

      /* Implicit term */
      fimp[c_id] = cell_f_vol[c_id]*thetap / l2;
    });

  }
  else {

    const cs_real_t xceta = cs_turb_xceta;

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      const cs_real_t xk
        = d1s2 * (cvara_rij[c_id][0] + cvara_rij[c_id][1] + cvara_rij[c_id][2]);
      const cs_real_t xnu = viscl[c_id] / crom[c_id];

      /* Integral length scale */
      const cs_real_t xllke = cs::pow3ov2(xk) / cvara_ep[c_id];

      /* Kolmogorov length scale */
      const cs_real_t xllkmg =   xceta
                               * cs::qdrt(cs_math_pow3(xnu)/cvara_ep[c_id]);

      /* Durbin length scale */
      const cs_real_t xlldrb = c_durbin_l*cs::max(xllke, xllkmg);

      const cs_real_t l2 = cs_math_pow2(xlldrb);

      /* Explicit term */
      rhs[c_id] = cell_f_vol[c_id]*(1.0-cvara_al[c_id]) / l2;

      /* Implicit term */
      fimp[c_id] = cell_f_vol[c_id] / l2;//FIXME pas de thetap
    });

  }

  ctx.wait();

  /* Calculation of viscf and viscb for cs_equation_iterative_solve_scalar. */
  cs_array<cs_real_t> w1(n_cells_ext, cs_alloc_mode);
  cs_array<cs_real_t> viscf(n_i_faces, cs_alloc_mode);
  cs_array<cs_real_t> viscb(n_b_faces, cs_alloc_mode);

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
    w1[c_id] = 1.;
  });
  ctx.wait();

  cs_face_viscosity(m,
                    fvq,
                    eqp->imvisf,
                    w1,
                    viscf,
                    viscb);

  w1.clear(); // Free memory no longer needed

  cs_solid_zone_set_zero_on_cells(1, rhs);

  /* Effective resolution of the equation of alpha
     ============================================= */

  cs_field_bc_coeffs_t *bc_coeffs = cs_field(f_id)->bc_coeffs;

  cs_equation_param_t eqp_loc = *eqp;

  eqp_loc.istat  = -1;
  eqp_loc.icoupl = -1;
  eqp_loc.idifft = -1;
  eqp_loc.iwgrec = 0;     /* Warning, may be overwritten if a field */
  eqp_loc.theta = thetv;
  eqp_loc.blend_st = 0;   /* Warning, may be overwritten if a field */

  cs_array<cs_real_t> dpvar(n_cells_ext, cs_alloc_mode);

  cs_equation_iterative_solve_scalar(cs_glob_time_step_options->idtvar,
                                     1, /* init */
                                     f_id,
                                     nullptr,
                                     0, /* iescap */
                                     0, /* imucpp */
                                     -1, /* normp */
                                     &eqp_loc,
                                     cvara_al,
                                     cvara_al,
                                     bc_coeffs,
                                     imasfl,
                                     bmasfl,
                                     viscf,
                                     viscb,
                                     viscf,
                                     viscb,
                                     nullptr,
                                     nullptr,
                                     nullptr,
                                     nullptr, /* icvfli */
                                     fimp,
                                     rhs,
                                     cvar_al,
                                     dpvar,
                                     nullptr,
                                     nullptr);

  cs_solid_zone_set_scalar_on_cells(1., cvar_al);

  /* Clipping
     ======== */

  cs_array<cs_real_t> alpha_min(n_cells_ext, cs_alloc_mode);

  /* Compute a first estimator of the minimal value of alpha per cell.
   * This is deduced from "alpha/L^2 - div(grad alpha) = 1/L^2" and assuming that
   * boundary cell values are 0. This value is thefore non zero but
   * much smaller than the wanted value. */

  alpha_min.copy_data(ctx, fimp, n_cells); // Copy_data uses ctx.parallel_for

  ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {
    const cs_lnum_t c_id0 = i_face_cells[face_id][0];
    const cs_lnum_t c_id1 = i_face_cells[face_id][1];
    if (c_id0 < n_cells)
      cs_dispatch_sum(&alpha_min[c_id0], viscf[face_id], i_sum_type);
    if (c_id1 < n_cells)
      cs_dispatch_sum(&alpha_min[c_id1], viscf[face_id], i_sum_type);
  });

  ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {
    const cs_lnum_t c_id = b_face_cells[face_id];
    cs_dispatch_sum(&alpha_min[c_id], viscb[face_id]/distb[face_id], b_sum_type);
  });

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
    alpha_min[c_id] = fimp[c_id]/alpha_min[c_id];
  });

  _clip_alpha(ctx, f_id, n_cells, alpha_min);

  ctx.wait();
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Initialize Rij-epsilon variables based on reference quantities.
 *
 * If uref is not provided (0 or negative), values are set at a large
 * negative value (-cs_math_big_r) to allow for later checks.
 *
 * \param[in]  uref    characteristic flow velocity
 * \param[in]  almax   characteristic macroscopic length of the domain
 */
/*----------------------------------------------------------------------------*/

void
cs_turbulence_rij_init_by_ref_quantities(cs_real_t  uref,
                                         cs_real_t  almax)
{
  const cs_lnum_t n_cells = cs_glob_mesh->n_cells;

  cs_dispatch_context ctx;

  cs_real_t *cvar_ep = (CS_F_(eps) != nullptr) ? CS_F_(eps)->val : nullptr;
  cs_real_t *cvar_omg = (CS_F_(omg) != nullptr) ? CS_F_(omg)->val : nullptr;
  cs_real_6_t *cvar_rij = (cs_real_6_t *)CS_F_(rij)->val;

  /* With reference velocity */

  if (uref > 0) {
    const cs_real_t tr_ii = cs_math_pow2(0.02 * uref);
    const cs_real_t k = 0.5 * (3. * tr_ii);  /* trace of tensor with
                                                tr_ii diagonal) */
    const cs_real_t ep = cs::pow3ov2(k) * cs_turb_cmu / almax;
    const cs_real_t omg = sqrt(k) / almax;

    if (cs_glob_turb_model->model == CS_TURB_RIJ_OMEGA) {
      assert(cvar_omg != nullptr);
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        cvar_rij[c_id][0] = tr_ii;
        cvar_rij[c_id][1] = tr_ii;
        cvar_rij[c_id][2] = tr_ii;
        cvar_rij[c_id][3] = 0;
        cvar_rij[c_id][4] = 0;
        cvar_rij[c_id][5] = 0;
        cvar_omg[c_id] = omg;
      });
    } else if (cvar_ep != nullptr) {
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        cvar_rij[c_id][0] = tr_ii;
        cvar_rij[c_id][1] = tr_ii;
        cvar_rij[c_id][2] = tr_ii;
        cvar_rij[c_id][3] = 0;
        cvar_rij[c_id][4] = 0;
        cvar_rij[c_id][5] = 0;
        cvar_ep[c_id] = ep;
      });
    } else {
      assert(cvar_omg != nullptr);
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        cvar_rij[c_id][0] = tr_ii;
        cvar_rij[c_id][1] = tr_ii;
        cvar_rij[c_id][2] = tr_ii;
        cvar_rij[c_id][3] = 0;
        cvar_rij[c_id][4] = 0;
        cvar_rij[c_id][5] = 0;
        cvar_omg[c_id] = omg;
      });
    }

    ctx.wait();

    cs_turbulence_rij_clip(-1, n_cells);
  }

  /* Without reference velocity */
  else {
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      for (cs_lnum_t i = 0; i < 6; i++)
        cvar_rij[c_id][i] = -cs_math_big_r;
      if (cvar_ep != nullptr)
        cvar_ep[c_id] = -cs_math_big_r;
      if (cvar_omg != nullptr)
        cvar_omg[c_id] = -cs_math_big_r;
    });
    ctx.wait();
  }

  cs_solid_zone_set_zero_on_cells(6, (cs_real_t *)cvar_rij);
  if (cvar_ep != nullptr) {
    cs_solid_zone_set_scalar_on_cells(1e-12, cvar_ep);
  }
  if (cvar_omg != nullptr) {
    cs_solid_zone_set_scalar_on_cells(1e-12, cvar_omg);
  }

  /* For EBRSM, initialize alpha */

  if (cs_glob_turb_model->model == CS_TURB_RIJ_EPSILON_EBRSM) {
    cs_real_t *cvar_al = CS_F_(alp_bl)->val;
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      cvar_al[c_id] = 1.;
    });
    ctx.wait();
  }
}

/* Structures for clipping reduction */

struct cs_data_7i_12r {
  cs_lnum_t i[7];
  double    r[12];
};

struct cs_reduce_7i_sum_12r_min_max {
  using T = cs_data_7i_12r;

  CS_F_HOST_DEVICE void
  identity(T &a) const {
    for (int j = 0; j < 7; j++)
      a.i[j] = 0;
    for (int j = 0; j < 6; j++) {
      a.r[j] = cs_math_infinite_r;
      a.r[6 + j] = -cs_math_infinite_r;
    }
  }

  CS_F_HOST_DEVICE void
  combine(T &a, const T &b) const {
    for (int j = 0; j < 7; j++)
      a.i[j] += b.i[j];
    for (int j = 0; j < 6; j++) {
      a.r[j] = cs::min(a.r[j], b.r[j]);
      a.r[6 + j] = cs::max(a.r[6 + j], b.r[6 + j]);
    }
  }
};

struct cs_data_1i_2r {
  cs_lnum_t i[1];
  double    r[2];
};

struct cs_reduce_1i_sum_2r_min_max {
  using T = cs_data_1i_2r;

  CS_F_HOST_DEVICE void
  identity(T &a) const {
    a.i[0] = 0;
    a.r[0] = cs_math_infinite_r;
    a.r[1] = -cs_math_infinite_r;
  }

  CS_F_HOST_DEVICE void
  combine(T &a, const T &b) const {
    a.i[0] += b.i[0];
    a.r[0] = cs::min(a.r[0], b.r[0]);
    a.r[1] = cs::max(a.r[1], b.r[1]);
  }
};

/*----------------------------------------------------------------------------*/
/*!
 * \brief Clip the turbulent Reynods stress tensor and the turbulent
 *        dissipation (coupled components version).
 *
 * \param[in]  phase_id   turbulent phase id (-1 for single phase flow)
 * \param[in]  n_cells    number of cells
 */
/*----------------------------------------------------------------------------*/

void
cs_turbulence_rij_clip(int        phase_id,
                       cs_lnum_t  n_cells)
{
  cs_field_t *f_rij = CS_F_(rij);
  cs_field_t *f_epsom = (CS_F_(eps) != nullptr) ? CS_F_(eps) : CS_F_(omg);

  if (phase_id >= 0) {
    f_rij = CS_FI_(rij, phase_id);
    f_epsom = (CS_F_(eps) != nullptr) ?
      CS_FI_(eps, phase_id) : CS_FI_(omg, phase_id);
  }

  cs_real_t *cvar_epom = (f_epsom != nullptr) ?
    (cs_real_t *)f_epsom->val : nullptr;
  cs_real_6_t *cvar_rij = (cs_real_6_t *)f_rij->val;
  const cs_real_t *cvara_epom = (f_epsom != nullptr) ?
    (const cs_real_t *)f_epsom->val_pre : nullptr;

  int kisclp = cs_field_key_id("is_clipped");
  int kclipp = cs_field_key_id("clipping_id");

  int is_rij_clipped = f_rij->get_key_int(kisclp);
  int is_eps_clipped = (f_epsom != nullptr) ? f_epsom->get_key_int(kisclp) : -1;

  cs_dispatch_context ctx;

  /* Post-process clippings ? */

  cs_real_t *cpro_epsom_clipped = nullptr;
  cs_real_6_t *cpro_rij_clipped = nullptr;
  int clip_e_id = (f_epsom != nullptr) ? f_epsom->get_key_int(kclipp) : -1;
  if (clip_e_id > -1) {
    cpro_epsom_clipped = cs_field(clip_e_id)->val;
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t ii) {
      cpro_epsom_clipped[ii] = 0.;
    });
  }
  int clip_r_id = f_rij->get_key_int(kclipp);
  if (clip_r_id > -1) {
    cpro_rij_clipped = (cs_real_6_t *)cs_field(clip_r_id)->val;
    cs_real_t *p_cpro_rij_clipped = cs_field(clip_r_id)->val;
    ctx.parallel_for(n_cells*f_rij->dim, [=] CS_F_HOST_DEVICE (cs_lnum_t ii) {
      p_cpro_rij_clipped[ii] = 0.;
    });
  }

  /* Compute diagonal max for trref/rijref */

  struct cs_data_double_n<3> rd_diag;
  struct cs_reduce_max_nr<3> reducer_diag;

  ctx.parallel_for_reduce
    (n_cells, rd_diag, reducer_diag,
     [=] CS_F_HOST_DEVICE (cs_lnum_t c_id, cs_data_double_n<3> &res) {
    for (cs_lnum_t ii = 0; ii < 3; ii++)
      res.r[ii] = cvar_rij[c_id][ii];
  });

  ctx.wait();

  /* Clipping (modified to avoid exactly zero values) */

  const cs_real_t varrel = 1.1;
  const cs_real_t eigen_tol = 1.e-8;
  const cs_real_t epz2 = cs_math_pow2(cs_math_epzero);

  /* Compute the maximal value of each of the diagonal components over the
   * entire domain. A reference value "rijref", used to determine if a value is
   * small is then calculated as: rijref = (r11max + r22max + r33max)/3.
   * New test is rii < epzero*rijref  */

  cs_real_t rijmax[3] = {rd_diag.r[0], rd_diag.r[1], rd_diag.r[2]};

  cs_parall_max(3, CS_REAL_TYPE, rijmax);

  const cs_real_t trref = rijmax[0] + rijmax[1] + rijmax[2];
  const cs_real_t rijref = cs::max(trref/3., cs_math_epzero);

  cs_lnum_t solid_stride = 1;
  int *c_is_solid_zone_flag = cs_solid_zone_flag(cs_glob_mesh);
  const int c_is_solid_ref[1] = {0};
  if (c_is_solid_zone_flag == nullptr) {
    if (cs_alloc_mode > CS_ALLOC_HOST) {
      CS_MALLOC_HD(c_is_solid_zone_flag, 1, int, cs_alloc_mode);
      c_is_solid_zone_flag[0] = 0;
    }
    solid_stride = 0;
  }
  const int *c_is_solid = c_is_solid_zone_flag;
  if (c_is_solid == nullptr)
    c_is_solid = c_is_solid_ref;

  struct cs_data_7i_12r rd_rij;
  struct cs_reduce_7i_sum_12r_min_max reducer_rij;

  if (is_rij_clipped > -1) {
    ctx.parallel_for_reduce
      (n_cells, rd_rij, reducer_rij, [=] CS_F_HOST_DEVICE
       (cs_lnum_t c_id, cs_data_7i_12r &res) {

       for (int j = 0; j < 7; j++)
         res.i[j] = 0;
       for (int j = 0; j < 6; j++) {
         res.r[j] = cs_math_infinite_r;
         res.r[6 + j] = -cs_math_infinite_r;
       }

      /* Special case for solid cells (which are set to 0 but should
         not count as clippings) */

      if (c_is_solid[solid_stride*c_id]) {
        for (cs_lnum_t ij = 0; ij < 6; ij++) {
          if (cpro_rij_clipped != nullptr)
            cpro_rij_clipped[c_id][ij] = cvar_rij[c_id][ij];
          cvar_rij[c_id][ij] = 0;
        }
        return;
      }

      /* Save initial values prior to clipping on this cell */
      cs_real_t init_rij[6];
      for (cs_lnum_t ij = 0; ij < 6; ij++)
        init_rij[ij] = cvar_rij[c_id][ij];

      /* Set when the clipping is triggered by a negative eigenvalue,
         that is by an actual loss of positive-definiteness, as opposed
         to the Cauchy-Schwarz bound on the off-diagonal terms. */
      bool spd_loss = false;

      /* Check if R is positive and ill-conditioned (since the former
       * will induce the latter after clipping...) */

      const cs_real_t trrij = cs_math_6_trace(cvar_rij[c_id]);

      if (trrij <= cs_math_epzero*trref) {
        for (cs_lnum_t i = 0; i < 3; i++) {
          if (cpro_rij_clipped != nullptr) {
            cpro_rij_clipped[c_id][i]
              = cvar_rij[c_id][i] - cs_math_epzero*rijref;
            cpro_rij_clipped[c_id][i+3] = cvar_rij[c_id][i+3];
          }

          cvar_rij[c_id][i] = cs_math_epzero*rijref;
          cvar_rij[c_id][i+3] = 0.0;

          res.i[i] = 1;
          res.i[i+3] = 1;
        }

        res.i[6] = 1;
      }
      else {
        cs_real_t tensor[6];
        for (cs_lnum_t ij = 0; ij < 6; ij++)
          tensor[ij] = cvar_rij[c_id][ij]/trrij;

        cs_real_t eigen_vals[3];
        _sym_33_eigen(tensor, eigen_vals);

        cs_real_t eigen_min = eigen_vals[0];
        cs_real_t eigen_max = eigen_vals[0];
        for (cs_lnum_t i = 1; i < 3; i++) {
          eigen_min = cs::min(eigen_min, eigen_vals[i]);
          eigen_max = cs::max(eigen_max, eigen_vals[i]);
        }

        /* If negative eigenvalue, return to isotropy */

        if (   (eigen_min <= eigen_tol*eigen_max)
            || (eigen_min < cs_math_epzero)) {

          res.i[6] = 1;
          spd_loss = true;

          eigen_min = cs::min(eigen_min, -eigen_tol);
          cs_real_t eigen_offset
            = cs::min(-eigen_min/(1.0/3.0-eigen_min)+0.1, 1.0);

          for (cs_lnum_t ij = 0; ij < 6; ij++) {
            cvar_rij[c_id][ij] = (1.0-eigen_offset)*cvar_rij[c_id][ij];

            if (ij < 3)
              cvar_rij[c_id][ij] += trrij*(eigen_offset+eigen_tol)/3.;

            if (cpro_rij_clipped != nullptr)
              cpro_rij_clipped[c_id][ij] = eigen_offset*cvar_rij[c_id][ij];

            res.i[ij] = 1;
          }
        }
      }

      /* Enforce Cauchy Schwartz inequality (only for x, y, z directions) */

      cs_real_t cvar_var1, cvar_var2;
      for (cs_lnum_t ij = 3; ij < 6; ij++) {
        if (ij == 3) {
          cvar_var1 = cvar_rij[c_id][0];
          cvar_var2 = cvar_rij[c_id][1];
        }
        else if (ij == 4) {
          cvar_var1 = cvar_rij[c_id][1];
          cvar_var2 = cvar_rij[c_id][2];
        }
        else if (ij == 5) {
          cvar_var1 = cvar_rij[c_id][0];
          cvar_var2 = cvar_rij[c_id][2];
        }

        const cs_real_t rijmin = sqrt(cvar_var1*cvar_var2);
        if (rijmin < cs::abs(cvar_rij[c_id][ij])) {
          res.i[6] = 1;
          if (cpro_rij_clipped != nullptr)
            cpro_rij_clipped[c_id][ij] = cvar_rij[c_id][ij];
          cvar_rij[c_id][ij] = _sign(1., cvar_rij[c_id][ij])
                               * rijmin/(1.+cs_math_epzero);
          res.i[ij] = 1;
        }
      }

      /* Record bounds of the initial values, for clipped components
       * only.
       *
       * Diagonal components: the raw value is recorded, since a negative
       * R_ii is itself the signature of the loss of positivity.
       *
       * Off-diagonal components: the raw value carries no such
       * information, R_ij being of either sign in a perfectly admissible
       * state. What is wanted is the magnitude |R_ij| reached when an
       * eigenvalue actually went negative, so the modulus is recorded,
       * and only for the clippings triggered by the eigenvalue
       * criterion. A clipping caused by the Cauchy-Schwarz bound alone
       * is still counted, but leaves the bounds untouched. */
      for (cs_lnum_t ij = 0; ij < 3; ij++) {
        if (res.i[ij] > 0) {
          res.r[ij] = init_rij[ij];
          res.r[6 + ij] = init_rij[ij];
        }
      }

      if (spd_loss) {
        for (cs_lnum_t ij = 3; ij < 6; ij++) {
          const cs_real_t mod_rij = cs::abs(init_rij[ij]);
          res.r[ij] = mod_rij;
          res.r[6 + ij] = mod_rij;
        }
      }

    });  /* End of loop on cells */
  }

  /* Epsilon / Omega */
  struct cs_data_1i_2r rd_ep;
  struct cs_reduce_1i_sum_2r_min_max reducer_ep;

  if (is_eps_clipped > -1 && cvar_epom != nullptr) {
    ctx.parallel_for_reduce
      (n_cells, rd_ep, reducer_ep, [=] CS_F_HOST_DEVICE
       (cs_lnum_t c_id, cs_data_1i_2r &res) {

      res.i[0] = 0;
      res.r[0] = cs_math_infinite_r;
      res.r[1] = -cs_math_infinite_r;

      /* Special case for solid cells (which are set to 0 but should
         not count as clippings) */
      const cs_lnum_t ind = solid_stride*c_id;
      if (c_is_solid[ind]) {
        cvar_epom[c_id] = 1e-12;
        return;
      }

      const cs_real_t ep_init = cvar_epom[c_id];

      if (cs::abs(ep_init) < epz2) {
        res.i[0] = 1;
        res.r[0] = ep_init;
        res.r[1] = ep_init;
        if (cpro_epsom_clipped != nullptr)
          cpro_epsom_clipped[c_id] = cs::abs(ep_init - epz2);
        cvar_epom[c_id] = cs::max(ep_init, epz2);
      }
      else if (ep_init <= 0) {
        res.i[0] = 1;
        res.r[0] = ep_init;
        res.r[1] = ep_init;
        if (cpro_epsom_clipped != nullptr)
          cpro_epsom_clipped[c_id] = 2*cs::abs(ep_init);
        cvar_epom[c_id] = cs::min(cs::abs(ep_init),
                                  varrel*cs::abs(cvara_epom[c_id]));
      }

    });
  }

  ctx.wait();

  CS_FREE(c_is_solid_zone_flag);

  /* Store number of clippings and bounds of clipped values for logging */

  cs_real_t min_rij_clip[6], max_rij_clip[6];
  for (int ij = 0; ij < 6; ij++) {
    if (rd_rij.i[ij] > 0) {
      min_rij_clip[ij] = rd_rij.r[ij];
      max_rij_clip[ij] = rd_rij.r[6 + ij];
    }
    else {
      min_rij_clip[ij] = 0.;
      max_rij_clip[ij] = 0.;
    }
  }

  cs_lnum_t iclrij_max[6] = {0, 0, 0, 0, 0, 0};

  cs_log_iteration_clipping_field(f_rij->id, rd_rij.i[6], 0,
                                  min_rij_clip, max_rij_clip,
                                  rd_rij.i, iclrij_max);

  if (f_epsom != nullptr) {
    cs_real_t min_eps_clip = (rd_ep.i[0] > 0) ? rd_ep.r[0] : 0.;
    cs_real_t max_eps_clip = (rd_ep.i[0] > 0) ? rd_ep.r[1] : 0.;
    cs_lnum_t iclep_max[1] = {0};

    cs_log_iteration_clipping_field(f_epsom->id, rd_ep.i[0], 0,
                                    &min_eps_clip, &max_eps_clip,
                                    &rd_ep.i[0], iclep_max);
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the turbulent viscosity for the Reynolds Stress model.
 *
 * \param[in]  phase_id  turbulent phase id (-1 for single phase flow)
 */
/*----------------------------------------------------------------------------*/

void
cs_turbulence_rij_mu_t(int  phase_id)
{
  const cs_lnum_t n_cells = cs_glob_mesh->n_cells;
  const cs_lnum_t n_cells_ext = cs_glob_mesh->n_cells_with_ghosts;

  cs_dispatch_context ctx;

  /* Initialization
   * ============== */

  /* Map field arrays */

  const cs_field_t *f_rij = CS_F_(rij);
  const cs_field_t *f_eps = CS_F_(eps);
  const cs_field_t *f_omg = CS_F_(omg);
  const cs_field_t *f_alpbl = CS_F_(alp_bl);
  const cs_field_t *f_rho = CS_F_(rho);
  cs_field_t *f_mut = CS_F_(mu_t);

  const int t2v[3][3] = _T2V;

  if (phase_id >= 0) {
    f_rij = CS_FI_(rij, phase_id);
    f_eps = CS_FI_(eps, phase_id);
    f_omg = CS_FI_(omg, phase_id);
    f_alpbl = CS_FI_(alp_bl, phase_id);
    f_rho = CS_FI_(rho, phase_id);
    f_mut = CS_FI_(mu_t, phase_id);
  }

  const cs_real_6_t *cvar_rij = (const cs_real_6_t *)f_rij->val;
  const cs_real_t *crom = f_rho->val;
  cs_real_t *visct = f_mut->val;

  /* EBRSM case */
  if (cs_glob_turb_model->model == CS_TURB_RIJ_EPSILON_EBRSM) {

    cs_array_2d<cs_real_t> grad_al(n_cells_ext, 3, cs_alloc_mode);
    cs_field_gradient_scalar(f_alpbl, true, 1, grad_al.data<cs_real_3_t>());
    const cs_real_t cmu = cs_turb_cmu;


    const cs_real_t *cvar_al = f_alpbl->val;
    const cs_real_t *cvar_ep = f_eps->val;

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      cs_real_t m_rij[3][3];
      /* Rij */
      for (cs_lnum_t i = 0; i < 3; i++) {
        for (cs_lnum_t j = 0; j < 3; j++) {
          m_rij[i][j] = cvar_rij[c_id][t2v[i][j]];
        }
      }

      /* Compute the magnitude of the Alpha gradient */
      cs_real_t xnal[3];
      cs_math_3_normalize(grad_al.sub_array(c_id), xnal);

      cs_real_t alpha3 = cs_math_pow3(cvar_al[c_id]);

      cs_real_t xk = 0.5 * cs_math_33_trace(m_rij);
      cs_real_t xe = cvar_ep[c_id];

      /* We compute the normal Reynolds Stresses */

      cs_real_t xrnn = 0;
      for (cs_lnum_t i = 0; i < 3; i++) {
        for (cs_lnum_t j = 0; j < 3; j++)
          xrnn += m_rij[i][j]*xnal[j]*xnal[i];
      }
      xrnn = (1.-alpha3)*xrnn + alpha3*xk;
      xrnn = cs::max(xrnn, 1.e-12);

      visct[c_id] = crom[c_id] * cmu * xrnn * xk / xe;
    });

    ctx.wait();
  }

  /* Rij omega */

  else if (cs_glob_turb_model->model == CS_TURB_RIJ_OMEGA) {
    const cs_real_t *cvar_omg = f_omg->val;
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      cs_real_t xk = 0.5 * cs_math_6_trace(cvar_rij[c_id]);
      cs_real_t xomg = cvar_omg[c_id];

      visct[c_id] =   crom[c_id] * cs::max(xk, 0.)
                    / cs::max(xomg, 1.e-12);
    });
    ctx.wait();
  }

  else if (cs_glob_turb_model->model == CS_TURB_RIJ_EPSILON_BFH) {

    const cs_real_t *cvar_ep = f_eps->val;
    const cs_real_t *cpro_beta2 = cs_field("algo:rij_beta2")->val;
    cs_real_t *cpro_cmu = cs_field("algo:cmu")->val;

    const cs_real_t c1_ref = cs_turb_crij1;
    const cs_real_t c0_ref = (2.0 / 3.0) * (c1_ref - 1.0);
    const cs_real_t c2_ref = cs_turb_crij2;
    const cs_real_t cmu_ref = cs_turb_cmu;
    const bool cmu_const = (cs_glob_turb_rans_model->bfh_visct_model == 1);

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {

      const cs_real_t beta2 = cpro_beta2[c_id];

      /* BFH equilibrium relation:
       *   Cmu = (2 beta2 / C2) C0 (1 - 2 beta2) / (CR - 2 beta2)^2,
       * C_mu reference value if selected or until beta2 is computed */
      const cs_real_t cmu = (beta2 > 0. && !cmu_const) ?
          (beta2 * 2.0 / c2_ref) * c0_ref * (1.0 - 2.0 * beta2)
        / cs_math_pow2(c1_ref - 2.0 * beta2) : cmu_ref;

      cpro_cmu[c_id] = cmu;

      const cs_real_t xk = 0.5 * cs_math_6_trace(cvar_rij[c_id]);
      const cs_real_t xe = cvar_ep[c_id];

      visct[c_id] = crom[c_id] * cmu * cs_math_pow2(xk) / xe;
    });

    ctx.wait();
  }
  /* SSG and LRR */

  else {
    const cs_real_t *cvar_ep = f_eps->val;
    const cs_real_t cmu = cs_turb_cmu;

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      cs_real_t xk = 0.5 * cs_math_6_trace(cvar_rij[c_id]);
      cs_real_t xe = cvar_ep[c_id];

      visct[c_id] = crom[c_id] * cmu * cs_math_pow2(xk) / xe;
    });

    ctx.wait();
  }

  /* Zero turbulent viscosity for solid cells */

  cs_solid_zone_set_zero_on_cells(1, visct);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Compute anisotropic turbulent viscosity for RSM models
 *
 * \param[in]  mq        mesh quantities
 * \param[in]  n_cells   number of cells
 * \param[in]  phase_id  turbulent phase id (-1 for single phase flow)
 * \param[in]  idfm      use DFM model ?
 * \param[in]  iggafm    use AFM model ?
 * \param[in]  iebdfm    use EBDFM model ?
 */
/*----------------------------------------------------------------------------*/

void
cs_turbulence_rij_anisotropic_mu_t
(
 const cs_mesh_quantities_t  *mq,
 cs_lnum_t                    n_cells,
 int                          phase_id,
 bool                         idfm,
 bool                         iggafm,
 bool                         iebdfm
)
{
  /* Shir diffusion of the second moments (idirsm = 0): the DFM fluxes
     and variances still use this tensor, isotropic */
  const bool shir_dfm = (cs_glob_turb_rans_model->idirsm == 0 && idfm);

  if (!(   shir_dfm
        || (   (cs_glob_turb_rans_model->idirsm == 1)
            && (   (idfm)
                || (   cs_glob_turb_model->type == CS_TURB_RANS
                    && cs_glob_turb_model->order == CS_TURB_SECOND_ORDER)))))
    return;

  const cs_field_t *f_rij = CS_F_(rij);
  const cs_field_t *f_eps = CS_F_(eps);
  const cs_field_t *f_omg = CS_F_(omg);
  const cs_field_t *f_rho = CS_F_(rho);
  const cs_field_t *f_mu = CS_F_(mu);

  if (phase_id >= 0) {
    f_rij = CS_FI_(rij, phase_id);
    if (CS_F_(eps) != nullptr)
      f_eps = CS_FI_(eps, phase_id);
    if (CS_F_(omg) != nullptr)
      f_omg = CS_FI_(omg, phase_id);
    f_rho = CS_FI_(rho, phase_id);
    f_mu = CS_FI_(mu, phase_id);
  }

  cs_real_6_t *visten
    = (cs_real_6_t *)cs_field
                       ("anisotropic_turbulent_viscosity")->val;

  cs_real_6_t *vistes = nullptr;

  const cs_real_t *crom = f_rho->val;
  const cs_real_t *viscl = f_mu->val;
  const cs_real_t *cvar_ep = (f_eps != nullptr) ? f_eps->val : nullptr;
  const cs_real_t *cvar_omg = (f_omg != nullptr) ? f_omg->val : nullptr;
  const cs_real_6_t *cvar_rij = (const cs_real_6_t *)f_rij->val;

  const cs_lnum_t *c_disable_flag = nullptr;
  if (mq->has_disable_flag)
    c_disable_flag = mq->c_disable_flag;

  cs_dispatch_context ctx;

  cs_real_t csrij = cs_turb_csrij;
  cs_real_t xct = cs_turb_xct;

  /* Shir: rho C_s k T delta_ij, with the time scale of the Daly-Harlow
     tensor below */
  if (shir_dfm && cvar_ep != nullptr) {
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      for (cs_lnum_t ii = 0; ii < 6; ii++)
        visten[c_id][ii] = 0;
      if (c_disable_flag != nullptr) {
        if (c_disable_flag[c_id])
          return; // return from lambda == continue loop
      }
      const cs_real_t tke = 0.5 * cs_math_6_trace(cvar_rij[c_id]);
      if (!(tke > 0.) || !(cvar_ep[c_id] > 0.))
        return;
      const cs_real_t xttkmg
        = xct*sqrt(viscl[c_id]/crom[c_id]/cvar_ep[c_id]);
      const cs_real_t xttdrb = cs::max(tke/cvar_ep[c_id], xttkmg);
      const cs_real_t v = csrij * crom[c_id] * xttdrb * tke;
      for (cs_lnum_t ii = 0; ii < 3; ii++)
        visten[c_id][ii] = v;
    });
    ctx.wait();
    return;
  }

  if (cs_glob_turb_model->model == CS_TURB_RIJ_EPSILON_EBRSM
     || cs_glob_turb_model->model == CS_TURB_RIJ_EPSILON_BFH) {

    if (iebdfm || iggafm) {
      vistes
        = (cs_real_6_t *)cs_field
                           ("anisotropic_turbulent_viscosity_scalar")->val;
    }

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      if (c_disable_flag != nullptr) {
        if (c_disable_flag[c_id]) {
          for (cs_lnum_t ii = 0; ii < 6; ii++)
            visten[c_id][ii] = 0;
          return; // return from lambda == continue loop
        }
      }
      const cs_real_t tke = 0.5 * cs_math_6_trace(cvar_rij[c_id]);
      const cs_real_t ttke  = tke/cvar_ep[c_id];
      const cs_real_t xttkmg
        = xct*sqrt(viscl[c_id]/crom[c_id]/cvar_ep[c_id]);
      const cs_real_t xttdrb = cs::max(ttke, xttkmg);
      const cs_real_t rottke = csrij * crom[c_id] * xttdrb;
      for (cs_lnum_t ii = 0; ii < 6; ii++)
        visten[c_id][ii] = rottke*cvar_rij[c_id][ii];
    });

    // Other damping for EBDFM model (see F. Dehoux thesis)
    if (iebdfm) {
      if (cs_glob_turb_rans_model->irijco == 1) {
        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
          if (c_disable_flag != nullptr) {
            if (c_disable_flag[c_id]) {
              for (cs_lnum_t ii = 0; ii < 6; ii++)
                vistes[c_id][ii] = 0;
              return; // return from lambda == continue loop
            }
          }
          const cs_real_t tke = 0.5 * cs_math_6_trace(cvar_rij[c_id]);
          const cs_real_t rottke = csrij * crom[c_id] * tke / cvar_ep[c_id];
          for (cs_lnum_t ii = 0; ii < 6; ii++)
            vistes[c_id][ii] = rottke*cvar_rij[c_id][ii];
        });
      }
      else {
        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
          if (c_disable_flag != nullptr) {
            if (c_disable_flag[c_id]) {
              for (cs_lnum_t ii = 0; ii < 6; ii++)
                vistes[c_id][ii] = 0;
              return; // return from lambda == continue loop
            }
          }
          const cs_real_t tke = 0.5 * cs_math_6_trace(cvar_rij[c_id]);
          const cs_real_t ttke = tke/cvar_ep[c_id];
          // Durbin scale
          const cs_real_t xttkmg
            = xct*sqrt(viscl[c_id]/crom[c_id]/cvar_ep[c_id]);
          const cs_real_t xttdrb = cs::max(ttke, xttkmg);
          // FIXME xttdrbt = xttdrb*sqrt((1.d0-alpha3)*PR/XRH + alpha3)
          const cs_real_t rottke = csrij * crom[c_id] * xttdrb;
          for (cs_lnum_t ii = 0; ii < 6; ii++)
            vistes[c_id][ii] = rottke*cvar_rij[c_id][ii];
        });
      }
    }
    else if (iggafm) {
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        if (c_disable_flag != nullptr) {
          if (c_disable_flag[c_id]) {
            for (cs_lnum_t ii = 0; ii < 6; ii++)
              vistes[c_id][ii] = 0;
            return; // return from lambda == continue loop
          }
        }
        const cs_real_t tke = 0.5 * cs_math_6_trace(cvar_rij[c_id]);
        const cs_real_t rottke = csrij * crom[c_id] * tke / cvar_ep[c_id];
        for (cs_lnum_t ii = 0; ii < 6; ii++)
          vistes[c_id][ii] = rottke*cvar_rij[c_id][ii];
      });
    }

  }

  else if (cs_glob_turb_model->model == CS_TURB_RIJ_OMEGA) {
    assert(cvar_omg != nullptr);
    const cs_real_t cmu = cs_turb_cmu;
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      if (c_disable_flag != nullptr) {
        if (c_disable_flag[c_id]) {
          for (cs_lnum_t ii = 0; ii < 6; ii++)
            visten[c_id][ii] = 0;
          return;
        }
      }
      const cs_real_t rottke
        = csrij * crom[c_id] / (cmu * cs::max(cvar_omg[c_id], 1.e-10));
      for (cs_lnum_t ii = 0; ii < 6; ii++)
        visten[c_id][ii] = rottke*cvar_rij[c_id][ii];
    });
  }

  // LRR or SSG
  else {
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      if (c_disable_flag != nullptr) {
        if (c_disable_flag[c_id]) {
          for (cs_lnum_t ii = 0; ii < 6; ii++)
            visten[c_id][ii] = 0;
          return; // return from lambda == continue loop
        }
      }
      const cs_real_t tke = 0.5 * cs_math_6_trace(cvar_rij[c_id]);
      const cs_real_t rottke = csrij * crom[c_id] * tke / cvar_ep[c_id];
      for (cs_lnum_t ii = 0; ii < 6; ii++)
        visten[c_id][ii] = rottke*cvar_rij[c_id][ii];
    });
  }

  ctx.wait();
}

/*----------------------------------------------------------------------------*/
/*! \brief Compute Rusanov equivalent diffusivity of the model.
 !*/
/*----------------------------------------------------------------------------*/

void
cs_turbulence_rij_compute_rusanov(void)
{
  const int rij_scheme
    = cs_glob_turb_rans_model->rij_discretization_scheme;
  if (rij_scheme != CS_RIJ_SCHEME_RUSANOV)
    return;

  const cs_mesh_t *m = cs_glob_mesh;
  const cs_mesh_quantities_t *mq = cs_glob_mesh_quantities;

  const cs_real_t *restrict i_face_surf = mq->i_face_surf;
  const cs_real_t *restrict b_face_surf = mq->b_face_surf;
  const cs_nreal_3_t *restrict i_face_u_normal = mq->i_face_u_normal;
  const cs_nreal_3_t *restrict b_face_u_normal = mq->b_face_u_normal;
  const cs_lnum_2_t *i_face_cells = m->i_face_cells;
  const cs_lnum_t *b_face_cells = m->b_face_cells;

  const int *bc_type = cs_glob_bc_type;

  const cs_lnum_t n_b_faces = m->n_b_faces;
  const cs_lnum_t n_i_faces = m->n_i_faces;

  cs_real_t *ipro_rusanov = cs_field("i_rusanov_diff")->val;
  cs_real_t *bpro_rusanov = cs_field("b_rusanov_diff")->val;
  cs_real_6_t *cvar_rij = (cs_real_6_t *)(CS_F_(rij)->val);
  cs_real_t *cvar_rho = CS_F_(rho)->val;

  cs_dispatch_context ctx;

  /* TODO should depend on the model */
  ctx.parallel_for(n_i_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
    const cs_lnum_t c_id0 = i_face_cells[face_id][0];
    const cs_lnum_t c_id1 = i_face_cells[face_id][1];

    cs_real_t face_normal[3]
      = {i_face_u_normal[face_id][0] * i_face_surf[face_id],
         i_face_u_normal[face_id][1] * i_face_surf[face_id],
         i_face_u_normal[face_id][2] * i_face_surf[face_id]};

    /* Note: warning the normal has the surface in it, it is done on purpose */
    cs_real_t r_nn_0 = cs_math_3_sym_33_3_dot_product(face_normal,
                                                      cvar_rij[c_id0],
                                                      face_normal);
    r_nn_0 *= cs_math_pow2(cvar_rho[c_id0]); // to have rho in it
    cs_real_t r_nn_1 = cs_math_3_sym_33_3_dot_product(face_normal,
                                                      cvar_rij[c_id1],
                                                      face_normal);
    r_nn_1 *= cs_math_pow2(cvar_rho[c_id1]); // to have rho in it

    cs_real_t rnn = cs::max(cs::abs(r_nn_0), cs::abs(r_nn_1));

    /* The part of U.n is already in the material upwind scheme */
    ipro_rusanov[face_id] = sqrt(2.0 * rnn);
  });

  ctx.parallel_for(n_b_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
    const cs_lnum_t c_id0 = b_face_cells[face_id];

    cs_real_t face_normal[3]
      = {b_face_u_normal[face_id][0] * b_face_surf[face_id],
         b_face_u_normal[face_id][1] * b_face_surf[face_id],
         b_face_u_normal[face_id][2] * b_face_surf[face_id]};

    /* Note: warning the normal has the surface in it, it is done on purpose */
    cs_real_t r_nn_0 = cs_math_3_sym_33_3_dot_product(face_normal,
                                                      cvar_rij[c_id0],
                                                      face_normal);
    r_nn_0 *= cs_math_pow2(cvar_rho[c_id0]); // to have rho in it

    /* The part of U.n is already in the material upwind scheme */
    if (cs::any_eq(bc_type[face_id],
                   CS_SMOOTHWALL, CS_ROUGHWALL, CS_SYMMETRY) )
      bpro_rusanov[face_id] = sqrt(2.*cs::abs(r_nn_0));
    else
      bpro_rusanov[face_id] = 0.;

  });

  ctx.wait();
}

/*----------------------------------------------------------------------------
 * GODUNOV scheme -- exact Riemann solver for the
 * coupled {u, R} system, used to compute the Riemann state.
 *
 * Time level: ->val for both velocity and Rij (see integration README).
 *----------------------------------------------------------------------------*/

static CS_F_HOST_DEVICE cs_real_t
_rij_godunov_h1(cs_real_t z)
{
  if (z >= 0 && z <= 1)
    return 1 - sqrt(z);
  else if (z >= 1)
    return (1. - z) / sqrt(2 * (1. + z));
  else {
#if !defined(CS_DEVICE_COMPILE)
    if (cs_glob_turb_rans_model->verbosity >= 2) {
      static int _warn_count = 0;
      if (_warn_count < 10) {
        _warn_count++;
        bft_printf("Warning in _rij_godunov_h1: z has to be positive.\n");
        if (_warn_count == 10) {
          bft_printf("Warning in _rij_godunov_h1: "
                     "further warnings will be silenced.\n");
        }
      }
    }
#endif
    return -1;
  }
}

static CS_F_HOST_DEVICE cs_real_t
_rij_godunov_dh1(cs_real_t z)
{
  if (z >= 0 && z <= 1.)
    return -1. / (2 * sqrt(z));
  else if (z > 1)
    return -1. / sqrt(2.)
      * ((1. - z) / (2 * (1. + z)*sqrt(1.+z)) + 1. / sqrt(1. + z));
  else {
#if !defined(CS_DEVICE_COMPILE)
    if (cs_glob_turb_rans_model->verbosity >= 2) {
      static int _warn_count = 0;
      if (_warn_count < 10) {
        _warn_count++;
        bft_printf("Warning in _rij_godunov_dh1: z has to be positive.\n");
        if (_warn_count == 10) {
          bft_printf("Warning in _rij_godunov_dh1: "
                     "further warnings will be silenced.\n");
        }
      }
    }
#endif
    return -1;
  }
}

static CS_F_HOST_DEVICE cs_real_t
_rij_godunov_phi_z(cs_real_t z,
                   cs_real_t u_r,
                   cs_real_t u_l,
                   cs_real_t r_r,
                   cs_real_t r_l)
{
  return (u_r - u_l - _rij_godunov_h1(r_l * z / r_r) * sqrt(2 * r_r)
          - _rij_godunov_h1(z) * sqrt(2 * r_l))
    / (sqrt(2 * r_r) + sqrt(2 * r_l));
}

static CS_F_HOST_DEVICE cs_real_t
_rij_godunov_dphi_z(cs_real_t z,
                    cs_real_t r_r,
                    cs_real_t r_l)
{
  return -(r_l / r_r * _rij_godunov_dh1(r_l * z / r_r) * sqrt(2 * r_r)
           + _rij_godunov_dh1(z) * sqrt(2 * r_l))
    / (sqrt(2 * r_l) + sqrt(2 * r_r));
}

static CS_F_HOST_DEVICE cs_real_t
_rij_godunov_newton_solver(cs_real_t z,
                           cs_real_t un_r,
                           cs_real_t un_l,
                           cs_real_t rnn_r,
                           cs_real_t rnn_l,
                           cs_real_t tol,
                           int       max_iter)
{
  cs_real_t z_star = z;
  cs_real_t phi_z = 1.;
  int i;
  for (i = 0; i < max_iter && fabs(phi_z) >= tol; i++) {
    phi_z = _rij_godunov_phi_z(z_star, un_r, un_l, rnn_r, rnn_l);
    z_star -= phi_z / _rij_godunov_dphi_z(z_star, rnn_r, rnn_l);
  }
  if (i >= max_iter-1) {
#if !defined(CS_DEVICE_COMPILE)
    if (cs_glob_turb_rans_model->verbosity >= 2) {
      static int _warn_count = 0;
      if (_warn_count < 10) {
        _warn_count++;
        bft_printf("Warning: Newton solver for the Rij Riemann "
                   "problem did not\n"
                   "  converge after %d iterations.\n"
                   "  z=%e, un_r=%e, un_l=%e, rnn_l=%e, rnn_r=%e, "
                   "tol=%e, z_star=%e, phi(z)=%e\n",
                   max_iter, z, un_r, un_l, rnn_l, rnn_r, tol,
                   z_star, phi_z);
        if (_warn_count == 10) {
          bft_printf("Warning: Newton solver warnings silenced.\n");
        }
      }
    }
#endif
  }
  return z_star;
}

static CS_F_HOST_DEVICE cs_real_t
_rij_godunov_hybrid_solver(cs_real_t z,
                           cs_real_t un_r,
                           cs_real_t un_l,
                           cs_real_t rnn_r,
                           cs_real_t rnn_l,
                           cs_real_t tol,
                           int       max_iter)
{
  cs_real_t z_star = z;
  while (_rij_godunov_phi_z(z_star, un_r, un_l, rnn_r, rnn_l) > 0)
    z_star *= 0.5;
  return _rij_godunov_newton_solver(z_star, un_r, un_l, rnn_r, rnn_l,
                                     tol, max_iter);
}

static CS_F_HOST_DEVICE cs_real_t
_rij_godunov_wave1(cs_real_t z1,
                   cs_real_t un,
                   cs_real_t rnn,
                   cs_real_t un_star,
                   cs_real_t rnn_star)
{
  if (z1 < 1)
    return un - sqrt(2.*rnn);
  else
    return 0.5*(un + un_star) - sqrt(rnn + rnn_star);
}

static CS_F_HOST_DEVICE cs_real_t
_rij_godunov_wave9(cs_real_t z9,
                   cs_real_t un,
                   cs_real_t rnn,
                   cs_real_t un_star,
                   cs_real_t rnn_star)
{
  if (z9 > 1)
    return un + sqrt(2.*rnn);
  else
    return 0.5*(un + un_star) + sqrt(rnn + rnn_star);
}

static CS_F_HOST_DEVICE cs_real_t
_rij_godunov_riemann(const cs_real_t    *n,
                      const cs_real_3_t  c_vel_l,
                      const cs_real_6_t  c_rij_l,
                      const cs_real_3_t  c_vel_r,
                      const cs_real_6_t  c_rij_r,
                      cs_real_3_t        f_vel,
                      cs_real_6_t        f_rij)
{
  const int iv2t[6] = _IV2T;
  const int jv2t[6] = _JV2T;

  cs_real_t un_l = cs_math_3_dot_product(c_vel_l, n);
  cs_real_t un_r = cs_math_3_dot_product(c_vel_r, n);

  cs_real_t rnn_l = cs_math_3_sym_33_3_dot_product(n, c_rij_l, n);
  cs_real_t rnn_r = cs_math_3_sym_33_3_dot_product(n, c_rij_r, n);

  cs_real_3_t rin_l;
  cs_math_sym_33_3_product(c_rij_l, n, rin_l);
  cs_real_3_t rin_r;
  cs_math_sym_33_3_product(c_rij_r, n, rin_r);

  cs_real_3_t qin_l;
  cs_real_3_t qin_r;
  for (cs_lnum_t i = 0; i < 3; i++) {
    qin_l[i] = rin_l[i] / rnn_l;
    qin_r[i] = rin_r[i] / rnn_r;
  }

  cs_real_t relaminarization_g =
    -(sqrt(2*rnn_r) + sqrt(2*rnn_l) - un_r + un_l);

  if (relaminarization_g >= 0) {

    cs_real_t lambda_1       = un_l - sqrt(2*rnn_l);
    cs_real_t lambda_1_relam = un_l + sqrt(2*rnn_l);
    cs_real_t lambda_9_relam = un_r - sqrt(2*rnn_r);
    cs_real_t lambda_9       = un_r + sqrt(2*rnn_r);

    cs_real_3_t ui_relam_1;
    for (cs_lnum_t i = 0; i < 3; i++)
      ui_relam_1[i] = c_vel_l[i] + qin_l[i] * sqrt(2.*rnn_l);

    cs_real_3_t ui_relam_9;
    for (cs_lnum_t i = 0; i < 3; i++)
      ui_relam_9[i] = c_vel_r[i] - qin_r[i] * sqrt(2.*rnn_r);

    cs_real_6_t rij_relam_1;
    for (cs_lnum_t ij = 0; ij < 6; ij++) {
      cs_lnum_t i = iv2t[ij];
      cs_lnum_t j = jv2t[ij];
      rij_relam_1[ij] = c_rij_l[ij] - qin_l[i] * qin_l[j] * rnn_l;
    }
    cs_real_6_t rij_relam_9;
    for (cs_lnum_t ij = 0; ij < 6; ij++) {
      cs_lnum_t i = iv2t[ij];
      cs_lnum_t j = jv2t[ij];
      rij_relam_9[ij] = c_rij_r[ij] - qin_r[i] * qin_r[j] * rnn_r;
    }

    if (lambda_1 >= 0) {
      for (cs_lnum_t i = 0; i < 3; i++)
        f_vel[i] = c_vel_l[i];
      for (cs_lnum_t ij = 0; ij < 6; ij++)
        f_rij[ij] = c_rij_l[ij];
    }
    else if (lambda_1 < 0 && lambda_1_relam > 0) {
      cs_real_t un  = 0.5*(un_l + sqrt(2*rnn_l));
      cs_real_t rnn = 0.5*un*un;
      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cs_lnum_t i = iv2t[ij];
        cs_lnum_t j = jv2t[ij];
        f_rij[ij] = c_rij_l[ij] - qin_l[i] * qin_l[j] * (rnn_l - rnn);
      }
      for (cs_lnum_t i = 0; i < 3; i++)
        f_vel[i] = c_vel_l[i] + qin_l[i] * (sqrt(2.*rnn_l) - sqrt(2.*rnn));
    }
    else if (lambda_1_relam <= 0 && lambda_9_relam >= 0) {
      cs_real_t d_dlambda = 1. / (lambda_9_relam - lambda_1_relam);
      for (cs_lnum_t i = 0; i < 3; i++)
        f_vel[i] = d_dlambda
          * (  lambda_9_relam * ui_relam_1[i]
             - lambda_1_relam * ui_relam_9[i]);
      for (cs_lnum_t ij = 0; ij < 6; ij++)
        f_rij[ij] = d_dlambda
          * (  lambda_9_relam * rij_relam_1[ij]
             - lambda_1_relam * rij_relam_9[ij]);
    }
    else if (lambda_9_relam < 0 && lambda_9 > 0) {
      cs_real_t un  = 0.5*(un_r - sqrt(2*rnn_r));
      cs_real_t rnn = 0.5*un*un;
      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cs_lnum_t i = iv2t[ij];
        cs_lnum_t j = jv2t[ij];
        f_rij[ij] = c_rij_r[ij] - qin_r[i] * qin_r[j] * (rnn_r - rnn);
      }
      for (cs_lnum_t i = 0; i < 3; i++)
        f_vel[i] = c_vel_r[i] - qin_r[i] * (sqrt(2.*rnn_r) - sqrt(2.*rnn));
    }
    else {
      for (cs_lnum_t i = 0; i < 3; i++)
        f_vel[i] = c_vel_r[i];
      for (cs_lnum_t ij = 0; ij < 6; ij++)
        f_rij[ij] = c_rij_r[ij];
    }

    return 1.0;
  }

  cs_real_t z1 = _rij_godunov_hybrid_solver(1., un_r, un_l, rnn_r, rnn_l,
                                             1e-10, 10000);

  cs_real_t z9      = rnn_r / (rnn_l * z1);
  cs_real_t d_z9     = (rnn_l * z1) / rnn_r;
  cs_real_t un_star  = un_l + _rij_godunov_h1(z1) * sqrt(2 * rnn_l);
  cs_real_t rnn_star = z1 * rnn_l;

  cs_real_t lambda_1 = _rij_godunov_wave1(z1, un_l, rnn_l, un_star, rnn_star);
  cs_real_t lambda_9 = _rij_godunov_wave9(z9, un_r, rnn_r, un_star, rnn_star);

  cs_real_t lambda_1_star = un_star - sqrt(2*rnn_star);
  cs_real_t lambda_9_star = un_star + sqrt(2*rnn_star);

  cs_real_t lambda_2_3   = un_star - sqrt(rnn_star);
  cs_real_t lambda_4_5_6 = un_star;
  cs_real_t lambda_7_8   = un_star + sqrt(rnn_star);

  if (lambda_1 > 0) {
    for (cs_lnum_t i = 0; i < 3; i++)
      f_vel[i] = c_vel_l[i];
    for (cs_lnum_t ij = 0; ij < 6; ij++)
      f_rij[ij] = c_rij_l[ij];
  }
  else if (lambda_1 <= 0 && lambda_2_3 > 0) {
    if (z1 <= 1 && lambda_1_star > 0) {
      cs_real_t un  = 0.5*(un_l + sqrt(2*rnn_l));
      cs_real_t rnn = 0.5*un*un;
      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cs_lnum_t i = iv2t[ij];
        cs_lnum_t j = jv2t[ij];
        f_rij[ij] = c_rij_l[ij] - qin_l[i] * qin_l[j] * (rnn_l - rnn);
      }
      for (cs_lnum_t i = 0; i < 3; i++)
        f_vel[i] = c_vel_l[i] + qin_l[i] * (sqrt(2.*rnn_l) - sqrt(2.*rnn));
    }
    else {
      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cs_lnum_t i = iv2t[ij];
        cs_lnum_t j = jv2t[ij];
        f_rij[ij] = c_rij_l[ij] + (z1-1) * qin_l[i] * qin_l[j] * rnn_l;
      }
      for (cs_lnum_t i = 0; i < 3; i++)
        f_vel[i] = c_vel_l[i] + _rij_godunov_h1(z1) * sqrt(2.*rnn_l) * qin_l[i];
    }
  }
  else if (lambda_2_3 <= 0 && lambda_7_8 >= 0) {
    cs_real_3_t u_state_1;
    cs_real_3_t u_state_4;
    for (cs_lnum_t i = 0; i < 3; i++) {
      u_state_1[i] = c_vel_l[i]
        + _rij_godunov_h1(z1) * sqrt(2.*rnn_l) * qin_l[i];
      u_state_4[i] = c_vel_r[i]
        - _rij_godunov_h1(d_z9) * sqrt(2.*rnn_r) * qin_r[i];
    }
    cs_real_6_t rij_state_1;
    cs_real_6_t rij_state_4;
    for (cs_lnum_t ij = 0; ij < 6; ij++) {
      cs_lnum_t i = iv2t[ij];
      cs_lnum_t j = jv2t[ij];
      rij_state_1[ij] = c_rij_l[ij] + (z1-1)  * qin_l[i] * qin_l[j] * rnn_l;
      rij_state_4[ij] = c_rij_r[ij] + (d_z9-1)* qin_r[i] * qin_r[j] * rnn_r;
    }
    cs_real_3_t rin_state_1;
    cs_real_3_t rin_state_4;
    cs_math_sym_33_3_product(rij_state_1, n, rin_state_1);
    cs_math_sym_33_3_product(rij_state_4, n, rin_state_4);
    cs_real_3_t rin_state_2_3;
    for (cs_lnum_t i = 0; i < 3; i++) {
      f_vel[i] = 0.5 * (u_state_1[i] + u_state_4[i]
                         + (rin_state_1[i] - rin_state_4[i]) / sqrt(rnn_star));
      rin_state_2_3[i] = 0.5 * (rin_state_1[i] + rin_state_4[i]
                                 + sqrt(rnn_star)
                                   * (u_state_1[i] - u_state_4[i]));
    }
    if (lambda_4_5_6 > 0) {
      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cs_lnum_t i = iv2t[ij];
        cs_lnum_t j = jv2t[ij];
        f_rij[ij] = rij_state_1[ij]
          - (1./rnn_star) * (rin_state_1[i]*rin_state_1[j]
                              - rin_state_2_3[i]*rin_state_2_3[j]);
      }
    }
    else {
      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cs_lnum_t i = iv2t[ij];
        cs_lnum_t j = jv2t[ij];
        f_rij[ij] = rij_state_4[ij]
          - (1./rnn_star) * (rin_state_4[i]*rin_state_4[j]
                              - rin_state_2_3[i]*rin_state_2_3[j]);
      }
    }
  }
  else if (lambda_7_8 < 0 && lambda_9 >= 0) {
    if (z9 >= 1 && lambda_9_star < 0) {
      cs_real_t un  = 0.5*(un_r - sqrt(2*rnn_r));
      cs_real_t rnn = 0.5*un*un;
      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cs_lnum_t i = iv2t[ij];
        cs_lnum_t j = jv2t[ij];
        f_rij[ij] = c_rij_r[ij] - qin_r[i] * qin_r[j] * (rnn_r - rnn);
      }
      for (cs_lnum_t i = 0; i < 3; i++)
        f_vel[i] = c_vel_r[i] - qin_r[i] * (sqrt(2.*rnn_r) - sqrt(2.*rnn));
    }
    else {
      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cs_lnum_t i = iv2t[ij];
        cs_lnum_t j = jv2t[ij];
        f_rij[ij] = c_rij_r[ij] + (d_z9-1) * qin_r[i] * qin_r[j] * rnn_r;
      }
      for (cs_lnum_t i = 0; i < 3; i++) {
        f_vel[i] = c_vel_r[i]
          - _rij_godunov_h1(d_z9) * sqrt(2.*rnn_r) * qin_r[i];
      }
    }
  }
  else {
    for (cs_lnum_t i = 0; i < 3; i++)
      f_vel[i] = c_vel_r[i];
    for (cs_lnum_t ij = 0; ij < 6; ij++)
      f_rij[ij] = c_rij_r[ij];
  }

  return z1;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Exact Riemann solver for the coupled {u, R, T, q_theta}
 *        system: thermal extension of _rij_godunov_riemann.
 *
 * Temperature, temperature variance and turbulent heat flux are
 * transported through EXACTLY the same wave structure as {u, R}
 * (same lambda_1/.../lambda_9 wave speeds, same z1/z9 solved via the
 * same hybrid solver) -- they do not introduce new characteristic
 * fields of their own; they are carried as additional Riemann
 * invariants riding along the existing 1-, 2-3-4-, and 5-fields,
 * exactly as R_n./R_.. already are for the dynamic-only system. This
 * is a direct port of the historical, validated implementation (see
 * integration notes), only renamed to match this file's naming
 * convention and reusing the already-defined h1/hybrid_solver/wave1/
 * wave9 helpers -- no change to the underlying mathematics.
 *
 * \param[in]   n             unit face normal
 * \param[in]   c_vel_l       left velocity
 * \param[in]   c_rij_l       left Rij
 * \param[in]   c_vel_r       right velocity
 * \param[in]   c_rij_r       right Rij
 * \param[in]   c_temp_l      left temperature
 * \param[in]   c_var_temp_l  left temperature variance
 * \param[in]   c_qtheta_l    left turbulent heat flux
 * \param[in]   c_temp_r      right temperature
 * \param[in]   c_var_temp_r  right temperature variance
 * \param[in]   c_qtheta_r    right turbulent heat flux
 * \param[out]  f_vel         interface velocity
 * \param[out]  f_rij         interface Rij
 * \param[out]  f_temp        interface temperature
 * \param[out]  f_var_temp    interface temperature variance
 * \param[out]  f_qtheta      interface turbulent heat flux
 */
/*----------------------------------------------------------------------------*/

static CS_F_HOST_DEVICE void
_rit_godunov_riemann(const cs_real_t   *n,
                     const cs_real_3_t  c_vel_l,
                     const cs_real_6_t  c_rij_l,
                     const cs_real_3_t  c_vel_r,
                     const cs_real_6_t  c_rij_r,
                     cs_real_t          c_temp_l,
                     cs_real_t          c_var_temp_l,
                     const cs_real_3_t  c_qtheta_l,
                     cs_real_t          c_temp_r,
                     cs_real_t          c_var_temp_r,
                     const cs_real_3_t  c_qtheta_r,
                     cs_real_t          z1,
                     cs_real_3_t        f_vel,
                     cs_real_6_t        f_rij,
                     cs_real_t         *f_temp,
                     cs_real_t         *f_var_temp,
                     cs_real_3_t        f_qtheta)
{
  const int iv2t[6] = _IV2T;
  const int jv2t[6] = _JV2T;

  cs_real_t un_l = cs_math_3_dot_product(c_vel_l, n);
  cs_real_t un_r = cs_math_3_dot_product(c_vel_r, n);

  cs_real_t rnn_l = cs_math_3_sym_33_3_dot_product(n, c_rij_l, n);
  cs_real_t rnn_r = cs_math_3_sym_33_3_dot_product(n, c_rij_r, n);

  cs_real_t qqthetan_l = cs_math_3_dot_product(c_qtheta_l, n) / rnn_l;
  cs_real_t qqthetan_r = cs_math_3_dot_product(c_qtheta_r, n) / rnn_r;

  cs_real_3_t rin_l;
  cs_math_sym_33_3_product(c_rij_l, n, rin_l);
  cs_real_3_t rin_r;
  cs_math_sym_33_3_product(c_rij_r, n, rin_r);

  cs_real_3_t qin_l;
  cs_real_3_t qin_r;
  for (cs_lnum_t i = 0; i < 3; i++) {
    qin_l[i] = rin_l[i] / rnn_l;
    qin_r[i] = rin_r[i] / rnn_r;
  }

  cs_real_t relaminarization_g =
    -(sqrt(2*rnn_r) + sqrt(2*rnn_l) - un_r + un_l);

  if (relaminarization_g >= 0) {

    cs_real_t lambda_1       = un_l - sqrt(2*rnn_l);
    cs_real_t lambda_1_relam = un_l + sqrt(2*rnn_l);
    cs_real_t lambda_9_relam = un_r - sqrt(2*rnn_r);
    cs_real_t lambda_9       = un_r + sqrt(2*rnn_r);

    cs_real_t temp_relam_1 = c_temp_l + qqthetan_l * sqrt(2*rnn_l);
    cs_real_t var_temp_relam_1 =
      c_var_temp_l - qqthetan_l * qqthetan_l * rnn_l;

    cs_real_t temp_relam_9 = c_temp_r - qqthetan_r * sqrt(2*rnn_r);
    cs_real_t var_temp_relam_9 =
      c_var_temp_r - qqthetan_r * qqthetan_r * rnn_r;

    cs_real_3_t ui_relam_1;
    cs_real_3_t qtheta_relam_1;
    for (cs_lnum_t i = 0; i < 3; i++) {
      ui_relam_1[i] = c_vel_l[i] + qin_l[i] * sqrt(2.*rnn_l);
      qtheta_relam_1[i] = c_qtheta_l[i] - qqthetan_l * rin_l[i];
    }
    cs_real_3_t ui_relam_9;
    cs_real_3_t qtheta_relam_9;
    for (cs_lnum_t i = 0; i < 3; i++) {
      ui_relam_9[i] = c_vel_r[i] - qin_r[i] * sqrt(2.*rnn_r);
      qtheta_relam_9[i] = c_qtheta_r[i] - qqthetan_r * rin_r[i];
    }

    cs_real_6_t rij_relam_1;
    for (cs_lnum_t ij = 0; ij < 6; ij++) {
      cs_lnum_t i = iv2t[ij];
      cs_lnum_t j = jv2t[ij];
      rij_relam_1[ij] = c_rij_l[ij] - qin_l[i] * qin_l[j] * rnn_l;
    }
    cs_real_6_t rij_relam_9;
    for (cs_lnum_t ij = 0; ij < 6; ij++) {
      cs_lnum_t i = iv2t[ij];
      cs_lnum_t j = jv2t[ij];
      rij_relam_9[ij] = c_rij_r[ij] - qin_r[i] * qin_r[j] * rnn_r;
    }

    if (lambda_1 >= 0) {
      *f_temp = c_temp_l;
      *f_var_temp = c_var_temp_l;
      for (cs_lnum_t i = 0; i < 3; i++) {
        f_vel[i] = c_vel_l[i];
        f_qtheta[i] = c_qtheta_l[i];
      }
      for (cs_lnum_t ij = 0; ij < 6; ij++)
        f_rij[ij] = c_rij_l[ij];
    }
    else if (lambda_1 < 0 && lambda_1_relam > 0) {
      cs_real_t un  = 0.5*(un_l + sqrt(2*rnn_l));
      cs_real_t rnn = 0.5*un*un;

      *f_temp = c_temp_l + qqthetan_l * (sqrt(2.*rnn_l) - sqrt(2.*rnn));
      *f_var_temp =
        c_var_temp_l - qqthetan_l * qqthetan_l * (rnn_l - rnn);

      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cs_lnum_t i = iv2t[ij];
        cs_lnum_t j = jv2t[ij];
        f_rij[ij] = c_rij_l[ij] - qin_l[i] * qin_l[j] * (rnn_l - rnn);
      }
      for (cs_lnum_t i = 0; i < 3; i++) {
        f_vel[i] = c_vel_l[i] + qin_l[i] * (sqrt(2.*rnn_l) - sqrt(2.*rnn));
        f_qtheta[i] = c_qtheta_l[i] - qqthetan_l * qin_l[i]*(rnn_l - rnn);
      }
    }
    else if (lambda_1_relam <= 0 && lambda_9_relam >= 0) {
      cs_real_t d_dlambda = 1. / (lambda_9_relam - lambda_1_relam);

      *f_temp = d_dlambda
        * (  lambda_9_relam * temp_relam_1
           - lambda_1_relam * temp_relam_9);
      *f_var_temp = d_dlambda
        * (  lambda_9_relam * var_temp_relam_1
           - lambda_1_relam * var_temp_relam_9);

      for (cs_lnum_t i = 0; i < 3; i++) {
        f_vel[i] = d_dlambda
          * (  lambda_9_relam * ui_relam_1[i]
             - lambda_1_relam * ui_relam_9[i]);
        f_qtheta[i] = d_dlambda
          * (  lambda_9_relam * qtheta_relam_1[i]
             - lambda_1_relam * qtheta_relam_9[i]);
      }
      for (cs_lnum_t ij = 0; ij < 6; ij++)
        f_rij[ij] = d_dlambda
          * (  lambda_9_relam * rij_relam_1[ij]
             - lambda_1_relam * rij_relam_9[ij]);
    }
    else if (lambda_9_relam < 0 && lambda_9 > 0) {
      cs_real_t un  = 0.5*(un_r - sqrt(2*rnn_r));
      cs_real_t rnn = 0.5*un*un;

      *f_temp = c_temp_r - qqthetan_r * (sqrt(2.*rnn_r) - sqrt(2.*rnn));
      *f_var_temp =
        c_var_temp_r - qqthetan_r * qqthetan_r * (rnn_r - rnn);

      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cs_lnum_t i = iv2t[ij];
        cs_lnum_t j = jv2t[ij];
        f_rij[ij] = c_rij_r[ij] - qin_r[i] * qin_r[j] * (rnn_r - rnn);
      }
      for (cs_lnum_t i = 0; i < 3; i++) {
        f_vel[i] = c_vel_r[i] - qin_r[i] * (sqrt(2.*rnn_r) - sqrt(2.*rnn));
        f_qtheta[i] = c_qtheta_r[i] - qqthetan_r * qin_r[i]*(rnn_r - rnn);
      }
    }
    else {
      *f_temp = c_temp_r;
      *f_var_temp = c_var_temp_r;
      for (cs_lnum_t i = 0; i < 3; i++) {
        f_vel[i] = c_vel_r[i];
        f_qtheta[i] = c_qtheta_r[i];
      }
      for (cs_lnum_t ij = 0; ij < 6; ij++)
        f_rij[ij] = c_rij_r[ij];
    }

    return;
  }

  cs_real_t z9      = rnn_r / (rnn_l * z1);
  cs_real_t d_z9     = (rnn_l * z1) / rnn_r;
  cs_real_t un_star  = un_l + _rij_godunov_h1(z1) * sqrt(2 * rnn_l);
  cs_real_t rnn_star = z1 * rnn_l;

  cs_real_t lambda_1 = _rij_godunov_wave1(z1, un_l, rnn_l, un_star, rnn_star);
  cs_real_t lambda_9 = _rij_godunov_wave9(z9, un_r, rnn_r, un_star, rnn_star);

  cs_real_t lambda_1_star = un_star - sqrt(2*rnn_star);
  cs_real_t lambda_9_star = un_star + sqrt(2*rnn_star);

  cs_real_t lambda_2_3   = un_star - sqrt(rnn_star);
  cs_real_t lambda_4_5_6 = un_star;
  cs_real_t lambda_7_8   = un_star + sqrt(rnn_star);

  if (lambda_1 > 0) {
    *f_temp = c_temp_l;
    *f_var_temp = c_var_temp_l;
    for (cs_lnum_t i = 0; i < 3; i++) {
      f_vel[i] = c_vel_l[i];
      f_qtheta[i] = c_qtheta_l[i];
    }
    for (cs_lnum_t ij = 0; ij < 6; ij++)
      f_rij[ij] = c_rij_l[ij];
  }
  else if (lambda_1 <= 0 && lambda_2_3 > 0) {
    if (z1 <= 1 && lambda_1_star > 0) {
      cs_real_t un  = 0.5*(un_l + sqrt(2*rnn_l));
      cs_real_t rnn = 0.5*un*un;

      *f_temp = c_temp_l + qqthetan_l * (sqrt(2.*rnn_l) - sqrt(2.*rnn));
      *f_var_temp =
        c_var_temp_l - qqthetan_l * qqthetan_l * (rnn_l - rnn);

      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cs_lnum_t i = iv2t[ij];
        cs_lnum_t j = jv2t[ij];
        f_rij[ij] = c_rij_l[ij] - qin_l[i] * qin_l[j] * (rnn_l - rnn);
      }
      for (cs_lnum_t i = 0; i < 3; i++) {
        f_vel[i] = c_vel_l[i] + qin_l[i] * (sqrt(2.*rnn_l) - sqrt(2.*rnn));
        f_qtheta[i] = c_qtheta_l[i] - qqthetan_l * qin_l[i]*(rnn_l - rnn);
      }
    }
    else {
      *f_temp = c_temp_l + _rij_godunov_h1(z1) * qqthetan_l * sqrt(2.*rnn_l);
      *f_var_temp =
        c_var_temp_l + (z1-1) * qqthetan_l * qqthetan_l * rnn_l;

      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cs_lnum_t i = iv2t[ij];
        cs_lnum_t j = jv2t[ij];
        f_rij[ij] = c_rij_l[ij] + (z1-1) * qin_l[i] * qin_l[j] * rnn_l;
      }
      for (cs_lnum_t i = 0; i < 3; i++) {
        f_vel[i] = c_vel_l[i] + _rij_godunov_h1(z1) * sqrt(2.*rnn_l) * qin_l[i];
        f_qtheta[i] = c_qtheta_l[i] + (z1-1) * qqthetan_l * rin_l[i];
      }
    }
  }
  else if (lambda_2_3 <= 0 && lambda_7_8 >= 0) {
    cs_real_3_t u_state_1;
    cs_real_3_t u_state_4;
    cs_real_t temp_state_1, temp_state_4;
    cs_real_t var_temp_state_1, var_temp_state_4;
    cs_real_3_t qtheta_state_1, qtheta_state_4;

    temp_state_1 = c_temp_l
      + _rij_godunov_h1(z1) * qqthetan_l * sqrt(2.*rnn_l);
    var_temp_state_1 =
      c_var_temp_l + (z1-1) * qqthetan_l * qqthetan_l * rnn_l;

    temp_state_4 = c_temp_r
      - _rij_godunov_h1(d_z9) * qqthetan_r * sqrt(2.*rnn_r);
    var_temp_state_4 =
      c_var_temp_r + (d_z9-1) * qqthetan_r * qqthetan_r * rnn_r;

    for (cs_lnum_t i = 0; i < 3; i++) {
      u_state_1[i] = c_vel_l[i]
        + _rij_godunov_h1(z1) * sqrt(2.*rnn_l) * qin_l[i];
      u_state_4[i] = c_vel_r[i]
        - _rij_godunov_h1(d_z9) * sqrt(2.*rnn_r) * qin_r[i];
      qtheta_state_1[i] = c_qtheta_l[i] + (z1-1) * qqthetan_l * rin_l[i];
      qtheta_state_4[i] = c_qtheta_r[i] + (d_z9-1) * qqthetan_r * rin_r[i];
    }

    cs_real_6_t rij_state_1;
    cs_real_6_t rij_state_4;
    for (cs_lnum_t ij = 0; ij < 6; ij++) {
      cs_lnum_t i = iv2t[ij];
      cs_lnum_t j = jv2t[ij];
      rij_state_1[ij] = c_rij_l[ij] + (z1-1)  * qin_l[i] * qin_l[j] * rnn_l;
      rij_state_4[ij] = c_rij_r[ij] + (d_z9-1)* qin_r[i] * qin_r[j] * rnn_r;
    }

    cs_real_3_t rin_state_1;
    cs_real_3_t rin_state_4;
    cs_math_sym_33_3_product(rij_state_1, n, rin_state_1);
    cs_math_sym_33_3_product(rij_state_4, n, rin_state_4);

    cs_real_t qqthetan_1 = cs_math_3_dot_product(qtheta_state_1, n) / rnn_star;
    cs_real_t qqthetan_4 = cs_math_3_dot_product(qtheta_state_4, n) / rnn_star;
    cs_real_t qqthetan_2_3;

    cs_real_3_t rin_state_2_3;
    for (cs_lnum_t i = 0; i < 3; i++) {
      f_vel[i] = 0.5 * (u_state_1[i] + u_state_4[i]
                         + (rin_state_1[i] - rin_state_4[i]) / sqrt(rnn_star));
      rin_state_2_3[i] = 0.5 * (rin_state_1[i] + rin_state_4[i]
                                 + sqrt(rnn_star)
                                   * (u_state_1[i] - u_state_4[i]));
    }
    *f_temp = 0.5 * (temp_state_1 + temp_state_4
                      + (qqthetan_1 - qqthetan_4) * sqrt(rnn_star));
    qqthetan_2_3 = 0.5 * (qqthetan_1 + qqthetan_4
                           + sqrt(rnn_star) * (temp_state_1 - temp_state_4));

    if (lambda_4_5_6 > 0) {
      *f_var_temp = var_temp_state_1
        - (qqthetan_1*qqthetan_1 - qqthetan_2_3*qqthetan_2_3) * rnn_star;

      for (cs_lnum_t i = 0; i < 3; i++)
        f_qtheta[i] = qtheta_state_1[i]
          - (qqthetan_1*rin_state_1[i] - qqthetan_2_3*rin_state_2_3[i]);

      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cs_lnum_t i = iv2t[ij];
        cs_lnum_t j = jv2t[ij];
        f_rij[ij] = rij_state_1[ij]
          - (1./rnn_star) * (rin_state_1[i]*rin_state_1[j]
                              - rin_state_2_3[i]*rin_state_2_3[j]);
      }
    }
    else {
      *f_var_temp = var_temp_state_4
        - (qqthetan_4*qqthetan_4 - qqthetan_2_3*qqthetan_2_3) * rnn_star;

      for (cs_lnum_t i = 0; i < 3; i++)
        f_qtheta[i] = qtheta_state_4[i]
          - (qqthetan_4*rin_state_4[i] - qqthetan_2_3*rin_state_2_3[i]);

      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cs_lnum_t i = iv2t[ij];
        cs_lnum_t j = jv2t[ij];
        f_rij[ij] = rij_state_4[ij]
          - (1./rnn_star) * (rin_state_4[i]*rin_state_4[j]
                              - rin_state_2_3[i]*rin_state_2_3[j]);
      }
    }
  }
  else if (lambda_7_8 < 0 && lambda_9 >= 0) {
    if (z9 >= 1 && lambda_9_star < 0) {
      cs_real_t un  = 0.5*(un_r - sqrt(2*rnn_r));
      cs_real_t rnn = 0.5*un*un;

      *f_temp = c_temp_r - qqthetan_r * (sqrt(2.*rnn_r) - sqrt(2.*rnn));
      *f_var_temp =
        c_var_temp_r - qqthetan_r * qqthetan_r * (rnn_r - rnn);

      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cs_lnum_t i = iv2t[ij];
        cs_lnum_t j = jv2t[ij];
        f_rij[ij] = c_rij_r[ij] - qin_r[i] * qin_r[j] * (rnn_r - rnn);
      }
      for (cs_lnum_t i = 0; i < 3; i++) {
        f_vel[i] = c_vel_r[i] - qin_r[i] * (sqrt(2.*rnn_r) - sqrt(2.*rnn));
        f_qtheta[i] = c_qtheta_r[i] - qqthetan_r * qin_r[i]*(rnn_r - rnn);
      }
    }
    else {
      *f_temp = c_temp_r
        - _rij_godunov_h1(d_z9) * qqthetan_r * sqrt(2.*rnn_r);
      *f_var_temp =
        c_var_temp_r + (d_z9-1) * qqthetan_r * qqthetan_r * rnn_r;

      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cs_lnum_t i = iv2t[ij];
        cs_lnum_t j = jv2t[ij];
        f_rij[ij] = c_rij_r[ij] + (d_z9-1) * qin_r[i] * qin_r[j] * rnn_r;
      }
      for (cs_lnum_t i = 0; i < 3; i++) {
        f_vel[i] = c_vel_r[i]
          - _rij_godunov_h1(d_z9) * sqrt(2.*rnn_r) * qin_r[i];
        f_qtheta[i] = c_qtheta_r[i] + (d_z9-1) * qqthetan_r * rin_r[i];
      }
    }
  }
  else {
    *f_temp = c_temp_r;
    *f_var_temp = c_var_temp_r;
    for (cs_lnum_t i = 0; i < 3; i++) {
      f_vel[i] = c_vel_r[i];
      f_qtheta[i] = c_qtheta_r[i];
    }
    for (cs_lnum_t ij = 0; ij < 6; ij++)
      f_rij[ij] = c_rij_r[ij];
  }
}

static CS_F_HOST_DEVICE void
_rij_godunov_boundary_state(int                 bc_type,
                             const cs_real_t    *n,
                             const cs_real_3_t   c_vel,
                             const cs_real_6_t   c_rij,
                             const cs_real_3_t   coefa_vel,
                             const cs_real_33_t  coefb_vel,
                             const cs_real_6_t   coefa_rij,
                             const cs_real_66_t  coefb_rij,
                             cs_real_3_t         vel_ext,
                             cs_real_6_t         rij_ext)
{
  const int iv2t[6] = _IV2T;
  const int jv2t[6] = _JV2T;

  if (bc_type == CS_INLET) {

    cs_real_3_t vel_bc;
    cs_math_33_3_product(coefb_vel, c_vel, vel_bc);
    for (cs_lnum_t i = 0; i < 3; i++)
      vel_ext[i] = coefa_vel[i] + vel_bc[i];

    for (cs_lnum_t ij = 0; ij < 6; ij++) {
      cs_real_t s = 0.;
      for (cs_lnum_t kl = 0; kl < 6; kl++)
        s += coefb_rij[ij][kl] * c_rij[kl];
      rij_ext[ij] = coefa_rij[ij] + s;
    }
  }
  else if (bc_type == CS_SYMMETRY) {

    cs_real_t un = cs_math_3_dot_product(c_vel, n);
    for (cs_lnum_t i = 0; i < 3; i++)
      vel_ext[i] = c_vel[i] - 2. * un * n[i];

    cs_real_3_t rin;
    cs_math_sym_33_3_product(c_rij, n, rin);
    cs_real_t rnn = cs_math_3_dot_product(rin, n);

    for (cs_lnum_t ij = 0; ij < 6; ij++) {
      cs_lnum_t i = iv2t[ij];
      cs_lnum_t j = jv2t[ij];
      rij_ext[ij] = c_rij[ij]
        - 2.*rin[i]*n[j] - 2.*rin[j]*n[i] + 4.*rnn*n[i]*n[j];
    }
  }
  else {
    for (cs_lnum_t i = 0; i < 3; i++)
      vel_ext[i] = c_vel[i];
    for (cs_lnum_t ij = 0; ij < 6; ij++)
      rij_ext[ij] = c_rij[ij];
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Thermal extension of _rij_godunov_boundary_state: builds the
 *        exterior state for {u, R, T, q_theta} at a boundary face.
 *
 * The {u, R} part is delegated to _rij_godunov_boundary_state
 * unchanged. For CS_INLET, temperature and temperature variance use
 * the same general (coefa + coefb . cell_value) reconstruction as R;
 * the turbulent heat flux, a vector like velocity, uses the same
 * matrix form as coefb_vel. For CS_SYMMETRY, temperature and its
 * variance (scalars) are extrapolated (zero-gradient, the standard
 * choice for a scalar at a symmetry plane), while q_theta is mirrored
 * like a vector (odd normal component, even tangential components),
 * exactly as velocity is. Any other boundary type: constant
 * extrapolation, as for {u, R}.
 *
 * \param[in]   bc_type        boundary condition type for this face
 * \param[in]   n              unit face normal
 * \param[in]   c_vel          interior cell velocity
 * \param[in]   c_rij          interior cell Rij
 * \param[in]   c_temp         interior cell temperature
 * \param[in]   c_var_temp     interior cell temperature variance
 * \param[in]   c_qtheta       interior cell turbulent heat flux
 * \param[in]   coefa_vel      velocity boundary coefficient a
 * \param[in]   coefb_vel      velocity boundary coefficient b
 * \param[in]   coefa_rij      Rij boundary coefficient a
 * \param[in]   coefb_rij      Rij boundary coefficient b
 * \param[in]   coefa_temp     temperature boundary coefficient a
 * \param[in]   coefb_temp     temperature boundary coefficient b
 * \param[in]   coefa_var_temp temperature variance boundary coefficient a
 * \param[in]   coefb_var_temp temperature variance boundary coefficient b
 * \param[in]   coefa_qtheta   turbulent heat flux boundary coefficient a
 * \param[in]   coefb_qtheta   turbulent heat flux boundary coefficient b
 * \param[out]  vel_ext        exterior velocity state
 * \param[out]  rij_ext        exterior Rij state
 * \param[out]  temp_ext       exterior temperature state
 * \param[out]  var_temp_ext   exterior temperature variance state
 * \param[out]  qtheta_ext     exterior turbulent heat flux state
 */
/*----------------------------------------------------------------------------*/

static CS_F_HOST_DEVICE void
_rit_godunov_boundary_state(int                 bc_type,
                             const cs_real_t    *n,
                             const cs_real_3_t   c_vel,
                             const cs_real_6_t   c_rij,
                             cs_real_t           c_temp,
                             cs_real_t           c_var_temp,
                             const cs_real_3_t   c_qtheta,
                             const cs_real_3_t   coefa_vel,
                             const cs_real_33_t  coefb_vel,
                             const cs_real_6_t   coefa_rij,
                             const cs_real_66_t  coefb_rij,
                             cs_real_t           coefa_temp,
                             cs_real_t           coefb_temp,
                             cs_real_t           coefa_var_temp,
                             cs_real_t           coefb_var_temp,
                             const cs_real_3_t   coefa_qtheta,
                             const cs_real_33_t  coefb_qtheta,
                             cs_real_3_t         vel_ext,
                             cs_real_6_t         rij_ext,
                             cs_real_t          *temp_ext,
                             cs_real_t          *var_temp_ext,
                             cs_real_3_t         qtheta_ext)
{
  _rij_godunov_boundary_state(bc_type, n, c_vel, c_rij,
                               coefa_vel, coefb_vel, coefa_rij, coefb_rij,
                               vel_ext, rij_ext);

  if (bc_type == CS_INLET) {

    *temp_ext = coefa_temp + coefb_temp * c_temp;
    *var_temp_ext = coefa_var_temp + coefb_var_temp * c_var_temp;

    cs_real_3_t qtheta_bc;
    cs_math_33_3_product(coefb_qtheta, c_qtheta, qtheta_bc);
    for (cs_lnum_t i = 0; i < 3; i++)
      qtheta_ext[i] = coefa_qtheta[i] + qtheta_bc[i];
  }
  else if (bc_type == CS_SYMMETRY) {

    *temp_ext = c_temp;
    *var_temp_ext = c_var_temp;

    cs_real_t qn = cs_math_3_dot_product(c_qtheta, n);
    for (cs_lnum_t i = 0; i < 3; i++)
      qtheta_ext[i] = c_qtheta[i] - 2. * qn * n[i];
  }
  else {
    *temp_ext = c_temp;
    *var_temp_ext = c_var_temp;
    for (cs_lnum_t i = 0; i < 3; i++)
      qtheta_ext[i] = c_qtheta[i];
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute, once per time step, the exact Riemann interface state
 *        for the coupled {u, R} system on every interior and boundary
 *        face, and store it in the shared fields "i_velocity",
 *        "i_reynolds_stress", "b_velocity", "b_reynolds_stress"
 *        (these fields are created in cs_setup.cpp when
 *        rij_discretization_scheme == CS_RIJ_SCHEME_GODUNOV).
 *
 * Both the momentum equation's div(R) term (_div_rij, this file) and
 * the Rij transport equation's own convection + production terms
 * (cs_turbulence_rij.cpp) read from these fields rather than
 * recomputing the Riemann problem themselves. This guarantees that
 * every operator that needs an "interface R" or "interface u" uses
 * the SAME discrete value -- consistency between operators, by
 * construction, rather than each operator using whatever state
 * happens to be freshest at its own point in the time step.
 *
 * Called once from cs_solve_all.cpp, before cs_solve_navier_stokes(),
 * i.e. before either consumer has updated its own field for this time
 * step -- so ->val for both velocity and Rij, read here, is
 * unambiguously "the fully converged state from the end of the
 * previous time step" for both fields alike.
 */
/*----------------------------------------------------------------------------*/

/*----------------------------------------------------------------------------*/

void
cs_turbulence_rij_godunov_interface_states(void)
{
  const cs_mesh_t *m = cs_glob_mesh;
  const cs_mesh_quantities_t *mq = cs_glob_mesh_quantities;

  const cs_lnum_2_t *i_face_cells = (const cs_lnum_2_t *)m->i_face_cells;
  const cs_lnum_t   *b_face_cells = m->b_face_cells;

  const cs_real_3_t *i_face_u_normal
    = (const cs_real_3_t *)mq->i_face_u_normal;
  const cs_real_3_t *b_face_u_normal
    = (const cs_real_3_t *)mq->b_face_u_normal;

  const cs_real_3_t *c_vel = (const cs_real_3_t *)CS_F_(vel)->val;
  const cs_real_6_t *c_rij = (const cs_real_6_t *)CS_F_(rij)->val;

  const cs_real_3_t *coefa_vel =
    (const cs_real_3_t *)CS_F_(vel)->bc_coeffs->a;
  const cs_real_33_t *coefb_vel =
    (const cs_real_33_t *)CS_F_(vel)->bc_coeffs->b;
  const cs_real_6_t *coefa_rij =
    (const cs_real_6_t *)CS_F_(rij)->bc_coeffs->a;
  const cs_real_66_t *coefb_rij =
    (const cs_real_66_t *)CS_F_(rij)->bc_coeffs->b;

  const int *bc_type = cs_glob_bc_type;

  cs_real_3_t *i_vel = (cs_real_3_t *) cs_field("i_velocity")->val;
  cs_real_6_t *i_rij
    = (cs_real_6_t *) cs_field("i_reynolds_stress")->val;
  cs_real_3_t *b_vel = (cs_real_3_t *) cs_field("b_velocity")->val;
  cs_real_6_t *b_rij
    = (cs_real_6_t *) cs_field("b_reynolds_stress")->val;

  cs_real_t *i_z1 = cs_field("algo:i_rij_z1")->val;
  cs_real_t *b_z1 = cs_field("algo:b_rij_z1")->val;

  cs_dispatch_context ctx;

  ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {

    cs_lnum_t c_id_l = i_face_cells[face_id][0];
    cs_lnum_t c_id_r = i_face_cells[face_id][1];

    const cs_real_t *n = i_face_u_normal[face_id];

    i_z1[face_id] = _rij_godunov_riemann(n,
                                         c_vel[c_id_l], c_rij[c_id_l],
                                         c_vel[c_id_r], c_rij[c_id_r],
                                         i_vel[face_id], i_rij[face_id]);
  });

  ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {

    cs_lnum_t c_id = b_face_cells[face_id];

    const cs_real_t *n = b_face_u_normal[face_id];

    cs_real_3_t vel_ext;
    cs_real_6_t rij_ext;

    _rij_godunov_boundary_state(bc_type[face_id], n,
                                 c_vel[c_id], c_rij[c_id],
                                 coefa_vel[face_id], coefb_vel[face_id],
                                 coefa_rij[face_id], coefb_rij[face_id],
                                 vel_ext, rij_ext);

    b_z1[face_id] = _rij_godunov_riemann(n,
                                         c_vel[c_id], c_rij[c_id],
                                         vel_ext, rij_ext,
                                         b_vel[face_id], b_rij[face_id]);
  });

  ctx.wait();
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute, once per time step, the exact Riemann interface state
 *        for the scalar system on every interior and boundary face.
 */
/*----------------------------------------------------------------------------*/

void
cs_turbulence_rij_godunov_interface_states_scalar(cs_field_t *f)
{
  const cs_mesh_t *m = cs_glob_mesh;
  const cs_mesh_quantities_t *mq = cs_glob_mesh_quantities;

  const cs_lnum_2_t *i_face_cells = (const cs_lnum_2_t *)m->i_face_cells;
  const cs_lnum_t   *b_face_cells = m->b_face_cells;

  const cs_real_3_t *i_face_u_normal
    = (const cs_real_3_t *)mq->i_face_u_normal;
  const cs_real_3_t *b_face_u_normal
    = (const cs_real_3_t *)mq->b_face_u_normal;

  const cs_real_3_t *c_vel = (const cs_real_3_t *)CS_F_(vel)->val;
  const cs_real_6_t *c_rij = (const cs_real_6_t *)CS_F_(rij)->val;

  cs_real_3_t *i_vel = (cs_real_3_t *) cs_field("i_velocity")->val;
  cs_real_6_t *i_rij
    = (cs_real_6_t *) cs_field("i_reynolds_stress")->val;
  cs_real_3_t *b_vel = (cs_real_3_t *) cs_field("b_velocity")->val;
  cs_real_6_t *b_rij
    = (cs_real_6_t *) cs_field("b_reynolds_stress")->val;

  const cs_real_t *i_z1 = cs_field("algo:i_rij_z1")->val;
  const cs_real_t *b_z1 = cs_field("algo:b_rij_z1")->val;

  std::string i_name = std::string("i_") + f->name;
  std::string b_name = std::string("b_") + f->name;
  std::string i_var_name = std::string("i_") + f->name + "_variance";
  std::string b_var_name = std::string("b_") + f->name + "_variance";
  std::string i_tf_name = std::string("i_") + f->name + "_turbulent_flux";
  std::string b_tf_name = std::string("b_") + f->name + "_turbulent_flux";

  cs_real_t   *i_temp = cs_field(i_name.c_str())->val;
  cs_real_t   *b_temp = cs_field(b_name.c_str())->val;
  cs_real_t   *i_var_temp = cs_field(i_var_name.c_str())->val;
  cs_real_t   *b_var_temp = cs_field(b_var_name.c_str())->val;
  cs_real_3_t *i_qtheta = (cs_real_3_t *)cs_field(i_tf_name.c_str())->val;
  cs_real_3_t *b_qtheta = (cs_real_3_t *)cs_field(b_tf_name.c_str())->val;

  const cs_real_t *c_temp = f->val;
  const cs_real_3_t *c_qtheta = nullptr;
  const cs_field_t *f_qtheta =
    cs_field_by_composite_name_try(f->name, "turbulent_flux");
  if (f_qtheta != nullptr)
    c_qtheta = (const cs_real_3_t *)f_qtheta->val;

  const cs_real_t *c_var_temp = nullptr;
  const cs_field_t *f_var_temp = cs_field_get_variance(f);
  if (f_var_temp != nullptr)
    c_var_temp = f_var_temp->val;

  /* Retrieve BC boundary coefficients */
  const cs_real_t  *coefa_temp = f->bc_coeffs->a;
  const cs_real_t  *coefb_temp = f->bc_coeffs->b;
  const cs_real_t  *coefa_var_temp =
    (f_var_temp != nullptr) ? f_var_temp->bc_coeffs->a : nullptr;
  const cs_real_t  *coefb_var_temp =
    (f_var_temp != nullptr) ? f_var_temp->bc_coeffs->b : nullptr;
  const cs_real_3_t  *coefa_qtheta = (f_qtheta != nullptr) ?
    (const cs_real_3_t *)f_qtheta->bc_coeffs->a : nullptr;
  const cs_real_33_t *coefb_qtheta = (f_qtheta != nullptr) ?
    (const cs_real_33_t *)f_qtheta->bc_coeffs->b : nullptr;

  const int *bc_type = cs_glob_bc_type;
  const cs_real_3_t *coefa_vel
    = (const cs_real_3_t *)CS_F_(vel)->bc_coeffs->a;
  const cs_real_33_t *coefb_vel
    = (const cs_real_33_t *)CS_F_(vel)->bc_coeffs->b;
  const cs_real_6_t *coefa_rij
    = (const cs_real_6_t *)CS_F_(rij)->bc_coeffs->a;
  const cs_real_66_t *coefb_rij =
    (const cs_real_66_t *)CS_F_(rij)->bc_coeffs->b;

  cs_dispatch_context ctx;

  ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
    const cs_lnum_t c_id_l = i_face_cells[face_id][0];
    const cs_lnum_t c_id_r = i_face_cells[face_id][1];

    const cs_real_t *n = i_face_u_normal[face_id];
    const cs_real_t qtheta_zero[3] = {0., 0., 0.};

    _rit_godunov_riemann(n,
                          c_vel[c_id_l], c_rij[c_id_l],
                          c_vel[c_id_r], c_rij[c_id_r],
                          c_temp[c_id_l],
                          c_var_temp ? c_var_temp[c_id_l] : 0.,
                          c_qtheta ? c_qtheta[c_id_l] : qtheta_zero,
                          c_temp[c_id_r],
                          c_var_temp ? c_var_temp[c_id_r] : 0.,
                          c_qtheta ? c_qtheta[c_id_r] : qtheta_zero,
                          i_z1[face_id],
                          i_vel[face_id], i_rij[face_id],
                          &i_temp[face_id],
                          i_var_temp ? &i_var_temp[face_id] : nullptr,
                          i_qtheta ? i_qtheta[face_id] : nullptr);
  });

  ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
    const cs_lnum_t c_id = b_face_cells[face_id];

    const cs_real_t *n = b_face_u_normal[face_id];
    const cs_real_t qtheta_zero[3] = {0., 0., 0.};
    const cs_real_t qtheta_zero_33[3][3] = {{0., 0., 0.},
                                            {0., 0., 0.},
                                            {0., 0., 0.}};

    cs_real_3_t vel_ext;
    cs_real_6_t rij_ext;
    cs_real_t temp_ext = 0., var_temp_ext = 0.;
    cs_real_3_t qtheta_ext = {0., 0., 0.};

    _rit_godunov_boundary_state(bc_type[face_id], n,
                                 c_vel[c_id], c_rij[c_id],
                                 c_temp[c_id],
                                 c_var_temp ? c_var_temp[c_id] : 0.,
                                 c_qtheta ? c_qtheta[c_id] : qtheta_zero,
                                 coefa_vel[face_id], coefb_vel[face_id],
                                 coefa_rij[face_id], coefb_rij[face_id],
                                 coefa_temp[face_id], coefb_temp[face_id],
                                 coefa_var_temp ?
                                   coefa_var_temp[face_id] : 0.,
                                 coefb_var_temp ?
                                   coefb_var_temp[face_id] : 0.,
                                 coefa_qtheta ?
                                   coefa_qtheta[face_id] : qtheta_zero,
                                 coefb_qtheta ?
                                   coefb_qtheta[face_id] : qtheta_zero_33,
                                 vel_ext, rij_ext, &temp_ext, &var_temp_ext,
                                 qtheta_ext);

    _rit_godunov_riemann(n,
                          c_vel[c_id], c_rij[c_id],
                          vel_ext, rij_ext,
                          c_temp[c_id],
                          c_var_temp ? c_var_temp[c_id] : 0.,
                          c_qtheta ? c_qtheta[c_id] : qtheta_zero,
                          temp_ext, var_temp_ext, qtheta_ext,
                          b_z1[face_id],
                          b_vel[face_id], b_rij[face_id],
                          &b_temp[face_id],
                          b_var_temp ? &b_var_temp[face_id] : nullptr,
                          b_qtheta ? b_qtheta[face_id] : nullptr);
  });

  ctx.wait();
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief div(R) contribution (momentum equation), reading the
 *        precomputed interface state (see
 *        cs_turbulence_rij_godunov_interface_states) rather than
 *        recomputing the Riemann problem. Fills tflmas/tflmab with
 *        the SAME layout/convention as cs_tensor_face_flux, so that
 *        the existing cs_tensor_divergence(m, 1, tflmas, tflmab,
 *        cpro_divr) call in _div_rij can be reused unchanged.
 *
 * \param[in]   crom    density at cells
 * \param[in]   brom    density at boundary faces
 * \param[out]  tflmas  interior face tensor flux (contracted with n)
 * \param[out]  tflmab  boundary face tensor flux (contracted with n)
 */
/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the exact Riemann divergence of R flux.
 *
 * \param[in]   crom    density at cells
 * \param[in]   brom    density at boundary faces
 * \param[out]  tflmas  interior face tensor flux (contracted with n)
 * \param[out]  tflmab  boundary face tensor flux (contracted with n)
 */
/*----------------------------------------------------------------------------*/

void
cs_turbulence_rij_godunov_div_rij_flux(const cs_real_t  crom[],
                                       const cs_real_t  brom[],
                                       cs_real_3_t     *tflmas,
                                       cs_real_3_t     *tflmab)
{
  const cs_mesh_t *m = cs_glob_mesh;
  const cs_mesh_quantities_t *mq = cs_glob_mesh_quantities;

  const cs_lnum_2_t *i_face_cells = (const cs_lnum_2_t *)m->i_face_cells;

  const cs_real_3_t *i_face_normal = (const cs_real_3_t *)mq->i_face_normal;
  const cs_real_3_t *b_face_normal = (const cs_real_3_t *)mq->b_face_normal;

  const cs_real_t *weight = mq->weight;

  const cs_real_6_t *i_rij =
    (const cs_real_6_t *) cs_field("i_reynolds_stress")->val;
  const cs_real_6_t *b_rij =
    (const cs_real_6_t *) cs_field("b_reynolds_stress")->val;

  cs_dispatch_context ctx;

  ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {

    cs_lnum_t c_id_l = i_face_cells[face_id][0];
    cs_lnum_t c_id_r = i_face_cells[face_id][1];

    /* Face-interpolated density, as in the standard cs_tensor_face_flux
     * treatment (weight = geometric interpolation factor). */
    cs_real_t w = weight[face_id];
    cs_real_t rho_f = w * crom[c_id_l] + (1. - w) * crom[c_id_r];

    cs_real_3_t rin;
    cs_math_sym_33_3_product(i_rij[face_id], i_face_normal[face_id], rin);

    for (cs_lnum_t i = 0; i < 3; i++)
      tflmas[face_id][i] = rho_f * rin[i];
  });

  ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {

    cs_real_t rho_f = brom[face_id];

    cs_real_3_t rin;
    cs_math_sym_33_3_product(b_rij[face_id], b_face_normal[face_id], rin);

    for (cs_lnum_t i = 0; i < 3; i++)
      tflmab[face_id][i] = rho_f * rin[i];
  });

  ctx.wait();
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Algebraic equilibrium of the BFH closure with frame rotation.
 *
 * Same assumptions as \ref cs_turbulence_rij_bfh_equilibrium, with the
 * Coriolis terms C_ij = -2 Omega_k (eps_ikl R_lj + eps_jkl R_li) and
 * C_theta_i = -2 eps_ijk Omega_j u_k'theta' added to the second-moment
 * equations. In the local shear frame (s, t, z), with dU_s/dz > 0 and
 * equations normalized by k and P, the 6 stresses r_ij = R_ij / k and the
 * 3 heat fluxes (for dtheta/dz = 1) are solved by Newton iterations from
 * the non-rotating solution; beta2 = 3/4 C_2 lambda_min(r) by fixed point.
 *
 * \param[in]   rif  flux Richardson number (>= 0)
 * \param[in]   w    rotation vector times k / P in the (s, t, z) frame
 * \param[out]  st   beta2, r_s, r_t, r_z, r_sz (< 0), Pr_t
 * \param[out]  r    r_ss, r_tt, r_zz, r_st, r_tz, r_sz
 * \param[out]  ut   u_s'theta' / w'theta', u_t'theta' / w'theta'
 *
 * \return  true if a realizable solution exists
 */
/*----------------------------------------------------------------------------*/

bool
cs_turbulence_rij_bfh_equilibrium_rot(cs_real_t        rif,
                                      const cs_real_t  w[3],
                                      cs_real_t        st[6],
                                      cs_real_t        r[6],
                                      cs_real_t        ut[2])
{
  cs_real_t st0[6];
  if (!cs_turbulence_rij_bfh_equilibrium(rif, st0))
    return false;

  const cs_real_t c_r = cs_turb_crij1;
  const cs_real_t c_b_ref = cs_turb_crij3;
  const cs_real_t c_t3_ref = cs_turb_c3trit;
  const int cb_model = cs_glob_turb_rans_model->bfh_cb_model;
  /* beta2 of cs_turbulence_rij_bfh_equilibrium (form 0) */
  const cs_real_t beta2_iso = 0.5 * cs_turb_crij2;
  const cs_real_t c_t1 = cs_turb_c1trit;

  cs_real_t r_th = 0.5;
  const cs_field_t *f_th = cs_thermal_model_field();
  if (f_th != nullptr) {
    const cs_field_t *f_tv
      = cs_field_by_composite_name_try(f_th->name, "variance");
    if (f_tv != nullptr)
      r_th = f_tv->get_key_double("variance_dissipation");
  }

  const cs_real_t om = 1. - rif;

  /* Unknowns: r_ss, r_tt, r_zz, r_st, r_tz, r_sz, f_s, f_t, f_z, beta g.
     Non-rotating guess: f_z = -kappa_t = -r_sz^2 / Pr_t (N = 1),
     f_s from the closed form, beta g = -rif / f_z. */
  cs_real_t x[10];
  {
    const cs_real_t beta2 = st0[0];
    const cs_real_t c_b
      = (cb_model == 1) ? c_b_ref*beta2/beta2_iso : c_b_ref;
    const cs_real_t a_t = c_t1*om - beta2 + 0.5*c_b*rif;
    x[0] = st0[1]; x[1] = st0[2]; x[2] = st0[3];
    x[3] = 0.; x[4] = 0.; x[5] = st0[4];
    x[8] = -st0[4]*st0[4] / st0[5];
    x[6] = (st0[5] + 1. - beta2) / (a_t*st0[4]) * x[8];
    x[7] = 0.;
    x[9] = -rif / x[8];
  }

  /* index (i, j) -> symmetric storage (s, t, z) */
  const int sym[3][3] = {{0, 3, 5}, {3, 1, 4}, {5, 4, 2}};

  /* Levi-Civita symbol */
  auto lc = [](int i, int j, int k) -> cs_real_t {
    return 0.5 * (i - j) * (j - k) * (k - i);
  };

  auto residual = [&](const cs_real_t y[10], cs_real_t beta2, cs_real_t res[10])
  {
    const cs_real_t c_b
      = (cb_model == 1) ? c_b_ref*beta2/beta2_iso : c_b_ref;
    const cs_real_t c_t3
      = (cb_model == 1) ? c_t3_ref*beta2/beta2_iso : c_t3_ref;
    cs_real_t rr[3][3], f[3];
    for (int i = 0; i < 3; i++) {
      f[i] = y[6+i];
      for (int j = 0; j < 3; j++)
        rr[i][j] = y[sym[i][j]];
    }
    const cs_real_t s = -1. / y[5];          /* dU_s/dz, P = 1 */
    const cs_real_t bg = y[9];
    const cs_real_t g_k = bg * f[2];         /* B_k / P */
    const cs_real_t t2 = -2. * r_th * f[2] / om;  /* theta'^2, N = 1 */

    /* Stresses: s s, t t, s t, t z, s z equations */
    const int eqs[5][2] = {{0, 0}, {1, 1}, {0, 1}, {1, 2}, {0, 2}};
    for (int e = 0; e < 5; e++) {
      const int i = eqs[e][0], j = eqs[e][1];
      const cs_real_t d_ij = (i == j) ? 1. : 0.;
      const cs_real_t p_ij = -s * (rr[i][2]*(j == 0) + rr[j][2]*(i == 0));
      const cs_real_t dd_ij = -s * (rr[i][0]*(j == 2) + rr[j][0]*(i == 2));
      const cs_real_t g_ij = bg * ((i == 2)*f[j] + (j == 2)*f[i]);
      cs_real_t c_ij = 0.;
      for (int k = 0; k < 3; k++)
        for (int l = 0; l < 3; l++) {
          const cs_real_t e_ikl = lc(i, k, l);
          const cs_real_t e_jkl = lc(j, k, l);
          c_ij -= 2. * w[k] * (e_ikl*rr[l][j] + e_jkl*rr[l][i]);
        }
      res[e] =   p_ij + g_ij - c_r*om*(rr[i][j] - 2./3.*d_ij)
               - 2./3.*om*d_ij - beta2*(p_ij + dd_ij - 2.*rr[i][j])
               - c_b*(g_ij - rr[i][j]*g_k) + c_ij;
    }
    res[5] = rr[0][0] + rr[1][1] + rr[2][2] - 2.;

    /* Heat fluxes */
    for (int i = 0; i < 3; i++) {
      cs_real_t c_i = 0.;
      for (int j = 0; j < 3; j++)
        for (int k = 0; k < 3; k++)
          c_i -= 2. * lc(i, j, k) * w[j] * f[k];
      cs_real_t sf = 0.;           /* 2 S_ij f_j */
      if (i == 0) sf = s * f[2];
      if (i == 2) sf = s * f[0];
      res[6+i] =   -rr[i][2] - (i == 0)*s*f[2]
                 + (i == 2)*(1. - c_t3)*bg*t2
                 - c_t1*om*f[i] + beta2*sf + beta2*f[i]
                 + 0.5*c_b*g_k*f[i] + c_i;
    }
    res[9] = g_k + rif;
  };

  cs_real_t beta2 = st0[0];
  bool converged = false;

  for (int outer = 0; outer < 200 && !converged; outer++) {

    /* Newton with finite-difference Jacobian */
    for (int it = 0; it < 50; it++) {
      cs_real_t f0[10], jac[10][11];
      residual(x, beta2, f0);
      cs_real_t nrm = 0.;
      for (int i = 0; i < 10; i++)
        nrm = cs::max(nrm, cs::abs(f0[i]));
      if (nrm < 1.e-13)
        break;
      for (int j = 0; j < 10; j++) {
        cs_real_t xp[10], fp[10];
        for (int i = 0; i < 10; i++)
          xp[i] = x[i];
        const cs_real_t h = 1.e-7 * cs::max(cs::abs(x[j]), 1.e-3);
        xp[j] += h;
        residual(xp, beta2, fp);
        for (int i = 0; i < 10; i++)
          jac[i][j] = (fp[i] - f0[i]) / h;
      }
      for (int i = 0; i < 10; i++)
        jac[i][10] = -f0[i];
      /* Gaussian elimination with partial pivoting */
      for (int c = 0; c < 10; c++) {
        int p = c;
        for (int i = c+1; i < 10; i++)
          if (cs::abs(jac[i][c]) > cs::abs(jac[p][c]))
            p = i;
        if (cs::abs(jac[p][c]) < 1.e-30)
          return false;
        if (p != c)
          for (int j = 0; j < 11; j++) {
            const cs_real_t tmp = jac[c][j];
            jac[c][j] = jac[p][j];
            jac[p][j] = tmp;
          }
        for (int i = c+1; i < 10; i++) {
          const cs_real_t fac = jac[i][c] / jac[c][c];
          for (int j = c; j < 11; j++)
            jac[i][j] -= fac * jac[c][j];
        }
      }
      cs_real_t dx[10];
      for (int i = 9; i >= 0; i--) {
        cs_real_t sum = jac[i][10];
        for (int j = i+1; j < 10; j++)
          sum -= jac[i][j] * dx[j];
        dx[i] = sum / jac[i][i];
      }
      for (int i = 0; i < 10; i++)
        x[i] += dx[i];
    }

    const cs_real_t rm[6] = {x[0], x[1], x[2], x[3], x[4], x[5]};
    cs_real_t eig[3];
    _sym_33_eigen(rm, eig);
    const cs_real_t lambda_m = cs::min(eig[0], cs::min(eig[1], eig[2]));
    const cs_real_t beta2_n = 0.75 * cs_turb_crij2 * lambda_m;
    if (cs::abs(beta2_n - beta2) < 1.e-12)
      converged = true;
    else
      beta2 = 0.5*(beta2 + beta2_n);
  }

  if (!converged || !(x[5] < 0.) || !(x[8] < 0.) || !(x[2] > 0.))
    return false;

  for (int i = 0; i < 6; i++)
    r[i] = x[i];
  ut[0] = x[6] / x[8];
  ut[1] = x[7] / x[8];

  st[0] = beta2;
  st[1] = x[0];
  st[2] = x[1];
  st[3] = x[2];
  st[4] = x[5];
  st[5] = x[5]*x[5] / (-x[8]);   /* Pr_t = (r_sz^2 / s') / (-f_z), N = 1 */

  return true;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set the stable Monin-Obukhov universal functions consistent with
 *        the BFH closure, or the LRR closure with a SGDH heat flux for the
 *        other Rij models (CS_ATMO_UNIV_FN_USER).
 *
 * phi_h = Pr_t(Ri_f) phi_m, with Pr_t and phi_k = k / u*^2 = -1 / r_sz from
 * \ref cs_turbulence_rij_bfh_equilibrium or
 * \ref cs_turbulence_rij_lrr_equilibrium, and the critical flux Richardson
 * number Ri_f_cr = (C_e2 - C_e1) / (C_e2 - C_e3) of the epsilon equation
 * (C_e3 = 0 unless dissip_buo_mdl = 1). phi_m is given by:
 * - mode 0: phi_m = 1 + zeta / Ri_f_cr (exact z-less asymptote);
 * - mode 2: as mode 1 with the Daly-Harlow diffusivity of epsilon, C_mu
 *   replaced by C_s R_zz / k of the algebraic state;
 * - mode 1: the stationary epsilon equation with Shir diffusion coupled to
 *   the algebraic state (Balvet et al.), in e = (1 - Ri_f) / Ri_f:
 *     d/dzeta [ (C_mu / sigma_eps) phi_k^2 d(ln e)/dzeta ]
 *       + e^2 / (kappa^2 phi_k) [ (C_e1 - C_e3 Ri_f) / (1 - Ri_f) - C_e2 ]
 *       = 0,
 *   with e = 1 / zeta_min at the bottom and no flux at the top, solved by
 *   Newton iterations on a geometric grid; phi_m = zeta (1 + e).
 * The turbulence constants (C_e1, C_e2, C_mu, sigma_eps of epsilon, BFH
 * constants) must be set before the call.
 *
 * \param[in]  mode      0: linear, 1: Balvet et al., 2: Balvet et al. with
 *                       the Daly-Harlow diffusivity
 * \param[in]  n         number of points (cells) in zeta
 * \param[in]  zeta_min  lower bound in zeta (neutral limit)
 * \param[in]  zeta_max  upper bound in zeta (z-less limit)
 */
/*----------------------------------------------------------------------------*/

void
cs_turbulence_rij_bfh_set_univ_fn(int        mode,
                                  int        n,
                                  cs_real_t  zeta_min,
                                  cs_real_t  zeta_max)
{
  const cs_real_t ce1 = cs_turb_ce1, ce2 = cs_turb_ce2;
  const cs_real_t ce3_s
    = (cs_glob_turb_rans_model->dissip_buo_mdl == 1) ? cs_turb_ce3 : 0.;
  const cs_real_t kappa = cs_turb_xkappa;
  const cs_real_t rif_cr = (ce2 - ce1) / (ce2 - ce3_s);
  const bool is_bfh = (cs_glob_turb_model->model == CS_TURB_RIJ_EPSILON_BFH);

  /* Table of the algebraic state on [0, Ri_f_cr]: phi_k, Pr_t, R_zz / k */
  const int n_t = 2001;
  cs_real_t *t_phik, *t_prt, *t_rz;
  CS_MALLOC(t_phik, n_t, cs_real_t);
  CS_MALLOC(t_prt, n_t, cs_real_t);
  CS_MALLOC(t_rz, n_t, cs_real_t);
  for (int i = 0; i < n_t; i++) {
    cs_real_t st[6];
    const cs_real_t rif = rif_cr * i / (n_t - 1);
    const bool ok = (is_bfh) ?
      cs_turbulence_rij_bfh_equilibrium(rif, st) :
      cs_turbulence_rij_lrr_equilibrium(rif, st);
    if (!ok)
      bft_error(__FILE__, __LINE__, 0,
                _("%s algebraic state: no solution for Ri_f = %g\n"
                  "(Ri_f_cr = %g from the epsilon constants)."),
                (is_bfh) ? "BFH" : "LRR", rif, rif_cr);
    t_phik[i] = -1. / st[4];
    t_prt[i] = st[5];
    t_rz[i] = st[3];
  }
  auto state = [&](cs_real_t rif, cs_real_t *phik, cs_real_t *prt) {
    const cs_real_t x = cs::min(cs::max(rif, 0.), rif_cr) / rif_cr * (n_t - 1);
    const int i = cs::min(static_cast<int>(x), n_t - 2);
    const cs_real_t f = x - i;
    *phik = t_phik[i] + f*(t_phik[i+1] - t_phik[i]);
    *prt = t_prt[i] + f*(t_prt[i+1] - t_prt[i]);
  };
  auto state_rz = [&](cs_real_t rif) {
    const cs_real_t x = cs::min(cs::max(rif, 0.), rif_cr) / rif_cr * (n_t - 1);
    const int i = cs::min(static_cast<int>(x), n_t - 2);
    const cs_real_t f = x - i;
    return t_rz[i] + f*(t_rz[i+1] - t_rz[i]);
  };

  cs_real_t *zf, *zc, *u;
  CS_MALLOC(zf, n+1, cs_real_t);
  CS_MALLOC(zc, n, cs_real_t);
  CS_MALLOC(u, n, cs_real_t);

  const cs_real_t lr = log(zeta_max / zeta_min);
  for (int j = 0; j <= n; j++)
    zf[j] = zeta_min * exp(lr * j / n);
  for (int i = 0; i < n; i++)
    zc[i] = sqrt(zf[i] * zf[i+1]);

  /* u = ln e, e = phi_m / zeta - 1; linear guess */
  const cs_real_t u_min = log((1. - rif_cr) / rif_cr) + 1.e-10;
  for (int i = 0; i < n; i++)
    u[i] = cs::max(log(1. / zc[i] + 1. / rif_cr - 1.), u_min);

  int it = 0;
  cs_real_t du_max = 0.;

  if (mode == 1 || mode == 2) {

    const cs_real_t sig_e = CS_F_(eps)->get_key_double("turbulent_schmidt");
    const cs_real_t cmu_ov_sig = cs_turb_cmu / sig_e;
    /* Daly-Harlow diffusivity C_s k R_zz / (eps sigma_eps) of epsilon:
       C_mu replaced by C_s R_zz / k of the algebraic state */
    const bool is_dh = (mode == 2);
    const cs_real_t cs_ov_sig = cs_turb_csrij / sig_e;
    const cs_real_t u_b = log(1. / zeta_min);

    cs_real_t *du, *res, *res_p, *a, *s, *jl, *jd, *ju;
    CS_MALLOC(du, n, cs_real_t);
    CS_MALLOC(res, n, cs_real_t);
    CS_MALLOC(res_p, n, cs_real_t);
    CS_MALLOC(a, n, cs_real_t);
    CS_MALLOC(s, n, cs_real_t);
    CS_MALLOC(jl, n, cs_real_t);
    CS_MALLOC(jd, n, cs_real_t);
    CS_MALLOC(ju, n, cs_real_t);

    auto terms = [&](cs_real_t uu, cs_real_t *diff, cs_real_t *src) {
      const cs_real_t e = exp(uu);
      const cs_real_t rif = 1. / (1. + e);
      cs_real_t phik, prt;
      state(rif, &phik, &prt);
      const cs_real_t g = (ce1 - ce3_s * rif) / (1. - rif) - ce2;
      *diff = (is_dh) ?
        cs_ov_sig * state_rz(rif) * phik * phik : cmu_ov_sig * phik * phik;
      *src = e * e * g / (kappa * kappa * phik);
    };

    auto residual = [&](const cs_real_t uu[], cs_real_t r[]) {
      for (int i = 0; i < n; i++)
        terms(uu[i], a + i, s + i);
      cs_real_t a_b, s_b;
      terms(u_b, &a_b, &s_b);
      for (int i = 0; i < n; i++) {
        const cs_real_t f_m = (i == 0) ?
            0.5*(a_b + a[0]) * (uu[0] - u_b) / (zc[0] - zf[0])
          : 0.5*(a[i-1] + a[i]) * (uu[i] - uu[i-1]) / (zc[i] - zc[i-1]);
        const cs_real_t f_p = (i == n-1) ?
          0. : 0.5*(a[i] + a[i+1]) * (uu[i+1] - uu[i]) / (zc[i+1] - zc[i]);
        r[i] = f_p - f_m + s[i] * (zf[i+1] - zf[i]);
      }
    };

    residual(u, res);
    for (it = 0; it < 200; it++) {

      /* Tridiagonal Jacobian, three colors of perturbation */
      const cs_real_t h = 1.e-7;
      for (int color = 0; color < 3; color++) {
        for (int i = color; i < n; i += 3)
          u[i] += h;
        residual(u, res_p);
        for (int i = color; i < n; i += 3) {
          u[i] -= h;
          jd[i] = (res_p[i] - res[i]) / h;
          if (i > 0)
            ju[i-1] = (res_p[i-1] - res[i-1]) / h;
          if (i < n-1)
            jl[i+1] = (res_p[i+1] - res[i+1]) / h;
        }
      }

      /* Thomas algorithm */
      for (int i = 0; i < n; i++)
        du[i] = -res[i];
      for (int i = 1; i < n; i++) {
        const cs_real_t m = jl[i] / jd[i-1];
        jd[i] -= m * ju[i-1];
        du[i] -= m * du[i-1];
      }
      du[n-1] /= jd[n-1];
      for (int i = n-2; i >= 0; i--)
        du[i] = (du[i] - ju[i] * du[i+1]) / jd[i];

      /* Damped update with Ri_f <= Ri_f_cr */
      cs_real_t r0 = 0.;
      for (int i = 0; i < n; i++)
        r0 = cs::max(r0, cs::abs(res[i]));
      cs_real_t lambda = 1.;
      for (int ls = 0; ls < 20; ls++) {
        for (int i = 0; i < n; i++)
          res_p[i] = cs::max(u[i] + lambda * du[i], u_min);
        residual(res_p, jl);
        cs_real_t r1 = 0.;
        for (int i = 0; i < n; i++)
          r1 = cs::max(r1, cs::abs(jl[i]));
        if (r1 < r0 || ls == 19)
          break;
        lambda *= 0.5;
      }
      du_max = 0.;
      for (int i = 0; i < n; i++) {
        du_max = cs::max(du_max, cs::abs(res_p[i] - u[i]));
        u[i] = res_p[i];
      }
      residual(u, res);
      if (du_max < 1.e-11)
        break;
    }

    CS_FREE(du);
    CS_FREE(res);
    CS_FREE(res_p);
    CS_FREE(a);
    CS_FREE(s);
    CS_FREE(jl);
    CS_FREE(jd);
    CS_FREE(ju);
  }

  /* Register phi_m = zeta (1 + e), phi_h = Pr_t phi_m */
  cs_real_t *phim_t, *phih_t;
  CS_MALLOC(phim_t, n, cs_real_t);
  CS_MALLOC(phih_t, n, cs_real_t);
  for (int i = 0; i < n; i++) {
    const cs_real_t e = exp(u[i]);
    cs_real_t phik, prt;
    state(1. / (1. + e), &phik, &prt);
    phim_t[i] = zc[i] * (1. + e);
    phih_t[i] = prt * phim_t[i];
  }
  cs_atmo_set_univ_fn_user(n, zc, phim_t, phih_t);
  cs_atmo_option_t *aopt = cs_glob_atmo_option;
  aopt->meteo_phim_s = CS_ATMO_UNIV_FN_USER;
  aopt->meteo_phih_s = CS_ATMO_UNIV_FN_USER;

  bft_printf(_("%s stable universal functions (%s): Ri_f_cr = %g,"
               " %d points, zeta in [%g, %g]"),
             (is_bfh) ? "BFH" : "LRR",
             (mode == 2) ? "Balvet et al., Daly-Harlow"
             : ((mode == 1) ? "Balvet et al." : "1 + zeta / Ri_f_cr"),
             rif_cr, n, zeta_min, zeta_max);
  if (mode == 1 || mode == 2)
    bft_printf(_(", %d Newton iterations, max |d ln e| = %e"), it, du_max);
  bft_printf("\n");

  CS_FREE(phim_t);
  CS_FREE(phih_t);
  CS_FREE(zf);
  CS_FREE(zc);
  CS_FREE(u);
  CS_FREE(t_phik);
  CS_FREE(t_prt);
  CS_FREE(t_rz);
}
