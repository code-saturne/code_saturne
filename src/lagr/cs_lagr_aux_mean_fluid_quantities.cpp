/*============================================================================
 * Methods for auxiliary mean fluid quantities (Lagrangian time and gradients)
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

/*============================================================================
 * Functions dealing with auxiliary mean fluid quantities
 *============================================================================*/

#include "base/cs_defs.h"

/*----------------------------------------------------------------------------
 * Standard C library headers
 *----------------------------------------------------------------------------*/

#include <limits.h>
#include <stdio.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <ctype.h>
#include <float.h>
#include <assert.h>

/*----------------------------------------------------------------------------
 *  Local headers
 *----------------------------------------------------------------------------*/

#include "base/cs_array.h"
#include "base/cs_boundary_conditions.h"
#include "alge/cs_balance.h"
#include "alge/cs_face_viscosity.h"
#include "base/cs_dispatch.h"
#include "base/cs_field.h"
#include "base/cs_field_default.h"
#include "base/cs_field_operator.h"
#include "base/cs_field_pointer.h"
#include "base/cs_log.h"
#include "base/cs_math.h"
#include "base/cs_profiling.h"
#include "base/cs_mem.h"
#include "base/cs_parall.h"
#include "base/cs_prototypes.h"
#include "cdo/cs_domain.h"
#include "gui/cs_gui.h"
#include "lagr/cs_lagr.h"
#include "lagr/cs_lagr_tracking.h"
#include "lagr/cs_lagr_stat.h"
#include "mesh/cs_mesh.h"
#include "mesh/cs_mesh_adjacencies.h"
#include "mesh/cs_mesh_quantities.h"
#include "base/cs_parameters.h"
#include "base/cs_physical_constants.h"
#include "pprt/cs_physical_model.h"
#include "turb/cs_turbulence_model.h"
#include "base/cs_velocity_pressure.h"
#include "turb/cs_turbulence_model.h"
#include "turb/cs_les_balance.h"
#include "turb/cs_turbulence_rij.h"

/*----------------------------------------------------------------------------
 *  Header for the current file
 *----------------------------------------------------------------------------*/

#include "lagr/cs_lagr_aux_mean_fluid_quantities.h"

/*----------------------------------------------------------------------------*/

/*! \cond (DOXYGEN_SHOULD_SKIP_THIS) */

/*============================================================================
 * Static global variables
 *============================================================================*/

/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*=============================================================================
 * Private function definitions
 *============================================================================*/

 /*----------------------------------------------------------------------------*/
   /*!
   * \brief Create a field name based on a radical and a phase, scalar, or a
   *        non condensable index.
   *
   * \param[in]  field_radical  pointer to a string containing the radical
   * \param[in]  index  int containing an index value
   *
   * \return field_name  pointer to a string containing the constructed field name
   */
 /*----------------------------------------------------------------------------*/

/* This function is also defined in cs_lagr.c ... we can define it in cs_lagr.h and
call it here if really needed */

static char *
_field_name_aux(const char *field_radical, const int index)
{
  char *field_name;
  if (index > -1) {
    CS_MALLOC(field_name, strlen(field_radical) + 2 + 1, char);
    sprintf(field_name, "%s_%1d", field_radical, index + 1);
  } else {
    CS_MALLOC(field_name, strlen(field_radical) + 1, char);
    sprintf(field_name, "%s", field_radical);
  }
  return field_name;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Eigen decomposition of a symmetric tensor stored as
 *        (xx, yy, zz, xy, yz, xz).
 *
 * \param[in]   s        symmetric tensor
 * \param[out]  eig_val  eigenvalues (ascending order)
 * \param[out]  eig_vec  eigenvectors, eig_vec[i][k] is component i of
 *                       eigenvector k
 */
/*----------------------------------------------------------------------------*/

static void
_sym_33_eig(const cs_real_t  s[6],
            cs_real_t        eig_val[3],
            cs_real_t        eig_vec[3][3])
{
  const cs_real_t m[3][3] = {{s[0], s[3], s[5]},
                             {s[3], s[1], s[4]},
                             {s[5], s[4], s[2]}};

  cs_real_t s_norm = 0.;
  for (int i = 0; i < 6; i++)
    s_norm += cs_math_pow2(s[i]);

  cs_math_33_eig_val_vec(m, 1.e-14 * sqrt(s_norm), eig_val, eig_vec);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the viscous diffusion of the Reynolds stresses
 *        \f$ \tens{D}^\nu = \divs (\nu \grad \tens{R}) \f$ and the
 *        diffusion tensor of the velocity seen.
 *
 * The whole \f$ \tens{D}^\nu \f$ is put in the diffusion tensor,
 * \f$ \tens{B}\tens{B}^T = \frac{2}{3}(C_R-1)\varepsilon \tens{I}
 * + \tens{D}^\nu \f$, the Rotta constant being raised locally to
 * \f$ 1 - \frac{3}{2\varepsilon}\lambda_{\min}(\tens{D}^\nu) \f$ where
 * needed for \f$ \tens{B}\tens{B}^T \f$ to be positive semi-definite.
 * The diffusion tensor is stored for post-processing only: the particle
 * integration rebuilds it with the diffusion coefficient actually used.
 *
 * \param[in]  phase_id  carrier phase id
 */
/*----------------------------------------------------------------------------*/

static void
_compute_viscous_rij(int  phase_id)
{
  const cs_mesh_t *m = cs_glob_mesh;
  cs_mesh_quantities_t *mq = cs_glob_mesh_quantities;
  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;

  cs_lagr_extra_module_t *extra = cs_glob_lagr_extra_module + phase_id;

  cs_field_t *f_rij = extra->cvar_rij;
  assert(f_rij != nullptr);

  cs_real_6_t *d_nu = (cs_real_6_t *)
    cs_field_by_name("lagr_rij_viscous_diffusion")->val;
  cs_real_6_t *d_nu_b = (cs_real_6_t *)extra->rij_visc_noise->val;

  /* Molecular diffusion only, with a scalar viscosity */

  cs_equation_param_t eqp_loc = *cs_field_get_equation_param_const(f_rij);
  eqp_loc.iconv = 0;
  eqp_loc.idiff = 1;
  eqp_loc.idifft = 0;
  eqp_loc.idften = CS_ISOTROPIC_DIFFUSION;

  cs_array<cs_real_t> i_visc(m->n_i_faces);
  cs_array<cs_real_t> b_visc(m->n_b_faces);

  cs_face_viscosity(m,
                    mq,
                    eqp_loc.imvisf,
                    extra->viscl->val,
                    i_visc.data(),
                    b_visc.data());

  cs_array_2d<cs_real_t> rhs(n_cells_ext, 6);
  cs_array_real_fill_zero(6*n_cells_ext, rhs.data());

  /* rhs = div(mu grad R) integrated over the cell */
  cs_balance_tensor(cs_glob_time_step_options->idtvar,
                    f_rij->id,
                    0, /* imasac */
                    1, /* inc */
                    &eqp_loc,
                    (cs_real_6_t *)f_rij->val,
                    (const cs_real_6_t *)f_rij->val_pre,
                    f_rij->bc_coeffs,
                    nullptr, /* i_massflux */
                    nullptr, /* b_massflux */
                    i_visc.data(),
                    b_visc.data(),
                    nullptr, /* viscel */
                    nullptr, /* weighf */
                    nullptr, /* weighb */
                    nullptr, /* icvfli */
                    rhs.data<cs_real_6_t>());

  const cs_real_t *crom = extra->cromf->val;
  const cs_real_t *cell_vol = mq->cell_vol;
  const int *c_disable_flag = (mq->has_disable_flag) ?
                               mq->c_disable_flag : nullptr;

  const cs_real_t c0 = cs_turb_crij_c0;
  const cs_real_t *cvar_ep = extra->cvar_ep->val;

  /* The diffusion tensor of the simplified Langevin model is only needed
     with it; the generalized model builds its own (_compute_glm_bfh) */
  const bool slm
    = (cs_glob_lagr_model->langevin_model == CS_LAGR_LANGEVIN_SLM);

  cs_gnum_t n_cr_raised = 0;

  /* Host loop: the Jacobi eigen solver is not available on device */

# pragma omp parallel for reduction(+:n_cr_raised) if (n_cells > CS_THR_MIN)
  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {

    const cs_real_t dvol
      = cs_mq_cell_vol_inv(c_id, c_disable_flag, cell_vol) / crom[c_id];
    for (int i = 0; i < 6; i++)
      d_nu[c_id][i] = rhs(c_id, i) * dvol;

    if (!slm)
      continue;

    /* B.B^T = 2/3 (C_R - 1) eps I + D^nu = b^2 I + D^nu, with
       b^2 = max(C0 eps, -lambda_min(D^nu)) */

    cs_real_t d_val[3], d_vec[3][3];
    _sym_33_eig(d_nu[c_id], d_val, d_vec);

    const cs_real_t b2 = cs::max(c0 * cvar_ep[c_id], -d_val[0]);
    if (b2 > c0 * cvar_ep[c_id])
      n_cr_raised += 1;

    for (int i = 0; i < 6; i++)
      d_nu_b[c_id][i] = d_nu[c_id][i] + ((i < 3) ? b2 : 0.);
  }

  cs_parall_counter(&n_cr_raised, 1);
  if (n_cr_raised > 0)
    cs_log_printf(CS_LOG_DEFAULT,
                  _("  Lagrangian viscous Rij: Rotta constant raised to\n"
                    "    1 - 3/(2 eps) lambda_min(D^nu) in %llu cells\n"),
                  (unsigned long long)n_cr_raised);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Eigenvalues of a symmetric 3x3 matrix given as a full array.
 *
 * \param[in]   m        symmetric matrix
 * \param[out]  eig_val  eigenvalues (ascending order)
 * \param[out]  eig_vec  eigenvectors in columns
 */
/*----------------------------------------------------------------------------*/

static void
_sym_33_eig_full(const cs_real_t  m[3][3],
                 cs_real_t        eig_val[3],
                 cs_real_t        eig_vec[3][3])
{
  const cs_real_t s[6] = {m[0][0], m[1][1], m[2][2],
                          0.5 * (m[0][1] + m[1][0]),
                          0.5 * (m[1][2] + m[2][1]),
                          0.5 * (m[0][2] + m[2][0])};
  _sym_33_eig(s, eig_val, eig_vec);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Symmetric solution of the Lyapunov equation L R + R L = C, given the
 *        eigen decomposition of R (eigenvalues bounded below).
 *
 * \param[in]   r_vec  eigenvectors of R in columns
 * \param[in]   lam    eigenvalues of R (positive)
 * \param[in]   c      symmetric right-hand side
 * \param[out]  l      symmetric solution
 */
/*----------------------------------------------------------------------------*/

static void
_lyapunov_sym_33(const cs_real_t  r_vec[3][3],
                 const cs_real_t  lam[3],
                 const cs_real_t  c[3][3],
                 cs_real_t        l[3][3])
{
  cs_real_t c_t[3][3];
  for (int i = 0; i < 3; i++) {
    for (int j = 0; j < 3; j++) {
      c_t[i][j] = 0.;
      for (int k = 0; k < 3; k++)
        for (int m = 0; m < 3; m++)
          c_t[i][j] += r_vec[k][i] * c[k][m] * r_vec[m][j];
      c_t[i][j] /= (lam[i] + lam[j]);
    }
  }
  for (int i = 0; i < 3; i++) {
    for (int j = 0; j < 3; j++) {
      l[i][j] = 0.;
      for (int k = 0; k < 3; k++)
        for (int m = 0; m < 3; m++)
          l[i][j] += r_vec[i][k] * c_t[k][m] * r_vec[j][m];
    }
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Drift of the diffusive limit for the extended time scheme.
 *
 * d = div(K) - T Pi, with K the diffusivity of the diffusive limit and
 * T Pi the position drift of the current scheme in that limit (T the
 * Lagrangian time scale, or (-G)^-1 for the generalized model).
 *
 * The product K is formed in cells and its divergence is taken as a whole
 * (Green-Gauss with the face value alpha K_i + (1 - alpha) K_j, K = 0 at
 * walls): T div(R) + R grad(T) is never split, so that the position drift
 * T Pi + d of the diffusive limit is exactly the discrete div(K), whatever
 * Pi. If Pi were the same discrete div(R), the remainder on each face
 * would be (1 - alpha) (T_j - T_i) R_j, a discrete R grad(T).
 *
 * The result is stored in the "lagr_extended_drift" field.
 *
 * \param[in, out]  k_diff  diffusivity K (6 components, halo updated)
 * \param[in]       t_pi    T Pi
 */
/*----------------------------------------------------------------------------*/

static void
_extended_drift(cs_array_2d<cs_real_t>        &k_diff,
                const cs_array_2d<cs_real_t>  &t_pi)
{
  const cs_mesh_t *m = cs_glob_mesh;
  const cs_mesh_quantities_t *mq = cs_glob_mesh_quantities;
  const cs_lnum_t n_cells = m->n_cells;

  if (m->halo != nullptr)
    cs_halo_sync_var_strided(m->halo, CS_HALO_STANDARD, k_diff.data(), 6);

  const cs_lnum_2_t *i_face_cells = (const cs_lnum_2_t *)m->i_face_cells;
  const cs_lnum_t *b_face_cells = m->b_face_cells;
  const cs_real_t *weight = mq->weight;
  const int *bc_type = cs_glob_bc_type;

  /* Component ij of a symmetric tensor stored as xx yy zz xy yz xz */
  const int t_id[3][3] = {{0, 3, 5}, {3, 1, 4}, {5, 4, 2}};

  cs_array_2d<cs_real_t> div_k(n_cells, 3);
  div_k.zero();

  for (cs_lnum_t f_id = 0; f_id < m->n_i_faces; f_id++) {
    const cs_lnum_t c0 = i_face_cells[f_id][0];
    const cs_lnum_t c1 = i_face_cells[f_id][1];
    const cs_nreal_t *n = mq->i_face_u_normal[f_id];
    const cs_real_t surf = mq->i_face_surf[f_id];
    const cs_real_t pond = weight[f_id];
    for (int i = 0; i < 3; i++) {
      cs_real_t flux = 0.;
      for (int j = 0; j < 3; j++) {
        const int ij = t_id[i][j];
        flux += (pond * k_diff(c0, ij) + (1. - pond) * k_diff(c1, ij))
                * n[j] * surf;
      }
      if (c0 < n_cells)
        div_k(c0, i) += flux;
      if (c1 < n_cells)
        div_k(c1, i) -= flux;
    }
  }

  for (cs_lnum_t f_id = 0; f_id < m->n_b_faces; f_id++) {
    if (   bc_type != nullptr
        && (   bc_type[f_id] == CS_SMOOTHWALL
            || bc_type[f_id] == CS_ROUGHWALL))
      continue;
    const cs_lnum_t c0 = b_face_cells[f_id];
    const cs_nreal_t *n = mq->b_face_u_normal[f_id];
    const cs_real_t surf = mq->b_face_surf[f_id];
    for (int i = 0; i < 3; i++) {
      for (int j = 0; j < 3; j++)
        div_k(c0, i) += k_diff(c0, t_id[i][j]) * n[j] * surf;
    }
  }

  cs_real_3_t *d
    = (cs_real_3_t *)cs_field_by_name("lagr_extended_drift")->val;

  const cs_real_t *cell_vol = mq->cell_vol;
  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
    for (int i = 0; i < 3; i++)
      d[c_id][i] = div_k(c_id, i) / cell_vol[c_id] - t_pi(c_id, i);
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Drift of the diffusive limit of the simplified Langevin model for
 *        the extended time scheme (fluid particles, isotropic drift).
 *
 * The position noise of the diffusive limit has the diffusivity
 * K = T^2 B.B^T / 2, i.e. K = C0 cl k T / 2 I without viscous Rij, and the
 * current scheme provides the drift T Pi, Pi = -grad(p) / rho + g. With the
 * viscous Rij in the noise, T and B.B^T include the local Rotta constant.
 *
 * \param[in]  phase_id  carrier phase id
 * \param[in]  grad_pr   pressure gradient (including the mean forces)
 */
/*----------------------------------------------------------------------------*/

static void
_compute_slm_extended_drift(int                 phase_id,
                            const cs_real_3_t  *grad_pr)
{
  const cs_mesh_t *m = cs_glob_mesh;
  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;

  const cs_lagr_extra_module_t *extra = cs_glob_lagr_extra_module + phase_id;

  const cs_real_t *crom = extra->cromf->val;
  const cs_real_t *tl_c = extra->lagr_time->val;
  const cs_real_t *k_c = extra->cvar_k->val;
  const cs_real_t *grav = cs_glob_physical_constants->gravity;
  const cs_real_t c0 = cs_turb_crij_c0;
  const cs_real_t cl = 1.0 / (0.5 + 0.75 * c0);

  const bool visc_noise
    = (cs_glob_lagr_model->viscous_rij == CS_LAGR_VISCOUS_RIJ_NOISE);
  const cs_real_6_t *q_c = nullptr, *d_nu = nullptr;
  if (visc_noise) {
    q_c = (const cs_real_6_t *)extra->rij_visc_noise->val;
    d_nu = (const cs_real_6_t *)
      cs_field_by_name("lagr_rij_viscous_diffusion")->val;
  }

  cs_array_2d<cs_real_t> k_diff(n_cells_ext, 6), t_pi(n_cells, 3);
  k_diff.zero();

  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
    cs_real_t tl = tl_c[c_id];
    const cs_real_t b2 = c0 * cl * k_c[c_id] / tl;
    if (visc_noise) {
      /* Local Rotta constant, as in the particle integration */
      const cs_real_t b2_loc = q_c[c_id][0] - d_nu[c_id][0];
      if (b2_loc > b2 && b2 > 0.)
        tl /=   (1. + 1.5 * c0 * b2_loc / b2)
              / (1. + 1.5 * c0);
      for (int ij = 0; ij < 6; ij++)
        k_diff(c_id, ij) = 0.5 * tl * tl * q_c[c_id][ij];
    }
    else {
      for (int i = 0; i < 3; i++)
        k_diff(c_id, i) = 0.5 * tl * tl * b2;
    }
    for (int i = 0; i < 3; i++)
      t_pi(c_id, i) = tl * (- grad_pr[c_id][i] / crom[c_id] + grav[i]);
  }

  _extended_drift(k_diff, t_pi);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the drift and diffusion tensors of the generalized
 *        Langevin model consistent with the BFH wall closure.
 *
 * The BFH source (Rotta slow term on two time scales, rapid term, trace-free
 * wall tensor with unequal tangential split) is split according to the
 * conditional acceleration: relaxations of the fluctuation carried by the
 * particle go to the symmetric drift G, gains independent of it go to the
 * diffusion Q = B.B^T. Losses of the wall block not of the form M R + R M are
 * carried by -A, with A R + R A = E_loss. The viscous term
 * Theta^nu = D^nu - R / tau (before integration by parts), an acceleration
 * of the fluid particle, is carried by the drift L - I / (2 tau) with
 * L R + R L = D^nu, so that the second order moments correspond exactly to
 * the BFH budget (independently of viscous_rij); Q is then positive
 * semi-definite by construction.
 * A viscous decorrelation, -c I in the drift and 2 c R in the noise with
 * c = 1 / min(k / eps, z^2 / (2 nu)), leaves the budget unchanged and bounds
 * the Lagrangian time scale by the viscous time near walls.
 * The deviatoric return rate omega_s is raised to max(omega_s, omega_G)
 * where needed for lambda_max(G) <= -c, c being the decorrelation rate.
 *
 * With the extended scheme, the drift correction
 * d = div(K) - (-G)^-1 Pi, with K = sym((-G)^-1 R) the diffusivity of the
 * diffusive limit and Pi the mean drift seen by the particles, is also
 * computed: in that limit the position drift (-G)^-1 Pi + d is then exactly
 * the discrete div(K), which preserves a uniform concentration.
 *
 * \param[in]  phase_id  carrier phase id
 * \param[in]  grad_vel  velocity gradient
 * \param[in]  grad_pr   pressure gradient (including the mean forces)
 */
/*----------------------------------------------------------------------------*/

static void
_compute_glm_bfh(int                  phase_id,
                 const cs_real_33_t  *grad_vel,
                 const cs_real_3_t   *grad_pr)
{
  const cs_mesh_t *m = cs_glob_mesh;
  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;

  cs_lagr_extra_module_t *extra = cs_glob_lagr_extra_module + phase_id;

  const cs_real_6_t *cvar_rij = (const cs_real_6_t *)extra->cvar_rij->val;
  const cs_real_t *cvar_ep = extra->cvar_ep->val;
  const cs_real_t *viscl = extra->viscl->val;
  const cs_real_t *crom = extra->cromf->val;

  const cs_real_6_t *d_nu = (const cs_real_6_t *)
    cs_field_by_name("lagr_rij_viscous_diffusion")->val;

  cs_real_6_t *g_glm = (cs_real_6_t *)cs_field_by_name("lagr_glm_drift")->val;
  cs_real_6_t *q_glm = (cs_real_6_t *)cs_field_by_name("lagr_glm_noise")->val;
  cs_real_t *ret_ratio = cs_field_by_name("lagr_glm_return_ratio")->val;

  /* Wall distance and wall-normal direction */

  const cs_field_t *f_wd = cs_field("wall_distance");
  const cs_real_t *w_dist = f_wd->val;
  cs_array_2d<cs_real_t> grad_wd(n_cells_ext, 3);
  cs_field_gradient_scalar(f_wd,
                           false, /* use_previous_t */
                           1,     /* inc */
                           grad_wd.data<cs_real_3_t>());

  /* BFH constants and options */

  const cs_turb_rans_model_t *rans_mdl = cs_glob_turb_rans_model;
  const cs_real_t crij1 = cs_turb_crij1;
  const cs_real_t crij2 = cs_turb_crij2;
  const cs_real_t crijeps = cs_turb_crij_eps;
  const int beta2_form = rans_mdl->bfh_beta2_form;
  const cs_real_t beta2_coef = rans_mdl->bfh_beta2_coef;
  const cs_real_t beta2_coef_2c = rans_mdl->bfh_beta2_coef_2c;
  const int use_drb_time = rans_mdl->bfh_use_durbin_time;
  const cs_real_t tred_ct = (rans_mdl->bfh_tred_ct > 0.) ? rans_mdl->bfh_tred_ct
                                                     : cs_turb_xct;
  const cs_real_t tred_pow = rans_mdl->bfh_tred_pow;
  const cs_real_t tred_n = cs::max(rans_mdl->bfh_tred_n, cs_math_epzero);
  const cs_real_t tred_ystar = cs::max(rans_mdl->bfh_tred_ystar,
                                       cs_math_epzero);
  const int tred_var = rans_mdl->bfh_tred_var;
  /* Unequal tangential split of the wall tensor, - R_nn [(5/2 + d) t.t
     + (5/2 - d) s.s] with d = -5/2: the whole tangential redistribution goes
     to the direction s normal to the shear-aligned one t */
  const cs_real_t w_split = -2.5;
  const cs_real_t w_eta = cs::max(rans_mdl->bfh_wall_split_eta, 1.e-12);
  const bool rotta = (rans_mdl->bfh_slow_model == CS_TURB_BFH_SLOW_ROTTA);
  const cs_real_t w_transfer = (rotta) ? rans_mdl->bfh_wall_transfer : 0.;
  const cs_real_t r_target = (rotta) ? rans_mdl->bfh_return_target : 0.;
  const bool has_transfer
    = (cs::abs(w_transfer) > 0. || cs::abs(r_target) > 0.);

  const int iv[6] = {0, 1, 2, 0, 1, 0};
  const int jv[6] = {0, 1, 2, 1, 2, 2};

  cs_gnum_t n_raised = 0;

  /* Extended scheme: diffusivity K = sym((-G)^-1 R) of the diffusive limit
     and (-G)^-1 Pi, Pi being the mean drift seen by the particles */
  const bool extended = (cs_glob_lagr_time_scheme->extended_t_scheme != 0);
  cs_array_2d<cs_real_t> k_diff, g_inv_pi;
  if (extended) {
    k_diff.reshape(n_cells_ext, 6);
    g_inv_pi.reshape(n_cells, 3);
    k_diff.zero();
  }
  const cs_real_t *grav = cs_glob_physical_constants->gravity;

  /* Host loop: the Jacobi eigen solver is used */

# pragma omp parallel for reduction(+:n_raised) if (n_cells > CS_THR_MIN)
  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {

    const cs_real_t *r6 = cvar_rij[c_id];
    const cs_real_t tke = 0.5 * (r6[0] + r6[1] + r6[2]);
    const cs_real_t eps = cvar_ep[c_id];

    if (tke <= cs_math_epzero || eps <= cs_math_epzero) {
      for (int i = 0; i < 6; i++) {
        g_glm[c_id][i] = (i < 3) ? -0.5 / cs_math_epzero : 0.;
        q_glm[c_id][i] = 0.;
      }
      ret_ratio[c_id] = 1.;
      continue;
    }

    const cs_real_t r[3][3] = {{r6[0], r6[3], r6[5]},
                               {r6[3], r6[1], r6[4]},
                               {r6[5], r6[4], r6[2]}};
    const cs_real_t tau = tke / eps;
    const cs_real_t nu = viscl[c_id] / crom[c_id];

    /* Eigen decomposition of R (rapid coefficient, Lyapunov equation) */

    cs_real_t r_val[3], r_vec[3][3];
    _sym_33_eig(r6, r_val, r_vec);

    /* Rapid coefficient, as in the BFH closure */
    cs_real_t beta2;
    if (beta2_form == 1 || beta2_form == 2) {
      cs_real_t c_b2 = beta2_coef;
      if (beta2_form == 2) {
        const cs_real_t tr = r_val[0] + r_val[1] + r_val[2];
        const cs_real_t flat
          = 27. * r_val[0] * r_val[1] * r_val[2] / (tr * tr * tr);
        c_b2 = beta2_coef * flat + beta2_coef_2c * (1. - flat);
      }
      beta2 =   c_b2 * r_val[0]
              / cs::max(r_val[2] + r_val[0], cs_math_epzero);
    }
    else
      beta2 = 0.75 * crij2 * r_val[0] / tke;

    /* Strain rate and production of k */

    const cs_real_33_t &gu = grad_vel[c_id];
    cs_real_t s_ij[3][3];
    cs_real_t p_k = 0.;
    for (int i = 0; i < 3; i++) {
      for (int j = 0; j < 3; j++) {
        s_ij[i][j] = 0.5 * (gu[i][j] + gu[j][i]);
        p_k -= r[i][j] * gu[i][j];
      }
    }

    /* Wall: distance, viscous rate, normal and shear-aligned frame */

    const cs_real_t y = cs::max(w_dist[c_id], cs_math_epzero);
    const cs_real_t omega_w = 2. * nu / (y * y);

    cs_real_t xn[3];
    cs_math_3_normalize(grad_wd.sub_array(c_id), xn);

    cs_real_t r_n[3], rnn = 0.;
    for (int i = 0; i < 3; i++) {
      r_n[i] = 0.;
      for (int k = 0; k < 3; k++)
        r_n[i] += r[i][k] * xn[k];
      rnn += r_n[i] * xn[i];
    }
    rnn = cs::max(rnn, 0.);

    cs_real_t r_t[3];
    for (int i = 0; i < 3; i++)
      r_t[i] = r_n[i] - rnn * xn[i];
    const cs_real_t rt_sq = cs_math_3_square_norm(r_t);
    const cs_real_t phi_t
      = (cs::abs(w_split) > 0. || has_transfer)
      ? rt_sq / (rt_sq + cs_math_pow2(w_eta * tke)) : 0.;

    cs_real_t e_t[3] = {0., 0., 0.}, e_s[3] = {0., 0., 0.};
    if (rt_sq > 0.) {
      const cs_real_t inv_rt = 1. / sqrt(rt_sq);
      for (int i = 0; i < 3; i++)
        e_t[i] = r_t[i] * inv_rt;
      cs_math_3_cross_product(xn, e_t, e_s);
    }
    const cs_real_t *e_m = (w_split < 0.) ? e_t : e_s; /* losing direction */
    const cs_real_t *e_p = (w_split < 0.) ? e_s : e_t; /* gaining direction */

    /* Time scales of the dissipation and of the deviatoric return
       (two time scales, tau_red switched by y* or Re_t) */

    cs_real_t f_tred;
    {
      cs_real_t tred_s, tred_q;
      if (tred_var == 1) {
        const cs_real_t eta_k = pow(cs_math_pow3(nu) / eps, 0.25);
        tred_s = y / (cs::max(eta_k, cs_math_epzero) * tred_ystar);
        tred_q = (4. / 3.) * tred_pow * tred_n;
      }
      else {
        const cs_real_t ret_c = tke * tke / (eps * nu);
        tred_s = cs::max(ret_c, 0.) / (tred_ct * tred_ct);
        tred_q = tred_pow * tred_n;
      }
      if (tred_s >= 1.) {
        const cs_real_t xn_ = pow(1. / tred_s, tred_q);
        f_tred = pow(1. / (1. + xn_), 1. / tred_n);
      }
      else {
        const cs_real_t xn_ = pow(tred_s, tred_q);
        f_tred = pow(xn_ / (1. + xn_), 1. / tred_n);
      }
    }

    cs_real_t inv_t_eps, omega_s;
    if (use_drb_time != 0) {
      inv_t_eps = crijeps / tau;
      omega_s = (crij1 - 1.) * f_tred / tau;
    }
    else {
      const cs_real_t inv_twall = cs::max(1. / tau, omega_w);
      inv_t_eps = crijeps * inv_twall;
      omega_s = crij1 * inv_twall;
    }

    /* Wall losses and gains */

    const cs_real_t c_split = cs::abs(w_split) * phi_t;
    cs_real_t e_loss[3][3], e_gain[3][3];
    for (int i = 0; i < 3; i++) {
      for (int j = 0; j < 3; j++) {
        const cs_real_t nn = xn[i] * xn[j];
        const cs_real_t pp = ((i == j) ? 1. : 0.) - nn;
        e_loss[i][j] = omega_w * rnn * (nn + c_split * e_m[i] * e_m[j]);
        e_gain[i][j] = omega_w * rnn * (2.5 * pp + c_split * e_p[i] * e_p[j]);
      }
    }

    /* Near-wall transfer t -> s and anisotropic target of the return, as
       in the BFH closure: losses c (1 - f) (eps / k) R_tt phi t.t and
       b f eps n.n, gains c (1 - f) (eps / k) R_tt phi s.s and
       b f eps (P - phi (t.t - s.s)) / 2 */

    if (has_transfer) {
      cs_real_t r_tt = 0.;
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
          r_tt += e_t[i] * r[i][j] * e_t[j];
      const cs_real_t c_tr = w_transfer * (1. - f_tred) / tau * r_tt * phi_t;
      const cs_real_t c_rt = r_target * f_tred * eps;
      for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
          const cs_real_t nn = xn[i] * xn[j];
          const cs_real_t pp = ((i == j) ? 1. : 0.) - nn;
          const cs_real_t tt = e_t[i] * e_t[j];
          const cs_real_t ss = e_s[i] * e_s[j];
          e_loss[i][j] += c_tr * tt + c_rt * nn;
          e_gain[i][j] += c_tr * ss + 0.5 * c_rt * (pp - phi_t * (tt - ss));
        }
      }
    }


    /* Lyapunov equations in the eigenbasis of R, whose eigenvalues are
       bounded below to handle a singular R at walls:
       - A R + R A = E_loss for the losses of the wall block;
       - L R + R L = D^nu: the viscous term Theta^nu = D^nu - R / tau_eps
         (before integration by parts) is an acceleration of the fluid
         particle and is carried by the drift L - 1 / (2 tau_eps) I */

    const cs_real_t r_floor
      = cs::max(1.e-12 * (r_val[0] + r_val[1] + r_val[2]), 1.e-30);
    cs_real_t lam[3];
    for (int k = 0; k < 3; k++)
      lam[k] = cs::max(r_val[k], r_floor);

    cs_real_t a_mat[3][3];
    _lyapunov_sym_33(r_vec, lam, e_loss, a_mat);

    cs_real_t l_visc[3][3];
    {
      const cs_real_t d_mat[3][3]
        = {{d_nu[c_id][0], d_nu[c_id][3], d_nu[c_id][5]},
           {d_nu[c_id][3], d_nu[c_id][1], d_nu[c_id][4]},
           {d_nu[c_id][5], d_nu[c_id][4], d_nu[c_id][2]}};
      _lyapunov_sym_33(r_vec, lam, d_mat, l_visc);
    }

    /* Viscous decorrelation: -c I in the drift and 2 c R in the noise leave
       the budget unchanged and bound the Lagrangian time scale by
       T_wall = min(k / eps, z^2 / (2 nu)), as the wall block of BFH */

    const cs_real_t c_dec = cs::max(1. / tau, omega_w);

    /* Drift without the deviatoric return; the noise E_gain + 2 c R,
       independent of the velocity of the particle, is positive
       semi-definite */

    cs_real_t g_rest[3][3];
    for (int i = 0; i < 3; i++) {
      for (int j = 0; j < 3; j++) {
        const cs_real_t delta = (i == j) ? 1. : 0.;
        g_rest[i][j] =   2. * beta2 * s_ij[i][j] + beta2 * p_k / tke * delta
                       - 2. * omega_w * xn[i] * xn[j]
                       - 0.5 * (a_mat[i][j] + a_mat[j][i])
                       + 0.5 * (l_visc[i][j] + l_visc[j][i])
                       - (0.5 * inv_t_eps + c_dec) * delta;
      }
    }

    /* Variable deviatoric return rate, raised only where needed for the
       drift to keep the decorrelation margin: lambda_max(G) <= -c, the
       safeguard being computed without the shift -c I of g_rest */

    cs_real_t g_val[3], vec[3][3];
    _sym_33_eig_full(g_rest, g_val, vec);

    const cs_real_t omega_g = 2. * (g_val[2] + c_dec);
    const cs_real_t omega_st = cs::max(omega_s, omega_g);
    if (omega_st > omega_s)
      n_raised += 1;
    ret_ratio[c_id] = (omega_s > 0.) ? omega_st / omega_s : 1.;

    /* Inverse of -G (bounded eigenvalues), diffusivity K and (-G)^-1 Pi */
    if (extended) {
      cs_real_t g_full[3][3], gf_val[3], gf_vec[3][3];
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
          g_full[i][j] =   0.5 * (g_rest[i][j] + g_rest[j][i])
                         - ((i == j) ? 0.5 * omega_st : 0.);
      _sym_33_eig_full(g_full, gf_val, gf_vec);
      const cs_real_t g_floor = 1.e-12 / tau;
      cs_real_t m_inv[3][3];
      for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
          m_inv[i][j] = 0.;
          for (int k = 0; k < 3; k++)
            m_inv[i][j] +=   gf_vec[i][k] * gf_vec[j][k]
                           / cs::max(-gf_val[k], g_floor);
        }
      }
      cs_real_t pi[3];
      for (int i = 0; i < 3; i++)
        pi[i] = - grad_pr[c_id][i] / crom[c_id] + grav[i];
      for (int i = 0; i < 3; i++) {
        g_inv_pi(c_id, i) = 0.;
        for (int k = 0; k < 3; k++)
          g_inv_pi(c_id, i) += m_inv[i][k] * pi[k];
      }
      for (int ij = 0; ij < 6; ij++) {
        const int i = iv[ij], j = jv[ij];
        cs_real_t mr = 0., rm = 0.;
        for (int k = 0; k < 3; k++) {
          mr += m_inv[i][k] * r[k][j];
          rm += r[i][k] * m_inv[k][j];
        }
        k_diff(c_id, ij) = 0.5 * (mr + rm);
      }
    }

    for (int ij = 0; ij < 6; ij++) {
      const int i = iv[ij], j = jv[ij];
      const cs_real_t delta = (i == j) ? 1. : 0.;
      g_glm[c_id][ij] =   0.5 * (g_rest[i][j] + g_rest[j][i])
                        - 0.5 * omega_st * delta;
      q_glm[c_id][ij] =   0.5 * (e_gain[i][j] + e_gain[j][i])
                        + 2. * c_dec * r[i][j]
                        + 2. / 3. * omega_st * tke * delta;
    }
  }

  cs_parall_counter(&n_raised, 1);
  if (n_raised > 0)
    cs_log_printf(CS_LOG_DEFAULT,
                  _("  Lagrangian GLM: deviatoric return rate raised in"
                    " %llu cells\n"),
                  (unsigned long long)n_raised);

  if (extended)
    _extended_drift(k_diff, g_inv_pi);
}

/*============================================================================
 * Public function definitions
 *============================================================================*/


/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute gradient of particle covariance.
 *
 *  - particle velocity and particle velocity seen covariance
 *  - particle velocity seen variance
 *
 * \param[in]  phase_id        carrier phase id
 * \param[out] grad_cov_skp    gradient of particle velocity and
 *                             particle velocity seen covariance
 *
 * \param[out] grad_cov_sk     gradient of particle velocity seen covariance
 */
/*----------------------------------------------------------------------------*/

void
compute_particle_covariance_gradient(int          phase_id,
                                     cs_real_3_t *grad_cov_skp[9],
                                     cs_real_3_t *grad_cov_sk[6])
{
  CS_PROFILE_FUNC_RANGE();
  assert (cs_glob_lagr_model->cs_used == 0);

  cs_lagr_extra_module_t *extra_i = cs_glob_lagr_extra_module;

  const cs_mesh_t *mesh = cs_glob_mesh;
  /* Compute gradients of covariance */
  /* Various initializations  */
  cs_var_cal_opt_t var_cal_opt;
  int key_cal_opt_id = cs_field_key_id("var_cal_opt");
  cs_field_get_key_struct(extra_i[phase_id].pressure,
                          key_cal_opt_id,
                          &var_cal_opt);

  /* Now compute the gradients */
  cs_array<cs_real_t> f_inter_cov(cs_glob_mesh->n_cells_with_ghosts);

  /* Get the variable we want to compute the gradients
   * from (covariance velocity seen/velocity) */
  int stat_type =
    cs_lagr_stat_type_from_attr_id(CS_LAGR_VELOCITY_SEEN_VELOCITY_COV);

  cs_field_t *stat_cov_skp =
    cs_lagr_stat_get_moment(stat_type,
                            CS_LAGR_STAT_GROUP_PARTICLE,
                            CS_LAGR_MOMENT_MEAN,
                            0,
                            -phase_id-1);

  for (cs_lnum_t i = 0; i < 9; i++) {
    for (int iel_ = 0; iel_ < mesh->n_cells; iel_++) {
      f_inter_cov[iel_] = stat_cov_skp->val[9 * iel_ + i];
    }
    if (mesh->halo != nullptr)
      cs_halo_sync(mesh->halo, CS_HALO_STANDARD, f_inter_cov);

    cs_gradient_scalar("intermediate cov skp gradient [Lagrangian module]",
                        CS_GRADIENT_GREEN_ITER,
                        CS_HALO_STANDARD,
                        1,
                        0,
                        0,
                        1,
                        var_cal_opt.verbosity,
                        static_cast<cs_gradient_limit_t>(var_cal_opt.imligr),
                        var_cal_opt.epsrgr,
                        var_cal_opt.climgr,
                        0,
                        nullptr,
                        f_inter_cov.data(),
                        nullptr,
                        nullptr,
                        grad_cov_skp[i]);
  }
  /* Get the variable we want to compute the gradients from (velocity seen) */
  stat_type = cs_lagr_stat_type_from_attr_id(CS_LAGR_VELOCITY_SEEN);

  cs_field_t *stat_cov_sk = cs_lagr_stat_get_moment(stat_type,
                                                    CS_LAGR_STAT_GROUP_PARTICLE,
                                                    CS_LAGR_MOMENT_VARIANCE,
                                                    0,
                                                    -phase_id-1);

  for (int i = 0; i < 6; i++) {
    for (int iel_ = 0; iel_ < mesh->n_cells; iel_++) {
      f_inter_cov[iel_] = stat_cov_sk->val[6 * iel_ + i];
    }
    if (mesh->halo != nullptr)
      cs_halo_sync(mesh->halo, CS_HALO_STANDARD, f_inter_cov);

    cs_gradient_scalar("intermediate cov sk gradient [Lagrangian module]",
                        CS_GRADIENT_GREEN_ITER,
                        CS_HALO_STANDARD,
                        1,
                        0, // n_r_sweeps (number of reconstruction sweeps)
                        0,
                        1,
                        var_cal_opt.verbosity,
                        static_cast<cs_gradient_limit_t>(var_cal_opt.imligr),
                        var_cal_opt.epsrgr,
                        var_cal_opt.climgr,
                        0,
                        nullptr,
                        f_inter_cov.data(),
                        nullptr,
                        nullptr,
                        grad_cov_sk[i]);
  }

}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute anisotropic fluid quantities for complete model (modpl == 1).
 *
 *  - Anisotropic Lagragian time
 *  - Anisotropic Diffusion matrix
 *  - Anisotropic gradient of Lagrangian time in the relativ basis
 *
 * \param[in]   iprev                  time step indicator for fields
 *                                       0: use fields at current time step
 *                                       1: use fields at previous time step
 * \param[in]   phase_id               carrier phase id
 * \param[out]  anisotropic_lagr_time  anisotropic Lagragian time scale (modcpl)
 * \param[out]  anisotropic_bx         anisotropic diffusion term (if modcpl)
 * \param[out]  grad_lagr_time_r_et    anisotropic Lagrangian time gradient in
 *                                     relative basis
 * \param[in]   grad_lagr_time         Lagrangian time gradient
 * \param[in]   anisotropic_euler     Eigenvector to rotate the frame of reference
 *                                      in the local one (where TL is diagonal)
 *
 */
/*----------------------------------------------------------------------------*/

void
compute_anisotropic_prop(int            iprev,
                         int            phase_id,
                         cs_real_3_t   *anisotropic_lagr_time,
                         cs_real_3_t   *anisotropic_bx,
                         cs_real_3_t   *grad_lagr_time_r_et,
                         cs_real_3_t   *grad_lagr_time,
                         cs_real_4_t   *anisotropic_euler )
{
  CS_PROFILE_FUNC_RANGE();

  int cell_wise_integ = cs_glob_lagr_time_scheme->cell_wise_integ;
  cs_lagr_extra_module_t *extra_i = cs_glob_lagr_extra_module;

  cs_real_t c0     = cs_turb_crij_c0;
  cs_real_t cl     = 1.0 / (0.5 + 0.75 * c0);
  cs_real_t cbcb   = 0.64;

  cs_real_t *energi = extra_i[phase_id].cvar_k->val;
  cs_real_t *dissip = extra_i[phase_id].cvar_ep->val;

  cs_dispatch_context ctx;
  const cs_lnum_t n_cells = cs_glob_mesh->n_cells;

  // Add cases where the turbulence model is based on Rij or K-Omega
  if (extra_i[phase_id].cvar_rij != nullptr) {
    /* Local copy for the device lambda (host struct member). */
    const cs_real_t *rij = extra_i[phase_id].cvar_rij->val;
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
      energi[cell_id] = 0.5 * (  rij[6*cell_id]
          + rij[6*cell_id+1]
          + rij[6*cell_id+2]);
    });
    ctx.wait();

  }
  else if (extra_i[phase_id].iturb == CS_TURB_K_OMEGA) {

    /* Local copies for the device lambda (host struct members). */
    const cs_real_t cmu = extra_i[phase_id].cmu;
    const cs_real_t *cvar_omg = extra_i[phase_id].cvar_omg->val;
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
      dissip[cell_id] = cmu * energi[cell_id]
        * cvar_omg[cell_id];
    });
    ctx.wait();
  }

  /* Compute anisotropic value of the lagr_time and diffusion matrix */
  /* complete model */
  cs_real_3_t dir;
  cs_real_3_t bbi;
  cs_real_t mean_uvwdif;

  int stat_type = cs_lagr_stat_type_from_attr_id(CS_LAGR_VELOCITY);
  cs_field_t *stat_vel
    = cs_lagr_stat_get_moment(stat_type,
                              CS_LAGR_STAT_GROUP_PARTICLE,
                              CS_LAGR_MOMENT_MEAN,
                              0,
                              -1);
  stat_type = cs_lagr_stat_type_from_attr_id(CS_LAGR_VELOCITY_SEEN);
  cs_field_t *stat_vel_s
    = cs_lagr_stat_get_moment(stat_type,
                              CS_LAGR_STAT_GROUP_PARTICLE,
                              CS_LAGR_MOMENT_MEAN,
                              0,
                              -1);


  cs_field_t *stat_w = cs_lagr_stat_get_stat_weight(0);

  for (cs_lnum_t cell_id = 0; cell_id < cs_glob_mesh->n_cells; cell_id++) {
    if (dissip[cell_id] > 0.0 && energi[cell_id] > 0.0) {
      if (stat_w->vals[cell_wise_integ][cell_id] >
            cs_glob_lagr_stat_options->threshold) {
        /* compute mean relative velocity <Up> - <Us>*/
        // TODO: add case for neptune_cfd
        for (int i = 0; i < 3; i++)
          dir[i] = stat_vel->vals[cell_wise_integ][cell_id * 3 + i]
                 - stat_vel_s->vals[cell_wise_integ][cell_id * 3 + i];

          /* Compute and store the mean relative velocity square
         * |<U_r>|^2 = |<Up>-<Us>|^2*/
        mean_uvwdif = cs_math_3_square_norm(dir);

        mean_uvwdif = (3.0 * mean_uvwdif) / (2.0 * energi[cell_id]);

        /* FIXME add proper isotropic behavior */

        /* Crossing trajectory in the direction of "<u_f>-<u_p>"
         * and in the span-wise direction */
        cs_real_t an, at;
        an = (1.0 + cbcb * mean_uvwdif);
        at = (1.0 + 4.0 * cbcb * mean_uvwdif);

        bbi[0] = sqrt(an); /* First direction, n,
                              in the local reference frame */
        bbi[1] = sqrt(at); /* Second and third direction,
                              orthogonal to n */
        bbi[2] = sqrt(at);

        /* Compute the timescale in parallel and transverse directions */
        for (int id = 0; id < 3; id++)
          anisotropic_lagr_time[cell_id][id] = extra_i[phase_id].lagr_time->val[cell_id]
                                    / bbi[id];

        /* Compute the main direction in the global reference
         * frame */
        cs_math_3_normalize(dir, dir);

        /* Compute the 4 Euler parameters using the projection of
         * two vectors (note that the direction in the local reference
         * frame "_r" is (1, 0, 0) by convention */
        const cs_real_t dir_r[3] = {1.0, 0.0, 0.0};
        cs_math_quaternions_from_2_vectors(dir, dir_r,
                                           anisotropic_euler[cell_id]);

        /* Compute k_tilde in each cell */
        cs_real_t ktil = 0;
        if (extra_i[phase_id].cvar_rij != nullptr) {
          cs_real_t *rij = &(extra_i[phase_id].cvar_rij->vals[iprev][6*cell_id]);
          /* Note that n.R.n = R : n(x)n */
          cs_real_t rnn = cs_math_3_sym_33_3_dot_product(dir, rij, dir);
          cs_real_t tr_r = cs_math_6_trace(rij);
          // bbn * R : n(x)n + bbt * R : (1 - n(x)n)
          ktil = 3.0 * (rnn * bbi[0] + (tr_r -rnn) * bbi[1])
               / (2.0 * (bbi[0] + bbi[1] + bbi[2]));
          /* bbi[1] == bbi[2] is used */

          /* Specific treatment for a generic GLM */
          if (cs_glob_lagr_model->transport_GLM_rotated) {
            /* Compute new matrix A such that AR = - nu_f * Lapl R
             * Note that -nu_f Lapl R is directly given by difflamij
             * which is computed in turb/cs_les_balance.cpp */
            cs_real_6_t A;
            cs_real_6_t rij_inv;
            cs_math_sym_33_inv_cramer(rij,rij_inv); // Inverse matrix Rij
            cs_les_balance_t *les_balance = cs_get_glob_les_balance();
            cs_real_6_t *difflamij = les_balance->brij->difflamij;
            cs_math_sym_33_product(difflamij[cell_id], rij_inv, A);

            /* Now we rotate the matrix A in the frame of reference
             * where the matrix G is diagonal = (1/2 + 3/4C0) eps/k delta_ij */
            cs_real_33_t trans_m;
            /* Rotate the frame of reference with respect to the
             * mean relative velocity direction by calling the
             * function to transform the 4 euler parameters into a rotation */
            cs_math_quaternions_into_33_rotation(anisotropic_euler[cell_id],
                trans_m);

            /* Now transform A in this local frame of reference */
            cs_real_6_t a_rotated;
            cs_math_sym_33_transform_a_to_r(A, trans_m, a_rotated);
            /* Add the components of G on the diagonal of the rotated A*/
            for (int i = 0; i < 3; i++)
              a_rotated[i] -= 1./cl * dissip[cell_id] / energi[cell_id] ;

            /* Compute the eigenvalues and eigenvectors of a_rotated */
            cs_real_t eig_val[3];
            cs_real_t eig_vec[3][3];
            cs_real_t tol_err = 1.0e-12;
            // Define a_rot = equivalent [3][3] matrix
            cs_real_33_t a_rot;
            a_rot[0][0] = a_rotated[0];
            a_rot[0][1] = a_rotated[3];
            a_rot[0][2] = a_rotated[5];
            a_rot[1][0] = a_rotated[3];
            a_rot[1][1] = a_rotated[1];
            a_rot[1][2] = a_rotated[4];
            a_rot[2][0] = a_rotated[5];
            a_rot[2][1] = a_rotated[4];
            a_rot[2][2] = a_rotated[2];
            // Call specific function for eigevalues & eigenvectors
            cs_math_33_eig_val_vec(a_rot, tol_err, eig_val, eig_vec);

            /* The eigenvalues are the new Lagrangian time */
            for (int id = 0; id < 3; id++)
              anisotropic_lagr_time[cell_id][id] = eig_val[id];
            /* The eigenvectors are the corresponding rotations
             * needed to reach this frame of reference */
            cs_math_33_rotation_into_quaternions(eig_vec,
                                                 anisotropic_euler[cell_id]);
          }
        }

        for (int i = 0; i <3; i++) {
          anisotropic_bx[cell_id][i] = cl * (  (c0  * ktil )
              + ((ktil- energi[cell_id]/ bbi[i])
                * 2.0 / 3.0)) / anisotropic_lagr_time[cell_id][i];
          anisotropic_bx[cell_id][i] =
              cs::max(anisotropic_bx[cell_id][i], cs_math_epzero);
        }
        if (grad_lagr_time_r_et != nullptr) {
          cs_real_33_t trans_m;
          // FIXME: check if 2nd order scheme still works
          // especially if reading the anisotropic_euler makes sense
          // (provided it has been computed once before)
          // Compute the matrix to change the Frame of Reference
          // using the function to transform the 4 euler parameters into a rotation
          cs_math_quaternions_into_33_rotation(anisotropic_euler[cell_id],
                                               trans_m);

          /* transform grad(Tl) in the local
           * reference frame */

          cs_math_33_3_product(trans_m, grad_lagr_time[cell_id],
                                        grad_lagr_time_r_et[cell_id]);
          for (int i = 0; i < 3; i++)
            grad_lagr_time_r_et[cell_id][i] /= bbi[i];
        }
      } /* end stat weight > treshold */
      else {
        if (grad_lagr_time_r_et != nullptr) {
          for (int i = 0; i < 3; i++)
            grad_lagr_time_r_et[cell_id][i] = grad_lagr_time[cell_id][i];
        }
        for (int i = 0; i < 3; i++) {
          anisotropic_bx[cell_id][i] = cl * c0  * energi[cell_id] /
                                     extra_i[phase_id].lagr_time->val[cell_id];
          anisotropic_lagr_time[cell_id][i] =
            extra_i[phase_id].lagr_time->val[cell_id];
        }
      }
    } /* end k > threshold et eps  > treshold */
    else {
      for (int i = 0; i < 3; i++) {
        anisotropic_bx[cell_id][i] = 0;
        anisotropic_lagr_time[cell_id][i] = cs_math_epzero;
      }
    }
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute physical boundary face velocity according to BC type.
 *
 * - No-slip fixed wall: u_b = 0 (or a + b * u_c)
 * - Sliding wall: u_b = u_wall (from a + b * u_c)
 * - Inlet: prescribed inlet velocity u_b = u_inlet (from a + b * u_c)
 * - Outlet: zero normal gradient u_b = u_c (no artificial broadening)
 * - Symmetry: zero normal velocity, tangential velocity equals u_c:
 *             u_b = u_c - (u_c . n_b) * n_b
 *
 * \param[in]  f_id       boundary face index
 * \param[in]  c          adjacent cell index
 * \param[in]  cvar_vel   cell-centered velocity array
 * \param[in]  bc_type    boundary face type array (cs_glob_bc_type)
 * \param[in]  bc_coeffs  velocity field boundary coefficients
 * \param[in]  n_b        unit outward normal to boundary face
 * \param[out] u_b        resulting boundary face velocity
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE
static inline void
_b_face_velocity(cs_lnum_t                     f_id,
                 cs_lnum_t                     c,
                 const cs_real_3_t            *cvar_vel,
                 const int                    *bc_type,
                 const cs_real_t              *bc_a,
                 const cs_real_t              *bc_b,
                 const cs_real_3_t             n_b,
                 cs_real_3_t                   u_b)
{
  const int b_type = (bc_type != nullptr) ? bc_type[f_id] : CS_SMOOTHWALL;

  if (b_type == CS_SYMMETRY) {
    /* Symmetry: zero normal component, tangential component equals u_c */
    cs_real_t u_dot_n = cs_math_3_dot_product(cvar_vel[c], n_b);
    for (int i = 0; i < 3; i++)
      u_b[i] = cvar_vel[c][i] - u_dot_n * n_b[i];
  }
  else if (   b_type == CS_OUTLET || b_type == CS_FREE_INLET
           || b_type == CS_SOPCF  || b_type == CS_SSPCF) {
    /* Outlet: zero normal gradient (u_b = u_c), no artificial broadening */
    for (int i = 0; i < 3; i++)
      u_b[i] = cvar_vel[c][i];
  }
  else if (bc_a != nullptr && bc_b != nullptr) {
    /* Walls (no-slip u_b=0, sliding u_b=u_wall) and Inlets (u_b=u_inlet):
     * Standard code_saturne formulation: u_b = a + b * u_c */
    for (int i = 0; i < 3; i++)
      u_b[i] = bc_a[3 * f_id + i]
             + bc_b[3 * f_id + i] * cvar_vel[c][i];
  }
  else if (b_type == CS_SMOOTHWALL || b_type == CS_ROUGHWALL) {
    /* Default fixed wall: no-slip */
    for (int i = 0; i < 3; i++)
      u_b[i] = 0.0;
  }
  else {
    /* Default fallback: u_b = u_c */
    for (int i = 0; i < 3; i++)
      u_b[i] = cvar_vel[c][i];
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute auxilary mean fluid quantities.
 *
 *  - Lagrangian time (if modcpl == 1 also anisotropic values)
 *  - gradient of total pressure
 *  - velocity gradient
 *  - temperature gradient
 *  - Lagrangian time gradient (also gradient of anisotropic values if needed)
 *  - diffusion matix
 *
 * \param[in]   iprev                  time step indicator for fields
 *                                      0: use fields at current time step
 *                                      1: use fields at previous time step
 * \param[in]   phase_id               carrier phase id
 * \param[out]  lagr_time              Lagragian time scale
 * \param[out]  grad_pr                pressure gradient
 * \param[out]  grad_vel               velocity gradient
 * \param[out]  grad_tempf             fluid temperature gradient
 * \param[out]  anisotropic_lagr_time  anisotropic Lagrangian time scale (modcpl)
 * \param[out]  anisotropic_bx         anisotropic diffusion term (if modcpl)
 * \param[out]  grad_lagr_time_r_et    anisotropic Lagrangian time gradient in
 *                                     relative basis
 * \param[out]  grad_lagr_time         Lagrangian time gradient
 * \param[in]   anisotropic_euler      Eigenvector to rotate the frame of reference
 *                                      in the local one (where TL is diagonal)
 *
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_aux_mean_fluid_quantities(int            iprev, // FIXME compute at current and previous ?
                                  int            phase_id,
                                  cs_field_t    *lagr_time,
                                  cs_real_3_t   *grad_pr,
                                  cs_real_33_t  *grad_vel,
                                  cs_real_3_t   *grad_tempf,
                                  cs_real_3_t   *anisotropic_lagr_time,
                                  cs_real_3_t   *anisotropic_bx,
                                  cs_real_3_t   *grad_lagr_time_r_et,
                                  cs_real_3_t   *grad_lagr_time,
                                  cs_real_4_t   *anisotropic_euler)
{
  CS_PROFILE_FUNC_RANGE();
  /* TODO compute cell properties in coherence with iprev */
  cs_lnum_t n_cells_with_ghosts = cs_glob_mesh->n_cells_with_ghosts;
  cs_lnum_t n_cells = cs_glob_mesh->n_cells;

  cs_dispatch_context ctx;

  cs_lagr_extra_module_t *extra_i = cs_glob_lagr_extra_module;
  cs_lagr_extra_module_t *extra = extra_i;

  const cs_real_t grav[3] = {cs_glob_physical_constants->gravity[0],
                             cs_glob_physical_constants->gravity[1],
                             cs_glob_physical_constants->gravity[2]};

  const cs_turb_model_t  *turb_model = cs_get_glob_turb_model();

  bool turb_disp_model = false;
  if (   cs_glob_lagr_model->modcpl > 0
      && cs_glob_time_step->nt_cur > cs_glob_lagr_model->modcpl
      && cs_glob_time_step->nt_cur > cs_glob_lagr_stat_options->idstnt)
    turb_disp_model = true;

  /* Use pressure gradient of NEPTUNE_CFD if needed */
  if (cs_glob_lagr_model->cs_used == 0) {
    cs_real_t *cpro_pgradlagr = cs_field_by_name("lagr_pressure_gradient")->val;

    /* TODO FB: init grad_pr... */
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t iel) {
      for (cs_lnum_t id = 0; id < 3; id++)
        grad_pr[iel][id] = cpro_pgradlagr[3*iel + id];
    });
    ctx.wait();

    if (   turb_disp_model || cs_glob_lagr_model->shape > 0
        || cs_glob_lagr_time_scheme->interpol_field != CS_LAGR_INTERPOL_NONE) {

      char *f_name = nullptr;
      f_name = _field_name_aux("lagr_velocity_gradient", phase_id);
      cs_real_33_t *cpro_vgradlagr
        = (cs_real_33_t *)(cs_field_by_name(f_name)->val);
      CS_FREE(f_name);

      if (cpro_vgradlagr != nullptr && grad_vel != nullptr) {
        /* TODO FB: init grad_vel... */
        //grad_vel = cs_array<cs_real_33_t>(cpro_vgradlagr, n_cells);
        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
          for (cs_lnum_t i = 0; i < 3; i++) {
            for (cs_lnum_t j = 0; j < 3; j++)
              grad_vel[c_id][i][j] = cpro_vgradlagr[c_id][i][j];
          }
        });
        ctx.wait();
      }
    }
    compute_particle_covariance_gradient(phase_id,
                                         extra_i[phase_id].grad_cov_skp,
                                         extra_i[phase_id].grad_cov_sk);
  }

  if (cs_glob_lagr_model->cs_used == 1) {

    cs_array<cs_real_t> wpres;

    /* Hydrostatic pressure algorithm? */
    int hyd_p_flag = cs_glob_velocity_pressure_param->iphydr;

    cs_real_3_t *f_ext = nullptr;
    // Warning: with neptune_cfd we do not enter here
    if (hyd_p_flag == 1 && cs_glob_lagr_model->cs_used == 1)
      f_ext = (cs_real_3_t *)(cs_field_by_name("volume_forces")->val);

    cs_real_t *solved_pres = extra->pressure->val;

    /* retrieve 2/3 rho^{n} k^{n} from solved pressure field for EVM models */
    assert(turb_model != nullptr);
    if (turb_model->order <= CS_TURB_FIRST_ORDER
        && cs_glob_turb_rans_model->igrhok == 0) {
      wpres.reshape(n_cells_with_ghosts);

      int time_id = (extra->cvar_k->n_time_vals > 1) ? 1 : 0;
      const cs_real_t *cvar_k = extra->cvar_k->vals[time_id];
      cs_real_t *romf = extra_i[phase_id].cromf->val;
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        wpres[c_id] = solved_pres[c_id]
                    - 2./3. * romf[c_id]
                    * cvar_k[c_id];
      });
    }
    else {
      wpres = cs_array<cs_real_t>(solved_pres, n_cells_with_ghosts);
    }

    /* Parameters for gradient computation
     * =================================== */

    cs_gradient_type_t gradient_type = CS_GRADIENT_GREEN_ITER;
    cs_halo_type_t halo_type = CS_HALO_STANDARD;

    /* Get the calculation option from the pressure field */

    const cs_equation_param_t *eqp =
      cs_field_get_equation_param_const(extra_i[phase_id].pressure);

    cs_gradient_type_by_imrgra(eqp->imrgra,
                               &gradient_type,
                               &halo_type);

    cs_real_t *weight = nullptr;
    cs_internal_coupling_t  *cpl = nullptr;
    int w_stride = 1;

    if (eqp->iwgrec == 1) {
      /* Weighted gradient coefficients */
      int key_id = cs_field_key_id("gradient_weighting_id");
      int diff_id = extra_i[phase_id].pressure->get_key_int(key_id);
      if (diff_id > -1) {
        cs_field_t *weight_f = cs_field_by_id(diff_id);
        weight = weight_f->val;
        w_stride = weight_f->dim;
      }
      /* Internal coupling structure */
      key_id = cs_field_key_id_try("coupling_entity");
      if (key_id > -1) {
        int coupl_id = extra_i[phase_id].pressure->get_key_int(key_id);
        if (coupl_id > -1)
          cpl = cs_internal_coupling_by_id(coupl_id);
      }
    } else if (eqp->iwgrec == 0) {
      if (eqp->idiff > 0) {
        int key_id = cs_field_key_id_try("coupling_entity");
        if (key_id > -1) {
          int coupl_id = extra_i[phase_id].pressure->get_key_int(key_id);
          if (coupl_id > -1)
            cpl = cs_internal_coupling_by_id(coupl_id);
        }
      }
    }

    ctx.wait();

    /* Compute pressure gradient
     * ========================= */

    cs_gradient_scalar("pressure [Lagrangian module]",
                       gradient_type,
                       halo_type,
                       1,
                       eqp->nswrgr,
                       hyd_p_flag,
                       w_stride,
                       eqp->verbosity,
                       static_cast<cs_gradient_limit_t>(eqp->imligr),
                       eqp->epsrgr,
                       eqp->climgr,
                       f_ext,
                       extra_i[phase_id].pressure->bc_coeffs,
                       wpres.data(),
                       weight,
                       cpl,
                       grad_pr);

    if (cs_glob_physical_model_flag[CS_COMPRESSIBLE] < 0) {
      if (cs_glob_velocity_pressure_model->idilat == 0) {
        cs_real_t *romf = extra_i[phase_id].cromf->val;
        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
          for (cs_lnum_t i = 0; i < 3; i++)
            grad_pr[c_id][i] += romf[c_id] * grav[i];
        });
      }
      else {
        cs_real_t ro0 = cs_glob_fluid_properties->ro0;
        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
          for (cs_lnum_t i = 0; i < 3; i++)
            grad_pr[c_id][i] += ro0 * grav[i];
        });
      }
    }

    ctx.wait();

    cs_field_t *f_grad_pr = cs_field_by_name_try("lagr_pressure_gradient");

    /* Store pressure gradient for postprocessing purpose */
    if (f_grad_pr != nullptr) {
      cs_real_t *v_grad_pr = f_grad_pr->val;
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        for (cs_lnum_t i = 0; i < 3; i++)
          v_grad_pr[3*c_id + i] = grad_pr[c_id][i];
      });
    }

    ctx.wait();

    /* Momentum source terms (GUI, user functions, ...), stored by the
     * velocity prediction in velocity_source_term_exp and _imp, or
     * evaluated here when the velocity is not solved (frozen velocity
     * field or frozen carrier phase)
     * ================================================================= */

    cs_field_t *f_st_exp = cs_field_by_name_try("velocity_source_term_exp");
    cs_field_t *f_st_imp = cs_field_by_name_try("velocity_source_term_imp");

    if (f_st_exp != nullptr && f_st_imp != nullptr && phase_id == 0) {

      cs_real_3_t *st_exp = (cs_real_3_t *)f_st_exp->val;
      cs_real_33_t *st_imp = (cs_real_33_t *)f_st_imp->val;
      const cs_real_3_t *cvar_vel = (const cs_real_3_t *)CS_F_(vel)->val;

      if (   cs_glob_time_scheme->iccvfg
          || (   cs_glob_lagr_time_scheme->iilagr
              == CS_LAGR_FROZEN_CONTINUOUS_PHASE)) {
        cs_array_real_fill_zero(3*n_cells, (cs_real_t *)st_exp);
        cs_array_real_fill_zero(9*n_cells, (cs_real_t *)st_imp);
        cs_gui_momentum_source_terms(cvar_vel, st_exp, st_imp);
        cs_user_source_terms(cs_glob_domain,
                             CS_F_(vel)->id,
                             (cs_real_t *)st_exp,
                             (cs_real_t *)st_imp);
      }

      const cs_real_t *cell_vol = cs_glob_mesh_quantities->cell_vol;
      const int *c_disable_flag = (cs_glob_mesh_quantities->has_disable_flag)
        ? cs_glob_mesh_quantities->c_disable_flag : nullptr;

      /* The force per unit volume st_exp + st_imp.u is added to -grad(p) */
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        const cs_real_t dvol
          = cs_mq_cell_vol_inv(c_id, c_disable_flag, cell_vol);
        for (cs_lnum_t i = 0; i < 3; i++) {
          cs_real_t f_i = st_exp[c_id][i];
          for (cs_lnum_t j = 0; j < 3; j++)
            f_i += st_imp[c_id][i][j] * cvar_vel[c_id][j];
          grad_pr[c_id][i] -= f_i * dvol;
        }
      });

      ctx.wait();
    }

    /* Compute viscous terms
     * ===================== */
    if (cs_glob_lagr_model->viscous_terms) {

      cs_field_t *f_vel = CS_F_(vel);
      cs_equation_param_t eqp_loc;
      /* local copy of equation parameters for velocity */
      cs_field_get_key_struct(f_vel, cs_field_key_id("var_cal_opt"), &eqp_loc);
      const cs_mesh_t  *m = cs_glob_mesh;
      cs_mesh_quantities_t  *mq = cs_glob_mesh_quantities;

      cs_real_3_t *cvar_vel = (cs_real_3_t *)f_vel->val;
      const cs_real_3_t *cvar_vela = (const cs_real_3_t *)f_vel->val_pre;

      const cs_lnum_t n_b_faces = m->n_b_faces;
      const cs_lnum_t n_i_faces = m->n_i_faces;

      cs_array<cs_real_t> i_visc(n_i_faces);
      cs_array<cs_real_t> b_visc(n_b_faces);

      cs_face_viscosity(m,
                        mq,
                        eqp_loc.imvisf,
                        CS_F_(mu)->val, // cell viscosity
                        i_visc.data(),
                        b_visc.data());

      cs_array_2d<cs_real_t> _div_mu_gradvel;
      cs_real_3_t *div_mu_gradvel = nullptr;
      cs_field_t *f_visc_forces
        = cs_field_by_name_try("algo:viscous_shear_divergence");

      if (f_visc_forces != nullptr)
        div_mu_gradvel = (cs_real_3_t *)f_visc_forces->val;
      else {
        _div_mu_gradvel.reshape(m->n_cells_with_ghosts, 3);
        div_mu_gradvel = _div_mu_gradvel.data<cs_real_3_t>();
      }

      /* Do not consider convective terms */
      eqp_loc.iconv = 0;

      cs_array_real_fill_zero(3*n_cells_with_ghosts,
                              (cs_real_t *)div_mu_gradvel);

      /* Compute div(mu grad u), integrated over the cells */
      cs_balance_vector(cs_glob_time_step_options->idtvar,
                        f_vel->id,
                        0,//imasac,
                        1,//inc,
                        0, //TODO vp_model->ivisse,
                        &eqp_loc,
                        cvar_vel,
                        cvar_vela,
                        f_vel->bc_coeffs,
                        nullptr, // i_massflux
                        nullptr, // b_massflux
                        i_visc.data(),
                        b_visc.data(),
                        nullptr,
                        nullptr,
                        nullptr,
                        nullptr,
                        nullptr,
                        nullptr, /* icvfli */
                        nullptr,
                        nullptr,
                        div_mu_gradvel);

      const cs_real_t  *cell_f_vol = mq->cell_vol;
      const int *c_disable_flag = (mq->has_disable_flag) ?
                                   mq->c_disable_flag : nullptr;

      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        cs_real_t dvol = cs_mq_cell_vol_inv(c_id, c_disable_flag, cell_f_vol);
        for (cs_lnum_t i = 0; i < 3; i++) {
          /* the balance contains +div(mu grad u) (fluxes subtracted),
             so that the mean viscous force is added to -grad(p) */
          div_mu_gradvel[c_id][i] *= dvol;
          grad_pr[c_id][i] -= div_mu_gradvel[c_id][i];
        }
      });

    }

    /* Viscous diffusion of the Reynolds stresses
     * ========================================== */

    if (   cs_glob_lagr_model->viscous_rij != CS_LAGR_VISCOUS_RIJ_OFF
        || cs_glob_lagr_model->langevin_model == CS_LAGR_LANGEVIN_GLM_BFH) {
      ctx.wait();
      _compute_viscous_rij(phase_id);
    }

    /* Compute carrier velocity bounds for interpolation limiting */
    if (extra_i[phase_id].vel != nullptr) {
      const cs_real_3_t *cvar_vel
        = (const cs_real_3_t *)extra_i[phase_id].vel->val;

      if (cs_glob_lagr_time_scheme->interpol_field_limiter
          == CS_LAGR_INTERPOL_LIMITER_GLOBAL) {
        cs_real_3_t v_min = {1e30, 1e30, 1e30};
        cs_real_3_t v_max = {-1e30, -1e30, -1e30};
        for (cs_lnum_t c = 0; c < n_cells; c++) {
          for (int i = 0; i < 3; i++) {
            v_min[i] = cs::min(v_min[i], cvar_vel[c][i]);
            v_max[i] = cs::max(v_max[i], cvar_vel[c][i]);
          }
        }
        if (cs_glob_rank_id >= 0) {
          cs_parall_min(3, CS_DOUBLE, v_min);
          cs_parall_max(3, CS_DOUBLE, v_max);
        }
        for (int i = 0; i < 3; i++) {
          extra_i[phase_id].vel_min[i] = v_min[i];
          extra_i[phase_id].vel_max[i] = v_max[i];
        }
      }
      else if (   (   cs_glob_lagr_time_scheme->interpol_field_limiter
                      == CS_LAGR_INTERPOL_LIMITER_LOCAL
                   || cs_glob_lagr_time_scheme->interpol_field_limiter
                      == CS_LAGR_INTERPOL_LIMITER_SLOPE_VTX
                   || cs_glob_lagr_time_scheme->interpol_field_limiter
                      == CS_LAGR_INTERPOL_LIMITER_SLOPE_FACES)
               && extra_i[phase_id].cell_vel_min != nullptr) {
        cs_real_3_t *cell_min = extra_i[phase_id].cell_vel_min;
        cs_real_3_t *cell_max = extra_i[phase_id].cell_vel_max;
        const cs_lnum_t ncelet = cs_glob_mesh->n_cells_with_ghosts;

        /* Initialize with local cell velocity on host: the neighbor
           propagation loops below run on host, so a device init would
           force the buffers back (unified-memory page faults). */
        cs_array_real_copy(3*ncelet, (const cs_real_t *)cvar_vel,
                           (cs_real_t *)cell_min);
        cs_array_real_copy(3*ncelet, (const cs_real_t *)cvar_vel,
                           (cs_real_t *)cell_max);

        /* Update from internal face neighbors */
        const cs_lnum_t n_i_faces = cs_glob_mesh->n_i_faces;
        const cs_lnum_2_t *face_cells = cs_glob_mesh->i_face_cells;
        for (cs_lnum_t f_id = 0; f_id < n_i_faces; f_id++) {
          cs_lnum_t c1 = face_cells[f_id][0];
          cs_lnum_t c2 = face_cells[f_id][1];
          for (int i = 0; i < 3; i++) {
            cell_min[c1][i] = cs::min(cell_min[c1][i], cvar_vel[c2][i]);
            cell_max[c1][i] = cs::max(cell_max[c1][i], cvar_vel[c2][i]);
            cell_min[c2][i] = cs::min(cell_min[c2][i], cvar_vel[c1][i]);
            cell_max[c2][i] = cs::max(cell_max[c2][i], cvar_vel[c1][i]);
          }
        }

        /* Update from boundary faces according to physical BC type */
        const cs_lnum_t n_b_faces = cs_glob_mesh->n_b_faces;
        const cs_lnum_t *b_face_cells = cs_glob_mesh->b_face_cells;
        const cs_real_3_t *b_face_normal
          = (const cs_real_3_t *)cs_glob_mesh_quantities->b_face_normal;
        const cs_field_bc_coeffs_t *bc_coeffs
          = (extra_i[phase_id].vel != nullptr)
            ? extra_i[phase_id].vel->bc_coeffs : nullptr;
        const int *bc_type = cs_glob_bc_type;
        const cs_real_t *bc_a = bc_coeffs->a;
        const cs_real_t *bc_b = bc_coeffs->b;

        for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {
          cs_lnum_t c = b_face_cells[f_id];
          const cs_real_t *s_b = b_face_normal[f_id];
          cs_real_t surf = sqrt(cs_math_3_square_norm(s_b));
          cs_real_t inv_surf
            = (surf > cs_math_zero_threshold) ? 1.0 / surf : 0.0;
          cs_real_3_t n_b = {s_b[0]*inv_surf,
                             s_b[1]*inv_surf,
                             s_b[2]*inv_surf};

          cs_real_3_t u_b;
          _b_face_velocity(f_id, c, cvar_vel, bc_type, bc_a, bc_b, n_b, u_b);

          for (int i = 0; i < 3; i++) {
            cell_min[c][i] = cs::min(cell_min[c][i], u_b[i]);
            cell_max[c][i] = cs::max(cell_max[c][i], u_b[i]);
          }
        }

        /* Synchronize cell bounds over MPI halo */
        cs_halo_sync_var_strided(cs_glob_mesh->halo, CS_HALO_STANDARD,
                                 (cs_real_t *)cell_min, 3);
        cs_halo_sync_var_strided(cs_glob_mesh->halo, CS_HALO_STANDARD,
                                 (cs_real_t *)cell_max, 3);
      }
    }

    /* Compute velocity gradient
       ========================= */

    if (cs_glob_lagr_time_scheme->interpol_field == CS_LAGR_INTERPOL_RT0) {
      cs_lagr_velocity_reconstruction_rt0
        (phase_id,
         (const cs_real_3_t *)extra_i[phase_id].vel->val,
         grad_vel);
    }
    else if (   turb_disp_model || cs_glob_lagr_model->shape > 0
             || cs_glob_lagr_time_scheme->interpol_field
                != CS_LAGR_INTERPOL_NONE) {
      cs_field_gradient_vector(extra_i[phase_id].vel,
                               0,
                               1, /* inc */
                               grad_vel);
    }

    /* Drift and diffusion of the generalized Langevin model
       ===================================================== */

    if (cs_glob_lagr_model->langevin_model == CS_LAGR_LANGEVIN_GLM_BFH) {
      ctx.wait();
      _compute_glm_bfh(phase_id,
                       (const cs_real_33_t *)grad_vel,
                       (const cs_real_3_t *)grad_pr);
    }
  }

  ctx.wait();

  /* Compute temperature gradient
     ============================ */

  if (   cs_glob_lagr_model->physical_model != CS_LAGR_PHYS_OFF
      && extra->temperature != nullptr
      && cs_glob_lagr_time_scheme->interpol_field != CS_LAGR_INTERPOL_NONE
      && phase_id == 0)
    cs_field_gradient_scalar(extra->temperature,
                             0,
                             1, /* inc */
                             grad_tempf);

  /* Compute Lagrangian time gradient
     ================================ */

  if (cs_glob_lagr_model->idistu > 0) {

    cs_real_t cl     = 1.0 / (0.5 + 0.75 * cs_turb_crij_c0);

    cs_real_t *energi = extra_i[phase_id].cvar_k->val;
    cs_real_t *dissip = extra_i[phase_id].cvar_ep->val;

    if (extra_i[phase_id].cvar_rij != nullptr) {
      cs_real_t *v_rij = extra_i[phase_id].cvar_rij->val;
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        energi[c_id] = 0.5 * (  v_rij[6*c_id]
                              + v_rij[6*c_id+1]
                              + v_rij[6*c_id+2]);
      });
    }
    else if (extra_i[phase_id].iturb == CS_TURB_K_OMEGA) {
      cs_real_t *v_omg = extra_i[phase_id].cvar_omg->val;
      /* Local copy for the device lambda (extra_i is a host pointer). */
      cs_real_t cmu = extra_i[phase_id].cmu;
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        dissip[c_id] = cmu * energi[c_id] * v_omg[c_id];
      });
    }
    else if (! (   extra_i[phase_id].turb_type == CS_TURB_LES
                || (   extra_i[phase_id].turb_type == CS_TURB_RANS
                    && extra_i[phase_id].turb_order == CS_TURB_FIRST_ORDER
                    && cs::none_eq(extra_i[phase_id].iturb,
                                   CS_TURB_K_OMEGA,
                                   CS_TURB_SPALART_ALLMARAS)))) {

      bft_error
        (__FILE__, __LINE__, 0,
         _("Lagrangian turbulent dispersion is not compatible with\n"
           "the selected turbulence model.\n"
           "\n"
           "Turbulent dispersion is taken into account with idistu = %d\n"
           " Activated turbulence model is %d, when only k-eps, LES, Rij-eps,\n"
           " V2f or k-omega are handled."),
         (int)cs_glob_lagr_model->idistu,
         (int)extra_i[phase_id].iturb);
    }

    ctx.wait();

    /* Initialize cell Lagrangian time
     *
     * Note: the extended time scheme should
     * compute grad(Tl*_i) = grad(Tl)/b_i - Tl grad(b_i)/b_i^2
     *
     * In the following, only the first term is kept
     * to avoid computing grad(b_i) where no particles are present.
     *
     * The other possibility would be to compute b_i everywhere
     * (taking <u_pi> from the statistic "correctly" initialized)
     */

    cs_real_t *v_lagr_time = lagr_time->val;

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      if (dissip[c_id] > 0.0 && energi[c_id] > 0.0) {

        cs_real_t tl  = cl * energi[c_id] / dissip[c_id];
        tl  = cs::max(tl, cs_math_epzero);

        v_lagr_time[c_id] = tl;

      }
      else
        v_lagr_time[c_id] = cs_math_epzero;

    });

    ctx.wait();

    if (grad_lagr_time != nullptr)
      cs_field_gradient_scalar(lagr_time,
                               0, /* use_previous_t */
                               1, /* inc: not an increment */
                               grad_lagr_time);

    if (turb_disp_model)
      compute_anisotropic_prop(iprev,
                               phase_id,
                               anisotropic_lagr_time,
                               anisotropic_bx,
                               grad_lagr_time_r_et,
                               grad_lagr_time,
                               anisotropic_euler);


    else if (grad_lagr_time_r_et != nullptr) {
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        for (int i = 0; i < 3; i++)
          grad_lagr_time_r_et[c_id][i] = grad_lagr_time[c_id][i];
      });
    }

    /* Drift of the diffusive limit (extended scheme, fluid particles);
       the generalized model computes its own (_compute_glm_bfh) */
    cs_field_t *f_ext = cs_field_by_name_try("lagr_extended_drift");
    if (   f_ext != nullptr
        && cs_glob_lagr_model->langevin_model == CS_LAGR_LANGEVIN_SLM) {
      ctx.wait();
      if (!turb_disp_model && phase_id == 0)
        _compute_slm_extended_drift(phase_id, (const cs_real_3_t *)grad_pr);
      else
        cs_array_real_fill_zero(3*n_cells, f_ext->val);
    }
  }
  else // idistu == 0
    cs_array_real_set_scalar(n_cells, cs_math_epzero, lagr_time->val);

  ctx.wait();

}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Make the mean pressure gradient seen by the particles consistent
 *        with their own mean momentum balance.
 *
 * With a frozen carrier phase, the mean pressure balances the divergence of
 * the carrier Reynolds stresses R, whereas the mean momentum of the
 * particles involves their own stresses R^p. Without correction, the
 * difference div(R^p - R) acts as a spurious mean force, and an initially
 * uniform concentration does not remain uniform (Pope 1987). The pressure
 * gradient seen by the particles is replaced by
 *   grad P^c / rho = grad P / rho - div(R^p - R),
 * with R^p averaged per cell over the time scale
 * cs_glob_lagr_model->glm_consistent_pressure_t.
 *
 * \param[in]       phase_id   carrier phase id
 * \param[in, out]  grad_pr    pressure gradient seen by the particles
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_consistent_mean_pressure(int          phase_id,
                                 cs_real_3_t  grad_pr[])
{
  const cs_real_t t_avg = cs_glob_lagr_model->glm_consistent_pressure_t;
  if (!(t_avg > 0.) || phase_id != 0 || CS_F_(rij) == nullptr)
    return;

  const cs_mesh_t *mesh = cs_glob_mesh;
  const cs_lnum_t n_cells = mesh->n_cells;
  const cs_lnum_t n_cells_ext = mesh->n_cells_with_ghosts;
  cs_lagr_particle_set_t *p_set = cs_glob_lagr_particle_set;
  const cs_real_t *crom = CS_F_(rho)->val;
  const cs_real_6_t *r_f = (const cs_real_6_t *)CS_F_(rij)->val;
  cs_real_6_t *rp_avg
    = (cs_real_6_t *)cs_field_by_name("lagr_particle_stress_avg")->val;
  cs_real_3_t *a_c
    = (cs_real_3_t *)cs_field_by_name("lagr_consistent_force")->val;

  /* Gradient computed by the auxiliary quantities (base) and first call */
  static cs_real_3_t *grad_base = nullptr;
  const bool first = (grad_base == nullptr);
  if (first) {
    CS_MALLOC(grad_base, n_cells, cs_real_3_t);
    for (cs_lnum_t c = 0; c < n_cells; c++)
      for (int i = 0; i < 3; i++) {
        grad_base[c][i] = grad_pr[c][i];
        a_c[c][i] = 0.;
      }
  }

  /* Instantaneous particle stresses per cell */
  cs_array<cs_real_t> sw(n_cells);
  cs_array_2d<cs_real_t> s1(n_cells, 3), s2(n_cells, 6);
  sw.zero();
  s1.zero();
  s2.zero();
  const int iv[6] = {0, 1, 2, 0, 1, 0};
  const int jv[6] = {0, 1, 2, 1, 2, 2};
  for (cs_lnum_t p = 0; p < p_set->n_particles; p++) {
    const cs_lnum_t c = p_set->attr_lnum(p, CS_LAGR_CELL_ID);
    if (c < 0 || c >= n_cells)
      continue;
    const cs_real_t w = p_set->attr_real(p, CS_LAGR_STAT_WEIGHT);
    const cs_real_t *u = p_set->attr_real_ptr(p, CS_LAGR_VELOCITY);
    sw[c] += w;
    for (int i = 0; i < 3; i++)
      s1(c, i) += w * u[i];
    for (int ij = 0; ij < 6; ij++)
      s2(c, ij) += w * u[iv[ij]] * u[jv[ij]];
  }

  /* Exponential average over t_avg */
  const cs_real_t alpha
    = (first) ? 1. : cs::min(cs_glob_lagr_time_step->dtp / t_avg, 1.);
  for (cs_lnum_t c = 0; c < n_cells; c++) {
    if (!(sw[c] > 0.))
      continue;
    const cs_real_t m[3] = {s1(c, 0) / sw[c], s1(c, 1) / sw[c],
                            s1(c, 2) / sw[c]};
    for (int ij = 0; ij < 6; ij++) {
      const cs_real_t cov = s2(c, ij) / sw[c] - m[iv[ij]] * m[jv[ij]];
      rp_avg[c][ij] = (first) ? cov : (1. - alpha) * rp_avg[c][ij]
                                      + alpha * cov;
    }
  }

  /* div(R^p - R), homogeneous Neumann condition at the boundaries */
  cs_array<cs_real_t> d(n_cells_ext);
  cs_array_2d<cs_real_t> g(n_cells_ext, 3);
  cs_array_2d<cs_real_t> a_new(n_cells, 3);
  a_new.zero();
  for (int ij = 0; ij < 6; ij++) {
    for (cs_lnum_t c = 0; c < n_cells; c++)
      d[c] = rp_avg[c][ij] - r_f[c][ij];
    if (mesh->halo != nullptr)
      cs_halo_sync(mesh->halo, CS_HALO_STANDARD, d.data());
    cs_gradient_scalar("particle stress consistency [Lagrangian module]",
                       CS_GRADIENT_GREEN_ITER,
                       CS_HALO_STANDARD,
                       1,      /* inc */
                       0,      /* n_r_sweeps */
                       0,      /* hyd_p_flag */
                       1,      /* w_stride */
                       0,      /* verbosity */
                       CS_GRADIENT_LIMIT_NONE,
                       1.e-5,  /* epsilon */
                       1.5,    /* clip coefficient */
                       nullptr,
                       nullptr,
                       d.data(),
                       nullptr,
                       nullptr,
                       (cs_real_3_t *)g.data());
    const int i = iv[ij], j = jv[ij];
    for (cs_lnum_t c = 0; c < n_cells; c++) {
      a_new(c, i) += g(c, j);
      if (i != j)
        a_new(c, j) += g(c, i);
    }
  }

  /* Detect a recomputation of the gradient since the last call */
  int recomputed = 0;
  for (cs_lnum_t c = 0; c < n_cells && !first; c++)
    for (int i = 0; i < 3; i++) {
      const cs_real_t expected = grad_base[c][i] - crom[c] * a_c[c][i];
      if (cs::abs(grad_pr[c][i] - expected)
          > 1.e-12 * (cs::abs(expected) + cs::abs(grad_base[c][i]) + 1.e-30))
        recomputed = 1;
    }
  cs_parall_max(1, CS_INT_TYPE, &recomputed);

  for (cs_lnum_t c = 0; c < n_cells; c++)
    for (int i = 0; i < 3; i++) {
      if (recomputed)
        grad_base[c][i] = grad_pr[c][i];
      a_c[c][i] = a_new(c, i);
      grad_pr[c][i] = grad_base[c][i] - crom[c] * a_c[c][i];
    }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute RT0 divergence-free velocity gradient from mass fluxes.
 *
 * This computes the solenoidal affine gradient tensor (grad_vel) based on
 * the RT0 face velocity decomposition using face mass fluxes and cell
 * fluid velocity (vel).
 *
 * \param[in]   phase_id   carrier phase id
 * \param[in]   vel        cell-centered fluid velocity
 * \param[out]  grad_vel   reconstructed divergence-free affine tensor (G_RT0)
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_velocity_reconstruction_rt0(int                phase_id,
                                    const cs_real_3_t *vel,
                                    cs_real_33_t      *grad_vel)
{
  cs_mesh_t *m = cs_glob_mesh;
  cs_mesh_quantities_t *mq = cs_glob_mesh_quantities;
  cs_lnum_t n_cells = m->n_cells;
  cs_lnum_t n_cells_with_ghosts = m->n_cells_with_ghosts;

  cs_dispatch_context ctx;

  const int kimasf = cs_field_key_id("inner_mass_flux_id");
  const int kbmasf = cs_field_key_id("boundary_mass_flux_id");
  const cs_field_t *f_vel = cs_glob_lagr_extra_module[phase_id].vel;
  assert(f_vel != nullptr);

  int imasfl_id = f_vel->get_key_int(kimasf);
  int bmasfl_id = f_vel->get_key_int(kbmasf);
  assert(imasfl_id >= 0 && bmasfl_id >= 0);

  const cs_real_t *imasfl = cs_field_by_id(imasfl_id)->val;
  const cs_real_t *bmasfl = cs_field_by_id(bmasfl_id)->val;
  const cs_real_t *crom = cs_glob_lagr_extra_module[phase_id].cromf->val;
  const cs_real_t *cell_vol = mq->cell_vol;
  const cs_real_3_t *i_face_normal = (const cs_real_3_t *)mq->i_face_normal;
  const cs_real_3_t *b_face_normal = (const cs_real_3_t *)mq->b_face_normal;
  const cs_lnum_2_t *i_face_cells = (const cs_lnum_2_t *)m->i_face_cells;
  const cs_lnum_t *b_face_cells = m->b_face_cells;
  const cs_real_t *weight = mq->weight;
  const int *c_disable_flag = (mq->has_disable_flag) ?
                               mq->c_disable_flag : nullptr;

  const cs_dispatch_sum_type_t i_sum_type
    = ctx.get_parallel_for_i_faces_sum_type(m);
  const cs_dispatch_sum_type_t b_sum_type
    = ctx.get_parallel_for_b_faces_sum_type(m);

  if (grad_vel != nullptr) {
    ctx.parallel_for(n_cells_with_ghosts, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
          grad_vel[c_id][i][j] = 0.;
    });
    ctx.wait();
  }

  /* Compute face velocities and divergence-free cell gradient G (RT0) */
  if (grad_vel != nullptr && vel != nullptr) {
    ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t f_id) {
      cs_lnum_t c1 = i_face_cells[f_id][0];
      cs_lnum_t c2 = i_face_cells[f_id][1];

      const cs_real_t *s_ij = i_face_normal[f_id];
      cs_real_t surf_sq
        = s_ij[0]*s_ij[0] + s_ij[1]*s_ij[1] + s_ij[2]*s_ij[2];
      cs_real_t surf = sqrt(surf_sq);
      cs_real_t inv_surf
        = (surf > cs_math_zero_threshold) ? 1.0 / surf : 0.0;
      cs_real_3_t n_ij = {s_ij[0]*inv_surf,
                          s_ij[1]*inv_surf,
                          s_ij[2]*inv_surf};

      const cs_real_t alpha = (weight != nullptr) ? weight[f_id] : 0.5;
      cs_real_t rho_avg = alpha * crom[c1] + (1.0 - alpha) * crom[c2];
      cs_real_t u_norm = imasfl[f_id] * inv_surf / rho_avg;

      /* RT0 tangential velocity from cell fluid velocity (vel) */
      cs_real_3_t u_avg;
      for (int k = 0; k < 3; k++)
        u_avg[k] = alpha * vel[c1][k] + (1.0 - alpha) * vel[c2][k];

      cs_real_t u_avg_dot_n
        = u_avg[0]*n_ij[0] + u_avg[1]*n_ij[1] + u_avg[2]*n_ij[2];

      cs_real_3_t u_f;
      for (int k = 0; k < 3; k++)
        u_f[k] = u_norm * n_ij[k] + (u_avg[k] - u_avg_dot_n * n_ij[k]);

      cs_real_33_t g1, g2;
      cs_real_t inv_vol1 = cs_mq_cell_vol_inv(c1, c_disable_flag, cell_vol);
      cs_real_t inv_vol2 = cs_mq_cell_vol_inv(c2, c_disable_flag, cell_vol);
      for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
          g1[i][j] =  u_f[i] * s_ij[j] * inv_vol1;
          g2[i][j] = -u_f[i] * s_ij[j] * inv_vol2;
        }
      }

      if (c1 < n_cells)
        cs_dispatch_sum<9>((cs_real_t *)grad_vel[c1],
                           (const cs_real_t *)g1,
                           i_sum_type);
      if (c2 < n_cells)
        cs_dispatch_sum<9>((cs_real_t *)grad_vel[c2],
                           (const cs_real_t *)g2,
                           i_sum_type);
    });

    ctx.wait();

    const cs_field_bc_coeffs_t *bc_coeffs = f_vel->bc_coeffs;
    const cs_real_t *bc_a = bc_coeffs->a;
    const cs_real_t *bc_b = bc_coeffs->b;

    const int *bc_type = cs_glob_bc_type;

    ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t f_id) {
      cs_lnum_t c1 = b_face_cells[f_id];
      const cs_real_t *s_b = b_face_normal[f_id];
      cs_real_t surf_sq
        = s_b[0]*s_b[0] + s_b[1]*s_b[1] + s_b[2]*s_b[2];
      cs_real_t surf = sqrt(surf_sq);
      cs_real_t inv_surf
        = (surf > cs_math_zero_threshold) ? 1.0 / surf : 0.0;
      cs_real_3_t n_b = {s_b[0]*inv_surf,
                         s_b[1]*inv_surf,
                         s_b[2]*inv_surf};

      cs_real_t u_norm = bmasfl[f_id] * inv_surf / crom[c1];

      /* Boundary velocity according to physical BC */
      cs_real_3_t u_b;
      _b_face_velocity(f_id, c1, vel, bc_type, bc_a, bc_b, n_b, u_b);

      cs_real_t u_b_dot_n = cs_math_3_dot_product(u_b, n_b);

      cs_real_3_t u_f;
      for (int k = 0; k < 3; k++)
        u_f[k] = u_norm * n_b[k] + (u_b[k] - u_b_dot_n * n_b[k]);

      cs_real_33_t g1;
      cs_real_t inv_vol1 = cs_mq_cell_vol_inv(c1, c_disable_flag, cell_vol);
      for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
          g1[i][j] = u_f[i] * s_b[j] * inv_vol1;
        }
      }

      if (c1 < n_cells)
        cs_dispatch_sum<9>((cs_real_t *)grad_vel[c1],
                           (const cs_real_t *)g1,
                           b_sum_type);
    });

    ctx.wait();

    /* Apply Barth-Jespersen slope limiter on gradient tensor G_RT0 */
    if (   (   cs_glob_lagr_time_scheme->interpol_field_limiter
               == CS_LAGR_INTERPOL_LIMITER_SLOPE_VTX
            || cs_glob_lagr_time_scheme->interpol_field_limiter
               == CS_LAGR_INTERPOL_LIMITER_SLOPE_FACES)
        && cs_glob_lagr_extra_module[phase_id].cell_vel_min != nullptr
        && cs_glob_lagr_extra_module[phase_id].cell_vel_max != nullptr) {

      const cs_real_3_t *cell_min
        = cs_glob_lagr_extra_module[phase_id].cell_vel_min;
      const cs_real_3_t *cell_max
        = cs_glob_lagr_extra_module[phase_id].cell_vel_max;

      cs_array<cs_real_t> psi(n_cells);
      for (cs_lnum_t c = 0; c < n_cells; c++)
        psi[c] = 1.0;

      if (cs_glob_lagr_time_scheme->interpol_field_limiter
          == CS_LAGR_INTERPOL_LIMITER_SLOPE_VTX) {
        const cs_adjacency_t *c2v = cs_mesh_adjacencies_cell_vertices();
        const cs_real_t *vtx_coord = m->vtx_coord;

        for (cs_lnum_t c = 0; c < n_cells; c++) {
          const cs_real_t *xc = mq->cell_cen[c];
          for (cs_lnum_t k = c2v->idx[c]; k < c2v->idx[c+1]; k++) {
            cs_lnum_t v_id = c2v->ids[k];
            const cs_real_t *xv = &vtx_coord[3 * v_id];
            cs_real_t dx[3] = {xv[0] - xc[0], xv[1] - xc[1], xv[2] - xc[2]};

            for (int i = 0; i < 3; i++) {
              cs_real_t du = cs_math_3_dot_product(grad_vel[c][i], dx);
              cs_real_t d_max = cell_max[c][i] - vel[c][i];
              cs_real_t d_min = cell_min[c][i] - vel[c][i];

              if (du > d_max) {
                cs_real_t r = d_max / du;
                psi[c] = cs::min(psi[c], cs::max((cs_real_t)0.0, r));
              }
              else if (du < d_min) {
                cs_real_t r = d_min / du;
                psi[c] = cs::min(psi[c], cs::max((cs_real_t)0.0, r));
              }
            }
          }
        }
      }
      else { /* CS_LAGR_INTERPOL_LIMITER_SLOPE_FACES */
        const cs_real_3_t *i_face_cog = mq->i_face_cog;
        const cs_real_3_t *b_face_cog = mq->b_face_cog;

        for (cs_lnum_t f_id = 0; f_id < m->n_i_faces; f_id++) {
          cs_lnum_t c1 = i_face_cells[f_id][0];
          cs_lnum_t c2 = i_face_cells[f_id][1];
          const cs_real_t *xf = i_face_cog[f_id];

          if (c1 < n_cells) {
            const cs_real_t *xc = mq->cell_cen[c1];
            cs_real_t dx[3] = {xf[0] - xc[0], xf[1] - xc[1], xf[2] - xc[2]};
            for (int i = 0; i < 3; i++) {
              cs_real_t du = cs_math_3_dot_product(grad_vel[c1][i], dx);
              cs_real_t d_max = cell_max[c1][i] - vel[c1][i];
              cs_real_t d_min = cell_min[c1][i] - vel[c1][i];

              if (du > d_max) {
                cs_real_t r = d_max / du;
                psi[c1] = cs::min(psi[c1], cs::max((cs_real_t)0.0, r));
              }
              else if (du < d_min) {
                cs_real_t r = d_min / du;
                psi[c1] = cs::min(psi[c1], cs::max((cs_real_t)0.0, r));
              }
            }
          }
          if (c2 < n_cells) {
            const cs_real_t *xc = mq->cell_cen[c2];
            cs_real_t dx[3] = {xf[0] - xc[0], xf[1] - xc[1], xf[2] - xc[2]};
            for (int i = 0; i < 3; i++) {
              cs_real_t du = cs_math_3_dot_product(grad_vel[c2][i], dx);
              cs_real_t d_max = cell_max[c2][i] - vel[c2][i];
              cs_real_t d_min = cell_min[c2][i] - vel[c2][i];

              if (du > d_max) {
                cs_real_t r = d_max / du;
                psi[c2] = cs::min(psi[c2], cs::max((cs_real_t)0.0, r));
              }
              else if (du < d_min) {
                cs_real_t r = d_min / du;
                psi[c2] = cs::min(psi[c2], cs::max((cs_real_t)0.0, r));
              }
            }
          }
        }

        for (cs_lnum_t f_id = 0; f_id < m->n_b_faces; f_id++) {
          cs_lnum_t c = b_face_cells[f_id];
          const cs_real_t *xf = b_face_cog[f_id];
          if (c < n_cells) {
            const cs_real_t *xc = mq->cell_cen[c];
            cs_real_t dx[3] = {xf[0] - xc[0], xf[1] - xc[1], xf[2] - xc[2]};
            for (int i = 0; i < 3; i++) {
              cs_real_t du = cs_math_3_dot_product(grad_vel[c][i], dx);
              cs_real_t d_max = cell_max[c][i] - vel[c][i];
              cs_real_t d_min = cell_min[c][i] - vel[c][i];

              if (du > d_max) {
                cs_real_t r = d_max / du;
                psi[c] = cs::min(psi[c], cs::max((cs_real_t)0.0, r));
              }
              else if (du < d_min) {
                cs_real_t r = d_min / du;
                psi[c] = cs::min(psi[c], cs::max((cs_real_t)0.0, r));
              }
            }
          }
        }
      }

      /* Apply scalar limiter: G_c = psi_c * G_c. Preserves tr(G_c) = 0 */
      cs_gnum_t n_limited = 0;
      for (cs_lnum_t c = 0; c < n_cells; c++) {
        if (psi[c] < 1.0) {
          n_limited++;
          for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
              grad_vel[c][i][j] *= psi[c];
        }
      }

      if (   cs_glob_time_step->nt_cur <= 1
          || cs_glob_time_step->nt_cur == cs_glob_time_step->nt_prev + 1
          || cs_glob_time_step->nt_cur % 100 == 0) {
        cs_gnum_t g_n_limited = n_limited;
        cs_parall_counter(&g_n_limited, 1);
        bft_printf("[RT0 Slope Limiter] Limited cells: %llu / %llu\n",
                   (unsigned long long)g_n_limited,
                   (unsigned long long)cs_glob_mesh->n_g_cells);
      }
    }

    cs_halo_sync_var_strided(m->halo, CS_HALO_STANDARD,
                             (cs_real_t *)grad_vel, 9);
  }
}

/*----------------------------------------------------------------------------*/
