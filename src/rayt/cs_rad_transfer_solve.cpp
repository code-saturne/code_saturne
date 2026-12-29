/*============================================================================
 * Radiation solver main subroutine.
 *============================================================================*/

/* This file is part of code_saturne, a general-purpose CFD tool.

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
  Street, Fifth Floor, Boston, MA 02110-1301, USA. */

/*----------------------------------------------------------------------------*/

#include "base/cs_defs.h"

/*----------------------------------------------------------------------------
 * Standard C library headers
 *----------------------------------------------------------------------------*/

#include <assert.h>
#include <errno.h>
#include <stdio.h>
#include <stdarg.h>
#include <string.h>
#include <math.h>
#include <float.h>

#if defined(HAVE_MPI)
#include <mpi.h>
#endif

/*----------------------------------------------------------------------------
 *  Local headers
 *----------------------------------------------------------------------------*/

#include "bft/bft_error.h"
#include "bft/bft_printf.h"

#include "atmo/cs_atmo.h"
#include "alge/cs_blas.h"
#include "alge/cs_divergence.h"
#include "base/cs_array.h"
#include "base/cs_boundary_conditions.h"
#include "base/cs_boundary_zone.h"
#include "comb/cs_coal.h"
#include "base/cs_field.h"
#include "base/cs_field_default.h"
#include "base/cs_field_pointer.h"
#include "gui/cs_gui_util.h"
#include "base/cs_ht_convert.h"
#include "base/cs_internal_coupling.h"
#include "base/cs_log.h"
#include "base/cs_math.h"
#include "base/cs_mem.h"
#include "mesh/cs_mesh.h"
#include "base/cs_parall.h"
#include "base/cs_parameters.h"
#include "base/cs_parameters_check.h"
#include "base/cs_reducers.h"
#include "base/cs_thermal_model.h"
#include "base/cs_equation_iterative_solve.h"
#include "alge/cs_gradient.h"
#include "alge/cs_face_viscosity.h"
#include "base/cs_physical_constants.h"
#include "pprt/cs_physical_model.h"
#include "pprt/cs_combustion_model.h"
#include "cogz/cs_cogz_headers.h"
#include "base/cs_prototypes.h"
#include "alge/cs_sles.h"
#include "alge/cs_sles_it.h"
#include "base/cs_time_step.h"

#include "gui/cs_gui_radiative_transfer.h"
#include "rayt/cs_rad_transfer.h"
#include "rayt/cs_rad_transfer_absorption.h"
#include "rayt/cs_rad_transfer_pun.h"
#include "rayt/cs_rad_transfer_bcs.h"

/*----------------------------------------------------------------------------
 *  Header for the current file
 *----------------------------------------------------------------------------*/

#include "rayt/cs_rad_transfer_solve.h"

/*=============================================================================
 * Additional Doxygen documentation
 *============================================================================*/

/*  \file cs_rad_transfer_solve.cpp */

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

static int ipadom = 0;

/*=============================================================================
 * Local Macro Definitions
 *============================================================================*/

/*=============================================================================
 * Local type definitions
 *============================================================================*/

/*============================================================================
 * Public function definitions for fortran API
 *============================================================================*/

/*============================================================================
 * Private function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------
 * Descend binary tree for the lexicographical ordering of axis coordinates.
 *
 * parameters:
 *   s     <-- axial coordinate
 *   level <-- level of the binary tree to descend
 *   n     <-- number of entities in the binary tree to descend
 *   order <-> ordering array
 *----------------------------------------------------------------------------*/

inline static void
_order_axis_descend_tree(const cs_real_t   s[],
                         size_t            level,
                         const size_t      n,
                         cs_lnum_t         order[])
{
  const cs_real_t eps = 1e-24;

  size_t i_save, i1, i2, lv_cur;

  i_save = (size_t)(order[level]);

  while (level <= (n/2)) {

    lv_cur = (2*level) + 1;

    if (lv_cur < n - 1) {

      i1 = (size_t)(order[lv_cur+1]);
      i2 = (size_t)(order[lv_cur]);

      if (s[i1] > s[i2])
        lv_cur++;
      else if (s[i1] + eps > s[i2] && i1 > i2)
        lv_cur++;

    }

    if (lv_cur >= n) break;

    i1 = i_save;
    i2 = (size_t)(order[lv_cur]);

    if (s[i1] > s[i2])
      break;
    if (s[i1] + eps >= s[i2] && i1 >= i2)
      break;

    order[level] = order[lv_cur];
    level = lv_cur;

  }

  order[level] = i_save;
}

/*----------------------------------------------------------------------------
 * Order cells based on an axis coordinate and original numbering.
 *
 * parameters:
 *   s     <-- axial coordinate
 *   order --> pointer to pre-allocated ordering table
 *   n     <-- number of entities considered
 *----------------------------------------------------------------------------*/

static void
_order_axis(const cs_real_t  s[],
            cs_lnum_t        order[],
            const size_t     n)
{
  size_t i;
  cs_lnum_t o_save;

  /* Initialize ordering array */

  for (i = 0; i < n; i++)
    order[i] = i;

  if (n < 2)
    return;

  /* Create binary tree */

  i = (n / 2);
  do {
    i--;
    _order_axis_descend_tree(s, i, n, order);
  } while (i > 0);

  /* Sort binary tree */

  for (i = n - 1; i > 0; i--) {
    o_save   = order[0];
    order[0] = order[i];
    order[i] = o_save;
    _order_axis_descend_tree(s, 0, i, order);
  }

}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Order linear solvers for DOM radiative model.
 */
/*----------------------------------------------------------------------------*/

static void
_order_by_direction(void)
{
  const cs_mesh_t *m = cs_glob_mesh;
  const cs_mesh_quantities_t *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_real_3_t *restrict cell_cen = fvq->cell_cen;

  /* Global direction id */
  int kdir = 0;

  cs_dispatch_context ctx;
  cs_array<cs_real_t> s(n_cells);

  for (int kk = -1; kk < 2; kk+=2) {
    for (int ii = -1; ii < 2; ii+=2) {
      for (int jj = -1; jj < 2; jj+=2) {
        for (int dir_id = 0; dir_id < cs_glob_rad_transfer_params->ndirs;
             dir_id++, kdir++) {

          cs_real_t v[3] = {ii*cs_glob_rad_transfer_params->vect_s[dir_id][0],
                            jj*cs_glob_rad_transfer_params->vect_s[dir_id][1],
                            kk*cs_glob_rad_transfer_params->vect_s[dir_id][2]};

          char name[80];
          snprintf(name, 79, "%s%03d", "radiation_", kdir+1);

          cs_sles_t *sles = cs_sles_find(-1, name);

          if (sles == nullptr) {

            if (   cs_glob_rad_transfer_params->dispersion == false
                && ctx.use_gpu() == false) {

              cs_sles_it_t *sc = cs_sles_it_define(-1,
                                                   name,
                                                   CS_SLES_P_GAUSS_SEIDEL,
                                                   0,      /* poly_degree */
                                                   1000);  /* n_max_iter */

              cs_host_context &h_ctx = static_cast<cs_host_context&>(ctx);

              h_ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t  c_id) {
                s[c_id] =   v[0]*cell_cen[c_id][0]
                          + v[1]*cell_cen[c_id][1]
                          + v[2]*cell_cen[c_id][2];
              });

              cs_lnum_t *order;
              CS_MALLOC(order, n_cells, cs_lnum_t);

              _order_axis(s, order, n_cells);

              cs_sles_it_assign_order(sc, &order); /* becomes owner of order */

            }
            else { /* In case of dispersion, Jacobi and Gauss-Seidel
                      usually exhibit quite bad convergence,
                      and Gauss-Seidel is not usable on GPU. */

              (void)cs_sles_it_define(-1,
                                      name,
                                      CS_SLES_BICGSTAB,
                                      0,       /* poly_degree */
                                      10000);  /* n_max_iter */

            }

          } /* If linear solver as not already associated */

        }
      }
    }
  }

}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Order the cells along the solar direction for the direct radiation
 *        solver, so that Gauss-Seidel gives the upwind solution in one sweep.
 *
 * The solar direction changes with time: the order is updated when the
 * direction changes. A solver of another type, defined by the user, is
 * left unchanged.
 *
 * \param[in]  v  solar direction (unit vector)
 */
/*----------------------------------------------------------------------------*/

static void
_order_direct_radiation(const cs_real_t  v[3])
{
  static cs_real_t v_prev[3] = {0., 0., 0.};

  cs_dispatch_context ctx;

  /* Same restrictions as in _order_by_direction */
  if (   cs_glob_rad_transfer_params->dispersion == true
      || ctx.use_gpu() == true)
    return;

  const char name[] = "direct_radiation";
  cs_sles_t *sles = cs_sles_find(-1, name);

  if (sles == nullptr) {
    (void)cs_sles_it_define(-1,
                            name,
                            CS_SLES_P_GAUSS_SEIDEL,
                            0,      /* poly_degree */
                            1000);  /* n_max_iter */
    sles = cs_sles_find(-1, name);
  }
  else if (cs_math_3_dot_product(v, v_prev) > 1. - 1.e-14)
    return;

  if (strcmp(cs_sles_get_type(sles), "cs_sles_it_t") != 0)
    return;

  cs_sles_it_t *sc
    = static_cast<cs_sles_it_t *>(cs_sles_get_context(sles));
  if (cs_sles_it_get_type(sc) != CS_SLES_P_GAUSS_SEIDEL)
    return;

  const cs_lnum_t n_cells = cs_glob_mesh->n_cells;
  const cs_real_3_t *cell_cen = cs_glob_mesh_quantities->cell_cen;

  cs_array<cs_real_t> s(n_cells);
  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++)
    s[c_id] = cs_math_3_dot_product(v, cell_cen[c_id]);

  cs_lnum_t *order;
  CS_MALLOC(order, n_cells, cs_lnum_t);

  _order_axis(s.data(), order, n_cells);

  cs_sles_it_assign_order(sc, &order); /* becomes owner of order */

  for (int i = 0; i < 3; i++)
    v_prev[i] = v[i];
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Radiative flux and source term computation
 *
 * 1/ Luminance data at domain boundaries
 *       (BC: reflection and isotropic emission)
 *                              ->  ->           ->
 * 2/ Compute radiance L(x, s) at point x
 *                          d L
 *    by solving equation : --- = -TK.L +TS
 *                          d S
 *                              ->                o
 *    also expressed as: div (L.S ) = -TK.L + TK.L
 *                            ->   /   -> -> ->
 * 3/ Compute flux densities  Q = /  L(X, S).S domega
 *                               /4.pi
 *                                 /   -> ->
 *        and absorption      Sa= /  L(X, S). domega
 *                               /4.pi
 *    by integration of radiances over solid angles.
 *    Note: it is useful to compute the heating rate
 *    -----
 *                                        /   -> ->  ->  ->
 * 4/ Compute the incident flux Qincid = /  L(X ,S ).S . N domega
 *                                      /->->
 *       ->                            / S.N >0
 *       N fluid to wall normal
 *
 * \param[in]     gg_id          number of the i-th gray gas
 * \param[in]     w_gg           Weights of the i-th gray gas at boundaries
 * \param[in]     tempk          temperature in Kelvin
 * \param[in]     ckg            gas mix absorption coefficient
 * \param[in]     bc_type        boundary face types
 * \param[in,out] bc_coeffs_rad  boundary condition work array for the radiance
 * \param[in,out] flurds         pseudo mass flux work array (interior faces)
 * \param[in,out] flurdb         pseudo mass flux work array (boundary faces)
 * \param[in,out] viscf          visc*surface/dist work array at interior faces
 * \param[in,out] viscb          visc*surface/dist work array at boundary faces
 * \param[in,out] rhs            work array for RHS
 * \param[in,out] rovsdt         work array for unsteady term
 * \param[out]    q              explicit flux density vector
 * \param[out]    int_rad_domega integral of I dOmega
 * \param[out]    int_abso       work array for absorption
 * \param[out]    int_emi        work array for emission
 * \param[out]    int_rad_ist    work array for implicit source term
 * \param[in]     wq_gg          quadrature weight of the band
 * \param[in,out] i_rad_flux     upwind radiative flux at interior faces,
 *                               summed over directions and bands, or nullptr
 * \param[in,out] b_rad_flux     upwind radiative flux at boundary faces,
 *                               summed over directions and bands, or nullptr
 */
/*----------------------------------------------------------------------------*/

static void
_cs_rad_transfer_sol(int                        gg_id,
                     cs_real_t                  w_gg[],
                     const cs_real_t *restrict  tempk,
                     const cs_real_t *restrict  ckg,
                     int                        bc_type[],
                     cs_field_bc_coeffs_t      *bc_coeffs_rad,
                     cs_real_t        *restrict flurds,
                     cs_real_t        *restrict flurdb,
                     cs_real_t        *restrict viscf,
                     cs_real_t        *restrict viscb,
                     cs_real_t        *restrict rhs,
                     cs_real_t        *restrict rovsdt,
                     cs_real_3_t      *restrict q,
                     cs_real_t        *restrict int_rad_domega,
                     cs_real_t        *restrict int_abso,
                     cs_real_t        *restrict int_emi,
                     cs_real_t        *restrict int_rad_ist,
                     cs_real_t                  wq_gg,
                     cs_real_t        *restrict i_rad_flux,
                     cs_real_t        *restrict b_rad_flux)
{
  const cs_mesh_t *m = cs_glob_mesh;
  const cs_mesh_quantities_t *fvq = cs_glob_mesh_quantities;
  cs_lnum_t n_b_faces = m->n_b_faces;
  cs_lnum_t n_i_faces = m->n_i_faces;
  cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;
  cs_lnum_t n_cells = m->n_cells;

  const cs_nreal_3_t *b_face_u_normal = fvq->b_face_u_normal;
  const cs_nreal_3_t *i_face_u_normal = fvq->i_face_u_normal;
  const cs_real_t  *i_face_surf = fvq->i_face_surf;
  const cs_real_t  *b_face_surf = fvq->b_face_surf;
  const cs_real_t *cell_vol = fvq->cell_vol;

  const cs_real_t c_stefan = cs_physical_constants_stephan;
  const cs_real_t onedpi  = 1.0 / cs_math_pi;

  /* Shorter notation */
  cs_rad_transfer_params_t *rt_params = cs_glob_rad_transfer_params;

  /* Field id if directions are not stored */
  int f_id = -1;

  cs_real_t *coefap = nullptr;
  cs_real_t *cofafp = nullptr;
  cs_real_t *radiance = nullptr;
  cs_real_t *radiance_prev = nullptr;
  cs_equation_param_t *eqp = nullptr;
  if (!(rt_params->save_radiance_dir)) {
    f_id = CS_FI_(radiance, gg_id)->id;
    coefap = bc_coeffs_rad->a;
    cofafp = bc_coeffs_rad->af;
    radiance = CS_FI_(radiance, gg_id)->val;
    radiance_prev = CS_FI_(radiance, gg_id)->val_pre;
    eqp = cs_field_get_equation_param(CS_FI_(radiance, gg_id));
  }

  int verbosity = rt_params->verbosity;
  if (cs_log_default_is_active() == false)
    verbosity -= 2;

  /* Total incident radiative flux  */
  cs_field_t *f_qinci = CS_F_(qinci);

  cs_field_t *f_snplus = cs_field("rad_net_flux");

  cs_dispatch_context ctx;

  /* Allocate work arrays */

  cs_array<cs_real_t> ck_u_d;
  cs_array<cs_real_t> rhs0(n_cells_ext);
  cs_array<cs_real_t> dpvar(n_cells_ext);

  /* Exponential scheme: outgoing projected area and scaled extinction.
     The cell value is then the outgoing radiance, not the mean one: not
     applied to the diffuse solar bands, whose scattering source couples
     the directions (their reduced extinction keeps tau small). */
  const bool exp_scheme
    =    rt_params->exp_scheme
      && !cs::any_eq(gg_id, rt_params->atmo_df_id, rt_params->atmo_df_o3_id);
  cs_array<cs_real_t> a_out;
  cs_array<cs_real_t> rovsdt_exp;
  if (exp_scheme) {
    a_out.reshape(n_cells_ext);
    rovsdt_exp.reshape(n_cells_ext);
  }

  /* Atmospheric (plane-parallel) radiation: the outgoing area is built
     from the component of the direction along the gravity,
     A_out = |s.g| H_c, with H_c = 1/2 sum_f |n_f.g| S_f the horizontal
     projected area of the cell; the transmission of a horizontally
     homogeneous layer is then exact, whatever the shape of the cells. */
  cs_real_t g_u[3] = {0., 0., 0.};
  bool exp_layered = false;
  cs_array<cs_real_t> h_proj;
  if (exp_scheme && rt_params->atmo_model != CS_RAD_ATMO_3D_NONE) {
    const cs_real_t *grav = cs_glob_physical_constants->gravity;
    const cs_real_t g_n = cs_math_3_norm(grav);
    if (g_n > 0.) {
      exp_layered = true;
      for (int i = 0; i < 3; i++)
        g_u[i] = grav[i] / g_n;
    }
  }
  if (exp_layered) {
    h_proj.reshape(n_cells_ext);
    cs_real_t *_h_proj = h_proj.data();
    const cs_lnum_2_t *i_face_cells = m->i_face_cells;
    const cs_lnum_t *b_face_cells = m->b_face_cells;
    const cs_real_t g_x = g_u[0], g_y = g_u[1], g_z = g_u[2];

    cs_dispatch_sum_type_t i_sum_type
      = ctx.get_parallel_for_i_faces_sum_type(m);
    cs_dispatch_sum_type_t b_sum_type
      = ctx.get_parallel_for_b_faces_sum_type(m);

    cs_arrays_set_zero<cs_real_t, 1>(ctx, n_cells_ext, _h_proj);
    ctx.wait();

    ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
      const cs_nreal_t *n = i_face_u_normal[face_id];
      const cs_real_t h_f
        = 0.5 * cs::abs(g_x*n[0] + g_y*n[1] + g_z*n[2]) * i_face_surf[face_id];
      const cs_lnum_t c_id_l = i_face_cells[face_id][0];
      const cs_lnum_t c_id_r = i_face_cells[face_id][1];
      if (c_id_l < n_cells)
        cs_dispatch_sum(&_h_proj[c_id_l], h_f, i_sum_type);
      if (c_id_r < n_cells)
        cs_dispatch_sum(&_h_proj[c_id_r], h_f, i_sum_type);
    });

    ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
      const cs_nreal_t *n = b_face_u_normal[face_id];
      const cs_real_t h_f
        = 0.5 * cs::abs(g_x*n[0] + g_y*n[1] + g_z*n[2]) * b_face_surf[face_id];
      cs_dispatch_sum(&_h_proj[b_face_cells[face_id]], h_f, b_sum_type);
    });

    ctx.wait();
  }

  /* Specific heat capacity of the bulk phase */
  // CAUTION FOR NEPTUNE INTEGRATION HERE

  cs_array<cs_real_t> dcp(n_cells_ext);

  if (cs_glob_fluid_properties->icp > 0) {
    const cs_real_t *f_cp_val = CS_F_(cp)->val;
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
      dcp[cell_id] = 1. / f_cp_val[cell_id];
    });
  }
  else {
    const cs_real_t dcp0 = 1.0 / cs_glob_fluid_properties->cp0;
    cs_arrays_set_value<cs_real_t, 1>(ctx, n_cells, dcp0, dcp);
  }
  ctx.wait();

  /* Upwards/Downwards atmospheric integration */
  /* Postprocessing atmospheric upwards and downwards flux */
  cs_field_t *f_up = nullptr, *f_down = nullptr;
  cs_real_t *ck_u = nullptr, *ck_d = nullptr;
  cs_real_t *w0 = nullptr, *g_apc = nullptr;

  if (rt_params->atmo_model != CS_RAD_ATMO_3D_NONE) {
    f_up = cs_field_try("rad_flux_up");
    f_down = cs_field_try("rad_flux_down");

    ck_u_d.reshape(n_cells_ext);
    ck_u = cs_field("rad_absorption_coeff_up")->val;
    ck_d = cs_field("rad_absorption_coeff_down")->val;

    w0 = cs_field("simple_diffusion_albedo")->val;
    /* asymmetry factor for aerosol plus cloud */
    g_apc = cs_field("asymmetry_factor")->val;
  }

  cs_real_t vect_s[3];
  cs_real_t domegat = 0;
  bool one_dir = false;
  cs_real_t muzero_cor = 0.;
  /* For direct solar radiation */
  if (cs::any_eq(gg_id, rt_params->atmo_dr_id, rt_params->atmo_dr_o3_id)) {
    one_dir = true;
    domegat = cs_math_pi;
  }

  /* Compute the Angular direction */
  if (rt_params->atmo_model != CS_RAD_ATMO_3D_NONE) {
    /* Computes universal time coordinate */
    cs_real_t utc = (cs_real_t)cs_glob_atmo_option->shour
      + (cs_real_t)cs_glob_atmo_option->smin / 60.
      + (cs_real_t)cs_glob_atmo_option->ssec / 3600.;

    if (cs::any_eq(cs_glob_time_step_options->idtvar,
                   CS_TIME_STEP_CONSTANT, CS_TIME_STEP_ADAPTIVE))
      utc += cs_glob_time_step->t_cur / 3600.;

    cs_real_t albedo, omega, fo, za;
    cs_atmo_compute_solar_angles(cs_glob_atmo_option->latitude,
                                 cs_glob_atmo_option->longitude,
                                 (cs_real_t)cs_glob_atmo_option->squant,
                                 utc,
                                 0, /* no Sea */
                                 &albedo,
                                 &za,
                                 &muzero_cor,
                                 &omega,
                                 &fo);

    /* For direct solar radiation */
    if (cs::any_eq(gg_id, rt_params->atmo_dr_id, rt_params->atmo_dr_o3_id)) {

      /* Zenithal angle:
       * muzero is almost cos(za),
       * but take earth curvature into account */
      cs_real_t sinza = sqrt(1. - muzero_cor * muzero_cor);

      vect_s[0] = - sinza * sin(omega);
      vect_s[1] = - sinza * cos(omega);
      vect_s[2] = - muzero_cor; /*  cos(za) */;

      if (verbosity > 0)
        bft_printf("     Solar direction [%f, %f, %f]\n",
                   vect_s[0], vect_s[1], vect_s[2]);

      _order_direct_radiation(vect_s);
    }
  }

  /* Initialization */

  /* Number of bands (stride) */
  cs_lnum_t stride = 1;
  if (rt_params->nwsgg > 0)
    stride = rt_params->nwsgg;

  /* Pointer to the spectral flux density field */
  cs_field_t *f_qinspe = nullptr;
  if (   rt_params->imoadf  >= 1
      || rt_params->immadfs > 0
      || rt_params->imfsck  == 1
      || rt_params->imrcfsk == 1
      || rt_params->atmo_model != CS_RAD_ATMO_3D_NONE)
    f_qinspe = cs_field_try("spectral_rad_incident_flux");

  if (cs_glob_time_step->nt_cur == cs_glob_time_step->nt_prev + 1)
    _order_by_direction();

  /*                              / -> ->
   * Correct BCs to ensure : pi= /  s. n domega
   *                            /2PI
   */

  /* if direction are not stored, there is a renormalisation done
   * TODO why not done directly in bcs?
   * */
  if (!(rt_params->save_radiance_dir)) {
    if (!one_dir) {
      cs_span<cs_real_t> snplus(f_snplus->val, n_b_faces);

      snplus.zero(ctx);

      for (int dir_id = 0; dir_id < rt_params->ndirs; dir_id++) {
        cs_real_t vect_s_dir[3] = {rt_params->vect_s[dir_id][0],
                                   rt_params->vect_s[dir_id][1],
                                   rt_params->vect_s[dir_id][2]};
        domegat = rt_params->angsol[dir_id];

        ctx.parallel_for(n_b_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
          for (int kk = -1; kk <= 1; kk+=2) {
            for (int ii = -1; ii <= 1; ii+=2) {
              for (int jj = -1; jj <= 1; jj+=2) {
                cs_real_t v_s[3] = {ii * vect_s_dir[0],
                                    jj * vect_s_dir[1],
                                    kk * vect_s_dir[2]};
                cs_real_t aa = cs_math_3_dot_product(v_s,
                                                     b_face_u_normal[face_id]);
                snplus[face_id] += 0.5 * (-aa + cs::abs(aa)) * domegat;
              }
            }
          }
        });
      }

      ctx.parallel_for(n_b_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
        coefap[face_id] *= cs_math_pi / snplus[face_id];
        cofafp[face_id] *= cs_math_pi / snplus[face_id]; //FIXME useless.
      });
    }
  }

  /* Save rhs in buffer, reload at each change of direction */
  cs_array_real_copy(n_cells, rhs, rhs0);

  /* initialization for integration in following loops */
  cs_arrays_set_zero<cs_real_t, 1>(ctx, n_b_faces, f_qinci->val, f_snplus->val);

  cs_arrays_set_zero<cs_real_t, 1>(ctx,
                                   n_cells_ext,
                                   int_rad_domega,
                                   int_abso,
                                   int_emi,
                                   int_rad_ist);

  cs_arrays_set_zero<cs_real_t, 3>(ctx, n_cells_ext,
                                   reinterpret_cast<cs_real_t *>(q));

  /* rovsdt loaded once only */

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
    rovsdt[cell_id] = cs::max(rovsdt[cell_id], 0.0);
  });

  ctx.wait();

  /* Angular discretization */

  int rt_n_dirs = rt_params->ndirs;
  int kdir = 0;

  /* When having only one direction, one pass is enough... */
  bool finished = false;

  for (int kk = -1; kk <= 1 && !finished; kk+=2) {
    for (int ii = -1; ii <= 1 && !finished; ii+=2) {
      for (int jj = -1; jj <= 1 && !finished; jj+=2) {

        for (int dir_id = 0;
             dir_id < rt_n_dirs && !finished;
             dir_id++, kdir++) {

          char sles_name[80];

          int n_dirs = 8 * rt_n_dirs;
          if (one_dir) {
            snprintf(sles_name, 79, "%s", "direct_radiation");
            finished = true;
            n_dirs = 1;
          }
          /* Many directions */
          else {
            vect_s[0] = ii * rt_params->vect_s[dir_id][0];
            vect_s[1] = jj * rt_params->vect_s[dir_id][1];
            vect_s[2] = kk * rt_params->vect_s[dir_id][2];
            domegat = rt_params->angsol[dir_id];

            /* Global direction id */
            snprintf(sles_name, 79, "%s%03d", "radiation_", kdir+1);
          }
          int rad_id = n_dirs * gg_id + kdir;

          /* Get field by direction and by band if needed */
          if (rt_params->save_radiance_dir) {
            radiance = CS_FI_(radiance, rad_id)->val;
            radiance_prev = CS_FI_(radiance, rad_id)->val_pre;

            /* get BC coeffs Allocate specific arrays for the radiative
             * transfer module */
            bc_coeffs_rad = CS_FI_(radiance, rad_id)->bc_coeffs;
            eqp = cs_field_get_equation_param(CS_FI_(radiance, rad_id));
          }

          /* Update boundary condition coefficients
           * Note: In Atmo, emissivity is useful only for InfraRed
           * */
          cs_real_t *bpro_eps = nullptr;
          if ( rt_params->atmo_model == CS_RAD_ATMO_3D_NONE
              ||  gg_id == rt_params->atmo_ir_id)
            bpro_eps = cs_field("emissivity")->val;

          if (rt_params->atmo_model != CS_RAD_ATMO_3D_NONE)
            cs_rad_transfer_bc_coeffs_dom(bc_type,
                                          vect_s,
                                          bpro_eps,
                                          w_gg,
                                          gg_id,
                                          bc_coeffs_rad);

          /* Spatial discretization */

          /* Explicit source term */
          for (cs_lnum_t cell_id = 0; cell_id < n_cells; cell_id++)
            rhs[cell_id] = rhs0[cell_id];

          /* Upwards/Downwards atmospheric integration */
          if (rt_params->atmo_model != CS_RAD_ATMO_3D_NONE) {

            const cs_real_t *grav = cs_glob_physical_constants->gravity;

            cs_real_t mu = cs_math_3_dot_product(grav, vect_s)
                         / cs_math_3_norm(grav);

            int atmo_ir_id = rt_params->atmo_ir_id;
            bool diffuse_solar_ir_or_uv = cs::any_eq(gg_id,
                                                     rt_params->atmo_df_id,
                                                     rt_params->atmo_df_o3_id);
            cs_real_t *radiance_op = nullptr;

            if (diffuse_solar_ir_or_uv) {
              /* Delta function for the moment: take the opposite direction */
              /* Opposite direction */
              int kdir2 = kdir -     jj * rt_n_dirs
                               - 2 * ii * rt_n_dirs
                               - 4 * kk * rt_n_dirs;
              int rad_id2 = n_dirs * gg_id + kdir2;
              radiance_op = CS_FI_(radiance, rad_id2)->val;
            }

            ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
              cs_real_t ck_op;
              /* ck contains dtau/dz */
              if (mu < 0.0) {
                ck_u_d[cell_id] = ck_u[gg_id + cell_id * stride];
                ck_op = ck_d[gg_id + cell_id * stride];
              }
              /* Down */
              else {
                ck_u_d[cell_id] = ck_d[gg_id + cell_id * stride];
                ck_op = ck_u[gg_id + cell_id * stride];
              }

              rovsdt[cell_id] =  ck_u_d[cell_id] * cell_vol[cell_id];

              /* Emission in Infra red */
              if (gg_id == atmo_ir_id)
                rhs[cell_id] =   ck_u_d[cell_id] * cell_vol[cell_id]
                             * c_stefan * cs::pow4(tempk[cell_id]) * onedpi;

              /* For atmospheric flow, solar diffuse band has emission
               * from direct solar absorption
               * */

              /* Diffuse Solar IR (H2O band)
               * or Diffuse Solar UV (O3 band) */
              if (diffuse_solar_ir_or_uv) {
                cs_real_t factor = 0;
                /* w0 (1 +- g) S0 */
                cs_real_t _w0 = w0[gg_id + cell_id * stride];

                /* g assymmetry factor */
                cs_real_t _gapc= g_apc[gg_id + cell_id * stride];

                if (mu < 0)
                  factor = 0.5 * (1. - _gapc);
                /* Down */
                else
                  factor = 0.5 * (1. + _gapc);

                /* Direct to diffuse */
                /* Note: rhs already contains S0 * cell_vol */
                rhs[cell_id] *= _w0 * factor;

                /* Implicit contribution of P(cos(THETA)=1) Diffus -> Diffus */
                factor = 0.5 * (1. + _gapc);
                rovsdt[cell_id] *= (1. - _w0 * factor);

                factor = 0.5 * (1. - _gapc);
                rhs[cell_id] +=  ck_op * _w0 * factor
                  * radiance_op[cell_id] * cell_vol[cell_id];
              }
            });
          }

          /* Implicit source term (rovsdt seen above) */

          if (rt_params->dispersion) {
            const cs_real_t disp_coeff
              = rt_params->dispersion_coeff;
            const cs_real_t pi = cs_math_pi;
            const cs_real_t tan_alpha
              =    sqrt(domegat * (4.*pi - domegat))
                 / (2. * pi - domegat);

            ctx.parallel_for(n_i_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
              viscf[face_id] = disp_coeff * tan_alpha * i_face_surf[face_id];
            });
          }
          else {
            cs_arrays_set_zero<cs_real_t, 1>(ctx, n_i_faces, viscf);
          }

          cs_arrays_set_zero<cs_real_t, 1>(ctx, n_b_faces, viscb);

          /* Exponential scheme: the extinction and the volume sources are
             scaled by (e^tau - 1)/tau, tau = rovsdt / A_out being the optical
             thickness of the cell along the direction, so that the upwind
             scheme transmits e^-tau (exact for a slab). A_out is the mean
             chord outgoing area, or |s.g| H_c for the atmospheric radiation
             (see above). */
          cs_real_t *rovsdt_dir = rovsdt;
          if (exp_scheme) {
            const cs_lnum_2_t *i_face_cells = m->i_face_cells;
            const cs_lnum_t *b_face_cells = m->b_face_cells;
            const cs_real_t s_x = vect_s[0], s_y = vect_s[1], s_z = vect_s[2];
            cs_real_t *_a_out = a_out.data();
            cs_real_t *_rovsdt_exp = rovsdt_exp.data();

            if (exp_layered) {
              const cs_real_t s_g
                = cs::abs(s_x*g_u[0] + s_y*g_u[1] + s_z*g_u[2]);
              const cs_real_t *_h_proj = h_proj.data();
              ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
                _a_out[c_id] = s_g * _h_proj[c_id];
              });
            }
            else {

              cs_dispatch_sum_type_t i_sum_type
                = ctx.get_parallel_for_i_faces_sum_type(m);
              cs_dispatch_sum_type_t b_sum_type
                = ctx.get_parallel_for_b_faces_sum_type(m);

              cs_arrays_set_zero<cs_real_t, 1>(ctx, n_cells_ext, _a_out);
              ctx.wait();

              ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE
                                       (cs_lnum_t face_id) {
                const cs_nreal_t *n = i_face_u_normal[face_id];
                const cs_real_t sn
                  = (s_x*n[0] + s_y*n[1] + s_z*n[2]) * i_face_surf[face_id];
                const cs_lnum_t c_id_l = i_face_cells[face_id][0];
                const cs_lnum_t c_id_r = i_face_cells[face_id][1];
                if (sn > 0.) {
                  if (c_id_l < n_cells)
                    cs_dispatch_sum(&_a_out[c_id_l], sn, i_sum_type);
                }
                else if (c_id_r < n_cells)
                  cs_dispatch_sum(&_a_out[c_id_r], -sn, i_sum_type);
              });

              /* Boundary faces with a homogeneous Neumann condition let the
                 radiance pass through (infinite extrusion): not an outlet */
              const cs_real_t *coefb = bc_coeffs_rad->b;
              ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE
                                       (cs_lnum_t face_id) {
                const cs_nreal_t *n = b_face_u_normal[face_id];
                const cs_real_t sn
                  = (s_x*n[0] + s_y*n[1] + s_z*n[2]) * b_face_surf[face_id];
                if (sn > 0. && coefb[face_id] < 0.5)
                  cs_dispatch_sum(&_a_out[b_face_cells[face_id]], sn,
                                  b_sum_type);
              });

            } /* End of mean chord outgoing area */

            ctx.wait();

            ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
              cs_real_t f = 1.;
              if (_a_out[c_id] > 0.) {
                /* Bounded: the transmission is already negligible */
                const cs_real_t tau
                  = cs::min(rovsdt[c_id] / _a_out[c_id], 30.);
                if (tau > 1.e-8)
                  f = expm1(tau) / tau;
              }
              _rovsdt_exp[c_id] = f * rovsdt[c_id];
              rhs[c_id] *= f;
              /* Keep the factor for the absorption and emission */
              _a_out[c_id] = f;
            });

            ctx.wait();

            rovsdt_dir = _rovsdt_exp;
          }

          /* Because we deal with an increment */
          if (rt_params->save_radiance_dir) {
            f_id = CS_FI_(radiance, rad_id)->id;
            ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
              rhs[c_id] -= rovsdt_dir[c_id] * radiance_prev[c_id];
            });
          }
          else {
            /* If direction are not stored, start by 0 */
            cs_arrays_set_zero<cs_real_t, 1>(ctx, n_cells_ext,
                                             radiance, radiance_prev);
          }

          ctx.parallel_for(n_i_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
            flurds[face_id] =   cs_math_3_dot_product(vect_s,
                                                      i_face_u_normal[face_id])
                              * i_face_surf[face_id];
          });

          ctx.parallel_for(n_b_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
            flurdb[face_id] =    cs_math_3_dot_product(vect_s,
                                                       b_face_u_normal[face_id])
                               * b_face_surf[face_id];
          });

          ctx.wait();

          /* Resolution
             ---------- */

          /* In case of a theta-scheme, set theta = 1;
             no relaxation in steady case either */

          cs_sles_push(f_id, sles_name);

          cs_equation_iterative_solve_scalar(0,   /* idtvar */
                                             1,   /* external sub-iteration */
                                             f_id,
                                             sles_name,
                                             0,   /* iescap */
                                             0,   /* imucpp */
                                             -1,  /* normp */
                                             eqp,
                                             radiance_prev,
                                             radiance_prev,
                                             bc_coeffs_rad,
                                             flurds,
                                             flurdb,
                                             viscf,
                                             viscb,
                                             viscf,
                                             viscb,
                                             nullptr,
                                             nullptr,
                                             nullptr,
                                             nullptr, /* icvfli (upwind) */
                                             rovsdt_dir,
                                             rhs,
                                             radiance,
                                             dpvar,
                                             nullptr,
                                             nullptr);

          cs_sles_pop(f_id);

          /* Upwind face fluxes, for the conservative source term */
          if (i_rad_flux != nullptr) {
            if (m->halo != nullptr)
              cs_halo_sync_var(m->halo, CS_HALO_STANDARD, radiance);

            const cs_lnum_2_t *i_face_cells = m->i_face_cells;
            const cs_lnum_t *b_face_cells = m->b_face_cells;
            const cs_real_t *coefa = bc_coeffs_rad->a;
            const cs_real_t *coefb = bc_coeffs_rad->b;
            const cs_real_t *_radiance = radiance;
            const cs_real_t w_dir = wq_gg * domegat;
            const cs_real_t d_x = vect_s[0], d_y = vect_s[1];
            const cs_real_t d_z = vect_s[2];

            ctx.parallel_for(n_i_faces, [=] CS_F_HOST_DEVICE
                             (cs_lnum_t face_id) {
              const cs_nreal_t *n = i_face_u_normal[face_id];
              const cs_real_t sn
                = (d_x*n[0] + d_y*n[1] + d_z*n[2]) * i_face_surf[face_id];
              const cs_lnum_t c_id = (sn > 0.) ?
                i_face_cells[face_id][0] : i_face_cells[face_id][1];
              i_rad_flux[face_id] += w_dir * sn * _radiance[c_id];
            });

            ctx.parallel_for(n_b_faces, [=] CS_F_HOST_DEVICE
                             (cs_lnum_t face_id) {
              const cs_nreal_t *n = b_face_u_normal[face_id];
              const cs_real_t sn
                = (d_x*n[0] + d_y*n[1] + d_z*n[2]) * b_face_surf[face_id];
              const cs_lnum_t c_id = b_face_cells[face_id];
              const cs_real_t rad_f = (sn > 0.) ?
                _radiance[c_id]
                : coefa[face_id] + coefb[face_id]*_radiance[c_id];
              b_rad_flux[face_id] += w_dir * sn * rad_f;
            });

            ctx.wait();
          }

          /* Integration of fluxes and source terms
           * Increment absorption and emission for Atmo on the fly */

          if (rt_params->atmo_model != CS_RAD_ATMO_3D_NONE) {
            const int atmo_ir_id = rt_params->atmo_ir_id;
            /* Exponential scheme: same scaling as in the transport */
            const cs_real_t *f_exp = (exp_scheme) ? a_out.data() : nullptr;
            ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
              cs_real_t aa = radiance[cell_id] * domegat;
              int_rad_domega[cell_id] += aa;
              const cs_real_t ck_f = (f_exp != nullptr) ?
                ck_u_d[cell_id] * f_exp[cell_id] : ck_u_d[cell_id];
              /* Absorption */
              int_abso[cell_id] += ck_f * aa;
              /* No emission in solar bands
               * TODO: transfer from direct to diffuse solar? */
              if (gg_id == atmo_ir_id) {
                /* Emmission */
                int_emi[cell_id] -=   ck_f
                                    * c_stefan * domegat * onedpi
                                    * cs::pow4(tempk[cell_id]);

                int_rad_ist[cell_id] -= 4.0 * dcp[cell_id] * ck_f
                                            * c_stefan * domegat * onedpi
                                            * cs::pow3(tempk[cell_id]);
              }

              q[cell_id][0] += aa * vect_s[0];
              q[cell_id][1] += aa * vect_s[1];
              q[cell_id][2] += aa * vect_s[2];
            });

          }
          else {

            ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
              cs_real_t aa = radiance[cell_id] * domegat;
              int_rad_domega[cell_id]  += aa;
              q[cell_id][0] += aa * vect_s[0];
              q[cell_id][1] += aa * vect_s[1];
              q[cell_id][2] += aa * vect_s[2];
            });

          }
          ctx.wait();

          /* Incident flux to boundary */

          cs_field_t *f_albedo = cs_field_try("boundary_albedo");
          for (cs_lnum_t face_id = 0; face_id < n_b_faces; face_id++) {
            cs_lnum_t cell_id = cs_glob_mesh->b_face_cells[face_id];
            cs_real_t aa = cs_math_3_dot_product(vect_s,
                                                 b_face_u_normal[face_id]);
            aa = 0.5 * (aa + cs::abs(aa)) * domegat;
            f_snplus->val[face_id] += aa;
            f_qinci->val[face_id] += aa * radiance[cell_id];
            /* Diffusion: downward reflect on upward
             * so upward incident flux is initialized by albedo times
             * time downward incident flux.
             * TODO mind the sign? shall we put a minus?
             * Note: it assumes that downward dirs are done before upwards ones
             * */
            if (cs::any_eq(gg_id,
                           rt_params->atmo_df_o3_id, rt_params->atmo_df_id))
              f_qinspe->val[gg_id + face_id * stride] +=
                f_albedo->val[face_id] * aa * radiance[cell_id];
          }

          /* Specific to Atmo (Direct Solar, diFfuse Solar, Infra Red) */
          if (cs_math_3_dot_product(cs_glob_physical_constants->gravity,
                                    vect_s) < 0.0 && f_up != nullptr) {
            for (cs_lnum_t cell_id = 0; cell_id < n_cells; cell_id++)
              f_up->val[gg_id + cell_id * stride]
                += radiance[cell_id] * domegat * vect_s[2];//FIXME S.g/||g||
          }
          else if (cs_math_3_dot_product(cs_glob_physical_constants->gravity,
                                         vect_s) > 0.0 && f_down != nullptr) {
            for (cs_lnum_t cell_id = 0; cell_id < n_cells; cell_id++)
              f_down->val[gg_id + cell_id * stride]
                += radiance[cell_id] * domegat * vect_s[2];
          }

          /* Update field */
          if (rt_params->save_radiance_dir)
            cs_field_current_to_previous(CS_FI_(radiance, rad_id));
        }
      }
    }
  } /* End of loop over directions */

  /* Finalize spectral incident flux to boundary */
  if (f_qinspe != nullptr) {

    for (cs_lnum_t face_id = 0; face_id < n_b_faces; face_id++)
      f_qinspe->val[gg_id + face_id * stride] = f_qinci->val[face_id];

    /* For atmospheric radiation, direct solar produces an incident upward
     * flux for diffuse solar that is equal to albedo times the incident
     * direct solar radiation */
    cs_field_t *f_albedo = cs_field_try("boundary_albedo");
    if (gg_id == rt_params->atmo_dr_id
        && rt_params->atmo_model & CS_RAD_ATMO_3D_DIFFUSE_SOLAR) {
      for (cs_lnum_t face_id = 0; face_id < n_b_faces; face_id++)
        f_qinspe->val[rt_params->atmo_df_id + face_id * stride] +=
          f_albedo->val[face_id] * f_qinci->val[face_id];
    }
    if (gg_id == rt_params->atmo_dr_o3_id
        && rt_params->atmo_model & CS_RAD_ATMO_3D_DIFFUSE_SOLAR_O3BAND) {
      for (cs_lnum_t face_id = 0; face_id < n_b_faces; face_id++)
        f_qinspe->val[rt_params->atmo_df_o3_id + face_id * stride] +=
          f_albedo->val[face_id] * f_qinci->val[face_id];
    }

  }

  /* Absorption and emission if not atmo */
  if (rt_params->atmo_model == CS_RAD_ATMO_3D_NONE) {

    /* Absorption */
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
      int_abso[cell_id] = ckg[cell_id] * int_rad_domega[cell_id];
    });

    /* Emission and implicit ST */
    if (cs_glob_physical_model_flag[CS_COMBUSTION_SLFM] >= 0) {
      cs_arrays_set_zero<cs_real_t, 1>(ctx, n_cells,
                                       int_emi, int_rad_ist);
    }
    else if (   cs_glob_physical_model_flag[CS_COMBUSTION_3PT] == -1
             && cs_glob_physical_model_flag[CS_COMBUSTION_EBU] == -1 ) {
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
        int_emi[cell_id] -=   ckg[cell_id] * 4.0 * c_stefan
                            * cs::pow4(tempk[cell_id]);

        int_rad_ist[cell_id] -=   16.0 * dcp[cell_id] * ckg[cell_id]
                                * c_stefan * cs::pow3(tempk[cell_id]);
      });
    }
    else {
      cs_real_t *cpro_t4m = cs_field("temperature_4")->val;
      cs_real_t *cpro_t3m = cs_field("temperature_3")->val;

      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
        int_emi[cell_id] -=   ckg[cell_id] * 4.0 * c_stefan
                            * cpro_t4m[cell_id];

        int_rad_ist[cell_id] -=   16.0 * dcp[cell_id] * ckg[cell_id]
                                * c_stefan * cpro_t3m[cell_id];
      });
    }
    ctx.wait();

  }

#if 0
  /* TODO add clean generation and log of "per day source terms"
     for atmospheric radiative model */
  for (cs_lnum_t cell_id = 0; cell_id < n_cells; cell_id++) {
    bft_printf("srad K/day[%d] = %f\n",
               cell_id, rad_estm[cell_id] *-86400.0
               / CS_F_(rho)->val[cell_id]
               / cs_glob_fluid_properties->cp0);
    if (f_up != nullptr)
      bft_printf("f_up[%d] = %f\n",
                 cell_id, f_up->val[cell_id]);
    if (f_down != nullptr)
      bft_printf("f_down[%d] = %f\n",
                 cell_id, f_down->val[cell_id]);
  }
#endif

}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the net radiation flux.
 *
 * The density of net radiation flux must be calculated
 * consistently with the boundary conditions of the intensity.
 * The density of net flux is the balance between the radiative
 * emitting part of a boundary face (and not the reflecting one)
 * and the radiative absorbing part.
 *
 * \param[in, out]   ctx       associated exectution dispatch context
 * \param[in]        bc_type   boundary face types
 * \param[in]        twall     inside current wall temperature (K)
 * \param[in]        qincid    radiative incident flux  (W/m2)
 * \param[in]        eps       emissivity (>0)
 * \param[out]       net_flux  net flux (W/m2)
 */
/*----------------------------------------------------------------------------*/

static void
_compute_net_flux(cs_dispatch_context  &ctx,
                  const int             bc_type[],
                  const cs_real_t       twall[],
                  const cs_real_t       qincid[],
                  const cs_real_t       eps[],
                  cs_real_t             net_flux[])
{
  const cs_real_t c_stefan = cs_physical_constants_stephan;
  cs_real_t  xmissing = -cs_math_big_r * 0.2;

  cs_rad_transfer_params_t *rt_params = cs_glob_rad_transfer_params;
  int nwsgg = rt_params->nwsgg;
  /* get BC coeffs for radiance
   * (explicit part of the last band to be coherent with before)
   * FIXME this should be updated for multiband and
   * also for other inlet conditions */
  cs_real_t *coefap = nullptr;
  if (!(rt_params->save_radiance_dir))
    coefap = CS_FI_(radiance, nwsgg-1)->bc_coeffs->a;

  /* If the boundary conditions given above have been modified
   *   it is necessary to change the way in which density is calculated from
   *   the net radiative flux consistently.*/

  /* The rule is:
   *   the density of net flux is a balance between the emitting energy from a
   *   boundary face (and not the reflecting energy) and the absorbing radiative
   *   energy. Therefore if a wall heats the fluid by radiative transfer, the
   *   net flux is negative */

  cs_rad_transfer_model_t rt_type = cs_glob_rad_transfer_params->type;

  ctx.parallel_for(cs_glob_mesh->n_b_faces,
                   [=] CS_F_HOST_DEVICE (cs_lnum_t ifac) {

    /* Wall faces */
    if (cs::any_eq(bc_type[ifac], CS_SMOOTHWALL, CS_ROUGHWALL) )
      net_flux[ifac] = eps[ifac] * (  qincid[ifac]
                                    - c_stefan * cs::pow4(twall[ifac]));

    /* Symmetry   */
    else if (bc_type[ifac] == CS_SYMMETRY || coefap == nullptr)
      net_flux[ifac] = 0.0;

    /* Inlet/Outlet    */
    else if (cs::any_eq(bc_type[ifac],
                        CS_INLET, CS_CONVECTIVE_INLET,
                        CS_OUTLET, CS_FREE_INLET)) {
      if (rt_type == CS_RAD_TRANSFER_DOM)
        net_flux[ifac] = qincid[ifac] - cs_math_pi * coefap[ifac];
      else if (rt_type == CS_RAD_TRANSFER_P1)
        net_flux[ifac] = 0.0;
    }

    /* Set "impossible" value for other faces, so that if this
       is not overwritten in \ref cs_user_rad_transfer_net_flux,
       top if there are forgotten faces */
    else
      net_flux[ifac] = xmissing;

  });
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set absolrption coefficient to zeor by default in solid zones.
 *
 * This could be overwritten if necessary the cs_user_rad_transfer_absorption
 * function.
 *
 * The medium is considered transparent to avoid interaction with
 * the radiation model. For semi-transparent solids, it could be modified.
 *
 * \param[out]  ck       medium's absorption coefficient (zero if transparent)
 */
/*----------------------------------------------------------------------------*/

static void
_internal_coupling_zero_solid_absorption(cs_real_t  ck[])
{
  int n_zones = cs_volume_zone_n_zones();

  for (int i = 0; i < n_zones; i++) {
    const cs_zone_t  *z = cs_volume_zone_by_id(i);
    if (z->type & CS_VOLUME_ZONE_SOLID) {
      for (cs_lnum_t j = 0; j < z->n_elts; j++) {
        cs_lnum_t cell_id = z->elt_ids[j];
        ck[cell_id] = 0;
      }
    }
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the internal coupling contribution from
 *        the net radiation flux.
 *
 * \param[in, out]  cpl       internal coupling structure
 * \param[in]       net_flux  net flux (W/m2)
 */
/*----------------------------------------------------------------------------*/

static void
_net_flux_internal_coupling_contribution(cs_internal_coupling_t  *cpl,
                                         const cs_real_t          net_flux[])
{
  const cs_mesh_quantities_t *mq = cs_glob_mesh_quantities;
  const cs_mesh_t *m = cs_glob_mesh;

  /* Bulk implicit and explicit source terms */
  cs_real_t *rad_estm = CS_FI_(rad_est, 0)->val;

  cs_lnum_t  n_local = 0, n_distant = 0;
  const cs_lnum_t *faces_local = nullptr, *faces_distant = nullptr;

  cs_internal_coupling_coupled_faces(cpl,
                                     &n_local,
                                     &faces_local,
                                     &n_distant,
                                     &faces_distant);

  cs_array<cs_real_t> net_flux_local(n_local);
  cs_array<cs_real_t> net_flux_distant(n_distant);

  /* Compute radiant net flux at internal coupling boundary face */

  for (cs_lnum_t i = 0; i < n_distant; i++) {
    cs_lnum_t face_id = faces_distant[i];
    net_flux_distant[i] = net_flux[face_id];
  }

  cs_internal_coupling_exchange_var(cpl,
                                    1, /* Dimension */
                                    net_flux_distant,
                                    net_flux_local);

  for (cs_lnum_t i = 0; i < n_local; i++) {
    cs_lnum_t face_id = faces_local[i];
    cs_lnum_t cell_id = m->b_face_cells[face_id];

    rad_estm[cell_id] +=   net_flux_local[i]
                         * mq->b_face_surf[face_id]
                         / mq->cell_vol[cell_id];
  }

}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Solve the radiative transfer equation.
 *
 *  Two types of method are available:
 *  - Discretes Ordinates Methods (DOM)
 *  - P-1 approximation (only recommended for pulverized coal)
 *
 *  \param[in, out]  bc_type  boundary face types
 */
/*----------------------------------------------------------------------------*/

static void
_rad_transfer_solve(int bc_type[])
{
  /* Mesh params */
  cs_lnum_t n_cells     = cs_glob_mesh->n_cells;
  cs_lnum_t n_cells_ext = cs_glob_mesh->n_cells_with_ghosts;
  cs_lnum_t n_b_faces   = cs_glob_mesh->n_b_faces;
  cs_lnum_t n_i_faces   = cs_glob_mesh->n_i_faces;

  const cs_real_t *cell_vol = cs_glob_mesh_quantities->cell_vol;
  const cs_real_t *b_face_surf = cs_glob_mesh_quantities->b_face_surf;

  /* Shorter notation */
  cs_rad_transfer_params_t *rt_params = cs_glob_rad_transfer_params;
  const int *pm_flag = cs_glob_physical_model_flag;
  cs_combustion_gas_model_t *cm = cs_glob_combustion_gas_model;

  int nwsgg = rt_params->nwsgg;

  /* Physical constants */
  cs_real_t tkelvi = cs_physical_constants_celsius_to_kelvin;
  const cs_real_t c_stefan = cs_physical_constants_stephan;

  char fname[80];

  cs_real_t kfst_local_sum = 0.0;
  cs_real_t radq_local_sum = 0.0;

  /* Number of passes */
  ipadom++;

  if (   ipadom > 1
      && cs_time_control_is_active(&(rt_params->time_control),
                                   cs_glob_time_step) == false)
    return;

  /* Allocate temporary arrays for the radiative equations resolution */
  cs_array<cs_real_t> viscf(n_i_faces);
  cs_array<cs_real_t> viscb(n_b_faces);
  cs_array<cs_real_t> rhs(n_cells_ext);
  cs_array<cs_real_t> rovsdt(n_cells_ext);

  cs_array_real_fill_zero(n_cells_ext, rhs);

  /* Allocate specific arrays for the radiative transfer module */
  cs_array_2d<cs_real_t> tempk(rt_params->nrphas, n_cells);
  cs_array<cs_real_t> flurds(n_i_faces);
  cs_array<cs_real_t> flurdb(n_b_faces);

  /* Allocate work arrays */

  /* Absorption coefficient of the bulk phase */
  cs_array<cs_real_t> ckmix(n_cells_ext);

  /* Map field arrays */
  cs_field_t *f_tempb = cs_field(cs::rad::get_b_temp_id());
  cs_field_t *f_qinci = CS_F_(qinci);
  cs_field_t *f_xlam  = CS_F_(xlam);
  cs_field_t *f_epa   = CS_F_(epa);
  cs_field_t *f_eps   = CS_F_(emissivity);
  cs_field_t *f_fnet  = CS_F_(fnet);

  /* ADF model parameters */
  /* Irradiating spectral flux density */
  cs_field_t *f_qinsp = nullptr;
  if (   rt_params->imoadf >= 1
      || rt_params->imfsck == 1
      || rt_params->immadfs > 0)
    f_qinsp = cs_field("spectral_rad_incident_flux");

  /* Radiation coefficient kgi and corresponding weight agi
     of the i-th grey gas
     (the sum over the grey gases is  CS_FI_(rad_cak, 0)->val) */
  cs_array_2d<cs_real_t> kgi(nwsgg, n_cells);
  cs_array_2d<cs_real_t> agi(nwsgg, n_cells);

  cs_array_2d<cs_real_t> kdi;
  cs_array_2d<cs_real_t> adi;
  if (rt_params->immadfs > 0) {
    kdi = cs_array_2d<cs_real_t>(nwsgg, n_cells);
    adi = cs_array_2d<cs_real_t>(nwsgg, n_cells);
  }

  cs_array<cs_real_t> int_rad_domega(n_cells_ext);

  /* Flux density components   */
  cs_array_2d<cs_real_t> iqpar(n_cells_ext, 3);

  cs_coal_model_t *coal = cs_glob_coal_model;

  /* Numer of classes for Coal combustion */
  int n_classes = 0;
  if (pm_flag[CS_COMBUSTION_COAL] >= 0)
    n_classes = coal->nclacp;

  /* Irradiating flux density at walls.
     Careful: Should not be confused with qinci */
  cs_array<cs_real_t> iqpato(n_b_faces);

  /* Weight of the i-th grey gas at walls     */
  cs_array_2d<cs_real_t> w_gg(nwsgg, n_b_faces);

  /* Wall temperature */
  cs_real_t xptk;
  if (cs_glob_thermal_model->temperature_scale == CS_TEMPERATURE_SCALE_CELSIUS)
    xptk = tkelvi;
  else
    xptk = 0.0;

  cs_array<cs_real_t> twall(n_b_faces);

  for (cs_lnum_t ifac = 0; ifac < n_b_faces; ifac++) {
    if (cs::any_eq(bc_type[ifac], CS_SMOOTHWALL, CS_ROUGHWALL))
      twall[ifac]  = f_tempb->val[ifac] + xptk;
    else
      twall[ifac]  = 0.0;
  }

  cs_real_t *wq = rt_params->wq;

  /* FSCK model parameters */
  if (wq == nullptr) {
    /* Weight of the i-the Gaussian quadrature  */
    CS_MALLOC(wq, nwsgg, cs_real_t);
    rt_params->wq = wq;

    /* Must be set to 1 in case of using the standard as well as */
    /* the ADF radiation models  */
    for (int i = 0; i < nwsgg; i++)
      wq[i] = 1.0;
  }

  /* Initializations
     --------------- */

  int verbosity = rt_params->verbosity;
  if (cs_log_default_is_active() == false)
    verbosity -= 2;

  if (verbosity > 0)
    cs_log_printf(CS_LOG_DEFAULT,
                  _("   ** Information on the radiative source term\n"
                    "      ----------------------------------------\n"));

  /* Constants initialization */
  cs_real_t onedpi = 1.0 / cs_math_pi;

  /* Bulk absorption:
     Radiation absorbed by the gas phase and the solid phase
     (all particles classes)
     Sum, i((kg, i+kp) * Integral(Ii)dOmega) */
  cs_real_t *absom = CS_FI_(rad_abs, 0)->val;

  /* Emitted radiation: Sum, i((kg, i+kp) * c_stefan * T^4 *agi):
   * for the gas phase and the solid/droplet phase (all classes) */
  cs_real_t *emim = CS_FI_(rad_emi, 0)->val;

  /* Bulk implicit source term */
  cs_real_t *rad_istm = CS_FI_(rad_ist, 0)->val;

  /* Bulk explicit source term */
  cs_real_t *rad_estm = CS_FI_(rad_est, 0)->val;

  /* Medium (gas) Absorption coefficient */
  cs_real_t *ckg = CS_FI_(rad_cak, 0)->val;

  /* Total emitted intensity */
  cs_real_t *cpro_lumin = CS_F_(rad_energy)->val;

  /* Work arrays */
  cs_array<cs_real_t> int_abso;
  cs_array<cs_real_t> int_emi(n_cells_ext);
  cs_array<cs_real_t> int_rad_ist(n_cells_ext);

  cs_real_3_t *cpro_q = (cs_real_3_t *)(CS_F_(rad_q)->val);

  cs_dispatch_context ctx;

  /* Work arrays */

  cs_arrays_set_zero<cs_real_t, 1>(ctx, n_cells,
                                   ckg, rad_istm, rad_estm,
                                   absom, emim, cpro_lumin, ckmix);

  /* radiative flux vector */
  cs_arrays_set_zero<cs_real_t, 3>(ctx, n_cells, (cs_real_t*)cpro_q);

  /* In case of grey gas radiation properties (kgi != f(lambda))
   * agi must be set to 1. */
  for (int i = 0; i < nwsgg; i++) {
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
      kgi(i, cell_id) = 0.0;
      agi(i, cell_id) = 1.0;
    });
  }
  ctx.wait();

  ctx.parallel_for(n_b_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
    iqpato[face_id] = 0.0;
    /* In case of grey gas radiation properties (kgi != f(lambda))
     * w_gg must be set to 1. */
    for (int i = 0; i < nwsgg; i++) {
      w_gg(i, face_id) = 1.0;
    }
  });

  /* Absorbed and emitted radiation of a single coal class
   * (needed to compute the source terms of the particle enthalpy equation) */
  for (int class_id = 0; class_id < n_classes; class_id++) {
    int class_num = class_id+1;
    cs_real_t *cpro_abso = CS_FI_(rad_abs, class_num)->val;
    cs_real_t *cpro_emi  = CS_FI_(rad_emi, class_num)->val;
    cs_real_t *cpro_stri = CS_FI_(rad_ist, class_num)->val;
    cs_arrays_set_zero<cs_real_t, 1>(ctx, n_cells,
                                     cpro_emi, cpro_abso, cpro_stri);
  }
  ctx.wait();

  /* Upward/Downward atmospheric integration */
  /* Postprocessing atmospheric upward and downward flux */
  if (rt_params->atmo_model != CS_RAD_ATMO_3D_NONE) {
    cs_field_t *f_up = cs_field_try("rad_flux_up");
    cs_field_t *f_down = cs_field_try("rad_flux_down");
    cs_field_set_values(f_up, 0.);
    cs_field_set_values(f_down, 0.);
  }

  /* Store temperature (in Kelvin) in tempk(cell_id, irphas) */

  /* --> Temperature transport */

  if (cs_glob_thermal_model->thermal_variable == CS_THERMAL_MODEL_TEMPERATURE) {

    /* val index to access, necessary for compatibility with neptune */
    cs_field_t *temp_field = cs_field_try("temperature");
    cs_real_t *cvara_scalt;
    if (temp_field != nullptr)
      cvara_scalt = temp_field->vals[1];
    else
      cvara_scalt = CS_FI_(t, 0)->val;

    // OK here, since tempk is an array_2d (nrphas, n_cells), but
    // here we work on the first block of size "n_cells".
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
      tempk(0, cell_id) = cvara_scalt[cell_id] + xptk;
    });

    /* Atmospheric flows: the thermal variable is the potential temperature,
       the emission requires the real temperature (Celsius) */
    const cs_field_t *f_real_t = cs_field_by_name_try("real_temperature");
    if (   cs_glob_physical_model_flag[CS_ATMOSPHERIC] >= 0
        && f_real_t != nullptr) {
      const cs_real_t *real_t = f_real_t->val;
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
        tempk(0, cell_id) = real_t[cell_id] + tkelvi;
      });
    }

  }

  /* Enthalpy transport (flurdb is a temporary array) */

  else if (   cs_glob_thermal_model->thermal_variable
           == CS_THERMAL_MODEL_ENTHALPY) {

    const cs_real_t *cvara_scalt = CS_F_(h)->vals[1];

    cs_ht_convert_h_to_t_cells(cvara_scalt, tempk);

    /* Coal particles temperature */
    for (int class_id = 0; class_id < n_classes; class_id++) {
      if (pm_flag[CS_COMBUSTION_COAL] >= 0)
        snprintf(fname, 80, "t_p_%02d", class_id+1);
      cs_field_t *f_temp2 = cs_field(fname);
      const cs_real_t *temp2 = f_temp2->val;
      cs_lnum_t class_num = class_id + 1;
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
        tempk(class_num, cell_id) = temp2[cell_id];
      });
    }

  }
  else
    cs_parameters_error
      (CS_ABORT_IMMEDIATE,
       _("Radiative transfer module"),
       _("Compatible thermal model should be temperature or enthalpy-based,\n"
         "but here, \"cs_glob_thermal_model->thermal_variable\" = %d."),
       cs_glob_thermal_model->thermal_variable);

  ctx.wait();

  /* Absorption coefficient for different modules;
     Warning: for the P-1 approximation, the absorption coefficient
     is required for boundary conditions. */

  /* TODO: check if joule effect and gas mix should be handled by
     this function; with the previous test based on
     "cs_glob_physical_model_flag[CS_PHYSICAL_MODEL_FLAG] >= 2",
     they were handled here, but this may have been a bug. */

  if (   pm_flag[CS_COMBUSTION_3PT] >= 0
      || pm_flag[CS_COMBUSTION_SLFM] >= 0
      || pm_flag[CS_COMBUSTION_EBU] >= 0
      || pm_flag[CS_COMBUSTION_EDM] >= 0
      || pm_flag[CS_COMBUSTION_LW] >= 0
      || pm_flag[CS_COMBUSTION_COAL] >= 0
      || pm_flag[CS_JOULE_EFFECT] >= 0
      || pm_flag[CS_ELECTRIC_ARCS] >= 0
      || pm_flag[CS_GAS_MIX] >= 0)
    cs_rad_transfer_absorption(tempk, ckg, kgi, agi, w_gg);

  else {

    /* Absorption coefficient;
       initialization to a non-admissible value
       for testing after cs_user_rad_transfer_absorption(). */
    cs_arrays_set_value<cs_real_t, 1>(ctx, n_cells, -cs_math_big_r, ckg);

    /* Data from GUI */
    /* FIXME for ADF */

    ctx.wait();

    cs_gui_rad_transfer_absorption(ckg);

    ctx.wait();

    if (rt_params->type == CS_RAD_TRANSFER_P1 && ipadom <= 3)
      cs_rad_transfer_absorption_check_p1(ckg);

    _internal_coupling_zero_solid_absorption(ckg);

    /* Only necessary when grey gas radiation properties are applied.
       In case of the ADF model this test does not make sense. */

    if (rt_params->imoadf == 0 && rt_params->imfsck == 0) {
      ctx.wait();

      cs_user_rad_transfer_absorption(bc_type, ckg);

      if (rt_params->type == CS_RAD_TRANSFER_P1)
        cs_rad_transfer_absorption_check_p1(ckg);
    }

    ctx.wait();
  }

  /* -> Test if the radiation coefficient has been assigned */
  if (rt_params->type > CS_RAD_TRANSFER_NONE) {

    struct cs_data_double_n<1> ckg_min;
    struct cs_reduce_min_nr<1> rd_min;

    if (rt_params->imoadf == 0 && rt_params->imfsck == 0) {
      ctx.parallel_for_reduce(n_cells, ckg_min, rd_min, CS_LAMBDA
                              (cs_lnum_t cell_id, cs_data_double_n<1> &res)
      {
        res.r[0] = ckg[cell_id];
      });
    }
    else {
      ctx.parallel_for_reduce(n_cells, ckg_min, rd_min, CS_LAMBDA
                              (cs_lnum_t cell_id, cs_data_double_n<1> &res)
      {
        cs_real_t ckmin_c = 0;
        for (int gg_id = 0; gg_id < nwsgg; gg_id++)
          ckmin_c = cs::min(ckmin_c, kgi(gg_id, cell_id));
        res.r[0] = ckmin_c;
      });
    }
    ctx.wait();

    cs::parall::min(ckg_min.r[0]);

    if (ckg_min.r[0] < 0.0)
      bft_error
        (__FILE__, __LINE__, 0,
         _("%s (in %s)\n"
           "The absorption coefficient must be > 0, but here the\n"
           "minimal value encountered is %g."),
         _("Radiative transfer module:\n"
           "-------------------------\n"), __func__, ckg_min.r[0]);

  }

  /* Specific heat capacity of the bulk phase */
  // CAUTION FOR NEPTUNE INTEGRATION HERE
  cs_array<cs_real_t> dcp(n_cells_ext);

  if (cs_glob_fluid_properties->icp > 0) {
    const cs_field_t *f_cp = CS_F_(cp);
    const cs_real_t *cpro_cp = f_cp->val;
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
      dcp[cell_id] = 1. / cpro_cp[cell_id];
    });
  }
  else {
    const cs_real_t dcp0 = 1.0 / cs_glob_fluid_properties->cp0;
    cs_array_real_set_scalar(n_cells, dcp0, dcp);
  }

  /* Check for transparent case => no need to compute absorption or emission */
  int idiver = rt_params->idiver;

  /* The conservative source term is the divergence of the upwind face
     fluxes of the DOM; not available with the P-1 model */
  if (rt_params->type == CS_RAD_TRANSFER_P1 && cs::any_eq(idiver, 1, 2)) {
    if (verbosity > 0)
      cs_log_printf(CS_LOG_DEFAULT,
                    _("      Warning: conservative radiative source term "
                      "(idiver=%d) not available with the P-1 model, "
                      "put it to 0!\n"), idiver);
    idiver = 0;
  }

  cs_array<cs_real_t> i_rad_flux;
  cs_array<cs_real_t> b_rad_flux;
  if (cs::any_eq(idiver, 1, 2)) {
    i_rad_flux.reshape(n_i_faces);
    b_rad_flux.reshape(n_b_faces);
    cs_arrays_set_zero<cs_real_t, 1>(ctx, n_i_faces, i_rad_flux.data());
    cs_arrays_set_zero<cs_real_t, 1>(ctx, n_b_faces, b_rad_flux.data());
    ctx.wait();
  }

  /* Initialization and pre-computation of radiative fraction model */
  if (pm_flag[CS_COMBUSTION_EDM] > -1 && cm != nullptr && cm->chi_r > 0) {
    cm->kfst_sum = 0.0;
    cm->radq_sum = 0.0;

    cs_real_t radq_chem_sum = 0.0;
    const cs_real_t *hrr = cm->hrr->val;
    const cs_real_t chi_r = cm->chi_r;

    ctx.parallel_for_reduce_sum
      (n_cells, radq_chem_sum,
       [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id,
                             CS_DISPATCH_REDUCER_TYPE(cs_real_t) &sum) {
        if (hrr[cell_id] > 0)
          sum += chi_r * hrr[cell_id];
      });
    ctx.wait();

    cs_parall_sum(1, CS_REAL_TYPE, &radq_chem_sum);

    cm->radq_sum = radq_chem_sum; /* Raw chemical target */

    if (verbosity > 1)
      bft_printf("DEBUG RAD_FRAC_MODEL: Init Block - cm->chi_r > 0 conditions met.\n"
                 "  Initial cm->radq_sum (radq_chem_sum) = %e\n",
                 cm->radq_sum);
  }

  /* Solving the ETR.
     Loop over all gray gases. In case of the basic radiation models
     of code_saturne, nwsgg=1 */

  if (rt_params->immadfs > 0)
    cs_rad_transfer_mmadfs_absorption(tempk, ckg, kgi, kdi, agi, adi, w_gg);

  for (int gg_id = 0; gg_id < nwsgg; gg_id++) {

    /* Copy Gaussian quadrature weight for lambda capture on GPU */

    const cs_real_t wq_gg = wq[gg_id];

    /* get BC coeffs Allocate specific arrays for the radiative transfer
     * module. Here share bc_coeffs for all directions */
    cs_field_bc_coeffs_t *bc_coeffs_rad = nullptr;
    if (!(rt_params->save_radiance_dir))
      bc_coeffs_rad = CS_FI_(radiance, gg_id)->bc_coeffs;

    /* Use absorption field if existing */
    char f_name[64];
    snprintf(f_name, 63, "spectral_absorption_%02d", gg_id + 1);
    cs_field_t *f_abs  = cs_field_try(f_name);
    if (f_abs != nullptr) {
      int_abso = cs_array<cs_real_t>(f_abs->val, n_cells_ext);
    }
    else if (int_abso.empty())
      int_abso.reshape(n_cells_ext);

    if (rt_params->imoadf >= 1 || rt_params->imfsck == 1) {

      /* assert(gg_id == 0);  TODO: merge ckg and kgi ? */
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
        ckg[cell_id] = kgi(gg_id, cell_id);
      });
    }
    else if (rt_params->immadfs > 0) {
      ctx.parallel_for(n_cells, CS_LAMBDA (cs_lnum_t cell_id) {
        ckg[cell_id] = kgi(gg_id, cell_id) + kdi(gg_id, cell_id);
      });
    }
    else if (rt_params->atmo_model == CS_RAD_ATMO_3D_NONE) {

      struct cs_data_double_n<1> ckg_max;
      struct cs_reduce_max_nr<1> rd_max;

      ctx.parallel_for_reduce(n_cells, ckg_max, rd_max, CS_LAMBDA
                              (cs_lnum_t cell_id, cs_data_double_n<1> &res)
      {
        res.r[0] = ckg[cell_id];
      });
      ctx.wait();

      cs::parall::max(ckg_max.r[0]);

      if (ckg_max.r[0] <= cs_math_epzero) {
        if (verbosity > 0)
          cs_log_printf(CS_LOG_DEFAULT,
                        _("      Radiative transfer with transparent medium."));
        idiver = -1;
      }
    }

    /* atmospheric model (Direct Solar, diFuse Solar, Ifra Red) */
    else {
      cs_real_t *ck_u = cs_field("rad_absorption_coeff_up")->val;
      cs_real_t *ck_d = cs_field("rad_absorption_coeff_down")->val;

      struct cs_data_double_n<2> rd_ck;
      struct cs_reduce_max_nr<2> reducer_ck;

      ctx.parallel_for_reduce(n_cells, rd_ck, reducer_ck, CS_LAMBDA
                              (cs_lnum_t c_id, cs_data_double_n<2> &res)
      {
        const cs_lnum_t idx = gg_id + c_id * nwsgg;

        res.r[0] = ck_u[idx];
        res.r[1] = ck_d[idx];
      });
      ctx.wait();

      /* Parallel reductions */
      cs_parall_max(2, CS_DOUBLE, rd_ck.r);

      cs_real_t ckumax = rd_ck.r[0], ckdmax = rd_ck.r[1];

      /* Logging */
      if (    verbosity > 0
          && (ckumax <= cs_math_epzero || ckdmax <= cs_math_epzero)) {

        const char *direction = nullptr;

        if (ckumax <= cs_math_epzero && ckdmax <= cs_math_epzero)
          direction = "for upward and downward directions.";
        else if (ckumax <= cs_math_epzero)
          direction = "for upward directions.";
        else
          direction = "for downward directions.";
        cs_log_printf(
                      CS_LOG_DEFAULT,
                      _("      Atmospheric radiative transfer with transparent "
                        "medium %s for band %d\n"),
                      _(direction),
                      _(gg_id));
      }

      if (idiver == 2) {
        cs_log_printf
          (CS_LOG_DEFAULT,
           _("      Warning: Atmospheric radiative transfer with flux "
             "renormalization (idiver=%d), put it to 0!\n"), _(idiver));
        idiver = 0;
      }

    }

    snprintf(f_name, 63, "spectral_emission_%02d", gg_id + 1);
    cs_field_t *f_emi = cs_field_try(f_name);
    cs_real_t *spl_emi = (f_emi != nullptr) ? f_emi->val : nullptr;

    /* P-1 radiation model
       ------------------- */

    if (rt_params->type == CS_RAD_TRANSFER_P1) {

      /* Gas phase: Explicit source term in the transport of theta4 */

      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
        rhs[cell_id] =  3.0 * ckg[cell_id]
                            * cs::pow4(tempk(0, cell_id))
                            * agi(gg_id, cell_id)
                            * cell_vol[cell_id];
      });

      /* Solid phase/coal particles (or spray):
         Explicit source term in the transport eqn. of theta4 */
      for (int class_id = 0; class_id < n_classes; class_id++) {

        cs_real_t *cpro_cak = CS_FI_(rad_cak, class_id+1)->val;
        snprintf(fname, 80, "x_p_%02d", class_id+1);
        const cs_real_t *x2 = cs_field(fname)->val;

        cs_lnum_t class_num = class_id + 1;
        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
          rhs[cell_id] +=  3.0 * x2[cell_id] * cpro_cak[cell_id]
                               * cs::pow4(tempk(class_num, cell_id))
                               * agi(gg_id, cell_id)
                               * cell_vol[cell_id];
        });
      }

      /* -> Gas phase: Implicit source term in the transport eqn. of theta4 */
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
        rovsdt[cell_id] = 3.0 * ckg[cell_id] * cell_vol[cell_id];
      });

      /* -> Coal solid phase or fuel droplets: */
      /* Implicit source term in the transport eqn. of theta4   */
      for (int class_id = 0; class_id < n_classes; class_id++) {

        cs_real_t *cpro_cak = CS_FI_(rad_cak, class_id+1)->val;

        snprintf(fname, 80, "x_p_%02d", class_id + 1);
        const cs_real_t *x2 = cs_field(fname)->val;

        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
          rovsdt[cell_id] +=  3.0 * x2[cell_id] * cpro_cak[cell_id]
                                  * cell_vol[cell_id];
        });
      }

      /* Radiation coefficient of the bulk phase   */
      /* Gas phase: */
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
        ckmix[cell_id] = ckg[cell_id];
      });

      /* Coal particles or fuel droplets */
      for (int class_id = 0; class_id < n_classes; class_id++) {
        cs_real_t *cpro_cak = CS_FI_(rad_cak, class_id+1)->val;

        snprintf(fname, 80, "x_p_%02d", class_id + 1);
        const cs_real_t *x2 = cs_field(fname)->val;

        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
          ckmix[cell_id] += x2[cell_id] * cpro_cak[cell_id];
        });
      }

      ctx.wait();

      /* Test if ckmix is gt zero  */
      {
        struct cs_data_double_n<1> ckmix_min;
        struct cs_reduce_min_nr<1> rd_min;
        ctx.parallel_for_reduce(n_cells, ckmix_min, rd_min, CS_LAMBDA
                                (cs_lnum_t cell_id, cs_data_double_n<1> &res)
        {
          res.r[0] = ckmix[cell_id];
        });
        ctx.wait();

        cs::parall::min(ckmix_min.r[0]);

        if (ckmix_min.r[0] <= 0.0)
          bft_error
            (__FILE__, __LINE__, 0,
             _("%s (in %s)\n"
               "The local radiation coefficient of the bulk phase ckmix\n"
               "takes the value 0 somewhere. This often occurs during\n"
               "the very first iterations of the simulation.\n"
               "To avoid this, ensure the coal and/or the char mass fraction\n"
               "have been initialized to values different from zero."),
             _("Radiative transfer module (P-1 radiation):\n"
               "-------------------------\n"),
             __func__);
      }

      /* Update Boundary condition coefficients */

      cs_rad_transfer_bc_coeffs_p1(bc_type,
                                   ckmix,
                                   cs_field("emissivity")->val,
                                   w_gg,   gg_id,
                                   bc_coeffs_rad);
      /* Solving */
      cs_rad_transfer_pun(gg_id,
                          bc_type,
                          bc_coeffs_rad,
                          flurds, flurdb,
                          viscf, viscb,
                          rhs, rovsdt,
                          twall, ckmix,
                          iqpar.data<cs_real_3_t>(),
                          w_gg,
                          int_rad_domega,
                          int_abso);

      /* Precomputed absorption and emission */
      /* Absorption */
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
        int_abso[cell_id] = ckg[cell_id] * int_rad_domega[cell_id];
      });

      /* Emission and implicit ST */
      if (   pm_flag[CS_COMBUSTION_3PT] == -1
          && pm_flag[CS_COMBUSTION_EBU] == -1) {
        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
          int_emi[cell_id] =   -4.0 * ckg[cell_id]
                             * c_stefan * cs::pow4(tempk(0, cell_id));

          int_rad_ist[cell_id] =  -16.0 * dcp[cell_id] * ckg[cell_id]
                                 * c_stefan
                                 * cs::pow3(tempk(0, cell_id));
        });
      }
      else {
        const cs_real_t *cpro_t4m = cs_field("temperature_4")->val;
        const cs_real_t *cpro_t3m = cs_field("temperature_3")->val;

        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
          int_emi[cell_id] =   -4.0 * ckg[cell_id]
                             * c_stefan* cpro_t4m[cell_id];

          int_rad_ist[cell_id] =  -16.0 * dcp[cell_id] * ckg[cell_id]
                                  * c_stefan * cpro_t3m[cell_id];
        });
      }

    }

    /* Solving of the radiative transfer equation (DOM)
       ------------------------------------------------ */

    else if (rt_params->type == CS_RAD_TRANSFER_DOM) {

      /* -> Gas phase: Explicit source term of the ETR */
      if (f_emi != nullptr) {

        const cs_real_t *abs_dr = nullptr;

        /* For atmospheric flow, solar diffuse band has emission
         * from direct solar absorption
         * */
        if (gg_id == rt_params->atmo_df_id) {
          snprintf(f_name, 63, "spectral_absorption_%02d",
                   rt_params->atmo_dr_id + 1);
          cs_field_t *f_abs_dr = cs_field_try(f_name);
          if (f_abs_dr != nullptr) {
            abs_dr = f_abs_dr->val;
            /* Emission initialized by direct absorption S0
             * Note: radiance is "1/(2pi) * direct flux" */
          }
        }
        if (gg_id == rt_params->atmo_df_o3_id) {
          snprintf(f_name, 63, "spectral_absorption_%02d",
                   rt_params->atmo_dr_o3_id + 1);
          cs_field_t *f_abs_dr = cs_field_try(f_name);
          if (f_abs_dr != nullptr) {
            abs_dr = f_abs_dr->val;
            /* Emission initialized by direct absorption S0 * dtau/dz */
          }
        }

        if (abs_dr != nullptr) {
          ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
            spl_emi[cell_id] = 0.5 * abs_dr[cell_id] * onedpi;
          });
        }

        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
          rhs[cell_id] = spl_emi[cell_id] * cell_vol[cell_id];
        });

      }
      else if (rt_params->immadfs > 0) {
        // Droplets temperature if needed with MMAFDS
        auto cvar_drop_temp = cs_field(cs::rad::get_drop_temp_id())->get_val_s();
        const cs_real_t c_stefan_onedpi = c_stefan * onedpi;
        ctx.parallel_for(n_cells, CS_LAMBDA (cs_lnum_t cell_id) {
          // Loop on n_cells, no race condition, hence usage of simple addition
          // instead of cs::op::sum (or direct atomic)
          rhs[cell_id] = ( agi(gg_id, cell_id)
                            * kgi(gg_id, cell_id)
                            * cs::pow4(tempk(0, cell_id))
                          + adi(gg_id, cell_id)
                            * kdi(gg_id, cell_id)
                            * cs::pow4(cvar_drop_temp[cell_id])
                           )* cell_vol[cell_id] * c_stefan_onedpi;
        });
      }
      else if (pm_flag[CS_COMBUSTION_EDM] > -1 && cm != nullptr && cm->chi_r > 0) {
        if (verbosity > 1)
          bft_printf("DEBUG RAD_FRAC_MODEL: In loop for grey gas %d, EDM block entered.\n"
                     "  cm->rte_correc = %f\n", gg_id, cm->rte_correc);
        const cs_real_t chi_r = cm->chi_r;
        const cs_real_t *hrr = (cm->hrr != nullptr) ? cm->hrr->val : nullptr;

        if (cm->rte_correc <= 0.0)
          cm->rte_correc = 1.0;

        /* Bound the corrective factor between 0.2 and 2.5
           to avoid radiative instabilities */
        cm->rte_correc = cs::max(0.2, cs::min(2.5, cm->rte_correc));
        const cs_real_t rte_correc = cm->rte_correc;

        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
          cs_real_t r = c_stefan * ckg[cell_id]
                                 * cs::pow4(tempk(0, cell_id))
                                 * agi(gg_id, cell_id)
                                 * cell_vol[cell_id]
                                 * onedpi;
          if (hrr != nullptr && (chi_r * hrr[cell_id] / cell_vol[cell_id]) > 1000.0)
            r *= rte_correc;

          rhs[cell_id] = r;
        });
      }
      else if (   pm_flag[CS_COMBUSTION_3PT] == -1
               && pm_flag[CS_COMBUSTION_EBU] == -1) {
        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
          rhs[cell_id] = c_stefan * ckg[cell_id]
                                  * cs::pow4(tempk(0, cell_id))
                                  * agi(gg_id, cell_id)
                                  * cell_vol[cell_id]
                                  * onedpi;
        });
      }
      else {
        cs_real_t *cpro_t4m = cs_field("temperature_4")->val;

        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
          rhs[cell_id] =  c_stefan * ckg[cell_id]
                                   * cpro_t4m[cell_id]
                                   * agi(gg_id, cell_id)
                                   * cell_vol[cell_id]
                                   * onedpi;
        });
      }

      /* -> Solid phase: */
      /* Coal particles or fuel droplets:
       * Explicit source term of the ETR */
      for (int class_id = 0; class_id < n_classes; class_id++) {

        cs_real_t *cpro_cak = CS_FI_(rad_cak, class_id+1)->val;
        snprintf(fname, 80, "x_p_%02d", class_id+1);
        const cs_real_t *x2 = cs_field(fname)->val;
        cs_lnum_t class_num = class_id + 1;

        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
          rhs[cell_id] +=   x2[cell_id]
                          * agi(gg_id, cell_id)
                          * c_stefan
                          * cpro_cak[cell_id]
                          * cs::pow4(tempk(class_num, cell_id))
                          * cell_vol[cell_id]
                          * onedpi;
        });
      }

      /* -> Gas phase: Implicit source term of the ETR */
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
        rovsdt[cell_id] = ckg[cell_id] * cell_vol[cell_id];
      });

      /* -> Coal solid phase or fuel droplets:
       * Implicit source term of the ETR */
      for (int class_id = 0; class_id < n_classes; class_id++) {

        cs_real_t *cpro_cak = CS_FI_(rad_cak, class_id+1)->val;

        snprintf(fname, 80, "x_p_%02d", class_id + 1);
        const cs_real_t *x2 = cs_field(fname)->val;

        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
          rovsdt[cell_id] +=   x2[cell_id]
                             * cpro_cak[cell_id]
                             * cell_vol[cell_id];
        });
      }

      ctx.wait();

      /* TODO: add USER function here */

      /* Update boundary condition coefficients:
       * default ones, identical for each directions, may be overwritten
       * afterwards */
      if (!(rt_params->save_radiance_dir))
        cs_rad_transfer_bc_coeffs_dom(bc_type,
                                      nullptr, /*no specific direction */
                                      cs_field("emissivity")->val,
                                      w_gg  , gg_id,
                                      bc_coeffs_rad);

      /* Solving */
      _cs_rad_transfer_sol(gg_id,
                           w_gg,
                           tempk,
                           ckg,
                           bc_type,
                           bc_coeffs_rad,
                           flurds, flurdb,
                           viscf, viscb,
                           rhs, rovsdt,
                           iqpar.data<cs_real_3_t>(),
                           int_rad_domega,
                           int_abso,
                           int_emi,
                           int_rad_ist,
                           wq_gg,
                           (cs::any_eq(idiver, 1, 2)) ?
                             i_rad_flux.data() : nullptr,
                           (cs::any_eq(idiver, 1, 2)) ?
                             b_rad_flux.data() : nullptr);

    }

    /* Summing up the quantities of each grey gas    */

    /* Absorption
     * ---------- */

    /* (gas phase, precomputed)  */

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
      absom[cell_id] += int_abso[cell_id] * wq_gg;
    });

    /* Coal solid phase or fuel droplets */
    for (int class_id = 0; class_id < n_classes; class_id++) {
      cs_real_t *cpro_cak = CS_FI_(rad_cak, class_id+1)->val;

      snprintf(fname, 80, "x_p_%02d", class_id + 1);
      const cs_real_t *x2 = cs_field(fname)->val;

      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
        /* Absorption of particles is added to absom */
        absom[cell_id] +=   x2[cell_id] * cpro_cak[cell_id]
                          * int_rad_domega[cell_id] * wq_gg;
      });
    }

    /* Emission
     * -------- */

    /* (gas phase, precomputed)  */
    if (rt_params->immadfs > 0) {
      /* MMADF : Compute total and vapor/droplets parts */
      auto cpro_emi_vap = CS_FI_(rad_emi, 1)->get_val_s();
      auto cpro_emi_drp = CS_FI_(rad_emi, 2)->get_val_s();

      auto cpro_abs_vap = CS_FI_(rad_abs, 1)->get_val_s();
      auto cpro_abs_drp = CS_FI_(rad_abs, 2)->get_val_s();

      auto cvar_drop_temp = cs_field(cs::rad::get_drop_temp_id())->get_val_s();
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
        cs_real_t emi_vap = kgi(gg_id, cell_id) * 4.0 * c_stefan
                          * cs::pow4(tempk(0, cell_id)) * agi(gg_id, cell_id)
                          * wq_gg;

        cs_real_t emi_drop = kdi(gg_id, cell_id) * 4.0 * c_stefan
                           * cs::pow4(cvar_drop_temp[cell_id])
                           * adi(gg_id, cell_id)
                           * wq_gg;

        cpro_emi_vap[cell_id] -= emi_vap;
        cpro_emi_drp[cell_id] -= emi_drop;
        emim[cell_id] -= (emi_vap + emi_drop);

        /* absom computed here-above, allready OK! */
        cpro_abs_vap[cell_id] += kgi(gg_id, cell_id) * int_rad_domega[cell_id] * wq_gg;
        cpro_abs_vap[cell_id] += kdi(gg_id, cell_id) * int_rad_domega[cell_id] * wq_gg;
      });
    }
    else if (pm_flag[CS_COMBUSTION_EDM] > -1 && cm != nullptr && cm->chi_r > 0) {
      const cs_real_t *hrr = (cm->hrr != nullptr) ? cm->hrr->val : nullptr;
      const cs_real_t chi_r = cm->chi_r;
      const cs_real_t rte_correc = cm->rte_correc;

      /* Integration of raw physical emission and absorption in the flame zone */
      struct cs_double_n<2> rd;
      struct cs_reduce_sum_nr<2> reducer;

      ctx.parallel_for_reduce
        (n_cells, rd, reducer,
         [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id, cs_double_n<2> &res) {
          res.r[0] = 0.0;
          res.r[1] = 0.0;
          if (hrr != nullptr && (chi_r * hrr[cell_id] / cell_vol[cell_id]) > 1000.0) {
            /* Raw physical emission (int_emi is negative, take '-' for positive value) */
            res.r[0] = - int_emi[cell_id]
                       * agi(gg_id, cell_id)
                       * wq_gg
                       * cell_vol[cell_id];

            /* Local physical flame absorption: kappa * U * agi * wq * Vol */
            res.r[1] =   ckg[cell_id]
                       * int_rad_domega[cell_id]
                       * agi(gg_id, cell_id)
                       * wq_gg
                       * cell_vol[cell_id];
          }
        });
      ctx.wait();

      kfst_local_sum += rd.r[0];
      radq_local_sum += rd.r[1];

      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
        cs_real_t scale = 1.0;
        if (hrr != nullptr && (chi_r * hrr[cell_id] / cell_vol[cell_id]) > 1000.0) {
          scale = rte_correc;
        }

        emim[cell_id] +=   int_emi[cell_id]
                         * agi(gg_id, cell_id)
                         * wq_gg
                         * scale;

        rad_istm[cell_id] +=   int_rad_ist[cell_id]
                             * agi(gg_id, cell_id)
                             * wq_gg
                             * scale;
      });
    }
    else if (pm_flag[CS_COMBUSTION_SLFM] == -1) {

      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
        emim[cell_id] +=   int_emi[cell_id]
                         * agi(gg_id, cell_id)
                         * wq_gg;

        rad_istm[cell_id] +=   int_rad_ist[cell_id]
                             * agi(gg_id, cell_id)
                             * wq_gg;
      });
    }
    else {
      if (f_emi != nullptr)
        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
          emim[cell_id] += - 4.0*cs_math_pi * spl_emi[cell_id] * wq_gg;
        });
    }

    /* Coal solid phase or fuel droplets */
    for (int class_id = 0; class_id < n_classes; class_id++) {

      cs_lnum_t class_num = class_id + 1;
      cs_real_t *cpro_cak = CS_FI_(rad_cak, class_num)->val;

      /* Absorbed and emmitted radiation of a single size class */
      cs_real_t *cpro_abso = CS_FI_(rad_abs, class_num)->val;
      cs_real_t *cpro_emi  = CS_FI_(rad_emi, class_num)->val;
      cs_real_t *cpro_stri = CS_FI_(rad_ist, class_num)->val;
      snprintf(fname, 80, "x_p_%02d", class_num);
      const cs_real_t *x2 = cs_field(fname)->val;

      cs_real_t cp2 = 1.;
      if (pm_flag[CS_COMBUSTION_COAL] >= 0)
        cp2 = coal->cp2ch[coal->ichcor[class_id]-1];

      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {

        cs_real_t sig_ck_t4
          = 4. * c_stefan * cpro_cak[cell_id]
               * cs::pow4(tempk(class_num, cell_id))
               * agi(gg_id, cell_id)
               * wq_gg;

        cs_real_t sig_ck_t3dcp2
          = 16. * c_stefan * cpro_cak[cell_id]
                * cs::pow3(tempk(class_num, cell_id))
                * agi(gg_id, cell_id)
                * wq_gg / cp2;

        /* Add Emission of particles to emim: kp * c_stefan * T^4 *agi */
        emim[cell_id] -= sig_ck_t4 * x2[cell_id];

        /* Implicit ST of the solid phase is added to rad_istm */
        rad_istm[cell_id] -= sig_ck_t3dcp2 * x2[cell_id];

        cpro_abso[cell_id]
          += cpro_cak[cell_id] * int_rad_domega[cell_id] * wq_gg;

        cpro_emi[cell_id] -= sig_ck_t4;
        cpro_stri[cell_id] -= sig_ck_t3dcp2;

      });
    }

    /* Storing of the total emitted intensity:
     *      / -> ->
     * SA= / L( X, S ). DOMEGA
     *    /4.PI
     */

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
      /* Emitted intensity    */
      cpro_lumin[cell_id] += (int_rad_domega[cell_id] * wq_gg);

      /* Flux vector components    */
      cpro_q[cell_id][0] += iqpar(cell_id, 0) * wq_gg;
      cpro_q[cell_id][1] += iqpar(cell_id, 1) * wq_gg;
      cpro_q[cell_id][2] += iqpar(cell_id, 2) * wq_gg;
    });

    /* If the ADF model is activated we have to sum
       the spectral flux densities */

    if (rt_params->imoadf >= 1 || rt_params->imfsck == 1 || rt_params->immadfs > 0) {
      const cs_real_t *qinsp = f_qinsp->val;
      ctx.parallel_for(n_b_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t ifac) {
        iqpato[ifac] += qinsp[gg_id + ifac * nwsgg] * wq_gg;
      });
    }

  } /* end loop on grey gas */

  ctx.wait();

  /* Complete summation for kfst_sum and radq_sum (absorption)
     of the EDM model in the flame zone. */
  if (pm_flag[CS_COMBUSTION_EDM] > -1 && cm != nullptr && cm->chi_r > 0) {
    if (verbosity > 1)
      bft_printf("DEBUG RAD_FRAC_MODEL: End of grey gas loop. Aggregating results.\n"
                 "  Local kfst_local_sum = %e\n"
                 "  Local radq_local_sum = %e\n",
                 kfst_local_sum, radq_local_sum);
    cs_parall_sum_scalars(kfst_local_sum, radq_local_sum);
    cm->kfst_sum += kfst_local_sum;
    cm->radq_sum += radq_local_sum; /* Add local absorption to raw chemical target */

    /* Update strict bounds of corrective factor C_rte between 0.2 and 2.5 */
    if (cm->kfst_sum > 1e-12) {
      cs_real_t raw_correc = cm->radq_sum / cm->kfst_sum;
      cm->rte_correc = cs::max(0.2, cs::min(2.5, raw_correc));
    }
    else {
      cm->rte_correc = 1.0;
    }

    if (verbosity > 1)
      bft_printf("  Resulting cm->kfst_sum = %e\n"
                 "  Resulting cm->radq_sum = %e\n"
                 "  Updated cm->rte_correc = %f\n",
                 cm->kfst_sum, cm->radq_sum, cm->rte_correc);
  }

  /* The total radiative flux is copied in qinci
   * a) for post-processing reasons and
   * b) in order to calculate bfnet */
  if (rt_params->imoadf >= 1 || rt_params->imfsck == 1 || rt_params->immadfs > 0) {
    cs_array_real_copy(n_b_faces, iqpato, f_qinci->val);
  }

  /* Net radiative flux at walls: computation and integration */

  /* -> Initialization to a non-admissible value for testing after
   *    cs_user_rad_transfer_net_flux   */
  cs_arrays_set_value<cs_real_t, 1>(ctx, n_b_faces, -cs_math_big_r, f_fnet->val);

  /* Basic definition for net flux */

  // TODO compute net flux per band and global one...
  _compute_net_flux(ctx, bc_type, twall, f_qinci->val, f_eps->val, f_fnet->val);

  /*---> Reading of User data
   * CAREFUL: The user has access to the radiation coefficient (field f_cak1)
   * in cs_user_rad_transfer_net_flux.
   * However, only when the standard radiation models of code_saturne are
   * applied, this table contains the true value given by the user.
   * Thus, the radiation coefficient in cs_user_rad_transfer_net_flux must
   * be used with caution.
   * In its present version cs_user_rad_transfer_net_flux does NOT use the
   * radiation coefficient, and thus, cs_user_rad_transfer_net_flux can
   * still be called here, even if the ADF model is activated.
   */

  ctx.wait();

  cs_user_rad_transfer_net_flux(bc_type,
                                twall,
                                f_qinci->val,
                                f_xlam->val,
                                f_epa->val,
                                f_eps->val,
                                ckg,
                                f_fnet->val);

  /* Check net flux */
  cs_real_t xlimit = -cs_math_big_r * 0.1;

  for (cs_lnum_t ifac = 0; ifac < n_b_faces; ifac++) {
    if (f_fnet->val[ifac] <= xlimit)
      bc_type[ifac] = - cs::abs(bc_type[ifac]);
  }

  cs_boundary_conditions_error(bc_type, "Net flux BC values");

  /* Integrate net flux net on different boundary zones */

  cs_boundary_zone_update_face_class_id();
  const int n_zones = cs_boundary_zone_max_class_or_zone_id() + 1;
  const int *b_face_class_id = cs_boundary_zone_face_class_or_zone_id();

  cs_array<int> iflux(n_zones);

  cs_array<cs_real_t> flux(n_zones);

  for (int izone = 0; izone < n_zones; izone++) {
    flux[izone]  = 0.0;
    iflux[izone] = 0;
  }

  for (cs_lnum_t ifac = 0; ifac < n_b_faces; ifac++) {
    int izone = b_face_class_id[ifac];
    flux[izone] += f_fnet->val[ifac] * b_face_surf[ifac];
    iflux[izone] = 1;
  }

  cs_parall_sum(n_zones, CS_REAL_TYPE, flux);
  cs_parall_max(n_zones, CS_INT_TYPE, iflux);

  if (verbosity > 0) {

    cs_log_printf
      (CS_LOG_DEFAULT,
       _("\n"
         "Zone         Radiative net flux (Watt) (outward-facing unit normal)\n"
         "--------------------------------------\n"));

    for (int izone = 0; izone < n_zones; izone++) {

      if (iflux[izone] == 1)
        cs_log_printf(CS_LOG_DEFAULT,
                      _("%6d             %11.4e\n"),
                      izone,
                      flux[izone]);
    }
    cs_log_printf(CS_LOG_DEFAULT, "\n");

  }

  /* -> Integrate net flux density at boundaries */
  if (verbosity > 0) {
    cs_real_t aa = cs_dot(n_b_faces, f_fnet->val, b_face_surf);
    cs::parall::sum(aa);

    cs_log_printf
      (CS_LOG_DEFAULT,
       _("Net radiative flux on all boundaries:      Fnet = %11.4e Watt\n"),
       aa);
  }

  /* Semi-analytical radiative source terms */
  if (idiver >= 0) {

    /* Emission + Absorption of gas and particles --> explicit ST */
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
      rad_estm[cell_id] = absom[cell_id] + emim[cell_id];
    });

    /* In order to determine the source terms of the particle enthalpy
       transport equation, we have to copy the quantities above
       into the corresponding tables. */

    /* Coal solid phase or fuel droplets */
    for (int class_id = 0; class_id < n_classes; class_id++) {
      int class_num = 1 + class_id;

      cs_real_t *cpro_tsre = CS_FI_(rad_est, class_num)->val;
      cs_real_t *cpro_abso = CS_FI_(rad_abs, class_num)->val;
      cs_real_t *cpro_emi  = CS_FI_(rad_emi, class_num)->val;

      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
        cpro_tsre[cell_id] = cpro_abso[cell_id] + cpro_emi[cell_id];
      });

    }

    /* if MMADF update phase related values */
    if (rt_params->immadfs > 0) {
      auto cpro_emi_vap = CS_FI_(rad_emi, 1)->get_val_s();
      auto cpro_abs_vap = CS_FI_(rad_abs, 1)->get_val_s();
      auto cpro_tsre_vap = CS_FI_(rad_est, 1)->get_val_s();

      auto cpro_emi_drp  = CS_FI_(rad_emi, 2)->get_val_s();
      auto cpro_abs_drp  = CS_FI_(rad_abs, 2)->get_val_s();
      auto cpro_tsre_drp = CS_FI_(rad_est, 2)->get_val_s();
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
        cpro_tsre_vap[cell_id] = cpro_abs_vap[cell_id] + cpro_emi_vap[cell_id];
        cpro_tsre_drp[cell_id] = cpro_abs_drp[cell_id] + cpro_emi_drp[cell_id];
      });
    }

  }
  else {

    cs_arrays_set_zero<cs_real_t, 1>(ctx, n_cells,
                                     absom, emim, rad_estm, rad_istm);

  }

  ctx.wait();

  /* Explicit conservative radiative source terms:
   * divergence of the upwind face fluxes of the DOM
   * ------------------------------------------------*/

  if (cs::any_eq(idiver, 1, 2)) {

    cs_array<cs_real_t> div_flux(n_cells_ext);
    cs_divergence(cs_glob_mesh,
                  1,  /* init */
                  i_rad_flux.data(),
                  b_rad_flux.data(),
                  div_flux.data());

    const cs_real_t *_div_flux = div_flux.data();
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
      rad_estm[cell_id] = - _div_flux[cell_id] / cell_vol[cell_id];
    });

    ctx.wait();

  } /* End of computation of divergence */

  /* Explicit radiative semi-analytical corrected source term */
  if (idiver == 2) {

    /* Comparison of the semi-analytical and conservative source terms */

    cs_real_t s[2] = {0, 0};

    s[0] = cs_dot(n_cells, rad_estm, cell_vol);

    for (cs_lnum_t cell_id = 0; cell_id < n_cells; cell_id++)
      s[1] += (absom[cell_id] + emim[cell_id]) * cell_vol[cell_id];

    cs::parall::sum<2>(s);

    s[0] /= cs::max(s[1], 1.e-20);

    /* Correction of the semi-analytical source term
       by the conservative source term  */
    for (cs_lnum_t cell_id = 0; cell_id < n_cells; cell_id++)
      rad_estm[cell_id] = (absom[cell_id] + emim[cell_id]) * s[0];

  }

  /* Log information */
  if (verbosity > 0 && idiver >= 0) {

    /* Volume integration of the explicit source term.
     * The result of this integration MUST be the same as that of the surface
     * integration of the net radiative flux density above
     * if idiver = 1 or 2 */

    cs_real_t balance = 0.0;
    for (cs_lnum_t cell_id = 0; cell_id < n_cells; cell_id++)
      balance += rad_estm[cell_id] * cell_vol[cell_id];

    cs::parall::sum(balance);

    cs_log_printf
      (CS_LOG_DEFAULT,
       _("Volume integral of radiative source term:  Srad = %11.4e Watt\n"
         "(If cs_glob_rad_transfer_params->idiver = 1 or 2, "
         "we must have Srad = -Fnet)\n"),
       balance);

    /* Correction of explicit source term in raysca to allow a correct
     * post-processing of that term when the transported variable is the
     * temperature (for combustion, it is always enthalpy) */

  }

  /* Internal coupling contribution */
  if (cs_internal_coupling_n_couplings() > 0) {
    cs_internal_coupling_t *cpl = nullptr;

    cs_field_t *tf = cs_thermal_model_field();
    if (tf != nullptr) {
      int coupling_id = tf->get_key_int("coupling_entity");
      if (coupling_id >= 0)
        cpl = cs_internal_coupling_by_id(coupling_id);
    }

    if (cpl != nullptr)
      _net_flux_internal_coupling_contribution(cpl, f_fnet->val);
  }

  if (verbosity > 0)
    cs_log_separator(CS_LOG_DEFAULT);

}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Solve the radiative transfer equation for the case of
 *        the RCFSK model.
 *
 *  One type of method is available:
 *  - Discretes Ordinates Methods (DOM)
 *
 *  \param[in, out]  bc_type  boundary face types
 */
/*----------------------------------------------------------------------------*/

static void
_rad_transfer_rcfsk_solve(int  bc_type[])
{
  /* Shorter notation */
  cs_rad_transfer_params_t *rt_params = cs_glob_rad_transfer_params;
  const int                *pm_flag   = cs_glob_physical_model_flag;

  const int nwsgg = rt_params->nwsgg;

  /* Physical constants */
  cs_real_t       tkelvi   = cs_physical_constants_celsius_to_kelvin;
  const cs_real_t c_stefan = cs_physical_constants_stephan;

  /* Mesh params */
  const cs_lnum_t n_cells     = cs_glob_mesh->n_cells;
  const cs_lnum_t n_cells_ext = cs_glob_mesh->n_cells_with_ghosts;
  const cs_lnum_t n_b_faces   = cs_glob_mesh->n_b_faces;
  const cs_lnum_t n_i_faces   = cs_glob_mesh->n_i_faces;

  const cs_real_t *b_face_surf = cs_glob_mesh_quantities->b_face_surf;
  const cs_real_t *cell_vol    = cs_glob_mesh_quantities->cell_vol;

  /* Number of passes */
  ipadom++;

  if (ipadom > 1
      && cs_time_control_is_active(&(rt_params->time_control),
                                   cs_glob_time_step)
           == false)
    return;

  /* Allocate temporary arrays for the radiative equations resolution */
  cs_array<cs_real_t> viscf(n_i_faces);
  cs_array<cs_real_t> viscb(n_b_faces);
  cs_array<cs_real_t> rhs(n_cells_ext);
  cs_array<cs_real_t> rovsdt(n_cells_ext);

  /* Allocate specific arrays for the radiative transfer module */
  cs_array<cs_real_t> flurds(n_i_faces);
  cs_array<cs_real_t> flurdb(n_b_faces);

  /* Map field arrays */
  cs_field_t *f_tempb = cs_field(cs::rad::get_b_temp_id());
  cs_field_t *f_qinci = CS_F_(qinci);
  cs_field_t *f_xlam  = CS_F_(xlam);
  cs_field_t *f_epa   = CS_F_(epa);
  cs_field_t *f_eps   = CS_F_(emissivity);
  cs_field_t *f_fnet  = CS_F_(fnet);

  /* ADF model parameters */
  /* Irradiating spectral flux density */
  cs_field_t *f_qinsp = cs_field("spectral_rad_incident_flux");
  auto tempk = cs_field(cs::rad::get_temp_id())->get_val_s();

  /* Radiation coefficient kgi and corresponding weight agi
     of the i-th grey gas
     (the sum over the grey gases is  CS_FI_(rad_cak, 0)->val) */
  cs_array_2d<cs_real_t> kgi(nwsgg, n_cells);
  cs_array_2d<cs_real_t> agi(nwsgg, n_cells);

  cs_array<cs_real_t> int_rad_domega(n_cells_ext);

  /* Flux density components   */
  cs_array_2d<cs_real_t> iqpar(n_cells_ext, 3);

  /* Irradiating flux density at walls.
     Careful: Should not be confused with qinci */
  cs_array<cs_real_t> iqpato(n_b_faces);

  /* Weight of the i-th grey gas at walls     */
  cs_array_2d<cs_real_t> w_gg(nwsgg, n_b_faces);

  /* Wall temperature */
  cs_real_t xptk;
  if (   cs_glob_thermal_model->temperature_scale
      == CS_TEMPERATURE_SCALE_CELSIUS)
    xptk = tkelvi;
  else
    xptk = 0.0;

  cs_array<cs_real_t> twall(n_b_faces);

  for (cs_lnum_t ifac = 0; ifac < n_b_faces; ifac++) {
    if (cs::any_eq(bc_type[ifac], CS_SMOOTHWALL, CS_ROUGHWALL))
      twall[ifac] = f_tempb->val[ifac] + xptk;
    else
      twall[ifac] = 0.0;
  }

  /* Initializations
     --------------- */

  int verbosity = rt_params->verbosity;
  if (cs_log_default_is_active() == false)
    verbosity -= 2;

  if (verbosity > 0)
    cs_log_printf(CS_LOG_DEFAULT,
                  _("   ** Information on the radiative source term\n"
                    "      ----------------------------------------\n"));

  /* Constants initialization */
  cs_real_t onedpi = 1.0 / cs_math_pi;

  /* Bulk absorption:
   * Radiation absorbed by the gas phase and the solid phase
     (all particles classes) */
  cs_real_t *absom = CS_FI_(rad_abs, 0)->val;

  /* Bulk emission by the gas phase and the solid phase
     (all particles classes)*/
  cs_real_t *emim = CS_FI_(rad_emi, 0)->val;

  /* Bulk implicit source term */
  cs_real_t *rad_istm = CS_FI_(rad_ist, 0)->val;

  /* Bulk explicit source term */
  cs_real_t *rad_estm = CS_FI_(rad_est, 0)->val;

  /* Medium (gas) absorption coefficient */
  cs_real_t *ckg = CS_FI_(rad_cak, 0)->val;

  /* Work arrays */
  cs_array<cs_real_t> int_abso;
  cs_array<cs_real_t> int_emi(n_cells_ext);
  cs_array<cs_real_t> int_rad_ist(n_cells_ext);

  cs_real_t   *cpro_lumin = CS_F_(rad_energy)->val;
  cs_real_3_t *cpro_q     = (cs_real_3_t *)(CS_F_(rad_q)->val);

  cs_dispatch_context ctx;
  ctx.set_use_gpu(false);  /* balance_by_zone case not ported to GPU */

  cs_arrays_set_zero<cs_real_t, 1>(ctx, n_cells,
                                   ckg, rad_istm, rad_estm,
                                   absom, emim, cpro_lumin);

  /* radiative flux vector */
  cs_arrays_set_zero<cs_real_t, 3>(ctx, n_cells_ext,
                                   reinterpret_cast<cs_real_t *>(cpro_q));

  /* In case of grey gas radiation properties (kgi != f(lambda))
   * agi must be set to 1. */
  for (int i = 0; i < nwsgg; i++) {
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
      kgi(i, cell_id) = 0.0;
      agi(i, cell_id) = 1.0;
    });
  }

  ctx.wait();

  for (cs_lnum_t ifac = 0; ifac < n_b_faces; ifac++) {
    iqpato[ifac] = 0.0;
    /* In case of grey gas radiation properties (kgi != f(lambda))
     * w_gg must be set to 1. */
    for (int i = 0; i < nwsgg; i++) {
      w_gg(i, ifac) = 1.0;
    }
  }

  if (pm_flag[CS_COMBUSTION_SLFM] >= 0) {
    for (cs_lnum_t ifac = 0; ifac < n_b_faces; ifac++) {
      for (int i = 0; i < nwsgg; i++)
        w_gg(i, ifac) = 0.0;
    }
  }

  /* Upward/Downward atmospheric integration */
  /* Postprocessing atmospheric upward and downward flux */
  if (rt_params->atmo_model != CS_RAD_ATMO_3D_NONE) {
    cs_field_t *f_up   = cs_field_try("rad_flux_up");
    cs_field_t *f_down = cs_field_try("rad_flux_down");
    cs_field_set_values(f_up, 0.);
    cs_field_set_values(f_down, 0.);
  }

  /* Absorption coefficient for different modules */

  if (pm_flag[CS_COMBUSTION_3PT] >= 0)
    cs_rad_transfer_rcfsk_absorption(tempk, kgi, agi, w_gg);

  if (pm_flag[CS_COMBUSTION_SLFM] >= 0) {
    for (int gg_id = 0; gg_id < nwsgg; gg_id++) {
      char f_name[64];
      snprintf(f_name, 63, "spectral_absorption_coeff_%02d", gg_id + 1);
      cs_field_t *f_kgabs = cs_field_try(f_name);

      if (f_kgabs != nullptr)
        for (cs_lnum_t cell_id = 0; cell_id < n_cells; cell_id++)
          kgi(gg_id, cell_id) = f_kgabs->val[cell_id];
    }
  }

  /* Solving the ETR.
     Loop over all gray gases. In case of the basic radiation models
     of code_saturne, nwsgg=1 */


  cs_real_t *cpro_t4m = nullptr;
  cs_field_t *f_t4m =  cs_field_try("temperature_4");

  if (f_t4m != nullptr)
    cpro_t4m = f_t4m->val;

  for (int gg_id = 0; gg_id < nwsgg; gg_id++) {

    /* Get BC coeffs */
    cs_field_bc_coeffs_t *bc_coeffs_rad = CS_FI_(radiance, gg_id)->bc_coeffs;

    /* Use absorption field if existing */
    char f_name[64];
    snprintf(f_name, 63, "spectral_absorption_%02d", gg_id + 1);
    cs_field_t *f_abs = cs_field_try(f_name);

    if (f_abs != nullptr) {
      int_abso = cs_array<cs_real_t>(f_abs->val, n_cells_ext);
    }
    else if (int_abso.empty())
      int_abso.reshape(n_cells_ext);

    for (cs_lnum_t cell_id = 0; cell_id < n_cells; cell_id++)
      ckg[cell_id] = kgi(gg_id, cell_id);

    /* -> Gas phase: Implicit source term of the ETR */
    for (cs_lnum_t cell_id = 0; cell_id < n_cells; cell_id++)
      rovsdt[cell_id] = ckg[cell_id] * cell_vol[cell_id];

    snprintf(f_name, 63, "spectral_emission_%02d", gg_id + 1);
    cs_field_t *f_emi = cs_field_try(f_name);

    /* -> Gas phase: Explicit source term of the ETR */
    if (pm_flag[CS_COMBUSTION_SLFM] >= 0) {
      if (f_emi != nullptr) {
        for (cs_lnum_t cell_id = 0; cell_id < n_cells; cell_id++)
          rhs[cell_id] = f_emi->val[cell_id] * cell_vol[cell_id];
      }
    }
    else if (pm_flag[CS_COMBUSTION_3PT] == -1) {
      for (cs_lnum_t cell_id = 0; cell_id < n_cells; cell_id++)
        rhs[cell_id] = c_stefan * ckg[cell_id] * cs::pow4(tempk[cell_id])
                       * agi(gg_id, cell_id) * cell_vol[cell_id]
                       * onedpi;
    }
    else if (pm_flag[CS_COMBUSTION_3PT] >= 0) {
      for (cs_lnum_t cell_id = 0; cell_id < n_cells; cell_id++)
        rhs[cell_id] = c_stefan * ckg[cell_id] * cpro_t4m[cell_id]
                       * agi(gg_id, cell_id) * cell_vol[cell_id]
                       * onedpi;
    }

    /* TODO: add USER function here */

    /* Update boundary condition coefficients:
     * default ones, identical for each directions, may be overwritten
     * afterwards */
    cs_rad_transfer_bc_coeffs_dom(bc_type,
                                  nullptr, /*no specific direction */
                                  cs_field("emissivity")->val,
                                  w_gg,
                                  gg_id,
                                  bc_coeffs_rad);

    /* Solving */
    _cs_rad_transfer_sol(gg_id,
                         w_gg,
                         tempk,
                         ckg,
                         bc_type,
                         bc_coeffs_rad,
                         flurds,
                         flurdb,
                         viscf,
                         viscb,
                         rhs,
                         rovsdt,
                         iqpar.data<cs_real_3_t>(),
                         int_rad_domega,
                         int_abso,
                         int_emi,
                         int_rad_ist,
                         1.,
                         nullptr,
                         nullptr);

    /* Summing up the quantities of each grey gas    */

    /* Total absorption */
    for (cs_lnum_t cell_id = 0; cell_id < n_cells; cell_id++)
      absom[cell_id] += ckg[cell_id] * int_rad_domega[cell_id];

    /* Total Emission  */
    if (pm_flag[CS_COMBUSTION_3PT] >= 0) {
      for (cs_lnum_t cell_id = 0; cell_id < n_cells; cell_id++) {
        emim[cell_id] -= ckg[cell_id] * 4.0 * c_stefan * cpro_t4m[cell_id]
                         * agi(gg_id, cell_id);
      }
    }
    else if (pm_flag[CS_COMBUSTION_SLFM] >= 0) {
      if (f_emi != nullptr)
        for (cs_lnum_t cell_id = 0; cell_id < n_cells; cell_id++)
          emim[cell_id] += -4.0 * cs_math_pi * f_emi->val[cell_id];
    }

    for (cs_lnum_t cell_id = 0; cell_id < n_cells; cell_id++) {
      /* Total Emitted intensity    */
      cpro_lumin[cell_id] += int_rad_domega[cell_id];

      /* Flux vector components    */
      cpro_q[cell_id][0] += iqpar(cell_id, 0);
      cpro_q[cell_id][1] += iqpar(cell_id, 1);
      cpro_q[cell_id][2] += iqpar(cell_id, 2);
    }

    /* Total spectral flux densities */

    for (cs_lnum_t ifac = 0; ifac < n_b_faces; ifac++)
      iqpato[ifac] += f_qinsp->val[gg_id + ifac * nwsgg];

    if (f_abs == nullptr && gg_id == nwsgg - 1)
      int_abso.clear();

  } /* end loop on grey gas */

  /* Calculation of divQr */
  for (cs_lnum_t cell_id = 0; cell_id < n_cells; cell_id++)
    rad_estm[cell_id] = absom[cell_id] + emim[cell_id];


  /* The total radiative flux is copied in bqinci
   * a) for post-processing reasons and
   * b) in order to calculate bfnet */
  cs_array_real_copy(n_b_faces, iqpato, f_qinci->val);

  /* Net radiative flux at walls: computation and integration */

  /* -> Initialization to a non-admissible value for testing after
   *    cs_user_rad_transfer_net_flux   */
  for (cs_lnum_t ifac = 0; ifac < n_b_faces; ifac++)
    f_fnet->val[ifac] = -cs_math_big_r;

  /* Basic definition for net flux */
  _compute_net_flux(ctx,
                    bc_type,
                    twall,
                    f_qinci->val,
                    f_eps->val,
                    f_fnet->val);

  /*---> Reading of User data
   * CAREFUL: The user has access to the radiation coefficient (field f_cak1)
   * in cs_user_rad_transfer_net_flux.
   * However, only when the standard radiation models of code_saturne are
   * applied, this table contains the true value given by the user.
   * Thus, the radiation coefficient in cs_user_rad_transfer_net_flux must
   * be used with caution.
   * In its present version cs_user_rad_transfer_net_flux does NOT use the
   * radiation coefficient, and thus, cs_user_rad_transfer_net_flux can
   * still be called here, even if the ADF model is activated.
   */

  cs_user_rad_transfer_net_flux(bc_type,
                                twall,
                                f_qinci->val,
                                f_xlam->val,
                                f_epa->val,
                                f_eps->val,
                                ckg,
                                f_fnet->val);

  /* Check net flux */
  cs_real_t xlimit = -cs_math_big_r * 0.1;

  for (cs_lnum_t ifac = 0; ifac < n_b_faces; ifac++) {
    if (f_fnet->val[ifac] <= xlimit)
      bc_type[ifac] = -cs::abs(bc_type[ifac]);
  }

  cs_boundary_conditions_error(bc_type, "Net flux BC values");

  /* Integrate net flux net on different boundary zones */

  cs_boundary_zone_update_face_class_id();
  const int  n_zones         = cs_boundary_zone_max_class_or_zone_id() + 1;
  const int *b_face_class_id = cs_boundary_zone_face_class_or_zone_id();

  cs_array<int> iflux(n_zones);

  cs_array<cs_real_t> flux(n_zones);

  for (int izone = 0; izone < n_zones; izone++) {
    flux[izone]  = 0.0;
    iflux[izone] = 0;
  }

  for (cs_lnum_t ifac = 0; ifac < n_b_faces; ifac++) {
    int izone    = b_face_class_id[ifac];
    flux[izone]  = flux[izone] + f_fnet->val[ifac] * b_face_surf[ifac];
    iflux[izone] = 1;
  }

  cs_parall_sum(n_zones, CS_REAL_TYPE, flux);
  cs_parall_max(n_zones, CS_INT_TYPE, iflux);

  if (verbosity > 0) {

    cs_log_printf(
      CS_LOG_DEFAULT,
      _("\n"
        "Zone         Radiative net flux (Watt) (outward-facing unit normal)\n"
        "--------------------------------------\n"));

    for (int izone = 0; izone < n_zones; izone++) {

      if (iflux[izone] == 1)
        cs_log_printf(
          CS_LOG_DEFAULT, _("%6d             %11.4e\n"), izone, flux[izone]);
    }
    cs_log_printf(CS_LOG_DEFAULT, "\n");

  }

  /* -> Integrate net flux density at boundaries */
  if (verbosity > 0) {
    cs_real_t aa = cs_dot(n_b_faces, f_fnet->val, b_face_surf);
    cs::parall::sum(aa);

    cs_log_printf(
      CS_LOG_DEFAULT,
      _("Net radiative flux on all boundaries:      Fnet = %11.4e Watt\n"),
      aa);
  }

  /* Internal coupling contribution */
  if (cs_internal_coupling_n_couplings() > 0) {
    cs_internal_coupling_t *cpl = nullptr;

    cs_field_t *tf = cs_thermal_model_field();
    if (tf != nullptr) {
      int coupling_id = tf->get_key_int("coupling_entity");
      if (coupling_id >= 0)
        cpl = cs_internal_coupling_by_id(coupling_id);
    }

    if (cpl != nullptr)
      _net_flux_internal_coupling_contribution(cpl, f_fnet->val);
  }

  if (verbosity > 0)
    cs_log_separator(CS_LOG_DEFAULT);

}

/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*============================================================================
 * Public function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Solve the radiative transfer equation.
 *
 *  \param[in, out]  bc_type  boundary face types
 */
/*----------------------------------------------------------------------------*/

void
cs_rad_transfer_solve(int bc_type[])
{
  if (cs_glob_rad_transfer_params->imrcfsk == 1)
    _rad_transfer_rcfsk_solve(bc_type);
  else
    _rad_transfer_solve(bc_type);
}

/*----------------------------------------------------------------------------*/
