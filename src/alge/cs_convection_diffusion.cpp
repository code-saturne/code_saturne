/*============================================================================
 * Convection-diffusion operators.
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

/*-----------------------------------------------------------------------------
 * Standard library headers
 *----------------------------------------------------------------------------*/

#include <cmath>
#include <chrono>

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

#include "base/cs_algorithm.h"
#include "base/cs_array.h"
#include "base/cs_boundary_conditions.h"
#include "base/cs_boundary_conditions_set_coeffs.h"
#include "base/cs_dispatch.h"
#include "cdo/cs_equation_param.h"
#include "base/cs_halo.h"
#include "base/cs_log.h"
#include "base/cs_internal_coupling.h"
#include "base/cs_math.h"
#include "base/cs_mem.h"
#include "mesh/cs_mesh.h"
#include "base/cs_field.h"
#include "base/cs_field_default.h"
#include "base/cs_field_operator.h"
#include "base/cs_field_pointer.h"
#include "base/cs_parall.h"
#include "base/cs_parameters.h"
#include "base/cs_porous_model.h"
#include "base/cs_profiling.h"
#include "base/cs_reducers.h"
#include "base/cs_timer.h"
#include "base/cs_velocity_pressure.h"

#include "alge/cs_blas.h"
#include "alge/cs_bad_cells_regularisation.h"
#include "alge/cs_gradient.h"
#include "alge/cs_gradient_boundary.h"
#include "mesh/cs_mesh_quantities.h"

/*----------------------------------------------------------------------------
 *  Header for the current file
 *----------------------------------------------------------------------------*/

#include "alge/cs_convection_diffusion.h"
#include "alge/cs_convection_diffusion_priv.h"

/*=============================================================================
 * Additional Doxygen documentation
 *============================================================================*/

/*! \file  cs_convection_diffusion.cpp
  \brief Convection-diffusion operators.

  Please refer to the
  <a href="../../theory.pdf#conv-diff"><b>convection-diffusion</b></a> section
  of the theory guide for more information.

  \section rc_bounds Bounds for diffusion scheme value reconstruction.

  For non-orthogonal meshes, the diffusion scheme involves reconstruction
  of cell variables at points orthogonal to the associated face centers.
  Deactivating this reconstruction improves robustness, at the cost of the
  loss of the scheme's second order spatial accuracy and even consistency.

  Since the reconstruction (based on 1st order Taylor expansion using
  the cell gradients or face gradients (mean or adjacent cell gradients)
  can lead to reconstructed values outside the range of values in neighboring
  cells, diffusion from a cell _I_ with a given field value to a cell _J_
  with a higher value is possible if the reconstructed value at the _I'_
  location associated to face _IJ_ is higher than the value in J, leading
  to loss of monotonicity.

  To avoid this, using gradient limiters can reduce the reconstructed
  values range where computed gradients are detected as being too strong.
  It is now also possible to use *bounded reconstruction*, where the gradient
  value is not modified, but values outside the range of adjacent cell
  (and boundary face) values are clipped to values within this range.

  For scalars, bounds are naturally based on the minimum and maximum values
  at adjacent cells and boundary faces. the actual upper bound  applied in
  cell _I_ is equal to
  \f$ \varia_clip = \varia_\celli + rc{\_}clip{\_}factor . (\varia_{max} - \varia_\celli) \f$
  so using a reconstruction clipping factor of 0 is equivalent to disabling
  reconstruction, and using a clipping factor of 1 limits the reconstructed
  value to the exact bounds of adjacent cells (using face adjacency only
  or additional cell neighbors based on the cell neighborhood used for
  the matching reconstruction gradient. The lower bound is defined in a
  similar manner.

  For vectors and tensors, bounds are not so straightforward, as
  component-based bounds are not invariant by rotation.
  So we choose a simpled dispersion bound for vectors, for which the
  Euclidean norm of the difference between the reconstructed vector and
  the non-reconstructed vector in cell I does not exceed that of if the
  norm of this difference with all adjacent cell and boundary face values.
  If this bound is exceeded, the reconstruction gradient is scaled so
  that the reconstructed value lies withing this bound
  (here again a reconstruction clipping factor multiplier may be used,
  so a factor of 0 disables reconstruction entirely, while a factor of 1
  limits the reconstruction so as to exactly fit the bound).

  This is illustrated in the following figures:
  \image html vector_bounds_a.svg "Vector values in cell _I_ and adjacent cells." width=40%

  Placing vectors at the same origin, we can compute their dispersion:
  \image html vector_bounds_b.svg "Vector values in cell _I_ and adjacent cells."  width=40%

  Finally, the value reconstructed at _I'_ should fir inside both circles:
  \image html vector_bounds_c.svg "Vector value bounds at _I'_." width=40%

 */
/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*=============================================================================
 * Local Macro Definitions
 *============================================================================*/

/*=============================================================================
 * Local type definitions
 *============================================================================*/

/*============================================================================
 *  Global variables
 *============================================================================*/

// Use versioned schemes: -1 for unversioned, 90 for version 9.0 and older
static int _convection_diffusion_scheme_version = -1;

/*============================================================================
 * Private function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Reconstruct interior face values at I' and J' using face gradient
 *        (men of cell gradients).
 *
 * \param[in]     i            cell id I
 * \param[in]     j            cell id J
 * \param[in]     bldfrp       reconstruction blending factor
 * \param[in]     diipf        distance II'
 * \param[in]     djjpf        distance JJ'
 * \param[in]     grad         gradient at cells i
 * \param[in]     bounds       value bounds, or null
 * \param[out]    pi           value at cell i
 * \param[out]    pj           value at cell j
 * \param[out]    pip          reconstructed value at cell i
 * \param[out]    pjp          reconstructed value at cell j
 */
/*----------------------------------------------------------------------------*/

template <typename T>
CS_F_HOST_DEVICE inline void
_i_fg_reconstruct_ip_jp(cs_lnum_t           i,
                        cs_lnum_t           j,
                        const T             bldfrp,
                        const cs_rreal_3_t  diipf,
                        const cs_rreal_3_t  djjpf,
                        const T             grad[][3],
                        const cs_real_2_t  *bounds,
                        const cs_real_t     pi,
                        const cs_real_t     pj,
                        cs_real_t          &pip,
                        cs_real_t          &pjp)
{
  T gradpf[3] = {(T)0.5*(grad[i][0] + grad[j][0]),
                 (T)0.5*(grad[i][1] + grad[j][1]),
                 (T)0.5*(grad[i][2] + grad[j][2])};

  T recoi = bldfrp*(cs_math_3_dot_product(gradpf, diipf));
  T recoj = bldfrp*(cs_math_3_dot_product(gradpf, djjpf));

  pip = pi + recoi;
  pjp = pj + recoj;

  if (bounds != nullptr) {
    cs_clip_quantity(bounds[i], pip);
    cs_clip_quantity(bounds[j], pjp);
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Reconstruct values in I' and J' using cell gradients
 *
 * \param[in]     i            cell id I
 * \param[in]     j            cell id J
 * \param[in]     bldfrp       reconstruction blending factor
 * \param[in]     diipf        distance II'
 * \param[in]     djjpf        distance JJ'
 * \param[in]     grad         gradient at cells i
 * \param[in]     bounds       value bounds, or null
 * \param[out]    pi           value at cell i
 * \param[out]    pj           value at cell j
 * \param[out]    pip          reconstructed value at cell i
 * \param[out]    pjp          reconstructed value at cell j
 */
/*----------------------------------------------------------------------------*/

template <typename T>
CS_F_HOST_DEVICE inline void
_i_cg_reconstruct_ip_jp(cs_lnum_t           i,
                        cs_lnum_t           j,
                        const T             bldfrp,
                        const cs_rreal_3_t  diipf,
                        const cs_rreal_3_t  djjpf,
                        const T             grad[][3],
                        const cs_real_2_t  *bounds,
                        const cs_real_t     pi,
                        const cs_real_t     pj,
                        cs_real_t          &pip,
                        cs_real_t          &pjp)
{
  T recoi = bldfrp*(cs_math_3_dot_product(grad[i], diipf));
  T recoj = bldfrp*(cs_math_3_dot_product(grad[j], djjpf));

  pip = pi + recoi;
  pjp = pj + recoj;

  if (bounds != nullptr) {
    cs_clip_quantity(bounds[i], pip);
    cs_clip_quantity(bounds[j], pjp);
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Reconstruct values in I' using cell gradient
 *
 * \param[in]     i            cell id I
 * \param[in]     bldfrp       reconstruction blending factor
 * \param[in]     diipb        distance II'
 * \param[in]     grad         gradient at cells i
 * \param[in]     bounds       value bounds, or null
 * \param[out]    pi           value at cell i
 * \param[out]    pip          reconstructed value at cell i
 */
/*----------------------------------------------------------------------------*/

template <typename T>
CS_F_HOST_DEVICE inline void
_b_cg_reconstruct_ip(cs_lnum_t           i,
                     const T             bldfrp,
                     const cs_rreal_3_t  diipb,
                     const T             grad[][3],
                     const cs_real_2_t  *bounds,
                     const cs_real_t     pi,
                     cs_real_t          &pip)
{
  T recoi = bldfrp*(cs_math_3_dot_product(grad[i], diipb));

  pip = pi + recoi;

  if (bounds != nullptr) {
    cs_clip_quantity(bounds[i], pip);
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add pure upwind convective flux at boundary face.
 *
 * \param[in]     thetap       weighting coefficient for the theta-scheme,
 * \param[in]     imasac       take mass accumulation into account?
 * \param[in]     bc_type      type of boundary face
 * \param[in]     pi           value at cell i
 * \param[in]     val_f        face value for gradient
 * \param[in]     b_massflux   mass flux at boundary face
 * \param[in]     xcpp         specific heat value if the scalar is the
 *                             temperature, 1 otherwise
 * \param[in,out] flux         flux at boundary face
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline void
_b_upwind_flux(const cs_real_t   thetap,
               const int         imasac,
               const int         bc_type,
               const cs_real_t   pi,
               const cs_real_t   val_f,
               const cs_real_t   b_massflux,
               const cs_real_t   xcpp,
               cs_real_t        &flux)
{
  cs_real_t flui, fluj;

  /* Remove decentering for coupled faces */
  if (bc_type == CS_COUPLED_FD) {
    flui = 0.0;
    fluj = b_massflux;
  }
  else {
    // signbit true if negative
    flui = (signbit(b_massflux)) ? 0. : b_massflux;
    fluj = (signbit(b_massflux)) ? b_massflux : 0.;
  }

  flux += xcpp*(thetap*(flui*pi + fluj*val_f) -imasac*(b_massflux*pi));
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add convective flux (substracting the mass accumulation from it) to
 * flux at boundary face. The convective flux can be either an upwind flux or an
 * imposed value.
 *
 * \param[in]     thetap       weighting coefficient for the theta-scheme,
 * \param[in]     imasac       take mass accumulation into account?
 * \param[in]     inc          Not an increment flag
 * \param[in]     bc_type      type of boundary face
 * \param[in]     icvfli       imposed convective flux flag
 * \param[in]     pi           value at cell i
 * \param[in]     pip          relaxed reconstructed value at cell i
 * \param[in]     coface       explicit imposed convective flux value (0 otherwise).
 * \param[in]     cofbce       implicit part of imp. conv. flux value
 * \param[in]     b_massflux   mass flux at boundary face
 * \param[in]     xcpp         specific heat value if the scalar is the temperature,
 *                             1 otherwise
 * \param[in]     val_f        value at boundary face for gradient
 * \param[in,out] flux         flux at boundary face
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline void
_b_imposed_conv_flux(cs_real_t   thetap,
                     int         imasac,
                     int         inc,
                     int         bc_type,
                     int         icvfli,
                     cs_real_t   pi,
                     cs_real_t   pip,
                     cs_real_t   coface,
                     cs_real_t   cofbce,
                     cs_real_t   b_massflux,
                     cs_real_t   xcpp,
                     cs_real_t   val_f,
                     cs_real_t  &flux)
{
  cs_real_t flui, fluj, pfac;

  /* Computed convective flux */

  if (icvfli == 0) {

    /* Remove decentering for coupled faces */
    if (bc_type == CS_COUPLED_FD) {
      flui = 0.0;
      fluj = b_massflux;
    }
    else {
      // signbit true if negative
      flui = (signbit(b_massflux)) ? 0. : b_massflux;
      fluj = (signbit(b_massflux)) ? b_massflux : 0.;
    }

    flux += xcpp*(thetap*(flui*pi + fluj*val_f) -imasac*( b_massflux*pi));

  /* Imposed convective flux */

  }
  else { // TODO: store val_c = inc*coface + cofbce*pipr

    pfac = inc*coface + cofbce*pip;
    flux += xcpp*(-imasac*(b_massflux*pi) + thetap*(pfac));

  }
}

/*----------------------------------------------------------------------------
 * Return the denominator to build the beta blending coefficient of the
 * beta limiter (ensuring preservation of a given min/max pair of values).
 *
 * parameters:
 *   f           <-- pointer to field
 *   ctx         <-- Reference to dispatch context
 *   eqp         <-- associated equation parameters
 *   inc         <-- 0 if an increment, 1 otherwise
 *   denom_inf   --> computed denominator for the lower bound
 *   denom_sup   --> computed denominator for the upper bound
 *
 * return:
 *   pointer to local values array, or nullptr;
 *----------------------------------------------------------------------------*/

static void
_beta_limiter_denom(cs_field_t                 *f,
                    cs_dispatch_context        &ctx,
                    const cs_equation_param_t  *eqp,
                    const int                   inc,
                    cs_real_t         *restrict denom_inf,
                    cs_real_t         *restrict denom_sup)
{
  const cs_mesh_t  *m = cs_glob_mesh;
  cs_mesh_quantities_t  *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;
  const cs_lnum_2_t *restrict i_face_cells = m->i_face_cells;
  const cs_real_t *restrict weight = fvq->weight;
  const cs_real_3_t *restrict cell_cen = fvq->cell_cen;
  const cs_nreal_3_t *restrict i_face_u_normal = fvq->i_face_u_normal;
  const cs_real_3_t *restrict i_face_cog = fvq->i_face_cog;
  const cs_rreal_3_t *restrict diipf = fvq->diipf;
  const cs_rreal_3_t *restrict djjpf = fvq->djjpf;

  const cs_real_t *restrict pvar  = f->val;
  const cs_real_t *restrict pvara = f->val_pre;

  const int ischcp = eqp->ischcv;
  const int ircflp = eqp->ircflu;
  const cs_real_t thetap = eqp->theta;
  const cs_real_t blencp = eqp->blencv;

  cs_dispatch_sum_type_t i_sum_type = ctx.get_parallel_for_i_faces_sum_type(m);

  const int kimasf = cs_field_key_id("inner_mass_flux_id");
  const int kbmasf = cs_field_key_id("boundary_mass_flux_id");
  const cs_real_t *restrict i_massflux =
    cs_field_by_id(f->get_key_int(kimasf))->val;
  const cs_real_t *restrict b_massflux =
    cs_field_by_id(f->get_key_int(kbmasf))->val;

  const cs_real_t *hybrid_blend;
  if (CS_F_(hybrid_blend) != nullptr)
    hybrid_blend = CS_F_(hybrid_blend)->val;
  else
    hybrid_blend = nullptr;

  /* select halo type according to field gradient method */

  cs_halo_type_t halo_type = cs_gradient_halo_type_by_imrgra(eqp->d_gradient_r);

  /* for NVD / TVD schemes (including VoF schemes) */

  const int key_lim_choice = cs_field_key_id("limiter_choice");
  cs_nvd_type_t limiter_choice = CS_NVD_N_TYPES;

  cs_real_t *local_min = nullptr;
  cs_real_t *local_max = nullptr;
  cs_real_t *courant = nullptr;

  if (ischcp == 4) {
    /* get limiter choice */
    limiter_choice = (cs_nvd_type_t)(f->get_key_int(key_lim_choice));

    /* local extrema computation */
    CS_MALLOC_HD(local_max, n_cells_ext, cs_real_t, cs_alloc_mode);
    CS_MALLOC_HD(local_min, n_cells_ext, cs_real_t, cs_alloc_mode);
    // FIXME replace this with bounds such as those computed with gradients.
    cs_field_local_extrema_scalar(f->id,
                                  halo_type,
                                  local_max,
                                  local_min);

    /* cell Courant number computation */
    if (limiter_choice >= CS_NVD_VOF_HRIC) {
      CS_MALLOC_HD(courant, n_cells_ext, cs_real_t, cs_alloc_mode);
      cs_cell_courant_number(f, ctx, courant);
    }
  }

  cs_real_t *df_limiter = nullptr;
  int df_limiter_id = eqp->diffusion_limiter_id;
  if (df_limiter_id > -1)
    df_limiter = cs_field_by_id(df_limiter_id)->val;

  /* step 1: gradient computation */
  cs_real_3_t *grdpa;  /* for the implicit part */
  cs_real_3_t *grdpaa; /* for the explicit part */

  CS_MALLOC_HD(grdpa, n_cells_ext, cs_real_3_t, cs_alloc_mode);
  CS_MALLOC_HD(grdpaa, n_cells_ext, cs_real_3_t, cs_alloc_mode);

  /* legacy SOLU Scheme or centered scheme */
  if (ischcp != 2) {

    cs_field_gradient_scalar(f,
                             false, /* use_previous_t */
                             inc,
                             grdpa);

    cs_field_gradient_scalar(f,
                             true, /* use_previous_t */
                             inc,
                             grdpaa);

  }

  /* pure SOLU scheme (upwind gradient reconstruction) */
  else if (ischcp == 2) {

    cs_upwind_gradient(ctx,
                       inc,
                       halo_type,
                       f->bc_coeffs,
                       i_massflux,
                       b_massflux,
                       pvar,
                       grdpa);

    cs_upwind_gradient(ctx,
                       inc,
                       halo_type,
                       f->bc_coeffs,
                       i_massflux,
                       b_massflux,
                       pvara,
                       grdpaa);

  }

  else {

    ctx.parallel_for(n_cells_ext, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      grdpa[c_id][0] = 0.;
      grdpa[c_id][1] = 0.;
      grdpa[c_id][2] = 0.;

      grdpaa[c_id][0] = 0.;
      grdpaa[c_id][1] = 0.;
      grdpaa[c_id][2] = 0.;
    });

  }

  /* Step 2: Building of denominator */
  ctx.parallel_for(n_cells_ext, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
    denom_inf[c_id] = 0.;
    denom_sup[c_id] = 0.;
  });
  ctx.wait();

  /* ---> Contribution from interior faces */

  ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

    cs_lnum_t c_id0 = i_face_cells[face_id][0];
    cs_lnum_t c_id1 = i_face_cells[face_id][1];

    cs_real_t pi = pvar[c_id0];
    cs_real_t pj = pvar[c_id1];
    cs_real_t pia = pvara[c_id0];
    cs_real_t pja = pvara[c_id1];
    cs_real_t pif, pjf, pip, pjp;
    cs_real_t pifa, pjfa, pipa, pjpa;

    cs_real_t _i_massflux = i_massflux[face_id];

    cs_real_t hybrid_coef_ii = 0., hybrid_coef_jj = 0.;
    if (ischcp == 3) {
      hybrid_coef_ii = hybrid_blend[c_id0];
      hybrid_coef_jj = hybrid_blend[c_id1];
    }

    cs_real_t bldfrp = (cs_real_t) ircflp;
    /* Local limitation of the reconstruction */
    if (df_limiter != nullptr && ircflp > 0)
      bldfrp = cs::max(cs::min(df_limiter[c_id0], df_limiter[c_id1]), 0.);

    if (ischcp == 4) {
      /* NVD/TVD family of high accuracy schemes */

      cs_lnum_t ic, id;

      /* Determine central and downwind sides w.r.t. current face */
      cs_central_downwind_cells(c_id0,
                                c_id1,
                                _i_massflux,
                                &ic,  /* central cell id */
                                &id); /* downwind cell id */

      cs_real_t courant_c = -1.;
      if (courant != nullptr)
        courant_c = courant[ic];

      cs_i_cd_unsteady_nvd(limiter_choice,
                           blencp,
                           cell_cen[ic],
                           cell_cen[id],
                           i_face_u_normal[face_id],
                           i_face_cog[face_id],
                           grdpa[ic],
                           pvar[ic],
                           pvar[id],
                           local_max[ic],
                           local_min[ic],
                           courant_c,
                           &pif,
                           &pjf);

      cs_i_cd_unsteady_nvd(limiter_choice,
                           blencp,
                           cell_cen[ic],
                           cell_cen[id],
                           i_face_u_normal[face_id],
                           i_face_cog[face_id],
                           grdpaa[ic],
                           pvara[ic],
                           pvara[id],
                           local_max[ic],
                           local_min[ic],
                           courant_c,
                           &pifa,
                           &pjfa);
    }
    else {
      /* Value at time n */
      cs_i_cd_unsteady(bldfrp,
                       ischcp,
                       blencp,
                       weight[face_id],
                       cell_cen[c_id0],
                       cell_cen[c_id1],
                       i_face_cog[face_id],
                       hybrid_coef_ii,
                       hybrid_coef_jj,
                       diipf[face_id],
                       djjpf[face_id],
                       grdpa[c_id0], /* Std gradient when needed */
                       grdpa[c_id1], /* Std gradient when needed */
                       grdpa[c_id0], /* Upwind gradient when needed */
                       grdpa[c_id1], /* Upwind gradient when needed */
                       pi,
                       pj,
                       &pif,
                       &pjf,
                       &pip,
                       &pjp);

      /* Value at time n-1 */
      cs_i_cd_unsteady(bldfrp,
                       ischcp,
                       blencp,
                       weight[face_id],
                       cell_cen[c_id0],
                       cell_cen[c_id1],
                       i_face_cog[face_id],
                       hybrid_coef_ii, /* FIXME use previous values
                                          of blending function */
                       hybrid_coef_jj, /* FIXME use previous values
                                          of blending function */
                       diipf[face_id],
                       djjpf[face_id],
                       grdpaa[c_id0], /* Std gradient when needed */
                       grdpaa[c_id1], /* Std gradient when needed */
                       grdpaa[c_id0], /* Upwind gradient when needed */
                       grdpaa[c_id1], /* Upwind gradient when needed */
                       pia,
                       pja,
                       &pifa,
                       &pjfa,
                       &pipa,
                       &pjpa);
    }

    // signbit true if negative
    cs_real_t flui = (signbit(_i_massflux)) ? 0. : _i_massflux;
    cs_real_t fluj = (signbit(_i_massflux)) ? _i_massflux : 0.;

    cs_real_t flux =   thetap  * (  (pif  - pi )*flui
                                  + (pjf  - pj )*fluj)
                     + (1.-thetap) * (  (pifa - pia)*flui
                                      + (pjfa - pja)*fluj);

    /* blending to prevent lower bound violation
       We need to take the positive part*/
    cs_real_t partii = (signbit(flux)) ? 0. : flux;
    cs_real_t partjj = (signbit(flux)) ? flux : 0.;

    cs_dispatch_sum(&denom_inf[c_id0],  partii, i_sum_type);
    cs_dispatch_sum(&denom_inf[c_id1], -partjj, i_sum_type);

    /* blending to prevent upper bound violation
       We need to take the negative part
       Note: the swap between ii and jj is due to the fact
       that an upwind value on (Y-bound) is equivalent to a
       downwind value on (bound-Y) */
    cs_dispatch_sum(&denom_sup[c_id0], -partjj, i_sum_type);
    cs_dispatch_sum(&denom_sup[c_id1],  partii, i_sum_type);
  });

  ctx.wait();

  // Free Gradient arrays
  CS_FREE(local_min);
  CS_FREE(local_max);
  CS_FREE(courant);
  CS_FREE(grdpa);
  CS_FREE(grdpaa);
}

/*----------------------------------------------------------------------------
 * Return the diagonal part of the numerator to build the Min/max limiter.
 *
 * parameters:
 *   f           <-- pointer to field
 *   ctx         <-- Reference to dispatch context
 *   eqp         <-- associated equation parameters
 *   rovsdt      <-- rho * volume / dt
 *   num_inf     --> computed numerator for the lower bound
 *   num_sup     --> computed numerator for the upper bound
 *
 *----------------------------------------------------------------------------*/

static void
_beta_limiter_num(cs_field_t                 *f,
                  cs_dispatch_context        &ctx,
                  const cs_equation_param_t  *eqp,
                  const int                   inc,
                  const cs_real_t             rovsdt[],
                  cs_real_t                  *num_inf,
                  cs_real_t                  *num_sup)
{
  const cs_mesh_t  *m = cs_glob_mesh;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_2_t *restrict i_face_cells = m->i_face_cells;
  const cs_lnum_t *restrict b_face_cells = m->b_face_cells;

  cs_dispatch_sum_type_t i_sum_type = ctx.get_parallel_for_i_faces_sum_type(m);
  cs_dispatch_sum_type_t b_sum_type = ctx.get_parallel_for_b_faces_sum_type(m);

  /* Get option from the field */

  const cs_real_t *restrict pvara = f->val_pre;

  const cs_real_t *restrict coefap = f->bc_coeffs->a;
  const cs_real_t *restrict coefbp = f->bc_coeffs->b;

  int key_scamax_id = cs_field_key_id("max_scalar");
  int key_scamin_id = cs_field_key_id("min_scalar");

  cs_real_t scalar_max = f->get_key_double(key_scamax_id);
  cs_real_t scalar_min = f->get_key_double(key_scamin_id);

  const cs_real_t thetex =  1. - eqp->theta;

  const int kimasf = cs_field_key_id("inner_mass_flux_id");
  const int kbmasf = cs_field_key_id("boundary_mass_flux_id");
  const cs_real_t *restrict i_massflux =
    cs_field_by_id(f->get_key_int(kimasf))->val;
  const cs_real_t *restrict b_massflux =
    cs_field_by_id(f->get_key_int(kbmasf))->val;

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
    num_inf[c_id] = rovsdt[c_id] * cs::max(pvara[c_id] - scalar_min, 0.);
    num_sup[c_id] = rovsdt[c_id] * cs::max(scalar_max - pvara[c_id], 0.);
  });
  //ctx.wait();

  /* ---> Contribution from interior faces */

  ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

    cs_lnum_t c_id0 = i_face_cells[face_id][0];
    cs_lnum_t c_id1 = i_face_cells[face_id][1];

    cs_real_t _i_massflux = i_massflux[face_id];
    // signbit true if negative
    cs_real_t flui = (signbit(_i_massflux)) ? 0. : _i_massflux;
    cs_real_t fluj = (signbit(_i_massflux)) ? _i_massflux : 0.;

    cs_real_t pi = cs::max(pvara[c_id0] - scalar_min, 0.);
    cs_real_t pj = cs::max(pvara[c_id1] - scalar_min, 0.);

    cs_real_t pii = cs::max(scalar_max - pvara[c_id0], 0.);
    cs_real_t pjj = cs::max(scalar_max - pvara[c_id1], 0.);

    cs_real_t flux_inf = thetex * (pi  * flui + pj  * fluj);
    cs_real_t flux_sup = thetex * (pii * flui + pjj * fluj);

    if (c_id0 < n_cells) {
      cs_dispatch_sum(&num_inf[c_id0], -flux_inf, i_sum_type);
      cs_dispatch_sum(&num_sup[c_id0], -flux_sup, i_sum_type);
    }
    if (c_id1 < n_cells) {
      cs_dispatch_sum(&num_inf[c_id1], flux_inf, i_sum_type);
      cs_dispatch_sum(&num_sup[c_id1], flux_sup, i_sum_type);
    }
  });

  //ctx.wait();

  /* ---> Contribution from boundary faces */

  ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

    cs_lnum_t c_id = b_face_cells[face_id];

    cs_real_t _b_massflux = b_massflux[face_id];
    // signbit true if negative
    cs_real_t flui = (signbit(_b_massflux)) ? 0. : _b_massflux;
    cs_real_t fluf = (signbit(_b_massflux)) ? _b_massflux : 0.;

    cs_real_t face_value = inc*coefap[face_id] + coefbp[face_id]*pvara[c_id];

    cs_real_t flux_inf
      = thetex * (  cs::max(pvara[c_id]  - scalar_min, 0.) * flui
                  + cs::max(face_value - scalar_min, 0.) * fluf);

    cs_real_t flux_sup
      = thetex *(  cs::max(scalar_max - pvara[c_id],  0.) * flui
                 + cs::max(scalar_max - face_value, 0.) * fluf);

    cs_dispatch_sum(&num_inf[c_id], -flux_inf, b_sum_type);
    cs_dispatch_sum(&num_sup[c_id], -flux_sup, b_sum_type);
  });

  ctx.wait();
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the upwind gradient used in the slope tests, on host
 *
 * This function assumes the input gradient and pvar values have already
 * been synchronized.
 *
 * \param[in]     f_id         field id
 * \param[in]     ctx          Reference to dispatch context
 * \param[in]     inc          Not an increment flag
 * \param[in]     grad         standard gradient
 * \param[out]    grdpa        upwind gradient
 * \param[in]     pvar         values
 * \param[in]     val_f        face values for gradient
 * \param[in]     i_massflux   mass flux at interior faces
 */
/*----------------------------------------------------------------------------*/

template <typename T>
static void
_slope_test_gradient_h
  (cs_host_context            &ctx,
   const T                   (*grad)[3],
   T               (*restrict grdpa)[3],
   const cs_real_t            *pvar,
   const cs_real_t             val_f[],
   const cs_real_t            *i_massflux)
{
  const cs_mesh_t  *m = cs_glob_mesh;
  cs_mesh_quantities_t  *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;

  const cs_lnum_2_t *restrict i_face_cells = m->i_face_cells;
  const cs_lnum_t *restrict b_face_cells = m->b_face_cells;
  const cs_real_t *restrict cell_vol = fvq->cell_vol;
  const cs_real_3_t *restrict cell_cen = fvq->cell_cen;
  const cs_real_t *restrict i_face_surf = fvq->i_face_surf;
  const cs_real_t *restrict b_face_surf = fvq->b_face_surf;
  const cs_nreal_3_t *restrict i_face_u_normal = fvq->i_face_u_normal;
  const cs_nreal_3_t *restrict b_face_u_normal = fvq->b_face_u_normal;
  const cs_real_3_t *restrict i_face_cog = fvq->i_face_cog;

  ctx.parallel_for(n_cells_ext, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
    grdpa[c_id][0] = 0.;
    grdpa[c_id][1] = 0.;
    grdpa[c_id][2] = 0.;
  });

  /* Cast to the parent class to obtain info on the parent class.
     On host, we know this is not necessary and we use a simple
     sum, but with this precaution, we can enable this function on
     just by changing the "ctx" argument type. */

  cs_dispatch_context &p_ctx = static_cast<cs_dispatch_context&>(ctx);
  cs_dispatch_sum_type_t i_sum_type = p_ctx.get_parallel_for_i_faces_sum_type(m);
  cs_dispatch_sum_type_t b_sum_type = p_ctx.get_parallel_for_b_faces_sum_type(m);

  if (grad != nullptr) {

    ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

      cs_lnum_t c_id0 = i_face_cells[face_id][0];
      cs_lnum_t c_id1 = i_face_cells[face_id][1];

      cs_real_t pif =   pvar[c_id0]
                      + cs_math_3_distance_dot_product(cell_cen[c_id0],
                                                       i_face_cog[face_id],
                                                       grad[c_id0]);
      cs_real_t pjf =   pvar[c_id1]
                      + cs_math_3_distance_dot_product(cell_cen[c_id1],
                                                       i_face_cog[face_id],
                                                       grad[c_id1]);

      cs_real_t pfac = (i_massflux[face_id] > 0.) ? pif : pjf;
      pfac *= i_face_surf[face_id];

      T vfac_i[3], vfac_j[3];
      const T _pfac = static_cast<T>(pfac);
      for (cs_lnum_t k = 0; k < 3; k++) {
        vfac_i[k] = _pfac*i_face_u_normal[face_id][k];
        vfac_j[k] = - vfac_i[k];
      }

      cs_dispatch_sum<3>(grdpa[c_id0], vfac_i, i_sum_type);
      cs_dispatch_sum<3>(grdpa[c_id1], vfac_j, i_sum_type);

    });

  }
  else {

    ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

      cs_lnum_t c_id0 = i_face_cells[face_id][0];
      cs_lnum_t c_id1 = i_face_cells[face_id][1];

      cs_real_t pif = pvar[c_id0];
      cs_real_t pjf = pvar[c_id1];

      cs_real_t pfac = (i_massflux[face_id] > 0.) ? pif : pjf;
      pfac *= i_face_surf[face_id];

      T vfac_i[3], vfac_j[3];
      const T _pfac = static_cast<T>(pfac);
      for (cs_lnum_t k = 0; k < 3; k++) {
        vfac_i[k] = _pfac*i_face_u_normal[face_id][k];
        vfac_j[k] = - vfac_i[k];
      }

      cs_dispatch_sum<3>(grdpa[c_id0], vfac_i, i_sum_type);
      cs_dispatch_sum<3>(grdpa[c_id1], vfac_j, i_sum_type);

    });

  }

  ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {
    cs_lnum_t c_id = b_face_cells[face_id];

    T _pfac_surf = val_f[face_id] * b_face_surf[face_id];

    T vfac[3];
    vfac[0] = _pfac_surf * b_face_u_normal[face_id][0];
    vfac[1] = _pfac_surf * b_face_u_normal[face_id][1];
    vfac[2] = _pfac_surf * b_face_u_normal[face_id][2];

    cs_dispatch_sum<3>(grdpa[c_id], vfac, b_sum_type);

  });

  const int *restrict c_disable_flag = (fvq->has_disable_flag) ?
                                        fvq->c_disable_flag : nullptr;

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
    T unsvol = cs_mq_cell_vol_inv(cell_id, c_disable_flag, cell_vol);

    grdpa[cell_id][0] *= unsvol;
    grdpa[cell_id][1] *= unsvol;
    grdpa[cell_id][2] *= unsvol;
  });
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the upwind gradient used in the slope tests, on device
 *
 * This function assumes the input gradient and pvar values have already
 * been synchronized.
 *
 * \param[in]     ctx          Reference to dispatch context
 * \param[in]     inc          Not an increment flag
 * \param[in]     grad         standard gradient
 * \param[out]    grdpa        upwind gradient
 * \param[in]     pvar         values
 * \param[in]     val_f        face values for gradient
 * \param[in]     i_massflux   mass flux at interior faces
 */
/*----------------------------------------------------------------------------*/

#if defined(HAVE_ACCEL)

template <typename T>
static void
_slope_test_gradient_d
  (cs_device_context          &ctx,
   const T                   (*grad)[3],
   T                (*restrict grdpa)[3],
   const cs_real_t            *pvar,
   const cs_real_t             val_f[],
   const cs_real_t            *i_massflux)
{
  const cs_mesh_t  *m = cs_glob_mesh;
  cs_mesh_quantities_t  *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;

  const cs_lnum_t *restrict b_cells = m->b_cells;
  const cs_real_t *restrict cell_vol = fvq->cell_vol;
  const cs_real_3_t *restrict cell_cen = fvq->cell_cen;
  const cs_real_t *restrict i_face_surf = fvq->i_face_surf;
  const cs_real_t *restrict b_face_surf = fvq->b_face_surf;
  const cs_nreal_3_t *restrict i_face_u_normal = fvq->i_face_u_normal;
  const cs_nreal_3_t *restrict b_face_u_normal = fvq->b_face_u_normal;
  const cs_real_3_t *restrict i_face_cog = fvq->i_face_cog;

  const cs_mesh_adjacencies_t *ma = cs_glob_mesh_adjacencies;
  cs_mesh_adjacencies_update_cell_i_faces();
  const cs_lnum_t *c2c = ma->cell_cells;
  const cs_lnum_t *c2c_idx = ma->cell_cells_idx;
  const short int *c2f_sgn = ma->cell_i_faces_sgn;
  const cs_lnum_t *cell_i_faces = ma->cell_i_faces;
  const cs_lnum_t *restrict c2b_idx = ma->cell_b_faces_idx;
  const cs_lnum_t *restrict c2b = ma->cell_b_faces;

  const int *restrict c_disable_flag = (fvq->has_disable_flag) ?
    fvq->c_disable_flag : nullptr;

  if (grad != nullptr) {

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {

      T grdpa_c[3] = {0, 0, 0};

      /* Loop on interior faces */
      const cs_lnum_t s_id_i = c2c_idx[c_id];
      const cs_lnum_t e_id_i = c2c_idx[c_id + 1];

      for (cs_lnum_t cidx = s_id_i; cidx < e_id_i; cidx++) {
        const cs_lnum_t face_id = cell_i_faces[cidx];

        /* Which cell is upwind ? */
        cs_lnum_t u_c_id = c_id;
        short int f_sgn = c2f_sgn[cidx];
        if (f_sgn*i_massflux[face_id] <= 0.)
          u_c_id = c2c[cidx];

        cs_real_t pfac =   pvar[u_c_id]
                         + cs_math_3_distance_dot_product(cell_cen[u_c_id],
                                                          i_face_cog[face_id],
                                                          grad[u_c_id]);

        pfac *= i_face_surf[face_id] * f_sgn;

        const T _pfac = static_cast<T>(pfac);
        for (cs_lnum_t isou = 0; isou < 3; isou++)
          grdpa_c[isou] += _pfac*i_face_u_normal[face_id][isou];

        /* Scale now to avoid second loop */

        T unsvol = cs_mq_cell_vol_inv(c_id, c_disable_flag, cell_vol);
        for (cs_lnum_t isou = 0; isou < 3; isou++) {
          grdpa[c_id][isou] = grdpa_c[isou]*unsvol;
        }

      }
    });

  }
  else {

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {

      T grdpa_c[3] = {0, 0, 0};

      /* Loop on interior faces */
      const cs_lnum_t s_id_i = c2c_idx[c_id];
      const cs_lnum_t e_id_i = c2c_idx[c_id + 1];

      for (cs_lnum_t cidx = s_id_i; cidx < e_id_i; cidx++) {
        const cs_lnum_t face_id = cell_i_faces[cidx];

        /* Which cell is upwind ? */
        cs_lnum_t u_c_id = c_id;
        short int f_sgn = c2f_sgn[cidx];
        if (f_sgn*i_massflux[face_id] <= 0.)
          u_c_id = c2c[cidx];

        cs_real_t pfac = pvar[u_c_id] * i_face_surf[face_id] * f_sgn;

        const T _pfac = static_cast<T>(pfac);
        for (cs_lnum_t isou = 0; isou < 3; isou++)
          grdpa_c[isou] += _pfac*i_face_u_normal[face_id][isou];

        /* Scale now to avoid second loop */

        T unsvol = cs_mq_cell_vol_inv(c_id, c_disable_flag, cell_vol);
        for (cs_lnum_t isou = 0; isou < 3; isou++) {
          grdpa[c_id][isou] = grdpa_c[isou]*unsvol;
        }

      }
    });

  }

  /* Contribution from boundary faces

     TODO! test folding this into previous kernel when BC coefficients
     are handled using the new scheme. For now, we keep this loop
     separate, as handling of BC coefficients is more costly so this
     could add a lot of imbalance between cells in the main kernel */

  ctx.parallel_for(m->n_b_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t idx) {

    cs_lnum_t c_id = b_cells[idx];
    cs_real_t unsvol = cs_mq_cell_vol_inv(c_id, c_disable_flag, cell_vol);

    cs_lnum_t s_id = c2b_idx[c_id];
    cs_lnum_t e_id = c2b_idx[c_id+1];

    for (cs_lnum_t i = s_id; i < e_id; i++) { /* loop on boundary faces */
      cs_lnum_t f_id = c2b[i];

      const cs_real_t _b_face_surf_o_v = b_face_surf[f_id] * unsvol;
      T pfac_surf = val_f[f_id] *_b_face_surf_o_v;

      for (cs_lnum_t isou = 0; isou < 3; isou++) {
        grdpa[c_id][isou] += pfac_surf * b_face_u_normal[f_id][isou];
      }
    }

  });
}

#endif /* defined(HAVE_ACCEL) */

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the upwind gradient used in the slope tests, on host
 *
 * template parameters:
 *   stride        1 for scalars, 3 for vectors, 6 for symmetric tensors
 *
 * This function assumes the input gradient and pvar values have already
 * been synchronized.
 *
 * \param[in]     ctx          Reference to dispatch context
 * \param[in]     halo_type    halo type
 * \param[in]     grad         standard gradient
 * \param[out]    grdpa        upwind gradient
 * \param[in]     pvar         values
 * \param[in]     val_f        face values for gradient
 * \param[in]     i_massflux   mass flux at interior faces
 */
/*----------------------------------------------------------------------------*/

template <cs_lnum_t stride, typename T>
static void
_slope_test_gradient_strided_h
  (cs_host_context             &ctx,
   const T                      grad[][stride][3],
   T                 (*restrict grdpa)[stride][3],
   const cs_real_t              pvar[][stride],
   const cs_real_t              val_f[][stride],
   const cs_real_t             *i_massflux)
{
  const cs_mesh_t  *m = cs_glob_mesh;
  cs_mesh_quantities_t  *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;

  const cs_lnum_2_t *restrict i_face_cells = m->i_face_cells;
  const cs_lnum_t *restrict b_face_cells = m->b_face_cells;
  const cs_real_t *restrict cell_vol = fvq->cell_vol;
  const cs_real_3_t *restrict cell_cen = fvq->cell_cen;
  const cs_nreal_3_t *restrict i_face_u_normal = fvq->i_face_u_normal;
  const cs_real_t *restrict i_f_face_surf = fvq->i_face_surf;
  const cs_nreal_3_t *restrict b_face_u_normal = fvq->b_face_u_normal;
  const cs_real_t *restrict b_f_face_surf = fvq->b_face_surf;
  const cs_real_3_t *restrict i_face_cog = fvq->i_face_cog;

  /* Cast to the parent class to obtain info on the parent class.
     On host, we know this is not necessary and we use a simple
     sum, but with this precaution, we can enable this function on
     just by changing the "ctx" argument type. */

  cs_dispatch_context &p_ctx = static_cast<cs_dispatch_context&>(ctx);
  cs_dispatch_sum_type_t i_sum_type = p_ctx.get_parallel_for_i_faces_sum_type(m);
  cs_dispatch_sum_type_t b_sum_type = p_ctx.get_parallel_for_b_faces_sum_type(m);

  T *p_grdpa = reinterpret_cast<T *>(grdpa);

  ctx.parallel_for(n_cells*stride*3, [=] CS_F_HOST_DEVICE (cs_lnum_t i) {
    p_grdpa[i] = T{0};
  });

  ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

    cs_real_t difv[3], djfv[3];

    cs_lnum_t c_id0 = i_face_cells[face_id][0];
    cs_lnum_t c_id1 = i_face_cells[face_id][1];

    for (cs_lnum_t jsou = 0; jsou < 3; jsou++) {
      difv[jsou] = i_face_cog[face_id][jsou] - cell_cen[c_id0][jsou];
      djfv[jsou] = i_face_cog[face_id][jsou] - cell_cen[c_id1][jsou];
    }

    /* x-y-z component, p = u, v, w */

    for (cs_lnum_t isou = 0; isou < stride; isou++) {
      cs_real_t pif = pvar[c_id0][isou];
      cs_real_t pjf = pvar[c_id1][isou];
      for (cs_lnum_t jsou = 0; jsou < 3; jsou++) {
        pif = pif + grad[c_id0][isou][jsou]*difv[jsou];
        pjf = pjf + grad[c_id1][isou][jsou]*djfv[jsou];
      }

      cs_real_t pfac = pjf;
      if (i_massflux[face_id] > 0.) pfac = pif;

      /* U gradient */

      pfac *= i_f_face_surf[face_id];
      const T _pfac = static_cast<T>(pfac);
      T vfac_i[3], vfac_j[3];

      for (cs_lnum_t jsou = 0; jsou < 3; jsou++) {
        vfac_i[jsou] = _pfac*i_face_u_normal[face_id][jsou];
        vfac_j[jsou] = - vfac_i[jsou];
      }

      if (c_id0 < n_cells)
        cs_dispatch_sum<3>(grdpa[c_id0][isou], vfac_i, i_sum_type);
      if (c_id1 < n_cells)
        cs_dispatch_sum<3>(grdpa[c_id1][isou], vfac_j, i_sum_type);
    }

  });

  ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

    T vfac[3];
    cs_lnum_t c_id = b_face_cells[face_id];

    const cs_real_t &_b_f_face_surf = b_f_face_surf[face_id];

    for (cs_lnum_t isou = 0; isou < stride; isou++) {
      T _pfac = val_f[face_id][isou] * _b_f_face_surf;

      for (cs_lnum_t jsou = 0; jsou < 3; jsou++)
        vfac[jsou] = _pfac * b_face_u_normal[face_id][jsou];

      cs_dispatch_sum<3>(grdpa[c_id][isou], vfac, b_sum_type);
    }

  });

  const int *restrict c_disable_flag = (fvq->has_disable_flag) ?
    fvq->c_disable_flag : nullptr;

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
    T unsvol = cs_mq_cell_vol_inv(cell_id, c_disable_flag, cell_vol);
    for (cs_lnum_t isou = 0; isou < stride; isou++) {
      for (cs_lnum_t jsou = 0; jsou < 3; jsou++)
        grdpa[cell_id][isou][jsou] = grdpa[cell_id][isou][jsou]*unsvol;
    }
  });
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the upwind gradient used in the slope tests, on device
 *
 * template parameters:
 *   stride        1 for scalars, 3 for vectors, 6 for symmetric tensors
 *
 * This function assumes the input gradient and pvar values have already
 * been synchronized.
 *
 * \param[in]     ctx          Reference to dispatch context
 * \param[in]     halo_type    halo type
 * \param[in]     grad         standard gradient
 * \param[out]    grdpa        upwind gradient
 * \param[in]     pvar         values
 * \param[in]     val_f        face values for gradient
 * \param[in]     i_massflux   mass flux at interior faces
 */
/*----------------------------------------------------------------------------*/

#if defined(HAVE_ACCEL)

template <cs_lnum_t stride, typename T>
static void
_slope_test_gradient_strided_d
  (cs_device_context           &ctx,
   const T                      grad[][stride][3],
   T                 (*restrict grdpa)[stride][3],
   const cs_real_t              pvar[][stride],
   const cs_real_t              val_f[][stride],
   const cs_real_t             *i_massflux)
{
  const cs_mesh_t  *m = cs_glob_mesh;
  cs_mesh_quantities_t  *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;

  const cs_lnum_t *restrict b_cells = m->b_cells;
  const cs_real_t *restrict cell_vol = fvq->cell_vol;
  const cs_real_3_t *restrict cell_cen = fvq->cell_cen;
  const cs_nreal_3_t *restrict i_face_u_normal = fvq->i_face_u_normal;
  const cs_real_t *restrict i_f_face_surf = fvq->i_face_surf;
  const cs_nreal_3_t *restrict b_face_u_normal = fvq->b_face_u_normal;
  const cs_real_t *restrict b_f_face_surf = fvq->b_face_surf;
  const cs_real_3_t *restrict i_face_cog = fvq->i_face_cog;
  const int *restrict c_disable_flag = (fvq->has_disable_flag) ?
                                        fvq->c_disable_flag : nullptr;

  const cs_mesh_adjacencies_t *ma = cs_glob_mesh_adjacencies;
  cs_mesh_adjacencies_update_cell_i_faces();
  const cs_lnum_t *c2c = ma->cell_cells;
  const cs_lnum_t *c2c_idx = ma->cell_cells_idx;
  const short int *c2f_sgn = ma->cell_i_faces_sgn;
  const cs_lnum_t *cell_i_faces = ma->cell_i_faces;
  const cs_lnum_t *restrict c2b_idx = ma->cell_b_faces_idx;
  const cs_lnum_t *restrict c2b = ma->cell_b_faces;

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {

    T grdpa_c[stride][3];

    for (cs_lnum_t isou = 0; isou < stride; isou++) {
      for (cs_lnum_t jsou = 0; jsou < 3; jsou++)
        grdpa_c[isou][jsou] = T{0};
    }

    /* Loop on interior faces */
    const cs_lnum_t s_id_i = c2c_idx[cell_id];
    const cs_lnum_t e_id_i = c2c_idx[cell_id + 1];

    for (cs_lnum_t cidx = s_id_i; cidx < e_id_i; cidx++) {
      const cs_lnum_t f_id = cell_i_faces[cidx];

      /* Which cell is upwind ? */
      cs_lnum_t u_cell_id = cell_id;
      short int f_sgn = c2f_sgn[cidx];
      if (f_sgn*i_massflux[f_id] <= 0.)
        u_cell_id = c2c[cidx];

      cs_real_t dufv[3];
      for (cs_lnum_t jsou = 0; jsou < 3; jsou++)
        dufv[jsou] = i_face_cog[f_id][jsou] - cell_cen[u_cell_id][jsou];

      /* For each component */

      for (cs_lnum_t isou = 0; isou < stride; isou++) {
        cs_real_t pfac = pvar[u_cell_id][isou];
        for (cs_lnum_t jsou = 0; jsou < 3; jsou++) {
          pfac += grad[u_cell_id][isou][jsou]*dufv[jsou];
        }

        /* U gradient */

        pfac *= i_f_face_surf[f_id] * f_sgn;
        const T _pfac = static_cast<T>(pfac);

        for (cs_lnum_t jsou = 0; jsou < 3; jsou++)
          grdpa_c[isou][jsou] += _pfac*i_face_u_normal[f_id][jsou];
      }
    }

    /* Scale now to avoid second loop */

    T unsvol = cs_mq_cell_vol_inv(cell_id, c_disable_flag, cell_vol);
    for (cs_lnum_t isou = 0; isou < stride; isou++) {
      for (cs_lnum_t jsou = 0; jsou < 3; jsou++)
        grdpa[cell_id][isou][jsou] = grdpa_c[isou][jsou]*unsvol;
    }

  });

  /* Contribution from boundary faces

     TODO! test folding this into previous kernel when BC coefficients
     are handled using the new scheme. For now, we keep this loop
     separate, as handling of BC coefficients is more costly so this
     could add a lot of imbalance between cells in the main kernel */

  ctx.parallel_for(m->n_b_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t idx) {

    cs_lnum_t c_id = b_cells[idx];
    cs_real_t unsvol = cs_mq_cell_vol_inv(c_id, c_disable_flag, cell_vol);

    cs_lnum_t s_id = c2b_idx[c_id];
    cs_lnum_t e_id = c2b_idx[c_id+1];

    for (cs_lnum_t i = s_id; i < e_id; i++) { /* loop on boundary faces */
      cs_lnum_t f_id = c2b[i];

      /* x-y-z components, p = u, v, w */

      const cs_real_t _b_f_face_surf_o_v = b_f_face_surf[f_id] * unsvol;

      for (cs_lnum_t isou = 0; isou < stride; isou++) {
        const T _pfac = val_f[f_id][isou] * _b_f_face_surf_o_v;

        for (cs_lnum_t jsou = 0; jsou < 3; jsou++)
          grdpa[c_id][isou][jsou] += _pfac * b_face_u_normal[f_id][jsou];
      }
    }

  });
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the upwind gradient used in the pure SOLU schemes
 *        (observed in the litterature).
 *
 * \param[in]     ctx          Reference to dispatch context
 * \param[in]     inc          Not an increment flag
 * \param[in]     halo_type    halo type
 * \param[in]     bc_coeffs    boundary condition structure for the variable
 * \param[in]     i_massflux   mass flux at interior faces
 * \param[in]     b_massflux   mass flux at boundary faces
 * \param[in]     pvar         values
 * \param[out]    grdpa        upwind gradient
 */
/*----------------------------------------------------------------------------*/

template <typename T>
static void
_upwind_gradient_d(cs_dispatch_context          &ctx,
                   const int                     inc,
                   const cs_halo_type_t          halo_type,
                   const cs_field_bc_coeffs_t   *bc_coeffs,
                   const cs_real_t               i_massflux[],
                   const cs_real_t               b_massflux[],
                   const cs_real_t     *restrict pvar,
                   T                  (*restrict grdpa)[3])
{
  cs_real_t *coefap = bc_coeffs->a;
  cs_real_t *coefbp = bc_coeffs->b;

  const cs_mesh_t  *m = cs_glob_mesh;
  const cs_mesh_adjacencies_t *ma = cs_glob_mesh_adjacencies;
  cs_mesh_adjacencies_update_cell_i_faces();
  const cs_halo_t  *halo = m->halo;
  cs_mesh_quantities_t  *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;

  const cs_lnum_t *restrict b_cells = m->b_cells;
  const cs_real_t *restrict cell_vol = fvq->cell_vol;
  const cs_real_t *restrict i_face_surf = fvq->i_face_surf;
  const cs_real_t *restrict b_face_surf = fvq->b_face_surf;
  const cs_nreal_3_t *restrict i_face_u_normal = fvq->i_face_u_normal;
  const cs_nreal_3_t *restrict b_face_u_normal = fvq->b_face_u_normal;
  const int *restrict c_disable_flag = (fvq->has_disable_flag) ?
                                        fvq->c_disable_flag : nullptr;

  const cs_lnum_t *c2c = ma->cell_cells;
  const cs_lnum_t *c2c_idx = ma->cell_cells_idx;
  const short int *c2f_sgn = ma->cell_i_faces_sgn;
  const cs_lnum_t *cell_i_faces = ma->cell_i_faces;
  const cs_lnum_t *restrict c2b_idx = ma->cell_b_faces_idx;
  const cs_lnum_t *restrict c2b = ma->cell_b_faces;

  cs_dispatch_sum_type_t b_sum_type = ctx.get_parallel_for_b_faces_sum_type(m);

  cs_device_context &d_ctx = static_cast<cs_device_context&>(ctx);

  /* Gather loop on interior faces adjacent to each cell */

  d_ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {

    T grdpa_c[3] = {0, 0, 0};

    /* Loop on interior faces */

    const cs_lnum_t s_id_i = c2c_idx[cell_id];
    const cs_lnum_t e_id_i = c2c_idx[cell_id + 1];

    for (cs_lnum_t cidx = s_id_i; cidx < e_id_i; cidx++) {
      const cs_lnum_t face_id = cell_i_faces[cidx];

      /* Which cell is upwind ? */
      cs_lnum_t u_cell_id = cell_id;
      short int f_sgn = c2f_sgn[cidx];
      if (f_sgn*i_massflux[face_id] <= 0.)
        u_cell_id = c2c[cidx];

      cs_real_t pfac = pvar[u_cell_id] * i_face_surf[face_id] * f_sgn;

      const T _pfac = static_cast<T>(pfac);
      for (cs_lnum_t k = 0; k < 3; k++)
        grdpa_c[k] += _pfac*i_face_u_normal[face_id][k];

    }

    /* Scale now to avoid second loop */

    T unsvol = cs_mq_cell_vol_inv(cell_id, c_disable_flag, cell_vol);
    for (cs_lnum_t k = 0; k < 3; k++)
      grdpa[cell_id][k] = grdpa_c[k]*unsvol;

  });

  ctx.parallel_for(m->n_b_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t idx) {

    cs_lnum_t c_id = b_cells[idx];
    cs_real_t unsvol = cs_mq_cell_vol_inv(c_id, c_disable_flag, cell_vol);

    cs_lnum_t s_id = c2b_idx[c_id];
    cs_lnum_t e_id = c2b_idx[c_id+1];

    for (cs_lnum_t i = s_id; i < e_id; i++) { /* loop on boundary faces */
      cs_lnum_t f_id = c2b[i];

      cs_real_t pfac = (b_massflux[f_id] < 0) ?
                        inc*coefap[f_id] + coefbp[f_id] * pvar[c_id] :
                        pvar[c_id];

      const cs_real_t _b_face_surf_o_v = b_face_surf[f_id] * unsvol;
      const T _pfac = static_cast<T>(pfac * _b_face_surf_o_v);

      for (cs_lnum_t k = 0; k < 3; k++)
        grdpa[c_id][k] += _pfac * b_face_u_normal[f_id][k];

    }
  });

  ctx.wait();

  /* Synchronization for parallelism or periodicity */

  if (halo != nullptr)
    cs_halo_sync_r(halo, halo_type, ctx.use_gpu(), grdpa);
}

#endif /* defined(HAVE_ACCEL) */

/*----------------------------------------------------------------------------
 * Log statistics for reconstruction clipping of a variable.
 *
 * parameters:
 *   var_name   <-- associated variable name
 *   rd_4r_4i   <-- associated reduction structure
 *   ircflb     <-- 1 if reconstruction should be done at boundaries
 *----------------------------------------------------------------------------*/

static void
_reconstruction_check_bounds_log
(
  const char                      *var_name,
  int                              ircflb,
  struct cs_data_double_int_n<4>  &rd_4r_4i
)
{
  cs_gnum_t n_clips_c = rd_4r_4i.i[0], n_clips_b = rd_4r_4i.i[1];
  cs_gnum_t n_rc_c = rd_4r_4i.i[2], n_rc_b = rd_4r_4i.i[3];
  cs_real_t clip_max_c = rd_4r_4i.r[0], clip_max_b = rd_4r_4i.r[1];
  cs_real_t clip_sum_c = rd_4r_4i.r[2], clip_sum_b = rd_4r_4i.r[3];

  cs_parall_max_scalars(n_clips_c, n_clips_b, n_rc_c, n_rc_b);
  cs_parall_max_scalars(clip_max_c, clip_max_b);
  cs_parall_sum_scalars(clip_sum_c, clip_sum_b);

  double max_c = clip_max_c, mean_c = clip_sum_c;
  double max_b = clip_max_b, mean_b = clip_sum_b;
  if (n_clips_c > 0)
    mean_c /= n_clips_c;
  if (n_clips_b > 0)
    mean_b /= n_clips_b;

  bft_printf(_(" %s: reconstruction clips at:\n"
               "   - %llu Points of %llu for interior faces\n"
               "     (%g max clip ratio, %g mean clip ratio)\n"),
             var_name,
             (unsigned long long)n_clips_c, (unsigned long long)n_rc_c,
             max_c, mean_c);
  if (ircflb)
    bft_printf(_("   - %llu Points of %llu for boundary faces\n"
                 "     (%g max clip ratio, %g mean clip ratio)\n"),
               (unsigned long long)n_clips_b, (unsigned long long)n_rc_b,
               max_b, mean_b);
}

/*----------------------------------------------------------------------------
 * Compute statistics and possibly extract reconstruction clipping
 * information for a scalar.
 *
 * template parameters:
 *   face_gradient  reconstruct face gradient (mean of adjacent cell gradients)
 *                  if true, cell gradient if false.
 *
 * parameters:
 *   var_name       <-- associated variable name
 *   verbosity      <-- associated verbosity
 *   m              <-- pointer to associated mesh structure
 *   fvq            <-- pointer to associated finite volume quantities
 *   ma             <-- mesh adjacencies
 *   ircflb         <-- 1 if reconstruction should be done at boundaries
 *   pvar           <-- variable
 *   grad           <-> gradient of pvar (du/dx_j : grad[][j])
 *   bounds         <-- variable bounds (min, max)
 *   df_limiter     <-- optional reconstruction limiter factor, or null
 *   c_ratio        --> optional reconstruction clip ratio, or null
 *----------------------------------------------------------------------------*/

template <bool face_gradient, typename T>
static void
_reconstruction_check_bounds_scalar
(
  const char                   *var_name,
  int                           verbosity,
  const cs_mesh_t              *m,
  const cs_mesh_quantities_t   *fvq,
  const cs_mesh_adjacencies_t  *ma,
  int                           ircflb,
  const cs_real_t              *restrict pvar,
  const T                     (*restrict grad)[3],
  const cs_real_t             (*restrict bounds)[2],
  const cs_real_t              *df_limiter,
  cs_real_t                    *c_ratio
)
{
  const cs_lnum_t n_cells = m->n_cells;

  const cs_lnum_t *c2c_idx = ma->cell_cells_idx;
  const cs_lnum_t *c2c = ma->cell_cells;
  const cs_lnum_t *c2f = ma->cell_i_faces;
  short int *c2f_sgn = ma->cell_i_faces_sgn;
  const cs_lnum_t *restrict c2b_idx = ma->cell_b_faces_idx;
  const cs_lnum_t *restrict c2b = ma->cell_b_faces;
  const cs_rreal_3_t *restrict diipf = fvq->diipf;
  const cs_rreal_3_t *restrict djjpf = fvq->djjpf;
  const cs_rreal_3_t *restrict diipb = fvq->diipb;

  cs_dispatch_context ctx;

  struct cs_data_double_int_n<4> rd_4r_4i;
  struct cs_reduce_max2double_sum2double_sum4i reducer;

  ctx.parallel_for_reduce
    (n_cells, rd_4r_4i, reducer,
     [=] CS_F_HOST_DEVICE (cs_lnum_t c_id, cs_data_double_int_n<4> &res) {

    cs_real_t rf = (cs_real_t)1.0;
    if (df_limiter != nullptr)
      rf = df_limiter[c_id];

    if (face_gradient)
      rf *= (cs_real_t)0.5;  // to average sum of 2 gradient values

    cs_real_t var_i = pvar[c_id];
    cs_real_t c_min = bounds[c_id][0] - var_i;
    cs_real_t c_max = bounds[c_id][1] - var_i;
    cs_real_t delta = c_max - c_min;

    /* If all values are nearly identical, relative error can be neglected,
       as it will be very noisy. */
    delta = cs::max(delta, 1e-17);

    cs_lnum_t n_loc_clip = 0;
    cs_real_t c_rel_max = 0., c_rel_sum = 0.;

    /* Loop on neighboring cells */

    for (cs_lnum_t cidx = c2c_idx[c_id]; cidx < c2c_idx[c_id+1]; cidx++) {
      const cs_lnum_t f_id = c2f[cidx];
      const cs_rreal_t *dkkpf = (c2f_sgn[cidx] > 0) ?
        diipf[f_id] : djjpf[f_id];

      cs_real_t v_r;
      if (face_gradient) {
        const cs_lnum_t c_id2 = c2c[cidx];
        v_r = (  dkkpf[0]*(grad[c_id][0] + grad[c_id2][0])
               + dkkpf[1]*(grad[c_id][1] + grad[c_id2][0])
               + dkkpf[2]*(grad[c_id][2] + grad[c_id2][0])) * rf;
      }
      else {
        v_r = (  dkkpf[0]*grad[c_id][0]
               + dkkpf[1]*grad[c_id][1]
               + dkkpf[2]*grad[c_id][2]) * rf;
      }

      cs_real_t c_rel = 0.;
      if (v_r < c_min)
        c_rel = (c_min - v_r) / delta;
      if (v_r > c_max)
        c_rel = (v_r - c_max) / delta;
      if (c_rel > 0.) {
        c_rel_max = cs::max(c_rel_max, c_rel);
        c_rel_sum = c_rel;
        n_loc_clip += 1;
      }
    }

    res.r[0] = c_rel_max;
    res.r[2] = c_rel_sum;
    res.i[0] = n_loc_clip;
    res.i[2] = c2c_idx[c_id+1] - c2c_idx[c_id];

    /* Loop on neighboring boundary faces */

    n_loc_clip = 0;
    c_rel_sum = 0.;
    cs_real_t c_rel_max_b = 0.;

    if (ircflb) {
      cs_lnum_t s_id_b = c2b_idx[c_id];
      cs_lnum_t e_id_b = c2b_idx[c_id+1];

      for (cs_lnum_t i = s_id_b; i < e_id_b; i++) {
        cs_lnum_t c_f_id = c2b[i];

        cs_real_t v_r = (  diipb[c_f_id][0]*grad[c_id][0]
                         + diipb[c_f_id][1]*grad[c_id][1]
                         + diipb[c_f_id][2]*grad[c_id][2]) * rf;

        cs_real_t c_rel = 0.;
        if (v_r < c_min)
          c_rel = (c_min - v_r) / delta;
        if (v_r > c_max)
          c_rel = (v_r - c_max) / delta;
        if (c_rel > 0.) {
          c_rel_max_b = cs::max(c_rel_max_b, c_rel);
          c_rel_sum = c_rel;
          n_loc_clip += 1;
        }
      }

      res.r[3] = c_rel_sum;
      res.i[1] = n_loc_clip;
      res.i[3] = e_id_b - s_id_b;
    }
    res.r[1] = c_rel_max_b;

    if (c_ratio != nullptr)
      c_ratio[c_id] = cs::max(c_rel_max, c_rel_max_b);

  }); /* End of (parallel) loop on blocks */

  ctx.wait();

  if (verbosity >= 2)
    _reconstruction_check_bounds_log(var_name, ircflb, rd_4r_4i);
}

/*----------------------------------------------------------------------------
 * Compute statistics and possibly extract reconstruction clipping
 * information for a vector or tensor.
 *
 * template parameters:
 *   stride         3 for vectors, 6 for symmetric tensors
 *   face_gradient  reconstruct face gradient (mean of adjacent cell gradients)
 *                  if true, cell gradient if false.
 *
 * parameters:
 *   var_name       <-- associated variable name
 *   verbosity      <-- associated verbosity
 *   m              <-- pointer to associated mesh structure
 *   fvq            <-- pointer to associated finite volume quantities
 *   ma             <-- mesh adjacencies
 *   ircflb         <-- 1 if reconstruction should be done at boundaries
 *   grad           <-> gradient of pvar (du/dx_j : grad[][j])
 *   bounds         <-- bounds of pvar in neighboring cells
 *                      - square distance to ref, square norm for vector
 *                      - square distance to ref for tensor
 *   df_limiter     <-- optional reconstruction limiter factor, or null
 *   c_ratio        --> optional reconstruction clip ratio, or null
 *----------------------------------------------------------------------------*/

template <cs_lnum_t stride, bool face_gradient, typename T>
static void
_reconstruction_check_bounds_strided
(
  const char                   *var_name,
  int                           verbosity,
  const cs_mesh_t              *m,
  const cs_mesh_quantities_t   *fvq,
  const cs_mesh_adjacencies_t  *ma,
  int                           ircflb,
  const T                     (*restrict grad)[stride][3],
  const cs_real_t              *restrict bounds,
  const cs_real_t              *df_limiter,
  cs_real_t                    *c_ratio
)
{
  const cs_lnum_t n_cells = m->n_cells;

  const cs_lnum_t *c2c_idx = ma->cell_cells_idx;
  const cs_lnum_t *c2c = ma->cell_cells;
  const cs_lnum_t *c2f = ma->cell_i_faces;
  short int *c2f_sgn = ma->cell_i_faces_sgn;
  const cs_lnum_t *restrict c2b_idx = ma->cell_b_faces_idx;
  const cs_lnum_t *restrict c2b = ma->cell_b_faces;
  const cs_rreal_3_t *restrict diipf = fvq->diipf;
  const cs_rreal_3_t *restrict djjpf = fvq->djjpf;
  const cs_rreal_3_t *restrict diipb = fvq->diipb;

  cs_dispatch_context ctx;

  struct cs_data_double_int_n<4> rd_4r_4i;
  struct cs_reduce_max2double_sum2double_sum4i reducer;

  ctx.parallel_for_reduce
    (n_cells, rd_4r_4i, reducer,
     [=] CS_F_HOST_DEVICE (cs_lnum_t c_id, cs_data_double_int_n<4> &res) {

    cs_real_t rf = (cs_real_t)1.0;
    if (df_limiter != nullptr)
      rf = df_limiter[c_id];

    if (face_gradient)
      rf *= (cs_real_t)0.5;  // to average sum of 2 gradient values

    cs_lnum_t n_loc_clip = 0;
    cs_real_t c_rel_max = 0., c_rel_sum = 0.;
    cs_real_t d2_max = bounds[c_id];

    /* Loop on neighboring cells */

    for (cs_lnum_t cidx = c2c_idx[c_id]; cidx < c2c_idx[c_id+1]; cidx++) {
      const cs_lnum_t f_id = c2f[cidx];
      const cs_rreal_t *dkkpf = (c2f_sgn[cidx] > 0) ?
        diipf[f_id] : djjpf[f_id];

      cs_real_t v_r[stride];

      for (cs_lnum_t ii = 0; ii < stride; ii++) {
        if (face_gradient) {
          const cs_lnum_t c_id2 = c2c[cidx];
          v_r[ii] = (  dkkpf[0]*(grad[c_id][ii][0] + grad[c_id2][ii][0])
                     + dkkpf[1]*(grad[c_id][ii][1] + grad[c_id2][ii][1])
                     + dkkpf[2]*(grad[c_id][ii][2] + grad[c_id2][ii][2])) * rf;
        }
        else {
          v_r[ii] = (  dkkpf[0]*grad[c_id][ii][0]
                     + dkkpf[1]*grad[c_id][ii][1]
                     + dkkpf[2]*grad[c_id][ii][2]) * rf;
        }
      }

      cs_real_t c_rel = 0.;
      cs_real_t d2 = cs_math_square_norm<stride>(v_r);
      cs_real_t s = 1.;
      if (d2 > d2_max) {
        s = sqrt(d2_max / d2); // scaling factor
        /* If all values are nearly identical, relative error can be neglected,
           as it will be very noisy. */
        c_rel = (s > 1e-16) ? 1./s : 0.;
      }

      if (c_rel > 0.) {
        c_rel_max = cs::max(c_rel_max, c_rel);
        c_rel_sum = c_rel;
        n_loc_clip += 1;
      }
    }

    res.r[0] = c_rel_max;
    res.r[2] = c_rel_sum;
    res.i[0] = n_loc_clip;
    res.i[2] = c2c_idx[c_id+1] - c2c_idx[c_id];

    /* Loop on neighboring boundary faces */

    n_loc_clip = 0;
    c_rel_sum = 0.;
    cs_real_t c_rel_max_b = 0.;

    if (ircflb) {
      cs_lnum_t s_id_b = c2b_idx[c_id];
      cs_lnum_t e_id_b = c2b_idx[c_id+1];

      for (cs_lnum_t i = s_id_b; i < e_id_b; i++) {
        cs_lnum_t c_f_id = c2b[i];

        cs_real_t v_r[stride];

        for (cs_lnum_t ii = 0; ii < stride; ii++) {
          v_r[ii] = (  diipb[c_f_id][0]*grad[c_id][ii][0]
                     + diipb[c_f_id][1]*grad[c_id][ii][1]
                     + diipb[c_f_id][2]*grad[c_id][ii][2]) * rf;
        }

        cs_real_t c_rel = 0.;
        cs_real_t d2 = cs_math_square_norm<stride>(v_r);
        cs_real_t s = 1.;
        if (d2 > d2_max) {
          s = sqrt(d2_max / d2); // scaling factor
          c_rel = (s > 1e-16) ? 1./s : 0.;
        }

        if (c_rel > 0.) {
          c_rel_max_b = cs::max(c_rel_max, c_rel);
          c_rel_sum = c_rel;
        }

      }

      res.r[3] = c_rel_sum;
      res.i[1] = n_loc_clip;
      res.i[3] = e_id_b - s_id_b;
    }
    res.r[1] = c_rel_max_b;

    if (c_ratio != nullptr)
      c_ratio[c_id] = cs::max(c_rel_max, c_rel_max_b);

  }); /* End of (parallel) loop on blocks */

  ctx.wait();

  if (verbosity >= 2)
    _reconstruction_check_bounds_log(var_name, ircflb, rd_4r_4i);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add the explicit part of the convection/diffusion terms of a
 * standard transport equation of a scalar field \f$ \varia \f$.
 *
 * This function handles cases where convection and diffusion operators
 * are based on the same gradient reconstruction, and for the
 * following eqation parameter combinations:
 *
 * - Combined convection and diffusion (idiff == 1 && iconv == 1).
 * - Pure upwind (blencv == 0), or
 *   - Centered or legacy SOLU (ischcp == 0 || ischcp == 1).
 *   - Simple slope test variants or no slope test, no TVD/NVD
 *     (isstpp in [0, 1, 2]).
 * - Unweighted gradient (c_weight == nullptr)
 *
 * More precisely, the right hand side \f$ Rhs \f$ is updated as
 * follows:
 * \f[
 * Rhs = Rhs - \sum_{\fij \in \Facei{\celli}}      \left(
 *        \dot{m}_\ij \left( \varia_\fij - \varia_\celli \right)
 *      - \mu_\fij \gradv_\fij \varia \cdot \vect{S}_\ij  \right)
 * \f]
 *
 * Warning:
 * - \f$ Rhs \f$ has already been initialized before call !
 * - mind the minus sign
 *
 * Please refer to the
 * <a href="../../theory.pdf#cs_balance"><b>cs_balance</b></a> section of the
 * theory guide for more information.
 *
 * \tparam is_thermal  multiply convective terms by Cp if true
 * \tparam assemble    assemble values to right-hand side
 * \tparam store_flux  store computed fluxes
 *
 * \param[in]     f             pointer to field
 * \param[in]     eqp           equation parameters
 * \param[in]     inc           indicator
 *                               - 0 when solving an increment
 *                               - 1 otherwise
 * \param[in]     imasac        take mass accumulation into account?
 * \param[in]     n_i_face_ids  number of interior faces (assemble == false)
 * \param[in]     n_b_face_ids  number of boundary faces (assemble == false)
 * \param[in]     i_face_ids    interior face ids (assemble == false)
 * \param[in]     b_face_ids    boundary face ids (assemble == false)
 * \param[in]     pvar          solved variable
 * \param[in]     icvfli        boundary face indicator array of convection flux
 *                               - 0 upwind scheme (true at all faces if null)
 *                               - 1 imposed flux
 * \param[in]     bc_coeffs     boundary condition structure for the variable
 * \param[in]     i_massflux    mass flux at interior faces
 * \param[in]     b_massflux    mass flux at boundary faces
 * \param[in]     i_visc        \f$ \mu_\fij \dfrac{S_\fij}{\ipf \jpf} \f$
 *                               at interior faces for the r.h.s.
 * \param[in]     b_visc        \f$ \mu_\fib \dfrac{S_\fib}{\ipf \centf} \f$
 *                               at border faces for the r.h.s.
 * \param[in]     xcpp          array of specific heat (\f$ C_p \f$), or nullptr
 * \param[in,out] rhs           right hand side \f$ \vect{Rhs} \f$
 * \param[in,out] i_flux        interior flux (or nullptr)
 * \param[in,out] b_flux        boundary flux (or nullptr)
 */
/*----------------------------------------------------------------------------*/

template <bool is_thermal, bool assemble, bool store_flux>
static void
_convection_diffusion_scalar_rc_grad
  (const cs_field_t           *f,
   const cs_equation_param_t  &eqp,
   int                         inc,
   int                         imasac,
   cs_lnum_t                   n_i_face_ids,
   cs_lnum_t                   n_b_face_ids,
   const cs_lnum_t            *i_face_ids,
   const cs_lnum_t            *b_face_ids,
   const cs_real_t            *restrict pvar,
   const int                  *icvfli,
   cs_field_bc_coeffs_t       *bc_coeffs,
   const cs_real_t             i_massflux[],
   const cs_real_t             b_massflux[],
   const cs_real_t             i_visc[],
   const cs_real_t             b_visc[],
   const cs_real_t             xcpp[],
   cs_real_t         *restrict rhs,
   cs_real_2_t       *restrict i_flux,
   cs_real_t         *restrict b_flux)
{
  const int ircflp = eqp.ircflu;
  const int ircflb = (ircflp > 0 && icvfli != nullptr && is_thermal == false) ?
    eqp.b_diff_flux_rc : 0;
  const int ischcp = eqp.ischcv;
  const int isstpp = eqp.isstpc;
  const int iwarnp = eqp.verbosity;
  const double blencp = eqp.blencv;
  const double blend_st = eqp.blend_st;
  const double thetap = eqp.theta;

  const cs_mesh_t  *m = cs_glob_mesh;
  const cs_mesh_quantities_t  *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;
  const cs_lnum_t n_i_faces = m->n_i_faces;

  const cs_lnum_2_t *restrict i_face_cells = m->i_face_cells;
  const cs_lnum_t *restrict b_face_cells = m->b_face_cells;
  const cs_real_t *restrict weight = fvq->weight;
  const cs_real_t *restrict i_dist = fvq->i_dist;
  const cs_real_t *restrict cell_vol = fvq->cell_vol;
  const cs_real_3_t *restrict cell_cen = fvq->cell_cen;
  const cs_nreal_3_t *restrict i_face_u_normal = fvq->i_face_u_normal;
  const cs_real_3_t *restrict i_face_cog = fvq->i_face_cog;
  const cs_rreal_3_t *restrict diipf = fvq->diipf;
  const cs_rreal_3_t *restrict djjpf = fvq->djjpf;
  const cs_rreal_3_t *restrict diipb = fvq->diipb;

  const int *bc_type = cs_glob_bc_type;
  const int *restrict c_disable_flag = (fvq->has_disable_flag) ?
    fvq->c_disable_flag : nullptr;

  /* Parallel or device dispatch */
  cs_dispatch_context ctx;
  cs_dispatch_sum_type_t i_sum_type = ctx.get_parallel_for_i_faces_sum_type(m);
  cs_dispatch_sum_type_t b_sum_type = ctx.get_parallel_for_b_faces_sum_type(m);

  if (assemble == false) {
    i_sum_type = CS_DISPATCH_SUM_SIMPLE;
    b_sum_type = CS_DISPATCH_SUM_SIMPLE;
  }

  /* Local variables */

  char var_name[64];
  const int f_id = (f != nullptr) ? f->id : -1;

  bool pure_upwind = (blencp > 0.) ? false : true;

  cs_rreal_3_t *grad = nullptr;
  cs_rreal_3_t *gradst = nullptr;
  cs_real_2_t *bounds = nullptr;

  cs_real_t *cv_limiter = nullptr;
  cs_real_t *df_limiter = nullptr;

  cs_real_t  *v_slope_test = (assemble) ?
    cs_get_v_slope_test(f_id,  eqp) :nullptr;

  /* Limiters */

  if (f != nullptr) {
    int cv_limiter_id = eqp.convection_limiter_id;
    if (cv_limiter_id > -1)
      cv_limiter = cs_field_by_id(cv_limiter_id)->val;

    int df_limiter_id = eqp.diffusion_limiter_id;
    if (df_limiter_id > -1)
      df_limiter = cs_field_by_id(df_limiter_id)->val;

    snprintf(var_name, 63, "%s", f->name);
  }
  else if (isstpp > 1) {
    bft_error(__FILE__, __LINE__, 0,
              _("invalid value of isstpp for a work array"));
  }
  else {
    strncpy(var_name, "[scalar convection-diffusion]", 63);
  }
  var_name[63] = '\0';

  if (iwarnp >= 2) {
    if (ischcp == 1) {
      bft_printf(
        _(" %s: centered convection blending with %f percent of upwind\n"),
        var_name, (1.-blencp)*100.);
    }
    else {
      bft_printf(
        _(" %s: legacy SOLU blending with %f percent of upwind\n"),
        var_name, (1.-blencp)*100.);
    }
  }

  /* Compute the gradient of the variable */

  if (ircflp == 1 || pure_upwind == false) {

    /* Allocate work arrays */

    CS_MALLOC_HD(grad, n_cells_ext, cs_rreal_3_t, cs_alloc_mode);

    const cs_real_t rc_clip_factor
      = (eqp.ircflu != 0) ? eqp.rc_clip_factor : -1;
    if (rc_clip_factor >= 0)
      CS_MALLOC_HD(bounds, n_cells_ext, cs_real_2_t, cs_alloc_mode);

    /* Reconstruction gradient */

    cs_halo_type_t halo_type = CS_HALO_STANDARD;
    cs_gradient_type_t gradient_type = CS_GRADIENT_GREEN_ITER;

    cs_gradient_type_by_imrgra(eqp.d_gradient_r,
                               &gradient_type,
                               &halo_type);

    cs_gradient_scalar_synced_input(var_name,
                                    gradient_type,
                                    halo_type,
                                    inc,
                                    eqp.nswrgr,
                                    0,       // hyd_p_flag
                                    1,       // w_stride
                                    eqp.verbosity,
                                    (cs_gradient_limit_t)(eqp.d_imligr),
                                    eqp.epsrgr,
                                    eqp.d_climgr,
                                    nullptr, // f_ext exterior force
                                    bc_coeffs,
                                    pvar,
                                    nullptr, // c_weight
                                    grad,
                                    bounds);

    /* Adjust bounds if reconstruction clip factor is >= 0 and != 1. */
    if (rc_clip_factor >= 0) {
      cs_convection_diffusion_adjust_and_check_bounds_scalar
        (ctx,
         var_name,
         eqp,
         true, /* face_gradient */
         ircflb,
         m,
         fvq,
         pvar,
         grad,
         df_limiter,
         bounds);
    }
  }

  /* Compute cell gradient used in slope test */
  if (isstpp == 0) {
    CS_MALLOC_HD(gradst, n_cells_ext, cs_rreal_3_t, cs_alloc_mode);

    cs_slope_test_gradient(f_id,
                           ctx,
                           (const cs_rreal_3_t *)grad,
                           gradst,
                           pvar,
                           bc_coeffs->val_f, // precomputed
                           i_massflux);
  }

  /* Contribution from interior faces
     ================================ */

  short *i_upwind = nullptr;
  if (eqp.verbosity >= 2 && pure_upwind == false) {
    CS_MALLOC_HD(i_upwind, n_i_faces, short, cs_alloc_mode);
    ctx.parallel_for(n_i_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
      i_upwind[face_id] = 0;
    });
    ctx.wait();
  }

  /* Pure upwind flux
     ---------------- */

  if (pure_upwind) {

    // Named lambda function may be used in different loop types

    auto i_pure_upwind_cd = [=] CS_F_HOST_DEVICE (cs_lnum_t  face_idx) {

      cs_lnum_t face_id = face_idx;
      if (assemble == false) {
        if (i_face_ids != nullptr)
          face_id = i_face_ids[face_idx];
      }

      cs_lnum_t c_id0 = i_face_cells[face_id][0];
      cs_lnum_t c_id1 = i_face_cells[face_id][1];

      cs_real_t cpi = 1.0, cpj = 1.0;
      if (is_thermal) {
        cpi = xcpp[c_id0];
        cpj = xcpp[c_id1];
      }

      cs_real_t pi = pvar[c_id0], pj = pvar[c_id1];

      cs_real_t pip, pjp;

      /* Reconstruction only if ircflp = 1 */
      if (ircflp == 1) {
        cs_rreal_t bldfrp = 1.;
        if (df_limiter != nullptr)  /* Local limiter of the reconstruction */
          bldfrp = cs::max(cs::min(df_limiter[c_id0], df_limiter[c_id1]),
                           0.);

        _i_fg_reconstruct_ip_jp(c_id0, c_id1, bldfrp,
                                diipf[face_id], djjpf[face_id],
                                grad, bounds,
                                pi, pj,
                                pip, pjp);
      }
      else {
        pip = pi; pjp = pj;
      }

      // Convective flux

      cs_real_t _i_massflux = i_massflux[face_id];

      // signbit true if negative
      cs_real_t flui = (signbit(_i_massflux)) ? 0. : _i_massflux;
      cs_real_t fluj = (signbit(_i_massflux)) ? _i_massflux : 0.;

      cs_real_t conv_flux = thetap*(flui*pi + fluj*pj);
      cs_real_t mass_acc_flux = imasac*_i_massflux;

      // Diffusive flux

      cs_real_t diff_flux = thetap*i_visc[face_id]*(pip - pjp);

      /* Store and/or assemble fluxes */

      if (store_flux) {
        i_flux[face_idx][0] += cpi*conv_flux + diff_flux;
        i_flux[face_idx][1] += cpj*conv_flux + diff_flux;
      }
      if (assemble) {
        cs_real_t fluxi =   cpi*(conv_flux - mass_acc_flux*pi)
                          + diff_flux;
        cs_real_t fluxj =   cpj*(conv_flux - mass_acc_flux*pj)
                          + diff_flux;
        if (c_id0 < n_cells)
          cs_dispatch_sum(&rhs[c_id0], -fluxi, i_sum_type);
        if (c_id1 < n_cells)
          cs_dispatch_sum(&rhs[c_id1],  fluxj, i_sum_type);
      }

    };  // i_pure_upwind_cd

    /* Parallel loop over interior faces
       --------------------------------- */

    if (assemble)
      ctx.parallel_for_i_faces(m, i_pure_upwind_cd);
    else
      ctx.parallel_for(n_i_face_ids, i_pure_upwind_cd);

  }

  /* Centered or Legacy SOLU flux
     ---------------------------- */

  else {

    /* The following cases are handled here:
     * - 0: slope test activated
     * - 1: slope test deactivated
     * - 2: continuous limiter ensuring boundedness (beta limiter) */

    cs_assert(isstpp >= 0 && isstpp < 3);
    cs_assert(ischcp == 0 || ischcp == 1);

    auto i_blended_cd = [=] CS_F_HOST_DEVICE (cs_lnum_t  face_idx) {

      cs_lnum_t face_id = face_idx;
      if (assemble == false) {
        if (i_face_ids != nullptr)
          face_id = i_face_ids[face_idx];
      }

      cs_lnum_t c_id0 = i_face_cells[face_id][0];
      cs_lnum_t c_id1 = i_face_cells[face_id][1];

      cs_real_t beta = blencp;
      cs_real_t cpi = 1.0, cpj = 1.0;
      if (is_thermal) {
        cpi = xcpp[c_id0];
        cpj = xcpp[c_id1];
      }

      cs_real_t pi = pvar[c_id0], pj = pvar[c_id1];

      cs_real_t pif, pjf;
      cs_real_t pip, pjp;

      /* Reconstruction only if ircflp = 1 */
      if (ircflp == 1) {
        cs_rreal_t bldfrp = 1.;
        if (df_limiter != nullptr)  /* Local limiter of the reconstruction */
          bldfrp = cs::max(cs::min(df_limiter[c_id0], df_limiter[c_id1]),
                           0.);

        _i_fg_reconstruct_ip_jp(c_id0, c_id1, bldfrp,
                                diipf[face_id], djjpf[face_id],
                                grad, bounds,
                                pi, pj,
                                pip, pjp);
      }

      /* Case with no reconstruction */
      else {
        pip = pi;
        pjp = pj;
      }

      if (ischcp == 1) { // Centered
        const cs_real_t w_f = weight[face_id];
        pif = w_f*pip + (1.- w_f)*pjp;
        pjf = pif;
      }
      else { // (ischcp == 0), Legacy SOLU
        pif = pi + cs_math_3_distance_dot_product(cell_cen[c_id0],
                                                  i_face_cog[face_id],
                                                  grad[c_id0]);
        pjf = pj + cs_math_3_distance_dot_product(cell_cen[c_id1],
                                                  i_face_cog[face_id],
                                                  grad[c_id1]);
      }

      cs_real_t _i_massflux = i_massflux[face_id];

      /* Slope test if active
         -------------------- */

      if (isstpp == 0) {
        cs_rreal_t testij, tesqck;

        cs_slope_test(pi,
                      pj,
                      i_dist[face_id],
                      i_face_u_normal[face_id],
                      grad[c_id0],
                      grad[c_id1],
                      gradst[c_id0],
                      gradst[c_id1],
                      _i_massflux,
                      &testij,
                      &tesqck);

        // Percentage of upwind.

        if (cs::min(tesqck, testij) <= 0.) { // tesqck <= 0 || testij <= 0
          cs_blend_f_val(blend_st, pi, &pif);
          cs_blend_f_val(blend_st, pj, &pjf);

          /// in parallel, face will be counted by one and only one rank
          if (i_upwind != nullptr && c_id0 < n_cells)
            i_upwind[face_id] = 1;

          if (v_slope_test != nullptr) {
            cs_real_t q_d_vol_ii
              =   cs::abs(_i_massflux)
                * cs_mq_cell_vol_inv(c_id0, c_disable_flag, cell_vol);
            cs_real_t q_d_vol_jj
              =   cs::abs(_i_massflux)
                * cs_mq_cell_vol_inv(c_id1, c_disable_flag, cell_vol);

            if (c_id0 < n_cells)
              cs_dispatch_sum(&v_slope_test[c_id0], q_d_vol_ii, i_sum_type);
            if (c_id1 < n_cells)
              cs_dispatch_sum(&v_slope_test[c_id1], q_d_vol_jj, i_sum_type);
          }
        }
      }

      else if (isstpp == 2) {  // Beta blending coefficeint
        beta = cs::max(cs::min(cv_limiter[c_id0], cv_limiter[c_id1]),
                       0.);
      }

      /* Blending
         -------- */

      pif = beta * pif + (1. - beta) * pi;
      pjf = beta * pjf + (1. - beta) * pj;

      /* Compute flux
         ------------ */

      // Convective flux

      // signbit true if negative
      cs_real_t flui = (signbit(_i_massflux)) ? 0. : _i_massflux;
      cs_real_t fluj = (signbit(_i_massflux)) ? _i_massflux : 0.;

      cs_real_t conv_flux = thetap*(flui*pif + fluj*pjf);
      cs_real_t mass_acc_flux = imasac*_i_massflux;

      // Diffusive flux

      cs_real_t diff_flux = thetap*i_visc[face_id]*(pip - pjp);

      /* Store and/or assemble fluxes */

      if (store_flux) {
        i_flux[face_idx][0] += cpi*conv_flux + diff_flux;
        i_flux[face_idx][1] += cpj*conv_flux + diff_flux;
      }
      if (assemble) {
        cs_real_t fluxi =   cpi*(conv_flux - mass_acc_flux*pi)
                          + diff_flux;
        cs_real_t fluxj =   cpj*(conv_flux - mass_acc_flux*pj)
                          + diff_flux;
        if (c_id0 < n_cells)
          cs_dispatch_sum(&rhs[c_id0], -fluxi, i_sum_type);
        if (c_id1 < n_cells)
          cs_dispatch_sum(&rhs[c_id1],  fluxj, i_sum_type);
      }

    };  // i_blended_cd

    /* Parallel loop over interior faces
       --------------------------------- */

    if (assemble)
      ctx.parallel_for_i_faces(m, i_blended_cd);
    else
      ctx.parallel_for(n_i_face_ids, i_blended_cd);

  }

  /* Log upwind info
     --------------- */

  if (eqp.verbosity >= 2) {
    cs_gnum_t n_upwind = 0;
    if (i_upwind != nullptr) {
      n_upwind = cs::algorithm::count_reduce_sum(ctx, n_i_faces, i_upwind);
      cs_parall_counter(&n_upwind, 1);

      CS_FREE(i_upwind);
    }
    else if (pure_upwind)
      n_upwind = m->n_g_i_faces;

    bft_printf(_(" %s: %llu Faces with upwind on %llu interior faces\n"),
               var_name, (unsigned long long)n_upwind,
               (unsigned long long)m->n_g_i_c_faces);
  }

  /* Contribution from boundary faces
     ================================ */

  // TODO: distinguish val_f_diff, flux_diff and val_f_conv, flux_conv
  const cs_real_t *val_f_g = bc_coeffs->val_f;
  const cs_real_t *flux_d = bc_coeffs->flux_diff;

  /* Boundary convective flux are all computed with an upwind scheme */
  if (icvfli == nullptr || is_thermal) {

    // Named lambda function may be used in different loop types

    auto b_pure_upwind_cd = [=] CS_F_HOST_DEVICE (cs_lnum_t  face_idx) {

      cs_lnum_t face_id = face_idx;
      if (assemble == false) {
        if (b_face_ids != nullptr)
          face_id = b_face_ids[face_idx];
      }

      cs_lnum_t c_id = b_face_cells[face_id];

      cs_real_t cpi = 1.;
      if (is_thermal)
        cpi = xcpp[c_id];

      cs_real_t pi = pvar[c_id];

      // Diffusive flux

      cs_real_t diff_flux = thetap * b_visc[face_id] * flux_d[face_id];

      // Convective flux elements

      auto _b_massflux = b_massflux[face_id];

      /* Store and/or assemble fluxes. */

      if (store_flux) {
        cs_real_t conv_flux = 0;
        _b_upwind_flux(thetap,
                       0, // imasac,
                       bc_type[face_id],
                       pi,
                       val_f_g[face_id],
                       _b_massflux,
                       cpi,
                       conv_flux);

        b_flux[face_idx] += conv_flux + diff_flux;
      }

      if (assemble) {
        cs_real_t conv_flux = 0;
        _b_upwind_flux(thetap,
                       imasac,
                       bc_type[face_id],
                       pi,
                       val_f_g[face_id],
                       _b_massflux,
                       cpi,
                       conv_flux);

        cs_real_t fluxi = conv_flux + diff_flux;
        cs_dispatch_sum(&rhs[c_id], -fluxi, b_sum_type);
      }

    }; // b_pure_upwind_cd

    /* Parallel loop over boundary faces
       --------------------------------- */

    if (assemble)
      ctx.parallel_for_b_faces(m, b_pure_upwind_cd);
    else
      ctx.parallel_for(n_b_face_ids, b_pure_upwind_cd);

  }

  /* Boundary convective flux is imposed at some faces
     (tagged in icvfli array) */

  else { // icvfli != nullptr && is_thermal == false

    /* Retrieve the value of the convective flux to be imposed */
    const cs_real_t *coface = nullptr, *cofbce = nullptr;

    if (f != nullptr) {
      if (f->bc_coeffs != nullptr) {
        coface = f->bc_coeffs->ac;
        cofbce = f->bc_coeffs->bc;
      }
    }
    if (coface == nullptr && m->n_b_faces > 0)
      bft_error(__FILE__, __LINE__, 0,
                _("%s: icvfli only usable with a field\n"
                  "with bc_coeffs ac and bc values."), __func__);

    // Named lambda function may be used in different loop types

    auto b_imposed_cv_cd = [=] CS_F_HOST_DEVICE (cs_lnum_t  face_idx) {

      cs_lnum_t face_id = face_idx;
      if (assemble == false) {
        if (b_face_ids != nullptr)
          face_id = b_face_ids[face_idx];
      }

      cs_lnum_t c_id = b_face_cells[face_id];

      cs_real_t pi = pvar[c_id];
      cs_real_t pip;

      if (ircflb == 1) {
        cs_rreal_t bldfrp = (cs_rreal_t)ircflb;
        /* Local limitation of the reconstruction */
        if (df_limiter != nullptr && ircflb > 0)
          bldfrp = cs::max(df_limiter[c_id], 0.);

        _b_cg_reconstruct_ip(c_id,
                             bldfrp,
                             diipb[face_id],
                             grad,
                             bounds,
                             pi,
                             pip);
      }
      else
        pip = pi;

      // Diffusive flux

      cs_real_t diff_flux = thetap * b_visc[face_id] * flux_d[face_id];

      // Convective flux elements

      auto _b_massflux = b_massflux[face_id];

      /* Store and/or assemble fluxes. */

      if (store_flux) {
        cs_real_t conv_flux = 0;
        _b_imposed_conv_flux(thetap,
                             0, // imasac,
                             inc,
                             bc_type[face_id],
                             icvfli[face_id],
                             pi,
                             pip,
                             coface[face_id],
                             cofbce[face_id],
                             _b_massflux,
                             1., /* xcpp */
                             val_f_g[face_id],
                             conv_flux);

        b_flux[face_idx] += conv_flux + diff_flux;
      }

      if (assemble) {
        cs_real_t conv_flux = 0;
        _b_imposed_conv_flux(thetap,
                             imasac,
                             inc,
                             bc_type[face_id],
                             icvfli[face_id],
                             pi,
                             pip,
                             coface[face_id],
                             cofbce[face_id],
                             _b_massflux,
                             1., /* xcpp */
                             val_f_g[face_id],
                             conv_flux);

        cs_real_t fluxi = conv_flux + diff_flux;

        cs_dispatch_sum(&rhs[c_id], -fluxi, b_sum_type);
      }

    }; // b_imposed_cv_cd

    /* Parallel loop over boundary faces
       --------------------------------- */

    if (assemble)
      ctx.parallel_for_b_faces(m, b_imposed_cv_cd);
    else
      ctx.parallel_for(n_b_face_ids, b_imposed_cv_cd);

  }

  ctx.wait();

  /* Free memory */
  CS_FREE(bounds);
  CS_FREE(grad);
  CS_FREE(gradst);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add the explicit part of the diffusion terms of a
 * standard equation of a scalar field \f$ \varia \f$.
 *
 * Warning:
 * - \f$ Rhs \f$ has already been initialized before call !
 * - mind the minus sign
 *
 * Please refer to the
 * <a href="../../theory.pdf#cs_balance"><b>cs_balance</b></a> section of the
 * theory guide for more information.
 *
 * \tparam assemble    assemble values to right-hand side
 * \tparam store_flux  store computed fluxes
 *
 * \param[in]     f             pointer to field
 * \param[in]     eqp           equation parameters
 * \param[in]     inc           indicator
 *                               - 0 when solving an increment
 *                               - 1 otherwise
 * \param[in]     n_i_face_ids  number of interior faces (assemble == false)
 * \param[in]     n_b_face_ids  number of boundary faces (assemble == false)
 * \param[in]     i_face_ids    interior face ids (assemble == false)
 * \param[in]     b_face_ids    boundary face ids (assemble == false)
 * \param[in]     pvar          solved variable
 * \param[in]     bc_coeffs     boundary condition structure for the variable
 * \param[in]     i_visc        \f$ \mu_\fij \dfrac{S_\fij}{\ipf \jpf} \f$
 *                               at interior faces for the r.h.s.
 * \param[in]     b_visc        \f$ \mu_\fib \dfrac{S_\fib}{\ipf \centf} \f$
 *                               at border faces for the r.h.s.
 * \param[in]     c_weight      weight for gradient reconstruction
 * \param[in,out] rhs           right hand side \f$ \vect{Rhs} \f$
 * \param[in,out] i_flux        interior flux (or nullptr)
 * \param[in,out] b_flux        boundary flux (or nullptr)
 */
/*----------------------------------------------------------------------------*/

template <bool assemble, bool store_flux>
static void
_diffusion_scalar
  (const cs_field_t           *f,
   const cs_equation_param_t  &eqp,
   int                         inc,
   cs_lnum_t                   n_i_face_ids,
   cs_lnum_t                   n_b_face_ids,
   const cs_lnum_t            *i_face_ids,
   const cs_lnum_t            *b_face_ids,
   const cs_real_t            *restrict pvar,
   cs_field_bc_coeffs_t       *bc_coeffs,
   const cs_real_t             i_visc[],
   const cs_real_t             b_visc[],
   const cs_real_t            *c_weight,
   cs_real_t         *restrict rhs,
   cs_real_2_t       *restrict i_flux,
   cs_real_t         *restrict b_flux)
{
  const int ircflp = eqp.ircflu;
  const int ircflb = (ircflp > 0) ? eqp.b_diff_flux_rc : 0;
  const double thetap = eqp.theta;

  const cs_mesh_t  *m = cs_glob_mesh;
  const cs_mesh_quantities_t  *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;

  const cs_lnum_2_t *restrict i_face_cells = m->i_face_cells;
  const cs_lnum_t *restrict b_face_cells = m->b_face_cells;
  const cs_rreal_3_t *restrict diipf = fvq->diipf;
  const cs_rreal_3_t *restrict djjpf = fvq->djjpf;

  /* Parallel or device dispatch */
  cs_dispatch_context ctx;
  cs_dispatch_sum_type_t i_sum_type = ctx.get_parallel_for_i_faces_sum_type(m);
  cs_dispatch_sum_type_t b_sum_type = ctx.get_parallel_for_b_faces_sum_type(m);

  if (assemble == false) {
    i_sum_type = CS_DISPATCH_SUM_SIMPLE;
    b_sum_type = CS_DISPATCH_SUM_SIMPLE;
  }

  /* Local variables */

  char var_name[64];

  cs_rreal_3_t *grad = nullptr;
  cs_real_2_t *bounds = nullptr;

  cs_real_t *df_limiter = nullptr;

  /* Limiters */

  if (f != nullptr) {
    int df_limiter_id = eqp.diffusion_limiter_id;
    if (df_limiter_id > -1)
      df_limiter = cs_field_by_id(df_limiter_id)->val;

    snprintf(var_name, 63, "%s", f->name);
  }
  else {
    strncpy(var_name, "[scalar diffusion]", 63);
  }
  var_name[63] = '\0';

  /* Compute the gradient of the variable */

  if (ircflp == 1) {

    /* Allocate work arrays */

    CS_MALLOC_HD(grad, n_cells_ext, cs_rreal_3_t, cs_alloc_mode);

    const cs_real_t rc_clip_factor
      = (eqp.ircflu != 0) ? eqp.rc_clip_factor : -1;
    if (rc_clip_factor >= 0)
      CS_MALLOC_HD(bounds, n_cells_ext, cs_real_2_t, cs_alloc_mode);

    /* Reconstruction gradient */

    cs_halo_type_t halo_type = CS_HALO_STANDARD;
    cs_gradient_type_t gradient_type = CS_GRADIENT_GREEN_ITER;

    cs_gradient_type_by_imrgra(eqp.d_gradient_r,
                               &gradient_type,
                               &halo_type);

    cs_gradient_scalar_synced_input(var_name,
                                    gradient_type,
                                    halo_type,
                                    inc,
                                    eqp.nswrgr,
                                    0,       // hyd_p_flag
                                    1,       // w_stride
                                    eqp.verbosity,
                                    (cs_gradient_limit_t)(eqp.d_imligr),
                                    eqp.epsrgr,
                                    eqp.d_climgr,
                                    nullptr, // f_ext exterior force
                                    bc_coeffs,
                                    pvar,
                                    c_weight,
                                    grad,
                                    bounds);

    /* Adjust bounds if reconstruction clip factor is >= 0 and != 1. */
    if (rc_clip_factor >= 0) {
      cs_convection_diffusion_adjust_and_check_bounds_scalar
        (ctx,
         var_name,
         eqp,
         true, /* face_gradient */
         ircflb,
         m,
         fvq,
         pvar,
         grad,
         df_limiter,
         bounds);
    }
  }

  /* Contribution from interior faces
     ================================ */

  // Named lambda function may be used in different loop types

  auto i_2_point_diffusion = [=] CS_F_HOST_DEVICE (cs_lnum_t  face_idx) {

    cs_lnum_t face_id = face_idx;
    if (assemble == false) {
      if (i_face_ids != nullptr)
        face_id = i_face_ids[face_idx];
    }

    cs_lnum_t c_id0 = i_face_cells[face_id][0];
    cs_lnum_t c_id1 = i_face_cells[face_id][1];

    cs_real_t pi = pvar[c_id0], pj = pvar[c_id1];

    cs_real_t pip, pjp;

    /* Reconstruction only if ircflp = 1 */
    if (ircflp == 1) {
      cs_rreal_t bldfrp = 1.;
      if (df_limiter != nullptr)  /* Local limiter of the reconstruction */
        bldfrp = cs::max(cs::min(df_limiter[c_id0], df_limiter[c_id1]),
                         0.);

      _i_fg_reconstruct_ip_jp(c_id0, c_id1, bldfrp,
                              diipf[face_id], djjpf[face_id],
                              grad, bounds,
                              pi, pj,
                              pip, pjp);
    }
    else {
      pip = pi; pjp = pj;
    }

    // Diffusive flux

    cs_real_t diff_flux = thetap*i_visc[face_id]*(pip - pjp);

    /* Store and/or assemble fluxes */

    if (store_flux) {
      i_flux[face_idx][0] += diff_flux;
      i_flux[face_idx][1] += diff_flux;
    }
    if (assemble) {
      if (c_id0 < n_cells)
        cs_dispatch_sum(&rhs[c_id0], -diff_flux, i_sum_type);
      if (c_id1 < n_cells)
        cs_dispatch_sum(&rhs[c_id1],  diff_flux, i_sum_type);
    }

  };  // i_2_point_diffusion

  /* Parallel loop over interior faces
     --------------------------------- */

  if (assemble)
    ctx.parallel_for_i_faces(m, i_2_point_diffusion);
  else
    ctx.parallel_for(n_i_face_ids, i_2_point_diffusion);

  /* Contribution from boundary faces
     ================================ */

  const cs_real_t *flux_d = bc_coeffs->flux_diff;

  // Named lambda function may be used in different loop types

  auto b_2_point_diffusion = [=] CS_F_HOST_DEVICE (cs_lnum_t  face_idx) {

    cs_lnum_t face_id = face_idx;
    if (assemble == false) {
      if (b_face_ids != nullptr)
        face_id = b_face_ids[face_idx];
    }

    cs_lnum_t c_id = b_face_cells[face_id];

    // Diffusive flux

    cs_real_t diff_flux = thetap * b_visc[face_id] * flux_d[face_id];

    /* Store and/or assemble fluxes. */

    if (store_flux) {
      b_flux[face_idx] += diff_flux;
    }

    if (assemble) {
      cs_dispatch_sum(&rhs[c_id], -diff_flux, b_sum_type);
    }

  }; // b_2_point_diffusion

  /* Parallel loop over boundary faces
     --------------------------------- */

  if (assemble)
    ctx.parallel_for_b_faces(m, b_2_point_diffusion);
  else
    ctx.parallel_for(n_b_face_ids, b_2_point_diffusion);

  ctx.wait();

  /* Free memory */
  CS_FREE(bounds);
  CS_FREE(grad);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Update face flux with convection contribution of a standard transport
 * equation of a scalar field \f$ \varia \f$.
 *
 * <a name="_convection_scalar"></a>
 *
 * \f[
 * C_\ij = \dot{m}_\ij \left( \varia_\fij - \varia_\celli \right)
 * \f]
 *
 * \param[in]     f_id          pointer to field, or nullptr
 * \param[in]     eqp           equation parameters
 * \param[in]     inc           indicator
 *                               - 0 when solving an increment
 *                               - 1 otherwise
 * \param[in]     imasac        take mass accumulation into account?
 * \param[in]     n_i_face_ids  number of interior faces (assemble == false)
 * \param[in]     n_b_face_ids  number of boundary faces (assemble == false)
 * \param[in]     i_face_ids    interior face ids (assemble == false)
 * \param[in]     b_face_ids    boundary face ids (assemble == false)
 * \param[in]     pvar          solved variable (current time step)
 * \param[in]     pvara         solved variable (previous time step)
 * \param[in]     icvfli        boundary face indicator array of convection flux
 *                               - 0 upwind scheme (true at all faces if null)
 *                               - 1 imposed flux
 * \param[in]     bc_coeffs     boundary condition structure for the variable
 * \param[in]     val_f         boundary face value for gradient
 * \param[in]     i_massflux    mass flux at interior faces
 * \param[in]     b_massflux    mass flux at boundary faces
 * \param[in,out] i_conv_flux   scalar convection flux at interior faces
 * \param[in,out] b_conv_flux   scalar convection flux at boundary faces
 */
/*----------------------------------------------------------------------------*/

template <bool is_thermal, bool assemble, bool store_flux>
static void
_convection_scalar
  (const cs_field_t           *f,
   const cs_equation_param_t  &eqp,
   int                         inc,
   int                         imasac,
   cs_lnum_t                   n_i_face_ids,
   cs_lnum_t                   n_b_face_ids,
   const cs_lnum_t            *i_face_ids,
   const cs_lnum_t            *b_face_ids,
   const cs_real_t            *restrict pvar,
   const int                   icvfli[],
   cs_field_bc_coeffs_t       *bc_coeffs,
   const cs_real_t             i_massflux[],
   const cs_real_t             b_massflux[],
   const cs_real_t             xcpp[],
   cs_real_t         *restrict rhs,
   cs_real_2_t       *restrict i_flux,
   cs_real_t         *restrict b_flux)
{
  const int ircflp = eqp.ircflu;
  const int ircflb = (ircflp > 0  && icvfli != nullptr && is_thermal == false) ?
    eqp.b_diff_flux_rc : 0;
  const int ischcp = eqp.ischcv;
  const int isstpp = eqp.isstpc;
  const int iwarnp = eqp.verbosity;
  cs_nvd_type_t limiter_choice = CS_NVD_N_TYPES;
  const double blencp = eqp.blencv;
  const double blend_st = eqp.blend_st;
  const double thetap = eqp.theta;

  const cs_mesh_t  *m = cs_glob_mesh;
  cs_mesh_quantities_t  *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;
  const cs_lnum_t n_i_faces = m->n_i_faces;

  const cs_lnum_2_t *restrict i_face_cells = m->i_face_cells;
  const cs_lnum_t *restrict b_face_cells = m->b_face_cells;
  const cs_real_t *restrict weight = fvq->weight;
  const cs_real_t *restrict i_dist = fvq->i_dist;
  const cs_real_t *restrict cell_vol = fvq->cell_vol;
  const cs_real_3_t *restrict cell_cen = fvq->cell_cen;
  const cs_nreal_3_t *restrict i_face_u_normal = fvq->i_face_u_normal;
  const cs_real_3_t *restrict i_face_cog = fvq->i_face_cog;
  const cs_rreal_3_t *restrict diipf = fvq->diipf;
  const cs_rreal_3_t *restrict djjpf = fvq->djjpf;
  const cs_rreal_3_t *restrict diipb = fvq->diipb;

  const int *bc_type = cs_glob_bc_type;
  const int *restrict c_disable_flag = (fvq->has_disable_flag) ?
    fvq->c_disable_flag : nullptr;

  /* Parallel or device dispatch */
  cs_dispatch_context ctx;
  cs_dispatch_sum_type_t i_sum_type = ctx.get_parallel_for_i_faces_sum_type(m);
  cs_dispatch_sum_type_t b_sum_type = ctx.get_parallel_for_b_faces_sum_type(m);

  if (assemble == false) {
    i_sum_type = CS_DISPATCH_SUM_SIMPLE;
    b_sum_type = CS_DISPATCH_SUM_SIMPLE;
  }

  /* Local variables */

  char var_name[64];
  const int f_id = (f != nullptr) ? f->id : -1;

  bool pure_upwind = (blencp > 0.) ? false : true;

  cs_rreal_3_t *grad = nullptr;
  cs_rreal_3_t *gradup = nullptr;
  cs_rreal_3_t *gradst = nullptr;
  cs_real_2_t *bounds = nullptr;

  cs_real_t *local_min = nullptr;
  cs_real_t *local_max = nullptr;
  cs_real_t *courant = nullptr;

  cs_real_t *cv_limiter = nullptr;

  const int key_lim_choice = cs_field_key_id("limiter_choice");

  cs_real_t  *v_slope_test = (assemble) ?
    cs_get_v_slope_test(f_id,  eqp) :nullptr;

  int w_stride = 1;

  /* Initialization */

  /* Allocate work arrays */

  CS_MALLOC_HD(grad, n_cells_ext, cs_rreal_3_t, cs_alloc_mode);

  const cs_real_t rc_clip_factor
    = (eqp.ircflu != 0) ? eqp.rc_clip_factor : -1;
  if (rc_clip_factor >= 0)
    CS_MALLOC_HD(bounds, n_cells_ext, cs_real_2_t, cs_alloc_mode);

  /* Choose gradient type */

  cs_halo_type_t halo_type = CS_HALO_STANDARD;
  cs_gradient_type_t gradient_type = CS_GRADIENT_GREEN_ITER;

  cs_gradient_type_by_imrgra(eqp.d_gradient_r,
                             &gradient_type,
                             &halo_type);

  /* Limiters */

  if (f != nullptr) {

    /* NVD/TVD limiters */
    if (ischcp == 4) {
      limiter_choice = (cs_nvd_type_t)(f->get_key_int(key_lim_choice));
      CS_MALLOC_HD(local_max, n_cells_ext, cs_real_t, cs_alloc_mode);
      CS_MALLOC_HD(local_min, n_cells_ext, cs_real_t, cs_alloc_mode);
      // FIXME replace this with bounds such as those computed with gradients.
      cs_field_local_extrema_scalar(f_id,
                                    halo_type,
                                    local_max,
                                    local_min);
      if (is_thermal) {
        assert(limiter_choice < CS_NVD_VOF_HRIC); /* VOF scheme forbidden here */
      }
      else if (limiter_choice >= CS_NVD_VOF_HRIC) {
        CS_MALLOC_HD(courant, n_cells_ext, cs_real_t, cs_alloc_mode);
        cs_cell_courant_number(f, ctx, courant);
      }
    }

    int cv_limiter_id = eqp.convection_limiter_id;
    if (cv_limiter_id > -1)
      cv_limiter = cs_field_by_id(cv_limiter_id)->val;

    snprintf(var_name, 63, "%s", f->name);
  }
  else if (isstpp > 1) {
    bft_error(__FILE__, __LINE__, 0,
              _("invalid value of isstpp for a work array"));
  }
  else {
    strncpy(var_name, "[scalar convection-diffusion]", 63);
  }
  var_name[63] = '\0';

  if (iwarnp >= 2) {
    if (ischcp == 1) {
      bft_printf(
        _(" %s: Convection in centered blending with %f percent of upwind\n"),
        var_name, (1.-blencp)*100.);
    }
    else {
      bft_printf(
        _(" %s: Convection in 2nd order blending with %f percent of upwind\n"),
        var_name, (1.-blencp)*100.);
    }
  }

  bool is_ischcp
    = (   (is_thermal && ischcp == 0)
       || (is_thermal == false && (ischcp == 0 || ischcp == 3 || ischcp == 4)));

  bool gradient_reco
    = (pure_upwind == false && (ircflp == 1 || isstpp == 0 || is_ischcp));

  /* Compute the balance with reconstruction */

  /* Compute the gradient of the variable */

  /* The gradient (grad) is used in the flux reconstruction and the slope test.
     Thus we must compute it:
         - when the convection scheme is the legacy SOLU,
         - when we are not in pure upwind and we reconstruct the fluxes,
         - when we are not in pure upwind and have not shunted the slope test,
         - when we use NVD / TVD schemes.
  */

  if (gradient_reco) {

    cs_gradient_scalar_synced_input(var_name,
                                    gradient_type,
                                    halo_type,
                                    inc,
                                    eqp.nswrgr,
                                    0, /* hyd_p_flag */
                                    w_stride,
                                    eqp.verbosity,
                                    (cs_gradient_limit_t)(eqp.d_imligr),
                                    eqp.epsrgr,
                                    eqp.d_climgr,
                                    nullptr, /* f_ext exterior force */
                                    bc_coeffs,
                                    pvar,
                                    nullptr, /* c_weight, unweighted gradient */
                                    grad,
                                    bounds);

    /* Adjust bounds if reconstruction clip factor is >= 0 and != 1. */
    if (rc_clip_factor >= 0) {
      cs_convection_diffusion_adjust_and_check_bounds_scalar
        (ctx,
         var_name,
         eqp,
         true, /* face_gradient */
         ircflb,
         m,
         fvq,
         pvar,
         grad,
         nullptr,
         bounds);
    }

  }
  else {
    ctx.parallel_for(n_cells_ext, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
      grad[cell_id][0] = 0.;
      grad[cell_id][1] = 0.;
      grad[cell_id][2] = 0.;
    });
    ctx.wait();
  }

  /* Compute gradients used in convection schemes */

  if (pure_upwind == false) {

    /* Compute cell gradient used in slope test */
    if (isstpp == 0) {

      CS_MALLOC_HD(gradst, n_cells_ext, cs_rreal_3_t, cs_alloc_mode);

      /* Precomputed boundary face value */
      const cs_real_t *val_f = bc_coeffs->val_f;

      cs_slope_test_gradient(f_id,
                             ctx,
                             (const cs_rreal_3_t *)grad,
                             gradst,
                             pvar,
                             val_f,
                             i_massflux);

    }

    /* Pure SOLU scheme */
    if (ischcp == 2 || (is_thermal && ischcp == 4)) {

      CS_MALLOC_HD(gradup, n_cells_ext, cs_rreal_3_t, cs_alloc_mode);

      cs_upwind_gradient(ctx,
                         inc,
                         halo_type,
                         bc_coeffs,
                         i_massflux,
                         b_massflux,
                         pvar,
                         gradup);

    }

  }

  /*======================================================================
    Contribution from interior faces
    ======================================================================*/

  short *i_upwind = nullptr;
  if (eqp.verbosity >= 2 && pure_upwind == false) {
    CS_MALLOC_HD(i_upwind, n_i_faces, short, cs_alloc_mode);
    ctx.parallel_for(n_i_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
      i_upwind[face_id] = 0;
    });
    ctx.wait();
  }

  /* Pure upwind flux
    ================= */

  if (pure_upwind) {

    // Named lambda function may be used in different loop types

    auto i_pure_upwind_conv = [=] CS_F_HOST_DEVICE (cs_lnum_t  face_idx) {

      cs_lnum_t face_id = face_idx;
      if (assemble == false) {
        if (i_face_ids != nullptr)
          face_id = i_face_ids[face_idx];
      }

      cs_lnum_t c_id0 = i_face_cells[face_id][0];
      cs_lnum_t c_id1 = i_face_cells[face_id][1];

      cs_real_t cpi = 1.0, cpj = 1.0;
      if (is_thermal) {
        cpi = xcpp[c_id0];
        cpj = xcpp[c_id1];
      }

      cs_real_t pi = pvar[c_id0], pj = pvar[c_id1];

      // Convective flux

      cs_real_t _i_massflux = i_massflux[face_id];

      // signbit true if negative
      cs_real_t flui = (signbit(_i_massflux)) ? 0. : _i_massflux;
      cs_real_t fluj = (signbit(_i_massflux)) ? _i_massflux : 0.;

      cs_real_t conv_flux = thetap*(flui*pi + fluj*pj);

      /* Store and/or assemble fluxes */

      if (store_flux) {
        i_flux[face_idx][0] += cpi*conv_flux;
        i_flux[face_idx][1] += cpj*conv_flux;
      }
      if (assemble) {
        cs_real_t mass_acc_flux = imasac*_i_massflux;
        cs_real_t fluxi = cpi*(conv_flux - mass_acc_flux*pi);
        cs_real_t fluxj = cpj*(conv_flux - mass_acc_flux*pj);
        if (c_id0 < n_cells)
          cs_dispatch_sum(&rhs[c_id0], -fluxi, i_sum_type);
        if (c_id1 < n_cells)
          cs_dispatch_sum(&rhs[c_id1],  fluxj, i_sum_type);
      }

    }; // i_pure_upwind_conv

    /* Parallel loop over interior faces
       --------------------------------- */

    if (assemble)
      ctx.parallel_for_i_faces(m, i_pure_upwind_conv);
    else
      ctx.parallel_for(n_i_face_ids, i_pure_upwind_conv);

  } /* End pure upwind */

  /* Flux with TVD/NVD scheme
     ======================== */

  else if (ischcp == 4) {

    if (ischcp < 0 || ischcp > 4) {
      bft_error(__FILE__, __LINE__, 0,
                _("invalid value of ischcv"));
    }

    // Named lambda function may be used in different loop types

    auto i_tvd_nvd_conv = [=] CS_F_HOST_DEVICE (cs_lnum_t  face_idx) {

      cs_lnum_t face_id = face_idx;
      if (assemble == false) {
        if (i_face_ids != nullptr)
          face_id = i_face_ids[face_idx];
      }

      cs_lnum_t c_id0 = i_face_cells[face_id][0];
      cs_lnum_t c_id1 = i_face_cells[face_id][1];

      cs_real_t cpi = 1.0, cpj = 1.0;
      if (is_thermal) {
        cpi = xcpp[c_id0];
        cpj = xcpp[c_id1];
      }

      cs_real_t beta = blencp;
      cs_real_t pif = 0, pjf = 0;

      /* Beta blending coefficient ensuring positivity of the scalar */
      if (isstpp == 2) {
        beta = cs::max(cs::min(cv_limiter[c_id0], cv_limiter[c_id1]),
                       0.);
      }

      /* NVD/TVD family of high accuracy schemes */

      cs_lnum_t ic, id;

      /* Determine central and downwind sides w.r.t. current face */
      if (i_massflux[face_id] >= 0.) {
        ic = c_id0;
        id = c_id1;
      }
      else {
        ic = c_id1;
        id = c_id0;
      }

      cs_real_t courant_c = -1.;
      if (courant != nullptr && is_thermal == false)
        courant_c = courant[ic];

      cs_i_cd_unsteady_nvd(limiter_choice,
                           beta,
                           cell_cen[ic],
                           cell_cen[id],
                           i_face_u_normal[face_id],
                           i_face_cog[face_id],
                           grad[ic],
                           pvar[ic],
                           pvar[id],
                           local_max[ic],
                           local_min[ic],
                           courant_c,
                           &pif,
                           &pjf);

      // Convective flux

      cs_real_t _i_massflux = i_massflux[face_id];

      // signbit true if negative
      cs_real_t flui = (signbit(_i_massflux)) ? 0. : _i_massflux;
      cs_real_t fluj = (signbit(_i_massflux)) ? _i_massflux : 0.;

      cs_real_t conv_flux = thetap*(flui*pif + fluj*pjf);

      /* Store and/or assemble fluxes */

      if (store_flux) {
        i_flux[face_idx][0] += cpi*conv_flux;
        i_flux[face_idx][1] += cpj*conv_flux;
      }
      if (assemble) {
        cs_real_t pi = pvar[c_id0], pj = pvar[c_id1];
        cs_real_t mass_acc_flux = imasac*_i_massflux;
        cs_real_t fluxi = cpi*(conv_flux - mass_acc_flux*pi);
        cs_real_t fluxj = cpj*(conv_flux - mass_acc_flux*pj);
        if (c_id0 < n_cells)
          cs_dispatch_sum(&rhs[c_id0], -fluxi, i_sum_type);
        if (c_id1 < n_cells)
          cs_dispatch_sum(&rhs[c_id1],  fluxj, i_sum_type);
      }

    }; // i_nst_or_beta_conv

    /* Parallel loop over interior faces
       --------------------------------- */

    if (assemble)
      ctx.parallel_for_i_faces(m, i_tvd_nvd_conv);
    else
      ctx.parallel_for(n_i_face_ids, i_tvd_nvd_conv);

  }

  /* Flux with no slope test or Min/Max Beta limiter
     =============================================== */

  else if (isstpp == 1 || isstpp == 2) {

    if (ischcp < 0 || ischcp > 3) {
      bft_error(__FILE__, __LINE__, 0,
                _("invalid value of ischcv"));
    }

    const cs_real_t *hybrid_blend = nullptr;
    if (CS_F_(hybrid_blend) != nullptr)
      hybrid_blend = CS_F_(hybrid_blend)->val;

    // Named lambda function may be used in different loop types

    auto i_nst_or_beta_conv = [=] CS_F_HOST_DEVICE (cs_lnum_t  face_idx) {

      cs_lnum_t face_id = face_idx;
      if (assemble == false) {
        if (i_face_ids != nullptr)
          face_id = i_face_ids[face_idx];
      }

      cs_lnum_t c_id0 = i_face_cells[face_id][0];
      cs_lnum_t c_id1 = i_face_cells[face_id][1];

      cs_real_t cpi = 1.0, cpj = 1.0;
      if (is_thermal) {
        cpi = xcpp[c_id0];
        cpj = xcpp[c_id1];
      }

      cs_real_t pi = pvar[c_id0], pj = pvar[c_id1];
      cs_real_t beta = blencp;

      cs_real_t pip, pjp;
      cs_real_t pif = 0, pjf = 0;

      /* Beta blending coefficient ensuring positivity of the scalar */
      if (isstpp == 2) {
        beta = cs::max(cs::min(cv_limiter[c_id0], cv_limiter[c_id1]),
                       0.);
      }

      if (ircflp == 1) {
        _i_fg_reconstruct_ip_jp(c_id0, c_id1, 1.0,
                                diipf[face_id], djjpf[face_id],
                                grad, bounds,
                                pi, pj,
                                pip, pjp);
      }
      else {
        pip = pvar[c_id0];
        pjp = pvar[c_id1];
      }

      if (ischcp == 1) {         // Centered
        const cs_real_t w_f = weight[face_id];
        pif = w_f*pip + (1.- w_f)*pjp;
        pjf = pif;
      }
      else if ((ischcp == 0)) {  // Legacy SOLU
        pif = pi + cs_math_3_distance_dot_product(cell_cen[c_id0],
                                                  i_face_cog[face_id],
                                                  grad[c_id0]);
        pjf = pj + cs_math_3_distance_dot_product(cell_cen[c_id1],
                                                  i_face_cog[face_id],
                                                  grad[c_id1]);
      }
      else if (ischcp == 2) {    // SOLU
        pif = pi + cs_math_3_distance_dot_product(cell_cen[c_id0],
                                                  i_face_cog[face_id],
                                                  gradup[c_id0]);
        pjf = pj + cs_math_3_distance_dot_product(cell_cen[c_id1],
                                                  i_face_cog[face_id],
                                                  gradup[c_id1]);
      }
      else {

        cs_assert(ischcp == 3);

        /* Centered */

        const cs_real_t w_f = weight[face_id];

        pif = w_f*pip + (1.-w_f)*pjp;
        pjf = pif;

        /* Legacy SOLU */
        cs_real_t pif_up, pjf_up;
        pif_up = pi + cs_math_3_distance_dot_product(cell_cen[c_id0],
                                                     i_face_cog[face_id],
                                                     grad[c_id0]);
        pjf_up = pj + cs_math_3_distance_dot_product(cell_cen[c_id1],
                                                     i_face_cog[face_id],
                                                     grad[c_id1]);

        cs_real_t hybrid_blend_interp
          = cs::min(hybrid_blend[c_id0], hybrid_blend[c_id1]);

        pif = hybrid_blend_interp*pif + (1. - hybrid_blend_interp)*pif_up;
        pjf = hybrid_blend_interp*pjf + (1. - hybrid_blend_interp)*pjf_up;

      }

      /* Blending
         -------- */

      pif = beta * pif + (1. - beta) * pvar[c_id0];
      pjf = beta * pjf + (1. - beta) * pvar[c_id1];

      // Convective flux

      cs_real_t _i_massflux = i_massflux[face_id];

      // signbit true if negative
      cs_real_t flui = (signbit(_i_massflux)) ? 0. : _i_massflux;
      cs_real_t fluj = (signbit(_i_massflux)) ? _i_massflux : 0.;

      cs_real_t conv_flux = thetap*(flui*pif + fluj*pjf);

      /* Store and/or assemble fluxes */

      if (store_flux) {
        i_flux[face_idx][0] += cpi*conv_flux;
        i_flux[face_idx][1] += cpj*conv_flux;
      }
      if (assemble) {
        cs_real_t mass_acc_flux = imasac*_i_massflux;
        cs_real_t fluxi = cpi*(conv_flux - mass_acc_flux*pi);
        cs_real_t fluxj = cpj*(conv_flux - mass_acc_flux*pj);
        if (c_id0 < n_cells)
          cs_dispatch_sum(&rhs[c_id0], -fluxi, i_sum_type);
        if (c_id1 < n_cells)
          cs_dispatch_sum(&rhs[c_id1],  fluxj, i_sum_type);
      }

    }; // i_nst_or_beta_conv

    /* Parallel loop over interior faces
       --------------------------------- */

    if (assemble)
      ctx.parallel_for_i_faces(m, i_nst_or_beta_conv);
    else
      ctx.parallel_for(n_i_face_ids, i_nst_or_beta_conv);

  }

  /* Flux with slope test
     ==================== */

  else { /* isstpp = 0 */

    if (ischcp < 0 || ischcp > 2) {
      bft_error(__FILE__, __LINE__, 0,
                _("invalid value of ischcv"));
    }

    auto i_st_conv = [=] CS_F_HOST_DEVICE (cs_lnum_t  face_idx) {

      cs_lnum_t face_id = face_idx;
      if (assemble == false) {
        if (i_face_ids != nullptr)
          face_id = i_face_ids[face_idx];
      }

      cs_lnum_t c_id0 = i_face_cells[face_id][0];
      cs_lnum_t c_id1 = i_face_cells[face_id][1];

      cs_real_t cpi = 1., cpj = 1.;
      if (is_thermal) {
        cpi = xcpp[c_id0];
        cpj = xcpp[c_id1];
      }

      bool upwind_switch = false;

      cs_real_t pi = pvar[c_id0], pj = pvar[c_id1];

      cs_real_t pif, pjf;
      cs_real_t pip, pjp;

      if (ircflp == 1) {
        _i_fg_reconstruct_ip_jp(c_id0, c_id1, 1.0,
                                diipf[face_id], djjpf[face_id],
                                grad, bounds,
                                pi, pj,
                                pip, pjp);
      }
      else {
        pip = pvar[c_id0];
        pjp = pvar[c_id1];
      }

      /* Slope test is needed with convection */
      cs_rreal_t testij, tesqck;

      cs_slope_test(pvar[c_id0],
                    pvar[c_id1],
                    i_dist[face_id],
                    i_face_u_normal[face_id],
                    grad[c_id0],
                    grad[c_id1],
                    gradst[c_id0],
                    gradst[c_id1],
                    i_massflux[face_id],
                    &testij,
                    &tesqck);

      if (ischcp == 0) {
        /* Legacy SOLU */

        pif = pi + cs_math_3_distance_dot_product(cell_cen[c_id0],
                                                  i_face_cog[face_id],
                                                  grad[c_id0]);
        pjf = pj + cs_math_3_distance_dot_product(cell_cen[c_id1],
                                                  i_face_cog[face_id],
                                                  grad[c_id1]);
      }
      else if (ischcp == 1) {
        /* Centered */
        const cs_real_t w_f = weight[face_id];

        pif = w_f*pip + (1.-w_f)*pjp;
        pjf = pif;
      }
      else {
        /* SOLU */

        pif = pi + cs_math_3_distance_dot_product(cell_cen[c_id0],
                                                  i_face_cog[face_id],
                                                  gradup[c_id0]);
        pjf = pj + cs_math_3_distance_dot_product(cell_cen[c_id1],
                                                  i_face_cog[face_id],
                                                  gradup[c_id1]);
      }

      /* Slope test: percentage of upwind
         -------------------------------- */

      if (cs::min(tesqck, testij) <= 0.) {
        // tesqck <= 0 || testij <= 0

        cs_blend_f_val(blend_st, pvar[c_id0], &pif);
        cs_blend_f_val(blend_st, pvar[c_id1], &pjf);

        upwind_switch = true;

      }

      /* Blending
         -------- */

      cs_blend_f_val(blencp, pvar[c_id0], &pif);
      cs_blend_f_val(blencp, pvar[c_id1], &pjf);

      // Convective flux

      cs_real_t _i_massflux = i_massflux[face_id];

      // signbit true if negative
      cs_real_t flui = (signbit(_i_massflux)) ? 0. : _i_massflux;
      cs_real_t fluj = (signbit(_i_massflux)) ? _i_massflux : 0.;

      cs_real_t conv_flux = thetap*(flui*pif + fluj*pjf);

      /* Store and/or assemble fluxes */

      if (store_flux) {
        i_flux[face_idx][0] += cpi*conv_flux;
        i_flux[face_idx][1] += cpj*conv_flux;
      }
      if (assemble) {
        cs_real_t mass_acc_flux = imasac*_i_massflux;
        cs_real_t fluxi = cpi*(conv_flux - mass_acc_flux*pi);
        cs_real_t fluxj = cpj*(conv_flux - mass_acc_flux*pj);
        if (c_id0 < n_cells)
          cs_dispatch_sum(&rhs[c_id0], -fluxi, i_sum_type);
        if (c_id1 < n_cells)
          cs_dispatch_sum(&rhs[c_id1],  fluxj, i_sum_type);
      }

      if (upwind_switch) {
        /* in parallel, face will be counted by one and only one rank */
        if (i_upwind != nullptr && c_id0 < n_cells)
          i_upwind[face_id] = 1;

        if (v_slope_test != nullptr) {
          cs_real_t q_d_vol_ii
            =   cs::abs(i_massflux[face_id])
              * cs_mq_cell_vol_inv(c_id0, c_disable_flag, cell_vol);
          cs_real_t q_d_vol_jj
            =   cs::abs(i_massflux[face_id])
              * cs_mq_cell_vol_inv(c_id1, c_disable_flag, cell_vol);

          if (c_id0 < n_cells)
            cs_dispatch_sum(&v_slope_test[c_id0], q_d_vol_ii, i_sum_type);
          if (c_id1 < n_cells)
            cs_dispatch_sum(&v_slope_test[c_id1], q_d_vol_jj, i_sum_type);
        }

      }

    }; // i_st_conv

    /* Parallel loop over interior faces
       --------------------------------- */

    if (assemble)
      ctx.parallel_for_i_faces(m, i_st_conv);
    else
      ctx.parallel_for(n_i_face_ids, i_st_conv);

  } /* pure upwind, without slope test, with slope test */

  ctx.wait();

  if (eqp.verbosity >= 2) {
    cs_gnum_t n_upwind = 0;
    if (i_upwind != nullptr) {
      n_upwind = cs::algorithm::count_reduce_sum(ctx, n_i_faces, i_upwind);
      cs_parall_counter(&n_upwind, 1);
    }
    else if (pure_upwind)
      n_upwind = m->n_g_i_faces;

    bft_printf(_(" %s: %llu Faces with upwind on %llu interior faces\n"),
               var_name, (unsigned long long)n_upwind,
               (unsigned long long)m->n_g_i_c_faces);

    CS_FREE(i_upwind);
  }

  /* Contribution from boundary faces
     ================================ */

  // TODO: distinguish val_f_diff, flux_diff and val_f_conv, flux_conv
   const cs_real_t *val_f_g = bc_coeffs->val_f;

   /* Boundary convective flux are all computed with an upwind scheme */
  if (icvfli == nullptr || is_thermal) {

    // Named lambda function may be used in different loop types

    auto b_pure_upwind_conv = [=] CS_F_HOST_DEVICE (cs_lnum_t  face_idx) {

      cs_lnum_t face_id = face_idx;
      if (assemble == false) {
        if (b_face_ids != nullptr)
          face_id = b_face_ids[face_idx];
      }

      cs_lnum_t c_id = b_face_cells[face_id];

      cs_real_t cpi = 1.;
      if (is_thermal)
        cpi = xcpp[c_id];

      cs_real_t pi = pvar[c_id];

      // Convective flux elements

      auto _b_massflux = b_massflux[face_id];

      /* Store and/or assemble fluxes. */

      if (store_flux) {
        cs_real_t conv_flux = 0;
        _b_upwind_flux(thetap,
                       0, // imasac,
                       bc_type[face_id],
                       pi,
                       val_f_g[face_id],
                       _b_massflux,
                       cpi,
                       conv_flux);

        b_flux[face_idx] += conv_flux;
      }

      if (assemble) {
        cs_real_t conv_flux = 0;
        _b_upwind_flux(thetap,
                       imasac,
                       bc_type[face_id],
                       pi,
                       val_f_g[face_id],
                       _b_massflux,
                       cpi,
                       conv_flux);

        cs_dispatch_sum(&rhs[c_id], -conv_flux, b_sum_type);
      }

    }; // b_pure_upwind_conv

    /* Parallel loop over boundary faces
       --------------------------------- */

    if (assemble)
      ctx.parallel_for_b_faces(m, b_pure_upwind_conv);
    else
      ctx.parallel_for(n_b_face_ids, b_pure_upwind_conv);

  }

  /* Boundary convective flux is imposed at some faces
     (tagged in icvfli array) */

  else if (icvfli != nullptr && is_thermal == false) {

    if (f == nullptr)
      bft_error(__FILE__, __LINE__, 0,
                _("%s: invalid value of icvfli when not a field."), __func__);

    /* Retrieve the value of the convective flux to be imposed */
    cs_real_t *coface = f->bc_coeffs->ac;
    cs_real_t *cofbce = f->bc_coeffs->bc;

    // Named lambda function may be used in different loop types

    auto b_imposed_conv = [=] CS_F_HOST_DEVICE (cs_lnum_t  face_idx) {

      cs_lnum_t face_id = face_idx;
      if (assemble == false) {
        if (b_face_ids != nullptr)
          face_id = b_face_ids[face_idx];
      }

      cs_lnum_t c_id = b_face_cells[face_id];

      cs_real_t pi = pvar[c_id];
      cs_real_t pip;

      if (ircflb == 1)
        _b_cg_reconstruct_ip(c_id,
                             1.0,
                             diipb[face_id],
                             grad,
                             bounds,
                             pi,
                             pip);
      else
        pip = pi;

      // Convective flux elements

      auto _b_massflux = b_massflux[face_id];

      /* Store and/or assemble fluxes. */

      if (store_flux) {
        cs_real_t conv_flux = 0;
        _b_imposed_conv_flux(thetap,
                             0, // imasac,
                             inc,
                             bc_type[face_id],
                             icvfli[face_id],
                             pi,
                             pip,
                             coface[face_id],
                             cofbce[face_id],
                             _b_massflux,
                             1., /* xcpp */
                             val_f_g[face_id],
                             conv_flux);

        b_flux[face_idx] += conv_flux;
      }

      if (assemble) {
        cs_real_t conv_flux = 0;
        _b_imposed_conv_flux(thetap,
                             imasac,
                             inc,
                             bc_type[face_id],
                             icvfli[face_id],
                             pi,
                             pip,
                             coface[face_id],
                             cofbce[face_id],
                             _b_massflux,
                             1., /* xcpp */
                             val_f_g[face_id],
                             conv_flux);

        cs_dispatch_sum(&rhs[c_id], -conv_flux, b_sum_type);
      }

    }; // b_imposed_conv

    /* Parallel loop over boundary faces
       --------------------------------- */

    if (assemble)
      ctx.parallel_for_b_faces(m, b_imposed_conv);
    else
      ctx.parallel_for(n_b_face_ids, b_imposed_conv);

  }

  ctx.wait();

  /* Free memory */
  CS_FREE(bounds);
  CS_FREE(grad);
  CS_FREE(gradup);
  CS_FREE(gradst);
  CS_FREE(local_max);
  CS_FREE(local_min);
  CS_FREE(courant);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add explicit convection/diffusion terms with gradient reconstruction
 * for a transport equation of a vector or tensor field.
 *
 * \tparam stride      variable stride (3 for vector, 6 for symmetric tensor)
 * \tparam porous_vel  discontinuous porous treatment for velocity
 * \tparam T           gradient type (cs_real_t or float)
 *
 * \param[in,out] ctx           reference to dispatch context
 * \param[in]     f             pointer to field, or nullptr
 * \param[in]     var_name      pointer to associated variable name
 * \param[in]     eqp           equation parameters
 * \param[in]     inc           indicator (0 for increment, 1 otherwise)
 * \param[in]     imasac        take mass accumulation into account?
 * \param[in]     pvar          solved variable (current time step)
 * \param[in]     pvara         solved variable (previous time step)
 * \param[in]     icvfli        boundary face indicator of convection flux
 * \param[in]     bc_coeffs     boundary condition structure for the variable
 * \param[in]     i_massflux    mass flux at interior faces
 * \param[in]     b_massflux    mass flux at boundary faces
 * \param[in]     i_visc        diffusion coefficient at interior faces
 * \param[in]     b_visc        diffusion coefficient at boundary faces
 * \param[in,out] i_pvar        variable at interior faces (or nullptr)
 * \param[in,out] b_pvar        variable at boundary faces (or nullptr)
 * \param[in]     grad          associated gradient
 * \param[in]     bounds        optional bounds of values in adjacent cells
 * \param[in,out] rhs           right hand side \f$ \vect{Rhs} \f$
 */
/*----------------------------------------------------------------------------*/

template <cs_lnum_t stride, bool porous_vel, typename T = cs_rreal_t>
static void
_convection_diffusion_strided_rc_grad
  (cs_dispatch_context         &ctx,
   const cs_field_t            *f,
   const char                  *var_name,
   const cs_equation_param_t   &eqp,
   int                          inc,
   int                          imasac,
   cs_real_t                  (*pvar)[stride],
   const cs_real_t            (*pvara)[stride],
   const int                    icvfli[],
   const cs_field_bc_coeffs_t  *bc_coeffs,
   const cs_real_t              i_massflux[],
   const cs_real_t              b_massflux[],
   const cs_real_t              i_visc[],
   const cs_real_t              b_visc[],
   cs_real_t         (*restrict i_pvar)[stride],
   cs_real_t         (*restrict b_pvar)[stride],
   T                 (*restrict grad)[stride][3],
   cs_real_t          *restrict bounds,
   cs_real_t         (*restrict rhs)[stride])
{
  using rgrad_t = T[stride][3];
  using var_t = cs_real_t[stride];
  using b_t = cs_real_t[stride][stride];

  /* Precomputed boundary face value */
  const var_t *val_f = (var_t *)bc_coeffs->val_f;
  const var_t *flux = (var_t *)bc_coeffs->flux_diff;

  std::chrono::high_resolution_clock::time_point t_start;
  if (cs_glob_timer_kernels_flag > 0)
    t_start = std::chrono::high_resolution_clock::now();

  const int ircflp = eqp.ircflu;
  const int ircflb = (ircflp > 0) ? eqp.b_diff_flux_rc : 0;
  const int ischcp = eqp.ischcv;
  const int isstpp = eqp.isstpc;
  const double blencp = eqp.blencv;
  const double blend_st = eqp.blend_st;
  const double thetap = eqp.theta;

  const cs_mesh_t  *m = cs_glob_mesh;
  const cs_halo_t  *halo = m->halo;
  const cs_mesh_quantities_t  *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;
  const cs_lnum_t n_i_faces = m->n_i_faces;

  const cs_lnum_2_t *restrict i_face_cells = m->i_face_cells;
  const cs_lnum_t *restrict b_face_cells = m->b_face_cells;
  const cs_real_t *restrict weight = fvq->weight;
  const cs_real_t *restrict i_dist = fvq->i_dist;
  const cs_real_t *restrict cell_vol = fvq->cell_vol;
  const cs_real_3_t *restrict cell_cen = fvq->cell_cen;
  const cs_nreal_3_t *restrict i_face_u_normal = fvq->i_face_u_normal;
  const cs_nreal_3_t *restrict b_face_u_normal = fvq->b_face_u_normal;
  const cs_real_3_t *restrict i_face_cog = fvq->i_face_cog;
  const cs_rreal_3_t *restrict diipf = fvq->diipf;
  const cs_rreal_3_t *restrict djjpf = fvq->djjpf;
  const cs_rreal_3_t *restrict diipb = fvq->diipb;

  const int *restrict c_disable_flag = (fvq->has_disable_flag) ?
    fvq->c_disable_flag : nullptr;

  const int *bc_type = cs_glob_bc_type;
  cs_real_2_t *i_f_face_factor = nullptr;
  cs_real_t *b_f_face_factor = nullptr;

  /* Local variables */

  cs_real_t *df_limiter = nullptr;

  int df_limiter_id = eqp.diffusion_limiter_id;
  if (df_limiter_id > -1)
    df_limiter = cs_field_by_id(df_limiter_id)->val;

  /* Discontinuous porous treatment */
  if (porous_vel) {
    i_f_face_factor = fvq->i_f_face_factor;
    b_f_face_factor = fvq->b_f_face_factor;
  }

  const int f_id = (f != nullptr) ? f->id : -1;

  const var_t *coface = nullptr;
  const b_t *cofbce = nullptr;

  cs_real_t  *v_slope_test = cs_get_v_slope_test(f_id,  eqp);

  /* Parallel or device dispatch */
  cs_dispatch_sum_type_t i_sum_type = ctx.get_parallel_for_i_faces_sum_type(m);
  cs_dispatch_sum_type_t b_sum_type = ctx.get_parallel_for_b_faces_sum_type(m);

  /*==========================================================================*/

  /* Initialization */

  cs_alloc_mode_t amode = ctx.alloc_mode();

  /* Handle cases where only the previous values (already synchronized)
     or current values are provided */

  if (pvar != nullptr && halo != nullptr) {
    cs_halo_sync_r(m->halo, CS_HALO_STANDARD, ctx.use_gpu(), pvar);
  }
  if (pvara == nullptr)
    pvara = (const var_t *)pvar;

  const var_t *_pvar = (pvar != nullptr) ? (const var_t *)pvar : pvara;

  /* Slope limiters */

  if (eqp.verbosity >= 2) {
    if (ischcp == 1) {
      bft_printf
        (
         _(" %s: Convection in centered blending with %f percent of upwind\n"),
         var_name, (1.-blencp)*100.);
    }
    else {
      bft_printf
        (
         _(" %s: Convection in 2nd order blending with %f percent of upwind\n"),
         var_name, (1.-blencp)*100.);
    }
  }

  bool pure_upwind = (blencp > 0.) ? false : true;

  /* Adjust bounds if reconstruction clip factor is >= 0 and != 1. */
  if (eqp.rc_clip_factor >= 0) {
    cs_convection_diffusion_adjust_and_check_bounds_strided
      (ctx,
       var_name,
       eqp,
       true, // face gradient reconstruction
       ircflb,
       m,
       fvq,
       grad,
       df_limiter,
       bounds);
  }

  /* Compute the balance with reconstruction */

  rgrad_t *grdpa = nullptr;
  rgrad_t *gradup = nullptr;

  if (pure_upwind == false) {

    /* Compute uncentered gradient grdpa for the slope test */
    if (isstpp == 0) {
      CS_MALLOC_HD(grdpa, n_cells_ext, rgrad_t, amode);

      cs_slope_test_gradient_strided<stride>(ctx,
                                             (const rgrad_t *)grad,
                                             grdpa,
                                             _pvar,
                                             val_f,
                                             i_massflux);
    }

    /* Pure SOLU scheme */
    if (ischcp == 2) {
      CS_MALLOC_HD(gradup, n_cells_ext, rgrad_t, cs_alloc_mode);

      cs_upwind_gradient_strided(ctx,
                                 inc,
                                 CS_HALO_STANDARD,//halo_type,
                                 bc_coeffs,
                                 i_massflux,
                                 b_massflux,
                                 _pvar,
                                 gradup);
    }
  }

  /* ======================================================================
     Contribution from interior faces
     ======================================================================*/

  short *i_upwind = nullptr;
  if (eqp.verbosity >= 2 && pure_upwind == false) {
    CS_MALLOC_HD(i_upwind, n_i_faces, short, cs_alloc_mode);
    ctx.parallel_for(n_i_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
      i_upwind[face_id] = 0;
    });
    ctx.wait();
  }

  ctx.wait();

  /* Pure upwind flux
     ================ */

  if (pure_upwind) {

    ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

      cs_lnum_t c_id0 = i_face_cells[face_id][0];
      cs_lnum_t c_id1 = i_face_cells[face_id][1];

      cs_real_t fluxi[stride], fluxj[stride];
      for (cs_lnum_t i = 0; i < stride; i++) {
        fluxi[i] = 0;
        fluxj[i] = 0;
      }
      cs_real_t pip[stride], pjp[stride];
      cs_real_t _pi[stride], _pj[stride];

      const var_t &pvar_i = _pvar[c_id0];
      const var_t &pvar_j = _pvar[c_id1];

      for (cs_lnum_t i = 0; i < stride; i++) {
        _pi[i]  = _pvar[c_id0][i];
        _pj[i]  = _pvar[c_id1][i];
      }

      /* Scaling due to mass balance in porous modelling */
      if (porous_vel) {
        const cs_nreal_t *n = i_face_u_normal[face_id];
        cs_math_3_normal_scaling(n, i_f_face_factor[face_id][0], _pi);
        cs_math_3_normal_scaling(n, i_f_face_factor[face_id][1], _pj);
      }

      if (ircflp == 1) {
        T bldfrp = T{1};
        if (df_limiter != nullptr)  /* Local limiter */
          bldfrp = cs::max(cs::min(df_limiter[c_id0], df_limiter[c_id1]),
                           0.);

        T recoi[stride], recoj[stride];
        cs_i_compute_quantities_strided<stride>(bldfrp,
                                                diipf[face_id], djjpf[face_id],
                                                grad[c_id0], grad[c_id1],
                                                _pi, _pj,
                                                recoi, recoj,
                                                pip, pjp);

        if (bounds != nullptr) {
          cs_clip_quantity_strided<stride>(bounds[c_id0], _pi, pip);
          cs_clip_quantity_strided<stride>(bounds[c_id1], _pj, pjp);
        }
      }
      else {
        for (cs_lnum_t isou = 0; isou < stride; isou++) {
          pip[isou] = _pi[isou];
          pjp[isou] = _pj[isou];
        }
      }

      /* No relaxation in following expressions */

      // Convective flux (pif == _pi, pjf == _pj as we are upwind)

      cs_real_t _i_massflux = i_massflux[face_id];

      // signbit true if negative
      cs_real_t flui = (signbit(_i_massflux)) ? 0. : _i_massflux;
      cs_real_t fluj = (signbit(_i_massflux)) ? _i_massflux : 0.;

      for (cs_lnum_t isou = 0; isou < stride; isou++) {
        fluxi[isou] +=   thetap*(flui*_pi[isou] + fluj*_pj[isou])
                       - imasac*_i_massflux*pvar_i[isou];
        fluxj[isou] +=   thetap*(flui*_pi[isou] + fluj*_pj[isou])
                       - imasac*_i_massflux*pvar_j[isou];
      }

      // Diffusive flux

      cs_real_t t_i_visc = i_visc[face_id] * thetap;
      for (cs_lnum_t isou = 0; isou < stride; isou++) {
        fluxi[isou] += t_i_visc*(pip[isou] -pjp[isou]);
        fluxj[isou] += t_i_visc*(pip[isou] -pjp[isou]);
      }

      /* Saving values at faces, if needed */
      if (i_pvar != nullptr) {
        if (i_massflux[face_id] >= 0.) {
          for (cs_lnum_t i = 0; i < stride; i++)
            i_pvar[face_id][i] += thetap * _pi[i];
        }
        else {
          for (cs_lnum_t i = 0; i < stride; i++)
            i_pvar[face_id][i] += thetap * _pj[i];
        }
      }

      for (cs_lnum_t isou = 0; isou < stride; isou++)
        fluxi[isou] *= -1;  /* For substraction in dispatch sum */

      if (c_id0 < n_cells)
        cs_dispatch_sum<stride>(rhs[c_id0], fluxi, i_sum_type);
      if (c_id1 < n_cells)
        cs_dispatch_sum<stride>(rhs[c_id1], fluxj, i_sum_type);
    });
  }

  /* Flux with no slope test
     ======================= */

  else if (isstpp == 1) {

    const cs_real_t *hybrid_blend = nullptr;
    if (CS_F_(hybrid_blend) != nullptr)
      hybrid_blend = CS_F_(hybrid_blend)->val;

    switch(ischcp) {
    case 0:
      [[fallthrough]];
    case 1:
      [[fallthrough]];
    case 2:
      [[fallthrough]];
    case 3:
      ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

        cs_lnum_t c_id0 = i_face_cells[face_id][0];
        cs_lnum_t c_id1 = i_face_cells[face_id][1];

        cs_real_t fluxi[stride], fluxj[stride] ;
        for (cs_lnum_t isou =  0; isou < stride; isou++) {
          fluxi[isou] = 0;
          fluxj[isou] = 0;
        }

        cs_real_t pip[stride], pjp[stride];
        cs_real_t pif[stride], pjf[stride];
        cs_real_t _pi[stride], _pj[stride];

        const var_t &pvar_i = _pvar[c_id0];
        const var_t &pvar_j = _pvar[c_id1];

        for (cs_lnum_t i = 0; i < stride; i++) {
          _pi[i]  = _pvar[c_id0][i];
          _pj[i]  = _pvar[c_id1][i];
        }

        /* Scaling due to mass balance in porous modelling */
        if (porous_vel) {
          const cs_nreal_t *n = i_face_u_normal[face_id];
          cs_math_3_normal_scaling(n, i_f_face_factor[face_id][0], _pi);
          cs_math_3_normal_scaling(n, i_f_face_factor[face_id][1], _pj);
        }

        if (ircflp == 1) {
          T bldfrp = T{1};
          if (df_limiter != nullptr)  /* Local limiter */
            bldfrp = cs::max(cs::min(df_limiter[c_id0], df_limiter[c_id1]),
                             0.);

          T recoi[stride], recoj[stride];
          cs_i_compute_quantities_strided<stride>(bldfrp,
                                                  diipf[face_id], djjpf[face_id],
                                                  grad[c_id0], grad[c_id1],
                                                  _pi, _pj,
                                                  recoi, recoj,
                                                  pip, pjp);

          if (bounds != nullptr) {
            cs_clip_quantity_strided<stride>(bounds[c_id0], _pi, pip);
            cs_clip_quantity_strided<stride>(bounds[c_id1], _pj, pjp);
          }
        }
        else {
          for (cs_lnum_t isou = 0; isou < stride; isou++) {
            pip[isou] = _pi[isou];
            pjp[isou] = _pj[isou];
          }
        }

        const cs_real_t *cell_ceni = cell_cen[c_id0];
        const cs_real_t *cell_cenj = cell_cen[c_id1];
        const cs_real_t w_f = weight[face_id];

        if (ischcp == 0) {

          /* Second order (legacy SOLU)
             -------------------------- */

          cs_solu_f_val_strided<stride>(cell_ceni,
                                        i_face_cog[face_id],
                                        grad[c_id0],
                                        _pi,
                                        pif);
          cs_solu_f_val_strided<stride>(cell_cenj,
                                        i_face_cog[face_id],
                                        grad[c_id1],
                                        _pj,
                                        pjf);

        }
        else if (ischcp == 1) {

          /* Centered
             --------*/

          for (cs_lnum_t isou = 0; isou < stride; isou++) {
            pif[isou] = w_f*pip[isou] + (1.-w_f)*pjp[isou];
            pjf[isou] = pif[isou];
          }

        }
        else if (ischcp == 2) {

          /* Original SOLU
             ------------- */

          cs_solu_f_val_strided<stride>(cell_ceni,
                                        i_face_cog[face_id],
                                        gradup[c_id0],
                                        _pi,
                                        pif);
          cs_solu_f_val_strided<stride>(cell_cenj,
                                        i_face_cog[face_id],
                                        gradup[c_id1],
                                        _pj,
                                        pjf);

        }
        else if (ischcp == 3) {

          /* turbulence blending */

          cs_real_t hybrid_blend_interp
            = cs::min(hybrid_blend[c_id0], hybrid_blend[c_id1]);

          /* Centered
             -------- */

          for (cs_lnum_t isou = 0; isou < stride; isou++) {
            pif[isou] = w_f*pip[isou] + (1.-w_f)*pjp[isou];
            pjf[isou] = pif[isou];
          }

          /* SOLU
             -----*/
          cs_real_t pif_up[stride], pjf_up[stride];

          cs_solu_f_val_strided<stride>(cell_ceni,
                                        i_face_cog[face_id],
                                        grad[c_id0],
                                        _pi,
                                        pif_up);
          cs_solu_f_val_strided<stride>(cell_cenj,
                                        i_face_cog[face_id],
                                        grad[c_id1],
                                        _pj,
                                        pjf_up);

          for (cs_lnum_t isou = 0; isou < stride; isou++) {
            pif[isou] =         hybrid_blend_interp *pif[isou]
                        + (1. - hybrid_blend_interp)*pif_up[isou];
            pjf[isou] =         hybrid_blend_interp *pjf[isou]
                        + (1. - hybrid_blend_interp)*pjf_up[isou];
          }
        }

        /* Blending
           --------*/

        for (cs_lnum_t isou = 0; isou < stride; isou++) {
          pif[isou] = blencp*(pif[isou])+(1.-blencp)*_pi[isou];
          pjf[isou] = blencp*(pjf[isou])+(1.-blencp)*_pj[isou];
        }

        // Convective flux

        cs_real_t _i_massflux = i_massflux[face_id];

        // signbit true if negative
        cs_real_t flui = (signbit(_i_massflux)) ? 0. : _i_massflux;
        cs_real_t fluj = (signbit(_i_massflux)) ? _i_massflux : 0.;

        for (cs_lnum_t isou = 0; isou < stride; isou++) {
          fluxi[isou] +=   thetap*(flui*pif[isou] + fluj*pjf[isou])
                         - imasac*_i_massflux*pvar_i[isou];
          fluxj[isou] +=   thetap*(flui*pif[isou] + fluj*pjf[isou])
                         - imasac*_i_massflux*pvar_j[isou];
        }

        // Diffusive flux

        cs_real_t t_i_visc = i_visc[face_id] * thetap;
        for (cs_lnum_t isou = 0; isou < stride; isou++) {
          fluxi[isou] += t_i_visc*(pip[isou] -pjp[isou]);
          fluxj[isou] += t_i_visc*(pip[isou] -pjp[isou]);
        }

        /* Save values at internal faces, if needed */
        if (i_pvar != nullptr) {
          if (i_massflux[face_id] >= 0.) {
            for (cs_lnum_t i = 0; i < stride; i++)
              i_pvar[face_id][i] += thetap * pif[i];
          }
          else {
            for (cs_lnum_t i = 0; i < stride; i++)
              i_pvar[face_id][i] += thetap * pjf[i];
          }
        }

        for (cs_lnum_t isou = 0; isou < stride; isou++)
          fluxi[isou] *= -1;  /* For substraction in dispatch sum */

        if (c_id0 < n_cells)
          cs_dispatch_sum<stride>(rhs[c_id0], fluxi, i_sum_type);
        if (c_id1 < n_cells)
          cs_dispatch_sum<stride>(rhs[c_id1], fluxj, i_sum_type);
      });
      break;

    default:
      bft_error(__FILE__, __LINE__, 0,
                _("Invalid value of ischcv with isstpp == 1:\n"
                  "0, 1 or 3 expected, %d here."), ischcp);
    }
  }

  /* Flux with slope test
     ==================== */

  else {

    switch(ischcp) {
    case 0:
      [[fallthrough]];
    case 1:
      [[fallthrough]];
    case 2:
      ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

        cs_lnum_t c_id0 = i_face_cells[face_id][0];
        cs_lnum_t c_id1 = i_face_cells[face_id][1];

        cs_real_t fluxi[stride], fluxj[stride] ;
        for (cs_lnum_t isou =  0; isou < stride; isou++) {
          fluxi[isou] = 0;
          fluxj[isou] = 0;
        }
        cs_real_t pip[stride], pjp[stride];
        cs_real_t pif[stride], pjf[stride];
        bool upwind_switch = false;
        cs_real_t _pi[stride], _pj[stride];

        const var_t &pvar_i = _pvar[c_id0];
        const var_t &pvar_j = _pvar[c_id1];

        for (cs_lnum_t i = 0; i < stride; i++) {
          _pi[i]  = _pvar[c_id0][i];
          _pj[i]  = _pvar[c_id1][i];
        }

        /* Scaling due to mass balance in porous modelling */
        if (porous_vel) {
          const cs_nreal_t *n = i_face_u_normal[face_id];
          cs_math_3_normal_scaling(n, i_f_face_factor[face_id][0], _pi);
          cs_math_3_normal_scaling(n, i_f_face_factor[face_id][1], _pj);
        }

        if (ircflp == 1) {
          T bldfrp = T{1};
          if (df_limiter != nullptr)  /* Local limiter */
            bldfrp = cs::max(cs::min(df_limiter[c_id0], df_limiter[c_id1]),
                             0.);

          T recoi[stride], recoj[stride];
          cs_i_compute_quantities_strided<stride>(bldfrp,
                                                  diipf[face_id], djjpf[face_id],
                                                  grad[c_id0], grad[c_id1],
                                                  _pi, _pj,
                                                  recoi, recoj,
                                                  pip, pjp);

          if (bounds != nullptr) {
            cs_clip_quantity_strided<stride>(bounds[c_id0], _pi, pip);
            cs_clip_quantity_strided<stride>(bounds[c_id1], _pj, pjp);
          }
        }
        else {
          for (cs_lnum_t isou = 0; isou < stride; isou++) {
            pip[isou] = _pi[isou];
            pjp[isou] = _pj[isou];
          }
        }

        const cs_real_t *cell_ceni = cell_cen[c_id0];
        const cs_real_t *cell_cenj = cell_cen[c_id1];
        const cs_real_t w_f = weight[face_id];

        /* Slope test is needed with convection */

        T testij, tesqck;

        const rgrad_t &gradi = grad[c_id0];
        const rgrad_t &gradj = grad[c_id1];

        cs_slope_test_strided<stride>(_pi, _pj,
                                      i_dist[face_id],
                                      i_face_u_normal[face_id],
                                      gradi, gradj,
                                      grdpa[c_id0], grdpa[c_id1],
                                      i_massflux[face_id],
                                      &testij, &tesqck);

        /* Second order (legacy SOLU)
           --------------------------*/

        if (ischcp == 0) {
          for (cs_lnum_t isou = 0; isou < stride; isou++) {
            cs_solu_f_val(cell_ceni,
                          i_face_cog[face_id],
                          gradi[isou],
                          _pi[isou],
                          &pif[isou]);
            cs_solu_f_val(cell_cenj,
                          i_face_cog[face_id],
                          gradj[isou],
                          _pj[isou],
                          &pjf[isou]);
          }
        }

        /* Centered
           --------*/

        else if (ischcp == 1) {
          for (cs_lnum_t isou = 0; isou < stride; isou++) {
            cs_centered_f_val(w_f,
                              pip[isou], pjp[isou],
                              &pif[isou]);
            cs_centered_f_val(w_f,
                              pip[isou], pjp[isou],
                              &pjf[isou]);

          }
        }

        /* Original SOLU
           ------------- */

        else if (ischcp == 2) {
          const rgrad_t &grad_up_i = gradup[c_id0];
          const rgrad_t &grad_up_j = gradup[c_id1];

          for (cs_lnum_t isou = 0; isou < stride; isou++) {
            cs_solu_f_val(cell_ceni,
                          i_face_cog[face_id],
                          grad_up_i[isou],
                          _pi[isou],
                          &pif[isou]);
            cs_solu_f_val(cell_cenj,
                          i_face_cog[face_id],
                          grad_up_j[isou],
                          _pj[isou],
                          &pjf[isou]);
          }
        }

        /* Slope test activated: percentage of upwind */
        if (cs::min(tesqck, testij) <= T{0}) {
          /* Upwind
             ------ */

          cs_blend_f_val_strided<stride>(blend_st, _pi, pif);
          cs_blend_f_val_strided<stride>(blend_st, _pj, pjf);

          upwind_switch = true;
        }

        /* Blending
           -------- */

        cs_blend_f_val_strided<stride>(blencp, _pi, pif);
        cs_blend_f_val_strided<stride>(blencp, _pj, pjf);

        // Convective flux

        cs_real_t _i_massflux = i_massflux[face_id];

        // signbit true if negative
        cs_real_t flui = (signbit(_i_massflux)) ? 0. : _i_massflux;
        cs_real_t fluj = (signbit(_i_massflux)) ? _i_massflux : 0.;

        for (cs_lnum_t isou = 0; isou < stride; isou++) {
          fluxi[isou] +=   thetap*(flui*pif[isou] + fluj*pjf[isou])
                         - imasac*_i_massflux*pvar_i[isou];
          fluxj[isou] +=   thetap*(flui*pif[isou] + fluj*pjf[isou])
                         - imasac*_i_massflux*pvar_j[isou];
        }

        // Diffusive flux

        cs_real_t t_i_visc = i_visc[face_id] * thetap;
        for (cs_lnum_t isou = 0; isou < stride; isou++) {
          fluxi[isou] += t_i_visc*(pip[isou] -pjp[isou]);
          fluxj[isou] += t_i_visc*(pip[isou] -pjp[isou]);
        }

        if (upwind_switch) {
          /* in parallel, face will be counted by one and only one rank */
          if (i_upwind != nullptr && c_id0 < n_cells) {
            i_upwind[face_id] = 1;
          }

          if (v_slope_test != nullptr) {
            cs_real_t q_d_vol_ii
              =   std::abs(i_massflux[face_id])
                * cs_mq_cell_vol_inv(c_id0, c_disable_flag, cell_vol);
            cs_real_t q_d_vol_jj
              =   std::abs(i_massflux[face_id])
                * cs_mq_cell_vol_inv(c_id1, c_disable_flag, cell_vol);

            cs_dispatch_sum(&v_slope_test[c_id0], q_d_vol_ii, i_sum_type);
            cs_dispatch_sum(&v_slope_test[c_id1], q_d_vol_jj, i_sum_type);
          }
        }

        /* Save values at internal faces, if needed */
        if (i_pvar != nullptr) {
          if (i_massflux[face_id] >= 0.) {
            for (cs_lnum_t i = 0; i < stride; i++)
              i_pvar[face_id][i] += thetap * pif[i];
          }
          else {
            for (cs_lnum_t i = 0; i < stride; i++)
              i_pvar[face_id][i] += thetap * pjf[i];
          }
        }

        for (cs_lnum_t isou = 0; isou < stride; isou++)
          fluxi[isou] *= -1;  /* For substraction in dispatch sum */

        if (c_id0 < n_cells)
          cs_dispatch_sum<stride>(rhs[c_id0], fluxi, i_sum_type);
        if (c_id1 < n_cells)
          cs_dispatch_sum<stride>(rhs[c_id1], fluxj, i_sum_type);
      });
      break;

    default:
      bft_error(__FILE__, __LINE__, 0,
                _("invalid value of ischcv"));

    }

  } /* pure upwind, without slope test, with slope test */

  ctx.wait();

  if (eqp.verbosity >= 2) {
    cs_gnum_t n_upwind = 0;

    if (i_upwind != nullptr) {
      n_upwind = cs::algorithm::count_reduce_sum(ctx, n_i_faces, i_upwind);
      cs_parall_counter(&n_upwind, 1);
    }
    else if (pure_upwind)
      n_upwind = m->n_g_i_faces;

    bft_printf(_(" %s: %llu Faces with upwind on %llu interior faces\n"),
               var_name, (unsigned long long)n_upwind,
               (unsigned long long)m->n_g_i_c_faces);

    CS_FREE(i_upwind);
  }

  /* ======================================================================
     Contribution from boundary faces
     ======================================================================*/

  /* Boundary convective fluxes are all computed with an upwind scheme */
  if (icvfli == nullptr) {

    ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

      cs_lnum_t c_id = b_face_cells[face_id];

      cs_real_t fluxi[stride], b_val_g[stride], b_val_d[stride];
      for (cs_lnum_t isou = 0; isou < stride; isou++) {
        fluxi[isou] = 0;
        b_val_g[isou] = val_f[face_id][isou];
        b_val_d[isou] = flux[face_id][isou];
      }
      cs_real_t _pi[stride];

      for (cs_lnum_t i = 0; i < stride; i++) {
        _pi[i]  = _pvar[c_id][i];
      }

      /* Scaling due to mass balance in porous modeling */
      if (porous_vel) {
        const cs_nreal_t *n = b_face_u_normal[face_id];
        cs_math_3_normal_scaling(n, b_f_face_factor[face_id], _pi);
      }

      cs_b_upwind_flux_strided<stride>(thetap,
                                       imasac,
                                       bc_type[face_id],
                                       _pi,
                                       _pi, /* no relaxation */
                                       b_massflux[face_id],
                                       b_val_g,
                                       fluxi);

      /* Save values on boundary faces */
      if (b_pvar != nullptr) {
        if (b_massflux[face_id] >= 0.) {
          for (cs_lnum_t i = 0; i < stride; i++)
            b_pvar[face_id][i] += thetap * _pi[i];
        }
        else {
          for (cs_lnum_t i = 0; i < stride; i++) {
            b_pvar[face_id][i] += thetap * b_val_g[i];
          }
        }
      }

      cs_b_diff_flux_strided<stride>(thetap,
                                     b_visc[face_id],
                                     b_val_d,
                                     fluxi);

      for (cs_lnum_t isou = 0; isou < stride; isou++)
        fluxi[isou] *= -1;  /* For substraction in dispatch sum */
      cs_dispatch_sum<stride>(rhs[c_id], fluxi, b_sum_type);

    });
  }

  /* Boundary convective flux imposed at some faces (tags in icvfli array) */
  else if (icvfli != nullptr) {

    /* Retrieve the value of the convective flux to be imposed */
    if (f_id != -1) {
      coface = (const var_t *)(f->bc_coeffs->ac);
      cofbce = (const b_t *)(f->bc_coeffs->bc);
    }
    else {
      bft_error(__FILE__, __LINE__, 0,
                _("invalid value of icvfli and f_id"));
    }

    ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

      cs_lnum_t c_id = b_face_cells[face_id];

      cs_real_t fluxi[stride], b_val_g[stride], b_val_d[stride];
      for (cs_lnum_t isou = 0; isou < stride; isou++) {
        fluxi[isou] = 0;
        b_val_g[isou] = val_f[face_id][isou];
        b_val_d[isou] = flux[face_id][isou];
      }

      cs_real_t pip[stride], _pi[stride];
      for (cs_lnum_t i = 0; i < stride; i++) {
        _pi[i]  = _pvar[c_id][i];
      }

      /* Scaling due to mass balance in porous modelling */
      if (porous_vel) {
        const cs_nreal_t *n = b_face_u_normal[face_id];
        cs_math_3_normal_scaling(n, b_f_face_factor[face_id], _pi);
      }

      { /* This part is to compute val_iprime to compute
           face_value (local b_val_g) with coeffs AC and BC */

        T bldfrp = (T)ircflb;
        /* Local limitation of the reconstruction */
        if (df_limiter != nullptr && ircflb > 0)
          bldfrp = cs::max(df_limiter[c_id], 0.);

        cs_b_cd_unsteady_strided<stride>(bldfrp,
                                         diipb[face_id],
                                         grad[c_id],
                                         _pi,
                                         pip);
      }

      cs_b_imposed_conv_flux_strided<stride>(thetap,
                                             imasac,
                                             inc,
                                             bc_type[face_id],
                                             icvfli[face_id],
                                             _pi,
                                             _pi, /* no relaxation */
                                             pip,
                                             coface[face_id],
                                             cofbce[face_id],
                                             b_massflux[face_id],
                                             b_val_g,
                                             fluxi);

      cs_b_diff_flux_strided<stride>(thetap,
                                     b_visc[face_id],
                                     b_val_d,
                                     fluxi);

      /* Saving velocity on boundary faces if needed */
      if (b_pvar != nullptr) {
        if (b_massflux[face_id] >= 0.) {
          for (cs_lnum_t i = 0; i < stride; i++)
            b_pvar[face_id][i] += thetap * _pi[i];
        }
        else {
          for (cs_lnum_t i = 0; i < stride; i++)
            b_pvar[face_id][i] += thetap * b_val_g[i];
        }
      }

      for (cs_lnum_t isou = 0; isou < stride; isou++)
        fluxi[isou] *= -1;  /* For substraction in dispatch sum */
      cs_dispatch_sum<stride>(rhs[c_id], fluxi, b_sum_type);

    });

  }

  ctx.wait();

  /* Free memory */
  CS_FREE(grdpa);

  if (cs_glob_timer_kernels_flag > 0) {
    std::chrono::high_resolution_clock::time_point
      t_stop = std::chrono::high_resolution_clock::now();

    std::chrono::microseconds elapsed;
    printf("%d: %s<%d>", cs_glob_rank_id, __func__, stride);

    elapsed = std::chrono::duration_cast
                <std::chrono::microseconds>(t_stop - t_start);
    printf(", total = %ld\n", elapsed.count());
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add explicit diffusion terms of a transport equation of a vector
 * or tensor field.
 *
 * \tparam stride      variable stride (3 for vector, 6 for symmetric tensor)
 * \tparam porous_vel  discontinuous porous treatment for velocity
 * \tparam T           gradient type (cs_real_t or float)
 *
 * \param[in,out] ctx           reference to dispatch context
 * \param[in]     f             pointer to field, or nullptr
 * \param[in]     var_name      pointer to associated variable name
 * \param[in]     eqp           equation parameters
 * \param[in]     inc           indicator (0 for increment, 1 otherwise)
 * \param[in]     pvar          solved variable (current time step)
 * \param[in]     pvara         solved variable (previous time step)
 * \param[in]     bc_coeffs     boundary condition structure for the variable
 * \param[in]     i_visc        diffusion coefficient at interior faces
 * \param[in]     b_visc        diffusion coefficient at boundary faces
 * \param[in]     grad          associated gradient
 * \param[in]     bounds        optional bounds of values in adjacent cells
 * \param[in,out] rhs           right hand side \f$ \vect{Rhs} \f$
 */
/*----------------------------------------------------------------------------*/

template <cs_lnum_t stride, bool porous_vel, typename T = cs_rreal_t>
static void
_diffusion_strided
  (cs_dispatch_context         &ctx,
   const cs_field_t            *f,
   const char                  *var_name,
   const cs_equation_param_t   &eqp,
   int                          inc,
   cs_real_t                  (*pvar)[stride],
   const cs_real_t            (*pvara)[stride],
   const cs_field_bc_coeffs_t  *bc_coeffs,
   const cs_real_t              i_visc[],
   const cs_real_t              b_visc[],
   T                 (*restrict grad)[stride][3],
   const cs_real_t    *restrict bounds,
   cs_real_t         (*restrict rhs)[stride])
{
  CS_UNUSED(f);
  CS_UNUSED(var_name);
  CS_UNUSED(inc);

  using var_t = cs_real_t[stride];

  /* Precomputed boundary face value */
  const var_t *flux = (var_t *)bc_coeffs->flux_diff;

  std::chrono::high_resolution_clock::time_point t_start;
  if (cs_glob_timer_kernels_flag > 0)
    t_start = std::chrono::high_resolution_clock::now();

  const int idiffp = eqp.idiff;
  const int ircflp = eqp.ircflu;
  const double thetap = eqp.theta;

  const cs_mesh_t  *m = cs_glob_mesh;
  const cs_halo_t  *halo = m->halo;
  const cs_mesh_quantities_t  *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;

  const cs_lnum_2_t *restrict i_face_cells = m->i_face_cells;
  const cs_lnum_t *restrict b_face_cells = m->b_face_cells;
  const cs_nreal_3_t *restrict i_face_u_normal = fvq->i_face_u_normal;
  const cs_rreal_3_t *restrict diipf = fvq->diipf;
  const cs_rreal_3_t *restrict djjpf = fvq->djjpf;

  cs_real_2_t *i_f_face_factor = nullptr;

  cs_real_t *df_limiter = nullptr;
  int df_limiter_id = eqp.diffusion_limiter_id;
  if (df_limiter_id > -1)
    df_limiter = cs_field_by_id(df_limiter_id)->val;

  /* Discontinuous porous treatment */
  if (porous_vel) {
    i_f_face_factor = fvq->i_f_face_factor;
  }

  /* Parallel or device dispatch */
  cs_dispatch_sum_type_t i_sum_type
    = ctx.get_parallel_for_i_faces_sum_type(m);
  cs_dispatch_sum_type_t b_sum_type
    = ctx.get_parallel_for_b_faces_sum_type(m);

  if (pvar != nullptr && halo != nullptr) {
    cs_halo_sync_r(m->halo, CS_HALO_STANDARD, ctx.use_gpu(), pvar);
  }
  if (pvara == nullptr)
    pvara = (const var_t *)pvar;

  const var_t *_pvar = (pvar != nullptr) ? (const var_t *)pvar : pvara;

  /* Contribution from interior faces
     ================================ */

  ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

    cs_lnum_t c_id0 = i_face_cells[face_id][0];
    cs_lnum_t c_id1 = i_face_cells[face_id][1];

    cs_real_t pip[stride], pjp[stride];
    cs_real_t _pi[stride], _pj[stride];

    for (cs_lnum_t i = 0; i < stride; i++) {
      _pi[i]  = _pvar[c_id0][i];
      _pj[i]  = _pvar[c_id1][i];
    }

    /* Scaling due to mass balance in porous modelling */
    if (porous_vel) {
      const cs_nreal_t *n = i_face_u_normal[face_id];
      cs_math_3_normal_scaling(n, i_f_face_factor[face_id][0], _pi);
      cs_math_3_normal_scaling(n, i_f_face_factor[face_id][1], _pj);
    }

    if (ircflp == 1) {
      T bldfrp = T{1};
      if (df_limiter != nullptr)
        bldfrp = cs::max(cs::min(df_limiter[c_id0], df_limiter[c_id1]),
                         0.);

      T recoi[stride], recoj[stride];
      cs_i_compute_quantities_strided<stride>(bldfrp,
                                              diipf[face_id], djjpf[face_id],
                                              grad[c_id0], grad[c_id1],
                                              _pi, _pj,
                                              recoi, recoj,
                                              pip, pjp);

      if (bounds != nullptr) {
        cs_clip_quantity_strided<stride>(bounds[c_id0], _pi, pip);
        cs_clip_quantity_strided<stride>(bounds[c_id1], _pj, pjp);
      }
    }
    else {
      for (cs_lnum_t isou = 0; isou < stride; isou++) {
        pip[isou] = _pi[isou];
        pjp[isou] = _pj[isou];
      }
    }

    cs_real_t fluxi[stride], fluxj[stride];
    cs_real_t t_i_visc = idiffp * i_visc[face_id] * thetap;
    for (cs_lnum_t isou = 0; isou < stride; isou++) {
      fluxj[isou] = t_i_visc*(pip[isou] - pjp[isou]);
      fluxi[isou] = -fluxj[isou];
    }

    if (c_id0 < n_cells)
      cs_dispatch_sum<stride>(rhs[c_id0], fluxi, i_sum_type);
    if (c_id1 < n_cells)
      cs_dispatch_sum<stride>(rhs[c_id1], fluxj, i_sum_type);

  });

  /* Contribution from boundary faces
     ================================ */

  ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

    cs_lnum_t c_id = b_face_cells[face_id];

    cs_real_t fluxi[stride], b_val_d[stride];
    for (cs_lnum_t isou = 0; isou < stride; isou++) {
      fluxi[isou] = 0;
      b_val_d[isou] = flux[face_id][isou];
    }

    cs_b_diff_flux_strided<stride>(thetap,
                                   b_visc[face_id],
                                   b_val_d,
                                   fluxi);

    for (cs_lnum_t isou = 0; isou < stride; isou++)
      fluxi[isou] *= -1;
    cs_dispatch_sum<stride>(rhs[c_id], fluxi, b_sum_type);

  });

  ctx.wait();

  if (cs_glob_timer_kernels_flag > 0) {
    std::chrono::high_resolution_clock::time_point
      t_stop = std::chrono::high_resolution_clock::now();

    std::chrono::microseconds elapsed;
    printf("%d: %s<%d>", cs_glob_rank_id, __func__, stride);

    elapsed = std::chrono::duration_cast
                <std::chrono::microseconds>(t_stop - t_start);
    printf(", total = %ld\n", elapsed.count());
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add explicit convection terms for a transport equation of a vector
 * or tensor field.
 *
 * \tparam stride      variable stride (3 for vector, 6 for symmetric tensor)
 * \tparam porous_vel  discontinuous porous treatment for velocity
 * \tparam T           gradient type (cs_real_t or float)
 *
 * \param[in,out] ctx           reference to dispatch context
 * \param[in]     f             pointer to field, or nullptr
 * \param[in]     var_name      pointer to associated variable name
 * \param[in]     eqp           equation parameters
 * \param[in]     inc           indicator (0 for increment, 1 otherwise)
 * \param[in]     imasac        take mass accumulation into account?
 * \param[in]     pvar          solved variable (current time step)
 * \param[in]     pvara         solved variable (previous time step)
 * \param[in]     icvfli        boundary face indicator of convection flux
 * \param[in]     bc_coeffs     boundary condition structure for the variable
 * \param[in]     i_massflux    mass flux at interior faces
 * \param[in]     b_massflux    mass flux at boundary faces
 * \param[in,out] i_pvar        variable at interior faces (or nullptr)
 * \param[in,out] b_pvar        variable at boundary faces (or nullptr)
 * \param[in]     grad          associated gradient
 * \param[in]     bounds        optional bounds of values in adjacent cells
 * \param[in,out] rhs           right hand side \f$ \vect{Rhs} \f$
 */
/*----------------------------------------------------------------------------*/

template <cs_lnum_t stride, bool porous_vel, typename T = cs_rreal_t>
static void
_convection_strided
  (cs_dispatch_context         &ctx,
   const cs_field_t            *f,
   const char                  *var_name,
   const cs_equation_param_t   &eqp,
   int                          inc,
   int                          imasac,
   cs_real_t                  (*pvar)[stride],
   const cs_real_t            (*pvara)[stride],
   const int                    icvfli[],
   const cs_field_bc_coeffs_t  *bc_coeffs,
   const cs_real_t              i_massflux[],
   const cs_real_t              b_massflux[],
   cs_real_t         (*restrict i_pvar)[stride],
   cs_real_t         (*restrict b_pvar)[stride],
   T                 (*restrict grad)[stride][3],
   const cs_real_t    *restrict bounds,
   cs_real_t         (*restrict rhs)[stride])
{
  using rgrad_t = T[stride][3];
  using var_t = cs_real_t[stride];
  using b_t = cs_real_t[stride][stride];

  /* Precomputed boundary face value */
  const var_t *val_f = (var_t *)bc_coeffs->val_f;

  std::chrono::high_resolution_clock::time_point t_start;
  if (cs_glob_timer_kernels_flag > 0)
    t_start = std::chrono::high_resolution_clock::now();

  const int ircflp = eqp.ircflu;
  const int ircflb = (ircflp > 0) ? eqp.b_diff_flux_rc : 0;
  const int ischcp = eqp.ischcv;
  const int isstpp = eqp.isstpc;
  const double blencp = eqp.blencv;
  const double blend_st = eqp.blend_st;
  const double thetap = eqp.theta;

  const cs_mesh_t  *m = cs_glob_mesh;
  const cs_halo_t  *halo = m->halo;
  const cs_mesh_quantities_t  *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;
  const cs_lnum_t n_i_faces = m->n_i_faces;

  const cs_lnum_2_t *restrict i_face_cells = m->i_face_cells;
  const cs_lnum_t *restrict b_face_cells = m->b_face_cells;
  const cs_real_t *restrict weight = fvq->weight;
  const cs_real_t *restrict i_dist = fvq->i_dist;
  const cs_real_t *restrict cell_vol = fvq->cell_vol;
  const cs_real_3_t *restrict cell_cen = fvq->cell_cen;
  const cs_nreal_3_t *restrict i_face_u_normal = fvq->i_face_u_normal;
  const cs_nreal_3_t *restrict b_face_u_normal = fvq->b_face_u_normal;
  const cs_real_3_t *restrict i_face_cog = fvq->i_face_cog;
  const cs_rreal_3_t *restrict diipf = fvq->diipf;
  const cs_rreal_3_t *restrict djjpf = fvq->djjpf;
  const cs_rreal_3_t *restrict diipb = fvq->diipb;

  const int *restrict c_disable_flag = (fvq->has_disable_flag) ?
    fvq->c_disable_flag : nullptr;

  const int *bc_type = cs_glob_bc_type;
  cs_real_2_t *i_f_face_factor = nullptr;
  cs_real_t *b_f_face_factor = nullptr;

  /* Local variables */

  cs_real_t *df_limiter = nullptr;

  int df_limiter_id = eqp.diffusion_limiter_id;
  if (df_limiter_id > -1)
    df_limiter = cs_field_by_id(df_limiter_id)->val;

  /* Discontinuous porous treatment */
  if (porous_vel) {
    i_f_face_factor = fvq->i_f_face_factor;
    b_f_face_factor = fvq->b_f_face_factor;
  }

  const int f_id = (f != nullptr) ? f->id : -1;

  const var_t *coface = nullptr;
  const b_t *cofbce = nullptr;

  cs_real_t  *v_slope_test = cs_get_v_slope_test(f_id, eqp);

  /* Parallel or device dispatch */
  cs_dispatch_sum_type_t i_sum_type
    = ctx.get_parallel_for_i_faces_sum_type(m);
  cs_dispatch_sum_type_t b_sum_type
    = ctx.get_parallel_for_b_faces_sum_type(m);

  /*==========================================================================*/

  /* Initialization */

  cs_alloc_mode_t amode = ctx.alloc_mode();

  /* Handle cases where only the previous values (already synchronized)
     or current values are provided */

  if (pvar != nullptr && halo != nullptr) {
    cs_halo_sync_r(m->halo, CS_HALO_STANDARD, ctx.use_gpu(), pvar);
  }
  if (pvara == nullptr)
    pvara = (const var_t *)pvar;

  const var_t *_pvar = (pvar != nullptr) ? (const var_t *)pvar : pvara;

  /* Slope limiters */

  if (eqp.verbosity >= 2) {
    if (ischcp == 1) {
      bft_printf
        (
         _(" %s: Convection in centered blending with %f percent of upwind\n"),
         var_name, (1.-blencp)*100.);
    }
    else {
      bft_printf
        (
         _(" %s: Convection in 2nd order blending with %f percent of upwind\n"),
         var_name, (1.-blencp)*100.);
    }
  }

  bool pure_upwind = (blencp > 0.) ? false : true;

  /* Compute the balance with reconstruction */

  rgrad_t *grdpa = nullptr;
  rgrad_t *gradup = nullptr;

  if (pure_upwind == false) {

    /* Compute uncentered gradient grdpa for the slope test */
    if (isstpp == 0) {
      CS_MALLOC_HD(grdpa, n_cells_ext, rgrad_t, amode);

      cs_slope_test_gradient_strided<stride>(ctx,
                                             (const rgrad_t *)grad,
                                             grdpa,
                                             _pvar,
                                             val_f,
                                             i_massflux);
    }

    /* Pure SOLU scheme */
    if (ischcp == 2) {
      CS_MALLOC_HD(gradup, n_cells_ext, rgrad_t, cs_alloc_mode);

      cs_upwind_gradient_strided(ctx,
                                 inc,
                                 CS_HALO_STANDARD,//halo_type,
                                 bc_coeffs,
                                 i_massflux,
                                 b_massflux,
                                 _pvar,
                                 gradup);
    }
  }

  /* ======================================================================
     Contribution from interior faces
     ======================================================================*/

  short *i_upwind = nullptr;
  if (eqp.verbosity >= 2 && pure_upwind == false) {
    CS_MALLOC_HD(i_upwind, n_i_faces, short, cs_alloc_mode);
    ctx.parallel_for(n_i_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {
      i_upwind[face_id] = 0;
    });
    ctx.wait();
  }

  ctx.wait();

  /* Pure upwind flux
     ================ */

  if (pure_upwind) {

    ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

      cs_lnum_t c_id0 = i_face_cells[face_id][0];
      cs_lnum_t c_id1 = i_face_cells[face_id][1];

      cs_real_t fluxi[stride], fluxj[stride];
      cs_real_t _pi[stride], _pj[stride];

      const var_t &pvar_i = _pvar[c_id0];
      const var_t &pvar_j = _pvar[c_id1];

      for (cs_lnum_t i = 0; i < stride; i++) {
        _pi[i]  = _pvar[c_id0][i];
        _pj[i]  = _pvar[c_id1][i];
      }

      /* Scaling due to mass balance in porous modelling */
      if (porous_vel) {
        const cs_nreal_t *n = i_face_u_normal[face_id];
        cs_math_3_normal_scaling(n, i_f_face_factor[face_id][0], _pi);
        cs_math_3_normal_scaling(n, i_f_face_factor[face_id][1], _pj);
      }

      // Convective flux (pif == _pi, pjf == _pj as we are upwind)

      cs_real_t _i_massflux = i_massflux[face_id];
      // signbit true if negative
      cs_real_t flui = (signbit(_i_massflux)) ? 0. : _i_massflux;
      cs_real_t fluj = (signbit(_i_massflux)) ? _i_massflux : 0.;

      for (cs_lnum_t isou = 0; isou < stride; isou++) {
        fluxi[isou] =   thetap*(flui*_pi[isou] + fluj*_pj[isou])
                      - imasac*_i_massflux*pvar_i[isou];
        fluxj[isou] =   thetap*(flui*_pi[isou] + fluj*_pj[isou])
                      - imasac*_i_massflux*pvar_j[isou];
      }

      /* Saving values at faces, if needed */
      if (i_pvar != nullptr) {
        if (i_massflux[face_id] >= 0.) {
          for (cs_lnum_t i = 0; i < stride; i++)
            i_pvar[face_id][i] += thetap * _pi[i];
        }
        else {
          for (cs_lnum_t i = 0; i < stride; i++)
            i_pvar[face_id][i] += thetap * _pj[i];
        }
      }

      for (cs_lnum_t isou = 0; isou < stride; isou++)
        fluxi[isou] *= -1;  /* For subtraction in dispatch sum */

      if (c_id0 < n_cells)
        cs_dispatch_sum<stride>(rhs[c_id0], fluxi, i_sum_type);
      if (c_id1 < n_cells)
        cs_dispatch_sum<stride>(rhs[c_id1], fluxj, i_sum_type);
    });
  }

  /* Flux with no slope test
     ======================= */

  else if (isstpp == 1) {

    const cs_real_t *hybrid_blend = nullptr;
    if (CS_F_(hybrid_blend) != nullptr)
      hybrid_blend = CS_F_(hybrid_blend)->val;

    switch(ischcp) {
    case 0:
      [[fallthrough]];
    case 1:
      [[fallthrough]];
    case 2:
      [[fallthrough]];
    case 3:
      ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

        cs_lnum_t c_id0 = i_face_cells[face_id][0];
        cs_lnum_t c_id1 = i_face_cells[face_id][1];

        cs_real_t fluxi[stride], fluxj[stride];
        for (cs_lnum_t isou = 0; isou < stride; isou++) {
          fluxi[isou] = 0;
          fluxj[isou] = 0;
        }

        cs_real_t pip[stride], pjp[stride];
        cs_real_t pif[stride], pjf[stride];
        cs_real_t _pi[stride], _pj[stride];

        const var_t &pvar_i = _pvar[c_id0];
        const var_t &pvar_j = _pvar[c_id1];

        for (cs_lnum_t i = 0; i < stride; i++) {
          _pi[i]  = _pvar[c_id0][i];
          _pj[i]  = _pvar[c_id1][i];
        }

        /* Scaling due to mass balance in porous modelling */
        if (porous_vel) {
          const cs_nreal_t *n = i_face_u_normal[face_id];
          cs_math_3_normal_scaling(n, i_f_face_factor[face_id][0], _pi);
          cs_math_3_normal_scaling(n, i_f_face_factor[face_id][1], _pj);
        }

        if (ircflp == 1) {
          T bldfrp = T{1};
          if (df_limiter != nullptr)
            bldfrp = cs::max(cs::min(df_limiter[c_id0], df_limiter[c_id1]),
                             0.);

          T recoi[stride], recoj[stride];
          cs_i_compute_quantities_strided<stride>(bldfrp,
                                                  diipf[face_id],
                                                  djjpf[face_id],
                                                  grad[c_id0],
                                                  grad[c_id1],
                                                  _pi, _pj,
                                                  recoi, recoj,
                                                  pip, pjp);

          if (bounds != nullptr) {
            cs_clip_quantity_strided<stride>(bounds[c_id0], _pi, pip);
            cs_clip_quantity_strided<stride>(bounds[c_id1], _pj, pjp);
          }
        }
        else {
          for (cs_lnum_t isou = 0; isou < stride; isou++) {
            pip[isou] = _pi[isou];
            pjp[isou] = _pj[isou];
          }
        }

        const cs_real_t *cell_ceni = cell_cen[c_id0];
        const cs_real_t *cell_cenj = cell_cen[c_id1];
        const cs_real_t w_f = weight[face_id];

        if (ischcp == 0) {

          /* Second order (legacy SOLU)
             -------------------------- */

          cs_solu_f_val_strided<stride>(cell_ceni,
                                        i_face_cog[face_id],
                                        grad[c_id0],
                                        _pi,
                                        pif);
          cs_solu_f_val_strided<stride>(cell_cenj,
                                        i_face_cog[face_id],
                                        grad[c_id1],
                                        _pj,
                                        pjf);

        }
        else if (ischcp == 1) {

          /* Centered
             --------*/

          for (cs_lnum_t isou = 0; isou < stride; isou++) {
            pif[isou] = w_f*pip[isou] + (1.-w_f)*pjp[isou];
            pjf[isou] = pif[isou];
          }

        }
        else if (ischcp == 2) {

          /* Original SOLU
             ------------- */

          cs_solu_f_val_strided<stride>(cell_ceni,
                                        i_face_cog[face_id],
                                        gradup[c_id0],
                                        _pi,
                                        pif);
          cs_solu_f_val_strided<stride>(cell_cenj,
                                        i_face_cog[face_id],
                                        gradup[c_id1],
                                        _pj,
                                        pjf);

        }
        else if (ischcp == 3) {

          /* turbulence blending */

          cs_real_t hybrid_blend_interp
            = cs::min(hybrid_blend[c_id0], hybrid_blend[c_id1]);

          /* Centered
             -------- */

          for (cs_lnum_t isou = 0; isou < stride; isou++) {
            pif[isou] = w_f*pip[isou] + (1.-w_f)*pjp[isou];
            pjf[isou] = pif[isou];
          }

          /* SOLU
             -----*/
          cs_real_t pif_up[stride], pjf_up[stride];

          cs_solu_f_val_strided<stride>(cell_ceni,
                                        i_face_cog[face_id],
                                        grad[c_id0],
                                        _pi,
                                        pif_up);
          cs_solu_f_val_strided<stride>(cell_cenj,
                                        i_face_cog[face_id],
                                        grad[c_id1],
                                        _pj,
                                        pjf_up);

          for (cs_lnum_t isou = 0; isou < stride; isou++) {
            pif[isou] =         hybrid_blend_interp *pif[isou]
                        + (1. - hybrid_blend_interp)*pif_up[isou];
            pjf[isou] =         hybrid_blend_interp *pjf[isou]
                        + (1. - hybrid_blend_interp)*pjf_up[isou];
          }
        }

        /* Blending
           --------*/

        for (cs_lnum_t isou = 0; isou < stride; isou++) {
          pif[isou] = blencp*(pif[isou])+(1.-blencp)*_pi[isou];
          pjf[isou] = blencp*(pjf[isou])+(1.-blencp)*_pj[isou];
        }

        // Convective flux

        cs_real_t _i_massflux = i_massflux[face_id];
        // signbit true if negative
        cs_real_t flui = (signbit(_i_massflux)) ? 0. : _i_massflux;
        cs_real_t fluj = (signbit(_i_massflux)) ? _i_massflux : 0.;

        for (cs_lnum_t isou = 0; isou < stride; isou++) {
          fluxi[isou] +=   thetap*(flui*pif[isou] + fluj*pjf[isou])
                         - imasac*_i_massflux*pvar_i[isou];
          fluxj[isou] +=   thetap*(flui*pif[isou] + fluj*pjf[isou])
                         - imasac*_i_massflux*pvar_j[isou];
        }

        /* Save values at internal faces, if needed */
        if (i_pvar != nullptr) {
          if (i_massflux[face_id] >= 0.) {
            for (cs_lnum_t i = 0; i < stride; i++)
              i_pvar[face_id][i] += thetap * pif[i];
          }
          else {
            for (cs_lnum_t i = 0; i < stride; i++)
              i_pvar[face_id][i] += thetap * pjf[i];
          }
        }

        for (cs_lnum_t isou = 0; isou < stride; isou++)
          fluxi[isou] *= -1;  /* For subtraction in dispatch sum */

        if (c_id0 < n_cells)
          cs_dispatch_sum<stride>(rhs[c_id0], fluxi, i_sum_type);
        if (c_id1 < n_cells)
          cs_dispatch_sum<stride>(rhs[c_id1], fluxj, i_sum_type);
      });
      break;

    default:
      bft_error(__FILE__, __LINE__, 0,
                _("Invalid value of ischcv with isstpp == 1:\n"
                  "0, 1 or 3 expected, %d here."), ischcp);
    }
  }

  /* Flux with slope test
     ==================== */

  else {

    switch(ischcp) {
    case 0:
      [[fallthrough]];
    case 1:
      [[fallthrough]];
    case 2:
      ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

        cs_lnum_t c_id0 = i_face_cells[face_id][0];
        cs_lnum_t c_id1 = i_face_cells[face_id][1];

        cs_real_t fluxi[stride], fluxj[stride];
        for (cs_lnum_t isou = 0; isou < stride; isou++) {
          fluxi[isou] = 0;
          fluxj[isou] = 0;
        }
        cs_real_t pip[stride], pjp[stride];
        cs_real_t pif[stride], pjf[stride];
        bool upwind_switch = false;
        cs_real_t _pi[stride], _pj[stride];

        const var_t &pvar_i = _pvar[c_id0];
        const var_t &pvar_j = _pvar[c_id1];

        for (cs_lnum_t i = 0; i < stride; i++) {
          _pi[i]  = _pvar[c_id0][i];
          _pj[i]  = _pvar[c_id1][i];
        }

        /* Scaling due to mass balance in porous modelling */
        if (porous_vel) {
          const cs_nreal_t *n = i_face_u_normal[face_id];
          cs_math_3_normal_scaling(n, i_f_face_factor[face_id][0], _pi);
          cs_math_3_normal_scaling(n, i_f_face_factor[face_id][1], _pj);
        }

        if (ircflp == 1) {
          T bldfrp = T{1};
          if (df_limiter != nullptr)
            bldfrp = cs::max(cs::min(df_limiter[c_id0], df_limiter[c_id1]),
                             0.);

          T recoi[stride], recoj[stride];
          cs_i_compute_quantities_strided<stride>(bldfrp,
                                                  diipf[face_id],
                                                  djjpf[face_id],
                                                  grad[c_id0],
                                                  grad[c_id1],
                                                  _pi, _pj,
                                                  recoi, recoj,
                                                  pip, pjp);

          if (bounds != nullptr) {
            cs_clip_quantity_strided<stride>(bounds[c_id0], _pi, pip);
            cs_clip_quantity_strided<stride>(bounds[c_id1], _pj, pjp);
          }
        }
        else {
          for (cs_lnum_t isou = 0; isou < stride; isou++) {
            pip[isou] = _pi[isou];
            pjp[isou] = _pj[isou];
          }
        }

        const cs_real_t *cell_ceni = cell_cen[c_id0];
        const cs_real_t *cell_cenj = cell_cen[c_id1];
        const cs_real_t w_f = weight[face_id];

        T testij, tesqck;

        const rgrad_t &gradi = grad[c_id0];
        const rgrad_t &gradj = grad[c_id1];

        cs_slope_test_strided<stride>(_pi, _pj,
                                      i_dist[face_id],
                                      i_face_u_normal[face_id],
                                      gradi, gradj,
                                      grdpa[c_id0], grdpa[c_id1],
                                      i_massflux[face_id],
                                      &testij, &tesqck);

        /* Second order (legacy SOLU) */

        if (ischcp == 0) {
          for (cs_lnum_t isou = 0; isou < stride; isou++) {
            cs_solu_f_val(cell_ceni,
                          i_face_cog[face_id],
                          gradi[isou],
                          _pi[isou],
                          &pif[isou]);
            cs_solu_f_val(cell_cenj,
                          i_face_cog[face_id],
                          gradj[isou],
                          _pj[isou],
                          &pjf[isou]);
          }
        }

        /* Centered */

        else if (ischcp == 1) {
          for (cs_lnum_t isou = 0; isou < stride; isou++) {
            cs_centered_f_val(w_f,
                              pip[isou], pjp[isou],
                              &pif[isou]);
            cs_centered_f_val(w_f,
                              pip[isou], pjp[isou],
                              &pjf[isou]);
          }
        }

        /* Original SOLU */

        else if (ischcp == 2) {
          const rgrad_t &grad_up_i = gradup[c_id0];
          const rgrad_t &grad_up_j = gradup[c_id1];

          for (cs_lnum_t isou = 0; isou < stride; isou++) {
            cs_solu_f_val(cell_ceni,
                          i_face_cog[face_id],
                          grad_up_i[isou],
                          _pi[isou],
                          &pif[isou]);
            cs_solu_f_val(cell_cenj,
                          i_face_cog[face_id],
                          grad_up_j[isou],
                          _pj[isou],
                          &pjf[isou]);
          }
        }

        /* Slope test activated: percentage of upwind */
        if (cs::min(tesqck, testij) <= T{0}) {
          cs_blend_f_val_strided<stride>(blend_st, _pi, pif);
          cs_blend_f_val_strided<stride>(blend_st, _pj, pjf);

          upwind_switch = true;
        }

        /* Blending */

        cs_blend_f_val_strided<stride>(blencp, _pi, pif);
        cs_blend_f_val_strided<stride>(blencp, _pj, pjf);

        // Convective flux

        cs_real_t _i_massflux = i_massflux[face_id];
        // signbit true if negative
        cs_real_t flui = (signbit(_i_massflux)) ? 0. : _i_massflux;
        cs_real_t fluj = (signbit(_i_massflux)) ? _i_massflux : 0.;

        for (cs_lnum_t isou = 0; isou < stride; isou++) {
          fluxi[isou] +=   thetap*(flui*pif[isou] + fluj*pjf[isou])
                         - imasac*_i_massflux*pvar_i[isou];
          fluxj[isou] +=   thetap*(flui*pif[isou] + fluj*pjf[isou])
                         - imasac*_i_massflux*pvar_j[isou];
        }

        if (upwind_switch) {
          if (i_upwind != nullptr && c_id0 < n_cells) {
            i_upwind[face_id] = 1;
          }

          if (v_slope_test != nullptr) {
            cs_real_t q_d_vol_ii
              =   std::abs(i_massflux[face_id])
                * cs_mq_cell_vol_inv(c_id0, c_disable_flag, cell_vol);
            cs_real_t q_d_vol_jj
              =   std::abs(i_massflux[face_id])
                * cs_mq_cell_vol_inv(c_id1, c_disable_flag, cell_vol);

            cs_dispatch_sum(&v_slope_test[c_id0], q_d_vol_ii, i_sum_type);
            cs_dispatch_sum(&v_slope_test[c_id1], q_d_vol_jj, i_sum_type);
          }
        }

        /* Save values at internal faces, if needed */
        if (i_pvar != nullptr) {
          if (i_massflux[face_id] >= 0.) {
            for (cs_lnum_t i = 0; i < stride; i++)
              i_pvar[face_id][i] += thetap * pif[i];
          }
          else {
            for (cs_lnum_t i = 0; i < stride; i++)
              i_pvar[face_id][i] += thetap * pjf[i];
          }
        }

        for (cs_lnum_t isou = 0; isou < stride; isou++)
          fluxi[isou] *= -1;  /* For subtraction in dispatch sum */

        if (c_id0 < n_cells)
          cs_dispatch_sum<stride>(rhs[c_id0], fluxi, i_sum_type);
        if (c_id1 < n_cells)
          cs_dispatch_sum<stride>(rhs[c_id1], fluxj, i_sum_type);
      });
      break;

    default:
      bft_error(__FILE__, __LINE__, 0,
                _("invalid value of ischcv"));

    }

  } /* pure upwind, without slope test, with slope test */

  ctx.wait();

  if (eqp.verbosity >= 2) {
    cs_gnum_t n_upwind = 0;

    if (i_upwind != nullptr) {
      n_upwind = cs::algorithm::count_reduce_sum(ctx, n_i_faces, i_upwind);
      cs_parall_counter(&n_upwind, 1);
    }
    else if (pure_upwind)
      n_upwind = m->n_g_i_faces;

    bft_printf(_(" %s: %llu Faces with upwind on %llu interior faces\n"),
               var_name, (unsigned long long)n_upwind,
               (unsigned long long)m->n_g_i_c_faces);

    CS_FREE(i_upwind);
  }

  /* ======================================================================
     Contribution from boundary faces
     ======================================================================*/

  /* Boundary convective fluxes are all computed with an upwind scheme */
  if (icvfli == nullptr) {

    ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

      cs_lnum_t c_id = b_face_cells[face_id];

      cs_real_t fluxi[stride], b_val_g[stride];
      for (cs_lnum_t isou = 0; isou < stride; isou++) {
        fluxi[isou] = 0;
        b_val_g[isou] = val_f[face_id][isou];
      }
      cs_real_t _pi[stride];

      for (cs_lnum_t i = 0; i < stride; i++) {
        _pi[i]  = _pvar[c_id][i];
      }

      /* Scaling due to mass balance in porous modeling */
      if (porous_vel) {
        const cs_nreal_t *n = b_face_u_normal[face_id];
        cs_math_3_normal_scaling(n, b_f_face_factor[face_id], _pi);
      }

      cs_b_upwind_flux_strided<stride>(thetap,
                                       imasac,
                                       bc_type[face_id],
                                       _pi,
                                       _pi, /* no relaxation */
                                       b_massflux[face_id],
                                       b_val_g,
                                       fluxi);

      /* Save values on boundary faces */
      if (b_pvar != nullptr) {
        if (b_massflux[face_id] >= 0.) {
          for (cs_lnum_t i = 0; i < stride; i++)
            b_pvar[face_id][i] += thetap * _pi[i];
        }
        else {
          for (cs_lnum_t i = 0; i < stride; i++) {
            b_pvar[face_id][i] += thetap * b_val_g[i];
          }
        }
      }

      for (cs_lnum_t isou = 0; isou < stride; isou++)
        fluxi[isou] *= -1;  /* For subtraction in dispatch sum */
      cs_dispatch_sum<stride>(rhs[c_id], fluxi, b_sum_type);

    });
  }

  /* Boundary convective flux imposed at some faces (tags in icvfli array) */
  else {

    /* Retrieve the value of the convective flux to be imposed */
    if (f_id != -1) {
      coface = (const var_t *)(f->bc_coeffs->ac);
      cofbce = (const b_t *)(f->bc_coeffs->bc);
    }
    else {
      bft_error(__FILE__, __LINE__, 0,
                _("invalid value of icvfli and f_id"));
    }

    ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

      cs_lnum_t c_id = b_face_cells[face_id];

      cs_real_t fluxi[stride], b_val_g[stride];
      for (cs_lnum_t isou = 0; isou < stride; isou++) {
        fluxi[isou] = 0;
        b_val_g[isou] = val_f[face_id][isou];
      }

      cs_real_t pip[stride], _pi[stride];
      for (cs_lnum_t i = 0; i < stride; i++) {
        _pi[i]  = _pvar[c_id][i];
      }

      /* Scaling due to mass balance in porous modelling */
      if (porous_vel) {
        const cs_nreal_t *n = b_face_u_normal[face_id];
        cs_math_3_normal_scaling(n, b_f_face_factor[face_id], _pi);
      }

      {
        T bldfrp = (T)ircflb;
        if (df_limiter != nullptr && ircflb > 0)
          bldfrp = cs::max(df_limiter[c_id], 0.);

        cs_b_cd_unsteady_strided<stride>(bldfrp,
                                         diipb[face_id],
                                         grad[c_id],
                                         _pi,
                                         pip);
      }

      cs_b_imposed_conv_flux_strided<stride>(thetap,
                                             imasac,
                                             inc,
                                             bc_type[face_id],
                                             icvfli[face_id],
                                             _pi,
                                             _pi, /* no relaxation */
                                             pip,
                                             coface[face_id],
                                             cofbce[face_id],
                                             b_massflux[face_id],
                                             b_val_g,
                                             fluxi);

      /* Saving velocity on boundary faces if needed */
      if (b_pvar != nullptr) {
        if (b_massflux[face_id] >= 0.) {
          for (cs_lnum_t i = 0; i < stride; i++)
            b_pvar[face_id][i] += thetap * _pi[i];
        }
        else {
          for (cs_lnum_t i = 0; i < stride; i++) {
            b_pvar[face_id][i] += thetap * b_val_g[i];
          }
        }
      }

      for (cs_lnum_t isou = 0; isou < stride; isou++)
        fluxi[isou] *= -1;  /* For subtraction in dispatch sum */
      cs_dispatch_sum<stride>(rhs[c_id], fluxi, b_sum_type);

    });

  }

  ctx.wait();

  /* Free memory */
  CS_FREE(grdpa);
  CS_FREE(gradup);

  if (cs_glob_timer_kernels_flag > 0) {
    std::chrono::high_resolution_clock::time_point
      t_stop = std::chrono::high_resolution_clock::now();

    std::chrono::microseconds elapsed;
    printf("%d: %s<%d>", cs_glob_rank_id, __func__, stride);

    elapsed = std::chrono::duration_cast
                <std::chrono::microseconds>(t_stop - t_start);
    printf(", total = %ld\n", elapsed.count());
  }
}

/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*============================================================================
 * Semi-private function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Adust bounds if rc_clip_factor < or > 1, and check bounds
 * if required by verbosity level or postprocessing.
 *
 * parameters:
 *   ctx            <-> dispatch context
 *   var_name       <-- associated variable name
 *   eqp            <-- equation parameters
 *   face_gradient  <-- use face averaged gradient (instead of cell gradient)
 *                      for reconstruction
 *   ircflb         <-- if > 0, reconstruction at boundary faces
 *   m              <-- pointer to associated mesh structure
 *   fvq            <-- pointer to associated finite volume quantities
 *   ircflu         <-- 1 if reconstruction should be done at boundaries
 *   pvar           <-- variable
 *   grad           <-- gradient of pvar (du/dx_j : grad[][j])
 *   df_limiter     <-- optional reconstruction limiter factor, or null
 *   bounds         <-> variable bounds (min, max)
 */
/*----------------------------------------------------------------------------*/

template <typename T>
void
cs_convection_diffusion_adjust_and_check_bounds_scalar
(
  cs_dispatch_context         &ctx,
  const char                  *var_name,
  const cs_equation_param_t   &eqp,
  bool                         face_gradient,
  int                          ircflb,
  const cs_mesh_t              *m,
  const cs_mesh_quantities_t   *fvq,
  const cs_real_t              *restrict pvar,
  const T                     (*restrict grad)[3],
  const cs_real_t              *df_limiter,
  cs_real_t                   (*restrict bounds)[2]
)
{
  bool no_op = true;

  /* Adjust bounds of reconstruction clip factor is >= 0 and != 1. */

  if (eqp.rc_clip_factor < 1 || eqp.rc_clip_factor > 1) {
    cs_real_t rc_clip_factor = eqp.rc_clip_factor;
    no_op = false;

    ctx.parallel_for(m->n_cells_with_ghosts,
                     [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      cs_real_t var_i = pvar[c_id];
      cs_real_t d_min = bounds[c_id][0] - var_i;
      cs_real_t d_max = bounds[c_id][1] - var_i;
      bounds[c_id][0] = var_i + d_min*rc_clip_factor;
      bounds[c_id][1] = var_i + d_max*rc_clip_factor;
    });
  }

  cs_field_t *f_cr
    = cs_field_by_composite_name_try("algo:reconstruction_clip_ratio",
                                     var_name);
  cs_real_t *c_ratio = (f_cr != nullptr) ? f_cr->val : nullptr;

  if (bounds != nullptr && (f_cr != nullptr || eqp.verbosity >= 2)) {
    no_op = false;
    if (face_gradient)
      _reconstruction_check_bounds_scalar<true>
        (var_name, eqp.verbosity,
         m, fvq, cs_glob_mesh_adjacencies,
         ircflb,
         pvar, grad, bounds, df_limiter,
         c_ratio);
    else
      _reconstruction_check_bounds_scalar<false>
        (var_name, eqp.verbosity,
         m, fvq, cs_glob_mesh_adjacencies,
         ircflb,
         pvar, grad, bounds, df_limiter,
         c_ratio);
  }

  if (no_op == false)
    ctx.wait();
}

// Force instanciation

template void
cs_convection_diffusion_adjust_and_check_bounds_scalar
(
  cs_dispatch_context         &ctx,
  const char                  *var_name,
  const cs_equation_param_t   &eqp,
  bool                         face_gradient,
  int                          ircflb,
  const cs_mesh_t              *m,
  const cs_mesh_quantities_t   *fvq,
  const cs_real_t              *restrict pvar,
  const double                (*restrict grad)[3],
  const cs_real_t              *df_limiter,
  cs_real_t                   (*restrict bounds)[2]
);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Adust bounds if rc_clip_factor < or > 1, and check bounds
 * if required by verbosity level or postprocessing.
 *
 * template parameters:
 *   stride        3 for vectors, 6 for symmetric tensors
 *
 * parameters:
 *   ctx            <-> dispatch context
 *   var_name       <-- associated variable name
 *   eqp            <-- equation parameters
 *   face_gradient  <-- use face averaged gradient (instead of cell gradient)
 *                      for reconstruction
 *   ircflb         <-- if > 0, reconstruction at boundary faces
 *   m              <-- pointer to associated mesh structure
 *   fvq            <-- pointer to associated finite volume quantities
 *   ircflu         <-- 1 if reconstruction should be done at boundaries
 *   grad           <-> gradient of pvar (du/dx_j : grad[][j])
 *   df_limiter     <-- optional reconstruction limiter factor, or null
 *   bounds         <-- bounds of pvar in neighboring cells
 *                      - square distance to ref, square norm for vector
 *                      - square distance to ref for tensor
 */
/*----------------------------------------------------------------------------*/

template <cs_lnum_t stride, typename T>
void
cs_convection_diffusion_adjust_and_check_bounds_strided
(
  cs_dispatch_context         &ctx,
  const char                  *var_name,
  const cs_equation_param_t   &eqp,
  bool                         face_gradient,
  int                          ircflb,
  const cs_mesh_t              *m,
  const cs_mesh_quantities_t   *fvq,
  const T                     (*restrict grad)[stride][3],
  const cs_real_t              *df_limiter,
  cs_real_t                    *restrict bounds
)
{
  bool no_op = true;

  /* Adjust bounds of reconstruction clip factor is >= 0 and != 1. */

  if (eqp.rc_clip_factor < 1 || eqp.rc_clip_factor > 1) {
    cs_real_t rc_clip_factor = eqp.rc_clip_factor;
    no_op = false;

    ctx.parallel_for(m->n_cells_with_ghosts,
                     [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      bounds[c_id] *= rc_clip_factor;
    });
  }

  cs_field_t *f_cr
    = cs_field_by_composite_name_try("algo:reconstruction_clip_ratio",
                                     var_name);
  cs_real_t *c_ratio = (f_cr != nullptr) ? f_cr->val : nullptr;

  if (bounds != nullptr && (f_cr != nullptr || eqp.verbosity >= 2)) {
    no_op = false;
    if (face_gradient)
      _reconstruction_check_bounds_strided<stride, true>
        (var_name, eqp.verbosity,
         m, fvq, cs_glob_mesh_adjacencies,
         ircflb,
         grad, bounds, df_limiter,
         c_ratio);
    else
      _reconstruction_check_bounds_strided<stride, false>
        (var_name, eqp.verbosity,
         m, fvq, cs_glob_mesh_adjacencies,
         ircflb,
         grad, bounds, df_limiter,
         c_ratio);
  }

  if (no_op == false)
    ctx.wait();
}

// Force instanciation

template void
cs_convection_diffusion_adjust_and_check_bounds_strided
(
  cs_dispatch_context         &ctx,
  const char                  *var_name,
  const cs_equation_param_t   &eqp,
  bool                         face_gradient,
  int                          ircflb,
  const cs_mesh_t              *m,
  const cs_mesh_quantities_t   *fvq,
  const double                (*restrict grad)[6][3],
  const cs_real_t              *df_limiter,
  cs_real_t                    *restrict bounds
);

template void
cs_convection_diffusion_adjust_and_check_bounds_strided
(
  cs_dispatch_context         &ctx,
  const char                  *var_name,
  const cs_equation_param_t   &eqp,
  bool                         face_gradient,
  int                          ircflb,
  const cs_mesh_t              *m,
  const cs_mesh_quantities_t   *fvq,
  const double                (*restrict grad)[3][3],
  const cs_real_t              *df_limiter,
  cs_real_t                    *restrict bounds
);

template void
cs_convection_diffusion_adjust_and_check_bounds_strided
(
  cs_dispatch_context         &ctx,
  const char                  *var_name,
  const cs_equation_param_t   &eqp,
  bool                         face_gradient,
  int                          ircflb,
  const cs_mesh_t              *m,
  const cs_mesh_quantities_t   *fvq,
  const float                 (*restrict grad)[6][3],
  const cs_real_t              *df_limiter,
  cs_real_t                    *restrict bounds
);

template void
cs_convection_diffusion_adjust_and_check_bounds_strided
(
  cs_dispatch_context         &ctx,
  const char                  *var_name,
  const cs_equation_param_t   &eqp,
  bool                         face_gradient,
  int                          ircflb,
  const cs_mesh_t              *m,
  const cs_mesh_quantities_t   *fvq,
  const float                 (*restrict grad)[3][3],
  const cs_real_t              *df_limiter,
  cs_real_t                    *restrict bounds
);

/*============================================================================
 * Public function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------
 * Return pointer to slope test indicator field values if active.
 *
 * parameters:
 *   f_id  <-- field id (or -1)
 *   eqp   <-- equation parameters
 *
 * return:
 *   pointer to local values array, or nullptr;
 *----------------------------------------------------------------------------*/

cs_real_t *
cs_get_v_slope_test(int                        f_id,
                    const cs_equation_param_t  eqp)
{
  const int iconvp = eqp.iconv;
  const int isstpp = eqp.isstpc;
  const double blencp = eqp.blencv;

  cs_real_t  *v_slope_test = nullptr;

  if (f_id > -1 && iconvp > 0 && blencp > 0. && isstpp == 0) {

    static int _k_slope_test_f_id = -1;

    cs_field_t *f = cs_field_by_id(f_id);

    int f_track_slope_test_id = -1;

    if (_k_slope_test_f_id < 0)
      _k_slope_test_f_id = cs_field_key_id_try("slope_test_upwind_id");
    if (_k_slope_test_f_id > -1 && isstpp == 0)
      f_track_slope_test_id = f->get_key_int(_k_slope_test_f_id);

    if (f_track_slope_test_id > -1)
      v_slope_test = (cs_field_by_id(f_track_slope_test_id))->val;

    if (v_slope_test != nullptr) {
      cs_arrays_set_value<cs_real_t, 1>
        (cs_glob_mesh->n_cells_with_ghosts, 0., v_slope_test);
    }

  }

  return v_slope_test;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the beta blending coefficient of the
 * beta limiter (ensuring preservation of a given min/max pair of values).
 *
 * \param[in]     f_id         field id
 * \param[in]     inc          "not an increment" flag
 * \param[in]     rovsdt       rho * volume / dt
 */
/*----------------------------------------------------------------------------*/

void
cs_beta_limiter_building(int                   f_id,
                         int                   inc,
                         const cs_real_t       rovsdt[])
{
  /* Parallel or device dispatch */
  cs_dispatch_context ctx;

  /* Get options from the field */

  cs_field_t *f = cs_field_by_id(f_id);
  const cs_equation_param_t *eqp = cs_field_get_equation_param_const(f);

  if (eqp->isstpc != 2)
    return;

  const cs_mesh_t *m = cs_glob_mesh;
  const cs_halo_t *halo = m->halo;
  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;

  cs_real_t* cv_limiter = cs_field_by_id(eqp->convection_limiter_id)->val;

  cs_real_t *denom_inf, *num_inf, *denom_sup, *num_sup;
  CS_MALLOC_HD(denom_inf, n_cells_ext, cs_real_t, cs_alloc_mode);
  CS_MALLOC_HD(denom_sup, n_cells_ext, cs_real_t, cs_alloc_mode);
  CS_MALLOC_HD(num_inf,   n_cells_ext, cs_real_t, cs_alloc_mode);
  CS_MALLOC_HD(num_sup,   n_cells_ext, cs_real_t, cs_alloc_mode);

  /* computation of the denominator for the inferior and upper bound */

  _beta_limiter_denom(f,
                      ctx,
                      eqp,
                      inc,
                      denom_inf,
                      denom_sup);

  /* computation of the numerator for the inferior and upper bound */

  _beta_limiter_num(f,
                    ctx,
                    eqp,
                    inc,
                    rovsdt,
                    num_inf,
                    num_sup);

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {

    /* Treatment of the lower bound */
    cs_real_t beta_inf;
    if (denom_inf[c_id] <= num_inf[c_id]) {
      beta_inf = 1.;
    }
    else if (denom_inf[c_id] <= cs::abs(num_inf[c_id])) {
      beta_inf = -1.;
    }
    else {
      beta_inf = num_inf[c_id]/denom_inf[c_id]; //FIXME division by 0
      beta_inf = cs::min(beta_inf, 1.);
    }

    /* Treatment of the upper bound */
    cs_real_t beta_sup;
    if (denom_sup[c_id] <= num_sup[c_id]) {
      beta_sup = 1.;
    }
    else if (denom_sup[c_id] <= cs::abs(num_sup[c_id])) {
      beta_sup = -1.;
    }
    else {
      beta_sup = num_sup[c_id]/denom_sup[c_id]; //FIXME division by 0
      beta_sup = cs::min(beta_sup, 1.);
    }

    cv_limiter[c_id] = cs::min(beta_inf, beta_sup);
  });

  ctx.wait();

  /* Synchronize variable */
  if (halo != nullptr)
    cs_halo_sync(halo, CS_HALO_STANDARD, ctx.use_gpu(), cv_limiter);

  CS_FREE(denom_inf);
  CS_FREE(denom_sup);
  CS_FREE(num_inf);
  CS_FREE(num_sup);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add the explicit part of the convection/diffusion terms of a
 * standard transport equation of a scalar field \f$ \varia \f$.
 *
 * More precisely, the right hand side \f$ Rhs \f$ is updated as
 * follows:
 * \f[
 * Rhs = Rhs - \sum_{\fij \in \Facei{\celli}}      \left(
 *        \dot{m}_\ij \left( \varia_\fij - \varia_\celli \right)
 *      - \mu_\fij \gradv_\fij \varia \cdot \vect{S}_\ij  \right)
 * \f]
 *
 * Warning:
 * - \f$ Rhs \f$ has already been initialized before calling bilsc2!
 * - mind the sign minus
 *
 * Please refer to the
 * <a href="../../theory.pdf#bilsc2"><b>bilsc2</b></a> section of the
 * theory guide for more information.
 *
 * \param[in]     f             pointer to field, or null
 * \param[in]     eqp           equation parameters
 * \param[in]     inc           indicator
 *                               - 0 when solving an increment
 *                               - 1 otherwise
 * \param[in]     imasac        take mass accumulation into account?
 * \param[in]     pvar          solved variable
 * \param[in]     icvfli        boundary face indicator array of convection flux
 *                               - 0 upwind scheme (true at all faces if null)
 *                               - 1 imposed flux
 * \param[in]     bc_coeffs     boundary condition structure for the variable
 * \param[in]     i_massflux    mass flux at interior faces
 * \param[in]     b_massflux    mass flux at boundary faces
 * \param[in]     i_visc        \f$ \mu_\fij \dfrac{S_\fij}{\ipf \jpf} \f$
 *                               at interior faces for the r.h.s.
 * \param[in]     b_visc        \f$ \mu_\fib \dfrac{S_\fib}{\ipf \centf} \f$
 *                               at border faces for the r.h.s.
 * \param[in]     c_weight      diffusion gradient weighting
 * \param[in,out] rhs           right hand side \f$ \vect{Rhs} \f$
 * \param[in,out] i_flux        interior flux (or nullptr)
 * \param[in,out] b_flux        boundary flux (or nullptr)
 */
/*----------------------------------------------------------------------------*/

void
cs_convection_diffusion_scalar(const cs_field_t           *f,
                               const cs_equation_param_t   eqp,
                               int                         inc,
                               int                         imasac,
                               const cs_real_t            *restrict pvar,
                               const int                   icvfli[],
                               cs_field_bc_coeffs_t       *bc_coeffs,
                               const cs_real_t             i_massflux[],
                               const cs_real_t             b_massflux[],
                               const cs_real_t             i_visc[],
                               const cs_real_t             b_visc[],
                               const cs_real_t            *c_weight,
                               cs_real_t                  *rhs,
                               cs_real_2_t                 i_flux[],
                               cs_real_t                   b_flux[])
{
  if (_convection_diffusion_scheme_version == 90) {
    bool prev_scheme = cs_convection_diffusion_scalar_v9
                         (f, eqp, inc, imasac,
                          pvar, icvfli, bc_coeffs,
                          i_massflux, b_massflux, i_visc, b_visc,
                          c_weight,
                          rhs, i_flux, b_flux);
    if (prev_scheme)
      return;
  }
  CS_PROFILE_FUNC_RANGE();

  std::chrono::high_resolution_clock::time_point t_start;
  if (cs_glob_timer_kernels_flag > 0)
    t_start = std::chrono::high_resolution_clock::now();

  const cs_mesh_t *m = cs_glob_mesh;

  /* Select convection/diffusion operators
     ------------------------------------- */

  if (eqp.idiff && eqp.iconv
      && (eqp.blencv <= 0
          || (   (eqp.ischcv == 0 || eqp.ischcv == 1)
              && (eqp.isstpc >= 0 && eqp.isstpc < 3)))
      && c_weight == nullptr) {

    if (i_flux == nullptr)
      _convection_diffusion_scalar_rc_grad<false, true, false>
        (f, eqp, inc, imasac,
         m->n_i_faces, m->n_b_faces, nullptr, nullptr,
         pvar,
         icvfli,
         bc_coeffs,
         i_massflux, b_massflux,
         i_visc, b_visc, nullptr,
         rhs, i_flux, b_flux);
    else
      _convection_diffusion_scalar_rc_grad<false, true, true>
        (f, eqp, inc, imasac,
         m->n_i_faces, m->n_b_faces, nullptr, nullptr,
         pvar,
         icvfli,
         bc_coeffs,
         i_massflux, b_massflux,
         i_visc, b_visc, nullptr,
         rhs, i_flux, b_flux);

  }

  else {

    if (eqp.idiff) {
      if (i_flux == nullptr)
        _diffusion_scalar<true, false>
          (f, eqp, inc,
           m->n_i_faces, m->n_b_faces, nullptr, nullptr,
           pvar,
           bc_coeffs,
           i_visc, b_visc, c_weight,
           rhs, i_flux, b_flux);
      else
        _diffusion_scalar<true, true>
          (f, eqp, inc,
           m->n_i_faces, m->n_b_faces, nullptr, nullptr,
           pvar,
           bc_coeffs,
           i_visc, b_visc, c_weight,
           rhs, i_flux, b_flux);
    }

    if (eqp.iconv) {
      if (i_flux == nullptr)
        _convection_scalar<false, true, false>
          (f, eqp, inc, imasac,
           m->n_i_faces, m->n_b_faces, nullptr, nullptr,
           pvar,
           icvfli,
           bc_coeffs,
           i_massflux, b_massflux, nullptr,
           rhs, i_flux, b_flux);
      else
        _convection_scalar<false, true, true>
          (f, eqp, inc, imasac,
           m->n_i_faces, m->n_b_faces, nullptr, nullptr,
           pvar,
           icvfli,
           bc_coeffs,
           i_massflux, b_massflux, nullptr,
           rhs, i_flux, b_flux);
    }

  }

  if (cs_glob_timer_kernels_flag > 0) {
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
/*!
 * \brief Add the explicit part of the convection/diffusion terms of a transport
 * equation of a scalar field \f$ \varia \f$ such as the temperature.
 *
 * More precisely, the right hand side \f$ Rhs \f$ is updated as
 * follows:
 * \f[
 * Rhs = Rhs + \sum_{\fij \in \Facei{\celli}}      \left(
 *        C_p\dot{m}_\ij \varia_\fij
 *      - \lambda_\fij \gradv_\fij \varia \cdot \vect{S}_\ij  \right)
 * \f]
 *
 * \warning \f$ Rhs \f$ must have been initialized before calling this function!
 * \warning The ghost cell values of pvar must already have been synchronized.
 *
 * \param[in]     f             pointer to field, or null
 * \param[in]     eqp           equation parameters)
 * \param[in]     inc           indicator
 *                               - 0 when solving an increment
 *                               - 1 otherwise
 * \param[in]     imasac        take mass accumulation into account?
 * \param[in]     pvar          solved variable
 * \param[in]     bc_coeffs     boundary condition structure for the variable
 * \param[in]     i_massflux    mass flux at interior faces
 * \param[in]     b_massflux    mass flux at boundary faces
 * \param[in]     i_visc        \f$ \mu_\fij \dfrac{S_\fij}{\ipf \jpf} \f$
 *                               at interior faces for the r.h.s.
 * \param[in]     b_visc        \f$ \mu_\fib \dfrac{S_\fib}{\ipf \centf} \f$
 *                               at border faces for the r.h.s.
 * \param[in]     c_weight      diffusion gradient weighting
 * \param[in]     xcpp          array of specific heat (\f$ C_p \f$)
 * \param[in,out] rhs           right hand side \f$ \vect{Rhs} \f$
 */
/*----------------------------------------------------------------------------*/

void
cs_convection_diffusion_thermal(const cs_field_t           *f,
                                const cs_equation_param_t   eqp,
                                int                         inc,
                                int                         imasac,
                                const cs_real_t           * pvar,
                                cs_field_bc_coeffs_t       *bc_coeffs,
                                const cs_real_t             i_massflux[],
                                const cs_real_t             b_massflux[],
                                const cs_real_t             i_visc[],
                                const cs_real_t             b_visc[],
                                const cs_real_t            *c_weight,
                                const cs_real_t             xcpp[],
                                cs_real_t        *restrict  rhs)
{
  if (_convection_diffusion_scheme_version == 90) {
    bool prev_scheme = cs_convection_diffusion_thermal_v9
                         (f, eqp, inc, imasac,
                          pvar, bc_coeffs,
                          i_massflux, b_massflux, i_visc, b_visc,
                          c_weight, xcpp,
                          rhs);
    if (prev_scheme)
      return;
  }

  const cs_mesh_t *m = cs_glob_mesh;

  CS_PROFILE_FUNC_RANGE();

  if (eqp.idiff && eqp.iconv
      && (eqp.blencv <= 0
          || (   (eqp.ischcv == 0 || eqp.ischcv == 1)
              && (eqp.isstpc >= 0 && eqp.isstpc < 3)))
      && c_weight == nullptr) {

    _convection_diffusion_scalar_rc_grad<true, true, false>
      (f, eqp,
       inc, imasac,
       m->n_i_faces, m->n_b_faces, nullptr, nullptr,
       pvar,
       nullptr, /* icvfli */
       bc_coeffs,
       i_massflux, b_massflux,
       i_visc, b_visc, xcpp,
       rhs, nullptr, nullptr);

  }
  else {

    if (eqp.idiff) {
      _diffusion_scalar<true, false>
        (f, eqp, inc,
         m->n_i_faces, m->n_b_faces, nullptr, nullptr,
         pvar,
         bc_coeffs,
         i_visc, b_visc, c_weight,
         rhs, nullptr, nullptr);
    }

    if (eqp.iconv) {
      _convection_scalar<true, true, false>
        (f, eqp,
         inc, imasac,
         m->n_i_faces, m->n_b_faces, nullptr, nullptr,
         pvar,
         nullptr, /* icvfli */
         bc_coeffs,
         i_massflux, b_massflux, xcpp,
         rhs, nullptr, nullptr);
    }

  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add the explicit part of the convection/diffusion terms of a
 * standard transport equation of a scalar field \f$ \varia \f$.
 *
 * More precisely, the right hand side \f$ Rhs \f$ is updated as
 * follows:
 * \f[
 * Rhs = Rhs - \sum_{\fij \in \Facei{\celli}}      \left(
 *        \dot{m}_\ij \left( \varia_\fij - \varia_\celli \right)
 *      - \mu_\fij \gradv_\fij \varia \cdot \vect{S}_\ij  \right)
 * \f]
 *
 * Warning:
 * - \f$ Rhs \f$ has already been initialized before calling bilsc2!
 * - mind the sign minus
 *
 * Please refer to the
 * <a href="../../theory.pdf#bilsc2"><b>bilsc2</b></a> section of the
 * theory guide for more information.
 *
 * \param[in]     f             pointer to field, or null
 * \param[in]     eqp           equation parameters
 * \param[in]     n_i_faces     number of interior faces
 * \param[in]     n_b_faces     number of boundary faces
 * \param[in]     i_face_ids    interior face ids
 * \param[in]     b_face_ids    boundary face ids
 * \param[in]     pvar          solved variable
 * \param[in]     icvfli        boundary face indicator array of convection flux
 *                               - 0 upwind scheme (true at all faces if null)
 *                               - 1 imposed flux
 * \param[in]     bc_coeffs     boundary condition structure for the variable
 * \param[in]     i_massflux    mass flux at interior faces
 * \param[in]     b_massflux    mass flux at boundary faces
 * \param[in]     i_visc        \f$ \mu_\fij \dfrac{S_\fij}{\ipf \jpf} \f$
 *                               at interior faces for the r.h.s.
 * \param[in]     b_visc        \f$ \mu_\fib \dfrac{S_\fib}{\ipf \centf} \f$
 *                               at border faces for the r.h.s.
 * \param[in]     c_weight      diffusion gradient weighting
 * \param[in]     xcpp          array of specific heat (\f$ C_p \f$), or nullptr
 * \param[in,out] i_flux        interior flux (or nullptr)
 * \param[in,out] b_flux        boundary flux (or nullptr)
 */
/*----------------------------------------------------------------------------*/

void
cs_convection_diffusion_scalar_at_faces
(
  const cs_field_t           *f,
  const cs_equation_param_t   eqp,
  cs_lnum_t                   n_i_faces,
  cs_lnum_t                   n_b_faces,
  const cs_lnum_t            *i_face_ids,
  const cs_lnum_t            *b_face_ids,
  const cs_real_t            *restrict pvar,
  const int                  *icvfli,
  cs_field_bc_coeffs_t       *bc_coeffs,
  const cs_real_t             i_massflux[],
  const cs_real_t             b_massflux[],
  const cs_real_t             i_visc[],
  const cs_real_t             b_visc[],
  const cs_real_t            *c_weight,
  const cs_real_t            *xcpp,
  cs_real_2_t                 i_flux[],
  cs_real_t                   b_flux[]
)
{
  CS_PROFILE_FUNC_RANGE();

  std::chrono::high_resolution_clock::time_point t_start;
  if (cs_glob_timer_kernels_flag > 0)
    t_start = std::chrono::high_resolution_clock::now();

  constexpr int inc1 = 1;
  constexpr int imasac0 = 0;

  /* Select convection/diffusion operators
     ------------------------------------- */

  if (eqp.idiff) {
    _diffusion_scalar<false, true>
      (f, eqp, inc1,
       n_i_faces, n_b_faces, i_face_ids, b_face_ids,
       pvar,
       bc_coeffs,
       i_visc, b_visc, c_weight,
       nullptr, i_flux, b_flux);
  }

  if (eqp.iconv) {
    if (xcpp == nullptr)
      _convection_scalar<false, false, true>
        (f, eqp, inc1, imasac0,
         n_i_faces, n_b_faces, i_face_ids, b_face_ids,
         pvar,
         icvfli,
         bc_coeffs,
         i_massflux, b_massflux, nullptr,
         nullptr, i_flux, b_flux);
    else
      _convection_scalar<true, false, true>
        (f, eqp, inc1, imasac0,
         n_i_faces, n_b_faces, i_face_ids, b_face_ids,
         pvar,
         icvfli,
         bc_coeffs,
         i_massflux, b_massflux, xcpp,
         nullptr, i_flux, b_flux);
  }

  if (cs_glob_timer_kernels_flag > 0) {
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
/*!
 * \brief Update face flux with convection contribution of a standard transport
 * equation of a scalar field \f$ \varia \f$.
 *
 * \f[
 * C_\ij = \dot{m}_\ij \left( \varia_\fij - \varia_\celli \right)
 * \f]
 *
 * \param[in]     idtvar        indicator of the temporal scheme
 * \param[in]     f_id          field id (or -1)
 * \param[in]     eqp           equation parameters
 * \param[in]     inc           indicator
 *                               - 0 when solving an increment
 *                               - 1 otherwise
 * \param[in]     pvar          solved variable (current time step)
 * \param[in]     pvara         solved variable (previous time step)
 * \param[in]     icvfli        boundary face indicator array of convection flux
 *                               - 0 upwind scheme (true at all faces if null)
 *                               - 1 imposed flux
 * \param[in]     bc_coeffs     boundary condition structure for the variable
 * \param[in]     i_massflux    mass flux at interior faces
 * \param[in]     b_massflux    mass flux at boundary faces
 * \param[in,out] i_conv_flux   scalar convection flux at interior faces
 * \param[in,out] b_conv_flux   scalar convection flux at boundary faces
 */
/*----------------------------------------------------------------------------*/

void
cs_face_convection_scalar(int                         idtvar,
                          int                         f_id,
                          const cs_equation_param_t   eqp,
                          int                         inc,
                          cs_real_t         *restrict pvar,
                          const cs_real_t   *restrict pvara,
                          const int                  *icvfli,
                          cs_field_bc_coeffs_t       *bc_coeffs,
                          const cs_real_t             i_massflux[],
                          const cs_real_t             b_massflux[],
                          cs_real_t                   i_conv_flux[][2],
                          cs_real_t                   b_conv_flux[])
{
  CS_PROFILE_FUNC_RANGE();

  std::chrono::high_resolution_clock::time_point t_start;
  if (cs_glob_timer_kernels_flag > 0)
    t_start = std::chrono::high_resolution_clock::now();

  const cs_mesh_t  *m = cs_glob_mesh;

  cs_real_t *gweight = nullptr;
  cs_halo_type_t halo_type
    = cs_gradient_halo_type_by_imrgra(eqp.d_gradient_r);

  cs_field_t *f = nullptr;
  if (f_id != -1)
    f = cs_field_by_id(f_id);

  cs_dispatch_context ctx;

  constexpr bool need_compute_bc_flux = false;
  constexpr bool need_compute_bc_grad = true;

  cs_boundary_conditions_update_bc_coeff_face_values
    (ctx,
     (const cs_field_t *)f,
     bc_coeffs,
     inc,
     &eqp,
     need_compute_bc_grad, need_compute_bc_flux,
     0, nullptr,
     gweight,
     nullptr, // weighb (aniso)
     pvar);

  if (idtvar >= 0) {

    if (pvar != nullptr)
      cs_halo_sync(m->halo, halo_type, ctx.use_gpu(), pvar);

    _convection_scalar<false, false, true>
      (f, eqp, inc, 0,
       m->n_i_faces, m->n_b_faces, nullptr, nullptr,
       pvar,
       icvfli,
       bc_coeffs,
       i_massflux, b_massflux, nullptr,
       nullptr, i_conv_flux, b_conv_flux);
  }
  else {

    /* The following function, for the steady (idtvar < 0 case) is deprecated
       ---------------------------------------------------------------------- */

    cs_face_convection_steady_scalar
      (f, eqp, inc,
       pvar, pvara,
       icvfli,
       bc_coeffs,
       i_massflux, b_massflux,
       i_conv_flux, b_conv_flux);
  }

  if (cs_glob_timer_kernels_flag > 0) {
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
/*!
 * \brief Compute balance contribution of the transpose grad(vel) term
 *        and grad(-2/3 div(vel))
 *
 * Compute \f$ \mu \transpose{\gradt\vect{\varia}}
 * + \lambda \trace{\gradt\vect{\varia}} \f$, where \f$ \lambda \f$ is
 * the secondary viscosity, i.e. usually \f$ -\frac{2}{3} \mu \f$.
 *
 * \warning
 * - \f$ \vect{Rhs} \f$ must already have been initialized.
 * - mind the minus sign
 *
 * \param[in, out]  ctx       reference to dispatch context
 * \param[in]       m         pointer to mesh structure
 * \param[in]       mq        pointer to mesh quantities
 * \param[in]       thetap    theta-scheme value
 * \param[in]       i_visc    \f$ \mu_\fij \dfrac{S_\fij}{\ipf \jpf} \f$
 *                            at interior faces for the r.h.s.
 * \param[in]       i_secvis  secondary viscosity at interior faces
 * \param[in]       b_secvis  secondary viscosity at boundary faces
 * \param[in]       gradv     velocity gradient
 * \param[in, out]  rhs       right hand side \f$ \vect{Rhs} \f$
 */
/*----------------------------------------------------------------------------*/

void
cs_convection_diffusion_secvis
(
  cs_dispatch_context         &ctx,
  const cs_mesh_t             *m,
  const cs_mesh_quantities_t  *mq,
  cs_real_t                    thetap,
  const cs_real_t              i_visc[],
  const cs_real_t              i_secvis[],
  const cs_real_t              b_secvis[],
  const cs_rreal_t             gradv[][3][3],
  cs_real_3_t        *restrict rhs
)
{
  /* Initialization
     -------------- */

  const cs_lnum_t n_cells = m->n_cells;

  const cs_lnum_2_t *restrict i_face_cells = m->i_face_cells;
  const cs_lnum_t *restrict b_face_cells = m->b_face_cells;

  const cs_real_t *restrict weight = mq->weight;
  const cs_real_t *restrict i_dist = mq->i_dist;
  const cs_nreal_3_t *restrict i_face_u_normal = mq->i_face_u_normal;
  const cs_real_t *restrict i_face_surf = mq->i_face_surf;
  const cs_nreal_3_t *restrict b_face_u_normal = mq->b_face_u_normal;
  const cs_real_t *restrict b_face_surf = mq->b_face_surf;

  cs_alloc_mode_t amode = ctx.alloc_mode();

  int *bndcel;
  CS_MALLOC_HD(bndcel, m->n_cells_with_ghosts, int, amode);

  cs_dispatch_sum_type_t i_sum_type = ctx.get_parallel_for_i_faces_sum_type(m);
  cs_dispatch_sum_type_t b_sum_type = ctx.get_parallel_for_b_faces_sum_type(m);

  const int *bc_type = cs_glob_bc_type;

  /* We do not know what condition to put in the inlets and the outlets, so we
     assume that there is an equilibrium. Moreover, cells containing a
     coupled face (velocity-wise) are ignored also. */

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
    bndcel[cell_id] = 1;
  });

  /*
    Loop on boundary faces first, as this allows setting bndcel,
    needed for the interior faces loop.

    The whole flux term of the stress tensor is already taken into account
    (so, no corresponding term in boundary_stress field)
    TODO in theory we should take the normal component into account (the
    tangential one is modeled by the wall law).
  */

  ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

    int ityp = bc_type[face_id];
    cs_lnum_t c_id = b_face_cells[face_id];

    if (   ityp == CS_OUTLET
        || ityp == CS_INLET
        || ityp == CS_FREE_INLET
        || ityp == CS_CONVECTIVE_INLET
        || ityp == CS_COUPLED_FD) {
      bndcel[c_id] = 0;
      return;  // Return from lambda function here since contribution is 0.
    }

    /* Trace of velocity gradient */
    cs_rreal_t grdtrv = (gradv[c_id][0][0]+gradv[c_id][1][1]+gradv[c_id][2][2]);
    cs_real_t secvis = b_secvis[face_id]; /* - 2/3 * mu */
    cs_real_t mult = thetap * secvis * grdtrv * b_face_surf[face_id];

    cs_real_t flux[3];
    for (cs_lnum_t isou = 0; isou < 3; isou++) {
      flux[isou] = mult * b_face_u_normal[face_id][isou];
    }
    cs_dispatch_sum<3>(rhs[c_id], flux, b_sum_type);

  });

  cs_halo_sync(m->halo, ctx.use_gpu(), bndcel);

  /* Interior faces */

  ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

    cs_lnum_t c_id0 = i_face_cells[face_id][0];
    cs_lnum_t c_id1 = i_face_cells[face_id][1];

    cs_real_t visco = i_visc[face_id]; /* mu S_ij / d_ij */

    cs_rreal_t w_f = weight[face_id];
    cs_rreal_t ow_f = 1.0 - w_f;

    cs_rreal_t grdtrv =    w_f * cs_math_33_trace(gradv[c_id0])
                        + ow_f * cs_math_33_trace(gradv[c_id1]);

    cs_real_t flux0 = i_secvis[face_id] * grdtrv * i_face_surf[face_id];

    cs_dreal_t ipjp[3];
    const cs_nreal_t *n = i_face_u_normal[face_id];
    cs_dreal_t dist = i_dist[face_id];

    /* I'J' */
    for (cs_lnum_t i = 0; i < 3; i++)
      ipjp[i] = n[i] * dist;

    /* We need to compute trans_grad(u).I'J' which is equal to I'J'.grad(u) */

    cs_real_t  flux_p[3], flux_m[3];
    cs_real_t  theta_bc_mult_i = thetap * bndcel[c_id0];
    cs_real_t  theta_bc_mult_j = thetap * bndcel[c_id1];

    for (cs_lnum_t isou = 0; isou < 3; isou++) {

      cs_rreal_t tgrdfl =   ipjp[0] * (   w_f*gradv[c_id0][0][isou]
                                       + ow_f*gradv[c_id1][0][isou])
                          + ipjp[1] * (   w_f*gradv[c_id0][1][isou]
                                       + ow_f*gradv[c_id1][1][isou])
                          + ipjp[2] * (   w_f*gradv[c_id0][2][isou]
                                       + ow_f*gradv[c_id1][2][isou]);

      cs_real_t flux =   flux0*i_face_u_normal[face_id][isou]
                       + visco*tgrdfl;

      flux_p[isou] =  theta_bc_mult_i * flux;
      flux_m[isou] = -theta_bc_mult_j * flux;

    }

    if (c_id0 < n_cells)
      cs_dispatch_sum<3>(rhs[c_id0], flux_p, i_sum_type);
    if (c_id1 < n_cells)
      cs_dispatch_sum<3>(rhs[c_id1], flux_m, i_sum_type);

  });

  ctx.wait();
  CS_FREE(bndcel);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute balance contribution of the transpose grad(vel) term
 *        and grad(-2/3 div(vel)) with anisotropic
 *
 * Compute \f$ \mu \transpose{\gradt\vect{\varia}}
 * + \lambda \trace{\gradt\vect{\varia}} \f$, where \f$ \lambda \f$ is
 * the secondary viscosity, i.e. usually \f$ -\frac{2}{3} \mu \f$.
 *
 * \warning
 * - \f$ \vect{Rhs} \f$ must already have been initialized.
 * - mind the minus sign
 *
 * \param[in, out]  ctx       reference to dispatch context
 * \param[in]       m         pointer to mesh structure
 * \param[in]       mq        pointer to mesh quantities
 * \param[in]       i_visc    \f$ \mu_\fij \dfrac{S_\fij}{\ipf \jpf} \f$
 *                            at interior faces for the r.h.s.
 * \param[in]       i_secvis  secondary viscosity at interior faces
 * \param[in]       gradv     velocity gradient
 * \param[in, out]  rhs       right hand side \f$ \vect{Rhs} \f$
 */
/*----------------------------------------------------------------------------*/

void
cs_convection_anisotropic_leff_diffusion_secvis
(
  cs_dispatch_context         &ctx,
  const cs_mesh_t             *m,
  const cs_mesh_quantities_t  *mq,
  const cs_real_33_t           i_visc[],
  const cs_real_t              i_secvis[],
  const cs_rreal_t             gradv[][3][3],
  cs_real_3_t        *restrict rhs
)
{
  /* Initialization
     -------------- */

  const cs_lnum_t n_cells = m->n_cells;

  const cs_lnum_2_t *restrict i_face_cells = m->i_face_cells;
  const cs_lnum_t *restrict b_face_cells = m->b_face_cells;

  const cs_real_t *restrict weight = mq->weight;
  const cs_real_t *restrict i_dist = mq->i_dist;
  const cs_nreal_3_t *restrict i_face_u_normal = mq->i_face_u_normal;
  const cs_real_t *restrict i_face_surf = mq->i_face_surf;

  cs_alloc_mode_t amode = ctx.alloc_mode();

  int *bndcel;
  CS_MALLOC_HD(bndcel, m->n_cells_with_ghosts, int, amode);

  cs_dispatch_sum_type_t i_sum_type = ctx.get_parallel_for_i_faces_sum_type(m);

  const int *bc_type = cs_glob_bc_type;

  /* We do not know what condition to put in the inlets and the outlets, so we
     assume that there is an equilibrium. Moreover, cells containing a
     coupled face (velocity-wise) are ignored also. */

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
    bndcel[cell_id] = 1;
  });

  /*
    Loop on boundary faces first, as this allows setting bndcel,
    needed for the interior faces loop.

    The whole flux term of the stress tensor is already taken into account
    (so, no corresponding term in boundary_stress field)
    TODO in theory we should take the normal component into account (the
    tangential one is modeled by the wall law).
  */

  ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

    int ityp = bc_type[face_id];
    cs_lnum_t c_id = b_face_cells[face_id];

    if (   ityp == CS_OUTLET
        || ityp == CS_INLET
        || ityp == CS_FREE_INLET
        || ityp == CS_CONVECTIVE_INLET
        || ityp == CS_COUPLED_FD) {
      bndcel[c_id] = 0;
      return;  // Return from lambda function here since contribution is 0.
    }

  });

  cs_halo_sync(m->halo, ctx.use_gpu(), bndcel);

  /* Interior faces */

  ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

    cs_lnum_t c_id0 = i_face_cells[face_id][0];
    cs_lnum_t c_id1 = i_face_cells[face_id][1];

    cs_real_t w_f = weight[face_id];

    cs_real_t grdtrv =       w_f  * cs_math_33_trace(gradv[c_id0])
                       + (1.-w_f) * cs_math_33_trace(gradv[c_id1]);

    cs_real_t flux0 = i_secvis[face_id] * grdtrv * i_face_surf[face_id];

    cs_real_t ipjp[3];
    const cs_nreal_t *n = i_face_u_normal[face_id];

    /* I'J' */
    for (cs_lnum_t i = 0; i < 3; i++)
      ipjp[i] = n[i] * i_dist[face_id];

    cs_real_t fluxi[3], fluxj[3];
    for (cs_lnum_t i = 0; i < 3; i++) {
      cs_real_t flux = flux0*i_face_u_normal[face_id][i];

      /* We need to compute (K grad(u)^T) .I'J'
         which is equal to I'J' . (grad(u) . K^T)
         But: (I'J' . (grad(u) . K^T))_i = I'J'_k grad(u)_kj K_ij
      */

      for (cs_lnum_t j = 0; j < 3; j++) {
        for (cs_lnum_t k = 0; k < 3; k++) {
          flux +=   ipjp[k]
                  * (w_f*gradv[c_id0][k][j]+(1.-w_f)*gradv[c_id1][k][j])
                  * i_visc[face_id][i][j];
        }
      }

      fluxi[i] =  flux * bndcel[c_id0];
      fluxj[i] = -flux * bndcel[c_id1];
    }

    if (c_id0 < n_cells)
      cs_dispatch_sum<3>(rhs[c_id0], fluxi, i_sum_type);
    if (c_id1 < n_cells)
      cs_dispatch_sum<3>(rhs[c_id1], fluxj, i_sum_type);
  });

  ctx.wait();
  CS_FREE(bndcel);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add the explicit part of the convection/diffusion terms of a transport
 *  equation of a vector field \f$ \vect{\varia} \f$.
 *
 * More precisely, the right hand side \f$ \vect{Rhs} \f$ is updated as
 * follows:
 * \f[
 *  \vect{Rhs} = \vect{Rhs} - \sum_{\fij \in \Facei{\celli}}      \left(
 *         \dot{m}_\ij \left( \vect{\varia}_\fij - \vect{\varia}_\celli \right)
 *       - \mu_\fij \gradt_\fij \vect{\varia} \cdot \vect{S}_\ij  \right)
 * \f]
 *
 * Remark:
 * if ivisep = 1, then we also take \f$ \mu \transpose{\gradt\vect{\varia}}
 * + \lambda \trace{\gradt\vect{\varia}} \f$, where \f$ \lambda \f$ is
 * the secondary viscosity, i.e. usually \f$ -\frac{2}{3} \mu \f$.
 *
 * Warning:
 * - \f$ \vect{Rhs} \f$ has already been initialized before calling bilsc!
 * - mind the sign minus
 *
 * \param[in]     idtvar        indicator of the temporal scheme
 * \param[in]     f_id          index of the current variable
 * \param[in]     eqp           equation parameters
 * \param[in]     inc           indicator
 *                               - 0 when solving an increment
 *                               - 1 otherwise
 * \param[in]     ivisep        indicator to take \f$ \divv
 *                               \left(\mu \gradt \transpose{\vect{a}} \right)
 *                               -2/3 \grad\left( \mu \dive \vect{a} \right)\f$
 *                               - 1 take into account,
 *                               - 0 otherwise
 * \param[in]     imasac        take mass accumulation into account?
 * \param[in]     pvar          solved velocity (current time step)
 * \param[in]     pvara         solved velocity (previous time step)
 * \param[in]     icvfli        boundary face indicator array of convection flux
 *                               - 0 upwind scheme (true at all faces if null)
 *                               - 1 imposed flux
 * \param[in]     bc_coeffs     boundary conditions structure for the variable
 * \param[in]     i_massflux    mass flux at interior faces
 * \param[in]     b_massflux    mass flux at boundary faces
 * \param[in]     i_visc        \f$ \mu_\fij \dfrac{S_\fij}{\ipf \jpf} \f$
 *                               at interior faces for the r.h.s.
 * \param[in]     b_visc        \f$ \mu_\fib \dfrac{S_\fib}{\ipf \centf} \f$
 *                               at border faces for the r.h.s.
 * \param[in]     i_secvis      secondary viscosity at interior faces
 * \param[in]     b_secvis      secondary viscosity at boundary faces
 * \param[in]     i_pvar        velocity at interior faces
 * \param[in]     b_pvar        velocity at boundary faces
 * \param[in,out] rhs           right hand side \f$ \vect{Rhs} \f$
 */
/*----------------------------------------------------------------------------*/

void
cs_convection_diffusion_vector(int                         idtvar,
                               int                         f_id,
                               const cs_equation_param_t   eqp,
                               int                         inc,
                               int                         ivisep,
                               int                         imasac,
                               cs_real_3_t       *restrict pvar,
                               const cs_real_3_t *restrict pvara,
                               const int                  *icvfli,
                               cs_field_bc_coeffs_t       *bc_coeffs,
                               const cs_real_t             i_massflux[],
                               const cs_real_t             b_massflux[],
                               const cs_real_t             i_visc[],
                               const cs_real_t             b_visc[],
                               const cs_real_t             i_secvis[],
                               const cs_real_t             b_secvis[],
                               cs_real_3_t       *restrict i_pvar,
                               cs_real_3_t       *restrict b_pvar,
                               cs_real_3_t       *restrict rhs)
{
  if (_convection_diffusion_scheme_version == 90) {
    bool prev_scheme = cs_convection_diffusion_vector_v9
                         (idtvar, f_id, eqp, inc, ivisep, imasac,
                          pvar, pvara, icvfli, bc_coeffs,
                          i_massflux, b_massflux, i_visc, b_visc,
                          i_secvis, b_secvis, i_pvar, b_pvar, rhs);
    if (prev_scheme)
      return;
  }
  CS_PROFILE_FUNC_RANGE();

  std::chrono::high_resolution_clock::time_point t_start;
  if (cs_glob_timer_kernels_flag > 0)
    t_start = std::chrono::high_resolution_clock::now();

  /* Initialization
     -------------- */

  const cs_mesh_t  *m = cs_glob_mesh;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;

  static const char _novar_name[] = "[convection-diffusion, vector]";

  cs_field_t *f = nullptr;
  const char *var_name = (const char *)_novar_name;
  if (f_id != -1) {
    f = cs_field_by_id(f_id);
    var_name = (const char *)(f->name);
  }

  /* Parallel or device dispatch */

  cs_dispatch_context ctx;
  if (idtvar < 0)
    ctx.set_use_gpu(false);  /* steady case not ported to GPU */

  cs_alloc_mode_t amode = ctx.alloc_mode();

  /* Halo (and gradient) type */

  cs_halo_type_t halo_type = CS_HALO_STANDARD;
  cs_gradient_type_t gradient_type = CS_GRADIENT_GREEN_ITER;
  cs_gradient_type_by_imrgra(eqp.d_gradient_r,
                             &gradient_type,
                             &halo_type);

  /* Handle cases where only the previous values (already synchronized)
     or current values are provided */

  if (pvar != nullptr && m->halo != nullptr) {
    cs_halo_sync_r(m->halo, halo_type, ctx.use_gpu(), pvar);
  }
  if (pvara == nullptr)
    pvara = (const cs_real_3_t *)pvar;

  /* Compute the gradient of the vector (velocity)
     ----------------------------------

     The gradient (grad) is used in the flux reconstruction and the slope test.
     Thus we must compute it:
         - when we have diffusion and we reconstruct the fluxes,
         - when the convection scheme is SOLU,
         - when we have convection, we are not in pure upwind
           and we reconstruct the fluxes,
         - when we have convection, we are not in pure upwind
           and we have not shunted the slope test. */

  using grad_t = cs_rreal_t[3][3];
  grad_t *grad;
  CS_MALLOC_HD(grad, n_cells_ext, grad_t, amode);

  cs_real_t *bounds = nullptr;

  const cs_real_3_t  *restrict _pvar
    = (pvar != nullptr) ? (const cs_real_3_t  *)pvar : pvara;

  /* Update BC coeffs */
  cs_boundary_conditions_update_bc_coeff_face_values_strided<3>
    (ctx, f, bc_coeffs, inc, &eqp, _pvar);

  if (  (eqp.idiff != 0 && eqp.ircflu == 1)
      || ivisep == 1
      || (    eqp.iconv != 0 && eqp.blencv > 0.
          && (eqp.ischcv == 0 || eqp.ircflu == 1 || eqp.isstpc == 0))) {

    const cs_real_t rc_clip_factor
      = (eqp.ircflu != 0) ? eqp.rc_clip_factor : -1;
    if (rc_clip_factor >= 0)
      CS_MALLOC_HD(bounds, n_cells_ext, cs_real_t, cs_alloc_mode);

    cs_real_t *gweight = nullptr;
    if (f_id != -1) {
      /* Get the calculation option from the field */
      if (f->type & CS_FIELD_VARIABLE && eqp.iwgrec == 1) {
        if (eqp.idiff > 0) {
          int key_id = cs_field_key_id("gradient_weighting_id");
          int diff_id = f->get_key_int(key_id);
          if (diff_id > -1) {
            cs_field_t *weight_f = cs_field_by_id(diff_id);
            gweight = weight_f->val;
            cs_field_synchronize(weight_f, halo_type);
          }
        }
      }
    }

    cs_gradient_vector_synced_input(var_name,
                                    gradient_type,
                                    halo_type,
                                    inc,
                                    eqp.nswrgr,
                                    eqp.verbosity,
                                    (cs_gradient_limit_t)(eqp.d_imligr),
                                    eqp.epsrgr,
                                    eqp.d_climgr,
                                    bc_coeffs,
                                    (const cs_real_3_t *)_pvar,
                                    gweight, /* weighted gradient */
                                    grad,
                                    bounds);

    /* Adjust bounds if reconstruction clip factor is >= 0 and != 1. */
    if (eqp.rc_clip_factor >= 0) {
      cs_real_t *df_limiter = nullptr;
      int df_limiter_id = eqp.diffusion_limiter_id;
      if (df_limiter_id > -1)
        df_limiter = cs_field_by_id(df_limiter_id)->val;
      const int ircflb = (eqp.ircflu > 0) ? eqp.b_diff_flux_rc : 0;

      cs_convection_diffusion_adjust_and_check_bounds_strided<3>
        (ctx,
         var_name,
         eqp,
         true, // face gradient reconstruction
         ircflb,
         m,
         cs_glob_mesh_quantities,
         grad,
         df_limiter,
         bounds);
    }
  }
  else {
    ctx.parallel_for(n_cells_ext, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
      for (cs_lnum_t isou = 0; isou < 3; isou++) {
        for (cs_lnum_t jsou = 0; jsou < 3; jsou++)
          grad[cell_id][isou][jsou] = 0.;
      }
    });
    ctx.wait();
  }

  /* Main convection/diffusion block
     ------------------------------- */

  if (idtvar >= 0) {
    bool porous_vel = false;
    if (cs_glob_porous_model == 3 && f == CS_F_(vel))
      porous_vel = true;

    if (porous_vel == false) {
      if (eqp.idiff && eqp.iconv
          && (eqp.blencv <= 0
              || (   (eqp.ischcv == 0 || eqp.ischcv == 1)
                  && (eqp.isstpc >= 0 && eqp.isstpc < 3)))) {

        _convection_diffusion_strided_rc_grad<3, false>
          (ctx, f, var_name, eqp, inc, imasac,
           pvar, pvara,
           icvfli,
           bc_coeffs,
           i_massflux, b_massflux,
           i_visc, b_visc,
           i_pvar, b_pvar, grad, bounds, rhs);

      }
      else {

        if (eqp.idiff)
          _diffusion_strided<3, false>
            (ctx, f, var_name, eqp, inc,
             pvar, pvara,
             bc_coeffs,
             i_visc, b_visc,
             grad, bounds, rhs);

        if (eqp.iconv)
          _convection_strided<3, false>
            (ctx, f, var_name, eqp, inc, imasac,
             pvar, pvara,
             icvfli,
             bc_coeffs,
             i_massflux, b_massflux,
             i_pvar, b_pvar, grad, bounds, rhs);

      }
    }
    else {
      if (eqp.idiff && eqp.iconv
          && (eqp.blencv <= 0
              || (   (eqp.ischcv == 0 || eqp.ischcv == 1)
                  && (eqp.isstpc >= 0 && eqp.isstpc < 3)))) {

        _convection_diffusion_strided_rc_grad<3, true>
          (ctx, f, var_name, eqp, inc, imasac,
           pvar, pvara,
           icvfli,
           bc_coeffs,
           i_massflux, b_massflux,
           i_visc, b_visc,
           i_pvar, b_pvar, grad, bounds, rhs);

      }
      else {

        if (eqp.idiff)
          _diffusion_strided<3, true>
            (ctx, f, var_name, eqp, inc,
             pvar, pvara,
             bc_coeffs,
             i_visc, b_visc,
             grad, bounds, rhs);

        if (eqp.iconv)
          _convection_strided<3, true>
            (ctx, f, var_name, eqp, inc, imasac,
             pvar, pvara,
             icvfli,
             bc_coeffs,
             i_massflux, b_massflux,
             i_pvar, b_pvar, grad, bounds, rhs);

      }
    }
  }

  else {
    cs_convection_diffusion_steady_strided<3>
      (f, var_name, eqp, inc,
       pvar, pvara,
       bc_coeffs,
       i_massflux, b_massflux,
       i_visc, b_visc,
       (cs_real_33_t *)grad, rhs);
  }

  /* Computation of the transpose grad(vel) term and grad(-2/3 div(vel))
     ------------------------------------------------------------------- */

  if (ivisep == 1 && eqp.idiff == 1)
    cs_convection_diffusion_secvis(ctx,
                                   m,
                                   cs_glob_mesh_quantities,
                                   eqp.theta,
                                   i_visc,
                                   i_secvis,
                                   b_secvis,
                                   grad,
                                   rhs);

  ctx.wait();

  /* Free memory */
  CS_FREE(bounds);
  CS_FREE(grad);

  if (cs_glob_timer_kernels_flag > 0) {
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
/*!
 * \brief Add the explicit part of the convection/diffusion terms of a transport
 *  equation of a tensor field \f$ \tens{\varia} \f$.
 *
 * More precisely, the right hand side \f$ \tens{Rhs} \f$ is updated as
 * follows:
 * \f[
 *  \tens{Rhs} = \tens{Rhs} - \sum_{\fij \in \Facei{\celli}}      \left(
 *         \dot{m}_\ij \left( \tens{\varia}_\fij - \tens{\varia}_\celli \right)
 *       - \mu_\fij \gradt_\fij \tens{\varia} \cdot \tens{S}_\ij  \right)
 * \f]
 *
 * Warning:
 * - \f$ \tens{Rhs} \f$ has already been initialized before calling bilsc!
 * - mind the sign minus
 *
 * \param[in]     idtvar        indicator of the temporal scheme
 * \param[in]     f_id          index of the current variable
 * \param[in]     eqp           equation parameters
 * \param[in]     inc           indicator
 *                               - 0 when solving an increment
 *                               - 1 otherwise
 * \param[in]     imasac        take mass accumulation into account?
 * \param[in]     pvar          solved velocity (current time step)
 * \param[in]     pvara         solved velocity (previous time step)
 * \param[in]     bc_coeffs     boundary condition structure for the variable
 * \param[in]     i_massflux    mass flux at interior faces
 * \param[in]     b_massflux    mass flux at boundary faces
 * \param[in]     i_visc        \f$ \mu_\fij \dfrac{S_\fij}{\ipf \jpf} \f$
 *                               at interior faces for the r.h.s.
 * \param[in]     b_visc        \f$ \mu_\fib \dfrac{S_\fib}{\ipf \centf} \f$
 *                               at border faces for the r.h.s.
 * \param[in,out] rhs           right hand side \f$ \tens{Rhs} \f$
 */
/*----------------------------------------------------------------------------*/

void
cs_convection_diffusion_tensor(int                          idtvar,
                               int                          f_id,
                               const cs_equation_param_t    eqp,
                               int                          inc,
                               int                          imasac,
                               cs_real_6_t        *restrict pvar,
                               const cs_real_6_t  *restrict pvara,
                               cs_field_bc_coeffs_t        *bc_coeffs,
                               const cs_real_t              i_massflux[],
                               const cs_real_t              b_massflux[],
                               const cs_real_t              i_visc[],
                               const cs_real_t              b_visc[],
                               cs_real_6_t        *restrict rhs)
{
  if (_convection_diffusion_scheme_version == 90) {
    bool prev_scheme = cs_convection_diffusion_tensor_v9
                         (idtvar, f_id, eqp, inc, imasac,
                          pvar, pvara, bc_coeffs,
                          i_massflux, b_massflux, i_visc, b_visc, rhs);
    if (prev_scheme)
      return;
  }
  CS_PROFILE_FUNC_RANGE();

  std::chrono::high_resolution_clock::time_point t_start;
  if (cs_glob_timer_kernels_flag > 0)
    t_start = std::chrono::high_resolution_clock::now();

  /* Initialization
     -------------- */

  const cs_mesh_t *m = cs_glob_mesh;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;

  static const char _novar_name[] = "[convection-diffusion, tensor]";

  cs_field_t *f = nullptr;
  const char *var_name = (const char *)_novar_name;
  if (f_id != -1) {
    f = cs_field_by_id(f_id);
    var_name = (const char *)(f->name);
  }

  /* Parallel or device dispatch */

  cs_dispatch_context ctx;
  if (idtvar < 0)
    ctx.set_use_gpu(false);  /* steady case not ported to GPU */

  cs_alloc_mode_t amode = ctx.alloc_mode();

  /* Halo (and gradient) type */

  cs_halo_type_t halo_type = CS_HALO_STANDARD;
  cs_gradient_type_t gradient_type = CS_GRADIENT_GREEN_ITER;
  cs_gradient_type_by_imrgra(eqp.d_gradient_r,
                             &gradient_type,
                             &halo_type);

  /* Handle cases where only the previous values (already synchronized)
     or current values are provided */

  if (pvar != nullptr)
    cs_halo_sync_r(m->halo, halo_type, ctx.use_gpu(), pvar);
  if (pvara == nullptr)
    pvara = (const cs_real_6_t *)pvar;

  /* Compute the gradient of the tensor

     The gradient (grad) is used in the flux reconstruction and the slope test.
     Thus we must compute it:
     - When we have diffusion and we reconstruct the fluxes,
     - When the convection scheme is SOLU,
     - When we have convection, we are not in pure upwind
       and we reconstruct the fluxes,
     - When we have convection, we are not in pure upwind
       and we have not shunted the slope test. */

  using grad_t = cs_real_t[6][3];
  grad_t *grad;
  CS_MALLOC_HD(grad, n_cells_ext, grad_t, amode);

  cs_real_t *bounds = nullptr;

  const cs_real_6_t  *restrict _pvar
    = (pvar != nullptr) ? (const cs_real_6_t *)pvar : pvara;

  /* Update BC coeffs */
  cs_boundary_conditions_update_bc_coeff_face_values_strided<6>
    (ctx, f, bc_coeffs, inc, &eqp, _pvar);

  if (  (eqp.idiff != 0 && eqp.ircflu == 1)
      || (   eqp.iconv != 0 && eqp.blencv > 0.
          && (eqp.ischcv == 0 || eqp.ircflu == 1 || eqp.isstpc == 0))) {

    if (eqp.rc_clip_factor >= 0)
      CS_MALLOC_HD(bounds, n_cells_ext, cs_real_t, cs_alloc_mode);

    cs_gradient_tensor_synced_input(var_name,
                                    gradient_type,
                                    halo_type,
                                    inc,
                                    eqp.nswrgr,
                                    eqp.verbosity,
                                    (cs_gradient_limit_t)(eqp.d_imligr),
                                    eqp.epsrgr,
                                    eqp.d_climgr,
                                    bc_coeffs,
                                    _pvar,
                                    (cs_real_63_t *)grad,
                                    bounds);

    /* Adjust bounds if reconstruction clip factor is >= 0 and != 1. */
    if (eqp.rc_clip_factor >= 0) {
      cs_real_t *df_limiter = nullptr;
      int df_limiter_id = eqp.diffusion_limiter_id;
      if (df_limiter_id > -1)
        df_limiter = cs_field_by_id(df_limiter_id)->val;
      const int ircflb = (eqp.ircflu > 0) ? eqp.b_diff_flux_rc : 0;

      cs_convection_diffusion_adjust_and_check_bounds_strided<6>
        (ctx,
         var_name,
         eqp,
         true, // face gradient reconstruction
         ircflb,
         m,
         cs_glob_mesh_quantities,
         grad,
         df_limiter,
         bounds);
    }

  }
  else {
    ctx.parallel_for(n_cells_ext, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
      for (cs_lnum_t isou = 0; isou < 6; isou++) {
        for (cs_lnum_t jsou = 0; jsou < 3; jsou++)
          grad[cell_id][isou][jsou] = 0.;
      }
    });
    ctx.wait();
  }

  /* Main convection/diffusion block
     ------------------------------- */

  if (idtvar >= 0) {
    if (eqp.idiff && eqp.iconv
        && (eqp.blencv <= 0
            || (   (eqp.ischcv == 0 || eqp.ischcv == 1)
                && (eqp.isstpc >= 0 && eqp.isstpc < 3)))) {

      _convection_diffusion_strided_rc_grad<6, false>
        (ctx, f, var_name, eqp, inc, imasac,
         pvar, pvara,
         nullptr, // icvfli,
         bc_coeffs,
         i_massflux, b_massflux,
         i_visc, b_visc,
         nullptr, nullptr, grad, bounds, rhs);

    }
    else {

      if (eqp.idiff)
        _diffusion_strided<6, false>
          (ctx, f, var_name, eqp, inc,
           pvar, pvara,
           bc_coeffs,
           i_visc, b_visc,
           grad, bounds, rhs);

      if (eqp.iconv)
        _convection_strided<6, false>
          (ctx, f, var_name, eqp, inc, imasac,
           pvar, pvara,
           nullptr, // icvfli,
           bc_coeffs,
           i_massflux, b_massflux,
           nullptr, nullptr, grad, bounds, rhs);

    }
  }
  else {
    cs_convection_diffusion_steady_strided<6>
      (f, var_name, eqp, inc,
       pvar, pvara,
       bc_coeffs,
       i_massflux, b_massflux,
       i_visc, b_visc,
       grad, rhs);
  }

  /* Free memory */
  CS_FREE(bounds);
  CS_FREE(grad);

  if (cs_glob_timer_kernels_flag > 0) {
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
/*!
 * \brief Add the explicit part of the diffusion terms with a symmetric tensor
 * diffusivity for a transport equation of a scalar field \f$ \varia \f$.
 *
 * More precisely, the right hand side \f$ Rhs \f$ is updated as
 * follows:
 * \f[
 * Rhs = Rhs - \sum_{\fij \in \Facei{\celli}}      \left(
 *      - \tens{\mu}_\fij \gradv_\fij \varia \cdot \vect{S}_\ij  \right)
 * \f]
 *
 * Warning:
 * - \f$ Rhs \f$ has already been initialized before
 *   calling cs_anisotropic_diffusion_scalar!
 * - mind the sign minus
 * - the ghost cell values of pvar must already be synchronized
 *
 * \param[in]     idtvar        indicator of the temporal scheme
 * \param[in]     f_id          index of the current variable
 * \param[in]     eqp           equation parameters
 * \param[in]     inc           indicator
 *                               - 0 when solving an increment
 *                               - 1 otherwise
 * \param[in]     pvar          solved variable (current time step)
 * \param[in]     pvara         solved variable (previous time step)
 * \param[in]     bc_coeffs     boundary condition structure for the variable
 * \param[in]     i_visc        \f$ \mu_\fij \dfrac{S_\fij}{\ipf \jpf} \f$
 *                               at interior faces for the r.h.s.
 * \param[in]     b_visc        \f$ \mu_\fib \dfrac{S_\fib}{\ipf \centf} \f$
 *                               at border faces for the r.h.s.
 * \param[in]     c_weight      symmetric cell tensor \f$ \tens{\mu}_\celli \f$
 * \param[in]     weighf        internal face weight between cells i j in case
 *                               of tensor diffusion
 * \param[in]     weighb        boundary face weight for cells i in case
 *                               of tensor diffusion
 * \param[in,out] rhs           right hand side \f$ \vect{Rhs} \f$
 */
/*----------------------------------------------------------------------------*/

void
cs_anisotropic_diffusion_scalar(int                         idtvar,
                                int                         f_id,
                                const cs_equation_param_t   eqp,
                                int                         inc,
                                const cs_real_t  *restrict  pvar,
                                const cs_real_t  *restrict  pvara,
                                cs_field_bc_coeffs_t       *bc_coeffs,
                                const cs_real_t             i_visc[],
                                const cs_real_t             b_visc[],
                                cs_real_6_t      *restrict  c_weight,
                                const cs_real_2_t           weighf[],
                                const cs_real_t             weighb[],
                                cs_real_t        *restrict  rhs)
{
  CS_PROFILE_FUNC_RANGE();

  const int nswrgp = eqp.nswrgr;
  const int ircflp = eqp.ircflu;
  const int ircflb = (idtvar < 0 && ircflp > 0) ? eqp.b_diff_flux_rc : 0;
  const int iwarnp = eqp.verbosity;
  const double epsrgp = eqp.epsrgr;
  const double relaxp = eqp.relaxv;
  const double thetap = eqp.theta;

  const cs_mesh_t  *m = cs_glob_mesh;
  cs_mesh_quantities_t  *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;

  const cs_lnum_2_t *restrict i_face_cells = m->i_face_cells;
  const cs_lnum_t *restrict b_face_cells = m->b_face_cells;
  const cs_real_3_t *restrict cell_cen = fvq->cell_cen;
  const cs_nreal_3_t *restrict i_face_u_normal = fvq->i_face_u_normal;
  const cs_nreal_3_t *restrict b_face_u_normal = fvq->b_face_u_normal;
  const cs_real_t *restrict i_face_surf = fvq->i_face_surf;
  const cs_real_t *restrict b_face_surf = fvq->b_face_surf;
  const cs_real_3_t *restrict i_face_cog = fvq->i_face_cog;
  const cs_real_3_t *restrict b_face_cog = fvq->b_face_cog;

  cs_dispatch_context ctx;
  cs_dispatch_sum_type_t i_sum_type = ctx.get_parallel_for_i_faces_sum_type(m);
  cs_dispatch_sum_type_t b_sum_type = ctx.get_parallel_for_b_faces_sum_type(m);

  /* Local variables */

  cs_real_t *df_limiter = nullptr;

  char var_name[64];

  int w_stride = 6;

  cs_real_6_t *w2 = nullptr;

  cs_real_2_t *bounds = nullptr;
  cs_rreal_3_t *grad;

  cs_field_t *f = nullptr;

  /* 1. Initialization */

  /* Allocate work arrays */
  CS_MALLOC_HD(grad, n_cells_ext, cs_rreal_3_t, cs_alloc_mode);

  const cs_real_t rc_clip_factor
    = (eqp.ircflu != 0) ? eqp.rc_clip_factor : -1;
  if (rc_clip_factor >= 0)
    CS_MALLOC_HD(bounds, n_cells_ext, cs_real_2_t, cs_alloc_mode);

  /* Choose gradient type
     (here, we do not use the "fast, "reconstruction-only"
     gradient defined by eqp.d_gradient_r and defaulting
     to least-squares, as this seems to degrade convergence
     on the FVCA test cases, and a Gauss-based gradient
     seems necessary in this anisotropic case).*/

  cs_halo_type_t halo_type = CS_HALO_STANDARD;
  cs_gradient_type_t gradient_type = CS_GRADIENT_GREEN_ITER;

  cs_gradient_type_by_imrgra(eqp.imrgra,
                             &gradient_type,
                             &halo_type);

  int df_limiter_id = eqp.diffusion_limiter_id;
  if (df_limiter_id > -1)
    df_limiter = cs_field_by_id(df_limiter_id)->val;

  /* Logging */

  if (f_id != -1) {
    f = cs_field_by_id(f_id);
    snprintf(var_name, 63, "%s", f->name);
  }
  else
    strncpy(var_name, "[anisotropic diffusion, scalar]", 63);
  var_name[63] = '\0';

  /* 2. Compute the diffusive part with reconstruction technics */

  /* ======================================================================
     Compute the gradient of the current variable if needed
     ======================================================================*/

  if (ircflp) {

    cs_gradient_scalar_synced_input(var_name,
                                    gradient_type,
                                    halo_type,
                                    inc,
                                    nswrgp,
                                    0, /* hyd_p_flag */
                                    w_stride,
                                    iwarnp,
                                    (cs_gradient_limit_t)(eqp.d_imligr),
                                    epsrgp,
                                    eqp.d_climgr,
                                    nullptr, /* f_ext exterior force */
                                    bc_coeffs,
                                    pvar,
                                    (cs_real_t *)c_weight,
                                    grad,
                                    bounds);

    /* Adjust bounds if reconstruction clip factor is >= 0 and != 1. */
    if (eqp.rc_clip_factor >= 0) {
      cs_convection_diffusion_adjust_and_check_bounds_scalar
        (ctx,
         var_name,
         eqp,
         false, // cell gradient reconstruction
         ircflb,
         m,
         fvq,
         pvar,
         grad,
         df_limiter,
         bounds);
    }

  }
  else {
    ctx.parallel_for(n_cells_ext, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
      grad[cell_id][0] = 0.;
      grad[cell_id][1] = 0.;
      grad[cell_id][2] = 0.;
    });
  }

  /* ======================================================================
     ---> Contribution from interior faces
     ======================================================================*/

  /* Steady */
  if (idtvar < 0) {

    ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {

      cs_lnum_t c_id0 = i_face_cells[face_id][0];
      cs_lnum_t c_id1 = i_face_cells[face_id][1];

      cs_real_t pi = pvar[c_id0];
      cs_real_t pj = pvar[c_id1];
      cs_real_t pia = pvara[c_id0];
      cs_real_t pja = pvara[c_id1];

      cs_real_t bldfrp = (cs_real_t) ircflp;
      /* Local limitation of the reconstruction */
      if (df_limiter != nullptr && ircflp > 0)
        bldfrp = cs::max(cs::min(df_limiter[c_id0], df_limiter[c_id1]),
                         0.);

      /* Recompute II" and JJ"
         ----------------------*/

      cs_real_t visci[3][3], viscj[3][3];

      visci[0][0] = c_weight[c_id0][0];
      visci[1][1] = c_weight[c_id0][1];
      visci[2][2] = c_weight[c_id0][2];
      visci[1][0] = c_weight[c_id0][3];
      visci[0][1] = c_weight[c_id0][3];
      visci[2][1] = c_weight[c_id0][4];
      visci[1][2] = c_weight[c_id0][4];
      visci[2][0] = c_weight[c_id0][5];
      visci[0][2] = c_weight[c_id0][5];

      /* IF.Ki.S / ||Ki.S||^2 */
      cs_real_t fikdvi = weighf[face_id][0];

      cs_real_t diippf[3], djjppf[3];

      /* II" = IF + FI" */
      for (cs_lnum_t i = 0; i < 3; i++) {
        diippf[i] = i_face_cog[face_id][i]-cell_cen[c_id0][i]
                    - fikdvi*(  visci[0][i]*i_face_u_normal[face_id][0]
                              + visci[1][i]*i_face_u_normal[face_id][1]
                              + visci[2][i]*i_face_u_normal[face_id][2])
                            *i_face_surf[face_id];
      }

      viscj[0][0] = c_weight[c_id1][0];
      viscj[1][1] = c_weight[c_id1][1];
      viscj[2][2] = c_weight[c_id1][2];
      viscj[1][0] = c_weight[c_id1][3];
      viscj[0][1] = c_weight[c_id1][3];
      viscj[2][1] = c_weight[c_id1][4];
      viscj[1][2] = c_weight[c_id1][4];
      viscj[2][0] = c_weight[c_id1][5];
      viscj[0][2] = c_weight[c_id1][5];

      /* FJ.Kj.S / ||Kj.S||^2 */
      cs_real_t fjkdvi = weighf[face_id][1];

      /* JJ" = JF + FJ" */
      for (cs_lnum_t i = 0; i < 3; i++) {
        djjppf[i] =   i_face_cog[face_id][i]-cell_cen[c_id1][i]
                    + fjkdvi*(  viscj[0][i]*i_face_u_normal[face_id][0]
                              + viscj[1][i]*i_face_u_normal[face_id][1]
                              + viscj[2][i]*i_face_u_normal[face_id][2])
                            *i_face_surf[face_id];
      }

      /* p in I" and J" */
      cs_real_t pipp = pi + bldfrp*(  grad[c_id0][0]*diippf[0]
                                    + grad[c_id0][1]*diippf[1]
                                    + grad[c_id0][2]*diippf[2]);
      cs_real_t pjpp = pj + bldfrp*(  grad[c_id1][0]*djjppf[0]
                                    + grad[c_id1][1]*djjppf[1]
                                    + grad[c_id1][2]*djjppf[2]);

      cs_real_t pir = pi/relaxp - (1.-relaxp)/relaxp * pia;
      cs_real_t pjr = pj/relaxp - (1.-relaxp)/relaxp * pja;

      /* pr in I" and J" */
      cs_real_t pippr = pir + bldfrp*(  grad[c_id0][0]*diippf[0]
                                      + grad[c_id0][1]*diippf[1]
                                      + grad[c_id0][2]*diippf[2]);
      cs_real_t pjppr = pjr + bldfrp*(  grad[c_id1][0]*djjppf[0]
                                      + grad[c_id1][1]*djjppf[1]
                                      + grad[c_id1][2]*djjppf[2]);


      if (bounds != nullptr) {
        cs_clip_quantity(bounds[c_id0], pippr);
        cs_clip_quantity(bounds[c_id1], pjppr);
      }

      cs_real_t fluxi = i_visc[face_id]*(pippr - pjpp);
      cs_real_t fluxj = i_visc[face_id]*(pipp - pjppr);

      if (c_id0 < n_cells)
        cs_dispatch_sum(&rhs[c_id0], -fluxi, i_sum_type);
      if (c_id1 < n_cells)
        cs_dispatch_sum(&rhs[c_id1], fluxj, i_sum_type);

    });

    /* Unsteady */
  }
  else {
    ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {

      cs_lnum_t c_id0 = i_face_cells[face_id][0];
      cs_lnum_t c_id1 = i_face_cells[face_id][1];

      cs_real_t pi = pvar[c_id0];
      cs_real_t pj = pvar[c_id1];

      cs_real_t bldfrp = (cs_real_t) ircflp;
      /* Local limitation of the reconstruction */
      if (df_limiter != nullptr && ircflp > 0)
        bldfrp = cs::max(df_limiter[c_id1], 0.);

      /* Recompute II" and JJ"
         ----------------------*/

      cs_real_t visci[3][3], viscj[3][3];

      visci[0][0] = c_weight[c_id0][0];
      visci[1][1] = c_weight[c_id0][1];
      visci[2][2] = c_weight[c_id0][2];
      visci[1][0] = c_weight[c_id0][3];
      visci[0][1] = c_weight[c_id0][3];
      visci[2][1] = c_weight[c_id0][4];
      visci[1][2] = c_weight[c_id0][4];
      visci[2][0] = c_weight[c_id0][5];
      visci[0][2] = c_weight[c_id0][5];

      /* IF.Ki.S / ||Ki.S||^2 */
      cs_real_t fikdvi = weighf[face_id][0];

      cs_real_t diippf[3], djjppf[3];

      /* II" = IF + FI" */
      for (cs_lnum_t i = 0; i < 3; i++) {
        diippf[i] =   i_face_cog[face_id][i]-cell_cen[c_id0][i]
                    - fikdvi*(  visci[0][i]*i_face_u_normal[face_id][0]
                              + visci[1][i]*i_face_u_normal[face_id][1]
                              + visci[2][i]*i_face_u_normal[face_id][2])
                            *i_face_surf[face_id];
      }

      viscj[0][0] = c_weight[c_id1][0];
      viscj[1][1] = c_weight[c_id1][1];
      viscj[2][2] = c_weight[c_id1][2];
      viscj[1][0] = c_weight[c_id1][3];
      viscj[0][1] = c_weight[c_id1][3];
      viscj[2][1] = c_weight[c_id1][4];
      viscj[1][2] = c_weight[c_id1][4];
      viscj[2][0] = c_weight[c_id1][5];
      viscj[0][2] = c_weight[c_id1][5];

      /* FJ.Kj.S / ||Kj.S||^2 */
      cs_real_t fjkdvi = weighf[face_id][1];

      /* JJ" = JF + FJ" */
      for (cs_lnum_t i = 0; i < 3; i++) {
        djjppf[i] =   i_face_cog[face_id][i]-cell_cen[c_id1][i]
                    + fjkdvi*( viscj[0][i]*i_face_u_normal[face_id][0]
                              + viscj[1][i]*i_face_u_normal[face_id][1]
                              + viscj[2][i]*i_face_u_normal[face_id][2])
                            *i_face_surf[face_id];
      }

      /* p in I" and J" */
      cs_real_t pipp = pi + bldfrp*(  grad[c_id0][0]*diippf[0]
                                    + grad[c_id0][1]*diippf[1]
                                    + grad[c_id0][2]*diippf[2]);
      cs_real_t pjpp = pj + bldfrp*(  grad[c_id1][0]*djjppf[0]
                                    + grad[c_id1][1]*djjppf[1]
                                    + grad[c_id1][2]*djjppf[2]);

      if (bounds != nullptr) {
        cs_clip_quantity(bounds[c_id0], pipp);
        cs_clip_quantity(bounds[c_id1], pjpp);
      }

      cs_real_t flux = i_visc[face_id]*(pipp -pjpp);

      if (c_id0 < n_cells)
        cs_dispatch_sum(&rhs[c_id0], -thetap*flux, i_sum_type);
      if (c_id1 < n_cells)
        cs_dispatch_sum(&rhs[c_id1], thetap*flux, i_sum_type);

    });
  }

  /* ======================================================================
     ---> Contribution from boundary faces
     ======================================================================*/

  /* Steady */
  if (idtvar < 0) {

    const cs_real_t *cofafp = bc_coeffs->af;
    const cs_real_t *cofbfp = bc_coeffs->bf;

    ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {

      cs_lnum_t c_id = b_face_cells[face_id];

      cs_real_t pi = pvar[c_id];
      cs_real_t pia = pvara[c_id];

      cs_real_t pir = pi/relaxp - (1.-relaxp)/relaxp*pia;

      cs_real_t bldfrp = (cs_real_t) ircflb;
      /* Local limitation of the reconstruction */
      if (df_limiter != nullptr && ircflb > 0)
        bldfrp = cs::max(df_limiter[c_id], 0.);

      /* Recompute II"
         --------------*/

      cs_real_t visci[3][3];

      visci[0][0] = c_weight[c_id][0];
      visci[1][1] = c_weight[c_id][1];
      visci[2][2] = c_weight[c_id][2];
      visci[1][0] = c_weight[c_id][3];
      visci[0][1] = c_weight[c_id][3];
      visci[2][1] = c_weight[c_id][4];
      visci[1][2] = c_weight[c_id][4];
      visci[2][0] = c_weight[c_id][5];
      visci[0][2] = c_weight[c_id][5];

      /* IF.Ki.S / ||Ki.S||^2 */
      cs_real_t fikdvi = weighb[face_id];

      cs_real_t diippf[3];

      /* II" = IF + FI" */
      for (cs_lnum_t i = 0; i < 3; i++) {
        diippf[i] = b_face_cog[face_id][i] - cell_cen[c_id][i]
                    - fikdvi*(  visci[0][i]*b_face_u_normal[face_id][0]
                              + visci[1][i]*b_face_u_normal[face_id][1]
                              + visci[2][i]*b_face_u_normal[face_id][2])
                            *b_face_surf[face_id];
      }

      cs_real_t pippr = pir + bldfrp*(  grad[c_id][0]*diippf[0]
                                      + grad[c_id][1]*diippf[1]
                                      + grad[c_id][2]*diippf[2]);

      if (bounds != nullptr)
        cs_clip_quantity(bounds[c_id], pippr);

      cs_real_t pfacd = inc*cofafp[face_id] + cofbfp[face_id]*pippr;

      cs_real_t flux = b_visc[face_id]*pfacd;

      cs_dispatch_sum(&rhs[c_id], -flux, b_sum_type);
    });

    /* Unsteady */
  }
  else {

    const cs_real_t *flux_d = bc_coeffs->flux_diff;

    ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
      cs_lnum_t c_id = b_face_cells[face_id];

      cs_real_t flux = b_visc[face_id]*flux_d[face_id];
      cs_dispatch_sum(&rhs[c_id], -thetap*flux, b_sum_type);
    });

  }

  ctx.wait();

  /* Free memory */
  CS_FREE(bounds);
  CS_FREE(grad);
  CS_FREE(w2);
}

/*-----------------------------------------------------------------------------*/
/*!
 * \brief Add explicit part of the terms of diffusion by a left-multiplying
 * symmetric tensorial diffusivity for a transport equation of a vector field
 * \f$ \vect{\varia} \f$.
 *
 * More precisely, the right hand side \f$ \vect{Rhs} \f$ is updated as
 * follows:
 * \f[
 * \vect{Rhs} = \vect{Rhs} - \sum_{\fij \in \Facei{\celli}}      \left(
 *      - \gradt_\fij \vect{\varia} \tens{\mu}_\fij  \cdot \vect{S}_\ij  \right)
 * \f]
 *
 * Remark:
 * if ivisep = 1, then we also take \f$ \mu \transpose{\gradt\vect{\varia}}
 * + \lambda \trace{\gradt\vect{\varia}} \f$, where \f$ \lambda \f$ is
 * the secondary viscosity, i.e. usually \f$ -\frac{2}{3} \mu \f$.
 *
 * Warning:
 * - \f$ \vect{Rhs} \f$ has already been initialized before calling the present
 *   function
 * - mind the sign minus
 *
 * \param[in]     idtvar        indicator of the temporal scheme
 * \param[in]     f_id          index of the current variable
 * \param[in]     eqp           equation parameters
 * \param[in]     inc           indicator
 *                               - 0 when solving an increment
 *                               - 1 otherwise
 * \param[in]     ivisep        indicator to take \f$ \divv
 *                               \left(\mu \gradt \transpose{\vect{a}} \right)
 *                               -2/3 \grad\left( \mu \dive \vect{a} \right)\f$
 *                               - 1 take into account,
 * \param[in]     pvar          solved variable (current time step)
 * \param[in]     pvara         solved variable (previous time step)
 * \param[in]     bc_coeffs     boundary condition structure for the variable
 * \param[in]     i_visc        \f$ \tens{\mu}_\fij \dfrac{S_\fij}{\ipf\jpf} \f$
 *                               at interior faces for the r.h.s.
 * \param[in]     b_visc        \f$ \dfrac{S_\fib}{\ipf \centf} \f$
 *                               at border faces for the r.h.s.
 * \param[in]     i_secvis      secondary viscosity at interior faces
 * \param[in,out] rhs           right hand side \f$ \vect{Rhs} \f$
 */
/*----------------------------------------------------------------------------*/

void
cs_anisotropic_left_diffusion_vector
 (
   int                         idtvar,
   int                         f_id,
   const cs_equation_param_t   eqp,
   int                         inc,
   int                         ivisep,
   cs_real_3_t       *restrict pvar,
   const cs_real_3_t *restrict pvara,
   cs_field_bc_coeffs_t       *bc_coeffs,
   const cs_real_33_t          i_visc[],
   const cs_real_t             b_visc[],
   const cs_real_t             i_secvis[],
   cs_real_3_t       *restrict rhs
)
{
  CS_PROFILE_FUNC_RANGE();
  using var_t = cs_real_t[3];

  const int idiffp = eqp.idiff;
  const int ircflp = eqp.ircflu;
  const int ircflb = (ircflp > 0) ? eqp.b_diff_flux_rc : 0;
  const double relaxp = eqp.relaxv;
  const double thetap = eqp.theta;

  const cs_mesh_t  *m = cs_glob_mesh;
  const cs_halo_t  *halo = m->halo;
  cs_mesh_quantities_t  *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;

  const cs_lnum_2_t *restrict i_face_cells = m->i_face_cells;
  const cs_lnum_t *restrict b_face_cells = m->b_face_cells;
  const cs_rreal_3_t *restrict diipf = fvq->diipf;
  const cs_rreal_3_t *restrict djjpf = fvq->djjpf;
  const cs_rreal_3_t *restrict diipb = fvq->diipb;

  /* Local variables */

  cs_real_t *df_limiter = nullptr;

  char var_name[64];

  using grad_t = cs_rreal_t[3][3];
  grad_t *gradv;

  cs_field_t *f = nullptr;

  /* Dispatch */
  cs_dispatch_context ctx;
  if (idtvar < 0)
    ctx.set_use_gpu(false);  /* steady case not ported to GPU */

  cs_dispatch_sum_type_t i_sum_type = ctx.get_parallel_for_i_faces_sum_type(m);
  cs_dispatch_sum_type_t b_sum_type = ctx.get_parallel_for_b_faces_sum_type(m);

  /* 1. Initialization */

  /* Allocate work arrays */
  CS_MALLOC_HD(gradv, n_cells_ext, grad_t, cs_alloc_mode);

  /* Choose gradient type */

  cs_halo_type_t halo_type = CS_HALO_STANDARD;
  cs_gradient_type_t gradient_type = CS_GRADIENT_GREEN_ITER;

  cs_gradient_type_by_imrgra(eqp.d_gradient_r,
                             &gradient_type,
                             &halo_type);

  /* Handle cases where only the previous values (already synchronized)
     or current values are provided */

  if (pvar != nullptr)
    cs_halo_sync_r(halo, halo_type, false, pvar);
  if (pvara == nullptr)
    pvara = (const cs_real_3_t *)pvar;

  const cs_real_3_t  *restrict _pvar
    = (pvar != nullptr) ? (const cs_real_3_t  *)pvar : pvara;

  int df_limiter_id = eqp.diffusion_limiter_id;
  if (df_limiter_id > -1)
    df_limiter = cs_field_by_id(df_limiter_id)->val;

  /* logging info */

  if (f_id != -1) {
    f = cs_field_by_id(f_id);
    snprintf(var_name, 63, "%s", f->name);
  }
  else
    strncpy(var_name, "[anisotropic left diffusion, vector]", 63);
  var_name[63] = '\0';

  if (eqp.verbosity > 2) {
    if (f != nullptr)
      bft_printf("Calling cs_anisotropic_left_diffusion_vector for %s.\n",
                 f->name);
    else
      bft_printf("Calling cs_anisotropic_left_diffusion_vector for nullptr.\n");
  }

 /* Update BC coeffs */

  cs_boundary_conditions_update_bc_coeff_face_values_strided<3>
    (ctx, f, bc_coeffs, inc, &eqp, _pvar);

  /* 2. Compute the diffusive part with reconstruction */

  cs_real_t *bounds = nullptr;

  /* Compute the gradient of the current variable if needed */

  if (ircflp == 1 || ivisep == 1) {

    if (eqp.rc_clip_factor >= 0)
      CS_MALLOC_HD(bounds, n_cells_ext, cs_real_t, cs_alloc_mode);

    cs_gradient_vector_synced_input(var_name,
                                    gradient_type,
                                    halo_type,
                                    inc,
                                    eqp.nswrgr,
                                    eqp.verbosity,
                                    (cs_gradient_limit_t)(eqp.d_imligr),
                                    eqp.epsrgr,
                                    eqp.d_climgr,
                                    bc_coeffs,
                                    _pvar,
                                    nullptr, /* weighted gradient */
                                    gradv,
                                    bounds);

    if (eqp.rc_clip_factor >= 0) {
      cs_convection_diffusion_adjust_and_check_bounds_strided
        (ctx,
         var_name,
         eqp,
         true, // face gradient reconstruction
         ircflb,
         m,
         fvq,
         gradv,
         df_limiter,
         bounds);
    }

  }
  else {
    ctx.parallel_for(n_cells_ext, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
      for (cs_lnum_t isou = 0; isou < 3; isou++) {
        for (cs_lnum_t jsou = 0; jsou < 3; jsou++)
          gradv[cell_id][isou][jsou] = 0.;
      }
    });
  }

  /* ======================================================================
     ---> Contribution from interior faces
     ======================================================================*/

  /* Steady */
  if (idtvar < 0) {

    cs_host_context &h_ctx = static_cast<cs_host_context&>(ctx);

    h_ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

      cs_lnum_t c_id0 = i_face_cells[face_id][0];
      cs_lnum_t c_id1 = i_face_cells[face_id][1];

      cs_real_t pip[3], pjp[3], pipr[3], pjpr[3], fluxi[3], fluxj[3];

      cs_real_t bldfrp = (cs_real_t) ircflp;
      /* Local limitation of the reconstruction */
      if (df_limiter != nullptr && ircflp > 0)
        bldfrp = cs::max(cs::min(df_limiter[c_id0], df_limiter[c_id1]), 0.);

      /* X-Y-Z components, p = u, v, w */
      for (cs_lnum_t isou = 0; isou < 3; isou++) {

        cs_real_t dpvf[3];

        for (cs_lnum_t jsou = 0; jsou < 3; jsou++) {
          dpvf[jsou] = 0.5*(gradv[c_id0][isou][jsou] + gradv[c_id1][isou][jsou]);
        }

        cs_real_t pi  = _pvar[c_id0][isou];
        cs_real_t pj  = _pvar[c_id1][isou];

        cs_real_t pia = pvara[c_id0][isou];
        cs_real_t pja = pvara[c_id1][isou];

        /* reconstruction only if IRCFLP = 1 */
        pip[isou] = pi + bldfrp * (cs_math_3_dot_product(dpvf,
                                                         diipf[face_id]));
        pjp[isou] = pj + bldfrp * (cs_math_3_dot_product(dpvf,
                                                         djjpf[face_id]));

        pipr[isou] = pi /relaxp - (1.-relaxp)/relaxp * pia
                     + bldfrp * (cs_math_3_dot_product(dpvf,
                                                       diipf[face_id]));
        pjpr[isou] = pj /relaxp - (1.-relaxp)/relaxp * pja
                     + bldfrp * (cs_math_3_dot_product(dpvf,
                                                       djjpf[face_id]));

      }

      for (cs_lnum_t isou = 0; isou < 3; isou++) {
        fluxi[isou] = - i_visc[face_id][0][isou]*(pipr[0] - pjp[0])
                      - i_visc[face_id][1][isou]*(pipr[1] - pjp[1])
                      - i_visc[face_id][2][isou]*(pipr[2] - pjp[2]);
        fluxj[isou] =   i_visc[face_id][0][isou]*(pip[0] - pjpr[0])
                      + i_visc[face_id][1][isou]*(pip[1] - pjpr[1])
                      + i_visc[face_id][2][isou]*(pip[2] - pjpr[2]);
      }

      if (c_id0 < n_cells)
        cs_dispatch_sum<3>(rhs[c_id0], fluxi, i_sum_type);
      if (c_id1 < n_cells)
        cs_dispatch_sum<3>(rhs[c_id1], fluxj, i_sum_type);
    });
  }

  /* Unsteady */
  else {

    ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

      cs_lnum_t c_id0 = i_face_cells[face_id][0];
      cs_lnum_t c_id1 = i_face_cells[face_id][1];

      cs_real_t pip[3], pjp[3];

      cs_real_t bldfrp = (cs_real_t) ircflp;
      /* Local limitation of the reconstruction */
      if (df_limiter != nullptr && ircflp > 0)
        bldfrp = cs::max(cs::min(df_limiter[c_id0], df_limiter[c_id1]),
                         0.);

      /* X-Y-Z components, p = u, v, w */
      for (cs_lnum_t isou = 0; isou < 3; isou++) {
        cs_real_t dpvf[3];

        for (cs_lnum_t jsou = 0; jsou < 3; jsou++) {
          dpvf[jsou] = 0.5*(gradv[c_id0][isou][jsou] + gradv[c_id1][isou][jsou]);
        }

        cs_real_t pi = _pvar[c_id0][isou];
        cs_real_t pj = _pvar[c_id1][isou];

        pip[isou] = pi + bldfrp * (cs_math_3_dot_product(dpvf,
                                                         diipf[face_id]));
        pjp[isou] = pj + bldfrp * (cs_math_3_dot_product(dpvf,
                                                         djjpf[face_id]));
      }

      cs_real_t fluxi[3], fluxj[3];
      for (cs_lnum_t isou = 0; isou < 3; isou++) {
        cs_real_t flux =   i_visc[face_id][0][isou]*(pip[0] - pjp[0])
                         + i_visc[face_id][1][isou]*(pip[1] - pjp[1])
                         + i_visc[face_id][2][isou]*(pip[2] - pjp[2]);

        fluxj[isou] = thetap * flux;
        fluxi[isou] = - fluxj[isou];
      }

      if (c_id0 < n_cells)
        cs_dispatch_sum<3>(rhs[c_id0], fluxi, i_sum_type);
      if (c_id1 < n_cells)
        cs_dispatch_sum<3>(rhs[c_id1], fluxj, i_sum_type);
    });
  }

  /* ======================================================================
     ---> Contribution from boundary faces
     ======================================================================*/

  /* Steady */
  if (idtvar < 0) {

    const cs_real_3_t  *cofafv = (const cs_real_3_t  *)bc_coeffs->af;
    const cs_real_33_t *cofbfv = (const cs_real_33_t *)bc_coeffs->bf;

    cs_host_context &h_ctx = static_cast<cs_host_context&>(ctx);

    h_ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

      cs_lnum_t c_id = b_face_cells[face_id];

      cs_real_t bldfrp = (cs_real_t) ircflb;
      /* Local limitation of the reconstruction */
      if (df_limiter != nullptr && ircflb > 0)
        bldfrp = cs::max(df_limiter[c_id], 0.);

      const cs_rreal_t *diipbv = diipb[face_id];
      cs_real_t pipr[3], fluxi[3] = {0, 0, 0};

      for (cs_lnum_t k = 0; k < 3; k++) {
        cs_real_t pir  =   _pvar[c_id][k]/relaxp
                         - (1.-relaxp)/relaxp*pvara[c_id][k];

        pipr[k] = pir + bldfrp*(  gradv[c_id][k][0]*diipbv[0]
                                + gradv[c_id][k][1]*diipbv[1]
                                + gradv[c_id][k][2]*diipbv[2]);

      }

      /* X-Y-Z components, p = u, v, w */
      for (cs_lnum_t i = 0; i < 3; i++) {
        cs_real_t pfacd = inc*cofafv[face_id][i];

        /*coefu and cofuf and b_visc are matrices */
        for (cs_lnum_t j = 0; j < 3; j++) {
          pfacd += cofbfv[face_id][i][j]*pipr[j];
        }

        fluxi[i] -= b_visc[face_id] * pfacd;
      }

      cs_dispatch_sum<3>(rhs[c_id], fluxi, b_sum_type);
    });
  }

  /* Unsteady */
  else {

    const var_t *flux_d = (var_t *)bc_coeffs->flux_diff;

    ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {
      cs_lnum_t c_id = b_face_cells[face_id];

      cs_real_t fluxi[3];
      /* X-Y-Z components, p = u, v, w */
      for (cs_lnum_t i = 0; i < 3; i++) {
        cs_real_t flux = thetap * b_visc[face_id] * flux_d[face_id][i];
        fluxi[i] = -flux;
      }

      cs_dispatch_sum<3>(rhs[c_id], fluxi, b_sum_type);
    });
  } /* idtvar */

  /* 3. Computation of the transpose grad(vel) term and grad(-2/3 div(vel)) */

  if (ivisep == 1 && idiffp == 1) {
    cs_convection_anisotropic_leff_diffusion_secvis
      (ctx,
       m, cs_glob_mesh_quantities,
       i_visc,
       i_secvis,
       gradv,
       rhs);
  }

  ctx.wait();

  /* Free memory */
  CS_FREE(bounds);
  CS_FREE(gradv);
}

/*-----------------------------------------------------------------------------*/
/*!
 * \brief Add explicit part of the terms of diffusion by a right-multiplying
 * symmetric tensorial diffusivity for a transport equation of a vector field
 * \f$ \vect{\varia} \f$.
 *
 * More precisely, the right hand side \f$ \vect{Rhs} \f$ is updated as
 * follows:
 * \f[
 * \vect{Rhs} = \vect{Rhs} - \sum_{\fij \in \Facei{\celli}}      \left(
 *      - \gradt_\fij \vect{\varia} \tens{\mu}_\fij  \cdot \vect{S}_\ij  \right)
 * \f]
 *
 * Warning:
 * - \f$ \vect{Rhs} \f$ has already been initialized before calling the present
 *   function
 * - mind the sign minus
 *
 * \param[in]     idtvar        indicator of the temporal scheme
 * \param[in]     f_id          index of the current variable
 * \param[in]     eqp           equation parameters
 * \param[in]     inc           indicator
 *                               - 0 when solving an increment
 *                               - 1 otherwise
 * \param[in]     pvar          solved variable (current time step)
 * \param[in]     pvara         solved variable (previous time step)
 * \param[in]     bc_coeffs     boundary condition structure for the variable
 * \param[in]     i_visc        \f$ \tens{\mu}_\fij \dfrac{S_\fij}{\ipf\jpf} \f$
 *                               at interior faces for the r.h.s.
 * \param[in]     b_visc        \f$ \dfrac{S_\fib}{\ipf \centf} \f$
 *                               at border faces for the r.h.s.
 * \param[in]     viscel        symmetric cell tensor \f$ \tens{\mu}_\celli \f$
 * \param[in]     weighf        internal face weight between cells i j in case
 *                               of tensor diffusion
 * \param[in]     weighb        boundary face weight for cells i in case
 *                               of tensor diffusion
 * \param[in,out] rhs           right hand side \f$ \vect{Rhs} \f$
 */
/*----------------------------------------------------------------------------*/

void
cs_anisotropic_right_diffusion_vector
(
  int                           idtvar,
  int                           f_id,
  const cs_equation_param_t     eqp,
  int                           inc,
  cs_real_3_t         *restrict pvar,
  const cs_real_3_t   *restrict pvara,
  cs_field_bc_coeffs_t         *bc_coeffs,
  const cs_real_t               i_visc[],
  const cs_real_t               b_visc[],
  cs_real_6_t         *restrict viscel,
  const cs_real_2_t             weighf[],
  const cs_real_t               weighb[],
  cs_real_3_t         *restrict rhs
)
{
  CS_PROFILE_FUNC_RANGE();
  using var_t = cs_real_t[3];

  const int ircflp = eqp.ircflu;
  const int ircflb = (ircflp > 0) ? eqp.b_diff_flux_rc : 0;
  const double relaxp = eqp.relaxv;
  const double thetap = eqp.theta;

  const cs_mesh_t  *m = cs_glob_mesh;
  const cs_halo_t  *halo = m->halo;
  cs_mesh_quantities_t  *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;

  const cs_lnum_2_t *restrict i_face_cells = m->i_face_cells;
  const cs_lnum_t *restrict b_face_cells = m->b_face_cells;
  const cs_real_3_t *restrict cell_cen = fvq->cell_cen;
  const cs_nreal_3_t *restrict i_face_u_normal = fvq->i_face_u_normal;
  const cs_nreal_3_t *restrict b_face_u_normal = fvq->b_face_u_normal;
  const cs_real_t *restrict i_face_surf = fvq->i_face_surf;
  const cs_real_t *restrict b_face_surf = fvq->b_face_surf;
  const cs_real_3_t *restrict i_face_cog = fvq->i_face_cog;
  const cs_real_3_t *restrict b_face_cog = fvq->b_face_cog;

  /* Dispatch */
  cs_dispatch_context ctx;
  if (idtvar < 0)
    ctx.set_use_gpu(false);  /* steady case not ported to GPU */

  cs_dispatch_sum_type_t i_sum_type = ctx.get_parallel_for_i_faces_sum_type(m);
  cs_dispatch_sum_type_t b_sum_type = ctx.get_parallel_for_b_faces_sum_type(m);

  /* Local variables */

  cs_real_t *df_limiter = nullptr;

  char var_name[64];

  cs_real_6_t *viscce;
  using grad_t = cs_rreal_t[3][3];
  grad_t *grad;

  cs_field_t *f = nullptr;

  /* 1. Initialization */

  viscce = nullptr;

  /* Allocate work arrays */
  CS_MALLOC_HD(grad, n_cells_ext, grad_t, cs_alloc_mode);

  /* Choose gradient type */

  cs_halo_type_t halo_type = CS_HALO_STANDARD;
  cs_gradient_type_t gradient_type = CS_GRADIENT_GREEN_ITER;

  cs_gradient_type_by_imrgra(eqp.d_gradient_r,
                             &gradient_type,
                             &halo_type);

  /* Handle cases where only the previous values (already synchronized)
     or current values are provided */

  if (pvar != nullptr)
    cs_halo_sync_r(halo, halo_type, false, pvar);
  if (pvara == nullptr)
    pvara = (const cs_real_3_t *)pvar;

  const cs_real_3_t  *restrict _pvar
    = (pvar != nullptr) ? (const cs_real_3_t  *)pvar : pvara;

  int df_limiter_id = eqp.diffusion_limiter_id;
  if (df_limiter_id > -1)
    df_limiter = cs_field_by_id(df_limiter_id)->val;

  /* logging info */

  if (f_id != -1) {
    f = cs_field_by_id(f_id);

    snprintf(var_name, 63, "%s", f->name);
  }
  else
    strncpy(var_name, "[anisotropic right diffusion, vector]", 63);
  var_name[63] = '\0';

  if (eqp.verbosity > 2) {
    if (f != nullptr)
      bft_printf("Calling cs_anisotropic_right_diffusion_vector for %s.\n",
                 f->name);
    else
      bft_printf("Calling cs_anisotropic_right_diffusion_vector for nullptr.\n");
  }

  viscce = viscel;

  /* Update BC coeffs */

  cs_boundary_conditions_update_bc_coeff_face_values_strided<3>
    (ctx, f, bc_coeffs, inc, &eqp, _pvar);

  /* 2. Compute the diffusive part with reconstruction */

  cs_real_t *bounds = nullptr;

  /* Compute the gradient of the current variable if needed */

  if (ircflp == 1) {

    if (eqp.rc_clip_factor >= 0 && idtvar >= 0)
      CS_MALLOC_HD(bounds, n_cells_ext, cs_real_t, cs_alloc_mode);

    cs_gradient_vector_synced_input(var_name,
                                    gradient_type,
                                    halo_type,
                                    inc,
                                    eqp.nswrgr,
                                    eqp.verbosity,
                                    (cs_gradient_limit_t)(eqp.d_imligr),
                                    eqp.epsrgr,
                                    eqp.d_climgr,
                                    bc_coeffs,
                                    _pvar,
                                    nullptr, /* weighted gradient */
                                    grad,
                                    bounds);

    if (eqp.rc_clip_factor >= 0) {
      cs_convection_diffusion_adjust_and_check_bounds_strided<3>
        (ctx,
         var_name,
         eqp,
         false, // cell gradient reconstr.
         1, // possible exchanges if cpl
         m,
         fvq,
         grad,
         df_limiter,
         bounds);
    }

  }
  else {
    ctx.parallel_for(n_cells_ext, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
      for (cs_lnum_t isou = 0; isou < 3; isou++) {
        for (cs_lnum_t jsou = 0; jsou < 3; jsou++)
          grad[cell_id][isou][jsou] = 0.;
      }
    });
  }

  /* ======================================================================
     ---> Contribution from interior faces
     ======================================================================*/

  /* Steady */
  if (idtvar < 0) {

    cs_host_context &h_ctx = static_cast<cs_host_context&>(ctx);

    h_ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

      cs_lnum_t c_id0 = i_face_cells[face_id][0];
      cs_lnum_t c_id1 = i_face_cells[face_id][1];

      cs_real_t visci[3][3], viscj[3][3];
      cs_real_t diippf[3], djjppf[3], pipp[3], pjpp[3];
      cs_real_t  pir[3], pjr[3], pippr[3], pjppr[3];
      cs_real_t  pi[3], pj[3], pia[3], pja[3];

      for (cs_lnum_t isou = 0; isou < 3; isou++) {
        pi[isou] = _pvar[c_id0][isou];
        pj[isou] = _pvar[c_id1][isou];
        pia[isou] = pvara[c_id0][isou];
        pja[isou] = pvara[c_id1][isou];
      }

      cs_real_t bldfrp = (cs_real_t) ircflp;
      /* Local limitation of the reconstruction */
      if (df_limiter != nullptr && ircflp > 0)
        bldfrp = cs::max(cs::min(df_limiter[c_id0], df_limiter[c_id1]), 0.);

      /* Recompute II' and JJ' at this level */

      visci[0][0] = viscce[c_id0][0];
      visci[1][1] = viscce[c_id0][1];
      visci[2][2] = viscce[c_id0][2];
      visci[1][0] = viscce[c_id0][3];
      visci[0][1] = viscce[c_id0][3];
      visci[2][1] = viscce[c_id0][4];
      visci[1][2] = viscce[c_id0][4];
      visci[2][0] = viscce[c_id0][5];
      visci[0][2] = viscce[c_id0][5];

      /* IF.Ki.S / ||Ki.S||^2 */
      cs_real_t fikdvi_s = weighf[face_id][0] * i_face_surf[face_id];

      /* II" = IF + FI" */
      for (cs_lnum_t i = 0; i < 3; i++) {
        diippf[i] =   i_face_cog[face_id][i]-cell_cen[c_id0][i]
                    - fikdvi_s*(  visci[0][i]*i_face_u_normal[face_id][0]
                                + visci[1][i]*i_face_u_normal[face_id][1]
                                + visci[2][i]*i_face_u_normal[face_id][2]);
      }

      viscj[0][0] = viscce[c_id1][0];
      viscj[1][1] = viscce[c_id1][1];
      viscj[2][2] = viscce[c_id1][2];
      viscj[1][0] = viscce[c_id1][3];
      viscj[0][1] = viscce[c_id1][3];
      viscj[2][1] = viscce[c_id1][4];
      viscj[1][2] = viscce[c_id1][4];
      viscj[2][0] = viscce[c_id1][5];
      viscj[0][2] = viscce[c_id1][5];

      /* FJ.Kj.S / ||Kj.S||^2 */
      cs_real_t fjkdvi_s = weighf[face_id][1] * i_face_surf[face_id];

      /* JJ" = JF + FJ" */
      for (cs_lnum_t i = 0; i < 3; i++) {
        djjppf[i] =  i_face_cog[face_id][i]-cell_cen[c_id1][i]
                    + fjkdvi_s*(  viscj[0][i]*i_face_u_normal[face_id][0]
                                + viscj[1][i]*i_face_u_normal[face_id][1]
                                + viscj[2][i]*i_face_u_normal[face_id][2]);
      }

      cs_real_t fluxi[3], fluxj[3];

      for (cs_lnum_t isou = 0; isou < 3; isou++) {
        /* p in I" and J" */
        pipp[isou] = pi[isou] + bldfrp*(  grad[c_id0][isou][0]*diippf[0]
                                        + grad[c_id0][isou][1]*diippf[1]
                                        + grad[c_id0][isou][2]*diippf[2]);
        pjpp[isou] = pj[isou] + bldfrp*(  grad[c_id1][isou][0]*djjppf[0]
                                        + grad[c_id1][isou][1]*djjppf[1]
                                        + grad[c_id1][isou][2]*djjppf[2]);

        pir[isou] = pi[isou]/relaxp - (1.-relaxp)/relaxp * pia[isou];
        pjr[isou] = pj[isou]/relaxp - (1.-relaxp)/relaxp * pja[isou];

        /* pr in I" and J" */
        pippr[isou] = pir[isou] + bldfrp*(  grad[c_id0][isou][0]*diippf[0]
                                          + grad[c_id0][isou][1]*diippf[1]
                                          + grad[c_id0][isou][2]*diippf[2]);
        pjppr[isou] = pjr[isou] + bldfrp*(  grad[c_id1][isou][0]*djjppf[0]
                                          + grad[c_id1][isou][1]*djjppf[1]
                                          + grad[c_id1][isou][2]*djjppf[2]);

        fluxi[isou] = - i_visc[face_id]*(pippr[isou] - pjpp[isou]);
        fluxj[isou] =   i_visc[face_id]*(pipp[isou] - pjppr[isou]);
      }

      if (c_id0 < n_cells)
        cs_dispatch_sum<3>(rhs[c_id0], fluxi, i_sum_type);
      if (c_id1 < n_cells)
        cs_dispatch_sum<3>(rhs[c_id1], fluxj, i_sum_type);
    });

  }

  /* Unsteady */
  else {

    ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

      cs_lnum_t c_id0 = i_face_cells[face_id][0];
      cs_lnum_t c_id1 = i_face_cells[face_id][1];

      cs_real_t visci[3][3], viscj[3][3];
      cs_real_t diippf[3], djjppf[3], pipp[3], pjpp[3];
      cs_real_t pi[3], pj[3];

      for (cs_lnum_t isou = 0; isou < 3; isou++) {
        pi[isou] = _pvar[c_id0][isou];
        pj[isou] = _pvar[c_id1][isou];
      }

      cs_real_t bldfrp = (cs_real_t) ircflp;
      /* Local limitation of the reconstruction */
      if (df_limiter != nullptr && ircflp > 0)
        bldfrp = cs::max(cs::min(df_limiter[c_id0], df_limiter[c_id1]),
                         0.);

      /* Recompute II' and JJ' at this level */

      visci[0][0] = viscce[c_id0][0];
      visci[1][1] = viscce[c_id0][1];
      visci[2][2] = viscce[c_id0][2];
      visci[1][0] = viscce[c_id0][3];
      visci[0][1] = viscce[c_id0][3];
      visci[2][1] = viscce[c_id0][4];
      visci[1][2] = viscce[c_id0][4];
      visci[2][0] = viscce[c_id0][5];
      visci[0][2] = viscce[c_id0][5];

      /* IF.Ki.S / ||Ki.S||^2 */
      cs_real_t fikdvi_s = weighf[face_id][0] * i_face_surf[face_id];

      /* II" = IF + FI" */
      for (cs_lnum_t i = 0; i < 3; i++) {
        diippf[i] =   i_face_cog[face_id][i]-cell_cen[c_id0][i]
                    - fikdvi_s*(  visci[0][i]*i_face_u_normal[face_id][0]
                                + visci[1][i]*i_face_u_normal[face_id][1]
                                + visci[2][i]*i_face_u_normal[face_id][2]);
      }

      viscj[0][0] = viscce[c_id1][0];
      viscj[1][1] = viscce[c_id1][1];
      viscj[2][2] = viscce[c_id1][2];
      viscj[1][0] = viscce[c_id1][3];
      viscj[0][1] = viscce[c_id1][3];
      viscj[2][1] = viscce[c_id1][4];
      viscj[1][2] = viscce[c_id1][4];
      viscj[2][0] = viscce[c_id1][5];
      viscj[0][2] = viscce[c_id1][5];

      /* FJ.Kj.S / ||Kj.S||^2 */
      cs_real_t fjkdvi_s = weighf[face_id][1] * i_face_surf[face_id];

      /* JJ" = JF + FJ" */
      for (cs_lnum_t i = 0; i < 3; i++) {
        djjppf[i] =   i_face_cog[face_id][i]-cell_cen[c_id1][i]
                    + fjkdvi_s*(  viscj[0][i]*i_face_u_normal[face_id][0]
                                + viscj[1][i]*i_face_u_normal[face_id][1]
                                + viscj[2][i]*i_face_u_normal[face_id][2]);
      }

      cs_real_t fluxi[3], fluxj[3];

      for (cs_lnum_t isou = 0; isou < 3; isou++) {
        /* p in I" and J" */
        pipp[isou] =  pi[isou]
                    + bldfrp * cs_math_3_dot_product(grad[c_id0][isou], diippf);

        pjpp[isou] =  pj[isou]
                    + bldfrp * cs_math_3_dot_product(grad[c_id1][isou], djjppf);
      }

      if (bounds != nullptr) {
        cs_clip_quantity_strided<3>(bounds[c_id0], pi, pipp);
        cs_clip_quantity_strided<3>(bounds[c_id1], pj, pjpp);
      }

      for (cs_lnum_t isou = 0; isou < 3; isou++) {
        cs_real_t flux = i_visc[face_id]*(pipp[isou] - pjpp[isou]);

        fluxj[isou] =   thetap * flux;
        fluxi[isou] = - fluxj[isou];
      }

      if (c_id0 < n_cells)
        cs_dispatch_sum<3>(rhs[c_id0], fluxi, i_sum_type);
      if (c_id1 < n_cells)
        cs_dispatch_sum<3>(rhs[c_id1], fluxj, i_sum_type);
    });
  }

  /* ======================================================================
     ---> Contribution from boundary faces
     ======================================================================*/

  /* Steady */
  if (idtvar < 0) {

    const cs_real_3_t  *cofafv = (const cs_real_3_t  *)bc_coeffs->af;
    const cs_real_33_t *cofbfv = (const cs_real_33_t *)bc_coeffs->bf;

    cs_host_context &h_ctx = static_cast<cs_host_context&>(ctx);

    h_ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

      cs_lnum_t c_id = b_face_cells[face_id];

      cs_real_t pi[3], pia[3], pir[3], pippr[3];
      cs_real_t visci[3][3];
      cs_real_t diippf[3];

      for (cs_lnum_t isou = 0; isou < 3; isou++) {
        pi[isou] = pvar[c_id][isou];
        pia[isou] = pvara[c_id][isou];
        pir[isou] = pi[isou]/relaxp - (1.-relaxp)/relaxp*pia[isou];
      }

      cs_real_t bldfrp = (cs_real_t) ircflb;
      /* Local limitation of the reconstruction */
      if (df_limiter != nullptr && ircflb > 0)
        bldfrp = cs::max(df_limiter[c_id], 0.);

      /* Recompute II"
         --------------*/

      visci[0][0] = viscce[c_id][0];
      visci[1][1] = viscce[c_id][1];
      visci[2][2] = viscce[c_id][2];
      visci[1][0] = viscce[c_id][3];
      visci[0][1] = viscce[c_id][3];
      visci[2][1] = viscce[c_id][4];
      visci[1][2] = viscce[c_id][4];
      visci[2][0] = viscce[c_id][5];
      visci[0][2] = viscce[c_id][5];

      /* IF.Ki.S / ||Ki.S||^2 */
      cs_real_t fikdvi_s = weighb[face_id] * b_face_surf[face_id];

      /* II" = IF + FI" */
      for (cs_lnum_t i = 0; i < 3; i++) {
        diippf[i] = b_face_cog[face_id][i] - cell_cen[c_id][i]
                    - fikdvi_s*(  visci[0][i]*b_face_u_normal[face_id][0]
                                + visci[1][i]*b_face_u_normal[face_id][1]
                                + visci[2][i]*b_face_u_normal[face_id][2]);
      }
      for (cs_lnum_t isou = 0; isou < 3; isou++) {
        pippr[isou] = pir[isou] + bldfrp*(  grad[c_id][isou][0]*diippf[0]
                                          + grad[c_id][isou][1]*diippf[1]
                                          + grad[c_id][isou][2]*diippf[2]);
      }

      cs_real_t fluxi[3];
      for (cs_lnum_t isou = 0; isou < 3; isou++) {
        cs_real_t pfacd = inc*cofafv[face_id][isou];
        for (cs_lnum_t jsou = 0; jsou < 3; jsou++) {
          pfacd += cofbfv[face_id][isou][jsou]*pippr[jsou];
        }
        fluxi[isou] = -b_visc[face_id]*pfacd;
      }

      cs_dispatch_sum<3>(rhs[c_id], fluxi, b_sum_type);

    });

  }
      /* Unsteady */
  else {

    /* Working diffusive flux value */
    const var_t *flux_d = (var_t *)bc_coeffs->flux_diff;

    ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {
      cs_lnum_t c_id = b_face_cells[face_id];

      cs_real_t fluxi[3];
      for (cs_lnum_t i = 0; i < 3; i++) {
        cs_real_t flux = b_visc[face_id]*flux_d[face_id][i];
        fluxi[i] = -thetap * flux;
      }

      cs_dispatch_sum<3>(rhs[c_id], fluxi, b_sum_type);
    });

    ctx.wait();

  } /* idtvar */

  /* Free memory */
  CS_FREE(bounds);
  CS_FREE(grad);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add the explicit part of the diffusion terms with a symmetric tensor
 * diffusivity for a transport equation of a scalar field \f$ \varia \f$.
 *
 * More precisely, the right hand side \f$ Rhs \f$ is updated as
 * follows:
 * \f[
 * Rhs = Rhs - \sum_{\fij \in \Facei{\celli}}      \left(
 *      - \tens{\mu}_\fij \gradv_\fij \varia \cdot \vect{S}_\ij  \right)
 * \f]
 *
 * Warning:
 * - \f$ Rhs \f$ has already been initialized before
 *   calling cs_anisotropic_diffusion_scalar!
 * - mind the sign minus
 *
 * \param[in]     idtvar        indicator of the temporal scheme
 * \param[in]     f_id          index of the current variable
 * \param[in]     eqp           equation parameters
 * \param[in]     inc           indicator
 *                               - 0 when solving an increment
 *                               - 1 otherwise
 * \param[in]     pvar          solved variable (current time step)
 * \param[in]     pvara         solved variable (previous time step)
 * \param[in]     bc_coeffs     boundary condition structure for the variable
 * \param[in]     i_visc        \f$ \mu_\fij \dfrac{S_\fij}{\ipf \jpf} \f$
 *                               at interior faces for the r.h.s.
 * \param[in]     b_visc        \f$ \mu_\fib \dfrac{S_\fib}{\ipf \centf} \f$
 *                               at border faces for the r.h.s.
 * \param[in]     viscel        symmetric cell tensor \f$ \tens{\mu}_\celli \f$
 * \param[in]     weighf        internal face weight between cells i j in case
 *                               of tensor diffusion
 * \param[in]     weighb        boundary face weight for cells i in case
 *                               of tensor diffusion
 * \param[in,out] rhs           right hand side \f$ \vect{Rhs} \f$
 */
/*----------------------------------------------------------------------------*/

void
cs_anisotropic_diffusion_tensor(int                          idtvar,
                                int                          f_id,
                                const cs_equation_param_t    eqp,
                                int                          inc,
                                cs_real_6_t        *restrict pvar,
                                const cs_real_6_t  *restrict pvara,
                                cs_field_bc_coeffs_t        *bc_coeffs,
                                const cs_real_t              i_visc[],
                                const cs_real_t              b_visc[],
                                cs_real_6_t        *restrict viscel,
                                const cs_real_2_t            weighf[],
                                const cs_real_t              weighb[],
                                cs_real_6_t        *restrict rhs)
{
  CS_PROFILE_FUNC_RANGE();
  using var_t = cs_real_t[6];

  const int ircflp = eqp.ircflu;
  const int ircflb = (ircflp > 0) ? eqp.b_diff_flux_rc : 0;
  const double relaxp = eqp.relaxv;
  const double thetap = eqp.theta;

  const cs_mesh_t  *m = cs_glob_mesh;
  const cs_halo_t  *halo = m->halo;
  cs_mesh_quantities_t  *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;

  const cs_lnum_2_t *restrict i_face_cells = m->i_face_cells;
  const cs_lnum_t *restrict b_face_cells = m->b_face_cells;
  const cs_real_3_t *restrict cell_cen = fvq->cell_cen;
  const cs_real_t *restrict i_face_surf = fvq->i_face_surf;
  const cs_real_t *restrict b_face_surf = fvq->b_face_surf;
  const cs_nreal_3_t *restrict i_face_u_normal = fvq->i_face_u_normal;
  const cs_nreal_3_t *restrict b_face_u_normal = fvq->b_face_u_normal;
  const cs_real_3_t *restrict i_face_cog = fvq->i_face_cog;
  const cs_real_3_t *restrict b_face_cog = fvq->b_face_cog;

  /* Dispatch */
  cs_dispatch_context ctx;
  if (idtvar < 0)
    ctx.set_use_gpu(false);  /* steady case not ported to GPU */

  cs_dispatch_sum_type_t i_sum_type = ctx.get_parallel_for_i_faces_sum_type(m);
  cs_dispatch_sum_type_t b_sum_type = ctx.get_parallel_for_b_faces_sum_type(m);

  /* Local variables */

  cs_real_t *df_limiter = nullptr;

  char var_name[64];

  cs_real_6_t *viscce = nullptr;
  cs_real_6_t *w2 = nullptr;

  cs_field_t *f = nullptr;

  /* Allocate work arrays */
  cs_real_63_t *grad;
  CS_MALLOC_HD(grad, n_cells_ext, cs_real_63_t, cs_alloc_mode);

  /* Choose gradient type */
  cs_halo_type_t halo_type = CS_HALO_STANDARD;
  cs_gradient_type_t gradient_type = CS_GRADIENT_GREEN_ITER;

  cs_gradient_type_by_imrgra(eqp.d_gradient_r,
                             &gradient_type,
                             &halo_type);

  /* Handle cases where only the previous values (already synchronized)
     or current values are provided */

  if (pvar != nullptr)
    cs_halo_sync(m->halo, halo_type, false, pvar);
  if (pvara == nullptr)
    pvara = (const cs_real_6_t *)pvar;

  const cs_real_6_t  *restrict _pvar
    = (pvar != nullptr) ? (const cs_real_6_t  *)pvar : pvara;

  int df_limiter_id = eqp.diffusion_limiter_id;
  if (df_limiter_id > -1)
    df_limiter = cs_field_by_id(df_limiter_id)->val;

  /* Logging info */

  if (f_id != -1) {
    f = cs_field_by_id(f_id);

    snprintf(var_name, 63, "%s", f->name);
  }
  else
    strncpy(var_name, "[anisotropic diffusion, tensor]", 63);
  var_name[63] = '\0';

  if (eqp.verbosity > 2) {
    if (f != nullptr)
      bft_printf("Calling cs_anisotropic_diffusion_tensor for %s.\n",
                 f->name);
    else
      bft_printf("Calling cs_anisotropic_diffusion_tensor for nullptr.\n");
  }

  /* Porosity fields */
  cs_field_t *fporo = cs_field_by_name_try("porosity");
  cs_field_t *ftporo = cs_field_by_name_try("tensorial_porosity");

  cs_real_t *porosi = nullptr;
  cs_real_6_t *porosf = nullptr;

  if (cs_glob_porous_model == 1 || cs_glob_porous_model == 2) {
    porosi = fporo->val;
    if (ftporo != nullptr) {
      porosf = (cs_real_6_t *)ftporo->val;
    }
  }

  /* Without porosity */
  if (porosi == nullptr) {
    viscce = viscel;

    /* With porosity */
  }
  else if (porosi != nullptr && porosf == nullptr) {
    CS_MALLOC_HD(w2, n_cells_ext, cs_real_6_t, cs_alloc_mode);
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
      for (cs_lnum_t isou = 0; isou < 6; isou++) {
        w2[cell_id][isou] = porosi[cell_id]*viscel[cell_id][isou];
      }
    });
    ctx.wait();
    viscce = w2;
    /* With tensorial porosity */
  }
  else if (porosi != nullptr && porosf != nullptr) {
    CS_MALLOC_HD(w2, n_cells_ext, cs_real_6_t, cs_alloc_mode);
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
      cs_math_sym_33_product(porosf[cell_id],
                             viscel[cell_id],
                             w2[cell_id]);
    });
    ctx.wait();
    viscce = w2;
  }

  /* ---> Periodicity and parallelism treatment of symmetric tensors */
  cs_halo_sync_r(halo, halo_type, false, viscce);

  /* Update BC coeffs */

  cs_boundary_conditions_update_bc_coeff_face_values_strided<6>
    (ctx, f, bc_coeffs, inc, &eqp, _pvar);

  /* 2. Compute the diffusive part with reconstruction */

  cs_real_t *bounds = nullptr;

  /* ======================================================================
     ---> Compute the gradient of the current variable if needed
     ======================================================================*/

  if (ircflp == 1) {

    const cs_real_t rc_clip_factor
      = (eqp.ircflu != 0) ? eqp.rc_clip_factor : -1;
    if (rc_clip_factor >= 0)
      CS_MALLOC_HD(bounds, n_cells_ext, cs_real_t, cs_alloc_mode);

    cs_gradient_tensor_synced_input(var_name,
                                    gradient_type,
                                    halo_type,
                                    inc,
                                    eqp.nswrgr,
                                    eqp.verbosity,
                                    (cs_gradient_limit_t)(eqp.d_imligr),
                                    eqp.epsrgr,
                                    eqp.d_climgr,
                                    bc_coeffs,
                                    _pvar,
                                    grad,
                                    bounds);

  }
  else {
    ctx.parallel_for(n_cells_ext, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
      for (cs_lnum_t isou = 0; isou < 6; isou++) {
        for (cs_lnum_t jsou = 0; jsou < 3; jsou++)
          grad[cell_id][isou][jsou] = 0.;
      }
    });
  }

  /* ======================================================================
     ---> Contribution from interior faces
     ======================================================================*/

  /* Steady */
  if (idtvar < 0) {

    cs_host_context &h_ctx = static_cast<cs_host_context&>(ctx);

    h_ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

      cs_lnum_t c_id0 = i_face_cells[face_id][0];
      cs_lnum_t c_id1 = i_face_cells[face_id][1];

      cs_real_t visci[3][3], viscj[3][3];
      cs_real_t diippf[3], djjppf[3], pipp[6], pjpp[6];
      cs_real_t  pir[6], pjr[6], pippr[6], pjppr[6];
      cs_real_t  pi[6], pj[6], pia[6], pja[6];
      cs_real_t fluxi[6], fluxj[6];

      for (cs_lnum_t isou = 0; isou < 6; isou++) {
        pi[isou] = _pvar[c_id0][isou];
        pj[isou] = _pvar[c_id1][isou];
        pia[isou] = pvara[c_id0][isou];
        pja[isou] = pvara[c_id1][isou];
      }

      cs_real_t bldfrp = (cs_real_t) ircflp;
      /* Local limitation of the reconstruction */
      if (df_limiter != nullptr && ircflp > 0)
        bldfrp = cs::max(cs::min(df_limiter[c_id0], df_limiter[c_id1]),
                         0.);

      /* Recompute II" and JJ"
         ----------------------*/

      visci[0][0] = viscce[c_id0][0];
      visci[1][1] = viscce[c_id0][1];
      visci[2][2] = viscce[c_id0][2];
      visci[1][0] = viscce[c_id0][3];
      visci[0][1] = viscce[c_id0][3];
      visci[2][1] = viscce[c_id0][4];
      visci[1][2] = viscce[c_id0][4];
      visci[2][0] = viscce[c_id0][5];
      visci[0][2] = viscce[c_id0][5];

      /* IF.Ki.S / ||Ki.S||^2 */
      cs_real_t fikdvi_s = weighf[face_id][0] * i_face_surf[face_id];

      /* II" = IF + FI" */
      for (cs_lnum_t i = 0; i < 3; i++) {
        diippf[i] =   i_face_cog[face_id][i]-cell_cen[c_id0][i]
                    - fikdvi_s*(  visci[0][i]*i_face_u_normal[face_id][0]
                                + visci[1][i]*i_face_u_normal[face_id][1]
                                + visci[2][i]*i_face_u_normal[face_id][2]);
      }

      viscj[0][0] = viscce[c_id1][0];
      viscj[1][1] = viscce[c_id1][1];
      viscj[2][2] = viscce[c_id1][2];
      viscj[1][0] = viscce[c_id1][3];
      viscj[0][1] = viscce[c_id1][3];
      viscj[2][1] = viscce[c_id1][4];
      viscj[1][2] = viscce[c_id1][4];
      viscj[2][0] = viscce[c_id1][5];
      viscj[0][2] = viscce[c_id1][5];

      /* FJ.Kj.S / ||Kj.S||^2 */
      cs_real_t fjkdvi_s = weighf[face_id][1] * i_face_surf[face_id];

      /* JJ" = JF + FJ" */
      for (cs_lnum_t i = 0; i < 3; i++) {
        djjppf[i] =   i_face_cog[face_id][i]-cell_cen[c_id1][i]
                    + fjkdvi_s*(  viscj[0][i]*i_face_u_normal[face_id][0]
                                + viscj[1][i]*i_face_u_normal[face_id][1]
                                + viscj[2][i]*i_face_u_normal[face_id][2]);
      }

      for (cs_lnum_t isou = 0; isou < 6; isou++) {
        /* p in I" and J" */
        pipp[isou] = pi[isou] + bldfrp*(  grad[c_id0][isou][0]*diippf[0]
                                        + grad[c_id0][isou][1]*diippf[1]
                                        + grad[c_id0][isou][2]*diippf[2]);
        pjpp[isou] = pj[isou] + bldfrp*(  grad[c_id1][isou][0]*djjppf[0]
                                        + grad[c_id1][isou][1]*djjppf[1]
                                        + grad[c_id1][isou][2]*djjppf[2]);

        pir[isou] = pi[isou]/relaxp - (1.-relaxp)/relaxp * pia[isou];
        pjr[isou] = pj[isou]/relaxp - (1.-relaxp)/relaxp * pja[isou];

        /* pr in I" and J" */
        pippr[isou] = pir[isou] + bldfrp*(  grad[c_id0][isou][0]*diippf[0]
                                          + grad[c_id0][isou][1]*diippf[1]
                                          + grad[c_id0][isou][2]*diippf[2]);
        pjppr[isou] = pjr[isou] + bldfrp*(  grad[c_id1][isou][0]*djjppf[0]
                                          + grad[c_id1][isou][1]*djjppf[1]
                                          + grad[c_id1][isou][2]*djjppf[2]);

        fluxi[isou] = - i_visc[face_id]*(pippr[isou] - pjpp[isou]);
        fluxj[isou] =   i_visc[face_id]*(pipp[isou] - pjppr[isou]);

      } // loop on isou

      if (c_id0 < n_cells)
        cs_dispatch_sum<6>(rhs[c_id0], fluxi, i_sum_type);
      if (c_id1 < n_cells)
        cs_dispatch_sum<6>(rhs[c_id1], fluxj, i_sum_type);

    });

    /* Unsteady */
  }
  else {

    ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

      cs_lnum_t c_id0 = i_face_cells[face_id][0];
      cs_lnum_t c_id1 = i_face_cells[face_id][1];

      cs_real_t visci[3][3], viscj[3][3];
      cs_real_t diippf[3], djjppf[3], pipp[6], pjpp[6];
      cs_real_t pi[6], pj[6];

      for (cs_lnum_t isou = 0; isou < 6; isou++) {
        pi[isou] = _pvar[c_id0][isou];
        pj[isou] = _pvar[c_id1][isou];
      }

      cs_real_t bldfrp = (cs_real_t) ircflp;
      /* Local limitation of the reconstruction */
      if (df_limiter != nullptr && ircflp > 0)
        bldfrp = cs::max(cs::min(df_limiter[c_id0], df_limiter[c_id1]),
                         0.);

      /* Recompute II" and JJ"
         ----------------------*/

      visci[0][0] = viscce[c_id0][0];
      visci[1][1] = viscce[c_id0][1];
      visci[2][2] = viscce[c_id0][2];
      visci[1][0] = viscce[c_id0][3];
      visci[0][1] = viscce[c_id0][3];
      visci[2][1] = viscce[c_id0][4];
      visci[1][2] = viscce[c_id0][4];
      visci[2][0] = viscce[c_id0][5];
      visci[0][2] = viscce[c_id0][5];

      /* IF.Ki.S / ||Ki.S||^2 */
      cs_real_t fikdvi_s = weighf[face_id][0] * i_face_surf[face_id];

      /* II" = IF + FI" */
      for (cs_lnum_t i = 0; i < 3; i++) {
        diippf[i] =   i_face_cog[face_id][i]-cell_cen[c_id0][i]
                    - fikdvi_s*(  visci[0][i]*i_face_u_normal[face_id][0]
                                + visci[1][i]*i_face_u_normal[face_id][1]
                                + visci[2][i]*i_face_u_normal[face_id][2]);
      }

      viscj[0][0] = viscce[c_id1][0];
      viscj[1][1] = viscce[c_id1][1];
      viscj[2][2] = viscce[c_id1][2];
      viscj[1][0] = viscce[c_id1][3];
      viscj[0][1] = viscce[c_id1][3];
      viscj[2][1] = viscce[c_id1][4];
      viscj[1][2] = viscce[c_id1][4];
      viscj[2][0] = viscce[c_id1][5];
      viscj[0][2] = viscce[c_id1][5];

      /* FJ.Kj.S / ||Kj.S||^2 */
      cs_real_t fjkdvi_s = weighf[face_id][1] * i_face_surf[face_id];

      /* JJ" = JF + FJ" */
      for (cs_lnum_t i = 0; i < 3; i++) {
        djjppf[i] = i_face_cog[face_id][i]-cell_cen[c_id1][i]
                    + fjkdvi_s*(  viscj[0][i]*i_face_u_normal[face_id][0]
                                + viscj[1][i]*i_face_u_normal[face_id][1]
                                + viscj[2][i]*i_face_u_normal[face_id][2]);
      }

      cs_real_t fluxi[6], fluxj[6];

      for (cs_lnum_t isou = 0; isou < 6; isou++) {
        /* p in I" and J" */
        pipp[isou] =  pi[isou]
                    + bldfrp * cs_math_3_dot_product(grad[c_id0][isou], diippf);

        pjpp[isou] =  pj[isou]
                    + bldfrp * cs_math_3_dot_product(grad[c_id1][isou], djjppf);

        cs_real_t flux = i_visc[face_id] * (pipp[isou] - pjpp[isou]);

        fluxj[isou] = thetap * flux;
        fluxi[isou] = - fluxj[isou];
      }

      if (c_id0 < n_cells)
        cs_dispatch_sum<6>(rhs[c_id0], fluxi, i_sum_type);
      if (c_id1 < n_cells)
        cs_dispatch_sum<6>(rhs[c_id1], fluxj, i_sum_type);
    });
  }

  /* ======================================================================
     ---> Contribution from boundary faces
     ======================================================================*/

  /* Steady */
  if (idtvar < 0) {

    const cs_real_6_t  *cofaf = (const cs_real_6_t  *)bc_coeffs->af;
    const cs_real_66_t *cofbf = (const cs_real_66_t *)bc_coeffs->bf;

    cs_host_context &h_ctx = static_cast<cs_host_context&>(ctx);
    b_sum_type = CS_DISPATCH_SUM_SIMPLE;

    h_ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

      cs_lnum_t c_id = b_face_cells[face_id];

      cs_real_t pi[6], pia[6], pir[6], pippr[6];
      cs_real_t visci[3][3];
      cs_real_t diippf[3];

      for (cs_lnum_t isou = 0; isou < 6; isou++) {
        pi[isou] = _pvar[c_id][isou];
        pia[isou] = pvara[c_id][isou];
        pir[isou] = pi[isou]/relaxp - (1.-relaxp)/relaxp*pia[isou];
      }

      cs_real_t bldfrp = (cs_real_t) ircflb;
      /* Local limitation of the reconstruction */
      if (df_limiter != nullptr && ircflb > 0)
        bldfrp = cs::max(df_limiter[c_id], 0.);

      /* Recompute II"
         --------------*/

      visci[0][0] = viscce[c_id][0];
      visci[1][1] = viscce[c_id][1];
      visci[2][2] = viscce[c_id][2];
      visci[1][0] = viscce[c_id][3];
      visci[0][1] = viscce[c_id][3];
      visci[2][1] = viscce[c_id][4];
      visci[1][2] = viscce[c_id][4];
      visci[2][0] = viscce[c_id][5];
      visci[0][2] = viscce[c_id][5];

      /* IF.Ki.S / ||Ki.S||^2 */
      cs_real_t fikdvi_s = weighb[face_id] * b_face_surf[face_id];

      /* II" = IF + FI" */
      for (cs_lnum_t i = 0; i < 3; i++) {
        diippf[i] =   b_face_cog[face_id][i] - cell_cen[c_id][i]
                    - fikdvi_s*(  visci[0][i]*b_face_u_normal[face_id][0]
                                + visci[1][i]*b_face_u_normal[face_id][1]
                                + visci[2][i]*b_face_u_normal[face_id][2]);
      }
      for (cs_lnum_t isou = 0; isou < 6; isou++) {
        pippr[isou] = pir[isou] + bldfrp*(  grad[c_id][isou][0]*diippf[0]
                                          + grad[c_id][isou][1]*diippf[1]
                                          + grad[c_id][isou][2]*diippf[2]);
      }

      cs_real_t flux[6];

      for (cs_lnum_t isou = 0; isou < 6; isou++) {
        cs_real_t pfacd = inc*cofaf[face_id][isou];
        for (cs_lnum_t jsou = 0; jsou < 6; jsou++) {
          pfacd += cofbf[face_id][isou][jsou]*pippr[jsou];
        }

        flux[isou] = - b_visc[face_id]*pfacd;
      }

      cs_dispatch_sum<6>(rhs[c_id], flux, b_sum_type);
    });

  }

  /* Unsteady */

  else {
    /* Working diffusive flux value */
    const var_t *flux_d = (var_t *)bc_coeffs->flux_diff;

    ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

      cs_lnum_t c_id = b_face_cells[face_id];
      cs_real_t fluxi[6];

      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cs_real_t flux = b_visc[face_id]*flux_d[face_id][ij];
        fluxi[ij] = -thetap * flux;
      }

      cs_dispatch_sum<6>(rhs[c_id], fluxi, b_sum_type);
    });
  }

  ctx.wait();

  /* Free memory */
  CS_FREE(grad);
  CS_FREE(w2);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Update the face mass flux with the face pressure (or pressure
 * increment, or pressure double increment) gradient.
 *
 * \f[
 * \dot{m}_\ij = \dot{m}_\ij
 *             - \Delta t \grad_\fij \delta p \cdot \vect{S}_\ij
 * \f]
 *
 * Please refer to the
 * <a href="../../theory.pdf#cs_face_diffusion_potential">
     <b>cs_face_diffusion_potential/cs_diffusion_potential</b></a>
 * section of the theory guide for more information.
 *
 * \param[in]     f             pointer to field or nullptr
 * \param[in]     eqp           equation parameters
 * \param[in]     m             pointer to mesh
 * \param[in]     fvq           pointer to finite volume quantities
 * \param[in]     init          indicator
 *                               - 1 initialize the mass flux to 0
 *                               - 0 otherwise
 * \param[in]     inc           indicator
 *                               - 0 when solving an increment
 *                               - 1 otherwise
 * \param[in]     iphydp        hydrostatic pressure indicator
 * \param[in]     frcxt         body force creating the hydrostatic pressure
 * \param[in]     pvar          solved variable (current time step)
 * \param[in]     bc_coeffs     boundary condition structure for the variable
 * \param[in]     i_visc        \f$ \mu_\fij \dfrac{S_\fij}{\ipf \jpf} \f$
 *                               at interior faces for the r.h.s.
 * \param[in]     b_visc        \f$ \mu_\fib \dfrac{S_\fib}{\ipf \centf} \f$
 *                               at border faces for the r.h.s.
 * \param[in]     visel         viscosity by cell
 * \param[in,out] i_massflux    mass flux at interior faces
 * \param[in,out] b_massflux    mass flux at boundary faces
 */
/*----------------------------------------------------------------------------*/

void
cs_face_diffusion_potential(const cs_field_t           *f,
                            const cs_equation_param_t  *eqp,
                            const cs_mesh_t            *m,
                            cs_mesh_quantities_t       *fvq,
                            int                         init,
                            int                         inc,
                            int                         iphydp,
                            cs_real_3_t       *restrict frcxt,
                            cs_real_t         *restrict pvar,
                            cs_field_bc_coeffs_t       *bc_coeffs,
                            const cs_real_t             i_visc[],
                            const cs_real_t             b_visc[],
                            cs_real_t         *restrict visel,
                            cs_real_t         *restrict i_massflux,
                            cs_real_t         *restrict b_massflux)
{
  CS_PROFILE_FUNC_RANGE();

  if (eqp->verbosity > 2) {
    if (f != nullptr)
      bft_printf("Calling cs_face_diffusion_potential for %s.\n",
                 f->name);
    else
      bft_printf("Calling cs_face_diffusion_potential for nullptr.\n");
  }

  const cs_halo_t  *halo = m->halo;

  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;
  const cs_lnum_t n_i_faces = m->n_i_faces;
  const cs_lnum_t n_b_faces = m->n_b_faces;
  const cs_lnum_2_t *restrict i_face_cells = m->i_face_cells;
  const cs_real_t *restrict i_dist = fvq->i_dist;
  const cs_real_t *restrict i_f_face_surf = fvq->i_face_surf;
  const cs_rreal_3_t *restrict diipf = fvq->diipf;
  const cs_rreal_3_t *restrict djjpf = fvq->djjpf;

  /* Parallel or device dispatch */
  cs_dispatch_context ctx_i, ctx_b;
#if defined(HAVE_CUDA)
  if (ctx_b.use_gpu())
    ctx_b.set_stream(cs_cuda_get_stream(1));
#endif
#if defined(HAVE_HIP)
  if (ctx_b.use_gpu())
    ctx_b.set_stream(cs_hip_get_stream(1));
#endif

  const bool on_device = ctx_i.use_gpu();
  const cs_alloc_mode_t amode = ctx_i.alloc_mode();

  /* Local variables */

  int w_stride = 1;
  cs_real_t *gweight = nullptr;

  /*===========================================================================*/

  /* i_visc and carry similar information */

  /*===========================================================================
    1. Initialization
    ==========================================================================*/

  if (init >= 1) {
    ctx_i.parallel_for(n_i_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
      i_massflux[face_id] = 0.;
    });

    ctx_b.parallel_for(n_b_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
      b_massflux[face_id] = 0.;
    });
  }
  else if (init != 0) {
    bft_error(__FILE__, __LINE__, 0,
              _("invalid value of init"));
  }

  /* Choose gradient type */

  cs_halo_type_t halo_type = CS_HALO_STANDARD;
  cs_gradient_type_t gradient_type = CS_GRADIENT_GREEN_ITER;

  cs_gradient_type_by_imrgra(eqp->imrgra,
                             &gradient_type,
                             &halo_type);

  char var_name[64];

  if (f != nullptr) {
    snprintf(var_name, 63, "%s", f->name);
  }
  else
    strncpy(var_name, "[face mass flux update]", 63);
  var_name[63] = '\0';

  /* Handle parallelism and periodicity */

  cs_halo_sync(halo, halo_type, on_device, pvar);

  cs_real_3_t *grad = nullptr;

  /* Update BC coeffs */

  if (eqp->ircflu) {
    /* weight for gradient */
    if (eqp->iwgrec > 0) {
      gweight = visel;
      if (halo != nullptr)
        cs_halo_sync(halo, halo_type, on_device, gweight);
    }
    else if (f != nullptr) {
      /* Get the calculation option from the field */
      const cs_equation_param_t *eqp_f
        = cs_field_get_equation_param_const(f);
      if (f->type & CS_FIELD_VARIABLE && eqp_f->iwgrec == 1) {
        if (eqp_f->idiff > 0) {
          int key_id = cs_field_key_id("gradient_weighting_id");
          int diff_id = f->get_key_int(key_id);
          if (diff_id > -1) {
            cs_field_t *weight_f = cs_field_by_id(diff_id);
            gweight = weight_f->val;
            w_stride = weight_f->dim;
            cs_field_synchronize(weight_f, halo_type);
          }
        }
      }
    }
  }

  const bool need_compute_bc_flux = true;
  const bool need_compute_bc_grad = true;

  cs_boundary_conditions_update_bc_coeff_face_values
    (ctx_b,
     (const cs_field_t *)f,
     bc_coeffs,
     inc,
     eqp,
     need_compute_bc_grad, need_compute_bc_flux,
     iphydp, frcxt,
     gweight,
     nullptr, // weighb (aniso)
     pvar);

  /*==========================================================================
    2. Update mass flux without reconstruction
    ==========================================================================*/

  if (!(eqp->ircflu)) {

    /* Mass flow through interior faces */

    ctx_i.parallel_for(n_i_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
      cs_lnum_t c_id0 = i_face_cells[face_id][0];
      cs_lnum_t c_id1 = i_face_cells[face_id][1];

      i_massflux[face_id] += i_visc[face_id]*(pvar[c_id0] - pvar[c_id1]);
    });

  }

  /*==========================================================================
    3. Update mass flux with reconstruction technique if the mesh is non
       orthogonal
    ==========================================================================*/

  else {

    /* Allocate a work array for the gradient calculation */
    CS_MALLOC_HD(grad, n_cells_ext, cs_real_3_t, amode);

    /* Compute gradient */

    cs_gradient_scalar_synced_input(var_name,
                                    gradient_type,
                                    halo_type,
                                    inc,
                                    eqp->nswrgr,
                                    iphydp,
                                    w_stride,
                                    eqp->verbosity,
                                    (cs_gradient_limit_t)(eqp->imligr),
                                    eqp->epsrgr,
                                    eqp->climgr,
                                    frcxt,
                                    bc_coeffs,
                                    (const cs_real_t *)pvar,
                                    gweight, /* Weighted gradient */
                                    grad,
                                    nullptr);

    /* Handle parallelism and periodicity */

    if (halo != nullptr)
      cs_halo_sync(halo, halo_type, on_device, visel);

    /* Mass flow through interior faces */

    ctx_i.parallel_for(n_i_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
      cs_lnum_t c_id0 = i_face_cells[face_id][0];
      cs_lnum_t c_id1 = i_face_cells[face_id][1];

      cs_real_t dpxf = 0.5*(  visel[c_id0]*grad[c_id0][0]
                            + visel[c_id1]*grad[c_id1][0]);
      cs_real_t dpyf = 0.5*(  visel[c_id0]*grad[c_id0][1]
                            + visel[c_id1]*grad[c_id1][1]);
      cs_real_t dpzf = 0.5*(  visel[c_id0]*grad[c_id0][2]
                            + visel[c_id1]*grad[c_id1][2]);

      /*---> Dij = IJ - (IJ.N) N = II' - JJ' */
      cs_real_t dijx = diipf[face_id][0] - djjpf[face_id][0];
      cs_real_t dijy = diipf[face_id][1] - djjpf[face_id][1];
      cs_real_t dijz = diipf[face_id][2] - djjpf[face_id][2];

      cs_real_t f_mass_flux =   i_visc[face_id]*(pvar[c_id0] - pvar[c_id1])
                              + (  dpxf *dijx + dpyf*dijy + dpzf*dijz)
                                 * i_f_face_surf[face_id]/i_dist[face_id];

      i_massflux[face_id] += f_mass_flux;
    });
  }

  /* Mass flow through boundary faces */
  const cs_real_t *flux_d = bc_coeffs->flux_diff;

  ctx_b.parallel_for(n_b_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
    b_massflux[face_id] += b_visc[face_id] * flux_d[face_id];
  });

  ctx_i.wait();
  ctx_b.wait();

  /* Free memory */
  CS_FREE(grad);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add the explicit part of the pressure gradient term to the mass flux
 * in case of anisotropic diffusion of the pressure field \f$ P \f$.
 *
 * More precisely, the mass flux side \f$ \dot{m}_\fij \f$ is updated as
 * follows:
 * \f[
 * \dot{m}_\fij = \dot{m}_\fij -
 *              \left( \tens{\mu}_\fij \gradv_\fij P \cdot \vect{S}_\ij  \right)
 * \f]
 *
 * \param[in]     f             pointer to field or nullptr
 * \param[in]     eqp           equation parameters
 * \param[in]     m             pointer to mesh
 * \param[in]     fvq           pointer to finite volume quantities
 * \param[in]     init           indicator
 *                               - 1 initialize the mass flux to 0
 *                               - 0 otherwise
 * \param[in]     inc           indicator
 *                               - 0 when solving an increment
 *                               - 1 otherwise
 * \param[in]     iphydp        indicator
 *                               - 1 hydrostatic pressure taken into account
 *                               - 0 otherwise
 * \param[in]     frcxt         body force creating the hydrostatic pressure
 * \param[in]     pvar          solved variable (pressure)
 * \param[in]     bc_coeffs     boundary condition structure for the variable
 * \param[in]     i_visc        \f$ \mu_\fij \dfrac{S_\fij}{\ipf \jpf} \f$
 *                               at interior faces for the r.h.s.
 * \param[in]     b_visc        \f$ \mu_\fib \dfrac{S_\fib}{\ipf \centf} \f$
 *                               at border faces for the r.h.s.
 * \param[in]     viscel        symmetric cell tensor \f$ \tens{\mu}_\celli \f$
 * \param[in]     weighf        internal face weight between cells i j in case
 *                               of tensor diffusion
 * \param[in]     weighb        boundary face weight for cells i in case
 *                               of tensor diffusion
 * \param[in,out] i_massflux    mass flux at interior faces
 * \param[in,out] b_massflux    mass flux at boundary faces
 */
/*----------------------------------------------------------------------------*/

void
cs_face_anisotropic_diffusion_potential
  (const cs_field_t           *f,
   const cs_equation_param_t  *eqp,
   const cs_mesh_t            *m,
   cs_mesh_quantities_t       *fvq,
   int                         init,
   int                         inc,
   int                         iphydp,
   cs_real_3_t       *restrict frcxt,
   cs_real_t         *restrict pvar,
   cs_field_bc_coeffs_t       *bc_coeffs,
   const cs_real_t             i_visc[],
   const cs_real_t             b_visc[],
   cs_real_6_t       *restrict viscel,
   const cs_real_2_t           weighf[],
   const cs_real_t             weighb[],
   cs_real_t         *restrict i_massflux,
   cs_real_t         *restrict b_massflux)
{
  CS_PROFILE_FUNC_RANGE();

  if (eqp->verbosity > 2) {
    if (f != nullptr)
      bft_printf("Calling cs_face_anisotropic_diffusion_potential for %s.\n",
                 f->name);
    else
      bft_printf("Calling cs_face_anisotropic_diffusion_potential for nullptr.\n");
  }

  const cs_halo_t  *halo = m->halo;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;
  const cs_lnum_t n_i_faces = m->n_i_faces;
  const cs_lnum_t n_b_faces = m->n_b_faces;

  const cs_lnum_2_t *restrict i_face_cells = m->i_face_cells;
  const cs_real_3_t *restrict cell_cen = fvq->cell_cen;
  const cs_real_t *restrict i_face_surf = fvq->i_face_surf;
  const cs_nreal_3_t *restrict i_face_u_normal = fvq->i_face_u_normal;
  const cs_real_3_t *restrict i_face_cog = fvq->i_face_cog;
  int ircflp = eqp->ircflu;

  /* Local variables */

  cs_real_t *df_limiter = nullptr;

  char var_name[64];
  int w_stride = 6;

  cs_real_t *c_visc = nullptr;

  /* Parallel or device dispatch */
  cs_dispatch_context ctx, ctx_b;
#if defined(HAVE_CUDA)
  if (ctx_b.use_gpu())
    ctx_b.set_stream(cs_cuda_get_stream(1));
#endif
#if defined(HAVE_HIP)
  if (ctx_b.use_gpu())
    ctx_b.set_stream(cs_hip_get_stream(1));
#endif

  const bool on_device = ctx.use_gpu();
  const cs_alloc_mode_t amode = ctx.alloc_mode();

  /*==========================================================================
    1. Initialization
    ==========================================================================*/

  if (init >= 1) {
    ctx.parallel_for(n_i_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
      i_massflux[face_id] = 0.;
    });
    ctx_b.parallel_for(n_b_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
      b_massflux[face_id] = 0.;
    });
  }
  else if (init != 0) {
    bft_error(__FILE__, __LINE__, 0,
              _("invalid value of init"));
  }

  cs_halo_type_t halo_type = CS_HALO_STANDARD;
  cs_gradient_type_t gradient_type = CS_GRADIENT_GREEN_ITER;

  if (ircflp)
    cs_gradient_type_by_imrgra(eqp->d_gradient_r,
                               &gradient_type,
                               &halo_type);

  int df_limiter_id = eqp->diffusion_limiter_id;
  if (df_limiter_id > -1)
    df_limiter = cs_field_by_id(df_limiter_id)->val;

  if (f != nullptr)
    snprintf(var_name, 63, "%s", f->name);
  else
    strncpy(var_name, "[face mass flux update]", 63);
  var_name[63] = '\0';

  /* Porosity fields */
  cs_field_t *fporo = cs_field_by_name_try("porosity");
  cs_field_t *ftporo = cs_field_by_name_try("tensorial_porosity");

  cs_real_t *porosi = nullptr;
  cs_real_6_t *porosf = nullptr;

  if (cs_glob_porous_model == 1 || cs_glob_porous_model == 2) {
    porosi = fporo->val;
    if (ftporo != nullptr) {
      porosf = (cs_real_6_t *)ftporo->val;
    }
  }

  cs_real_3_t *grad = nullptr;
  cs_real_6_t *w2 = nullptr;
  cs_real_2_t *bounds = nullptr;

  /* Handle parallelism and periodicity */

  cs_halo_sync(halo, halo_type, on_device, pvar);

  /* Update BC coeffs */

  cs_real_6_t *viscce = nullptr;

  bool need_compute_bc_grad = false;

  // Weight for gradient
  if (ircflp) {

    need_compute_bc_grad = true;

    /* Without porosity */
    if (porosi == nullptr) {
      viscce = viscel;

      /* With porosity */
    }
    else if (porosi != nullptr && porosf == nullptr) {
      CS_MALLOC_HD(w2, n_cells_ext, cs_real_6_t, amode);
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t  cell_id) {
        for (cs_lnum_t isou = 0; isou < 6; isou++) {
          w2[cell_id][isou] = porosi[cell_id]*viscel[cell_id][isou];
        }
      });
      viscce = w2;

      /* With tensorial porosity */
    }
    else if (porosi != nullptr && porosf != nullptr) {
      CS_MALLOC_HD(w2, n_cells_ext, cs_real_6_t, amode);
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t  cell_id) {
        cs_math_sym_33_product(porosf[cell_id],
                               viscel[cell_id],
                               w2[cell_id]);
      });
      viscce = w2;
    }

    ctx.wait();

    /* Periodicity and parallelism treatment of symmetric tensors */
    cs_halo_sync_r(halo, CS_HALO_STANDARD, on_device, viscce);

    /* Allocate a work array for the gradient calculation */
    CS_MALLOC_HD(grad, n_cells_ext, cs_real_3_t, amode);

    if (eqp->rc_clip_factor >= 0)
      CS_MALLOC_HD(bounds, n_cells_ext, cs_real_2_t, cs_alloc_mode);

    /* Compute gradient */
    if (eqp->iwgrec > 0) {
      c_visc = (cs_real_t *)viscce;
    }
    else if (f != nullptr) {
      /* Get the calculation option from the field */
      if (f->type & CS_FIELD_VARIABLE) {
        if (eqp->idifft > 0) {
          int key_id = cs_field_key_id("gradient_weighting_id");
          int diff_id = f->get_key_int(key_id);
          if (diff_id > -1) {
            cs_field_t *weight_f = cs_field_by_id(diff_id);
            c_visc = weight_f->val;
            w_stride = weight_f->dim;
            cs_field_synchronize(weight_f, halo_type, on_device);
          }
        }
      }
    }
  }

  const bool need_compute_bc_flux = true;

  cs_boundary_conditions_update_bc_coeff_face_values
    (ctx,
     f,
     bc_coeffs,
     inc,
     eqp,
     need_compute_bc_grad, need_compute_bc_flux,
     iphydp, frcxt,
     (cs_real_t *)viscce,
     weighb,
     pvar);

  /*==========================================================================
    2. Update mass flux without reconstruction technique
    ==========================================================================*/

  if (!(ircflp)) {

    /* Contribution from interior faces */

    ctx.parallel_for(n_i_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {
      cs_lnum_t c_id0 = i_face_cells[face_id][0];
      cs_lnum_t c_id1 = i_face_cells[face_id][1];

      i_massflux[face_id] += i_visc[face_id]*(pvar[c_id0] - pvar[c_id1]);
    });
  }

  /*==========================================================================
    3. Update mass flux with reconstruction technique
    ==========================================================================*/

  else {

    /* Compute gradient */
    cs_gradient_scalar_synced_input(var_name,
                                    gradient_type,
                                    halo_type,
                                    inc,
                                    eqp->nswrgr,
                                    iphydp,
                                    w_stride,
                                    eqp->verbosity,
                                    (cs_gradient_limit_t)(eqp->d_imligr),
                                    eqp->epsrgr,
                                    eqp->d_climgr,
                                    frcxt,
                                    bc_coeffs,
                                    pvar,
                                    c_visc, /* Weighted gradient */
                                    grad,
                                    bounds);

    /* Adjust bounds if reconstruction clip factor is >= 0 and != 1. */
    if (eqp->rc_clip_factor >= 0) {
      cs_convection_diffusion_adjust_and_check_bounds_scalar
        (ctx,
         var_name,
         *eqp,
         false, // cell gradient reconstruction
         0,     // ircflb, no boundary rc here,
         m,
         fvq,
         pvar,
         grad,
         df_limiter,
         bounds);
    }

    /* Mass flow through interior faces */

    ctx.parallel_for(n_i_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {
      cs_lnum_t c_id0 = i_face_cells[face_id][0];
      cs_lnum_t c_id1 = i_face_cells[face_id][1];

      cs_real_t pi = pvar[c_id0];
      cs_real_t pj = pvar[c_id1];

      /* Recompute II" and JJ"
         -------------------- */

      cs_real_t visci[3][3], viscj[3][3];
      cs_real_t diippf[3], djjppf[3];

      visci[0][0] = viscce[c_id0][0];
      visci[1][1] = viscce[c_id0][1];
      visci[2][2] = viscce[c_id0][2];
      visci[1][0] = viscce[c_id0][3];
      visci[0][1] = viscce[c_id0][3];
      visci[2][1] = viscce[c_id0][4];
      visci[1][2] = viscce[c_id0][4];
      visci[2][0] = viscce[c_id0][5];
      visci[0][2] = viscce[c_id0][5];

      cs_real_t bldfrp = (cs_real_t) ircflp;
      /* Local limitation of the reconstruction */
      if (df_limiter != nullptr && ircflp > 0)
        bldfrp = cs::max(cs::min(df_limiter[c_id0], df_limiter[c_id1]), 0.);

      /* IF.Ki.S / ||Ki.S||^2 */
      cs_real_t fikdvi_s = weighf[face_id][0] * i_face_surf[face_id];

      /* II" = IF + FI" */
      for (cs_lnum_t i = 0; i < 3; i++) {
        diippf[i] =   i_face_cog[face_id][i]-cell_cen[c_id0][i]
                    - fikdvi_s * (  visci[0][i]*i_face_u_normal[face_id][0]
                                  + visci[1][i]*i_face_u_normal[face_id][1]
                                  + visci[2][i]*i_face_u_normal[face_id][2]);
      }

      viscj[0][0] = viscce[c_id1][0];
      viscj[1][1] = viscce[c_id1][1];
      viscj[2][2] = viscce[c_id1][2];
      viscj[1][0] = viscce[c_id1][3];
      viscj[0][1] = viscce[c_id1][3];
      viscj[2][1] = viscce[c_id1][4];
      viscj[1][2] = viscce[c_id1][4];
      viscj[2][0] = viscce[c_id1][5];
      viscj[0][2] = viscce[c_id1][5];

      /* FJ.Kj.S / ||Kj.S||^2 */
      cs_real_t fjkdvi_s = weighf[face_id][1] * i_face_surf[face_id];

      /* JJ" = JF + FJ" */
      for (cs_lnum_t i = 0; i < 3; i++) {
        djjppf[i] =   i_face_cog[face_id][i]-cell_cen[c_id1][i]
                    + fjkdvi_s*(  viscj[0][i]*i_face_u_normal[face_id][0]
                                + viscj[1][i]*i_face_u_normal[face_id][1]
                                + viscj[2][i]*i_face_u_normal[face_id][2]);
      }

      /* p in I" and J" */
      cs_real_t pipp = pi + bldfrp * cs_math_3_dot_product(grad[c_id0], diippf);
      cs_real_t pjpp = pj + bldfrp * cs_math_3_dot_product(grad[c_id1], djjppf);

      if (bounds != nullptr) {
        cs_clip_quantity(bounds[c_id0], pipp);
        cs_clip_quantity(bounds[c_id1], pjpp);
      }

      i_massflux[face_id] += i_visc[face_id]*(pipp - pjpp);
    });
  }

  /* Contribution from boundary faces */
  const cs_real_t *flux_d = bc_coeffs->flux_diff;

  ctx_b.parallel_for(n_b_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {
    b_massflux[face_id] += b_visc[face_id] * flux_d[face_id];
  });

  ctx.wait();
  ctx_b.wait();

  /* Free memory */
  CS_FREE(grad);
  CS_FREE(w2);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Update the cell mass flux divergence with the face pressure (or
 * pressure increment, or pressure double increment) gradient.
 *
 * \f[
 * \dot{m}_\ij = \dot{m}_\ij
 *             - \sum_j \Delta t \grad_\fij p \cdot \vect{S}_\ij
 * \f]
 *
 * \param[in]     f             pointer to field or nullptr
 * \param[in]     eqp           equation parameters
 * \param[in]     m             pointer to mesh
 * \param[in]     fvq           pointer to finite volume quantities
 * \param[in]     init          indicator
 *                               - 1 initialize the mass flux to 0
 *                               - 0 otherwise
 * \param[in]     inc           indicator
 *                               - 0 when solving an increment
 *                               - 1 otherwise
 * \param[in]     iphydp        hydrostatic pressure indicator
 * \param[in]     frcxt         body force creating the hydrostatic pressure
 * \param[in]     pvar          solved variable (current time step)
 * \param[in]     bc_coeffs     boundary condition structure for the variable
 * \param[in]     i_visc        \f$ \mu_\fij \dfrac{S_\fij}{\ipf \jpf} \f$
 *                               at interior faces for the r.h.s.
 * \param[in]     b_visc        \f$ \mu_\fib \dfrac{S_\fib}{\ipf \centf} \f$
 *                               at border faces for the r.h.s.
 * \param[in]     visel         viscosity by cell
 * \param[in,out] diverg        mass flux divergence
 */
/*----------------------------------------------------------------------------*/

void
cs_diffusion_potential(const cs_field_t           *f,
                       const cs_equation_param_t  *eqp,
                       const cs_mesh_t            *m,
                       cs_mesh_quantities_t       *fvq,
                       int                         init,
                       int                         inc,
                       int                         iphydp,
                       cs_real_3_t       *restrict frcxt,
                       cs_real_t         *restrict pvar,
                       cs_field_bc_coeffs_t       *bc_coeffs,
                       const cs_real_t             i_visc[],
                       const cs_real_t             b_visc[],
                       cs_real_t                   visel[],
                       cs_real_t         *restrict diverg)
{
  CS_PROFILE_FUNC_RANGE();

  if (eqp->verbosity > 2) {
    if (f != nullptr)
      bft_printf("Calling cs_diffusion_potential for %s.\n",
                 f->name);
    else
      bft_printf("Calling cs_diffusion_potential for nullptr.\n");
  }

  const cs_halo_t  *halo = m->halo;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;

  const cs_lnum_2_t *restrict i_face_cells = m->i_face_cells;
  const cs_lnum_t *restrict b_face_cells = m->b_face_cells;
  const cs_real_t *restrict i_dist = fvq->i_dist;
  const cs_real_t *restrict i_f_face_surf = fvq->i_face_surf;
  const cs_rreal_3_t *restrict diipf = fvq->diipf;
  const cs_rreal_3_t *restrict djjpf = fvq->djjpf;

  /* Parallel or device dispatch */
  cs_dispatch_context ctx;
  cs_dispatch_sum_type_t i_sum_type = ctx.get_parallel_for_i_faces_sum_type(m);
  cs_dispatch_sum_type_t b_sum_type = ctx.get_parallel_for_b_faces_sum_type(m);

  const bool on_device = ctx.use_gpu();

  /* Local variables */

  char var_name[64];
  int mass_flux_rec_type = cs_glob_velocity_pressure_param->irecmf;
  int w_stride = 1;

  cs_real_3_t *grad = nullptr;
  cs_real_t *gweight = nullptr;

  /*==========================================================================
    1. Initialization
    ==========================================================================*/

  if (init >= 1) {
    ctx.parallel_for(n_cells_ext, [=] CS_F_HOST_DEVICE (cs_lnum_t ii) {
      diverg[ii] = 0.;
    });
  }
  else if (init < 0) {
    bft_error(__FILE__, __LINE__, 0,
              _("invalid value of init"));
  }

  cs_halo_type_t halo_type = CS_HALO_STANDARD;
  cs_gradient_type_t gradient_type = CS_GRADIENT_GREEN_ITER;

  cs_gradient_type_by_imrgra(eqp->imrgra,
                             &gradient_type,
                             &halo_type);
  if (f != nullptr) {
    snprintf(var_name, 63, "%s", f->name);
  }
  else
    strncpy(var_name, "[cell mass flux divergence update]", 63);
  var_name[63] = '\0';

  /* Handle parallelism and periodicity */

  cs_halo_sync(halo, halo_type, ctx.use_gpu(), pvar);

  /* Update BC coeffs */

  if (eqp->ircflu) {
    if (eqp->iwgrec > 0) {
      gweight = visel;
      if (halo != nullptr)
        cs_halo_sync(halo, halo_type, ctx.use_gpu(), gweight);
    }

    else if (f != nullptr) {
      /* Get the calculation option from the field */
      const cs_equation_param_t *eqp_f
        = cs_field_get_equation_param_const(f);
      if (f->type & CS_FIELD_VARIABLE && eqp_f->iwgrec == 1) {
        if (eqp->idiff > 0) {
          int key_id = cs_field_key_id("gradient_weighting_id");
          int diff_id = f->get_key_int(key_id);
          if (diff_id > -1) {
            cs_field_t *weight_f = cs_field_by_id(diff_id);
            gweight = weight_f->val;
            w_stride = weight_f->dim;
            cs_field_synchronize(weight_f, halo_type);
          }
        }
      }
    }
  }

  const bool need_compute_bc_flux = true;
  const bool need_compute_bc_grad = true;

  cs_boundary_conditions_update_bc_coeff_face_values
    (ctx,
     (const cs_field_t *)f,
     bc_coeffs,
     inc,
     eqp,
     need_compute_bc_grad, need_compute_bc_flux,
     iphydp, frcxt,
     gweight,
     nullptr, // weighb (aniso)
     pvar);

  /*==========================================================================
    2. Update mass flux without reconstruction techniques
    ==========================================================================*/

  if (!(eqp->ircflu)) {

    /* Mass flow through interior faces */

    ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {

      cs_lnum_t c_id0 = i_face_cells[face_id][0];
      cs_lnum_t c_id1 = i_face_cells[face_id][1];

      cs_real_t i_massflux = i_visc[face_id]*(pvar[c_id0] - pvar[c_id1]);

      if (c_id0 < n_cells)
        cs_dispatch_sum(&diverg[c_id0],  i_massflux, i_sum_type);
      if (c_id1 < n_cells)
        cs_dispatch_sum(&diverg[c_id1], -i_massflux, i_sum_type);

    });

  }

  /*==========================================================================
    3. Update mass flux with reconstruction if the mesh is non-orthogonal
    ==========================================================================*/

  else {

    /* Allocate a work array for the gradient calculation */
    const cs_alloc_mode_t amode = (on_device) ?
      cs_alloc_mode_device : cs_alloc_mode;
    CS_MALLOC_HD(grad, n_cells_ext, cs_real_3_t, amode);

    /* Compute gradient */
    cs_real_t *_pvar = pvar;

    if (cs_glob_mesh_quantities_flag & CS_BAD_CELLS_REGULARISATION) {
      CS_MALLOC_HD(_pvar, n_cells_ext, cs_real_t, cs_alloc_mode);
      cs_array_real_copy(n_cells_ext, pvar, _pvar);

      cs_bad_cells_regularisation_scalar(_pvar);
    }

    cs_gradient_scalar_synced_input(var_name,
                                    gradient_type,
                                    halo_type,
                                    inc,
                                    eqp->nswrgr,
                                    iphydp,
                                    w_stride,
                                    eqp->verbosity,
                                    (cs_gradient_limit_t)(eqp->imligr),
                                    eqp->epsrgr,
                                    eqp->climgr,
                                    frcxt,
                                    bc_coeffs,
                                    _pvar,
                                    gweight, /* Weighted gradient */
                                    grad,
                                    nullptr);

    if (_pvar != pvar)
      CS_FREE(_pvar);

    /* Handle parallelism and periodicity */

    cs_halo_sync(halo, halo_type, on_device, visel);

    /* Mass flow through interior faces */

    ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {

      cs_lnum_t c_id0 = i_face_cells[face_id][0];
      cs_lnum_t c_id1 = i_face_cells[face_id][1];

      cs_real_t i_massflux = i_visc[face_id]*(pvar[c_id0] - pvar[c_id1]);

      if (mass_flux_rec_type == 0) {
        /*---> Dij = IJ - (IJ.N) N = II' - JJ' */
        cs_real_t dijx = diipf[face_id][0] - djjpf[face_id][0];
        cs_real_t dijy = diipf[face_id][1] - djjpf[face_id][1];
        cs_real_t dijz = diipf[face_id][2] - djjpf[face_id][2];

        cs_real_t dpxf = 0.5*(  visel[c_id0]*grad[c_id0][0]
                              + visel[c_id1]*grad[c_id1][0]);
        cs_real_t dpyf = 0.5*(  visel[c_id0]*grad[c_id0][1]
                              + visel[c_id1]*grad[c_id1][1]);
        cs_real_t dpzf = 0.5*(  visel[c_id0]*grad[c_id0][2]
                              + visel[c_id1]*grad[c_id1][2]);

        i_massflux +=  (dpxf*dijx + dpyf*dijy + dpzf*dijz)
                      * i_f_face_surf[face_id]/i_dist[face_id];
      }
      else {
        i_massflux +=   i_visc[face_id]
                      * (  cs_math_3_dot_product(grad[c_id0], diipf[face_id])
                         - cs_math_3_dot_product(grad[c_id1], djjpf[face_id]));
      }

      if (c_id0 < n_cells)
        cs_dispatch_sum(&diverg[c_id0],  i_massflux, i_sum_type);
      if (c_id1 < n_cells)
        cs_dispatch_sum(&diverg[c_id1], -i_massflux, i_sum_type);

    });

  }

  /* Mass flow through boundary faces */
  const cs_real_t *flux_d = bc_coeffs->flux_diff;

  ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
    cs_lnum_t c_id0 = b_face_cells[face_id];
    cs_real_t b_massflux = b_visc[face_id] * flux_d[face_id];
    cs_dispatch_sum(&diverg[c_id0], b_massflux, b_sum_type);
  });

  ctx.wait();

  /* Free memory */
  CS_FREE(grad);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add the explicit part of the divergence of the mass flux due to the
 * pressure gradient (analog to cs_anisotropic_diffusion_scalar).
 *
 * More precisely, the divergence of the mass flux side
 * \f$ \sum_{\fij \in \Facei{\celli}} \dot{m}_\fij \f$ is updated as follows:
 * \f[
 * \sum_{\fij \in \Facei{\celli}} \dot{m}_\fij
 *  = \sum_{\fij \in \Facei{\celli}} \dot{m}_\fij
 *  - \sum_{\fij \in \Facei{\celli}}
 *    \left( \tens{\mu}_\fij \gradv_\fij P \cdot \vect{S}_\ij  \right)
 * \f]
 *
 * \param[in]     f             pointer to field or nullptr
 * \param[in]     eqp           equation parameters
 * \param[in]     m             pointer to mesh
 * \param[in]     fvq           pointer to finite volume quantities
 * \param[in]     init           indicator
 *                               - 1 initialize the mass flux to 0
 *                               - 0 otherwise
 * \param[in]     inc           indicator
 *                               - 0 when solving an increment
 *                               - 1 otherwise
 * \param[in]     iphydp        indicator
 *                               - 1 hydrostatic pressure taken into account
 *                               - 0 otherwise
 * \param[in]     frcxt         body force creating the hydrostatic pressure
 * \param[in]     pvar          solved variable (pressure)
 * \param[in]     bc_coeffs     boundary condition structure for the variable
 * \param[in]     i_visc        \f$ \mu_\fij \dfrac{S_\fij}{\ipf \jpf} \f$
 *                               at interior faces for the r.h.s.
 * \param[in]     b_visc        \f$ \mu_\fib \dfrac{S_\fib}{\ipf \centf} \f$
 *                               at border faces for the r.h.s.
 * \param[in]     viscel        symmetric cell tensor \f$ \tens{\mu}_\celli \f$
 * \param[in]     weighf        internal face weight between cells i j in case
 *                               of tensor diffusion
 * \param[in]     weighb        boundary face weight for cells i in case
 *                               of tensor diffusion
 * \param[in,out] diverg        divergence of the mass flux
 */
/*----------------------------------------------------------------------------*/

void
cs_anisotropic_diffusion_potential(const cs_field_t           *f,
                                   const cs_equation_param_t  *eqp,
                                   const cs_mesh_t            *m,
                                   cs_mesh_quantities_t       *fvq,
                                   int                         init,
                                   int                         inc,
                                   int                         iphydp,
                                   cs_real_3_t       *restrict frcxt,
                                   cs_real_t         *restrict pvar,
                                   cs_field_bc_coeffs_t       *bc_coeffs,
                                   const cs_real_t             i_visc[],
                                   const cs_real_t             b_visc[],
                                   cs_real_6_t       *restrict viscel,
                                   const cs_real_2_t           weighf[],
                                   const cs_real_t             weighb[],
                                   cs_real_t         *restrict diverg)
{
  CS_PROFILE_FUNC_RANGE();

  if (eqp->verbosity > 2) {
    if (f != nullptr)
      bft_printf("Calling cs_anisotropic_diffusion_potential for %s.\n",
                 f->name);
    else
      bft_printf("Calling cs_anisotropic_diffusion_potential for nullptr.\n");
  }

  const cs_halo_t  *halo = m->halo;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;

  const cs_lnum_2_t *restrict i_face_cells = m->i_face_cells;
  const cs_lnum_t *restrict b_face_cells = m->b_face_cells;
  const cs_real_3_t *restrict cell_cen = fvq->cell_cen;
  const cs_real_t *restrict i_face_surf = fvq->i_face_surf;
  const cs_nreal_3_t *restrict i_face_u_normal = fvq->i_face_u_normal;
  const cs_real_3_t *restrict i_face_cog = fvq->i_face_cog;
  const int ircflp = eqp->ircflu;

  /* Local variables */

  cs_real_t *df_limiter = nullptr;

  char var_name[64];
  int w_stride = 6;

  cs_real_6_t *viscce = nullptr;
  cs_real_6_t *w2 = nullptr;
  cs_real_3_t *grad = nullptr;
  cs_real_2_t *bounds = nullptr;

  /* Parallel or device dispatch */
  cs_dispatch_context ctx;
  cs_dispatch_sum_type_t i_sum_type = ctx.get_parallel_for_i_faces_sum_type(m);
  cs_dispatch_sum_type_t b_sum_type = ctx.get_parallel_for_b_faces_sum_type(m);

  const bool on_device = ctx.use_gpu();
  const cs_alloc_mode_t amode = ctx.alloc_mode();

  /*==========================================================================
    1. Initialization
    ==========================================================================*/

  if (init >= 1) {
    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t ii) {
      diverg[ii] = 0.;
    });
  }
  else if (init != 0) {
    bft_error(__FILE__, __LINE__, 0,
              _("invalid value of init"));
  }

  /* Choose gradient type */

  cs_halo_type_t halo_type = CS_HALO_STANDARD;
  cs_gradient_type_t gradient_type = CS_GRADIENT_GREEN_ITER;

  cs_gradient_type_by_imrgra(eqp->d_gradient_r,
                             &gradient_type,
                             &halo_type);

  int df_limiter_id = eqp->diffusion_limiter_id;
  if (df_limiter_id > -1)
    df_limiter = cs_field_by_id(df_limiter_id)->val;
  if (f != nullptr)
    snprintf(var_name, 63, "%s", f->name);
  else
    strncpy(var_name, "[cell mass flux divergence update]", 63);
  var_name[63] = '\0';

  /* Porosity fields */
  cs_field_t *fporo = cs_field_by_name_try("porosity");
  cs_field_t *ftporo = cs_field_by_name_try("tensorial_porosity");

  cs_real_t *porosi = nullptr;
  cs_real_6_t *porosf = nullptr;

  if (cs_glob_porous_model == 1 || cs_glob_porous_model == 2) {
    porosi = fporo->val;
    if (ftporo != nullptr) {
      porosf = (cs_real_6_t *)ftporo->val;
    }
  }

  /* Handle parallelism and periodicity */

  cs_halo_sync(m->halo, halo_type, on_device, pvar);

  cs_real_t *c_visc = nullptr;
  bool need_compute_bc_grad = false;

  if (eqp->ircflu) {
    need_compute_bc_grad = true;

    viscce = nullptr;
    w2 = nullptr;

    /* Without porosity */
    if (porosi == nullptr) {
      viscce = viscel;

      /* With porosity */
    }
    else if (porosi != nullptr && porosf == nullptr) {
      CS_MALLOC_HD(w2, n_cells_ext, cs_real_6_t, cs_alloc_mode);
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t  cell_id) {
        for (cs_lnum_t isou = 0; isou < 6; isou++) {
          w2[cell_id][isou] = porosi[cell_id]*viscel[cell_id][isou];
        }
      });
      viscce = w2;

      /* With tensorial porosity */
    }
    else if (porosi != nullptr && porosf != nullptr) {
      CS_MALLOC_HD(w2, n_cells_ext, cs_real_6_t, amode);
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t  cell_id) {
        cs_math_sym_33_product(porosf[cell_id],
                               viscel[cell_id],
                               w2[cell_id]);
      });
      viscce = w2;
    }

    ctx.wait();

    /* Periodicity and parallelism treatment of symmetric tensors */
    cs_halo_sync_r(halo, CS_HALO_STANDARD, on_device, viscce);

    /* Allocate a work array for the gradient calculation */
    CS_MALLOC_HD(grad, n_cells_ext, cs_real_3_t, amode);

    const cs_real_t rc_clip_factor
      = (eqp->ircflu != 0) ? eqp->rc_clip_factor : -1;
    if (rc_clip_factor >= 0)
      CS_MALLOC_HD(bounds, n_cells_ext, cs_real_2_t, cs_alloc_mode);

    /* Compute gradient */
    if (eqp->iwgrec > 0) {
      c_visc = (cs_real_t *)viscce;
    }
    else if (f != nullptr) {
      /* Get the calculation option from the field */
      const cs_equation_param_t *eqp_f
        = cs_field_get_equation_param_const(f);
      if (f->type & CS_FIELD_VARIABLE) {
        if (eqp_f->idifft > 0) {
          int key_id = cs_field_key_id("gradient_weighting_id");
          int diff_id = f->get_key_int(key_id);
          if (diff_id > -1) {
            cs_field_t *weight_f = cs_field_by_id(diff_id);
            c_visc = weight_f->val;
            w_stride = weight_f->dim;
            cs_field_synchronize(weight_f, halo_type, on_device);
          }
        }
      }
    }
  }

  const bool need_compute_bc_flux = true;

  cs_boundary_conditions_update_bc_coeff_face_values
    (ctx,
     f,
     bc_coeffs,
     inc,
     eqp,
     need_compute_bc_grad, need_compute_bc_flux,
     iphydp, frcxt,
     (cs_real_t *)viscce,
     weighb,
     pvar);

  /*==========================================================================
    2. Update mass flux without reconstruction technics
    ==========================================================================*/

  if (!(eqp->ircflu)) {

    /* Mass flow through interior faces */

    ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

      cs_lnum_t c_id0 = i_face_cells[face_id][0];
      cs_lnum_t c_id1 = i_face_cells[face_id][1];

      double flux = i_visc[face_id]*(pvar[c_id0] - pvar[c_id1]);

      if (c_id0 < n_cells)
        cs_dispatch_sum(&diverg[c_id0], flux, i_sum_type);
      if (c_id1 < n_cells)
        cs_dispatch_sum(&diverg[c_id1], -flux, i_sum_type);

    });

  }

  /*==========================================================================
    3. Update mass flux with reconstruction techniques
    ==========================================================================*/

  else {

    /* Compute gradient */
    cs_gradient_scalar_synced_input(var_name,
                                    gradient_type,
                                    halo_type,
                                    inc,
                                    eqp->nswrgr,
                                    iphydp,
                                    w_stride,
                                    eqp->verbosity,
                                    (cs_gradient_limit_t)(eqp->d_imligr),
                                    eqp->epsrgr,
                                    eqp->d_climgr,
                                    frcxt,
                                    bc_coeffs,
                                    pvar,
                                    c_visc, /* Weighted gradient */
                                    grad,
                                    bounds);

    /* Adjust bounds if reconstruction clip factor is >= 0 and != 1. */
    if (eqp->rc_clip_factor >= 0) {
      cs_convection_diffusion_adjust_and_check_bounds_scalar
        (ctx,
         var_name,
         *eqp,
         false, // cell gradient reconstruction
         0,     // ircflb, no boundary rc here
         m,
         fvq,
         pvar,
         grad,
         df_limiter,
         bounds);
    }

    /* Mass flow through interior faces */

    ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

      cs_lnum_t c_id0 = i_face_cells[face_id][0];
      cs_lnum_t c_id1 = i_face_cells[face_id][1];

      cs_real_t pi = pvar[c_id0];
      cs_real_t pj = pvar[c_id1];

      cs_real_t bldfrp = (cs_real_t) ircflp;
      /* Local limitation of the reconstruction */
      if (df_limiter != nullptr && ircflp > 0)
        bldfrp = cs::max(cs::min(df_limiter[c_id0], df_limiter[c_id1]),
                         0.);

      /* Recompute II" and JJ"
         ----------------------*/

      cs_real_t visci[3][3], viscj[3][3];

      visci[0][0] = viscce[c_id0][0];
      visci[1][1] = viscce[c_id0][1];
      visci[2][2] = viscce[c_id0][2];
      visci[1][0] = viscce[c_id0][3];
      visci[0][1] = viscce[c_id0][3];
      visci[2][1] = viscce[c_id0][4];
      visci[1][2] = viscce[c_id0][4];
      visci[2][0] = viscce[c_id0][5];
      visci[0][2] = viscce[c_id0][5];

      /* IF.Ki.S / ||Ki.S||^2 */
      cs_real_t fikdvi = weighf[face_id][0] * i_face_surf[face_id];

      /* II" = IF + FI" */

      cs_real_t diippf[3], djjppf[3];

      for (cs_lnum_t i = 0; i < 3; i++) {
        diippf[i] =   i_face_cog[face_id][i]-cell_cen[c_id0][i]
                    - fikdvi*(  visci[0][i]*i_face_u_normal[face_id][0]
                              + visci[1][i]*i_face_u_normal[face_id][1]
                              + visci[2][i]*i_face_u_normal[face_id][2]);
      }

      viscj[0][0] = viscce[c_id1][0];
      viscj[1][1] = viscce[c_id1][1];
      viscj[2][2] = viscce[c_id1][2];
      viscj[1][0] = viscce[c_id1][3];
      viscj[0][1] = viscce[c_id1][3];
      viscj[2][1] = viscce[c_id1][4];
      viscj[1][2] = viscce[c_id1][4];
      viscj[2][0] = viscce[c_id1][5];
      viscj[0][2] = viscce[c_id1][5];

      /* FJ.Kj.S / ||Kj.S||^2 */
      cs_real_t fjkdvi = weighf[face_id][1] * i_face_surf[face_id];

      /* JJ" = JF + FJ" */
      for (cs_lnum_t i = 0; i < 3; i++) {
        djjppf[i] =   i_face_cog[face_id][i]-cell_cen[c_id1][i]
                    + fjkdvi*(  viscj[0][i]*i_face_u_normal[face_id][0]
                              + viscj[1][i]*i_face_u_normal[face_id][1]
                              + viscj[2][i]*i_face_u_normal[face_id][2]);
      }

      /* p in I" and J" */
      cs_real_t pipp = pi + bldfrp*(  grad[c_id0][0]*diippf[0]
                                    + grad[c_id0][1]*diippf[1]
                                    + grad[c_id0][2]*diippf[2]);
      cs_real_t pjpp = pj + bldfrp*(  grad[c_id1][0]*djjppf[0]
                                    + grad[c_id1][1]*djjppf[1]
                                    + grad[c_id1][2]*djjppf[2]);

      if (bounds != nullptr) {
        cs_clip_quantity(bounds[c_id0], pipp);
        cs_clip_quantity(bounds[c_id1], pjpp);
      }

      cs_real_t flux = i_visc[face_id]*(pipp - pjpp);

      if (c_id0 < n_cells)
        cs_dispatch_sum(&diverg[c_id0], flux, i_sum_type);
      if (c_id1 < n_cells)
        cs_dispatch_sum(&diverg[c_id1], -flux, i_sum_type);

    });
  }

  /* Mass flow though boundary faces */
  const cs_real_t *flux_d = bc_coeffs->flux_diff;

  ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {
    cs_lnum_t c_id = b_face_cells[face_id];
    cs_real_t flux = b_visc[face_id] * flux_d[face_id];
    cs_dispatch_sum(&diverg[c_id], flux, b_sum_type);
  });

  ctx.wait();

  /* Free memory */
  CS_FREE(bounds);
  CS_FREE(grad);
  CS_FREE(w2);
}

/*----------------------------------------------------------------------------
 * Compute the local cell Courant number as the maximum of all cell face based
 * Courant number at each cell.
 *
 * parameters:
 *   f_id        <-- pointer to field
 *   ctx         <-- reference to dispatch context
 *   courant     --> cell Courant number
 */
/*----------------------------------------------------------------------------*/

void
cs_cell_courant_number(const cs_field_t    *f,
                       cs_dispatch_context &ctx,
                       cs_real_t           *courant)
{
  const cs_mesh_t  *m = cs_glob_mesh;
  const cs_mesh_quantities_t *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;

  cs_mesh_adjacencies_update_cell_i_faces();

  const cs_mesh_adjacencies_t *ma = cs_glob_mesh_adjacencies;
  const cs_lnum_t *c2c_idx = ma->cell_cells_idx;
  const cs_lnum_t *cell_i_faces = ma->cell_i_faces;
  const cs_lnum_t *cell_b_faces_idx = ma->cell_b_faces_idx;
  const cs_lnum_t *cell_b_faces = ma->cell_b_faces;

  const cs_real_t *restrict vol = fvq->cell_vol;

  const int kimasf = cs_field_key_id("inner_mass_flux_id");
  const int kbmasf = cs_field_key_id("boundary_mass_flux_id");
  const cs_real_t *restrict i_massflux
    = cs_field_by_id(f->get_key_int(kimasf))->val;
  const cs_real_t *restrict b_massflux
    = cs_field_by_id(f->get_key_int(kbmasf))->val;

  const cs_real_t *restrict dt = CS_F_(dt)->val;

  const int *restrict c_disable_flag = (fvq->has_disable_flag) ?
    fvq->c_disable_flag : nullptr;

  /* ---> Contribution from interior and boundary faces */

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {

    /* Initialization */
    courant[c_id] = 0.;

    cs_real_t dvol = cs_mq_cell_vol_inv(c_id, c_disable_flag, vol);

    /* Loop on interior faces */
    const cs_lnum_t s_id_i = c2c_idx[c_id];
    const cs_lnum_t e_id_i = c2c_idx[c_id + 1];

    for (cs_lnum_t cidx = s_id_i; cidx < e_id_i; cidx++) {
      const cs_lnum_t face_id = cell_i_faces[cidx];
      cs_real_t cnt = cs::abs(i_massflux[face_id])*dt[c_id]*dvol;
      courant[c_id] = cs::max(courant[c_id], cnt); //FIXME may contain rho
    }

    /* Loop on boundary faces */
    const cs_lnum_t s_id_b = cell_b_faces_idx[c_id];
    const cs_lnum_t e_id_b = cell_b_faces_idx[c_id + 1];

    for (cs_lnum_t cidx = s_id_b; cidx < e_id_b; cidx++) {
      const cs_lnum_t face_id = cell_b_faces[cidx];
      cs_real_t cnt = cs::abs(b_massflux[face_id])*dt[c_id]*dvol;
      courant[c_id] = cs::max(courant[c_id], cnt);
    }
  });

  ctx.wait();

  if (m->halo != nullptr)
    cs_halo_sync(m->halo, CS_HALO_STANDARD, ctx.use_gpu(), courant);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the upwind gradient used in the slope tests.
 *
 * This function assumes the input gradient and pvar values have already
 * been synchronized.
 *
 * \param[in]     f_id         field id
 * \param[in]     ctx          Reference to dispatch context
 * \param[in]     grad         standard gradient
 * \param[out]    grdpa        upwind gradient
 * \param[in]     pvar         values
 * \param[in]     val_f        face values for gradient
 * \param[in]     i_massflux   mass flux at interior faces
 */
/*----------------------------------------------------------------------------*/

template <typename T>
void
cs_slope_test_gradient(int                         f_id,
                       cs_dispatch_context        &ctx,
                       const T                   (*grad)[3],
                       T                         (*grdpa)[3],
                       const cs_real_t            *pvar,
                       const cs_real_t             val_f[],
                       const cs_real_t            *i_massflux)
{
  CS_UNUSED(f_id);

  bool use_gpu = ctx.use_gpu();
  const cs_mesh_t  *m = cs_glob_mesh;

  std::chrono::high_resolution_clock::time_point t_start;
  if (cs_glob_timer_kernels_flag > 0)
    t_start = std::chrono::high_resolution_clock::now();

#if defined(HAVE_ACCEL)

  if (use_gpu) {
    cs_device_context &d_ctx = static_cast<cs_device_context&>(ctx);

    _slope_test_gradient_d<T>
      (d_ctx,
       grad,
       grdpa,
       pvar,
       val_f,
       i_massflux);
  }

#endif

  if (use_gpu == false) {
    cs_host_context &h_ctx = static_cast<cs_host_context&>(ctx);

    _slope_test_gradient_h<T>
      (h_ctx,
       grad,
       grdpa,
       pvar,
       val_f,
       i_massflux);
  }

  ctx.wait();

  /* Synchronization for parallelism or periodicity */

  cs_halo_sync_r(m->halo, CS_HALO_STANDARD, use_gpu, grdpa);

  if (cs_glob_timer_kernels_flag > 0) {
    std::chrono::high_resolution_clock::time_point
      t_stop = std::chrono::high_resolution_clock::now();

    std::chrono::microseconds elapsed;
    printf("%d: %s", cs_glob_rank_id, __func__);

    elapsed = std::chrono::duration_cast
                <std::chrono::microseconds>(t_stop - t_start);
    printf(", total = %ld\n", elapsed.count());
  }
}

//Force instanciation

template void
cs_slope_test_gradient(int                         f_id,
                       cs_dispatch_context        &ctx,
                       const cs_real_t           (*grad)[3],
                       cs_real_t                 (*grdpa)[3],
                       const cs_real_t            *pvar,
                       const cs_real_t             val_f[],
                       const cs_real_t            *i_massflux);

template void
cs_slope_test_gradient(int                         f_id,
                       cs_dispatch_context        &ctx,
                       const float               (*grad)[3],
                       float                     (*grdpa)[3],
                       const cs_real_t            *pvar,
                       const cs_real_t             val_f[],
                       const cs_real_t            *i_massflux);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the upwind gradient used in the slope tests.
 *
 * template parameters:
 *   stride        1 for scalars, 3 for vectors, 6 for symmetric tensors
 *
 * This function assumes the input gradient and pvar values have already
 * been synchronized.
 *
 * \param[in]     ctx          Reference to dispatch context
 * \param[in]     grad         standard gradient
 * \param[out]    grdpa        upwind gradient
 * \param[in]     pvar         values
 * \param[in]     val_f        face values for gradient
 * \param[in]     i_massflux   mass flux at interior faces
 */
/*----------------------------------------------------------------------------*/

template <cs_lnum_t stride, typename T>
void
cs_slope_test_gradient_strided
  (cs_dispatch_context         &ctx,
   const T                      grad[][stride][3],
   T                 (*restrict grdpa)[stride][3],
   const cs_real_t              pvar[][stride],
   const cs_real_t              val_f[][stride],
   const cs_real_t             *i_massflux)
{
  bool use_gpu = ctx.use_gpu();
  const cs_mesh_t  *m = cs_glob_mesh;

  std::chrono::high_resolution_clock::time_point t_start;
  if (cs_glob_timer_kernels_flag > 0)
    t_start = std::chrono::high_resolution_clock::now();

#if defined(HAVE_ACCEL)

  if (use_gpu) {
    cs_device_context &d_ctx = static_cast<cs_device_context&>(ctx);

    _slope_test_gradient_strided_d<stride>
      (d_ctx,
       grad,
       grdpa,
       pvar,
       val_f,
       i_massflux);
  }

#endif

  if (use_gpu == false) {
    cs_host_context &h_ctx = static_cast<cs_host_context&>(ctx);

    _slope_test_gradient_strided_h<stride>
      (h_ctx,
       grad,
       grdpa,
       pvar,
       val_f,
       i_massflux);
  }

  ctx.wait();

  /* Handle parallelism and periodicity */

  cs_gradient_halo_sync_r<stride>(m->halo,
                                  CS_HALO_STANDARD,
                                  use_gpu,
                                  grdpa);

  if (cs_glob_timer_kernels_flag > 0) {
    std::chrono::high_resolution_clock::time_point
      t_stop = std::chrono::high_resolution_clock::now();

    std::chrono::microseconds elapsed;
    printf("%d: %s<%d>", cs_glob_rank_id, __func__, stride);

    elapsed = std::chrono::duration_cast
                <std::chrono::microseconds>(t_stop - t_start);
    printf(", total = %ld\n", elapsed.count());
  }
}

// Force instanciation

template void
cs_slope_test_gradient_strided
  (cs_dispatch_context         &ctx,
   const float                  grad[][3][3],
   float             (*restrict grdpa)[3][3],
   const cs_real_t              pvar[][3],
   const cs_real_t              val_f[][3],
   const cs_real_t             *i_massflux);

template void
cs_slope_test_gradient_strided
  (cs_dispatch_context         &ctx,
   const float                  grad[][6][3],
   float             (*restrict grdpa)[6][3],
   const cs_real_t              pvar[][6],
   const cs_real_t              val_f[][6],
   const cs_real_t             *i_massflux);

template void
cs_slope_test_gradient_strided
  (cs_dispatch_context         &ctx,
   const double                 grad[][3][3],
   double            (*restrict grdpa)[3][3],
   const cs_real_t              pvar[][3],
   const cs_real_t              val_f[][3],
   const cs_real_t             *i_massflux);

template void
cs_slope_test_gradient_strided
  (cs_dispatch_context         &ctx,
   const double                 grad[][6][3],
   double            (*restrict grdpa)[6][3],
   const cs_real_t              pvar[][6],
   const cs_real_t              val_f[][6],
   const cs_real_t             *i_massflux);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the upwind gradient used in the pure SOLU schemes
 *        (observed in the litterature).
 *
 * \param[in]     ctx          Reference to dispatch context
 * \param[in]     inc          Not an increment flag
 * \param[in]     halo_type    halo type
 * \param[in]     bc_coeffs    boundary condition structure for the variable
 * \param[in]     i_massflux   mass flux at interior faces
 * \param[in]     b_massflux   mass flux at boundary faces
 * \param[in]     pvar         values
 * \param[out]    grdpa        upwind gradient
 */
/*----------------------------------------------------------------------------*/

template <typename T>
void
cs_upwind_gradient(cs_dispatch_context          &ctx,
                   const int                     inc,
                   const cs_halo_type_t          halo_type,
                   const cs_field_bc_coeffs_t   *bc_coeffs,
                   const cs_real_t               i_massflux[],
                   const cs_real_t               b_massflux[],
                   const cs_real_t     *restrict pvar,
                   T                  (*restrict grdpa)[3])
{
  CS_PROFILE_FUNC_RANGE();

#if defined(HAVE_ACCEL)

  if (ctx.use_gpu()) {
    _upwind_gradient_d(ctx,
                       inc,
                       halo_type,
                       bc_coeffs,
                       i_massflux,
                       b_massflux,
                       pvar,
                       grdpa);
    return;
  }

#endif // defined(HAVE_ACCEL)

  cs_real_t *coefap = bc_coeffs->a;
  cs_real_t *coefbp = bc_coeffs->b;

  const cs_mesh_t  *m = cs_glob_mesh;
  const cs_halo_t  *halo = m->halo;
  cs_mesh_quantities_t  *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;

  const cs_lnum_2_t *restrict i_face_cells = m->i_face_cells;
  const cs_lnum_t *restrict b_face_cells = m->b_face_cells;
  const cs_real_t *restrict cell_vol = fvq->cell_vol;
  const cs_real_t *restrict i_face_surf = fvq->i_face_surf;
  const cs_real_t *restrict b_face_surf = fvq->b_face_surf;
  const cs_nreal_3_t *restrict i_face_u_normal = fvq->i_face_u_normal;
  const cs_nreal_3_t *restrict b_face_u_normal = fvq->b_face_u_normal;
  const int *restrict c_disable_flag = (fvq->has_disable_flag) ?
                                        fvq->c_disable_flag : nullptr;

  /* Parallel or device dispatch */
  cs_dispatch_sum_type_t i_sum_type = ctx.get_parallel_for_i_faces_sum_type(m);
  cs_dispatch_sum_type_t b_sum_type = ctx.get_parallel_for_b_faces_sum_type(m);

  cs_host_context &h_ctx = static_cast<cs_host_context&>(ctx);

  h_ctx.parallel_for(n_cells_ext, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
    grdpa[c_id][0] = 0.;
    grdpa[c_id][1] = 0.;
    grdpa[c_id][2] = 0.;
  });

  h_ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

    cs_lnum_t c_id0 = i_face_cells[face_id][0];
    cs_lnum_t c_id1 = i_face_cells[face_id][1];

    cs_real_t pif = pvar[c_id0];
    cs_real_t pjf = pvar[c_id1];

    cs_real_t pfac = (i_massflux[face_id] > 0.) ? pif : pjf;
    pfac *= i_face_surf[face_id];

    T vfac_i[3], vfac_j[3];
    const T _pfac = static_cast<T>(pfac);
    for (cs_lnum_t k = 0; k < 3; k++) {
      vfac_i[k] = _pfac*i_face_u_normal[face_id][k];
      vfac_j[k] = - vfac_i[k];
    }

    cs_dispatch_sum<3>(grdpa[c_id0], vfac_i, i_sum_type);
    cs_dispatch_sum<3>(grdpa[c_id1], vfac_j, i_sum_type);

  });

  h_ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {
    cs_lnum_t c_id = b_face_cells[face_id];

    cs_real_t pfac = (b_massflux[face_id] < 0) ?
                      inc*coefap[face_id] + coefbp[face_id] * pvar[c_id] :
                      pvar[c_id];

    T vfac[3];
    const T _pfac = static_cast<T>(pfac * b_face_surf[face_id]);
    for (cs_lnum_t k = 0; k < 3; k++)
      vfac[k] = _pfac * b_face_u_normal[face_id][k];

    cs_dispatch_sum<3>(grdpa[c_id], vfac, b_sum_type);
  });

  h_ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {

    T unsvol = cs_mq_cell_vol_inv(c_id, c_disable_flag, cell_vol);

    grdpa[c_id][0] *= unsvol;
    grdpa[c_id][1] *= unsvol;
    grdpa[c_id][2] *= unsvol;

  });

  ctx.wait();

  /* Synchronization for parallelism or periodicity */

  if (halo != nullptr)
    cs_halo_sync_r(halo, halo_type, ctx.use_gpu(), grdpa);
}

template void
cs_upwind_gradient(cs_dispatch_context          &ctx,
                   const int                     inc,
                   const cs_halo_type_t          halo_type,
                   const cs_field_bc_coeffs_t   *bc_coeffs,
                   const cs_real_t               i_massflux[],
                   const cs_real_t               b_massflux[],
                   const cs_real_t     *restrict pvar,
                   double             (*restrict grdpa)[3]);

template void
cs_upwind_gradient(cs_dispatch_context          &ctx,
                   const int                     inc,
                   const cs_halo_type_t          halo_type,
                   const cs_field_bc_coeffs_t   *bc_coeffs,
                   const cs_real_t               i_massflux[],
                   const cs_real_t               b_massflux[],
                   const cs_real_t     *restrict pvar,
                   float              (*restrict grdpa)[3]);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the upwind gradient used in the pure SOLU schemes
 *        (observed in the litterature) for a vector
 *
 * \param[in]     ctx          Reference to dispatch context
 * \param[in]     inc          Not an increment flag
 * \param[in]     halo_type    halo type
 * \param[in]     bc_coeffs    boundary condition structure for the variable
 * \param[in]     i_massflux   mass flux at interior faces
 * \param[in]     b_massflux   mass flux at boundary faces
 * \param[in]     pvar         values
 * \param[out]    grdpa        upwind gradient
 */
/*----------------------------------------------------------------------------*/

template <cs_lnum_t stride, typename T>
void
cs_upwind_gradient_strided
(
  cs_dispatch_context                    &ctx,
  const int                               inc,
  [[maybe_unused]] const cs_halo_type_t   halo_type,
  const cs_field_bc_coeffs_t             *bc_coeffs,
  const cs_real_t                         i_massflux[],
  const cs_real_t                         b_massflux[],
  const cs_real_t                         pvar[][stride],
  T                                       grdpa[][stride][3]
)
{
  CS_PROFILE_FUNC_RANGE();

  cs_real_t *coefap = bc_coeffs->a;
  cs_real_t *coefbp = bc_coeffs->b;

  const cs_mesh_t  *m = cs_glob_mesh;
  cs_mesh_quantities_t  *fvq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;

  const cs_lnum_2_t *restrict i_face_cells = m->i_face_cells;
  const cs_lnum_t *restrict b_face_cells = m->b_face_cells;
  const cs_real_t *restrict cell_vol = fvq->cell_vol;
  const cs_real_t *restrict i_face_surf = fvq->i_face_surf;
  const cs_real_t *restrict b_face_surf = fvq->b_face_surf;
  const cs_nreal_3_t *restrict i_face_u_normal = fvq->i_face_u_normal;
  const cs_nreal_3_t *restrict b_face_u_normal = fvq->b_face_u_normal;
  const int *restrict c_disable_flag = (fvq->has_disable_flag) ?
                                        fvq->c_disable_flag : nullptr;

  /* Initialization */

  ctx.parallel_for(n_cells_ext, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
    for (cs_lnum_t i = 0; i < stride; i++) {
      grdpa[cell_id][i][0] = 0.;
      grdpa[cell_id][i][1] = 0.;
      grdpa[cell_id][i][2] = 0.;
    }
  });

  /* Parallel or device dispatch */
  cs_dispatch_sum_type_t i_sum_type = ctx.get_parallel_for_i_faces_sum_type(m);
  cs_dispatch_sum_type_t b_sum_type = ctx.get_parallel_for_b_faces_sum_type(m);

  ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {

    cs_lnum_t c_id0 = i_face_cells[face_id][0];
    cs_lnum_t c_id1 = i_face_cells[face_id][1];

    for (cs_lnum_t i = 0; i < stride; i++) {
      cs_real_t pif = pvar[c_id0][i];
      cs_real_t pjf = pvar[c_id1][i];

      cs_real_t pfac = (i_massflux[face_id] > 0.) ? pif : pjf;
      pfac *= i_face_surf[face_id];

      T vfac_i[3], vfac_j[3];
      const T _pfac = static_cast<T>(pfac);
      for (cs_lnum_t k = 0; k < 3; k++) {
        vfac_i[k] = _pfac*i_face_u_normal[face_id][k];
        vfac_j[k] = - vfac_i[k];
      }

      cs_dispatch_sum<3>(grdpa[c_id0][i], vfac_i, i_sum_type);
      cs_dispatch_sum<3>(grdpa[c_id1][i], vfac_j, i_sum_type);
    }
  });

  ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t  face_id) {
    cs_lnum_t c_id = b_face_cells[face_id];

    for (cs_lnum_t i = 0; i < stride; i++) {
      cs_real_t pfac = (b_massflux[face_id] < 0) ?
                        inc*coefap[face_id] + coefbp[face_id] * pvar[c_id][i] :
                        pvar[c_id][i];

      T vfac[3];
      const T _pfac = static_cast<T>(pfac * b_face_surf[face_id]);
      for (cs_lnum_t k = 0; k < 3; k++)
        vfac[k] = _pfac * b_face_u_normal[face_id][k];

      cs_dispatch_sum<3>(grdpa[c_id][i], vfac, b_sum_type);
    }
  });

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t cell_id) {
    T unsvol = cs_mq_cell_vol_inv(cell_id, c_disable_flag, cell_vol);

    for (cs_lnum_t i = 0; i < stride; i++) {
      grdpa[cell_id][i][0] *= unsvol;
      grdpa[cell_id][i][1] *= unsvol;
      grdpa[cell_id][i][2] *= unsvol;
    }
  });

  ctx.wait();

  /* Synchronization for parallelism or periodicity */
  cs_gradient_halo_sync_r(m->halo, CS_HALO_STANDARD, ctx.use_gpu(), grdpa);
}

template void
cs_upwind_gradient_strided(cs_dispatch_context          &ctx,
                           const int                     inc,
                           const cs_halo_type_t          halo_type,
                           const cs_field_bc_coeffs_t   *bc_coeffs,
                           const cs_real_t               i_massflux[],
                           const cs_real_t               b_massflux[],
                           const cs_real_t               pvar[][3],
                           double             (*restrict grdpa)[3][3]);

template void
cs_upwind_gradient_strided(cs_dispatch_context          &ctx,
                           const int                     inc,
                           const cs_halo_type_t          halo_type,
                           const cs_field_bc_coeffs_t   *bc_coeffs,
                           const cs_real_t               i_massflux[],
                           const cs_real_t               b_massflux[],
                           const cs_real_t               pvar[][3],
                           float              (*restrict grdpa)[3][3]);

template void
cs_upwind_gradient_strided(cs_dispatch_context          &ctx,
                           const int                     inc,
                           const cs_halo_type_t          halo_type,
                           const cs_field_bc_coeffs_t   *bc_coeffs,
                           const cs_real_t               i_massflux[],
                           const cs_real_t               b_massflux[],
                           const cs_real_t               pvar[][6],
                           double             (*restrict grdpa)[6][3]);

template void
cs_upwind_gradient_strided(cs_dispatch_context          &ctx,
                           const int                     inc,
                           const cs_halo_type_t          halo_type,
                           const cs_field_bc_coeffs_t   *bc_coeffs,
                           const cs_real_t               i_massflux[],
                           const cs_real_t               b_massflux[],
                           const cs_real_t               pvar[][6],
                           float              (*restrict grdpa)[6][3]);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Query convection-diffusion scheme variants.
 *
 * \return  specific scheme (i.e. 90 for v9.0) or -1 for current.
 */
/*----------------------------------------------------------------------------*/

int
cs_convection_diffusion_get_scheme_version(void)
{
  return _convection_diffusion_scheme_version;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Allow reverting to older convection-diffusion scheme variants.
 *
 * \param[in]  version  Scheme version (90 for v9.0) -1 for current)
 */
/*----------------------------------------------------------------------------*/

void
cs_convection_diffusion_set_scheme_version(int  version)
{
  if (version == 90)
    _convection_diffusion_scheme_version = 90;
  else
    _convection_diffusion_scheme_version = -1;
}

/*----------------------------------------------------------------------------*/
