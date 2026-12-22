/*============================================================================
 * Wall boundary condition management.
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

/*----------------------------------------------------------------------------*/

/*----------------------------------------------------------------------------
 * Standard C library headers
 *----------------------------------------------------------------------------*/

#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <math.h>
#include <float.h>

#if defined(HAVE_MPI)
#include <mpi.h>
#endif

/*----------------------------------------------------------------------------
 * Local headers
 *----------------------------------------------------------------------------*/

#include "bft/bft_printf.h"

#include "atmo/cs_air_props.h"
#include "base/cs_ale.h"
#include "atmo/cs_atmo.h"
#include "turb/cs_turbulence_rij.h"
#include "base/cs_boundary_conditions_set_coeffs.h"
#include "base/cs_dispatch.h"
#include "base/cs_field_default.h"
#include "base/cs_field_pointer.h"
#include "base/cs_internal_coupling.h"
#include "base/cs_mem.h"
#include "mesh/cs_mesh.h"
#include "base/cs_parall.h"
#include "base/cs_parameters.h"
#include "base/cs_profiling.h"
#include "base/cs_physical_constants.h"
#include "pprt/cs_physical_model.h"
#include "rayt/cs_rad_transfer.h"
#include "base/cs_thermal_model.h"
#include "base/cs_turbomachinery.h"
#include "turb/cs_turbulence_bc.h"
#include "turb/cs_turbulence_model.h"
#include "turb/cs_turbulence_rij_projection.h"
#include "base/cs_wall_functions.h"

/*----------------------------------------------------------------------------
 *  Header for the current file
 *----------------------------------------------------------------------------*/

#include "base/cs_boundary_conditions_set_coeffs_turb.h"

/*============================================================================
 * Static global variables
 *============================================================================*/

static cs_lnum_t _ntlast = -1;

static cs_lnum_t _iaff = 0;

static int _kbfid = -1;

static const cs_lnum_t _iv2t[6] = {0, 1, 2, 0, 1, 0};
static const cs_lnum_t _jv2t[6] = {0, 1, 2, 1, 2, 2};

/*============================================================================
 * External function prototypes
 *============================================================================*/

/*============================================================================
 * Private function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute boundary coefficients for smooth/rough walls for scalar.
 *
 * \param[in]     f_sc          scalar field
 * \param[in]     isvhb         id of field whose exchange coeffient should be
 *                               saved at the walls, or -1.
 * \param[in]     byplus        dimensionless distance to the wall
 * \param[in]     bdplus        dimensionless shift to the wall
 *                              for scalable wall functions
 * \param[in]     buk           dimensionless velocity
 * \param[in]     buet          boundary ustar value
 * \param[in]     bcfnns        boundary correction factor
 * \param[in]     bdlmo         boundary Monin Obukhov length inverse,
 *                              or nullptr
 * \param[in,out] hbord         exchange coefficient at boundary
 * \param[in]     theipb        value of thermal scalar at \f$ \centip \f$
 *                              of boundary cells
 * \param[out]    tetmax        maximum local ustar value
 * \param[out]    tetmin        minimum local ustar value
 * \param[out]    tplumx        maximum local tplus value
 * \param[out]    tplumn        minimum local tplus value
 *
 * When the processed scalar is the thermal field, this helper consumes the
 * per-face IWF result and replaces the standard internal exchange coefficient
 * by the equivalent IWF coefficient, unless the user imposed one explicitly.
 * This coupling to the code_saturne assembly is an integration choice; the
 * physical IWF model consumed here comes from the reference below.
 *
 * \par Reference
 * See Borel et al.~\cite borel2026indoor.
 */
/*----------------------------------------------------------------------------*/

static void
_cs_boundary_conditions_set_coeffs_turb_scalar
(
  cs_field_t        *f_sc,
  int                isvhb,
  bool               iwf_configured,
  const cs_field_t  *f_th,
  const cs_real_t    byplus[],
  const cs_real_t    bdplus[],
  const cs_real_t    buk[],
  const cs_real_t    buet[],
  const cs_real_t    bcfnns[],
  const cs_real_t    bdlmo[],
  cs_real_t          hbord[],
  const cs_real_t    theipb[],
  cs_real_t         *tetmax,
  cs_real_t         *tetmin,
  cs_real_t         *tplumx,
  cs_real_t         *tplumn
)
{
  CS_PROFILE_FUNC_RANGE();

  const cs_mesh_t *mesh = cs_glob_mesh;
  const cs_mesh_quantities_t *fvq = cs_glob_mesh_quantities;
  const cs_fluid_properties_t *fluid_props = cs_glob_fluid_properties;
  const cs_turb_model_type_t   model =
    static_cast<cs_turb_model_type_t>(cs_glob_turb_model->model);
  const cs_real_t xkappa = cs_turb_xkappa;

  const cs_lnum_t n_b_faces = mesh->n_b_faces;
  const cs_lnum_t *b_face_cells = mesh->b_face_cells;
  const cs_real_t *b_dist = fvq->b_dist;
  const cs_nreal_3_t *b_face_u_normal = fvq->b_face_u_normal;
  const cs_real_3_t *cell_cen = fvq->cell_cen;
  const cs_real_3_t *b_face_cog = fvq->b_face_cog;

  const cs_real_t *viscl = CS_F_(mu)->val;
  const cs_real_t *visct = CS_F_(mu_t)->val;

  const int kivisl  = cs_field_key_id("diffusivity_id");
  const int kturt   = cs_field_key_id("turbulent_flux_model");
  const int kscacp  = cs_field_key_id("is_temperature");
  const int ksigmas = cs_field_key_id("turbulent_schmidt");

  const int ifcvsl = f_sc->get_key_int(kivisl);
  const int thermal_variable = cs_glob_thermal_model->thermal_variable;
  const bool iwf_configured_locally
    = cs_wall_functions_iwf_n_faces() > 0;

  const cs_real_t cp0 = fluid_props->cp0;
  const cs_real_t cv0 = fluid_props->cv0;
  const int icp = fluid_props->icp;
  const int icv = fluid_props->icv;
  const cs_real_t rair = fluid_props->r_pg_cnst;

  const cs_wall_f_s_type_t iwalfs = cs_glob_wall_functions->iwalfs;

  const cs_real_t *viscls = nullptr;
  if (ifcvsl >= 0)
    viscls = cs_field_by_id(ifcvsl)->val;

  cs_real_t *val_s = f_sc->val;
  cs_equation_param_t *eqp_sc = cs_field_get_equation_param(f_sc);

  int *icodcl_vel = CS_F_(vel)->bc_coeffs->icodcl;
  int *icodcl_sc = f_sc->bc_coeffs->icodcl;
  cs_real_t *rcodcl1_sc = f_sc->bc_coeffs->rcodcl1;
  cs_real_t *rcodcl2_sc = f_sc->bc_coeffs->rcodcl2;
  cs_real_t *rcodcl3_sc = f_sc->bc_coeffs->rcodcl3;

  /* If we have no diffusion, no boundary face should have a wall BC type
     (this is ensured in cs_boundary_conditions_type) */

  if (eqp_sc->idiff == 0) {
    *tetmax = 0.;
    *tetmin = 0.;
    *tplumx = 0.;
    *tplumn = 0.;
    return;
  }

  /* Get the turbulent flux model for the scalar */

  const int kctheta = cs_field_key_id("turbulent_flux_ctheta");
  const cs_real_t ctheta = f_sc->get_key_double(kctheta);

  const int turb_flux_model = f_sc->get_key_int(kturt);
  const int turb_flux_model_type = turb_flux_model / 10;

  /* Godunov-type projection of the DFM scalars: the wall flux at rough
     walls is carried by the projection (ghost state of the turbulent
     flux), not by the diffusive flux of the scalar */
  const bool proj_scal_wall
    = (turb_flux_model_type == 3 && cs_turbulence_rij_projection_scalars());

  cs_real_6_t *visten = nullptr;

  if (   eqp_sc->idften & CS_ANISOTROPIC_DIFFUSION
      || turb_flux_model_type == CS_TURB_HYBRID) {

    if (   model != CS_TURB_RIJ_EPSILON_EBRSM
        || turb_flux_model_type == CS_TURB_HYBRID) {
      cs_field_t *f_a_t_visc
        = cs_field_by_name("anisotropic_turbulent_viscosity");
      visten = (cs_real_6_t *)f_a_t_visc->val;
    }
    else { /* EBRSM and (GGDH or AFM) */
      cs_field_t *f_vis
        = cs_field_by_name("anisotropic_turbulent_viscosity_scalar");
      visten = (cs_real_6_t *)f_vis->val;
    }

  }

  cs_real_t *coefa_sc = f_sc->bc_coeffs->a;
  cs_real_t *coefb_sc = f_sc->bc_coeffs->b;
  cs_real_t *cofaf_sc = f_sc->bc_coeffs->af;
  cs_real_t *cofbf_sc = f_sc->bc_coeffs->bf;

  cs_real_t *crom = CS_F_(rho)->val;

  const cs_real_t *cpro_cp = nullptr, *cpro_cv = nullptr;
  if (icp >= 0)
    cpro_cp = CS_F_(cp)->val;

  if (cs_glob_physical_model_flag[CS_COMPRESSIBLE] >= 0 && icv >= 0)
    cpro_cv = cs_field_by_id(icv)->val;

  int isvhbl = -1;
  if (f_sc->id == isvhb)
    isvhbl = isvhb;

  if (f_sc == f_th) {
    /* min. and max. of wall friction of the thermal scalar */
    *tetmax = -cs_math_big_r;
    *tetmin =  cs_math_big_r;
    /* min. and max. of T+ */
    *tplumx = -cs_math_big_r;
    *tplumn =  cs_math_big_r;
  }

  cs_real_t rinfiv[3] = {cs_math_infinite_r,
                         cs_math_infinite_r,
                         cs_math_infinite_r};

  /* pointers to T+ and T* if saved */

  cs_real_t *tplusp = nullptr, *tstarp = nullptr;

  if (f_sc == f_th) {
    cs_field_t *itplus = cs_field_by_name_try("tplus");
    cs_field_t *itstar = cs_field_by_name_try("tstar");

    if (itplus != nullptr)
      tplusp = itplus->val;

    if (itstar != nullptr)
      tstarp = itstar->val;

    // TODO: why only for temperature? That should be exchanged for all
    // coupled scalars
    if (eqp_sc->icoupl > 0) {
      int coupling_id = f_sc->get_key_int("coupling_entity");

      const cs_internal_coupling_t  *cpl
        = cs_internal_coupling_by_id(coupling_id);
      const cs_lnum_t n_local = cpl->n_local;
      const cs_lnum_t *faces_local = cpl->faces_local;

      cs_real_t *dist_theipb = nullptr;
      CS_MALLOC(dist_theipb, n_local, cs_real_t);
      cs_internal_coupling_exchange_by_face_id(cpl, 1, theipb, dist_theipb);

      for (cs_lnum_t ii = 0; ii < n_local; ii++) {
        cs_lnum_t f_id = faces_local[ii];

        if (   icodcl_vel[f_id] != CS_BC_WALL_MODELLED
            && icodcl_vel[f_id] != CS_BC_ROUGH_WALL_MODELLED
            && icodcl_sc[f_id]  != CS_BC_IMPOSED_EXCHANGE_COEF)
          continue;

        /* Update val_ext for for coupled face */
        rcodcl1_sc[f_id] = dist_theipb[ii];
      }

      CS_FREE(dist_theipb);
    }
  }

  cs_real_t *bpro_rough_t = nullptr;
  cs_field_t *f_rough = cs_field_by_name_try("boundary_roughness");
  cs_field_t *f_rough_t = cs_field_by_name_try("boundary_thermal_roughness");

  if (f_rough != nullptr)
    /* same thermal roughness if not specified */
    bpro_rough_t = f_rough->val;

  if (f_rough_t != nullptr)
    bpro_rough_t = f_rough_t->val;

  /* Pointers to specific fields */

  cs_real_t *bfconv  = nullptr, *bhconv = nullptr;

  if (cs_glob_rad_transfer_params->type >= 1 && f_sc == f_th) {
    bfconv = cs_field_by_name("rad_convective_flux")->val;
    bhconv = cs_field_by_name("rad_exchange_coefficient")->val;
  }

  /* FIXME not really the BC value */
  if (_kbfid < 0)
    _kbfid = cs_field_key_id("boundary_value_id");

  cs_field_t *f_scal_b = nullptr;
  cs_real_t *bvar_s = nullptr;

  int b_f_id = f_sc->get_key_int(_kbfid);

  if (b_f_id > -1)
    f_scal_b = cs_field_by_id(b_f_id);
  else {
    /* if thermal variable has no boundary but temperature does, use it */
    if (f_sc == f_th && f_sc == CS_F_(h))
      f_scal_b = cs_field_by_name_try("boundary_temperature");
  }

  if (f_scal_b != nullptr)
    bvar_s = f_scal_b->val;

  /* variable in I', initialized by bvar_s */
  const cs_real_t *var_ip = nullptr;
  if (f_sc == f_th)
    var_ip = theipb;
  else if (f_scal_b != nullptr)
    var_ip = f_scal_b->val;

  /* Does the scalar behave as a temperature ? */
  int iscacp = f_sc->get_key_int(kscacp);

  if (f_sc == f_th && thermal_variable == CS_THERMAL_MODEL_TOTAL_ENERGY)
    iscacp = 3; // TODO- generalize this for the keyword itself.

  /* Retrieve turbulent Schmidt value for current scalar */
  const cs_real_t turb_schmidt = f_sc->get_key_double(ksigmas);

  /* Reference diffusivity */
  const int kvisl0 = cs_field_key_id("diffusivity_ref");
  cs_real_t visls_0 = f_sc->get_key_double(kvisl0);

  cs_field_t *f_id_cv = cs_field_by_name_try("isobaric_heat_capacity");
  if (f_id_cv != nullptr)
    cpro_cv = f_id_cv->val;

  cs_real_t ypth = 0.0;

  cs_real_t *hint, *yptp;
  cs_real_t *h_int_tot = f_sc->bc_coeffs->h_int_tot;
  cs_gnum_t n_iwf_thermal = 0;
  cs_gnum_t n_iwf_user_override = 0;
  cs_real_t iwf_user_h_min = cs_math_big_r;
  cs_real_t iwf_user_h_max = -cs_math_big_r;
  CS_MALLOC(hint, n_b_faces, cs_real_t);
  CS_MALLOC(yptp, n_b_faces, cs_real_t);

  /* Loop on boundary faces */
  for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {

    /* Test on the presence of a smooth/rough wall condition (start) */
    if (   icodcl_vel[f_id] != CS_BC_WALL_MODELLED
        && icodcl_vel[f_id] != CS_BC_ROUGH_WALL_MODELLED)
      continue;

    const cs_lnum_t c_id = b_face_cells[f_id];

    /* Physical quantities */
    const cs_real_t yplus = byplus[f_id];
    const cs_real_t dplus = bdplus[f_id];
    const cs_real_t uk = buk[f_id];

    const cs_real_t visclc = viscl[c_id];
    const cs_real_t visctc = visct[c_id];
    const cs_real_t romc = crom[c_id];
    const cs_real_t xnuii = visclc / romc;

    /* Geometric quantities */
    const cs_nreal_t *n = b_face_u_normal[f_id];
    const cs_real_t distbf = b_dist[f_id];

    cs_real_t cpp = 1.;   // 1, Cp, Cv, or Cp/Cv

    if (iscacp == 1)
      cpp = (icp >= 0) ? cpro_cp[c_id] : cp0;
    else if (iscacp == 2)
      cpp = (icv >= 0) ? cpro_cv[c_id] : cv0;
    else if (iscacp == 3) {
      cpp = (icp >= 0) ? cpro_cp[c_id] : cp0;
      cpp = (icv >= 0) ? cpp / cpro_cv[c_id] : cpp / cv0;
    }

    const cs_real_t rkl = (ifcvsl < 0) ? visls_0 : viscls[c_id];

    /* Compressible module:
       We assume that the Prandlt number should be defined in the same manner
       whether we solve for enthalpy or energy, that is Mu*Cp/Lambda.
       If we solve in energy we have computed Mu*Cv/Lambda above. */

    /* Scalar diffusivity */
    if (eqp_sc->idften & CS_ISOTROPIC_DIFFUSION) {
      hint[f_id] = (rkl + eqp_sc->idifft * cpp * visctc / turb_schmidt) / distbf;
      /* In compressible case, for energy: Lambda/Cv + Cp/Cv*(mu_t/turb_schmidt). */
    }

    /* Symmetric tensor diffusivity (GGDH or AFM) */
    else if (eqp_sc->idften & CS_ANISOTROPIC_DIFFUSION) {

      cs_real_t temp = 0.0;
      cs_real_t visci[3][3], dist[3];

      dist[0] = b_face_cog[f_id][0] - cell_cen[c_id][0];
      dist[1] = b_face_cog[f_id][1] - cell_cen[c_id][1];
      dist[2] = b_face_cog[f_id][2] - cell_cen[c_id][2];

      temp = eqp_sc->idifft * cpp * ctheta / cs_turb_csrij;
      /* In compressible case, for energy: Lambda/Cv+Cp/Cv*(mu_t/sigmas) */

      visci[0][0] = temp * visten[c_id][0] + rkl;
      visci[1][1] = temp * visten[c_id][1] + rkl;
      visci[2][2] = temp * visten[c_id][2] + rkl;
      visci[0][1] = temp * visten[c_id][3];
      visci[1][0] = temp * visten[c_id][3];
      visci[1][2] = temp * visten[c_id][4];
      visci[2][1] = temp * visten[c_id][4];
      visci[0][2] = temp * visten[c_id][5];
      visci[2][0] = temp * visten[c_id][5];

      /* ||Ki.n||^2 */
      const cs_real_t viscis =   cs_math_pow2(  visci[0][0]*n[0]
                                              + visci[1][0]*n[1]
                                              + visci[2][0]*n[2])
                               + cs_math_pow2(  visci[0][1]*n[0]
                                              + visci[1][1]*n[1]
                                              + visci[2][1]*n[2])
                               + cs_math_pow2(  visci[0][2]*n[0]
                                              + visci[1][2]*n[1]
                                              + visci[2][2]*n[2]);

      /* IF.Ki.n */
      cs_real_t fikis
        = (  cs_math_3_dot_product(dist, visci[0]) * n[0]
           + cs_math_3_dot_product(dist, visci[1]) * n[1]
           + cs_math_3_dot_product(dist, visci[2]) * n[2]);

      /* Take I so that I"F= eps*||FI||*Ki.n when I" is not in cell i
         NB: eps =1.d-1 must be consistent
         with `cs_face_anisotropic_viscosity_scalar`. */
      fikis = cs::max(fikis, 1.e-1*sqrt(viscis)*distbf);

      hint[f_id] = viscis / fikis;
    }

    cs_real_t hflui = 0.0;
    cs_real_t prdtl = (rkl > DBL_MIN) ? cpp * visclc / rkl : cpp * visclc;

    /* User exchange coefficient */
    if (icodcl_sc[f_id] == CS_BC_IMPOSED_EXCHANGE_COEF) {
      hflui = h_int_tot[f_id];
      yptp[f_id] = hflui / prdtl * distbf / rkl / turb_schmidt;
    }
    /* Wall function and Dirichlet or Neumann on the scalar */
    else if (   model != CS_TURB_NONE
        && (   icodcl_sc[f_id] == CS_BC_WALL_MODELLED
            || icodcl_sc[f_id] == CS_BC_ROUGH_WALL_MODELLED
            || icodcl_sc[f_id] == CS_BC_NEUMANN)) {

      /* Note: to make things clearer yplus is always
         "y uk /nu" even for rough modelling. And the roughness correction is
         multiplied afterwards where needed. */
      const cs_real_t rough_t = (f_rough != nullptr) ? bpro_rough_t[f_id] : 0;

      cs_wall_functions_scalar(cs_glob_wall_functions->iwalfs,
                               xnuii,
                               prdtl,
                               turb_schmidt,
                               rough_t,
                               uk,
                               yplus,
                               dplus,
                               &hflui,
                               &ypth);

      /* Correction for non-neutral condition in atmospheric flows */
      hflui *= bcfnns[f_id];

      /* Compute yk/T+, take stability into account */
      yptp[f_id] = hflui / prdtl / turb_schmidt;

      /* Compute
         lambda/y * Pr_l *yk/T+ = lambda / nu * Pr_l * uk / T+ = rho cp uk / T+
         so "Pr_l * yk/T+" is the correction factor compared to a
         laminar profile */
      hflui *= rkl / distbf;

    }
    else {
      /* y+/T+ */
      yptp[f_id] = rkl / (cpp * visclc);   /* 1.0 / prdtl; */
      hflui = hint[f_id];
    }

    if (f_sc == f_th && iwf_configured_locally) {
      cs_wall_functions_iwf_result_t iwf_result = {};
      if (   cs_wall_functions_iwf_get_result(f_id, &iwf_result)
          && iwf_result.active) {
        if (icodcl_sc[f_id] == CS_BC_IMPOSED_EXCHANGE_COEF) {
          n_iwf_user_override += 1;
          iwf_user_h_min = cs::min(iwf_user_h_min, hflui);
          iwf_user_h_max = cs::max(iwf_user_h_max, hflui);
        }
        else {
          hflui = iwf_result.h_int;
          yptp[f_id] = hflui / prdtl * distbf / rkl / turb_schmidt;
          n_iwf_thermal += 1;
        }
      }
    }

    h_int_tot[f_id] = hflui;

  } /* End loop en boundary faces */

  if (f_sc == f_th && iwf_configured) {
    cs_gnum_t iwf_counts[2] = {n_iwf_thermal, n_iwf_user_override};
    cs_parall_counter(iwf_counts, 2);
    cs_parall_min(1, CS_REAL_TYPE, &iwf_user_h_min);
    cs_parall_max(1, CS_REAL_TYPE, &iwf_user_h_max);
    if (iwf_counts[0] + iwf_counts[1] > 0)
      cs_log_printf(CS_LOG_DEFAULT,
                    "IWF thermal coefficients: native=%llu "
                    "user_override=%llu",
                    (unsigned long long)iwf_counts[0],
                    (unsigned long long)iwf_counts[1]);
    if (iwf_counts[1] > 0)
      cs_log_printf(CS_LOG_DEFAULT,
                    " imposed_h=[%g %g].\n",
                    iwf_user_h_min,
                    iwf_user_h_max);
    else if (iwf_counts[0] > 0)
      cs_log_printf(CS_LOG_DEFAULT, ".\n");
  }

  /* internal coupling */
  if (eqp_sc->icoupl > 0) {
    /* Update exchange coef. in coupling entity of current scalar */
    cs_ic_field_set_exchcoeff(f_sc, h_int_tot);
  }

  /* Model-dependent fields */
  cs_field_t *f_tf = cs_field_by_composite_name_try(f_sc->name,
                                                    "turbulent_flux");
  cs_field_t *f_al = cs_field_by_composite_name_try(f_sc->name, "alpha");

  /* Loop on boundary faces */
  for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {

    if (   icodcl_vel[f_id] != CS_BC_WALL_MODELLED
        && icodcl_vel[f_id] != CS_BC_ROUGH_WALL_MODELLED
        && icodcl_sc[f_id]  != CS_BC_IMPOSED_EXCHANGE_COEF)
      continue;

    const cs_real_t yplus = byplus[f_id];
    const cs_real_t dplus = bdplus[f_id];
    const cs_real_t uk = buk[f_id];

    /* Geometric quantities */
    const cs_lnum_t c_id = b_face_cells[f_id];
    const cs_real_t distbf = b_dist[f_id];
    const cs_nreal_t *n = b_face_u_normal[f_id];

    /* Physical quantities */
    const cs_real_t visclc = viscl[c_id];
    const cs_real_t visctc = visct[c_id];
    const cs_real_t romc = crom[c_id];

    cs_real_t cpp = 1.0;
    if (iscacp == 1)
      cpp = (icp >= 0) ? cpro_cp[c_id] : cp0;
    else if (iscacp == 2) {
      cpp = (icp >= 0) ? cpro_cp[c_id] - rair : cp0 - rair;
      /* FIXME: this formula does not seem consistent with that
         in cs_dilatable_scalar_diff_st, but was present in clptrg.f90 */
      if (icodcl_vel[f_id] == CS_BC_ROUGH_WALL_MODELLED) {
        cpp = (icp >= 0) ? cpro_cv[c_id] : cp0;
      }
    }

    const cs_real_t rkl = (ifcvsl < 0) ? visls_0 : viscls[c_id];

    cs_real_t pimp = rcodcl1_sc[f_id];

    const cs_real_t hext = rcodcl2_sc[f_id];
    cs_real_t heq = 0.0, cofimp = 0.0, hflui = h_int_tot[f_id], tplus = 0.0;

    if (icodcl_vel[f_id] == CS_BC_WALL_MODELLED) {

      /* T+ = (T_I - T_w) / Tet */
      if (fabs(yptp[f_id]) > 1e-24)  // TODO improve this test
        tplus = cs::max(yplus, cs_math_epzero) / yptp[f_id];
      else
        tplus = HUGE_VAL;
    }
    /* rough wall (legacy) */
    else if (icodcl_vel[f_id] == CS_BC_ROUGH_WALL_MODELLED) {

      /* Note: for Neumann, Tplus is chosen for post-processing */
      const cs_real_t rough_t = bpro_rough_t[f_id];

      /* Modified wall function from Louis */
      if (iwalfs != CS_WALL_F_S_MONIN_OBUKHOV) {

        /* T+ = (T_I - T_w) / Tet
         * TODO: this formula should be multiplied by turb_schmidt
         * but we keep this formula to be consistent with Louis legacy
         * formulation. */
        tplus = 1.
              * log((distbf + rough_t) / rough_t) / (xkappa * bcfnns[f_id]);
      }
      else {
        /* Dry atmosphere, Monin Obukhov */
        const cs_real_t coef_moh
          = cs_mo_psih(distbf + rough_t, rough_t, bdlmo[f_id], turb_schmidt);
        /* T+ */
        tplus = coef_moh / xkappa;
      }

      /* Dirichlet on the scalar, with wall function */
      if (model != CS_TURB_NONE && icodcl_sc[f_id] == CS_BC_ROUGH_WALL_MODELLED) {
        /* 1/T+ */
        const cs_real_t dtplus = 1.0 / tplus;
        /* FIXME apparently buet should be buk */
        hflui = romc * cpp * buet[f_id] * dtplus;

        /* Neumann on the scalar, with wall function (for post-processing) */
      }
      else if (icodcl_sc[f_id] != CS_BC_IMPOSED_EXCHANGE_COEF)
        hflui = hint[f_id];

    } /* End hflui computation */

    /* Compute heq for smooth and rough wall */
    if (cs::abs(hext) > 0.5*cs_math_infinite_r)
      heq = hflui;
    else
      heq = hflui * hext / (hflui + hext);

    /* Dirichlet Boundary condition with a wall function correction
       with or without an additional exchange coefficient hext */

    bool is_wall_scalar_std =
      ((  icodcl_vel[f_id] == CS_BC_WALL_MODELLED
          && ( icodcl_sc[f_id] == CS_BC_WALL_MODELLED
            || icodcl_sc[f_id] == CS_BC_ROUGH_WALL_MODELLED))
       || icodcl_sc[f_id] == CS_BC_IMPOSED_EXCHANGE_COEF);

    bool is_wall_scalar_rough_legacy =
      (   icodcl_vel[f_id] == CS_BC_ROUGH_WALL_MODELLED
       && icodcl_sc[f_id] == CS_BC_ROUGH_WALL_MODELLED);

    if (is_wall_scalar_std || is_wall_scalar_rough_legacy) {

      if (is_wall_scalar_std) {

        /* DFM: the gradient BCs are so that the production term
           of u'T' is correcty computed */

        if (turb_flux_model_type >= 1) {
          /* In the log layer */
          if (yplus >= ypth && model != CS_TURB_NONE) {
            const cs_real_t xmutlm = xkappa * visclc * yplus;

            const cs_real_t mut_lm_dmut
              = (cs_mesh_quantities_cell_is_active(fvq, c_id) == 1) ?
                 xmutlm/cs::max(visctc, 1.e-12*visclc) : 0.0;

            const cs_real_t rcprod
              = cs::min(xkappa,
                          cs::max(1.0, sqrt(mut_lm_dmut))
                        / (yplus + dplus));

            cofimp = 1.0 -   yptp[f_id]
              / xkappa * (2.0 * rcprod - 1.0 / (2.0 * yplus + dplus));
          }
          /* In the viscous sub-layer */
          else
            cofimp = 0.0;
        }
        else
          cofimp = 1.0 - heq / hint[f_id];

      }

      /* Rough wall (legacy) */
      else if (is_wall_scalar_rough_legacy) {

        /* FIXME this should also be done for Neumann, but overwritten in
           cs_boundary_condition_set_coeffs for now
           Same remark for smooth wall...
           if ((icodcl(ifac,ivar).eq.6).or.(icodcl(ifac,ivar).eq.3)) then */

        /* Modified wall function from Louis */
        if (iwalfs != CS_WALL_F_S_MONIN_OBUKHOV) {
          cofimp = 1.0 - heq / hint[f_id];
        }
        /* Monin Obukhov */
        else {
          const cs_real_t rough_t = bpro_rough_t[f_id];

          /* To approximately respect thermal turbulent
             production with 2 hypothesis */
          //FIXME should be dynamic roughness
          const cs_real_t coef_mom = cs_mo_phim(distbf + rough_t, bdlmo[f_id]);
          const cs_real_t coef_mohh
            = cs_mo_phih (2.0 * distbf + rough_t, bdlmo[f_id], turb_schmidt);

          cs_real_t rcprod
            =   2.0 * romc / visctc * distbf * uk * tplus / coef_mom
              - coef_mohh / (2.0 + rough_t / distbf);

          /* BFH (transported turbulent fluxes): the production of the
             heat flux uses R and the temperature gradient, so the cell
             gradient is set to the Monin-Obukhov value
             theta* phi_h / (kappa z) rather than derived from mu_t */
          if (   cs_glob_turb_model->model == CS_TURB_RIJ_EPSILON_BFH
              && bdlmo[f_id] >= 0.) {
            const cs_real_t coef_moh
              = cs_mo_phih(distbf + rough_t, bdlmo[f_id], turb_schmidt);
            rcprod =   2.0 * distbf * coef_moh / (distbf + rough_t)
                     - coef_mohh / (2.0 + rough_t / distbf);
          }

          cofimp = 1.0 - rcprod / (xkappa * tplus);
        }

      }

      /* To be coherent with a wall function, clip it to 0 */
      cofimp = cs::max(cofimp, 0.0);

      /* Gradient BCs */
      coefa_sc[f_id] = (1.0 - cofimp) * pimp;
      coefb_sc[f_id] = cofimp;

      /* Flux BCs */
      cofaf_sc[f_id] = - heq * pimp;
      cofbf_sc[f_id] =   heq;
      if (proj_scal_wall && is_wall_scalar_rough_legacy) {
        cofaf_sc[f_id] = 0.;
        cofbf_sc[f_id] = 0.;
      }

      /* Storage of the thermal exchange coefficient
         (conversion in case of energy or enthalpy)
         the exchange coefficient is in W/(m2 K)
         Useful for thermal coupling or radiative transfer */

      // TODO this multiplication/ transformation by
      // cp or cv should be done WHERE hbodr is used.
      // Note that this can be simplified because h_int_tot
      // is now stored.
      // So hbord and bhconv can be replaced by the standard array
      cs_real_t exchange_coef = 0.0;
      if (   (cs_glob_rad_transfer_params->type >= 1 && f_sc == f_th)
          || isvhbl > -1) {

        /* Enthalpy */
        if (thermal_variable == CS_THERMAL_MODEL_ENTHALPY) {
          /* If Cp is variable */
          exchange_coef = (icp >= 0) ? hflui*cpro_cp[c_id] : hflui * cp0;
        }
        /* Total energy (compressible module) */
        else if (thermal_variable == CS_THERMAL_MODEL_TOTAL_ENERGY) {
          /* If Cv is variable */
          exchange_coef = (icv >= 0) ? hflui*cpro_cv[c_id] : hflui * cv0;
        }
        /* Temperature */
        else if (iscacp > 0) {
          exchange_coef = hflui;
        }

      }

      /* Thermal coupling, store h = lambda/d */
      if (isvhbl > -1)
        hbord[f_id] = exchange_coef;

      /* Internal coupling */
      if (is_wall_scalar_rough_legacy && h_int_tot != nullptr)
        h_int_tot[f_id] = exchange_coef;

      /* Radiative transfer */
      if (cs_glob_rad_transfer_params->type >= 1 && f_sc == f_th) {
        bhconv[f_id] = exchange_coef;

        /* The outgoing flux is stored (Q = h(Ti'-Tp): negative if
           gain for the fluid) in W/m2 */
        bfconv[f_id] = cofaf_sc[f_id] + cofbf_sc[f_id] * theipb[f_id];
      }

    } /* End if icodcl == CS_BC_WALL_MODELLED or CS_BC_ROUGH_WALL_MODELLED
         or CS_BC_IMPOSED_EXCHANGE_COEF */

    /* Turbulent heat flux */

    if (turb_flux_model_type == 3) {

      cs_real_3_t  *coefa_tf = (cs_real_3_t  *)f_tf->bc_coeffs->a;
      cs_real_33_t *coefb_tf = (cs_real_33_t *)f_tf->bc_coeffs->b;
      cs_real_3_t  *cofaf_tf = (cs_real_3_t  *)f_tf->bc_coeffs->af;
      cs_real_33_t *cofbf_tf = (cs_real_33_t *)f_tf->bc_coeffs->bf;
      cs_real_3_t  *cofar_tf = (cs_real_3_t  *)f_tf->bc_coeffs->ad;
      cs_real_33_t *cofbr_tf = (cs_real_33_t *)f_tf->bc_coeffs->bd;

      /* Turbulent diffusive flux of the scalar T
         (blending factor so that the component v'T' have only
         mu_T/(mu+mu_T)* Phi_T) */

      cs_real_t phit = 0.0, hintt[6];

      if (icodcl_vel[f_id] == CS_BC_WALL_MODELLED) {
        // TODO the next 3 conditions should give the same answer!
        if (   icodcl_sc[f_id] == CS_BC_WALL_MODELLED
            || icodcl_sc[f_id] == CS_BC_ROUGH_WALL_MODELLED
            || icodcl_sc[f_id] == CS_BC_IMPOSED_EXCHANGE_COEF)
          phit = cofaf_sc[f_id] + cofbf_sc[f_id] * val_s[c_id];

        else if (icodcl_sc[f_id] == CS_BC_NEUMANN)
          phit = rcodcl3_sc[f_id];

        else if (icodcl_sc[f_id] == CS_BC_DIRICHLET)
          phit = heq * (val_s[c_id] - pimp);

        else
          phit = 0.0;
      }
      else if (icodcl_vel[f_id] == CS_BC_ROUGH_WALL_MODELLED)
        phit = (proj_scal_wall) ?
          heq * (val_s[c_id] - pimp) :
          cofaf_sc[f_id] + cofbf_sc[f_id] * val_s[c_id];

      hintt[0] =   0.5*(visclc+rkl)/distbf
                 + visten[c_id][0]*ctheta/distbf/cs_turb_csrij;

      hintt[1] =   0.5*(visclc+rkl)/distbf
                 + visten[c_id][1]*ctheta/distbf/cs_turb_csrij;

      hintt[2] =   0.5*(visclc+rkl)/distbf
                 + visten[c_id][2]*ctheta/distbf/cs_turb_csrij;

      hintt[3] = visten[c_id][3]*ctheta/distbf/cs_turb_csrij;
      hintt[4] = visten[c_id][4]*ctheta/distbf/cs_turb_csrij;
      hintt[5] = visten[c_id][5]*ctheta/distbf/cs_turb_csrij;

      /* Dirichlet Boundary Condition
         ---------------------------- */

      /* Add rho*uk*Tet to T'v' in High Reynolds */

      cs_real_t pimpv[3];
      if (icodcl_vel[f_id] == CS_BC_ROUGH_WALL_MODELLED) {
        /* Rough wall: the normal component is the wall flux, the
           tangential components keep the cell value (constant-flux layer
           equilibrium, as the Reynolds stresses at the wall) */
        const cs_real_t *q_c = f_tf->val + 3*c_id;
        const cs_real_t q_n = cs_math_3_dot_product(q_c, n);
        for (int i = 0; i < 3; i++)
          pimpv[i] = n[i] * phit / (cpp * romc) + (q_c[i] - q_n*n[i]);
      }
      else if (yplus >= ypth) {
        for (int i = 0; i < 3; i++)
          pimpv[i] = n[i] * phit / (cpp * romc);
      }
      else {
        for (int isou = 0; isou < 3; isou++)
          pimpv[isou] = 0.0;
      }

      /* Turbulent flux */
      cs_boundary_conditions_set_dirichlet_vector_aniso
        (coefa_tf[f_id], cofaf_tf[f_id],
         coefb_tf[f_id], cofbf_tf[f_id],
         pimpv, hintt, rinfiv);

      /* Boundary conditions used in the temperature equation */
      for (int isou = 0; isou < 3; isou++) {
        cofar_tf[f_id][isou] = 0.;
        for (int jsou = 0; jsou < 3; jsou++)
          cofbr_tf[f_id][isou][jsou] = 0.;
      }

    }

    /* EB-GGDH/AFM/DFM alpha boundary conditions */

    if (f_al != nullptr && icodcl_vel[f_id] == CS_BC_WALL_MODELLED) {

      cs_real_t *coefa_al = f_al->bc_coeffs->a;
      cs_real_t *coefb_al = f_al->bc_coeffs->b;
      cs_real_t *cofaf_al = f_al->bc_coeffs->af;
      cs_real_t *cofbf_al = f_al->bc_coeffs->bf;

      /* Dirichlet Boundary Condition
         ---------------------------- */

      const cs_real_t pimp_al = 0.;
      const cs_real_t hint_al = 1.0 / distbf;

      cs_boundary_conditions_set_dirichlet_scalar(coefa_al[f_id],
                                                  cofaf_al[f_id],
                                                  coefb_al[f_id],
                                                  cofbf_al[f_id],
                                                  pimp_al,
                                                  hint_al,
                                                  cs_math_infinite_r);
    }

    /* Save the values of T^star and T^+ for post-processing */

    if (b_f_id >= 0 || f_sc == f_th) {
      cs_real_t phit = 0.0;

      /* Wall function */
      if (  (   (   icodcl_vel[f_id] == CS_BC_WALL_MODELLED
                 && ( icodcl_sc[f_id] == CS_BC_WALL_MODELLED
                   || icodcl_sc[f_id] == CS_BC_ROUGH_WALL_MODELLED))
             || icodcl_sc[f_id] == CS_BC_IMPOSED_EXCHANGE_COEF)
         || ( icodcl_vel[f_id] == CS_BC_ROUGH_WALL_MODELLED
           && icodcl_sc[f_id] == CS_BC_ROUGH_WALL_MODELLED)) {
        //FIXME this should always be the good formula.
        phit = cofaf_sc[f_id] + cofbf_sc[f_id] * var_ip[f_id];
      }
      else if (icodcl_sc[f_id] == CS_BC_DIRICHLET
            && icodcl_vel[f_id] == CS_BC_WALL_MODELLED) {
        phit = heq * (var_ip[f_id] - pimp);
      }
      /* Imposed flux with wall function for post-processing */
      else if (icodcl_sc[f_id] == CS_BC_NEUMANN)
        phit = rcodcl3_sc[f_id]; /* = 0 if current face is coupled */
      else
        phit = 0.0;

      /* Note: past version was uet instead of uk for rough wall functions */
      const cs_real_t tet
        = phit / (romc * cpp *cs::max(uk, cs_math_epzero));

      if (b_f_id >= 0)
        bvar_s[f_id] -= tplus * tet;

      if (tplusp != nullptr)
        tplusp[f_id] = tplus;

      if (tstarp != nullptr)
        tstarp[f_id] = tet;

      if (f_sc == f_th) {
        *tetmax = cs::max(tet, *tetmax);
        *tetmin = cs::min(tet, *tetmin);
        *tplumx = cs::max(tplus, *tplumx);
        *tplumn = cs::min(tplus, *tplumn);
      }

    }

  } /* End loop on faces */

  /* Internal coupling: update with final rough or smooth
     exchange coefficients.

     FIXME: this was added in commit 19e46509 for rough walls.
     Is it needed for smooth walls ?
  */
  if (eqp_sc->icoupl > 0) {
    cs_ic_field_set_exchcoeff(f_sc, h_int_tot);
  }

  CS_FREE(hint);
  CS_FREE(yptp);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute boundary coefficients for smooth walls for vector.
 *
 * \param[in]     f_v           vector field
 * \param[in]     byplus        dimensionless distance to the wall
 * \param[in]     bdplus        dimensionless shift to the wall
 *                              for scalable wall functions
 * \param[in]     buk           dimensionless velocity
 */
/*----------------------------------------------------------------------------*/

static void
_cs_boundary_conditions_set_coeffs_turb_vector(cs_field_t  *f_v,
                                               cs_real_t    byplus[],
                                               cs_real_t    bdplus[],
                                               cs_real_t    buk[])
{
  CS_PROFILE_FUNC_RANGE();

  const cs_mesh_t *mesh = cs_glob_mesh;
  const cs_mesh_quantities_t *fvq = cs_glob_mesh_quantities;
  const cs_fluid_properties_t *fluid_props = cs_glob_fluid_properties;
  const cs_turb_model_type_t   model =
    static_cast<cs_turb_model_type_t>(cs_glob_turb_model->model);

  const cs_lnum_t n_b_faces = mesh->n_b_faces;
  const cs_lnum_t *b_face_cells = mesh->b_face_cells;
  const cs_real_t *b_dist = fvq->b_dist;
  const cs_nreal_3_t *b_face_u_normal = fvq->b_face_u_normal;

  const int kscacp  = cs_field_key_id("is_temperature");
  const int ksigmas = cs_field_key_id("turbulent_schmidt");
  const int kturt   = cs_field_key_id("turbulent_flux_model");
  const int kivisl  = cs_field_key_id("diffusivity_id");

  const cs_real_t cp0 = fluid_props->cp0;
  const int icp = fluid_props->icp;
  const cs_real_t rair = fluid_props->r_pg_cnst;

  const cs_real_t *viscl = CS_F_(mu)->val;
  const cs_real_t *visct = CS_F_(mu_t)->val;

  const int ifcvsl = f_v->get_key_int(kivisl);

  const cs_real_t *viscls = nullptr;
  if (ifcvsl >= 0)
    viscls = cs_field_by_id(ifcvsl)->val;

  cs_equation_param_t *eqp_v = cs_field_get_equation_param(f_v);
  cs_real_3_t  *coefa_v = (cs_real_3_t  *)f_v->bc_coeffs->a;
  cs_real_33_t *coefb_v = (cs_real_33_t *)f_v->bc_coeffs->b;
  cs_real_3_t  *cofaf_v = (cs_real_3_t  *)f_v->bc_coeffs->af;
  cs_real_33_t *cofbf_v = (cs_real_33_t *)f_v->bc_coeffs->bf;

  const cs_real_t *crom = CS_F_(rho)->val;

  const cs_real_t *cpro_cp = nullptr;
  if (icp >= 0)
    cpro_cp = CS_F_(cp)->val;

  /* Does the vector behave as a temperature ? */
  const int iscacp = f_v->get_key_int(kscacp);

  /* Retrieve turbulent Schmidt value for current vector */
  const cs_real_t turb_schmidt = f_v->get_key_double(ksigmas);

  /* Reference diffusivity */
  const int kvisl0 = cs_field_key_id("diffusivity_ref");
  cs_real_t visls_0 = f_v->get_key_double(kvisl0);

  /* Get the turbulent flux model for the vector */
  const int turb_flux_model = f_v->get_key_int(kturt);
  const int turb_flux_model_type = turb_flux_model / 10;

  cs_real_t *bpro_rough_t = nullptr;

  cs_field_t *f_rough = cs_field_by_name_try("boundary_roughness");
  cs_field_t *f_rough_t = cs_field_by_name_try("boundary_thermal_roughness");

  if (f_rough != nullptr)
    /* same thermal roughness if not specified */
    bpro_rough_t = f_rough->val;

  if (f_rough_t != nullptr)
    bpro_rough_t = f_rough_t->val;

  cs_real_t *h_int_tot = f_v->bc_coeffs->h_int_tot;

  cs_real_t *hint;
  CS_MALLOC(hint, n_b_faces, cs_real_t);

  const int *icodcl_vel = CS_F_(vel)->bc_coeffs->icodcl;
  const int *icodcl_v = f_v->bc_coeffs->icodcl;
  const cs_real_t *rcodcl1_v = f_v->bc_coeffs->rcodcl1;
  const cs_real_t *rcodcl2_v = f_v->bc_coeffs->rcodcl2;

  cs_real_t yptp = 0.0, ypth = 0.0;;

  /* Loop on boundary faces */
  for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {

    /* Test on the presence of a smooth wall condition (start) */
    if (icodcl_vel[f_id] != CS_BC_WALL_MODELLED)
      continue;

    /* Geometric quantities */
    const cs_lnum_t c_id = b_face_cells[f_id];
    const cs_real_t distbf = b_dist[f_id];

    const cs_real_t yplus = byplus[f_id];
    const cs_real_t dplus = bdplus[f_id];
    const cs_real_t uk = buk[f_id];

    /* Physical quantities */
    const cs_real_t visclc = viscl[c_id];
    const cs_real_t visctc = visct[c_id];
    const cs_real_t romc = crom[c_id];
    const cs_real_t xnuii = visclc / romc;

    cs_real_t cpp = 1.;
    if (iscacp == 1)
      cpp = (icp >= 0) ? cpro_cp[c_id] : cp0;
    else if (iscacp == 2)
      cpp = (icp >= 0) ? cpro_cp[c_id] - rair : cp0 - rair;

    const cs_real_t rkl = (ifcvsl < 0) ? visls_0 : viscls[c_id];
    cs_real_t prdtl = (rkl > DBL_MIN) ? cpp * visclc / rkl : cpp * visclc;

    /* Scalar diffusivity */
    if (eqp_v->idften & CS_ISOTROPIC_DIFFUSION)
      hint[f_id] = (rkl + eqp_v->idifft * cpp * visctc / turb_schmidt) / distbf;
    else {
      /* TODO if (vcopt%idften == 6) */
      bft_error(__FILE__, __LINE__, 0,
                "%s: case with anisotropic diffusion not handled.",
                __func__);
    }

    cs_real_t hflui = 0.0;

    /* Wall function and Dirichlet or Neumann on the scalar */
    if (model != CS_TURB_NONE && (icodcl_v[f_id] == CS_BC_WALL_MODELLED
                               || icodcl_v[f_id] == CS_BC_NEUMANN)) {

      const cs_real_t rough_t = (f_rough != nullptr) ? bpro_rough_t[f_id] : 0;

      /* FIXME use Re* = rough_t * uk / nu ? * PrT ? */
      cs_wall_functions_scalar(cs_glob_wall_functions->iwalfs,
                               xnuii,
                               prdtl,
                               turb_schmidt,
                               rough_t,
                               uk,
                               yplus,
                               dplus,
                               &hflui,
                               &ypth);

      /* Compute (y+-d+)/T+ *PrT */
      yptp = hflui / prdtl;

      /* Compute lambda/y * (y+-d+)/T+ */
      hflui = rkl/distbf *hflui;

    }
    /* User exchange coefficient */
    else if (icodcl_v[f_id] == CS_BC_IMPOSED_EXCHANGE_COEF)
      hflui = h_int_tot[f_id];

    else {
      /* y+/T+ *PrT */
      yptp = 1.0 / prdtl;
      hflui = hint[f_id];
    }

    h_int_tot[f_id] = hflui;

  } /* End loop on boundary faces */

  /* internal coupling */
  if (eqp_v->icoupl > 0)
    /* Update exchange coef. in coupling entity of current scalar */
    cs_ic_field_set_exchcoeff(f_v, h_int_tot);

  /* Loop on boundary faces */
  for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {

    /* Test on the presence of a smooth wall condition (start) */
    if (icodcl_vel[f_id] != CS_BC_WALL_MODELLED)
      continue;

    const cs_real_t yplus = byplus[f_id];
    const cs_real_t dplus = bdplus[f_id];

    /* Geometric quantities */
    const cs_lnum_t c_id = b_face_cells[f_id];
    const cs_nreal_t *n = b_face_u_normal[f_id];

    /* Physical quantities */
    const cs_real_t visclc = viscl[c_id];
    const cs_real_t visctc = visct[c_id];
    // FIXME this works only because rcodcl2_v is not interleaved!
    const cs_real_t hext = rcodcl2_v[f_id];
    const cs_real_t hflui = h_int_tot[f_id];

    /* Local framework
       --------------- */

    /* Handle Dirichlet vector values */

    cs_real_t rcodcxyz[3] = {rcodcl1_v[n_b_faces*0 + f_id],
                             rcodcl1_v[n_b_faces*1 + f_id],
                             rcodcl1_v[n_b_faces*2 + f_id]};

    /* Keep tangential part */

    cs_real_t rcodcn = cs_math_3_dot_product(rcodcxyz, n);
    rcodcxyz[0] = rcodcxyz[0] - rcodcn * n[0];
    rcodcxyz[1] = rcodcxyz[1] - rcodcn * n[1];
    rcodcxyz[2] = rcodcxyz[2] - rcodcn * n[2];

    rcodcn = cs_math_3_dot_product(rcodcxyz, n);

    cs_real_t heq = 0.0;
    if (cs::abs(hext) > 0.5*cs_math_infinite_r
        || icodcl_v[f_id] == CS_BC_IMPOSED_EXCHANGE_COEF)
      heq = hflui;
    else
      heq = hflui * hext / (hflui + hext);

    /* Dirichlet Boundary condition with a wall function correction
       with or without an additional exchange coefficient hext */

    cs_real_t cofimp = 0.0;
    if (   icodcl_v[f_id] == CS_BC_WALL_MODELLED
        || icodcl_v[f_id] == CS_BC_IMPOSED_EXCHANGE_COEF) {
      /* DFM: the gradient BCs are so that the production term
         of u'T' is correcty computed */

      if (turb_flux_model_type >= 1) {
        /* In the log layer */
        if (yplus >= ypth && model != CS_TURB_NONE) {
          const cs_real_t xmutlm = cs_turb_xkappa * visclc * (yplus + dplus);
          const cs_real_t rcprod
            = cs::min(cs_turb_xkappa,
                        cs::max(1.0, sqrt(xmutlm/visctc))
                      / (yplus+dplus));

          cofimp =   1.0 - yptp * turb_schmidt / cs_turb_xkappa
                   * (2.0 * rcprod - 1.0 / (2.0 * yplus + dplus));
        }
        /* In the viscous sub-layer */
        else
          cofimp = 0.0;
      }
      else
        cofimp = 1.0 - heq / hint[f_id];

      /* To be coherent with a wall function, clip it to 0 */
      cofimp = cs::max(cofimp, 0.0);

      /* Coupled solving of the velocity components */

      /* Gradient boundary conditions
         ---------------------------- */

      coefa_v[f_id][0] =   (1.0 - cofimp) * (rcodcxyz[0] - rcodcn*n[0])
                         + rcodcn*n[0];

      coefa_v[f_id][1] =   (1.0 - cofimp) * (rcodcxyz[1] - rcodcn*n[1])
                         + rcodcn*n[1];

      coefa_v[f_id][2] =   (1.0 - cofimp) * (rcodcxyz[2] - rcodcn*n[2])
                         + rcodcn*n[2];

      /* Projection in order to have the vector parallel to the wall
         B = cofimp * ( IDENTITY - n x n ) */

      coefb_v[f_id][0][0] =   cofimp * (1.0 - n[0] * n[0]);
      coefb_v[f_id][1][1] =   cofimp * (1.0 - n[1] * n[1]);
      coefb_v[f_id][2][2] =   cofimp * (1.0 - n[2] * n[2]);
      coefb_v[f_id][0][1] = - cofimp * n[0] * n[1];
      coefb_v[f_id][0][2] = - cofimp * n[0] * n[2];
      coefb_v[f_id][1][2] = - cofimp * n[1] * n[2];
      coefb_v[f_id][1][0] =   coefb_v[f_id][0][1];
      coefb_v[f_id][2][1] =   coefb_v[f_id][1][2];
      coefb_v[f_id][2][0] =   coefb_v[f_id][0][2];

      /* Flux boundary conditions
         ------------------------ */

      cofaf_v[f_id][0] = - heq * (rcodcxyz[0] - rcodcn * n[0])
                         - hint[f_id] * rcodcn * n[0];

      cofaf_v[f_id][1] = - heq * (rcodcxyz[1] - rcodcn * n[1])
                         - hint[f_id] * rcodcn * n[1];

      cofaf_v[f_id][2] = - heq * (rcodcxyz[2] - rcodcn * n[2])
                         - hint[f_id] * rcodcn * n[2];

      /* Projection
         B = heq*( IDENTITY - n x n ) */

      cofbf_v[f_id][0][0] =   heq*(1.-n[0]*n[0])
                            + hint[f_id]*n[0]*n[0];

      cofbf_v[f_id][1][1] =   heq*(1.-n[1]*n[1])
                            + hint[f_id]*n[1]*n[1];

      cofbf_v[f_id][2][2] =   heq*(1.-n[2]*n[2])
                            + hint[f_id]*n[2]*n[2];

      cofbf_v[f_id][0][1] = (hint[f_id] - heq) * n[0] * n[1];
      cofbf_v[f_id][0][2] = (hint[f_id] - heq) * n[0] * n[2];
      cofbf_v[f_id][1][0] = (hint[f_id] - heq) * n[1] * n[0];
      cofbf_v[f_id][1][2] = (hint[f_id] - heq) * n[1] * n[2];
      cofbf_v[f_id][2][0] = (hint[f_id] - heq) * n[2] * n[0];
      cofbf_v[f_id][2][1] = (hint[f_id] - heq) * n[2] * n[1];

      /* TODO: postprocessing at the boundary */

    } /* End if icodcl 5 or 15 */

  } /* End loop on boudary faces */

  CS_FREE(hint);
}

/*============================================================================
 * Public function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Boundary conditions for smooth walls (icodcl = CS_BC_WALL_MODELLED).
 *
 * The wall functions may change the value of the diffusive flux.

 * The values at a boundary face \f$ \fib \f$ stored in the face center
 * \f$ \centf \f$ of the variable \f$ P \f$ and its diffusive flux \f$ Q \f$
 * are written as:
 * \f[
 * P_{\face} = A_P^g + B_P^g P_{\centi}
 * \f]
 * and
 * \f[
 * Q_{\face} = A_P^f + B_P^f P_{\centi}
 * \f]
 * where \f$ P_\centi \f$ is the value of the variable \f$ P \f$ at the
 * neighboring cell.

 * Warning:

 * - For a vector field such as the velocity \f$ \vect{u} \f$ the boundary
 *   conditions may read:
 *   \f[
 *   \vect{u}_{\face} = \vect{A}_u^g + \tens{B}_u^g \vect{u}_{\centi}
 *   \f]
 *   and
 *   \f[
 *   \vect{Q}_{\face} = \vect{A}_u^f + \tens{B}_u^f \vect{u}_{\centi}
 *   \f]
 *   where \f$ \tens{B}_u^g \f$ and \f$ \tens{B}_u^f \f$ are 3x3 tensor matrix
 *   which coupled velocity components next to a boundary.

 * Please refer to the
 * <a href="../../theory.pdf#wallboundary"><b>wall boundary conditions</b></a>
 * section of the theory guide for more informations, as well as the
 * <a href="../../theory.pdf#clptur"><b>clptur</b></a> section.

 * \param[in]     isvhb         id of field whose exchange coeffient should be
 *                               saved at the walls, or -1.
 * \param[in]     velipb        value of the velocity at \f$ \centip \f$
 *                              of boundary cells
 * \param[in]     rijipb        value of \f$ R_{ij} \f$ at \f$ \centip \f$
 *                              of boundary cells
 * \param[out]    visvdr        dynamic viscosity after V. Driest damping in
 *                              boundary cells
 * \param[out]    hbord         exchange coefficient at boundary
 * \param[in]     theipb        value of thermal scalar at \f$ \centip \f$
 *                              of boundary cells
 */
/*----------------------------------------------------------------------------*/

void
cs_boundary_conditions_set_coeffs_turb(int        isvhb,
                                       cs_real_t  velipb[][3],
                                       cs_real_t  rijipb[][6],
                                       cs_real_t  visvdr[],
                                       cs_real_t  hbord[],
                                       cs_real_t  theipb[])
{
  CS_PROFILE_FUNC_RANGE();

  const cs_mesh_t *m = cs_glob_mesh;
  const cs_mesh_quantities_t *fvq = cs_glob_mesh_quantities;
  const cs_fluid_properties_t *fluid_props = cs_glob_fluid_properties;

  const cs_lnum_t n_b_faces = m->n_b_faces;
  const cs_lnum_t *b_face_cells = m->b_face_cells;
  const cs_real_t *b_dist = fvq->b_dist;
  const cs_nreal_3_t *b_face_u_normal = fvq->b_face_u_normal;
  const cs_real_3_t *b_face_cog = fvq->b_face_cog;
  const cs_real_3_t *cell_cen = fvq->cell_cen;

  const cs_real_t *gxyz = cs_get_glob_physical_constants()->gravity;
  const cs_field_t *f_th = cs_thermal_model_field();

  const cs_real_t cp0 = fluid_props->cp0;
  const int icp = fluid_props->icp;

  const int keysca  = cs_field_key_id("scalar_id");
  const int kscavr = cs_field_key_id("first_moment_id");
  const int ksigmas = cs_field_key_id("turbulent_schmidt");

  const cs_real_t *rcodcl1_th = nullptr;
  const cs_real_t *rcodcl3_th = nullptr;
  const int *icodcl_th = nullptr;
  cs_real_t turb_prandtl = 1.;
  if (f_th != nullptr) {
    turb_prandtl = f_th->get_key_double(ksigmas);
    icodcl_th = f_th->bc_coeffs->icodcl;
    rcodcl1_th = f_th->bc_coeffs->rcodcl1;
    rcodcl3_th = f_th->bc_coeffs->rcodcl3;
  }
  /* Type of wall functions for scalar */
  const cs_wall_f_s_type_t iwalfs = cs_glob_wall_functions->iwalfs;

  const cs_real_t xkappa = cs_turb_xkappa;

  const cs_turb_model_t *turb_model = cs_get_glob_turb_model();
  const cs_turb_model_type_t model =
    static_cast<cs_turb_model_type_t>(cs_glob_turb_model->model);
  const int n_fields = cs_field_n_fields();

  const cs_lnum_t nt_cur = cs_glob_time_step->nt_cur;
  const cs_lnum_t nt_max = cs_glob_time_step->nt_max;

  cs_gnum_t n_iwf_faces = cs_wall_functions_iwf_n_faces();
  cs_parall_counter(&n_iwf_faces, 1);
  const bool iwf_configured = n_iwf_faces > 0;

  /* Initializations
     =============== */

  /* Initialize variables to avoid compiler warnings */

  cs_real_t cofimp = 0;
  cs_real_t ek = 0.;
  cs_real_t rnnb = 0;

  cs_real_t uet = 1;
  cs_real_t utau = 1;

  /* Constants */
  const cs_real_t sqrcmu = sqrt(cs_turb_cmu);

  /* Correction factors for stratification (used in atmospheric models) */
  cs_real_t cfnns = 1;
  cs_real_t cfnnk = 1;
  cs_real_t cfnne = 1;

  cs_field_t *rough = cs_field_by_name_try("boundary_roughness");
  cs_field_t *rough_t
    = cs_field_by_name_try("boundary_thermal_roughness");

  cs_real_t *bpro_rough = nullptr;
  cs_real_t *bpro_rough_t = nullptr;

  if (rough != nullptr) {
    bpro_rough = rough->val;
    bpro_rough_t = rough->val;
  }

  if (rough_t != nullptr)
    bpro_rough_t = rough_t->val;

  cs_field_t *boundary_ustar = cs_field_by_name_try("boundary_ustar");
  cs_field_t *boundary_uk = cs_field_by_name_try("boundary_uk");

  cs_real_t *bpro_ustar = nullptr, *buet = nullptr;

  /* Save wall friction velocity */

  if (boundary_ustar != nullptr) {
    bpro_ustar = boundary_ustar->val;
  }
  else {
    CS_MALLOC(buet, n_b_faces, cs_real_t);
    bpro_ustar = buet;
  }

  cs_real_t *bpro_uk = nullptr, *_buk = nullptr;

  if (boundary_uk != nullptr) {
    bpro_uk = boundary_uk->val;
  }
  else {
    CS_MALLOC(_buk, n_b_faces, cs_real_t);
    bpro_uk = _buk;
  }

  /* Godunov-type projection: turbulent part of the wall shear stress,
     imposed through the projection rather than the viscous flux */
  cs_field_t *f_proj_shear = cs_field_by_name_try("algo:proj_b_wall_shear");
  cs_real_3_t *proj_shear = (f_proj_shear != nullptr) ?
    (cs_real_3_t *)f_proj_shear->val : nullptr;

  /* Pointers to y+ if saved */
  cs_field_t *f_yplus = cs_field_by_name_try("yplus");
  cs_real_t *yplbr = nullptr;
  if (f_yplus != nullptr)
    yplbr = f_yplus->val;

  const bool is_k_eps = cs_turb_model_is_k_epsilon(model);
  const bool is_v2f = cs_turb_model_is_v2f(model);
  const int order = cs_glob_turb_model->order;
  const int type = cs_glob_turb_model->type;
  const int idirsm = cs_glob_turb_rans_model->idirsm;

  cs_field_t *f_a_t_visc = nullptr;
  cs_real_6_t *visten = nullptr;

  if (order == CS_TURB_SECOND_ORDER && idirsm == 1) {
    f_a_t_visc = cs_field_by_name("anisotropic_turbulent_viscosity");
    visten = (cs_real_6_t *)f_a_t_visc->val;
  }

  /* Diffusion limiter for rough wall */

  cs_real_t *df_limiter_eps = nullptr;
  cs_real_t *df_limiter_k = nullptr;
  cs_real_t *df_limiter_rij = nullptr;

  /* Gradient and flux boundary conditions */
  cs_field_t *vel = CS_F_(vel);
  cs_real_3_t  *coefa_vel = (cs_real_3_t  *)vel->bc_coeffs->a;
  cs_real_33_t *coefb_vel = (cs_real_33_t *)vel->bc_coeffs->b;
  cs_real_3_t  *cofaf_vel = (cs_real_3_t  *)vel->bc_coeffs->af;
  cs_real_33_t *cofbf_vel = (cs_real_33_t *)vel->bc_coeffs->bf;

  /* Lagrangian time scale */
  cs_field_t *f_tlag = cs_field_by_name_try("lagr_time");

  /* Physical quantities */

  const cs_real_t *crom = CS_F_(rho)->val;
  const cs_real_t *viscl = CS_F_(mu)->val;
  cs_real_t *visct = CS_F_(mu_t)->val;

  const cs_real_t *cpro_cp = nullptr;
  if (icp >= 0)
    cpro_cp = CS_F_(cp)->val;

  cs_field_t *f_k = nullptr, *f_eps = nullptr, *f_rij = nullptr;
  cs_field_t *f_alpha = nullptr, *f_phi = nullptr, *f_f_bar = nullptr;
  cs_field_t *f_omg = nullptr, *f_nusa = nullptr;
  cs_equation_param_t *eqp_k = nullptr;
  cs_equation_param_t *eqp_rij = nullptr, *eqp_eps = nullptr, *eqp_nusa = nullptr;

  /* Turbulence variables */

  if (is_k_eps || is_v2f) {
    f_eps = CS_F_(eps);
    f_k = CS_F_(k);
    if (f_k->type & CS_FIELD_VARIABLE)
      eqp_k = cs_field_get_equation_param(f_k);
    if (model == CS_TURB_V2F_PHI) {
      f_phi = CS_F_(phi);
      f_f_bar = CS_F_(f_bar);
    }
    else if (model == CS_TURB_V2F_BL_V2K) {
      f_phi = CS_F_(phi);
      f_alpha = CS_F_(alp_bl);
    }
    if (f_eps->type & CS_FIELD_VARIABLE)
      eqp_eps = cs_field_get_equation_param(f_eps);
  }
  else if (order == CS_TURB_SECOND_ORDER) {
    if (model == CS_TURB_RIJ_OMEGA) {
      f_omg = CS_F_(omg);
      f_k = nullptr;
    }
    else {
      f_eps = CS_F_(eps);
      if (f_eps->type & CS_FIELD_VARIABLE)
        eqp_eps = cs_field_get_equation_param(f_eps);
    }
    f_rij = CS_F_(rij);
    if (model == CS_TURB_RIJ_EPSILON_EBRSM)
      f_alpha = CS_F_(alp_bl);
    eqp_rij = cs_field_get_equation_param(f_rij);
  }
  else if (model == CS_TURB_K_OMEGA) {
    f_k = CS_F_(k);
    f_omg = CS_F_(omg);
    eqp_k = cs_field_get_equation_param(f_k);
  }
  else if (model == CS_TURB_SPALART_ALLMARAS) {
    f_nusa = CS_F_(nusa);
    eqp_nusa = cs_field_get_equation_param(f_nusa);
  }

  const cs_real_t sigmak = (f_k != nullptr) ?
    f_k->get_key_double(ksigmas) : 0;
  cs_real_t sigmae = 0.;
  if (f_eps != nullptr)
    if(f_eps->type & CS_FIELD_VARIABLE)
      sigmae = f_eps->get_key_double(ksigmas);
  if (f_eps != nullptr) {
    if (eqp_eps != nullptr) {
      int df_limiter_id = eqp_eps->diffusion_limiter_id;
      if (df_limiter_id > -1)
        df_limiter_eps = cs_field_by_id(df_limiter_id)->val;
    }
  }

  cs_real_t *cvar_k = (f_k != nullptr) ? f_k->val : nullptr;
  if (f_k != nullptr) {
    if (    (f_k->type & CS_FIELD_VARIABLE)
        && !(f_k->type & CS_FIELD_CDO)) {
      int df_limiter_id = eqp_k->diffusion_limiter_id;
      if (df_limiter_id > -1)
        df_limiter_k = cs_field_by_id(df_limiter_id)->val;
    }
  }

  cs_real_6_t *cvar_rij = (f_rij != nullptr) ? (cs_real_6_t *)f_rij->val : nullptr;

  if (f_rij != nullptr) {
    if (    (f_rij->type & CS_FIELD_VARIABLE)
        && !(f_rij->type & CS_FIELD_CDO)) {
      int df_limiter_id = eqp_rij->diffusion_limiter_id;
      if (df_limiter_id > -1)
        df_limiter_rij = cs_field_by_id(df_limiter_id)->val;
    }
  }

  /* min. and max. of wall friction velocity */
  cs_real_t uetmax = -cs_math_big_r;
  cs_real_t uetmin =  cs_math_big_r;
  cs_real_t ukmax  = -cs_math_big_r;
  cs_real_t ukmin  =  cs_math_big_r;

  /* min. and max. of y+ */
  cs_real_t yplumx = -cs_math_big_r;
  cs_real_t yplumn =  cs_math_big_r;

  /* min. and max. of wall friction of the thermal scalar */
  cs_real_t tetmax = -cs_math_big_r;
  cs_real_t tetmin =  cs_math_big_r;

  /* min. and max. of inverse of MO length */
  cs_real_t dlmomax = -cs_math_big_r;
  cs_real_t dlmomin =  cs_math_big_r;

  /* min. and max. of T+ */
  cs_real_t tplumx = -cs_math_big_r;
  cs_real_t tplumn =  cs_math_big_r;

  /* Counters (turbulent, laminar, reversal, scale correction) */
  cs_gnum_t nlogla = 0;
  cs_gnum_t nsubla = 0;
  cs_lnum_t iuiptn = 0;

  cs_real_t alpha_rnn;
  if (   model == CS_TURB_RIJ_EPSILON_LRR
      && cs::abs(cs_turb_crij2) <= cs_math_epzero
      && cs_turb_crij1 > 1.0) {
    /* Alpha constant for a realisable BC for R12 with the Rotta model */
    alpha_rnn = 1.0 / sqrt(cs_turb_crij_c0 + 2.0);
  }
  else if (model == CS_TURB_RIJ_EPSILON_BFH) {
    const cs_real_t beta2_ref = 0.137491; /* Reference BFH value near wall */
    alpha_rnn = sqrt( cs_turb_crij_c0*(1.- 2.*beta2_ref)
                    / ( (cs_turb_crij_c0 + 2.0 * (1. - beta2_ref))
                      * (cs_turb_crij_c0 - 2.0 * beta2_ref)
                      ));
  }
  else {
    /* FIXME should be derive from the algebraic model */
    /* Alpha constant for a realisable BC for R12 with the SSG model */
    alpha_rnn = 0.47;
  }

  /* See the different model */
  const cs_real_t cl = 1.0 / (0.5 + 0.75 * cs_turb_crij_c0);

  const cs_turbomachinery_model_t turbomachinery_model
    = cs_turbomachinery_get_model();

  if (iwf_configured)
    cs_wall_functions_iwf_compute(rcodcl1_th);

  /* Pointers to specific fields */
  cs_real_t *byplus = nullptr, *bdplus = nullptr, *bdlmo = nullptr;
  CS_MALLOC(byplus, n_b_faces, cs_real_t);
  CS_MALLOC(bdplus, n_b_faces, cs_real_t);
  CS_MALLOC(bdlmo, n_b_faces, cs_real_t);

  /* Correction for atmospheric wall functions */

  cs_field_t *non_neutral_scalar_correction
    = cs_field_by_name_try("non_neutral_scalar_correction");
  cs_real_t *bcfnns = nullptr, *bcfnns_loc = nullptr;

  if (non_neutral_scalar_correction != nullptr) {
    bcfnns = non_neutral_scalar_correction->val;
  }
  else {
    CS_MALLOC(bcfnns_loc, n_b_faces, cs_real_t);
    bcfnns = bcfnns_loc;
  }

  cs_real_t *cvar_t = nullptr;
  cs_real_t *cvar_totwt = nullptr;
  cs_real_t *cpro_liqwt = nullptr;
  cs_real_t *cpro_beta = nullptr;
  cs_field_t *f_beta = cs_field_by_name_try("thermal_expansion");

  if (f_beta != nullptr)
    cpro_beta = f_beta->val;

  if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] >= 1) {
    cvar_t = f_th->val;

    if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] == 2) {
      cvar_totwt = CS_F_(ym_w)->val;
      cpro_liqwt = cs_field_by_name("liquid_water")->val;
    }

  }

  const int *icodcl_vel = vel->bc_coeffs->icodcl;
  cs_real_t *rcodcl1_vel = vel->bc_coeffs->rcodcl1;
  cs_real_t *h_int_tot = vel->bc_coeffs->h_int_tot;
  cs_equation_param_t *eqp_vel = cs_field_get_equation_param(vel);

  cs_real_t *coftur = nullptr, *hfltur = nullptr;
  if (cs_turbomachinery_get_model() == CS_TURBOMACHINERY_TRANSIENT) {
    cs_turbomachinery_get_wall_bc_coeffs(&coftur, &hfltur);
  }

  /* Loop on boundary faces
     ----------------------*/

  for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {

    /* Test on the presence of a smooth/rough wall condition (start) */
    if (icodcl_vel[f_id] != CS_BC_WALL_MODELLED
     && icodcl_vel[f_id] != CS_BC_ROUGH_WALL_MODELLED)
      continue;

    const cs_lnum_t c_id = b_face_cells[f_id];

    /* Physical properties */
    const cs_real_t visclc = viscl[c_id];
    cs_real_t visctc = visct[c_id];
    const cs_real_t romc = crom[c_id];

    /* Geometric quantities */
    const cs_real_t distbf = b_dist[f_id];
    const cs_nreal_t *n = b_face_u_normal[f_id];
    const cs_real_t distfi = b_dist[f_id];

    /* Local reference frame
       --------------------- */

    /* Handle displacement velocity */

    cs_real_t rcodcxyz[3] = {rcodcl1_vel[n_b_faces*0 + f_id],
                             rcodcl1_vel[n_b_faces*1 + f_id],
                             rcodcl1_vel[n_b_faces*2 + f_id]};

    /* If we are not using ALE, force the displacement velocity for the face
       to be tangential (and update rcodcl for possible use)
       In frozen rotor (iturbo = 1), the velocity is neither tangential to the
       wall (absolute velocity solved in a relative frame of reference) */

    if (   cs_glob_ale == CS_ALE_NONE
        && turbomachinery_model == CS_TURBOMACHINERY_NONE) {

      const cs_real_t rcodcn = cs_math_3_dot_product(rcodcxyz, n);
      rcodcxyz[0] = rcodcxyz[0] - rcodcn * n[0];
      rcodcxyz[1] = rcodcxyz[1] - rcodcn * n[1];
      rcodcxyz[2] = rcodcxyz[2] - rcodcn * n[2];

      rcodcl1_vel[n_b_faces*0 + f_id] = rcodcxyz[0];
      rcodcl1_vel[n_b_faces*1 + f_id] = rcodcxyz[1];
      rcodcl1_vel[n_b_faces*2 + f_id] = rcodcxyz[2];

    }

    /* Relative tangential velocity */
    const cs_real_t upxyz[3] = {velipb[f_id][0] - rcodcxyz[0],
                                velipb[f_id][1] - rcodcxyz[1],
                                velipb[f_id][2] - rcodcxyz[2]};

    const cs_real_t usn = cs_math_3_dot_product(upxyz, n);

    cs_real_t txyz[3] = {upxyz[0] - usn*n[0],
                         upxyz[1] - usn*n[1],
                         upxyz[2] - usn*n[2]};

    /* Unit tangent (if the velocity is zero, Tx, Ty, Tz is not
       used (we cancel the velocity),
       so we assign any value (zero for example) */
    utau = cs_math_3_norm(txyz);
    cs_math_3_normalize(txyz, txyz);

    /* Complete if necessary for Rij-Epsilon */

    cs_real_t eloglo[3][3], alpha[6][6];

    if (order == CS_TURB_SECOND_ORDER) {

      /* --> T2 = RN X T (where X is the cross product) */

      const cs_real_t t2xyz[3] = {n[1]*txyz[2] - n[2]*txyz[1],
                                  n[2]*txyz[0] - n[0]*txyz[2],
                                  n[0]*txyz[1] - n[1]*txyz[0]};

      /* Orthogonal matrix for change of reference frame ELOGLOij
         (from local to global reference frame)

                  | TX    TY    TZ |
         ELOGLO = |-RNX  -RNY  -RNZ|
                  | T2X   T2Y   T2Z|

         Its transpose ELOGLOt is its inverse */

      eloglo[0][0] =  txyz[0];
      eloglo[1][0] = -n[0];
      eloglo[2][0] =  t2xyz[0];
      eloglo[0][1] =  txyz[1];
      eloglo[1][1] = -n[1];
      eloglo[2][1] =  t2xyz[1];
      eloglo[0][2] =  txyz[2];
      eloglo[1][2] = -n[2];
      eloglo[2][2] =  t2xyz[2];

      /* Compute Reynolds stress transformation matrix */

      int clsyme = 0;
      cs_turbulence_bc_rij_transform(clsyme, eloglo, alpha);

    }

    /* Friction velocities
       =================== */

    /* Compute Uet depending if we are in the log zone or not
       in 1 or 2 velocity scales
       and uk based on ek */

    if (cs::abs(utau) < cs_math_epzero)
      utau = cs_math_epzero;

    const cs_real_t xnuii  = visclc / romc;
    const cs_real_t xnuit  = visctc / romc;

    cs_real_t rttb = 0;
    if (   turb_model->order == CS_TURB_SECOND_ORDER
             && turb_model->type  == CS_TURB_RANS) {
      ek = 0.5 * (cvar_rij[c_id][0] + cvar_rij[c_id][1] + cvar_rij[c_id][2]);

      rnnb = cs_math_3_sym_33_3_dot_product(n, cvar_rij[c_id], n);
      rttb = cs_math_3_sym_33_3_dot_product(txyz, cvar_rij[c_id], txyz);
    }
    else if (cvar_k != nullptr) {
      ek = cvar_k[c_id];
      /* TODO: we could add 2*nu_T dv/dy to rnnb */
      rnnb = (2./3.) * ek;
    }

    const cs_real_t rough_d = (rough != nullptr) ? bpro_rough[f_id] : 0;
    const cs_real_t brough_t = (rough_t != nullptr) ? bpro_rough_t[f_id] : 0;

    // const cs_real_t brough_t = bpro_rough_t[f_id];
    int iuntur;
    cs_real_t uk, ypup, dplus, yplus;
    int icodcl_th_fid = 0;

    // Buoyant parameter: g beta
    // it will be multiplied by delta Theta v
    cs_real_t buoyant_param = 0.;
    cs_real_t delta_t = 0.;
    if (f_th != nullptr) {
      delta_t = theipb[f_id]-rcodcl1_th[f_id];
    }

    cs_real_t _beta = 0.;
    if (cpro_beta != nullptr)
      _beta = cpro_beta[c_id];
    buoyant_param = _beta * cs_math_3_dot_product(gxyz, n);
    cs_real_t flux = 0.;

    /* Atmospheric Louis wall functions for rough wall */
    if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] >= 1) {

      icodcl_th_fid = icodcl_th[f_id];

      cs_field_t *ym_water = cs_field_by_name_try("ym_water");
      cs_real_t *rcodcl1_ymw = (ym_water != nullptr) ?
        ym_water->bc_coeffs->rcodcl1 : nullptr;
      const cs_real_t temp = cvar_t[c_id];
      cs_real_t totwt = 0.;
      cs_real_t liqwt = 0.;

      if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] == 2) {
        totwt = cvar_totwt[c_id];
        liqwt = cpro_liqwt[c_id];
      }

      const cs_real_t tpot1 = rcodcl1_th[f_id];
      const cs_real_t tpot2 = temp;
      const cs_real_t rvsra = cs_glob_fluid_properties->rvsra;

      /* Compute virtual potential temperature at two levels */
      cs_real_t tpotv1, tpotv2;
      // beta (thermal expansion)
      if (ym_water != nullptr) {
        tpotv1 = tpot1 * (1.0 + (rvsra - 1.0) * rcodcl1_ymw[f_id]);
        /* Bouzerau PhD */
        tpotv2 = tpot2 * (1.0 + (rvsra - 1.0) * (totwt-liqwt));
      }
      else {
        tpotv1 = tpot1;
        tpotv2 = tpot2;
      }
      delta_t = (tpotv2 - tpotv1);

      buoyant_param = _beta * cs_math_3_dot_product(gxyz, n);

      /* NB: rib = 0 if thermal flux conditions are imposed and
       * tpot1 not defined */
      if (icodcl_th[f_id] == CS_BC_NEUMANN) {
        delta_t = 0.;

        const cs_real_t cpp = (icp >= 0) ? cpro_cp[c_id] : cp0;
        flux = rcodcl3_th[f_id] / romc / cpp;
      }
    }

    cs_real_t dlmo = 0;

    // Wall functions, smooth or rough

    cs_wall_f_type_t iwallf_loc = cs_glob_wall_functions->iwallf;
    if (fvq->has_disable_flag) {
      if (fvq->c_disable_flag[c_id])
        iwallf_loc = CS_WALL_F_DISABLED;
    }

    cs_wall_functions_velocity(iwallf_loc,
                               xnuii,
                               xnuit,
                               utau,
                               distbf,
                               rough_d,
                               rnnb,
                               ek,
                               brough_t,
                               buoyant_param,
                               delta_t,
                               turb_prandtl,
                               icodcl_th_fid,
                               flux,
                               f_th,
                               &iuntur,
                               &nsubla,
                               &nlogla,
                               &uet,
                               &uk,
                               &yplus,
                               &ypup,
                               &cofimp,
                               &dplus,
                               &cfnns,
                               &cfnnk,
                               &cfnne,
                               &dlmo);

    cs_wall_functions_iwf_result_t iwf_result = {};
    if (   iwf_configured
        && cs_wall_functions_iwf_get_result(f_id, &iwf_result)
        && iwf_result.active) {
      uet = iwf_result.u_tau;
      uk = iwf_result.u_tau;
      yplus = iwf_result.u_tau * distbf / xnuii;

      if (utau > cs_math_epzero) {
        ypup = yplus * iwf_result.u_tau / utau;
        cofimp = 1. + cs_math_pow2(iwf_result.u_tau) * distbf
                       / ((xnuii + xnuit) * utau);
      }
      else {
        ypup = 0.;
        cofimp = 0.;
      }
    }

    /* BFH with the Monin-Obukhov wall law in stable conditions: the wall
       conditions follow the algebraic equilibrium of the surface layer at
       the local flux Richardson number.
       - R_nt = - alpha sqrt(R_nn R_tt), alpha = |r_sz| / sqrt(r_z r_s);
       - eps = (1 - Ri_f) P with P = uk^2 uet phi_m / (kappa z), whose
         gradient at ydep gives the factor phi_m - zeta phi_m'. */
    cs_real_t alpha_rnn_f = alpha_rnn;
    cs_real_t eps_fac_bfh = -1.;  /* < 0: not used */
    if (   model == CS_TURB_RIJ_EPSILON_BFH
        && iwalfs == CS_WALL_F_S_MONIN_OBUKHOV
        && dlmo >= 0.) {
      const cs_real_t z_w = distbf + rough_d;
      const cs_real_t rif = z_w * dlmo / cs_mo_phim(z_w, dlmo);
      cs_real_t st_bfh[6];
      if (cs_turbulence_rij_bfh_equilibrium(rif, st_bfh)) {
        alpha_rnn_f = -st_bfh[4] / sqrt(st_bfh[1] * st_bfh[3]);
        const cs_real_t y_e = 0.5 * distbf + rough_d;
        const cs_real_t h = 1.e-3;
        const cs_real_t zeta_dphim
          = (  cs_mo_phim(y_e * (1. + h), dlmo)
             - cs_mo_phim(y_e * (1. - h), dlmo)) / (2. * h);
        eps_fac_bfh = cs_mo_phim(y_e, dlmo) - zeta_dphim;
      }
    }

    /* Rough Monin-Obukhov wall: the shear stress ratio of the face is that
       of the cell (zero gradient of R_nt in the constant-flux layer), so
       that the equilibrium state is not diffused through the wall
       (rij_wall_rnt_zero_grad) */
    {
      if (   cs_glob_turb_rans_model->rij_wall_rnt_zero_grad == 1
          && iwalfs == CS_WALL_F_S_MONIN_OBUKHOV
          && icodcl_vel[f_id] == CS_BC_ROUGH_WALL_MODELLED
          && turb_model->order == CS_TURB_SECOND_ORDER
          && rnnb*rttb > 0.) {
        const cs_real_t rnt
          = cs_math_3_sym_33_3_dot_product(n, cvar_rij[c_id], txyz);
        alpha_rnn_f = cs::abs(rnt) / sqrt(rnnb*rttb);
      }
    }

    /* Dimensionless velocity, recomputed and therefore may
       take stability into account */

    cs_real_t duplus = 0.0;

    if (utau > cs_math_epzero * uet)
      duplus = uet / utau;

    uetmax  = cs::max(uet, uetmax);
    uetmin  = cs::min(uet, uetmin);
    ukmax   = cs::max(uk, ukmax);
    ukmin   = cs::min(uk, ukmin);
    yplumx  = cs::max(yplus, yplumx);
    yplumn  = cs::min(yplus, yplumn);
    dlmomin = cs::min(dlmo, dlmomin);
    dlmomax = cs::max(dlmo, dlmomax);

    /* Save turbulent subgrid viscosity after van Driest damping in LES
       care is taken to not dampen it twice at boundary cells having more
       than one boundary face */
    if (type == CS_TURB_LES && cs_glob_turb_les_model->idries == 1) {
      if (visvdr[c_id] < -900.) {
        if (icodcl_vel[f_id] == CS_BC_WALL_MODELLED)
          visct[c_id] =   visct[c_id]
                        * cs_math_pow2(1.0 - exp(-yplus/cs_turb_cdries));

        visvdr[c_id] = visct[c_id];
        visctc = visct[c_id];
      }
    }

    /* Velocity boundary conditions
       ============================ */

    cs_real_t hflui = 0;
    /* Implicit the term (rho*uet*uk)
     * hflui is always mu/d * y+/U+
     * or
     * hflui = romc * uk / uplus;
     * */

    /* TODO merge with MO without this max */
    if ((model == CS_TURB_NONE || is_k_eps || type == CS_TURB_LES
      || model == CS_TURB_K_OMEGA
      || model == CS_TURB_RIJ_OMEGA
      || model == CS_TURB_MIXING_LENGTH
      || model == CS_TURB_RIJ_EPSILON_LRR
      || model == CS_TURB_RIJ_EPSILON_BFH
      || model == CS_TURB_RIJ_EPSILON_SSG
      || model == CS_TURB_SPALART_ALLMARAS)
     && (visctc > cs_math_epzero)
     && (iwalfs != CS_WALL_F_S_MONIN_OBUKHOV)
     && (icodcl_vel[f_id] == CS_BC_ROUGH_WALL_MODELLED)) {
      /* Note:
       * max (rho kappa uk y, mut)/ (kappa y)
       * = max (rho uk, mut / (kappa y))
       * */
      const cs_real_t rcflux = cs::max(romc * uk, visctc / (distbf * xkappa));
      hflui = rcflux * duplus;
    }
    else {
      hflui = romc * uk * duplus; // could be visclc / distbf * ypup;
    }

    /* Save fluid exchange coefficient */
    h_int_tot[f_id] = hflui;

    /* Godunov-type projection: the part of the wall shear stress carried
       by the Reynolds stresses at the wall (see the Rij conditions below)
       is imposed through the projection, the viscous flux keeps the
       rest */
    if (proj_shear != nullptr) {
      const bool rij_wall_f
        =    (   iuntur == 1
              && (   model == CS_TURB_RIJ_EPSILON_LRR
                  || model == CS_TURB_RIJ_EPSILON_SSG
                  || model == CS_TURB_RIJ_EPSILON_BFH
                  || model == CS_TURB_RIJ_OMEGA))
          || (   model == CS_TURB_RIJ_EPSILON_EBRSM
              && cs_glob_wall_functions->iwallf != CS_WALL_F_DISABLED
              && yplus > cs_math_epzero)
          || icodcl_vel[f_id] == CS_BC_ROUGH_WALL_MODELLED;
      const cs_real_t bld = (!rij_wall_f) ? 0.
        : (icodcl_vel[f_id] == CS_BC_WALL_MODELLED) ?
          visctc / (visclc + visctc) : 1.0;
      for (int i = 0; i < 3; i++)
        proj_shear[f_id][i] = bld * uet * uk * txyz[i];
      hflui *= (1. - bld);
    }

    const cs_real_t hintv = (order == CS_TURB_SECOND_ORDER) ?
                            visclc / distbf:
                            (visclc + visctc) / distbf;

    /* Gradient boundary conditions
       ---------------------------- */

    const cs_real_t rcodcn = cs_math_3_dot_product(rcodcxyz, n);

    coefa_vel[f_id][0] =   (1.0 - cofimp) * (rcodcxyz[0] - rcodcn*n[0])
                         + rcodcn*n[0];

    coefa_vel[f_id][1] =   (1.0 - cofimp) * (rcodcxyz[1] - rcodcn*n[1])
                         + rcodcn*n[1];

    coefa_vel[f_id][2] =   (1.0 - cofimp) * (rcodcxyz[2] - rcodcn*n[2])
                         + rcodcn*n[2];

    /* Projection in order to have the velocity parallel to the wall
       B = cofimp * ( IDENTITY - n x n ) */

    coefb_vel[f_id][0][0] =   cofimp * (1.0 - n[0] * n[0]);
    coefb_vel[f_id][1][1] =   cofimp * (1.0 - n[1] * n[1]);
    coefb_vel[f_id][2][2] =   cofimp * (1.0 - n[2] * n[2]);
    coefb_vel[f_id][0][1] = - cofimp * n[0] * n[1];
    coefb_vel[f_id][0][2] = - cofimp * n[0] * n[2];
    coefb_vel[f_id][1][2] = - cofimp * n[1] * n[2];
    coefb_vel[f_id][1][0] =   coefb_vel[f_id][0][1];
    coefb_vel[f_id][2][1] =   coefb_vel[f_id][1][2];
    coefb_vel[f_id][2][0] =   coefb_vel[f_id][0][2];

    /* Flux boundary conditions
       ------------------------ */

    cofaf_vel[f_id][0] = - hflui*(rcodcxyz[0] - rcodcn*n[0])
                         - hintv*rcodcn*n[0];

    cofaf_vel[f_id][1] = - hflui*(rcodcxyz[1] - rcodcn*n[1])
                         - hintv*rcodcn*n[1];

    cofaf_vel[f_id][2] = - hflui*(rcodcxyz[2] - rcodcn*n[2])
                         - hintv*rcodcn*n[2];

    /* Projection in order to have the shear stress parallel to the wall
       B = hflui*( IDENTITY - n x n ) */

    cofbf_vel[f_id][0][0] =   hflui*(1.-n[0]*n[0])
                            + hintv*n[0]*n[0];
    cofbf_vel[f_id][1][1] =   hflui*(1.-n[1]*n[1])
                            + hintv*n[1]*n[1];
    cofbf_vel[f_id][2][2] =   hflui*(1.-n[2]*n[2])
                            + hintv*n[2]*n[2];

    cofbf_vel[f_id][0][1] = (hintv - hflui)*n[0]*n[1];
    cofbf_vel[f_id][0][2] = (hintv - hflui)*n[0]*n[2];
    cofbf_vel[f_id][1][2] = (hintv - hflui)*n[1]*n[2];

    cofbf_vel[f_id][1][0] = cofbf_vel[f_id][0][1];
    cofbf_vel[f_id][2][0] = cofbf_vel[f_id][0][2];
    cofbf_vel[f_id][2][1] = cofbf_vel[f_id][1][2];

    /* In case of transient turbomachinery computations, save the coefficients
       associated to turbulent wall velocity BC, in order to update the wall
       velocity after the geometry update
       (between prediction and correction step) */

    // TODO hfltur can be removed using h_int_tot
    if (cs_turbomachinery_get_model() == CS_TURBOMACHINERY_TRANSIENT) {
      const int *irotce = cs_turbomachinery_get_cell_rotor_num();
      if (irotce[c_id] != 0) {
        coftur[f_id] = cofimp;
        hfltur[f_id] = hflui;
      }
    }

    /* Boundary conditions on k and epsilon
       ==================================== */

    const cs_real_t ydep = 0.5 * distbf + rough_d;

    if (is_k_eps) {

      /* Launder Sharma boundary conditions
         ================================== */

      if (   model == CS_TURB_K_EPSILON_LS
          && icodcl_vel[f_id] == CS_BC_WALL_MODELLED) {

        cs_real_t *coefa_ep = f_eps->bc_coeffs->a;
        cs_real_t *coefb_ep = f_eps->bc_coeffs->b;
        cs_real_t *cofaf_ep = f_eps->bc_coeffs->af;
        cs_real_t *cofbf_ep = f_eps->bc_coeffs->bf;

        cs_real_t *coefa_k = f_k->bc_coeffs->a;
        cs_real_t *coefb_k = f_k->bc_coeffs->b;
        cs_real_t *cofaf_k = f_k->bc_coeffs->af;
        cs_real_t *cofbf_k = f_k->bc_coeffs->bf;

        /* Dirichlet Boundary Condition on k
           --------------------------------- */

        cs_real_t pimp = 0.0, hint = 0.0;
        if (cs_glob_wall_functions->iwallf == CS_WALL_F_DISABLED)
          /* No wall functions forced by user */
          pimp = 0.;
        else
          /* Use of wall functions */
          pimp = (iuntur == 1) ? uk*uk/sqrcmu : 0.0;

        pimp = pimp * cfnnk;
        hint = (visclc + visctc / sigmak) / distbf;

        cs_boundary_conditions_set_dirichlet_scalar(coefa_k[f_id],
                                                    cofaf_k[f_id],
                                                    coefb_k[f_id],
                                                    cofbf_k[f_id],
                                                    pimp,
                                                    hint,
                                                    cs_math_infinite_r);

        /* Dirichlet Boundary Condition on epsilon tilda
           --------------------------------------------- */
        const cs_real_t pimp_lam = 0.;

        if (cs_glob_wall_functions->iwallf == CS_WALL_F_DISABLED) {
          /* No wall functions forced by user */
          pimp = pimp_lam;
        }
        else {
          /* Use of wall functions */
          if (yplus > cs_math_epzero) {
            const cs_real_t pimp_turb
              = 5 * cs::pow4(uk) * romc / (xkappa * visclc * yplus);

            /* Blending function, from JF Wald PhD (2016) */
            const cs_real_t fct_bl = exp( - 0.674e-3 * cs::pow3(yplus) );
            const cs_real_t fep    = exp( - cs::pow3ov2(0.25 * (yplus + dplus)) );
            const cs_real_t dep    = 1.0 - exp(-pow((yplus + dplus)/9.0, 2.1));

            /* Je comprend pas: pimp est calculé à partir de fct_bl
               puis re-calculé differemment avec fep et dep */
            pimp = pimp_lam * fct_bl + pimp_turb * (1 - fct_bl);
            pimp = fep * pimp_lam + (1.0 - fep) * dep * pimp_turb;
          }
          else
            pimp = pimp_lam;

        }

        hint = (visclc+visctc/sigmae)/distbf;
        pimp = pimp * cfnne;

        cs_boundary_conditions_set_dirichlet_scalar(coefa_ep[f_id],
                                                    cofaf_ep[f_id],
                                                    coefb_ep[f_id],
                                                    cofbf_ep[f_id],
                                                    pimp,
                                                    hint,
                                                    cs_math_infinite_r);

        /* if defined set Dirichlet condition for the Lagrangian time scale */

        if (f_tlag != nullptr) {

          cs_real_t *coefa_tlag = f_tlag->bc_coeffs->a;
          cs_real_t *coefb_tlag = f_tlag->bc_coeffs->b;
          cs_real_t *cofaf_tlag = f_tlag->bc_coeffs->af;
          cs_real_t *cofbf_tlag = f_tlag->bc_coeffs->af;

          if (cs_glob_wall_functions->iwallf == CS_WALL_F_DISABLED) {
            /* No wall functions forced by user */
            pimp = 0.;
          }
          else {
            /* Use of wall functions */
            if (iuntur == 1)
              pimp =   cfnnk / (cfnne * uk) * cl / sqrcmu * xkappa
                     * (dplus * visclc / (romc * uk) + rough_d);
            else
              pimp = 0.;
          }

          cs_boundary_conditions_set_dirichlet_scalar(coefa_tlag[f_id],
                                                      cofaf_tlag[f_id],
                                                      coefb_tlag[f_id],
                                                      cofbf_tlag[f_id],
                                                      pimp,
                                                      hint,
                                                      cs_math_infinite_r);
        }

      }

      /* Quadratic Baglietto k-epsilon model
         =================================== */

      else if (  (   model == CS_TURB_K_EPSILON_QUAD
                  || model == CS_TURB_K_EPSILON_CUBIC)
               && icodcl_vel[f_id] == CS_BC_WALL_MODELLED) {

        cs_real_t *coefa_ep = f_eps->bc_coeffs->a;
        cs_real_t *coefb_ep = f_eps->bc_coeffs->b;
        cs_real_t *cofaf_ep = f_eps->bc_coeffs->af;
        cs_real_t *cofbf_ep = f_eps->bc_coeffs->bf;

        cs_real_t *coefa_k = f_k->bc_coeffs->a;
        cs_real_t *coefb_k = f_k->bc_coeffs->b;
        cs_real_t *cofaf_k = f_k->bc_coeffs->af;
        cs_real_t *cofbf_k = f_k->bc_coeffs->bf;

        /* Dirichlet Boundary Condition on k
           --------------------------------- */

        cs_real_t pimp = 0.0, hint = 0.0;
        if (cs_glob_wall_functions->iwallf == CS_WALL_F_DISABLED)
          /* No wall functions forces by user */
          pimp = 0.;
        else
          /* Use of wall functions */
          pimp = (iuntur == 1) ? uk*uk/sqrcmu : 0.0;

        hint = (visclc + visctc / sigmak) / distbf;
        pimp = pimp * cfnnk;

        cs_boundary_conditions_set_dirichlet_scalar(coefa_k[f_id],
                                                    cofaf_k[f_id],
                                                    coefb_k[f_id],
                                                    cofbf_k[f_id],
                                                    pimp,
                                                    hint,
                                                    cs_math_infinite_r);

        /* Dirichlet Boundary Condition on epsilon
           --------------------------------------- */

        if (cs_glob_wall_functions->iwallf != CS_WALL_F_DISABLED) {

          const cs_real_t pimp_lam
            = 2 * visclc / romc * cvar_k[c_id] / (distbf * distbf);

          if (yplus > cs_math_epzero) {
            const cs_real_t pimp_turb = 5 * cs::pow4(uk) * romc
                                        / (xkappa * visclc * yplus);

            /* Blending between wall and homogeneous layer */
            const cs_real_t fep  = exp(- cs::pow3ov2(0.25 * (yplus + dplus)));
            const cs_real_t dep  = 1.0 - exp(- pow((yplus + dplus) / 9.0, 2.1));
            pimp = fep * pimp_lam + (1.0 - fep) * dep * pimp_turb;
          }
          else
            pimp = pimp_lam;
        }
        else
          pimp = 2 * visclc / romc * cvar_k[c_id] / (distbf * distbf);

        pimp = pimp * cfnne;

        cs_boundary_conditions_set_dirichlet_scalar(coefa_ep[f_id],
                                                    cofaf_ep[f_id],
                                                    coefb_ep[f_id],
                                                    cofbf_ep[f_id],
                                                    pimp,
                                                    hint,
                                                    cs_math_infinite_r);

        /* if defined set Dirichlet condition for the Lagrangian time scale */

        if (f_tlag != nullptr) {

          cs_real_t *coefa_tlag = f_tlag->bc_coeffs->a;
          cs_real_t *coefb_tlag = f_tlag->bc_coeffs->b;
          cs_real_t *cofaf_tlag = f_tlag->bc_coeffs->af;
          cs_real_t *cofbf_tlag = f_tlag->bc_coeffs->af;

          if (cs_glob_wall_functions->iwallf == CS_WALL_F_DISABLED)
            /* No wall functions forced by user*/
            pimp = 0.;
          else {
            /* Use of wall functions */
            if (iuntur == 1)
              pimp = cfnnk / (cfnne * uk) * cl / sqrcmu * xkappa
                * (dplus * visclc / (romc * uk) + rough_d);
            else
              pimp = 0.;
          }

          cs_boundary_conditions_set_dirichlet_scalar(coefa_tlag[f_id],
                                                      cofaf_tlag[f_id],
                                                      coefb_tlag[f_id],
                                                      cofbf_tlag[f_id],
                                                      pimp,
                                                      hint,
                                                      cs_math_infinite_r);
        }

      }

      /* k-epsilon and k-epsilon LP boundary conditions
         ============================================== */

      else {

        /* Dirichlet Boundary Condition on k
           --------------------------------- */

        cs_real_t *coefa_ep = f_eps->bc_coeffs->a;
        cs_real_t *coefb_ep = f_eps->bc_coeffs->b;
        cs_real_t *cofaf_ep = f_eps->bc_coeffs->af;
        cs_real_t *cofbf_ep = f_eps->bc_coeffs->bf;

        cs_real_t *coefa_k = f_k->bc_coeffs->a;
        cs_real_t *coefb_k = f_k->bc_coeffs->b;
        cs_real_t *cofaf_k = f_k->bc_coeffs->af;
        cs_real_t *cofbf_k = f_k->bc_coeffs->bf;

        cs_real_t qimp = 0.0;
        cs_real_t pimp =
          (iuntur == 1 || icodcl_vel[f_id] == CS_BC_ROUGH_WALL_MODELLED) ?
          uk*uk*cfnnk/sqrcmu : 0.0;

        cs_real_t hint = (visclc + visctc / sigmak) / distbf;

        cs_boundary_conditions_set_dirichlet_scalar(coefa_k[f_id],
                                                    cofaf_k[f_id],
                                                    coefb_k[f_id],
                                                    cofbf_k[f_id],
                                                    pimp,
                                                    hint,
                                                    cs_math_infinite_r);

        if (icodcl_vel[f_id] == CS_BC_ROUGH_WALL_MODELLED
            && df_limiter_k != nullptr)
          df_limiter_k[c_id] = 0.0;

        /* Neumann Boundary Condition on epsilon
           ------------------------------------- */

        hint = (visclc + visctc / sigmae) / distbf;

        if (yplus > cs_math_epzero && iuntur == 1) { /* FIXME use only iuntur */
          pimp =   distbf * 4 * pow(uk, 5)
                 / (xkappa * xnuii *xnuii * cs_math_pow2(yplus+2*dplus));

          qimp = - pimp * hint; /* TODO transform it,
                                   it is only to be fully equivalent */
        }
        else {
          qimp = 0.;
        }

        pimp = pimp * cfnne;

        if (icodcl_vel[f_id] == CS_BC_ROUGH_WALL_MODELLED) {

          pimp =   cs_math_pow3(uk) / (xkappa * ydep * ydep) * distbf * cfnne;
          qimp = - pimp * hint;
          /*TODO transform it to use d eps / d y directly */

        }

        cs_boundary_conditions_set_neumann_scalar(coefa_ep[f_id],
                                                  cofaf_ep[f_id],
                                                  coefb_ep[f_id],
                                                  cofbf_ep[f_id],
                                                  qimp,
                                                  hint);

        /* If defined set Dirichlet condition for the Lagrangian time scale */

        if (f_tlag != nullptr) {

          cs_real_t *coefa_tlag = f_tlag->bc_coeffs->a;
          cs_real_t *coefb_tlag = f_tlag->bc_coeffs->b;
          cs_real_t *cofaf_tlag = f_tlag->bc_coeffs->af;
          cs_real_t *cofbf_tlag = f_tlag->bc_coeffs->af;

          if (cs_glob_wall_functions->iwallf == CS_WALL_F_DISABLED)
            /* No wall functions forced by user */
            pimp = 0.;
          else {
            /* Use of wall functions */
            if (iuntur == 1) {

              if (icodcl_vel[f_id] == CS_BC_WALL_MODELLED) {

                pimp = cfnnk / (cfnne * uk) * cl / sqrcmu * xkappa
                  * (dplus * visclc / (romc * uk) + rough_d);
              }
              else if (icodcl_vel[f_id] == CS_BC_ROUGH_WALL_MODELLED)
                pimp = cfnnk / (cfnne * uk) * cl / sqrcmu * xkappa * rough_d;
            }
            else {
              pimp = 0.;
            }
          }

          cs_boundary_conditions_set_dirichlet_scalar(coefa_tlag[f_id],
                                                      cofaf_tlag[f_id],
                                                      coefb_tlag[f_id],
                                                      cofbf_tlag[f_id],
                                                      pimp,
                                                      hint,
                                                      cs_math_infinite_r);
        }

        if (icodcl_vel[f_id] == CS_BC_ROUGH_WALL_MODELLED
            && df_limiter_eps != nullptr)
          df_limiter_eps[c_id] = 0.0;
      }
    }

    /* Boundary conditions on Rij-epsilon
       ================================== */

    else if (order == CS_TURB_SECOND_ORDER) {

      cs_real_t visci[3][3], dist[3], hint = 0.0;

      dist[0] = b_face_cog[f_id][0] - cell_cen[c_id][0];
      dist[1] = b_face_cog[f_id][1] - cell_cen[c_id][1];
      dist[2] = b_face_cog[f_id][2] - cell_cen[c_id][2];

      cs_real_6_t  *coefa_rij = (cs_real_6_t  *)f_rij->bc_coeffs->a;
      cs_real_66_t *coefb_rij = (cs_real_66_t *)f_rij->bc_coeffs->b;
      cs_real_6_t  *cofaf_rij = (cs_real_6_t  *)f_rij->bc_coeffs->af;
      cs_real_66_t *cofbf_rij = (cs_real_66_t *)f_rij->bc_coeffs->bf;
      cs_real_6_t  *cofad_rij = (cs_real_6_t  *)f_rij->bc_coeffs->ad;
      cs_real_66_t *cofbd_rij = (cs_real_66_t *)f_rij->bc_coeffs->bd;

      /* Exchange coefficient */

      /* Symmetric tensor diffusivity (Daly Harlow -- GGDH) */
      if (eqp_rij->idften & CS_ANISOTROPIC_RIGHT_DIFFUSION) {

        visci[0][0] = visclc + visten[c_id][0];
        visci[1][1] = visclc + visten[c_id][1];
        visci[2][2] = visclc + visten[c_id][2];
        visci[0][1] =          visten[c_id][3];
        visci[1][0] =          visten[c_id][3];
        visci[1][2] =          visten[c_id][4];
        visci[2][1] =          visten[c_id][4];
        visci[0][2] =          visten[c_id][5];
        visci[2][0] =          visten[c_id][5];

        /* ||Ki.n||^2 */
        const cs_real_t viscis = cs_math_pow2(  visci[0][0]*n[0]
                                              + visci[1][0]*n[1]
                                              + visci[2][0]*n[2])
                               + cs_math_pow2(  visci[0][1]*n[0]
                                              + visci[1][1]*n[1]
                                              + visci[2][1]*n[2])
                               + cs_math_pow2(  visci[0][2]*n[0]
                                              + visci[1][2]*n[1]
                                              + visci[2][2]*n[2]);

        /* IF.Ki.n */
        cs_real_t fikis
          = (  cs_math_3_dot_product(dist, visci[0]) * n[0]
             + cs_math_3_dot_product(dist, visci[1]) * n[1]
             + cs_math_3_dot_product(dist, visci[2]) * n[2]);

        /* Take I" so that I"F= eps*||FI||*Ki.n when J" is in cell rji
           NB: eps =1.d-1 must be consistent
           with `cs_face_anisotropic_viscosity_scalar`. */
        fikis = cs::max(fikis, 1.e-1*sqrt(viscis)*distfi);

        hint = viscis / fikis;
      }
      /* Scalar diffusivity */
      else
        hint = (visclc + visctc * cs_turb_csrij / cs_turb_cmu) / distbf;

      /* ---> Tensor Rij (Partially or totally implicited) */

      cs_real_t fcoefa[6], fcoefb[6], fcofad[6], fcofbd[6];
      cs_real_t fcofaf[6], fcofbf[6];
      for (int ij = 0; ij < 6; ij++) {
        fcoefa[ij] = 0.;
        fcoefb[ij] = 0.;
        fcofad[ij] = 0.;
        fcofbd[ij] = 0.;
      }

      /* blending factor so that the component R(n,tau) have only
         -mu_T/(mu+mu_T)*uet*uk */
      const cs_real_t bldr12 = (icodcl_vel[f_id] == CS_BC_WALL_MODELLED) ?
                                visctc / (visclc + visctc) : 1.0;

      for (int ij = 0; ij < 6; ij++) {

        cs_lnum_t i = _iv2t[ij];
        cs_lnum_t j = _jv2t[ij];

        /* LRR and the Standard SSG or EB-RSM + wall functions */
        if (      ((iuntur == 1)
               && (   model == CS_TURB_RIJ_EPSILON_LRR
                   || model == CS_TURB_RIJ_EPSILON_SSG
                   || model == CS_TURB_RIJ_EPSILON_BFH
                   || model == CS_TURB_RIJ_OMEGA))
            || (   model == CS_TURB_RIJ_EPSILON_EBRSM
                && cs_glob_wall_functions->iwallf != CS_WALL_F_DISABLED
                && yplus > cs_math_epzero)
            || icodcl_vel[f_id] == CS_BC_ROUGH_WALL_MODELLED) {

          if (cs_glob_turb_rans_model->irijco == 1) {

            coefa_rij[f_id][ij] = - (  eloglo[0][i]*eloglo[1][j]
                                     + eloglo[1][i]*eloglo[0][j])
                                  * alpha_rnn_f * sqrt(rnnb * rttb) * cfnnk;

            cofaf_rij[f_id][ij] = - hint * coefa_rij[f_id][ij];
            cofad_rij[f_id][ij] = 0.0;

            for (int kl = 0; kl < 6; kl++) {
              coefb_rij[f_id][ij][kl] = alpha[kl][ij];

              if (kl == ij)
                cofbf_rij[f_id][ij][kl]
                  = hint * (1.0 - coefb_rij[f_id][ij][kl]);
              else
                cofbf_rij[f_id][ij][kl]
                  = - hint * coefb_rij[f_id][ij][kl];

              cofbd_rij[f_id][ij][kl] = coefb_rij[f_id][ij][kl];
            }
          }
          else if ((cs_glob_turb_rans_model->iclptr == 1)) {

            for (int kl = 0; kl < 6; kl++) {
              if (kl != ij)
                fcoefa[ij] += alpha[kl][ij] * rijipb[f_id][kl];
            }
            fcoefb[ij] = alpha[ij][ij];

          }
          else {
            for (int kl = 0; kl < 6; kl++)
              fcoefa[ij] = fcoefa[ij] + alpha[kl][ij] * rijipb[f_id][kl];

            fcoefb[ij] = 0.0;
          }

          /* Boundary conditions for the momentum equation */
          fcofad[ij] = fcoefa[ij];
          fcofbd[ij] = fcoefb[ij];

          /*fcoefa[ij] =   fcoefa[ij] - (eloglo[i][0]*eloglo[j][1]
            + eloglo[i][1]*eloglo[j][0]) * bldr12*uet*uk*cfnnk;*/

          fcoefa[ij] =   fcoefa[ij] - (eloglo[0][i]*eloglo[1][j]
            + eloglo[1][i]*eloglo[0][j]) * bldr12*uet*uk*cfnnk;

          /* Translate into Diffusive flux BCs for rough wall */
          if (icodcl_vel[f_id] == CS_BC_ROUGH_WALL_MODELLED) {
            fcofaf[ij] = - hint * fcoefa[ij];
            fcofbf[ij] =   hint * (1.0 - fcoefb[ij]);
          }

        }

        /* In the viscous sublayer or for EBRSM: zero Reynolds' stresses
           (only for smooth wall) */
        else {
          if (cs_glob_turb_rans_model->irijco == 1) {
            coefa_rij[f_id][ij] = 0.;
            cofaf_rij[f_id][ij] = 0.;
            cofad_rij[f_id][ij] = 0.;
            for (int kl = 0; kl < 6; kl++) {
              coefb_rij[f_id][ij][kl]  = 0.;

              if (kl == ij)
                cofbf_rij[f_id][ij][kl] = hint;
              else
                cofbf_rij[f_id][ij][kl] = 0.;

              cofbd_rij[f_id][ij][kl] = 0.;
            }
          }
          else {
            fcoefa[ij] = 0.;
            fcofad[ij] = 0.;
            fcoefb[ij] = 0.;
            fcofbd[ij] = 0.;
          }
        }

        /* Translate into Diffusive flux BCs */
        fcofaf[ij] = - hint * fcoefa[ij];
        fcofbf[ij] =   hint * (1.0 - fcoefb[ij]);

      } /* End loop on ij */

      if (cs_glob_turb_rans_model->irijco != 1) {

        for (int ij = 0; ij < 6; ij++) {
          coefa_rij[f_id][ij] = fcoefa[ij];
          cofaf_rij[f_id][ij] = fcofaf[ij];
          cofad_rij[f_id][ij] = fcofad[ij];

          for (int kl = 0; kl < 6; kl++) {
            coefb_rij[f_id][ij][kl] = 0;
            cofbd_rij[f_id][ij][kl] = 0;
          }

          coefb_rij[f_id][ij][ij] = fcoefb[ij];
          cofbf_rij[f_id][ij][ij] = fcofbf[ij];
          cofbd_rij[f_id][ij][ij] = fcofbd[ij];
        }

      }

      if (icodcl_vel[f_id] == CS_BC_ROUGH_WALL_MODELLED
          && df_limiter_rij != nullptr)
        df_limiter_rij[c_id] = 0.0;

      /* Omega for the Rij-omega model.
       *
       * Rij-omega enters the second-order branch above, so its omega wall
       * condition must be set here rather than in the later k-omega branch.
       */
      if (model == CS_TURB_RIJ_OMEGA) {
        assert(f_omg != nullptr);
        assert(f_omg->bc_coeffs != nullptr);

        cs_real_t *coefa_omg = f_omg->bc_coeffs->a;
        cs_real_t *coefb_omg = f_omg->bc_coeffs->b;
        cs_real_t *cofaf_omg = f_omg->bc_coeffs->af;
        cs_real_t *cofbf_omg = f_omg->bc_coeffs->bf;

        const cs_real_t sigma_omega
          = 1. / f_omg->get_key_double("turbulent_schmidt");
        const cs_real_t pimp
          = 60.0 * visclc
                 / (romc * cs_turb_rij_omega_beta0 * distbf * distbf);
        hint = (visclc + sigma_omega * visctc) / distbf;

        cs_boundary_conditions_set_dirichlet_scalar(coefa_omg[f_id],
                                                    cofaf_omg[f_id],
                                                    coefb_omg[f_id],
                                                    cofbf_omg[f_id],
                                                    pimp,
                                                    hint,
                                                    cs_math_infinite_r);
      }

      /* Epsilon
         NB: no reconstruction, possibility of partial implicitation */

      /* Note: epsilon may be not a variable for TAUSGS model */
      if (eqp_eps != nullptr) {

        cs_real_t *coefa_ep = f_eps->bc_coeffs->a;
        cs_real_t *coefb_ep = f_eps->bc_coeffs->b;
        cs_real_t *cofaf_ep = f_eps->bc_coeffs->af;
        cs_real_t *cofbf_ep = f_eps->bc_coeffs->bf;

        /* Symmetric tensor diffusivity (Daly Harlow -- GGDH) */
        if (eqp_eps->idften & CS_ANISOTROPIC_DIFFUSION) {

          visci[0][0] = visclc + visten[c_id][0] / sigmae;
          visci[1][1] = visclc + visten[c_id][1] / sigmae;
          visci[2][2] = visclc + visten[c_id][2] / sigmae;
          visci[0][1] =          visten[c_id][3] / sigmae;
          visci[1][0] =          visten[c_id][3] / sigmae;
          visci[1][2] =          visten[c_id][4] / sigmae;
          visci[2][1] =          visten[c_id][4] / sigmae;
          visci[0][2] =          visten[c_id][5] / sigmae;
          visci[2][0] =          visten[c_id][5] / sigmae;

          /* ||Ki.S||^2 */
          const cs_real_t viscis = cs_math_pow2(  visci[0][0]*n[0]
                                                + visci[1][0]*n[1]
                                                + visci[2][0]*n[2])
                                 + cs_math_pow2(  visci[0][1]*n[0]
                                                + visci[1][1]*n[1]
                                                + visci[2][1]*n[2])
                                 + cs_math_pow2(  visci[0][2]*n[0]
                                                + visci[1][2]*n[1]
                                                + visci[2][2]*n[2]);

          /* if.ki.s */
          cs_real_t fikis
            = (  cs_math_3_dot_product(dist, visci[0]) * n[0]
               + cs_math_3_dot_product(dist, visci[1]) * n[1]
               + cs_math_3_dot_product(dist, visci[2]) * n[2]);

          /* take i" so that i"f= eps*||fi||*ki.n when j" is in cell rji
               nb: eps =1.d-1 must be consistent
               with `cs_face_anisotropic_viscosity_scalar`. */
            fikis = cs::max(fikis, 1.e-1*sqrt(viscis)*distbf);

            hint = viscis / fikis;
        }

        /* Scalar diffusivity */
        else {
          hint = (visclc + visctc / sigmae) / distbf;
        }

        if (   model == CS_TURB_RIJ_EPSILON_LRR
            || model == CS_TURB_RIJ_EPSILON_SSG
            || (order == CS_TURB_SECOND_ORDER
              && icodcl_vel[f_id] == CS_BC_ROUGH_WALL_MODELLED)) {

          /* Si yplus=0, on met coefa a 0 directement pour eviter une division
             par 0 */
          /* Compute pimp for smooth wall */
          cs_real_t pimp = 0.;
          if (yplus > cs_math_epzero && iuntur == 1)
            pimp =   distbf * 4 * pow(uk, 5)
                   / (xkappa * xnuii * xnuii * cs_math_pow2(yplus + 2*dplus));
          else
            pimp = 0.;

          /* Neumann Boundary Condition
             -------------------------- */

          if (cs_glob_turb_rans_model->iclptr == 1
              || icodcl_vel[f_id] == CS_BC_ROUGH_WALL_MODELLED) {
            /* TODO not available for k-eps */

            /* TODO transform it, it is only to be fully equivalent */
            pimp = pimp * cfnne;
            cs_real_t qimp = - pimp * hint;

            if (icodcl_vel[f_id] == CS_BC_ROUGH_WALL_MODELLED) {
              if (eps_fac_bfh >= 0.)
                pimp =   uk*uk*uet / (xkappa*ydep*ydep) * distbf
                       * eps_fac_bfh;
              else
                pimp = cs_math_pow3(uk)/(xkappa*ydep*ydep)*distbf*cfnne;

              /* TODO transform it to use d eps / d y directly */
              qimp = - pimp * hint;
            }

            cs_boundary_conditions_set_neumann_scalar(coefa_ep[f_id],
                                                      cofaf_ep[f_id],
                                                      coefb_ep[f_id],
                                                      cofbf_ep[f_id],
                                                      qimp,
                                                      hint);

          }

          /* Dirichlet Boundary Condition
             ---------------------------- */

          else { /* Only for smooth wall */

            const cs_real_t *cvar_ep = f_eps->val;

            pimp = pimp + cvar_ep[c_id];
            pimp = pimp * cfnne;

            cs_boundary_conditions_set_dirichlet_scalar(coefa_ep[f_id],
                                                        cofaf_ep[f_id],
                                                        coefb_ep[f_id],
                                                        cofbf_ep[f_id],
                                                        pimp,
                                                        hint,
                                                        cs_math_infinite_r);

          }

          /* If defined set Dirichlet condition for the Lagrangian time scale */

          if (f_tlag != nullptr) {

            cs_real_t *coefa_tlag = f_tlag->bc_coeffs->a;
            cs_real_t *coefb_tlag = f_tlag->bc_coeffs->b;
            cs_real_t *cofaf_tlag = f_tlag->bc_coeffs->af;
            cs_real_t *cofbf_tlag = f_tlag->bc_coeffs->af;

            if (cs_glob_wall_functions->iwallf == CS_WALL_F_DISABLED) {
              /* No wall functions forced by user */
              pimp = 0.;
            }
            else {
              /* Use of wall functions */
              if (iuntur == 1) {

                if (icodcl_vel[f_id] == CS_BC_WALL_MODELLED) {

                  pimp = 0.5 * cfnnk / (cfnne * cs_math_pow3(uk)) * cl * xkappa
                  * (  coefa_rij[f_id][0] + coefb_rij[f_id][0][0] *rijipb[f_id][0]
                     + coefa_rij[f_id][1] + coefb_rij[f_id][1][1] *rijipb[f_id][1]
                     + coefa_rij[f_id][2] + coefb_rij[f_id][2][2] *rijipb[f_id][2])
                  * (dplus * visclc / (romc * uk) + rough_d);
                }
                else if (icodcl_vel[f_id] == CS_BC_ROUGH_WALL_MODELLED) {
                  pimp = 0.5 * cfnnk / (cfnne * cs_math_pow3(uk)) * cl * xkappa
                  * (  coefa_rij[f_id][0] + coefb_rij[f_id][0][0] *rijipb[f_id][0]
                     + coefa_rij[f_id][1] + coefb_rij[f_id][1][1] *rijipb[f_id][1]
                     + coefa_rij[f_id][2] + coefb_rij[f_id][2][2] *rijipb[f_id][2])
                  * rough_d;
                }

              }
              else
                pimp = 0.;
            }

            cs_boundary_conditions_set_dirichlet_scalar(coefa_tlag[f_id],
                                                        cofaf_tlag[f_id],
                                                        coefb_tlag[f_id],
                                                        cofbf_tlag[f_id],
                                                        pimp,
                                                        hint,
                                                        cs_math_infinite_r);
          }
        }

        /* process only for smooth wall here after */
        else if (   (   model == CS_TURB_RIJ_EPSILON_EBRSM
                     || model == CS_TURB_RIJ_EPSILON_BFH)
                 && icodcl_vel[f_id] == CS_BC_WALL_MODELLED) {

          cs_real_t pimp = 0.0;

          if (cs_glob_wall_functions->iwallf != CS_WALL_F_DISABLED) {
            /* Use k at I' */
            const cs_real_t xkip
              = 0.5 * (rijipb[f_id][0] + rijipb[f_id][1] + rijipb[f_id][2]);

            const cs_real_t pimp_lam =   2 * visclc * xkip
                                       / (distbf * distbf * romc);

            if (yplus > cs_math_epzero) {
              const cs_real_t pimp_turb
                = 5 * cs::pow4(uk) * romc / (xkappa * visclc * (yplus + 2 * dplus));

              /* Blending between wall and homogeneous layer
                 from JF Wald PhD (2016) */
              const cs_real_t fep  = exp(- cs::pow3ov2(0.25 * (yplus + dplus)));
              const cs_real_t dep  = 1.0 - exp(- pow((yplus + dplus) / 9.0, 2.1));
              pimp = fep * pimp_lam + (1.0 - fep) * dep * pimp_turb;
            }
            else
              pimp = pimp_lam;

          }
          else {
            /* Use k at I' */
            const cs_real_t xkip
              = 0.5 * (rijipb[f_id][0] + rijipb[f_id][1] + rijipb[f_id][2]);

            pimp = 2 * visclc * xkip / (distbf * distbf * romc);
          }

          pimp = pimp * cfnne;

          cs_boundary_conditions_set_dirichlet_scalar(coefa_ep[f_id],
                                                      cofaf_ep[f_id],
                                                      coefb_ep[f_id],
                                                      cofbf_ep[f_id],
                                                      pimp,
                                                      hint,
                                                      cs_math_infinite_r);

          /* If defined set Dirichlet condition for the Lagrangian time scale */

          if (f_tlag != nullptr) {

            cs_real_t *coefa_tlag = f_tlag->bc_coeffs->a;
            cs_real_t *coefb_tlag = f_tlag->bc_coeffs->b;
            cs_real_t *cofaf_tlag = f_tlag->bc_coeffs->af;
            cs_real_t *cofbf_tlag = f_tlag->bc_coeffs->af;

            if (cs_glob_wall_functions->iwallf == CS_WALL_F_DISABLED) {
              /* No wall functions forced by user */
              pimp = 0;
            }
            else {
              /* Use of wall functions */
              if (iuntur == 1)
                pimp =   0.5 * cfnnk / (cfnne * cs::pow3(uk)) * cl * xkappa
                 * (  coefa_rij[f_id][0] + coefb_rij[f_id][0][0] * rijipb[f_id][0]
                    + coefa_rij[f_id][1] + coefb_rij[f_id][1][1] * rijipb[f_id][1]
                    + coefa_rij[f_id][2] + coefb_rij[f_id][2][2] * rijipb[f_id][2])
                 * (dplus * visclc / (romc * uk) + rough_d);
              else
                pimp = 0.;
            }

            cs_boundary_conditions_set_dirichlet_scalar(coefa_tlag[f_id],
                                                        cofaf_tlag[f_id],
                                                        coefb_tlag[f_id],
                                                        cofbf_tlag[f_id],
                                                        pimp,
                                                        hint,
                                                        cs_math_infinite_r);

          }

          /* Alpha (EBRSM only) */

          if (model == CS_TURB_RIJ_EPSILON_EBRSM) {

            cs_real_t *coefa_al = f_alpha->bc_coeffs->a;
            cs_real_t *coefb_al = f_alpha->bc_coeffs->b;
            cs_real_t *cofaf_al = f_alpha->bc_coeffs->af;
            cs_real_t *cofbf_al = f_alpha->bc_coeffs->bf;

            /* Dirichlet Boundary Condition
               ---------------------------- */

            if (cs_glob_wall_functions->iwallf != CS_WALL_F_DISABLED) {

              if (yplus > cs_math_epzero) {
                const cs_real_t ypsd  = 0.5 * (yplus + dplus);

                const cs_real_t falpg
                  = 16. /cs_math_pow2(16 + 4.e-2 * ypsd)
                  * exp(- ypsd / (16. + 4.e-2*ypsd) );

                const cs_real_t falpv
                  = 1.0 - exp(-(yplus + dplus) / (16. + 4.e-2*(yplus+dplus)));

                pimp  = falpv - (yplus + dplus) * falpg;
              }
              else {
                pimp = 0.;
              }
            }
            else {
              pimp = 0.;
            }

            hint = 1.0 / distbf;
            pimp = pimp * cfnne;

            cs_boundary_conditions_set_dirichlet_scalar(coefa_al[f_id],
                                                        cofaf_al[f_id],
                                                        coefb_al[f_id],
                                                        cofbf_al[f_id],
                                                        pimp,
                                                        hint,
                                                        cs_math_infinite_r);
          }

        }

        if (icodcl_vel[f_id] == CS_BC_ROUGH_WALL_MODELLED
            && df_limiter_eps != nullptr)
          df_limiter_eps[c_id] = 0.0;

      } /* End on epsilon */

    } /* End if order == CS_TURB_SECOND_ORDER */

    /* Boundary conditions on k, epsilon, f_bar and phi in the phi_Fbar model
       ====================================================================== */

    else if (model == CS_TURB_V2F_PHI) {

      cs_real_t *coefa_ep = f_eps->bc_coeffs->a;
      cs_real_t *coefb_ep = f_eps->bc_coeffs->b;
      cs_real_t *cofaf_ep = f_eps->bc_coeffs->af;
      cs_real_t *cofbf_ep = f_eps->bc_coeffs->bf;

      cs_real_t *coefa_phi = f_phi->bc_coeffs->a;
      cs_real_t *coefb_phi = f_phi->bc_coeffs->b;
      cs_real_t *cofaf_phi = f_phi->bc_coeffs->af;
      cs_real_t *cofbf_phi = f_phi->bc_coeffs->bf;

      cs_real_t *coefa_fb = f_f_bar->bc_coeffs->a;
      cs_real_t *coefb_fb = f_f_bar->bc_coeffs->b;
      cs_real_t *cofaf_fb = f_f_bar->bc_coeffs->af;
      cs_real_t *cofbf_fb = f_f_bar->bc_coeffs->bf;

      cs_real_t *coefa_k = f_k->bc_coeffs->a;
      cs_real_t *coefb_k = f_k->bc_coeffs->b;
      cs_real_t *cofaf_k = f_k->bc_coeffs->af;
      cs_real_t *cofbf_k = f_k->bc_coeffs->bf;

      /* Dirichlet Boundary Condition on k
         --------------------------------- */

      cs_real_t pimp = 0.;
      cs_real_t hint = (visclc + visctc / sigmak) / distbf;

      cs_boundary_conditions_set_dirichlet_scalar(coefa_k[f_id],
                                                  cofaf_k[f_id],
                                                  coefb_k[f_id],
                                                  cofbf_k[f_id],
                                                  pimp,
                                                  hint,
                                                  cs_math_infinite_r);

      /* Dirichlet Boundary Condition on epsilon
         --------------------------------------- */

      pimp = 2. * visclc / romc * cvar_k[c_id] / (distbf * distbf);
      hint = (visclc + visctc / sigmae) / distbf;

      cs_boundary_conditions_set_dirichlet_scalar(coefa_ep[f_id],
                                                  cofaf_ep[f_id],
                                                  coefb_ep[f_id],
                                                  cofbf_ep[f_id],
                                                  pimp,
                                                  hint,
                                                  cs_math_infinite_r);

      /* Dirichlet Boundary Condition on Lagrangian time scale
         ----------------------------------------------------- */

      if (f_tlag != nullptr) {

        cs_real_t *coefa_tlag = f_tlag->bc_coeffs->a;
        cs_real_t *coefb_tlag = f_tlag->bc_coeffs->b;
        cs_real_t *cofaf_tlag = f_tlag->bc_coeffs->af;
        cs_real_t *cofbf_tlag = f_tlag->bc_coeffs->af;

        pimp = 0.;
        hint = (visclc + visctc / sigmak) / distbf;

        cs_boundary_conditions_set_dirichlet_scalar(coefa_tlag[f_id],
                                                    cofaf_tlag[f_id],
                                                    coefb_tlag[f_id],
                                                    cofbf_tlag[f_id],
                                                    pimp,
                                                    hint,
                                                    cs_math_infinite_r);

      }

      /* Dirichlet Boundary Condition on Phi
         ------------------------------------ */

      pimp = 0.;
      hint = (visclc + visctc / sigmak) / distbf;

      cs_boundary_conditions_set_dirichlet_scalar(coefa_phi[f_id],
                                                  cofaf_phi[f_id],
                                                  coefb_phi[f_id],
                                                  cofbf_phi[f_id],
                                                  pimp,
                                                  hint,
                                                  cs_math_infinite_r);

      /* Dirichlet Boundary Condition on Fb
         ---------------------------------- */

      pimp = 0.;
      hint = 1./distbf;

      cs_boundary_conditions_set_dirichlet_scalar(coefa_fb[f_id],
                                                  cofaf_fb[f_id],
                                                  coefb_fb[f_id],
                                                  cofbf_fb[f_id],
                                                  pimp,
                                                  hint,
                                                  cs_math_infinite_r);
    }

    /* Boundary conditions on k, epsilon, phi and alpha in the Bl-v2/k model
       ===================================================================== */

    else if (model == CS_TURB_V2F_BL_V2K) {

      cs_real_t *coefa_ep = f_eps->bc_coeffs->a;
      cs_real_t *coefb_ep = f_eps->bc_coeffs->b;
      cs_real_t *cofaf_ep = f_eps->bc_coeffs->af;
      cs_real_t *cofbf_ep = f_eps->bc_coeffs->bf;

      cs_real_t *coefa_phi = f_phi->bc_coeffs->a;
      cs_real_t *coefb_phi = f_phi->bc_coeffs->b;
      cs_real_t *cofaf_phi = f_phi->bc_coeffs->af;
      cs_real_t *cofbf_phi = f_phi->bc_coeffs->bf;

      cs_real_t *coefa_al = f_alpha->bc_coeffs->a;
      cs_real_t *coefb_al = f_alpha->bc_coeffs->b;
      cs_real_t *cofaf_al = f_alpha->bc_coeffs->af;
      cs_real_t *cofbf_al = f_alpha->bc_coeffs->bf;

      cs_real_t *coefa_k = f_k->bc_coeffs->a;
      cs_real_t *coefb_k = f_k->bc_coeffs->b;
      cs_real_t *cofaf_k = f_k->bc_coeffs->af;
      cs_real_t *cofbf_k = f_k->bc_coeffs->bf;

      /* Dirichlet Boundary Condition on k
         --------------------------------- */

      cs_real_t pimp = 0.;
      cs_real_t hint = (visclc + visctc / sigmak) / distbf;

      cs_boundary_conditions_set_dirichlet_scalar(coefa_k[f_id],
                                                  cofaf_k[f_id],
                                                  coefb_k[f_id],
                                                  cofbf_k[f_id],
                                                  pimp,
                                                  hint,
                                                  cs_math_infinite_r);

      /* Dirichlet Boundary Condition on epsilon
         --------------------------------------- */

      pimp = visclc / romc * cvar_k[c_id] / (distbf * distbf);
      hint = (visclc + visctc / sigmae) / distbf;

      cs_boundary_conditions_set_dirichlet_scalar(coefa_ep[f_id],
                                                  cofaf_ep[f_id],
                                                  coefb_ep[f_id],
                                                  cofbf_ep[f_id],
                                                  pimp,
                                                  hint,
                                                  cs_math_infinite_r);

      /* Dirichlet Boundary Condition on Lagrangian time scale
         ----------------------------------------------------- */

      if (f_tlag != nullptr) {

        cs_real_t *coefa_tlag = f_tlag->bc_coeffs->a;
        cs_real_t *coefb_tlag = f_tlag->bc_coeffs->b;
        cs_real_t *cofaf_tlag = f_tlag->bc_coeffs->af;
        cs_real_t *cofbf_tlag = f_tlag->bc_coeffs->af;

        pimp = 0.;
        hint = (visclc + visctc / sigmak) / distbf;

        cs_boundary_conditions_set_dirichlet_scalar(coefa_tlag[f_id],
                                                    cofaf_tlag[f_id],
                                                    coefb_tlag[f_id],
                                                    cofbf_tlag[f_id],
                                                    pimp,
                                                    hint,
                                                    cs_math_infinite_r);

      }

      /* Dirichlet Boundary Condition on Phi
         ----------------------------------- */

      pimp = 0.;
      hint = (visclc + visctc / sigmak) / distbf;

      cs_boundary_conditions_set_dirichlet_scalar(coefa_phi[f_id],
                                                  cofaf_phi[f_id],
                                                  coefb_phi[f_id],
                                                  cofbf_phi[f_id],
                                                  pimp,
                                                  hint,
                                                  cs_math_infinite_r);

      /* Dirichlet Boundary Condition on alpha
         ------------------------------------- */

      pimp = 0.;
      hint = 1.0 / distbf;

      cs_boundary_conditions_set_dirichlet_scalar(coefa_al[f_id],
                                                  cofaf_al[f_id],
                                                  coefb_al[f_id],
                                                  cofbf_al[f_id],
                                                  pimp,
                                                  hint,
                                                  cs_math_infinite_r);

    }

    /* Boundary conditions on k and omega
       ================================== */

    else if (model == CS_TURB_K_OMEGA) {

      cs_real_t pimp = 0.;
      cs_real_t hint = 0.;

      cs_real_t *coefa_omg = f_omg->bc_coeffs->a;
      cs_real_t *coefb_omg = f_omg->bc_coeffs->b;
      cs_real_t *cofaf_omg = f_omg->bc_coeffs->af;
      cs_real_t *cofbf_omg = f_omg->bc_coeffs->bf;

      cs_real_t *coefa_k = (f_k != nullptr) ? f_k->bc_coeffs->a : nullptr;
      cs_real_t *coefb_k = (f_k != nullptr) ? f_k->bc_coeffs->b : nullptr;
      cs_real_t *cofaf_k = (f_k != nullptr) ? f_k->bc_coeffs->af : nullptr;
      cs_real_t *cofbf_k = (f_k != nullptr) ? f_k->bc_coeffs->bf : nullptr;

      /* Dirichlet Boundary Condition on k
         --------------------------------- */

      if (f_k != nullptr) {
        /* pimp > 0 if we are outside the visous sub-layer (really or through
           the scalable wall functions).
           pimp = 0 if we are in the viscous sub-layer */
        pimp =
          (iuntur == 1 || icodcl_vel[f_id] == CS_BC_ROUGH_WALL_MODELLED) ?
          uk*uk/sqrcmu : 0.0;

        /* FIXME it is wrong because sigma is computed within the model
           see cs_turbulence_kw.c */
        hint = (visclc + visctc / cs_turb_ckwsk2) / distbf;

        cs_boundary_conditions_set_dirichlet_scalar(coefa_k[f_id],
                                                    cofaf_k[f_id],
                                                    coefb_k[f_id],
                                                    cofbf_k[f_id],
                                                    pimp,
                                                  hint,
                                                  cs_math_infinite_r);
      }

      /* Dirichlet Boundary Condition on omega
         ------------------------------------- */

      /* FIXME it is wrong because sigma is computed within the model
         see cs_turbulence_kw.c (so the flux is not the one we impose!) */
      hint = (visclc + visctc / cs_turb_ckwsw2) / distbf;

      if (cs_glob_turb_rans_model->ikwcln == 1
          && icodcl_vel[f_id] == CS_BC_WALL_MODELLED) {
        /* In viscous sub layer */
        const cs_real_t pimp_lam
          = 60 * visclc / (romc * cs_turb_ckwbt1 * distbf * distbf);

        /* If we are outside the viscous sub-layer (either naturally, or
           artificially using scalable wall functions) */

        if (yplus > cs_math_epzero) {
          const cs_real_t pimp_turb
            = 5*uk*uk*romc / (sqrcmu*xkappa*visclc*(yplus+2*dplus));

          /* Use gamma function of Kader to weight
             between high and low Reynolds meshes */

          const cs_real_t gammap
            = - 0.01 * cs::pow3(yplus+2*dplus) / (1.0 + 5.0 * (yplus+2*dplus));

          pimp = pimp_lam * exp(gammap) + exp(1.0/gammap) * pimp_turb;
        }
        else
          pimp = pimp_lam;

        cs_boundary_conditions_set_dirichlet_scalar(coefa_omg[f_id],
                                                    cofaf_omg[f_id],
                                                    coefb_omg[f_id],
                                                    cofbf_omg[f_id],
                                                    pimp,
                                                    hint,
                                                    cs_math_infinite_r);

      }
      /* If ikwcln is equal to 0, switch to deprecated Neumann
         condition on omega. */
      else {

        /* In viscous sub layer */
        const cs_real_t pimp_lam
          = 120 * 8 * visclc / (romc * cs_turb_ckwbt1 *distbf * distbf);

        /* If we are outside the viscous sub-layer (either naturally, or
           artificialy using scalable wall functions) */

        if (yplus > cs_math_epzero) {

          const cs_real_t pimp_turb = distbf*4*cs_math_pow3(uk)*romc*romc /
            (sqrcmu*xkappa*visclc*visclc*cs::pow2(yplus+2*dplus));

          /* Use gamma function of Kader to weight
             between high and low Reynolds meshes */

          const cs_real_t gammap
            = -0.01 * cs::pow4(yplus+2*dplus) / (1 + 5 *(yplus+2*dplus));

          pimp = pimp_lam * exp(gammap) + exp(1.0/gammap) * pimp_turb;
        }
        else
          pimp = pimp_lam;

        /* Compute pimp for rough wall */
        if (icodcl_vel[f_id] == CS_BC_ROUGH_WALL_MODELLED)
          pimp = distbf*uk/(sqrcmu*xkappa*ydep*ydep) * cfnne / cfnnk;

        /* TODO transform it, it is only to be fully equivalent */
        const cs_real_t qimp = - pimp * hint;

        cs_boundary_conditions_set_neumann_scalar(coefa_omg[f_id],
                                                  cofaf_omg[f_id],
                                                  coefb_omg[f_id],
                                                  cofbf_omg[f_id],
                                                  qimp,
                                                  hint);

      }

      /* If defined set Dirichlet condition for the Lagrangian time scale */

      if (f_tlag != nullptr) {

        cs_real_t *coefa_tlag = f_tlag->bc_coeffs->a;
        cs_real_t *coefb_tlag = f_tlag->bc_coeffs->b;
        cs_real_t *cofaf_tlag = f_tlag->bc_coeffs->af;
        cs_real_t *cofbf_tlag = f_tlag->bc_coeffs->af;

        if (cs_glob_wall_functions->iwallf == CS_WALL_F_DISABLED)
          /* No wall functions forced by user */
          pimp = 0.;
        else {
          /* Use of wall functions */
          if (iuntur == 1) {

            if (icodcl_vel[f_id] == CS_BC_WALL_MODELLED)
              pimp = cfnnk / (cfnne * uk) * cl / sqrcmu * xkappa
                * (dplus * visclc / (romc * uk) + rough_d);
            else if (icodcl_vel[f_id] == CS_BC_ROUGH_WALL_MODELLED)
              pimp = cfnnk / (cfnne * uk) * cl / sqrcmu * xkappa * rough_d;

          }
          else
            pimp = 0.;
        }

        cs_boundary_conditions_set_dirichlet_scalar(coefa_tlag[f_id],
                                                    cofaf_tlag[f_id],
                                                    coefb_tlag[f_id],
                                                    cofbf_tlag[f_id],
                                                    pimp,
                                                    hint,
                                                    cs_math_infinite_r);
      }
    }

    /* Boundary conditions on the Spalart Allmaras turbulence model
       ============================================================ */

    else if (model == CS_TURB_SPALART_ALLMARAS) {

      /* Dirichlet Boundary Condition on nusa
         ------------------------------------ */

      cs_real_t *coefa_nusa = f_nusa->bc_coeffs->a;
      cs_real_t *coefb_nusa = f_nusa->bc_coeffs->b;
      cs_real_t *cofaf_nusa = f_nusa->bc_coeffs->af;
      cs_real_t *cofbf_nusa = f_nusa->bc_coeffs->bf;

      if (icodcl_vel[f_id] == CS_BC_WALL_MODELLED) {
        cs_real_t pimp = 0.;
        /* Note: nusa is zero at the wall */
        cs_real_t hint = visclc / distbf / cs_turb_csasig;

        cs_boundary_conditions_set_dirichlet_scalar(coefa_nusa[f_id],
                                                    cofaf_nusa[f_id],
                                                    coefb_nusa[f_id],
                                                    cofbf_nusa[f_id],
                                                    pimp,
                                                    hint,
                                                    cs_math_infinite_r);
      }
      else if (icodcl_vel[f_id] == CS_BC_ROUGH_WALL_MODELLED) {

        const cs_real_t *cvara_nusa = f_nusa->val_pre;

        /* FIXME is it the sand grain roughness or the length scale as here? */
        const cs_real_t dsa0 = rough_d;
        const cs_real_t hint
          = (visclc + eqp_nusa->idifft * cvara_nusa[c_id] * romc * dsa0
             / (distbf + dsa0) ) / distbf / cs_turb_csasig;

        /* If we have a rough wall then:
           nusa_wall*(1- I'F/d0)=nusa_I'
           which is a Robin type BC */

        coefa_nusa[f_id] = 0.0;
        coefb_nusa[f_id] = dsa0 / (dsa0 + distbf);

        cofaf_nusa[f_id] = 0.0;
        cofbf_nusa[f_id] = hint * distbf / (dsa0 + distbf);

      }

    }

    /* Save for future use or post-processing */
    byplus[f_id] = yplus;
    bdplus[f_id] = dplus;
    bpro_ustar[f_id] = uet;
    /* Save yplus if post-processed or condensation modelling */
    if (f_yplus != nullptr)
      yplbr[f_id] = yplus;

    /* FIXME note taken into account yet in cs_wall_functions_scalar, cfnns */
    bcfnns[f_id] = (icodcl_vel[f_id] == CS_BC_WALL_MODELLED) ? 1.0 : cfnns;
    bdlmo[f_id] = dlmo;
    bpro_uk[f_id] = uk;

  } /* End of loop over faces */

  /* internal coupling */
  /* Update exchange coef. in coupling entity of current field */
  if (eqp_vel->icoupl > 0)
    cs_ic_field_set_exchcoeff(vel, h_int_tot);

  /* Boundary conditions on the other scalars
     (Specific treatment for the variances of the scalars next to walls:
     see cs_boundary_condition_set_coeffs)
     =================================================================== */

  for (int fld_id = 0; fld_id < n_fields; fld_id++) {

    cs_field_t *f_scal = cs_field_by_id(fld_id);

    if (!(f_scal->type & CS_FIELD_VARIABLE))
      continue;
    if (f_scal->get_key_int(keysca) <= 0)
      continue;

    const int iscavr = f_scal->get_key_int(kscavr);

    if (iscavr <= 0) {

      if (f_scal->dim == 1) {
        _cs_boundary_conditions_set_coeffs_turb_scalar
          (f_scal, isvhb, iwf_configured, f_th, byplus, bdplus,
           bpro_uk, bpro_ustar, bcfnns, bdlmo, hbord,
           theipb, &tetmax, &tetmin, &tplumx, &tplumn);
      }

      /* Vector field */
      else {
        _cs_boundary_conditions_set_coeffs_turb_vector(f_scal,
                                                       byplus,
                                                       bdplus,
                                                       bpro_uk);
      }
    }

  }

  cs_gnum_t n_per_layer[3] = { (cs_gnum_t)nlogla,
                               (cs_gnum_t)nsubla,
                               (cs_gnum_t)iuiptn };
  cs_parall_counter(n_per_layer, 3);

  if (cs_glob_rank_id > -1) {

    if (f_th != nullptr) {
      cs_parall_min_scalars(uetmin, ukmin, yplumn,
                            tetmin, tplumn, dlmomin);
      cs_parall_max_scalars(uetmax, ukmax, yplumx,
                            tetmax, tplumx, dlmomax);
    }
    else {
      cs_parall_min_scalars(uetmin, ukmin, yplumn);
      cs_parall_max_scalars(uetmax, ukmax, yplumx);
    }
  }

  CS_FREE(byplus);
  CS_FREE(_buk);
  CS_FREE(buet);
  CS_FREE(bcfnns_loc);
  CS_FREE(bdplus);
  CS_FREE(bdlmo);

  /* Logging
     ======= */

  /* Remark: so as not to encumber logs when only a few y+ values are not
     correct, the message is produced only at the 2 first and last time steps,
     or if the verbosity is  >= 2.
     We also indicate the number of the last time step at which y+ outside
     admissible bounds was encountered. */

  cs_real_t ypluli = cs_glob_wall_functions->ypluli;

  if (eqp_vel->verbosity >= 0) {

    bool log_is_active = cs_log_default_is_active();
    if (eqp_vel->verbosity >= 2)
      log_is_active = true;

    bool warn_refine = false;

    if (   (model == CS_TURB_NONE && n_per_layer[0] != 0)
        ||  (is_v2f && n_per_layer[0] != 0)
        || ((is_k_eps || order == CS_TURB_SECOND_ORDER) && n_per_layer[1] > 0))
      _ntlast = nt_cur;

    if (  (_ntlast == nt_cur && _iaff < 2)
        || (_ntlast >= 0 && nt_cur >= nt_max-1)
        || (_ntlast == nt_cur && eqp_vel->verbosity >= 2)) {
      _iaff = _iaff + 1;
      warn_refine = true;
    }

    if (log_is_active || warn_refine) {

      cs_log_printf
        (CS_LOG_DEFAULT,
         _("\n"
           "  ** Boundary conditions for walls\n"
           "     -----------------------------\n\n"));
      cs_log_separator(CS_LOG_DEFAULT);
      cs_log_printf
        (CS_LOG_DEFAULT,
         _("                                         Minimum     Maximum\n"));
      cs_log_separator(CS_LOG_DEFAULT);
      cs_log_printf
        (CS_LOG_DEFAULT,
         _("   Friction velocity        uet   : %12.5e %12.5e\n"
           "   Friction velocity        uk    : %12.5e %12.5e\n"
           "   Dimensionless distance   yplus : %12.5e %12.5e\n"),
         uetmin, uetmax, ukmin, ukmax, yplumn, yplumx);

      if (f_th != nullptr) {
        cs_log_printf
          (CS_LOG_DEFAULT,
           _("   Friction thermal sca.    tstar : %12.5e %12.5e\n"
             "   Dim-less thermal sca.    tplus : %12.5e %12.5e\n"),
           tetmin, tetmax, tplumn, tplumx);
        if (   iwalfs == CS_WALL_F_S_MONIN_OBUKHOV
            || iwalfs == CS_WALL_F_S_LOUIS)
          cs_log_printf
            (CS_LOG_DEFAULT,
             _("   Inverse Monin-Ob. length dlmo  : %12.5e %12.5e\n"),
             dlmomin, dlmomax);
      }

      cs_log_printf
        (CS_LOG_DEFAULT,
         _("   ------------------------------------------------------\n"
           "   Nb of reversals of the velocity at the wall: %llu\n"
           "   Nb of faces within the viscous sub-layer   : %llu\n"
           "   Total number of wall faces                 : %llu\n"
           "------------------------------------------------------------\n"),
         (unsigned long long)n_per_layer[2],
         (unsigned long long)n_per_layer[1],
         (unsigned long long)(n_per_layer[1] + n_per_layer[0]));

    }

    if (warn_refine) {

      bool need_close = false;

      if (model == CS_TURB_NONE) {
        cs_log_printf
          (CS_LOG_DEFAULT,
           _("@\n"
             "@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@\n"
             "@\n"
             "@ @@ Warning: mesh too coarse at the wall\n"
             "@    ========\n"
             "@    The mesh does not seem to be refined enough at the wall\n"
             "@      to be able to run a laminar simulation.\n"
             "@\n"
             "@    The last time step at which too large values for the\n"
             "@      dimensionless distance to the wall (yplus) have been\n"
             "@      observed is the time step %d\n"
             "@\n"
             "@    The minimum value for yplus must be lower than the\n"
             "@      limit value 'ypluli' = %14.5e\n"
             "@\n"
             "@    Visualize the distribution of yplus at the wall\n"
             "@      (with ParaView for example) to conclude on\n"
             "@      the way the results quality might be affected.\n"),
           _ntlast, ypluli);
        need_close = true;
      }

      if (is_v2f) {
        cs_log_printf
          (CS_LOG_DEFAULT,
           _("@\n"
             "@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@\n"
             "@\n"
             "@ @@ Warning: mesh too coarse at the wall\n"
             "@    ========\n"
             "@    The mesh does not seem to be refined enough at the wall\n"
             "@      to be able to run a v2f simulation\n"
             "@      (phi-fbar or BL-v2/k)\n"
             "@\n"
             "@    The last time step at which too large values for the\n"
             "@      dimensionless distance to the wall (yplus) have been\n"
             "@      observed is the time step %10d\n"
             "@\n"
             "@    The minimum value for yplus must be lower than the\n"
             "@      limit value 'ypluli' = %14.5e\n"
             "@\n"
             "@    Visualize the distribution of yplus at the wall\n"
             "@      (with ParaView for example) to conclude on\n"
             "@      the way the results quality might be affected.\n"),
           _ntlast, ypluli);
        need_close = true;
      }

      /* No warnings in EBRSM */
      if (   (is_k_eps && model != CS_TURB_K_EPSILON_LS)
          || model == CS_TURB_RIJ_EPSILON_LRR
          || model == CS_TURB_RIJ_EPSILON_SSG
          || model == CS_TURB_RIJ_OMEGA) {
        cs_log_printf
          (CS_LOG_DEFAULT,
           _("@\n"
             "@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@\n"
             "@\n"
             "@ @@ Warning: mesh too fine at the wall\n"
             "@    ========\n"
             "@    The mesh seems to be too fine at the wall to use\n"
             "@      a high-Reynolds turbulence model.\n"
             "@\n"
             "@    The last time step at which too small values for the\n"
             "@      dimensionless distance to the wall (yplus) have been\n"
             "@      observed is the time step %10d\n"
             "@\n"
             "@    The minimum value for yplus must be greater than the\n"
             "@      limit value 'ypluli' = %14.5e\n"
             "@\n"
             "@    Visualize the distribution of yplus at the wall\n"
             "@      (with ParaView for example) to conclude on\n"
             "@      the way the results quality might be affected.\n"),
           _ntlast, ypluli);
        need_close = true;
      }

      if (   eqp_vel->verbosity < 2
          && (   model !=  CS_TURB_RIJ_EPSILON_EBRSM
              && model !=  CS_TURB_K_EPSILON_LS)) {
        cs_log_printf
          (CS_LOG_DEFAULT,
           _("@\n"
             "@    This warning is only printed at the first two\n"
             "@    occurences of the problem and at the last time step\n"
             "@    of the calculation. The vanishing of the message does\n"
             "@    not necessarily mean the vanishing of the problem.\n"
             "@\n"
             "@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@\n"
             "@\n"));
        need_close = false;
      }

      if (need_close) {
        cs_log_printf
          (CS_LOG_DEFAULT,
           _("@\n"
             "@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@\n"
             "@\n"));
      }

    }
  }
}

/*----------------------------------------------------------------------------*/
