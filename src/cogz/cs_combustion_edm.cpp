/*============================================================================
 * * EDM (eddy dissipation model) gas combustion model.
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

#include <assert.h>
#include <stdio.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>

/*----------------------------------------------------------------------------
 * Local headers
 *----------------------------------------------------------------------------*/

#include "bft/bft_error.h"
#include "bft/bft_printf.h"

#include "base/cs_array.h"
#include "base/cs_array_reduce.h"
#include "base/cs_base.h"
#include "base/cs_dispatch.h"
#include "cdo/cs_equation_param.h"
#include "base/cs_field.h"
#include "base/cs_field_default.h"
#include "base/cs_field_pointer.h"
#include "base/cs_physical_constants.h"
#include "base/cs_log.h"
#include "base/cs_math.h"
#include "base/cs_parall.h"
#include "base/cs_physical_properties.h"
#include "base/cs_restart.h"
#include "base/cs_restart_default.h"
#include "mesh/cs_mesh.h"
#include "rayt/cs_rad_transfer.h"
#include "turb/cs_turbulence_model.h"

#include "pprt/cs_combustion_model.h"
#include "pprt/cs_physical_model.h"

#include "cogz/cs_combustion_gas.h"
#include "cogz/cs_combustion_boundary_conditions.h"
#include "cogz/cs_combustion_ht_convert.h"

/*----------------------------------------------------------------------------
 * Header for the current file
 *----------------------------------------------------------------------------*/

#include "cogz/cs_combustion_gas.h"
#include "cogz/cs_combustion_edm.h"

/*----------------------------------------------------------------------------*/

/*=============================================================================
 * Additional Doxygen documentation
 *============================================================================*/

/*!
  \file cs_combustion_edm.cpp
        Eddy dissipation model gas combustion model.
*/

/*----------------------------------------------------------------------------*/

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*=============================================================================
 * Macro definitions
 *============================================================================*/

/*============================================================================
 * Type definitions
 *============================================================================*/

/*============================================================================
 * Static global variables
 *============================================================================*/

/*============================================================================
 * Global variables
 *============================================================================*/

/*============================================================================
 * Prototypes for functions intended for use only by Fortran wrappers.
 * (descriptions follow, with function bodies).
 *============================================================================*/

/*============================================================================
 * Private function definitions
 *============================================================================*/

/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*=============================================================================
 * Public function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Initialize specific fields for the EDM combustion model.
*/
/*----------------------------------------------------------------------------*/

void
cs_combustion_edm_fields_init(void)
{
  // Only when not a restart
  if (cs_restart_present())
    return;

  // Local variables

  const cs_lnum_t n_cells_ext = cs_glob_mesh->n_cells_with_ghosts;

  cs_real_t yo_0 = 0.232;
  cs_real_t yi_0 = 1 - yo_0;

  cs_combustion_gas_model_t *cm = cs_glob_combustion_gas_model;
  cs_real_t *y_f = cm->ym[0]->val;
  cs_real_t *y_o = cm->ym[1]->val;
  cs_real_t *y_p = cm->ym[2]->val;
  cs_real_t *y_inert = cm->inert->val;

  cs_real_t coefg[CS_COMBUSTION_GAS_MAX_GLOBAL_SPECIES];
  for (int igg = 0; igg < CS_COMBUSTION_GAS_MAX_GLOBAL_SPECIES; igg++)
    coefg[igg] = 0;

  // Mass fraction of fuel
  cs_array_real_set_scalar(n_cells_ext, 0.0, y_f);

  // Mass fraction of ox
  cs_array_real_set_scalar(n_cells_ext, yo_0, y_o);

  // Mass fraction of products
  cs_array_real_set_scalar(n_cells_ext, 0.0, y_p);

  // Mass fraction of inert
  cs_array_real_set_scalar(n_cells_ext, yi_0, y_inert);

  // Mixture enthalpy
  if (cm->type % 5 == 1) {
    // mixture temperature: air at tinitk
    cs_real_t tinitk = cs_glob_fluid_properties->t0;

    // Air enthalpy at tinitk
    coefg[0] = 0.;
    coefg[1] = 0.232;
    coefg[2] = 0.;
    cs_real_t hair = cs_combustion_t_to_h_with_inert(coefg, 1-0.232, tinitk);

    cm->hinoxy = hair;

    // Mixture enthalpy
    cs_real_t *cvar_scalt = CS_F_(h)->val;
    cs_array_real_set_scalar(n_cells_ext, hair, cvar_scalt);
  }

  // Heat release rate
  cs_array_real_set_scalar(n_cells_ext, 0.0, cm->hrr->val);

  // Reactive source term
   cs_array_real_set_scalar(n_cells_ext, 0.0, cm->omgc->val);
}

/*----------------------------------------------------------------------------*/
/*
 * \brief Compute physical properties for EDM combustion model.
 *
 * \param[in, out]   mbrom    filling indicator of romb
 */
/*----------------------------------------------------------------------------*/

void
cs_combustion_edm_physical_prop(int  *mbrom)
{
  static int n_calls = 0;  // Count calls
  n_calls++;

  cs_dispatch_context ctx;
  cs_host_context &ctx_h = static_cast<cs_host_context&>(ctx);

  const cs_lnum_t n_cells = cs_glob_mesh->n_cells;

  cs_combustion_gas_model_t *cm = cs_glob_combustion_gas_model;

  bool update_rho = false;
  if (n_calls > 1 || cs_restart_get_field_read_status(CS_F_(rho)->id) == 1)
    update_rho = true;

  /* Initializations
     --------------- */

  // Allocate temporary arrays
  cs_real_t srrom = cm->srrom;

  const cs_real_t pther = cs_glob_fluid_properties->pther;

  const cs_real_t wmolg[3] = {cm->wmolg[0], cm->wmolg[1], cm->wmolg[2]};

  // Get variables and coefficients
  cs_real_t *y_f = cm->ym[0]->val;
  cs_real_t *y_o = cm->ym[1]->val;
  cs_real_t *y_p = cm->ym[2]->val;
  cs_real_t *y_inert = cm->inert->val;
  cs_real_t w_inert = 0.028;

  cs_field_t *f_wmol = cs_field_try("algo:wm");
  cs_real_t *post_wmol = (f_wmol != nullptr) ? f_wmol->val : nullptr;

  // Mixture enthalpy
  cs_real_t *cvar_enth = CS_F_(h)->val;
  // Mixture temperature
  cs_real_t *cpro_temp = CS_F_(t)->val;

  cs_real_t *cpro_rho = CS_F_(rho)->val;

  ctx_h.parallel_for(n_cells, [=] CS_F_HOST (cs_lnum_t c_id) {
    // Ensure mass fractions are positive
    y_f[c_id] = cs::max(0.0, y_f[c_id]);
    y_o[c_id] = cs::max(0.0, y_o[c_id]);
    y_p[c_id] = cs::max(0.0, y_p[c_id]);

    // Tentatively calculate inert fraction and ensure it is also positive
    cs_real_t temp_y_inert = 1.0 - (y_f[c_id] + y_o[c_id] + y_p[c_id]);
    temp_y_inert = cs::max(0.0, temp_y_inert);

    // Normalize all four species to ensure their sum is exactly 1
    cs_real_t sum = y_f[c_id] + y_o[c_id] + y_p[c_id] + temp_y_inert;

    if (sum > 1e-12) { // Avoid division by zero
      const cs_real_t inv_sum = 1.0 / sum;
      y_f[c_id]     *= inv_sum;
      y_o[c_id]     *= inv_sum;
      y_p[c_id]     *= inv_sum;
      y_inert[c_id] = temp_y_inert * inv_sum;
    }
    else {
      // In case of a sum of zero (unlikely but safe to handle)
      y_f[c_id]     = 0.0;
      y_o[c_id]     = 0.0;
      y_p[c_id]     = 0.0;
      y_inert[c_id] = 1.0; // Default to pure inert
    }

    cs_real_t coefg[CS_COMBUSTION_GAS_MAX_GLOBAL_SPECIES];

    coefg[0] = y_f[c_id];
    coefg[1] = y_o[c_id];
    coefg[2] = y_p[c_id];

    cs_real_t massm =   y_f[c_id] / wmolg[0] + y_o[c_id] / wmolg[1]
                      + y_p[c_id] / wmolg[2] + y_inert[c_id]/w_inert;

    massm = 1./massm;

    if (post_wmol != nullptr)
      post_wmol[c_id] = massm;

    // TODO: add inert
    cpro_temp[c_id] = cs_combustion_h_to_t_with_inert(coefg,
                                                      y_inert[c_id],
                                                      cvar_enth[c_id]);

    //hrr[c_id] = omegc[c_id] * cm->pcigas * volume[c_id];
    if (update_rho) {
      cpro_rho[c_id] =  srrom * cpro_rho[c_id]
                       +  (1 - srrom) * massm * pther
                       / (cs_physical_constants_r * cpro_temp[c_id]);
    }

  });

  /* In case the radiative fraction model is activated : */
  if (cm->chi_r > 0) {
    if (cm->rte_correc < 0) {
      cm->rte_correc = 1.0;
    }
    cs_real_t c_max = 100.;
    cs_real_t c_min = 0.1;
    if (cm->kfst_sum > 1e-20) {
      cm->rte_correc = 0.9 * cm->rte_correc
        + 0.1 * cs::min(c_max, cs::max(c_min, cm->radq_sum / cm->kfst_sum));
    }
    // Reset sum of radiative terms on the global structure
    cm->radq_sum = 0.;
    cm->kfst_sum = 0.;
  }

  // TODO: change diffusion for yf and yo
  // base this on cs_user_physical_prop_compressible as example
  //
  // fill post processing arrays if needed (algo::hrr, algo::omega)
#if 0
  cs_real_t *post_hrr = cs_field_by_name_try("algo::hrr")->val;
  if (post_hrr != nullptr) {
    ctx_h.parallel_for(n_cells, [=] CS_F_HOST (cs_lnum_t c_id) {
      post_hrr[c_id] = hrr[c_id];
    });
  }

  cs_real_t *post_omega = cs_field_by_name_try("algo::omega")->val;
  if (post_omega != nullptr) {
    ctx_h.parallel_for(n_cells, [=] CS_F_HOST (cs_lnum_t c_id) {
      post_omega[c_id] = omegc[c_id];
    });
  }
#endif

  /* Update boundary density */
  cs_combustion_boundary_conditions_density();
  const cs_lnum_t n_b_faces = cs_glob_mesh->n_b_faces;
  const cs_lnum_t *b_face_cells = cs_glob_mesh->b_face_cells;

  /* Update face values of mass fractions */
  for (int igg = 0; igg < cm->n_gas_species; igg++) {
    cs_real_t *cpro_ymgg = cm->ym[igg]->val;
    cs_real_t *bsval = cm->bym[igg]->val;
    ctx_h.parallel_for(n_b_faces, [=] CS_F_HOST (cs_lnum_t face_id) {
      cs_lnum_t cell_id = b_face_cells[face_id];
      bsval[face_id] = cpro_ymgg[cell_id];
    });
  }

  ctx.wait();
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute source terms for premixed flame EDM combustion model.
 *
 * \param[in]      f_sc          pointer to scalar field
 * \param[in,out]  smbrs         explicit right hand side
 * \param[in,out]  rovsdt        implicit terms
 */
/*----------------------------------------------------------------------------*/

void
cs_combustion_edm_source_terms(cs_field_t  *f_sc,
                               cs_real_t    smbrs[],
                               cs_real_t    rovsdt[])
{
  const cs_combustion_gas_model_t *cm = cs_glob_combustion_gas_model;

  if (f_sc != cm->ym[0] && f_sc != cm->ym[1] && f_sc!= cm->ym[2])
    return;

  cs_real_t *y_f = cm->ym[0]->val;
  cs_real_t *y_o = cm->ym[1]->val;
  cs_real_t *y_p = cm->ym[2]->val;

  const cs_equation_param_t *eqp = cs_field_get_equation_param_const(f_sc);
  if (eqp->verbosity >= 1)
    bft_printf(_("Source terms for variable %s\n\n"), f_sc->name);

  const cs_lnum_t n_cells = cs_glob_mesh->n_cells;
  const cs_lnum_t n_cells_ext = cs_glob_mesh->n_cells_with_ghosts;

  // Get variables and coefficients

  const cs_real_t *crom = CS_F_(rho)->val;
  const cs_real_t *volume = cs_glob_mesh_quantities->cell_vol;

  const cs_real_t *cvara_k = nullptr;
  const cs_real_t *cvara_ep = nullptr;
  const cs_real_t *cvara_omg = nullptr;
  const cs_real_6_t *cvara_rij = nullptr;

  const cs_real_t wmolg[3] = {cm->wmolg[0], cm->wmolg[1], cm->wmolg[2]};

  cs_real_t *omgc = cm->omgc->val;

  cs_host_context ctx;
  cs_host_context &ctx_h = static_cast<cs_host_context&>(ctx);

  /* TODO: verify value */
  cs_real_t nu_st = cm->st_coef[1] * wmolg[1]/wmolg[0];

  /* Case fuel */
  if (f_sc == cm->ym[0]) {
    cs_array<cs_real_t> w1;

  /* Previous time step values (val_pre) */
    if (   cs_glob_turb_model->itytur == 2
        || cs_glob_turb_model->itytur == 5) {
      cvara_k = CS_F_(k)->val_pre;
      cvara_ep = CS_F_(eps)->val_pre;
    }

    /* TODO: check if the formula is the same for characteristic time */
    else if (cs_glob_turb_model->itytur == 3) {
      cvara_rij = (const cs_real_6_t *)(CS_F_(k)->val);
      cvara_ep = CS_F_(eps)->val;

      w1 = cs_array<cs_real_t>(n_cells_ext, CS_ALLOC_HOST);
      ctx_h.parallel_for(n_cells, [=] CS_F_HOST (cs_lnum_t c_id) {
        w1[c_id] = 0.5 * cs_math_6_trace(cvara_rij[c_id]);
      });
      cvara_k = w1.data();
    }

    else if (cs_glob_turb_model->model == CS_TURB_K_OMEGA) {
      cvara_k = CS_F_(k)->val;
      cvara_omg = CS_F_(omg)->val;

      const cs_real_t cmu = cs_turb_cmu;
      w1 = cs_array<cs_real_t>(n_cells_ext, CS_ALLOC_HOST);
      ctx_h.parallel_for(n_cells, [=] CS_F_HOST (cs_lnum_t c_id) {
        w1[c_id] = cmu * cvara_k[c_id]* cvara_omg[c_id];
      });
      cvara_ep = w1.data();
    }

    // TODO: optimize (group) loops if possible

    const cs_real_t epzero = cs_math_epzero;

    const cs_real_t a = 4.0;
    const cs_real_t b = 0.5;
    const cs_real_t eps_prod = 1e-6;
    cs_real_t *hrr = (cm->hrr != nullptr) ? cm->hrr->val : nullptr;

    ctx_h.parallel_for(n_cells, [=] CS_F_HOST (cs_lnum_t c_id) {
      if (cvara_k[c_id] > epzero && cvara_ep[c_id] > epzero) {
        cs_real_t mix_rate = crom[c_id] * cvara_ep[c_id] / cvara_k[c_id];

        cs_real_t omega_f = a * mix_rate
                              * cs::min(y_f[c_id], y_o[c_id] / nu_st);

        // Not used
        cs_real_t omega_p = b * mix_rate
                              * cs::max(y_p[c_id], eps_prod);

        cs_real_t st;

        st = omega_f; // cs::min(omega_f, omega_p);

        smbrs[c_id] = smbrs[c_id] - volume[c_id] * st;
        omgc[c_id] = st;
        if (hrr != nullptr)
          hrr[c_id] = omgc[c_id] * volume[c_id] * cm->pcigas;
      }
    });
  } /* Oxy. source term */

  else if (f_sc==cm->ym[1]) {
    ctx_h.parallel_for(n_cells, [=] CS_F_HOST (cs_lnum_t c_id) {
      smbrs[c_id] += - nu_st * omgc[c_id] * volume[c_id];
    });
  } /* Prod. source term */

  else if (f_sc==cm->ym[2]) {
    ctx_h.parallel_for(n_cells, [=] CS_F_HOST (cs_lnum_t c_id) {
      smbrs[c_id] += (1 + nu_st) * omgc[c_id] * volume[c_id];
    });
  }

  ctx.wait();
}

/*----------------------------------------------------------------------------*/
