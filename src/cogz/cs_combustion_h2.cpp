/*============================================================================
 * Useful user functions
 *============================================================================*/

/* VERS */

/*
  This file is part of code_saturne, a general-purpose CFD tool.

  Copyright (C) 1998-2024 EDF S.A.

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
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "cdo/cs_domain.h"
#include "base/cs_field_pointer.h"
#include "base/cs_field_operator.h"
#include "base/cs_halo.h"
#include "base/cs_gas_mix.h"
#include "base/cs_math.h"
#include "mesh/cs_mesh.h"
#include "base/cs_physical_constants.h"
#include "turb/cs_turbulence_model.h"

/*----------------------------------------------------------------------------
 * Local headers
 *----------------------------------------------------------------------------*/

#include "cogz/cs_combustion_h2.h"

/*=============================================================================
 * Local Type Definitions
 *============================================================================*/

namespace cs {
namespace comb_h2 {

/*============================================================================
* Static global variables
*============================================================================*/

static model _comb_h2;

/*============================================================================
* Class methods
*============================================================================*/

/*--------------------------------------------------------------------------*/
/*!
 * \brief Initialize values in H2 model
 */
/*--------------------------------------------------------------------------*/

void
model::init()
{
  const cs_lnum_t n_cells = cs_glob_mesh->n_cells;
  const cs_lnum_t n_cells_ext = cs_glob_mesh->n_cells_with_ghosts;

  _burn = cs_array<int>(n_cells, cs_alloc_mode);
  _front = cs_array<int>(n_cells_ext, cs_alloc_mode);

  _varc = cs_array<cs_real_t>(n_cells_ext, cs_alloc_mode);
  _y0 = cs_array<cs_real_t>(n_cells, cs_alloc_mode);
  _yvap0 = cs_array<cs_real_t>(n_cells, cs_alloc_mode);
  _T0 = cs_array<cs_real_t>(n_cells, cs_alloc_mode);
  _dmh2dt = cs_array<cs_real_t>(n_cells, cs_alloc_mode);

  auto y_h2 = get_y_h2_view();
  auto y_vap = get_y_vap_view();

  cs::parallel_for(n_cells, CS_LAMBDA (cs_lnum_t c_id) {
    _burn[c_id] = 0;
    _front[c_id] = 0;

    _varc[c_id] = 0.;
    _y0[c_id] = y_h2[c_id];
    _yvap0[c_id] = y_vap[c_id];
    _T0[c_id] = 0.;
    _dmh2dt[c_id] = 0.;
  });
  cs::wait();

  _initialized = true;
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Compute the source terms for the combustion reaction
 */
/*--------------------------------------------------------------------------*/

void
model::compute_source_terms
(
  cs_real_t xc,
  cs_real_t yc,
  cs_real_t zc,
  cs_real_t radius
)
{
  const cs_mesh_t *mesh = cs_glob_domain->mesh;
  const cs_mesh_quantities_t *mq = cs_glob_domain->mesh_quantities;
  const cs_lnum_t n_cells = mesh->n_cells;
  const cs_lnum_t n_cells_ext = mesh->n_cells_with_ghosts;

  auto cvar_dm    = _dmh2dt.view_1d();
  auto cvar_varc  = _varc.view_1d();
  auto cvar_burn  = _burn.view_1d();
  auto cvar_y0    = _y0.view_1d();
  auto cvar_yvap0 = _yvap0.view_1d();
  auto cvar_T0    = _T0.view_1d();

  const cs_real_3_t *xyzcen = (const cs_real_3_t *)mq->cell_cen;
  const cs_real_t  *cell_vol = mq->cell_vol;
  cs_lnum_t nfabor   = mesh->n_b_faces;
  cs_lnum_t *ifabor = mesh->b_face_cells;

  const cs_real_t dt = cs_glob_time_step->dt[0];

  cs_real_t pther = cs_glob_fluid_properties->pther;
  const cs_real_t sqrt_patm_ov_pther = sqrt(101325./pther);
  const cs_real_t pow02_pther_ov_patm = pow(pther/101325., 0.2);

  cs_gas_mix_species_prop_t s_o2, s_h2;
  cs_gas_mix_species_prop_t s_h2o_g;
  int k_id = cs_field_key_id("gas_mix_species_prop");
  const auto mix_mol_mas = cs_field("mix_mol_mas")->get_val_s();

  /* Hydrogen mass fraction scalar field (y_h2) */
  cs_field_t *fscal = cs_field(_h2_f_id);
  const auto cvar_yh2 = fscal->get_val_s();
  fscal->get_key_struct(k_id, &s_h2);
  const cs_real_t Mk_h2  = s_h2.mol_mas;

  /* Steam mass fraction scalar field (y_h2o_g) */
  fscal = cs_field_try(_yvap_f_id);
  fscal->get_key_struct(k_id, &s_h2o_g);
  const cs_real_t Mk_h2o_g  = s_h2o_g.mol_mas;

  /* Oxygen mass fraction scalar field (y_o2) */
  fscal = cs_field_try(_o2_f_id);
  const auto cvar_yo2 = fscal->get_val_s();
  fscal->get_key_struct(k_id, &s_o2);
  const cs_real_t Mk_o2  = s_o2.mol_mas;

  cs_span<cs_real_t> cvara_k;
  cs_span<cs_real_t> cvara_ep;
  cs_span<cs_real_t> cvara_omg;
  cs_span_2d<cs_real_t> cvara_rij;

  cs_dispatch_context ctx;
  cs_alloc_mode_t amode = ctx.alloc_mode();

  cs_array<cs_real_t> w1;

  if (cs::any_eq(cs_glob_turb_model->itytur, 2, 5)) {
    cvara_k = CS_F_(k)->get_val_s(1);
    cvara_ep = CS_F_(eps)->get_val_s(1);
  }
  else if (cs_glob_turb_model->itytur == 3) {
    cvara_rij = CS_F_(rij)->get_val_t(1);
    cvara_ep = CS_F_(eps)->get_val_s(1);

    w1 = cs_array<cs_real_t>(n_cells_ext, amode);
    ctx.parallel_for(n_cells, [=] CS_F_HOST (cs_lnum_t c_id) {
      w1[c_id] = 0.5 * cs_math_6_trace(cvara_rij.sym_tensor(c_id));
    });
    cvara_k = w1.view();
  }
  else if (cs_glob_turb_model->model == CS_TURB_K_OMEGA) {
    cvara_k = CS_F_(k)->get_val_s(1);
    cvara_omg = CS_F_(omg)->get_val_s(1);

    const cs_real_t cmu = cs_turb_cmu;
    w1 = cs_array<cs_real_t>(n_cells_ext, amode);
    ctx.parallel_for(n_cells, [=] CS_F_HOST (cs_lnum_t c_id) {
      w1[c_id] = cmu * cvara_k[c_id]* cvara_omg[c_id];
    });
    cvara_ep = w1.view();
  }

  const model_type model_comb = _comb_h2.model_choice();

  const cs_real_t tau = 0.01;
  const cs_real_t eps = 0.1;
  cs_real_t coeff = 2*Mk_h2 / Mk_o2;
  const cs_real_t cebu = 3.5;

  // Flamme front location
  tag_flame_front_cells();

  cs_array_2d<cs_real_t> grad_varc;
  if (model_comb == model_type::TFC){
    grad_varc = cs_array_2d<cs_real_t>(n_cells_ext, 3, amode);
    // TODO: Replace with direct gradient ? (array, not field...)
    cs_field_gradient_scalar(cs_field_by_name("varc"),
                             false,
                             1,
                             grad_varc.data<cs_real_3_t>());
  }

  constexpr cs_real_t h2_threshold = 0.42;
  constexpr cs_real_t pref = 101325.; // 1 atm

  // Mass source term computation
  const cs_real_t r2 = radius * radius;
  auto cpro_rho = CS_F_(rho)->get_val_s();
  auto cpro_mu  = CS_F_(mu)->get_val_s();

  if (model_comb == model_type::TFC) {
    ctx.parallel_for(n_cells, CS_LAMBDA (cs_lnum_t c_id) {
      cvar_dm[c_id] = 0.;
      cs_real_t dmh2dt = 0.;
      cs_real_t xx2 = cs::pow2(xyzcen[c_id][0] - xc);
      cs_real_t yy2 = cs::pow2(xyzcen[c_id][1] - yc);
      cs_real_t zz2 = cs::pow2(xyzcen[c_id][2] - zc);
      cs_real_t yh2u, yh2b;

      // Ignition area : dmh2dt = yh2 / tau
      if (xx2 + yy2 + zz2 < r2){
        dmh2dt = cvar_yh2[c_id] / tau * cell_vol[c_id];
        cvar_dm[c_id] = dmh2dt;
        cvar_burn[c_id] = 1;
        // Progress variable c update
        yh2u = cvar_y0[c_id];
        yh2b = 0;
        if (cvar_yh2[c_id] > coeff * cvar_yo2[c_id]) // rich mix
          yh2b = cvar_yh2[c_id] - coeff * cvar_yo2[c_id];

        cvar_varc[c_id] = (cvar_yh2[c_id] - yh2u) / (yh2b - yh2u);
        cvar_varc[c_id] = cs::clamp(cvar_varc[c_id], 0., 1.);
      }
      else if (cvar_burn[c_id] > 0) {
        cs_real_t kturb = cvara_k[c_id];
        cs_real_t epsturb = cvara_ep[c_id];

        cs_real_t up = sqrt(2.*kturb/3.);
        cs_real_t lt = 0.37 * cs::pow3ov2(up) / epsturb;
        cs_real_t Le = 0.35;

        cs_real_t xvap0 = cvar_yvap0[c_id] / Mk_h2o_g * mix_mol_mas[c_id];
        cs_real_t xh2 = cvar_y0[c_id] / Mk_h2 * mix_mol_mas[c_id];

        // Sl computation
        cs_real_t a1 = 4.644e-4;
        cs_real_t a2 = -2.119e-3;
        cs_real_t a3 = 2.344e-3;
        cs_real_t a4 = 1.571;
        cs_real_t a5 = 3.839e-1;
        cs_real_t a6 = -2.21;

        if (xh2 > h2_threshold){
          a2 = 9.898e-4;
          a3 = -1.264e-3;
          a5 = -2.476e-1;
          a6 = -2.24;
        }

        cs_real_t sl_b = a1 + a2*(h2_threshold-xh2) + a3*cs::pow2(h2_threshold-xh2);
        cs_real_t sl_c = a4 + a5*(h2_threshold-xh2);

        cs_real_t Sl = sl_b * pow(cvar_T0[c_id], sl_c)
                     * exp(a6*xvap0) * sqrt_patm_ov_pther; // Liu Macfarlane correlation
        Sl = cs::max(0.01, Sl);
        cs_real_t Ret = cpro_rho[c_id] * up * lt / cpro_mu[c_id];

        cs_real_t St = Sl * (1 + 0.46/Le * pow(Ret, 0.25) * pow(up / Sl, 0.3)
                     * pow02_pther_ov_patm); // Dinkelacker correlation
        dmh2dt = cpro_rho[c_id] * St * cs_math_3_norm(grad_varc.vect(c_id))
               * cvar_y0[c_id]* cell_vol[c_id];

        cs_real_t min_frac = cs::min(cvar_yh2[c_id], coeff * cvar_yo2[c_id]);
        dmh2dt = cs::min(dmh2dt, cpro_rho[c_id] * min_frac * cell_vol[c_id] / dt); // cannot burn more h2 than present in the cell
        cvar_dm[c_id] = dmh2dt;
      }
    });
  }
  else {
    ctx.parallel_for(n_cells, CS_LAMBDA (cs_lnum_t c_id) {
      cvar_dm[c_id] = 0.;
      cs_real_t dmh2dt = 0.;
      cs_real_t xx2 = cs::pow2(xyzcen[c_id][0] - xc);
      cs_real_t yy2 = cs::pow2(xyzcen[c_id][1] - yc);
      cs_real_t zz2 = cs::pow2(xyzcen[c_id][2] - zc);
      cs_real_t yh2u, yh2b;

      // Ignition area : dmh2dt = yh2 / tau
      if (xx2 + yy2 + zz2 < r2){
        dmh2dt = cvar_yh2[c_id] / tau * cell_vol[c_id];
        cvar_dm[c_id] = dmh2dt;
        cvar_burn[c_id] = 1;
        // Progress variable c update
        yh2u = cvar_y0[c_id];
        yh2b = 0;
        if (cvar_yh2[c_id] > coeff * cvar_yo2[c_id]) // rich mix
          yh2b = cvar_yh2[c_id] - coeff * cvar_yo2[c_id];

        cvar_varc[c_id] = (cvar_yh2[c_id] - yh2u) / (yh2b - yh2u);
        cvar_varc[c_id] = cs::clamp(cvar_varc[c_id], 0., 1.);
      }
      else {
        cs_real_t epsturb = cvara_ep[c_id];
        cs_real_t kturb = cvara_k[c_id];
        dmh2dt = cebu * epsturb / kturb
               * cpro_rho[c_id] * cvar_varc[c_id] * (1 - cvar_varc[c_id])
               * cell_vol[c_id] * cvar_y0[c_id];

        cs_real_t min_frac = cs::min(cvar_yh2[c_id], coeff * cvar_yo2[c_id]);
        dmh2dt = cs::min(dmh2dt, cpro_rho[c_id] * min_frac * cell_vol[c_id] / dt); // cannot burn more h2 than present in the cell
        cvar_dm[c_id] = dmh2dt;
      }
    });
  }
  ctx.wait();

  // Special treatment at the interface to account for the poor resolution of turbulence dissipation
  ctx.parallel_for_b_faces(mesh, CS_LAMBDA (cs_lnum_t f_id) {
    cs_lnum_t c_id = ifabor[f_id];
    cs_real_t dmh2dt = 0.;
    if (model_comb == model_type::TFC) {
      cs_real_t xvap0 = cvar_yvap0[c_id] / Mk_h2o_g * mix_mol_mas[c_id];
      cs_real_t xh2 = cvar_y0[c_id] / Mk_h2 * mix_mol_mas[c_id];

      // Sl computation
      cs_real_t a1 = 4.644e-4;
      cs_real_t a2 = -2.119e-3;
      cs_real_t a3 = 2.344e-3;
      cs_real_t a4 = 1.571;
      cs_real_t a5 = 3.839e-1;
      cs_real_t a6 = -2.21;

      if (xh2 > 0.42){
        a2 = 9.898e-4;
        a3 = -1.264e-3;
        a5 = -2.476e-1;
        a6 = -2.24;
      }
      cs_real_t sl_b = a1 + a2*(0.42-xh2) + a3*cs::pow2(0.42-xh2);
      cs_real_t sl_c = a4 + a5*(0.42-xh2);

      cs_real_t Sl = sl_b * pow(cvar_T0[c_id], sl_c) * exp(a6*xvap0)
                   * sqrt_patm_ov_pther; // Liu Macfarlane correlation
      Sl = cs::max(0.01, Sl);
      dmh2dt = cpro_rho[c_id] * Sl * cs_math_3_norm(grad_varc.vect(c_id))
             * cvar_y0[c_id]* cell_vol[c_id];
    }
    else if (model_comb == model_type::EBU){
      dmh2dt = cebu * 0.1 * cpro_rho[c_id] * cvar_varc[c_id]
             * (1 - cvar_varc[c_id]) * cell_vol[c_id] * cvar_y0[c_id];
    }

    cs_real_t min_frac = cs::min(cvar_yh2[c_id], coeff * cvar_yo2[c_id]);
    // cannot burn more h2 than present in the cell
    dmh2dt = cs::min(dmh2dt, cpro_rho[c_id] * min_frac * cell_vol[c_id] / dt);
    cvar_dm[c_id] = dmh2dt;
  });

}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Tag cells which are within the flame front
 */
/*--------------------------------------------------------------------------*/

void
model::tag_flame_front_cells(void)
{
  const cs_lnum_t n_cells = cs_glob_mesh->n_cells;
  cs_lnum_t nfac   = cs_glob_mesh->n_i_faces;
  const cs_lnum_2_t *ifacel = (const cs_lnum_2_t *)cs_glob_mesh->i_face_cells;

  auto cvar_varc = _comb_h2.varc();
  auto cvar_burn = _comb_h2.burn();
  auto cvar_front = _comb_h2.front();
  auto cvar_y0 = _comb_h2.y0();
  auto cvar_yvap0 = _comb_h2.y_vap0();
  auto cvar_T0 = _comb_h2.T0();

  cs_gas_mix_species_prop_t s_o2, s_h2;
  int k_id = cs_field_key_id("gas_mix_species_prop");

  /* Hydrogen mass fraction scalar field (y_h2) */
  const int h2_f_id = _comb_h2.h2_f_id();
  const cs_field_t *fscal = cs_field(h2_f_id);
  const auto cvar_yh2 = fscal->get_val_s();
  cs_field_get_key_struct(fscal, k_id, &s_h2);
  const cs_real_t Mk_h2  = s_h2.mol_mas;

  /* Oxygen mass fraction scalar field (y_h2) */
  const int o2_f_id = _comb_h2.o2_f_id();
  fscal = cs_field(o2_f_id);
  const auto cvar_yo2 = fscal->get_val_s();
  cs_field_get_key_struct(fscal, k_id, &s_o2);
  const cs_real_t Mk_o2  = s_o2.mol_mas;

  const int y_vap_f_id = _comb_h2.y_vap_f_id();
  fscal = cs_field(y_vap_f_id);
  const auto cvar_yh2o_g = fscal->get_val_s();

  cvar_front.zero();

  // The cell is part of the front if c switches from < 0.5 to > 0.5 at a face
  // -> Since cvar_front is set to 0 just above, no need for atomic here,
  // since we only modify the value if it is set to 1, hence it is not important
  // if two threads set it to 1 at the same time, end result is the same
  cs::parallel_for(nfac, CS_LAMBDA (cs_lnum_t f_id) {
    cs_lnum_t ii_ = ifacel[f_id][0];
    cs_lnum_t jj_ = ifacel[f_id][1];
    if ((cvar_varc[ii_]-0.5) * (cvar_varc[jj_]-0.5) < 0){
      cvar_front[ii_] = 1;
      cvar_front[jj_] = 1;
    }
  });

  cs::wait();

  cs_halo_sync(cs_glob_mesh->halo, CS_HALO_STANDARD, cvar_front);

  // All cells < 5 cells from the front are part of the front

  for (int k = 0; k < 5; k++){
    cs::parallel_for(nfac, CS_LAMBDA (cs_lnum_t f_id) {
      cs_lnum_t ii_ = ifacel[f_id][0];
      cs_lnum_t jj_ = ifacel[f_id][1];
      if (cvar_front[ii_] == 1 && cvar_front[jj_] == 0)
        cvar_front[jj_] = 2;

      if (cvar_front[jj_] == 1 && cvar_front[ii_] == 0)
        cvar_front[ii_] = 2;
    });
    cs::parallel_for(n_cells, CS_LAMBDA (cs_lnum_t c_id) {
      cvar_front[c_id] = (cvar_front[c_id] > 1) ? 1 : cvar_front[c_id];
    });
    cs::wait();
    cs_halo_sync(cs_glob_mesh->halo, CS_HALO_STANDARD, cvar_front);
  }

  // progress variable c update : c = (yh2 - yh2u) / (yh2b - yh2u)

  cs_real_t coeff = 2*Mk_h2 / Mk_o2;

  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
    if (cvar_front[c_id] > 0) {
      if (cvar_burn[c_id] == 0) { // First ignition
        cvar_y0[c_id] = cvar_yh2[c_id];
        cvar_yvap0[c_id] = cvar_yh2o_g[c_id];
        cvar_T0[c_id] = cs_field_by_name("tempk")->val[c_id];
        cvar_burn[c_id] = 1;
      }
    }

    if (cvar_burn[c_id] > 0) {
      // Computation of yh2u and yh2b
      cs_real_t yh2u = cvar_y0[c_id];
      cs_real_t yh2b = 0;
      if (cvar_yh2[c_id] > coeff * cvar_yo2[c_id])
        yh2b = cvar_yh2[c_id] - coeff * cvar_yo2[c_id];
      cvar_varc[c_id] = (cvar_yh2[c_id] - yh2u) / (yh2b - yh2u);
      cvar_varc[c_id] = cs::clamp(cvar_varc[c_id], 0., 1.);
    }
    else
      cvar_varc[c_id] = 0.;
  }

}

/*============================================================================
 * Public functions
 *============================================================================*/

/*--------------------------------------------------------------------------*/
/*!
 * \brief Get reference of h2 combustion model
 *
 * \return Reference to the class object
 */
/*--------------------------------------------------------------------------*/

model&
get_model()
{
  return _comb_h2;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief variable allocation and initialization
 */
/*----------------------------------------------------------------------------*/

void
init(void)
{
  if (!_comb_h2.initialized())
    _comb_h2.init();
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Free all allocated structures
 */
/*--------------------------------------------------------------------------*/

void
finalize(void)
{
  _comb_h2.clear();
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Activate H2 combustion model
 */
/*--------------------------------------------------------------------------*/

void
activate(void)
{
  _comb_h2.activate();
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Check if H2 combustion model is active
 *
 * \return true if activated, false otherwise
 */
/*--------------------------------------------------------------------------*/

bool
is_active(void)
{
  return _comb_h2.activated();
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Set id for h2 concentration field
 */
/*--------------------------------------------------------------------------*/

void
set_h2_f_id
(
  int new_id /*!<[in] field id to set */
)
{
  _comb_h2.set_h2_f_id(new_id);
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Set id for water vapor concentration field
 */
/*--------------------------------------------------------------------------*/

void
set_y_vap_f_id
(
  int new_id /*!<[in] field id to set */
)
{
  _comb_h2.set_y_vap_f_id(new_id);
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Set id for o2 concentration field
 */
/*--------------------------------------------------------------------------*/

void
set_o2_f_id
(
  int new_id /*!<[in] field id to set */
)
{
  _comb_h2.set_o2_f_id(new_id);
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Set model to use (TFC or EBU)
 */
/*--------------------------------------------------------------------------*/

void
set_model_choice
(
  model_type model_choice /*!<[in] Model choice */
)
{
  _comb_h2.set_model_choice(model_choice);
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Compute source terms
 */
/*--------------------------------------------------------------------------*/

void
compute_source_terms
(
  cs_real_t xc,     /*!<[in] Center x coordinate */
  cs_real_t yc,     /*!<[in] Center y coordinate */
  cs_real_t zc,     /*!<[in] Center z coordinate */
  cs_real_t radius  /*!<[in] sphere radius */
)
{
  _comb_h2.compute_source_terms(xc, yc, zc, radius);
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Get array of compute source terms
 *
 * \return cs_span<cs_real_t> containing values of source term
 */
/*--------------------------------------------------------------------------*/

cs_span<cs_real_t>
get_dmh2dt()
{
  return _comb_h2.dmh2dt();
}

} /* namespace comb_h2 */
} // namesapce cs
