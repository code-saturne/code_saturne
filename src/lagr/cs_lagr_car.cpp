/*============================================================================
 * Compute particle characteristics: Tp, TL and PI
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
 * Functions dealing with particle tracking
 *============================================================================*/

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

#include "bft/bft_printf.h"
#include "bft/bft_error.h"

#include "fvm/fvm_periodicity.h"

#include "atmo/cs_atmo.h"
#include "base/cs_base.h"
#include "base/cs_defs.h"
#include "base/cs_field_operator.h"
#include "base/cs_halo.h"
#include "base/cs_interface.h"
#include "base/cs_math.h"
#include "base/cs_mem.h"
#include "base/cs_order.h"
#include "base/cs_parall.h"
#include "base/cs_profiling.h"
#include "base/cs_random.h"
#include "base/cs_rotation.h"
#include "base/cs_search.h"
#include "base/cs_timer_stats.h"
#include "base/cs_thermal_model.h"
#include "base/cs_velocity_pressure.h"
#include "turb/cs_turbulence_model.h"

#include "base/cs_field.h"

#include "base/cs_physical_constants.h"
#include "pprt/cs_physical_model.h"

#include "lagr/cs_lagr.h"
#include "lagr/cs_lagr_new.h"
#include "lagr/cs_lagr_particle.h"
#include "lagr/cs_lagr_stat.h"
#include "lagr/cs_lagr_precipitation_model.h"
#include "lagr/cs_lagr_prototypes.h"

/*----------------------------------------------------------------------------
 *  Header for the current file
 *----------------------------------------------------------------------------*/

#include "lagr/cs_lagr_car.h"

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*============================================================================
 * Private function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/

/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*=============================================================================
 * Public function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Build the context used to compute particle characteristics
 *        (to be called once per time step, before the particle loops).
 *
 * \param[in] iprev  time step indicator for fields
 *                     0: use fields at current time step
 *                     1: use fields at previous time step
 *
 * \return characteristics context
 */
/*----------------------------------------------------------------------------*/

cs_lagr_car_context_t
cs_lagr_car_context(int  iprev)
{
  cs_lagr_car_context_t c = {};

  const cs_lagr_extra_module_t *extra = cs_get_lagr_extra_module();
  const cs_lagr_model_t *lagr_model = cs_glob_lagr_model;
  const cs_lagr_time_scheme_t *time_scheme = cs_glob_lagr_time_scheme;
  const cs_time_step_t *ts = cs_glob_time_step;
  const cs_lnum_t n_cells = cs_glob_mesh->n_cells;
  const int cell_wise_integ = time_scheme->cell_wise_integ;

  c.carrier = cs_lagr_get_carrier_bundle_view(extra, iprev);

  /* Model constants */

  c.c0 = cs_turb_crij_c0;
  c.cl = 1.0 / (0.5 + 0.75 * c.c0);
  for (int i = 0; i < 3; i++)
    c.grav[i] = cs_glob_physical_constants->gravity[i];

  c.diftl0 = -1;
  if (   cs_glob_physical_model_flag[CS_COMBUSTION_EBU] == 0
      || cs_glob_physical_model_flag[CS_COMBUSTION_EBU] == 2)
    c.diftl0 = cs_field_by_name("enthalpy")->get_key_double("diffusivity_ref");

  c.added_mass_const = time_scheme->added_mass_const;
  c.cp0 = cs_glob_fluid_properties->cp0;

  /* Options */

  c.iadded_mass = time_scheme->iadded_mass;
  c.idistu = lagr_model->idistu;
  c.idiffl = lagr_model->idiffl;
  c.extended_t_scheme = time_scheme->extended_t_scheme;
  c.cs_used = lagr_model->cs_used;

  c.turb_disp_model = (   lagr_model->modcpl > 0
                       && ts->nt_cur > lagr_model->modcpl
                       && ts->nt_cur > cs_glob_lagr_stat_options->idstnt);

  c.solve_thermal
    = (   (   lagr_model->physical_model == CS_LAGR_PHYS_HEAT
           && cs_glob_lagr_specific_physics->solve_temperature == 1)
       || lagr_model->physical_model == CS_LAGR_PHYS_COAL
       || lagr_model->physical_model == CS_LAGR_PHYS_CTWR);

  c.has_variable_cp = (extra->icp > 0);

  /* The anisotropic model with NEPTUNE_CFD (Arcen & Tanière, 2009) is only
     available for some turbulence models */

  if (c.turb_disp_model && c.cs_used == 0) {
    for (int phase_id = 0; phase_id < c.carrier.n_phases; phase_id++) {
      const int iturb = c.carrier.phase[phase_id].iturb;
      if (   iturb != CS_TURB_RIJ_EPSILON_SSG
          && iturb != CS_TURB_K_EPSILON)
        bft_error
          (__FILE__, __LINE__, 0,
           _("Lagrangian turbulent dispersion is not compatible with\n"
             "the selected turbulence model.\n"
             "\n"
             "Turbulent dispersion is taken into account with idistu = %d\n"
             " Activated turbulence model is %d, when only k-eps, LES,"
             " Rij-eps,\n"
             " V2f or k-omega are handled."),
           (int)lagr_model->idistu, iturb);
    }
  }

  /* The remaining terms are only used with code_saturne models */

  if (c.cs_used == 0)
    return c;

  /* Particle statistics for grad(<Vf>).(<Up> - <Us>) */

  if (c.turb_disp_model) {
    const cs_field_t *stat_w = cs_lagr_stat_get_stat_weight(0);
    c.stat_weight = cs_span<cs_real_t>(stat_w->vals[cell_wise_integ], n_cells);
    c.stat_threshold = cs_glob_lagr_stat_options->threshold;

    int stat_type = cs_lagr_stat_type_from_attr_id(CS_LAGR_VELOCITY);
    const cs_field_t *stat_vel
      = cs_lagr_stat_get_moment(stat_type,
                                CS_LAGR_STAT_GROUP_PARTICLE,
                                CS_LAGR_MOMENT_MEAN,
                                0,
                                -1);

    stat_type = cs_lagr_stat_type_from_attr_id(CS_LAGR_VELOCITY_SEEN);
    const cs_field_t *stat_vel_s
      = cs_lagr_stat_get_moment(stat_type,
                                CS_LAGR_STAT_GROUP_PARTICLE,
                                CS_LAGR_MOMENT_MEAN,
                                0,
                                -1);

    c.stat_vel
      = cs_span_2d<cs_real_t>(stat_vel->vals[cell_wise_integ], n_cells, 3);
    c.stat_vel_seen
      = cs_span_2d<cs_real_t>(stat_vel_s->vals[cell_wise_integ], n_cells, 3);
  }

  /* Buoyancy effects based on the Boussinesq approximation */

  const cs_field_t *f_beta = cs_field_by_name_try("thermal_expansion");

  if (   cs_glob_lagr_specific_physics->solve_temperature_seen == 1
      && f_beta != nullptr
      && cs_glob_velocity_pressure_model->idilat == 0) {

    const cs_fluid_properties_t *phys_pro = cs_get_glob_fluid_properties();
    const cs_real_t _tkelvi = cs_physical_constants_celsius_to_kelvin;

    c.buoyancy = true;
    c.thermal_expansion = cs_span<cs_real_t>(f_beta->val, n_cells);

    c.temp_ref = phys_pro->t0;
    if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] > -1) {
      /* potential temp at ref */
      cs_real_t pref = cs_glob_atmo_constants->ps;
      cs_real_t rair = phys_pro->r_pg_cnst;
      cs_real_t cp0 = phys_pro->cp0;
      cs_real_t rscp = rair/cp0;
      c.temp_ref = cs_glob_atmo_option->meteo_t0 *
        pow(pref/ cs_glob_atmo_option->meteo_psea, rscp) - _tkelvi;
    }
    else if (   cs_glob_thermal_model->temperature_scale
             == CS_TEMPERATURE_SCALE_KELVIN)
      c.temp_ref -= _tkelvi;

    c.buoyancy_interp = (   time_scheme->interpol_field != CS_LAGR_INTERPOL_NONE
                         && extra->grad_tempf != nullptr);
    c.cell_cen
      = cs_span_2d<cs_real_t>((cs_real_t *)cs_glob_mesh_quantities->cell_cen,
                              n_cells, 3);
  }

  /* Coriolis effect */

  c.coriolis = (cs_glob_rotation->omega > cs_math_epzero);
  c.rotation = *cs_glob_rotation;

  /* Particle back effect seen by the mean fluid velocity (two-way coupling) */

  c.twoway_dyn = (   cs_glob_lagr_source_terms->has_twoway_dyn == 1
                  && time_scheme->iilagr == CS_LAGR_TWOWAY_COUPLING
                  && ts->nt_cur > ts->nt_prev);

  if (c.twoway_dyn)
    c.lagr_st_vel
      = cs_span_2d<cs_real_t>
          (cs_field_by_name("lagr_st_velocity")->vals[cell_wise_integ],
           n_cells, 3);

  return c;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute particle characteristics (except force_p): Tp, TL and PI
 * as well as covariance and variance tensors for the stochastic model,
 * including user modifications (host only).
 *
 * Values of the output arrays not concerned by the active models are left
 * unchanged.
 *
 * \param[in]  car_ctx             characteristics context
 * \param[in]  phase_id            carrier phase id
 * \param[in]  p_set               reference to particle set
 * \param[in]  p_id                particle id in set
 * \param[in]  nor                 current step id (for 2nd order scheme)
 * \param[in]  dt_part             time step associated to the particle
 * \param[out] taup                dynamic characteristic time
 * \param[out] tlag                fluid characteristic Lagrangian time scale
 * \param[out] piil                term in integration of up sde
 * \param[out] bx                  turbulence characteristics
 * \param[out] tempct              thermal characteristic time
 * \param[out] beta                for the extended scheme
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_car(const cs_lagr_car_context_t  &car_ctx,
            int                           phase_id,
            cs_lagr_particle_set_t       &p_set,
            cs_lnum_t                     p_id,
            int                           nor,
            const cs_real_t               dt_part,
            cs_real_t                    *taup,
            cs_real_3_t                   tlag,
            cs_real_3_t                   piil,
            cs_real_33_t                  bx,
            cs_real_2_t                   tempct,
            cs_real_3_t                   beta)
{
  if (p_set.flag(p_id, CS_LAGR_PART_FIXED))
    return;

  const cs::lagr::particle_view pv = p_set.view();

  /* Start from the current values: entries not set by the active models
     are left unchanged */

  cs::lagr::car_result r;
  r.taup = *taup;
  for (int i = 0; i < 3; i++) {
    r.tlag[i] = tlag[i];
    r.piil[i] = piil[i];
    r.beta[i] = beta[i];
    for (int j = 0; j < 3; j++)
      r.bx[i][j] = bx[i][j];
  }
  r.tempct[0] = tempct[0];
  r.tempct[1] = tempct[1];

  cs::lagr::car_relaxation_times(car_ctx, pv, p_id, phase_id, r);

  /* User modification of the characteristic times */

  cs_user_lagr_rt(phase_id, p_set, p_id, r.re_p, r.rel_vel_norm,
                  r.rho_f, r.rho_p, r.nu_f, &(r.taup), dt_part);

  if (car_ctx.solve_thermal && phase_id == 0) {
    /* the implicit thermal coupling time is not user-modified */
    const cs_real_t tempct_imp = r.tempct[1];
    cs_user_lagr_rt_t(p_set, p_id, r.re_p, r.rel_vel_norm, r.rho_f, r.rho_p,
                      r.nu_f, r.cp_f, r.diff_f/r.rho_f, r.tempct, dt_part);
    r.tempct[1] = tempct_imp;
  }

  cs::lagr::car_fluid_seen(car_ctx, pv, p_id, phase_id, nor, r);

  *taup = r.taup;
  for (int i = 0; i < 3; i++) {
    tlag[i] = r.tlag[i];
    piil[i] = r.piil[i];
    beta[i] = r.beta[i];
    for (int j = 0; j < 3; j++)
      bx[i][j] = r.bx[i][j];
  }
  tempct[0] = r.tempct[0];
  tempct[1] = r.tempct[1];

  /* Note that force_p is computed in cs_lagr_get_force_p as user may modify
   * it based on quantities associated to any phase */
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute external force impacting the particle
 *
 * \param[in]  dt_part             time step associated to the particle
 * \param[in]  p_set               reference to particle set
 * \param[in]  p_id                particle id in set
 * \param[in]  taup                dynamic characteristic time
 * \param[in]  tlag                fluid characteristic Lagrangian time scale
 * \param[in]  piil                term in integration of up sde
 * \param[in]  bx                  turbulence characteristics
 * \param[in]  tsfext              info for return coupling source terms
 * \param[in]  force_p             user external force field (m/s^2)$
 *
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_get_force_p(const cs_real_t             dt_part,
                    cs_lagr_particle_set_t     &p_set,
                    cs_lnum_t                   p_id,
                    cs_array<cs_real_t>&        taup,
                    cs_array_2d<cs_real_t>&     tlag,
                    cs_array_2d<cs_real_t>&     piil,
                    cs_array_3d<cs_real_t>&     bx,
                    cs_real_t                   tsfext,
                    cs_real_3_t                 force_p)
{
  /* Management of user external force field
     ---------------------------------------- */
  cs_lagr_extra_module_t *extra = cs_get_lagr_extra_module();

  const cs_real_t *grav = cs_glob_physical_constants->gravity;

  cs_lnum_t cell_id  = p_set.attr_lnum(p_id, CS_LAGR_CELL_ID);
  cs_real_t d6spi  = 6.0 / cs_math_pi;
  cs_real_t p_diam   = p_set.attr_real(p_id, CS_LAGR_DIAMETER);
  cs_real_t p_mass = p_set.attr_real(p_id, CS_LAGR_MASS);
  cs_real_t p_rom  = p_mass * d6spi / cs_math_pow3(p_diam);
  cs_real_t romf           = extra->cromf->val[cell_id];

  for (int id = 0; id < 3; id++)
    force_p[id] = 0.;

  cs_user_lagr_ef(dt_part,
                  p_id,
                  taup.data(),
                  tlag.data<cs_real_3_t>(),
                  piil.data<cs_real_3_t>(),
                  bx.data<cs_real_33_t>(),
                  tsfext,
                  extra->grad_pr[cell_id],
                  extra->grad_vel[cell_id],
                  p_rom,
                  force_p);

  cs_real_t added_mass_const = cs_glob_lagr_time_scheme->added_mass_const;

  /* Finalize forces on particles:
   *
   *  (- pressure gradient / p_rom + ext forces + g)
   *
   * */
  if (cs_glob_lagr_time_scheme->iadded_mass == 0) {
    for (int id = 0; id < 3; id++) {
      force_p[id] = (- extra->grad_pr[cell_id][id] / p_rom
                  + grav[id] + force_p[id]);
    }
  }
  /* Added-mass term ? */
  else {
    /* TODO make force_p influenced by each phase as they may have different
     * density for added mass effects*/
    for (int id = 0; id < 3; id++) {
      force_p[id] = (- extra->grad_pr[cell_id][id] / p_rom
        * (1.0 + 0.5 * added_mass_const)
        / (1.0 + 0.5 * added_mass_const * romf / p_rom)
        + grav[id] + force_p[id]);
    }
  }
  /* Add Coriolis effect */
  /* FIXME Is mean Coriolis effects partially stored in grad_pr ? */
  if (   cs_glob_lagr_model->cs_used == 1
      && cs_glob_rotation->omega > cs_math_epzero) {

    cs_real_t *part_vel = p_set.attr_real_ptr(p_id, CS_LAGR_VELOCITY);
    cs_rotation_add_coriolis_v(cs_glob_rotation, -2., part_vel, force_p);
  }
}

/*----------------------------------------------------------------------------*/
