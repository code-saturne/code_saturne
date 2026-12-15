/*============================================================================
 * Methods for particle coupling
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
 * Functions dealing with Lagrangian coupling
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

#include "bft/bft_error.h"

#include "base/cs_array.h"
#include "base/cs_base.h"
#include "base/cs_dispatch.h"
#include "base/cs_math.h"
#include "base/cs_mem.h"
#include "base/cs_physical_constants.h"
#include "base/cs_profiling.h"
#include "base/cs_time_step.h"

#include "mesh/cs_mesh.h"
#include "mesh/cs_mesh_quantities.h"
#include "turb/cs_turbulence_model.h"

#include "atmo/cs_atmo.h"
#include "lagr/cs_lagr.h"
#include "lagr/cs_lagr_particle.h"
#include "lagr/cs_lagr_tracking.h"

/*----------------------------------------------------------------------------
 *  Header for the current file
 *----------------------------------------------------------------------------*/

#include "lagr/cs_lagr_coupling.h"

/*----------------------------------------------------------------------------*/

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*============================================================================
 * Static global variables
 *============================================================================*/

/* Constants */

static const cs_real_t  _c_stephan = 5.6703e-8;

/* Tensor to vector (t2v) and vector to tensor (v2t) mask arrays */

static const cs_lnum_t _iv2t[6] = {0, 1, 2, 0, 1, 0};
static const cs_lnum_t _jv2t[6] = {0, 1, 2, 1, 2, 2};

/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*============================================================================
 * Public function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Prepare source terms for Lagrangian 2-way coupling.
 *
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_coupling_initialize(void)
{
  CS_PROFILE_FUNC_RANGE();

  cs_lnum_t n_cells_ext = cs_glob_mesh->n_cells_with_ghosts;
  cs_lagr_extra_module_t *extra = cs_glob_lagr_extra_module;
  cs_lagr_source_terms_t *lag_st = cs_glob_lagr_source_terms;

  /*Note: t_* stands for temporary array, used in case of time moments */
  cs_real_t    *t_st_p = nullptr;
  cs_real_3_t  *t_st_vel= nullptr;
  cs_real_t    *t_st_imp_vel = nullptr;
  cs_real_6_t  *t_st_rij = nullptr;
  cs_real_t    *t_st_k = nullptr;
  cs_real_t    *t_st_t_e = nullptr;
  cs_real_t    *t_st_t_i = nullptr;
  cs_real_t    *t_st_evap = nullptr;
  cs_real_t    *volp = nullptr;
  cs_real_t    *volm = nullptr;

  cs_field_t *f_st_p = cs_field_try("lagr_st_pressure");
  cs_field_t *f_st_vel = cs_field_try("lagr_st_velocity");
  cs_field_t *f_st_imp_vel = cs_field_try("lagr_st_imp_velocity");
  cs_field_t *f_st_rij = cs_field_try("lagr_st_rij");
  cs_field_t *f_st_k = cs_field_try("lagr_st_k");
  cs_field_t *f_st_t_e = cs_field_try("lagr_st_temperature");
  cs_field_t *f_st_t_i = cs_field_try("lagr_st_imp_temperature");
  cs_field_t *f_st_evap = cs_field_try("lagr_st_evaporation");

  bool is_time_averaged = (   cs_glob_lagr_time_scheme->isttio == 1
                           && lag_st->npts > 0);

  /* Init particle volume and mass in cell.
     Use separate host/device allocations (CS_ALLOC_HOST_DEVICE): the
     particle scatter writes these on host, so a single explicit copy
     per time step replaces per-page unified-memory migrations. */
  CS_MALLOC_HD(volp, n_cells_ext, cs_real_t, CS_ALLOC_HOST_DEVICE);
  CS_MALLOC_HD(volm, n_cells_ext, cs_real_t, CS_ALLOC_HOST_DEVICE);
  cs_array_real_fill_zero(n_cells_ext, volp);
  cs_array_real_fill_zero(n_cells_ext, volm);

  if (lag_st->has_twoway_dyn == 1) {
    /* Momentum source terms
       ===================== */
    if (is_time_averaged) {
      CS_MALLOC_HD(t_st_vel, n_cells_ext, cs_real_3_t, CS_ALLOC_HOST_DEVICE);
      CS_MALLOC_HD(t_st_imp_vel, n_cells_ext, cs_real_t, CS_ALLOC_HOST_DEVICE);
    }
    else {
      if (f_st_vel != nullptr)
        t_st_vel = (cs_real_3_t *)(f_st_vel->val);
      if (f_st_imp_vel != nullptr)
        t_st_imp_vel = f_st_imp_vel->val;
    }

    cs_array_real_fill_zero(3 * n_cells_ext, (cs_real_t *) t_st_vel);
    cs_array_real_fill_zero(n_cells_ext, t_st_imp_vel);

  /* Turbulence source terms
     ======================= */

    if (   extra->turb_type == CS_TURB_LES
        || (   extra->turb_type == CS_TURB_RANS
            && extra->turb_order == CS_TURB_FIRST_ORDER
            && extra->iturb != CS_TURB_SPALART_ALLMARAS)) {

      /* In v2f the Lagrangian STs only influence k and epsilon
         (difficult to write something for v2, which loses its meaning as
         "Rij component") */
      if (is_time_averaged)
        CS_MALLOC_HD(t_st_k, n_cells_ext, cs_real_t, CS_ALLOC_HOST_DEVICE);
      else if (f_st_k != nullptr)
        t_st_k = f_st_k->val;
      cs_array_real_fill_zero(n_cells_ext, t_st_k);
    }
    else if (   extra->turb_type == CS_TURB_RANS
             && extra->turb_order == CS_TURB_SECOND_ORDER) {
      if (is_time_averaged)
        CS_MALLOC_HD(t_st_rij, n_cells_ext, cs_real_6_t, CS_ALLOC_HOST_DEVICE);
      else if (f_st_rij != nullptr)
        t_st_rij = (cs_real_6_t*)(f_st_rij->val);
      cs_array_real_fill_zero(n_cells_ext * 6, (cs_real_t *)t_st_rij);
    }
  }

  /* Mass source terms
     ================= */
  if (    lag_st->has_twoway_mass == 1
      && (   cs_glob_lagr_specific_physics->solve_mass == 1
          || cs_glob_lagr_specific_physics->solve_diameter == 1
          || cs_glob_lagr_model->physical_model == CS_LAGR_PHYS_CTWR )) {
    if (t_st_p == nullptr) {
      if (is_time_averaged)
        CS_MALLOC_HD(t_st_p, n_cells_ext, cs_real_t, CS_ALLOC_HOST_DEVICE);
      else if (f_st_p != nullptr)
        t_st_p = f_st_p->val;
    }
    cs_array_real_fill_zero(n_cells_ext, t_st_p);
  }

  /* Thermal source terms
     ==================== */

  if (lag_st->has_twoway_thermal == 1) {
    if (   cs_glob_lagr_model->physical_model == CS_LAGR_PHYS_COAL
        && cs_glob_lagr_const_dim->nlayer > 1)
      bft_error(__FILE__, __LINE__, 0,
                _("Thermal coupling not implemented in multi-layer case"));

    if (  (   cs_glob_lagr_model->physical_model == CS_LAGR_PHYS_HEAT
           && cs_glob_lagr_specific_physics->solve_temperature == 1)
        || cs_glob_lagr_model->physical_model == CS_LAGR_PHYS_COAL
        || cs_glob_lagr_model->physical_model == CS_LAGR_PHYS_CTWR) {

      if (is_time_averaged) {
        CS_MALLOC_HD(t_st_t_e, n_cells_ext, cs_real_t, CS_ALLOC_HOST_DEVICE);
        CS_MALLOC_HD(t_st_t_i, n_cells_ext, cs_real_t, CS_ALLOC_HOST_DEVICE);
      }
      else {
        t_st_t_e = f_st_t_e->val;
        t_st_t_i = f_st_t_i->val;
      }

      cs_array_real_fill_zero(n_cells_ext, t_st_t_e);
      cs_array_real_fill_zero(n_cells_ext, t_st_t_i);
    }
  }

  /* Evaporation source term (for species, when mass is disabled under CTWR) */
  if (f_st_evap != nullptr) {
    if (is_time_averaged)
      CS_MALLOC_HD(t_st_evap, n_cells_ext, cs_real_t, CS_ALLOC_HOST_DEVICE);
    else
      t_st_evap = f_st_evap->val;
    cs_array_real_fill_zero(n_cells_ext, t_st_evap);
  }

  lag_st->t_st_p = t_st_p;
  lag_st->t_st_vel= t_st_vel;
  lag_st->t_st_imp_vel = t_st_imp_vel;
  lag_st->t_st_rij = t_st_rij;
  lag_st->t_st_k = t_st_k;
  lag_st->t_st_t_e = t_st_t_e;
  lag_st->t_st_t_i = t_st_t_i;
  lag_st->t_st_evap = t_st_evap;
  lag_st->volp = volp;
  lag_st->volm = volm;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Increment the source terms for Lagrangian 2-way coupling with
 *         quantities attached to a given particle.
 *
 * \remark  Source terms are computed for the starting cell of a particle
 *          during a given iteration. Even if particle exits the domain,
 *          it s necessary to compute a source term matching the exchange
 *          between the carrier fluid and the particle at the beginning
 *          of the time step. If nor == 2 and the particle interacts with a
 *          boundary, then the source terms are computed as if nor == 1.
 *
 * \param[in]   p_set   particle set
 * \param[in]   p_id    particle id
 * \param[in]   dt_part remaining time step associated to the particle
 * \param[in]   rebound true if a rebound occured over last trajectory step
 * \param[in]   taup    dynamic characteristic time
 * \param[in]   force_p forces per mass unit on particles (m/s^2)
 * \param[in]   tempct  thermal characteristic time
 *
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_coupling_increment_part_contrib(cs_lagr_particle_set_t       &p_set,
                                        const cs_lnum_t               p_id,
                                        const cs_real_t               dt_part,
                                        const bool                    rebound,
                                        const cs_real_t               taup,
                                        const cs_real_3_t             force_p,
                                        const cs_real_2_t             tempct)
{
  /* WARNING : Only based on the first continuous phase */

  /* The cell_id incremented is the cell_id at the begining of the time step */
  cs_lnum_t c_id = p_set.cell_id_prev(p_id);
  cs_mesh_quantities_t *mq = cs_glob_mesh_quantities;
  cs_real_t *cell_f_vol = mq->cell_vol;
  const int *restrict c_disable_flag = mq->c_disable_flag;
  cs_lnum_t has_dc = mq->has_disable_flag; /* Has cells disabled? */

  cs_real_t dvol = 0.;
  if (has_dc * c_disable_flag[has_dc * c_id] != 0)
    return;
  else
    dvol = 1. / cell_f_vol[c_id];

  cs_lagr_extra_module_t *extra = cs_glob_lagr_extra_module;
  cs_lagr_source_terms_t *lag_st = cs_glob_lagr_source_terms;

  /*Note: t_* stands for temporary array, used in case of time moments */
  cs_real_t    *t_st_p = lag_st->t_st_p;
  cs_real_3_t  *t_st_vel= lag_st->t_st_vel;
  cs_real_t    *t_st_imp_vel = lag_st->t_st_imp_vel;
  cs_real_6_t  *t_st_rij = lag_st->t_st_rij;
  cs_real_t    *t_st_k = lag_st->t_st_k;
  cs_real_t    *t_st_t_e = lag_st->t_st_t_e;
  cs_real_t    *t_st_t_i = lag_st->t_st_t_i;
  cs_real_t    *t_st_evap = lag_st->t_st_evap;
  cs_real_t    *volp = lag_st->volp;
  cs_real_t    *volm = lag_st->volm;

  cs_real_t  p_stat_w = p_set.stat_weight(p_id);
  cs_real_t *p_vel = p_set.velocity(p_id);

  cs_real_t *prev_p_vel =
    p_set.velocity_prev(p_id);
  cs_real_t p_mass = p_set.mass(p_id);
  cs_real_t prev_p_mass = p_set.mass_prev(p_id);
  cs_real_t dtp = cs_glob_lagr_time_step->dtp;

  cs_real_t rel_dt = dt_part / dtp;

  /* Preliminary computations
     ======================== */

  /* Finalization of external forces (if the particle interacts with a
     domain boundary, revert to order 1). based on the first carrier phase */

  cs_real_t aux1 = dt_part / taup;

  cs_real_t tsfext;
  if (   cs_glob_lagr_time_scheme->t_order == 1 || rebound)
    tsfext = (1.0 - exp(-aux1)) * p_mass * taup;

  else
    tsfext =  (1.0 - (1.0 - exp (-aux1)) / aux1) * taup * p_mass;

    //TODO tsfext should be computed elsewhere (in sde) and the mass of particle
    // may be the previous mass.
  cs_real_3_t auxl;
  for (cs_lnum_t i = 0; i < 3; i++)
    auxl[i] = p_stat_w * ((p_mass * p_vel[i] - prev_p_mass * prev_p_vel[i])
                           - force_p[i] * tsfext) / dtp * rel_dt;

  /* Momentum source terms
     ===================== */

  if (lag_st->has_twoway_dyn == 1) {

    cs_real_t prev_p_diam = p_set.diameter_prev(p_id);

    volp[c_id] += p_stat_w * cs_math_pi * pow(prev_p_diam, 3) / 6.0 * rel_dt;
    volm[c_id] += p_stat_w * prev_p_mass * rel_dt;

    /* Momentum source term */

    for (cs_lnum_t i = 0; i < 3; i++)
      t_st_vel[c_id][i] -= dvol * auxl[i];

    t_st_imp_vel[c_id] -= 2.0 * dvol * p_stat_w * p_mass / taup * rel_dt;

    /* Turbulence source terms
       ======================= */

    cs_real_t *prev_vel_s =
      p_set.velocity_seen_prev(p_id);

    cs_real_t *new_vel_s   =
      p_set.velocity_seen(p_id);

    cs_real_3_t vel_s= {0.5 * (prev_vel_s[0] + new_vel_s[0]),
                        0.5 * (prev_vel_s[1] + new_vel_s[1]),
                        0.5 * (prev_vel_s[2] + new_vel_s[2])};

    if (   extra->turb_type == CS_TURB_LES
        || (   extra->turb_type == CS_TURB_RANS
            && extra->turb_order == CS_TURB_FIRST_ORDER
            && extra->iturb != CS_TURB_SPALART_ALLMARAS))
      /* In v2f the Lagrangian STs only influence k and epsilon
         (difficult to write something for v2, which loses its meaning as
         "Rij component") */
      t_st_k[c_id] -= dvol * cs_math_3_dot_product(vel_s, auxl);

    else if (   extra->turb_type == CS_TURB_RANS
             && extra->turb_order == CS_TURB_SECOND_ORDER) {
      for (cs_lnum_t ij = 0; ij < 6; ij++) {
        cs_lnum_t i = _iv2t[ij];
        cs_lnum_t j = _jv2t[ij];

        t_st_rij[c_id][ij] -= ( vel_s[i] * auxl[j]
                              + vel_s[j] * auxl[i])*dvol;
      }
    }
  }

  /* Mass source terms
     ================= */

  /* A droplet of the humid air bulk carries water that is already part of
     the transported total water, so its condensation is an internal
     transfer and must not appear as a mass source term on the carrier
     phase; counting it here would remove the same water twice. Only the
     cooling tower rain, which is a separate phase, exchanges mass. */

  const bool is_bulk_droplet
    = (   cs_glob_atmo_option->lagrangian_microphysics == 1
       && cs_glob_lagr_model->physical_model == CS_LAGR_PHYS_CTWR
       && (  p_set.diameter(p_id)
           <= cs_glob_atmo_option->bulk_droplet_d_max));

  if (    lag_st->has_twoway_mass == 1
      && !is_bulk_droplet
      && (   cs_glob_lagr_specific_physics->solve_mass == 1
          || cs_glob_lagr_specific_physics->solve_diameter == 1
          || cs_glob_lagr_model->physical_model == CS_LAGR_PHYS_CTWR )) {

      t_st_p[c_id] += - p_stat_w * (p_mass - prev_p_mass) / dtp * dvol * rel_dt;
  }

  if (t_st_evap != nullptr && !is_bulk_droplet) {
      t_st_evap[c_id] += - p_stat_w * (p_mass - prev_p_mass) / dtp * dvol * rel_dt;
  }

  /* Thermal source terms
     ==================== */

  if (   lag_st->has_twoway_thermal == 1
      && (  (    cs_glob_lagr_model->physical_model == CS_LAGR_PHYS_HEAT
            && cs_glob_lagr_specific_physics->solve_temperature == 1)
          || cs_glob_lagr_model->physical_model == CS_LAGR_PHYS_COAL
          || cs_glob_lagr_model->physical_model == CS_LAGR_PHYS_CTWR)) {

    cs_real_t  p_cp = p_set.attr_n_real(p_id, 0, CS_LAGR_CP);

    cs_real_t  prev_p_cp = p_set.attr_n_real(p_id, 1, CS_LAGR_CP);

    cs_real_t  p_tmp = p_set.attr_n_real(p_id, 0, CS_LAGR_TEMPERATURE);

    cs_real_t  prev_p_tmp = p_set.attr_n_real(p_id, 1, CS_LAGR_TEMPERATURE);

    t_st_t_e[c_id] += - (p_mass * p_tmp * p_cp
                          - prev_p_mass * prev_p_tmp * prev_p_cp
                          ) / dtp * p_stat_w * dvol * rel_dt;
    t_st_t_i[c_id] += p_stat_w * p_mass * p_cp * dvol
                      / tempct[0] * rel_dt;

    if (   cs_glob_lagr_model->physical_model == CS_LAGR_PHYS_HEAT
        && cs_glob_lagr_specific_physics->solve_temperature == 1
        && extra->radiative_model > 0) {

      cs_real_t p_diam = p_set.diameter(p_id);

      cs_real_t p_eps = p_set.attr_n_real(p_id, 0, CS_LAGR_EMISSIVITY);

      cs_real_t aux2 = cs_math_pi * p_diam * p_diam * p_eps * dvol
                      * (extra->rad_energy->val[c_id]
                         - 4.0 * _c_stephan * cs_math_pow4(p_tmp)) * rel_dt;
      t_st_t_e[c_id] += aux2 * p_stat_w;

    }
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Increment the source terms for Lagrangian 2-way coupling with the
 *         contributions of all particles (non cell-wise scheme, first
 *         order), in a dispatch loop over cells.
 *
 * Each cell processes the particles starting the time step in it in the
 * same order as successive calls to cs_lagr_coupling_increment_part_contrib
 * (with the same formulas), so that the results are identical. Source
 * terms must have just been initialized (cs_lagr_coupling_initialize).
 *
 * \param[in]  p_set         particle set
 * \param[in]  dt_part       time step associated to the particles
 * \param[in]  list_taup     dynamic characteristic times
 * \param[in]  list_force_p  forces per mass unit on particles (m/s^2)
 * \param[in]  list_tempct   thermal characteristic times
 *
 * \return  true if done, false if not available (radiative transfer with
 *          the heat model, or particle loops not on device)
 */
/*----------------------------------------------------------------------------*/

bool
cs_lagr_coupling_increment_all(cs_lagr_particle_set_t  &p_set,
                               const cs_real_t          dt_part,
                               const cs_real_t          list_taup[],
                               const cs_real_3_t        list_force_p[],
                               const cs_real_2_t        list_tempct[])
{
  const cs_lagr_extra_module_t *extra = cs_glob_lagr_extra_module;
  const cs_lagr_source_terms_t *lag_st = cs_glob_lagr_source_terms;
  const cs_lagr_model_t *lagr_model = cs_glob_lagr_model;
  const cs_lagr_specific_physics_t *sp = cs_glob_lagr_specific_physics;

  const bool solve_heat_t
    = (   lagr_model->physical_model == CS_LAGR_PHYS_HEAT
       && sp->solve_temperature == 1);

  if (   !cs_lagr_tracking_loops_on_device()
      || cs_glob_lagr_time_scheme->t_order != 1
      || (solve_heat_t && extra->radiative_model > 0))
    return false;

  CS_PROFILE_FUNC_RANGE();

  const cs_mesh_t *m = cs_glob_mesh;
  const cs_mesh_quantities_t *mq = cs_glob_mesh_quantities;
  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_particles = p_set.n_particles;

  /* Active source terms (same conditions as
     cs_lagr_coupling_increment_part_contrib) */

  const bool st_dyn = (lag_st->has_twoway_dyn == 1);
  const bool st_k = (   extra->turb_type == CS_TURB_LES
                     || (   extra->turb_type == CS_TURB_RANS
                         && extra->turb_order == CS_TURB_FIRST_ORDER
                         && extra->iturb != CS_TURB_SPALART_ALLMARAS));
  const bool st_rij = (   !st_k && extra->turb_type == CS_TURB_RANS
                       && extra->turb_order == CS_TURB_SECOND_ORDER);
  const bool microphys_ctwr
    = (   cs_glob_atmo_option->lagrangian_microphysics == 1
       && lagr_model->physical_model == CS_LAGR_PHYS_CTWR);
  const cs_real_t bulk_d_max = cs_glob_atmo_option->bulk_droplet_d_max;
  const bool st_mass
    = (    lag_st->has_twoway_mass == 1
       && (   sp->solve_mass == 1 || sp->solve_diameter == 1
           || lagr_model->physical_model == CS_LAGR_PHYS_CTWR));
  const bool st_evap = (lag_st->t_st_evap != nullptr);
  const bool st_thermal
    = (    lag_st->has_twoway_thermal == 1
       && (   solve_heat_t
           || lagr_model->physical_model == CS_LAGR_PHYS_COAL
           || lagr_model->physical_model == CS_LAGR_PHYS_CTWR));

  const cs_real_t dtp = cs_glob_lagr_time_step->dtp;
  const cs_real_t *cell_f_vol = mq->cell_vol;
  const int *c_disable_flag = mq->c_disable_flag;
  const cs_lnum_t has_dc = mq->has_disable_flag;
  const cs::lagr::particle_view pv = p_set.view();

  cs_dispatch_context ctx;
  ctx.set_use_gpu(true);

  /* Stable ordering of particles by starting cell (on host) */

  cs_lnum_t *p_cell = nullptr, *cell_s = nullptr, *cell_e = nullptr;
  cs_lnum_t *order = nullptr;
  CS_MALLOC_HD(p_cell, n_particles, cs_lnum_t, cs_alloc_mode);
  CS_MALLOC_HD(cell_s, n_cells, cs_lnum_t, cs_alloc_mode);
  CS_MALLOC_HD(cell_e, n_cells, cs_lnum_t, cs_alloc_mode);
  CS_MALLOC_HD(order, n_particles, cs_lnum_t, cs_alloc_mode);

  ctx.parallel_for(n_particles, [=] CS_F_HOST_DEVICE (cs_lnum_t p_id) {
    p_cell[p_id] = pv.cell_id_prev(p_id);
  });
  ctx.wait();
  cs_lagr_prefetch_d2h(p_cell, n_particles * sizeof(cs_lnum_t));

  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++)
    cell_e[c_id] = 0;
  for (cs_lnum_t p_id = 0; p_id < n_particles; p_id++)
    cell_e[p_cell[p_id]] += 1;
  cs_lnum_t shift = 0;
  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
    cell_s[c_id] = shift;
    shift += cell_e[c_id];
    cell_e[c_id] = cell_s[c_id];
  }
  for (cs_lnum_t p_id = 0; p_id < n_particles; p_id++) {
    const cs_lnum_t c_id = p_cell[p_id];
    order[cell_e[c_id]] = p_id;
    cell_e[c_id] += 1;
  }

  cs_lagr_prefetch_h2d(cell_s, n_cells * sizeof(cs_lnum_t));
  cs_lagr_prefetch_h2d(cell_e, n_cells * sizeof(cs_lnum_t));
  cs_lagr_prefetch_h2d(order, n_particles * sizeof(cs_lnum_t));

  /* Accumulators per cell: volp, volm, st_vel (3), st_imp_vel, st_k,
     st_rij (6), st_p, st_evap, st_t_e, st_t_i */

  const int n_acc = 17;
  cs_real_t *acc = nullptr;
  CS_MALLOC_HD(acc, (size_t)n_cells * n_acc, cs_real_t, cs_alloc_mode);

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {

    const int iv2t[6] = {0, 1, 2, 0, 1, 0};
    const int jv2t[6] = {0, 1, 2, 1, 2, 2};

    cs_real_t a[17];
    for (int j = 0; j < 17; j++)
      a[j] = 0.;

    if (has_dc * c_disable_flag[has_dc * c_id] == 0) {

      const cs_real_t dvol = 1. / cell_f_vol[c_id];

      for (cs_lnum_t k = cell_s[c_id]; k < cell_e[c_id]; k++) {

        const cs_lnum_t p_id = order[k];

        /* Particle removed before integration (negative taup) */
        if (list_taup[p_id] < 0.)
          continue;

        const cs_real_t p_stat_w = pv.stat_weight(p_id);
        const cs_real_t *p_vel = pv.velocity(p_id);
        const cs_real_t *prev_p_vel = pv.velocity_prev(p_id);
        const cs_real_t p_mass = pv.mass(p_id);
        const cs_real_t prev_p_mass = pv.mass_prev(p_id);
        const cs_real_t taup = list_taup[p_id];
        const cs_real_t *force_p = list_force_p[p_id];

        const cs_real_t rel_dt = dt_part / dtp;
        const cs_real_t aux1 = dt_part / taup;
        const cs_real_t tsfext = (1.0 - exp(-aux1)) * p_mass * taup;

        cs_real_t auxl[3];
        for (int i = 0; i < 3; i++)
          auxl[i] = p_stat_w * (  (  p_mass * p_vel[i]
                                   - prev_p_mass * prev_p_vel[i])
                                - force_p[i] * tsfext) / dtp * rel_dt;

        if (st_dyn) {
          const cs_real_t prev_p_diam
            = pv.diameter_prev(p_id);
          a[0] += p_stat_w * cs_math_pi * pow(prev_p_diam, 3) / 6.0 * rel_dt;
          a[1] += p_stat_w * prev_p_mass * rel_dt;
          for (int i = 0; i < 3; i++)
            a[2+i] -= dvol * auxl[i];
          a[5] -= 2.0 * dvol * p_stat_w * p_mass / taup * rel_dt;

          const cs_real_t *prev_vel_s = pv.velocity_seen_prev(p_id);
          const cs_real_t *new_vel_s = pv.velocity_seen(p_id);
          const cs_real_t vel_s[3] = {0.5 * (prev_vel_s[0] + new_vel_s[0]),
                                      0.5 * (prev_vel_s[1] + new_vel_s[1]),
                                      0.5 * (prev_vel_s[2] + new_vel_s[2])};
          if (st_k)
            a[6] -= dvol * cs_math_3_dot_product(vel_s, auxl);
          else if (st_rij) {
            for (int ij = 0; ij < 6; ij++) {
              const int i = iv2t[ij];
              const int j = jv2t[ij];
              a[7+ij] -= (vel_s[i] * auxl[j] + vel_s[j] * auxl[i])*dvol;
            }
          }
        }

        const bool is_bulk_droplet
          = (microphys_ctwr && (pv.diameter(p_id) <= bulk_d_max));

        if (st_mass && !is_bulk_droplet)
          a[13] += - p_stat_w * (p_mass - prev_p_mass) / dtp * dvol * rel_dt;

        if (st_evap && !is_bulk_droplet)
          a[14] += - p_stat_w * (p_mass - prev_p_mass) / dtp * dvol * rel_dt;

        if (st_thermal) {
          const cs_real_t p_cp = pv.attr_n_real(p_id, 0, CS_LAGR_CP);
          const cs_real_t prev_p_cp = pv.attr_n_real(p_id, 1, CS_LAGR_CP);
          const cs_real_t p_tmp = pv.attr_n_real(p_id, 0, CS_LAGR_TEMPERATURE);
          const cs_real_t prev_p_tmp
            = pv.attr_n_real(p_id, 1, CS_LAGR_TEMPERATURE);
          a[15] += - (p_mass * p_tmp * p_cp
                      - prev_p_mass * prev_p_tmp * prev_p_cp
                     ) / dtp * p_stat_w * dvol * rel_dt;
          a[16] += p_stat_w * p_mass * p_cp * dvol
                   / list_tempct[p_id][0] * rel_dt;
        }
      }
    }

    for (int j = 0; j < 17; j++)
      acc[(size_t)17*c_id + j] = a[j];
  });
  ctx.wait();

  cs_lagr_prefetch_d2h(acc, (size_t)n_cells * n_acc * sizeof(cs_real_t));

  /* Add to source terms (initialized to zero) */

  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
    const cs_real_t *a = acc + (size_t)n_acc*c_id;
    if (st_dyn) {
      lag_st->volp[c_id] += a[0];
      lag_st->volm[c_id] += a[1];
      for (int i = 0; i < 3; i++)
        lag_st->t_st_vel[c_id][i] += a[2+i];
      lag_st->t_st_imp_vel[c_id] += a[5];
      if (st_k)
        lag_st->t_st_k[c_id] += a[6];
      else if (st_rij) {
        for (int ij = 0; ij < 6; ij++)
          lag_st->t_st_rij[c_id][ij] += a[7+ij];
      }
    }
    if (st_mass)
      lag_st->t_st_p[c_id] += a[13];
    if (st_evap)
      lag_st->t_st_evap[c_id] += a[14];
    if (st_thermal) {
      lag_st->t_st_t_e[c_id] += a[15];
      lag_st->t_st_t_i[c_id] += a[16];
    }
  }

  CS_FREE(acc);
  CS_FREE(order);
  CS_FREE(cell_e);
  CS_FREE(cell_s);
  CS_FREE(p_cell);

  return true;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Check if the source terms for Lagrangian 2-way coupling may be
 *         updated from recorded contributions
 *         (see \ref cs_lagr_coupling_apply_contribs).
 *
 * This is the case for momentum, turbulence, mass and thermal source
 * terms of the thermal model (without radiative transfer or evaporation),
 * without disabled cells.
 *
 * \return  true if available
 */
/*----------------------------------------------------------------------------*/

bool
cs_lagr_coupling_contribs_available(void)
{
  const cs_lagr_source_terms_t *lag_st = cs_glob_lagr_source_terms;
  const cs_lagr_model_t *lagr_model = cs_glob_lagr_model;
  const cs_lagr_specific_physics_t *sp = cs_glob_lagr_specific_physics;

  /* Same conditions as in cs_lagr_coupling_increment_part_contrib: mass
     and thermal source terms of the coal and cooling tower models, and the
     radiative thermal source term, are not handled */

  const bool st_mass_other
    = (   lag_st->has_twoway_mass == 1
       && lagr_model->physical_model == CS_LAGR_PHYS_CTWR);
  const bool st_thermal_other
    = (    lag_st->has_twoway_thermal == 1
       && (   lagr_model->physical_model == CS_LAGR_PHYS_COAL
           || lagr_model->physical_model == CS_LAGR_PHYS_CTWR
           || (   lagr_model->physical_model == CS_LAGR_PHYS_HEAT
               && sp->solve_temperature == 1
               && cs_glob_lagr_extra_module->radiative_model > 0)));

  return (   cs_glob_mesh_quantities->has_disable_flag == 0
          && !st_mass_other
          && !st_thermal_other
          && cs_field_try("lagr_st_evaporation") == nullptr);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Increment the source terms for Lagrangian 2-way coupling with
 *         recorded contributions.
 *
 * A contribution holds the terms computed by
 * cs_lagr_coupling_increment_part_contrib for a particle and a sub-step
 * (\ref CS_LAGR_COUPLING_N_CONTRIB_TERMS values): particle volume and mass,
 * explicit momentum (3), implicit momentum, k or Rij (6), then mass,
 * explicit and implicit thermal source terms. Volume, mass and the last 3
 * terms are added to the source terms, the others subtracted.
 * Contributions seq[0], ..., seq[n-1] are applied in this order for each
 * cell, with the same results as successive calls to
 * cs_lagr_coupling_increment_part_contrib. Arrays may be in shared memory.
 *
 * \param[in]  n        number of contributions to apply
 * \param[in]  seq      ids of contributions to apply, in order
 * \param[in]  cell_id  cell id of contributions
 * \param[in]  terms    terms of contributions
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_coupling_apply_contribs(cs_lnum_t        n,
                                const cs_lnum_t  seq[],
                                const cs_lnum_t  cell_id[],
                                const cs_real_t  terms[])
{
  cs_lagr_source_terms_t *lag_st = cs_glob_lagr_source_terms;
  const cs_lagr_model_t *lagr_model = cs_glob_lagr_model;
  const cs_lagr_specific_physics_t *sp = cs_glob_lagr_specific_physics;

  /* Active source terms (same conditions as
     cs_lagr_coupling_increment_part_contrib) */

  const bool st_dyn = (lag_st->has_twoway_dyn == 1);
  const bool st_mass
    = (    lag_st->has_twoway_mass == 1
       && (sp->solve_mass == 1 || sp->solve_diameter == 1));
  const bool st_thermal
    = (    lag_st->has_twoway_thermal == 1
       && lagr_model->physical_model == CS_LAGR_PHYS_HEAT
       && sp->solve_temperature == 1);

  if (!st_dyn && !st_mass && !st_thermal)
    return;

  CS_PROFILE_FUNC_RANGE();

  const cs_lagr_extra_module_t *extra = cs_glob_lagr_extra_module;
  const cs_lnum_t n_cells = cs_glob_mesh->n_cells;

  const bool st_k = (   extra->turb_type == CS_TURB_LES
                     || (   extra->turb_type == CS_TURB_RANS
                         && extra->turb_order == CS_TURB_FIRST_ORDER
                         && extra->iturb != CS_TURB_SPALART_ALLMARAS));
  const bool st_rij = (   !st_k && extra->turb_type == CS_TURB_RANS
                       && extra->turb_order == CS_TURB_SECOND_ORDER);

  const int n_t = CS_LAGR_COUPLING_N_CONTRIB_TERMS;

  /* Stable ordering of contributions by cell (on host) */

  cs_lnum_t *cell_s = nullptr, *cell_e = nullptr, *order = nullptr;
  CS_MALLOC_HD(cell_s, n_cells, cs_lnum_t, cs_alloc_mode);
  CS_MALLOC_HD(cell_e, n_cells, cs_lnum_t, cs_alloc_mode);
  CS_MALLOC_HD(order, n, cs_lnum_t, cs_alloc_mode);

  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++)
    cell_e[c_id] = 0;
  for (cs_lnum_t k = 0; k < n; k++)
    cell_e[cell_id[seq[k]]] += 1;
  cs_lnum_t shift = 0, n_max_cell = 0;
  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
    cell_s[c_id] = shift;
    shift += cell_e[c_id];
    n_max_cell = cs::max(n_max_cell, cell_e[c_id]);
    cell_e[c_id] = cell_s[c_id];
  }
  for (cs_lnum_t k = 0; k < n; k++) {
    const cs_lnum_t c_id = cell_id[seq[k]];
    order[cell_e[c_id]] = seq[k];
    cell_e[c_id] += 1;
  }

  /* Current source terms (accumulated in the same order as the host
     update, for identical results) */

  cs_real_t *acc = nullptr;
  CS_MALLOC_HD(acc, (size_t)n_cells * n_t, cs_real_t, cs_alloc_mode);

  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
    cs_real_t *a = acc + (size_t)n_t*c_id;
    for (int j = 0; j < n_t; j++)
      a[j] = 0.;
    if (st_dyn) {
      a[0] = lag_st->volp[c_id];
      a[1] = lag_st->volm[c_id];
      for (int i = 0; i < 3; i++)
        a[2+i] = lag_st->t_st_vel[c_id][i];
      a[5] = lag_st->t_st_imp_vel[c_id];
      if (st_k)
        a[6] = lag_st->t_st_k[c_id];
      else if (st_rij) {
        for (int ij = 0; ij < 6; ij++)
          a[7+ij] = lag_st->t_st_rij[c_id][ij];
      }
    }
    if (st_mass)
      a[13] = lag_st->t_st_p[c_id];
    if (st_thermal) {
      a[14] = lag_st->t_st_t_e[c_id];
      a[15] = lag_st->t_st_t_i[c_id];
    }
  }

  /* One thread per cell, contributions of a cell processed sequentially:
     worthwhile on an accelerator only with enough cells, none of them
     much more crowded than the mean (same criterion as for particle
     statistics) */

  cs_dispatch_context ctx;
  const bool use_gpu
    = (   cs_glob_lagr_time_scheme->particles_on_device > 0
       && n_cells >= 4096
       && n_max_cell <= 64 + 16 * (n / n_cells));
  ctx.set_use_gpu(use_gpu);

  if (use_gpu) {
    cs_lagr_prefetch_h2d(cell_s, n_cells * sizeof(cs_lnum_t));
    cs_lagr_prefetch_h2d(cell_e, n_cells * sizeof(cs_lnum_t));
    cs_lagr_prefetch_h2d(order, n * sizeof(cs_lnum_t));
    cs_lagr_prefetch_h2d(acc, (size_t)n_cells * n_t * sizeof(cs_real_t));
  }

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
    cs_real_t *a = acc + (size_t)n_t*c_id;
    for (cs_lnum_t k = cell_s[c_id]; k < cell_e[c_id]; k++) {
      const cs_real_t *t = terms + (size_t)n_t*order[k];
      if (st_dyn) {
        a[0] += t[0];
        a[1] += t[1];
        for (int i = 0; i < 3; i++)
          a[2+i] -= t[2+i];
        a[5] -= t[5];
        if (st_k)
          a[6] -= t[6];
        else if (st_rij) {
          for (int ij = 0; ij < 6; ij++)
            a[7+ij] -= t[7+ij];
        }
      }
      if (st_mass)
        a[13] += t[13];
      if (st_thermal) {
        a[14] += t[14];
        a[15] += t[15];
      }
    }
  });
  ctx.wait();

  if (use_gpu)
    cs_lagr_prefetch_d2h(acc, (size_t)n_cells * n_t * sizeof(cs_real_t));

  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
    const cs_real_t *a = acc + (size_t)n_t*c_id;
    if (st_dyn) {
      lag_st->volp[c_id] = a[0];
      lag_st->volm[c_id] = a[1];
      for (int i = 0; i < 3; i++)
        lag_st->t_st_vel[c_id][i] = a[2+i];
      lag_st->t_st_imp_vel[c_id] = a[5];
      if (st_k)
        lag_st->t_st_k[c_id] = a[6];
      else if (st_rij) {
        for (int ij = 0; ij < 6; ij++)
          lag_st->t_st_rij[c_id][ij] = a[7+ij];
      }
    }
    if (st_mass)
      lag_st->t_st_p[c_id] = a[13];
    if (st_thermal) {
      lag_st->t_st_t_e[c_id] = a[14];
      lag_st->t_st_t_i[c_id] = a[15];
    }
  }

  CS_FREE(acc);
  CS_FREE(order);
  CS_FREE(cell_e);
  CS_FREE(cell_s);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Finalize source terms for Lagrangian 2-way coupling by treating
 *         cell-attached properties.
 *
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_coupling_finalize(void)
{
  CS_PROFILE_FUNC_RANGE();

  cs_lagr_extra_module_t *extra = cs_glob_lagr_extra_module;
  cs_lnum_t n_cells = cs_glob_mesh->n_cells;

  cs_lagr_source_terms_t *lag_st = cs_glob_lagr_source_terms;
  bool is_time_averaged = (   cs_glob_lagr_time_scheme->isttio == 1
                           && lag_st->npts > 0);

  cs_dispatch_context ctx;

  /* Synchronize host-written source-term buffers to the device once per
     time step (single explicit copies instead of unified-memory page
     fault migrations). No-ops for shared-allocation (field) arrays. */

  if (lag_st->t_st_vel     != nullptr) cs_sync_h2d(lag_st->t_st_vel);
  if (lag_st->t_st_imp_vel != nullptr) cs_sync_h2d(lag_st->t_st_imp_vel);
  if (lag_st->t_st_k       != nullptr) cs_sync_h2d(lag_st->t_st_k);
  if (lag_st->t_st_rij     != nullptr) cs_sync_h2d(lag_st->t_st_rij);
  if (lag_st->t_st_p       != nullptr) cs_sync_h2d(lag_st->t_st_p);
  if (lag_st->t_st_t_e     != nullptr) cs_sync_h2d(lag_st->t_st_t_e);
  if (lag_st->t_st_t_i     != nullptr) cs_sync_h2d(lag_st->t_st_t_i);
  if (lag_st->t_st_evap    != nullptr) cs_sync_h2d(lag_st->t_st_evap);
  cs_sync_h2d(lag_st->volp);

  /*Note: t_* stands for temporary array, used in case of time moments */
  cs_real_t    *t_st_p = lag_st->t_st_p;
  cs_real_3_t  *t_st_vel = lag_st->t_st_vel;
  cs_real_t    *t_st_imp_vel = lag_st->t_st_imp_vel;
  cs_real_6_t  *t_st_rij = lag_st->t_st_rij;
  cs_real_t    *t_st_evap = lag_st->t_st_evap;
  cs_real_t    *t_st_k = lag_st->t_st_k;
  cs_real_t    *t_st_t_e = lag_st->t_st_t_e;
  cs_real_t    *t_st_t_i = lag_st->t_st_t_i;
  cs_real_t    *volp = lag_st->volp;
  cs_real_t    *volm = lag_st->volm;

  /* Number of passes for steady source terms */
  if (   cs_glob_lagr_time_scheme->isttio == 1
      && cs_glob_time_step->nt_cur >= cs_glob_lagr_source_terms->nstits)
    lag_st->npts += 1;

  lag_st->ntxerr = 0;
  lag_st->vmax = 0.0;
  lag_st->tmamax = 0.0;

  /* Check that the maximum admissible volume fraction of particles
     is not exceeded in some cells.
     ============================================================== */

  const cs_real_t tvmax = 0.8;
  const cs_real_t *cell_vol = cs_glob_mesh_quantities->cell_vol;

  if (cs_glob_lagr_source_terms->has_twoway_dyn == 1) {
    cs_real_3_t *vel = (cs_real_3_t *)extra->vel->val;
    const cs_real_3_t *d_vel
      = (const cs_real_3_t *)cs_get_device_ptr_const(vel);
    const cs_real_3_t *d_t_st_vel
      = (const cs_real_3_t *)cs_get_device_ptr_const(t_st_vel);
    if (   extra->turb_type == CS_TURB_LES
        || (   extra->turb_type == CS_TURB_RANS
            && extra->turb_order == CS_TURB_FIRST_ORDER
            && extra->iturb != CS_TURB_SPALART_ALLMARAS)) {

      /* In v2f the Lagrangian STs only influence k and epsilon
         (difficult to write something for v2, which loses its meaning as
       "Rij component") */

      cs_real_t *d_t_st_k = (cs_real_t *)cs_get_device_ptr(t_st_k);
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        d_t_st_k[c_id] -= cs_math_3_dot_product(d_vel[c_id], d_t_st_vel[c_id]);
      });
      ctx.wait();
    }
    else if (   extra->turb_type == CS_TURB_RANS
             && extra->turb_order == CS_TURB_SECOND_ORDER) {
      /* Local copies for the device lambda: static arrays _iv2t/_jv2t
         are not accessible on device. */
      const cs_lnum_t iv2t[6] = {0, 1, 2, 0, 1, 0};
      const cs_lnum_t jv2t[6] = {0, 1, 2, 1, 2, 2};
      cs_real_6_t *d_t_st_rij = (cs_real_6_t *)cs_get_device_ptr(t_st_rij);
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        for (cs_lnum_t ij = 0; ij < 6; ij++) {
          cs_lnum_t i = iv2t[ij];
          cs_lnum_t j = jv2t[ij];

          d_t_st_rij[c_id][ij] -= ( d_vel[c_id][i] * d_t_st_vel[c_id][j]
                                  + d_vel[c_id][j] * d_t_st_vel[c_id][i]);
        }
      });
      ctx.wait();
    }
  }

  /* Scalar checks on host: volp/volm are valid host buffers, cell_vol
     and cromf->val are shared read-mostly arrays. */

  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {

    cs_real_t mf   = cell_vol[c_id] * extra->cromf->val[c_id];
    cs_real_t tauv = volp[c_id] / cell_vol[c_id];
    cs_real_t taum = volm[c_id] / mf;

    if (tauv > tvmax) {
      lag_st->ntxerr++;
      cs_glob_lagr_source_terms->ntxerr++;;
    }
    lag_st->vmax = cs::max(tauv, lag_st->vmax);
    lag_st->tmamax = cs::max(taum, lag_st->tmamax);
  }

  /* Zero source terms of cells exceeding the allowed volume fraction
     on device (uses the device copies synchronized above). */

  {
    const cs_real_t *d_volp
      = (const cs_real_t *)cs_get_device_ptr_const(volp);
    const cs_real_t *d_cell_vol
      = (const cs_real_t *)cs_get_device_ptr_const(cell_vol);

    cs_real_3_t *d_t_st_vel
      = (t_st_vel != nullptr) ? (cs_real_3_t *)cs_get_device_ptr(t_st_vel)
                              : nullptr;
    cs_real_t *d_t_st_imp_vel
      = (t_st_imp_vel != nullptr) ? (cs_real_t *)cs_get_device_ptr(t_st_imp_vel)
                                  : nullptr;
    cs_real_t *d_t_st_k
      = (t_st_k != nullptr) ? (cs_real_t *)cs_get_device_ptr(t_st_k)
                            : nullptr;
    cs_real_6_t *d_t_st_rij
      = (t_st_rij != nullptr) ? (cs_real_6_t *)cs_get_device_ptr(t_st_rij)
                              : nullptr;
    cs_real_t *d_t_st_t_e
      = (t_st_t_e != nullptr) ? (cs_real_t *)cs_get_device_ptr(t_st_t_e)
                              : nullptr;
    cs_real_t *d_t_st_t_i
      = (t_st_t_i != nullptr) ? (cs_real_t *)cs_get_device_ptr(t_st_t_i)
                              : nullptr;

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      cs_real_t tauv = d_volp[c_id] / d_cell_vol[c_id];

      if (tauv > tvmax) {

        if (d_t_st_vel != nullptr) {
          for (cs_lnum_t j = 0; j < 3; j++)
            d_t_st_vel[c_id][j] = 0.0;
        }

        if (d_t_st_imp_vel != nullptr)
          d_t_st_imp_vel[c_id] = 0.0;

        if (d_t_st_k != nullptr)
          d_t_st_k[c_id] = 0.0;

        if (d_t_st_rij != nullptr) {
          for (cs_lnum_t j = 0; j < 6; j++)
            d_t_st_rij[c_id][j] = 0.0;
        }

        if (d_t_st_t_e != nullptr)
          d_t_st_t_e[c_id] = 0.0;

        if (d_t_st_t_i != nullptr)
          d_t_st_t_i[c_id] = 0.0;
      }
    });
    ctx.wait();
  }

  /* Time average of source terms
     ============================ */

  cs_real_t   *st_p       = nullptr;
  cs_real_3_t *st_vel     = nullptr;
  cs_real_t   *st_imp_vel = nullptr;
  cs_real_6_t *st_rij     = nullptr;
  cs_real_t   *st_k       =  nullptr;
  cs_real_t   *st_t_e     =  nullptr;
  cs_real_t   *st_t_i     =  nullptr;
  cs_real_t   *st_evap    =  nullptr;

  if (is_time_averaged) {
    /* Host copy for device lambdas (lag_st is a host struct). */
    const cs_real_t npts = lag_st->npts;

    cs_field_t *f_st_p = cs_field_try("lagr_st_pressure");
    cs_field_t *f_st_vel = cs_field_try("lagr_st_velocity");
    cs_field_t *f_st_imp_vel = cs_field_try("lagr_st_imp_velocity");
    cs_field_t *f_st_rij = cs_field_try("lagr_st_rij");
    cs_field_t *f_st_k = cs_field_try("lagr_st_k");
    cs_field_t *f_st_t_e = cs_field_try("lagr_st_temperature");
    cs_field_t *f_st_t_i = cs_field_try("lagr_st_imp_temperature");
    cs_field_t *f_st_evap = cs_field_try("lagr_st_evaporation");

    if (f_st_p != nullptr) {
      st_p = f_st_p->val;
      cs_real_t *d_st_p = (cs_real_t *)cs_get_device_ptr(st_p);
      const cs_real_t *d_t_st_p
        = (const cs_real_t *)cs_get_device_ptr_const(t_st_p);
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        d_st_p[c_id]
          = (d_t_st_p[c_id] + (npts - 1.0) * d_st_p[c_id])
          / npts;
      });
      ctx.wait();

      /* Save TIME AVERAGED thermal power of rain if needed for post-processing */
      cs_field_t *f_evap_rate_rain = cs_field_try("evaporation_rate_rain");
      if (f_evap_rate_rain != nullptr) {
        cs_real_t *evap_rate_rain
          = (cs_real_t *)cs_get_device_ptr(f_evap_rate_rain->val);
        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
          evap_rate_rain[c_id] = d_st_p[c_id];
        });
        ctx.wait();
      }

    }

    if (f_st_vel != nullptr) {
      st_vel = (cs_real_3_t*)(f_st_vel->val);
      cs_real_3_t *d_st_vel = (cs_real_3_t *)cs_get_device_ptr(st_vel);
      const cs_real_3_t *d_t_st_vel
        = (const cs_real_3_t *)cs_get_device_ptr_const(t_st_vel);
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        for (cs_lnum_t j = 0; j < 3; j++) {
          d_st_vel[c_id][j]
            =    (d_t_st_vel[c_id][j] + (npts - 1.0) * d_st_vel[c_id][j])
               / npts;
        }
      });
      ctx.wait();
    }

    if (f_st_imp_vel != nullptr) {
      st_imp_vel = f_st_imp_vel->val;
      cs_real_t *d_st_imp_vel = (cs_real_t *)cs_get_device_ptr(st_imp_vel);
      const cs_real_t *d_t_st_imp_vel
        = (const cs_real_t *)cs_get_device_ptr_const(t_st_imp_vel);
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        d_st_imp_vel[c_id]
          = (d_t_st_imp_vel[c_id] + (npts - 1.0) * d_st_imp_vel[c_id])
          / npts;
      });
      ctx.wait();
    }

    if (f_st_k != nullptr) {
      st_k = f_st_k->val;
      cs_real_t *d_st_k = (cs_real_t *)cs_get_device_ptr(st_k);
      const cs_real_t *d_t_st_k
        = (const cs_real_t *)cs_get_device_ptr_const(t_st_k);
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        d_st_k[c_id]
          = (d_t_st_k[c_id] + (npts - 1.0) * d_st_k[c_id])
          / npts;
      });
      ctx.wait();
    }

    if (f_st_rij != nullptr) {
      st_rij = (cs_real_6_t*)f_st_rij->val;
      cs_real_6_t *d_st_rij = (cs_real_6_t *)cs_get_device_ptr(st_rij);
      const cs_real_6_t *d_t_st_rij
        = (const cs_real_6_t *)cs_get_device_ptr_const(t_st_rij);
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        for (cs_lnum_t j = 0; j < 6; j++) {
          d_st_rij[c_id][j]
            =    (d_t_st_rij[c_id][j] + (npts - 1.0) * d_st_rij[c_id][j])
               / npts;
        }
      });
      ctx.wait();
    }

    if (f_st_t_e != nullptr) {
      st_t_e = f_st_t_e->val;
      cs_real_t *d_st_t_e = (cs_real_t *)cs_get_device_ptr(st_t_e);
      const cs_real_t *d_t_st_t_e
        = (const cs_real_t *)cs_get_device_ptr_const(t_st_t_e);
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        d_st_t_e[c_id]
          = (d_t_st_t_e[c_id] + (npts - 1.0) * d_st_t_e[c_id])
          / npts;
      });
      ctx.wait();

      /* Save TIME AVERAGED thermal power of rain if needed for post-processing */
      cs_field_t *f_th_power_rain = cs_field_try("thermal_power_rain");
      if (f_th_power_rain != nullptr) {
        cs_real_t *th_power_rain
          = (cs_real_t *)cs_get_device_ptr(f_th_power_rain->val);
        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
          th_power_rain[c_id] = d_st_t_e[c_id];
        });
        ctx.wait();
      }
    }

    if (f_st_evap != nullptr) {
      st_evap = f_st_evap->val;
      cs_real_t *d_st_evap = (cs_real_t *)cs_get_device_ptr(st_evap);
      const cs_real_t *d_t_st_evap
        = (const cs_real_t *)cs_get_device_ptr_const(t_st_evap);
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        d_st_evap[c_id]
          = (d_t_st_evap[c_id] + (npts - 1.0) * d_st_evap[c_id])
          / npts;
      });
      ctx.wait();

      /* Save TIME AVERAGED evaporation rate of rain if needed for post-processing */
      cs_field_t *f_evap_rate_rain = cs_field_try("evaporation_rate_rain");
      if (f_evap_rate_rain != nullptr) {
        cs_real_t *evap_rate_rain
          = (cs_real_t *)cs_get_device_ptr(f_evap_rate_rain->val);
        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
          evap_rate_rain[c_id] = d_st_evap[c_id];
        });
        ctx.wait();
      }
    }

    if (f_st_t_i != nullptr) {
      st_t_i = f_st_t_i->val;
      cs_real_t *d_st_t_i = (cs_real_t *)cs_get_device_ptr(st_t_i);
      const cs_real_t *d_t_st_t_i
        = (const cs_real_t *)cs_get_device_ptr_const(t_st_t_i);
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        d_st_t_i[c_id]
          = (d_t_st_t_i[c_id] + (npts - 1.0) * d_st_t_i[c_id])
          / npts;
      });
      ctx.wait();
    }

    if (t_st_p != st_p)
      CS_FREE(t_st_p);

    if (t_st_vel != st_vel)
      CS_FREE(t_st_vel);

    if (t_st_imp_vel != st_imp_vel)
      CS_FREE(t_st_imp_vel);

    if (t_st_k != st_k)
      CS_FREE(t_st_k);

    if (t_st_rij != st_rij)
      CS_FREE(t_st_rij);

    if (t_st_t_e != st_t_e)
      CS_FREE(t_st_t_e);

    if (t_st_t_i != st_t_i)
      CS_FREE(t_st_t_i);

    if (t_st_evap != st_evap && t_st_evap != nullptr)
      CS_FREE(t_st_evap);

  }

  else {
    /* Save thermal power of rain if needed for post-processing */
    cs_field_t *f_th_power_rain = cs_field_try("thermal_power_rain");
    if (f_th_power_rain != nullptr && t_st_t_e != nullptr) {
      cs_real_t *th_power_rain
        = (cs_real_t *)cs_get_device_ptr(f_th_power_rain->val);
      const cs_real_t *d_t_st_t_e
        = (const cs_real_t *)cs_get_device_ptr_const(t_st_t_e);
      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        th_power_rain[c_id] = d_t_st_t_e[c_id];
      });
      ctx.wait();
    }

    /* Save evaporation rate of rain if needed for post-processing */
    cs_field_t *f_evap_rate_rain = cs_field_try("evaporation_rate_rain");
    if (f_evap_rate_rain != nullptr) {
      cs_real_t *evap_rate_rain
        = (cs_real_t *)cs_get_device_ptr(f_evap_rate_rain->val);
      if (t_st_p != nullptr) {
        const cs_real_t *d_t_st_p
          = (const cs_real_t *)cs_get_device_ptr_const(t_st_p);
        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
          evap_rate_rain[c_id] = d_t_st_p[c_id];
        });
        ctx.wait();
      }
      else if (t_st_evap != nullptr) {
        const cs_real_t *d_t_st_evap
          = (const cs_real_t *)cs_get_device_ptr_const(t_st_evap);
        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
          evap_rate_rain[c_id] = d_t_st_evap[c_id];
        });
        ctx.wait();
      }
    }

  }

  CS_FREE(volp);
  CS_FREE(volm);
}

/*----------------------------------------------------------------------------*/
