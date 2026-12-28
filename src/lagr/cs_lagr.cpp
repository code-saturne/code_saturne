/*============================================================================
 * Methods for particle parameters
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
 * Functions dealing with lagrangian initialization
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

#include "bft/bft_printf.h"

#include "base/cs_array.h"
#include "base/cs_base.h"
#include "base/cs_dispatch.h"
#include "base/cs_field.h"
#include "base/cs_field_operator.h"
#include "base/cs_field_pointer.h"
#include "base/cs_math.h"
#include "base/cs_mem.h"
#include "mesh/cs_mesh_location.h"

#include "base/cs_boundary_conditions.h"
#include "base/cs_boundary_zone.h"
#include "base/cs_volume_zone.h"

#include "base/cs_parameters.h"
#include "base/cs_prototypes.h"
#include "base/cs_time_step.h"
#include "base/cs_timer_stats.h"
#include "base/cs_physical_constants.h"
#include "base/cs_thermal_model.h"
#include "turb/cs_turbulence_model.h"
#include "pprt/cs_physical_model.h"
#include "atmo/cs_atmo.h"
#include "base/cs_parall.h"
#include "base/cs_post.h"
#include "base/cs_post_default.h"
#include "base/cs_profiling.h"
#include "base/cs_prototypes.h"
#include "rayt/cs_rad_transfer.h"
#include "base/cs_random.h"
#include "base/cs_velocity_pressure.h"

#include "gui/cs_gui_particles.h"
#include "gui/cs_gui_util.h"

#include "lagr/cs_lagr.h"

#include "lagr/cs_lagr_lec.h"
#include "lagr/cs_lagr_geom.h"
#include "lagr/cs_lagr_dlvo.h"
#include "lagr/cs_lagr_roughness.h"
#include "lagr/cs_lagr_clogging.h"
#include "lagr/cs_lagr_injection.h"
#include "lagr/cs_lagr_aux_mean_fluid_quantities.h"
#include "lagr/cs_lagr_coupling.h"
#include "lagr/cs_lagr_new.h"
#include "lagr/cs_lagr_particle.h"
#include "lagr/cs_lagr_resuspension.h"
#include "lagr/cs_lagr_stat.h"
#include "lagr/cs_lagr_tracking.h"
#include "lagr/cs_lagr_print.h"
#include "lagr/cs_lagr_poisson.h"
#include "lagr/cs_lagr_post.h"
#include "lagr/cs_lagr_sde.h"
#include "lagr/cs_lagr_sde_model.h"
#include "lagr/cs_lagr_orientation.h"
#include "lagr/cs_lagr_prototypes.h"
#include "lagr/cs_lagr_agglo.h"
#include "lagr/cs_lagr_fragmentation.h"


/*----------------------------------------------------------------------------
 *  Header for the current file
 *----------------------------------------------------------------------------*/

#include "lagr/cs_lagr.h"

/*----------------------------------------------------------------------------*/

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*============================================================================
 * Type definitions
 *============================================================================*/

/*============================================================================
 * Local structure definitions
 *============================================================================*/

/*----------------------------------------------------------------------------
 * Scoped Lagrangian sub-stage: switches the timer statistics to the given
 * stage (if defined) for the lifetime of the object, then back.
 * Combine with CS_PROFILE_RANGE for the matching profiler range.
 *----------------------------------------------------------------------------*/

class _lagr_stage_timer {

public:

  _lagr_stage_timer(const char  *stage_name)
  {
    _t_top_id = cs_timer_stats_switch(cs_timer_stats_id_by_name(stage_name));
  }

  ~_lagr_stage_timer()
  {
    if (_t_top_id > -1)
      cs_timer_stats_switch(_t_top_id);
  }

private:

  int  _t_top_id;

};

/*=============================================================================
 * Local Enumeration definitions
 *============================================================================*/

/*============================================================================
 * Static global variables
 *============================================================================*/

/* Fixed-size parameters */

cs_lagr_const_dim_t _lagr_const_dim
  = {.nusbrd = 10,
     .ndlaim = 10,
     .ncharm2 = 5,
     .nlayer = 5};

const cs_lagr_const_dim_t *cs_glob_lagr_const_dim
  = (const cs_lagr_const_dim_t *)(&_lagr_const_dim);

/* General dimensions */

cs_lagr_dim_t _lagr_dim = {.n_boundary_stats = 0};

cs_lagr_dim_t *cs_glob_lagr_dim = &_lagr_dim;

/* Time and Lagrangian-Eulerian coupling scheme */

static cs_lagr_time_scheme_t _lagr_time_scheme
  = {.iilagr = CS_LAGR_OFF,
     .isttio = 0,
     .isuila = 1,
     .t_order = 0,
     .extended_t_scheme = 0,
     .interpol_field = CS_LAGR_INTERPOL_RT0,
     .interpol_field_limiter = CS_LAGR_INTERPOL_LIMITER_LOCAL,
     .ilapoi = 0,
     .iadded_mass = 0,
     .added_mass_const = 0,
     .cell_wise_integ = 1,
     .max_track_propagation_loops = 100,
     .max_perio_or_rank_crossed = 100,
     .particles_on_device = 0,
     .device_min_particles = 10000,
     .device_max_near_wall_fraction = 0.5
  };

/* Main Lagrangian physical model parameters */

static cs_lagr_model_t  _lagr_model
  = {.physical_model = CS_LAGR_PHYS_OFF,
     .n_temperature_layers = 1,
     .cs_used = 1,
     .modcpl = 1,
     .idistu = -1,
     .idiffl = -1,
     .deposition = 0,
     .dlvo = 0,
     .roughness = 0,
     .resuspension = 0,
     .clogging = 0,
     .shape = 0,
     .consolidation = 0,
     .precipitation = 0,
     .fouling = 0,
     .agglomeration = 0,
     .fragmentation = 0,
     .n_stat_classes = 0,
     .n_user_variables = 0,
     .transport_GLM_rotated = false,
     .viscous_terms = false,
     .viscous_rij = CS_LAGR_VISCOUS_RIJ_OFF,
     .langevin_model = CS_LAGR_LANGEVIN_SLM,
     .molecular_diffusion_position = false,
     .sc_molecular = 1.0,
     .glm_consistent_pressure_t = 0.,
     .failsafe_mode = 0,
     .verbosity = 0};

/* particle counter structure and associated pointer */

static cs_lagr_particle_counter_t _lagr_particle_counter
  = {.n_g_cumulative_total = 0,
     .n_g_cumulative_failed = 0,
     .n_g_total = 0,
     .n_g_new = 0,
     .n_g_exit = 0,
     .n_g_merged = 0,
     .n_g_deposited = 0,
     .n_g_fouling = 0,
     .n_g_resuspended = 0,
     .n_g_failed = 0,
     .w_total = 0.,
     .w_new = 0.,
     .w_exit = 0.,
     .w_merged = 0.,
     .w_deposited = 0.,
     .w_fouling = 0.,
     .w_resuspended = 0.};

/* lagr specific physics structure and associated pointer */
static cs_lagr_specific_physics_t _cs_glob_lagr_specific_physics;

cs_lagr_specific_physics_t *cs_glob_lagr_specific_physics
  = &_cs_glob_lagr_specific_physics;

/* lagr reentrained model structure and associated pointer */
static cs_lagr_reentrained_model_t _lagr_reentrained_model
  = {.ireent = 0,
     .iflow = 0,
     .espasg = 0.,
     .denasp = 0.,
     .modyeq = 0.,
     .rayasp = 0.,
     .rayasg = 0.,
     .wall_seen_model = 0,
     .rocking_model = 0};
cs_lagr_reentrained_model_t *cs_glob_lagr_reentrained_model
  = &_lagr_reentrained_model;

/* lagr precipitation model structure and associated pointer */
static cs_lagr_precipitation_model_t _cs_glob_lagr_precipitation_model
  = {0, 0, 0, nullptr, nullptr, nullptr};
cs_lagr_precipitation_model_t *cs_glob_lagr_precipitation_model
  = &_cs_glob_lagr_precipitation_model;

/* lagr clogging model structure and associated pointer */
static cs_lagr_clogging_model_t _cs_glob_lagr_clogging_model = {0, 0, 0, 0, 0};
cs_lagr_clogging_model_t *cs_glob_lagr_clogging_model
  = &_cs_glob_lagr_clogging_model;

/* lagr non-spherical model structure and associated pointer */
static cs_lagr_shape_model_t _cs_glob_lagr_shape_model = {0};
cs_lagr_shape_model_t *cs_glob_lagr_shape_model
  = &_cs_glob_lagr_shape_model;

/* lagr agglomeration model structure and associated pointer */
static cs_lagr_agglomeration_model_t _cs_glob_lagr_agglomeration_model
  = {.n_max_classes = 10000,
     .min_stat_weight = 0.,
     .max_stat_weight = 0.,
     .scalar_kernel = 0.,
     .base_diameter = 0.};

cs_lagr_agglomeration_model_t *cs_glob_lagr_agglomeration_model
  = &_cs_glob_lagr_agglomeration_model;

/* lagr fragmentation model structure and associated pointer */
static cs_lagr_fragmentation_model_t _cs_glob_lagr_fragmentation_model
  = {.scalar_kernel = 0.,
     .base_diameter = 0.,
     .function_kernel = nullptr};

cs_lagr_fragmentation_model_t *cs_glob_lagr_fragmentation_model
  = &_cs_glob_lagr_fragmentation_model;

/* lagr consolidation model structure and associated pointer */
static cs_lagr_consolidation_model_t _cs_glob_lagr_consolidation_model
  = {0, 0, 0, 0};
cs_lagr_consolidation_model_t *cs_glob_lagr_consolidation_model
  = &_cs_glob_lagr_consolidation_model;

/*! current time step status */

static cs_lagr_time_step_t _cs_glob_lagr_time_step
  = {.dtp = 0.,
     .ttclag = 0.};

/* Lagrangian source terms structure and associated pointer */
static cs_lagr_source_terms_t _cs_glob_lagr_source_terms = {};

cs_lagr_source_terms_t *cs_glob_lagr_source_terms
= &_cs_glob_lagr_source_terms;

/* lagr encrustation structure and associated pointer */
static cs_lagr_encrustation_t _cs_glob_lagr_encrustation
  = {0, 0, nullptr, nullptr, nullptr, nullptr, 0} ;
cs_lagr_encrustation_t *cs_glob_lagr_encrustation
  = &_cs_glob_lagr_encrustation;

/* lagr physico chemical structure and associated pointer */
static cs_lagr_physico_chemical_t _cs_glob_lagr_physico_chemical
= {0, 0, 0, 0, 0, 0, 0};
cs_lagr_physico_chemical_t *cs_glob_lagr_physico_chemical
  = &_cs_glob_lagr_physico_chemical;

/* lagr brownian structure and associated pointer */
static cs_lagr_brownian_t _cs_glob_lagr_brownian = {0};
cs_lagr_brownian_t *cs_glob_lagr_brownian = &_cs_glob_lagr_brownian;

/* lagr boundary interactions structure and associated pointer */
static cs_lagr_boundary_interactions_t _cs_glob_lagr_boundary_interactions
  = {.npstf = 0,
     .npstft = 0,
     .has_part_impact_nbr = 0,
     .iclgst = 0,
     .inbr = -1,
     .inclg = -1,
     .inclgt = -1,
     .iclogt = -1,
     .iclogh = -1,
     .iscovc = -1,
     .ihdepm = -1,
     .ihdepv = -1,
     .ihdiam = -1,
     .ihsum = -1,
     .tstatp = 0.,
     .nombrd = nullptr};

cs_lagr_boundary_interactions_t *cs_glob_lagr_boundary_interactions
  = &_cs_glob_lagr_boundary_interactions;

static cs_lagr_extra_module_t *_lagr_extra_module = nullptr;
cs_lagr_extra_module_t *cs_glob_lagr_extra_module = nullptr;

/* lagr extra modules and associated pointer */
/* initialize for all the continuous phases */
static void _lagr_map_field_initialize(cs_lnum_t n_phases)
{
  CS_REALLOC(_lagr_extra_module, n_phases, cs_lagr_extra_module_t);
  for (int phase_id = 0; phase_id < n_phases; phase_id++) {
    _lagr_extra_module[phase_id].n_phases = n_phases;
    _lagr_extra_module[phase_id].iturb = 0;
    _lagr_extra_module[phase_id].turb_type = CS_TURB_NONE;
    _lagr_extra_module[phase_id].turb_order = -1;
    _lagr_extra_module[phase_id].itytur = 0;
    _lagr_extra_module[phase_id].ncharb = 0;
    _lagr_extra_module[phase_id].ncharm = 0;
    _lagr_extra_module[phase_id].radiative_model = 0;
    _lagr_extra_module[phase_id].icp = -1;
    _lagr_extra_module[phase_id].cmu = 0;
    _lagr_extra_module[phase_id].visls0 = 0;
    _lagr_extra_module[phase_id].ustar = nullptr;
    _lagr_extra_module[phase_id].tstar = nullptr;
    _lagr_extra_module[phase_id].cromf = nullptr;
    _lagr_extra_module[phase_id].pressure = nullptr;
    _lagr_extra_module[phase_id].scal_t = nullptr;
    _lagr_extra_module[phase_id].temperature = nullptr;
    _lagr_extra_module[phase_id].temperature_scale
      = cs_glob_thermal_model->temperature_scale;
    _lagr_extra_module[phase_id].temperature_variance = nullptr;
    _lagr_extra_module[phase_id].temperature_turbulent_flux = nullptr;
    _lagr_extra_module[phase_id].vel = nullptr;
    _lagr_extra_module[phase_id].alpha = nullptr;
    _lagr_extra_module[phase_id].viscl = nullptr;
    _lagr_extra_module[phase_id].cpro_viscls = nullptr;
    _lagr_extra_module[phase_id].cpro_cp = nullptr;
    _lagr_extra_module[phase_id].rad_energy = nullptr;
    _lagr_extra_module[phase_id].x_oxyd = nullptr;
    _lagr_extra_module[phase_id].x_eau = nullptr;
    _lagr_extra_module[phase_id].x_m = nullptr;
    _lagr_extra_module[phase_id].cvar_k = nullptr;
    _lagr_extra_module[phase_id].cvar_gradk = nullptr;
    _lagr_extra_module[phase_id].cvar_ep = nullptr;
    _lagr_extra_module[phase_id].cvar_omg = nullptr;
    _lagr_extra_module[phase_id].cvar_rij = nullptr;
    _lagr_extra_module[phase_id].cvar_gradrij = nullptr;
    _lagr_extra_module[phase_id].grad_pr = nullptr;
    _lagr_extra_module[phase_id].grad_vel = nullptr;
    _lagr_extra_module[phase_id].grad_tempf = nullptr;
    _lagr_extra_module[phase_id].lagr_time = nullptr;
    _lagr_extra_module[phase_id].rij_visc_noise = nullptr;
    _lagr_extra_module[phase_id].grad_lagr_time = nullptr;
    _lagr_extra_module[phase_id].anisotropic_lagr_time = nullptr;
    _lagr_extra_module[phase_id].anisotropic_bx = nullptr;
    _lagr_extra_module[phase_id].grad_lagr_time_r_et = nullptr;
    _lagr_extra_module[phase_id].anisotropic_euler = nullptr;
    _lagr_extra_module[phase_id].cell_vel_min = nullptr;
    _lagr_extra_module[phase_id].cell_vel_max = nullptr;
    for (int i = 0; i < 9; i++)
      _lagr_extra_module[phase_id].grad_cov_skp[i] = nullptr;
    for (int i = 0; i < 6; i++)
      _lagr_extra_module[phase_id].grad_cov_sk[i] = nullptr;
  }
  cs_glob_lagr_extra_module = _lagr_extra_module;
}

/* boundary and volume condition data */

static cs_lagr_zone_data_t  *_boundary_conditions = nullptr;
static cs_lagr_zone_data_t  *_volume_conditions = nullptr;

/*============================================================================
 * Global variables
 *============================================================================*/

/* Pointers to global structures; some may be const-qualified in the future
   to set to read-only outside accessor functions, but this is not done
   at this stage, as the API is not yet stabilized */

cs_lagr_time_scheme_t       *cs_glob_lagr_time_scheme = &_lagr_time_scheme;
cs_lagr_model_t             *cs_glob_lagr_model = &_lagr_model;

const cs_lagr_particle_counter_t  *cs_glob_lagr_particle_counter
                                     = &_lagr_particle_counter;

int cs_glob_lagr_log_frequency_n = 1; /* log every frequency_n time steps */

cs_lagr_time_step_t *cs_glob_lagr_time_step = &_cs_glob_lagr_time_step;

cs_real_t *bound_stat = nullptr;

const cs_lagr_zone_data_t     *cs_glob_lagr_boundary_conditions = nullptr;
const cs_lagr_zone_data_t     *cs_glob_lagr_volume_conditions = nullptr;

cs_lagr_internal_condition_t  *cs_glob_lagr_internal_conditions = nullptr;

/* Geometry helper arrays */
/*------------------------*/

/*! Projection matrices for global to local coordinates on boundary faces */

cs_real_33_t  *cs_glob_lagr_b_face_proj = nullptr;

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

static char *_field_name(const char *field_radical, const int index)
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

static void
_lagr_map_fields_default(void)
{
  int n_phases = _lagr_extra_module[0].n_phases;
  int l_id = -1;

  for (int phase_id = 0; phase_id < n_phases; phase_id++) {
    if (cs_glob_physical_model_flag[CS_COMBUSTION_COAL] >= 0) {
      _lagr_extra_module[phase_id].cromf = cs_field_by_name_try("rho_gas");
    }
    else {
      _lagr_extra_module[phase_id].cromf = cs_field_by_name_try("density");
    }

    _lagr_extra_module[phase_id].pressure = cs_field_by_name_try("pressure");
    _lagr_extra_module[phase_id].rad_energy = cs_field_by_name_try("rad_energy");

    if (cs_glob_lagr_model->cs_used == 0) {
      /* we are using neptune_cfd */

      /* Get the field names with the indexes */
      /* field name */
      char *f_name = nullptr;

      /* Create the field name
       * Gather the field
       * And free the name */
      f_name = _field_name("lagr_velocity", phase_id);
      _lagr_extra_module[phase_id].vel = cs_field_by_name_try(f_name);
      CS_FREE(f_name);

      /* TODO: not correctly defined for LES */
      f_name = _field_name("lagr_k", phase_id);
      _lagr_extra_module[phase_id].cvar_k = cs_field_by_name_try(f_name);
      CS_FREE(f_name);

      f_name = _field_name("lagr_gradk", phase_id);
      _lagr_extra_module[phase_id].cvar_gradk = cs_field_by_name_try(f_name);
      CS_FREE(f_name);

      f_name = _field_name("lagr_rij", phase_id);
      _lagr_extra_module[phase_id].cvar_rij = cs_field_by_name_try(f_name);
      CS_FREE(f_name);

      f_name = _field_name("lagr_gradrij", phase_id);
      _lagr_extra_module[phase_id].cvar_gradrij = cs_field_by_name_try(f_name);
      CS_FREE(f_name);

      f_name = _field_name("lagr_epsilon", phase_id);
      _lagr_extra_module[phase_id].cvar_ep = cs_field_by_name_try(f_name);
      CS_FREE(f_name);

      f_name = _field_name("lagr_density", phase_id);
      _lagr_extra_module[phase_id].cromf = cs_field_by_name_try(f_name);
      CS_FREE(f_name);

      f_name = _field_name("molecular_viscosity", phase_id);
      _lagr_extra_module[phase_id].viscl = cs_field_by_name_try(f_name);
      CS_FREE(f_name);

      f_name = _field_name("lagr_alpha", phase_id);
      _lagr_extra_module[phase_id].alpha = cs_field_by_name_try(f_name);
      CS_FREE(f_name);

      f_name = _field_name("lagr_wall_friction_velocity", phase_id);
      _lagr_extra_module[phase_id].ustar = cs_field_by_name_try(f_name);
      CS_FREE(f_name);

      f_name = _field_name("lagr_time", phase_id);
      _lagr_extra_module[phase_id].lagr_time = cs_field_by_name_try(f_name);
      CS_FREE(f_name);

      _lagr_extra_module[phase_id].cvar_omg = nullptr;
      _lagr_extra_module[phase_id].scal_t
        = cs_field_by_name_try("lagr_enthalpy");
      _lagr_extra_module[phase_id].cpro_viscls
        = cs_field_by_name_try("lagr_thermal_conductivity");
      _lagr_extra_module[phase_id].cpro_cp
        = cs_field_by_name_try("lagr_specific_heat");
      _lagr_extra_module[phase_id].temperature
        = cs_field_by_name_try("lagr_temperature");
      _lagr_extra_module[phase_id].temperature_variance
        = cs_field_by_name_try("temperature_variance");
      _lagr_extra_module[phase_id].temperature_variance
        = cs_field_by_name_try("temperature_turbulent_flux");

      _lagr_extra_module[phase_id].x_oxyd = nullptr;
      _lagr_extra_module[phase_id].x_eau  = nullptr;
      _lagr_extra_module[phase_id].x_m    = nullptr;

      const cs_field_t *f_scal_t = _lagr_extra_module[phase_id].scal_t;
      if (f_scal_t != nullptr) {
        _lagr_extra_module[phase_id].visls0
          = f_scal_t->get_key_double("diffusivity_ref");

        l_id = f_scal_t->get_key_int("diffusivity_id");
        if (l_id >= 0)
          _lagr_extra_module[phase_id].cpro_viscls = cs_field_by_id(l_id);
      }
    }
    else {
      /* we use code_saturne */
      _lagr_extra_module[phase_id].vel = cs_field_by_name_try("velocity");
      _lagr_extra_module[phase_id].cvar_omg = cs_field_by_name_try("omega");
      _lagr_extra_module[phase_id].cvar_rij = cs_field_by_name_try("rij");
      _lagr_extra_module[phase_id].viscl
        = cs_field_by_name_try("molecular_viscosity");
      _lagr_extra_module[phase_id].cpro_viscls = nullptr;

      _lagr_extra_module[phase_id].scal_t = cs_thermal_model_field();

      const cs_field_t *f_scal_t = _lagr_extra_module[phase_id].scal_t;
      if (f_scal_t != nullptr) {
        _lagr_extra_module[phase_id].visls0
          = f_scal_t->get_key_double("diffusivity_ref");

        l_id = f_scal_t->get_key_int("diffusivity_id");
        if (l_id >= 0)
          _lagr_extra_module[phase_id].cpro_viscls = cs_field_by_id(l_id);
      }

      _lagr_extra_module[phase_id].cvar_k = cs_field_by_name_try("k");
      /* using LES */
      if (_lagr_extra_module[phase_id].cvar_k == nullptr)
        _lagr_extra_module[phase_id].cvar_k = cs_field_by_name_try("k_sgs");
      if (_lagr_extra_module[phase_id].cvar_k == nullptr)
        _lagr_extra_module[phase_id].cvar_k = cs_field_by_name_try("lagr_k");

      _lagr_extra_module[phase_id].cvar_ep = cs_field_by_name_try("epsilon");
      /* using LES */
      if (_lagr_extra_module[phase_id].cvar_ep == nullptr)
        _lagr_extra_module[phase_id].cvar_ep
          = cs_field_by_name_try("epsilon_sgs");
      if (_lagr_extra_module[phase_id].cvar_ep == nullptr)
        _lagr_extra_module[phase_id].cvar_ep
          = cs_field_by_name_try("lagr_epsilon");

      _lagr_extra_module[phase_id].lagr_time
        = cs_field_by_name_try("lagr_time");

      _lagr_extra_module[phase_id].rij_visc_noise
        = cs_field_by_name_try("lagr_rij_viscous_noise");

      _lagr_extra_module[phase_id].cpro_cp
        = cs_field_by_name_try("specific_heat");
      _lagr_extra_module[phase_id].temperature
        = cs_field_by_name_try("temperature");
      _lagr_extra_module[phase_id].temperature_scale
        = cs_glob_thermal_model->temperature_scale;

      /* The thermal variable of the humid atmosphere is the liquid
         potential temperature. Fluid particles keep it as their thermal
         field, but the temperature seen by cooling tower droplets, which
         drives their heat and mass transfer, is the real temperature
         (Celsius). */
      if (   cs_glob_physical_model_flag[CS_ATMOSPHERIC] == CS_ATMO_HUMID
          && cs_glob_lagr_model->physical_model == CS_LAGR_PHYS_CTWR) {
        cs_field_t *f_t_real = cs_field_by_name_try("real_temperature");
        if (f_t_real != nullptr) {
          _lagr_extra_module[phase_id].temperature = f_t_real;
          _lagr_extra_module[phase_id].temperature_scale
            = CS_TEMPERATURE_SCALE_CELSIUS;
        }
      }

      _lagr_extra_module[phase_id].temperature_variance
        = cs_field_by_name_try("temperature_variance");
      _lagr_extra_module[phase_id].temperature_variance
        = cs_field_by_name_try("temperature_turbulent_flux");

      _lagr_extra_module[phase_id].x_oxyd = cs_field_by_name_try("ym_o2");
      _lagr_extra_module[phase_id].x_eau = cs_field_by_name_try("ym_h2o");
      _lagr_extra_module[phase_id].x_m = cs_field_by_name_try("xm");

      _lagr_extra_module[phase_id].ustar
        = cs_field_by_name_try("boundary_ustar");
      if (_lagr_extra_module[phase_id].ustar == nullptr)
        _lagr_extra_module[phase_id].ustar = cs_field_by_name_try("ustar");
      _lagr_extra_module[phase_id].tstar = cs_field_by_name_try("tstar");
    }
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Reallocate a zone injection data structure for a given zone and set.
 *
 * The data is reallocated (expanded) if needed, and section relative
 * to the given class id is set to default values.
 *
 * Note that the structure is allocated in one block, large enough to contain
 * the base structure and model-dependent arrays it may point to.
 *
 * \param[in]        location_id       id of associated location
 * \param[in]        zone_id           id of associated zone
 * \param[in]        set_id            id of requested class
 * \param[in, out]   n_injection_sets  number of injection sets for this zone
 * \param[in, out]   injection_sets    zone injection data for this zone
 */
/*----------------------------------------------------------------------------*/

static void
_zone_injection_set_init(int                        location_id,
                         int                        zone_id,
                         int                        set_id,
                         int                       *n_injection_sets,
                         cs_lagr_injection_set_t  **injection_sets)
{
  /* Simply reset if allocation is large enough */

  if (set_id < *n_injection_sets) {
    cs_lagr_injection_set_t *zis
      = (cs_lagr_injection_set_t *)((*injection_sets) + set_id);
    cs_lagr_injection_set_default(zis);
  }

  /* Reallocate memory so as to maintain
     sub-arrays at the end of the structure */

  else {

    cs_lagr_injection_set_t *_zis  = *injection_sets;
    CS_REALLOC(_zis, set_id+1, cs_lagr_injection_set_t);

    for (int i = *n_injection_sets; i <= set_id; i++) {

      cs_lagr_injection_set_t *zis = (cs_lagr_injection_set_t *)(_zis + i);

      memset(zis, 0, sizeof(cs_lagr_injection_set_t));

      zis->location_id = location_id;
      zis->zone_id = zone_id;
      zis->set_id = set_id;

      cs_lagr_injection_set_default(zis);

    }

    *n_injection_sets = set_id+1;
    *injection_sets = _zis;

  }
}

/*----------------------------------------------------------------------------
 * Initialize or update a zone data structure
 *
 * parameters:
 *   zone_data   <-> pointer to zone data structure pointer
 *   location_id <-- mesh location id
 *   n_zones     <-- number of zones
 *
 * returns:
 *   a new defined cs_lagr_injection_sets_t structure
 *----------------------------------------------------------------------------*/

static void
_update_zone_data_struct(cs_lagr_zone_data_t  **zone_data,
                         int                    location_id,
                         int                    n_zones)
{
  cs_lagr_zone_data_t  *zd = *zone_data;

  if (*zone_data == nullptr) {
    CS_MALLOC(zd, 1, cs_lagr_zone_data_t);
    zd->location_id = location_id;
    zd->n_zones = 0;
    zd->zone_type = nullptr;
    zd->n_injection_sets = nullptr;
    zd->injection_set = nullptr;
    zd->elt_type = nullptr;
    zd->particle_mass_balance = nullptr;
    zd->particle_heat_flow = nullptr;
    *zone_data = zd;
  }

  if (zd->n_zones < n_zones) {
    int n_stats = cs_glob_lagr_model->n_stat_classes + 1;
    CS_REALLOC(zd->zone_type, n_zones, int);
    CS_REALLOC(zd->n_injection_sets, n_zones, int);
    CS_REALLOC(zd->injection_set, n_zones, cs_lagr_injection_set_t *);
    CS_REALLOC(zd->particle_mass_balance, n_zones*n_stats, cs_real_t);
    if (cs_glob_lagr_specific_physics->solve_temperature)
      CS_REALLOC(zd->particle_heat_flow, n_zones*n_stats, cs_real_t);
    for (int i = zd->n_zones; i < n_zones; i++) {
      zd->zone_type[i] = -1;
      zd->n_injection_sets[i] = 0;
      zd->injection_set[i] = nullptr;
    }
    for (int i = zd->n_zones*n_stats; i < n_zones*n_stats; i++) {
      zd->particle_mass_balance[i] = 0;
      if (cs_glob_lagr_specific_physics->solve_temperature)
        zd->particle_heat_flow[i] = 0;
    }

    zd->n_zones = n_zones;
  }
}

/*----------------------------------------------------------------------------
 * Initialize a cs_lagr_internal_condition_t structure.
 *
 * returns:
 *   a new defined cs_lagr_internal_condition_t structure
 *----------------------------------------------------------------------------*/

static cs_lagr_internal_condition_t *
_create_internal_cond_struct(void)
{
  cs_lagr_internal_condition_t *internal_cond = nullptr;
  cs_mesh_t *mesh = cs_glob_mesh;

  CS_MALLOC(internal_cond, 1, cs_lagr_internal_condition_t);

  CS_MALLOC_HD(internal_cond->i_face_zone_id, mesh->n_i_faces, int,
               cs_alloc_mode);

  for (cs_lnum_t i = 0; i < mesh->n_i_faces; i++)
    internal_cond->i_face_zone_id[i] = -1;

  return internal_cond;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Update (or build) boundary face types.
 */
/*----------------------------------------------------------------------------*/

static void
_update_boundary_face_type(void)
{
  cs_lagr_zone_data_t *bcs = cs_lagr_get_boundary_conditions();

  const cs_mesh_t *mesh = cs_glob_mesh;

  CS_REALLOC_HD(bcs->elt_type, mesh->n_b_faces, char, cs_alloc_mode);

  for (cs_lnum_t i = 0; i < mesh->n_b_faces; i++)
    bcs->elt_type[i] = 0;

  for (int z_id = 0; z_id < bcs->n_zones; z_id++) {

    if (bcs->zone_type[z_id] < 0) /* ignore undefined zones */
      continue;

    char z_type = bcs->zone_type[z_id];

    const cs_zone_t  *z = cs_boundary_zone_by_id(z_id);
    for (cs_lnum_t i = 0; i < z->n_elts; i++)
      bcs->elt_type[z->elt_ids[i]] = z_type;

  }

  /* Check definitions */

  {
    int *bc_flag;
    CS_MALLOC_HD(bc_flag, mesh->n_b_faces, int, cs_alloc_mode);

    for (cs_lnum_t i = 0; i < mesh->n_b_faces; i++)
      bc_flag[i] = bcs->elt_type[i];

    cs_boundary_conditions_error(bc_flag, _("Lagrangian boundary type"));

    CS_FREE(bc_flag);
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Obtain the number of mesh cells occupied by at least one particle.
 *
 * \param[in]   p_set   pointer to particle data structure
 * \param[in]   start   start position in p_set
 * \param[in]   end     end position in p_set
 *
 * \return
 *   integer that gives the number of cells occupied by at least one particle
 *   in a particle sub-set
 */
/*----------------------------------------------------------------------------*/

static cs_lnum_t
_get_n_occupied_cells(cs_lagr_particle_set_t  &p_set,
                      cs_lnum_t                start,
                      cs_lnum_t                end)
{
  /*Initialization:
    counter for number of cells that contain particles */
  cs_lnum_t counter_particle_cells = 0;

  /* Main loop to update the counter */
  if (end - start > 1) {
    counter_particle_cells = 1;
    cs_lnum_t prev_cell_id
      = p_set.cell_id(start);
    cs_lnum_t curr_cell_id = prev_cell_id;
    for (cs_lnum_t p = start + 1; p < end; ++p) {
      curr_cell_id = p_set.cell_id(p);
      if (prev_cell_id != curr_cell_id)
        counter_particle_cells++;
      prev_cell_id = curr_cell_id;
    }
  }
  else if (p_set.n_particles == 1) {
    counter_particle_cells = 1;
  }

  return counter_particle_cells;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Obtain the index of cells that are occupied by at least one
 *         particle and the list of indices of the particle set that contain
 *         the first element in a cell
 *
 * The two arrays that contain this information need to be pre-allocated to
 * size n_occupied_cells and n_occupied_cells+1 respectively.
 *
 * The value of particle_gaps at index i contains the first particle in
 * in cell[i+1]. The last element of particle_gaps contains the size of p_set.
 *
 * \param[in]   p_set              id of associated location
 * \param[in]   start              id of associated zone
 * \param[in]   end                id of requested class
 * \param[in]   n_occupied_cells   number of cells that are occupied by particles
 * \param[out]  occupied_cell_ids  occupied_cell ids
 * \param[out]  particle_gaps      preallocated list of size n_occupied_cells+1
 *                                 that will contain the starting indices of
 *                                 particles that are in the current cell
 */
/*----------------------------------------------------------------------------*/

static void
_occupied_cells(cs_lagr_particle_set_t  &p_set,
                cs_lnum_t                start,
                cs_lnum_t                end,
                cs_lnum_t                n_occupied_cells,
                cs_lnum_t                occupied_cell_ids[],
                cs_lnum_t                particle_gaps[])
{
  if (end - start >= 1) {
    /* Initialization */
    cs_lnum_t prev_cell_id
      = p_set.cell_id(start);
    cs_lnum_t curr_cell_id = prev_cell_id;
    cs_lnum_t counter = 0;
    occupied_cell_ids[0] = curr_cell_id;
    particle_gaps[0] = 0;

    counter = 1;

    /* Update lists */
    for (cs_lnum_t part = start + 1; part < end; ++part) {
      curr_cell_id
        = p_set.cell_id(part);
      if (prev_cell_id != curr_cell_id) {
        occupied_cell_ids[counter] = curr_cell_id;
        particle_gaps[counter] = part;
        counter++;
      }
      prev_cell_id = curr_cell_id;
    }
    particle_gaps[n_occupied_cells] = p_set.n_particles;
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Obtain the number of particles to be deleted
 *
 * \param[in]        p_set             pointer to particle data structure
 * \param[in]        start             start position in p_set
 * \param[in]        end               end position in p_se
 *
 * \return:
 *   integer that gives the number of particles to be deleted in a particle sub-set
 */
/*----------------------------------------------------------------------------*/

static cs_lnum_t
_get_n_deleted(cs_lagr_particle_set_t  &p_set,
               cs_lnum_t                start,
               cs_lnum_t                end)
{
  cs_lnum_t res = 0;

  for (cs_lnum_t idx = start; idx < end; ++idx) {
    if (p_set.flag(idx, CS_LAGR_PART_TO_DELETE))
      res++;
  }
  return res;
}

/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*============================================================================
 * Public function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------
 * Initialize Lagrangian arrays
 *----------------------------------------------------------------------------*/

void
cs_lagr_initialize_extra(cs_lnum_t n_continuous_phases)
{
  _lagr_map_field_initialize(n_continuous_phases);
}

/*----------------------------------------------------------------------------
 * Initialize Lagrangian arrays
 *----------------------------------------------------------------------------*/

void
cs_lagr_init_arrays(void)
{
  cs_lnum_t  n_b_faces = cs_glob_mesh->n_b_faces;
  int   n_boundary_stats = cs_glob_lagr_dim->n_boundary_stats;

  assert(bound_stat == nullptr);

  if (n_boundary_stats > 0) {
    CS_MALLOC_HD(bound_stat, n_b_faces * n_boundary_stats, cs_real_t, cs_alloc_mode);
    cs_array_real_fill_zero(n_b_faces * n_boundary_stats, bound_stat);
  }
}

/*----------------------------------------------------------------------------
 * Free Lagrangian arrays
 *----------------------------------------------------------------------------*/

void
cs_lagr_finalize(void)
{
  int  n_boundary_stats = cs_glob_lagr_dim->n_boundary_stats;

  if (n_boundary_stats > 0) {
    assert(bound_stat != nullptr);
    CS_FREE(bound_stat);
  }

  CS_FREE(cs_glob_lagr_precipitation_model->nbprec);
  CS_FREE(cs_glob_lagr_precipitation_model->solub);

  CS_FREE(cs_glob_lagr_precipitation_model->mp_diss);

  /* geometry */

  CS_FREE(cs_glob_lagr_b_face_proj);

  /* encrustation pointers */

  CS_FREE(cs_glob_lagr_encrustation->enc1);
  CS_FREE(cs_glob_lagr_encrustation->enc2);
  CS_FREE(cs_glob_lagr_encrustation->tprenc);
  CS_FREE(cs_glob_lagr_encrustation->visref);

  /* boundary interaction pointers */

  for (int i = 0; i < cs_glob_lagr_dim->n_boundary_stats; i++)
    CS_FREE(cs_glob_lagr_boundary_interactions->nombrd[i]);
  CS_FREE(cs_glob_lagr_boundary_interactions->nombrd);

  /* Statistics */

  cs_lagr_stat_finalize();

  /* Also close log file (TODO move this) */

  cs_lagr_print_finalize();

  /* Close tracking structures */

  cs_lagr_tracking_finalize();

  cs_lagr_finalize_zone_conditions();

  /* Fluid gradients */
  cs_lagr_extra_module_t *extra = cs_glob_lagr_extra_module;
  for (int phase_id = 0; phase_id < extra->n_phases; phase_id++) {
    CS_FREE(extra[phase_id].grad_pr);
    CS_FREE(extra[phase_id].grad_vel);

    for (int i = 0; i < 9; i++) {
      CS_FREE(extra[phase_id].grad_cov_skp[i]);
    }
    for (int i = 0; i < 6; i++) {
      CS_FREE(extra[phase_id].grad_cov_sk[i]);
    }
    CS_FREE(extra[phase_id].grad_lagr_time);
    CS_FREE(extra[phase_id].grad_tempf);
    CS_FREE(extra[phase_id].grad_lagr_time_r_et);
    CS_FREE(extra[phase_id].anisotropic_lagr_time);
    CS_FREE(extra[phase_id].anisotropic_bx);
    CS_FREE(extra[phase_id].anisotropic_euler);
    CS_FREE(extra[phase_id].cell_vel_min);
    CS_FREE(extra[phase_id].cell_vel_max);
  }
  CS_FREE(cs_glob_lagr_extra_module);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Create additional fields needed by the Lagrangien model
 *
 * Most additional fields can be defined directly in
 * \ref cs_lagr_options_definition, but some fields may be mapped to
 * different fields based on the calling module (i.e. code_saturne or
 * neptune_cfd), and possibly defined after that call.
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_add_fields(void)
{
  if (cs_glob_lagr_time_scheme->iilagr <= CS_LAGR_OFF)
    return;

  /* Add Lagrangian integral time for Lagrangian computation */

  const int k_vis = cs_field_key_id("post_vis");
  const int k_log = cs_field_key_id("log");

  cs_lagr_extra_module_t *extra_i = cs_glob_lagr_extra_module;
  cs_lagr_extra_module_t *extra = extra_i;
  cs_field_t *f = nullptr;

  /* Add Lagrangian integral time */

  f = cs_field_create("lagr_time",
                      CS_FIELD_INTENSIVE | CS_FIELD_PROPERTY,
                      CS_MESH_LOCATION_CELLS,
                      1,
                      false);

  f->set_key_int(k_log, 1);
  f->set_key_int(k_vis, 1);

  /* Viscous diffusion of the Reynolds stresses D^nu, and diffusion tensor
     of the velocity seen including it (always needed by the generalized
     model) */

  if (   cs_glob_lagr_model->viscous_rij != CS_LAGR_VISCOUS_RIJ_OFF
      || cs_glob_lagr_model->langevin_model == CS_LAGR_LANGEVIN_GLM_BFH) {
    const char *f_names[] = {"lagr_rij_viscous_diffusion",
                             "lagr_rij_viscous_noise"};
    for (int i = 0; i < 2; i++) {
      f = cs_field_create(f_names[i],
                          CS_FIELD_INTENSIVE | CS_FIELD_PROPERTY,
                          CS_MESH_LOCATION_CELLS,
                          6,
                          false);
      f->set_key_int(k_log, 1);
      f->set_key_int(k_vis, 1);
    }
  }

  /* Drift and diffusion tensors of the generalized Langevin model, and
     ratio of the deviatoric return rate to its BFH value */

  if (cs_glob_lagr_model->langevin_model == CS_LAGR_LANGEVIN_GLM_BFH) {
    const char *f_names[] = {"lagr_glm_drift",
                             "lagr_glm_noise",
                             "lagr_glm_return_ratio"};
    const int f_dims[] = {6, 6, 1};
    for (int i = 0; i < 3; i++) {
      f = cs_field_create(f_names[i],
                          CS_FIELD_INTENSIVE | CS_FIELD_PROPERTY,
                          CS_MESH_LOCATION_CELLS,
                          f_dims[i],
                          false);
      f->set_key_int(k_log, 1);
      f->set_key_int(k_vis, 1);
    }
  }

  /* Averaged particle stresses and consistency correction of the mean
     pressure gradient seen by the particles */

  if (cs_glob_lagr_model->glm_consistent_pressure_t > 0.) {
    const char *f_names[] = {"lagr_particle_stress_avg",
                             "lagr_consistent_force"};
    const int f_dims[] = {6, 3};
    for (int i = 0; i < 2; i++) {
      f = cs_field_create(f_names[i],
                          CS_FIELD_INTENSIVE | CS_FIELD_PROPERTY,
                          CS_MESH_LOCATION_CELLS,
                          f_dims[i],
                          false);
      f->set_key_int(k_log, 1);
      f->set_key_int(k_vis, 1);
    }
  }

  /* Drift of the diffusive limit for the extended time scheme
     (fluid particles) */

  if (   cs_glob_lagr_time_scheme->extended_t_scheme != 0
      && cs_glob_lagr_model->idistu == 1
      && cs_glob_lagr_model->cs_used == 1) {
    f = cs_field_create("lagr_extended_drift",
                        CS_FIELD_INTENSIVE | CS_FIELD_PROPERTY,
                        CS_MESH_LOCATION_CELLS,
                        3,
                        false);
    f->set_key_int(k_log, 1);
    f->set_key_int(k_vis, 1);
  }

  /* Momentum source terms of the carrier phase, stored by the velocity
     prediction (or evaluated with a frozen carrier phase) and added to the
     mean drift of the velocity seen */

  if (cs_glob_lagr_model->cs_used == 1) {
    const char *f_names[] = {"velocity_source_term_exp",
                             "velocity_source_term_imp"};
    const int f_dims[] = {3, 9};
    for (int i = 0; i < 2; i++)
      cs_field_find_or_create(f_names[i],
                              CS_FIELD_INTENSIVE | CS_FIELD_PROPERTY,
                              CS_MESH_LOCATION_CELLS,
                              f_dims[i],
                              false);
  }

  /* Add TKE for DRSM and LES models */

  f = cs_field_by_name_try("k");
  const bool is_drsm = (   extra->turb_type == CS_TURB_RANS
                        && extra->turb_order == CS_TURB_SECOND_ORDER);
  if (f == nullptr && (is_drsm || extra->turb_type == CS_TURB_LES)) {
    char f_name[128];
    if (is_drsm)
      snprintf(f_name, 127, "%s", "k");
    else
      snprintf(f_name, 127, "%s", "k_sgs");
    f_name[127] = '\0';

    f = cs_field_find_or_create(f_name,
                                CS_FIELD_INTENSIVE | CS_FIELD_PROPERTY,
                                CS_MESH_LOCATION_CELLS,
                                1,
                                true);
    f->set_key_int(k_log, 1);
  }

  /* Add Dissipation for LES or k-omega */

  f = cs_field_by_name_try("epsilon");
  if (f == nullptr)
    f = cs_field_by_name_try("epsilon_sgs");
  if (f == nullptr)
    f = cs_field_by_name_try("lagr_epsilon");
  if (f == nullptr) {
    char f_name[128];
    if (is_drsm)
      snprintf(f_name, 127, "%s", "epsilon");
    else
      snprintf(f_name, 127, "%s", "epsilon_sgs");
    f_name[127] = '\0';

    f = cs_field_find_or_create(f_name,
                                CS_FIELD_INTENSIVE | CS_FIELD_PROPERTY,
                                CS_MESH_LOCATION_CELLS,
                                1,
                                true);
    f->set_key_int(k_log, 1);
  }

  /* Fields used as spatial profiles for the Lagrangian volume injection of
     the plume condensate, filled by cs_atmo_aerosol_nuclea. They used to be
     declared by hand as user properties in the setup. */

  if (cs_glob_lagr_model->physical_model == CS_LAGR_PHYS_CTWR) {

    /* Number of newly activated droplets, all modes together.

       Created for every cooling tower droplet computation, matching the
       guard under which cs_ctwr_source_terms reads it. */

    if (cs_field_by_name_try("lagr_injection_profile") == nullptr) {
      f = cs_field_create("lagr_injection_profile",
                          CS_FIELD_EXTENSIVE | CS_FIELD_PROPERTY,
                          CS_MESH_LOCATION_CELLS,
                          1,
                          false);

      f->set_key_int(k_log, 1);
      f->set_key_int(k_vis, 0);
    }

    /* Number of newly activated aerosols of each log-normal mode [m^-3],
       one field per mode. Filled by the activation of the humid atmosphere
       model, and only the Abdul-Razzak parameterization resolves the
       modes. */

    if (   cs_glob_physical_model_flag[CS_ATMOSPHERIC] == CS_ATMO_HUMID
        && cs_glob_atmo_option->nucleation_model
             == CS_ATMO_NUCLEATION_ABDUL_RAZZAK) {

      const int n_modes = cs_glob_atmo_option->n_aerosol_modes;

      for (int mode_id = 1; mode_id <= n_modes; mode_id++) {

        char f_name[64];
        snprintf(f_name, 63, "lagr_injection_profile_%1d", mode_id);
        f_name[63] = '\0';

        if (cs_field_by_name_try(f_name) != nullptr)
          continue;

        f = cs_field_create(f_name,
                            CS_FIELD_EXTENSIVE | CS_FIELD_PROPERTY,
                            CS_MESH_LOCATION_CELLS,
                            1,
                            false);

        f->set_key_int(k_log, 1);
        f->set_key_int(k_vis, 0);
      }

    }

  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Map specific phyical model features to Lagrangian structures.
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_map_specific_physics(void)
{
  /* With cs: initialize the extra structure with 1 continuous phase : */
  cs_lagr_initialize_extra(1);

  cs_turb_model_t  *turb_model = cs_get_glob_turb_model();

  if (turb_model == nullptr)
    bft_error(__FILE__, __LINE__, 0,
        "%s: Turbulence modelling is not set.", __func__);

  _lagr_extra_module[0].iturb  = turb_model->model;
  _lagr_extra_module[0].turb_type = turb_model->type;
  _lagr_extra_module[0].turb_order = turb_model->order;
  _lagr_extra_module[0].itytur = turb_model->model / 10;
  _lagr_extra_module[0].icp    = cs_glob_fluid_properties->icp;

  _lagr_extra_module[0].radiative_model = cs_glob_rad_transfer_params->type;
  _lagr_extra_module[0].cmu    = cs_turb_cmu;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Provide access to injection set structure.
 *
 * This access method ensures the strucure is initialized for the given
 * zone and injection set.
 *
 * \param[in]  zone_data  pointer to boundary or volume conditions structure
 * \param[in]  zone_id    zone id
 * \param[in]  set_id     injection set id
 *
 * \return pointer to injection set data structure
 */
/*----------------------------------------------------------------------------*/

cs_lagr_injection_set_t *
cs_lagr_get_injection_set(cs_lagr_zone_data_t  *zone_data,
                          int                   zone_id,
                          int                   set_id)
{
  assert(zone_data != nullptr);
  assert(zone_id >= 0 && set_id >= 0);
  assert(zone_id < zone_data->n_zones);

  if (set_id >= zone_data->n_injection_sets[zone_id])
    _zone_injection_set_init(zone_data->location_id,
                             zone_id,
                             set_id,
                             &(zone_data->n_injection_sets[zone_id]),
                             &(zone_data->injection_set[zone_id]));

  return &(zone_data->injection_set[zone_id][set_id]);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Initialize injection set data structure fields to defaults.
 *
 * \param[in, out]   zis  pointer to structure to initialize
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_injection_set_default(cs_lagr_injection_set_t  *zis)
{
  assert(zis != nullptr);

  zis->n_inject             =  0;
  zis->injection_frequency  =  0;

  zis->injection_profile_func = nullptr;
  zis->injection_profile_input = nullptr;

  /* Fluid velocity by default */
  zis->velocity_profile     = -1;
  /* Fluid temperature by default  */
  zis->temperature_profile  = 0;

  if (cs_glob_lagr_model->physical_model == CS_LAGR_PHYS_COAL)
    zis->coal_number        = -2;

  zis->cluster              =  0;

  /* Agglomeration/fragmentation default*/
  zis->aggregat_class_id = 1;
  zis->aggregat_fractal_dim = 3;

  zis->velocity_magnitude   = - cs_math_big_r;

  for (int  i = 0; i < 3; i++)
    zis->velocity[i]        = - cs_math_big_r;

  /* For spheroids without inertia  */
  /* Default shape: sphere */
  zis->shape = CS_LAGR_SHAPE_SPHERE_MODEL;

  /* Angular velocity */
  for (int i = 0; i < 3; i++)
    zis->angular_vel[i] = 0.;

  /* Spheroids radii a b c */
  for (int i = 0; i < 3; i++)
    zis->radii[i] = 0.;

  /* Shape parameters */
  for (int i = 0; i < 4; i++)
    zis->shape_param[i] = 0.;

  /* First three Euler parameters */
  for (int i = 0; i < 3; i++)
    zis->euler[i] = 0.;

  zis->euler[3] = 1.;

  zis->stat_weight          = - cs_math_big_r;
  zis->diameter             = - cs_math_big_r;
  zis->diameter_variance    = - cs_math_big_r;
  zis->density              = - cs_math_big_r;

  zis->temperature      = - cs_math_big_r;
  zis->cp               = - cs_math_big_r;
  zis->emissivity       = - cs_math_big_r;

  zis->flow_rate     = 0.0;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get read/write pointer to global particle counter
 *
 * \return
 *   pointer to lagrangian particle counter structure
 */
/*----------------------------------------------------------------------------*/

cs_lagr_particle_counter_t *
cs_lagr_get_particle_counter(void)
{
  return &_lagr_particle_counter;
}

/*----------------------------------------------------------------------------*/
/*!
  \brief Update global particle counter
 *
 * All fields handled in the local particle set are updated relative
 * to that data (using global sums).
 *
 * \return  pointer to lagrangian particle counter structure
 */
/*----------------------------------------------------------------------------*/

cs_lagr_particle_counter_t *
cs_lagr_update_particle_counter(void)
{
  cs_lagr_particle_set_t &p_set = cs_lagr_get_particle_set_ref();
  cs_lagr_particle_counter_t *pc = &_lagr_particle_counter;

  cs_gnum_t gcount[] = {(cs_gnum_t)p_set.n_particles,
                        (cs_gnum_t)p_set.n_part_new,
                        (cs_gnum_t)p_set.n_part_merged,
                        (cs_gnum_t)p_set.n_part_out,
                        (cs_gnum_t)p_set.n_part_dep,
                        (cs_gnum_t)p_set.n_part_fou,
                        (cs_gnum_t)p_set.n_part_resusp,
                        (cs_gnum_t)p_set.n_failed_part};

  cs_real_t wsum[] = {p_set.weight,
                      p_set.weight_new,
                      p_set.weight_merged,
                      p_set.weight_out,
                      p_set.weight_dep,
                      p_set.weight_fou,
                      p_set.weight_resusp};

  cs_lnum_t size_count = sizeof(gcount) / sizeof(gcount[0]);
  cs_lnum_t size_sum = sizeof(wsum) / sizeof(wsum[0]);

  cs_parall_counter(gcount, size_count);
  cs_parall_sum(size_sum, CS_REAL_TYPE, wsum);

  pc->n_g_total = gcount[0];
  pc->n_g_new = gcount[1];
  pc->n_g_merged = gcount[2];
  pc->n_g_exit = gcount[3];
  pc->n_g_deposited = gcount[4];
  pc->n_g_fouling = gcount[5];
  pc->n_g_resuspended = gcount[6];
  pc->n_g_failed = gcount[7];

  pc->w_total = wsum[0];
  pc->w_new = wsum[1];
  pc->w_merged = wsum[2];
  pc->w_exit = wsum[3];
  pc->w_deposited = wsum[4];
  pc->w_fouling = wsum[5];
  pc->w_resuspended = wsum[6];

  return pc;
}

/*----------------------------------------------------------------------------*/
/*! \brief Provide access to cs_lagr_specific_physics_t
 *
 * \return
 *   pointer to lagrangian specific physics options
 */
/*----------------------------------------------------------------------------*/

cs_lagr_specific_physics_t *
cs_get_lagr_specific_physics(void)
{
  return &_cs_glob_lagr_specific_physics;
}

/*----------------------------------------------------------------------------*/
/*! \brief Provide access to cs_lagr_reentrained_model_t
 *
 * \return
 *   pointer to lagrangian reentrained model options
 */
/*----------------------------------------------------------------------------*/

cs_lagr_reentrained_model_t *
cs_get_lagr_reentrained_model(void)
{
  return &_lagr_reentrained_model;
}

/*----------------------------------------------------------------------------*/
/*! \brief Provide access to cs_lagr_precipitation_model_t
 *
 * \return  pointer to lagrangian precipitation model options
 */
/*----------------------------------------------------------------------------*/

cs_lagr_precipitation_model_t *
cs_get_lagr_precipitation_model(void)
{
  return &_cs_glob_lagr_precipitation_model;
}

/*----------------------------------------------------------------------------
 * Provide access to cs_lagr_clogging_model_t
 *
 * needed to initialize structure with GUI
 *----------------------------------------------------------------------------*/

cs_lagr_clogging_model_t *
cs_get_lagr_clogging_model(void)
{
  return &_cs_glob_lagr_clogging_model;
}

/*----------------------------------------------------------------------------
 * Provide access to cs_lagr_shape_model_t
 *
 * needed to initialize structure with GUI
 *----------------------------------------------------------------------------*/

cs_lagr_shape_model_t *
cs_get_lagr_shape_model(void)
{
  return &_cs_glob_lagr_shape_model;
}

/*----------------------------------------------------------------------------
 * Provide access to cs_lagr_agglomeration_model_t
 *
 * needed to initialize structure with GUI
 *----------------------------------------------------------------------------*/

cs_lagr_agglomeration_model_t *
cs_get_lagr_agglomeration_model(void)
{
  return &_cs_glob_lagr_agglomeration_model;
}

/*----------------------------------------------------------------------------
 * Provide access to cs_lagr_consolidation_model_t
 *
 * needed to initialize structure with GUI
 *----------------------------------------------------------------------------*/

cs_lagr_consolidation_model_t *
cs_get_lagr_consolidation_model(void)
{
  return &_cs_glob_lagr_consolidation_model;
}

/*----------------------------------------------------------------------------
 * Provide access to cs_lagr_time_step_t
 *
 * needed to initialize structure with GUI
 *----------------------------------------------------------------------------*/

cs_lagr_time_step_t *
cs_get_lagr_time_step(void)
{
  return &_cs_glob_lagr_time_step;
}

/*----------------------------------------------------------------------------
 * Provide access to cs_lagr_source_terms_t
 *
 * needed to initialize structure with GUI
 *----------------------------------------------------------------------------*/

cs_lagr_source_terms_t *
cs_get_lagr_source_terms(void)
{
  return &_cs_glob_lagr_source_terms;
}

/*----------------------------------------------------------------------------
 * Provide access to cs_lagr_encrustation_t
 *
 * needed to initialize structure with GUI
 *----------------------------------------------------------------------------*/

cs_lagr_encrustation_t *
cs_get_lagr_encrustation(void)
{
  return &_cs_glob_lagr_encrustation;
}

/*----------------------------------------------------------------------------
 * Provide access to cs_lagr_physico_chemical_t
 *
 * needed to initialize structure with GUI
 *----------------------------------------------------------------------------*/

cs_lagr_physico_chemical_t *
cs_get_lagr_physico_chemical(void)
{
  return &_cs_glob_lagr_physico_chemical;
}

/*----------------------------------------------------------------------------
 * Provide access to cs_lagr_brownian_t
 *
 * needed to initialize structure with GUI
 *----------------------------------------------------------------------------*/

cs_lagr_brownian_t *
cs_get_lagr_brownian(void)
{
  return &_cs_glob_lagr_brownian;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Return pointer to the main internal conditions structure.
 *
 * The structure is allocated on demand, when this function is first called.
 *
 * \return pointer to current internal_conditions structure
 */
/*----------------------------------------------------------------------------*/

cs_lagr_internal_condition_t  *
cs_lagr_get_internal_conditions(void)
{
  if (cs_glob_mesh->time_dep >= CS_MESH_TRANSIENT_CONNECT) {
    bft_error(__FILE__, __LINE__, 0,
              "%s: Lagrangian internal conditions are not currenty\n"
              "compatible with a transient (time-varying) mesh.", __func__);
  }

  /* Define a structure with default parameters if not done yet */

  if (cs_glob_lagr_internal_conditions == nullptr)
    cs_glob_lagr_internal_conditions = _create_internal_cond_struct();

  if (cs_glob_lagr_internal_conditions->i_face_zone_id == nullptr) {
    CS_MALLOC_HD(cs_glob_lagr_internal_conditions->i_face_zone_id,
               cs_glob_mesh->n_i_faces,
               int, cs_alloc_mode);

    for (cs_lnum_t i = 0; i < cs_glob_mesh->n_i_faces; i++)
      cs_glob_lagr_internal_conditions->i_face_zone_id[i] = -1;
  }

  return cs_glob_lagr_internal_conditions;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Return pointer to the main boundary conditions structure.
 *
 * \return  pointer to current boundary zone data structure
 */
/*----------------------------------------------------------------------------*/

cs_lagr_zone_data_t  *
cs_lagr_get_boundary_conditions(void)
{
  /* Define a structure with default parameters if not done yet */

  cs_lnum_t n_zones = cs_boundary_zone_n_zones();

  _update_zone_data_struct(&_boundary_conditions,
                           CS_MESH_LOCATION_BOUNDARY_FACES,
                           n_zones);

  cs_glob_lagr_boundary_conditions = _boundary_conditions;

  return _boundary_conditions;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Return pointer to the main volume conditions structure.
 *
 * \return pointer to current volume zone data structure
 */
/*----------------------------------------------------------------------------*/

cs_lagr_zone_data_t  *
cs_lagr_get_volume_conditions(void)
{
  /* Define a structure with default parameters if not done yet */

  cs_lnum_t n_zones = cs_volume_zone_n_zones();

  _update_zone_data_struct(&_volume_conditions,
                           CS_MESH_LOCATION_CELLS,
                           n_zones);

  cs_glob_lagr_volume_conditions = _volume_conditions;

  return _volume_conditions;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Finalize the global boundary and volume condition structures.
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_finalize_zone_conditions(void)
{
  cs_lagr_zone_data_t  *zda[2] = {_boundary_conditions,
                                  _volume_conditions};

  for (int i = 0; i < 2; i++) {

    cs_lagr_zone_data_t  *zd = zda[i];

    if (zd != nullptr) {

      CS_FREE(zd->zone_type);
      for (int j = 0; j < zd->n_zones; j++)
        CS_FREE(zd->injection_set[j]);
      CS_FREE(zd->injection_set);
      CS_FREE(zd->n_injection_sets);

      CS_FREE(zd->elt_type);
      CS_FREE(zd->particle_mass_balance);
      CS_FREE(zd->particle_heat_flow);

      CS_FREE(zda[i]);

    }

  }
}

/*----------------------------------------------------------------------------
 * Destroy finalize the global cs_lagr_internal_condition_t structure.
 *----------------------------------------------------------------------------*/

void cs_lagr_finalize_internal_cond(void)
{
  cs_lagr_internal_condition_t  *internal_cond
    = cs_glob_lagr_internal_conditions;

  if (internal_cond != nullptr) {
    CS_FREE(internal_cond->i_face_zone_id);
    CS_FREE(internal_cond);
  }
}

/*----------------------------------------------------------------------------
 * Provide access to cs_lagr_boundary_interactions_t
 *
 * needed to initialize structure with GUI
 *----------------------------------------------------------------------------*/

cs_lagr_boundary_interactions_t *
cs_get_lagr_boundary_interactions(void)
{
  return &_cs_glob_lagr_boundary_interactions;
}

/*----------------------------------------------------------------------------
 * Provide access to cs_lagr_extra_module_t
 *
 *----------------------------------------------------------------------------*/

cs_lagr_extra_module_t *
cs_get_lagr_extra_module(void)
{
  return _lagr_extra_module;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Build a POD carrier view with device-accessible raw pointers from
 *        the extra module structure for a specific continuous phase and time.
 *
 * \param[in]  extra     pointer to extra module structure (or array)
 * \param[in]  phase_id  continuous phase id (default: 0)
 * \param[in]  time_id   velocity time index (0: current, 1: previous,
 *                       default: 0); other fields are current values
 *
 * \return carrier view POD structure
 */
/*----------------------------------------------------------------------------*/

cs_lagr_carrier_view_t
cs_lagr_get_carrier_view(const cs_lagr_extra_module_t *extra,
                         int                           phase_id,
                         int                           time_id)
{
  cs_lagr_carrier_view_t view = {};

  if (extra == nullptr || cs_glob_mesh == nullptr)
    return view;

  const cs_lnum_t n_cells = cs_glob_mesh->n_cells;
  const cs_lnum_t n_b_faces = cs_glob_mesh->n_b_faces;
  const cs_lagr_extra_module_t *p_extra = &extra[phase_id];

  int t_id = 0;
  if (p_extra->vel != nullptr)
    t_id = cs::min(time_id, p_extra->vel->n_time_vals - 1);

  if (p_extra->vel != nullptr && p_extra->vel->vals[t_id] != nullptr)
    view.vel = cs_span_2d<cs_real_t>(p_extra->vel->vals[t_id], n_cells, 3);

  if (p_extra->pressure != nullptr && p_extra->pressure->val != nullptr)
    view.pressure = cs_span<cs_real_t>(p_extra->pressure->val, n_cells);

  if (p_extra->cromf != nullptr && p_extra->cromf->val != nullptr)
    view.rho_f = cs_span<cs_real_t>(p_extra->cromf->val, n_cells);
  view.rho0 = (cs_glob_fluid_properties != nullptr)
            ? cs_glob_fluid_properties->ro0 : 1.0;

  if (p_extra->viscl != nullptr && p_extra->viscl->val != nullptr)
    view.mu_l = cs_span<cs_real_t>(p_extra->viscl->val, n_cells);
  view.mu0 = (cs_glob_fluid_properties != nullptr)
           ? cs_glob_fluid_properties->viscl0 : 1.0e-3;

  if (p_extra->cpro_cp != nullptr && p_extra->cpro_cp->val != nullptr)
    view.cp = cs_span<cs_real_t>(p_extra->cpro_cp->val, n_cells);
  view.cp0 = (cs_glob_fluid_properties != nullptr)
           ? cs_glob_fluid_properties->cp0 : 0.0;

  if (p_extra->temperature != nullptr && p_extra->temperature->val != nullptr)
    view.temperature = cs_span<cs_real_t>(p_extra->temperature->val, n_cells);

  if (   p_extra->temperature_variance != nullptr
      && p_extra->temperature_variance->val != nullptr)
    view.temp_var
      = cs_span<cs_real_t>(p_extra->temperature_variance->val, n_cells);

  if (   p_extra->temperature_turbulent_flux != nullptr
      && p_extra->temperature_turbulent_flux->val != nullptr)
    view.temp_turb_flux
      = cs_span_2d<cs_real_t>(p_extra->temperature_turbulent_flux->val,
                              n_cells, 3);

  if (p_extra->cpro_viscls != nullptr && p_extra->cpro_viscls->val != nullptr)
    view.lambda_f = cs_span<cs_real_t>(p_extra->cpro_viscls->val, n_cells);
  view.lambda0 = p_extra->visls0;

  if (p_extra->cvar_k != nullptr && p_extra->cvar_k->val != nullptr)
    view.k = cs_span<cs_real_t>(p_extra->cvar_k->val, n_cells);

  if (p_extra->cvar_ep != nullptr && p_extra->cvar_ep->val != nullptr)
    view.ep = cs_span<cs_real_t>(p_extra->cvar_ep->val, n_cells);

  if (p_extra->cvar_omg != nullptr && p_extra->cvar_omg->val != nullptr)
    view.omg = cs_span<cs_real_t>(p_extra->cvar_omg->val, n_cells);

  if (p_extra->cvar_rij != nullptr && p_extra->cvar_rij->val != nullptr)
    view.rij = cs_span_2d<cs_real_t>(p_extra->cvar_rij->val, n_cells, 6);

  if (p_extra->cvar_gradk != nullptr && p_extra->cvar_gradk->val != nullptr)
    view.grad_k
      = cs_span_2d<cs_real_t>(p_extra->cvar_gradk->val, n_cells, 3);

  if (p_extra->grad_pr != nullptr)
    view.grad_p
      = cs_span_2d<cs_real_t>((cs_real_t *)p_extra->grad_pr, n_cells, 3);

  if (p_extra->grad_vel != nullptr)
    view.grad_vel
      = cs_span_3d<cs_real_t>((cs_real_t *)p_extra->grad_vel, n_cells, 3, 3);

  if (p_extra->grad_tempf != nullptr)
    view.grad_temp_f
      = cs_span_2d<cs_real_t>((cs_real_t *)p_extra->grad_tempf, n_cells, 3);

  if (p_extra->ustar != nullptr && p_extra->ustar->val != nullptr)
    view.ustar = cs_span<cs_real_t>(p_extra->ustar->val, n_b_faces);

  if (p_extra->tstar != nullptr && p_extra->tstar->val != nullptr)
    view.tstar = cs_span<cs_real_t>(p_extra->tstar->val, n_b_faces);

  if (p_extra->alpha != nullptr && p_extra->alpha->val != nullptr)
    view.alpha = cs_span<cs_real_t>(p_extra->alpha->val, n_cells);

  if (p_extra->lagr_time != nullptr && p_extra->lagr_time->val != nullptr)
    view.lagr_time = cs_span<cs_real_t>(p_extra->lagr_time->val, n_cells);

  if (p_extra->grad_lagr_time != nullptr)
    view.grad_lagr_time
      = cs_span_2d<cs_real_t>((cs_real_t *)p_extra->grad_lagr_time,
                              n_cells, 3);

  if (p_extra->grad_lagr_time_r_et != nullptr)
    view.grad_lagr_time_r_et
      = cs_span_2d<cs_real_t>((cs_real_t *)p_extra->grad_lagr_time_r_et,
                              n_cells, 3);

  if (p_extra->anisotropic_lagr_time != nullptr)
    view.anisotropic_lagr_time
      = cs_span_2d<cs_real_t>((cs_real_t *)p_extra->anisotropic_lagr_time,
                              n_cells, 3);

  if (p_extra->anisotropic_bx != nullptr)
    view.anisotropic_bx
      = cs_span_2d<cs_real_t>((cs_real_t *)p_extra->anisotropic_bx,
                              n_cells, 3);

  for (int i = 0; i < 9; i++) {
    if (p_extra->grad_cov_skp[i] != nullptr)
      view.grad_cov_skp[i]
        = cs_span_2d<cs_real_t>((cs_real_t *)p_extra->grad_cov_skp[i],
                                n_cells, 3);
  }

  view.vel_min[0] = p_extra->vel_min[0];
  view.vel_min[1] = p_extra->vel_min[1];
  view.vel_min[2] = p_extra->vel_min[2];
  view.vel_max[0] = p_extra->vel_max[0];
  view.vel_max[1] = p_extra->vel_max[1];
  view.vel_max[2] = p_extra->vel_max[2];

  if (p_extra->cell_vel_min != nullptr)
    view.cell_vel_min
      = cs_span_2d<cs_real_t>((cs_real_t *)p_extra->cell_vel_min, n_cells, 3);

  if (p_extra->cell_vel_max != nullptr)
    view.cell_vel_max
      = cs_span_2d<cs_real_t>((cs_real_t *)p_extra->cell_vel_max, n_cells, 3);

  view.phase_id = phase_id;
  view.time_id = time_id;

  view.iturb = p_extra->iturb;
  view.turb_model = p_extra->turb_model;
  view.n_phases = p_extra->n_phases;
  view.radiative_model = p_extra->radiative_model;

  return view;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Build a POD carrier bundle view containing all continuous phases.
 *
 * \param[in]  extra     pointer to extra module array
 * \param[in]  time_id   velocity time index (0: current, 1: previous,
 *                       default: 0); other fields are current values
 *
 * \return carrier bundle view POD structure
 */
/*----------------------------------------------------------------------------*/

cs_lagr_carrier_bundle_view_t
cs_lagr_get_carrier_bundle_view(const cs_lagr_extra_module_t *extra,
                                int                           time_id)
{
  cs_lagr_carrier_bundle_view_t bundle = {};

  if (extra == nullptr)
    return bundle;

  if (extra->n_phases > CS_LAGR_MAX_CARRIER_PHASES)
    bft_error(__FILE__, __LINE__, 0,
              _("%s: %d continuous phases, but at most %d are supported."),
              __func__, extra->n_phases, CS_LAGR_MAX_CARRIER_PHASES);

  bundle.n_phases = extra->n_phases;

  for (int p = 0; p < bundle.n_phases; p++)
    bundle.phase[p] = cs_lagr_get_carrier_view(extra, p, time_id);

  return bundle;
}

/*----------------------------------------------------------------------------
 * Prepare for execution of the Lagrangian model.
 *
 * This should be called before the first call to cs_lagr_solve_time_step.
 *
 *  parameters:
 *    dt     <-- time step (per cell)
 *----------------------------------------------------------------------------*/

void
cs_lagr_solve_initialize(const cs_real_t  *dt)
{

  CS_PROFILE_FUNC_RANGE();

  CS_UNUSED(dt);

  /* For frozen field:
     values at previous time step = values at current time step */

  if (cs_glob_lagr_time_scheme->iilagr == CS_LAGR_FROZEN_CONTINUOUS_PHASE) {

    int n_fields = cs_field_n_fields();

    for (int f_id = 0; f_id < n_fields; f_id++) {

      cs_field_t *f = cs_field_by_id(f_id);
      if (f->type & CS_FIELD_VARIABLE)
        cs_field_current_to_previous(f);

    }

  }

  /* First call (initializations)
     ---------------------------- */

  _lagr_map_fields_default();

  cs_lagr_tracking_initialize();

  /* first initializations */

  cs_lagr_post_init();

  /* Read particle restart data */

  if (cs_glob_lagr_time_scheme->iilagr != CS_LAGR_OFF)
    cs_lagr_restart_read_p();

  /* Read statistics restart data */

  cs_lagr_stat_restart_read();
}

/*----------------------------------------------------------------------------
 * Execute one time step of the Lagrangian model.
 *
 * This is the main function for that model.
 *
 *  parameters:
 *    itypfb <-- boundary face types
 *    dt     <-- time step (per cell)
 *----------------------------------------------------------------------------*/

void
cs_lagr_solve_time_step(const int         itypfb[],
                        const cs_real_t  *dt)
{

  CS_PROFILE_FUNC_RANGE();

  static int ipass = 0;
  const cs_time_step_t *ts = cs_glob_time_step;
  const cs_mesh_t *mesh = cs_glob_mesh;

  cs_dispatch_context ctx;

  cs_lagr_extra_module_t *extra_i = cs_glob_lagr_extra_module;
  cs_lagr_extra_module_t *extra = extra_i;
  const int n_phases = extra->n_phases;

  cs_lagr_boundary_interactions_t *lag_bdi = cs_glob_lagr_boundary_interactions;
  cs_lagr_model_t *lagr_model = cs_glob_lagr_model;
  cs_lagr_particle_counter_t *part_c = cs_lagr_get_particle_counter();

  cs_lnum_t n_b_faces = mesh->n_b_faces;

  cs_lnum_t *ifabor = mesh->b_face_cells;
  cs_real_t *b_face_surf = cs_glob_mesh_quantities->b_face_surf;

  /* Allocate arrays depending on user options */

  cs_real_t *tempp = nullptr;
  if (   lagr_model->clogging == 1
      || lagr_model->roughness == 1
      || lagr_model->dlvo == 1)
    CS_MALLOC_HD(tempp, mesh->n_cells, cs_real_t, cs_alloc_mode);

  ipass ++;

  static cs_real_t *vislen = nullptr;
  if ((lagr_model->deposition == 1) && (ipass == 1)) {
    CS_MALLOC_HD(vislen, n_b_faces, cs_real_t, cs_alloc_mode);
    /* Local copies for the device lambda (vislen is a static variable,
       cs_math_big_r a global). */
    cs_real_t *vislen_l = vislen;
    const cs_real_t big_r = cs_math_big_r;
    ctx.parallel_for(n_b_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t ifac) {
      vislen_l[ifac] = -big_r;
    });
    ctx.wait();
  }

  /* mask for for deposition-related states */

  int deposition_mask =   CS_LAGR_PART_DEPOSITED | CS_LAGR_PART_ROLLING
                        | CS_LAGR_PART_IMPOSED_MOTION;

  /* Initialization
     -------------- */

  cs_lagr_particle_set_t &p_set = cs_lagr_get_particle_set_ref();

  /* First call (initializations)
     ---------------------------- */

  if (cs_glob_time_step->nt_cur == cs_glob_time_step->nt_prev + 1) {

    /* If the deposition model is activated */

    if (lagr_model->deposition > 0) {
      /* Based on the first carrier fluid with multi Euler carrier fields */

      cs_real_t ustarmoy = 0.0;
      cs_real_t surftot  = 0.0;
      cs_real_3_t  dtmp;
      dtmp[0]  = 0.0;

      /* Boundary faces data  */

      cs_lagr_geom();

      /* Average friction velocity calculation    */

      for (cs_lnum_t ifac = 0; ifac < n_b_faces; ifac++) {

        if (itypfb[ifac] == CS_SMOOTHWALL || itypfb[ifac] == CS_ROUGHWALL) {

          cs_lnum_t iel   = ifabor[ifac];

          /* the density pointer according to the flow location */
          cs_real_t romf   = extra->cromf->val[iel];
          cs_real_t visccf = extra->viscl->val[iel] / romf;

          cs_real_t _ustar = cs::max(extra->ustar->val[ifac], 1e-15);

          cs_real_t surfb = b_face_surf[ifac];
          ustarmoy     = ustarmoy + surfb * _ustar;
          surftot      = surftot + surfb;
          vislen[ifac] = visccf / _ustar; // nu /u*
          //FIXME to be coherent with wall fn: y/y+
          dtmp[0]      = dtmp[0] + 1.0;

        }

      }

      if (cs_glob_rank_id >= 0) {
        dtmp[1] = ustarmoy;
        dtmp[2] = surftot;

        cs_parall_sum(3, CS_DOUBLE, dtmp);

        ustarmoy = dtmp[1];
        surftot  = dtmp[2];
      }

      if (dtmp[0] > 0.0)
        ustarmoy = ustarmoy / surftot;

      /*  Average friction velocity display  */

      if (cs_glob_rank_id <= 0)
        bft_printf(_("   ** LAGRANGIAN MODULE:\n"
                     "   ** deposition submodel\n"
                     "---------------------------------------------\n"
                     "** Mean friction velocity  (ustar) = %7.3f\n"
                     "---------------------------------------------\n"),
                   ustarmoy);

    }

  }

  /* Prepare statistics for this time step */

  cs_lagr_stat_prepare();

  /* Update boundary condition types;
     in most cases, this should be useful only at the first iteration,
     but we prefer to be safe in case of advanced uses with time-dependent
     zones or zone types */

  /* User initialization by set and boundary */

  if (ts->nt_cur == ts->nt_prev +1)
    cs_gui_particles_bcs();

  /* User initialization by set and zone */

  cs_user_lagr_boundary_conditions(itypfb);
  cs_user_lagr_volume_conditions();

  _update_boundary_face_type();

  /* Initialize counter */

  part_c->n_g_total = 0;
  part_c->n_g_new = 0;
  part_c->n_g_exit = 0;
  part_c->n_g_merged = 0;
  part_c->n_g_deposited = 0;
  part_c->n_g_fouling = 0;
  part_c->n_g_resuspended = 0;
  part_c->n_g_failed = 0;
  part_c->w_total = 0;
  part_c->w_new = 0;
  part_c->w_exit = 0;
  part_c->w_merged = 0;
  part_c->w_deposited = 0;
  part_c->w_fouling = 0;
  part_c->w_resuspended = 0;

  /* particles->n_part_new: handled in injection step */
  p_set.weight = 0.0;
  p_set.n_part_out = 0;
  p_set.n_part_dep = 0;
  p_set.n_part_fou = 0;
  p_set.weight_out = 0.0;
  p_set.weight_dep = 0.0;
  p_set.weight_fou = 0.0;
  p_set.n_failed_part = 0;
  p_set.weight_failed = 0.0;
  p_set.n_part_resusp = 0;
  p_set.weight_resusp = 0.0;

  /* Initialization for the dlvo, roughness and clogging  model
     ---------------------------------------------------------- */

  if (   lagr_model->dlvo == 1
      || lagr_model->roughness == 1
      || lagr_model->clogging == 1) {

    /* Local copies for the device lambdas (host struct/globals). */
    const cs_lnum_t n_cells = mesh->n_cells;
    const cs_real_t c_to_k = cs_physical_constants_celsius_to_kelvin;
    const cs_real_t t0 = cs_glob_fluid_properties->t0;

    if (extra->temperature != nullptr) {

      const cs_real_t *temp_val = extra->temperature->val;

      if (   extra->temperature_scale
          == CS_TEMPERATURE_SCALE_CELSIUS) {
        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t iel) {
          tempp[iel] = temp_val[iel] + c_to_k;
        });
        ctx.wait();
      }
      else {
        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t iel) {
          tempp[iel] = temp_val[iel];
        });
        ctx.wait();
      }

    }

    else {
      if (   cs_glob_thermal_model->temperature_scale
          == CS_TEMPERATURE_SCALE_CELSIUS) {
        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t iel) {
          tempp[iel] = t0 + c_to_k;
        });
        ctx.wait();
      }
      else {
        ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t iel) {
          tempp[iel] = t0;
        });
        ctx.wait();
      }
    }

  }

  /* Initialization for the dlvo model
     --------------------------------- */

  if (lagr_model->dlvo == 1)
    cs_lagr_dlvo_init(cs_glob_lagr_physico_chemical->epseau,
                      cs_glob_lagr_physico_chemical->fion,
                      tempp,
                      cs_glob_lagr_physico_chemical->valen,
                      cs_glob_lagr_physico_chemical->phi_p,
                      cs_glob_lagr_physico_chemical->phi_s,
                      cs_glob_lagr_physico_chemical->cstham,
                      cs_glob_lagr_clogging_model->csthpp,
                      cs_glob_lagr_physico_chemical->lambda_vdw);

  /* Initialization for the roughness surface model
     ---------------------------------------------- */

  if (lagr_model->roughness == 1) {
    cs_lagr_roughness_init(&cs_glob_lagr_physico_chemical->epseau,
                           &cs_glob_lagr_physico_chemical->fion,
                           tempp,
                           &cs_glob_lagr_physico_chemical->valen,
                           &cs_glob_lagr_physico_chemical->phi_p,
                           &cs_glob_lagr_physico_chemical->phi_s,
                           &cs_glob_lagr_physico_chemical->cstham,
                           &cs_glob_lagr_physico_chemical->lambda_vdw,
                           &cs_glob_lagr_reentrained_model->espasg,
                           &cs_glob_lagr_reentrained_model->denasp,
                           &cs_glob_lagr_reentrained_model->rayasp,
                           &cs_glob_lagr_reentrained_model->rayasg);
    if (cs_glob_lagr_clogging_model->scovapp <= 0.0)
      cs_glob_lagr_clogging_model->scovapp
        = cs_glob_lagr_reentrained_model->denasp
        * cs_math_pi
        * cs_math_pow2(cs_glob_lagr_reentrained_model->rayasp);
  }

  /* Initialization for the clogging model
     ------------------------------------- */

  if (lagr_model->clogging == 1)
    cs_lagr_clogging_initialize(&cs_glob_lagr_physico_chemical->epseau,
                                &cs_glob_lagr_physico_chemical->fion,
                                &cs_glob_lagr_clogging_model->jamlim,
                                &cs_glob_lagr_clogging_model->mporos,
                                &cs_glob_lagr_clogging_model->diam_mean,
                                tempp,
                                &cs_glob_lagr_physico_chemical->valen,
                                &cs_glob_lagr_physico_chemical->phi_p,
                                &cs_glob_lagr_physico_chemical->phi_s,
                                &cs_glob_lagr_physico_chemical->cstham,
                                &cs_glob_lagr_clogging_model->csthpp,
                                &cs_glob_lagr_physico_chemical->lambda_vdw);

  /* Initialization for the nonsphere model
     ------------------------------------- */

  if (lagr_model->shape == CS_LAGR_SHAPE_SPHEROID_STOC_MODEL)
    cs_glob_lagr_shape_model->param_chmb = 1.0;

  /* Update for new particles which entered the domain
     ------------------------------------------------- */

  /* At the first time step we initialize particles to
     values at current time step and not at previous time step, because
     values at previous time step = initialization */

  int  iprev;
  if (ts->nt_cur == 1) /* Use fields at current time step */
    iprev = 0;

  else                 /* Use fields at previous time step */
    iprev = 1;

  /* Fields at current time step if using NEPTUNE_CFD */
  if (cs_field_by_name_try("velocity_1") != nullptr)
    iprev = 0;

  {
    CS_PROFILE_RANGE("lagr_injection");
    _lagr_stage_timer stage("lagr_injection_stage");
    cs_lagr_injection(iprev, itypfb, vislen);
  }

  /* Initialization for the agglomeration/fragmentation models
     --------------------------------------------------------- */

  /* The algorithms are based on discrete values of particle radii
     (CS_LAGR_DIAMETER).
     It uses a minimum diameter, corresponding to monomers
     (unbreakable particles).
     Aggregates are formed of multiples of these monomers. */

  /* Evaluation of the minimum diameter */
  cs_real_t minimum_particle_diam = 0.;

  if (cs_glob_lagr_model->agglomeration == 1)
    minimum_particle_diam = cs_glob_lagr_agglomeration_model->base_diameter;

  if (cs_glob_lagr_model->fragmentation == 1)
    minimum_particle_diam = cs_glob_lagr_fragmentation_model->base_diameter;

  /* Management of advancing time
     ---------------------------- */

  cs_glob_lagr_time_step->dtp = dt[0];
  cs_glob_lagr_time_step->ttclag += cs_glob_lagr_time_step->dtp;

  part_c = cs_lagr_update_particle_counter();

  /* Global number of particles > 0 */
  if (part_c->n_g_total > 0) {

  /* Record particle's starting cell and rank, and update rebound time id */

    for (cs_lnum_t p_id = 0; p_id < p_set.n_particles; p_id++) {

      p_set.cell_id_prev(p_id) =
        p_set.cell_id(p_id);

      p_set.attr_n_lnum(p_id, 1, CS_LAGR_RANK_ID) = cs_glob_rank_id;

      cs_lnum_t rebound_id
        = p_set.attr_lnum(p_id, CS_LAGR_REBOUND_ID);
      if (rebound_id >= 0)
        p_set.attr_lnum( p_id, CS_LAGR_REBOUND_ID) = rebound_id + 1;
      /* A particle injected during the time step (continuous injection)
         has a negative residence time -r dtp: it only spends the fraction
         1 - r of the step in the domain */
      if (cs_glob_lagr_time_scheme->cell_wise_integ == 1)
        p_set.remaining_integ_time(p_id)
          = cs::max(1. + cs::min(p_set.residence_time(p_id), 0.)
                         / cs_glob_lagr_time_step->dtp, 0.);
    }

    /* Compute the Lagrangian time */
    /* Pressure fluid velocity and Lagrangian time gradients
       ----------------------------------------------------- */

    bool is_previous_active = false;
    cs_velocity_pressure_param_t *vp_param
      = cs_get_glob_velocity_pressure_param();
    cs_time_control_t *vp_tc =
      &(vp_param->time_control);

    // FIXME: we should save the last active time step rather than access members
    // of the time control structure here, as this code can be broken by changes
    // in the time_control structure, defeating its purpose.
    // We might first need to save time stamps or similar info in checkpoints to
    // handle this correctly in case of restarts.

    if (vp_tc->last_nt == ts->nt_cur -1)
      is_previous_active = true;
    else if (vp_tc->last_nt == ts->nt_cur) {
      switch (vp_tc->type) {
        case CS_TIME_CONTROL_TIME_STEP:
          {
            if (vp_tc->interval_nt == 1)
              is_previous_active = true;
          }
          break;

        case CS_TIME_CONTROL_TIME:
          {
            if (   ts->dt_ref >= vp_tc->interval_t*(1-1e-6)
                && vp_tc->interval_t > 0)
              is_previous_active = true;
            if (vp_tc->start_t > ts->t_cur - ts->dt_ref )
              is_previous_active = false;
            if (vp_tc->end_t >= 0 && vp_tc->end_t < ts->t_cur - ts->dt_ref)
              is_previous_active = false;
          }
          break;

        case CS_TIME_CONTROL_FUNCTION:
          is_previous_active = true; //FIXME previous time always assumed active
      }
    }

    /* At the first time step we initialize particles to
       values at current time step and not at previous time step, because
       values at previous time step = initialization (zero gradients) */

    /* The previous value of rij exists when cs is used but not
     * when ncfd is used */
    /* TODO :
       Maybe can be replaced with
       extra_i[phase_id].cvar_rij->n_time_vals > 1) ? 1 : 0; */
    const int prev_exist = cs_glob_lagr_model->cs_used;

    /* Timer stage closed after the loop on phases (no early exit) */
    int t_fluid_top_id = cs_timer_stats_switch
                           (cs_timer_stats_id_by_name("lagr_fluid_stage"));

    for (int phase_id = 0; phase_id < n_phases; phase_id ++) {
      if (extra_i[phase_id].cvar_rij != nullptr) {
        /* save previous value for the kinetic energy */
        cs_real_t *v_k = extra_i[phase_id].cvar_k->val;
        cs_real_t *v_rij = extra_i[phase_id].cvar_rij->vals[prev_exist];
        ctx.parallel_for(cs_glob_mesh->n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
          v_k[c_id] = 0.5 * (v_rij[6*c_id] + v_rij[6*c_id + 1] + v_rij[6*c_id + 2]);
        });
        ctx.wait();
      }

      /* First pass allocate and compute it */
      if (extra_i[phase_id].grad_pr == nullptr) {
        const cs_lnum_t ncelet = cs_glob_mesh->n_cells_with_ghosts;
        CS_MALLOC_HD(extra_i[phase_id].grad_pr, ncelet, cs_real_3_t, cs_alloc_mode);

        if (  (    cs_glob_lagr_time_scheme->interpol_field
                   != CS_LAGR_INTERPOL_NONE
               || cs_glob_lagr_time_scheme->extended_t_scheme != 0)
            && cs_glob_lagr_model->idistu == 1)
          CS_MALLOC_HD(extra_i[phase_id].grad_lagr_time,
                       ncelet, cs_real_3_t, cs_alloc_mode);

        if (   cs_glob_lagr_model->modcpl > 0
            || cs_glob_lagr_model->shape > 0
            || cs_glob_lagr_time_scheme->interpol_field
               != CS_LAGR_INTERPOL_NONE)
          CS_MALLOC_HD(extra_i[phase_id].grad_vel,
                       ncelet, cs_real_33_t, cs_alloc_mode);

        if (   cs_glob_lagr_time_scheme->interpol_field_limiter
               == CS_LAGR_INTERPOL_LIMITER_LOCAL
            || cs_glob_lagr_time_scheme->interpol_field_limiter
               == CS_LAGR_INTERPOL_LIMITER_SLOPE_VTX
            || cs_glob_lagr_time_scheme->interpol_field_limiter
               == CS_LAGR_INTERPOL_LIMITER_SLOPE_FACES) {
          CS_MALLOC_HD(extra_i[phase_id].cell_vel_min,
                       ncelet, cs_real_3_t, cs_alloc_mode);
          CS_MALLOC_HD(extra_i[phase_id].cell_vel_max,
                       ncelet, cs_real_3_t, cs_alloc_mode);
        }

        if (   cs_glob_lagr_model->physical_model != CS_LAGR_PHYS_OFF
            && extra->temperature != nullptr
            && cs_glob_lagr_time_scheme->interpol_field
               != CS_LAGR_INTERPOL_NONE
            && phase_id == 0)
          CS_MALLOC_HD(extra_i[phase_id].grad_tempf,
                       ncelet, cs_real_3_t, cs_alloc_mode);

        /* Allocate the gradients of second order statistics */
        for (int i = 0; i < 9; i++)
          CS_MALLOC_HD(extra_i[phase_id].grad_cov_skp[i], ncelet, cs_real_3_t, cs_alloc_mode);
        for (int i = 0; i < 6; i++)
          CS_MALLOC_HD(extra_i[phase_id].grad_cov_sk[i], ncelet, cs_real_3_t, cs_alloc_mode);

        if (   cs_glob_lagr_time_scheme->extended_t_scheme !=0
            && cs_glob_lagr_model->idistu == 1) {
            CS_MALLOC_HD(extra_i[phase_id].grad_lagr_time, ncelet, cs_real_3_t, cs_alloc_mode);
            if (cs_glob_lagr_model->modcpl == 1)
              CS_MALLOC_HD(extra_i[phase_id].grad_lagr_time_r_et, ncelet, cs_real_3_t, cs_alloc_mode);
        }

        if (   cs_glob_lagr_model->modcpl > 0
            || cs_glob_lagr_model->transport_GLM_rotated) {
          CS_MALLOC_HD(extra_i[phase_id].anisotropic_lagr_time,
                       ncelet, cs_real_3_t, cs_alloc_mode);
          CS_MALLOC_HD(extra_i[phase_id].anisotropic_bx,
                       ncelet, cs_real_3_t, cs_alloc_mode);
          CS_MALLOC_HD(extra_i[phase_id].anisotropic_euler,
                       ncelet, cs_real_4_t, cs_alloc_mode);
        }
        cs_lagr_aux_mean_fluid_quantities(0,
                                          phase_id,
                                          extra_i[phase_id].lagr_time,
                                          extra_i[phase_id].grad_pr,
                                          extra_i[phase_id].grad_vel,
                                          extra_i[phase_id].grad_tempf,
                                          extra_i[phase_id].anisotropic_lagr_time,
                                          extra_i[phase_id].anisotropic_bx,
                                          extra_i[phase_id].grad_lagr_time_r_et,
                                          extra_i[phase_id].grad_lagr_time,
                                          extra_i[phase_id].anisotropic_euler);
      }
      else if (   (   cs_glob_lagr_time_scheme->iilagr
                   != CS_LAGR_FROZEN_CONTINUOUS_PHASE)
               && is_previous_active) {

        if (mesh->time_dep >= CS_MESH_TRANSIENT_CONNECT) {
          cs_lnum_t n_cells_ext = cs_glob_mesh->n_cells_with_ghosts;
          CS_REALLOC(extra_i[phase_id].grad_pr, n_cells_ext, cs_real_3_t);
          if (extra_i[phase_id].grad_vel != nullptr)
            CS_REALLOC(extra_i[phase_id].grad_vel, n_cells_ext, cs_real_33_t);
          if (extra_i[phase_id].grad_tempf != nullptr)
            CS_REALLOC(extra_i[phase_id].grad_tempf, n_cells_ext, cs_real_3_t);
          if (extra_i[phase_id].anisotropic_lagr_time != nullptr)
            CS_REALLOC(extra_i[phase_id].anisotropic_lagr_time, n_cells_ext,
                       cs_real_3_t);
          if (extra_i[phase_id].anisotropic_bx != nullptr)
            CS_REALLOC(extra_i[phase_id].anisotropic_bx, n_cells_ext, cs_real_3_t);
          if (extra_i[phase_id].grad_lagr_time_r_et != nullptr)
            CS_REALLOC(extra_i[phase_id].grad_lagr_time_r_et, n_cells_ext,
                       cs_real_3_t);
          if (extra_i[phase_id].grad_lagr_time != nullptr)
            CS_REALLOC(extra_i[phase_id].grad_lagr_time, n_cells_ext, cs_real_3_t);
          if (extra_i[phase_id].anisotropic_euler != nullptr)
            CS_REALLOC(extra_i[phase_id].anisotropic_euler, n_cells_ext, cs_real_4_t);
          if (extra_i[phase_id].cell_vel_min != nullptr)
            CS_REALLOC(extra_i[phase_id].cell_vel_min,
                       n_cells_ext, cs_real_3_t);
          if (extra_i[phase_id].cell_vel_max != nullptr)
            CS_REALLOC(extra_i[phase_id].cell_vel_max,
                       n_cells_ext, cs_real_3_t);

        }

        /* TODO compute carrier field at current and previous time step
         * for 2nd order scheme */
        cs_lagr_aux_mean_fluid_quantities(1, // iprev
                                          phase_id,
                                          extra_i[phase_id].lagr_time,
                                          extra_i[phase_id].grad_pr,
                                          extra_i[phase_id].grad_vel,
                                          extra_i[phase_id].grad_tempf,
                                          extra_i[phase_id].anisotropic_lagr_time,
                                          extra_i[phase_id].anisotropic_bx,
                                          extra_i[phase_id].grad_lagr_time_r_et,
                                          extra_i[phase_id].grad_lagr_time,
                                          extra_i[phase_id].anisotropic_euler);
      }
      else {
        if (   cs_glob_lagr_model->modcpl > 0
            && cs_glob_time_step->nt_cur > cs_glob_lagr_model->modcpl
            && cs_glob_time_step->nt_cur > cs_glob_lagr_stat_options->idstnt)
        compute_anisotropic_prop(0,
                                 phase_id,
                                 extra_i[phase_id].anisotropic_lagr_time,
                                 extra_i[phase_id].anisotropic_bx,
                                 extra_i[phase_id].grad_lagr_time_r_et,
                                 extra_i[phase_id].grad_lagr_time,
                                 extra_i[phase_id].anisotropic_euler);

        if (cs_glob_lagr_model->cs_used == 0)
          cs_lagr_aux_mean_fluid_quantities(0,
                                            phase_id,
                                            extra_i[phase_id].lagr_time,
                                            extra_i[phase_id].grad_pr,
                                            extra_i[phase_id].grad_vel,
                                            extra_i[phase_id].grad_tempf,
                                            extra_i[phase_id].anisotropic_lagr_time,
                                            extra_i[phase_id].anisotropic_bx,
                                            extra_i[phase_id].grad_lagr_time_r_et,
                                            extra_i[phase_id].grad_lagr_time,
                                            extra_i[phase_id].anisotropic_euler);
          /* This is not sufficient in neptun_cfd, we need to have the velocity
           * gradient computed in the stochastic solver. This is only done in
           * the complete function and not the part below.
          compute_particle_covariance_gradient(phase_id,
                                               extra_i[phase_id].grad_cov_skp,
                                               extra_i[phase_id].grad_cov_sk);
          */
      }

      /* Mean pressure gradient consistent with the particle stresses */
      cs_lagr_consistent_mean_pressure(phase_id, extra_i[phase_id].grad_pr);
    }

    if (t_fluid_top_id > -1)
      cs_timer_stats_switch(t_fluid_top_id);

    /* Particles progression
       --------------------- */

    cs_lnum_t n_particles_prev = p_set.n_particles - p_set.n_part_new;

    /* Current to previous but not on new particles at the first time
     * because the user may have changed their position (on device if the
     * particle data is there, from the previous time step) */
    p_set.current_to_previous_all(n_particles_prev,
                                  cs_lagr_tracking_loops_on_device());

    n_particles_prev = p_set.n_particles;

    /* Agglomeration and fragmentation preparation */

    /* Preparation: find cells occupied by particles (number)
                    generate lists of these cells
                    generate list particles indexes (sublists within a cell) */

    cs_lnum_t n_occupied_cells;

    cs_lnum_t *occupied_cell_ids = nullptr;
    cs_lnum_t *particle_list = nullptr;

    if (   cs_glob_lagr_model->agglomeration == 1
        || cs_glob_lagr_model->fragmentation == 1 ) {

      n_occupied_cells
        = _get_n_occupied_cells(p_set, 0, p_set.n_particles);

      CS_MALLOC_HD(occupied_cell_ids, n_occupied_cells, cs_lnum_t, cs_alloc_mode);
      CS_MALLOC_HD(particle_list, n_occupied_cells+1, cs_lnum_t, cs_alloc_mode);

      _occupied_cells(p_set, 0, p_set.n_particles,
                      n_occupied_cells,
                      occupied_cell_ids,
                      particle_list);

    }

    /* Compute agglomeration and fragmentation
       (avoid second pass if second order scheme is used) */
    if (   cs_glob_lagr_model->agglomeration == 1
        || cs_glob_lagr_model->fragmentation == 1) {

      /* Initialize lists (ids of cells and particles) */
      cs_lnum_t *cell_particle_idx;

      CS_MALLOC_HD(cell_particle_idx, n_occupied_cells+1, cs_lnum_t, cs_alloc_mode);
      cell_particle_idx[0] = 0;

      cs_lnum_t enter_parts = p_set.n_particles;

      /* Loop on all cells that contain at least one particle */
      for (cs_lnum_t icell = 0; icell < n_occupied_cells; ++icell) {

        cs_lnum_t cell_id = occupied_cell_ids[icell];

        /* Particle indices: between start_part and end_part (list) */
        cs_lnum_t start_part = particle_list[icell];
        cs_lnum_t end_part = particle_list[icell+1];

        cs_lnum_t init_particles = p_set.n_particles;

        /* Treat agglomeration */
        if (cs_glob_lagr_model->agglomeration == 1) {

          cs_lagr_agglomeration(cell_id,
                                dt[0],
                                minimum_particle_diam,
                                start_part,
                                end_part);
        }

        /* Save number of created particles */

        cs_lnum_t inserted_parts_agglo = p_set.n_particles - init_particles;

        /* Create local buffer (deleted particles at the end) */

        cs_lnum_t local_size = end_part - start_part;
        cs_lnum_t deleted_parts = _get_n_deleted(p_set, start_part, end_part);
        /* Particles of the range are packed as contiguous records, then
           copied back (deleted particles at the end) */
        const size_t extents = p_set.p_am->extents;
        size_t swap_buffer_size = extents * (local_size - deleted_parts);
        size_t swap_buffer_deleted = extents * deleted_parts;

        /* Create buffers for deleted particles */
        unsigned char * swap_buffer, *deleted_buffer;
        CS_MALLOC(swap_buffer, swap_buffer_size, unsigned char);
        CS_MALLOC(deleted_buffer, swap_buffer_deleted, unsigned char);

        /* Update buffer for existing particles */
        cs_lnum_t count_del = 0, count_swap = 0;
        for (cs_lnum_t i = start_part; i < end_part; ++i) {
          if (p_set.flag(i, CS_LAGR_PART_TO_DELETE)) {
            p_set.pack(i, deleted_buffer + extents * count_del);
            count_del++;
          }
          else {
            p_set.pack(i, swap_buffer + extents * count_swap);
            count_swap++;
          }
        }

        for (cs_lnum_t i = 0; i < count_swap; i++)
          p_set.unpack(swap_buffer + extents * i, start_part + i);
        for (cs_lnum_t i = 0; i < count_del; i++)
          p_set.unpack(deleted_buffer + extents * i,
                       start_part + count_swap + i);

        CS_FREE(deleted_buffer);
        CS_FREE(swap_buffer);

        /* Treat fragmentation */
        init_particles = p_set.n_particles;

        if (cs_glob_lagr_model->fragmentation == 1) {
          cs_lagr_fragmentation(dt[0],
                                minimum_particle_diam,
                                start_part,
                                end_part - deleted_parts,
                                init_particles,
                                p_set.n_particles);
        }
        cs_lnum_t inserted_parts_frag = p_set.n_particles - init_particles;

        cell_particle_idx[icell+1] =   cell_particle_idx[icell]
                                   + inserted_parts_agglo + inserted_parts_frag;
      }

      p_set.n_particles = enter_parts;

      /* Introduce new particles (uniformly in the cell) */
      cs_lagr_new_v(p_set,
                    n_occupied_cells,
                    occupied_cell_ids,
                    cell_particle_idx);
      p_set.n_particles += cell_particle_idx[n_occupied_cells];

      CS_FREE(cell_particle_idx);
    }

    CS_FREE(occupied_cell_ids);
    CS_FREE(particle_list);

    /* Reverse coupling: initialize source terms
       -------------------------------------- */

    if (   cs_glob_lagr_time_scheme->iilagr == CS_LAGR_TWOWAY_COUPLING
        && cs_glob_lagr_time_scheme->cell_wise_integ == 1) {
      _lagr_stage_timer stage("lagr_coupling_stage");
      cs_lagr_coupling_initialize();
    }

    /* Location of particles - boundary conditions for particle positions
       ------------------------------------------------------------------ */

    /* In unsteady case, reset boundary statistics */

    if (   cs_glob_lagr_time_scheme->isttio == 0
        || (   cs_glob_lagr_time_scheme->isttio == 1
            &&    cs_glob_time_step->nt_cur
               <= cs_glob_lagr_stat_options->nstist)) {

      lag_bdi->tstatp = 0.0;
      lag_bdi->npstf  = 0;

      cs_array_real_fill_zero(  cs_glob_lagr_dim->n_boundary_stats
                              * n_b_faces,
                              bound_stat);

    }

    lag_bdi->tstatp += cs_glob_lagr_time_step->dtp;
    lag_bdi->npstf++;
    lag_bdi->npstft++;

    /* With the cell-wise integration, the particles injected at the current time
       step are integrated at the current time step: However before
       tracking their state and trajectories the adhesion force of the particles
       injected in the deposited state is needed by the near-wall sub-model
       before passing through cs_lagr_resuspension
       (called just after _integ_particle_quant in the trajecto step) */

    if (   lagr_model->resuspension > 0
        && cs_glob_lagr_time_scheme->cell_wise_integ == 1)
      cs_lagr_resuspension_init_deposited();


    /* Share of the condensable water of each cell among the condensing
       cooling tower droplets, so that condensation over the time step
       cannot draw more water than each cell holds. */
    cs_lagr_sde_model_condensation_factor_init(cs_glob_lagr_time_step->dtp,
                                               false);

    cs_lnum_t particle_range[2] = {0, p_set.n_particles};
    cs_lagr_integ_track_particles(vislen, particle_range, true);

    cs_lagr_sde_model_condensation_factor_finalize();

    if (cs_glob_lagr_time_scheme->iilagr == CS_LAGR_TWOWAY_COUPLING) {
      _lagr_stage_timer stage("lagr_coupling_stage");
      cs_lagr_coupling_finalize();
    }

    /* Update residence time */

    {
      const cs_real_t dtp = cs_glob_lagr_time_step->dtp;
      const cs::lagr::particle_view pv = p_set.view();

      /* On device if particle loops run there at this time step (particle
         data remaining on the device after the displacement) */
      cs_dispatch_context p_ctx;
      p_ctx.set_use_gpu(cs_lagr_tracking_loops_on_device());

      p_ctx.parallel_for(pv.n_particles, [=] CS_F_HOST_DEVICE (cs_lnum_t p_id) {
        if (pv.cell_id(p_id) >= 0)
          pv.residence_time(p_id) += dtp;
      });
      p_ctx.wait();
    }

    /* Compute adhesion for reentrainement model
       ----------------------------------------- */

    if (lagr_model->resuspension > 0)
      cs_lagr_resuspension();

    /* Compute statistics
       ------------------ */

    /* Calculation of consolidation:
     * linear increase of the consolidation height with deposit time */

    if (cs_glob_lagr_consolidation_model->iconsol > 0) {

      for (cs_lnum_t npt = 0; npt < p_set.n_particles; npt++) {

        if (p_set.flag(npt, deposition_mask)) {

          cs_real_t p_depo_time
            = p_set.attr_real(npt, CS_LAGR_DEPO_TIME);
          if (p_set.p_am->count[0][CS_LAGR_CONSOL_HEIGHT] > 0) {
            cs_real_t p_height = 0.0;
            if (p_set.p_am->count[0][CS_LAGR_HEIGHT] > 0)
              p_height = p_set.attr_real(npt, CS_LAGR_HEIGHT);
            cs_real_t p_consol_height
              = cs::min(p_height,
                        cs_glob_lagr_consolidation_model->rate_consol
                        * p_depo_time);
            p_set.attr_real(npt, CS_LAGR_CONSOL_HEIGHT) = p_consol_height;
          }
          p_set.attr_real(npt, CS_LAGR_DEPO_TIME)
            = p_depo_time + cs_glob_lagr_time_step->dtp;
        }
        else {
          if (p_set.p_am->count[0][CS_LAGR_CONSOL_HEIGHT] > 0) {
            p_set.attr_real(npt, CS_LAGR_CONSOL_HEIGHT) = 0.0;
          }
        }

      }

    }

    if (cs_glob_time_step->nt_cur >= cs_glob_lagr_stat_options->idstnt)
      cs_lagr_stat_update();

    /* Statistics for clogging */

    if (   lagr_model->clogging == 1
        && cs_glob_lagr_consolidation_model->iconsol == 1) {

      /* Height and time of deposit     */

      /* Local copies for the device lambda (lag_bdi is a host struct,
         bound_stat a file-scope global). */
      const int iclogt = lag_bdi->iclogt;
      const int iclogh = lag_bdi->iclogh;
      const int ihdiam = lag_bdi->ihdiam;
      cs_real_t *bound_stat_l = bound_stat;

      ctx.parallel_for(n_b_faces, [=] CS_F_HOST_DEVICE (cs_lnum_t face_id) {
        bound_stat_l[iclogt * n_b_faces + face_id] = 0.0;
        bound_stat_l[iclogh * n_b_faces + face_id] = 0.0;
        bound_stat_l[ihdiam * n_b_faces + face_id] = 0.0;
      });
      ctx.wait();

      for (cs_lnum_t npt = 0; npt < p_set.n_particles; npt++) {

        if (p_set.flag(npt, deposition_mask)) {

          cs_lnum_t face_id = p_set.attr_lnum(npt, CS_LAGR_NEIGHBOR_FACE_ID);

          cs_real_t p_diam = p_set.diameter(npt);

          bound_stat[lag_bdi->iclogt * n_b_faces + face_id]
            += p_set.attr_real(npt, CS_LAGR_DEPO_TIME);

          cs_real_t p_consol_h = 0.0;
          if (p_set.p_am->count[0][CS_LAGR_CONSOL_HEIGHT] > 0)
            p_consol_h = p_set.attr_real(npt, CS_LAGR_CONSOL_HEIGHT);

          bound_stat[lag_bdi->iclogh * n_b_faces + face_id]
            +=  p_consol_h * cs_math_pi * cs_math_sq(p_diam) * 0.25
                / b_face_surf[face_id];

        }

      }

      for (cs_lnum_t face_id = 0; face_id < n_b_faces; face_id++) {

        if (bound_stat[lag_bdi->inclg * n_b_faces + face_id] > 0) {

          bound_stat[lag_bdi->iclogt * n_b_faces + face_id]
            /=  bound_stat[lag_bdi->inclg * n_b_faces + face_id];
          bound_stat[lag_bdi->ihdiam * n_b_faces + face_id]
            =   bound_stat[lag_bdi->ihsum  * n_b_faces + face_id]
              / bound_stat[lag_bdi->inclgt * n_b_faces + face_id];

        }
        else if (bound_stat[lag_bdi->inclg * n_b_faces + face_id] <= 0) {

          bound_stat[lag_bdi->iclogt * n_b_faces + face_id] = 0.0;
          bound_stat[lag_bdi->ihdiam * n_b_faces + face_id] = 0.0;

        }
        else {

          /* FIXME */

          bft_printf("   ** LAGRANGIAN MODULE:\n"
                     "   ** Error in cs_lagr.cpp: inclg < 0 ! \n"
                     "---------------------------------------------\n\n\n"
                     "** Ifac = %ld  and inclg = %g\n"
                     "-------------------------------------------------\n",
                     (long)face_id, bound_stat[lag_bdi->inclg * n_b_faces + face_id]);
        }

      }

    }

    /* Poisson equation
       ---------------- */

    if (cs_glob_lagr_time_scheme->ilapoi == 1)
      cs_lagr_poisson(itypfb);

  }  /* end if number of particles > 0 */

  else if (cs_glob_time_step->nt_cur >= cs_glob_lagr_stat_options->idstnt)
    cs_lagr_stat_update();

  /* Optional user modification of Lagrangian variables at end of iteration */

  cs_user_lagr_extra_operations(dt);

  /* Update particle counter */
  /*-------------------------*/

  part_c = cs_lagr_update_particle_counter();
  part_c->n_g_cumulative_total += part_c->n_g_new;
  part_c->n_g_cumulative_failed += part_c->n_g_failed;

  /* Logging
     ------- */

  int  modntl;
  if (ipass == 1)
    modntl = 0;

  else if (cs_glob_lagr_log_frequency_n > 0)
    modntl = ts->nt_cur % cs_glob_lagr_log_frequency_n;

  else if (cs_glob_lagr_log_frequency_n == -1 && ts->nt_cur == ts->nt_max)
    modntl = 0;

  else
    modntl = 1;

  if (modntl == 0)
    cs_lagr_print(ts->t_cur);

  /* Free memory */

  if (   lagr_model->deposition == 1
      && ts->nt_cur == ts->nt_max)
    CS_FREE(vislen);

  if (   lagr_model->clogging == 1
      || lagr_model->roughness == 1
      || lagr_model->dlvo == 1)
    CS_FREE(tempp);
}

/*----------------------------------------------------------------------------*/
