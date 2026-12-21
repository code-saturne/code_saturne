/*============================================================================
 * Lagrangian module logging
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

#include "base/cs_log.h"
#include "base/cs_math.h"
#include "base/cs_mem.h"

#include "mesh/cs_mesh.h"
#include "base/cs_parall.h"

#include "base/cs_field.h"

#include "lagr/cs_lagr.h"
#include "lagr/cs_lagr_particle.h"
#include "lagr/cs_lagr_tracking.h"
#include "lagr/cs_lagr_post.h"
#include "lagr/cs_lagr_stat.h"

#include "lagr/cs_lagr_prototypes.h"

#include "turb/cs_turbulence_model.h"
#include "base/cs_time_step.h"

/*----------------------------------------------------------------------------
 *  Header for the current file
 *----------------------------------------------------------------------------*/

#include "lagr/cs_lagr_log.h"

/*=============================================================================
 * Additional doxygen documentation
 *============================================================================*/

/*!
  \file cs_lagr_log.cpp
*/

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*============================================================================
 * Static global variables
 *============================================================================*/

const char *_astat[2] = {N_("off"), N_("on")};

/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*============================================================================
 * Private function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Return string indicating on/off depending on integer value
 *
 * \param[in]  i  input integer
 *
 * \return  status string, possibly translated
 */
/*----------------------------------------------------------------------------*/

static const char *
_status(int i)
{
  return (i > 0) ? _(_astat[1]) : _(_astat[0]);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Return string indicating on/off depending on boolean value
 *
 * \param[in] i  input bool
 *
 * \return  status string, possibly translated
 */
/*----------------------------------------------------------------------------*/

static const char *
_status_b(bool i)
{
  return (i == true) ? _(_astat[1]) : _(_astat[0]);
}


/*----------------------------------------------------------------*/
/*!
 * \brief Computes min/max for boundary statistics.
 *
 * \param[in]  s_id      stat id
 * \param[out] nbrfac    number of particles used for the statistics
 * \param[out] gmin      min value
 * \param[out] gmax      max value
 */
 /*----------------------------------------------------------------*/

static void
_lagr_min_max_boundary_stats(int         s_id,
                             cs_lnum_t  *nbrfac,
                             cs_real_t  *gmin,
                             cs_real_t  *gmax)
{
  cs_lagr_boundary_interactions_t *lagr_bd_i
    = cs_glob_lagr_boundary_interactions;
  cs_lnum_t n_b_faces = cs_glob_mesh->n_b_faces;

  /* Initializations */
  *nbrfac = 0;
  *gmax = -cs_math_big_r;
  *gmin =  cs_math_big_r;

  cs_real_t threshold = cs_glob_lagr_stat_options->threshold;

  for (cs_lnum_t face_id = 0; face_id < n_b_faces; face_id++) {
    if (bound_stat[face_id + n_b_faces * lagr_bd_i->inbr] > threshold) {
      *nbrfac = *nbrfac + 1;
      *gmax = cs::max(*gmax, bound_stat[face_id + n_b_faces * s_id]);
      *gmin = cs::min(*gmin, bound_stat[face_id + n_b_faces * s_id]);
    }
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Log Lagrangian module injection info.
 *
 * \param[in]  log  associated log file
 */
/*----------------------------------------------------------------------------*/

static void
_log_setup_injection(cs_log_t  log)
{
  /* Check if this call is needed */

  if (cs_glob_lagr_time_scheme == nullptr)
    return;

  if (cs_glob_lagr_time_scheme->iilagr == CS_LAGR_OFF)
    return;

  cs_lagr_extra_module_t *extra_i = cs_get_lagr_extra_module();
  cs_lagr_extra_module_t *extra = extra_i;

  cs_log_printf(log,
                _("\n"
                  "  Lagrangian particle injection\n"
                  "  -----------------------------\n\n"));

  for (int i_loc = 0; i_loc < 2; i_loc++) {

    cs_lagr_zone_data_t *zd = nullptr;

    int n_zones = 0;

    if (i_loc == 0) {
      zd = cs_lagr_get_boundary_conditions();
      n_zones = cs_boundary_zone_n_zones();
    }
    else {
      zd = cs_lagr_get_volume_conditions();
      n_zones = cs_volume_zone_n_zones();
    }

    for (int z_id = 0; z_id < n_zones; z_id++) {

      const cs_zone_t  *z;
      if (i_loc == 0)
        z = cs_boundary_zone_by_id(z_id);
      else
        z = cs_volume_zone_by_id(z_id);

      for (int set_id = 0;
           set_id < zd->n_injection_sets[z_id];
           set_id++) {

        const cs_lagr_injection_set_t
          *zis = cs_lagr_get_injection_set(zd, z_id, set_id);

        cs_log_printf(log,
                      _("  zone: %d (%s), set:  %d\n"),
                      z->id, z->name, set_id);

        if (zis->n_inject > 0)
          cs_log_printf(log,
                        _("    n particles to inject: %llu\n"),
                        (unsigned long long)(zis->n_inject));

        if (zis->velocity_profile == -1)
          cs_log_printf(log,
                        _("    velocity from fluid\n"));
        else if (zis->velocity_profile == 0)
          cs_log_printf(log,
                        _("    velocity magnitude: %g (normal to boundary)\n"),
                        zis->velocity_magnitude);
        else if (zis->velocity_profile == 1)
          cs_log_printf(log,
                        _("    velocity: [%g, %g, %g]"),
                        zis->velocity[0], zis->velocity[1], zis->velocity[2]);

        cs_log_printf(log,
                      _("    diameter: %g; (standard deviation: %g)\n"
                        "    density: %g\n"),
                      zis->diameter, sqrt(zis->diameter_variance), zis->density);


        if (cs_glob_lagr_model->shape == CS_LAGR_SHAPE_SPHEROID_STOC_MODEL) {
          cs_log_printf(log,
                        _("    shape parameter: %g\n"),
                        zis->shape);
        }

        if (cs_glob_lagr_model->shape == CS_LAGR_SHAPE_SPHEROID_JEFFERY_MODEL) {
          cs_log_printf(log,
                        _("    ellipsoid radii: [%g, %g, %g]\n"),
                        zis->radii[0], zis->radii[1], zis->radii[2]);
        }

        if (zis->flow_rate > 0)
          cs_log_printf(log,
                        _("    flow rate: %g\n"),
                        zis->flow_rate);

        cs_log_printf(log,
                      _("    statistical cluster id: %d\n"
                        "    statistical weight: %g\n"),
                      zis->cluster,
                      zis->stat_weight);

        if (cs_glob_lagr_model->deposition > 0)
          cs_log_printf(log,
                        _("    fouling index: %g\n"),
                        zis->fouling_index);

        if (cs_glob_lagr_specific_physics->solve_temperature_seen == 1
            || cs_glob_lagr_specific_physics->solve_temperature == 1) {
          if (zis->temperature_profile == 0)
            cs_log_printf(log,
                          _("    temperature from fluid\n"));
          else if (zis->temperature_profile == 1)
            cs_log_printf(log,
                          _("    temperature: %g\n"),
                          zis->temperature);
          if (cs_glob_lagr_specific_physics->solve_temperature == 1) {
            cs_log_printf(log,
                          _("    Cp: %g\n"),
                          zis->cp);
            if (extra->radiative_model > 0)
              cs_log_printf(log,
                            _("    emissivity: %g\n"),
                            zis->emissivity);
          }
        }
        else if (cs_glob_lagr_model->physical_model == CS_LAGR_PHYS_COAL) {
          cs_log_printf(log,
                        _("    coal number: %d\n"),
                        zis->coal_number);
        }

        else if (cs_glob_lagr_model->physical_model == CS_LAGR_PHYS_CTWR) {
          cs_log_printf(log,
                        _("    temperature is calculated automatically\n"));
        }

        cs_log_printf(log, "\n");
      }

    }

  }
}

/*============================================================================
 * Public function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Log Lagrangian module output in the setup file.
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_log_setup(void)
{
  /* Check if this call is needed */

  if (cs_glob_lagr_time_scheme == nullptr)
    return;

  if (cs_glob_lagr_time_scheme->iilagr == CS_LAGR_OFF)
    return;

  /* Now add Lagrangian setup info */

  cs_log_printf(CS_LOG_SETUP,
                _("\n"
                  "Lagrangian model options\n"
                  "------------------------\n"));
  cs_log_printf(CS_LOG_SETUP,
                ("  Continuous phase:\n"));

  const char *iilagr_value_str[]
    = {N_("  CS_LAGR_OFF (no Lagrangian model)"),
       N_("  CS_LAGR_ONEWAY_COUPLING (one way coupling)"),
       N_("  CS_LAGR_TOWAY_COUPLING (two way coupling)"),
       N_("  CS_LAGR_FROZEN_CONTINUOUS_PHASE (on frozen fields)")};

  const char *isuila_value_str[] = {N_("  off (restart not activated)"),
                                    N_("  on (restart activated)")};

  const char *isuist_value_str[] = {N_("  off (reinitialized)"),
                                    N_("  on (read from restart file)")};

  const char *physical_model_value_str[]
    = {N_("  0 (no additional equations)"),
       N_("  1 (equations on Dp Tp Mp)"),
       N_("  2 (coal particles)"),
       N_("  3 (cooling tower model)")};
  cs_log_printf(CS_LOG_SETUP,
                _("    iilagr:    %s\n"),
                _(iilagr_value_str[cs_glob_lagr_time_scheme->iilagr]));

  cs_log_printf(CS_LOG_SETUP,
                _("    Restart options\n"));
  cs_log_printf(CS_LOG_SETUP,
                _("    isuila:    %s\n"),
                _(isuila_value_str[cs_glob_lagr_time_scheme->isuila]));

  cs_log_printf(CS_LOG_SETUP,
                _("    Statistics/return source terms restart\n"));
  cs_log_printf(CS_LOG_SETUP,
                _("    isuist:    %s\n"),
                _(isuist_value_str[cs_glob_lagr_stat_options->isuist]));

  cs_log_printf(CS_LOG_SETUP,
                ("    Additional models associated with particles\n"));

  cs_log_printf(CS_LOG_SETUP,
                _("    physical_model:    %s\n"),
                _(physical_model_value_str[cs_glob_lagr_model->physical_model]));

  if (cs_glob_lagr_model->physical_model == CS_LAGR_PHYS_HEAT) {
    const char *solve_diameter_value_str[]
      = {N_("    0 (no evolution equation on particle diameter)"),
         N_("    1 (solve the particle diameter evolution)")};

    const char *solve_temperature_seen_value_str[]
      = {N_("    0 (no equation on the particle temperature seen)"),
         N_("    1 (solve the particle temperature seen)")};

    const char *solve_temperature_value_str[]
      = {N_("    0 (no equation on the particle temperature)"),
         N_("    1 (solve the particle temperature)")};

    const char *solve_mass_value_str[]
      = {N_("    0 (no evolution equation on particle mass)"),
         N_("    1 (solve the particle mass)")};

    int diameter_id = cs_glob_lagr_specific_physics->solve_diameter;
    cs_log_printf(CS_LOG_SETUP,
                  _("    solve_diameter:    %s\n"),
                  _(solve_diameter_value_str[diameter_id]));

    int temp_seen_id = cs_glob_lagr_specific_physics->solve_temperature_seen;
    cs_log_printf(CS_LOG_SETUP,
                  _("    solve_temperature_seen:    %s\n"),
                  _(solve_temperature_seen_value_str[temp_seen_id]));

    int temp_id = cs_glob_lagr_specific_physics->solve_temperature;
    cs_log_printf(CS_LOG_SETUP,
                  _("    solve_temperature:    %s\n"),
                  _(solve_temperature_value_str[temp_id]));

    int mass_id = cs_glob_lagr_specific_physics->solve_mass;
    cs_log_printf(CS_LOG_SETUP,
                  _("    solve_mass:    %s\n"),
                  _(solve_mass_value_str[mass_id]));
  }

  const char *isttio_value_str[]
    = {N_("  0 (unsteady the continuous phase flow)"),
       N_("  1 (steady continuous phase flow)")};

  cs_log_printf(CS_LOG_SETUP,
                ("\n  Global parameters:\n"));

  cs_log_printf(CS_LOG_SETUP,
                _("    user particle variables: %22d\n"),
                cs_glob_lagr_model->n_user_variables);

  cs_log_printf(CS_LOG_SETUP,
                _("    isttio:    %s\n"),
                _(isttio_value_str[cs_glob_lagr_time_scheme->isttio]));

  if (cs_glob_lagr_model->physical_model == CS_LAGR_PHYS_COAL) {

    cs_log_printf
      (CS_LOG_SETUP,
       _("\n  Coal options:\n"
         "    fouling: %s\n"),
       _status(cs_glob_lagr_model->fouling));

    const cs_lagr_extra_module_t *extra_i = cs_get_lagr_extra_module();
    const cs_lagr_extra_module_t *extra = extra_i;

    for (int i = 0; i < extra->ncharb; i++)
      cs_log_printf
        (CS_LOG_SETUP,
         _("    tprenc[%3d]:    %11.5e (threshold T for coal fouling %d)\n"),
         i, cs_glob_lagr_encrustation->tprenc[i], i);

    for (int i = 0; i < extra->ncharb; i++)
      cs_log_printf
        (CS_LOG_SETUP,
         _("    visref[%3d]:    %11.5e (critical coal viscosity %d)\n"),
         i, cs_glob_lagr_encrustation->visref[i], i);

    for (int i = 0; i < extra->ncharb; i++)
      cs_log_printf
        (CS_LOG_SETUP,
         _("    enc1[%3d]:      %11.5e (fouling coefficient 1 %d)\n"),
         i, cs_glob_lagr_encrustation->enc1[i], i);

    for (int i = 0; i < extra->ncharb; i++)
      cs_log_printf
        (CS_LOG_SETUP,
         _("    enc2[%3d]:      %11.5e (fouling coefficient 2 %d)\n"),
         i, cs_glob_lagr_encrustation->enc2[i], i);

  }

  if (cs_glob_lagr_time_scheme->iilagr == CS_LAGR_TWOWAY_COUPLING) {

    cs_log_printf
      (CS_LOG_SETUP,
       _("\n  Return coupling options:\n"
         "    start iteration for time average:  %d\n"
         "    dynamic return coupling:           %s\n"
         "    mass return coupling:              %s\n"
         "    thermal return coupling:           %s\n"),
       cs_glob_lagr_source_terms->nstits,
       _status(cs_glob_lagr_source_terms->has_twoway_dyn),
       _status(cs_glob_lagr_source_terms->has_twoway_mass),
       _status(cs_glob_lagr_source_terms->has_twoway_thermal));

    if (cs_glob_lagr_model->physical_model == CS_LAGR_PHYS_CTWR)
      cs_log_printf
        (CS_LOG_SETUP,
         _("    evaporation return coupling:       %s\n"),
         _status(cs_glob_lagr_source_terms->has_twoway_evap));
  }

  cs_log_printf
    (CS_LOG_SETUP,
     _("\n"
       "  Statistics options:\n"
       "  starting iteration for statistics:        %d\n"
       "  starting iteration for steady statistics: %d\n"
       "  threshold for statistical meaning:        %11.3e\n"),
     cs_glob_lagr_stat_options->idstnt,
     cs_glob_lagr_stat_options->nstist,
     cs_glob_lagr_stat_options->threshold);

  cs_log_printf
    (CS_LOG_SETUP,
     _("\n  Turbulent dispersion options:\n"
       "    Lagrangian turbulent dispersion:              %s\n"
       "      identical to fluid turbulent diffusion:     %s\n"
       "    apply model from time step:                   %d\n"
       "    C0  constant value:                           %14.5e\n"),
     _status(cs_glob_lagr_model->idistu),
     _status(cs_glob_lagr_model->idiffl),
     cs_glob_lagr_model->modcpl,
     cs_turb_crij_c0);

  cs_log_printf
    (CS_LOG_SETUP,
     _("\n  Take mean viscous term into account: %s\n"),
     _status_b(cs_glob_lagr_model->viscous_terms));

  const char *viscous_rij_value_str[]
    = {N_("off"),
       N_("whole D in noise (B.B^T = 2/3 (C_R-1) eps I + D)")};

  if (cs_glob_lagr_model->langevin_model == CS_LAGR_LANGEVIN_GLM_BFH)
    cs_log_printf
      (CS_LOG_SETUP,
       _("  Viscous diffusion of Rij in the velocity seen: %s\n"),
       _("Theta^nu = D^nu - eps_ij in the drift (generalized model)"));
  else
    cs_log_printf
      (CS_LOG_SETUP,
       _("  Viscous diffusion of Rij in the velocity seen: %s\n"),
       _(viscous_rij_value_str[cs_glob_lagr_model->viscous_rij]));

  const char *langevin_value_str[]
    = {N_("simplified Langevin model (Rotta)"),
       N_("generalized Langevin model consistent with BFH")};

  cs_log_printf
    (CS_LOG_SETUP,
     _("  Langevin model of the velocity seen: %s\n"),
     _(langevin_value_str[cs_glob_lagr_model->langevin_model]));

  if (cs_glob_lagr_model->molecular_diffusion_position)
    cs_log_printf
      (CS_LOG_SETUP,
       _("  Molecular diffusion of particle positions: on\n"
         "    Gamma = nu / sc_molecular, sc_molecular: %14.5e\n"),
       cs_glob_lagr_model->sc_molecular);
  else
    cs_log_printf
      (CS_LOG_SETUP,
       _("  Molecular diffusion of particle positions: off\n"));

  if (cs_glob_lagr_model->glm_consistent_pressure_t > 0.)
    cs_log_printf
      (CS_LOG_SETUP,
       _("  Mean pressure consistent with the particle stresses: on\n"
         "    grad P_c = grad P - rho div(R_p - R), averaging time: %14.5e\n"),
       cs_glob_lagr_model->glm_consistent_pressure_t);
  else
    cs_log_printf
      (CS_LOG_SETUP,
       _("  Mean pressure consistent with the particle stresses: off\n"));

  const char *deposition_value_str[]
    = {N_("none"),
       N_("standard near-wall model")};

  const char *wall_seen_model_str[]
    = {N_("0 (Langevin model with near-wall k and epsilon)"),
       N_("1 (Henry & Minier 2014 Ornstein-Uhlenbeck, T+=5, Matida rms)")};

  const char *rocking_model_str[]
    = {N_("0 (Guingo & Minier 2008 adhesion alteration)"),
       N_("1 (Henry & Minier 2014 Poisson collision events)")};

  cs_log_printf
    (CS_LOG_SETUP,
     _("\n  Deposition and resuspension options:\n"
       "    Deposition model:                             %s\n"
       "    Clogging model (multilayer):                  %s\n"
       "    Resuspension model:                           %s\n"),
     (   cs_glob_lagr_model->deposition >= 0
      && cs_glob_lagr_model->deposition <= 1)
       ? _(deposition_value_str[cs_glob_lagr_model->deposition]) : "user",
     _status(cs_glob_lagr_model->clogging),
     _status(cs_glob_lagr_model->resuspension));

  if (cs_glob_lagr_model->resuspension > 0) {
    int w_seen = cs_glob_lagr_reentrained_model->wall_seen_model;
    int r_mod = cs_glob_lagr_reentrained_model->rocking_model;

    cs_log_printf
      (CS_LOG_SETUP,
       _("      Wall seen velocity model:                   %s\n"
         "      Rocking model:                              %s\n"
         "      Radius of small asperities:                 %14.5e\n"
         "      Radius of large asperities:                 %14.5e\n"
         "      Spacing of large asperities:                %14.5e\n"
         "      Density of small asperities:                %14.5e\n"
         "      Equivalent Young modulus:                   %14.5e\n"
         "      Deposit head loss coupling:                 %s\n"),
       (w_seen >= 0 && w_seen <= 1) ? _(wall_seen_model_str[w_seen]) : "other",
       (r_mod >= 0 && r_mod <= 1) ? _(rocking_model_str[r_mod]) : "other",
       cs_glob_lagr_reentrained_model->rayasp,
       cs_glob_lagr_reentrained_model->rayasg,
       cs_glob_lagr_reentrained_model->espasg,
       cs_glob_lagr_reentrained_model->denasp,
       cs_glob_lagr_reentrained_model->modyeq,
       _status(cs_glob_lagr_reentrained_model->iflow));
  }

  if (cs_glob_lagr_model->clogging > 0) {
    cs_log_printf
      (CS_LOG_SETUP,
       _("      Jamming limit:                              %14.5e\n"
         "      Mean deposit porosity:                      %14.5e\n"
         "      Mean particle diameter:                     %14.5e\n"
         "      Hamaker constant (particle-particle):       %14.5e\n"
         "      Asperity surface coverage (part-part):      %14.5e\n"),
       cs_glob_lagr_clogging_model->jamlim,
       cs_glob_lagr_clogging_model->mporos,
       cs_glob_lagr_clogging_model->diam_mean,
       cs_glob_lagr_clogging_model->csthpp,
       cs_glob_lagr_clogging_model->scovapp);
  }

  cs_log_printf
    (CS_LOG_SETUP,
     _("\n  Numerical options:\n"
       "    Trajectory time scheme order:                 %d\n"
       "    max_track_propagation_loops:                  %d\n"
       "    Cell-wise integration (time-splitting alg.)   %s\n"
       "    Carrier velocity interpolation:               %s\n"
       "    Carrier velocity limiter:                     %s\n"
       "    Extended time scheme:                         %s\n"
       "    Poisson correction for particle velocity:     %s\n"
       "    Failsafe mode (stop on error):                %s\n"
       "    Particle loops on device:                     %s\n"),
     cs_glob_lagr_time_scheme->t_order,
     cs_glob_lagr_time_scheme->max_track_propagation_loops,
     _status(cs_glob_lagr_time_scheme->cell_wise_integ),
     cs_glob_lagr_time_scheme->interpol_field == CS_LAGR_INTERPOL_RT0 ?
       "RT0" :
       (cs_glob_lagr_time_scheme->interpol_field == CS_LAGR_INTERPOL_P1 ?
        "P1" : "none"),
     cs_glob_lagr_time_scheme->interpol_field_limiter
       == CS_LAGR_INTERPOL_LIMITER_SLOPE_VTX ? "slope_vertices" :
       (cs_glob_lagr_time_scheme->interpol_field_limiter
        == CS_LAGR_INTERPOL_LIMITER_SLOPE_FACES ? "slope_faces" :
        (cs_glob_lagr_time_scheme->interpol_field_limiter
         == CS_LAGR_INTERPOL_LIMITER_LOCAL ? "local" :
         (cs_glob_lagr_time_scheme->interpol_field_limiter
          == CS_LAGR_INTERPOL_LIMITER_GLOBAL ? "global" : "none"))),
     _status(cs_glob_lagr_time_scheme->extended_t_scheme),
     _status(cs_glob_lagr_time_scheme->ilapoi),
     _status(cs_glob_lagr_model->failsafe_mode),
     _status(cs_glob_lagr_time_scheme->particles_on_device));

  if (cs_glob_lagr_time_scheme->particles_on_device > 0)
    cs_log_printf
      (CS_LOG_SETUP,
       _("    Min. particles for loops on device:           %llu\n"
         "    Max. near-wall fraction for loops on device:  %g\n"),
       (unsigned long long)cs_glob_lagr_time_scheme->device_min_particles,
       cs_glob_lagr_time_scheme->device_max_near_wall_fraction);

  cs_log_printf
    (CS_LOG_SETUP,
     _("\n  Trajectory/particle postprocessing options:\n"));
     for (int i_attr = 0; i_attr < CS_LAGR_N_ATTRIBUTES; i_attr++) {
       auto attr = static_cast<cs_lagr_attribute_t>(i_attr);
       if (cs_lagr_post_get_attr(attr))
         cs_log_printf(CS_LOG_SETUP,
                       "    %s\n", cs_lagr_attribute_name[attr]);
     }

  cs_log_printf
    (CS_LOG_SETUP,
     _("\n  Statistics for particles/boundary interaction:\n"));

  if (cs_glob_lagr_dim->n_boundary_stats == 0)
    cs_log_printf(CS_LOG_SETUP, "    %s\n", "none");
  if (cs_glob_lagr_boundary_interactions->has_part_impact_nbr)
    cs_log_printf(CS_LOG_SETUP, "    %s\n", "particle impact number");

  /* Volume statistics   */

  cs_log_printf(CS_LOG_SETUP,
                _("\n"
                  "Lagrangian statistics\n"
                  "---------------------\n\n"));

  cs_log_printf
    (CS_LOG_SETUP,
     _("  Start of calculation from absolute iteration number: %10d\n"),
     cs_glob_lagr_stat_options->idstnt);

  if (cs_glob_time_step->nt_cur >= cs_glob_lagr_stat_options->idstnt) {

    if (cs_glob_lagr_time_scheme->isttio == 1) {
      cs_log_printf
        (CS_LOG_SETUP,
         _("  Start of steady-state statistics from Lagrangian "
           "iteration number: %10d\n"),
         cs_glob_lagr_stat_options->nstist);

    }
    cs_log_printf(CS_LOG_SETUP, "\n");

  }

  cs_lagr_stat_log_setup();
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Log Lagrangian module output in the main log file.
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_log_iteration(void)
{
  /* Check if this call is needed */

  if (cs_glob_lagr_time_scheme == nullptr)
    return;

  if (cs_glob_lagr_time_scheme->iilagr == CS_LAGR_OFF)
    return;

  /* Return silently if called before Lagrangian start */
  if (cs_glob_lagr_particle_set == nullptr)
    return;

  cs_log_printf(CS_LOG_DEFAULT,
                _("   ** INFORMATION ON THE LAGRANGIAN CALCULATION\n"));
  cs_log_separator(CS_LOG_DEFAULT);

  /* Log injection setup info on the first iteration.
     TODO this should be in the setup definition, but would require defining
     injections earlier in the setup phase, including with user functions */

  if (cs_glob_time_step->nt_cur == cs_glob_time_step->nt_prev + 1)
    _log_setup_injection(CS_LOG_DEFAULT);

  /* Make sure counters are up-to-date */

  const cs_lagr_particle_counter_t *pc = cs_lagr_update_particle_counter();

  /* Number of particles  */
  cs_log_printf(CS_LOG_DEFAULT, "\n");
  cs_log_printf(CS_LOG_DEFAULT,
                _("   Current number of particles "
                  "(with and without statistical weight) :\n"));
  cs_log_printf(CS_LOG_DEFAULT, "\n");
  cs_log_printf
    (CS_LOG_DEFAULT,
     _("ln  newly injected                           %8llu   %14.5E\n"),
     (unsigned long long)(pc->n_g_new),
     pc->w_new);

  if (cs_glob_lagr_model->physical_model == CS_LAGR_PHYS_COAL && cs_glob_lagr_model->fouling == 1)
    cs_log_printf
      (CS_LOG_DEFAULT,
       _("ln  coal particles fouled                    %8llu   %14.5E\n"),
       (unsigned long long)(pc->n_g_fouling), pc->w_fouling);

  cs_log_printf
    (CS_LOG_DEFAULT,
     _("ln  out, or deposited and eliminated         %8llu   %14.5E\n"),
     (unsigned long long)(pc->n_g_exit), pc->w_exit);
  cs_log_printf
    (CS_LOG_DEFAULT,
     _("ln  deposited                                %8llu   %14.5E\n"),
     (unsigned long long)(pc->n_g_deposited), pc->w_deposited);

  if (cs_glob_lagr_model->resuspension > 0)
    cs_log_printf
      (CS_LOG_DEFAULT,
       _("ln  resuspended                              %8llu   %14.5E\n"),
       (unsigned long long)(pc->n_g_resuspended),
       pc->w_resuspended);

  cs_log_printf
    (CS_LOG_DEFAULT,
     _("ln  lost in the location stage               %8llu\n"),
     (unsigned long long)(pc->n_g_failed));
  cs_log_printf
    (CS_LOG_DEFAULT,
     _("ln  total number at the end of the time step %8llu   %14.5E\n"),
     (unsigned long long)pc->n_g_total, pc->w_total);

  if (pc->n_g_cumulative_total > 0)
    cs_log_printf(CS_LOG_DEFAULT,
                  _("%% of lost particles (restart(s) included): %13.4E\n"),
                  pc->n_g_cumulative_failed * 100. / pc->n_g_cumulative_total);

  cs_log_separator(CS_LOG_DEFAULT);

  /* Flow rate for each zone   */

  cs_lagr_zone_data_t *bdy_cond = cs_lagr_get_boundary_conditions();

  if (bdy_cond->particle_heat_flow == nullptr)
    cs_log_printf(CS_LOG_DEFAULT,
                  _("   Zone  Class  Mass flow rate(kg/s)      Name (type)\n"));

  else
    cs_log_printf(CS_LOG_DEFAULT,
                  _("   Zone  Class  Mass flow rate(kg/s)  Heat rate (W/s)  Name (type)\n"));


  /* TODO log for volume conditions and internal zone */
#if 0
  const cs_lagr_internal_condition_t *internal_cond
    = cs_glob_lagr_internal_conditions;
#endif

  int n_stats = cs_glob_lagr_model->n_stat_classes + 1;

  for (int z_id = 0; z_id < bdy_cond->n_zones; z_id++) {

    if (cs::abs(bdy_cond->particle_mass_balance[z_id*n_stats]) > 0.) {

      const cs_zone_t  *z = cs_boundary_zone_by_id(z_id);
      const char *p_bcond;

      if (bdy_cond->zone_type[z_id] == CS_LAGR_INLET)
        p_bcond = _("inlet");

      else if (bdy_cond->zone_type[z_id] == CS_LAGR_REBOUND)
        p_bcond = _("rebound");

      else if (bdy_cond->zone_type[z_id] == CS_LAGR_OUTLET)
        p_bcond = _("outlet");

      else if (bdy_cond->zone_type[z_id] == CS_LAGR_DEPO1)
        p_bcond = _("deposition and elimination");

      else if (bdy_cond->zone_type[z_id] == CS_LAGR_DEPO2)
        p_bcond = _("deposition");

      else if (bdy_cond->zone_type[z_id] == CS_LAGR_FOULING)
        p_bcond = _("fouling");

      else if (bdy_cond->zone_type[z_id] == CS_LAGR_DEPO_DLVO)
        p_bcond = _("DLVO conditions");

      else if (bdy_cond->zone_type[z_id] == CS_LAGR_SYM)
        p_bcond = _("symmetry");

      else
        p_bcond = _("user");

      if (bdy_cond->particle_heat_flow == nullptr) {
        cs_log_printf(CS_LOG_DEFAULT,
                      "   %3d         %12.5e               %s (%s)\n",
                      z_id,
                      bdy_cond->particle_mass_balance[z_id*n_stats]
                      / cs_glob_lagr_time_step->dtp,
                      z->name, p_bcond);

        for (int j = 1; j < n_stats; j++) {
          if (cs::abs(bdy_cond->particle_mass_balance[z_id*n_stats + j]) > 0)
            cs_log_printf(CS_LOG_DEFAULT,
                          "         %3d   %12.5e\n",
                          j,
                          bdy_cond->particle_mass_balance[z_id*n_stats + j]
                          / cs_glob_lagr_time_step->dtp);

        }
      }
      else {

        cs_log_printf(CS_LOG_DEFAULT,
                      "   %3d         %12.5e           %12.5e     %s (%s)\n",
                      z_id,
                      bdy_cond->particle_mass_balance[z_id*n_stats]
                      / cs_glob_lagr_time_step->dtp,
                      bdy_cond->particle_heat_flow[z_id*n_stats]
                      / cs_glob_lagr_time_step->dtp,
                      z->name, p_bcond);

        for (int j = 1; j < n_stats; j++) {
          if (cs::abs(bdy_cond->particle_mass_balance[z_id*n_stats + j]) > 0)
            cs_log_printf(CS_LOG_DEFAULT,
                          "         %3d   %12.5e   %12.5e\n",
                          j,
                          bdy_cond->particle_mass_balance[z_id*n_stats + j]
                          / cs_glob_lagr_time_step->dtp,
                          bdy_cond->particle_heat_flow[z_id*n_stats + j]
                          / cs_glob_lagr_time_step->dtp
                          );

        }

      }
    }

  }

  cs_log_separator(CS_LOG_DEFAULT);

  /* Boundary statistics  */

  if (cs_glob_lagr_dim->n_boundary_stats > 0) {

    cs_log_printf(CS_LOG_DEFAULT,
                  _("   Boundary statistics :\n"));
    cs_log_printf(CS_LOG_DEFAULT,
                  "\n");

    if (cs_glob_lagr_time_scheme->isttio == 1) {

      if (cs_glob_time_step->nt_cur >= cs_glob_lagr_stat_options->nstist)
        cs_log_printf(CS_LOG_DEFAULT,
                      _("Number of iterations in steady-state statistics: %10d\n"),
                      cs_glob_lagr_boundary_interactions->npstf);

      else
        cs_log_printf(CS_LOG_DEFAULT,
                      _("Start of steady-state statistics from time step n°: %8d\n"),
                      cs_glob_lagr_stat_options->nstist);

    }

    cs_log_printf(CS_LOG_DEFAULT,
                  _("Total number of iterations in the statistics:%10d\n"),
                  cs_glob_lagr_boundary_interactions->npstft);
    cs_log_printf(CS_LOG_DEFAULT,
                  "\n");

    cs_log_printf(CS_LOG_DEFAULT,
                  _("                           Min value    Max value    \n"));

    for (int s_id = 0; s_id < cs_glob_lagr_dim->n_boundary_stats; s_id++) {

      cs_real_t gmin;
      cs_real_t gmax;
      cs_lnum_t nbrfac;

      _lagr_min_max_boundary_stats(s_id, &nbrfac, &gmin, &gmax);

      cs_parall_max(1, CS_INT_TYPE, &nbrfac);
      cs_parall_min(1, CS_REAL_TYPE, &gmin);
      cs_parall_max(1, CS_REAL_TYPE, &gmax);

      /* If there is no particles, no statistics */
      if (nbrfac > 0)
        cs_log_printf(CS_LOG_DEFAULT,
                      "lp  %20s  %12.5e  %12.5e\n",
                      cs_glob_lagr_boundary_interactions->nombrd[s_id],
                      gmin,
                      gmax);
      else
        cs_log_printf(CS_LOG_DEFAULT,
                      "lp  %20s\n",
                      cs_glob_lagr_boundary_interactions->nombrd[s_id]);

    }

    cs_log_separator(CS_LOG_DEFAULT);

  }

  /* Information about two-way coupling  */

  if (cs_glob_lagr_time_scheme->iilagr == CS_LAGR_TWOWAY_COUPLING) {

    if (cs_glob_lagr_time_scheme->isttio == 0) {

      cs_log_printf(CS_LOG_DEFAULT,
                    _("   Unsteady two-way coupling source terms:\n"));
      cs_log_separator(CS_LOG_DEFAULT);

    }
    else if (cs_glob_lagr_time_scheme->isttio == 1) {

      cs_log_printf(CS_LOG_DEFAULT,
                    _("   Two-way coupling source terms:\n"));
      cs_log_separator(CS_LOG_DEFAULT);

      if (cs_glob_time_step->nt_cur < cs_glob_lagr_source_terms->nstits)
        cs_log_printf(CS_LOG_DEFAULT,
                      _("Reset of the source terms (Start of steady-state at:): %10d\n"),
                      cs_glob_lagr_source_terms->nstits);

      else
        cs_log_printf(CS_LOG_DEFAULT,
                      _("Number of iterations for the steady-state source terms:%10d\n"),
                      cs_glob_lagr_source_terms->npts);

    }

    cs_real_t vmax[2] = {cs_glob_lagr_source_terms->vmax,
                         cs_glob_lagr_source_terms->tmamax};
    cs_gnum_t cpt = cs_glob_lagr_source_terms->ntxerr;

    cs_parall_max(2, CS_REAL_TYPE, vmax);
    cs_parall_counter(&cpt, 1);

    cs_log_printf(CS_LOG_DEFAULT,
                  _("Maximum particle volume fraction: %14.5e\n"), vmax[0]);
    cs_log_printf(CS_LOG_DEFAULT,
                  _("Maximum particle mass fraction:   %14.5e\n"), vmax[1]);
    cs_log_printf(CS_LOG_DEFAULT,
                  _("Number of cells with a particle volume fraction "
                    "greater than 0.8: %10llu\n"), (unsigned long long)cpt);
    cs_log_separator(CS_LOG_DEFAULT);

  }
}

/*----------------------------------------------------------------------------*/
