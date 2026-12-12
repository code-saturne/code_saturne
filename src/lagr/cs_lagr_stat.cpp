/*============================================================================
 * Methods for particle statistics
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
 * Functions dealing with particle statistics
 *============================================================================*/

#include "base/cs_defs.h"

/*----------------------------------------------------------------------------
 * Standard C library headers
 *----------------------------------------------------------------------------*/

#include <assert.h>
#include <ctype.h>
#include <stdarg.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/*----------------------------------------------------------------------------
 *  Local headers
 *----------------------------------------------------------------------------*/

#include "bft/bft_printf.h"
#include "bft/bft_error.h"

#include "base/cs_base.h"
#include "base/cs_base_accel.h"
#include "base/cs_dispatch.h"
#include "base/cs_file.h"
#include "base/cs_math.h"
#include "base/cs_mem.h"
#include "mesh/cs_mesh.h"
#include "mesh/cs_mesh_location.h"
#include "mesh/cs_mesh_quantities.h"
#include "base/cs_order.h"
#include "base/cs_parall.h"
#include "base/cs_restart_default.h"
#include "base/cs_profiling.h"
#include "base/cs_timer_stats.h"
#include "base/cs_time_step.h"

#include "base/cs_log.h"
#include "base/cs_array_reduce.h"
#include "base/cs_field.h"
#include "base/cs_field_pointer.h"

#include "lagr/cs_lagr_tracking.h"
#include "lagr/cs_lagr.h"
#include "lagr/cs_lagr_particle.h"

/*----------------------------------------------------------------------------
 *  Header for the current file
 *----------------------------------------------------------------------------*/

#include "lagr/cs_lagr_stat.h"

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*=============================================================================
 * Macro definitions
 *============================================================================*/

/*============================================================================
 * Type definitions
 *============================================================================*/

/* Moment time accumulator definition */
/*------------------------------------*/

typedef struct {

  cs_lagr_stat_group_t      group;        /* Statistics moment data type */

  int                       class_id;     /* Matching statistical class id */

  int                       restart_id;   /* Matching id in restart info */

  int                       f_id;         /* Associated field id, or -1 */

  int                       nt_start;     /* Associated starting time step;
                                             if < 0 (and f_id < 0), t_start is
                                             used directly, but nt_start is
                                             always set to a non-negative value
                                             once accumulation starts) */

  double                    t_start;      /* Associated starting time value
                                             (may be initialized to -1 if
                                             accumulation starts at nt_start,
                                             but is always set to a non-negative
                                             value once accumulation starts) */

  int                       allow_reset;  /* Allow reset based on
                                             global options */

  int                       location_id;  /* Associated mesh location id */

  cs_lagr_moment_p_data_t  *p_data_func;  /* Associated particle data value
                                             computation function (statistical
                                             weight assumed if nullptr) */
  cs_lagr_moment_e_data_t  *e_data_func;  /* Associated event data value
                                             computation function (statistical
                                             weight assumed if nullptr) */
  cs_lagr_moment_m_data_t  *m_data_func;  /* Associated mesh data value
                                             computation function, or nullptr */
  const void               *data_input;   /* pointer to optional (untyped)
                                             value or structure */
  cs_real_t                 val0;         /* Associated value if location_id
                                             is CS_MESH_LOCATION_NONE */
  cs_real_t                *val;          /* Pointer to associated values,
                                             if f_id < 0 */

} cs_lagr_moment_wa_t;

/* Moment definitions */
/*--------------------*/

typedef struct {

  cs_lagr_stat_moment_t     m_type;       /* Moment type */

  int                       restart_id;   /* Matching id in restart info */

  int                       wa_id;        /* Associated weight accumulator id */

  int                       f_id;         /* Associated field id, or -1 */

  int                       dim;          /* Associated field dimensions */
  int                       data_dim;     /* Associated data field dimensions */
  int                       location_id;  /* Associated mesh location id */


  cs_lagr_moment_p_data_t  *p_data_func;  /* Associated particle data elements
                                             computation function, or nullptr */
  cs_lagr_moment_e_data_t  *e_data_func;  /* Associated event data elements
                                             computation function, or nullptr */
  cs_lagr_moment_m_data_t  *m_data_func;  /* Associated mesh data elements
                                             computation function, or nullptr */
  const void               *data_input;   /* pointer to optional (untyped)
                                             value or structure */

  int                       l_id;         /* Associated id of lower order moment
                                             (mean for variance), or -1 */

  int                       stat_type;    /* Associated type id, or -1 */
  int                       component_id; /* Associated component id, or -1 */

  int                       class_id;     /* Class number */

  char                     *name;         /* Associated name, while f_id < 0 */

  int                       nt_cur;      /* Time step number of last update */

} cs_lagr_moment_t;

/* Mesh-based statistics definitions */
/*-----------------------------------*/

typedef struct {

  cs_lagr_stat_group_t      group;        /* Statistics moment data type */

  int                       class_id;     /* Matching statistical class id */

  int                       f_id;         /* Associated field id */

  cs_lagr_moment_m_data_t  *m_data_func;  /* Associated mesh data elements
                                             computation function, or nullptr */
  const void               *data_input;   /* pointer to optional (untyped)
                                             value or structure */

  int                       nt_start;     /* Associated starting time step;
                                             if < 0 (and f_id < 0), t_start is
                                             used directly, but nt_start is
                                             always set to a non-negative value
                                             once accumulation starts) */

  double                    t_start;      /* Associated starting time value
                                             (may be initialized to -1 if
                                             accumulation starts at nt_start,
                                             but is always set to a non-negative
                                             value once accumulation starts) */

} cs_lagr_mesh_stat_t;

/* Moment restart metadata */
/*-------------------------*/

typedef struct {

  int                     nt_prev;        /* Restart time step */
  cs_real_t               t_prev;         /* Restart time */

  int                     n_wa;           /* Number of weight accumulators */
  int                     n_moments;      /* Number of moments */

  const char            **wa_name;        /* Moment name */
  char                   *wa_name_buf;    /* Buffer for names */

  const char            **name;           /* Moment name */
  char                   *name_buf;       /* Buffer for names */

  int                    *wa_location_id; /* Weight accumulator location ids */
  int                    *wa_nt_start;    /* Weight accumulator start iters. */
  cs_real_t              *wa_t_start;     /* Weight accumulator start times */
  int                    *wa_class;       /* Weight accumulator class */

  int                    *m_type;         /* Moment types */
  int                    *class_id;       /* Moment class id */
  int                    *location_id;    /* Moment location */
  int                    *dimension;      /* Moment dimension */
  int                    *stat_type;      /* Moment pointer number */
  int                    *group;          /* Stats group */
  int                    *wa_id;          /* Associated accumulator ids */
  int                    *l_id;           /* Associated lower order ids */

} cs_lagr_moment_restart_info_t;

/* Input helper structure */

typedef struct {

  int  class_id;     /* Matching statistical class id */
  int  location_id;  /* Matching location id */

} cs_lagr_moment_input_t;

/*============================================================================
 * Local structure definitions
 *============================================================================*/

/*=============================================================================
 * Local Enumeration definitions
 *============================================================================*/

/*============================================================================
 * Static global variables
 *============================================================================*/

static  int *_base_stat_activate = nullptr;

static  bool _restart_info_checked = false;
static  cs_lagr_moment_restart_info_t *_restart_info = nullptr;

/* Global Lagragian statistics parameters */
static cs_lagr_moment_wa_t  *_lagr_moments_wa = nullptr;
static cs_lagr_moment_t     *_lagr_moments = nullptr;
static cs_lagr_mesh_stat_t  *_lagr_mesh_stats = nullptr;

static int  _n_lagr_moments_wa = 0;
static int  _n_lagr_moments_wa_max = 0;

static int  _n_lagr_moments = 0;
static int  _n_lagr_moments_max = 0;

static int  _n_lagr_mesh_stats = 0;
static int  _n_lagr_mesh_stats_max = 0;

/* Indicator per stats group */
static bool _is_active[CS_LAGR_STAT_GROUP_N_GROUPS] = {false, false};

static const cs_real_t *_p_dt = nullptr; /* Mapped cell time step */

/* Names associated with moment types */

const char  *cs_lagr_moment_type_name[] = {N_("MEAN"),
                                           N_("VARIANCE")};

static const char *_lagr_stat_names[] = {"particle_cumulative_weight",
                                         "particle_volume_fraction",
                                         "particle_events_weight",
                                         "particle_resuspension_events_weight",
                                         "particle_fouling_events_weight",
                                         "particle_mass_flux_density",
                                         "particle_resusp_mass_flux_density",
                                         "particle_fouling_mass_flux_density",
                                         "particle_impact_angle",
                                         "particle_impact_velocity",
                                         "particle_fouling_diameter",
                                         "particle_fouling_coke_fraction"};

/* lagr statistics structure and associated pointer */

static cs_lagr_stat_options_t _lagr_stat_options
  = {.isuist = 1,
     .idstnt = 0,
     .nstist = 0,
     .threshold = 1e-12};

cs_lagr_stat_options_t *cs_glob_lagr_stat_options = &_lagr_stat_options;

/* Event filters for boundary mass flow:
 * First component counted negative, second component counted positive */

static int _bdy_mass_flux_filter[2]
= {CS_EVENT_INFLOW | CS_EVENT_RESUSPENSION,
   CS_EVENT_OUTFLOW | CS_EVENT_DEPOSITION | CS_EVENT_FOULING};

static int _bdy_resusp_mass_flux_filter[2] = {0, CS_EVENT_RESUSPENSION};
static int _bdy_fouling_mass_flux_filter[2] = {0, CS_EVENT_FOULING};

/*============================================================================
 * Private functions definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Define mesh-based statistic based on particles or particle events.
 *
 * This type of statistic is reinitialized and evaluated during each time step,
 * but may be computed incrementally when based on particle events, so the
 * associated data function must uptate the statistics without reinitializing
 * them at each call.
 *
 * As this type of statistic does not need to keep state between time steps,
 * it is ignored by the Lagrangian statistics checkpoint/restart mechanism.
 *
 * If dimension > 1, the val array is interleaved
 *
 * \param[in]   name           statistics base name
 * \param[in]   class_id       particle class id, or 0 for all
 * \param[out]  class_name     base name with class id appended if > 0
 */
/*----------------------------------------------------------------------------*/

static void
_class_name(const char  *name,
            int          class_id,
            char         class_name[64])
{
  char _class_ext[13];

  _class_ext[0] = '\0';
  if (class_id > 0)
    snprintf(_class_ext, 13, "_c%d", class_id);

  size_t l0 = strlen(_class_ext);

  snprintf(class_name, 63 - l0, "%s", name);
  class_name[63-l0] = '\0';
  strcat(class_name, _class_ext);
  class_name[63] = '\0';
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Build group name for logging.
 *
 * \param[in]   group   event group to update
 * \param[out]  name    group log name
 */
/*----------------------------------------------------------------------------*/

static void
_group_name(cs_lagr_stat_group_t  group,
            char                  group_name[64])
{
  switch (group) {
  case CS_LAGR_STAT_GROUP_PARTICLE:
    strncpy(group_name, "CS_LAGR_STAT_GROUP_PARTICLE", 63);
    break;
  case CS_LAGR_STAT_GROUP_TRACKING_EVENT:
    strncpy(group_name, "CS_LAGR_STAT_TRACKING_EVENT", 63);
    break;
  default:
    snprintf(group_name, 63, "<%d>", (int)group);
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Log moment definition start time for moment or accumulator
 */
/*----------------------------------------------------------------------------*/

static void
_log_setup_start_time(int     nt_start,
                      double  t_start,
                      int     allow_reset)
{
  if (nt_start < 0)
    cs_log_printf(CS_LOG_SETUP,
                  _("    start time: %g"), t_start);
  else if (nt_start > 0)
    cs_log_printf(CS_LOG_SETUP,
                  _("    start time step: %d"), nt_start);
  else
    cs_log_printf(CS_LOG_SETUP,
                  _("    start time step: %d"),
                  cs_glob_lagr_stat_options->idstnt);

  if (allow_reset)
    cs_log_printf(CS_LOG_SETUP,
                  _(" (reset allowed)\n"));
  else
    cs_log_printf(CS_LOG_SETUP, "\n");
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Return pointer to time step values.
 *
 * \return pointer to time step values
 */
/*----------------------------------------------------------------------------*/

static const cs_real_t *
_dt_val(void)
{
  const cs_real_t *dt_val;
  const cs_field_t *f = cs_field_by_name_try("dt");

  if (_p_dt != nullptr)
    dt_val = _p_dt;
  else if (f != nullptr)
    dt_val = f->val;
  else
    dt_val = &(cs_glob_time_step->dt_ref);

  return dt_val;
}

/*----------------------------------------------------------------------------
 * Particle data function computing unit value for mesh-based data
 *
 * parameters:
 *   input       <-- pointer to optional (untyped) value or structure.
 *   events      <-- associated event set (ignored)
 *   location_id <-- associated mesh location id
 *   class_id    <-- associated particle class id (0 for all)
 *   vals        --> pointer to values (size: n_local elements*dimension)
 *----------------------------------------------------------------------------*/

static void
_unit_value_m_elts(const void                 *input,
                   const cs_lagr_event_set_t  *events,
                   int                         location_id,
                   int                         class_id,
                   cs_real_t                   vals[])
{
  CS_UNUSED(input);
  CS_UNUSED(events);
  CS_UNUSED(class_id);

  const cs_lnum_t n_elts
    = (location_id == CS_MESH_LOCATION_NONE) ?
      1 : cs_mesh_location_get_n_elts(location_id)[0];

  for (cs_lnum_t i = 0; i < n_elts; i++)
    vals[i] = 1.;
}

/*----------------------------------------------------------------------------
 * Particle data function returning volume fraction
 *
 * parameters:
 *   input       <-- pointer to optional (untyped) value or structure.
 *   events      <-- associated event set (ignored)
 *   location_id <-- associated mesh location id
 *   class_id    <-- associated particle class id (0 for all)
 *   vals        --> pointer to values (size: n_local elements*dimension)
 *----------------------------------------------------------------------------*/

static void
_vol_fraction(const void                 *input,
              const cs_lagr_event_set_t  *events,
              int                         location_id,
              int                         class_id,
              cs_real_t                   vals[])
{
  CS_UNUSED(input);
  CS_UNUSED(events);

  cs_lnum_t n_elts = cs_mesh_location_get_n_elts(location_id)[0];
  cs_lagr_particle_set_t& p_set = cs_lagr_get_particle_set_ref();

  for (cs_lnum_t i = 0; i < n_elts; i++)
    vals[i] = 0.;

  if (class_id == 0) {

    for (cs_lnum_t p_id = 0; p_id < p_set.n_particles; p_id++) {

      cs_real_t diam = p_set.diameter(p_id);

      /* Increment statistic in the ending cell when a single subiter is made
       * and the starting cell when a cell-wise-integration is considered */
      cs_lnum_t cell_id;
      if (cs_glob_lagr_time_scheme->cell_wise_integ == 0)
        cell_id = p_set.cell_id(p_id);
      else
        cell_id = p_set.cell_id_prev(p_id);

      cs_real_t p_weight = p_set.stat_weight(p_id);

      if (cell_id < 0 || cell_id >= n_elts)
        continue;

      cs_real_t vol = cs_glob_mesh_quantities->cell_vol[cell_id];
      cs_real_t dvol = (vol > 0.) ? 1. / vol : 0.;

      vals[cell_id] += diam*diam*diam * cs_math_pi / 6.0 * p_weight * dvol;
      assert(!isnan(vals[cell_id]));
    }

  }
  else {

    assert(p_set.p_am->displ[0][CS_LAGR_STAT_CLASS] > 0);

    for (cs_lnum_t p_id = 0; p_id < p_set.n_particles; p_id++) {

      int p_class = p_set.attr_lnum(p_id, CS_LAGR_STAT_CLASS);

      if (p_class == class_id) {
        cs_real_t diam = p_set.diameter(p_id);

        /* Increment statistic in the ending cell when a single subiter is made
         * and the starting cell when a cell-wie-integration is considered */
        cs_lnum_t cell_id;
        if (cs_glob_lagr_time_scheme->cell_wise_integ == 0)
          cell_id = p_set.cell_id(p_id);
        else
          cell_id = p_set.cell_id_prev(p_id);

        cs_real_t p_weight = p_set.stat_weight(p_id);

        if (cell_id < 0 || cell_id >= n_elts)
          continue;

        cs_real_t vol = cs_glob_mesh_quantities->cell_vol[cell_id];
        cs_real_t dvol = (vol > 0.) ? 1. / vol : 0.;

        vals[cell_id] += diam*diam*diam * cs_math_pi / 6.0 * p_weight * dvol;

        assert(!isnan(vals[cell_id]));
      }
    }

  }
}

/*----------------------------------------------------------------------------
 * Particle data function returning mass flux
 *
 * parameters:
 *   input       <-- pointer to optional (untyped) value or structure.
 *   events      <-- associated event set
 *   location_id <-- associated mesh location id
 *   class_id    <-- associated particle class id (0 for all)
 *   vals        --> pointer to values (size: n_local elements*dimension)
 *----------------------------------------------------------------------------*/

static void
_bdy_mass_flux_update(const void                 *input,
                      const cs_lagr_event_set_t  *events,
                      int                         location_id,
                      int                         class_id,
                      cs_real_t                   vals[])
{
  assert(location_id == CS_MESH_LOCATION_BOUNDARY_FACES);

  const int *filter = (const int *)input;
  const cs_real_t *dt_val = _dt_val();

  /* Local time step */

  if (cs_glob_time_step->is_local) {

    const cs_lnum_t *b_face_cells = cs_glob_mesh->b_face_cells;

    if (class_id == 0) {

      for (cs_lnum_t ev_id = 0; ev_id < events->n_events; ev_id++) {

        cs_lnum_t face_id = cs_lagr_events_get_lnum(events, ev_id,
                                                    CS_LAGR_E_FACE_ID);

        if (face_id > -1) {

          int flag = cs_lagr_events_get_lnum(events, ev_id,
                                             CS_LAGR_E_FLAG);

          int sign = 0;
          if (flag & filter[0])
            sign -= 1;
          if (flag & filter[1])
            sign += 1;

          if (sign == 0)
            continue;

          cs_real_t p_weight = cs_lagr_events_get_real(events, ev_id,
                                                       CS_LAGR_STAT_WEIGHT);

          cs_real_t cur_mass = cs_lagr_events_get_real(events, ev_id,
                                                       CS_LAGR_MASS);

          cs_real_t face_area = cs_glob_mesh_quantities->b_face_surf[face_id];

          cs_lnum_t c_id = b_face_cells[face_id];

          vals[face_id] += sign * (   p_weight *cur_mass
                                   / (face_area * dt_val[c_id]));

        }

      }

    }
    else {

      assert(events->e_am->displ[CS_LAGR_STAT_CLASS] > 0);

      for (cs_lnum_t ev_id = 0; ev_id < events->n_events; ev_id++) {

        int e_class = cs_lagr_events_get_lnum(events, ev_id,
                                              CS_LAGR_STAT_CLASS);

        if (e_class != class_id)
          continue;

        int flag = cs_lagr_events_get_lnum(events, ev_id,
                                           CS_LAGR_E_FLAG);

        int sign = 0;
        if (flag & filter[0])
          sign -= 1;
        if (flag & filter[1])
          sign += 1;

        if (sign == 0)
          continue;

        cs_lnum_t face_id = cs_lagr_events_get_lnum(events, ev_id,
                                                    CS_LAGR_E_FACE_ID);

        if (face_id > -1) {

          cs_real_t p_weight = cs_lagr_events_get_real(events, ev_id,
                                                       CS_LAGR_STAT_WEIGHT);

          cs_real_t cur_mass = cs_lagr_events_get_real(events, ev_id,
                                                       CS_LAGR_MASS);

          cs_real_t face_area = cs_glob_mesh_quantities->b_face_surf[face_id];

          cs_lnum_t c_id = b_face_cells[face_id];

          vals[face_id] += sign * (   p_weight *cur_mass
                                   / (face_area * dt_val[c_id]));

        }

      }

    }

  }

  /* Constant time step */

  else {

    if (class_id == 0) {

      for (cs_lnum_t ev_id = 0; ev_id < events->n_events; ev_id++) {

        cs_lnum_t face_id = cs_lagr_events_get_lnum(events, ev_id,
                                                    CS_LAGR_E_FACE_ID);

        if (face_id > -1) {

          int flag = cs_lagr_events_get_lnum(events, ev_id,
                                             CS_LAGR_E_FLAG);

          int sign = 0;
          if (flag & filter[0])
            sign -= 1;
          if (flag & filter[1])
            sign += 1;

          if (sign == 0)
            continue;

          cs_real_t p_weight = cs_lagr_events_get_real(events, ev_id,
                                                       CS_LAGR_STAT_WEIGHT);

          cs_real_t cur_mass = cs_lagr_events_get_real(events, ev_id,
                                                       CS_LAGR_MASS);

          cs_real_t face_area = cs_glob_mesh_quantities->b_face_surf[face_id];

          vals[face_id] += sign * (   p_weight *cur_mass
                                   / (face_area * dt_val[0]));

        }

      }

    }
    else {

      assert(events->e_am->displ[CS_LAGR_STAT_CLASS] > 0);

      for (cs_lnum_t ev_id = 0; ev_id < events->n_events; ev_id++) {

        int e_class = cs_lagr_events_get_lnum(events, ev_id,
                                              CS_LAGR_STAT_CLASS);

        if (e_class != class_id)
          continue;

        int flag = cs_lagr_events_get_lnum(events, ev_id,
                                           CS_LAGR_E_FLAG);

        int sign = 0;
        if (flag & filter[0])
          sign -= 1;
        if (flag & filter[1])
          sign += 1;

        if (sign == 0)
          continue;

        cs_lnum_t face_id = cs_lagr_events_get_lnum(events, ev_id,
                                                    CS_LAGR_E_FACE_ID);

        if (face_id > -1) {

          cs_real_t p_weight = cs_lagr_events_get_real(events, ev_id,
                                                       CS_LAGR_STAT_WEIGHT);

          cs_real_t cur_mass = cs_lagr_events_get_real(events, ev_id,
                                                       CS_LAGR_MASS);

          cs_real_t face_area = cs_glob_mesh_quantities->b_face_surf[face_id];

          vals[face_id] += sign * (   p_weight * cur_mass
                                   / (face_area * dt_val[0]));

        }

      }

    }

  }
}

/*----------------------------------------------------------------------------
 * Particle data function returning mass flux
 *
 * parameters:
 *   input       <-- pointer to optional (untyped) value or structure.
 *   events      <-- associated event set
 *   location_id <-- associated mesh location id
 *   class_id    <-- associated particle class id (0 for all)
 *   vals        --> pointer to values (size: n_local elements*dimension)
 *----------------------------------------------------------------------------*/

static void
_bdy_mass_flux(const void                 *input,
               const cs_lagr_event_set_t  *events,
               int                         location_id,
               int                         class_id,
               cs_real_t                   vals[])
{
  CS_UNUSED(input);
  CS_UNUSED(events);

  const char *base_name = (const char *)input;

  char _name[64];
  _class_name(base_name, class_id, _name);

  assert(location_id == CS_MESH_LOCATION_BOUNDARY_FACES);

  const cs_field_t *f = cs_field_by_name(_name);

  cs_lnum_t n_elts = cs_mesh_location_get_n_elts(f->location_id)[0];

  for (cs_lnum_t i = 0; i < n_elts; i++)
    vals[i] = f->val[i];
}

/*----------------------------------------------------------------------------
 * Compute the impact angle for Lagrangian statistics.
 *
 * The angle is set to 0 for for inflow or outflow
 * (as this is not a "real" particle-boundary interaction).
 *
 * parameters:
 *   input     <-- pointer to optional (untyped) value or structure.
 *   events    <-- pointer to events
 *   event_id  <-- event id range (first to past-last)
 *   vals      --> pointer to values
 *----------------------------------------------------------------------------*/

static void
_boundary_impact_angle(const void                 *input,
                       const cs_lagr_event_set_t  *events,
                       cs_lnum_t                   id_range[2],
                       cs_real_t                   vals[])
{
  CS_UNUSED(input);

  const cs_real_t m_epsilon = 1e-30;

  cs_lnum_t i, ev_id;

  const cs_nreal_3_t *b_face_u_normal
    = cs_glob_mesh_quantities->b_face_u_normal;

  for (i = 0, ev_id = id_range[0]; ev_id < id_range[1]; i++, ev_id++) {

    double imp_angle = 0;

    cs_lnum_t face_id = cs_lagr_events_get_lnum(events,
                                                ev_id,
                                                CS_LAGR_E_FACE_ID);

    int flag = cs_lagr_events_get_lnum(events, ev_id, CS_LAGR_E_FLAG);

    /* cancel for inflow or outflow (no "real" particle interaction) */
    if (flag & (CS_EVENT_INFLOW | CS_EVENT_OUTFLOW))
      face_id = - 1;

    if (face_id >= 0) {
      const cs_nreal_t *face_u_normal = b_face_u_normal[face_id];
      const cs_real_t  *part_vel =
        cs_lagr_events_attr_get_const_ptr<cs_real_t>(events, ev_id,
                                                     CS_LAGR_VELOCITY);
      cs_real_t vel_norm = cs_math_3_norm(part_vel);

      if (vel_norm > m_epsilon)
        imp_angle = acos(cs_math_3_dot_product(part_vel, face_u_normal)
                         / (vel_norm));
      else
        imp_angle = 0;
    }

    vals[i] = imp_angle;
  }
}

/*----------------------------------------------------------------------------
 * Compute the impact velocity for Lagrangian statistics.
 *
 * The velocity is set to 0 for for inflow or outflow
 * (as this is not a "real" particle-boundary interaction).
 *
 * parameters:
 *   input     <-- pointer to optional (untyped) value or structure.
 *   events    <-- pointer to events
 *   event_id  <-- event id range (first to past-last)
 *   vals      --> pointer to values
 *----------------------------------------------------------------------------*/

static void
_boundary_impact_velocity(const void                 *input,
                          const cs_lagr_event_set_t  *events,
                          cs_lnum_t                   id_range[2],
                          cs_real_t                   vals[])
{
  CS_UNUSED(input);

  cs_lnum_t i, ev_id;

  for (i = 0, ev_id = id_range[0]; ev_id < id_range[1]; i++, ev_id++) {

    double vel_norm = 0;

    cs_lnum_t face_id = cs_lagr_events_get_lnum(events,
                                                ev_id,
                                                CS_LAGR_E_FACE_ID);

    int flag = cs_lagr_events_get_lnum(events, ev_id, CS_LAGR_E_FLAG);

    /* cancel for inflow or outflow (no "real" particle interaction) */
    if (flag & (CS_EVENT_INFLOW | CS_EVENT_OUTFLOW))
      face_id = - 1;

    if (face_id >= 0) {
      const cs_real_t  *part_vel =
        cs_lagr_events_attr_get_const_ptr<cs_real_t>(events, ev_id,
                                                     CS_LAGR_VELOCITY);
      vel_norm = cs_math_3_norm(part_vel);
    }

    vals[i] = vel_norm;
  }
}

/*----------------------------------------------------------------------------
 * Compute resuspension event data weight values for Lagrangian statistics.
 *
 * parameters:
 *   input     <-- pointer to optional (untyped) value or structure.
 *   events    <-- pointer to events
 *   event_id  <-- event id range (first to past-last)
 *   vals      --> pointer to values
 *----------------------------------------------------------------------------*/

static void
_boundary_resuspension_weight(const void                 *input,
                              const cs_lagr_event_set_t  *events,
                              cs_lnum_t                   id_range[2],
                              cs_real_t                   vals[])
{
  CS_UNUSED(input);

  cs_lnum_t i, ev_id;

  for (i = 0, ev_id = id_range[0]; ev_id < id_range[1]; i++, ev_id++) {

    int flag = cs_lagr_events_get_lnum(events, ev_id, CS_LAGR_E_FLAG);

    double p_weight = 0;

    if (flag & CS_EVENT_RESUSPENSION)
      p_weight = cs_lagr_events_get_real(events,
                                         ev_id,
                                         CS_LAGR_STAT_WEIGHT);

    vals[i] = p_weight;
  }
}

/*----------------------------------------------------------------------------
 * Compute fouling event data weight values for Lagrangian statistics.
 *
 * parameters:
 *   input     <-- pointer to optional (untyped) value or structure.
 *   events    <-- pointer to events
 *   event_id  <-- event id range (first to past-last)
 *   vals      --> pointer to values
 *----------------------------------------------------------------------------*/

static void
_boundary_fouling_weight(const void                 *input,
                         const cs_lagr_event_set_t  *events,
                         cs_lnum_t                   id_range[2],
                         cs_real_t                   vals[])
{
  CS_UNUSED(input);

  cs_lnum_t i, ev_id;

  for (i = 0, ev_id = id_range[0]; ev_id < id_range[1]; i++, ev_id++) {

    int flag = cs_lagr_events_get_lnum(events, ev_id, CS_LAGR_E_FLAG);

    double p_weight = 0;

    if (flag & CS_EVENT_FOULING)
      p_weight = cs_lagr_events_get_real(events,
                                         ev_id,
                                         CS_LAGR_STAT_WEIGHT);

    vals[i] = p_weight;
  }
}

/*----------------------------------------------------------------------------
 * Compute fouling event diameter for Lagrangian statistics.
 *
 * parameters:
 *   input     <-- pointer to optional (untyped) value or structure.
 *   events    <-- pointer to events
 *   event_id  <-- event id range (first to past-last)
 *   vals      --> pointer to values
 *----------------------------------------------------------------------------*/

static void
_boundary_fouling_diameter(const void                 *input,
                           const cs_lagr_event_set_t  *events,
                           cs_lnum_t                   id_range[2],
                           cs_real_t                   vals[])
{
  CS_UNUSED(input);

  cs_lnum_t i, ev_id;

  for (i = 0, ev_id = id_range[0]; ev_id < id_range[1]; i++, ev_id++) {

    int flag = cs_lagr_events_get_lnum(events, ev_id, CS_LAGR_E_FLAG);

    if (flag & CS_EVENT_FOULING)
      vals[i] = cs_lagr_events_get_real(events,
                                        ev_id,
                                        CS_LAGR_SHRINKING_DIAMETER);
    else
      vals[i] = 0;
  }
}

/*----------------------------------------------------------------------------
 * Compute fouling event coke fraction for Lagrangian statistics.
 *
 * parameters:
 *   input     <-- pointer to optional (untyped) value or structure.
 *   events    <-- pointer to events
 *   event_id  <-- event id range (first to past-last)
 *   vals      --> pointer to values
 *----------------------------------------------------------------------------*/

static void
_boundary_fouling_coke_fraction(const void                 *input,
                                const cs_lagr_event_set_t  *events,
                                cs_lnum_t                   id_range[2],
                                cs_real_t                   vals[])
{
  CS_UNUSED(input);

  cs_lnum_t i, ev_id;

  for (i = 0, ev_id = id_range[0]; ev_id < id_range[1]; i++, ev_id++) {

    int flag = cs_lagr_events_get_lnum(events, ev_id, CS_LAGR_E_FLAG);

    double ck_f = 0;

    if (flag & CS_EVENT_FOULING) {

      const cs_lnum_t n_layers = events->e_am->count[CS_LAGR_COAL_MASS];

      const cs_real_t *p_coal_mass
        = cs_lagr_events_attr_get_const_ptr<cs_real_t>(events, ev_id,
                                                       CS_LAGR_COAL_MASS);
      const cs_real_t *p_coke_mass
        = cs_lagr_events_attr_get_const_ptr<cs_real_t>(events, ev_id,
                                                       CS_LAGR_COKE_MASS);

      cs_real_t p_mass = cs_lagr_events_get_real(events,
                                                 ev_id,
                                                 CS_LAGR_MASS);

      if (p_mass > 1e-30) {
        for (int k = 0; k < n_layers; k++)
          ck_f += p_coal_mass[k] * p_coke_mass[k];

        ck_f /= p_mass;
      }
    }

    vals[i] = ck_f;
  }
}

/*---------------------------------------------------------------------------*/
/*!
 * \brief Check statistics type is in possible range
 *
 * \param[in]   type          moment type
 */
/*---------------------------------------------------------------------------*/

static void
_check_moment_type(int  type)
{
  if (type < CS_LAGR_MOMENT_MEAN || type > CS_LAGR_MOMENT_VARIANCE)
    bft_error(__FILE__, __LINE__,0,
              _("Out-of range statistics type: %d"),
              (int)type);
}

/*---------------------------------------------------------------------------*/
/*!
 * \brief Return number of possible statistics types.
 *
 * \return number of possible statistics types
 */
/*---------------------------------------------------------------------------*/

inline static int
_n_stat_types(void)
{
  return (int)CS_LAGR_STAT_ATTR + (int)CS_LAGR_N_ATTRIBUTES;
}

/*---------------------------------------------------------------------------*/
/*!
 * \brief Create statistical weight
 *
 * \param[in]   stat_group  statistics group (particle or event)
 * \param[in]   class_id    statistical class id, or 0
 * \param[out]  name        resulting name
 */
/*---------------------------------------------------------------------------*/

static void
_statistical_weight_name(cs_lagr_stat_group_t  stat_group,
                         int                   class_id,
                         char                  name[64])
{
  char _class_name[13];

  _class_name[0] = '\0';

  if (class_id > 0)
    snprintf(_class_name, 13, "_c%d", class_id);

  size_t l0 =  strlen(_class_name);

  switch(stat_group) {
    case CS_LAGR_STAT_GROUP_PARTICLE:
      snprintf(name,
               63 - l0,
               "%s", _lagr_stat_names[CS_LAGR_STAT_CUMULATIVE_WEIGHT]);
      break;
  case CS_LAGR_STAT_GROUP_TRACKING_EVENT:
      snprintf(name,
               63 - l0,
               "%s", _lagr_stat_names[CS_LAGR_STAT_E_CUMULATIVE_WEIGHT]);
      break;
    default:
    assert(0);
  }

  name[63] = '\0';
  strcat(name, _class_name);
  name[63] = '\0';
}

/*---------------------------------------------------------------------------*/
/*!
 * \brief Create moment name for a moment associated with a particle
 *        or event attribute.
 *
 * \param[in]   attr_id       particle statistics type
 * \param[in]   component_id  component id, or -1
 * \param[in]   class_id      statistical class id, or 0
 * \param[in]   moment_type   moment type
 * \param[out]  name          resulting name
 */
/*---------------------------------------------------------------------------*/

static void
_attr_moment_name(int                    attr_id,
                  int                    component_id,
                  int                    class_id,
                  cs_lagr_stat_moment_t  moment_type,
                  char                   name[64])
{
  _check_moment_type(moment_type);

  char _class_name[13];
  char _comp_name[13];
  /* Warning : we can only work with at most 9 continuous carrier phases with this method */
  char _iphas_name[1];
  if (attr_id == CS_LAGR_VELOCITY_SEEN
    || attr_id == CS_LAGR_PRED_VELOCITY_SEEN
    || attr_id == CS_LAGR_VELOCITY_SEEN_VELOCITY_COV) {
    _iphas_name[0] = name[0];
  }

  const char *type_name[2] = {"mean", "var"};

  _comp_name[0] = '\0';
  _class_name[0] = '\0';

  if (component_id > -1)
    snprintf(_comp_name, 13, "_l%d", component_id);

  if (class_id > 0)
    snprintf(_class_name, 13, "_c%d", class_id);

  size_t l0 =   strlen(_comp_name) + strlen(_class_name)
              + strlen(type_name[moment_type]);

  if (attr_id == CS_LAGR_VELOCITY_SEEN_VELOCITY_COV) {
    snprintf(name,
             63 - l0,
             "%s_particle_%s",
             type_name[moment_type],
             "cov_velocity_seen_velocity");
  } else {
    snprintf(name,
             63 - l0,
             "%s_particle_%s",
             type_name[moment_type],
             cs_lagr_event_get_attr_name((cs_lagr_event_attribute_t )attr_id));
  }

  name[63] = '\0';
  if (   attr_id == CS_LAGR_VELOCITY_SEEN
      || attr_id == CS_LAGR_PRED_VELOCITY_SEEN
      || attr_id == CS_LAGR_VELOCITY_SEEN_VELOCITY_COV) {
    strcat(name, _iphas_name);
  }
  strcat(name, _comp_name);
  strcat(name, _class_name);
  name[63] = '\0';
}

/*---------------------------------------------------------------------------*/
/*!
 * \brief Create moment name
 *
 * \param[in]   base_name     moment base name
 * \param[in]   component_id  component id, or -1
 * \param[in]   class_id      statistical class id, or 0
 * \param[in]   moment_type   moment type
 * \param[out]  name          resulting name
 */
/*---------------------------------------------------------------------------*/

static void
_moment_name(const char            *base_name,
             int                    component_id,
             int                    class_id,
             cs_lagr_stat_moment_t  moment_type,
             char                   name[64])
{
  _check_moment_type(moment_type);

  char _class_name[13];
  char _comp_name[13];

  const char *type_name[2] = {"mean", "var"};

  _comp_name[0] = '\0';
  _class_name[0] = '\0';

  if (component_id > -1)
    snprintf(_comp_name, 13, "_l%d", component_id);

  if (class_id > 0)
    snprintf(_class_name, 13, "_c%d", class_id);

  size_t l0 =   strlen(_comp_name) + strlen(_class_name)
              + strlen(type_name[moment_type]);

  snprintf(name,
           63 - l0,
           "%s_%s",
           type_name[moment_type],
           base_name);
  name[63] = '\0';

  strcat(name, _comp_name);
  strcat(name, _class_name);
  name[63] = '\0';
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Return pointer to weight accumulator values.
 *
 * \param[in]   mwa  pointer to weight accumulator structure
 *
 * \return pointer to weight accumulator values
 */
/*----------------------------------------------------------------------------*/

static cs_real_t *
_mwa_val(cs_lagr_moment_wa_t  *mwa)
{
  assert(mwa != nullptr);

  cs_real_t *val = mwa->val;

  if (mwa->f_id >= 0)
    val = cs_field_by_id(mwa->f_id)->val;
  else if (mwa->location_id == CS_MESH_LOCATION_NONE)
    val = &(mwa->val0);

  return val;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Return pointer to weight accumulator values.
 *
 * \param[in]   mwa  pointer to weight accumulator structure
 *
 * \return pointer to weight accumulator values
 */
/*----------------------------------------------------------------------------*/

static const cs_real_t *
_mwa_const_val(const cs_lagr_moment_wa_t  *mwa)
{
  assert(mwa != nullptr);

  const cs_real_t *val = mwa->val;

  if (mwa->f_id >= 0)
    val = cs_field_by_id(mwa->f_id)->val;
  else if (mwa->location_id == CS_MESH_LOCATION_NONE)
    val = &(mwa->val0);

  return val;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Return number of elements associated with a weight accumulator.
 *
 * \return  number of elements associated with a weight accumulator.
 */
/*----------------------------------------------------------------------------*/

static cs_lnum_t
_n_w_elts(const cs_lagr_moment_wa_t  *mwa)
{
  cs_lnum_t n_w_elts = 1;

  if (mwa->location_id != CS_MESH_LOCATION_NONE)
    n_w_elts = cs_mesh_location_get_n_elts(mwa->location_id)[0];

  return n_w_elts;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Initialize weight accumulator if required and reset to 0
 *
 * \param[in, out]  mwa  moment weight accumulator
 */
/*----------------------------------------------------------------------------*/

static void
_ensure_init_wa(cs_lagr_moment_wa_t  *mwa)
{
  if (   mwa->location_id != CS_MESH_LOCATION_NONE
      && mwa->val == nullptr
      && mwa->f_id < 0) {

    cs_lnum_t n_w_elts = cs_mesh_location_get_n_elts(mwa->location_id)[0];
    CS_MALLOC(mwa->val, n_w_elts, cs_real_t);
    for (cs_lnum_t i = 0; i < n_w_elts; i++)
      mwa->val[i] = 0.;

  }

  else if (cs_glob_lagr_time_scheme->isttio == 0) {

    cs_lnum_t n_w_elts = _n_w_elts(mwa);
    cs_real_t *val = _mwa_val(mwa);
    for (cs_lnum_t i = 0; i < n_w_elts; i++)
      val[i] = 0.;

  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Initialize moment value if required
 *
 * \param[in, out]  mt  moment
 */
/*----------------------------------------------------------------------------*/

static void
_ensure_init_moment(cs_lagr_moment_t  *mt)
{
  assert(mt->f_id > 0);

  cs_field_t *f = cs_field_by_id(mt->f_id);

  if (f->vals[0] == nullptr)
    cs_field_allocate_values(f);

  else if (cs_glob_lagr_time_scheme->isttio == 0)
    cs_field_set_values(f, 0.);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Update particle-based mesh statistics.
 *
 * \param[in]  ts  time step structure
 */
/*----------------------------------------------------------------------------*/

static void
_cs_lagr_stat_update_mesh_stats(const cs_time_step_t  *ts)
{
  for (int ms_id = 0; ms_id < _n_lagr_mesh_stats; ms_id++) {

    cs_lagr_mesh_stat_t *ms = _lagr_mesh_stats + ms_id;

    /* Check if statistic matches group and is active */

    if (ms->group != CS_LAGR_STAT_GROUP_PARTICLE || ms->nt_start > ts->nt_cur)
      continue;

    cs_field_t *f = cs_field_by_id(ms->f_id);
    cs_real_t *restrict val = f->val;

    ms->m_data_func(ms->data_input, nullptr, f->location_id, ms->class_id, val);
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Initialize statistics value if required
 *
 * \param[in, out]  ms  mesh-based statistics
 */
/*----------------------------------------------------------------------------*/

static void
_prepare_mesh_stat(cs_lagr_mesh_stat_t  *ms)
{
  assert(ms->f_id > 0);

  const cs_time_step_t  *ts = cs_glob_time_step;

  /* No need to track t_start for mesh-based statistics except
     to update nt_start since these are not used directly for
     time averaging */

  if (   ms->nt_start == 0
      && cs_glob_lagr_stat_options->idstnt <= ts->nt_cur) {
    ms->nt_start = ts->nt_cur;
    ms->t_start = ts->t_cur;
  }
  else if (ms->nt_start < 0 && ms->t_start <= ts->t_cur)
    ms->nt_start = ts->nt_cur;

  if (ms->nt_start <= ts->nt_cur) {
    cs_field_t *f = cs_field_by_id(ms->f_id);

    if (f->vals[0] == nullptr) {
      cs_field_allocate_values(f);
      cs_field_set_values(f, 0.);
    }
    else if (ms->group > CS_LAGR_STAT_GROUP_PARTICLE)
      cs_field_set_values(f, 0.);

    if (ms->group < CS_LAGR_STAT_GROUP_N_GROUPS)
      _is_active[ms->group] = true;
  }

  /* In case of restart, we may need to recompute the mesh statistics,
     as they are not saved in the restart file */

  if (ts->nt_cur <= ts->nt_prev + 1)
    _cs_lagr_stat_update_mesh_stats(ts);
}

/*----------------------------------------------------------------------------
 * Abort in case expected restart read failed.
 *
 * parameters:
 *   retcode <-- previous return code for restart read operation
 *----------------------------------------------------------------------------*/

static void
_assert_restart_success(int retcode)
{
  if (retcode != CS_RESTART_SUCCESS)
    bft_error(__FILE__, __LINE__, 0,
              _("Error reading expected section in restart file."));
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Check if a moment can use previous data.
 *
 * Depending on the restart mode, restart time and time step may also
 * be updated.
 *
 * \param[in]  name             moment name
 * \param[in]  ts               time step status
 * \param[in]  ri               restart info
 * \param[in]  location_id      id of associated mesh location
 * \param[in]  wa_location_id   associated weight accumulator mesh location id
 * \param[in]  dim              dimension associated with moment
 * \param[in]  moment_type      moment type
 * \param[in]  stat_type        predefined statistics type, or -1
 * \param[in]  stat_group       statistics group (particle or event)
 * \param[in]  class_id         particle class id, or 0 for all
 * \param[in]  nt_start         starting time step
 * \param[in]  t_start          starting time
 * \param[in]  restart_mode     behavior in case of restart (reset,
 *                              automatic, or strict)
 *
 * \return id of new moment in case of success, -1 in case of error.
 */
/*----------------------------------------------------------------------------*/

static int
_check_restart(const char                     *name,
               const cs_time_step_t           *ts,
               cs_lagr_moment_restart_info_t  *ri,
               int                             location_id,
               int                             wa_location_id,
               int                             dim,
               int                             moment_type,
               int                             stat_type,
               cs_lagr_stat_group_t            stat_group,
               int                             class_id,
               int                            *nt_start,
               double                         *t_start,
               cs_lagr_stat_restart_t          restart_mode)
{
  int i;
  int prev_id = -1;
  int prev_wa_id = -1;

  if (   (*nt_start > -1 && *nt_start > ri->nt_prev)
      || (*t_start >= 0  && *t_start > ri->t_prev))
    return prev_id;

  /* Adjust accumulator info if moment should be restarted */

  if (restart_mode == CS_LAGR_MOMENT_RESTART_RESET) {
    *nt_start = ri->nt_prev;
    *t_start = ri->t_prev;
  }

  /* If we reach here, restart info is required */

  /* Find matching restart data if required, and adjust accumulator
     info if moment should be restarted, or if available data does
     not match and we do not require exact mode. */

  char _r_name[64];
  strncpy(_r_name, name, 63);
  _r_name[63] = '\0';

  for (i = 0; i < ri->n_moments; i++) {

    if (strcmp(ri->name[i], _r_name) == 0) {

      bool matching_restart = true;
      prev_id = i;
      prev_wa_id = ri->wa_id[i];

      if (   ri->wa_location_id[prev_wa_id] != wa_location_id
          || ri->group[i] != (int)stat_group
          || ri->m_type[i] != (int)moment_type
          || ri->location_id[i] != location_id
          || ri->stat_type[i]  != stat_type
          || ri->class_id[i] != class_id
          || ri->dimension[i] != dim)
        matching_restart = false;

      if (   restart_mode == CS_LAGR_MOMENT_RESTART_EXACT
          && (   ri->wa_nt_start[prev_wa_id] != *nt_start
              || (   !ts->is_local
                  && fabs(ri->wa_t_start[prev_wa_id] - *t_start) > 1.e-18)))
        matching_restart = false;

      if (matching_restart == false) {

        bft_printf(_("\nRestart data for particle statistics \"%s\"\n"
                     " (previously \"%s\") does not match.\n"
                     "  previous values:\n"
                     "    weight accumulator location_id: %d\n"
                     "    moment_type:                    %d\n"
                     "    location_id:                    %d\n"
                     "    dimension:                      %d\n"
                     "    start time step:                %d\n"
                     "    start time:                     %12.5e\n"),
                   name, _r_name, ri->wa_location_id[prev_wa_id],
                   ri->m_type[i], ri->location_id[i], ri->dimension[i],
                   ri->wa_nt_start[prev_wa_id],
                   ri->wa_t_start[prev_wa_id]);

        if (restart_mode == CS_LAGR_MOMENT_RESTART_AUTO) {

          bft_printf
            (_("\nWarning: computation of time moment \"%s\""
               " will be reset,\n"
               "         as restart data for \"%s\" does not match.\n"),
             name, _r_name);
          *nt_start = ri->nt_prev + 1;
          *t_start = ri->t_prev;

        }
        else if (restart_mode == CS_LAGR_MOMENT_RESTART_EXACT)

          bft_error(__FILE__, __LINE__, 0,
                    _("Restart data for time moment \"%s\"\n"
                      " (previously \"%s\") does not match."),
                    name, _r_name);

      }

      if (matching_restart == false)
        prev_id = -1;
      else {
        *nt_start = ri->wa_nt_start[prev_wa_id];
        *t_start = ri->wa_t_start[prev_wa_id];
      }

      break;
    }

  }

  if (i >= ri->n_moments) {
    if (restart_mode == CS_LAGR_MOMENT_RESTART_AUTO) {
      bft_printf
        (_("\nWarning: computation of time moment \"%s\""
           "will be reset,\n"
           "           as restart data for \"%s\" is not available.\n"),
         name, _r_name);
      prev_id = -1;
      *nt_start = ri->nt_prev + 1;
      *t_start = ri->t_prev;
    }
    else if (restart_mode == CS_LAGR_MOMENT_RESTART_EXACT)
      bft_error(__FILE__, __LINE__, 0,
                _("Restart data for time moment \"%s\"\n"
                  " (previously \"%s\") not available."),
                name, _r_name);

  }

  /* Also check for presence of sub-moment restart info in case of
     higer order restart */

  if (prev_id > -1 && moment_type == CS_LAGR_MOMENT_VARIANCE) {

      cs_lagr_stat_moment_t s_m_type = CS_LAGR_MOMENT_MEAN;
      int l_dim = (dim == 6) ? 3 : dim;

      int l_id = ri->l_id[prev_id];

      if (   ri->wa_id[l_id] != prev_wa_id
          || ri->m_type[l_id] != (int)s_m_type
          || ri->location_id[l_id] != location_id
          || ri->dimension[l_id] != l_dim)
        bft_error(__FILE__, __LINE__, 0,
                  _("Restart data for time moment \"%s\"\n"
                    " (previously \"%s\") seems inconsistent:\n"
                    "   lower order moment of moment_type %s was \"%s\",\n"
                    "   but has non-matching attributes:\n"
                    "    weight accumulator id: %d (expected %d)\n"
                    "    moment_type:           %d\n"
                    "    location_id:           %d\n"
                    "    dimension:             %d\n"),
                  name, _r_name, cs_lagr_moment_type_name[s_m_type],
                  ri->name[l_id], ri->wa_id[l_id], prev_wa_id,
                  ri->m_type[l_id], ri->location_id[l_id], ri->dimension[l_id]);

  }

  /* Return previous moment id */

  return prev_id;
}

/*----------------------------------------------------------------------------
 * Read restart metadata.
 *
 * parameters:
 *   r <-- pointer to restart file
 *----------------------------------------------------------------------------*/

static void
_restart_info_read_auxiliary(cs_restart_t  *r)
{
  int sizes[3];
  int retcode;

  const cs_time_step_t  *ts = cs_glob_time_step;
  int itysup;

  /* Step 1: check version */
  {
    itysup = 0;

    int ivers;

    retcode = cs_restart_read_section
                (r, "version_fichier_suite_Lagrangien_statistiques",
                 itysup, 1, CS_TYPE_int, &ivers);
  }

  /* Now read main metadata */

  CS_MALLOC(_restart_info, 1, cs_lagr_moment_restart_info_t);

  cs_lagr_moment_restart_info_t  *ri = _restart_info;

  retcode = cs_restart_read_section(r,
                                    "lagr_stats:sizes",
                                    CS_MESH_LOCATION_NONE,
                                    3,
                                    CS_TYPE_int,
                                    sizes);
  ri->nt_prev = ts->nt_prev;
  ri->t_prev = ts->t_prev;

  if (retcode >= 0) {
    ri->n_wa = sizes[0];
    ri->n_moments = sizes[1];
  }
  else {
    CS_FREE(_restart_info);
    return;
  }

  CS_MALLOC(ri->name, ri->n_moments, const char*);
  CS_MALLOC(ri->name_buf, sizes[2] + 1, char);

  retcode = cs_restart_read_section(r,
                                    "lagr_stats:names",
                                    CS_MESH_LOCATION_NONE,
                                    sizes[2],
                                    CS_TYPE_char,
                                    ri->name_buf);
  _assert_restart_success(retcode);

  ri->name[0] = ri->name_buf;
  for (int i = 0, j = 1; j < ri->n_moments; i++) {
    if (ri->name_buf[i] == '\0') {
      ri->name[j] = ri->name_buf + i + 1;
      j++;
    }
  }

  CS_MALLOC(ri->wa_location_id, ri->n_wa, int);
  CS_MALLOC(ri->wa_nt_start, ri->n_wa, int);
  CS_MALLOC(ri->wa_t_start, ri->n_wa, cs_real_t);

  cs_restart_read_section(r,
                          "lagr_stats:wa:location_id",
                          CS_MESH_LOCATION_NONE,
                          ri->n_wa,
                          CS_TYPE_int,
                          ri->wa_location_id);
  _assert_restart_success(retcode);

  cs_restart_read_section(r,
                          "lagr_stats:wa:nt_start",
                          CS_MESH_LOCATION_NONE,
                          ri->n_wa,
                          CS_TYPE_int,
                          ri->wa_nt_start);
  _assert_restart_success(retcode);

  cs_restart_read_section(r,
                          "lagr_stats:wa:t_start",
                          CS_MESH_LOCATION_NONE,
                          ri->n_wa,
                          CS_TYPE_cs_real_t,
                          ri->wa_t_start);
  _assert_restart_success(retcode);

  /* Information on moments proper */

  CS_MALLOC(ri->m_type, ri->n_moments, int);
  CS_MALLOC(ri->class_id, ri->n_moments, int);
  CS_MALLOC(ri->location_id, ri->n_moments, int);
  CS_MALLOC(ri->dimension, ri->n_moments, int);
  CS_MALLOC(ri->wa_id, ri->n_moments, int);
  CS_MALLOC(ri->l_id, ri->n_moments, int);
  CS_MALLOC(ri->stat_type, ri->n_moments, int);
  CS_MALLOC(ri->group, ri->n_moments, int);

  retcode = cs_restart_read_section(r,
                                    "lagr_stats:group",
                                    CS_MESH_LOCATION_NONE,
                                    ri->n_moments,
                                    CS_TYPE_int,
                                    ri->group);
  if (retcode != CS_RESTART_SUCCESS) {
    for (int i = 0; i < ri->n_moments; i++)
      ri->group[i] = CS_LAGR_STAT_GROUP_PARTICLE;
  }

  retcode = cs_restart_read_section(r,
                                    "lagr_stats:type",
                                    CS_MESH_LOCATION_NONE,
                                    ri->n_moments,
                                    CS_TYPE_int,
                                    ri->m_type);
  _assert_restart_success(retcode);

  retcode = cs_restart_read_section(r,
                                    "lagr_stats:class_id",
                                    CS_MESH_LOCATION_NONE,
                                    ri->n_moments,
                                    CS_TYPE_int,
                                    ri->class_id);
  _assert_restart_success(retcode);

  retcode = cs_restart_read_section(r,
                                    "lagr_stats:location_id",
                                    CS_MESH_LOCATION_NONE,
                                    ri->n_moments,
                                    CS_TYPE_int,
                                    ri->location_id);
  _assert_restart_success(retcode);

  retcode = cs_restart_read_section(r,
                                    "lagr_stats:dimension",
                                    CS_MESH_LOCATION_NONE,
                                    ri->n_moments,
                                    CS_TYPE_int,
                                    ri->dimension);
  _assert_restart_success(retcode);

  retcode = cs_restart_read_section(r,
                                    "lagr_stats:wa_id",
                                    CS_MESH_LOCATION_NONE,
                                    ri->n_moments,
                                    CS_TYPE_int,
                                    ri->wa_id);
  _assert_restart_success(retcode);

  retcode = cs_restart_read_section(r,
                                    "lagr_stats:lower_order_id",
                                    CS_MESH_LOCATION_NONE,
                                    ri->n_moments,
                                    CS_TYPE_int,
                                    ri->l_id);
  _assert_restart_success(retcode);

  retcode = cs_restart_read_section(r,
                                    "lagr_stats:stat_type",
                                    CS_MESH_LOCATION_NONE,
                                    ri->n_moments,
                                    CS_TYPE_int,
                                    ri->stat_type);
  _assert_restart_success(retcode);
}

/*----------------------------------------------------------------------------
 * Read restart metadata.
 *----------------------------------------------------------------------------*/

static void
_restart_info_read(void)
{
  const cs_time_step_t  *ts = cs_glob_time_step;

  if ((!cs_file_isreg("restart/lagrangian_stats") &&
       !cs_file_isreg("restart/lagrangian_stats.csc"))
      || cs_glob_lagr_stat_options->isuist < 1) {
    _restart_info_checked = true;
    return;
  }

  cs_restart_t *r = nullptr;

  /* Read previous time step if not already done */

  if (ts->nt_prev < 1) {
    r = cs_restart_create("main.csc", "restart", CS_RESTART_MODE_READ);
    cs_restart_read_time_step_info(r);
    cs_restart_destroy(&r);
  }

  /* Now read lagr-moment specific data */

  r = cs_restart_create("lagrangian_stats.csc", nullptr, CS_RESTART_MODE_READ);

  _restart_info_read_auxiliary(r);

  cs_restart_destroy(&r);

  /* Now change checked status */

  _restart_info_checked = true;
}

/*----------------------------------------------------------------------------
 * Free restart metadata.
 *----------------------------------------------------------------------------*/

static void
_restart_info_free(void)
{
  cs_lagr_moment_restart_info_t  *ri = _restart_info;

  if (ri != nullptr) {

    CS_FREE(ri->l_id);
    CS_FREE(ri->wa_id);
    CS_FREE(ri->group);
    CS_FREE(ri->stat_type);
    CS_FREE(ri->dimension);
    CS_FREE(ri->location_id);
    CS_FREE(ri->m_type);
    CS_FREE(ri->class_id);

    CS_FREE(ri->wa_t_start);
    CS_FREE(ri->wa_nt_start);
    CS_FREE(ri->wa_location_id);

    CS_FREE(ri->name_buf);
    CS_FREE(ri->name);

    CS_FREE(ri);

    _restart_info = ri;
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Read restart moment data
 */
/*----------------------------------------------------------------------------*/

static void
_cs_lagr_moment_restart_read(void)
{
  int retcode;

  /* Initialize */

  static cs_restart_t  *cs_lag_stat_restart = nullptr;

  char const *ficsui = "lagrangian_stats.csc";
  cs_lag_stat_restart = cs_restart_create(ficsui, nullptr, CS_RESTART_MODE_READ);
  if (cs_lag_stat_restart == nullptr)
    bft_error(__FILE__, __LINE__, 0,
              _("Error opening Lagrangian statistics restart file.\n"
                "Verify the existence and the name of the restart file: %s\n"),
              ficsui);

  if (_restart_info == nullptr)
    _restart_info_read_auxiliary(cs_lag_stat_restart);

  if (_restart_info == nullptr) {
    cs_restart_destroy(&cs_lag_stat_restart);
    return;
  }

  cs_lagr_moment_restart_info_t  *ri = _restart_info;

  /* Read information proper */

  for (int i = 0; i < _n_lagr_moments_wa; i++) {
    cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + i;
    if (mwa->restart_id > -1 && mwa->location_id > CS_MESH_LOCATION_NONE) {
      char s[64];
      snprintf(s, 64, "lagr_stats:wa:%02d:val", mwa->restart_id);
      _ensure_init_wa(mwa);
      retcode = cs_restart_read_section(cs_lag_stat_restart,
                                        s,
                                        mwa->location_id,
                                        1,
                                        CS_TYPE_cs_real_t,
                                        _mwa_val(mwa));
      _assert_restart_success(retcode);
    }
  }

  for (int i = 0; i < _n_lagr_moments; i++) {
    cs_lagr_moment_t *mt = _lagr_moments + i;
    if (mt->restart_id > -1) {
      _ensure_init_moment(mt);
      cs_field_t *f = cs_field_by_id(mt->f_id);
      retcode = cs_restart_read_section(cs_lag_stat_restart,
                                        ri->name[mt->restart_id],
                                        f->location_id,
                                        f->dim,
                                        CS_TYPE_cs_real_t,
                                        f->val);
      _assert_restart_success(retcode);
    }
  }

  _restart_info_checked = true;

  cs_restart_destroy(&cs_lag_stat_restart);
}

/*----------------------------------------------------------------------------
 * Initialize particle attribute mapping to statistics variable number
 *----------------------------------------------------------------------------*/

static void
_init_vars_attribute(void)
{
  if (_base_stat_activate == nullptr) {
    const int n_stat_types = _n_stat_types();
    CS_MALLOC(_base_stat_activate, n_stat_types, int);
    for (int i = 0; i < n_stat_types; i++)
      _base_stat_activate[i] = -1;
  }
  if (cs_glob_lagr_model->physical_model == CS_LAGR_PHYS_HEAT) {
    int attr_id = CS_LAGR_DIAMETER;
    if (   cs_glob_lagr_specific_physics->solve_diameter
        && _base_stat_activate[cs_lagr_stat_type_from_attr_id(attr_id)] != 0)
      cs_lagr_stat_activate_attr(attr_id);

    attr_id = CS_LAGR_MASS;
    if (   cs_glob_lagr_specific_physics->solve_mass
        && _base_stat_activate[cs_lagr_stat_type_from_attr_id(attr_id)] != 0)
      cs_lagr_stat_activate_attr(attr_id);

    attr_id = CS_LAGR_TEMPERATURE;
    if (cs_glob_lagr_specific_physics->solve_temperature
        && _base_stat_activate[cs_lagr_stat_type_from_attr_id(attr_id)] != 0)
      cs_lagr_stat_activate_attr(attr_id);
  }

  else if (cs_glob_lagr_model->physical_model == CS_LAGR_PHYS_COAL) {
    int l_attr[5] = {CS_LAGR_MASS,
                     CS_LAGR_WATER_MASS,
                     CS_LAGR_COAL_MASS,
                     CS_LAGR_COKE_MASS,
                     CS_LAGR_TEMPERATURE};
    for (int i = 0; i < 5; i++) {
      if (_base_stat_activate[cs_lagr_stat_type_from_attr_id(l_attr[i])] != 0)
        cs_lagr_stat_activate_attr(l_attr[i]);
    }
  }

  else if (cs_glob_lagr_model->physical_model == CS_LAGR_PHYS_CTWR) {
    int l_attr[2] = {CS_LAGR_MASS, CS_LAGR_TEMPERATURE};
    for (int i = 0; i < 2; i++) {
      if (_base_stat_activate[cs_lagr_stat_type_from_attr_id(l_attr[i])] != 0)
        cs_lagr_stat_activate_attr(l_attr[i]);
    }
  }
}

/*----------------------------------------------------------------------------
 * Initialize event attribute mapping to statistics variable number
 *----------------------------------------------------------------------------*/

static void
_init_events_attribute(void)
{
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add or find moment weight and time accumulator.
 *
 * If no data function is provided, a constant weight of 1 is assumed
 * (this weight will be multiplied by the time step).
 *
 * Note that if the data_input associated with a data_func pointer is not
 * nullptr, the lifecycle of the data pointed to must be handled separately
 * (and the pointer must remain valid throughout the time moment updates).
 *
 * \param[in]  m_type       associated moment type
 * \param[in]  p_data_func  particle-based function used to define data
 *                          values, or nullptr
 * \param[in]  e_data_func  event-based function used to define data
 *                          values, or nullptr
 * \param[in]  m_data_func  mesh-based function used to define data
 *                          values, or nullptr
 * \param[in]  data_input   pointer to optional (untyped) value or structure
 * \param[in]  stat_group   statistics group (particle or event)
 * \param[in]  class_id     statistical class id
 * \param[in]  location_id  associated mesh location id
 * \param[in]  nt_start     starting time step
 * \param[in]  t_start      starting time
 * \param[in]  allow_reset  allow reset of unsteady statistics
 * \param[in]  prev_wa_id   previous weight accumulator id, or -1
 *
 * \return id of matching time accumulator
 */
/*----------------------------------------------------------------------------*/

static int
_find_or_add_wa(cs_lagr_moment_p_data_t  *p_data_func,
                cs_lagr_moment_e_data_t  *e_data_func,
                cs_lagr_moment_m_data_t  *m_data_func,
                const void               *data_input,
                cs_lagr_stat_group_t      stat_group,
                int                       class_id,
                int                       location_id,
                int                       nt_start,
                double                    t_start,
                int                       allow_reset,
                int                       prev_wa_id)
{
  int wa_id = -1;
  int _nt_start = nt_start;
  double _t_start = t_start;

  int _allow_reset = allow_reset;

  cs_lagr_moment_wa_t *mwa = nullptr;

  /* Reduce number of possible options */

  if (_nt_start < 0)
    _nt_start = -1;

  if (_t_start < 0. && _nt_start < 0)
    _nt_start = 0;

  /* Start time restored from checkpoint is kept */

  if (nt_start >= 0 && prev_wa_id < 0)
    _t_start = -1.;

  /* Check if this accumulator is already defined */

  for (int i = 0; i < _n_lagr_moments_wa; i++) {
    mwa = _lagr_moments_wa + i;
    if (   nt_start == mwa->nt_start
        && fabs(mwa->t_start - _t_start) < 1e-18
        && _allow_reset == mwa->allow_reset
        && prev_wa_id == mwa->restart_id
        && stat_group == mwa->group
        && class_id == mwa->class_id
        && p_data_func == mwa->p_data_func
        && e_data_func == mwa->e_data_func
        && m_data_func == mwa->m_data_func
        && data_input == mwa->data_input)
      return i;
  }

  /* If we did not return yet, a new structure must be added */

  /* Reallocate if necessary */

  if (_n_lagr_moments_wa + 1 > _n_lagr_moments_wa_max) {
    if (_n_lagr_moments_wa_max < 1)
      _n_lagr_moments_wa_max = 2;
    else
      _n_lagr_moments_wa_max *= 2;
    CS_REALLOC(_lagr_moments_wa, _n_lagr_moments_wa_max, cs_lagr_moment_wa_t);
  }

  /* Now initialize members */

  wa_id = _n_lagr_moments_wa;

  mwa = _lagr_moments_wa + _n_lagr_moments_wa;

  _n_lagr_moments_wa += 1;

  mwa->restart_id = prev_wa_id;

  mwa->f_id = -1;

  mwa->nt_start = _nt_start;
  mwa->t_start = _t_start;
  mwa->allow_reset = _allow_reset;

  mwa->location_id = location_id;

  mwa->group = stat_group;
  mwa->class_id = class_id;

  mwa->p_data_func = p_data_func;
  mwa->e_data_func = e_data_func;
  mwa->m_data_func = m_data_func;
  mwa->data_input = data_input;

  /* Create field in specific case of statistical weight */

  if (   location_id > CS_MESH_LOCATION_NONE
      && p_data_func == nullptr
      && m_data_func == nullptr) {

    char name[64];
    _statistical_weight_name(stat_group, class_id, name);

    /* Precaution in case of multiple such fields
       (possible only in advanced cases with different start times) */
    short int sub_id = 0;
    while (cs_field_by_name_try(name) != nullptr) {
      _statistical_weight_name(stat_group, class_id, name);
      sub_id++;
      char id_str[9];
      snprintf(id_str, 8, "_%d", sub_id); id_str[8] = '\0';
      int l = strlen(name);
      int li = strlen(id_str);
      if (l+li > 63) {
        l = 63-li; /* truncate */
      }
      snprintf(name+l, li, "_%d", sub_id);
      name[l+li] = '\0';
    }

    /* if cell_wise_integ is used save the stats at previous time */
    bool have_previous = (cs_glob_lagr_time_scheme->cell_wise_integ == 1);

    cs_field_t *f
      = cs_field_create(name,
                        CS_FIELD_POSTPROCESS | CS_FIELD_ACCUMULATOR,
                        location_id,
                        1,
                        have_previous);
    mwa->f_id = f->id;

  }

  mwa->val0 = 0.;
  mwa->val = nullptr;

  /* Update accumulated value if no location
     (done later, when fields allocated, in case of location) */

  if (mwa->restart_id > -1 && location_id == CS_MESH_LOCATION_NONE) {
    const cs_time_step_t  *ts = cs_glob_time_step;
    mwa->val0 = ts->t_prev - t_start;
  }

  /* Structure is now initialized */

  return wa_id;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Create and associate a field to a moment
 *
 * \param[in]  name           field name
 * \param[in]  location_id    mesh location id
 * \param[in]  dim            field dimension
 * \param[in]  have_previous  do we save the previous time values
 *
 * \return associated field
 */
/*----------------------------------------------------------------------------*/

static cs_field_t *
_cs_lagr_moment_associate_field(const char  *name,
                                int          location_id,
                                int          dim,
                                bool         have_previous)
{
  cs_field_t *f
    = cs_field_find_or_create(name,
                              CS_FIELD_POSTPROCESS | CS_FIELD_ACCUMULATOR,
                              location_id,
                              dim,
                              have_previous);

  /* cs_field_allocate_values(f); */
  const int log_key_id = cs_field_key_id("log");
  f->set_key_int(log_key_id, 1);
  const int vis_key_id = cs_field_key_id("post_vis");
  f->set_key_int(vis_key_id, 1);

  if (have_previous)
    cs_field_set_n_time_vals(f, 2);

  return f;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add or find moment structure.                 .
 *
 * \param[in]  location_id id  of associated mesh location
 * \param[in]  component_id    attribute component id, or < 0 for all
 * \param[in]  class_id        statistical class id
 * \param[in]  stat_type       statistics type id, or -1
 * \param[in]  dim             dimension associated with element data
 * \param[in]  p_data_func     particle-based function used to define data
 *                             values, or nullptr
 * \param[in]  e_data_func     event-based function used to define data
 *                             values, or nullptr
 * \param[in]  m_data_func     mesh-based function used to define data
 *                             values, or nullptr
 * \param[in]  data_input      pointer to optional value or structure
 *                             to be used by data_func
 * \param[in]  m_type          moment type, mean or variance
 * \param[in]  wa_id           weight accumulator id
 * \param[in]  prev_id         restart moment id
 *
 * \return
 *   id of matching moment
 */
/*----------------------------------------------------------------------------*/

static int
_find_or_add_moment(int                       location_id,
                    int                       component_id,
                    int                       class_id,
                    int                       stat_type,
                    int                       dim,
                    cs_lagr_moment_p_data_t  *p_data_func,
                    cs_lagr_moment_e_data_t  *e_data_func,
                    cs_lagr_moment_m_data_t  *m_data_func,
                    const void               *data_input,
                    cs_lagr_stat_moment_t     m_type,
                    int                       wa_id,
                    int                       prev_id)
{
  cs_lagr_moment_t *mt = nullptr;
  int _dim = (dim == 3 && m_type == CS_LAGR_MOMENT_VARIANCE) ? 6 : dim;

  int moment_id = -1;

  /* Check if this moment is already defined;
     ignore associated field at this stage, as a moment defined automatically
     to satisfy a dependency (i.e. a mean for a variance) may not have an
     associated field. */

  for (int i = 0; i < _n_lagr_moments; i++) {

    mt = _lagr_moments + i;

    if (   location_id  == mt->location_id
        && component_id == mt->component_id
        && stat_type    == mt->stat_type
        && _dim         == mt->dim
        && dim          == mt->data_dim
        && p_data_func  == mt->p_data_func
        && e_data_func  == mt->e_data_func
        && m_data_func  == mt->m_data_func
        && data_input   == mt->data_input
        && m_type       == mt->m_type
        && wa_id        == mt->wa_id
        && class_id     == mt->class_id
        && prev_id      == mt->restart_id)
      return i;

  }

  /* If we did not return yet, a new structure must be added */

  /* Reallocate if necessary */

  if (_n_lagr_moments + 1 > _n_lagr_moments_max) {

    if (_n_lagr_moments_max < 1)
      _n_lagr_moments_max = 2;

    else
      _n_lagr_moments_max *= 2;

    CS_REALLOC(_lagr_moments, _n_lagr_moments_max, cs_lagr_moment_t);

  }

  /* Now define moment */

  moment_id = _n_lagr_moments;
  _n_lagr_moments += 1;

  mt = _lagr_moments + moment_id;

  mt->m_type = m_type;
  mt->restart_id = prev_id;
  mt->wa_id = wa_id;
  mt->f_id = -1;

  mt->dim = _dim;
  mt->data_dim = dim;
  mt->location_id = location_id;

  mt->p_data_func = p_data_func;
  mt->e_data_func = e_data_func;
  mt->m_data_func = m_data_func;
  mt->data_input = data_input;

  mt->l_id = -1;
  mt->stat_type = stat_type;
  mt->class_id = class_id;
  mt->component_id = component_id;

  mt->name = nullptr;

  mt->nt_cur = -1;

  return moment_id;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add or find mesh statistics structure.
 *
 * \param[in]  location_id     id  of associated mesh location
 * \param[in]  class_id        statistical class id
 * \param[in]  stat_group      statistics group (particle or event)
 * \param[in]  dim             dimension associated with element data
 * \param[in]  data_func       mesh-based function used to define data values
 * \param[in]  data_input      pointer to optional value or structure
 *                             to be used by data_func
 * \param[in]  m_type          moment type, mean or variance
 * \param[in]  wa_id           weight accumulator id
 * \param[in]  prev_id         restart moment id
 *
 * \return
 *   id of matching moment
 */
/*----------------------------------------------------------------------------*/

static int
_find_or_add_mesh_stat(int                       location_id,
                       int                       class_id,
                       cs_lagr_stat_group_t      stat_group,
                       int                       dim,
                       cs_lagr_moment_m_data_t  *data_func,
                       const void               *data_input,
                       int                       nt_start,
                       double                    t_start)
{
  cs_lagr_mesh_stat_t *ms = nullptr;

  int _nt_start = nt_start;
  double _t_start = t_start;

  /* Reduce number of possible options */

  if (_nt_start < 0)
    _nt_start = -1;

  if (_t_start < 0. && _nt_start < 0)
    _nt_start = 0;

  if (nt_start >= 0)
    _t_start = -1.;

  /* Check if this statistic is already defined; */

  for (int i = 0; i < _n_lagr_mesh_stats; i++) {

    ms = _lagr_mesh_stats + i;

    if (   stat_group == ms->group
        && data_func  == ms->m_data_func
        && data_input == ms->data_input
        && class_id   == ms->class_id
        && nt_start   == ms->nt_start
        && fabs(ms->t_start - _t_start) < 1e-18) {

      cs_field_t *f = cs_field_by_id(ms->f_id);

      if (   location_id  == f->location_id
          && dim          == f->dim)
        return i;

    }

  }

  /* If we did not return yet, a new structure must be added */

  /* Reallocate if necessary */

  if (_n_lagr_mesh_stats + 1 > _n_lagr_mesh_stats_max) {

    if (_n_lagr_mesh_stats_max < 1)
      _n_lagr_mesh_stats_max = 2;

    else
      _n_lagr_mesh_stats_max *= 2;

    CS_REALLOC(_lagr_mesh_stats, _n_lagr_mesh_stats_max, cs_lagr_mesh_stat_t);

  }

  /* Now define statistic */

  int ms_id = _n_lagr_mesh_stats;

  _n_lagr_mesh_stats += 1;

  ms = _lagr_mesh_stats + ms_id;

  ms->group = stat_group;
  ms->class_id = class_id;
  ms->f_id = -1;

  ms->m_data_func = data_func;
  ms->data_input = data_input;

  ms->nt_start  = _nt_start;
  ms->t_start   = _t_start;

  return ms_id;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Update weight accumulator for a mesh-based weight array
 *
 * \param[in, out]   mwa  moment weight accumulator
 * \param[in]        w    pointer to current weight values
 */
/*----------------------------------------------------------------------------*/

static void
_update_wa_m(cs_lagr_moment_wa_t  *mwa,
             cs_real_t            *restrict w)
{
  assert(w != nullptr);

  if (mwa->location_id == CS_MESH_LOCATION_NONE)
    mwa->val0 += w[0];
  else {
    cs_lnum_t n_w_elts = cs_mesh_location_get_n_elts(mwa->location_id)[0];
    for (cs_lnum_t i = 0; i < n_w_elts; i++)
      mwa->val[i] += w[i];
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Vector-vector multiplication, where the multiplying vector is
 *        defined on cells, and the multiplied vector defined on a given
 *        mesh location.
 *
 * \param[in]      location_id_y  location id for y
 * \param[in]      x              multiplier array
 * \param[in, out] y              multiplied array
 */
/*----------------------------------------------------------------------------*/

static void
_vv_mesh_location_cells(int              location_id_y,
                        const cs_real_t  x[],
                        cs_real_t        y[])
{
  const cs_mesh_location_type_t loc_type
    = cs_mesh_location_get_type(location_id_y);
  const cs_lnum_t *elt_list
    = cs_mesh_location_get_elt_ids_try(location_id_y);
  const cs_mesh_t *mesh = cs_glob_mesh;

  cs_lnum_t n_y_elts = cs_mesh_location_get_n_elts(location_id_y)[0];
  assert(location_id_y != CS_MESH_LOCATION_NONE);

  switch(loc_type) {
  case CS_MESH_LOCATION_CELLS:
    {
      if (elt_list == nullptr) {
        for (cs_lnum_t c_id = 0; c_id < n_y_elts; c_id++)
          y[c_id] *= x[c_id];
      }
      else {
        for (cs_lnum_t i = 0; i < n_y_elts; i++) {
          cs_lnum_t c_id = elt_list[i];
          y[i] *= x[c_id];
        }
      }
    }
    break;
  case CS_MESH_LOCATION_INTERIOR_FACES:
    {
      const cs_lnum_2_t *i_face_cells
        = (const cs_lnum_2_t *)mesh->i_face_cells;
      if (elt_list == nullptr) {
        for (cs_lnum_t f_id = 0; f_id < mesh->n_i_faces; f_id++) {
          cs_lnum_t c_id_0 = i_face_cells[f_id][0];
            cs_lnum_t c_id_1 = i_face_cells[f_id][1];
            y[f_id] *= (x[c_id_0] + x[c_id_1]) * 0.5;
        }
      }
      else {
        for (cs_lnum_t i = 0; i < mesh->n_i_faces; i++) {
          cs_lnum_t f_id = elt_list[i];
          cs_lnum_t c_id_0 = i_face_cells[f_id][0];
          cs_lnum_t c_id_1 = i_face_cells[f_id][1];
          y[i] *= (x[c_id_0] + x[c_id_1]) * 0.5;
        }
      }
    }
    break;
  case CS_MESH_LOCATION_BOUNDARY_FACES:
    {
      const cs_lnum_t *b_face_cells = (const cs_lnum_t *)mesh->b_face_cells;
      if (elt_list == nullptr) {
        for (cs_lnum_t f_id = 0; f_id < mesh->n_b_faces; f_id++) {
          cs_lnum_t c_id = b_face_cells[f_id];
          y[f_id] *= x[c_id];
        }
      }
      else {
        for (cs_lnum_t i = 0; i < mesh->n_b_faces; i++) {
          cs_lnum_t f_id = elt_list[i];
          cs_lnum_t c_id = b_face_cells[f_id];
          y[i] *= x[c_id];
        }
      }
    }
    break;
  default:
    bft_error(__FILE__, __LINE__, 0,
              _("Multiplication for mesh locations of type:\n"
                "%s is not currently supported."),
              cs_mesh_location_type_name[loc_type]);
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute current weight if weight is based on a mesh (not particle)
 *        based function
 *
 * When applicable, this function either returns a pointer to an allocated
 * array, or to w0. If the returned value is different from w0
 * (i.e. allocated), the caller is responsible for freeing it.
 *
 * When not applicable (i.e. when no mesh-based weight computation function
 * is defined), nullptr is returned.
 *
 * \param[in, out]  mwa       moment weight accumulator
 * \param[in]       dt        cell time step values
 * \param[in, out]  w0        pointer to buffer in case weight values
 *                            is of size 1
 *
 * \return  pointer to weight array (w0 or allocated array), or nullptr
 */
/*----------------------------------------------------------------------------*/

static cs_real_t *
_compute_current_weight_m(cs_lagr_moment_wa_t  *mwa,
                          const cs_real_t      *restrict dt,
                          cs_real_t             w0[1])
{
  cs_real_t *w = nullptr;

  if (mwa->m_data_func == nullptr)
    return w;

  const cs_time_step_t  *ts = cs_glob_time_step;
  const cs_lnum_t        n_w_elts = _n_w_elts(mwa);

  assert(mwa->nt_start <= ts->nt_cur);

  if (n_w_elts == 1)
    w = w0;
  else {
    CS_MALLOC(w, n_w_elts, cs_real_t);
  }

  /* Base weight */

  mwa->m_data_func(mwa->data_input, nullptr, mwa->location_id, mwa->class_id, w);

  /* Multiply time step */

  if (! ts->is_local) {
    double _dt;
    if (mwa->nt_start == ts->nt_cur)
      _dt = ts->t_cur - mwa->t_start;
    else
      _dt = dt[0];
    for (cs_lnum_t i = 0; i < n_w_elts; i++)
      w[i] *= _dt;
  }

  else
    _vv_mesh_location_cells(mwa->location_id, dt, w);

  return w;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Reset unsteady stats (all accumulators and particle-based moments).
 *
 * \param[in]  stat_group  statistics group (particle or event)
 * \param[in]  ts          time step
 */
/*----------------------------------------------------------------------------*/

static void
_cs_lagr_stat_reset_unsteady(cs_lagr_stat_group_t   stat_group,
                             const cs_time_step_t  *ts)
{
  /* reset moment values*/

  for (int i = 0; i < _n_lagr_moments; i++) {

    cs_lagr_moment_t *mt = _lagr_moments + i;
    cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + mt->wa_id;

    if (mwa->group == stat_group && mwa->allow_reset) {
      cs_field_t *f = cs_field_by_id(mt->f_id);
      cs_field_set_values(f, 0.);
    }

  }

  /* reset weight accumulator values */

  for (int i = 0; i < _n_lagr_moments_wa; i++) {

    cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + i;

    if (mwa->group == stat_group && mwa->allow_reset) {

      mwa->nt_start = ts->nt_cur;
      mwa->t_start = ts->t_cur - ts->dt[0];

      mwa->val0 = 0;

      cs_real_t *val = _mwa_val(mwa);

      if (val != nullptr) {
        cs_lnum_t n_elts = cs_mesh_location_get_n_elts(mwa->location_id)[0];
        for (cs_lnum_t j = 0; j < n_elts; j++)
          val[j] = 0.;
      }

    }

  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Update a given mesh based data function moment.
 *
 * \param[in, out]  mt      pointer to associated moment
 * \param[in]       mwa     pointer to associated weight accumulator
 * \param[in]       w       weight values for current time step
 * \param[in]       nt_cur
 */
/*----------------------------------------------------------------------------*/

static void
_cs_lagr_stat_update_mesh_moment(cs_lagr_moment_t           *mt,
                                 const cs_lagr_moment_wa_t  *mwa,
                                 const cs_real_t            *restrict w,
                                 int                         nt_cur)
{
  /* Return if moment already updated */

  if (mt->nt_cur >= nt_cur)
    return;

  /* Dimensions and previous accumulation */

  const cs_lnum_t n_w_elts = _n_w_elts(mwa);
  const cs_lnum_t n_elts   = cs_mesh_location_get_n_elts(mt->location_id)[0];

  const cs_lnum_t nd = n_elts * mt->dim;

  const cs_real_t  *restrict wa_sum = _mwa_const_val(mwa);

  /* Current and accumulated weight */

  cs_lnum_t  wa_stride = (n_w_elts > 1) ? 1 : 0;

  cs_real_t *restrict x;
  CS_MALLOC(x, nd, cs_real_t);

  mt->m_data_func(mt->data_input, nullptr, mt->location_id, mt->class_id, x);

  cs_field_t *f = cs_field_by_id(mt->f_id);
  cs_real_t *restrict val = f->val;

  if (mt->m_type == CS_LAGR_MOMENT_VARIANCE) {

    assert(mt->l_id > -1);

    cs_lagr_moment_t *mt_mean = _lagr_moments + mt->l_id;

    _ensure_init_moment(mt_mean);
    cs_field_t *f_mean = cs_field_by_id(mt_mean->f_id);
    cs_real_t *restrict m = f_mean->val;

    if (mt->dim == 6) { /* variance-covariance matrix */
      assert(mt->data_dim == 3);
      for (cs_lnum_t je = 0; je < n_elts; je++) {
        double delta[3], delta_n[3], r[3], m_n[3];
        const cs_lnum_t k = je*wa_stride;
        const double wa_sum_n = cs::max(w[k] + wa_sum[k], 1e-100);
        for (cs_lnum_t l = 0; l < 3; l++) {
          cs_lnum_t jl = je*6 + l, jml = je*3 + l;
          delta[l]   = x[jml] - m[jml];
          r[l] = delta[l] * (w[k] / wa_sum_n);
          m_n[l] = m[jml] + r[l];
          delta_n[l] = x[jml] - m_n[l];
          val[jl] =   (val[jl]*wa_sum[k] + (w[k]*delta[l]*delta_n[l]))
                     / wa_sum_n;
        }
        /* Covariance terms.
           Note we could have a symmetric formula using
           0.5*(delta[i]*delta_n[j] + delta[j]*delta_n[i])
           instead of
           delta[i]*delta_n[j]
           but unit tests in cs_moment_test.c do not seem to favor
           one variant over the other; we use the simplest one.
        */
        cs_lnum_t j3 = je*6 + 3, j4 = je*6 + 4, j5 = je*6 + 5;
        val[j3] =   (val[j3]*wa_sum[k] + (w[k]*delta[0]*delta_n[1]))
                   / wa_sum_n;
        val[j4] =   (val[j4]*wa_sum[k] + (w[k]*delta[1]*delta_n[2]))
                   / wa_sum_n;
        val[j5] =   (val[j5]*wa_sum[k] + (w[k]*delta[0]*delta_n[2]))
                   / wa_sum_n;
        for (cs_lnum_t l = 0; l < 3; l++)
          m[je*3 + l] += r[l];
      }
    }

    else { /* simple variance */
      for (cs_lnum_t j = 0; j < nd; j++) {
        const cs_lnum_t k = (j*wa_stride) / mt->dim;
        double wa_sum_n = cs::max(w[k] + wa_sum[k], 1e-100);
        double delta = x[j] - m[j];
        double r = delta * (w[k] / wa_sum_n);
        double m_n = m[j] + r;
        val[j] = (val[j]*wa_sum[k] + (w[k]*delta*(x[j]-m_n))) / wa_sum_n;
        m[j] += r;
        assert(!isnan(val[j]));
        assert(!isnan(m[j]));

      }
    }

    mt_mean->nt_cur = nt_cur;
  }

  else if (mt->m_type == CS_LAGR_MOMENT_MEAN) {

    for (cs_lnum_t j = 0; j < nd; j++) {
      const cs_lnum_t k = (j*wa_stride) / mt->dim;
      double wa_sum_n = cs::max(w[k] + wa_sum[k], 1e-100);
      val[j] += (x[j] - val[j]) * (w[k] / wa_sum_n);

      assert(!isnan(val[j]));
    }

  }

  mt->nt_cur = nt_cur;

  CS_FREE(x);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Return location attribute to use for an event-based moment or
 *        accumulator.
 *
 * \param[in]  location_id  id of moment or accumulator mesh location
 *
 * \return  associated event attribute id
 */
/*----------------------------------------------------------------------------*/

static int
_location_attr(int location_id)
{
  const cs_mesh_location_type_t loc_type
    = cs_mesh_location_get_type(location_id);

  cs_lnum_t location_attr = -1;
  switch(loc_type) {
  case CS_MESH_LOCATION_CELLS:
    location_attr = CS_LAGR_E_CELL_ID;
    break;
  case CS_MESH_LOCATION_BOUNDARY_FACES:
    location_attr = CS_LAGR_E_FACE_ID;
    break;
  default:
    break;
  }

  return location_attr;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Increment particle contibution on moment and time moment accumulators.
 *
 * \param[in]   p_set     particle set
 * \param[in]   p_id      particle index in set
 * \param[in]   rel_time  relative time spent by the particle in the cell during
 *                        current iteration
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_stat_update_all_incr(cs_lagr_particle_set_t &p_set,
                             const cs_lnum_t         p_id,
                             const cs_real_t         rel_time)
{
  const cs_time_step_t  *ts = cs_glob_time_step;

  /* Particle-based data functions receive a contiguous particle record
     (built on first use) */
  unsigned char *particle = nullptr;
  auto particle_record = [&]() -> const unsigned char * {
    if (particle == nullptr) {
      CS_MALLOC(particle, p_set.p_am->extents, unsigned char);
      p_set.pack(p_id, particle);
    }
    return particle;
  };

  const cs_real_t *dt_val = _dt_val();
  cs_lnum_t dt_mult = (cs_glob_time_step->is_local) ? 1 : 0;

  /* Increment statistic in the ending cell when a single subiter is made
   * and the starting cell when a cell-wise-integration is considered */
  cs_lnum_t cell_id;
  if (cs_glob_lagr_time_scheme->cell_wise_integ == 0)
    cell_id = p_set.cell_id(p_id);
  else
    cell_id = p_set.cell_id_prev(p_id);
  int p_class = 0;
  if (p_set.p_am->displ[0][CS_LAGR_STAT_CLASS] > 0)
    p_class = p_set.attr_lnum(p_id, CS_LAGR_STAT_CLASS);

  /* Outer loop in weight accumulators, to avoid recomputing weights
     too many times */

  for (int wa_id = 0; wa_id < _n_lagr_moments_wa; wa_id++) {

    cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + wa_id;

    /* Check if accumulator and associated moments are active here */

    if (   mwa->group != CS_LAGR_STAT_GROUP_PARTICLE
        || mwa->nt_start > ts->nt_cur)
      continue;

    /* Here, only active accumulators are considered */
    const cs_lnum_t n_w_elts = _n_w_elts(mwa);

    cs_real_t *g_wa_sum = _mwa_val(mwa);
    bool incr_weight = false;
    cs_real_t prev_wa_sum;
    cs_real_t new_wa_sum;

    /* compute mesh-based weight now if applicable
       (possibly sharing it across moments) */

    cs_real_t m_w0[1];
    cs_real_t *restrict m_weight = _compute_current_weight_m(mwa, dt_val, m_w0);


    /* weight associated to current particle */

    cs_real_t p_weight;

    if (mwa->p_data_func == nullptr)
      p_weight = p_set.stat_weight(p_id);
    else
      mwa->p_data_func(mwa->data_input,
                       particle_record(),
                       p_set.p_am,
                       &p_weight);

    p_weight *= dt_val[cell_id*dt_mult] * rel_time;


    /* Loop on variances first, then means */

    for (int m_type = CS_LAGR_MOMENT_VARIANCE;
         m_type >= (int)CS_LAGR_MOMENT_MEAN;
         m_type--) {

      for (int i = 0; i < _n_lagr_moments; i++) {

        cs_lagr_moment_t *mt = _lagr_moments + i;

        if (   (int)mt->m_type == m_type
            && mt->wa_id == wa_id
            && mwa->nt_start > -1
            && mwa->nt_start <= ts->nt_cur) {
          /* Check if the mean is not already computed */
          if (mt->nt_cur > ts->nt_cur) {
            assert(mt->m_type == CS_LAGR_MOMENT_MEAN);
            mt->nt_cur = ts->nt_cur;
            continue;
          }

          cs_lagr_attribute_t attr_id =
            (cs_lagr_attribute_t) cs_lagr_stat_type_to_attr_id(mt->stat_type);


          if (n_w_elts == 1) {
            prev_wa_sum = g_wa_sum[0];
            new_wa_sum = prev_wa_sum;
          }

          /* Case where data is particle-based */
          /*-----------------------------------*/

          if (mt->m_data_func == nullptr) {
            incr_weight = true;
            prev_wa_sum = g_wa_sum[cell_id];
            new_wa_sum = prev_wa_sum;

            if (cell_id >= 0 && (p_class == mt->class_id || mt->class_id == 0))
            {
              cs_field_t *f = cs_field_by_id(mt->f_id);
              cs_real_t *restrict val = f->val;

              /* prepare submoment definition */

              cs_lagr_moment_t *mt_mean = nullptr;
              cs_real_t *restrict mean_val = nullptr;

              /* Check if lower moment is defined and attached */

              if (mt->m_type == CS_LAGR_MOMENT_VARIANCE) {
                assert(mt->l_id > -1);
                mt_mean = _lagr_moments + mt->l_id;
                cs_field_t *f_mean = cs_field_by_id(mt_mean->f_id);
                mean_val = f_mean->val;
              }

              cs_real_t *pval = nullptr;
              if (mt->p_data_func != nullptr) {
                CS_MALLOC(pval, mt->data_dim, cs_real_t);
                mt->p_data_func(mt->data_input, particle_record(),
                                p_set.p_am, pval);
              }
              else {
                pval = p_set.attr_real_ptr(p_id, attr_id);
                assert(!isnan(pval[0]));
              }

              /* update weight sum with new particle weight */
              new_wa_sum = prev_wa_sum + p_weight;
              const cs_real_t wa_sum_n = cs::max(new_wa_sum, 1e-100);

              /* The carrier phase is in component id */
              int carrier_phase = -mt->component_id - 1;

              if (mt->m_type == CS_LAGR_MOMENT_VARIANCE) {

                if (mt->dim == 6) { /* variance-covariance matrix */

                  assert(mt->data_dim == 3);

                  double delta[3], delta_n[3], r[3], m_n[3];

                  for (int l = 0; l < 3; l++) {

                    cs_lnum_t jl = cell_id*6 + l;
                    cs_lnum_t jml = cell_id*3 + l;
                    delta[l]   = pval[3 * carrier_phase + l] - mean_val[jml];
                    r[l] = delta[l] * (p_weight / wa_sum_n);
                    m_n[l] = mean_val[jml] + r[l];
                    delta_n[l] = pval[3 * carrier_phase + l] - m_n[l];
                    val[jl] = (  val[jl]*prev_wa_sum
                               + p_weight*delta[l]*delta_n[l]) / wa_sum_n;
                  }

                  /* Covariance terms.
                     Note we could have a symmetric formula using
                     0.5*(delta[i]*delta_n[j] + delta[j]*delta_n[i])
                     instead of
                     delta[i]*delta_n[j]
                     but unit tests in cs_moment_test.c do not seem to favor
                     one variant over the other; we use the simplest one.  */

                  cs_lnum_t j3 = cell_id*6 + 3,
                            j4 = cell_id*6 + 4,
                            j5 = cell_id*6 + 5;

                  val[j3] = (  val[j3]*prev_wa_sum
                             + p_weight*delta[0]*delta_n[1]) / wa_sum_n;
                  val[j4] = (  val[j4]*prev_wa_sum
                             + p_weight*delta[1]*delta_n[2]) / wa_sum_n;
                  val[j5] = (  val[j5]*prev_wa_sum
                             + p_weight*delta[0]*delta_n[2]) / wa_sum_n;

                  /* update mean value */

                  for (cs_lnum_t l = 0; l < 3; l++)
                    mean_val[cell_id*3 + l] += r[l];

                  /* Indicates that tower order statistics have been computed*/
                  mt_mean->nt_cur = ts->nt_cur + 1;

                }

                else { /* simple variance */

                  /* new weight for the cell: weight attached to
                     current particle (=dt*weight) plus old weight */

                  const cs_lnum_t dim = mt->dim;

                  for (cs_lnum_t l = 0; l < dim; l++) {
                    cs_real_t delta =   pval[dim * carrier_phase + l]
                                      - mean_val[cell_id * dim + l];
                    cs_real_t r = delta * (p_weight / wa_sum_n);
                    cs_real_t m_n = mean_val[cell_id * dim + l] + r;

                    /* Compute and store the variance value */
                    val[cell_id*dim+l]
                      = (  val[cell_id * dim + l] * prev_wa_sum
                         + (p_weight*delta*(pval[dim * carrier_phase + l]-m_n)))
                        / wa_sum_n;

                    /* update mean value */

                    mean_val[cell_id * dim + l] += r;

                    assert(!isnan(mean_val[cell_id * dim + l]));

                    /* Indicates that tower order statistics have been computed*/
                    mt_mean->nt_cur = ts->nt_cur + 1;

                  }

                }

              }

              else if (mt->m_type == CS_LAGR_MOMENT_MEAN) {

                const cs_lnum_t dim = mt->dim;

                for (cs_lnum_t l = 0; l < dim; l++) {
                  val[cell_id*dim+l] += p_weight / wa_sum_n
                    * (pval[dim * carrier_phase + l] - val[cell_id*dim+l]);

                    assert(!isnan(val[cell_id * dim + l]));
                }
              } /* End of test if moment is a variance or a mean */

              if (mt->p_data_func != nullptr)
                CS_FREE(pval);
            } /* End of test if particle is in a cell
                 and if particle class corresponds to moment class */

          }
        } /* end of test if moment is for the current class */
      } /* end of loop on different moments */
    } /* end of loop on variances then means */

    if (mwa->f_id >= 0) {
      if (incr_weight)
        g_wa_sum[cell_id] = new_wa_sum;
      else if (m_weight == nullptr && n_w_elts > 0) {
        /* Case where accumulator has no moments */
        if (cell_id >= 0 && (p_class == mwa->class_id || mwa->class_id == 0)) {
          /* update accumulator weight */
          if (p_weight > 1e-100)
            g_wa_sum[cell_id] += p_weight;
        }
      }
    }
  } /* end loop on weight accumulators */

  CS_FREE(particle);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Update all particle-based moment and time moment accumulators.
 */
/*----------------------------------------------------------------------------*/

static void
_cs_lagr_stat_update_all_mesh_moments(void)
{
  const cs_time_step_t  *ts = cs_glob_time_step;
  const cs_real_t *dt_val = _dt_val();

  for (int wa_id = 0; wa_id < _n_lagr_moments_wa; wa_id++) {

    cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + wa_id;

    /* Check if accumulator and associated moments are active here */

    if (   mwa->group != CS_LAGR_STAT_GROUP_PARTICLE
        || mwa->nt_start > ts->nt_cur)
      continue;

    const cs_lnum_t n_w_elts = cs_mesh_location_get_n_elts(mwa->location_id)[0];

    /* Local weight array allocation */

    /* Compute mesh-based weight now if applicable
       (possibly sharing it across moments) */

    cs_real_t m_w0[1];
    cs_real_t *restrict m_weight = _compute_current_weight_m(mwa, dt_val, m_w0);

    bool is_incremented_wa_sum = (m_weight == nullptr && n_w_elts > 0);

    for (int m_type = CS_LAGR_MOMENT_VARIANCE;
         m_type >= (int)CS_LAGR_MOMENT_MEAN;
         m_type--) {
      for (int i = 0; i < _n_lagr_moments; i++) {
        cs_lagr_moment_t *mt = _lagr_moments + i;

        if (   (int)mt->m_type == m_type
            && mt->wa_id == wa_id
            && mwa->nt_start > -1
            && mwa->nt_start <= ts->nt_cur
            && mt->nt_cur < ts->nt_cur) {
          if (m_weight == nullptr)
            is_incremented_wa_sum = true;
          if (mt->m_data_func != nullptr)
            _cs_lagr_stat_update_mesh_moment(mt,
                                             mwa,
                                             m_weight,
                                             ts->nt_cur);
        } /* end of test if moment is for the current class */


      } /* End of loop on moments */
    } /* End of loop on moment types */

    /* At end of loop on moments inside a class, update
       global class weight array here if no increments due to particle weight*/
    if (is_incremented_wa_sum == false && m_weight != nullptr) {
      _update_wa_m(mwa, m_weight);
      if (m_weight != m_w0)
        CS_FREE(m_weight);
    }
  } /* End of loop on active weight accumulators */
}
/*----------------------------------------------------------------------------*/
/*!
 * \brief Modify current time for active event-based moment accumulators.
 *
 * This allows resetting the previous time after partial updates,
 * and setting the current time at the end of a time loop.
 *
 * \param[in]  group   event group to update
 * \param[in]  nt_cur  current time step to set
 */
/*----------------------------------------------------------------------------*/

static void
_cs_lagr_stat_set_active_event_time(cs_lagr_stat_group_t  group,
                                    int                   nt_cur)
{
  /* Loop on moments */

  for (int i = 0; i < _n_lagr_moments; i++) {

    cs_lagr_moment_t    *mt = _lagr_moments + i;
    cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + mt->wa_id;

    if (mwa->group != group)
      continue;

    if (mt->nt_cur > -1)
      mt->nt_cur = nt_cur;

  }
}

/*----------------------------------------------------------------------------
 * Free all moments
 *----------------------------------------------------------------------------*/

static void
_free_all_moments(void)
{
  int i;

  for (i = 0; i < _n_lagr_moments; i++) {
    cs_lagr_moment_t *mt = _lagr_moments + i;
    CS_FREE(mt->name);
  }

  CS_FREE(_lagr_moments);

  _n_lagr_moments = 0;
  _n_lagr_moments_max = 0;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Free all moment weight and time accumulators
 */
/*----------------------------------------------------------------------------*/

static void
_free_all_wa(void)
{
  for (int i = 0; i < _n_lagr_moments_wa; i++) {
    cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + i;
    CS_FREE(mwa->val);
  }

  CS_FREE(_lagr_moments_wa);

  _n_lagr_moments_wa = 0;
  _n_lagr_moments_wa_max = 0;
}

/*----------------------------------------------------------------------------
 * Free all mesh-based statistics
 *----------------------------------------------------------------------------*/

static void
_free_all_mesh_stats(void)
{
  CS_FREE(_lagr_mesh_stats);

  _n_lagr_mesh_stats = 0;
  _n_lagr_mesh_stats_max = 0;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Define a particle statistic.
 *
 * If dimension > 1, the val array is interleaved
 *
 * \param[in]  name             statistics base name
 * \param[in]  location_id      id of associated mesh location
 * \param[in]  stat_type        predefined statistics type, or -1
 * \param[in]  stat_group       statistics group (particle or event)
 * \param[in]  m_type           moment type
 * \param[in]  class_id         particle class id, or 0 for all
 * \param[in]  dim              dimension associated with element data
 * \param[in]  component_id     attribute component id, or < 0 for all
 * \param[in]  p_data_func      pointer to particle function to compute
 *                              statistics (if stat_type < 0)
 * \param[in]  e_data_func      pointer to eventfunction to compute
 *                              statistics (if stat_type < 0)
 * \param[in]  m_data_func      pointer to mesh location function to compute
 *                              statistics (if stat_type < 0)
 * \param[in]  data_input       associated input
 * \param[in]  w_p_data_func    pointer to particle function to compute weight
 *                              (if nullptr, statistic weight assumed)
 * \param[in]  w_e_data_func    pointer to event function to compute weight
 *                              (if nullptr, statistic weight assumed)
 * \param[in]  w_m_data_func    pointer to mesh location function to compute
 *                              weight (if stat_type < 0)
 * \param[in]  w_data_input     associated input for w_data_func
 * \param[in]  nt_start         starting time step (or -1 to use t_start,
 *                              0 to use idstnt)
 * \param[in]  t_start          starting time
 * \param[in]  restart_mode     behavior in case of restart (reset,
 *                              automatic, or strict)
 *
 * \return id of new moment in case of success, -1 in case of error.
 */
/*----------------------------------------------------------------------------*/

static int
_stat_moment_define(const char                *name,
                    int                        location_id,
                    int                        stat_type,
                    cs_lagr_stat_group_t       stat_group,
                    cs_lagr_stat_moment_t      m_type,
                    int                        class_id,
                    int                        dim,
                    int                        component_id,
                    cs_lagr_moment_p_data_t   *p_data_func,
                    cs_lagr_moment_e_data_t   *e_data_func,
                    cs_lagr_moment_m_data_t   *m_data_func,
                    void                      *data_input,
                    cs_lagr_moment_p_data_t   *w_p_data_func,
                    cs_lagr_moment_e_data_t   *w_e_data_func,
                    cs_lagr_moment_m_data_t   *w_m_data_func,
                    void                      *w_data_input,
                    int                        nt_start,
                    double                     t_start,
                    cs_lagr_stat_restart_t     restart_mode)
{
  char _name[96];
  _name[0] = name[0];

  const int attr_id = cs_lagr_stat_type_to_attr_id(stat_type);

  if (attr_id > 0)
    _attr_moment_name(attr_id,
                      component_id,
                      class_id,
                      m_type,
                      _name);
  else
    _moment_name(name,
                 component_id,
                 class_id,
                 m_type,
                 _name);

  int wa_location_id = location_id;

  cs_lagr_moment_t *mt = nullptr;

  int moment_dim = (dim == 3 && m_type == CS_LAGR_MOMENT_VARIANCE) ? 6 : dim;
  int moment_id = -1;
  int prev_id = -1, prev_wa_id = -1;
  int _nt_start = nt_start;
  double _t_start = t_start;

  const cs_time_step_t  *ts = cs_glob_time_step;

  /* Optimization for constant mesh-based weights */

  if (w_m_data_func == _unit_value_m_elts && ts->is_local == 0)
    wa_location_id = 0;

  /* If this is the first moment to be defined, ensure
     restart data is read if available */

  if (_restart_info_checked == false)
    _restart_info_read();

  /* Find matching restart data if required, and adjust accumulator
     info if moment should be restarted, or if available data does
     not match and we do not require exact mode. */

  if (_restart_info != nullptr) {

    prev_id = _check_restart(_name,
                             ts,
                             _restart_info,
                             location_id,
                             wa_location_id,
                             moment_dim,
                             m_type,
                             stat_type,
                             stat_group,
                             class_id,
                             &_nt_start,
                             &_t_start,
                             restart_mode);

    if (prev_id > -1)
      prev_wa_id = _restart_info->wa_id[prev_id];

  }

  if (_nt_start < 0 && _t_start < 0)
    bft_error(__FILE__, __LINE__, 0,
              _("Lagrangian statistics definition for \"%s\" is inconsistent:\n"
                " either starting time step or physical time must be >= 0."),
              name);

  /* Find or define matching weight accumulator info */

  const int wa_id = _find_or_add_wa(w_p_data_func,
                                    w_e_data_func,
                                    w_m_data_func,
                                    w_data_input,
                                    stat_group,
                                    class_id,
                                    wa_location_id,
                                    _nt_start,
                                    _t_start,
                                    (nt_start == 0) ? 1 : 0,
                                    prev_wa_id);

  /* Check for possible previous definition */

  cs_field_t *f = cs_field_by_name_try(_name);

  if (f != nullptr) {

    for (int i = 0; i < _n_lagr_moments; i++) {

      mt = _lagr_moments + i;

      if (mt->f_id == f->id) {

        moment_id = i;
        return moment_id;

      }

    }

  }

  /* if not returned yet, build new moment */

  moment_id = _find_or_add_moment(location_id,
                                  component_id,
                                  class_id,
                                  stat_type,
                                  dim,
                                  p_data_func,
                                  e_data_func,
                                  m_data_func,
                                  data_input,
                                  m_type,
                                  wa_id,
                                  prev_id);

  mt = _lagr_moments + moment_id;
  CS_FREE(mt->name); /* in case previously defined as sub-moment */

  /* matching field */

  bool have_previous = stat_group > CS_LAGR_STAT_GROUP_PARTICLE ? true : false;

  /* If the cell_wise_integ is used with the complete integration model
   * save the previous state for <Up> et <Uf> */
   if (   (attr_id == CS_LAGR_VELOCITY || attr_id == CS_LAGR_VELOCITY_SEEN)
      &&  cs_glob_lagr_model->modcpl > 0
      &&  cs_glob_lagr_time_scheme->cell_wise_integ == 1
      &&  m_type == CS_LAGR_MOMENT_MEAN)
    have_previous = true;

  f = _cs_lagr_moment_associate_field(_name, location_id, mt->dim, have_previous);

  mt->f_id = f->id;

  /* Define sub moments */

  if (mt->m_type == CS_LAGR_MOMENT_VARIANCE) {

    prev_id = -1;
    if (_restart_info != nullptr) {
      char m_name[128];
      snprintf(m_name, 127, "mean%s", _name+3);
      prev_id = _check_restart(m_name,
                               ts,
                               _restart_info,
                               location_id,
                               wa_location_id,
                               dim,
                               CS_LAGR_MOMENT_MEAN,
                               stat_type,
                               stat_group,
                               class_id,
                               &_nt_start,
                               &_t_start,
                               restart_mode);
    }

    int l_id = _find_or_add_moment(location_id,
                                   component_id,
                                   class_id,
                                   stat_type,
                                   dim,
                                   p_data_func,
                                   e_data_func,
                                   m_data_func,
                                   data_input,
                                   CS_LAGR_MOMENT_MEAN,
                                   wa_id,
                                   prev_id);

    mt = _lagr_moments + moment_id;
    mt->l_id = l_id;
    mt = _lagr_moments + l_id;

    if (mt->f_id < 0) {
      char s[64];
      snprintf(s, 64, "<auto_mean_particle_stat_%d>",
               l_id);
      s[63] = '\0';
      CS_MALLOC(mt->name, strlen(s)+1, char);
      strcpy(mt->name, s);
    }

  }

  return moment_id;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Lagrangian statistics initialization.
 *
 * Statistics activated or deactivated by previous calls to
 * \ref cs_lagr_stat_activate, \ref cs_lagr_stat_deactivate,
 * \ref cs_lagr_stat_activate_attr, and \ref cs_lagr_stat_deactivate_attr
 * will be initialized here.
 *
 * Restart info will be used after to fill in the moments structure
 */
/*----------------------------------------------------------------------------*/

static void
_event_stat_initialize(void)
{
  const cs_lagr_stat_options_t *stat_options = cs_glob_lagr_stat_options;
  cs_lagr_stat_restart_t restart_mode = (stat_options->isuist) ?
    CS_LAGR_MOMENT_RESTART_AUTO : CS_LAGR_MOMENT_RESTART_RESET;

  char name[64];

  /* init moments */

  _init_events_attribute();

  /* should exist at this calling stage if stats are activated */
  if (_base_stat_activate == nullptr)
    return;

  cs_lagr_stat_group_t  stat_group = CS_LAGR_STAT_GROUP_TRACKING_EVENT;

  /* Mass fluxes: in particle tracking, resuspension, and fouling
     (all part of particle movement) */

  static char              b_stat_name[3][64]; /* mapped to function inputs */

  int                      b_stat_type[3];
  cs_lagr_moment_m_data_t *b_stat_u_func[3];
  cs_lagr_moment_m_data_t *b_stat_tm_func[3];
  void                    *b_stat_u_input[3];
  void                    *b_stat_tm_input[3];

  int n_b_stat_types = 0;

  if (_base_stat_activate[CS_LAGR_STAT_MASS_FLUX] > 0) {
    strncpy(b_stat_name[n_b_stat_types],
            _lagr_stat_names[CS_LAGR_STAT_MASS_FLUX], 63);
    b_stat_type[n_b_stat_types] = CS_LAGR_STAT_MASS_FLUX;
    b_stat_u_func[n_b_stat_types] = _bdy_mass_flux_update;
    b_stat_tm_func[n_b_stat_types] = _bdy_mass_flux;
    b_stat_u_input[n_b_stat_types] = (void *)_bdy_mass_flux_filter;
    b_stat_tm_input[n_b_stat_types] = (void *)b_stat_name[n_b_stat_types];
    n_b_stat_types += 1;
  }

  if (_base_stat_activate[CS_LAGR_STAT_RESUSPENSION_MASS_FLUX] > 0) {
    strncpy(b_stat_name[n_b_stat_types],
            _lagr_stat_names[CS_LAGR_STAT_RESUSPENSION_MASS_FLUX], 63);
    b_stat_type[n_b_stat_types] = CS_LAGR_STAT_RESUSPENSION_MASS_FLUX;
    b_stat_u_func[n_b_stat_types] = _bdy_mass_flux_update;
    b_stat_tm_func[n_b_stat_types] = _bdy_mass_flux;
    b_stat_u_input[n_b_stat_types] = (void *)_bdy_resusp_mass_flux_filter;
    b_stat_tm_input[n_b_stat_types] = (void *)b_stat_name[n_b_stat_types];
    n_b_stat_types += 1;
  }

  if (_base_stat_activate[CS_LAGR_STAT_FOULING_MASS_FLUX] > 0) {
    strncpy(b_stat_name[n_b_stat_types],
            _lagr_stat_names[CS_LAGR_STAT_FOULING_MASS_FLUX], 63);
    b_stat_type[n_b_stat_types] = CS_LAGR_STAT_FOULING_MASS_FLUX;
    b_stat_u_func[n_b_stat_types] = _bdy_mass_flux_update;
    b_stat_tm_func[n_b_stat_types] = _bdy_mass_flux;
    b_stat_u_input[n_b_stat_types] = (void *)_bdy_fouling_mass_flux_filter;
    b_stat_tm_input[n_b_stat_types] = (void *)b_stat_name[n_b_stat_types];
    n_b_stat_types += 1;
  }

  for (int class_id = 0;
       class_id < cs_glob_lagr_model->n_stat_classes + 1;
       class_id++) {

    /* Particle events count */

    if (_base_stat_activate[CS_LAGR_STAT_E_CUMULATIVE_WEIGHT] > 0) {
      _class_name(_lagr_stat_names[CS_LAGR_STAT_E_CUMULATIVE_WEIGHT], class_id, name);
      cs_lagr_stat_accumulator_define(name,
                                      CS_MESH_LOCATION_BOUNDARY_FACES,
                                      stat_group,
                                      class_id,
                                      nullptr,
                                      nullptr,
                                      nullptr,
                                      0,
                                      -1,
                                      restart_mode);
    }
    if (_base_stat_activate[CS_LAGR_STAT_RESUSPENSION_CUMULATIVE_WEIGHT] > 0) {
      _class_name(_lagr_stat_names[CS_LAGR_STAT_RESUSPENSION_CUMULATIVE_WEIGHT],
                  class_id, name);
      cs_lagr_stat_accumulator_define(name,
                                      CS_MESH_LOCATION_BOUNDARY_FACES,
                                      stat_group,
                                      class_id,
                                      nullptr,
                                      _boundary_resuspension_weight,
                                      nullptr,
                                      0,
                                      -1,
                                      restart_mode);
    }
    if (_base_stat_activate[CS_LAGR_STAT_FOULING_CUMULATIVE_WEIGHT] > 0) {
      _class_name(_lagr_stat_names[CS_LAGR_STAT_FOULING_CUMULATIVE_WEIGHT],
                  class_id, name);
      cs_lagr_stat_accumulator_define(name,
                                      CS_MESH_LOCATION_BOUNDARY_FACES,
                                      stat_group,
                                      class_id,
                                      nullptr,
                                      _boundary_fouling_weight,
                                      nullptr,
                                      0,
                                      -1,
                                      restart_mode);
    }

    for (int i = 0; i < n_b_stat_types; i++) {

      int stat_type = b_stat_type[i];

      /* Define mesh-based statistic */

      cs_lagr_stat_mesh_define(b_stat_name[i],
                               CS_MESH_LOCATION_BOUNDARY_FACES,
                               stat_group,
                               class_id,
                               1,                       /* dim */
                               b_stat_u_func[i],
                               b_stat_u_input[i],
                               0,
                               -1);

      /* Now define associated time averages */

      for (int i_m_type = CS_LAGR_MOMENT_MEAN;
           i_m_type <= CS_LAGR_MOMENT_VARIANCE;
           i_m_type++) {
        cs_lagr_stat_moment_t m_type =
          static_cast<cs_lagr_stat_moment_t>(i_m_type);

        if (_base_stat_activate[stat_type] < i_m_type + 2)
          continue;

        cs_lagr_stat_time_moment_define
          (b_stat_name[i],
           CS_MESH_LOCATION_BOUNDARY_FACES,
           b_stat_type[i],
           m_type,
           class_id,
           1,                    /* dimension */
           -1,                   /* component_id, */
           b_stat_tm_func[i],    /* data_func */
           b_stat_tm_input[i],   /* data_input */
           0,
           -1,
           restart_mode);

      }

    } /* end of loop on statistics type */

  } /* end of loop on classes */

  /* Now event statistics */

  for (int stat_type = CS_LAGR_STAT_IMPACT_ANGLE;
       stat_type < CS_LAGR_STAT_ATTR;
       stat_type++) {

    for (int class_id = 0;
         class_id < cs_glob_lagr_model->n_stat_classes + 1;
         class_id++) {

      /* Now define associated moments */

      for (int i_m_type = CS_LAGR_MOMENT_MEAN;
           i_m_type <= CS_LAGR_MOMENT_VARIANCE;
           i_m_type++) {
        cs_lagr_stat_moment_t m_type =
          static_cast<cs_lagr_stat_moment_t>(i_m_type);

        if (_base_stat_activate[stat_type] < i_m_type + 2)
          continue;

        int                        dim = 1;
        int                        stat_type_def = stat_type;
        cs_lagr_moment_e_data_t   *data_func = nullptr;
        cs_lagr_moment_e_data_t   *w_data_func = nullptr;

        switch(stat_type) {
        case CS_LAGR_STAT_IMPACT_ANGLE:
          strncpy(name, _lagr_stat_names[stat_type], 63);
          stat_type_def = -1;
          data_func = _boundary_impact_angle;
          break;
        case CS_LAGR_STAT_IMPACT_VELOCITY:
          strncpy(name, _lagr_stat_names[stat_type], 63);
          stat_type_def = -1;
          data_func = _boundary_impact_velocity;
          break;
        case CS_LAGR_STAT_FOULING_DIAMETER:
          strncpy(name, _lagr_stat_names[stat_type], 63);
          stat_type_def = -1;
          data_func = _boundary_fouling_diameter;
          w_data_func = _boundary_fouling_weight;
          break;
        case CS_LAGR_STAT_FOULING_COKE_FRACTION:
          strncpy(name, _lagr_stat_names[stat_type], 63);
          stat_type_def = -1;
          data_func = _boundary_fouling_coke_fraction;
          w_data_func = _boundary_fouling_weight;
          break;
        default:
          snprintf(name, 63, "particle_event_%d", (int)stat_type);
          break;
        }

        cs_lagr_stat_event_define
          (name,
           CS_MESH_LOCATION_BOUNDARY_FACES,
           stat_type_def,
           stat_group,
           m_type,
           class_id,
           dim,                  /* dimension */
           -1,                   /* component_id, */
           data_func,            /* data_func */
           nullptr,                 /* data_input */
           w_data_func,          /* w_data_func */
           nullptr,                 /* data_input */
           0,
           -1,
           restart_mode);

      }

    } /* end of loop on statistics type */

  } /* end of loop on classes */
}

/*----------------------------------------------------------------------------
 * Description of the particle-based moments for their update in a dispatch
 * loop over cells (see _update_all_incr_dispatch).
 *----------------------------------------------------------------------------*/

#define _N_MAX_DISPATCH_WA       8
#define _N_MAX_DISPATCH_MOMENTS 64

/* With one thread per cell, the update is worthwhile on an accelerator only
   with enough cells, each containing few particles */

#define _DISPATCH_MIN_CELLS            4096
#define _DISPATCH_MAX_PARTICLES_CELL     64
#define _DISPATCH_MAX_CELL_IMBALANCE     16

/* Maximum number of particles (or contributions) of a cell for the update
   with one thread per cell on an accelerator: beyond, a few crowded cells
   (point or line release) serialize the kernel */

static inline cs_lnum_t
_dispatch_max_per_cell(cs_lnum_t  n,
                       cs_lnum_t  n_cells)
{
  return   _DISPATCH_MAX_PARTICLES_CELL
         + _DISPATCH_MAX_CELL_IMBALANCE * (n / cs::max(n_cells, 1));
}

/*----------------------------------------------------------------------------
 * Split the ranges of cells between the accelerator and the host: crowded
 * cells (more than n_max_c elements), or all cells on a small mesh, are
 * updated on host. Arrays are on host (or in shared memory).
 *
 * parameters:
 *   n_cells  <-- number of cells
 *   n_max_c  <-- maximum number of elements of a cell on the accelerator
 *   cell_s   <-- start of elements of each cell
 *   cell_e   <-- past-the-end of elements of each cell
 *   d_e      --> past-the-end for the accelerator (empty for host cells)
 *   h_e      --> past-the-end for the host (empty for other cells)
 *
 * returns:
 *   number of cells updated on host
 *----------------------------------------------------------------------------*/

static cs_lnum_t
_split_crowded_cells(cs_lnum_t        n_cells,
                     cs_lnum_t        n_max_c,
                     const cs_lnum_t  cell_s[],
                     const cs_lnum_t  cell_e[],
                     cs_lnum_t        d_e[],
                     cs_lnum_t        h_e[])
{
  const bool all_host = (n_cells < _DISPATCH_MIN_CELLS);
  cs_lnum_t n_host = 0;

  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
    const cs_lnum_t n_c = cell_e[c_id] - cell_s[c_id];
    if (n_c > 0 && (all_host || n_c > n_max_c)) {
      d_e[c_id] = cell_s[c_id];
      h_e[c_id] = cell_e[c_id];
      n_host += 1;
    }
    else {
      d_e[c_id] = cell_e[c_id];
      h_e[c_id] = cell_s[c_id];
    }
  }

  return n_host;
}

/* Moment */

struct _stat_d_moment_t {

  int         m_type;         /* mean or variance */
  int         dim;            /* moment dimension */
  int         attr;           /* associated particle attribute */
  int         carrier_phase;  /* carrier phase (component in attribute) */
  int         mean_slot;      /* variance: slot of the associated mean */
  int         moment_id;      /* id in _lagr_moments */
  int         class_id;       /* statistical class, or 0 for all */
  cs_real_t  *val;            /* moment values */
  cs_real_t  *mean_val;       /* variance: values of the associated mean */

};

/* Weight accumulator; its moments are stored in slots [m_s, m_e[,
   variances first, then means, in increasing moment id order */

struct _stat_d_wa_t {

  cs_real_t  *wa_sum;         /* cumulative weights */
  int         m_s;
  int         m_e;
  int         class_id;       /* statistical class, or 0 for all */

};

struct _stat_d_context_t {

  int                n_wa;
  int                n_mt;
  bool               has_classes;  /* some class_id > 0 */
  _stat_d_wa_t       wa[_N_MAX_DISPATCH_WA];
  _stat_d_moment_t   mt[_N_MAX_DISPATCH_MOMENTS];
  const cs_real_t   *dt_val;  /* local time step, or nullptr */
  cs_real_t          dt0;     /* time step if not local */

};

/*----------------------------------------------------------------------------
 * Build the description of the particle-based moments for their update in
 * a dispatch loop.
 *
 * parameters:
 *   ts  <-- time step structure
 *   c   --> description
 *
 * returns:
 *   true if all active particle-based moments are supported (no data or
 *   weight functions, weights stored in a field)
 *----------------------------------------------------------------------------*/

static bool
_stat_dispatch_build(const cs_time_step_t  *ts,
                     _stat_d_context_t     &c)
{
  c.n_wa = 0;
  c.n_mt = 0;
  c.has_classes = false;

  const cs_real_t *dt_val = _dt_val();
  if (ts->is_local) {
    const cs_field_t *f_dt = cs_field_by_name_try("dt");
    if (f_dt == nullptr || f_dt->val != dt_val)
      return false;
    c.dt_val = dt_val;
    c.dt0 = 0.;
  }
  else {
    c.dt_val = nullptr;
    c.dt0 = dt_val[0];
  }

  for (int wa_id = 0; wa_id < _n_lagr_moments_wa; wa_id++) {

    cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + wa_id;

    if (   mwa->group != CS_LAGR_STAT_GROUP_PARTICLE
        || mwa->nt_start > ts->nt_cur)
      continue;

    /* Accumulators whose moments are all mesh-based have no contribution
       from individual particles (as in cs_lagr_stat_update_all_incr) */

    bool has_p_moments = false;
    for (int i = 0; i < _n_lagr_moments; i++) {
      cs_lagr_moment_t *mt = _lagr_moments + i;
      if (mt->wa_id != wa_id || mwa->nt_start <= -1)
        continue;
      if (mt->m_data_func == nullptr)
        has_p_moments = true;
      else if (   mt->m_type == CS_LAGR_MOMENT_MEAN
               && mt->nt_cur > ts->nt_cur)
        return false;
    }

    if (mwa->m_data_func != nullptr && !has_p_moments)
      continue;

    if (   mwa->p_data_func != nullptr || mwa->m_data_func != nullptr
        || mwa->f_id < 0
        || c.n_wa >= _N_MAX_DISPATCH_WA)
      return false;

    _stat_d_wa_t &w = c.wa[c.n_wa];
    w.wa_sum = _mwa_val(mwa);
    w.m_s = c.n_mt;
    w.class_id = mwa->class_id;
    if (mwa->class_id != 0)
      c.has_classes = true;

    for (int m_type = CS_LAGR_MOMENT_VARIANCE;
         m_type >= (int)CS_LAGR_MOMENT_MEAN;
         m_type--) {
      for (int i = 0; i < _n_lagr_moments; i++) {
        cs_lagr_moment_t *mt = _lagr_moments + i;
        if (   (int)mt->m_type != m_type
            || mt->wa_id != wa_id
            || mwa->nt_start <= -1
            || mwa->nt_start > ts->nt_cur)
          continue;

        if (   mt->m_data_func != nullptr || mt->p_data_func != nullptr
            || (   mt->m_type == CS_LAGR_MOMENT_MEAN
                && mt->nt_cur > ts->nt_cur)
            || c.n_mt >= _N_MAX_DISPATCH_MOMENTS)
          return false;

        _stat_d_moment_t &d = c.mt[c.n_mt];
        d.m_type = mt->m_type;
        d.dim = mt->dim;
        d.attr = cs_lagr_stat_type_to_attr_id(mt->stat_type);
        d.carrier_phase = -mt->component_id - 1;
        d.mean_slot = -1;
        d.moment_id = i;
        d.class_id = mt->class_id;
        if (mt->class_id != 0)
          c.has_classes = true;
        d.val = cs_field_by_id(mt->f_id)->val;
        d.mean_val = nullptr;
        if (mt->m_type == CS_LAGR_MOMENT_VARIANCE) {
          assert(mt->l_id > -1);
          d.mean_val = cs_field_by_id(_lagr_moments[mt->l_id].f_id)->val;
          d.mean_slot = mt->l_id;  /* moment id, converted to slot below */
        }
        c.n_mt += 1;
      }
    }

    w.m_e = c.n_mt;

    /* Convert mean moment ids to slots (means follow variances) */
    for (int k = w.m_s; k < w.m_e; k++) {
      if (c.mt[k].m_type != CS_LAGR_MOMENT_VARIANCE)
        continue;
      int slot = -1;
      for (int l = w.m_s; l < w.m_e; l++) {
        if (c.mt[l].moment_id == c.mt[k].mean_slot)
          slot = l;
      }
      if (slot < 0)
        return false;
      c.mt[k].mean_slot = slot;
    }

    c.n_wa += 1;
  }

  return true;
}

/*----------------------------------------------------------------------------
 * Contributions of particles sorted by cell, for _update_cells_incr.
 *----------------------------------------------------------------------------*/

struct _stat_src_particles_t {

  cs::lagr::particle_view  pv;
  bool                     has_class;  /* statistical class attribute */

  CS_F_HOST_DEVICE inline cs_real_t
  weight(cs_lnum_t k) const { return pv.stat_weight(k); }

  CS_F_HOST_DEVICE inline int
  p_class(cs_lnum_t k) const
  {
    return (has_class) ? pv.attr_lnum(k, CS_LAGR_STAT_CLASS) : 0;
  }

  CS_F_HOST_DEVICE inline cs_real_t
  rel_time(cs_lnum_t k) const { CS_UNUSED(k); return 1.; }

  CS_F_HOST_DEVICE inline const cs_real_t *
  vals(cs_lnum_t k, int attr) const
  {
    return pv.attr_real_ptr(k, (cs_lagr_attribute_t)attr);
  }

};

/*----------------------------------------------------------------------------
 * Recorded contributions, ordered by cell, for _update_cells_incr.
 *----------------------------------------------------------------------------*/

struct _stat_src_contribs_t {

  const cs_lnum_t  *order;    /* contribution id at each ordered position */
  const cs_real_t  *w;        /* statistical weights */
  const cs_real_t  *rel;      /* relative times */
  const cs_real_t  *v;        /* values */
  const int        *offset;   /* offset of values, per attribute */
  int               n_vals;   /* number of values per contribution */
  int               c_off;    /* offset of the class, or -1 */

  CS_F_HOST_DEVICE inline cs_real_t
  weight(cs_lnum_t k) const { return w[order[k]]; }

  CS_F_HOST_DEVICE inline int
  p_class(cs_lnum_t k) const
  {
    return (c_off > -1) ? (int)(v[(size_t)n_vals*order[k] + c_off]) : 0;
  }

  CS_F_HOST_DEVICE inline cs_real_t
  rel_time(cs_lnum_t k) const { return rel[order[k]]; }

  CS_F_HOST_DEVICE inline const cs_real_t *
  vals(cs_lnum_t k, int attr) const
  {
    return v + (size_t)n_vals*order[k] + offset[attr];
  }

};

/*----------------------------------------------------------------------------
 * Update the particle-based moments with contributions, in a dispatch loop
 * over cells, each cell processing its contributions [cell_s, cell_e[ in
 * order (with the same formulas as cs_lagr_stat_update_all_incr).
 *
 * parameters:
 *   ctx      <-> dispatch context
 *   sc       <-- moments description (device-accessible)
 *   n_cells  <-- number of cells
 *   cell_s   <-- start of contributions of each cell
 *   cell_e   <-- past-the-end of contributions of each cell
 *   src      <-- contributions
 *----------------------------------------------------------------------------*/

template <typename S>
static void
_update_cells_incr(cs_dispatch_context      &ctx,
                   const _stat_d_context_t  *sc,
                   cs_lnum_t                 n_cells,
                   const cs_lnum_t          *cell_s,
                   const cs_lnum_t          *cell_e,
                   const S                   src)
{
  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {

    const cs_real_t dt
      = (sc->dt_val != nullptr) ? sc->dt_val[c_id] : sc->dt0;

    for (cs_lnum_t e_id = cell_s[c_id]; e_id < cell_e[c_id]; e_id++) {

      for (int w_id = 0; w_id < sc->n_wa; w_id++) {

        const _stat_d_wa_t &w = sc->wa[w_id];

        cs_real_t p_weight = src.weight(e_id);
        p_weight *= dt * src.rel_time(e_id);

        const int p_class = src.p_class(e_id);

        /* Means already updated with their variance for this particle */
        unsigned long long mean_done = 0;

        bool incr_weight = false;
        cs_real_t new_wa_sum = 0.;

        for (int k = w.m_s; k < w.m_e; k++) {

          const _stat_d_moment_t &m = sc->mt[k];

          if (   m.m_type == CS_LAGR_MOMENT_MEAN
              && (mean_done & (1ull << k)))
            continue;

          incr_weight = true;
          const cs_real_t prev_wa_sum = w.wa_sum[c_id];

          /* Moment of another particle class: no update */
          if (p_class != m.class_id && m.class_id != 0) {
            new_wa_sum = prev_wa_sum;
            continue;
          }

          new_wa_sum = prev_wa_sum + p_weight;
          const cs_real_t wa_sum_n = cs::max(new_wa_sum, 1e-100);

          const cs_real_t *pval = src.vals(e_id, m.attr);
          const int cp = m.carrier_phase;
          cs_real_t *val = m.val;

          if (m.m_type == CS_LAGR_MOMENT_VARIANCE) {

            cs_real_t *mean_val = m.mean_val;

            if (m.dim == 6) { /* variance-covariance matrix */
              double delta[3], delta_n[3], r[3], m_n[3];
              for (int l = 0; l < 3; l++) {
                cs_lnum_t jl = c_id*6 + l;
                cs_lnum_t jml = c_id*3 + l;
                delta[l]   = pval[3 * cp + l] - mean_val[jml];
                r[l] = delta[l] * (p_weight / wa_sum_n);
                m_n[l] = mean_val[jml] + r[l];
                delta_n[l] = pval[3 * cp + l] - m_n[l];
                val[jl] = (  val[jl]*prev_wa_sum
                           + p_weight*delta[l]*delta_n[l]) / wa_sum_n;
              }
              cs_lnum_t j3 = c_id*6 + 3, j4 = c_id*6 + 4, j5 = c_id*6 + 5;
              val[j3] = (  val[j3]*prev_wa_sum
                         + p_weight*delta[0]*delta_n[1]) / wa_sum_n;
              val[j4] = (  val[j4]*prev_wa_sum
                         + p_weight*delta[1]*delta_n[2]) / wa_sum_n;
              val[j5] = (  val[j5]*prev_wa_sum
                         + p_weight*delta[0]*delta_n[2]) / wa_sum_n;
              for (int l = 0; l < 3; l++)
                mean_val[c_id*3 + l] += r[l];
              mean_done |= (1ull << m.mean_slot);
            }
            else { /* simple variance */
              const int dim = m.dim;
              for (int l = 0; l < dim; l++) {
                cs_real_t delta =   pval[dim * cp + l]
                                  - mean_val[c_id * dim + l];
                cs_real_t r = delta * (p_weight / wa_sum_n);
                cs_real_t m_n = mean_val[c_id * dim + l] + r;
                val[c_id*dim+l]
                  = (  val[c_id * dim + l] * prev_wa_sum
                     + (p_weight*delta*(pval[dim * cp + l]-m_n)))
                    / wa_sum_n;
                mean_val[c_id * dim + l] += r;
                mean_done |= (1ull << m.mean_slot);
              }
            }

          }
          else { /* mean */
            const int dim = m.dim;
            for (int l = 0; l < dim; l++)
              val[c_id*dim+l] += p_weight / wa_sum_n
                * (pval[dim * cp + l] - val[c_id*dim+l]);
          }
        }

        /* Update accumulator weight */
        if (incr_weight)
          w.wa_sum[c_id] = new_wa_sum;
        else if (   (p_class == w.class_id || w.class_id == 0)
                 && p_weight > 1e-100)
          w.wa_sum[c_id] += p_weight;
      }
    }
  });
  ctx.wait();
}

/*----------------------------------------------------------------------------
 * Mark means updated with their variance as processed at this time step
 * (as by cs_lagr_stat_update_all_incr).
 *
 * parameters:
 *   sc  <-- moments description
 *   ts  <-- time step structure
 *----------------------------------------------------------------------------*/

static void
_stat_dispatch_means_done(const _stat_d_context_t  *sc,
                          const cs_time_step_t     *ts)
{
  for (int k = 0; k < sc->n_mt; k++) {
    if (sc->mt[k].m_type == CS_LAGR_MOMENT_VARIANCE) {
      cs_lagr_moment_t *mt_mean
        = _lagr_moments + sc->mt[sc->mt[k].mean_slot].moment_id;
      mt_mean->nt_cur = ts->nt_cur;
    }
  }
}

/*----------------------------------------------------------------------------
 * Update the particle-based moments with the contribution of all particles
 * in a dispatch loop over cells, on the accelerator if available.
 *
 * The particles being sorted by cell (see cs_lagr_integ_track_particles),
 * each cell processes its particles in the same order as
 * cs_lagr_stat_update_all_incr does over the whole set, so that the results
 * are identical.
 *
 * parameters:
 *   p_set  <-- particle set
 *   ts     <-- time step structure
 *
 * returns:
 *   true if the update was done, false if not available (the caller then
 *   uses cs_lagr_stat_update_all_incr)
 *----------------------------------------------------------------------------*/

static bool
_update_all_incr_dispatch(cs_lagr_particle_set_t  &p_set,
                          const cs_time_step_t    *ts)
{
  if (   !cs_lagr_tracking_loops_on_device()
      || cs_glob_lagr_time_scheme->cell_wise_integ != 0)
    return false;

  const cs_lnum_t n_particles = p_set.n_particles;
  const cs_lnum_t n_cells = cs_glob_mesh->n_cells;

  if (n_particles == 0)
    return false;

  /* Moments description, passed through device-accessible memory */

  _stat_d_context_t *_sc = nullptr;
  CS_MALLOC_HD(_sc, 1, _stat_d_context_t, cs_alloc_mode);
  if (! _stat_dispatch_build(ts, *_sc)) {
    CS_FREE(_sc);
    return false;
  }
  const _stat_d_context_t *sc = _sc;

  CS_PROFILE_FUNC_RANGE();

  p_set.prefetch_h2d(n_particles);

  const cs::lagr::particle_view pv = p_set.view();

  cs_dispatch_context ctx;
  ctx.set_use_gpu(true);

  /* Particle range of each cell (particles sorted by cell) */

  cs_lnum_t *cell_s = nullptr, *cell_e = nullptr;
  CS_MALLOC_HD(cell_s, n_cells, cs_lnum_t, cs_alloc_mode);
  CS_MALLOC_HD(cell_e, n_cells, cs_lnum_t, cs_alloc_mode);

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
    cell_s[c_id] = 0;
    cell_e[c_id] = 0;
  });

  cs_gnum_t n_unsorted = 0;
  ctx.parallel_for_reduce_sum
    (n_particles, n_unsorted, [=] CS_F_HOST_DEVICE
     (cs_lnum_t p_id, CS_DISPATCH_REDUCER_TYPE(cs_gnum_t) &n_u)
  {
    const cs_lnum_t c_id = pv.cell_id(p_id);
    if (c_id < 0 || c_id >= n_cells) {
      n_u += 1;
      return;
    }
    if (p_id > 0 && pv.cell_id(p_id - 1) > c_id)
      n_u += 1;
    if (p_id == 0 || pv.cell_id(p_id - 1) != c_id)
      cell_s[c_id] = p_id;
    if (p_id == n_particles - 1 || pv.cell_id(p_id + 1) != c_id)
      cell_e[c_id] = p_id + 1;
  });
  ctx.wait();

  if (n_unsorted > 0) {
    CS_FREE(cell_s);
    CS_FREE(cell_e);
    CS_FREE(_sc);
    p_set.prefetch_d2h(n_particles);
    return false;
  }

  /* With one thread per cell, cells containing many more particles than
     the mean (such as a point or line release) serialize the update: they
     are updated on host (their particles being contiguous), the others on
     the accelerator */

  cs_lagr_prefetch_d2h(cell_s, n_cells * sizeof(cs_lnum_t));
  cs_lagr_prefetch_d2h(cell_e, n_cells * sizeof(cs_lnum_t));

  cs_lnum_t *d_e = nullptr, *h_e = nullptr;
  CS_MALLOC_HD(d_e, n_cells, cs_lnum_t, cs_alloc_mode);
  CS_MALLOC_HD(h_e, n_cells, cs_lnum_t, cs_alloc_mode);
  const cs_lnum_t n_host_cells
    = _split_crowded_cells(n_cells,
                           _dispatch_max_per_cell(n_particles, n_cells),
                           cell_s, cell_e, d_e, h_e);

  /* When most particles are in crowded cells, the host loop over particles
     is faster */
  cs_lnum_t n_host_particles = 0;
  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++)
    n_host_particles += h_e[c_id] - cell_s[c_id];
  if (2*n_host_particles > n_particles) {
    CS_FREE(h_e);
    CS_FREE(d_e);
    CS_FREE(cell_s);
    CS_FREE(cell_e);
    CS_FREE(_sc);
    p_set.prefetch_d2h(n_particles);
    return false;
  }

  /* Update moments, cell by cell */

  const cs_lagr_attribute_map_t *p_am = cs_lagr_particle_get_attr_map();
  _stat_src_particles_t src = {pv, (p_am->displ[0][CS_LAGR_STAT_CLASS] > 0)};

  if (n_host_cells < n_cells) {
    cs_lagr_prefetch_h2d(cell_s, n_cells * sizeof(cs_lnum_t));
    cs_lagr_prefetch_h2d(d_e, n_cells * sizeof(cs_lnum_t));
    _update_cells_incr(ctx, sc, n_cells, cell_s, d_e, src);
  }

  if (n_host_cells > 0) {
    for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
      if (h_e[c_id] > cell_s[c_id])
        p_set.prefetch_d2h(cell_s[c_id], h_e[c_id] - cell_s[c_id]);
    }
    cs_dispatch_context ctx_h;
    ctx_h.set_use_gpu(false);
    _update_cells_incr(ctx_h, sc, n_cells, cell_s, h_e, src);
    for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
      if (h_e[c_id] > cell_s[c_id])
        p_set.prefetch_h2d(cell_s[c_id], h_e[c_id] - cell_s[c_id]);
    }
  }

  _stat_dispatch_means_done(sc, ts);

  CS_FREE(h_e);
  CS_FREE(d_e);
  CS_FREE(cell_s);
  CS_FREE(cell_e);
  CS_FREE(_sc);

  /* Particle data remains on the device (migrated on access by host
     operations, block by block) */

  return true;
}

/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*============================================================================
 * Public function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Describe the particle values needed to update the particle-based
 *        moments from recorded contributions.
 *
 * A contribution is the equivalent of a call to
 * cs_lagr_stat_update_all_incr: cell, statistical weight and relative time
 * of the particle, and values of the particle attributes used by moments.
 *
 * \param[out]  desc  description of contribution values
 *
 * \return true if the update from contributions is available for the
 *         active moments (no data or weight functions)
 */
/*----------------------------------------------------------------------------*/

bool
cs_lagr_stat_contrib_desc(cs_lagr_stat_contrib_desc_t  *desc)
{
  desc->n_vals = 0;
  desc->n_attrs = 0;
  desc->class_offset = -1;
  for (int i = 0; i < CS_LAGR_N_ATTRIBUTES; i++)
    desc->offset[i] = -1;

  _stat_d_context_t *sc = nullptr;
  CS_MALLOC(sc, 1, _stat_d_context_t);
  bool retval = _stat_dispatch_build(cs_glob_time_step, *sc);

  if (retval) {
    const cs_lagr_attribute_map_t *p_am = cs_lagr_particle_get_attr_map();
    for (int k = 0; k < sc->n_mt; k++) {
      const int attr = sc->mt[k].attr;
      if (desc->offset[attr] > -1)
        continue;
      const int n_comp = p_am->count[0][attr];
      desc->attr[desc->n_attrs] = attr;
      desc->n_comp[desc->n_attrs] = n_comp;
      desc->offset[attr] = desc->n_vals;
      desc->n_attrs += 1;
      desc->n_vals += n_comp;
    }
    if (sc->has_classes && p_am->displ[0][CS_LAGR_STAT_CLASS] > 0) {
      desc->class_offset = desc->n_vals;
      desc->n_vals += 1;
    }
  }

  CS_FREE(sc);

  return retval;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Update the particle-based moments with recorded contributions.
 *
 * Contributions seq[0], ..., seq[n-1] are applied in this order for each
 * cell (with the same results as successive calls to
 * cs_lagr_stat_update_all_incr in the same order). Arrays may be in
 * shared memory.
 *
 * \param[in]  desc      description of contribution values
 * \param[in]  n         number of contributions to apply
 * \param[in]  seq       ids of contributions to apply, in order
 * \param[in]  cell_id   cell id of contributions
 * \param[in]  weight    statistical weight of contributions
 * \param[in]  rel_time  relative time of contributions
 * \param[in]  vals      values of contributions (size: n*desc->n_vals)
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_stat_apply_contribs(const cs_lagr_stat_contrib_desc_t  *desc,
                            cs_lnum_t                           n,
                            const cs_lnum_t                     seq[],
                            const cs_lnum_t                     cell_id[],
                            const cs_real_t                     weight[],
                            const cs_real_t                     rel_time[],
                            const cs_real_t                     vals[])
{
  CS_PROFILE_FUNC_RANGE();

  const cs_time_step_t *ts = cs_glob_time_step;
  const cs_lnum_t n_cells = cs_glob_mesh->n_cells;

  _stat_d_context_t *_sc = nullptr;
  CS_MALLOC_HD(_sc, 1, _stat_d_context_t, cs_alloc_mode);
  if (! _stat_dispatch_build(ts, *_sc))
    bft_error(__FILE__, __LINE__, 0,
              _("%s: update from contributions not available."), __func__);
  const _stat_d_context_t *sc = _sc;

  /* Stable ordering of contributions by cell (on host; arrays in shared
     memory are migrated on access) */

  cs_lnum_t *cell_s = nullptr, *cell_e = nullptr, *order = nullptr;
  CS_MALLOC_HD(cell_s, n_cells, cs_lnum_t, cs_alloc_mode);
  CS_MALLOC_HD(cell_e, n_cells, cs_lnum_t, cs_alloc_mode);
  CS_MALLOC_HD(order, n, cs_lnum_t, cs_alloc_mode);

  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++)
    cell_e[c_id] = 0;
  for (cs_lnum_t k = 0; k < n; k++)
    cell_e[cell_id[seq[k]]] += 1;
  cs_lnum_t shift = 0;
  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
    cell_s[c_id] = shift;
    shift += cell_e[c_id];
    cell_e[c_id] = cell_s[c_id];
  }
  for (cs_lnum_t k = 0; k < n; k++) {
    const cs_lnum_t c_id = cell_id[seq[k]];
    order[cell_e[c_id]] = seq[k];
    cell_e[c_id] += 1;
  }

  /* With one thread per cell, the update is worthwhile on an accelerator
     only with enough cells, each containing few contributions: crowded
     cells are updated on host, the others on the accelerator */

  cs_lnum_t *d_e = nullptr, *h_e = nullptr;
  CS_MALLOC_HD(d_e, n_cells, cs_lnum_t, cs_alloc_mode);
  CS_MALLOC_HD(h_e, n_cells, cs_lnum_t, cs_alloc_mode);
  cs_lnum_t n_host_cells = n_cells;
  if (cs_glob_lagr_time_scheme->particles_on_device > 0)
    n_host_cells = _split_crowded_cells(n_cells,
                                        _dispatch_max_per_cell(n, n_cells),
                                        cell_s, cell_e, d_e, h_e);
  else {
    for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
      d_e[c_id] = cell_s[c_id];
      h_e[c_id] = cell_e[c_id];
    }
  }
  const bool use_gpu = (n_host_cells < n_cells);

  cs_dispatch_context ctx;
  ctx.set_use_gpu(true);

  int *offset = nullptr;
  CS_MALLOC_HD(offset, CS_LAGR_N_ATTRIBUTES, int, cs_alloc_mode);
  for (int i = 0; i < CS_LAGR_N_ATTRIBUTES; i++)
    offset[i] = desc->offset[i];

  _stat_src_contribs_t src = {order, weight, rel_time, vals, offset,
                              desc->n_vals, desc->class_offset};

  if (use_gpu) {
    cs_lagr_prefetch_h2d(cell_s, n_cells * sizeof(cs_lnum_t));
    cs_lagr_prefetch_h2d(d_e, n_cells * sizeof(cs_lnum_t));
    cs_lagr_prefetch_h2d(order, n * sizeof(cs_lnum_t));
    cs_lagr_prefetch_h2d(offset, CS_LAGR_N_ATTRIBUTES * sizeof(int));
    _update_cells_incr(ctx, sc, n_cells, cell_s, d_e, src);
  }

  if (n_host_cells > 0) {
    cs_dispatch_context ctx_h;
    ctx_h.set_use_gpu(false);
    _update_cells_incr(ctx_h, sc, n_cells, cell_s, h_e, src);
  }

  _stat_dispatch_means_done(sc, ts);

  CS_FREE(h_e);
  CS_FREE(d_e);
  CS_FREE(offset);
  CS_FREE(order);
  CS_FREE(cell_e);
  CS_FREE(cell_s);
  CS_FREE(_sc);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Define a particle-based statistic.
 *
 * If dimension > 1, the val array is interleaved
 *
 * \param[in]  name           statistics base name
 * \param[in]  location_id    id of associated mesh location
 * \param[in]  stat_type      predefined statistics type, or -1
 * \param[in]  m_type         moment type
 * \param[in]  class_id       particle class id, or 0 for all
 * \param[in]  dim            dimension associated with element data
 * \param[in]  component_id   attribute component id, or < 0 for all
 * \param[in]  data_func      pointer to function to compute statistics
 *                            (if stat_type < 0)
 * \param[in]  data_input     associated input
 * \param[in]  w_data_func    pointer to function to compute weight
 *                            (if nullptr, statistic weight assumed)
 * \param[in]  w_data_input   associated input for w_data_func
 * \param[in]  nt_start       starting time step (or -1 to use t_start,
 *                            0 to use idstnt)
 * \param[in]  t_start        starting time
 * \param[in]  restart_mode   behavior in case of restart (reset,
 *                            automatic, or strict)
 *
 * \return id of new moment in case of success, -1 in case of error.
 */
/*----------------------------------------------------------------------------*/

int
cs_lagr_stat_particle_define(const char                *name,
                             int                        location_id,
                             int                        stat_type,
                             cs_lagr_stat_moment_t      m_type,
                             int                        class_id,
                             int                        dim,
                             int                        component_id,
                             cs_lagr_moment_p_data_t   *data_func,
                             void                      *data_input,
                             cs_lagr_moment_p_data_t   *w_data_func,
                             void                      *w_data_input,
                             int                        nt_start,
                             double                     t_start,
                             cs_lagr_stat_restart_t     restart_mode)
{
  return  _stat_moment_define(name,
                              location_id,
                              stat_type,
                              CS_LAGR_STAT_GROUP_PARTICLE,
                              m_type,
                              class_id,
                              dim,
                              component_id,
                              data_func,    /* p_data_func */
                              nullptr,         /* e_data_func */
                              nullptr,         /* m_data_func */
                              data_input,
                              w_data_func,  /* w_p_data_func */
                              nullptr,         /* w_e_data_func */
                              nullptr,         /* w_m_data_func */
                              w_data_input,
                              nt_start,
                              t_start,
                              restart_mode);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Define an event-based statistic.
 *
 * If dimension > 1, the val array is interleaved
 *
 * \param[in]  name           statistics base name
 * \param[in]  location_id    id of associated mesh location
 * \param[in]  stat_type      predefined statistics type, or -1
 * \param[in]  stat_group     statistics group (event type)
 * \param[in]  m_type         moment type
 * \param[in]  class_id       particle class id, or 0 for all
 * \param[in]  dim            dimension associated with element data
 * \param[in]  component_id   attribute component id, or < 0 for all
 * \param[in]  data_func      pointer to function to compute statistics
 *                            (if stat_type < 0)
 * \param[in]  data_input     associated input
 * \param[in]  w_data_func    pointer to function to compute weight
 *                            (if nullptr, statistic weight assumed)
 * \param[in]  w_data_input   associated input for w_data_func
 * \param[in]  nt_start       starting time step (or -1 to use t_start,
 *                            0 to use idstnt)
 * \param[in]  t_start        starting time
 * \param[in]  restart_mode   behavior in case of restart (reset,
 *                            automatic, or strict)
 *
 * \return id of new moment in case of success, -1 in case of error.
 */
/*----------------------------------------------------------------------------*/

int
cs_lagr_stat_event_define(const char                *name,
                          int                        location_id,
                          int                        stat_type,
                          cs_lagr_stat_group_t       stat_group,
                          cs_lagr_stat_moment_t      m_type,
                          int                        class_id,
                          int                        dim,
                          int                        component_id,
                          cs_lagr_moment_e_data_t   *data_func,
                          void                      *data_input,
                          cs_lagr_moment_e_data_t   *w_data_func,
                          void                      *w_data_input,
                          int                        nt_start,
                          double                     t_start,
                          cs_lagr_stat_restart_t     restart_mode)
{
  return  _stat_moment_define(name,
                              location_id,
                              stat_type,
                              stat_group,
                              m_type,
                              class_id,
                              dim,
                              component_id,
                              nullptr,         /* p_data_func */
                              data_func,    /* e_data_func */
                              nullptr,         /* m_data_func */
                              data_input,
                              nullptr,         /* w_p_data_func */
                              w_data_func,     /* w_e_data_func */
                              nullptr,         /* w_m_data_func */
                              w_data_input,
                              nt_start,
                              t_start,
                              restart_mode);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Define mesh-based statistic based on particles or particle events.
 *
 * This type of statistic is reinitialized and evaluated during each time step,
 * but may be computed incrementally when based on particle events, so the
 * associated data function must uptate the statistics without reinitializing
 * them at each call.
 *
 * As this type of statistic does not need to keep state between time steps,
 * it is ignored by the Lagrangian statistics checkpoint/restart mechanism.
 *
 * If dimension > 1, the val array is interleaved
 *
 * \param[in]  name           statistics base name
 * \param[in]  location_id    id of associated mesh location
 * \param[in]  stat_group     statistics group (particle or event)
 * \param[in]  class_id       particle class id, or 0 for all
 * \param[in]  dim            dimension associated with element data
 * \param[in]  data_func      pointer to function to compute statistics
 * \param[in]  data_input     associated input
 * \param[in]  nt_start       starting time step (or -1 to use t_start,
 *                            0 to use idstnt)
 * \param[in]  t_start        starting time
 *
 * \return id of new moment in case of success, -1 in case of error.
 */
/*----------------------------------------------------------------------------*/

int
cs_lagr_stat_mesh_define(const char                *name,
                         int                        location_id,
                         cs_lagr_stat_group_t       stat_group,
                         int                        class_id,
                         int                        dim,
                         cs_lagr_moment_m_data_t   *data_func,
                         void                      *data_input,
                         int                        nt_start,
                         double                     t_start)
{
  if (data_func == nullptr)
    bft_error(__FILE__, __LINE__, 0,
              _("The '%s' argument to %s must not be nullptr."),
              "data_func", __func__);

  int ms_id = _find_or_add_mesh_stat(location_id,
                                     class_id,
                                     stat_group,
                                     dim,
                                     data_func,
                                     data_input,
                                     nt_start,
                                     t_start);

  cs_lagr_mesh_stat_t *ms = _lagr_mesh_stats + ms_id;

  /* Define field if this is a new statistic */

  if (ms->f_id < 0) {

    char _name[64];

    _class_name(name, class_id, _name);

    /* matching field */

    cs_field_t  *f
      = _cs_lagr_moment_associate_field(_name, location_id, dim, false);

    ms->f_id = f->id;

  }

  return ms_id;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Define a particle weight type statistic.
 *
 * Weights are automatically associated to general statitistics, but defining
 * them explicitely allows activation of standard logging and postprocessing
 * for those weights, as well as defining specific weights.
 *
 * \param[in]  name           statistics base name
 * \param[in]  location_id    id of associated mesh location
 * \param[in]  stat_group     statistics group (particle or event)
 * \param[in]  class_id       particle class id, or 0 for all
 * \param[in]  p_data_func    pointer to function to compute particle weight
 *                            (if nullptr, statistic weight assumed)
 * \param[in]  e_data_func    pointer to function to compute event weight
 *                            (if nullptr, statistic weight assumed)
 * \param[in]  data_input     associated input for data_func
 * \param[in]  nt_start       starting time step (or -1 to use t_start,
 *                            0 to use idstnt)
 * \param[in]  t_start        starting time
 * \param[in]  restart_mode   behavior in case of restart (reset,
 *                            automatic, or strict)
 *
 * \return id of new moment in case of success, -1 in case of error.
 */
/*----------------------------------------------------------------------------*/

int
cs_lagr_stat_accumulator_define(const char                *name,
                                int                        location_id,
                                cs_lagr_stat_group_t       stat_group,
                                int                        class_id,
                                cs_lagr_moment_p_data_t   *p_data_func,
                                cs_lagr_moment_e_data_t   *e_data_func,
                                void                      *data_input,
                                int                        nt_start,
                                double                     t_start,
                                cs_lagr_stat_restart_t     restart_mode)
{
  int wa_location_id = location_id;

  int prev_wa_id = -1;
  int _nt_start = nt_start;
  double _t_start = t_start;

  const cs_time_step_t  *ts = cs_glob_time_step;

  /* If this is the first moment to be defined, ensure
     restart data is read if available */

  if (_restart_info_checked == false)
    _restart_info_read();

  /* Find matching restart data if required, and adjust accumulator
     info if moment should be restarted, or if available data does
     not match and we do not require exact mode. */

  if (_restart_info != nullptr) {

    int prev_id = _check_restart(name,
                                 ts,
                                 _restart_info,
                                 location_id,
                                 wa_location_id,
                                 1,  /* dim */
                                 -1, /* no moment type */
                                 -1,
                                 stat_group,
                                 class_id,
                                 &_nt_start,
                                 &_t_start,
                                 restart_mode);

    if (prev_id > -1)
      prev_wa_id = _restart_info->wa_id[prev_id];

  }

  if (_nt_start < 0 && _t_start < 0)
    bft_error(__FILE__, __LINE__, 0,
              _("Lagrangian statistics definition for \"%s\" is inconsistent:\n"
                " either starting time step or physical time must be >= 0."),
              name);

  /* Find or define matching weight accumulator info */

  const int wa_id = _find_or_add_wa(p_data_func,  /* p_data_func */
                                    e_data_func,  /* e_data_func */
                                    nullptr,         /* m_data_func */
                                    data_input,
                                    stat_group,
                                    class_id,
                                    wa_location_id,
                                    _nt_start,
                                    _t_start,
                                    (nt_start == 0) ? 1 : 0,
                                    prev_wa_id);

  /* Ensure matching field exists and has appropriate settings */

  bool have_previous = stat_group > CS_LAGR_STAT_GROUP_PARTICLE ? true : false;

  if (location_id > CS_MESH_LOCATION_NONE) {
    cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + wa_id;
    if (mwa->f_id < 0) {
      cs_field_t *f
        = _cs_lagr_moment_associate_field(name, location_id, 1, have_previous);
      mwa->f_id = f->id;
    }
    else
      _cs_lagr_moment_associate_field(name, location_id, 1, have_previous);
  }

  return wa_id;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Define a time moment associated to particle statistics.
 *
 * This is similar to general time moments (see \ref cs_time_moment.cpp),
 * with restart, logging, and unsteady reinitialization behavior
 * aligned with other particle statistics.
 *
 * Time moments must be based on values available at the end of each
 * time step, so they cannot be based directly on events (though they
 * can be based on fields defined through \ref cs_lagr_stat_mesh_define,
 * as the matching event-based fields will be updated first).
 *
 * If dimension > 1, the val array is interleaved
 *
 * \param[in]  name           statistics base name
 * \param[in]  location_id    id of associated mesh location
 * \param[in]  stat_type      predefined statistics type, or -1
 * \param[in]  m_type         moment type
 * \param[in]  class_id       particle class id, or 0 for all
 * \param[in]  dim            dimension associated with element data
 * \param[in]  component_id   attribute component id, or < 0 for all
 * \param[in]  data_func      pointer to function to compute statistics
 *                            (if stat_type < 0)
 * \param[in]  data_input     associated input
 * \param[in]  nt_start       starting time step (or -1 to use t_start,
 *                            0 to use idstnt)
 * \param[in]  t_start        starting time
 * \param[in]  restart_mode   behavior in case of restart (reset,
 *                            automatic, or strict)
 *
 * \return id of new moment in case of success, -1 in case of error.
 */
/*----------------------------------------------------------------------------*/

int
cs_lagr_stat_time_moment_define(const char                *name,
                                int                        location_id,
                                int                        stat_type,
                                cs_lagr_stat_moment_t      m_type,
                                int                        class_id,
                                int                        dim,
                                int                        component_id,
                                cs_lagr_moment_m_data_t   *data_func,
                                void                      *data_input,
                                int                        nt_start,
                                double                     t_start,
                                cs_lagr_stat_restart_t     restart_mode)
{
  /* Even if the field whose moment is computed is event-based,
     we consider this to be in the particles group, so that the update
     will be handled in that same group, after all event-based fields
     have been updated. */

  return _stat_moment_define(name,
                             location_id,
                             stat_type,
                             CS_LAGR_STAT_GROUP_PARTICLE, /* always */
                             m_type,
                             class_id,
                             dim,
                             component_id,
                             nullptr,                 /* p_data_func */
                             nullptr,                 /* e_data_func */
                             data_func,               /* m_data_func */
                             data_input,
                             nullptr,                 /* w_p_data_func */
                             nullptr,                 /* w_e_data_func */
                             _unit_value_m_elts,      /* w_m_data_func */
                             nullptr,                 /* w_data_input */
                             nt_start,
                             t_start,
                             restart_mode);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Activate Lagrangian statistics for a given statistics type.
 *
 * This function is ignored if called after \ref cs_lagr_stat_initialize.
 *
 * \param[in]  stat_type   particle statistics type
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_stat_activate(int  stat_type)
{
  const int n_stat_types = _n_stat_types();

  const int attr_id = cs_lagr_stat_type_to_attr_id(stat_type);

  if (attr_id > -1)
    cs_lagr_particle_attr_in_range(attr_id);
  else if (stat_type < 0)
    return;

  /* Setup flag if not already done */

  if (_base_stat_activate == nullptr) {
    CS_MALLOC(_base_stat_activate, n_stat_types, int);
    for (int i = 0; i < n_stat_types; i++)
      _base_stat_activate[i] = -1;
  }

  int level = 3;

  if (stat_type < CS_LAGR_STAT_IMPACT_ANGLE) { /* TODO keep this updated */
    switch(stat_type) {
    case CS_LAGR_STAT_CUMULATIVE_WEIGHT:
    case CS_LAGR_STAT_E_CUMULATIVE_WEIGHT:
      level = 1;
      break;
    case CS_LAGR_STAT_MASS_FLUX:
    case CS_LAGR_STAT_RESUSPENSION_MASS_FLUX:
    case CS_LAGR_STAT_FOULING_MASS_FLUX:
      level = 1;
      break;
    default:
      level = 2;
    }
  }

  _base_stat_activate[stat_type] = level;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Activate time moment for some predefined Lagrangian statistics types.
 *
 * By default, statistics such as mass flows are based on a current time step,
 * and time moments are not computed by default. This function allows forcing
 * the associated moment level so that it is computed also.
 *
 * Note that requesting a higher order moment will automatically include lower
 * order moments, so activating the variance also activates the mean.
 *
 * \param[in]  stat_type   particle statistics type
 * \param[in]  moment      associated time moment level
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_stat_activate_time_moment(int                    stat_type,
                                  cs_lagr_stat_moment_t  moment)
{
  const int attr_id = cs_lagr_stat_type_to_attr_id(stat_type);

  if (attr_id > -1)
    cs_lagr_particle_attr_in_range(attr_id);
  else if (stat_type < 0)
    return;

  cs_lagr_stat_activate(stat_type);

  int level = (moment >= CS_LAGR_MOMENT_VARIANCE) ? 3 : 2;
  _base_stat_activate[stat_type] = cs::max(_base_stat_activate[stat_type],
                                           level);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Deactivate Lagrangian statistics for a given statistics type.
 *
 * This function is ignored if called after \ref cs_lagr_stat_initialize.
 *
 * \param[in]  stat_type   particle statistics type
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_stat_deactivate(int  stat_type)
{
  const int attr_id = cs_lagr_stat_type_to_attr_id(stat_type);

  if (attr_id > -1)
    cs_lagr_particle_attr_in_range(attr_id);
  else if (stat_type < 0 || stat_type >= _n_stat_types())
    return;

  if (_base_stat_activate != nullptr)
    _base_stat_activate[stat_type] = 0;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Activate Lagrangian statistics for a given particle attribute.
 *
 * This function is ignored if called after \ref cs_lagr_stat_initialize.
 *
 * \param[in]  attr_id   particle attribute id
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_stat_activate_attr(int  attr_id)
{
  cs_lagr_stat_activate(cs_lagr_stat_type_from_attr_id(attr_id));
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Deactivate Lagrangian statistics for a given particle attribute.
 *
 * This function is ignored if called after \ref cs_lagr_stat_initialize.
 *
 * \param[in]  attr_id   particle attribute id
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_stat_deactivate_attr(int  attr_id)
{
  cs_lagr_stat_deactivate(cs_lagr_stat_type_from_attr_id(attr_id));
}

/*---------------------------------------------------------------------------*/
/*!
 * \brief Return statistics type associated with a given particle
 *        attribute id.
 *
 * \param[in]  attr_id  particle  attribute id
 *
 * \return  associated  particle statistics type id
 */
/*---------------------------------------------------------------------------*/

int
cs_lagr_stat_type_from_attr_id(int attr_id)
{
  cs_lagr_particle_attr_in_range(attr_id);

  return (attr_id + CS_LAGR_STAT_ATTR);
}

/*---------------------------------------------------------------------------*/
/*!
 * \brief Return attribute id associated with a given statistics type.
 *
 * \param[in]   stat_type     particle statistics type
 *
 * \return attribute id, or -1 if not applicable
 */
/*---------------------------------------------------------------------------*/

int
cs_lagr_stat_type_to_attr_id(int  stat_type)
{
  int attr_id = -1;

  if (stat_type >= CS_LAGR_STAT_ATTR)
    attr_id = stat_type - CS_LAGR_STAT_ATTR;

  return attr_id;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Determine a basic statistic type by its base name.
 *
 * \param[in]  name  particle statistics base name (without class id)
 *
 * \return  matching stat type id, or -1 if not found
 */
/*----------------------------------------------------------------------------*/

int
cs_lagr_stat_type_by_name(const char  *name)
{
  if (name == nullptr)
    return -1;

  int attr;

  const char *_name = name;

  if (strncmp(name, "mean_", 5) == 0)
    _name = name + 5;
  else if (strncmp(name, "var_", 4) == 0)
    _name = name + 4;

  /* Check for specific statistical attributes first */

  for (attr = 0; attr < CS_LAGR_STAT_ATTR; attr++) {
    if (strcmp(_name, _lagr_stat_names[attr]) == 0)
      return attr;
  }

  /* Check for particle attributes second */

  if (strncmp(_name, "particle_", 9) != 0)
    return -1;

  _name += 9;

  for (attr = 0; attr < CS_LAGR_N_ATTRIBUTES; attr++) {
    if (strcmp(_name, cs_lagr_attribute_name[attr]) == 0)
      return CS_LAGR_STAT_ATTR + attr;
  }

  /* Special case for multi-layer attributes */

  cs_lagr_attribute_t attrs[] = {CS_LAGR_TEMPERATURE, CS_LAGR_COAL_MASS,
                                 CS_LAGR_COKE_MASS, CS_LAGR_COAL_DENSITY};
  for (int i = 0; i < 4; i++) {
    attr = attrs[i];
    if (strncmp(_name,
                cs_lagr_attribute_name[attr],
                strlen(cs_lagr_attribute_name[attr])) == 0)
      return CS_LAGR_STAT_ATTR + attr;
  }

  return -1;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Map time step values array for Lagrangian statistics.
 *
 * If this function is not called, the field referenced by field pointer
 * CS_F_(dt) will be used instead.
 *
 * \param[in]   dt   pointer to time step values array
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_stat_map_cell_dt(const cs_real_t  *dt)
{
  _p_dt = dt;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Lagrangian statistics initialization.
 *
 * Statistics activated or deactivated by previous calls to
 * \ref cs_lagr_stat_activate, \ref cs_lagr_stat_deactivate,
 * \ref cs_lagr_stat_activate_attr, and \ref cs_lagr_stat_deactivate_attr
 * will be initialized here.
 *
 * Restart info will be used after to fill in the moments structure
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_stat_initialize(void)
{
  cs_lagr_extra_module_t *extra_i = cs_get_lagr_extra_module();
  cs_lagr_extra_module_t *extra = extra_i;
  int n_phases = extra->n_phases;
  const cs_lagr_attribute_map_t *p_am = cs_lagr_particle_get_attr_map();
  const cs_lagr_stat_options_t *stat_options = cs_glob_lagr_stat_options;
  cs_lagr_stat_restart_t restart_mode = (stat_options->isuist) ?
    CS_LAGR_MOMENT_RESTART_AUTO : CS_LAGR_MOMENT_RESTART_RESET;

  /* Automatic initializations based on deprecated structure members */

  cs_lagr_model_t *lagr_model = cs_glob_lagr_model;

  if (   lagr_model->physical_model != CS_LAGR_PHYS_COAL
      || lagr_model->fouling < 1) {
    cs_lagr_stat_deactivate(CS_LAGR_STAT_FOULING_CUMULATIVE_WEIGHT);
    cs_lagr_stat_deactivate(CS_LAGR_STAT_FOULING_MASS_FLUX);
    cs_lagr_stat_deactivate(CS_LAGR_STAT_FOULING_DIAMETER);
    cs_lagr_stat_deactivate(CS_LAGR_STAT_FOULING_COKE_FRACTION);
  }

  /* Automatic initializations based on physical options */

  _init_vars_attribute();

  /* init moments */
  char name[64];

  if (_base_stat_activate != nullptr) {

    cs_lagr_stat_group_t  stat_group = CS_LAGR_STAT_GROUP_PARTICLE;

    for (int class_id = 0;
         class_id < cs_glob_lagr_model->n_stat_classes + 1;
         class_id++) {

      for (int stat_type = 0; stat_type < _n_stat_types(); stat_type++) {

        if (_base_stat_activate[stat_type] <= 0)
          continue;

        /* skip boundary statistics */
        if (   stat_type >= CS_LAGR_STAT_E_CUMULATIVE_WEIGHT
            && stat_type < CS_LAGR_STAT_ATTR)
          continue;

        /* Special case for cumulative weights */
        if (stat_type == CS_LAGR_STAT_CUMULATIVE_WEIGHT) {
          _class_name("particle_cumulative_weight", class_id, name);
          cs_lagr_stat_accumulator_define(name,
                                          CS_MESH_LOCATION_CELLS,
                                          stat_group,
                                          class_id,
                                          nullptr,
                                          nullptr,
                                          nullptr,
                                          0,
                                          -1,
                                          restart_mode);
          continue;
        }

        int dim = 1;

        int attr_id = cs_lagr_stat_type_to_attr_id(stat_type);

        if (   attr_id == CS_LAGR_VELOCITY
            || attr_id == CS_LAGR_COORDS
            || attr_id == CS_LAGR_VELOCITY_SEEN
            || attr_id == CS_LAGR_TURB_STATE_1
            || attr_id == CS_LAGR_PRED_VELOCITY
            || attr_id == CS_LAGR_PRED_VELOCITY_SEEN
            || attr_id == CS_LAGR_ORIENTATION
            || attr_id == CS_LAGR_QUATERNION
            || attr_id == CS_LAGR_RADII
            || attr_id == CS_LAGR_ANGULAR_VEL)
          dim = 3;
        else if (attr_id == CS_LAGR_SHAPE_PARAM
            || attr_id == CS_LAGR_EULER)
          dim = 4;
        else if (attr_id == CS_LAGR_VELOCITY_SEEN_VELOCITY_COV)
          dim = 9;

        for (int i_m_type = CS_LAGR_MOMENT_MEAN;
            i_m_type <= CS_LAGR_MOMENT_VARIANCE;
            i_m_type++) {
          cs_lagr_stat_moment_t m_type =
            static_cast<cs_lagr_stat_moment_t>(i_m_type);

          if (_base_stat_activate[stat_type] < i_m_type + 2)
            continue;

          if (stat_type == CS_LAGR_STAT_VOLUME_FRACTION) {

            cs_lagr_stat_time_moment_define
              (_lagr_stat_names[stat_type],
               CS_MESH_LOCATION_CELLS,
               stat_type,
               m_type,
               class_id,
               dim,
               -1,                   /* component_id, */
               _vol_fraction,        /* data_func */
               nullptr,              /* data_input */
               0,
               -1,
               restart_mode);

          }

          else if (attr_id > -1) {

            name[0] = '\0';

            int n_comp = p_am->count[0][attr_id];

            if (n_comp == dim) {
              cs_lagr_stat_particle_define(name,
                                           CS_MESH_LOCATION_CELLS,
                                           stat_type,
                                           m_type,
                                           class_id,
                                           dim,
                                           -1,      /* component_id, */
                                           nullptr,    /* data_func */
                                           nullptr,    /* data_input */
                                           nullptr,    /* w_data_func */
                                           nullptr,    /* w_data_input */
                                           0,
                                           -1,
                                           restart_mode);
            } else {
              if (attr_id == CS_LAGR_VELOCITY_SEEN
                  || attr_id == CS_LAGR_PRED_VELOCITY_SEEN
                  || attr_id == CS_LAGR_VELOCITY_SEEN_VELOCITY_COV) {
                for (int phase_id = 0; phase_id < n_phases; phase_id ++) {
                  /* On change le nom pour qu'il tienne compte de la phase porteuse */
                  sprintf(name, "%d", phase_id);

                  /* We hide the carrier phase number in component_id
                   * In practice: component_id = -carrier_phase - 1
                   * This helps creating all the required moment */
                  cs_lagr_stat_particle_define(name,
                                               CS_MESH_LOCATION_CELLS,
                                               stat_type,
                                               m_type,
                                               class_id,
                                               dim,
                                               - phase_id - 1, /* component_id */
                                               nullptr,        /* data_func */
                                               nullptr,        /* data_input */
                                               nullptr,        /* w_data_func */
                                               nullptr,        /* w_data_input */
                                               0,
                                               -1,
                                               restart_mode);
                }
              } else {
                for (int c_id = 0; c_id < n_comp; c_id++)
                  cs_lagr_stat_particle_define(name,
                                               CS_MESH_LOCATION_CELLS,
                                               stat_type,
                                               m_type,
                                               class_id,
                                               1,       /* dim */
                                               c_id,
                                               nullptr,    /* data_func */
                                               nullptr,    /* data_input */
                                               nullptr,    /* w_data_func */
                                               nullptr,    /* w_data_input */
                                               0,
                                               -1,
                                               restart_mode);
              }
            }

          }

        }

      }

    }

  }

  /* Also handle boundary / tracking events */

  _event_stat_initialize();

  /* Now ensure fields are created for all moments
     (as this should only concern automatically created
     means when variances need them; the field dimension
     and moment dimension are identical). */

  for (int i = 0; i < _n_lagr_moments; i++) {
    cs_lagr_moment_t *mt = _lagr_moments + i;
    if (mt->f_id < 0) {
      cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + mt->wa_id;
      bool have_previous = mwa->group > CS_LAGR_STAT_GROUP_PARTICLE ? true : false;
      cs_field_t *f
        = cs_field_create(mt->name,
                          CS_FIELD_POSTPROCESS | CS_FIELD_ACCUMULATOR,
                          mt->location_id,
                          mt->dim,
                          have_previous);
      mt->f_id = f->id;
      CS_FREE(mt->name);
    }
  }

  /* Activation status not needed after this stage */

  CS_FREE(_base_stat_activate);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Indicate if a given statistics type has active statistics.
 *
 * \param[in]  group   event group to update
 *
 * \return true if statistics are active for the given group
 */
/*----------------------------------------------------------------------------*/

bool
cs_lagr_stat_is_active( cs_lagr_stat_group_t   group)
{
  bool retval = false;
  if (group >= 0 && group < CS_LAGR_STAT_GROUP_N_GROUPS)
    retval = _is_active[group];

  return retval;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Read particle statistics restart info if needed.
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_stat_restart_read(void)
{
  if (_restart_info != nullptr) {
    /* ensure correct particle attribute is associated with statistics number */
    if (cs_glob_lagr_stat_options->isuist == 1)
      _cs_lagr_moment_restart_read();
    _restart_info_free();
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Prepare particle statistics for a given time step.
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_stat_prepare(void)
{
  /* if unsteady statistics, reset event-based moments,
     copying values to those of the previous time step */

  const cs_time_step_t  *ts = cs_glob_time_step;
  /* if unsteady statistics, reset stats, wa, and durations */
  if (   (   cs_glob_lagr_time_scheme->isttio == 0
          || (   cs_glob_lagr_time_scheme->isttio == 1
              && ts->nt_cur <= cs_glob_lagr_stat_options->nstist))
      && cs_glob_lagr_time_scheme->cell_wise_integ == 1)
    _cs_lagr_stat_reset_unsteady(CS_LAGR_STAT_GROUP_PARTICLE, ts);

  bool reset_stats = false;
  if (   cs_glob_lagr_time_scheme->isttio == 0
      || (   cs_glob_lagr_time_scheme->isttio == 1
          && ts->nt_cur <= cs_glob_lagr_stat_options->nstist))
    reset_stats = true;

  /* Determine when weight accumulators become active
     (an accumulation starting at the current time step starts at the
     beginning of this time step; ts->t_prev is the restart time) */

  const double t_step_start = ts->t_cur - ts->dt[0];

  for (int i = 0; i < _n_lagr_moments_wa; i++) {
    cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + i;

    if (   mwa->nt_start == 0
        && cs_glob_lagr_stat_options->idstnt <= ts->nt_cur) {
      mwa->nt_start = ts->nt_cur;
      mwa->t_start = t_step_start;
    }
    else if (mwa->t_start < 0. && mwa->nt_start <= ts->nt_cur) {
      if (mwa->nt_start <= ts->nt_prev)
        mwa->t_start = ts->t_prev;
      else
        mwa->t_start = t_step_start;
    }
    else if (mwa->nt_start < 0 && mwa->t_start <= ts->t_cur)
      mwa->nt_start = ts->nt_cur;

    if (   mwa->nt_start <= ts->nt_cur
        && mwa->group < CS_LAGR_STAT_GROUP_N_GROUPS)
      _is_active[mwa->group] = true;

    /* if cell_wise_integ reset particle moment and weight accumulator */
    if ( cs_glob_lagr_time_scheme->cell_wise_integ == 1) {
      if (   mwa->group != CS_LAGR_STAT_GROUP_PARTICLE
          || mwa->nt_start > ts->nt_cur) {

        for (int j = 0; j < _n_lagr_moments; j++) {

          cs_lagr_moment_t *mt = _lagr_moments + j;
          _ensure_init_moment(mt);
          if (mt->m_data_func == nullptr)
            mt->nt_cur = ts->nt_cur;
        }
        continue;
      }
      /* Here, only active accumulators are considered */

      _ensure_init_wa(mwa);
    }

  }

  for (int i = 0; i < _n_lagr_moments; i++) {

    cs_lagr_moment_t *mt = _lagr_moments + i;
    cs_field_t *f = cs_field_by_id(mt->f_id);

    if (f->n_time_vals > 1)
      cs_field_current_to_previous(f);
  }

  if (reset_stats)
    _cs_lagr_stat_reset_unsteady(CS_LAGR_STAT_GROUP_TRACKING_EVENT,
                                 ts);

  /* Preparation for mesh-based statistics */

  for (int i = 0; i < _n_lagr_mesh_stats; i++) {
    cs_lagr_mesh_stat_t *ms = _lagr_mesh_stats + i;
    _prepare_mesh_stat(ms);
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Update particle statistics for a given time step.
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_stat_update(void)
{
  CS_PROFILE_FUNC_RANGE();

  int t_top_id
    = cs_timer_stats_switch(cs_timer_stats_id_by_name("lagr_statistics_stage"));

  /* Update statistics for events first */

  cs_lagr_event_set_t *bi_events = cs_lagr_event_set_boundary_interaction();

  if (bi_events != nullptr) {
    cs_lagr_stat_update_event(bi_events,
                              CS_LAGR_STAT_GROUP_TRACKING_EVENT);
    bi_events->n_events = 0;
  }

  const cs_time_step_t  *ts = cs_glob_time_step;

  /* if unsteady statistics and no cell_wise_integ,
   * reset stats, wa, and durations */
  if (   (   cs_glob_lagr_time_scheme->isttio == 0
          || (   cs_glob_lagr_time_scheme->isttio == 1
              && ts->nt_cur <= cs_glob_lagr_stat_options->nstist))
      && cs_glob_lagr_time_scheme->cell_wise_integ == 0)
    _cs_lagr_stat_reset_unsteady(CS_LAGR_STAT_GROUP_PARTICLE, ts);

  /* First, update mesh-based statistics */
  _cs_lagr_stat_update_mesh_stats(ts);

  if (cs_glob_lagr_time_scheme->cell_wise_integ == 0) {
    for (int wa_id = 0; wa_id < _n_lagr_moments_wa; wa_id++) {

      cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + wa_id;

      /* Check if accumulator and associated moments are active here */

      if (   mwa->group != CS_LAGR_STAT_GROUP_PARTICLE
          || mwa->nt_start > ts->nt_cur)
        continue;
      /* Here, only active accumulators are considered */

      _ensure_init_wa(mwa);

      for (int m_type = CS_LAGR_MOMENT_VARIANCE;
           m_type >= (int)CS_LAGR_MOMENT_MEAN;
           m_type--) {

        for (int i = 0; i < _n_lagr_moments; i++) {

          cs_lagr_moment_t *mt = _lagr_moments + i;

          if (   (int)mt->m_type == m_type
              && mt->wa_id == wa_id
              && mwa->nt_start > -1
              && mwa->nt_start <= ts->nt_cur) {

            _ensure_init_moment(mt);

          }
        }
      }
    }

    cs_lagr_particle_set_t& p_set = cs_lagr_get_particle_set_ref();
    /* Increment statistics over whole integration time */
    if (! _update_all_incr_dispatch(p_set, ts)) {
      for (cs_lnum_t p_id = 0; p_id < p_set.n_particles; p_id ++)
        cs_lagr_stat_update_all_incr(p_set, p_id, 1.);
    }
  }
  /* Case where data is mesh-based */
  /*-------------------------------*/
  _cs_lagr_stat_update_all_mesh_moments();

  /* Update current time step for active event moments */

  _cs_lagr_stat_set_active_event_time(CS_LAGR_STAT_GROUP_TRACKING_EVENT,
                                      ts->nt_cur-1);

  if (t_top_id > -1)
    cs_timer_stats_switch(t_top_id);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Update event-based moment accumulators.
 *
 * Partial updates are allowed, so as to balance memory cost for storing
 * events and repetition of mesh-location-based weigh updates.
 *
 * \param[in]  events  pointer to event set
 * \param[in]  group   event group to update
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_stat_update_event(cs_lagr_event_set_t   *events,
                          cs_lagr_stat_group_t   group)
{
  const cs_time_step_t  *ts = cs_glob_time_step;
  cs_lagr_particle_set_t& p_set = cs_lagr_get_particle_set_ref();
  const cs_real_t *dt_val = _dt_val();
  cs_lnum_t dt_mult = (cs_glob_time_step->is_local) ? 1 : 0;

  /* First, update mesh-based statistics */

  for (int ms_id = 0; ms_id < _n_lagr_mesh_stats; ms_id++) {

    cs_lagr_mesh_stat_t *ms = _lagr_mesh_stats + ms_id;

    /* Check if statistic matches group and is active */

    if (ms->group != group || ms->nt_start > ts->nt_cur)
      continue;

    cs_field_t *f = cs_field_by_id(ms->f_id);
    cs_real_t *restrict val = f->val;

    ms->m_data_func(ms->data_input, events, f->location_id, ms->class_id, val);

  }

  /* Outer loop in weight accumulators, to avoid recomputing weights
     too many times */

  for (int wa_id = 0; wa_id < _n_lagr_moments_wa; wa_id++) {

    cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + wa_id;

    /* Check if accumulator and associated moments are active here */

    if (   mwa->group != group
        || mwa->nt_start > ts->nt_cur)
      continue;

    /* Here, only active accumulators are considered */

    _ensure_init_wa(mwa);
    cs_real_t *g_wa_sum = _mwa_val(mwa);

    const cs_lnum_t n_w_elts = cs_mesh_location_get_n_elts(mwa->location_id)[0];

    /* Local weight array allocation */

    cs_real_t *restrict l_wa_sum = nullptr;

    /* Compute mesh-based weight now if applicable
       (possibly sharing it across moments) */

    cs_real_t m_w0[1];
    cs_real_t *restrict m_weight = _compute_current_weight_m(mwa, dt_val, m_w0);

    /* Loop on variances first, then means */

    for (int m_type = CS_LAGR_MOMENT_VARIANCE;
         m_type >= (int)CS_LAGR_MOMENT_MEAN;
         m_type--) {

      for (int i = 0; i < _n_lagr_moments; i++) {

        cs_lagr_moment_t *mt = _lagr_moments + i;

        if (   (int)mt->m_type == m_type
            && mt->wa_id == wa_id
            && mwa->nt_start > -1
            && mwa->nt_start <= ts->nt_cur
            && mt->nt_cur < ts->nt_cur) {

          int attr_id = cs_lagr_stat_type_to_attr_id(mt->stat_type);

          /* Copy weight sum content to a local array
             for every new moment inside the current class */

          if (m_weight == nullptr && l_wa_sum == nullptr)
            CS_MALLOC(l_wa_sum, n_w_elts, cs_real_t);

          for (cs_lnum_t j = 0; j < n_w_elts; j++)
            l_wa_sum[j]= g_wa_sum[j];

          assert(mt->m_data_func == nullptr); /* Data should be event-based */

          cs_field_t *f = cs_field_by_id(mt->f_id);

          if (f->vals[0] == nullptr) {
            cs_field_allocate_values(f);
            cs_field_set_values(f, 0.);
          }

          cs_real_t *restrict val = f->val;

          /* prepare submoment definition */

          cs_lagr_moment_t *mt_mean = nullptr;
          cs_real_t *restrict mean_val = nullptr;

          /* Check if lower moment is defined and attached */

          if (mt->m_type == CS_LAGR_MOMENT_VARIANCE) {
            assert(mt->l_id > -1);
            mt_mean = _lagr_moments + mt->l_id;
            _ensure_init_moment(mt_mean);

            cs_field_t *f_mean = cs_field_by_id(mt_mean->f_id);
            mean_val = f_mean->val;
          }

          cs_real_t *pval = nullptr, *_pval = nullptr;
          if (mt->e_data_func != nullptr) {
            CS_MALLOC(_pval, mt->data_dim, cs_real_t);
            pval = _pval;
          }

          cs_lnum_t location_attr = _location_attr(mt->location_id);
          if (location_attr < 0)
            continue;

          for (cs_lnum_t ev_id = 0; ev_id  < events->n_events; ev_id++) {

            cs_lnum_t id_range[2] = {ev_id, ev_id+1};

            cs_lnum_t elt_id = cs_lagr_events_get_lnum(events,
                                                       ev_id,
                                                       location_attr);

            int p_class = 0;
            if (p_set.p_am->displ[0][CS_LAGR_STAT_CLASS] > 0)
              p_class = cs_lagr_events_get_lnum(events,
                                                ev_id,
                                                CS_LAGR_STAT_CLASS);

            if (elt_id >= 0 && (p_class == mt->class_id || mt->class_id == 0)) {

              /* weight associated to current event */

              cs_real_t p_weight;

              if (mwa->e_data_func == nullptr)
                p_weight = cs_lagr_events_get_real(events,
                                                   ev_id,
                                                   CS_LAGR_STAT_WEIGHT);
              else
                mwa->e_data_func(mwa->data_input,
                                 events,
                                 id_range,
                                 &p_weight);
              p_weight *= dt_val[elt_id*dt_mult];

              if (p_weight < 1e-100)
                continue;

              if (mt->e_data_func == nullptr)
                pval = cs_lagr_events_attr_get_ptr<cs_real_t>(events,
                                                              ev_id,
                                                              attr_id);
              else
                mt->e_data_func(mt->data_input, events, id_range, pval);

              /* update weight sum with new particle weight */
              const cs_real_t wa_sum_n = p_weight + l_wa_sum[elt_id];

              if (mt->m_type == CS_LAGR_MOMENT_VARIANCE) {

                if (mt->dim == 6) { /* variance-covariance matrix */

                  assert(mt->data_dim == 3);

                  double delta[3], delta_n[3], r[3], m_n[3];

                  for (int l = 0; l < 3; l++) {

                    cs_lnum_t jl = elt_id*6 + l;
                    cs_lnum_t jml = elt_id*3 + l;
                    delta[l]   = pval[l] - mean_val[jml];
                    r[l] = delta[l] * (p_weight / wa_sum_n);
                    m_n[l] = mean_val[jml] + r[l];
                    delta_n[l] = pval[l] - m_n[l];
                    val[jl] = (  val[jl]*l_wa_sum[elt_id]
                               + p_weight*delta[l]*delta_n[l]) / wa_sum_n;

                  }

                  /* Covariance terms.
                     Note we could have a symmetric formula using
                     0.5*(delta[i]*delta_n[j] + delta[j]*delta_n[i])
                     instead of
                     delta[i]*delta_n[j]
                     but unit tests in cs_moment_test.c do not seem to favor
                     one variant over the other; we use the simplest one.  */

                  cs_lnum_t j3 = elt_id*6 + 3,
                            j4 = elt_id*6 + 4,
                            j5 = elt_id*6 + 5;

                  val[j3] = (  val[j3]*l_wa_sum[elt_id]
                             + p_weight*delta[0]*delta_n[1]) / wa_sum_n;
                  val[j4] = (  val[j4]*l_wa_sum[elt_id]
                             + p_weight*delta[1]*delta_n[2]) / wa_sum_n;
                  val[j5] = (  val[j5]*l_wa_sum[elt_id]
                             + p_weight*delta[0]*delta_n[2]) / wa_sum_n;

                  /* update mean value */

                  for (cs_lnum_t l = 0; l < 3; l++)
                    mean_val[elt_id*3 + l] += r[l];

                }

                else { /* simple variance */

                  /* new weight for the cell: weight attached to
                     current particle (=dt*weight) plus old weight */

                  const cs_lnum_t dim = mt->dim;

                  for (cs_lnum_t l = 0; l < dim; l++) {

                    double delta = pval[l] - mean_val[elt_id*dim+l];
                    double r = delta * (p_weight / wa_sum_n);
                    double m_n = mean_val[elt_id*dim+l] + r;

                    val[elt_id*dim+l]
                      = (  val[elt_id*dim+l]*l_wa_sum[elt_id]
                         + (p_weight*delta*(pval[l]-m_n))) / wa_sum_n;

                    /* update mean value */

                    mean_val[elt_id*dim+l] += r;

                  }

                }

              }

              else if (mt->m_type == CS_LAGR_MOMENT_MEAN) {

                const cs_lnum_t dim = mt->dim;

                for (cs_lnum_t l = 0; l < dim; l++)
                  val[elt_id*dim+l] +=   (pval[l] - val[elt_id*dim+l])
                                        * p_weight / wa_sum_n;

              } /* End of test if moment is a variance or a mean */

                /* update local weight associated to current moment and class */

              l_wa_sum[elt_id] += p_weight;

            } /* End of test if event is in a cell
                 and if particle class corresponds to moment class */

          } /* end of loop on events */

          CS_FREE(_pval);

          mt->nt_cur = ts->nt_cur;
          if (mt->m_type == CS_LAGR_MOMENT_VARIANCE)
            mt_mean->nt_cur = ts->nt_cur;

        } /* end of test if moment is for the current class */

      } /* End of loop on moment types */

    } /* End of loop on moments */

    /* At end of loop on moments inside a class, update
       global class weight array */

    if (l_wa_sum != nullptr) {
      for (cs_lnum_t i = 0; i < n_w_elts; i++)
        g_wa_sum[i] = l_wa_sum[i];
      CS_FREE(l_wa_sum);
    }
    else if (m_weight != nullptr) {
      _update_wa_m(mwa, m_weight);
      if (m_weight != m_w0)
        CS_FREE(m_weight);
    }
    else if (n_w_elts > 0) { /* Case where accumulator has no moments */

      cs_lnum_t location_attr = _location_attr(mwa->location_id);
      if (location_attr < 0)
        continue;

      for (cs_lnum_t ev_id = 0; ev_id  < events->n_events; ev_id++) {

        cs_lnum_t id_range[2] = {ev_id, ev_id+1};

        cs_lnum_t elt_id = cs_lagr_events_get_lnum(events,
                                                   ev_id,
                                                   location_attr);

        int p_class = 0;
        if (p_set.p_am->displ[0][CS_LAGR_STAT_CLASS] > 0)
          p_class = cs_lagr_events_get_lnum(events,
                                            ev_id,
                                            CS_LAGR_STAT_CLASS);

        if (elt_id >= 0 && (p_class == mwa->class_id || mwa->class_id == 0)) {

          /* weight associated to current event */

          cs_real_t p_weight;

          if (mwa->e_data_func == nullptr)
            p_weight = cs_lagr_events_get_real(events,
                                               ev_id,
                                               CS_LAGR_STAT_WEIGHT);
          else
            mwa->e_data_func(mwa->data_input,
                             events,
                             id_range,
                             &p_weight);
          p_weight *= dt_val[elt_id*dt_mult];

          /* update accumulator weight */

          if (p_weight > 1e-100)
            g_wa_sum[elt_id] += p_weight;

        }

      } /* end of loop on events */

    }

  } /* End of loop on active weight accumulators */

  /* Reset nt_cur of active moments in this group for further partial
     updates */

  _cs_lagr_stat_set_active_event_time(group, ts->nt_cur-1);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Destroy all moments management metadata.
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_stat_finalize(void)
{
  _free_all_moments();
  _free_all_wa();
  _free_all_mesh_stats();

  for (int i = 0; i < 2; i++)
    _is_active[i] = false;

 _restart_info_checked = false;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Log moment definition setup information
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_stat_log_setup(void)
{
  char group_name[64];

  /* Mesh-based statistics */

  if (_n_lagr_mesh_stats > 0)
    cs_log_printf(CS_LOG_SETUP,
                  _("\n"
                    "  Mesh-based statistics\n"
                    "  ---------------------\n"));

  for (int i = 0; i < _n_lagr_mesh_stats; i++) {
    cs_lagr_mesh_stat_t *ms = _lagr_mesh_stats + i;
    _group_name(ms->group, group_name);
    cs_log_printf(CS_LOG_SETUP,
                  _("\n"
                    "  statistic %d\n"
                    "    group: %s\n"
                    "    class_id: %d\n"),
                  i, group_name, ms->class_id);

    const cs_field_t *f = cs_field_by_id(ms->f_id);
    cs_log_printf(CS_LOG_SETUP,
                  _("    field: \"%s\" (%d)\n"),
                  f->name, f->id);
    cs_log_printf(CS_LOG_SETUP,
                  _("    location: %s\n"),
                  cs_mesh_location_get_name(f->location_id));
    _log_setup_start_time(ms->nt_start, ms->t_start, 0);
    if (ms->m_data_func != nullptr)
      cs_log_printf(CS_LOG_SETUP,
                    _("    mesh-based data function\n"));
  }

  /* Weight accumulators */

  if (_n_lagr_moments_wa > 0)
    cs_log_printf(CS_LOG_SETUP,
                  _("\n"
                    "  Lagrangian moment accumulators\n"
                    "  ------------------------------\n"));

  for (int i = 0; i < _n_lagr_moments_wa; i++) {
    cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + i;
    _group_name(mwa->group, group_name);
    cs_log_printf(CS_LOG_SETUP,
                  _("\n"
                    "  accumulator %d\n"
                    "    group: %s\n"
                    "    class_id: %d\n"),
                  i, group_name, mwa->class_id);

    if (mwa->f_id > -1) {
      const cs_field_t *f = cs_field_by_id(mwa->f_id);
      cs_log_printf(CS_LOG_SETUP,
                    _("    field: \"%s\" (%d)\n"),
                    f->name, f->id);
    }
    _log_setup_start_time(mwa->nt_start, mwa->t_start, mwa->allow_reset);
    cs_log_printf(CS_LOG_SETUP,
                  _("    location: %s\n"),
                  cs_mesh_location_get_name(mwa->location_id));
    if (mwa->p_data_func != nullptr)
      cs_log_printf(CS_LOG_SETUP,
                    _("    particle-based data function\n"));
    if (mwa->e_data_func != nullptr)
      cs_log_printf(CS_LOG_SETUP,
                    _("    event-based data function\n"));
    if (mwa->m_data_func != nullptr)
      cs_log_printf(CS_LOG_SETUP,
                    _("    mesh-based data function\n"));
  }

  /* Moments */

  if (_n_lagr_moments > 0)
    cs_log_printf(CS_LOG_SETUP,
                  _("\n"
                    "  Lagrangian moments\n"
                    "  ------------------\n"));

  for (int i = 0; i < _n_lagr_moments; i++) {
    cs_lagr_moment_t *mt = _lagr_moments + i;
    cs_log_printf(CS_LOG_SETUP,
                  _("\n"
                    "  moment %d\n"
                    "    accumulator id: %d\n"
                    "    class_id: %d\n"
                    "    moment type: %s\n"),
                  i, mt->wa_id, mt->class_id,
                  cs_lagr_moment_type_name[mt->m_type]);

    const cs_field_t *f = cs_field_by_id(mt->f_id);
    cs_log_printf(CS_LOG_SETUP,
                  _("    field: \"%s\" (%d)\n"),
                  f->name, f->id);
    cs_log_printf(CS_LOG_SETUP,
                  _("    location: %s\n"),
                  cs_mesh_location_get_name(mt->location_id));
    if (mt->stat_type > -1)
      cs_log_printf(CS_LOG_SETUP,
                    _("    predefined stat type: %d\n"), mt->stat_type);
    if (mt->component_id > -1)
      cs_log_printf(CS_LOG_SETUP,
                    _("    component id: %d\n"), mt->component_id);
  }

  if (_n_lagr_mesh_stats + _n_lagr_moments_wa > 0)
    cs_log_printf(CS_LOG_SETUP, "\n");
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Log moment definition information for a given iteration.
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_stat_log_iteration(void)
{
  if (_n_lagr_moments_wa < 1)
    return;

  int n_active_wa = 0;

  const cs_time_step_t  *ts = cs_glob_time_step;

  for (int i = 0; i < _n_lagr_moments_wa; i++) {
    cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + i;
    if (mwa->nt_start > 0 && mwa->nt_start <= ts->nt_cur)
      n_active_wa += 1;
  }

  if (n_active_wa < 1)
    return;

  cs_log_printf(CS_LOG_DEFAULT,
                _("\n"
                  "  ** Particle moment accumulated weights\n"
                  "     -----------------------------------\n"));

  cs_dispatch_context ctx;

  /* Info for accumulators on non-global locations */

  char tmp_s[5][64] =  {"", "", "", "", ""};

  /* Header */

  cs_log_strpad(tmp_s[0], _("id"), 4, 64);
  cs_log_strpad(tmp_s[1], _("n it."), 8, 64);
  cs_log_strpadl(tmp_s[2], _("minimum"), 14, 64);
  cs_log_strpadl(tmp_s[3], _("maximum"), 14, 64);
  cs_log_strpadl(tmp_s[4], _("set mean"), 14, 64);

  cs_log_printf(CS_LOG_DEFAULT, "\n");

  cs_log_printf(CS_LOG_DEFAULT, "   %s %s %s %s %s\n",
                tmp_s[0], tmp_s[1], tmp_s[2], tmp_s[3], tmp_s[4]);

  for (int j = 0; j < 5; j++)
    memset(tmp_s[j], '-', 64);

  tmp_s[0][4] = '\0';
  tmp_s[1][8] = '\0';
  tmp_s[2][14] = '\0';
  tmp_s[3][14] = '\0';
  tmp_s[4][14] = '\0';

  cs_log_printf(CS_LOG_DEFAULT, "   %s %s %s %s %s\n",
                tmp_s[0], tmp_s[1], tmp_s[2], tmp_s[3], tmp_s[4]);

  cs_gnum_t *n_g_elts;
  double *vmin, *vmax, *vsum;

  CS_MALLOC(n_g_elts, n_active_wa, cs_gnum_t);
  CS_MALLOC(vmin, n_active_wa, double);
  CS_MALLOC(vmax, n_active_wa, double);
  CS_MALLOC(vsum, n_active_wa, double);

  n_active_wa = 0;

  /* Determine min, max, sum */

  for (int i = 0; i < _n_lagr_moments_wa; i++) {
    cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + i;
    if (mwa->nt_start > 0 && mwa->nt_start <= ts->nt_cur) {
      const cs_real_t *val = _mwa_val(mwa);
      n_g_elts[n_active_wa] = 0;
      if (mwa->location_id > 0) {
        const cs_lnum_t n_elts
          = cs_mesh_location_get_n_elts(mwa->location_id)[0];
        const cs_mesh_location_type_t loc_type
          = cs_mesh_location_get_type(mwa->location_id);
        if (   loc_type == CS_MESH_LOCATION_CELLS
            || loc_type == CS_MESH_LOCATION_BOUNDARY_FACES)
          n_g_elts[n_active_wa] = n_elts;
        cs_array_reduce_simple_stats_l(ctx,
                                       n_elts,
                                       1,
                                       nullptr,
                                       val,
                                       vmin + n_active_wa,
                                       vmax + n_active_wa,
                                       vsum + n_active_wa);
      }
      else {
        vmin[n_active_wa] = val[0];
        vmax[n_active_wa] = val[0];
        vsum[n_active_wa] = val[0];
      }
      n_active_wa += 1;
    }
  }

  /* Group MPI operations if required */

  cs_parall_counter(n_g_elts, n_active_wa);
  cs_parall_min(n_active_wa, CS_DOUBLE, vmin);
  cs_parall_max(n_active_wa, CS_DOUBLE, vmax);
  cs_parall_sum(n_active_wa, CS_DOUBLE, vsum);

  /* Now log values */

  n_active_wa = 0;

  for (int i = 0; i < _n_lagr_moments_wa; i++) {
    cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + i;
    if (mwa->nt_start > 0 && mwa->nt_start <= ts->nt_cur) {

      int nt_acc = ts->nt_cur - mwa->nt_start + 1;

      if (n_g_elts[n_active_wa] > 0) {
        double v_mean = vsum[n_active_wa] / n_g_elts[n_active_wa];
        snprintf(tmp_s[4], 63, " %14.5g", v_mean);
        tmp_s[4][63] = '\0';
      }
      else
        tmp_s[4][0] = '\0';

      cs_log_printf(CS_LOG_DEFAULT, "   %-4d %-8d %14.5g %14.5g%s\n",
                    i, nt_acc,
                    vmin[n_active_wa], vmax[n_active_wa], tmp_s[4]);

      n_active_wa += 1;

    }
  }

  CS_FREE(vsum);
  CS_FREE(vmax);
  CS_FREE(vmin);
  CS_FREE(n_g_elts);

  cs_log_printf(CS_LOG_DEFAULT, "\n");
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Checkpoint moment data
 *
 * \param[in]  restart  associated restart file pointer
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_stat_restart_write(cs_restart_t  *restart)
{
  int *nt_start, *location_id, *dimension;
  int *m_type, *wa_id, *l_id, *class_id, *stat_type, *stat_group;
  cs_real_t *t_start;

  int n_active_wa = 0, n_active_moments = 0;
  int *active_wa_id = nullptr, *active_moment_id = nullptr;

  if (_n_lagr_moments < 1)
    return;

  const cs_time_step_t  *ts = cs_glob_time_step;

  /* General information */
  /* ------------------- */

  CS_MALLOC(active_wa_id, _n_lagr_moments_wa, int);
  CS_MALLOC(active_moment_id, _n_lagr_moments + _n_lagr_moments_wa, int);

  /* Check for active moments */

  for (int i = 0; i < _n_lagr_moments_wa; i++) {
    cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + i;
    if (mwa->nt_start > 0 && mwa->nt_start <= ts->nt_cur) {
      active_wa_id[i] = n_active_wa;
      n_active_wa += 1;
    }
    else
      active_wa_id[i] = -1;
  }

  for (int i = 0; i < _n_lagr_moments; i++) {
    cs_lagr_moment_t *mt = _lagr_moments + i;
    if (active_wa_id[mt->wa_id] > -1) {
      active_moment_id[i] = n_active_moments;
      n_active_moments += 1;
    }
    else
      active_moment_id[i] = -1;
  }

  /* Append field-based moment accumulators as pseudo-moments
     to track names */

  for (int i = 0; i < _n_lagr_moments_wa; i++) {
    cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + i;
    if (   active_wa_id[i] > -1
        && mwa->location_id > CS_MESH_LOCATION_NONE
        && mwa->f_id > -1) {
      active_moment_id[_n_lagr_moments + i] = n_active_moments;
      n_active_moments += 1;
    }
    else
      active_moment_id[_n_lagr_moments + i] = -1;
  }

  if (n_active_moments < 1) {
    CS_FREE(active_wa_id);
    CS_FREE(active_moment_id);
    return;
  }

  /* Build global names array */

  size_t names_max_size = 32;
  int *names_idx;
  char *names;

  CS_MALLOC(names_idx, n_active_moments + 1, int);
  CS_MALLOC(names, names_max_size, char);

  names_idx[0] = 0;

  for (int i = 0; i < _n_lagr_moments; i++) {

    const int j = active_moment_id[i];
    if (j > -1) {

      cs_lagr_moment_t *mt = _lagr_moments + i;
      const char *name = nullptr;
      if (mt->f_id > -1) {
        const cs_field_t *f = cs_field_by_id(mt->f_id);
        name = f->name;
      }
      else
        name = mt->name;
      const size_t l = strlen(name) + 1;
      if (names_idx[j] + l > names_max_size) {
        while (names_idx[j] + l > names_max_size)
          names_max_size *= 2;
        CS_REALLOC(names, names_max_size, char);
      }
      strcpy(names + names_idx[i], name);
      names[names_idx[j] + l - 1] = '\0';
      names_idx[j+1] = names_idx[j] + l;

    }

  }

  for (int i = 0; i < _n_lagr_moments_wa; i++) {

    const int j = active_moment_id[_n_lagr_moments + i];
    if (j > -1) {

      cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + i;
      const cs_field_t *f = cs_field_by_id(mwa->f_id);
      const char *name = f->name;
      const size_t l = strlen(name) + 1;
      if (names_idx[j] + l > names_max_size) {
        while (names_idx[j] + l > names_max_size)
          names_max_size *= 2;
        CS_REALLOC(names, names_max_size, char);
      }
      strcpy(names + names_idx[j], name);
      names[names_idx[j] + l - 1] = '\0';
      names_idx[j+1] = names_idx[j] + l;

    }

  }

  int sizes[3] = {n_active_wa,
                  n_active_moments,
                  names_idx[n_active_moments]};

  cs_restart_write_section(restart,
                           "lagr_stats:sizes",
                           CS_MESH_LOCATION_NONE,
                           3,
                           CS_TYPE_int,
                           sizes);

  cs_restart_write_section(restart,
                           "lagr_stats:names",
                           CS_MESH_LOCATION_NONE,
                           names_idx[n_active_moments],
                           CS_TYPE_char,
                           names);

  CS_FREE(names_idx);
  CS_FREE(names);

  /* Information on moment weight accumulators */

  CS_MALLOC(location_id, n_active_wa, int);
  CS_MALLOC(nt_start, n_active_wa, int);
  CS_MALLOC(t_start, n_active_wa, cs_real_t);

  for (int i = 0; i < _n_lagr_moments_wa; i++) {
    int j = active_wa_id[i];
    if (j > -1) {
      cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + i;
      location_id[j] = mwa->location_id;
      nt_start[j] = mwa->nt_start;
      t_start[j] = mwa->t_start;
    }
  }

  cs_restart_write_section(restart,
                           "lagr_stats:wa:location_id",
                           CS_MESH_LOCATION_NONE,
                           n_active_wa,
                           CS_TYPE_int,
                           location_id);

  cs_restart_write_section(restart,
                           "lagr_stats:wa:nt_start",
                           CS_MESH_LOCATION_NONE,
                           n_active_wa,
                           CS_TYPE_int,
                           nt_start);

  cs_restart_write_section(restart,
                           "lagr_stats:wa:t_start",
                           CS_MESH_LOCATION_NONE,
                           n_active_wa,
                           CS_TYPE_cs_real_t,
                           t_start);

  CS_FREE(t_start);
  CS_FREE(nt_start);
  CS_FREE(location_id);

  /* To be decided for wa save, already in lagout */
  for (int i = 0; i < _n_lagr_moments_wa; i++) {
    int j = active_wa_id[i];
    cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + i;
    if (j > -1 && mwa->location_id > CS_MESH_LOCATION_NONE) {
      char s[64];
      if (mwa->f_id > 0) {
        cs_field_t *f = cs_field_by_id(mwa->f_id);
        snprintf(s, 64, "lagr_stats:wa:%02d:name", i);
        cs_restart_write_section(restart,
                                 s,
                                 CS_MESH_LOCATION_NONE,
                                 strlen(f->name),
                                 CS_TYPE_char,
                                 f->name);
      }
      snprintf(s, 64, "lagr_stats:wa:%02d:val", i);
      cs_restart_write_section(restart,
                               s,
                               mwa->location_id,
                               1,
                               CS_TYPE_cs_real_t,
                               _mwa_val(mwa));
    }
  }

  /* Information on moments proper */

  CS_MALLOC(m_type, n_active_moments, int);
  CS_MALLOC(class_id, n_active_moments, int);
  CS_MALLOC(location_id, n_active_moments, int);
  CS_MALLOC(dimension, n_active_moments, int);
  CS_MALLOC(wa_id, n_active_moments, int);
  CS_MALLOC(l_id, n_active_moments, int);
  CS_MALLOC(stat_type, n_active_moments, int);
  CS_MALLOC(stat_group, n_active_moments, int);

  for (int i = 0; i < _n_lagr_moments; i++) {
    int j = active_moment_id[i];
    if (j > -1) {
      cs_lagr_moment_t *mt = _lagr_moments + i;
      cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + mt->wa_id;
      m_type[j] = mt->m_type;
      class_id[j] = mt->class_id;
      location_id[j] = mt->location_id;
      dimension[j] = mt->dim;
      wa_id[j] = active_wa_id[mt->wa_id];
      stat_type[j] = mt->stat_type;
      stat_group[j] = mwa->group;
      if (mt->l_id > -1)
        l_id[j] = active_moment_id[mt->l_id];
      else
        l_id[j] = -1;
    }
  }

  for (int i = 0; i < _n_lagr_moments_wa; i++) {
    int j = active_moment_id[_n_lagr_moments + i];
    if (j > -1) {
      cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + i;
      m_type[j] = -1;
      class_id[j] = mwa->class_id;
      location_id[j] = mwa->location_id;
      dimension[j] = 1;
      wa_id[j] = active_wa_id[i];
      stat_type[j] = -1;
      stat_group[j] = mwa->group;
      l_id[j] = -1;
    }
  }

  cs_restart_write_section(restart,
                           "lagr_stats:group",
                           CS_MESH_LOCATION_NONE,
                           n_active_moments,
                           CS_TYPE_int,
                           stat_group);

  cs_restart_write_section(restart,
                           "lagr_stats:type",
                           CS_MESH_LOCATION_NONE,
                           n_active_moments,
                           CS_TYPE_int,
                           m_type);

  cs_restart_write_section(restart,
                           "lagr_stats:class_id",
                           CS_MESH_LOCATION_NONE,
                           n_active_moments,
                           CS_TYPE_int,
                           class_id);

  cs_restart_write_section(restart,
                           "lagr_stats:location_id",
                           CS_MESH_LOCATION_NONE,
                           n_active_moments,
                           CS_TYPE_int,
                           location_id);

  cs_restart_write_section(restart,
                           "lagr_stats:dimension",
                           CS_MESH_LOCATION_NONE,
                           n_active_moments,
                           CS_TYPE_int,
                           dimension);

  cs_restart_write_section(restart,
                           "lagr_stats:wa_id",
                           CS_MESH_LOCATION_NONE,
                           n_active_moments,
                           CS_TYPE_int,
                           wa_id);

  cs_restart_write_section(restart,
                           "lagr_stats:lower_order_id",
                           CS_MESH_LOCATION_NONE,
                           n_active_moments,
                           CS_TYPE_int,
                           l_id);

  cs_restart_write_section(restart,
                           "lagr_stats:stat_type",
                           CS_MESH_LOCATION_NONE,
                           n_active_moments,
                           CS_TYPE_int,
                           stat_type);

  CS_FREE(l_id);
  CS_FREE(wa_id);
  CS_FREE(dimension);
  CS_FREE(location_id);
  CS_FREE(m_type);
  CS_FREE(class_id);
  CS_FREE(stat_type);
  CS_FREE(stat_group);

  /* Write of moments value */

  for (int i = 0; i < _n_lagr_moments; i++) {

    int j = active_moment_id[i];

    if (j > -1) {

      cs_lagr_moment_t *mt = _lagr_moments + i;
      const cs_field_t *f = cs_field_by_id(mt->f_id);
      cs_restart_write_section(restart,
                               f->name,
                               f->location_id,
                               f->dim,
                               CS_TYPE_cs_real_t,
                               f->val);

    }

  }

  CS_FREE(active_moment_id);
  CS_FREE(active_wa_id);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Return field associated with a given Lagrangian statistic,
 *        given a statistics type (i.e. variable), group (particles or event),
 *        moment order, statistical class, and component id.
 *
 * \param[in]  stat_type     statistics type
 * \param[in]  stat_group    statistics group (particle or event)
 * \param[in]  m_type        moment type (mean or variance)
 * \param[in]  class_id      particle statistical class
 * \param[in]  component_id  component id, or -1 for all
 *
 * \returns pointer to the field associated to the corresponding moment
 */
/*----------------------------------------------------------------------------*/

cs_field_t *
cs_lagr_stat_get_moment(int                    stat_type,
                        cs_lagr_stat_group_t   stat_group,
                        cs_lagr_stat_moment_t  m_type,
                        int                    class_id,
                        int                    component_id)
{
  assert(class_id >= 0);
  assert(m_type == CS_LAGR_MOMENT_MEAN || m_type == CS_LAGR_MOMENT_VARIANCE);

  /* Even if the field whose moment is computed is event-based,
     if was defined as associated to the particles group
     (see cs_lagr_stat_time_moment_define), so adjust check here. */

  for (int m_id = 0; m_id < _n_lagr_moments; m_id++) {

    cs_lagr_moment_t *mt = _lagr_moments + m_id;
    cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + mt->wa_id;

    if (   mt->m_type       == m_type
        && mt->stat_type    == stat_type
        && (   mwa->group   == stat_group
            || mwa->group   == CS_LAGR_STAT_GROUP_PARTICLE)
        && mt->class_id        == class_id
        && mt->component_id == component_id)
      return cs_field_by_id(mt->f_id);

  }

  return nullptr;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Return statistical weight
 *
 * \param[in]  class_id    particle statistical class
 *
 * \returns pointer to the field associated to the corresponding weight
 */
/*----------------------------------------------------------------------------*/

cs_field_t *
cs_lagr_stat_get_stat_weight(int  class_id)
{
  assert(class_id >= 0);

  for (int i = 0; i < _n_lagr_moments_wa; i++) {
    cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + i;
    if (   mwa->f_id > -1
        && mwa->class_id == class_id)
      return cs_field_by_id(mwa->f_id);
  }

  return nullptr;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Return global volume statistics age
 *
 * \returns age of volume statistics, or -1 if statistics not active yet
 */
/*----------------------------------------------------------------------------*/

cs_real_t
cs_lagr_stat_get_age(void)
{
  cs_real_t retval = -1.;

  for (int i = 0; i < _n_lagr_moments_wa; i++) {
    cs_lagr_moment_wa_t *mwa = _lagr_moments_wa + i;
    if (mwa->f_id > -1 && mwa->class_id == 0) {
      const cs_time_step_t  *ts = cs_glob_time_step;
      if (mwa->nt_start >= ts->nt_cur)
        retval = ts->t_cur - mwa->t_start;
      break;
    }
  }

  return retval;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Return statistics age for a given moment
 *
 * \param[in]  f  field associated with given statistic
 *
 * \returns age of given statistic, or -1 if not active yet
 */
/*----------------------------------------------------------------------------*/

cs_real_t
cs_lagr_stat_get_moment_age(cs_field_t  *f)
{
  cs_real_t retval = -1.;

  for (int m_id = 0; m_id < _n_lagr_moments; m_id++) {
    cs_lagr_moment_t *mt = _lagr_moments + m_id;
    if (mt->f_id == f->id) {
      cs_lagr_moment_wa_t  *mwa = _lagr_moments_wa + mt->wa_id;
      const cs_time_step_t  *ts = cs_glob_time_step;
      if (mwa->nt_start >= ts->nt_cur)
        retval = ts->t_cur - mwa->t_start;
      break;
    }
  }

  return retval;
}

/*----------------------------------------------------------------------------*/
