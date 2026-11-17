#ifndef CS_DOMAIN_SETUP_H
#define CS_DOMAIN_SETUP_H

/*============================================================================
 * Manage the definition/setting of a computation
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

/*----------------------------------------------------------------------------
 * Local headers
 *----------------------------------------------------------------------------*/

#include "base/cs_defs.h"
#include "base/cs_param_types.h"
#include "cdo/cs_domain.h"

/*============================================================================
 * Macro definitions
 *============================================================================*/

/*============================================================================
 * Type definitions
 *============================================================================*/

/*============================================================================
 * Global variables
 *============================================================================*/

/*============================================================================
 * Public function prototypes
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*
 * Set parameters for unsteady computations: the max number of time
 * steps or the final physical time of the simulation.
 */
/*----------------------------------------------------------------------------*/

void
cs_domain_set_time_param(cs_domain_t *domain,
                         int          nt_max,
                         double       t_max);

/*----------------------------------------------------------------------------*/
/*
 * Set time step parameters for unsteady computations when this is not
 * already done.
 */
/*----------------------------------------------------------------------------*/

void
cs_domain_automatic_time_step_settings(cs_domain_t *domain);

/*----------------------------------------------------------------------------*/
/*
 * Define the value of the time step thanks to a predefined function.
 */
/*----------------------------------------------------------------------------*/

cs_xdef_t *
cs_domain_def_time_step_by_function(cs_domain_t    *domain,
                                    cs_time_func_t *func,
                                    void           *func_input);

/*----------------------------------------------------------------------------*/
/*
 * Define the value of the time step.
 */
/*----------------------------------------------------------------------------*/

void
cs_domain_def_time_step_by_value(cs_domain_t *domain,
                                 double       dt);

/*----------------------------------------------------------------------------*/
/*
 * After having read the mesh and the first setup stage build the
 * connectivities and mesh quantities related to CDO/HHO schemes.
 */
/*----------------------------------------------------------------------------*/

void
cs_domain_setup_init_cdo_structures(cs_domain_t *domain);

/*----------------------------------------------------------------------------*/
/*
 * First setup stage of the cs_domain_t structure.
 * - Define extra domain boundaries,
 * - Setup predefined equations,
 * - Create fields (already done in the FV part),
 * - Define cs_sles_t structures for variable fields.
 */
/*----------------------------------------------------------------------------*/

void
cs_domain_setup_initialize(cs_domain_t *domain);

/*----------------------------------------------------------------------------*/
/*
 * Last GUI and then user setup stage of the cs_domain_t structure.
 */
/*----------------------------------------------------------------------------*/

void
cs_domain_setup_finalize(cs_domain_t *domain);

/*----------------------------------------------------------------------------*/
/*
 * Last user setup stage of the cs_domain_t structure.
 */
/*----------------------------------------------------------------------------*/

void
cs_domain_setup_finalize_module(cs_domain_t *domain);

/*----------------------------------------------------------------------------*/
/*
 * Initialize systems of equations and their related field/properties
 * values according to the user settings.
 */
/*----------------------------------------------------------------------------*/

void
cs_domain_setup_init_state(cs_domain_t *domain);

/*----------------------------------------------------------------------------*/
/*
 * Summary of the main domain settings.
 */
/*----------------------------------------------------------------------------*/

void
cs_domain_setup_log(const cs_domain_t *domain);

/*----------------------------------------------------------------------------*/

#endif /* CS_DOMAIN_SETUP_H */
