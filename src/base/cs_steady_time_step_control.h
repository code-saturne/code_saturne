#ifndef _CS_STEADY_TIME_STEP_CONTROL_H_
#define _CS_STEADY_TIME_STEP_CONTROL_H_

/*============================================================================
 * Time step control for pseudo-steady algorithm.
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
 * code_saturne library headers
 *----------------------------------------------------------------------------*/

#include "base/cs_base.h"
#include "base/cs_defs.h"
#include "base/cs_array.h"
#include "base/cs_math.h"

#include "mesh/cs_mesh.h"

/*----------------------------------------------------------------------------
 *  Local headers
 *----------------------------------------------------------------------------*/

#include "base/cs_defs.h"

/*----------------------------------------------------------------------------*/

#ifndef DOXYGEN_SHOULD_SKIP_THIS

#endif /* DOXYGEN_SHOULD_SKIP_THIS */

/*============================================================================
 * Macros definitions
 *============================================================================*/

#define CS_STEADY_TIME_CONTROL_N_MAX_SAMPLES 100

/*============================================================================
 * Type definitions
 *============================================================================*/

/*---------------------------------------------------------------------------*/
/*!
 * Structures storring time information.
 */
/*---------------------------------------------------------------------------*/

class cs_steady_time_step_control_t {

public:
  cs_real_t    varrdt;
  cs_real_t    varddt;
  cs_real_t    dt_press;

  // Neptune
  cs_real_t   *xcmax;
  cs_real_t   *xgmax;
  cs_real_t   *xfmax;
  cs_real_t   *xamax;
  cs_real_t ***ptploc;

  // Signal analysis
  cs_real_t  **derive;
  int         *derivg;
  cs_real_t   *derivh;
  int         *derivp;
  cs_real_t    relax;
  cs_real_t    relax_min;

  cs_real_t    dt_mean;
  cs_real_t    t_cur_mean;

  cs_real_t    theta_rhoref;

  cs_real_t    cflmax;
  cs_real_t    foumax;
  cs_real_t    target_cfl;
  cs_real_t   *rhoref_min;
  cs_real_t    rhoref_min_clip;
  int          steady_step;
  int          steady_step_1_to_2;
  cs_real_t   *steady_dump;
  cs_array_2d<cs_real_t> steady_relax_flumas;
  cs_array_2d<cs_real_t> steady_relax_flumab;
  int          steady_sub_step_max;
  cs_real_t    steady_relax;
  cs_real_t    steady_mass_time_step_coef = 1.;

  cs_real_t    max_predicted_mass_divergence;

  // Initialization
  cs_real_t    varp;
  cs_real_t    delta_p_tol_init;
  cs_real_t    delta_v_tol_init;
  cs_lnum_t    steady_init_ite_cur;
  int          steady_init_ite_max;
  int          steady_init_target_cfl;
  bool         steady_initialization;

  cs_array<cs_real_t> geom_local_lenght;

  bool         start_with_upwind;
  bool         improve_conv_stability;
  cs_real_t    max_conv_boost;
  bool         freeze_turb;
  bool         activate_robust_output;

private:

  /* Prevent use of some non-relevant operators
     ------------------------------------------ */

  int n_phase;

  void * operator new[] (size_t);

public:

  void
  set_n_phase(int value)
  {
    n_phase = value;
  }

  int
  get_n_phase() const
  {
    return n_phase;
  }

  /*--------------------------------------------------------------------------
   * Custom new and delete operators (implemented in cs_grid_rank_merge.cpp)
   *--------------------------------------------------------------------------*/

  void *
  operator new(std::size_t size);

  void
  operator delete(void *ptr);

  /*--------------------------------------------------------------------------
   * Constructors and destructors
   *--------------------------------------------------------------------------*/

  cs_steady_time_step_control_t();
  ~cs_steady_time_step_control_t() = default;

};

/*============================================================================
 * Global variable
 *============================================================================*/

extern cs_steady_time_step_control_t *cs_glob_steady_time_step_control;

/*============================================================================
 * Public function prototypes
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Initialize a structure cs_steady_time_step_control_t.
 *
 *  param[inout]  time   pointer to nc_time_t structure
 *  param[in]     nphas  number of phases
 */
/*----------------------------------------------------------------------------*/

void
cs_steady_time_step_control_initialize(cs_steady_time_step_control_t *time,
                                       const int                      nphas);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Allocate and initialize with default values members
 *        of a structure cs_steady_time_step_control_t.
 *
 *  param[in]     m      pointer to mesh structure
 *  param[inout]  time   pointer to nc_time_t structure
 *  param[in]     nphas  number of phases
 */
/*----------------------------------------------------------------------------*/

void
cs_steady_time_step_control_allocate(const cs_mesh_t                *m,
                                     cs_steady_time_step_control_t  *time,
                                     const int                       nphas);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Free a cs_steady_time_step_control structure.
 */
/*----------------------------------------------------------------------------*/

void
cs_steady_time_step_control_destroy();

/*----------------------------------------------------------------------------*/

#endif     /* _CS_STEADY_TIME_STEP_CONTROL_H_ */
