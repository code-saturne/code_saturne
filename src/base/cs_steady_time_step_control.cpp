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

#include "base/cs_defs.h"

/*----------------------------------------------------------------------------*/

/*----------------------------------------------------------------------------
 * Standard C library headers
 *----------------------------------------------------------------------------*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/*----------------------------------------------------------------------------
 * Standard C++ library headers
 *----------------------------------------------------------------------------*/

#include <string>

/*----------------------------------------------------------------------------
 * BFT library headers
 *----------------------------------------------------------------------------*/

#include "bft/cs_bft_headers.h"

/*----------------------------------------------------------------------------
 * code_saturne library headers
 *----------------------------------------------------------------------------*/

#include "base/cs_array.h"
#include "base/cs_defs.h"
#include "base/cs_field_default.h"
#include "base/cs_field_pointer.h"
#include "base/cs_halo.h"
#include "base/cs_math.h"
#include "base/cs_mem.h"
#include "base/cs_parall.h"
#include "base/cs_wall_distance.h"

/*----------------------------------------------------------------------------
 *  Local headers
 *----------------------------------------------------------------------------*/
/*----------------------------------------------------------------------------
 *  Header for the current file
 *----------------------------------------------------------------------------*/

#include "base/cs_steady_time_step_control.h"

/*----------------------------------------------------------------------------*/

/*============================================================================
 * Static global variables
 *============================================================================*/

/* Pointer on the time management structure */

cs_steady_time_step_control_t *cs_glob_steady_time_step_control = nullptr;

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*============================================================================
 * Private function definitions
 *============================================================================*/


/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*============================================================================
 * Public function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Create with default values a structure cs_steady_time_step_control.
 *
 * \return a new nc_time_t structure
 */
/*----------------------------------------------------------------------------*/

cs_steady_time_step_control_t::cs_steady_time_step_control_t()
  :
  varrdt(1.0),
  varddt(-cs_math_big_r),
  dt_press(0.),

  // neptune
  xcmax(nullptr),
  xgmax(nullptr),
  xfmax(nullptr),
  xamax(nullptr),
  ptploc(nullptr),

  // signal analysis
  derive(nullptr),
  derivg(nullptr),
  derivh(nullptr),
  derivp(nullptr),
  relax(1.),
  relax_min(0.),
  dt_mean(0.),
  t_cur_mean(0.),
  theta_rhoref(0.),
  cflmax(20.),
  foumax(10.),
  target_cfl(1.),
  rhoref_min(nullptr),
  rhoref_min_clip(1.),
  steady_step(0),
  steady_step_1_to_2(0),
  steady_dump(nullptr), // neptune
  steady_sub_step_max(50),
  steady_relax(0.6), // neptune
  steady_mass_time_step_coef(1.), // neptune

  max_predicted_mass_divergence(0.),

  // initialization step
  varp(0.),
  delta_p_tol_init(0.05),
  delta_v_tol_init(0.01),
  steady_init_ite_cur(0),
  steady_init_ite_max(10),
  steady_init_target_cfl(10),
  steady_initialization(true),

  start_with_upwind(false),
  improve_conv_stability(false),
  max_conv_boost(5.),
  freeze_turb(true),
  activate_robust_output(true),

  // private members

  n_phase(1)
{
  /* No need to initialize array_2dspan objects, since a parent constructor
   * automatically calls the default constructors of members
   */
}

/*----------------------------------------------------------------------------
 * cs_steady_time_step_control_t custom new and delete operators
 *----------------------------------------------------------------------------*/

void *
cs_steady_time_step_control_t::operator new
(
  std::size_t size   /*!<[in] Size to allocate */
)
{
  return cs_mem_malloc(1, size, "cs_steady_time_step_control_t::new",
                       __FILE__, __LINE__);
}

void
cs_steady_time_step_control_t::operator delete
(
  void *ptr   /*!<[in] Size to allocate */
)
{
  cs_mem_free(ptr, "cs_steady_time_step_control_t::delete",
              __FILE__, __LINE__);
}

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
                                       const int                      nphas)
{
  if (time == nullptr)
    return;

  CS_MALLOC(time->xcmax, nphas, cs_real_t);
  CS_MALLOC(time->xgmax, nphas, cs_real_t);
  CS_MALLOC(time->xfmax, nphas, cs_real_t);
  CS_MALLOC(time->xamax, nphas, cs_real_t);
  CS_MALLOC(time->rhoref_min, nphas, cs_real_t);

  CS_MALLOC(time->ptploc, nphas, cs_real_t **);
  for (int iphas_ = 0; iphas_ < nphas; iphas_++) {
    CS_MALLOC(time->ptploc[iphas_], 4, cs_real_t *);
    for (int ii = 0; ii < 4; ii++)
      CS_MALLOC(time->ptploc[iphas_][ii], 10, cs_real_t);
  }

  for (int iphas_ = 0; iphas_ < nphas; iphas_++) {

    time->xcmax[iphas_]  = -cs_math_big_r;
    time->xgmax[iphas_]  = -cs_math_big_r;
    time->xfmax[iphas_]  = -cs_math_big_r;
    time->xamax[iphas_]  = -cs_math_big_r;
    time->rhoref_min[iphas_] = 0.;

    for (int ii = 0; ii < 4; ii++)
      for (int jj = 0; jj < 10; jj++)
        time->ptploc[iphas_][ii][jj] = -cs_math_big_r;
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Allocate and initialize with default values members
 *        of a structure nc_time_t.
 *
 *  param[in]     m      pointer to mesh structure
 *  param[inout]  time   pointer to nc_time_t structure
 *  param[in]     nphas  number of phases
 */
/*----------------------------------------------------------------------------*/

void
cs_steady_time_step_control_allocate(const cs_mesh_t                *m,
                                     cs_steady_time_step_control_t  *time,
                                     const int                       nphas)
{
  if (time == nullptr)
    return;

  const cs_lnum_t n_i_faces = m->n_i_faces;
  const cs_lnum_t n_b_faces = m->n_b_faces;

  CS_MALLOC(time->derive, 10 * nphas + 1, cs_real_t *);

  for (int ii_ = 0; ii_ < 10 * nphas + 1; ii_++)
    CS_MALLOC(time->derive[ii_], CS_STEADY_TIME_CONTROL_N_MAX_SAMPLES,
              cs_real_t);

  for (int ii_ = 0; ii_ < 10 * nphas + 1; ii_++)
    for (int jj_ = 0; jj_ < CS_STEADY_TIME_CONTROL_N_MAX_SAMPLES; jj_++)
      time->derive[ii_][jj_] = 0.;

  CS_MALLOC(time->derivg, 10 * nphas + 1, int);
  for (int ii_ = 0; ii_ < 10 * nphas + 1; ii_++)
    time->derivg[ii_] = 0;

  CS_MALLOC(time->derivh, 2 * (10 * nphas + 1), cs_real_t);
  for (int ii_ = 0; ii_ < 10 * nphas + 1; ii_++) {
    time->derivh[2*ii_]   = +1.e20;
    time->derivh[2*ii_+1] = -1.e20;
  }

  CS_MALLOC(time->derivp, 10 * nphas + 1, int);
  for (int ii_ = 0; ii_ < 10 * nphas + 1; ii_++)
    time->derivp[ii_] = 0;

  cs_lnum_t ncelet = m->n_cells_with_ghosts;
  CS_MALLOC_HD(time->steady_dump, ncelet, cs_real_t, cs_alloc_mode);
  for (cs_lnum_t iel_ = 0; iel_ < ncelet; iel_++)
    time->steady_dump[iel_] = 1.;

  /* Mass flux for relaxation */
  time->steady_relax_flumas
    = cs_array_2d<cs_real_t>(nphas, n_i_faces, cs_alloc_mode);
  time->steady_relax_flumab
    = cs_array_2d<cs_real_t>(nphas, n_b_faces, cs_alloc_mode);

  time->steady_relax_flumas.zero();
  time->steady_relax_flumab.zero();

  cs_lnum_t n_cells = m->n_cells;
  time->geom_local_lenght = cs_array<cs_real_t>(n_cells, cs_alloc_mode);
  time->geom_local_lenght.zero();

  /* Prepare the deallocation */
  cs_base_at_finalize(cs_steady_time_step_control_destroy);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Free a cs_steady_time_step_control structure.
 */
/*----------------------------------------------------------------------------*/

void
cs_steady_time_step_control_destroy()
{
  cs_steady_time_step_control_t *time = cs_glob_steady_time_step_control;

  if (time == nullptr)
    return;

  const int nphas = time->get_n_phase();

  for (int ii_ = 0; ii_ < 10 * nphas + 1; ii_++)
    CS_FREE(time->derive[ii_]);

  for (int iphas_ = 0; iphas_ < nphas; iphas_++) {
    for (int ii = 0; ii < 4; ii++)
      CS_FREE(time->ptploc[iphas_][ii]);
    CS_FREE(time->ptploc[iphas_]);
  }
  CS_FREE(time->ptploc);

  CS_FREE(time->xcmax);
  CS_FREE(time->xgmax);
  CS_FREE(time->xfmax);
  CS_FREE(time->xamax);

  CS_FREE(time->derive);
  CS_FREE(time->derivg);
  CS_FREE(time->derivh);
  CS_FREE(time->derivp);

  CS_FREE(time->rhoref_min);
  CS_FREE(time->steady_dump);

  delete time;
}

/*----------------------------------------------------------------------------*/
