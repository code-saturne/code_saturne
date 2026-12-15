#ifndef CS_ASTER_COUPLING_H
#define CS_ASTER_COUPLING_H

/*============================================================================
 * code_aster coupling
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
 * Standard library headers
 *----------------------------------------------------------------------------*/

/*----------------------------------------------------------------------------
 * Local headers
 *----------------------------------------------------------------------------*/

#include "base/cs_base.h"

/*=============================================================================
 * Local Macro Definitions
 *============================================================================*/

/*============================================================================
 * Structure definition
 *============================================================================*/

typedef struct _cs_aster_coupling_t cs_aster_coupling_t;

enum class cs_acceleration_t {
  None,
  Relaxation,
  Aitken,
};

enum class cs_prediction_t {
  None,
  Euler_Explicit,
  Adams_Bashforth,
  User,
};

/*============================================================================
 * Global variable definitions
 *============================================================================*/

/*============================================================================
 * Public function prototypes
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Query number of couplings with code_aster.
 *
 * Currently, a single coupling with code_aster is possible.
 */
/*----------------------------------------------------------------------------*/

int
cs_aster_coupling_n_couplings(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Initial exchange with code_aster.
 *
 * \param[in]  nalimx  maximum number of implicitation iterations of
 *                     the structure displacement
 * \param[in]  epalim  relative precision of implicitation of
 *                     the structure displacement
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_initialize(int nalimx, cs_real_t epalim);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Finalize exchange with code_aster.
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_finalize(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set coefficient for displacement prediction
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_set_prediction(cs_prediction_t method,
                                 cs_real_t       alpha,
                                 cs_real_t       beta);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set coefficient for displacement acceleration
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_set_acceleration(cs_acceleration_t method, cs_real_t coeff);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Extract and exchange mesh information for surfaces coupled with
 *        code_aster.
 *
 * \param[in]  n_faces   number of coupled faces.
 * \param[in]  face_ids  ids of coupled faces (ordered by increasing id)
 * \param[in]  almax     characteristic macroscopic domain length
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_geometry(cs_lnum_t        n_faces,
                           const cs_lnum_t *face_ids,
                           cs_real_t        almax);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Exchange time-step information with code_aster.
 *
 * \param[in]  is_last_step  is the last step
 * \param[in, out]  c_dt  time step at each cell
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_exchange_time_step(const bool is_last_step, cs_real_t c_dt[]);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Return pointer to array of boundary stress at faces coupled with
 *        code_aster.
 *
 * \return  array of boundary stress from fluid at coupled faces
 */
/*----------------------------------------------------------------------------*/

cs_real_3_t *
cs_aster_coupling_get_bstress_pointer(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Send boundary stresse acting on the fluid/structure interface.
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_send_bstress(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Receive displacements of the fluid/structure interface.
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_recv_displacement(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Evaluate convergence of the coupling
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_evaluate_cvg(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Save previous values
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_save_values(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute predicted or exact displacement of the
 *        fluid/structure interface.
 *
 * \param[out]  disp  prescribed displacement at vertices
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_compute_displacement(cs_real_t disp[][3]);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Receive convergence value of code_saturne/code_aster coupling
 *
 * \return  convergence indicator computed by coupling scheme
 *          (1: converged, 0: not converged)
 */
/*----------------------------------------------------------------------------*/

int
cs_aster_coupling_get_current_cvg(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Receive convergence value of code_saturne/code_aster coupling
 *
 * \return  residual of the convergence
 */
/*----------------------------------------------------------------------------*/

cs_real_t
cs_aster_coupling_get_current_residual(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Send global convergence value of FSI calculations
 *
 * \param[in]  icved  convergence indicator (1: converged, 0: not converged)
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_set_final_cvg(int icved);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get verbosity level for code_aster coupling.
 *
 * \return  verbosity level for code_aster coupling
 */
/*----------------------------------------------------------------------------*/

int
cs_aster_coupling_get_verbosity(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set verbosity level for code_aster coupling.
 *
 * \param[in]  verbosity      verbosity level for code_aster coupling
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_set_verbosity(int verbosity);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get visualization level for code_aster coupling.
 *
 * \return  visualization level for code_aster coupling
 */
/*----------------------------------------------------------------------------*/

int
cs_aster_coupling_get_visualization(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set visualization level for code_aster coupling.
 *
 * \param[in]  visualization  visualization level for code_aster coupling
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_set_visualization(int visualization);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set coupling frequency for code_aster coupling.
 *
 * \param[in]  coupling_frequency   coupling frequency for code_aster coupling
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_set_coupling_frequency(int coupling_frequency);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get coupling frequency for code_aster coupling.
 *
 * \return  coupling frequency for code_aster coupling
 */
/*----------------------------------------------------------------------------*/

int
cs_aster_coupling_get_coupling_frequency(void);

/*----------------------------------------------------------------------------*/

#endif /* CS_ASTER_COUPLING_H */
