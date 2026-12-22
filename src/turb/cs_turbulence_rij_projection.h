#ifndef CS_TURBULENCE_RIJ_PROJECTION_H
#define CS_TURBULENCE_RIJ_PROJECTION_H

/*============================================================================
 * Godunov-type projection of the convective subsystem of second-moment
 * turbulence closures.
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
#include "base/cs_field.h"

/*=============================================================================
 * Public function prototypes
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Project the mean velocity, the Reynolds stresses and the
 *        dissipation rate over one time step of the convective subsystem.
 *
 * The projected states are stored in the cell fields
 * "algo:proj_velocity", "algo:proj_rij" and "algo:proj_epsilon"
 * (created in cs_setup.cpp when rij_discretization_scheme ==
 * CS_RIJ_SCHEME_GODUNOV_PROJECTION). They are computed once per time step,
 * from the fields at the beginning of the time step; further calls in the
 * same time step return immediately.
 */
/*----------------------------------------------------------------------------*/

void
cs_turbulence_rij_projection(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Whether the scalars with a DFM turbulent flux are projected with
 *        the Reynolds stresses (otherwise they keep their standard
 *        transport, production and convection terms).
 *
 * \return  true if the DFM scalars are projected
 */
/*----------------------------------------------------------------------------*/

bool
cs_turbulence_rij_projection_scalars(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Well-balanced wall-normal gradient of the velocity or of a scalar
 *        near rough walls, consistent with the log-law reconstruction of the
 *        projection (least-squares slope in the Monin-Obukhov coordinate Psi,
 *        wall-law slope in the wall cells, normal component b Psi'(y_c)).
 *
 * \param[in]       f     field (velocity or scalar)
 * \param[in]       dim   1 (scalar) or 3 (velocity)
 * \param[in]       val   cell values (with ghosts), dim per cell
 * \param[in, out]  grad  gradient, dim x 3 per cell
 *
 * \return  true if the gradient was modified
 */
/*----------------------------------------------------------------------------*/

bool
cs_turbulence_rij_projection_wb_gradient(const cs_field_t  *f,
                                         int                dim,
                                         const cs_real_t    val[],
                                         cs_real_t          grad[]);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Wall-cell gradient of the velocity or of a scalar near rough
 *        Monin-Obukhov walls, for the classical schemes (wall-law slope in
 *        the wall cells).
 *
 * \param[in]       f     field (velocity or scalar)
 * \param[in]       dim   1 (scalar) or 3 (velocity)
 * \param[in]       val   cell values (with ghosts)
 * \param[in, out]  grad  gradient, dim x 3 per cell
 *
 * \return  true if the gradient was modified
 */
/*----------------------------------------------------------------------------*/

bool
cs_turbulence_rij_wall_cell_gradient(const cs_field_t  *f,
                                     int                dim,
                                     const cs_real_t    val[],
                                     cs_real_t          grad[]);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Monin-Obukhov coordinate Psi_h of the cells and least-squares
 *        slopes d a / d Psi_h of a scalar (wall-law slope in the wall cells).
 *
 * \param[in]   f      scalar field
 * \param[in]   val    cell values (with ghosts)
 * \param[out]  psi_c  Psi_h of the cells (with ghosts)
 * \param[out]  b_c    slopes (with ghosts)
 * \param[out]  psi_f  Psi_h of the interior faces, or nullptr
 *
 * \return  true if available (rough walls, wall distance)
 */
/*----------------------------------------------------------------------------*/

bool
cs_turbulence_rij_wb_psi_slopes(const cs_field_t  *f,
                                const cs_real_t    val[],
                                cs_real_t          psi_c[],
                                cs_real_t          b_c[],
                                cs_real_t          psi_f[]);

/*----------------------------------------------------------------------------*/

#endif /* CS_TURBULENCE_RIJ_PROJECTION_H */
