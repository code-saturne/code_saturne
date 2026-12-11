#ifndef CS_LAGR_COUPLING_H
#define CS_LAGR_COUPLING_H

/*============================================================================
 * Functions and types for the Lagrangian module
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

/*=============================================================================
 * Macro definitions
 *============================================================================*/

/*! Number of terms of a recorded contribution to 2-way coupling source
    terms (see cs_lagr_coupling_apply_contribs) */

#define CS_LAGR_COUPLING_N_CONTRIB_TERMS  16

/*============================================================================
 * Type definitions
 *============================================================================*/

/*=============================================================================
 * Global variables
 *============================================================================*/

/*=============================================================================
 * Public function prototypes
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Prepare source terms for Lagrangian 2-way coupling.
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_coupling_initialize(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Increment the source terms for Lagrangian 2-way coupling with
 *         quantites attached to a given particle.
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

#if defined(__cplusplus)
void
cs_lagr_coupling_increment_part_contrib(cs_lagr_particle_set_t       &p_set,
                                        const cs_lnum_t               p_id,
                                        const cs_real_t               dt_part,
                                        const bool                    rebound,
                                        const cs_real_t               taup,
                                        const cs_real_3_t             force_p,
                                        const cs_real_2_t             tempct);
#endif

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

#if defined(__cplusplus)
bool
cs_lagr_coupling_increment_all(cs_lagr_particle_set_t  &p_set,
                               const cs_real_t          dt_part,
                               const cs_real_t          list_taup[],
                               const cs_real_3_t        list_force_p[],
                               const cs_real_2_t        list_tempct[]);
#endif // defined(__cplusplus)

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
cs_lagr_coupling_contribs_available(void);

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
                                const cs_real_t  terms[]);

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Finalize source terms for Lagrangian 2-way coupling by treating
 *         cell-attached properties.
 *
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_coupling_finalize(void);

/*----------------------------------------------------------------------------*/

#endif /* CS_LAGR_COUPLING_H */
