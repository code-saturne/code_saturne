#ifndef CS_LAGR_SDE_MODEL_H
#define CS_LAGR_SDE_MODEL_H

/*============================================================================
 * Lagrangian module physical model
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
#include "lagr/cs_lagr_sde.h"

/*----------------------------------------------------------------------------*/

/*=============================================================================
 * Macro definitions
 *============================================================================*/

/*============================================================================
 * Type definitions
 *============================================================================*/

/*=============================================================================
 * Global variables
 *============================================================================*/

/*============================================================================
 * Public function prototypes
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Integration of particle stochastic differential equations
 *        for specific physical models.
 *
 * - temperature seen by particles,
 * - particle temperature,
 * - particle diameter
 * - particle mass
 * - variables related to coal grains (Temp, MCH, MCK)
 * - additional user parameters

 * \param[in]  p_set        reference to particle set
 * \param[in]  p_id         particle id
 * \param[in]  dt_part      time step associated to the particle
 * \param[in]  nor          current step id (for 2nd order scheme)
 * \param[in]  tempct       thermal characteristic time
 * \param[out] cpgd1,cpgd2  devolatilisation terms 1 and 2
 * \param[out] cpght        heterogeneos combusion terms (coal with thermal
 *                          return coupling)
 */
/*------------------------------------------------------------------------- */

#if defined(__cplusplus)
void
cs_lagr_sde_model(cs_lagr_particle_set_t  &p_set,
                  const cs_lnum_t          p_id,
                  const cs_real_t          dt_part,
                  int                      nor,
                  const cs_real_2_t        tempct,
                  cs_real_t                *cpgd1,
                  cs_real_t                *cpgd2,
                  cs_real_t                *cpght);
#endif

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the per-cell fraction of the free condensation allowed on
 *        the droplets of the cooling tower model over a time step.
 *
 * Condensation on the droplets of a cell cannot draw more water than the
 * cell holds above saturation, plus what its evaporating droplets give
 * back. This water is shared among the condensing droplets in proportion
 * to their free growth, independently of the integration order.
 *
 * Does nothing unless the cooling tower droplet model is active.
 *
 * \param[in]  dt         time step
 * \param[in]  bulk_pass  droplets of the bulk (Eulerian microphysics step)
 *                        or rain
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_sde_model_condensation_factor_init(cs_real_t  dt,
                                           bool       bulk_pass);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Release the per-cell condensation factor.
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_sde_model_condensation_factor_finalize(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Return the per-cell condensation factor of the cooling tower
 *        droplet model (allocated in device-accessible memory), or nullptr.
 *
 * \return  pointer to the condensation factor, or nullptr
 */
/*----------------------------------------------------------------------------*/

cs_real_t *
cs_lagr_sde_model_condensation_factor(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Build the context of the cooling tower droplet model for
 *        cs::lagr::sde_ctwr.
 *
 * \return  cooling tower droplet model context
 */
/*----------------------------------------------------------------------------*/

cs::lagr::ctwr_context
cs_lagr_sde_model_ctwr_context(void);


/*----------------------------------------------------------------------------*/

#endif /* CS_LAGR_SDE_MODEL_H */
