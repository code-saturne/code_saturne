#ifndef CS_RAD_TRANSFER_ADF_MODELS_H
#define CS_RAD_TRANSFER_ADF_MODELS_H

/*============================================================================
 * Radiation solver operations.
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

/*=============================================================================
 * Local Macro definitions
 *============================================================================*/

/*============================================================================
 * Type definition
 *============================================================================*/

/*============================================================================
 * Global variables
 *============================================================================*/

/*============================================================================
 * Public function prototypes for Fortran API
 *============================================================================*/

/*=============================================================================
 * Public function prototypes
 *============================================================================*/

/*--------------------------------------------------------------------------*/
/*!
 * \brief set MMADFS data file
 */
/*--------------------------------------------------------------------------*/

void
cs_rad_transfer_set_mmadfs_file
(
  const std::string& file_name
);

/*--------------------------------------------------------------------------*/
/*!
 * \brief Determine the radiation coefficients of the MMADFS (multiphase ADF)
 *        model, as well as the corresponding weights.
 */
/*--------------------------------------------------------------------------*/

void
cs_rad_transfer_mmadfs
(
  const cs_real_t  tvloc[], /*!<[in] Vapor temperature */
  const cs_real_t  tdloc[], /*!<[in] Droplets temperature */
  const cs_real_t  rdloc[], /*!<[in] Droplets diameter */
  const cs_real_t  fdloc[], /*!<[in] Droplets fraction */
  cs_real_t        kvloc[], /*!<[in] Radiation coefficients of the different
                                     vapor gases. */
  cs_real_t        kdloc[], /*!<[in] Radiation coefficients of the different
                                     droplets gases */
  cs_real_t        avloc[], /*!<[in] weights of the different vapor gases in
                                     cells */
  cs_real_t        adloc[], /*!<[in] weights of the different droplets gases
                                     in cells */
  cs_real_t        awloc[]  /*!<[in] weights of the different gases at boundaries */
);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Determine the radiation coefficients of the ADF 08 model
 *        as well as the corresponding weights.
 *
 * \param[in]     pco2       CO2 volume fraction
 * \param[in]     ph2o       H2O volume fraction
 * \param[in]     teloc      gas temperature
 * \param[out]    kloc       radiation coefficient of the i different gases
 * \param[out]    aloc       weights of the i different gases in cells
 * \param[out]    alocb      weights of the i different gases at boundaries
 */
/*----------------------------------------------------------------------------*/

void
cs_rad_transfer_adf08
(
  const cs_real_t        pco2[],
  const cs_real_t        ph2o[],
  const cs_real_t        teloc[],
  cs_span_2d<cs_real_t>& kloc,
  cs_span_2d<cs_real_t>& aloc,
  cs_span_2d<cs_real_t>& alocb
);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Determine the radiation coefficients of the ADF 50 model
 *        as well as the corresponding weights.
 *
 * \param[in]     pco2       CO2 volume fraction
 * \param[in]     ph2o       H2O volume fraction
 * \param[in]     teloc      gas temperature
 * \param[out]    kloc       radiation coefficient of the i different gases
 * \param[out]    aloc       weights of the i different gases in cells
 * \param[out]    alocb      weights of the i different gases at boundaries
 */
/*----------------------------------------------------------------------------*/

void
cs_rad_transfer_adf50
(
  const cs_real_t        pco2[],
  const cs_real_t        ph2o[],
  const cs_real_t        teloc[],
  cs_span_2d<cs_real_t>& kloc,
  cs_span_2d<cs_real_t>& aloc,
  cs_span_2d<cs_real_t>& alocb
);

/*--------------------------------------------------------------------------*/
/*!
 * \brief Finalize and free in allocated memory in ADF models
 */
/*--------------------------------------------------------------------------*/

void
cs_rad_transfer_adf_finalize(void);

/*----------------------------------------------------------------------------*/

#endif /* CS_RAD_TRANSFER_ADF_MODELS_H */
