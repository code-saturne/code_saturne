#ifndef CS_LOG_ITERATION_STEADY_H
#define CS_LOG_ITERATION_STEADY_H

/*============================================================================
 * Log field and other array statistics at relevant time steps.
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

/*----------------------------------------------------------------------------
 * Standard library headers
 *----------------------------------------------------------------------------*/

/*----------------------------------------------------------------------------
 * Local headers
 *----------------------------------------------------------------------------*/

#include "base/cs_base.h"

/*============================================================================
 * Type definitions
 *============================================================================*/

typedef struct {
  char       *file_name;   /*!< Associated file name */
  FILE       *f;           /*!< Associated file */
  size_t      buffer_size; /*!< Buffer size if required */
  size_t      buffer_end;  /*!< Current buffer end */
  char       *buffer;      /*!< Associated buffer if required */
} cs_steady_log_t;

/*============================================================================
 * Macro definitions
 *============================================================================*/

/*============================================================================
 * Local type definitions
 *============================================================================*/

/*=============================================================================
 * Global variables
 *============================================================================*/

extern cs_steady_log_t *cs_glob_steady_log;

/*============================================================================
 * Public function prototypes
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*
 * Initialize a file writer for steady algorithm informations
 */
/*----------------------------------------------------------------------------*/

cs_steady_log_t *
cs_steady_log_create(const char *file_name);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Finalize a file writer for steady algorithm informations
 *
 * [in,out] pointer to file handler
 *
 */
/*----------------------------------------------------------------------------*/

void
cs_steady_log_finalize(cs_steady_log_t  *p);

/*----------------------------------------------------------------------------
 * Write values to file if applicable
 *
 * parameters:
 *   p <-> file handler
 *----------------------------------------------------------------------------*/

void
cs_steady_log_write(cs_steady_log_t *p);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Log signal analysis and study convergence for the steady algorithm
 */
/*----------------------------------------------------------------------------*/

void
cs_log_convergence_steady(void);

#endif /* __CS_LOG_ITERATION_STEADY_H__ */
