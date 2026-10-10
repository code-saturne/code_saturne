/*============================================================================
 * Definition of the calculation mesh.
 *
 * Mesh-related user functions (called in this order):
 *   1) Manage the exchange of data between code_saturne and the pre-processor
 *   2) Define (conforming or non-conforming) mesh joinings.
 *   3) Define (conforming or non-conforming) periodicity.
 *   4) Define thin walls.
 *   5) Modify the geometry and mesh.
 *   6) Smoothe the mesh.
 *============================================================================*/

/* VERS */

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

#include "cs_headers.h"

/*----------------------------------------------------------------------------
 * Standard library headers
 *----------------------------------------------------------------------------*/

#include <assert.h>
#include <math.h>
#include <stdarg.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

/*----------------------------------------------------------------------------
 * Local headers
 *----------------------------------------------------------------------------*/

/*============================================================================
 * User function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*
 * Define mesh files to read and optional associated transformations.
 */
/*----------------------------------------------------------------------------*/

#pragma weak cs_user_mesh_input
void
cs_user_mesh_input(void)
{
}

/*----------------------------------------------------------------------------*/
/*
 * Define a cartesian mesh.
 */
/*----------------------------------------------------------------------------*/

#pragma weak cs_user_mesh_cartesian_define
void
cs_user_mesh_cartesian_define(void)
{
}

/*----------------------------------------------------------------------------*/
/*
 * Define mesh joinings.
 */
/*----------------------------------------------------------------------------*/

#pragma weak cs_user_join
void
cs_user_join(void)
{
}

/*----------------------------------------------------------------------------*/
/*
 * Define periodic faces.
 */
/*----------------------------------------------------------------------------*/

#pragma weak cs_user_periodicity
void
cs_user_periodicity(void)
{
}

/*----------------------------------------------------------------------------*/
/*
 * Set options for cutting of warped faces.
 */
/*----------------------------------------------------------------------------*/

#pragma weak cs_user_mesh_warping
void
cs_user_mesh_warping(void)
{
}

/*----------------------------------------------------------------------------*/
/*
 * Insert boundaries into a mesh.
 *
 * \param[in,out] mesh  pointer to a cs_mesh_t structure
 */
/*----------------------------------------------------------------------------*/

#pragma weak cs_user_mesh_boundary
void
cs_user_mesh_boundary([[maybe_unused]] cs_mesh_t  *mesh)
{
}

/*----------------------------------------------------------------------------*/
/*
 * Modify geometry and mesh.
 *
 * \param[in,out] mesh  pointer to a cs_mesh_t structure
 */
/*----------------------------------------------------------------------------*/

#pragma weak cs_user_mesh_modify
void
cs_user_mesh_modify([[maybe_unused]] cs_mesh_t  *mesh)
{
}

/*----------------------------------------------------------------------------*/
/*
 * Modify geometry and mesh for a specific named user preprocessing operation.
 *
 * \param[in,out] mesh     pointer to a cs_mesh_t structure
 * \param[in]     op_name  name of the user preprocessing operation
 */
/*----------------------------------------------------------------------------*/

#pragma weak cs_user_mesh_modify
void
cs_user_mesh_modify([[maybe_unused]] cs_mesh_t   *mesh,
                    [[maybe_unused]] const char  *op_name)
{
}

/*----------------------------------------------------------------------------*/
/*
 * Mesh smoothing.
 *
 * \param[in,out] mesh  pointer to a cs_mesh_t structure
 */
/*----------------------------------------------------------------------------*/

#pragma weak cs_user_mesh_smoothe
void
cs_user_mesh_smoothe([[maybe_unused]] cs_mesh_t  *mesh)
{
}

/*----------------------------------------------------------------------------*/
/*
 * Enable or disable mesh saving.
 *
 * By default, mesh is saved when modified.
 *
 * \param[in,out] mesh  pointer to a cs_mesh_t structure
 */
/*----------------------------------------------------------------------------*/

#pragma weak cs_user_mesh_save
void
cs_user_mesh_save([[maybe_unused]] cs_mesh_t  *mesh)
{
}

/*----------------------------------------------------------------------------*/
/*
 * Tag bad cells within the mesh based on user-defined geometric criteria.
 *
 * \param[in,out]  mesh             pointer to a cs_mesh_t structure
 * \param[in,out]  mesh_quantities  pointer to a cs_mesh_quantities_t structure
*/
/*----------------------------------------------------------------------------*/

#pragma weak cs_user_mesh_bad_cells_tag
void
cs_user_mesh_bad_cells_tag
(
  [[maybe_unused]] cs_mesh_t             *mesh,
  [[maybe_unused]] cs_mesh_quantities_t  *mesh_quantities
)
{
}

/*----------------------------------------------------------------------------*/
/*
 * Apply partial modifications to the mesh after the preprocessing
 * stage, but before initial postprocessing mesh building.
 *
 * \param[in,out] mesh  pointer to a cs_mesh_t structure
 * \param[in,out] mesh_quantities pointer to a cs_mesh_quantities_t structure
*/
/*----------------------------------------------------------------------------*/

#pragma weak cs_user_mesh_modify_partial
void
cs_user_mesh_modify_partial
(
  [[maybe_unused]] cs_mesh_t             *mesh,
  [[maybe_unused]] cs_mesh_quantities_t  *mesh_quantities
)
{
}

/*----------------------------------------------------------------------------*/
