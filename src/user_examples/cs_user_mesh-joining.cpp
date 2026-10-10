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
 * Modify geometry and mesh for a specific named user preprocessing operation.
 *
 * \param[in,out] mesh     pointer to a cs_mesh_t structure
 * \param[in]     op_name  name of the user preprocessing operation
 */
/*----------------------------------------------------------------------------*/

void
cs_user_mesh_modify([[maybe_unused]] cs_mesh_t   *mesh,
                    [[maybe_unused]] const char  *op_name)
{
  /*! [mesh_joining] */

  if (strcmp(op_name, "join_a_b") == 0) {

    /* Define joining operation
       ------------------------ */

    int    verbosity = 1;     /* per-task dump if > 1, debug level if >= 3 */
    int    visualization = 1; /* debug level if >= 3 */
    float  fraction = 0.10, plane = 25.;

    cs_join_param_t join_param("join_a or join_b", fraction, plane,
                               verbosity, visualization);

    /* Advanced parameters may be modified to solve errors during the
       joining step or to get a better mesh quality. */

    join_param.set_advanced_param(1.00,      /* merge tolerance factor */
                                  0.10,      /* pre-merge factor */
                                  1,         /* tolerance computation mode */
                                  1,         /* intersection computation mode */
                                  500,       /* max. nb. of equivalence breaks */
                                  100,       /* maximum number of sub-faces */
                                  30,        /* tree max level */
                                  25,        /* tree max boxes per node */
                                  5.0,       /* tree max ratio */
                                  2.0);      /* distribution tree max ratio */

    /* Apply joining
       ------------- */

    cs_join(join_param, op_name);

  }

  /*! [mesh_joining] */
}

/*----------------------------------------------------------------------------*/
