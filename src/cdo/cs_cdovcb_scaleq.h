#ifndef CS_CDOVCB_SCALEQ_H
#define CS_CDOVCB_SCALEQ_H

/*============================================================================
 * Build an algebraic CDO vertex+cell-based system for unsteady convection
 * diffusion reaction of scalar-valued equations with source terms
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
 * Local headers
 *----------------------------------------------------------------------------*/

#include "base/cs_base.h"
#include "base/cs_field.h"
#include "base/cs_restart.h"
#include "base/cs_time_step.h"
#include "cdo/cs_cdo_connect.h"
#include "cdo/cs_cdo_quantities.h"
#include "cdo/cs_equation_builder.h"
#include "cdo/cs_equation_param.h"
#include "cdo/cs_source_term.h"
#include "mesh/cs_mesh.h"

/*============================================================================
 * Macro definitions
 *============================================================================*/

/*============================================================================
 * Public function prototypes
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*
 * Check if the generic structures for building a CDO-vertex+cell
 * based scheme are allocated
 */
/*----------------------------------------------------------------------------*/

bool
cs_cdovcb_scaleq_is_initialized(void);

/*----------------------------------------------------------------------------*/
/*
 * Allocate work buffer and general structures related to CDO vertex+cell-based
 * schemes Set shared pointers.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovcb_scaleq_init_sharing(const cs_cdo_quantities_t *quant,
                              const cs_cdo_connect_t    *connect,
                              const cs_time_step_t      *time_step);

/*----------------------------------------------------------------------------*/
/*
 * Retrieve work buffers used for building a CDO system cell wise.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovcb_scaleq_get(cs_cell_sys_t     **csys,
                     cs_cell_builder_t **cb);

/*----------------------------------------------------------------------------*/
/*
 * Free buffers and generic structures related to CDO vertex+cell-based schemes
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovcb_scaleq_finalize_sharing(void);

/*----------------------------------------------------------------------------*/
/*
 * Initialize a cs_cdovcb_scaleq_t structure storing data useful for building
 * and managing such a scheme.
 */
/*----------------------------------------------------------------------------*/

void *
cs_cdovcb_scaleq_init_context(cs_equation_param_t   *eqp,
                              int                    var_id,
                              int                    bflux_id,
                              cs_equation_builder_t *eqb);

/*----------------------------------------------------------------------------*/
/*
 * Destroy a cs_cdovcb_scaleq_t structure.
 */
/*----------------------------------------------------------------------------*/

void *
cs_cdovcb_scaleq_free_context(void *data);

/*----------------------------------------------------------------------------*/
/*
 * Set the initial values of the variable field taking into account
 * the boundary conditions.
 * Case of scalar-valued CDO-VCb schemes.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovcb_scaleq_init_values(cs_real_t                  t_eval,
                             const int                  field_id,
                             const cs_mesh_t           *mesh,
                             const cs_equation_param_t *eqp,
                             cs_equation_builder_t     *eqb,
                             void                      *context);

/*----------------------------------------------------------------------------*/
/*
 * Build and solve the linear system arising from a scalar steady-state
 * equation with a CDO-VCb scheme. Use for interpolation purpose from cell
 * values to vertex values.
 * One works cellwise and then process to the assembly.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovcb_scaleq_interpolate(const cs_mesh_t           *mesh,
                             const cs_real_t           *cell_values,
                             const int                  field_id,
                             const cs_equation_param_t *eqp,
                             cs_equation_builder_t     *eqb,
                             void                      *context);

/*----------------------------------------------------------------------------*/
/*
 * Build and solve the linear system arising from a scalar steady-state
 * convection-diffusion-reaction equation with a CDO-VCb scheme.  One works
 * cellwise and then process to the assembly.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovcb_scaleq_solve_steady_state(bool                       cur2prev,
                                    const cs_mesh_t           *mesh,
                                    const int                  field_id,
                                    const cs_equation_param_t *eqp,
                                    cs_equation_builder_t     *eqb,
                                    void                      *context);

/*----------------------------------------------------------------------------*/
/*
 * Build and solve the linear system arising from a scalar unsteady
 * convection-diffusion-reaction equation with a CDO-VCb scheme.  Time scheme
 * is an implicit Euler.  One works cellwise and then process to the assembly.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovcb_scaleq_solve_implicit(bool                       cur2prev,
                                const cs_mesh_t           *mesh,
                                const int                  field_id,
                                const cs_equation_param_t *eqp,
                                cs_equation_builder_t     *eqb,
                                void                      *context);

/*----------------------------------------------------------------------------*/
/*
 * Build and solve the linear system arising from a scalar unsteady
 * convection-diffusion-reaction equation with a CDO-VCb scheme. Time scheme is
 * a theta scheme. One works cellwise and then process to the assembly.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovcb_scaleq_solve_theta(bool                       cur2prev,
                             const cs_mesh_t           *mesh,
                             const int                  field_id,
                             const cs_equation_param_t *eqp,
                             cs_equation_builder_t     *eqb,
                             void                      *context);

/*----------------------------------------------------------------------------*/
/*
 * Retrieve an array of values at mesh vertices for the variable field
 * associated to the given context. The life cycle of this array is managed by
 * the code. So one does not have to free the return pointer.
 */
/*----------------------------------------------------------------------------*/

cs_real_t *
cs_cdovcb_scaleq_get_vertex_values(void *context,
                                   bool  previous);

/*----------------------------------------------------------------------------*/
/*
 * Get the computed values at mesh cells from the inverse operation w.r.t. the
 * static condensation (DoF used in the linear system are located at primal
 * vertices and field related to the structure equation is also attached to
 * primal vertices). The life cycle of this array is managed by the code. So
 * one does not have to free the return pointer.
 */
/*----------------------------------------------------------------------------*/

cs_real_t *
cs_cdovcb_scaleq_get_cell_values(void *context,
                                 bool  previous);

/*----------------------------------------------------------------------------*/
/*
 * Retrieve the array storing the source term values associated to each
 * DoF. The lifecycle of this array is managed by the code. So one does not
 * have to free the return pointer.
 */
/*----------------------------------------------------------------------------*/

cs_real_t *
cs_cdovcb_scaleq_get_source_term_values(void *context);

/*----------------------------------------------------------------------------*/
/*
 * Compute for each vertex of a boundary face, the portion of diffusive flux
 * across the boundary face. The surface attached to each vertex corresponds to
 * the intersection of its dual cell (associated to a vertex of the face) with
 * the face.  Case of scalar-valued CDO-VCb schemes.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovcb_scaleq_boundary_diff_flux(const cs_real_t           *pot_v,
                                    const cs_real_t           *pot_c,
                                    const cs_equation_param_t *eqp,
                                    const cs_property_t       *diff_pty,
                                    const cs_real_t            t_eval,
                                    cs_equation_builder_t     *eqb,
                                    void                      *context,
                                    cs_real_t                 *vf_flux);

/*----------------------------------------------------------------------------*/
/*
 * Compute the diffusive and convective flux across a list of faces.
 * Case of scalar-valued CDO-Vcb schemes.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovcb_scaleq_flux_across_plane(const cs_real_t            normal[],
                                   const cs_real_t           *pdi,
                                   const cs_equation_param_t *eqp,
                                   int                        ml_id,
                                   cs_equation_builder_t     *eqb,
                                   void                      *context,
                                   double                    *d_flux,
                                   double                    *c_flux);

/*----------------------------------------------------------------------------*/
/*
 * Cellwise and threaed computation of the diffusive flux in each cells.
 * Case of scalar-valued CDO-VCb schemes.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovcb_scaleq_diff_flux_in_cells(const cs_real_t           *v_values,
                                    const cs_real_t           *c_values,
                                    const cs_equation_param_t *eqp,
                                    const cs_property_t       *diff_pty,
                                    cs_real_t                  t_eval,
                                    cs_equation_builder_t     *eqb,
                                    void                      *context,
                                    cs_real_t                 *diff_flux);

/*----------------------------------------------------------------------------*/
/*
 * Cellwise and threaded computation of the diffusive flux across dual
 * faces. This is only an interpolation since the dual faces are not the
 * natural location for this discretization.
 * Case of scalar-valued CDO-VCb schemes.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovcb_scaleq_diff_flux_dfaces(const cs_real_t           *v_values,
                                  const cs_real_t           *c_values,
                                  const cs_equation_param_t *eqp,
                                  const cs_property_t       *diff_pty,
                                  cs_real_t                  t_eval,
                                  cs_equation_builder_t     *eqb,
                                  void                      *context,
                                  cs_real_t                 *diff_flux);

/*----------------------------------------------------------------------------*/
/*
 * Cellwise computation of the discrete gradient at vertices.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovcb_scaleq_vtx_gradient(const cs_real_t       *v_values,
                              cs_equation_builder_t *eqb,
                              void                  *context,
                              cs_real_t             *v_gradient);

/*----------------------------------------------------------------------------*/
/*
 * Read additional arrays (not defined as fields) but useful for the
 * checkpoint/restart process.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovcb_scaleq_read_restart(cs_restart_t *restart,
                              const char   *eqname,
                              void         *scheme_context);

/*----------------------------------------------------------------------------*/
/*
 * Write additional arrays (not defined as fields) but useful for the
 * checkpoint/restart process.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovcb_scaleq_write_restart(cs_restart_t *restart,
                               const char   *eqname,
                               void         *scheme_context);

/*----------------------------------------------------------------------------*/
/*
 * Operate a current to previous operation for the field associated to this
 * equation and potentially for related fields/arrays.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovcb_scaleq_current_to_previous(const cs_equation_param_t *eqp,
                                     cs_equation_builder_t     *eqb,
                                     void                      *context);

/*----------------------------------------------------------------------------*/
/*
 * Predefined extra-operations related to this equation.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovcb_scaleq_extra_post(const cs_equation_param_t *eqp,
                            cs_equation_builder_t     *eqb,
                            void                      *context);

/*----------------------------------------------------------------------------*/

#endif /* CS_CDOVCB_SCALEQ_H */
