#ifndef CS_CDOVB_SCALEQ_H
#define CS_CDOVB_SCALEQ_H

/*============================================================================
 * Build an algebraic CDO vertex-based system for unsteady convection diffusion
 * reaction of scalar-valued equations with source terms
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

#include "alge/cs_matrix.h"
#include "base/cs_base.h"
#include "base/cs_field.h"
#include "base/cs_time_step.h"
#include "cdo/cs_cdo_connect.h"
#include "cdo/cs_cdo_local.h"
#include "cdo/cs_cdo_quantities.h"
#include "cdo/cs_cdo_toolbox.h"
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
 * Check if the generic structures for building a CDO-Vb scheme are allocated
 */
/*----------------------------------------------------------------------------*/

bool
cs_cdovb_scaleq_is_initialized(void);

/*----------------------------------------------------------------------------*/
/*
 * Allocate work buffer and general structures related to CDO vertex-based
 * schemes. Set shared pointers.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovb_scaleq_init_sharing(const cs_cdo_quantities_t *quant,
                             const cs_cdo_connect_t    *connect,
                             const cs_time_step_t      *time_step);

/*----------------------------------------------------------------------------*/
/*
 * Retrieve work buffers used for building a CDO system cellwise
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovb_scaleq_get(cs_cell_sys_t     **csys,
                    cs_cell_builder_t **cb);

/*----------------------------------------------------------------------------*/
/*
 * Free work buffer and general structure related to CDO vertex-based schemes
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovb_scaleq_finalize_sharing(void);

/*----------------------------------------------------------------------------*/
/*
 * Initialize a cs_cdovb_scaleq_t structure storing data useful for building
 * and managing such a scheme.
 */
/*----------------------------------------------------------------------------*/

void *
cs_cdovb_scaleq_init_context(cs_equation_param_t   *eqp,
                             int                    var_id,
                             int                    bflux_id,
                             cs_equation_builder_t *eqb);

/*----------------------------------------------------------------------------*/
/*
 * Destroy a cs_cdovb_scaleq_t structure.
 */
/*----------------------------------------------------------------------------*/

void *
cs_cdovb_scaleq_free_context(void *scheme_context);

/*----------------------------------------------------------------------------*/
/*
 * Set the boundary conditions known from the settings. Define an indirection
 * array for the enforcement of internal DoFs only if needed.
 * Case of scalar-valued CDO-Vb schemes.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovb_scaleq_setup(cs_real_t                  t_eval,
                      const cs_mesh_t           *mesh,
                      const cs_equation_param_t *eqp,
                      cs_equation_builder_t     *eqb,
                      cs_flag_t                  vtx_bc_flag[]);

/*----------------------------------------------------------------------------*/
/*
 * Set the main properties before the main loop on cells.
 * Case of scalar-valued CDO-Vb schemes.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovb_scaleq_init_properties(int                        t_id,
                                cs_real_t                  t_eval,
                                const cs_equation_param_t *eqp,
                                cs_equation_builder_t     *eqb,
                                void                      *context);

/*----------------------------------------------------------------------------*/
/*
 * Build the cell system for the given cell id when the build occurs in a
 * coupled system. Case of scalar-valued CDO-Vb schemes.
 * Warning: The treatment of the BCs differs from the "standard" case. Up to
 * now, one assumes a Dirichlet or a Neumann for all equations (i.e. all
 * blocks) and only an algebraic treatment is performed.
 * This function may be called inside an openMP loop.
 */
/*----------------------------------------------------------------------------*/

double
cs_cdovb_scaleq_build_block_implicit(int                           t_id,
                                     cs_lnum_t                     c_id,
                                     bool                          diag_block,
                                     const cs_real_t               f_val[],
                                     const cs_equation_param_t    *eqp,
                                     cs_equation_builder_t        *eqb,
                                     void                         *context,
                                     cs_cell_builder_t            *cb,
                                     cs_cell_sys_t                *csys);

/*----------------------------------------------------------------------------*/
/*
 * Build the cell system for the given cell id when the build occurs in a
 * coupled system.
 * Case of scalar-valued CDO-Vb schemes with an incremental formulation
 * of the modified Picard algorithm.
 *
 * Warnings:
 * 1. The treatment of the BCs differs from the "standard" case.  Up to now,
 * one assumes a Dirichlet or a Neumann for all equations (i.e. all blocks) and
 * only an algebraic treatment is performed.
 * 2. The increment is associated to a modified Picard algorithm meaning that
 * the unsteady term is treated differently.
 * This function may be called inside an openMP loop.
 */
/*----------------------------------------------------------------------------*/

double
cs_cdovb_scaleq_build_block_implicit_incr(int                        t_id,
                                          cs_lnum_t                  c_id,
                                          bool                       diag_block,
                                          const cs_real_t            f_val[],
                                          const cs_equation_param_t *eqp,
                                          cs_equation_builder_t     *eqb,
                                          void                      *context,
                                          cs_cell_builder_t         *cb,
                                          cs_cell_sys_t             *csys);

/*----------------------------------------------------------------------------*/
/*
 * Set the initial values of the variable field taking into account
 * the boundary conditions.
 * Case of scalar-valued CDO-Vb schemes.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovb_scaleq_init_values(cs_real_t                  t_eval,
                            const int                  field_id,
                            const cs_mesh_t           *mesh,
                            const cs_equation_param_t *eqp,
                            cs_equation_builder_t     *eqb,
                            void                      *context);

/*----------------------------------------------------------------------------*/
/*
 * Build and solve the linear system arising from a scalar steady-state
 * convection/diffusion/reaction equation with a CDO-Vb scheme. One works
 * cellwise and then process to the assembly.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovb_scaleq_solve_steady_state(bool                       cur2prev,
                                   const cs_mesh_t           *mesh,
                                   const int                  field_id,
                                   const cs_equation_param_t *eqp,
                                   cs_equation_builder_t     *eqb,
                                   void                      *context);

/*----------------------------------------------------------------------------*/
/*
 * Build and solve the linear system arising from a scalar steady-state
 * convection/diffusion/reaction equation with a CDO-Vb scheme. One works
 * cellwise and then process to the assembly.
 *
 * Variant with an incremental approach. The system is modified to fit the
 * incremental form (unknows are the increments and rhs corresponds to a
 * residual). This is useful when the resolution is embedded into a non-linear
 * process.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovb_scaleq_solve_steady_state_incr(bool                       cur2prev,
                                        const cs_mesh_t           *mesh,
                                        const int                  field_id,
                                        const cs_equation_param_t *eqp,
                                        cs_equation_builder_t     *eqb,
                                        void                      *context);

/*----------------------------------------------------------------------------*/
/*
 * Build and solve the linear system arising from a scalar unsteady
 * convection-diffusion-reaction equation with a CDO-Vb scheme.
 * Implicit time scheme is used to progress in time.
 * One works cellwise and then process to the assembly.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovb_scaleq_solve_implicit(bool                       cur2prev,
                               const cs_mesh_t           *mesh,
                               const int                  field_id,
                               const cs_equation_param_t *eqp,
                               cs_equation_builder_t     *eqb,
                               void                      *context);

/*----------------------------------------------------------------------------*/
/*
 * Build and solve the linear system arising from a scalar unsteady
 * convection/diffusion/reaction equation with a CDO-Vb scheme.
 * Implicit time scheme with incremental approach.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovb_scaleq_solve_implicit_incr(bool                       cur2prev,
                                    const cs_mesh_t           *mesh,
                                    const int                  field_id,
                                    const cs_equation_param_t *eqp,
                                    cs_equation_builder_t     *eqb,
                                    void                      *context);

/*----------------------------------------------------------------------------*/
/*
 * Build and solve the linear system arising from a scalar unsteady
 * convection/diffusion/reaction equation with a CDO-Vb scheme.
 * Theta time scheme is used to progress in time.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovb_scaleq_solve_theta(bool                       cur2prev,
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
cs_cdovb_scaleq_get_vertex_values(void *context,
                                  bool  previous);

/*----------------------------------------------------------------------------*/
/*
 * Compute an array of values at mesh cells by interpolating the variable field
 * associated to the given context located at mesh vertices. The life cycle of
 * this array is managed by the code. So one does not have to free the return
 * pointer.
 */
/*----------------------------------------------------------------------------*/

cs_real_t *
cs_cdovb_scaleq_get_cell_values(void *context,
                                bool  previous);

/*----------------------------------------------------------------------------*/
/*
 * Retrieve the array storing the source term values at dual mesh cells. If
 * this array does not exist, it is allocated and build using the current
 * state. The lifec ycle of this array is managed by the code. So one does not
 * have to free the return pointer.
 */
/*----------------------------------------------------------------------------*/

cs_real_t *
cs_cdovb_scaleq_get_source_term_values(const cs_equation_param_t *eqp,
                                       cs_equation_builder_t     *eqb,
                                       void                      *context);

/*----------------------------------------------------------------------------*/
/*
 * Compute the balance for an equation over the full computational domain
 * between time t_cur and t_cur + dt_cur.
 * Case of scalar-valued CDO vertex-based scheme.
 */
/*----------------------------------------------------------------------------*/

cs_cdo_balance_t *
cs_cdovb_scaleq_balance(const cs_equation_param_t *eqp,
                        cs_equation_builder_t     *eqb,
                        void                      *context);

/*----------------------------------------------------------------------------*/
/*
 * Compute the cellwise stiffness matrix associated to the property given as a
 * parameter and multiply it by the "pot" array to define the resulting array
 * associated to entities defined at res_loc.
 * Case of scalar-valued CDO vertex-based scheme.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovb_scaleq_apply_stiffness(const cs_equation_param_t *eqp,
                                cs_equation_builder_t     *eqb,
                                void                      *context,
                                const cs_property_t       *pty,
                                const cs_real_t           *pot,
                                cs_flag_t                  res_loc,
                                cs_real_t                 *res);

/*----------------------------------------------------------------------------*/
/*
 * Compute for each vertex of a boundary face, the portion of diffusive flux
 * across the boundary face. The surface attached to each vertex corresponds to
 * the intersection of its dual cell (associated to a vertex of the face) with
 * the face.
 * Case of scalar-valued CDO-Vb schemes.
 * Remark: vf_flux has to be allocated to bf2v_idx[n_b_faces]
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovb_scaleq_boundary_diff_flux(const cs_real_t           *values,
                                   const cs_equation_param_t *eqp,
                                   const cs_property_t       *diff_pty,
                                   const cs_real_t            t_eval,
                                   cs_equation_builder_t     *eqb,
                                   void                      *context,
                                   cs_real_t                 *vf_flux);

/*----------------------------------------------------------------------------*/
/*
 * Compute the diffusive and convective flux across a list of faces.
 * Case of scalar-valued CDO-Vb schemes
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovb_scaleq_flux_across_plane(const cs_real_t            normal[],
                                  const cs_real_t           *pdi,
                                  const cs_equation_param_t *eqp,
                                  int                        ml_id,
                                  cs_equation_builder_t     *eqb,
                                  void                      *context,
                                  double                    *d_flux,
                                  double                    *c_flux);

/*----------------------------------------------------------------------------*/
/*
 * Cellwise and threaded computation of an approximation of a constant
 * diffusive flux (a vector) in each cell.
 * Case of scalar-valued CDO-Vb schemes
  */
/*----------------------------------------------------------------------------*/

void
cs_cdovb_scaleq_diff_flux_in_cells(const cs_real_t           *values,
                                   const cs_equation_param_t *eqp,
                                   const cs_property_t       *diff_pty,
                                   cs_real_t                  t_eval,
                                   cs_equation_builder_t     *eqb,
                                   void                      *eq_context,
                                   cs_real_t                 *diff_flux);

/*----------------------------------------------------------------------------*/
/*
 * Cellwise and threaded computation of the diffusive flux accross dual faces
 * (a scalar) in each cell.
 * Case of scalar-valued CDO-Vb schemes
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovb_scaleq_diff_flux_dfaces(const cs_real_t           *values,
                                 const cs_equation_param_t *eqp,
                                 const cs_property_t       *diff_pty,
                                 cs_real_t                  t_eval,
                                 cs_equation_builder_t     *eqb,
                                 void                      *eq_context,
                                 cs_real_t                 *diff_flux);

/*----------------------------------------------------------------------------*/
/*
 * Operate a current to previous operation for the field associated to this
 * equation and potentially for related fields/arrays.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovb_scaleq_current_to_previous(const cs_equation_param_t *eqp,
                                    cs_equation_builder_t     *eqb,
                                    void                      *context);

/*----------------------------------------------------------------------------*/
/*
 * Predefined extra-operations related to this equation.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdovb_scaleq_extra_post(const cs_equation_param_t *eqp,
                           cs_equation_builder_t     *eqb,
                           void                      *context);

/*----------------------------------------------------------------------------*/

#endif /* CS_CDOVB_SCALEQ_H */
