#ifndef CS_RENUMBER_H
#define CS_RENUMBER_H

/*============================================================================
 * Optional mesh renumbering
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

#include "base/cs_base.h"
#include "mesh/cs_mesh.h"

/*============================================================================
 * Macro definitions
 *============================================================================*/

/*============================================================================
 * Type definitions
 *============================================================================*/

/* Renumbering algorithms */

/*! Cell renumbering algorithm types */
typedef enum {

  CS_RENUMBER_CELLS_SCOTCH_PART,  /*!< Subpartition for thread blocks based
                                       SCOTCH library. */
  CS_RENUMBER_CELLS_SCOTCH_ORDER, /*!< Fill-reducing ordering based on SCOTCH
                                       library. */
  CS_RENUMBER_CELLS_METIS_PART,   /*!< Subpartition for thread blocks based
                                       METIS library. */
  CS_RENUMBER_CELLS_METIS_ORDER,  /*!< Fill-reducing ordering based on METIS
                                       library. */
  CS_RENUMBER_CELLS_MORTON,       /*!< Order cells using domain-local Morton
                                       space-filling curve. */
  CS_RENUMBER_CELLS_HILBERT,      /*!< Order cells using domain-local Hilbert
                                       space-filling curve. */
  CS_RENUMBER_CELLS_RCM,          /*!< Order cells using domain-local reverse
                                       Cuthill-McKee algorithm. */
  CS_RENUMBER_CELLS_NONE          /*!< No cells renumbering */

} cs_renumber_cells_type_t;

/*! Interior faces renumbering algorithm types */
typedef enum {

  CS_RENUMBER_I_FACES_BLOCK,     /*!< No shared cell in block
                                      This should produce blocks of similar
                                      (prescribed) size across thread groups.*/
  CS_RENUMBER_I_FACES_MULTIPASS, /*!< Use multipass face numbering.
                                      This should produce a smaller number of
                                      blocks, with a diminishing number of
                                      faces per thread group.*/
  CS_RENUMBER_I_FACES_SIMD,      /*!< Renumber to allow SIMD operations in
                                      interior face->cell gather operations
                                      (such as SpMV products with native matrix
                                      representation).*/
  CS_RENUMBER_I_FACES_NONE       /*!< No interior face numbering */

} cs_renumber_i_faces_type_t;

/*! Boundary faces renumbering algorithm types */
typedef enum {

  CS_RENUMBER_B_FACES_THREAD, /*!< Renumber for threads, with one block per
                                   thread, and no cell referenced by faces in
                                   different threads blocks.*/
  CS_RENUMBER_B_FACES_SIMD,   /*!< Renumber to allow SIMD operations in boundary
                                   face->cell gather operations. */
  CS_RENUMBER_B_FACES_NONE    /*!< No boundary face numbering */

} cs_renumber_b_faces_type_t;

/*! Vertices renumbering algorithm types */
typedef enum {

  CS_RENUMBER_VERTICES_BY_CELL_ADJ, /*!< Renumbering based on cell adjacency */
  CS_RENUMBER_VERTICES_BY_FACE_ADJ, /*!< Renumbering based on face adjacency */
  CS_RENUMBER_VERTICES_NONE         /*!< No vertex renumbering */

} cs_renumber_vertices_type_t;

/* Ordering options for adjacency arrays */

/*! Ordering options for adjacency arrays */
typedef enum {
  CS_RENUMBER_ADJACENT_LOW, /*!< Lexicographical ordering with lowest adjacent
                                 id first */
  CS_RENUMBER_ADJACENT_HIGH /*!< Lexicographical ordering with highest adjacent
                                 id first */
} cs_renumber_ordering_t;

/*----------------------------------------------------------------------------
 * Function pointer to cell classification by neighbor domain modification.
 *
 * Cells are initially of class 0, and cells connected to a boundary face
 * that will be later joined, should be assigned class 1.
 *
 * After calling this function, cells connected to one or more ghost cells
 * will re-classified with a value will be based on the halo section
 * (separated based on domain first, with a base class id of 2.
 *
 * The current use includes marking cells that will be joined in future
 * operations, such as with turbomachinery.
 *
 * parameters:
 *   mesh       <->- pointer to mesh structure
 *   cell_class --> resulting cell classification
 *----------------------------------------------------------------------------*/

typedef void
(cs_renumber_cell_classify_t)(const cs_mesh_t  *mesh,
                              int               cell_class[]);

/*=============================================================================
 * Public function prototypes
 *============================================================================*/

/*----------------------------------------------------------------------------
 * Set the target number of threads for mesh renumbering.
 *
 * By default, the target number of threads is set to cs_glob_n_threads,
 * but the value may be forced using this function. This is mainly useful
 * for testing purposes.
 *
 * parameters:
 *   n_threads <-- target number of threads for mesh numbering
 *----------------------------------------------------------------------------*/

void
cs_renumber_set_n_threads(int  n_threads);

/*----------------------------------------------------------------------------
 * Return the target number of threads for mesh renumbering.
 *
 * returns:
 *   the target number of threads for mesh numbering
 *----------------------------------------------------------------------------*/

int
cs_renumber_get_n_threads(void);

/*----------------------------------------------------------------------------
 * Set the minimum sunset sizes when renumbering for threads.
 *
 * parameters:
 *   min_i_subset_size <-- minimum number of interior faces per
 *                         thread per group
 *   min_b_subset_size <-- minimum number of boundary faces per
 *                         thread per group
 *----------------------------------------------------------------------------*/

void
cs_renumber_set_min_subset_size(cs_lnum_t  min_i_subset_size,
                                cs_lnum_t  min_b_subset_size);

/*----------------------------------------------------------------------------
 * Get the minimum sunset sizes when renumbering for threads.
 *
 *   min_i_subset_size --> minimum number of interior faces per
 *                         thread per group, or NULL
 *   min_b_subset_size --> minimum number of boundary faces per
 *                         thread per group, or NULL
 *----------------------------------------------------------------------------*/

void
cs_renumber_get_min_subset_size(cs_lnum_t  *min_i_subset_size,
                                cs_lnum_t  *min_b_subset_size);

/*----------------------------------------------------------------------------*/
/*
 * \brief Set the relaxtion factor for rebalancing with the
 *        multipass algorithm.
 *
 * A relaxation factor of 0 disables rebalancing.
 *
 * Depending on the mesh numbering, rebalancing may interfere with the
 * multigrid algorithm's coarsening, especially in the presence of
 * cell renumbering. In some cases, the coarsening will be less constrained
 * and lead to better aggregation (and performance) when combining
 * cells renumbering and multipass interior faces renumbering with no
 * reblancing (i. e. with a relaxation factor of 0).
 *
 * \param[in]  relaxation_factor  multipass renumbering rebalance step
 *                                 relaxation factor.
 */
/*----------------------------------------------------------------------------*/

void
cs_renumber_set_multipass_rebalance_factor(float  relaxation_factor);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get the relaxtion factor for rebalancing with the
 *        multipass algorithm.
 *
 * \return  relaxation factor for multipass renumbering rebalance step.
 */
/*----------------------------------------------------------------------------*/

float
cs_renumber_get_multipass_rebalance_factor(void);

/*----------------------------------------------------------------------------*/
/*
 * \brief Select the algorithm for mesh renumbering.
 *
 * \param[in]  halo_adjacent_cells_last  if true, cells adjacent to ghost cells
 *                                       will be placed last
 *                                       (after pre-numbering)
 * \param[in]  halo_adjacent_faces_last  if true, interior faces adjacent to
 *                                       ghost cells will be placed last
 *                                       (after pre-numbering)
 * \param[in]  i_faces_base_ordering     pre-ordering of interior faces by
 *                                       lowest or highest adjacent cell id
 * \param[in]  cells_pre_numbering       algorithm for cells pre-numbering
 * \param[in]  cells_numbering           algorithm for cells numbering
 * \param[in]  i_faces_numbering         algorithm for interior faces numbering
 * \param[in]  b_faces_numbering         algorithm for boundary faces numbering
 * \param[in]  vertices_numbering        algorithm for vertices numbering
 */
/*----------------------------------------------------------------------------*/

void
cs_renumber_set_algorithm(bool                         halo_adjacent_cells_last,
                          bool                         halo_adjacent_faces_last,
                          cs_renumber_ordering_t       i_faces_base_ordering,
                          cs_renumber_cells_type_t     cells_pre_numbering,
                          cs_renumber_cells_type_t     cells_numbering,
                          cs_renumber_i_faces_type_t   i_faces_numbering,
                          cs_renumber_b_faces_type_t   b_faces_numbering,
                          cs_renumber_vertices_type_t  vertices_numbering);

/*----------------------------------------------------------------------------*/
/*
 * \brief Return the algorithms for mesh renumbering.
 *
 * Any argument may be passed NULL if this option is not queried.
 *
 * \param[out]  halo_adjacent_cells_last  if true, cells adjacent to ghost cells
 *                                        will be placed last
 *                                        (after pre-numbering)
 * \param[out]  halo_adjacent_faces_last  if true, interior faces adjacent to
 *                                        ghost cells will be placed last
 *                                        (after pre-numbering)
 * \param[out]  i_faces_base_ordering     pre-ordering of interior faces by
 *                                        lowest or highest adjacent cell id
 * \param[out]  cells_pre_numbering       algorithm for cells pre-numbering
 * \param[out]  cells_numbering           algorithm for cells numbering
 * \param[out]  i_faces_numbering         algorithm for interior faces numbering
 * \param[out]  b_faces_numbering         algorithm for boundary faces numbering
 * \param[out]  vertices_numbering        algorithm for vertices numbering
 */
/*----------------------------------------------------------------------------*/

void
cs_renumber_get_algorithm(bool                        *halo_adjacent_cells_last,
                          bool                        *halo_adjacent_faces_last,
                          cs_renumber_ordering_t      *i_faces_base_ordering,
                          cs_renumber_cells_type_t    *cells_pre_numbering,
                          cs_renumber_cells_type_t    *cells_numbering,
                          cs_renumber_i_faces_type_t  *i_faces_numbering,
                          cs_renumber_b_faces_type_t  *b_faces_numbering,
                          cs_renumber_vertices_type_t *vertices_numbering);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Register cell classification modifier function for renumbering.
 *
 * This is currently used by turbomachinery joining, for which cells
 * adjacent to faces with delayed joining may need to be identified for
 * certain algorithm settings.
 *
 * Currently, a single such function may be registered.
 *
 * \param[in, out]  func  pointer to cell classification modifier to register
 */
/*----------------------------------------------------------------------------*/

void
cs_renumber_set_cell_classify(cs_renumber_cell_classify_t  *func);

/*----------------------------------------------------------------------------
 * Renumber mesh elements for vectorization or threading depending on code
 * options and target machine.
 *
 * Renumbering cells may also allow improving locality (and favor faces
 * renumbering).
 * It is also possible to place cells connected to ghost cells last,
 * which may be useful to enable computation/communication overlap.
 *
 * If new_to_old pointers are provided, the new to old mappings will
 * be passed to this pointer. The caller then takes ownership and is
 * responsible for freeing them
 *
 * parameters:
 *   mesh       <->  pointer to global mesh structure
 *   cell_n2o   <-> pointer to new to old cells array, or nullptr
 *   i_face_n2o <-> pointer to new to old interior faces array, or nullptr
 *   b_face_n2o <-> pointer to new to old boundary faces array, or nullptr
 *   vtx_n2o    <-> pointer to new to old vertices array, or nullptr
 *----------------------------------------------------------------------------*/

void
cs_renumber_mesh(cs_mesh_t   *mesh,
                 cs_lnum_t  **cell_n2o,
                 cs_lnum_t  **i_face_n2o,
                 cs_lnum_t  **b_face_n2o,
                 cs_lnum_t  **vtx_n2o);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Renumber cells depending on code options and target machine.
 *
 * parameters:
 *   mesh  <->  pointer to global mesh structure
 *
 * \param[in, out]  mesh  pointer to global mesh structure
 */
/*----------------------------------------------------------------------------*/

void
cs_renumber_cells(cs_mesh_t  *mesh);

/*----------------------------------------------------------------------------
 * Renumber interior faces for vectorization or threading depending on code
 * options and target machine.
 *
 * parameters:
 *   mesh  <->  pointer to global mesh structure
 *----------------------------------------------------------------------------*/

void
cs_renumber_i_faces(cs_mesh_t  *mesh);

/*----------------------------------------------------------------------------
 * Renumber interior faces by global number.
 *
 * This effectively resets the interior faces to their initial numbering.
 *
 * parameters:
 *   mesh  <->  pointer to global mesh structure
 *----------------------------------------------------------------------------*/

void
cs_renumber_i_faces_by_gnum(cs_mesh_t  *mesh);

/*----------------------------------------------------------------------------
 * Renumber boundary faces for vectorization or threading depending on code
 * options and target machine.
 *
 * parameters:
 *   mesh  <->  pointer to global mesh structure
 *----------------------------------------------------------------------------*/

void
cs_renumber_b_faces(cs_mesh_t  *mesh);

/*----------------------------------------------------------------------------
 * Renumber boundary faces by global number.
 *
 * This effectively resets the boundary faces to their initial numbering.
 *
 * parameters:
 *   mesh  <->  pointer to global mesh structure
 *----------------------------------------------------------------------------*/

void
cs_renumber_b_faces_by_gnum(cs_mesh_t  *mesh);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Renumber boundary faces such that selected faces appear last
 *        and will be ignored.
 *
 * Those faces will appear last, and the local number of boundary faces set
 * to the number of remaining faces; cs_mesh_n_b_faces_true() allows accessing
 * the full boundary faces list.
 *
 * \param[in, out]  mesh      pointer to global mesh structure
 * \param[in]       n_faces   number of selected faces
 * \param[in]       face_ids  number of selected faces
 */
/*----------------------------------------------------------------------------*/

void
cs_renumber_b_faces_select_ignore(cs_mesh_t        *mesh,
                                  cs_lnum_t         n_faces,
                                  const cs_lnum_t   face_ids[]);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Renumber vertices depending on code options and target machine.
 *
 * parameters:
 *   mesh  <->  pointer to global mesh structure
 *
 * \param[in, out]  mesh  pointer to global mesh structure
 */
/*----------------------------------------------------------------------------*/

void
cs_renumber_vertices(cs_mesh_t  *mesh);

/*----------------------------------------------------------------------------*/

#endif /* CS_RENUMBER_H */
