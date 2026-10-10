/*============================================================================
 * Handle successive mesh preprocessing operations.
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

/*----------------------------------------------------------------------------
 * Standard C library headers
 *----------------------------------------------------------------------------*/

#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/*----------------------------------------------------------------------------
 * Local headers
 *----------------------------------------------------------------------------*/

#include "bft/bft_error.h"
#include "bft/bft_printf.h"

#include "base/cs_boundary_zone.h"
#include "base/cs_ext_neighborhood.h"
#include "base/cs_internal_coupling.h"
#include "base/cs_log.h"
#include "base/cs_map.h"
#include "base/cs_mem.h"
#include "base/cs_parall.h"
#include "mesh/cs_partition.h"
#include "base/cs_porosity_from_scan.h"
#include "base/cs_porous_model.h"
#include "base/cs_post.h"
#include "base/cs_prototypes.h"
#include "base/cs_preprocessor_data.h"
#include "base/cs_renumber.h"
#include "base/cs_timer_stats.h"
#include "base/cs_velocity_pressure.h"
#include "base/cs_volume_zone.h"

#include "gui/cs_gui.h"
#include "gui/cs_gui_mesh.h"

#include "base/cs_parameters.h"
#include "base/cs_selector.h"
#include "base/cs_tree.h"

#include "mesh/cs_mesh.h"
#include "mesh/cs_mesh_boundary.h"
#include "mesh/cs_mesh_boundary_layer.h"
#include "mesh/cs_mesh_cartesian.h"
#include "mesh/cs_mesh_extrude.h"
#include "mesh/cs_mesh_from_builder.h"
#include "mesh/cs_mesh_location.h"
#include "mesh/cs_mesh_quantities.h"
#include "mesh/cs_mesh_refine.h"
#include "mesh/cs_mesh_remove.h"
#include "mesh/cs_mesh_save.h"
#include "mesh/cs_mesh_smoother.h"
#include "mesh/cs_mesh_to_builder.h"
#include "mesh/cs_mesh_warping.h"
#include "mesh/cs_join.h"
#include "mesh/cs_join_perio.h"

/*----------------------------------------------------------------------------
 * Header for the current file
 *----------------------------------------------------------------------------*/

#include "base/cs_preprocess.h"

/*=============================================================================
 * Additional doxygen documentation
 *============================================================================*/

/*!
  \file cs_preprocess.cpp
        Handle successive preprocessing operations.
*/

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*=============================================================================
 * Macro definitions
 *============================================================================*/

/*============================================================================
 * Type definitions
 *============================================================================*/

/*============================================================================
 * Static global variables
 *============================================================================*/

/*============================================================================
 * Private function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Log performance-related information.
 *
 * \param  wt  associated wall-clock time
 */
/*----------------------------------------------------------------------------*/

static void
_preprocess_log_performance(double  wt)
{
  const cs_mesh_t *m = cs_glob_mesh;

  cs_log_printf(CS_LOG_PERFORMANCE,
                _("\n"
                  "Total elapsed time for preprocessing:  %.3f s\n"),
                wt);

  cs_log_printf(CS_LOG_PERFORMANCE,
                _("\n"
                  "Mesh size:\n"
                  "  Number of cells:                     %llu\n"
                  "  Number of interior faces:            %llu\n"
                  "  Number of boundary faces:            %llu\n"
                  "  Number of vertices:                  %llu\n"),
                (unsigned long long)m->n_g_cells,
                (unsigned long long)m->n_g_i_faces,
                (unsigned long long)m->n_g_b_faces,
                (unsigned long long)m->n_g_vertices);

  cs_log_printf(CS_LOG_PERFORMANCE, "\n");
  cs_log_separator(CS_LOG_PERFORMANCE);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Ensure mesh halo is built if needed for non-joining operations.
 *
 * \param[in, out]  m           pointer to mesh
 * \param[in]       halo_type   type of halo (standard or extended)
 * \param[in]       verbosirty  verbosity)
 */
/*----------------------------------------------------------------------------*/

static void
_preprocess_mesh_ensure_halo(cs_mesh_t        *m,
                             cs_halo_type_t    halo_type,
                             int               verbosity)
{
  bool rebuild_halo = false;
  if (m->halo == nullptr) {
    if (   m->n_domains > 1 || m->n_init_perio > 0 || cs_glob_n_ranks > 1
        || halo_type == CS_HALO_EXTENDED) {
      rebuild_halo = true;
    }
  }
  else if (m->halo_type != halo_type)
    rebuild_halo = true;

  if (rebuild_halo) {
    /* In case of extended neighborhood, existing halo
       cell ids in face connectivity must be reset, as algorithm
       in cs_mesh_halo_define assumes the face connectivity
       is "fresh". */
    if (m->halo != nullptr) {
      cs_mesh_to_builder_perio_faces(m, cs_glob_mesh_builder);
      cs_mesh_free_halo(m);
    }
    cs_mesh_init_halo(m, cs_glob_mesh_builder, halo_type,
                      verbosity, true);
  }

  cs_mesh_update_auxiliary(m);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Execute a face joining operation on a mesh.
 */
/*----------------------------------------------------------------------------*/

static void
_preprocess_op_face_joining([[maybe_unused]] cs_mesh_t  *m,
                            cs_tree_node_t              *tn)
{
  const char *op_name = cs_tree_node_get_child_value_str(tn, "name");
  assert(op_name != nullptr);

  const char _default_criteria[] = "all[]";
  const char *selector = cs_tree_node_get_child_value_str(tn, "selector");
  if (selector == nullptr) selector = _default_criteria;

  const cs_real_t *v_r = cs_tree_node_get_child_values_real(tn, "fraction");
  double fraction = (v_r != nullptr) ? v_r[0] : 0.1;

  v_r = cs_tree_node_get_child_values_real(tn, "plane");
  double plane = (v_r != nullptr) ? v_r[0] : 25.0;

  const int *v_i = cs_tree_node_get_child_values_int(tn, "verbosity");
  int verbosity = (v_i != nullptr) ? v_i[0] : 1;

  v_i = cs_tree_node_get_child_values_int(tn, "visualization");
  int visualization = (v_i != nullptr) ? v_i[0] : 1;

  cs_join_param_t join_param(selector, (float)fraction, (float)plane,
                             verbosity, visualization);

  const cs_real_t *mtf = cs_tree_node_get_child_values_real(tn, "mtf");
  if (mtf != nullptr) {
    const cs_real_t *pmf = cs_tree_node_get_child_values_real(tn, "pmf");
    const int *tcm = cs_tree_node_get_child_values_int(tn, "tcm");
    const int *icm = cs_tree_node_get_child_values_int(tn, "icm");
    const int *max_break = cs_tree_node_get_child_values_int(tn, "max_break");
    const int *max_sf = cs_tree_node_get_child_values_int(tn, "max_sub_faces");
    const int *tml = cs_tree_node_get_child_values_int(tn, "tml");
    const int *tmb = cs_tree_node_get_child_values_int(tn, "tmb");
    const cs_real_t *tmr = cs_tree_node_get_child_values_real(tn, "tmr");
    const cs_real_t *tmr_d
      = cs_tree_node_get_child_values_real(tn, "tmr_distrib");
    join_param.set_advanced_param(mtf ? mtf[0] : 1.0,
                                  pmf ? pmf[0] : 0.05,
                                  tcm ? tcm[0] : 1,
                                  icm ? icm[0] : 1,
                                  max_break ? max_break[0] : 500,
                                  max_sf ? max_sf[0] : 200,
                                  tml ? tml[0] : 30,
                                  tmb ? tmb[0] : 25,
                                  tmr ? tmr[0] : 5.0,
                                  tmr_d ? tmr_d[0] : 2.0);
  }

  cs_join(join_param, op_name);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Execute a periodicity operation on a mesh.
 */
/*----------------------------------------------------------------------------*/

static void
_preprocess_op_periodicity([[maybe_unused]] cs_mesh_t  *m,
                           cs_tree_node_t              *tn)
{
  const char *mode = cs_tree_node_get_tag(tn, "mode");
  if (mode == nullptr)
    mode = cs_tree_node_get_child_value_str(tn, "mode");
  if (mode == nullptr)
    mode = "translation";

  const char *op_name = cs_tree_node_get_child_value_str(tn, "name");
  assert(op_name != nullptr);

  const char _default_criteria[] = "all[]";
  const char *selector = cs_tree_node_get_child_value_str(tn, "selector");
  if (selector == nullptr) selector = _default_criteria;

  const cs_real_t *v_r = cs_tree_node_get_child_values_real(tn, "fraction");
  double fraction = (v_r != nullptr) ? v_r[0] : 0.1;

  v_r = cs_tree_node_get_child_values_real(tn, "plane");
  double plane = (v_r != nullptr) ? v_r[0] : 25.0;

  const int *v_i = cs_tree_node_get_child_values_int(tn, "verbosity");
  int verbosity = (v_i != nullptr) ? v_i[0] : 1;

  v_i = cs_tree_node_get_child_values_int(tn, "visualization");
  int visualization = (v_i != nullptr) ? v_i[0] : 1;

  cs_join_param_t join_param(selector, (float)fraction, (float)plane,
                             verbosity, visualization);

  if (!strcmp(mode, "translation")) {
    double trans[3] = {0.0, 0.0, 0.0};
    cs_tree_node_t *t_node = cs_tree_node_get_child(tn, "translation");
    cs_tree_node_t *src = (t_node != nullptr) ? t_node : tn;
    const cs_real_t *val
      = cs_tree_node_get_child_values_real(src, "translation_x");
    if (val) trans[0] = val[0];
    val = cs_tree_node_get_child_values_real(src, "translation_y");
    if (val) trans[1] = val[0];
    val = cs_tree_node_get_child_values_real(src, "translation_z");
    if (val) trans[2] = val[0];

    join_param.set_perio_translation(trans);
  }
  else if (!strcmp(mode, "rotation")) {
    double angle = 0.0;
    double axis[3] = {0.0, 0.0, 1.0};
    double invariant[3] = {0.0, 0.0, 0.0};
    cs_tree_node_t *r_node = cs_tree_node_get_child(tn, "rotation");
    cs_tree_node_t *src = (r_node != nullptr) ? r_node : tn;
    const cs_real_t *val = cs_tree_node_get_child_values_real(src, "angle");
    if (!val) val = cs_tree_node_get_child_values_real(src, "rotation_angle");
    if (val) angle = val[0];

    val = cs_tree_node_get_child_values_real(src, "axis_x");
    if (val) axis[0] = val[0];
    val = cs_tree_node_get_child_values_real(src, "axis_y");
    if (val) axis[1] = val[0];
    val = cs_tree_node_get_child_values_real(src, "axis_z");
    if (val) axis[2] = val[0];

    val = cs_tree_node_get_child_values_real(src, "invariant_x");
    if (val) invariant[0] = val[0];
    val = cs_tree_node_get_child_values_real(src, "invariant_y");
    if (val) invariant[1] = val[0];
    val = cs_tree_node_get_child_values_real(src, "invariant_z");
    if (val) invariant[2] = val[0];

    join_param.set_perio_rotation(angle, axis, invariant);
  }
  else if (!strcmp(mode, "mixed")) {
    double matrix[3][4];
    cs_tree_node_t *m_node = cs_tree_node_get_child(tn, "mixed");
    cs_tree_node_t *src = (m_node != nullptr) ? m_node : tn;
    for (int r = 0; r < 3; r++) {
      for (int c = 0; c < 4; c++) {
        char tag[32];
        snprintf(tag, sizeof(tag), "matrix_%d%d", r + 1, c + 1);
        const cs_real_t *val = cs_tree_node_get_child_values_real(src, tag);
        if (val)
          matrix[r][c] = val[0];
        else
          matrix[r][c] = (r == c && r < 3) ? 1.0 : 0.0;
      }
    }
    join_param.set_perio_mixed(matrix);
  }

  const cs_real_t *mtf = cs_tree_node_get_child_values_real(tn, "mtf");
  if (mtf != nullptr) {
    const cs_real_t *pmf = cs_tree_node_get_child_values_real(tn, "pmf");
    const int *tcm = cs_tree_node_get_child_values_int(tn, "tcm");
    const int *icm = cs_tree_node_get_child_values_int(tn, "icm");
    const int *max_break = cs_tree_node_get_child_values_int(tn, "max_break");
    const int *max_sf = cs_tree_node_get_child_values_int(tn, "max_sub_faces");
    const int *tml = cs_tree_node_get_child_values_int(tn, "tml");
    const int *tmb = cs_tree_node_get_child_values_int(tn, "tmb");
    const cs_real_t *tmr = cs_tree_node_get_child_values_real(tn, "tmr");
    const cs_real_t *tmr_d
      = cs_tree_node_get_child_values_real(tn, "tmr_distrib");
    join_param.set_advanced_param(mtf ? mtf[0] : 1.0,
                                  pmf ? pmf[0] : 0.05,
                                  tcm ? tcm[0] : 1,
                                  icm ? icm[0] : 1,
                                  max_break ? max_break[0] : 500,
                                  max_sf ? max_sf[0] : 200,
                                  tml ? tml[0] : 30,
                                  tmb ? tmb[0] : 25,
                                  tmr ? tmr[0] : 5.0,
                                  tmr_d ? tmr_d[0] : 2.0);
  }

  cs_join(join_param, op_name);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Execute a boundary insertion operation on a mesh.
 */
/*----------------------------------------------------------------------------*/

static void
_preprocess_op_boundary_insert(cs_mesh_t        *m,
                               cs_tree_node_t  *tn)
{
  const char _default_criteria[] = "all[]";
  const char *selector = cs_tree_node_get_child_value_str(tn, "selector");
  if (selector == nullptr) selector = _default_criteria;

  cs_lnum_t n_selected_faces = 0;
  cs_lnum_t *selected_faces = nullptr;
  CS_MALLOC(selected_faces, m->n_i_faces, cs_lnum_t);

  cs_selector_get_i_face_list(selector,
                              &n_selected_faces,
                              selected_faces);

  if (n_selected_faces > 0)
    cs_mesh_boundary_insert(m,
                            n_selected_faces,
                            selected_faces);

  CS_FREE(selected_faces);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Extract and set extrusion face info for a zone or subset.
 *
 * \param[in, out]  efi             pointer to extrusion face info
 * \param[in]       node            pointer to tree node (operation or subset)
 * \param[in, out]  selected_faces  buffer for face selection
 */
/*----------------------------------------------------------------------------*/

static void
_preprocess_extrude_zone(cs_mesh_extrude_face_info_t  *efi,
                         cs_tree_node_t               *node,
                         cs_lnum_t                    *selected_faces)
{
  const char _default_criteria[] = "all[]";
  const char *selector = cs_tree_node_get_child_value_str(node, "selector");
  if (selector == nullptr) selector = _default_criteria;

  const int *v_i = cs_tree_node_get_child_values_int(node, "layers_number");
  int n_layers = (v_i != nullptr) ? v_i[0] : 2;

  const cs_real_t *v_r = cs_tree_node_get_child_values_real(node, "thickness");
  double thickness = (v_r != nullptr) ? v_r[0] : 1.0;

  v_r = cs_tree_node_get_child_values_real(node, "reason");
  double reason = (v_r != nullptr) ? v_r[0] : 1.5;

  cs_lnum_t n_selected_faces = 0;
  cs_selector_get_b_face_list(selector,
                              &n_selected_faces,
                              selected_faces);

  if (n_selected_faces > 0)
    cs_mesh_extrude_set_info_by_zone(efi,
                                     n_layers,
                                     thickness,
                                     reason,
                                     n_selected_faces,
                                     selected_faces);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Execute an extrusion operation subset on a mesh.
 *
 * \param[in, out]  m   pointer to mesh structure
 * \param[in]       tn  pointer to tree node (operation or subset)
 */
/*----------------------------------------------------------------------------*/

static void
_preprocess_op_extrude_subset(cs_mesh_t        *m,
                              cs_tree_node_t  *tn)
{
  const char _default_criteria[] = "all[]";
  const char *selector = cs_tree_node_get_child_value_str(tn, "selector");
  if (selector == nullptr) selector = _default_criteria;

  const int *v_i = cs_tree_node_get_child_values_int(tn, "layers_number");
  int n_layers = (v_i != nullptr) ? v_i[0] : 2;

  const cs_real_t *v_r = cs_tree_node_get_child_values_real(tn, "thickness");
  double thickness = (v_r != nullptr) ? v_r[0] : 1.0;

  v_r = cs_tree_node_get_child_values_real(tn, "reason");
  double reason = (v_r != nullptr) ? v_r[0] : 1.5;

  cs_lnum_t n_selected_faces = 0;
  cs_lnum_t *selected_faces = nullptr;
  CS_MALLOC(selected_faces, m->n_b_faces, cs_lnum_t);

  cs_selector_get_b_face_list(selector,
                              &n_selected_faces,
                              selected_faces);

  cs_mesh_extrude_constant(m,
                           true,
                           n_layers,
                           thickness,
                           reason,
                           n_selected_faces,
                           selected_faces);

  CS_FREE(selected_faces);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Execute an extrusion or boundary layer insertion operation
 *        with multiple zones.
 *
 * \param[in, out]  m               pointer to mesh structure
 * \param[in]       tn              pointer to operation tree node
 * \param[in]       boundary_layer  true for boundary layer insertion,
 *                                  false for extrusion
 */
/*----------------------------------------------------------------------------*/

static void
_preprocess_op_extrude_zones(cs_mesh_t        *m,
                             cs_tree_node_t  *tn,
                             bool             boundary_layer)
{
  cs_tree_node_t *s = cs_tree_node_get_child(tn, "subset");
  if (s == nullptr)
    s = cs_tree_node_get_child(tn, "extrude_mesh");

  cs_mesh_extrude_face_info_t *efi = cs_mesh_extrude_face_info_create(m);
  cs_lnum_t *selected_faces = nullptr;
  CS_MALLOC(selected_faces, m->n_b_faces, cs_lnum_t);

  if (s != nullptr) {
    for (; s != nullptr; s = cs_tree_node_get_next_of_name(s)) {
      _preprocess_extrude_zone(efi, s, selected_faces);
    }
  }
  else {
    _preprocess_extrude_zone(efi, tn, selected_faces);
  }

  CS_FREE(selected_faces);

  cs_mesh_extrude_vectors_t *e = cs_mesh_extrude_vectors_create(efi);

  cs_mesh_extrude_face_info_destroy(&efi);

  if (boundary_layer)
    cs_mesh_boundary_layer_insert(m, e, 0.2, false, 0, nullptr);
  else
    cs_mesh_extrude(m, e, true);

  cs_mesh_extrude_vectors_destroy(&e);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Execute an extrusion operation on a mesh.
 *
 * \param[in, out]  m   pointer to mesh structure
 * \param[in]       tn  pointer to operation tree node
 */
/*----------------------------------------------------------------------------*/

static void
_preprocess_op_extrude(cs_mesh_t        *m,
                       cs_tree_node_t  *tn)
{
  cs_tree_node_t *s = cs_tree_node_get_child(tn, "subset");
  if (s == nullptr)
    s = cs_tree_node_get_child(tn, "extrude_mesh");

  if (s != nullptr && cs_tree_node_get_next_of_name(s) != nullptr)
    _preprocess_op_extrude_zones(m, tn, false);
  else if (s != nullptr)
    _preprocess_op_extrude_subset(m, s);
  else
    _preprocess_op_extrude_subset(m, tn);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Execute a boundary layer insertion operation on a mesh.
 *
 * \param[in, out]  m   pointer to mesh structure
 * \param[in]       tn  pointer to operation tree node
 */
/*----------------------------------------------------------------------------*/

static void
_preprocess_op_boundary_layer(cs_mesh_t        *m,
                              cs_tree_node_t  *tn)
{
  _preprocess_op_extrude_zones(m, tn, true);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Execute a mesh smoothing operation on a mesh.
 */
/*----------------------------------------------------------------------------*/

static void
_preprocess_op_smoothe(cs_mesh_t        *m,
                       cs_tree_node_t  *tn)
{
  const cs_real_t *v_r = cs_tree_node_get_child_values_real(tn, "smooth_angle");
  double angle = (v_r != nullptr) ? v_r[0] : 25.0;

  int *vtx_is_fixed = nullptr;
  CS_MALLOC(vtx_is_fixed, m->n_vertices, int);

  cs_mesh_smoother_fix_by_feature(m,
                                  angle,
                                  vtx_is_fixed);

  cs_mesh_smoother_unwarp(m, vtx_is_fixed);

  CS_FREE(vtx_is_fixed);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Execute a warped boundary faces subdivision operation on a mesh.
 */
/*----------------------------------------------------------------------------*/

static void
_preprocess_op_subdivide_warped(cs_mesh_t        *m,
                                cs_tree_node_t  *tn)
{
  const cs_real_t *v_r = cs_tree_node_get_child_values_real(tn, "angle");
  double angle = (v_r != nullptr) ? v_r[0] : -1.0;
  if (angle < 0.0) {
    v_r = cs_tree_node_get_child_values_real(tn, "warp_angle_max");
    if (v_r != nullptr)
      angle = v_r[0];
  }
  if (angle < 0.0)
    angle = 0.01;

  double t1 = cs_timer_wtime();
  cs_mesh_warping_cut_faces(m, angle, false);
  double t2 = cs_timer_wtime();

  bft_printf(_("\n Cutting warped boundary faces (%.3g s)\n"), t2 - t1);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Execute a remove cells operation on a mesh.
 */
/*----------------------------------------------------------------------------*/

static void
_preprocess_op_remove_cells(cs_mesh_t        *m,
                            cs_tree_node_t  *tn)
{
  const char *selector = cs_tree_node_get_child_value_str(tn, "selector");
  if (selector != nullptr) {
    const char *group = cs_tree_node_get_child_value_str(tn, "group_name");
    cs_mesh_remove_cells_from_selection_criteria(m, selector, group);
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Execute a cell refinement operation on a mesh.
 */
/*----------------------------------------------------------------------------*/

static void
_preprocess_op_refine(cs_mesh_t        *m,
                      cs_tree_node_t  *tn)
{
  const char *selector = cs_tree_node_get_child_value_str(tn, "selector");
  if (selector != nullptr) {
    cs_lnum_t n_selected_cells = 0;
    cs_lnum_t *selected_cells = nullptr;
    CS_MALLOC(selected_cells, m->n_cells, cs_lnum_t);
    cs_selector_get_cell_list(selector, &n_selected_cells, selected_cells);
    if (n_selected_cells > 0)
      cs_mesh_refine_simple_selected(m, true, n_selected_cells, selected_cells);
    CS_FREE(selected_cells);
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Return true if an operation node is the head of a pipeline.
 *
 * The head operation either has no "source" tag, an empty "source" tag,
 * or source="input".
 *
 * \param[in]  tn  pointer to operation tree node
 *
 * \return true if tn is the pipeline head, false otherwise
 */
/*----------------------------------------------------------------------------*/

static bool
_is_pipeline_head(cs_tree_node_t  *tn)
{
  if (tn == nullptr)
    return false;

  const char *source = cs_tree_node_get_tag(tn, "source");
  if (source == nullptr || source[0] == '\0' || strcmp(source, "input") == 0)
    return true;

  return false;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Follow a pipeline chain starting from a given operation index.
 *
 * \param[in]       n_ops        total number of operations
 * \param[in]       ops          array of operation nodes
 * \param[in, out]  visited      array tracking visited status of operations
 * \param[in, out]  p_count      pointer to number of ordered operations
 * \param[in, out]  ordered_ops  array storing ordered operation pointers
 * \param[in]       start_idx    index of the starting operation in ops
 */
/*----------------------------------------------------------------------------*/

static void
_follow_pipeline_chain(int              n_ops,
                       cs_tree_node_t  *ops[],
                       bool             visited[],
                       int             *p_count,
                       cs_tree_node_t  *ordered_ops[],
                       int              start_idx)
{
  ordered_ops[(*p_count)++] = ops[start_idx];
  visited[start_idx] = true;

  cs_tree_node_t *cur = ops[start_idx];
  while (*p_count < n_ops) {
    const char *cur_name = cs_tree_node_get_tag(cur, "name");
    if (cur_name == nullptr)
      break;

    int next_idx = -1;
    for (int j = 0; j < n_ops; j++) {
      if (!visited[j]) {
        const char *src = cs_tree_node_get_tag(ops[j], "source");
        if (src != nullptr && strcmp(src, cur_name) == 0) {
          next_idx = j;
          break;
        }
      }
    }

    if (next_idx != -1) {
      ordered_ops[(*p_count)++] = ops[next_idx];
      visited[next_idx] = true;
      cur = ops[next_idx];
    }
    else
      break;
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Apply all preprocessing pipeline operations on a mesh.
 *
 * \param[in, out]  m   pointer to mesh
 */
/*----------------------------------------------------------------------------*/

static void
_preprocess_pipeline_apply(cs_mesh_t  *m)
{
  const char path[] = "solution_domain/preprocessing/operation";

  int n_ops = 0;
  for (cs_tree_node_t *tn = cs_tree_get_node(cs_glob_tree, path);
       tn != nullptr;
       tn = cs_tree_node_get_next_of_name(tn))
    n_ops++;

  if (n_ops == 0)
    return;

  cs_tree_node_t **ops = nullptr;
  cs_tree_node_t **ordered_ops = nullptr;
  bool *visited = nullptr;

  CS_MALLOC(ops, n_ops, cs_tree_node_t *);
  CS_MALLOC(ordered_ops, n_ops, cs_tree_node_t *);
  CS_MALLOC(visited, n_ops, bool);

  int i = 0;
  for (cs_tree_node_t *tn = cs_tree_get_node(cs_glob_tree, path);
       tn != nullptr;
       tn = cs_tree_node_get_next_of_name(tn))
    ops[i++] = tn;

  int count = 0;

  /* First pass: follow chains starting from pipeline heads */

  for (int h = 0; h < n_ops; h++) {
    if (!visited[h] && _is_pipeline_head(ops[h]))
      _follow_pipeline_chain(n_ops, ops, visited, &count, ordered_ops, h);
  }

  /* Second pass: handle any remaining unvisited operations */

  for (int r = 0; r < n_ops; r++) {
    if (!visited[r])
      _follow_pipeline_chain(n_ops, ops, visited, &count, ordered_ops, r);
  }

  assert(count == n_ops);

  for (int op_id = 0; op_id < n_ops; op_id++) {
    cs_tree_node_t *tn = ordered_ops[op_id];

    const char *op_type = cs_tree_node_get_tag(tn, "op_type");
    if (op_type == nullptr)
      continue;

    const char *op_name = cs_tree_node_get_tag(tn, "name");
    bft_printf(_("\n"
                 " Applying preprocessing pipeline operation: %s (%s)\n"
                 " =========================================\n"),
               (op_name != nullptr) ? op_name : "",  op_type);

    bool need_halo = (   strcmp(op_type, "face_joining")
                      && strcmp(op_type, "periodicity")
                      && strcmp(op_type, "boundary_insert"));

    if (need_halo)
      _preprocess_mesh_ensure_halo(m, CS_HALO_STANDARD, -1);

    if (!strcmp(op_type, "face_joining"))
      _preprocess_op_face_joining(m, tn);

    else if (!strcmp(op_type, "periodicity"))
      _preprocess_op_periodicity(m, tn);

    else if (!strcmp(op_type, "extrude"))
      _preprocess_op_extrude(m, tn);

    else if (!strcmp(op_type, "smoothe"))
      _preprocess_op_smoothe(m, tn);

    else if (!strcmp(op_type, "subdivide_warped"))
      _preprocess_op_subdivide_warped(m, tn);

    else if (!strcmp(op_type, "boundary_layer"))
      _preprocess_op_boundary_layer(m, tn);

    else if (!strcmp(op_type, "remove_cells"))
      _preprocess_op_remove_cells(m, tn);

    else if (!strcmp(op_type, "refine"))
      _preprocess_op_refine(m, tn);

    else if (!strcmp(op_type, "boundary_insert"))
      _preprocess_op_boundary_insert(m, tn);

    else if (!strcmp(op_type, "user_defined") || !strcmp(op_type, "user"))
      cs_user_mesh_modify(m, (op_name != nullptr) ? op_name : "");

    else {
      bft_printf(_(" Unknown preprocessing operation type \"%s\"; [ignored].\n"),
                 op_type);
    }
  }

  CS_FREE(ops);
  CS_FREE(ordered_ops);
  CS_FREE(visited);

  bft_printf("\n");
}

/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*=============================================================================
 * Public function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Define all mesh preprocessing operations.
 */
/*----------------------------------------------------------------------------*/

void
cs_preprocess_mesh_define(void)
{
  cs_gui_mesh_restart_mode();

  if (   cs_preprocessor_data_get_restart_mode()
      == CS_PREPROCESSOR_DATA_RESTART_ONLY)
    return;

  /* Define meshes to read */

  cs_user_mesh_input();

  /* Check if internally generated cartesian meshes are used. */

  cs_gui_mesh_cartesian_define();
  cs_user_mesh_cartesian_define();

  /* Finalize definitions and compute global values if cartesian mesh
     definitions are present. */

  cs_mesh_cartesian_finalize_definition();

  /* Define joining and periodicity parameters if requested
     Must be done before cs_setup() for the sake of verification */

  cs_gui_mesh_define_joinings();
  cs_user_join();

  cs_gui_mesh_define_periodicities();
  cs_user_periodicity();

  cs_gui_mesh_warping();
  cs_user_mesh_warping();
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Apply all mesh preprocessing operations.
 */
/*----------------------------------------------------------------------------*/

void
cs_preprocess_mesh(cs_halo_type_t   halo_type)
{
  double t_start;
  t_start = cs_timer_wtime();

  int t_stat_id = cs_timer_stats_id_by_name("mesh_processing");

  int t_top_id = cs_timer_stats_switch(t_stat_id);

  bool allow_modify = true;
  if (   cs_preprocessor_data_get_restart_mode()
      == CS_PREPROCESSOR_DATA_RESTART_ONLY)
    allow_modify = false;

  cs_mesh_t *m = cs_glob_mesh;
  cs_mesh_quantities_t *mq = cs_glob_mesh_quantities_g;

  /* Disable all writers until explicitely enabled for this stage */

  cs_post_disable_writer(0);

  /* Set partitioning options */

  {
    bool join = false;
    bool join_periodic = false;

    for (cs_tree_node_t *tn = cs_tree_get_node
           (cs_glob_tree, "solution_domain/preprocessing/operation");
         tn != nullptr;
         tn = cs_tree_node_get_next_of_name(tn)) {
      const char *op_type = cs_tree_node_get_tag(tn, "op_type");
      if (op_type == nullptr)
        continue;
      if (!strcmp(op_type, "face_joining"))
        join = true;
      else if (!strcmp(op_type, "periodicity"))
        join_periodic = true;
    }

    cs_partition_set_preprocess_hints(join, join_periodic);
    cs_gui_partition();
    cs_user_partition();
  }

  /* Read Preprocessor output */

  cs_preprocessor_data_read_mesh(m,
                                 cs_glob_mesh_builder,
                                 false);

  if (cs_ext_neighborhood_get_type() > CS_EXT_NEIGHBORHOOD_NONE)
    halo_type = CS_HALO_EXTENDED;

  if (allow_modify) {

    /* Check if preprocessing pipeline operations are defined */

    cs_tree_node_t *tn_prepro
      = cs_tree_get_node(cs_glob_tree,
                         "solution_domain/preprocessing/operation");

    if (tn_prepro != nullptr)
      _preprocess_pipeline_apply(m);

    cs_user_mesh_boundary(m);  // Legacy call
    cs_internal_coupling_preprocess(m);

    _preprocess_mesh_ensure_halo(m, halo_type, -1);

    cs_porous_model_restart_read_stage_1();

    /* Discard isolated faces if present */

    cs_post_add_free_faces();
    cs_mesh_discard_free_faces(m);

    cs_user_mesh_smoothe(m);  // Legacy call

    /* Final user mesh modification */

    cs_user_mesh_modify(m, ""); // "Generic" call
    cs_user_mesh_modify(m);     // Legacy call

    /* Now that mesh modification is finished, save mesh if modified */

    cs_gui_mesh_save_if_modified(m);
    cs_user_mesh_save(m); /* Disable or force */
  }

  /* Ensure halo is built after preprocessing */
  _preprocess_mesh_ensure_halo(m, halo_type, m->verbosity);

  bool need_partition = cs_partition_get_preprocess();
  if (m->modified & CS_MESH_MODIFIED_BALANCE)
    need_partition = true;

  bool need_save = false;
  if (   (m->modified > 0 && m->save_if_modified > 0)
      || m->save_if_modified > 1)
    need_save = true;

  if (need_partition) {
    cs_mesh_quantities_free_all(mq);

    if (need_save) {
      cs_mesh_save(m, cs_glob_mesh_builder, nullptr, "mesh_output.csm");
      need_save = false;
    }
    else
      cs_mesh_to_builder(m, cs_glob_mesh_builder, true, nullptr);

    cs_partition(m, cs_glob_mesh_builder, CS_PARTITION_MAIN, nullptr);
    cs_mesh_from_builder(m, cs_glob_mesh_builder);
    cs_mesh_init_halo(m, cs_glob_mesh_builder, halo_type, m->verbosity, true);
    cs_mesh_update_auxiliary(m);
  }

  else if (need_save)
    cs_mesh_save(m, nullptr, nullptr, "mesh_output.csm");

  /* Destroy the temporary structure used to build the main mesh */

  cs_mesh_builder_destroy(&cs_glob_mesh_builder);

  /* Destroy cartesian mesh builder if necessary */
  cs_mesh_cartesian_params_destroy();

  /* Renumber mesh based on code options */

  cs_user_numbering();

  cs_renumber_mesh(m, nullptr, nullptr, nullptr, nullptr);

  /* Initialize group classes */

  cs_mesh_init_group_classes(m);

  /* Print info on mesh */

  cs_mesh_print_info(m, _("Mesh"));
  cs_mesh_print_distribution_info(m);

  /* Compute geometric quantities related to the mesh */

  bft_printf_flush();

  double t1 = cs_timer_wtime();

  /* If fluid_solid mode is activated: disable solid cells for the dynamics */
  cs_velocity_pressure_model_t *vp_model = cs_get_glob_velocity_pressure_model();
  if (vp_model->fluid_solid)
    mq->has_disable_flag = 1;

  cs_mesh_quantities_compute(m, mq);

  cs_mesh_bad_cells_detect(m, mq);
  cs_user_mesh_bad_cells_tag(m, mq);
  double t2 = cs_timer_wtime();

  bft_printf(_("\n Computing geometric quantities (%.3g s)\n"), t2-t1);

  /* Initialize selectors */

  cs_mesh_init_selectors();

  /* Partial modification, allowing some local operations such as renumbering,
     no repartitioning */

  cs_user_mesh_modify_partial(m, mq);

  /* Initialize locations for the mesh */

  cs_mesh_location_build(m, -1);
  cs_volume_zone_build_all(true);
  cs_volume_zone_print_info();
  cs_boundary_zone_build_all(true);
  cs_boundary_zone_print_info();

  cs_ext_neighborhood_reduce(m, mq);

  /* Second pass to define internal coupling locators */
  cs_internal_coupling_map(m);

  /* If fluid_solid mode is activated, disable solid cells for the dynamics */
  cs_porous_model_init_disable_flag();
  if (vp_model->fluid_solid) {
    assert(mq->has_disable_flag == 1);
    cs_volume_zone_tag_cell_type(CS_VOLUME_ZONE_SOLID, 1, mq->c_disable_flag);
  }

  /* For debugging purposes */

#if 0 && defined(DEBUG) && !defined(NDEBUG)
  cs_mesh_dump(m);
  cs_mesh_quantities_dump(m, mq);
#endif

  _preprocess_log_performance(cs_timer_wtime() - t_start);

  /* Re-enable writers disabled when entering this stage */

  cs_post_enable_writer(0);

  cs_timer_stats_switch(t_top_id);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Apply numbering changes to ignore selected boundary faces.
 *
 * \param[in, out]  m         pointer to mesh structure
 * \param[in, out]  mq        pointer to mesh quantities structure
 * \param[in]       n_faces   number of selected faces
 * \param[in]       face_ids  ids of selected faces
 */
/*----------------------------------------------------------------------------*/

void
cs_preprocess_mesh_selected_b_faces_ignore(cs_mesh_t             *m,
                                           cs_mesh_quantities_t  *mq,
                                           cs_lnum_t              n_faces,
                                           const cs_lnum_t        face_ids[])
{
  double  t1, t2;

  int t_stat_id = cs_timer_stats_id_by_name("mesh_processing");

  int t_top_id = cs_timer_stats_switch(t_stat_id);

  cs_mesh_update_auxiliary(m);

  /* Renumber mesh based on code options */

  cs_renumber_b_faces_select_ignore(m,
                                    n_faces,
                                    face_ids);

  /* Rebuild some structures */

  cs_mesh_update_b_cells(m);
  cs_mesh_init_group_classes(m);

  /* Print info on mesh */

  cs_mesh_print_info(m, _("Mesh"));

  /* Second pass to define internal coupling locators */

  cs_internal_coupling_map(m);

  /* Compute geometric quantities related to the mesh */

  bft_printf_flush();

  t1 = cs_timer_wtime();

  cs_mesh_quantities_compute(m, mq);

  t2 = cs_timer_wtime();

  bft_printf(_("\n Computing geometric quantities (%.3g s)\n"), t2-t1);

  /* Initialize selectors and locations for the mesh */

  cs_mesh_update_selectors(cs_glob_mesh);

  /* For debugging purposes */

#if 0 && defined(DEBUG) && !defined(NDEBUG)
  cs_mesh_dump(cs_glob_mesh);
  cs_mesh_quantities_dump(cs_glob_mesh, mq);
#endif

  cs_timer_stats_switch(t_top_id);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Map some mesh arrays for use on device.
 *
 * More elements may be mapped depending on which arrays are used in
 * accelerated algorithms.
 */
/*----------------------------------------------------------------------------*/

void
cs_preprocess_mesh_update_device()
{
  cs_alloc_mode_t  alloc_mode = cs_alloc_mode_read_mostly;

  cs_mesh_t *m = cs_glob_mesh;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_b_cells = m->n_b_cells;
  const cs_lnum_t n_i_faces = m->n_i_faces;
  const cs_lnum_t n_b_faces = cs_mesh_n_b_faces_true(m);
  const cs_lnum_t n_vertices = m->n_vertices;

  /* Mesh structures
     --------------- */

  {
    CS_REALLOC_HD(m->vtx_coord, 3 * n_vertices, cs_real_t, alloc_mode);
    cs_mem_advise_set_read_mostly(m->vtx_coord);

    CS_REALLOC_HD(m->i_face_cells, n_i_faces, cs_lnum_2_t, alloc_mode);
    cs_mem_advise_set_read_mostly(m->i_face_cells);

    CS_REALLOC_HD(m->b_face_cells, n_b_faces, cs_lnum_t, alloc_mode);
    cs_mem_advise_set_read_mostly(m->b_face_cells);

    if (m->b_cells != nullptr) {
      CS_REALLOC_HD(m->b_cells, n_b_cells, cs_lnum_t, alloc_mode);
      cs_mem_advise_set_read_mostly(m->b_cells);
    }

    if (m->i_face_vtx_idx != nullptr) {
      CS_REALLOC_HD(m->i_face_vtx_idx, n_i_faces + 1, cs_lnum_t, alloc_mode);
      cs_mem_advise_set_read_mostly(m->i_face_vtx_idx);
    }

    if (m->i_face_vtx_lst != nullptr) {
      CS_REALLOC_HD(m->i_face_vtx_lst,
                    m->i_face_vtx_connect_size,
                    cs_lnum_t,
                    alloc_mode);
      cs_mem_advise_set_read_mostly(m->i_face_vtx_lst);
    }

    if (m->b_face_vtx_idx != nullptr) {
      CS_REALLOC_HD(m->b_face_vtx_idx, n_b_faces + 1, cs_lnum_t, alloc_mode);
      cs_mem_advise_set_read_mostly(m->b_face_vtx_idx);
    }

    if (m->b_face_vtx_lst != nullptr) {
      CS_REALLOC_HD(m->b_face_vtx_lst,
                    m->b_face_vtx_connect_size,
                    cs_lnum_t,
                    alloc_mode);
      cs_mem_advise_set_read_mostly(m->b_face_vtx_lst);
    }
  }

  if (m->cell_cells_idx != nullptr) {
    CS_REALLOC_HD(m->cell_cells_idx, n_cells+1, cs_lnum_t, alloc_mode);
    cs_mem_advise_set_read_mostly(m->cell_cells_idx);
    CS_REALLOC_HD(m->cell_cells_lst, m->cell_cells_idx[n_cells], cs_lnum_t,
                  alloc_mode);
    cs_mem_advise_set_read_mostly(m->cell_cells_lst);
  }

  /* Additional adjacencies
     ---------------------- */

  cs_mesh_adjacencies_update_device(alloc_mode);
}

/*----------------------------------------------------------------------------*/
