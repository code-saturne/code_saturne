/*============================================================================
 * code_aster coupling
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

/*----------------------------------------------------------------------------
 * Standard library headers
 *----------------------------------------------------------------------------*/

#include <assert.h>
#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(HAVE_MPI)
#include <mpi.h>
#endif

/*----------------------------------------------------------------------------
 * PLE library headers
 *----------------------------------------------------------------------------*/

#include <ple_coupling.h>
#include <ple_defs.h>

/*----------------------------------------------------------------------------
 * Local headers
 *----------------------------------------------------------------------------*/

#include "bft/bft_error.h"
#include "bft/bft_printf.h"

#include "fvm/fvm_io_num.h"
#include "fvm/fvm_nodal.h"
#include "fvm/fvm_nodal_extract.h"

#include "alge/cs_blas.h"
#include "alge/cs_face_to_vertex.h"
#include "base/cs_all_to_all.h"
#include "base/cs_array.h"
#include "base/cs_coupling.h"
#include "base/cs_dispatch.h"
#include "base/cs_interface.h"
#include "base/cs_log.h"
#include "base/cs_math.h"
#include "base/cs_mem.h"
#include "base/cs_parall.h"
#include "base/cs_paramedmem_coupling_utils.h"
#include "base/cs_part_to_block.h"
#include "base/cs_post.h"
#include "mesh/cs_mesh.h"
#include "mesh/cs_mesh_connect.h"
#include "mesh/cs_mesh_quantities.h"

/*----------------------------------------------------------------------------
 *  Header for the current file
 *----------------------------------------------------------------------------*/

#include "base/cs_aster_coupling.h"

/*----------------------------------------------------------------------------*/

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*=============================================================================
 * Global constexpr
 *============================================================================*/

constexpr int DEBUG_LEVEL_CPL = 0;

// Projection with InterpKernelDEC is bugged if surface is not plane
// For the moment use nodal projection (but loose conservativity)
constexpr bool USE_CFEMDEC_BSTRESS = true;

/*=============================================================================
 * Local Structure Definitions
 *============================================================================*/

#if !defined(HAVE_MPI)

/* Fake structure for compilation without MPI (unusable in current form) */

typedef struct {
  int         root_rank; /* Application root rank in MPI_COMM_WORLD */
  const char *app_type;  /* Application type name (may be empty) */
  const char *app_name;  /* Application instance name (may be empty) */

} ple_coupling_mpi_set_info_t;

#endif

/* Main code_aster coupling structure */

struct _cs_aster_coupling_t {
  ple_coupling_mpi_set_info_t aci; /* code_aster coupling info */

  cs_lnum_t n_faces;    /* Local number of coupled faces */
  cs_lnum_t n_vertices; /* Local number of coupled vertices */

  cs_gnum_t n_g_faces;    /* Global number of coupled faces */
  cs_gnum_t n_g_vertices; /* Global number of coupld vertices */

  cs::paramedmem_coupling_t *mc_faces;
  cs::paramedmem_coupling_t *mc_vertices;

  int verbosity;     /* verbosity level */
  int visualization; /* visualization level */

  fvm_nodal_t *post_mesh;    /* Optional mesh for post-processing output */
  int          post_mesh_id; /* 0 if post-processing is not active,
                                or post-processing mesh_id (< 0) */

  int iteration; /* 0 for initialization, < 0 for disconnect,
                    iteration from (re)start otherwise */

  int nbssit; /* number of sub-iterations */

  cs_real_t dtref;  /* reference time step */
  cs_real_t epsilo; /* scheme convergence threshold */

  int icv1; /* Convergence indicator */
  int icv2; /* Convergence indicator (final) */

  cs_real_t rcv1; /* Value of the residual */
  cs_real_t rcv2; /* Value of the residual */

  cs_real_t lref; /* Characteristic macroscopic domain length */

  int s_it_id; /* Sub-iteration id */

  /* Multi-step coupling parameters */
  int coupling_frequency; /* Number of fluid time steps per mechanical step
                             (1 for standard coupling) */
  int fluid_step_count;   /* Number of fluid time steps since the last
                             mechanical synchronization */
  bool sync_step;         /* True if the current fluid time step requires
                             a mechanical resolution */
  bool enable_multi_step;

  cs_real_t *xast_curr[2]; /* Mesh displacement at iteration k+1, k, k-1*/
  cs_real_t *xsat_pred[2]; /* Predicted mesh at iteration k+1, k, k-1*/
  cs_real_t *vast_curr;    /* Mesh velocity last received (current iteration) */
  cs_real_t *vast_prev;    /* Mesh velocity at previous time step n-1 */
  cs_real_t *vast_pprev;   /* Mesh velocity at previous time step n-2 */

  cs_real_t *bstress_curr; /* Boundary stress at current sub-iteration */
  cs_real_t *bstress_prev; /* Boundary stress at previous time step */
  cs_real_t
    *bstress_pred; /* Predicted boundary stress at current sub-iteration */

  cs_prediction_t disp_pred_algo; /*!< predicted displacement method */
  cs_real_t disp_pred_alpha; /*!< coefficient for the predicted displacement */
  cs_real_t disp_pred_beta;  /*!< coefficient for the predicted displacement */

  cs_acceleration_t disp_acce_algo; /*!< acceleration displacement method */
  cs_real_t disp_rela_coeff; /*!< coefficient for the relaxation displacement */

  cs_real_t *tmp[3]; /* Temporary array */

  // For conversion in case of interpolation FACE->VTX
  cs_face_to_vertex_t<3> *projection;

  cs_real_t *bstress_vtx; /* Boundary stress at coupling verticies */

  /* Public method */

  bool
  is_synchronization_step() const
  {
    return sync_step;
  }

  /*----------------------------------------------------------------------------*/
  /*!
   * \brief  Return current verbosity level.
   *
   */
  /*----------------------------------------------------------------------------*/

  int
  get_current_verbosity() const
  {
    return (cs_log_default_is_active()) ? verbosity : 0;
  }

  /*----------------------------------------------------------------------------*/
  /*!
   * \brief Allocate and initialize dynamic vectors
   */
  /*----------------------------------------------------------------------------*/

  void
  allocate_arrays()
  {
    // allocate minimum 1 to avoid assert in debug with medcoupling
    const cs_lnum_t nv = cs::max(1, n_vertices);
    const cs_lnum_t nf = cs::max(1, n_faces);

    for (int i = 0; i < 2; i++) {
      CS_MALLOC(xast_curr[i], 3 * nv, cs_real_t);
      CS_MALLOC(xsat_pred[i], 3 * nv, cs_real_t);
    }

    CS_MALLOC(vast_curr, 3 * nv, cs_real_t);
    CS_MALLOC(vast_prev, 3 * nv, cs_real_t);
    CS_MALLOC(vast_pprev, 3 * nv, cs_real_t);

    cs_arrays_set_value<cs_real_t, 1>(3 * nv,
                                      0.,
                                      xast_curr[0],
                                      xast_curr[1],
                                      xsat_pred[0],
                                      xsat_pred[1],
                                      vast_curr,
                                      vast_prev,
                                      vast_pprev);

    CS_MALLOC(bstress_curr, 3 * nf, cs_real_t);
    CS_MALLOC(bstress_prev, 3 * nf, cs_real_t);
    CS_MALLOC(bstress_pred, 3 * nf, cs_real_t);

    cs_arrays_set_value<cs_real_t, 1>(3 * nf,
                                      0.,
                                      bstress_curr,
                                      bstress_prev,
                                      bstress_pred);

    for (int i = 0; i < 3; i++) {
      CS_MALLOC(tmp[i], 3 * cs::max(nv, nf), cs_real_t);
    }

    if (USE_CFEMDEC_BSTRESS) {
      CS_MALLOC(bstress_vtx, 3 * nv, cs_real_t);
    }
  }

  /*----------------------------------------------------------------------------*/
  /*!
   * \brief Finalize coupling with code_aster.
   */
  /*----------------------------------------------------------------------------*/

  void
  free()
  {
    for (int i = 0; i < 2; i++) {
      CS_FREE(xast_curr[i]);
      CS_FREE(xsat_pred[i]);
    }

    CS_FREE(vast_curr);
    CS_FREE(vast_prev);
    CS_FREE(vast_pprev);

    CS_FREE(bstress_curr);
    CS_FREE(bstress_prev);
    CS_FREE(bstress_pred);

    for (int i = 0; i < 3; i++) {
      CS_FREE(tmp[i]);
    }

    CS_FREE(bstress_vtx);

    if (post_mesh != nullptr)
      post_mesh = fvm_nodal_destroy(post_mesh);

    cs_paramedmem_coupling_destroy(mc_vertices);
    cs_paramedmem_coupling_destroy(mc_faces);

    mc_vertices = nullptr;
    mc_faces    = nullptr;

    projection->free();
    CS_FREE(projection);
  }

  /*----------------------------------------------------------------------------*/
  /*!
   * \brief Set coefficient for prediction
   */
  /*----------------------------------------------------------------------------*/

  void
  set_prediction(cs_prediction_t method, cs_real_t alpha, cs_real_t beta)
  {
    disp_pred_algo  = method;
    disp_pred_alpha = alpha;
    disp_pred_beta  = beta;
  }

  /*----------------------------------------------------------------------------*/
  /*!
   * \brief Set coefficient for prediction
   */
  /*----------------------------------------------------------------------------*/

  void
  set_acceleration(cs_acceleration_t method, cs_real_t coeff)
  {
    disp_acce_algo  = method;
    disp_rela_coeff = coeff;
  }

  /*----------------------------------------------------------------------------
   * Check code_aster version compatibility with coupling features.
   *----------------------------------------------------------------------------*/

  void
  check_compatibility()
  {
    const char *version = getenv("CS_ASTER_VERSION");

    /* Coupling requires code_aster >= 18.1.15 */
    if (!this->cs_aster_version_at_least(18, 1, 15)) {
      bft_error(__FILE__,
                __LINE__,
                0,
                "Coupling with code_aster is not implemented "
                "in version %s.\n"
                "Minimum required version: 18.1.15.",
                version);
    }

    /* Multi-step coupling requires code_aster >= 18.2.2 */
    if (this->cs_aster_version_at_least(18, 2, 2)) {
      enable_multi_step = true;
    }
    else {
      if (coupling_frequency > 1) {
        bft_error(__FILE__,
                  __LINE__,
                  0,
                  "Multi-step coupling is not available "
                  "in code_aster version %s.\n"
                  "Minimum required version: 18.2.2.",
                  version);
      }
    }
  }

  /*----------------------------------------------------------------------------
   * Check code_aster version compatibility with coupling features.
   *----------------------------------------------------------------------------*/

  bool
  cs_aster_version_at_least(int required_major,
                            int required_minor,
                            int required_patch) const
  {
    const char *version = getenv("CS_ASTER_VERSION");

    int major = 0;
    int minor = 0;
    int patch = 0;

    /* Read code_aster version */
    if (version != nullptr) {
      int n = sscanf(version, "%d.%d.%d", &major, &minor, &patch);

      if (n != 3)
        major = 0;
    }

    /* Check that the version could be retrieved */
    if (major < 1) {
      bft_error(__FILE__,
                __LINE__,
                0,
                "Unable to retrieve code_aster version. "
                "Check CS_ASTER_VERSION in run_solver or version_tag in "
                "share/aster/config.yaml.");
    }

    if (major != required_major)
      return major > required_major;

    if (minor != required_minor)
      return minor > required_minor;

    return patch >= required_patch;
  }
};

/*============================================================================
 * Static global variables
 *============================================================================*/

static const char _name_b_s[] = "boundary_stress";
static const char _name_m_d[] = "mesh_displacement";
static const char _name_m_v[] = "mesh_velocity";

// Update coupling version each time MPI communications
// are modified with code_aster. This is for backward compatibility
static const char _coupling_version[] = "1.0.0";

static int _verbosity     = 1;
static int _visualization = 1;
static int _coupling_frequency = 1;

/*============================================================================
 * Global variables
 *============================================================================*/

cs_aster_coupling_t *cs_glob_ast_coupling = nullptr;

/*============================================================================
 * Private function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------
 * Read values, blocking until they are available.
 *
 * parameters:
 *   rank_id    <-- communicating MPI rank id
 *   iteration  <-> iteration number of read
 *   var_name   <-- name of the variable to read
 *   val        --> values read
 *
 * returns:
 *   0 in case of success, error code otherwise
 *----------------------------------------------------------------------------*/

template <typename T>
int
_cs_ast_sync_recv_value(int         rank_id,
                        int         iteration,
                        const char *var_name,
                        T          &val)
{
  int success = -1;

#if defined(HAVE_MPI)
  if (rank_id > -1) {
    /* Set datatype for global communication */
    cs_datatype_t datatype = cs_datatype_from_type<T>();

    MPI_Status status;
    MPI_Recv(&val,
             1,
             cs_datatype_to_mpi[datatype],
             rank_id,
             iteration,
             MPI_COMM_WORLD,
             &status);
    success = 0;
  }
#else
  bft_error(__FILE__,
            __LINE__,
            0,
            _("Error: %s cannot be called without MPI support."),
            __func__);
#endif

  if (_verbosity > 1) {
    bft_printf(
      "[ok] receving value %s from code_aster at iteration %d: %14.7e.\n",
      var_name,
      iteration,
      double(val));
  }
  return success;
}

/*----------------------------------------------------------------------------
 * Write double-precision float values.
 *
 * parameters:
 *   rank_id    <-- communicating MPI rank id
 *   iteration  <-- iteration number
 *   var_name   <-- name of the variable to read
 *   val        <-- values written
 *
 * returns:
 *   0 in case of success, error code otherwise
 *----------------------------------------------------------------------------*/

template <typename T>
int
_cs_ast_sync_send_value(int         rank_id,
                        int         iteration,
                        const char *var_name,
                        const T     val)
{
  int success = -1;

#if defined(HAVE_MPI)
  if (rank_id > -1) {
    /* Set datatype for global communication */
    cs_datatype_t datatype = cs_datatype_from_type<T>();
    MPI_Send(&val,
             1,
             cs_datatype_to_mpi[datatype],
             rank_id,
             iteration,
             MPI_COMM_WORLD);
    success = 0;
  }
#else
  bft_error(__FILE__,
            __LINE__,
            0,
            _("Error: %s cannot be called without MPI support."),
            __func__);
#endif

  if (_verbosity > 1) {
    bft_printf("[ok] sending value %s to code_aster at iteration %d: %14.7e.\n",
               var_name,
               iteration,
               double(val));
  }

  return success;
}

/*----------------------------------------------------------------------------
 * Write string values.
 *
 * parameters:
 *   rank_id    <-- communicating MPI rank id
 *   iteration  <-- iteration number
 *   var_name   <-- name of the variable to read
 *   val        <-- values written
 *
 * returns:
 *   0 in case of success, error code otherwise
 *----------------------------------------------------------------------------*/

int
_cs_ast_sync_send_value(int         rank_id,
                        int         iteration,
                        const char *var_name,
                        const char *val)
{
  int success = -1;

#if defined(HAVE_MPI)
  if (rank_id > -1) {
    /* Set datatype for global communication */
    MPI_Send(val,
             static_cast<int>(strlen(val) + 1),
             MPI_CHAR,
             rank_id,
             iteration,
             MPI_COMM_WORLD);
    success = 0;
  }
#else
  bft_error(__FILE__,
            __LINE__,
            0,
            _("Error: %s cannot be called without MPI support."),
            __func__);
#endif

  if (_verbosity > 1) {
    bft_printf("[ok] sending value %s to code_aster at iteration %d: %s.\n",
               var_name,
               iteration,
               val);
  }

  return success;
}

/*----------------------------------------------------------------------------
 * Scatter values of type cs_real_3_t (tuples) based on indirection list
 *
 * parameters:
 *   n_elts   <-- number of elements
 *   elt_ids  <-- element ids, or nullptr
 *   v_in     <-- input values, on elt_ids location
 *   v_out    <-> output values, on parent location
 *----------------------------------------------------------------------------*/

static void
_scatter_values_r3(cs_lnum_t         n_elts,
                   const cs_lnum_t   elt_ids[],
                   const cs_real_3_t v_in[],
                   cs_real_3_t       v_out[])
{
  if (n_elts < 1) {
    return;
  }

  assert(v_in != nullptr && v_out != nullptr);
  cs_dispatch_context ctx;

  if (elt_ids != nullptr) {
    ctx.parallel_for(n_elts, [=] CS_F_HOST_DEVICE(cs_lnum_t i) {
      cs_lnum_t j = elt_ids[i];

      v_out[j][0] = v_in[i][0];
      v_out[j][1] = v_in[i][1];
      v_out[j][2] = v_in[i][2];
    });
  }
  else {
    ctx.parallel_for(n_elts, [=] CS_F_HOST_DEVICE(cs_lnum_t i) {
      v_out[i][0] = v_in[i][0];
      v_out[i][1] = v_in[i][1];
      v_out[i][2] = v_in[i][2];
    });
  }

  ctx.wait();
}

/*----------------------------------------------------------------------------
 * Predict displacement or bstress based on values of the current and
 * previous time step(s)
 *
 * valpre = c1 * val1 + c2 * val2 + c3 * val3
 *----------------------------------------------------------------------------*/

static void
_pred(cs_real_t       *valpre,
      const cs_real_t *val1,
      const cs_real_t *val2,
      const cs_real_t *val3,
      const cs_real_t  c1,
      const cs_real_t  c2,
      const cs_real_t  c3,
      const cs_lnum_t  n)
{
  if (n < 1)
    return;

  assert(val1 != nullptr);
  assert(val2 != nullptr);
  assert(valpre != nullptr);

  /* Update prediction array */
  const cs_lnum_t size = 3 * n;
  cs_dispatch_context ctx;

  if (val3 != nullptr) {
    ctx.parallel_for(size, [=] CS_F_HOST_DEVICE(cs_lnum_t i) {
      valpre[i] = c1 * val1[i] + c2 * val2[i] + c3 * val3[i];
    });
  }
  else {
    ctx.parallel_for(size, [=] CS_F_HOST_DEVICE(cs_lnum_t i) {
      valpre[i] = c1 * val1[i] + c2 * val2[i];
    });
  }

  ctx.wait();
}

/*----------------------------------------------------------------------------
 * Compute the L2 norm of the difference between vectors vect1 and vect2
 *
 * dinorm = sqrt(sum on nbpts i
 *                 (sum on component j
 *                    ((vect1[i,j]-vect2[i,j])^2)))/nbpts
 *----------------------------------------------------------------------------*/

static cs_real_t
_dinorm(const cs_real_t *vect1, const cs_real_t *vect2, cs_lnum_t nbpts)
{
  assert(vect1 != nullptr);
  assert(vect2 != nullptr);

  cs_aster_coupling_t *cpl = cs_glob_ast_coupling;

  /* Compute the norm of the difference */
  cs_array_difference(3 * nbpts, vect1, vect2, cpl->tmp[0]);
  cs_real_t norm = cs_dot_xx(3 * nbpts, cpl->tmp[0]);

  /* Note that for vertices, vertices at shared parallel boundaries
     will appear multiple tiles, so have a higher "weight" than
     others, but the effect on the global norm should be minor,
     so we avoid a more complex test here */

  cs_real_t rescale = (cs_real_t)nbpts;

#if defined(HAVE_MPI)
  const auto &mpi_w = cs::execution::default_mpi();

  if (mpi_w.n_ranks() > 1) {
    cs_real_t val[2] = { norm, rescale };
    cs::parall::sum(mpi_w, val);

    norm = val[0], rescale = val[1];
  }
#endif

  // rescale < 1 if no vertices
  if (rescale <= 0.5) {
    return 0.0;
  }

  return sqrt(norm / rescale);
}

/*----------------------------------------------------------------------------
 * Compute coefficient for aitken acceleration
 *----------------------------------------------------------------------------*/

static cs_real_t
_aitken(const cs_real_t *d_curr,
        const cs_real_t *d_prev,
        const cs_real_t *dp_curr,
        const cs_real_t *dp_prev,
        cs_real_t        omega_prev)
{
  cs_aster_coupling_t *cpl = cs_glob_ast_coupling;

  const cs_lnum_t size = 3 * cpl->n_vertices;

  cs_real_t *r_curr  = cpl->tmp[0];
  cs_real_t *r_prev  = cpl->tmp[1];
  cs_real_t *delta_r = cpl->tmp[2];

  /*
   * Current and previous fixed-point residuals:
   *
   * r_k = d_k - dp_{k-1}
   * r_{k-1} = d_{k-1} - dp_{k-2}
   *
   * The exact indices must match the array history used
   * by the calling routine.
   */

  cs_array_difference(size, d_curr, dp_curr, r_curr);

  cs_array_difference(size, d_prev, dp_prev, r_prev);

  cs_array_difference(size, r_curr, r_prev, delta_r);

  cs_real_t denominator, numerator;
  cs_gdot_xx_xy(size, delta_r, r_prev, &denominator, &numerator);

  const cs_real_t tolerance = 100.0 * cs_math_epzero;

  if (denominator <= tolerance)
    return omega_prev;

  cs_real_t omega = -omega_prev * numerator / denominator;

  return cs::max(0.0, cs::min(1.0, omega));
}

/*----------------------------------------------------------------------------
 * Post process variables associated with code_aster couplings
 *
 * parameters:
 *   coupling        <--  Void pointer to code_aster coupling structure
 *   ts              <--  time step status structure, or nullptr
 *----------------------------------------------------------------------------*/

static void
_cs_aster_coupling_post_function(void *coupling, const cs_time_step_t *ts)
{
  auto cpl = static_cast<const cs_aster_coupling_t *>(coupling);

  if (cpl->post_mesh == nullptr)
    return;

  /* Note: since numbering in fvm_nodal_t structures (ordered by
     element type) may not align with the selection order, we need to project
     values on parent faces first */

  const cs_lnum_t *face_ids = cpl->mc_vertices->get_elt_list();
  const cs_lnum_t *vtx_ids  = cpl->mc_vertices->get_vertex_list();

  cs_real_t       *values;
  const cs_mesh_t *m      = cs_glob_mesh;
  cs_lnum_t        n_vals = cs::max(m->n_b_faces, m->n_vertices) * 3;
  CS_MALLOC(values, n_vals, cs_real_t);
  cs_arrays_set_value<cs_real_t, 1>(n_vals, 0., values);

  _scatter_values_r3(cpl->n_vertices,
                     vtx_ids,
                     (const cs_real_3_t *)cpl->xast_curr[0],
                     (cs_real_3_t *)values);

  cs_post_write_vertex_var(cpl->post_mesh_id,
                           CS_POST_WRITER_ALL_ASSOCIATED,
                           "FSI mesh displacement",
                           3,
                           true, /* interlaced */
                           true, /* use parent */
                           CS_POST_TYPE_cs_real_t,
                           values,
                           ts);

  _scatter_values_r3(cpl->n_vertices,
                     vtx_ids,
                     (const cs_real_3_t *)cpl->vast_curr,
                     (cs_real_3_t *)values);

  cs_post_write_vertex_var(cpl->post_mesh_id,
                           CS_POST_WRITER_ALL_ASSOCIATED,
                           "FSI mesh velocity",
                           3,
                           true, /* interlaced */
                           true, /* on parent */
                           CS_POST_TYPE_cs_real_t,
                           values,
                           ts);

  _scatter_values_r3(cpl->n_faces,
                     face_ids,
                     (const cs_real_3_t *)cpl->bstress_curr,
                     (cs_real_3_t *)values);

  cs_post_write_var(cpl->post_mesh_id,
                    CS_POST_WRITER_ALL_ASSOCIATED,
                    "Stress",
                    3,
                    true, /* interlaced */
                    true, /* on parent */
                    CS_POST_TYPE_cs_real_t,
                    nullptr, /* cell values */
                    nullptr, /* interior face values */
                    values,
                    ts);

  CS_FREE(values);
}

/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*============================================================================
 * Public function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Query number of couplings with code_aster.
 *
 * Currently, a single coupling with code_aster is possible.
 */
/*----------------------------------------------------------------------------*/

int
cs_aster_coupling_n_couplings(void)
{
  int retval = 0;

  if (cs_glob_ast_coupling != nullptr)
    retval = 1;

  return retval;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Initial exchange with code_aster.
 *
 * \param[in]  nalimx  maximum number of iterations the structure displacement
 * \param[in]  epalim  relative precision of the structure displacement
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_initialize(int nalimx, cs_real_t epalim)
{
  if (DEBUG_LEVEL_CPL > 0) {
    bft_printf(_("cs_aster_coupling_initialize function\n"));
    bft_printf_flush();
  }

  const cs_time_step_t *ts = cs_glob_time_step;

  cs_real_t ttmax  = ts->t_max;
  cs_real_t ttinit = ts->t_prev;
  int       idtvar = cs_glob_time_step_options->idtvar;

  if (ttmax < ttinit) {
    ttmax = ttinit + ts->nt_max * ts->dt_ref;
  }

  /* Allocate global coupling structure */

  cs_aster_coupling_t *cpl;

  CS_MALLOC(cpl, 1, cs_aster_coupling_t);

  memset(&(cpl->aci), 0, sizeof(ple_coupling_mpi_set_info_t));
  cpl->aci.root_rank = -1;

  cpl->n_faces    = 0;
  cpl->n_vertices = 0;

  cpl->n_g_faces    = 0;
  cpl->n_g_vertices = 0;

#if defined(HAVE_PARAMEDMEM)

  cpl->mc_faces    = nullptr;
  cpl->mc_vertices = nullptr;

#endif

  cpl->verbosity     = _verbosity;
  cpl->visualization = _visualization;

  cpl->post_mesh = nullptr;

  cpl->iteration = 0; /* < 0 for disconnect */

  cpl->nbssit = nalimx; /* maximum number of sub-iterations */

  cpl->dtref  = ts->dt_ref; /* reference time step */
  cpl->epsilo = epalim;     /* scheme convergence threshold */

  // Displacement acceleration
  cpl->disp_acce_algo  = cs_acceleration_t::None;
  cpl->disp_rela_coeff = 1.0;

  // Displacement prediction
  cpl->disp_pred_algo  = cs_prediction_t::None;
  cpl->disp_pred_alpha = 0.0;
  cpl->disp_pred_beta  = 0.0;

  cpl->icv1 = 0;
  cpl->icv2 = 0;
  cpl->rcv1 = 0.0;
  cpl->rcv2 = 0.0;
  cpl->lref = 0.;

  cpl->s_it_id = 0; /* Sub-iteration id */

  cpl->coupling_frequency = _coupling_frequency;
  cpl->fluid_step_count   = -1;
  cpl->sync_step          = (cpl->coupling_frequency == 1);
  cpl->enable_multi_step  = false;

  for (int i = 0; i < 2; i++) {
    cpl->xast_curr[i] = nullptr;
    cpl->xsat_pred[i] = nullptr;
  }

  cpl->vast_curr  = nullptr;
  cpl->vast_prev  = nullptr;
  cpl->vast_pprev = nullptr;

  cpl->bstress_curr = nullptr;
  cpl->bstress_prev = nullptr;
  cpl->bstress_pred = nullptr;

  for (int i = 0; i < 3; i++) {
    cpl->tmp[i] = nullptr;
  }

  cpl->bstress_vtx    = nullptr;

  CS_MALLOC(cpl->projection, 1, cs_face_to_vertex_t<3>);

  cs_glob_ast_coupling = cpl;

  /* Find root rank of coupling */

#if defined(PLE_HAVE_MPI)
  const ple_coupling_mpi_set_t *mpi_apps = cs_coupling_get_mpi_apps();

  if (mpi_apps != nullptr) {
    int n_apps     = ple_coupling_mpi_set_n_apps(mpi_apps);
    int n_ast_apps = 0;

    /* First pass to count available code_aster couplings */

    for (int i = 0; i < n_apps; i++) {
      const ple_coupling_mpi_set_info_t ai =
        ple_coupling_mpi_set_get_info(mpi_apps, i);

      if (strncmp(ai.app_type, "code_aster", 10) == 0)
        n_ast_apps += 1;
    }

    /* In single-coupling mode, no identification necessary */

    if (n_ast_apps == 1) {
      for (int i = 0; i < n_apps; i++) {
        const ple_coupling_mpi_set_info_t ai =
          ple_coupling_mpi_set_get_info(mpi_apps, i);

        if (strncmp(ai.app_type, "code_aster", 10) == 0)
          cpl->aci = ai;
      }
    }
    else if (n_ast_apps == 0) {
      bft_printf("\n"
                 "Warning: no matching code_aster instance detected.\n"
                 "         dry run in coupling simulation mode.\n");
      bft_printf_flush();
    }
    else
      bft_error(__FILE__,
                __LINE__,
                0,
                "Detected %d code_aster instances; can handle exactly 1.",
                n_ast_apps);
  }
  else {
    bft_error(__FILE__, __LINE__, 0, "No PLE application detected.");
  }

#else

  bft_error(__FILE__,
            __LINE__,
            0,
            "code_aster coupling requires PLE with MPI support.");

#endif

  // Check compatibility
  cpl->check_compatibility();

  /* Coupling (communication) initialization */

  if (cs_glob_rank_id <= 0) {
    int verbosity = cpl->get_current_verbosity();

    if (verbosity > 0) {
      bft_printf("Send calculation parameters to code_aster\n");
    }

    /* Send data */

    _cs_ast_sync_send_value(cpl->aci.root_rank,
                            0,
                            "ALGOP",
                            int(USE_CFEMDEC_BSTRESS));
    if (cpl->cs_aster_version_at_least(18, 2, 2)) {
      _cs_ast_sync_send_value(cpl->aci.root_rank,
                              0,
                              "VERSION",
                              _coupling_version);
    }
    _cs_ast_sync_send_value(cpl->aci.root_rank, 0, "NBSSIT", cpl->nbssit);
    _cs_ast_sync_send_value(cpl->aci.root_rank, 0, "TADAPT", idtvar);

    _cs_ast_sync_send_value(cpl->aci.root_rank, 0, "EPSILO", cpl->epsilo);
    _cs_ast_sync_send_value(cpl->aci.root_rank, 0, "TTINIT", ttinit);
    _cs_ast_sync_send_value(cpl->aci.root_rank, 0, "TTMAX", ttmax);
    _cs_ast_sync_send_value(cpl->aci.root_rank, 0, "PDTREF", cpl->dtref);
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Finalize coupling with code_aster.
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_finalize(void)
{
  cs_aster_coupling_t *cpl = cs_glob_ast_coupling;

  if (cpl == nullptr)
    return;

  cpl->free();

  CS_FREE(cpl);

  cpl = nullptr;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set coefficient for displacement prediction
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_set_prediction(cs_prediction_t method,
                                 cs_real_t       alpha,
                                 cs_real_t       beta)
{
  cs_aster_coupling_t *cpl = cs_glob_ast_coupling;

  if (cpl == nullptr)
    return;

  cpl->set_prediction(method, alpha, beta);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set coefficient for displacement acceleration
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_set_acceleration(cs_acceleration_t method, cs_real_t coeff)
{
  cs_aster_coupling_t *cpl = cs_glob_ast_coupling;

  if (cpl == nullptr)
    return;

  cpl->set_acceleration(method, coeff);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Extract and exchange mesh information for surfaces coupled with
 *        code_aster.
 *
 * \param[in]  n_faces   number of coupled faces.
 * \param[in]  face_ids  ids of coupled faces (ordered by increasing id)
 * \param[in]  almax     characteristic macroscopic domain length
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_geometry(cs_lnum_t        n_faces,
                           const cs_lnum_t *face_ids,
                           cs_real_t        almax)
{
  cs_aster_coupling_t *cpl = cs_glob_ast_coupling;

  if (cpl->aci.root_rank > -1) {
    if (!USE_CFEMDEC_BSTRESS) {
      cpl->mc_faces = cs_paramedmem_coupling_create(nullptr,
                                                    cpl->aci.app_name,
                                                    "fsi_faces_exchange",
                                                    CS_MEDCPL_INTERPKERNELDEC);
    }
    cpl->mc_vertices = cs_paramedmem_coupling_create(nullptr,
                                                     cpl->aci.app_name,
                                                     "fsi_vertices_exchange",
                                                     CS_MEDCPL_CFEMDEC);
  }
  else {
    if (!USE_CFEMDEC_BSTRESS) {
      cpl->mc_faces =
        cs_paramedmem_coupling_create_uncoupled("fsi_faces_exchange");
    }
    cpl->mc_vertices =
      cs_paramedmem_coupling_create_uncoupled("fsi_vertices_exchange");
  }

  if (!USE_CFEMDEC_BSTRESS) {
    cpl->mc_faces->add_mesh_from_ids(n_faces, face_ids, 2);
  }

  cpl->mc_vertices->add_mesh_from_ids(n_faces, face_ids, 2);

  cpl->n_faces    = n_faces;
  cpl->n_vertices = cpl->mc_vertices->get_n_vertices();

  fvm_nodal_t *fsi_mesh =
    cs_mesh_connect_faces_to_nodal(cs_glob_mesh,
                                   "FSI_mesh_1",
                                   true, /* include families */
                                   0,
                                   n_faces,
                                   nullptr,
                                   face_ids);

  cpl->n_g_faces = n_faces;
  cs_parall_counter(&(cpl->n_g_faces), 1);
  cpl->n_g_vertices = fvm_nodal_get_n_g_vertices(fsi_mesh);

  /* Creation of the information structure for code_saturne/code_aster
     coupling */

  static_assert(sizeof(cs_coord_t) == sizeof(cs_real_t),
                "Incorrect size of cs_coord_t");

  if (cpl->visualization > 0) {
    cpl->post_mesh = fsi_mesh;
  }
  else {
    fsi_mesh = fvm_nodal_destroy(fsi_mesh);
  }

  cpl->allocate_arrays();

  if (almax <= 0) {
    bft_error(__FILE__,
              __LINE__,
              0,
              "%s: almax = %g, where a positive value is expected.",
              __func__,
              almax);
  }

  cpl->lref = almax;

  if (cs_glob_rank_id <= 0) {
    int verbosity = cpl->get_current_verbosity();

    if (verbosity > 0) {
      bft_printf("\n"
                 "----------------------------------\n"
                 " Geometric parameters\n"
                 "   number of coupled faces: %llu\n"
                 "   number of coupled vertices: %llu\n"
                 "   reference length (m): %4.2le\n"
                 "----------------------------------\n\n",
                 (unsigned long long)(cpl->n_g_faces),
                 (unsigned long long)(cpl->n_g_vertices),
                 cpl->lref);
    }
  }

  /* Define coupled fields */

  cpl->mc_vertices->add_field(_name_m_d,
                              3,
                              CS_MEDCPL_FIELD_INT_MAXIMUM,
                              CS_MEDCPL_ON_NODES_FE,
                              CS_MEDCPL_ONE_TIME);

  cpl->mc_vertices->add_field(_name_m_v,
                              3,
                              CS_MEDCPL_FIELD_INT_MAXIMUM,
                              CS_MEDCPL_ON_NODES_FE,
                              CS_MEDCPL_ONE_TIME);

  if (USE_CFEMDEC_BSTRESS) {
    cpl->mc_vertices->add_field(_name_b_s,
                                3,
                                CS_MEDCPL_FIELD_INT_MAXIMUM,
                                CS_MEDCPL_ON_NODES_FE,
                                CS_MEDCPL_ONE_TIME);
  }
  else {
    cpl->mc_faces->add_field(_name_b_s,
                             3,
                             CS_MEDCPL_FIELD_INT_CONSERVATION,
                             CS_MEDCPL_ON_CELLS,
                             CS_MEDCPL_ONE_TIME);
  }

  cpl->projection->initialize(cpl->mc_vertices->get_n_elts(),
                              cpl->mc_vertices->get_elt_list(),
                              cpl->mc_vertices->get_n_vertices(),
                              cpl->mc_vertices->get_vertex_list());

  /* Post-processing */

  if (cpl->visualization > 0) {
    const int writer_ids[] = { CS_POST_WRITER_DEFAULT };
    cpl->post_mesh_id      = cs_post_get_free_mesh_id();

    cs_post_define_existing_mesh(cpl->post_mesh_id,
                                 cpl->post_mesh,
                                 0,     /* dim_shift */
                                 false, /* transfer */
                                 false, /* auto variables */
                                 true,  /* subset of compute mesh */
                                 1,     /* number of associated writers */
                                 writer_ids);

    cs_post_add_time_dep_output(_cs_aster_coupling_post_function, (void *)cpl);
  }
  else
    cpl->post_mesh_id = 0;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Exchange time-step information with code_aster.
 *
 * \param[in]  is_last_step  is the last step
 * \param[in, out]  c_dt  time step at each cell
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_exchange_time_step(const bool is_last_step, cs_real_t c_dt[])
{
  if (DEBUG_LEVEL_CPL > 0) {
    bft_printf(_("cs_aster_coupling_exchange_time_step function\n"));
    bft_printf_flush();
  }

  cs_aster_coupling_t *cpl = cs_glob_ast_coupling;

  if (cpl->iteration < 0)
    return;

  /* This function is called once per fluid time step, before the ALE
     sub-iteration loop. The accumulated interval includes the current step. */
  if (cpl->coupling_frequency > 1 && cpl->fluid_step_count >= 0 &&
      !is_last_step) {
    /* Keep the original reference-step upper bound on fluid steps.
       The structural time step is the sum of the accepted fluid steps. */
    cpl->fluid_step_count += 1;
    cpl->sync_step = (cpl->fluid_step_count == cpl->coupling_frequency);
  }
  else {
    cpl->fluid_step_count = 0;
    cpl->sync_step        = true;
  }
  assert(cpl->fluid_step_count <= cpl->coupling_frequency);

  cs_real_t dttmp  = cpl->dtref;
  cs_real_t dt_ast = dttmp;

  if (cpl->iteration < 0)
    return;

  int err_code = 0;

  cpl->iteration += 1;

  if (cs_glob_rank_id <= 0) {
    cs_real_t dt_sat = c_dt[0];

    /* Receive time step sent by code_aster */

    err_code = _cs_ast_sync_recv_value(cpl->aci.root_rank,
                                       cpl->iteration,
                                       "DTAST",
                                       dt_ast);

    if (err_code == 0) {
      /* Choose smallest time step */

      if (dt_sat < dttmp) {
        dttmp = dt_sat;
      }
      if (dt_ast < dttmp) {
        dttmp = dt_ast;

        bft_error(__FILE__,
                  __LINE__,
                  0,
                  _("Error %s: code_aster time step %f is smaller than "
                    "code_saturne time step %f. Not allowed for the moment."),
                  __func__,
                  dt_ast,
                  dt_sat);
      }

      _cs_ast_sync_send_value(cpl->aci.root_rank,
                              cpl->iteration,
                              "DTCALC",
                              dttmp);

      if (cpl->enable_multi_step) {
        _cs_ast_sync_send_value(cpl->aci.root_rank,
                                cpl->iteration,
                                "SOLVESTEP",
                                int(cpl->is_synchronization_step()));
      }
    }
    else {
      /* In case of error (probably disconnect) stop at next iteration */

      const cs_time_step_t *ts = cs_glob_time_step;
      if (ts->nt_cur < ts->nt_max + 1)
        cs_time_step_define_nt_max(ts->nt_cur + 1);

      cpl->iteration = -1;

      bft_printf("----------------------------------\n"
                 "code_aster coupling: disconnected (finished) or error\n"
                 "--> stop at end of next time step\n"
                 "----------------------------------\n\n");
    }
  }

#if defined(HAVE_MPI)
  const auto &mpi_w = cs::execution::default_mpi();

  if (mpi_w.n_ranks() > 1) {
    MPI_Bcast(&dttmp, 1, CS_MPI_REAL, 0, mpi_w.comm());
  }
#endif

  const cs_lnum_t n_cells_ext = cs_glob_mesh->n_cells_with_ghosts;
  cs_arrays_set_value<cs_real_t, 1>(n_cells_ext, dttmp, c_dt);

  int verbosity = cpl->get_current_verbosity();
  if (verbosity > 0 && cpl->is_synchronization_step())
    bft_printf("----------------------------------\n"
               "reference time step:     %4.2le\n"
               "code_saturne time step:  %4.2le\n"
               "code_aster time step:    %4.2le\n"
               "selected time step:      %4.2le \n"
               "----------------------------------\n\n",
               cpl->dtref,
               c_dt[0],
               dt_ast,
               dttmp);

  /* Reset sub-iteration count */
  cpl->s_it_id = 0;
  cpl->icv1    = 0;
  cpl->icv2    = 0;
  cpl->rcv1    = 0.0;
  cpl->rcv2    = 0.0;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Return pointer to array of boundary stress at faces coupled with
 *        code_aster.
 *
 * \return  array of boundary stress from fluid at coupled faces
 */
/*----------------------------------------------------------------------------*/

cs_real_3_t *
cs_aster_coupling_get_bstress_pointer(void)
{
  cs_real_3_t *f_bstress = nullptr;

  cs_aster_coupling_t *cpl = cs_glob_ast_coupling;

  if (cpl != nullptr)
    f_bstress = (cs_real_3_t *)cpl->bstress_curr;

  return f_bstress;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Send stresses acting on the fluid/structure interface.
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_send_bstress(void)
{
  if (DEBUG_LEVEL_CPL > 0) {
    bft_printf(_("cs_aster_coupling_send_bstress function\n"));
    bft_printf_flush();
  }

  cs_aster_coupling_t *cpl = cs_glob_ast_coupling;

  if (cpl->iteration < 0)
    return;

  if (!cpl->is_synchronization_step())
    return;

  int verbosity = cpl->get_current_verbosity();

  const cs_lnum_t n_faces = cpl->n_faces;

  // No prediction
  cs_array_copy(3 * n_faces, cpl->bstress_curr, cpl->bstress_pred);

  /* Send boundary stress */

  if (verbosity > 1) {
    // Compute total force sended.
    cs_real_3_t bface_inte = { 0., 0., 0. };
    cs_real_t   surf       = 0.0;

    const cs_lnum_t *face_ids = cpl->mc_vertices->get_elt_list();
    assert(n_faces == 0 || face_ids != nullptr);
    const cs_real_t *bfaces_surf = cs_glob_mesh_quantities->b_face_surf;

    for (cs_lnum_t f_id = 0; f_id < n_faces; ++f_id) {
      cs_lnum_t bf_id  = face_ids[f_id];
      cs_real_t b_surf = bfaces_surf[bf_id];
      bface_inte[0] += cpl->bstress_pred[3 * f_id + 0] * b_surf;
      bface_inte[1] += cpl->bstress_pred[3 * f_id + 1] * b_surf;
      bface_inte[2] += cpl->bstress_pred[3 * f_id + 2] * b_surf;
      surf += b_surf;
    }

    cs::parall::sum(bface_inte);
    cs::parall::sum(surf);

    bft_printf(
      _("integrated stress (=forces) in code_saturne: fx= %.5g, fy= %.5g,fz= "
        "%.5g, (surface=%.5g).\n"),
      bface_inte[0],
      bface_inte[1],
      bface_inte[2],
      surf);

    if (USE_CFEMDEC_BSTRESS) {
      bft_printf(_("code_aster: starting MEDCoupling send of values "
                   "at coupled vertices..."));
    }
    else {
      bft_printf(_("code_aster: starting MEDCoupling send of values "
                   "at coupled faces..."));
    }
    bft_printf_flush();
  }

  if (USE_CFEMDEC_BSTRESS) {
    // We use CS_FACE_TO_VERTEX_SURFACE since we interpolate a stress
    // constant by face. Hence, the stess at a vertex is the average
    // stress around this vertex has an integrale sense.
    cpl->projection->compute_on_boundary(CS_FACE_TO_VERTEX_SURFACE,
                                         true,
                                         cpl->bstress_pred,
                                         cpl->bstress_vtx);

    cpl->mc_vertices->send_data(_name_b_s, cpl->bstress_vtx, false);
  }
  else {
    cpl->mc_faces->send_data(_name_b_s, cpl->bstress_pred, false);
  }

  if (verbosity > 1) {
    bft_printf(_("[ok]\n"));
    bft_printf_flush();
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Evaluate convergence of the coupling
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_evaluate_cvg(void)
{
  if (DEBUG_LEVEL_CPL > 0) {
    bft_printf(_("cs_aster_coupling_evaluate_cvg function\n"));
    bft_printf_flush();
  }

  cs_aster_coupling_t *cpl = cs_glob_ast_coupling;

  int verbosity = cpl->get_current_verbosity();

  if (!cpl->is_synchronization_step()) {
    cpl->icv1 = 1;
    cpl->rcv1 = cpl->rcv2 = 0.;
    return;
  }

  int icv = 1;

  if (cpl->nbssit > 1) {
    /* None case: requires a convergence test */

    /* compute icv */

    cpl->rcv1 = _dinorm(cpl->xast_curr[0], cpl->xsat_pred[1], cpl->n_vertices) /
                cpl->lref;
    cpl->rcv2 = _dinorm(cpl->xsat_pred[0], cpl->xsat_pred[1], cpl->n_vertices) /
                cpl->lref;

    if (verbosity > 0) {
      bft_printf("--------------------------------\n"
                 "convergence test:\n");
      bft_printf("residual displacement = %4.2le\n", cpl->rcv1);
      bft_printf("residual relaxation = %4.2le\n", cpl->rcv2);
    }

    if (cpl->rcv1 <= cpl->epsilo && cpl->rcv2 <= cpl->epsilo) {
      icv = 1;

      if (verbosity > 0)
        bft_printf("icv = %d\n"
                   "convergence of sub-iteration\n"
                   "----------------------------\n",
                   icv);
    }
    else {
      icv = 0;
      if (verbosity > 0)
        bft_printf("icv = %i\n"
                   "non convergence of sub-iteration\n"
                   "--------------------------------\n",
                   icv);
    }
  }

  cpl->icv1 = icv;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Receive displacements of the fluid/structure interface.
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_recv_displacement(void)
{
  if (DEBUG_LEVEL_CPL > 0) {
    bft_printf(_("cs_aster_coupling_recv_displacement function\n"));
    bft_printf_flush();
  }

  cs_aster_coupling_t *cpl = cs_glob_ast_coupling;

  if (!cpl->is_synchronization_step())
    return;

  int verbosity = cpl->get_current_verbosity();

  if (verbosity > 1) {
    bft_printf(_("code_aster: starting MEDCouping receive of values "
                 "at coupled vertices..."));
    bft_printf_flush();
  }

  /* Update values */
  const cs_lnum_t n_vertices = cpl->n_vertices;

  cs_array_copy(3 * n_vertices, cpl->xast_curr[0], cpl->xast_curr[1]);

  /* Received discplacement and velocity field */
  cpl->mc_vertices->recv_data(_name_m_d, cpl->xast_curr[0], false);
  cpl->mc_vertices->recv_data(_name_m_v, cpl->vast_curr, false);

  if (verbosity > 1) {
    bft_printf(_("[ok]\n"));
    bft_printf_flush();
  }

  /* For dry run, reset values to zero to avoid uninitialized values */
  if (cpl->aci.root_rank < 0) {
    cs_arrays_set_value<cs_real_t, 1>(3 * n_vertices,
                                      0.,
                                      cpl->xast_curr[0],
                                      cpl->vast_curr);
  }

  cpl->s_it_id += 1;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Save previous values
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_save_values(void)
{
  if (DEBUG_LEVEL_CPL > 0) {
    bft_printf(_("cs_aster_coupling_save_values function\n"));
    bft_printf_flush();
  }

  cs_aster_coupling_t *cpl = cs_glob_ast_coupling;

  if (!cpl->is_synchronization_step())
    return;

  const cs_lnum_t n_vertices = cpl->n_vertices;
  const cs_lnum_t nb_faces   = cpl->n_faces;

  /* record stress */
  cs_array_copy(3 * nb_faces, cpl->bstress_pred, cpl->bstress_prev);

  /* record velocity */
  cs_array_copy(3 * n_vertices, cpl->vast_prev, cpl->vast_pprev);
  cs_array_copy(3 * n_vertices, cpl->vast_curr, cpl->vast_prev);

  cs_arrays_set_value<cs_real_t, 1>(3 * n_vertices,
                                    0.,
                                    cpl->xast_curr[1],
                                    cpl->xsat_pred[0],
                                    cpl->xsat_pred[1]);

  /* End of the accepted mechanical interval, after all ALE sub-iterations. */
  if (cpl->coupling_frequency > 1) {
    cpl->fluid_step_count = 0;
    cpl->sync_step        = false;
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute predicted or exact displacement of the
 *        fluid/structure interface.
 *
 * \param[out]  disp  prescribed displacement at vertices
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_compute_displacement(cs_real_t disp[][3])
{
  if (DEBUG_LEVEL_CPL > 0) {
    bft_printf(_("cs_aster_coupling_compute_displacement function\n"));
    bft_printf_flush();
  }

  assert(disp != nullptr);

  cs_aster_coupling_t *cpl = cs_glob_ast_coupling;

  if (cpl->iteration < 0)
    return;

  const cs_lnum_t n_vertices = cpl->n_vertices;

  if (!cpl->is_synchronization_step()) {
    /* Zero-order hold of the last accepted structural displacement. */
    const cs_lnum_t *vtx_ids = cpl->mc_vertices->get_vertex_list();
    _scatter_values_r3(n_vertices,
                       vtx_ids,
                       (const cs_real_3_t *)cpl->xast_curr[0],
                       disp);
    return;
  }

  /* Predict displacements */

  cs_real_t c1, c2, c3;

  /* Prediction ared defined in Fabien Huvelin PhD*/

  /* separate prediction for explicit/None cases */
  if (cpl->s_it_id == 0) {
    if (cpl->disp_pred_algo == cs_prediction_t::None) {
      c1 = 1.0;
      c2 = 0.0;
      c3 = 0.0;

      cs_array_copy(3 * n_vertices, cpl->xast_curr[0], cpl->xsat_pred[0]);
    }
    else {
      const cs_real_t dt_curr = cs_glob_time_step->dt[0];
      const cs_real_t dt_prev = cs_glob_time_step->dt[1];

      c1 = 1.;
      c2 = dt_curr *
           (cpl->disp_pred_alpha + cpl->disp_pred_beta * dt_curr / dt_prev);
      c3 = -cpl->disp_pred_beta * dt_curr * dt_curr / dt_prev;
      _pred(cpl->xsat_pred[0],
            cpl->xast_curr[0],
            cpl->vast_prev,
            cpl->vast_pprev,
            c1,
            c2,
            c3,
            n_vertices);
    }
  }
  else {
    /* disp_rela_coeff could be defined differently to have a better convergence
     */
    cs_real_t relaxation_coeff;
    if (cpl->disp_acce_algo == cs_acceleration_t::Aitken && cpl->s_it_id > 1) {
      relaxation_coeff = _aitken(cpl->xsat_pred[0],
                                 cpl->xsat_pred[1],
                                 cpl->xast_curr[0],
                                 cpl->xast_curr[1],
                                 cpl->disp_rela_coeff);
    }
    else if (cpl->disp_acce_algo == cs_acceleration_t::Relaxation) {
      relaxation_coeff = cpl->disp_rela_coeff;
    }
    else {
      relaxation_coeff = 1.0;
    }
    cpl->disp_rela_coeff = relaxation_coeff;
    c1                   = relaxation_coeff;
    c2                   = 1. - relaxation_coeff;
    c3                   = 0.;

    cs_array_copy(3 * n_vertices, cpl->xsat_pred[0], cpl->xsat_pred[1]);

    if (cpl->disp_acce_algo == cs_acceleration_t::None) {
      cs_array_copy(3 * n_vertices, cpl->xast_curr[0], cpl->xsat_pred[0]);
    }
    else {
      _pred(cpl->xsat_pred[0],
            cpl->xast_curr[0],
            cpl->xsat_pred[1],
            nullptr,
            c1,
            c2,
            c3,
            n_vertices);
    }
  }

  if (cpl->get_current_verbosity() > 0) {
    bft_printf("*********************************\n"
               "*     sub-iteration %i        *\n"
               "*********************************\n\n",
               cpl->s_it_id);

    if (cpl->s_it_id == 0) {
      bft_printf("--------------------------------------------\n"
                 "Displacement prediction coefficients\n"
                 " C1: %4.2le\n"
                 " C2: %4.2le\n"
                 " C3: %4.2le\n"
                 "--------------------------------------------\n\n",
                 c1,
                 c2,
                 c3);
    }
    else {
      bft_printf("--------------------------------------------\n"
                 "Displacement acceleration coefficients\n"
                 " C1: %4.2le\n"
                 " C2: %4.2le\n"
                 "--------------------------------------------\n\n",
                 c1,
                 c2);
    }
  }

  /* Set in disp the values of prescribed displacements */

  const cs_lnum_t *vtx_ids = cpl->mc_vertices->get_vertex_list();

  _scatter_values_r3(cpl->n_vertices,
                     vtx_ids,
                     (const cs_real_3_t *)cpl->xsat_pred[0],
                     disp);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Receive convergence value of code_saturne/code_aster coupling
 *
 * \return  convergence indicator computed by coupling scheme
 *          (1: converged, 0: not converged)
 */
/*----------------------------------------------------------------------------*/

int
cs_aster_coupling_get_current_cvg(void)
{
  if (DEBUG_LEVEL_CPL > 0) {
    bft_printf(_("cs_aster_coupling_get_current_cvg function\n"));
    bft_printf_flush();
  }

  cs_aster_coupling_t *cpl = cs_glob_ast_coupling;

  return cpl->is_synchronization_step() ? cpl->icv1 : 1;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Receive convergence value of code_saturne/code_aster coupling
 *
 * \return  residual of the convergence
 */
/*----------------------------------------------------------------------------*/

cs_real_t
cs_aster_coupling_get_current_residual(void)
{
  if (DEBUG_LEVEL_CPL > 0) {
    bft_printf(_("cs_aster_coupling_get_current_residual function\n"));
    bft_printf_flush();
  }

  cs_aster_coupling_t *cpl = cs_glob_ast_coupling;

  return cs::max(cpl->rcv1, cpl->rcv2);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Send global convergence value of FSI calculations
 *
 * \param[in]  icved  convergence indicator (1: converged, 0: not converged)
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_set_final_cvg(int icved)
{
  if (DEBUG_LEVEL_CPL > 0) {
    bft_printf(_("cs_aster_coupling_set_final_cvg function\n"));
    bft_printf_flush();
  }

  cs_aster_coupling_t *cpl = cs_glob_ast_coupling;

  if (!cpl->is_synchronization_step())
    return;

  cpl->icv2 = icved;

  if (cs_glob_rank_id > 0)
    return;

  _cs_ast_sync_send_value(cpl->aci.root_rank,
                          cpl->iteration,
                          "ICVAST",
                          cpl->icv2);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get verbosity level for code_aster coupling.
 *
 * \return  verbosity level for code_aster coupling
 */
/*----------------------------------------------------------------------------*/

int
cs_aster_coupling_get_verbosity(void)
{
  return _verbosity;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set verbosity level for code_aster coupling.
 *
 * \param[in]  verbosity      verbosity level for code_aster coupling
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_set_verbosity(int verbosity)
{
  _verbosity = verbosity;

  cs_aster_coupling_t *cpl = cs_glob_ast_coupling;
  if (cpl != nullptr) {
    cpl->verbosity = verbosity;
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get visualization level for code_aster coupling.
 *
 * \return  visualization level for code_aster coupling
 */
/*----------------------------------------------------------------------------*/

int
cs_aster_coupling_get_visualization(void)
{
  return _visualization;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set visualization level for code_aster coupling.
 *
 * \param[in]  visualization  visualization level for code_aster coupling
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_set_visualization(int visualization)
{
  _visualization = visualization;

  cs_aster_coupling_t *cpl = cs_glob_ast_coupling;
  if (cpl != nullptr) {
    cpl->visualization = visualization;
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set coupling frequency for code_aster coupling.
 *
 * \param[in]  coupling_frequency   coupling frequency for code_aster coupling
 */
/*----------------------------------------------------------------------------*/

void
cs_aster_coupling_set_coupling_frequency(int coupling_frequency)
{
  _coupling_frequency = coupling_frequency;

  cs_aster_coupling_t *cpl = cs_glob_ast_coupling;
  if (cpl != nullptr) {
    cpl->coupling_frequency = coupling_frequency;
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get coupling frequency for code_aster coupling.
 *
 * \return  coupling frequency for code_aster coupling
 */
/*----------------------------------------------------------------------------*/

int
cs_aster_coupling_get_coupling_frequency(void)
{
  return _coupling_frequency;
}

/*----------------------------------------------------------------------------*/
