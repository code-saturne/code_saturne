/*============================================================================
 * Methods for particle localization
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

/*============================================================================
 * Functions dealing with particle tracking
 *============================================================================*/

#include "base/cs_defs.h"

/*----------------------------------------------------------------------------
 * Standard C library headers
 *----------------------------------------------------------------------------*/

#include <limits.h>
#include <stdio.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <ctype.h>
#include <float.h>
#include <assert.h>
#include <new>

/*----------------------------------------------------------------------------
 *  Local headers
 *----------------------------------------------------------------------------*/

#include "bft/bft_printf.h"
#include "bft/bft_error.h"

#include "fvm/fvm_periodicity.h"

#include "base/cs_base.h"
#include "base/cs_boundary_zone.h"
#include "base/cs_atomic.h"
#include "base/cs_dispatch.h"
#include "base/cs_physical_constants.h"
#include "mesh/cs_geom.h"
#include "base/cs_halo.h"
#include "base/cs_interface.h"
#include "base/cs_math.h"
#include "base/cs_mem.h"
#include "mesh/cs_mesh.h"
#include "mesh/cs_mesh_adjacencies.h"
#include "mesh/cs_mesh_quantities.h"
#include "base/cs_order.h"
#include "base/cs_parall.h"
#include "base/cs_porous_model.h"
#include "base/cs_profiling.h"
#include "base/cs_random.h"
#include "base/cs_rotation.h"
#include "base/cs_search.h"
#include "base/cs_timer_stats.h"
#include "base/cs_turbomachinery.h"
#include "turb/cs_turbulence_model.h"
#include "base/cs_wall_functions.h"

#include "base/cs_field.h"
#include "base/cs_field_pointer.h"

#include "lagr/cs_lagr.h"
#include "lagr/cs_lagr_car.h"
#include "lagr/cs_lagr_clogging.h"
#include "lagr/cs_lagr_coupling.h"
#include "lagr/cs_lagr_deposition_model.h"
#include "lagr/cs_lagr_dlvo.h"
#include "lagr/cs_lagr_orientation.h"
#include "lagr/cs_lagr_event.h"
#include "lagr/cs_lagr_particle.h"
#include "lagr/cs_lagr_porosity.h"
#include "lagr/cs_lagr_prototypes.h"
#include "lagr/cs_lagr_post.h"
#include "lagr/cs_lagr_resuspension.h"
#include "lagr/cs_lagr_roughness.h"
#include "lagr/cs_lagr_sde.h"
#include "lagr/cs_lagr_sde_priv.h"
#include "lagr/cs_lagr_sde_model.h"
#include "lagr/cs_lagr_stat.h"

/*----------------------------------------------------------------------------
 *  Header for the current file
 *----------------------------------------------------------------------------*/

#include "lagr/cs_lagr_tracking.h"

/*----------------------------------------------------------------------------*/

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*=============================================================================
 * Local Macro definitions
 *============================================================================*/

#define  N_GEOL 13
#define  CS_LAGR_MIN_COMM_BUF_SIZE  8

/* Second key word of the random stream of SDE sub-models of a particle
   (see _sde_random_stream) */

#define _SDE_RS_KEY  0x4c616744u

/*=============================================================================
 * Local Enumeration definitions
 *============================================================================*/

/* Tracking error types */

typedef enum {

  CS_LAGR_TRACKING_OK = 0,
  CS_LAGR_TRACKING_ERR_MAX_LOOPS = 1,
  CS_LAGR_TRACKING_ERR_LOST_PIC = 2

} cs_lagr_tracking_error_t;

/*============================================================================
 * Local structure definitions
 *============================================================================*/

/* face_yplus auxiliary type */
/* ------------------------- */

typedef struct {

  cs_real_t  yplus;
  cs_lnum_t  face_id;

} face_yplus_t;

/* Manage the exchange of particles between communicating ranks */
/* -------------------------------------------------------------*/

typedef struct {

  cs_lnum_t   n_cells;        /* Number of cells in the halo */

  cs_lnum_t  *rank;           /* value between [0, n_c_domains-1]
                                 (cf. cs_halo.h) */
  cs_lnum_t  *dist_cell_id;   /* local cell id on distant ranks */
  cs_lnum_t  *transform_id;   /* In case of periodicity, transformation
                                 associated to a given halo cell */

  /* Buffer used to exchange particle between communicating ranks */

  size_t      send_buf_size;  /* Current maximum send buffer size */
  size_t      extents;        /* Extents for particle set */

  cs_lnum_t  *send_count;     /* number of particles to send to
                                 each communicating rank */
  cs_lnum_t  *recv_count;     /* number of particles to receive from
                                 each communicating rank */

  cs_lnum_t  *send_shift;
  cs_lnum_t  *recv_shift;

  unsigned char  *send_buf;

#if defined(HAVE_MPI)
  MPI_Request  *request;
  MPI_Status   *status;
#endif

} cs_lagr_halo_t;

/* Structures useful to build and manage the Lagrangian computation:
   - exchanging of particles between communicating ranks
   - finding the next cells where the particle moves on to
   - controlling the flow of particles coming in/out
*/

typedef struct {

  cs_lagr_halo_t      *halo;   /* Lagrangian halo structure */

  cs_interface_set_t  *face_ifs;

} cs_lagr_track_builder_t;

/*============================================================================
 * Static global variables
 *============================================================================*/

/* Global variable for the current subroutines */

static  cs_lagr_track_builder_t  *_particle_track_builder = nullptr;

/* Boundary zone id of particles exiting the domain during the current
   displacement step, -1 otherwise (flow rates are updated after the step,
   see _exit_flow_rate_update), or nullptr */

static cs_lnum_t  *_exit_zone = nullptr;
static cs_lnum_t   _exit_zone_size = 0;

/* Device-accessible copy of the boundary face zone ids, during the
   particle displacement */

static int  *_b_face_zone_hd = nullptr;

/* Work buffers of the device loops, kept between time steps (allocations,
   in particular in shared memory, are costly) */

typedef enum {

  _WB_CW_BACKUP,        /* particle records for restoration */
  _WB_CW_N_CHUNKS,      /* contributions: number of used chunks */
  _WB_CW_C_NEXT,        /* contributions: next chunk */
  _WB_CW_C_CELL_ID,     /* contributions: cell id */
  _WB_CW_C_WEIGHT,      /* contributions: statistical weight */
  _WB_CW_C_REL_TIME,    /* contributions: relative time */
  _WB_CW_C_VALS,        /* contributions: values */
  _WB_CW_C_CPL,         /* contributions: 2-way coupling terms */
  _WB_CW_SEQ,           /* contributions: ordered ids */
  _N_WORK_BUFS

} _work_buf_id_t;

/* Particle loops on device at the current time step */

static bool  _loops_on_device = false;

static unsigned char    *_work_buf_p[_N_WORK_BUFS];
static size_t            _work_buf_size[_N_WORK_BUFS];
static cs_alloc_mode_t   _work_buf_mode[_N_WORK_BUFS];

/* MPI datatype associated to each particle "structure" */

#if defined(HAVE_MPI)
static  MPI_Datatype  _cs_mpi_particle_type;
#endif

/* Global Lagragian module parameters and associated pointer
   Should move to cs_lagr.c */


/*=============================================================================
 * Private function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------
 * Get pointer to a particle's tracking information.
 *
 * parameters:
 *   p_set        <-> reference to p_set
 *   p_id         <-- particle id
 *
 * returns:
 *   pointer to particle state structure
 *----------------------------------------------------------------------------*/

inline static cs_lagr_tracking_info_t *
_tracking_info(cs_lagr_particle_set_t  &p_set,
               cs_lnum_t                p_id)
{
  return (cs_lagr_tracking_info_t *)(p_set.tracking_info_ptr(p_id));
}

/*----------------------------------------------------------------------------
 * Get const pointer to a particle's tracking information.
 *
 * parameters:
 *   p_set        <-> reference to particle set
 *   p_id         <-- particle id
 *
 * returns:
 *   pointer to particle state structure
 *----------------------------------------------------------------------------*/

inline static const cs_lagr_tracking_info_t *
_get_tracking_info(cs_lagr_particle_set_t   &p_set,
                   cs_lnum_t                 p_id)
{
  return (const cs_lagr_tracking_info_t *)(p_set.tracking_info_ptr(p_id));
}

/*----------------------------------------------------------------------------
 * Return a work buffer of the device loops of a given minimum size,
 * (re)allocated only if larger than the current one or with a different
 * allocation mode. Contents are not preserved.
 *
 * parameters:
 *   wb_id  <-- work buffer id
 *   n      <-- minimum number of elements
 *   mode   <-- allocation mode
 *
 * returns:
 *   pointer to the work buffer
 *----------------------------------------------------------------------------*/

template <typename T>
static T *
_work_buf(_work_buf_id_t   wb_id,
          size_t           n,
          cs_alloc_mode_t  mode)
{
  const size_t size = n * sizeof(T);
  if (   _work_buf_size[wb_id] < size || _work_buf_mode[wb_id] != mode
      || _work_buf_p[wb_id] == nullptr) {
    CS_FREE(_work_buf_p[wb_id]);
    const size_t a_size = size + size/4 + 1;
    CS_MALLOC_HD(_work_buf_p[wb_id], a_size, unsigned char, mode);
    _work_buf_size[wb_id] = a_size;
    _work_buf_mode[wb_id] = mode;
  }
  return reinterpret_cast<T *>(_work_buf_p[wb_id]);
}

/*----------------------------------------------------------------------------
 * Free the work buffers of the device loops.
 *----------------------------------------------------------------------------*/

static void
_work_bufs_free(void)
{
  for (int i = 0; i < _N_WORK_BUFS; i++) {
    CS_FREE(_work_buf_p[i]);
    _work_buf_size[i] = 0;
  }
}

/*----------------------------------------------------------------------------
 * Compute a matrix/vector product to apply a transformation to a given
 * vector of coordinates.
 *
 * parameters:
 *   matrix[3][4] <-- matrix of the transformation in homogeneous coord
 *                    last line = [0; 0; 0; 1] (Not used here)
 *   v            <-> vector
 *----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline static void
_apply_vector_transfo(const cs_real_t  matrix[3][4],
                      cs_real_t        v[])
{
  cs_lnum_t  i, j;

  /* Define a vector in homogeneous coordinates before transformation */

  cs_real_t  t[4] = {v[0], v[1], v[2], 1};

  /* Initialize output */

  for (i = 0; i < 3; i++)
    v[i] = 0.;

  for (i = 0; i < 3; i++) {
    for (j = 0; j < 4; j++)
      v[i] += matrix[i][j]*t[j];
  }
}

/*----------------------------------------------------------------------------
 * Compute a matrix/vector product to apply a rotation to a given vector.
 *
 * parameters:
 *   matrix[3][4] <-- matrix of the transformation in homogeneous coord.
 *                    last line = [0; 0; 0; 1] (Not used here)
 *   v            <-> vector to rotate
 *----------------------------------------------------------------------------*/

inline static void
_apply_vector_rotation(const cs_real_t   matrix[3][4],
                       cs_real_t         v[3])
{
  const cs_real_t v_in[3] = {v[0], v[1], v[2]};

  v[0] = matrix[0][0]*v_in[0] + matrix[0][1]*v_in[1] + matrix[0][2]*v_in[2];
  v[1] = matrix[1][0]*v_in[0] + matrix[1][1]*v_in[1] + matrix[1][2]*v_in[2];
  v[2] = matrix[2][0]*v_in[0] + matrix[2][1]*v_in[1] + matrix[2][2]*v_in[2];
}

#if defined(HAVE_MPI)

/*----------------------------------------------------------------------------
 * Create a MPI_Datatype which maps main particle characteristics.
 *
 * parameters:
 *   am  <-- attributes map
 *
 * returns:
 *   MPI_Datatype matching given attributes map
 *----------------------------------------------------------------------------*/

static MPI_Datatype
_define_particle_datatype(const cs_lagr_attribute_map_t  *p_am)
{
  size_t i;
  MPI_Datatype  new_type;
  int           count;
  cs_datatype_t *cs_type;
  int           *blocklengths;
  MPI_Datatype  *types;
  MPI_Aint      *displacements;

  size_t tot_extents = p_am->extents;

  /* Mark bytes with associated type */

  CS_MALLOC(cs_type, tot_extents, cs_datatype_t);

  for (i = 0; i < tot_extents; i++)
    cs_type[i] = CS_CHAR;

  /* Map tracking info */

  size_t attr_start, attr_end;

  attr_start = offsetof(cs_lagr_tracking_info_t, start_coords);
  attr_end = attr_start + 3*sizeof(cs_real_t);
  for (i = attr_start; i < attr_end; i++)
    cs_type[i] = CS_REAL_TYPE;

  attr_start = offsetof(cs_lagr_tracking_info_t, end_coords);
  attr_end = attr_start + 3*sizeof(cs_real_t);
  for (i = attr_start; i < attr_end; i++)
    cs_type[i] = CS_REAL_TYPE;

  attr_start = offsetof(cs_lagr_tracking_info_t, last_face_id);
  attr_end = attr_start + sizeof(cs_lnum_t);
  for (i = attr_start; i < attr_end; i++)
    cs_type[i] = CS_LNUM_TYPE;

  attr_start = offsetof(cs_lagr_tracking_info_t, state);
  attr_end = attr_start + sizeof(cs_lagr_tracking_state_t);
  for (i = attr_start; i < attr_end; i++)
    cs_type[i] = CS_INT_TYPE;

  attr_start = offsetof(cs_lagr_tracking_info_t, tracking_step_id);
  attr_end = attr_start + sizeof(cs_lagr_track_step_t);
  for (i = attr_start; i < attr_end; i++)
    cs_type[i] = CS_INT_TYPE;

  /* Map attributes */

  for (int j = 0; j < p_am->n_time_vals; j++) {

    for (size_t attr = 0; attr < CS_LAGR_N_ATTRIBUTES; attr++) {
      if (p_am->count[j][attr] > 0) {
        assert(p_am->displ[j][attr] > -1);
        size_t b_size
          = p_am->count[j][attr] * cs_datatype_size[p_am->datatype[attr]];
        for (i = 0; i < b_size; i++)
          cs_type[p_am->displ[j][attr] + i] = p_am->datatype[attr];
      }
    }

  }

  /* Count type groups */

  count = 0;

  i = 0;
  while (i < tot_extents) {
    size_t j;
    for (j = i; j < tot_extents; j++) {
      if (cs_type[j] != cs_type[i])
        break;
    }
    count += 1;
    i = j;
  }

  /* Assign types */

  CS_MALLOC(blocklengths, count, int);
  CS_MALLOC(types, count, MPI_Datatype);
  CS_MALLOC(displacements, count, MPI_Aint);

  count = 0;

  i = 0;
  while (i < tot_extents) {
    size_t j;
    types[count] = cs_datatype_to_mpi[cs_type[i]];
    displacements[count] = i;
    for (j = i; j < tot_extents; j++) {
      if (cs_type[j] != cs_type[i])
        break;
    }
    blocklengths[count] = (j-i) / cs_datatype_size[cs_type[i]];
    count += 1;
    i = j;
  }

  /* Create new datatype */

  MPI_Type_create_struct(count, blocklengths, displacements, types,
                         &new_type);

  MPI_Type_commit(&new_type);

  CS_FREE(displacements);
  CS_FREE(types);
  CS_FREE(blocklengths);
  CS_FREE(cs_type);

  return new_type;
}

/*----------------------------------------------------------------------------
 * Delete all the MPI_Datatypes related to particles.
 *----------------------------------------------------------------------------*/

static void
_delete_particle_datatypes(void)
{
  MPI_Type_free(&_cs_mpi_particle_type);
}
#endif /* HAVE_MPI */

/*----------------------------------------------------------------------------
 * Create a cs_lagr_halo_t structure to deal with parallelism and
 * periodicity
 *
 * parameters:
 *   extents  <-- extents for particles of set
 *
 * returns:
 *   a new allocated cs_lagr_halo_t structure.
 *----------------------------------------------------------------------------*/

static cs_lagr_halo_t *
_create_lagr_halo(size_t  extents)
{
  cs_lnum_t  i, rank, tr_id, shift, start, end, n;

  cs_lnum_t  halo_cell_id = 0;
  cs_lnum_t  *cell_id = nullptr;
  cs_lagr_halo_t  *lagr_halo = nullptr;

  const cs_mesh_t  *mesh = cs_glob_mesh;
  const cs_halo_t  *halo = mesh->halo;
  const cs_lnum_t  n_halo_cells = halo->n_elts[CS_HALO_EXTENDED];

  CS_MALLOC(lagr_halo, 1, cs_lagr_halo_t);

  assert(n_halo_cells == halo->index[2*halo->n_c_domains]);
  assert(n_halo_cells == mesh->n_ghost_cells);

  lagr_halo->extents = extents;
  lagr_halo->n_cells = n_halo_cells;

  /* Allocate buffers to enable the exchange between communicating ranks */

  CS_MALLOC(lagr_halo->send_shift, halo->n_c_domains, cs_lnum_t);
  CS_MALLOC(lagr_halo->send_count, halo->n_c_domains, cs_lnum_t);
  CS_MALLOC(lagr_halo->recv_shift, halo->n_c_domains, cs_lnum_t);
  CS_MALLOC(lagr_halo->recv_count, halo->n_c_domains, cs_lnum_t);

  lagr_halo->send_buf_size = CS_LAGR_MIN_COMM_BUF_SIZE;

  CS_MALLOC(lagr_halo->send_buf,
            lagr_halo->send_buf_size * extents,
            unsigned char);

#if defined(HAVE_MPI)
  if (cs_glob_n_ranks > 1) {

    cs_lnum_t  request_size = 2 * halo->n_c_domains;

    CS_MALLOC(lagr_halo->request, request_size, MPI_Request);
    CS_MALLOC(lagr_halo->status,  request_size, MPI_Status);

  }
#endif

  /* Fill rank */

  CS_MALLOC(lagr_halo->rank, n_halo_cells, cs_lnum_t);

  for (rank = 0; rank < halo->n_c_domains; rank++) {

    for (i = halo->index[2*rank]; i < halo->index[2*rank+2]; i++)
      lagr_halo->rank[halo_cell_id++] = rank;

  }

  assert(halo_cell_id == n_halo_cells);

  /* Fill transform_id */

  CS_MALLOC(lagr_halo->transform_id, n_halo_cells, cs_lnum_t);

  for (i = 0; i < n_halo_cells; i++)
    lagr_halo->transform_id[i] = -1; /* Undefined transformation */

  if (mesh->n_init_perio > 0) { /* Periodicity */

    for (tr_id = 0; tr_id < mesh->n_transforms; tr_id++) {

      shift = 4 * halo->n_c_domains * tr_id;

      for (rank = 0; rank < halo->n_c_domains; rank++) {

        /* standard */
        start = halo->perio_lst[shift + 4*rank];
        n =  halo->perio_lst[shift + 4*rank + 1];
        end = start + n;

        for (i = start; i < end; i++)
          lagr_halo->transform_id[i] = tr_id;

        /* extended */
        start = halo->perio_lst[shift + 4*rank + 2];
        n =  halo->perio_lst[shift + 4*rank + 3];
        end = start + n;

        for (i = start; i < end; i++)
          lagr_halo->transform_id[i] = tr_id;

      }

    } /* End of loop on transforms */

  } /* End of periodicity handling */

  /* Fill dist_cell_id */

  CS_MALLOC(lagr_halo->dist_cell_id, n_halo_cells, cs_lnum_t);

  CS_MALLOC(cell_id, mesh->n_cells_with_ghosts, cs_lnum_t);

  for (i = 0; i < mesh->n_cells_with_ghosts; i++)
    cell_id[i] = i;

  cs_halo_sync_num(halo, CS_HALO_EXTENDED, cell_id);

  for (i = 0; i < n_halo_cells; i++)
    lagr_halo->dist_cell_id[i] = cell_id[mesh->n_cells + i];

  /* Free memory */

  CS_FREE(cell_id);

  return lagr_halo;
}

/*----------------------------------------------------------------------------
 * Delete a cs_lagr_halo_t structure.
 *
 * parameters:
 *   halo <-- pointer to cs_lagr_halo_t structure to delete
 *----------------------------------------------------------------------------*/

static void
_delete_lagr_halo(cs_lagr_halo_t   **halo)
{
  if (*halo != nullptr) {

    cs_lagr_halo_t *h = *halo;

    CS_FREE(h->rank);
    CS_FREE(h->transform_id);
    CS_FREE(h->dist_cell_id);

    CS_FREE(h->send_shift);
    CS_FREE(h->send_count);
    CS_FREE(h->recv_shift);
    CS_FREE(h->recv_count);

#if defined(HAVE_MPI)
    if (cs_glob_n_ranks > 1) {
      CS_FREE(h->request);
      CS_FREE(h->status);
    }
#endif

    CS_FREE(h->send_buf);
    CS_FREE(*halo);
  }
}

/*----------------------------------------------------------------------------
 * Resize a halo's buffers.
 *
 * parameters:
 *   lag_halo         <->  pointer to a cs_lagr_halo_t structure
 *   n_send_particles <-- number of particles to send
 *----------------------------------------------------------------------------*/

static void
_resize_lagr_halo(cs_lagr_halo_t  *lag_halo,
                  cs_lnum_t        n_send_particles)
{
  cs_lnum_t n_halo = lag_halo->send_buf_size;

  size_t tot_extents = lag_halo->extents;

  /* If increase is required */

  if (n_halo < n_send_particles) {
    if (n_halo < CS_LAGR_MIN_COMM_BUF_SIZE)
      n_halo = CS_LAGR_MIN_COMM_BUF_SIZE;
    while (n_halo < n_send_particles)
      n_halo *= 2;
    lag_halo->send_buf_size = n_halo;
    CS_REALLOC(lag_halo->send_buf, n_halo*tot_extents, unsigned char);
  }

  /* If decrease is allowed, do it progressively, and with a wide
     margin, so as to avoid re-increasing later if possible */

  else if (n_halo > n_send_particles*16) {
    n_halo /= 8;
    lag_halo->send_buf_size = n_halo;
    CS_REALLOC(lag_halo->send_buf, n_halo*tot_extents, unsigned char);
  }

  /* Otherwise, keep current size */
}

/*----------------------------------------------------------------------------
 * Initialize a cs_lagr_track_builder_t structure.
 *
 * parameters:
 *   n_particles_max <-- local max number of particles
 *   extents         <-- extents for particles of set
 *
 * returns:
 *   a new defined cs_lagr_track_builder_t structure
 *----------------------------------------------------------------------------*/

static cs_lagr_track_builder_t *
_init_track_builder(cs_lnum_t  n_particles_max,
                    size_t     extents)
{
  cs_mesh_t  *mesh = cs_glob_mesh;

  if (n_particles_max == 0)
    return nullptr;

  cs_lagr_track_builder_t  *builder = nullptr;
  CS_MALLOC(builder, 1, cs_lagr_track_builder_t);

  /* Ensure a cell->face connectivity is defined */

  const cs_mesh_adjacencies_t *ma = cs_glob_mesh_adjacencies;
  if (ma->cell_i_faces == nullptr)
    cs_mesh_adjacencies_update_cell_i_faces();

  /* Define a cs_lagr_halo_t structure to deal with parallelism and
     periodicity */

  if (cs_glob_mesh->n_init_perio > 0 || cs_glob_n_ranks > 1)
    builder->halo = _create_lagr_halo(extents);
  else
    builder->halo = nullptr;

  /* Define an interface set on interior faces for keeping up-to-date
     the last_face_id value across ranks. Not used in serial mode */

  builder->face_ifs = nullptr;

#if defined(HAVE_MPI)
  if (cs_glob_n_ranks > 1) {
    builder->face_ifs = cs_interface_set_create(mesh->n_i_faces,
                                                nullptr,
                                                mesh->global_i_face_num,
                                                nullptr,
                                                0,
                                                nullptr,
                                                nullptr,
                                                nullptr);

    cs_interface_set_add_match_ids(builder->face_ifs);
  }
#endif

  return builder;
}

/*----------------------------------------------------------------------------
 * Destroy a cs_lagr_track_builder_t structure.
 *
 * parameters:
 *   builder   <--  pointer to a cs_lagr_track_builder_t structure
 *
 * returns:
 *   nullptr
 *----------------------------------------------------------------------------*/

static cs_lagr_track_builder_t *
_destroy_track_builder(cs_lagr_track_builder_t  *builder)
{
  if (builder == nullptr)
    return builder;

  /* Destroy the cs_lagr_halo_t structure */

  _delete_lagr_halo(&(builder->halo));
  cs_interface_set_destroy(&(builder->face_ifs));

  /* Destroy the builder structure */

  CS_FREE(builder);

  return nullptr;
}

/*----------------------------------------------------------------------------
 * Manage detected errors
 *
 * parameters:
 *   failsafe_mode            <-- indicate if failsafe mode is used
 *   p_set                    <-- pointer to particle data
 *   p_id                     <-- particle id
 *   error_type               <-- error code
 *   msg                      <-- error message
 *----------------------------------------------------------------------------*/

static void
_manage_error(cs_lnum_t                       failsafe_mode,
              cs_lagr_particle_set_t         &p_set,
              cs_lnum_t                       p_id,
              cs_lagr_tracking_error_t        error_type)
{
  cs_real_t *prev_part_coord
    = p_set.coords_prev(p_id);
  cs_real_t *part_coord
    = p_set.coords(p_id);

  const cs_real_t  *prev_location
    = _tracking_info(p_set, p_id)->start_coords;

  cs_real_t d0 = cs_math_3_distance(part_coord, prev_part_coord);
  cs_real_t d1 = cs_math_3_distance(part_coord, prev_location);

  cs_real_t d1d0 = 2.;
  if (d0 > DBL_MIN)
    d1d0 = d1 / d0;

  p_set.tr_truncate(p_id) = d1d0;

  if (error_type == CS_LAGR_TRACKING_ERR_LOST_PIC)
    p_set.tr_truncate(p_id) = 2.0;

  if (    error_type != CS_LAGR_TRACKING_OK
      && (failsafe_mode != 0 || cs_glob_lagr_model->verbosity > 0)) {
    bft_printf(_("\n"
                 "========================================================\n"
                 "Tracking error detected (type %d) for particle %lu.\n"
                 "Dumping particle attributes:\n"
                 "--------------------------------------------------------\n"),
               (int)error_type, (unsigned long)p_id);
    cs_lagr_particle_dump(&p_set, p_id);
    bft_printf(
      "========================================================\n\n");
  }

  if (failsafe_mode == 1) {
    switch (error_type) {
    case CS_LAGR_TRACKING_ERR_MAX_LOOPS:
      bft_error(__FILE__, __LINE__, 0,
              _("Max number of local loops reached in particle displacement."));
      break;
    case CS_LAGR_TRACKING_ERR_LOST_PIC:
      bft_error(__FILE__, __LINE__, 0,
                _("Particle lost in local_propagation: it has been removed"));
      break;
    default:
      break;
    }
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute random variables
 * \param[in]  p_set               reference to particle set
 * \param[in]  p_id                particle id in set
 * \param[in]  nor                 current step id (for 2nd order scheme)
 * \param[in]  n_vagaus            current step id (for 2nd order scheme)
 * \param[out] vagaus              gaussian random variables
 * \param[out] br_gaus             gaussian random variables
 * \param[in]  rv_pre              pre-drawn values for this particle
 *                                 (vagaus then br_gaus), or nullptr to
 *                                 draw them here
 *
 */
/*----------------------------------------------------------------------------*/

static inline
void
_lagr_compute_rv_gaussian(cs_lagr_particle_set_t     &p_set,
                          cs_lnum_t                   p_id,
                          int                         nor,
                          int                         n_vagaus,
                          bool                        compute_vagaus,
                          cs_array_2d<cs_real_t>&     vagaus,
                          bool                        compute_br_gaus,
                          cs_real_6_t                 br_gaus,
                          const cs_real_t            *rv_pre = nullptr)
{

  if (compute_vagaus) {
    /* -> Stochastic draws are made for all phase */
    if(nor == 1) {
      if (rv_pre != nullptr) {
        for (cs_lnum_t i = 0; i < 3 * n_vagaus; i++)
          vagaus.data()[i] = rv_pre[i];
      }
      else
        cs_random_normal(3 * (n_vagaus), vagaus.data());
      if (cs_glob_lagr_time_scheme->t_order== 2) {
        /* save vagaus */
        cs_real_t *_v_gaus =
          p_set.attr_real_ptr(p_id, CS_LAGR_V_GAUSS);
        for (cs_lnum_t i = 0; i < n_vagaus; i++) {
          for (cs_lnum_t id = 0; id < 3; id++)
            _v_gaus[3 * i + id] = vagaus(i, id);
        }
      }
    }
    else {
      /* Get previously drawn _v_gaus */
      cs_real_t *_v_gaus = p_set.attr_real_ptr(p_id, CS_LAGR_V_GAUSS);
      for (cs_lnum_t i = 0; i < n_vagaus; i++) {
        for (cs_lnum_t id = 0; id < 3; id++)
          vagaus(i, id) = _v_gaus[3 * i + id];
      }
    }

  }
  else {
    for (cs_lnum_t i = 0; i < n_vagaus; i++) {
      for (cs_lnum_t id = 0; id < 3; id++)
        vagaus(i, id) = 0.0;
    }
  }

  if (compute_br_gaus) {

    /* -> Stochastic draws */
    if (nor == 1) {
      if (rv_pre != nullptr) {
        const cs_real_t *_rv_br
          = rv_pre + ((compute_vagaus) ? 3 * n_vagaus : 0);
        for (cs_lnum_t id = 0; id < 6; id++)
          br_gaus[id] = _rv_br[id];
      }
      else
        cs_random_normal(6, (cs_real_t*)br_gaus);
      if (cs_glob_lagr_time_scheme->t_order== 2) {
        /* Save br_gaus */
        cs_real_t *_br_gaus = p_set.attr_real_ptr(p_id, CS_LAGR_BR_GAUSS);
        for (cs_lnum_t id = 0; id < 6; id++)
          _br_gaus[id] = br_gaus[id];
      }
    }
    else {
      /* Get previously drawn _br_gaus */
      cs_real_t *_br_gaus = p_set.attr_real_ptr(p_id, CS_LAGR_BR_GAUSS);
      for(int id = 0; id < 6; id++)
        br_gaus[id] = _br_gaus[id];
    }
  }
  else {
    for(int id = 0; id < 6; id++)
      br_gaus[id] = 0.;
  }

}

/*----------------------------------------------------------------------------
 * Decide whether particle loops run on device at the current time step.
 *
 * With particle loops on device, they remain on host if the (global)
 * number of particles is below device_min_particles, or, with the
 * deposition model, if the fraction of particles in the near-wall region
 * (near-wall sub-model on host) exceeds device_max_near_wall_fraction.
 * Particle data is on host at this stage.
 *
 * parameters:
 *   p_set  <-- particle set
 *
 * returns:
 *   true if particle loops run on device
 *----------------------------------------------------------------------------*/

static bool
_decide_loops_on_device(const cs_lagr_particle_set_t  &p_set)
{
  const cs_lagr_time_scheme_t *ts = cs_glob_lagr_time_scheme;

  if (ts->particles_on_device <= 0)
    return false;

  cs_gnum_t counts[2] = {(cs_gnum_t)p_set.n_particles, 0};

  if (cs_glob_lagr_model->deposition > 0) {
    for (cs_lnum_t p_id = 0; p_id < p_set.n_particles; p_id++) {
      const cs_lnum_t face_id
        = p_set.attr_lnum(p_id, CS_LAGR_NEIGHBOR_FACE_ID);
      const cs_real_t yplus = p_set.attr_real(p_id, CS_LAGR_YPLUS);
      const int depo_flags
        = p_set.flag(p_id, CS_LAGR_PART_DEPOSITION_FLAGS);
      if (face_id > -1 && (yplus <= 100.0 || depo_flags != 0))
        counts[1] += 1;
    }
  }

  cs_parall_counter(counts, 2);

  if (counts[0] < ts->device_min_particles)
    return false;

  if (   cs_glob_lagr_model->deposition > 0
      &&   (double)counts[1]
         > ts->device_max_near_wall_fraction * (double)counts[0])
    return false;

  return true;
}

/*----------------------------------------------------------------------------
 * Initialize the random stream used by the sub-models of the SDE
 * integration of a particle (deposition, adhesion, molecular diffusion).
 *
 * With particle loops on device, draws are stateless, so that the results
 * do not depend on where and in which order particles are processed;
 * otherwise, the global generator is used.
 *
 * parameters:
 *   rs                    --> random stream
 *   p_id                  <-- particle id
 *   displacement_step_id  <-- displacement step in current time step
 *                             (offset by 1 << 16 for the 2nd order
 *                             correction step)
 *
 * returns:
 *   pointer to the random stream, or nullptr (global generator)
 *----------------------------------------------------------------------------*/

static inline cs_random_stream_t *
_sde_random_stream(cs_random_stream_t  *rs,
                   cs_lnum_t            p_id,
                   int                  displacement_step_id)
{
  if (cs_glob_lagr_time_scheme->particles_on_device <= 0)
    return nullptr;

  cs_random_stream_init(rs,
                        cs::max(cs_glob_rank_id, 0),
                        _SDE_RS_KEY,
                        cs_glob_time_step->nt_cur,
                        p_id,
                        displacement_step_id);
  return rs;
}

/*----------------------------------------------------------------------------
 * Integrate SDEs associated to a particle
 *
 * parameters:
 *   sde_ctx         <-- SDE context
 *   p_set           <-> ref to particle set
 *   p_id            <-- particle index in set
 *   rs              <-> random stream of sub-models, or nullptr (global
 *                       generator)
 *   nor             <-- current step id (for 2nd order scheme)
 *   dt_part         <-- remaining time step associated to the particle
 *   taup            <-- dynamic characteristic time
 *   tlag            <-- fluid characteristic time
 *   piil            <-- term in integration of U-P SDEs
 *   force_p         <-- forces per mass unit on particles (m/s^2)
 *   bx              <-- turbulence characteristics
 *   tempct          <-- thermal characteristic time
 *   tsfext          --> info for return coupling source terms
 *   vislen          <-- nu/u* = y/y+
 *   beta            <-- proportional to the gradient of T_lag
 *   vagaus          <-- gaussian random variables
 *   br_gaus         <-- gaussian random variables
 *   cpgd1           <-> devolatilization term 1
 *   cpgd2           <-> devolatilization term 2
 *   cpght           <-> term for heterogeneous combustion (coal with thermal
 *                       return coupling)
 *   n_new_particles         <--
 *   loc_rebound     <-- save if a specific treatment occured during
 *                       this sub-iteration for cell_wise_integ == 1

 *----------------------------------------------------------------------------*/

static void
_integ_particle_quantities(const cs_lagr_sde_context_t     &sde_ctx,
                           cs_lagr_particle_set_t          &p_set,
                           cs_lnum_t                        p_id,
                           cs_random_stream_t              *rs,
                           int                              nor,
                           cs_real_t                        dt_part,
                           const cs_array<cs_real_t>&       taup,
                           const cs_array_2d<cs_real_t>&    tlag,
                           const cs_array_2d<cs_real_t>&    piil,
                           const cs_real_3_t                force_p,
                           const cs_array_3d<cs_real_t>&    bx,
                           cs_real_2_t                      tempct,
                           cs_real_t                       *tsfext,
                           const cs_real_t                  vislen[],
                           const cs_real_3_t                beta,
                           cs_array_2d<cs_real_t>&          vagaus,
                           cs_real_6_t                      br_gaus,
                           cs_real_t                       *cpgd1,
                           cs_real_t                       *cpgd2,
                           cs_real_t                       *cpght,
                           cs_lnum_t                       *n_new_particles,
                           bool                             loc_rebound)
{
  const cs_lagr_model_t *lagr_model = cs_glob_lagr_model;
  cs_lagr_extra_module_t *extra = cs_get_lagr_extra_module();
  cs_real_t dtp = cs_glob_lagr_time_step->dtp;

  assert(dt_part >= 0.);

  /* test whether a correction step should occur when using second order scheme
   * no correction if a specific treatment as occured at a face during the
   * trajectography step */
  if (   nor == 2
      && (   (cs_glob_lagr_time_scheme->cell_wise_integ == 1 && loc_rebound)
          || (    cs_glob_lagr_time_scheme->cell_wise_integ == 0
               && p_set.attr_lnum(p_id, CS_LAGR_REBOUND_ID) == 0)))
    return;

  if (    !p_set.flag(p_id, CS_LAGR_PART_FIXED)
      &&  (  p_set.residence_time(p_id)
                  > 1.e-12 * dtp
           || cs_glob_lagr_time_scheme->cell_wise_integ == 1)) {

    /* if imposed motion no correction of the velocities */
    if (!(   nor == 2
          && p_set.flag(p_id, CS_LAGR_PART_IMPOSED_MOTION)))
      /* Integration of SDEs: position, fluid and particle velocity */
      cs_lagr_sde(sde_ctx,
                  p_set,
                  p_id,
                  rs,
                  dt_part,
                  nor,
                  taup,
                  tlag,
                  piil,
                  bx,
                  tsfext,
                  force_p,
                  vislen,
                  beta,
                  vagaus,
                  br_gaus,
                  n_new_particles);

    /* Molecular diffusion of particle positions (first order scheme only,
       draws from the random stream of sub-models) */
    if (   sde_ctx.molecular_diffusion
        && nor == 1
        && !p_set.flag(p_id, CS_LAGR_PART_IMPOSED_MOTION)) {
      cs_real_t xi[3];
      cs_random_normal(rs, 3, xi);
      cs::lagr::sde_molecular_diffusion(sde_ctx, p_set.view(), p_id,
                                        dt_part, xi);
    }

    /* Integration of SDEs for orientation of spheroids without inertia */
    int iprev;
    if (nor == 1)
      /* Use fields at previous time step    */
      iprev = 1;
    else
      /* Use fields at current time step     */
      iprev = 0;
    if (lagr_model->shape == CS_LAGR_SHAPE_SPHEROID_STOC_MODEL) {

      cs_lagr_orientation_dyn_spheroids(p_id,
                                        iprev,
                                        dt_part,
                                        (const cs_real_33_t *)extra->grad_vel);
    }
    /* Integration of Jeffrey equations for ellipsoids */
    else if (lagr_model->shape == CS_LAGR_SHAPE_SPHEROID_JEFFERY_MODEL) {
      cs_lagr_orientation_dyn_jeffery(p_id,
                                      iprev,
                                      dt_part,
                                      (const cs_real_33_t *)extra->grad_vel);
    }
  }

  /* Integration of SDE related to physical models */
  if (lagr_model->physical_model != CS_LAGR_PHYS_OFF)
    cs_lagr_sde_model(p_set, p_id, dt_part, nor, tempct, cpgd1, cpgd2, cpght);

  /* Integration of additional user variables
     -----------------------------------------*/

  if (cs_glob_lagr_model->n_user_variables > 0)
    cs_user_lagr_sde(dt_part, p_id, taup.data(), tlag.data<cs_real_3_t>(),
                     tempct, nor);
}

/*----------------------------------------------------------------------------
 * Handle particles moving to internal deposition face
 *
 * parameters:
 *   p_set                         <-- particle set
 *   p_id                          <-- particle id
 *   face_id                       <-- index of the treated face
 *   rel_disp_intersect            <-- used to compute the intersection of the
 *                                     trajectory and the face
 *   next_location                 <--> next position in the trajectography
 *   specific_face_interaction     <--> true if specific interaction at face
 *
 * returns:
 *   particle state
 *----------------------------------------------------------------------------*/

static cs_lagr_tracking_state_t
_internal_treatment(cs_lagr_particle_set_t  &p_set,
                    cs_lnum_t                p_id,
                    cs_lnum_t                face_id,
                    double                   rel_disp_intersect,
                    cs_real_t                next_location[],
                    bool                    *specific_face_interaction)
{
  cs_lagr_extra_module_t *extra_i = cs_get_lagr_extra_module();
  cs_lagr_extra_module_t *extra = extra_i;
  int n_phases = extra->n_phases;

  cs_lagr_tracking_state_t  particle_state = CS_LAGR_PART_TO_SYNC;

  cs_lagr_internal_condition_t *internal_conditions
    = cs_glob_lagr_internal_conditions;

  const cs_mesh_quantities_t  *fvq = cs_glob_mesh_quantities;
  const double bc_epsilon = 1.e-6;

  cs_real_t  disp[3], intersect_pt[3];
  const cs_mesh_t  *mesh = cs_glob_mesh;

  cs_lagr_tracking_info_t *p_info = _tracking_info(p_set, p_id);

  cs_real_t  *particle_coord
    = p_set.coords(p_id);
  cs_real_t  *particle_velocity
    = p_set.velocity(p_id);
  cs_real_t  *particle_velocity_seen
    = p_set.velocity_seen(p_id);

  cs_real_t particle_stat_weight
    = p_set.stat_weight(p_id);
  cs_real_t particle_mass
    = p_set.mass(p_id);

  cs_lnum_t cell_id
    = p_set.cell_id(p_id);

  /* In most cases, we just have to stop the integration at the face */

  if (   internal_conditions == nullptr
      || internal_conditions->i_face_zone_id[face_id] < 0) {
    if(cs_glob_lagr_time_scheme->cell_wise_integ > 0) {

      cs_lnum_t  c_id1 = mesh->i_face_cells[face_id][0];
      cs_lnum_t  c_id2 = mesh->i_face_cells[face_id][1];

      for (int k = 0; k < 3; k++)
        disp[k] = next_location[k] - p_info->start_coords[k];

      for (int k = 0; k < 3; k++)
        intersect_pt[k] = disp[k] * rel_disp_intersect + p_info->start_coords[k];

      cs_real_t *cell_cen;
      if (cell_id == c_id1)
        cell_cen = fvq->cell_cen[c_id2];
      else
        cell_cen = fvq->cell_cen[c_id1];

      cs_real_3_t vect_cen;
      for (int k = 0; k < 3; k++) {
        vect_cen[k] = (cell_cen[k] - intersect_pt[k]);
        p_info->start_coords[k] =   intersect_pt[k] + bc_epsilon * vect_cen[k];
      }
    }
    return particle_state;
  }

  /* Now, we know we have some specific interactions to handle */

  *specific_face_interaction = true;
  /* FIXME GB set CS_LAGR_REBOUND_ID, 0 */

  assert(internal_conditions != nullptr);

  const cs_nreal_t *face_norm = fvq->i_face_u_normal[face_id];

  const cs_real_t  *cell_vol = cs_glob_mesh_quantities->cell_vol;
  CS_NO_WARN_IF_UNUSED(cell_vol);

  for (int k = 0; k < 3; k++)
    disp[k] = next_location[k] - p_info->start_coords[k];

  assert(! (fabs(disp[0]/cbrt(cell_vol[cell_id])) < 1e-15 &&
            fabs(disp[1]/cbrt(cell_vol[cell_id])) < 1e-15 &&
            fabs(disp[2]/cbrt(cell_vol[cell_id])) < 1e-15));

  for (int k = 0; k < 3; k++)
    intersect_pt[k] = disp[k] * rel_disp_intersect + p_info->start_coords[k];

  if (   internal_conditions->i_face_zone_id[face_id] == CS_LAGR_OUTLET
           || internal_conditions->i_face_zone_id[face_id] == CS_LAGR_INLET) {

    particle_state = CS_LAGR_PART_OUT;
    p_info->tracking_step_id = CS_LAGR_TRACK_STEP_COMPLETED;

    if (cs_glob_lagr_time_scheme->cell_wise_integ == 1)
      p_set.remaining_integ_time(p_id) = -1.;

    for (int k = 0; k < 3; k++)
      particle_coord[k] = intersect_pt[k];
  }
  else if (internal_conditions->i_face_zone_id[face_id] == CS_LAGR_DEPO_DLVO) {

    cs_real_t particle_diameter
      = p_set.diameter(p_id);

    cs_real_t uxn = particle_velocity[0] * face_norm[0];
    cs_real_t vyn = particle_velocity[1] * face_norm[1];
    cs_real_t wzn = particle_velocity[2] * face_norm[2];

    cs_real_t energ = 0.5 * particle_mass * (uxn+vyn+wzn) * (uxn+vyn+wzn);

    /* No energy barrier yet for internal deposition */
    cs_real_t  energt = 0.;

     /* Deposition criterion: E_kin > E_barr */
    if (energ >= energt * 0.5 * particle_diameter) {

      cs_real_t *cell_cen = fvq->cell_cen[cell_id];
      cs_real_3_t vect_cen;
      for (int k = 0; k < 3; k++)
        vect_cen[k] = (cell_cen[k] - intersect_pt[k]);

      for (int k = 0; k < 3; k++) {
        particle_velocity[k] = 0.0;
      }
      /* Force the particle on the intersection but in the original cell */
      for (int k = 0; k < 3; k++) {
        next_location[k] = intersect_pt[k] + bc_epsilon * vect_cen[k];
        particle_coord[k] = next_location[k];
        for (int phase_id = 0; phase_id < n_phases; phase_id++)
          particle_velocity_seen[3 * phase_id + k] = 0.0;
      }

      /* The particle is not treated yet: the motion is now imposed */
      p_set.set_flag(p_id, CS_LAGR_PART_IMPOSED_MOTION);

      /* Specific treatment in case of particle resuspension modeling */

      particle_state = CS_LAGR_PART_TREATED;
      p_info->tracking_step_id = CS_LAGR_TRACK_STEP_COMPLETED;
      if (cs_glob_lagr_time_scheme->cell_wise_integ == 1)
        p_set.remaining_integ_time(p_id) = -1.;

      p_set.n_part_dep += 1;
      p_set.weight_dep += particle_stat_weight;

    }
  }
  else if (internal_conditions->i_face_zone_id[face_id] == CS_LAGR_BC_USER) {
    cs_lagr_user_internal_interaction(p_set,
                                      p_id,
                                      face_id,
                                      face_norm,
                                      intersect_pt,
                                      rel_disp_intersect,
                                      &particle_state);

  /* FIXME: JBORD* (user-defined boundary condition) not yet implemented
   nor defined by a macro */
  }
  else
    bft_error(__FILE__, __LINE__, 0,
              _(" Internal condition %d not recognized.\n"),
              internal_conditions->i_face_zone_id[face_id]);

  /* TODO internal face events ?... */

  return particle_state;
}

/*----------------------------------------------------------------------------
 * Add event when particle rolls off an interior face
 *
 * parameters:
 *   p_set  <-- pointer to particle set
 *   events     <-> events structure
 *   p_id       <-- particle id
 *   b_face_id  <-- associated boundary face id
 *----------------------------------------------------------------------------*/

static void
_roll_off_event(cs_lagr_particle_set_t    &p_set,
                cs_lagr_event_set_t       *events,
                cs_lnum_t                  p_id,
                cs_lnum_t                  b_face_id)
{
  /* Get event id, flushing events if necessary */

  cs_lnum_t event_id = events->n_events;
  if (event_id >= events->n_events_max) {
    cs_lagr_stat_update_event(events,
                              CS_LAGR_STAT_GROUP_TRACKING_EVENT);
    events->n_events = 0;
    event_id = 0;
  }
  events->n_events += 1;

  /* Now set event values */

  cs_lagr_event_init_from_particle(events, &p_set, event_id, p_id);

  cs_lagr_events_set_lnum(events,
                          event_id,
                          CS_LAGR_E_FACE_ID,
                          b_face_id);

  cs_real_t *p_vel =
    p_set.velocity(p_id);
  cs_real_t *e_vel_post =
    cs_lagr_events_attr_get_ptr<cs_real_t>(events, event_id,
                                           CS_LAGR_E_VELOCITY);
  for (int k = 0; k < 3; k++)
    e_vel_post[k] = p_vel[k];

  cs_lnum_t *e_flag = cs_lagr_events_attr_get_ptr<cs_lnum_t>(events,
                                                             event_id,
                                                             CS_LAGR_E_FLAG);
  *e_flag = *e_flag | CS_EVENT_ROLL_OFF;
}

/*----------------------------------------------------------------------------
 * Update the per-zone flow rate measures with a particle exiting the
 * domain or depositing.
 *
 * parameters:
 *   p_set   <-- particle set
 *   p_id    <-- particle id
 *   b_z_id  <-- boundary zone id of the matching face
 *----------------------------------------------------------------------------*/

static void
_exit_flow_rate(const cs_lagr_particle_set_t  &p_set,
                cs_lnum_t                      p_id,
                int                            b_z_id)
{
  cs_lagr_zone_data_t  *bdy_conditions = cs_lagr_get_boundary_conditions();

  const cs_real_t particle_stat_weight = p_set.stat_weight(p_id);
  const int n_stats = cs_glob_lagr_model->n_stat_classes + 1;

  cs_real_t fr =   particle_stat_weight
                 * p_set.mass(p_id);

  bdy_conditions->particle_mass_balance[b_z_id*n_stats] -= fr;

  if (n_stats > 1) {
    int class_id
      = p_set.attr_lnum(p_id, CS_LAGR_STAT_CLASS);
    if (class_id > 0 && class_id < n_stats)
      bdy_conditions->particle_mass_balance[  b_z_id*n_stats
                                            + class_id] -= fr;
  }

  if (bdy_conditions->particle_heat_flow != nullptr) {
    cs_real_t hf =   particle_stat_weight
      * p_set.mass(p_id)
      * p_set.attr_real(p_id, CS_LAGR_TEMPERATURE)
      * p_set.attr_real(p_id, CS_LAGR_CP);
    bdy_conditions->particle_heat_flow[b_z_id*n_stats] -= hf;

    if (n_stats > 1) {
      int class_id
        = p_set.attr_lnum(p_id, CS_LAGR_STAT_CLASS);
      if (class_id > 0 && class_id < n_stats)
        bdy_conditions->particle_heat_flow[b_z_id*n_stats + class_id] -= hf;
    }
  }
}

/*----------------------------------------------------------------------------
 * Update the per-zone flow rate measures with the particles which exited
 * the domain during the current displacement step (in particle order, as
 * when updated at the boundary treatment).
 *
 * parameters:
 *   p_set           <-- particle set
 *   particle_range  <-- start and past-the-end ids of tracked particles
 *----------------------------------------------------------------------------*/

static void
_exit_flow_rate_update(const cs_lagr_particle_set_t  &p_set,
                       const cs_lnum_t                particle_range[2])
{
  if (_exit_zone == nullptr)
    return;

  const cs_lnum_t p_e = cs::min(particle_range[1], _exit_zone_size);
  for (cs_lnum_t p_id = particle_range[0]; p_id < p_e; p_id++) {
    if (_exit_zone[p_id] > -1)
      _exit_flow_rate(p_set, p_id, _exit_zone[p_id]);
  }
}

/*----------------------------------------------------------------------------
 * Handle particles moving to boundary
 *
 * parameters:
 *   p_set              <-- ref to particle set
 *   events             <-> events structure
 *   p_id               <-- particle id
 *   face_id            <-- boundary face id
 *   face_norm          <-- unit face (or face subdivision) normal
 *   rel_disp_intersect <-- relative distance (in [0, 1]) of the intersection
 *                          point with the face relative to the initial
 *                           trajectory segment
 *   b_z_id             <-- boundary zone id of the matching face
 *
 * returns:
 *   particle state
 *----------------------------------------------------------------------------*/

static cs_lagr_tracking_state_t
_boundary_treatment(cs_lagr_particle_set_t    &p_set,
                    cs_lagr_event_set_t       *events,
                    cs_lnum_t                  p_id,
                    cs_lnum_t                  face_id,
                    cs_real_t                 *face_norm,
                    double                     rel_disp_intersect,
                    int                        b_z_id)
{
  cs_lagr_extra_module_t *extra_i = cs_get_lagr_extra_module();
  cs_lagr_extra_module_t *extra = extra_i;
  int n_phases = extra->n_phases;

  const cs_mesh_t  *mesh = cs_glob_mesh;
  const double pi = cs_math_pi;
  const double bc_epsilon = 1.e-6;

  const cs_lagr_attribute_map_t  *p_am = p_set.p_am;

  cs_lnum_t n_b_faces = mesh->n_b_faces;

  cs_real_t  tmp;
  cs_real_t  disp[3], intersect_pt[3];

  int  event_flag = 0;

  cs_lagr_tracking_state_t  particle_state = CS_LAGR_PART_TO_SYNC;

  cs_lagr_boundary_interactions_t  *bdy_interactions
    = cs_glob_lagr_boundary_interactions;

  cs_real_t  energt = 0.;
  cs_lnum_t  contact_number = 0;
  cs_real_t  *surface_coverage = nullptr;
  cs_real_t* deposit_height_mean = nullptr;
  cs_real_t* deposit_height_var = nullptr;
  cs_real_t* deposit_diameter_sum = nullptr;

  cs_lagr_tracking_info_t *p_info = _tracking_info(p_set, p_id);

  cs_real_t *particle_coord
    = p_set.coords(p_id);
  cs_real_t *particle_velocity
    = p_set.velocity(p_id);
  cs_real_t *particle_velocity_seen
    = p_set.velocity_seen(p_id);

  cs_real_t particle_stat_weight
    = p_set.stat_weight(p_id);
  cs_real_t particle_mass
    = p_set.mass(p_id);

  const cs_mesh_quantities_t  *fvq = cs_glob_mesh_quantities;

  const char b_type = cs_glob_lagr_boundary_conditions->elt_type[face_id];

  const cs_real_t *target_loc
    = (p_info->tracking_step_id == CS_LAGR_TRACK_STEP_VIRTUAL_PARTNER)
    ? p_info->end_coords
    : particle_coord;

  for (int k = 0; k < 3; k++)
    disp[k] = target_loc[k] - p_info->start_coords[k];

  cs_real_t face_area  = fvq->b_face_surf[face_id];

  cs_lnum_t  cell_id
    = p_set.cell_id(p_id);
  const cs_real_t  *cell_vol = cs_glob_mesh_quantities->cell_vol;
  CS_NO_WARN_IF_UNUSED(cell_vol);

  assert(! (fabs(disp[0]/cbrt(cell_vol[cell_id])) < 1e-15 &&
            fabs(disp[1]/cbrt(cell_vol[cell_id])) < 1e-15 &&
            fabs(disp[2]/cbrt(cell_vol[cell_id])) < 1e-15));

  for (int k = 0; k < 3; k++)
    intersect_pt[k] = disp[k] * rel_disp_intersect + p_info->start_coords[k];

  /* Specular rebound face reached by the virtual partner after a non-zero
     displacement: no interaction of the stochastic particle itself */

  const bool vp_rebound_only
    =    (b_type == CS_LAGR_REBOUND || b_type == CS_LAGR_SYM)
      && p_info->tracking_step_id == CS_LAGR_TRACK_STEP_VIRTUAL_PARTNER
      && rel_disp_intersect > 0.;

  /* Cancel events for symmetry boundary, as it is not a "true" boundary,
     and for the virtual partner only */

  if (b_type == CS_LAGR_SYM || vp_rebound_only)
    events = nullptr;

  /* Generate event */

  int event_id = -1;

  if (events != nullptr) {

    event_id = events->n_events;
    if (event_id >= events->n_events_max) {
      /* flush events */
      cs_lagr_stat_update_event(events,
                                CS_LAGR_STAT_GROUP_TRACKING_EVENT);
      events->n_events = 0;
      event_id = 0;
    }

    cs_lagr_event_init_from_particle(events, &p_set, event_id, p_id);

    cs_lagr_events_set_lnum(events,
                            event_id,
                            CS_LAGR_E_FACE_ID,
                            face_id);

    cs_real_t *e_coords
      = cs_lagr_events_attr_get_ptr<cs_real_t>(events,
                                               event_id,
                                    (cs_lagr_event_attribute_t)CS_LAGR_COORDS);
    for (int k = 0; k < 3; k++)
      e_coords[k] = intersect_pt[k];

  }

  if (   b_type == CS_LAGR_OUTLET
      || b_type == CS_LAGR_INLET
      || b_type == CS_LAGR_DEPO1) {

    particle_state = CS_LAGR_PART_OUT;
    p_info->tracking_step_id = CS_LAGR_TRACK_STEP_COMPLETED;
    if (cs_glob_lagr_time_scheme->cell_wise_integ == 1)
      p_set.remaining_integ_time(p_id) = -1.;

    if (b_type == CS_LAGR_DEPO1) {
      p_set.n_part_dep += 1;
      p_set.weight_dep += particle_stat_weight;
      p_set.set_flag(p_id, CS_LAGR_PART_DEPOSITED);
      event_flag = event_flag | CS_EVENT_DEPOSITION;
    }
    else
      event_flag = event_flag | CS_EVENT_OUTFLOW;

    for (int k = 0; k < 3; k++)
      particle_coord[k] = intersect_pt[k];
  }

  else if (b_type == CS_LAGR_DEPO2) {

    p_info->tracking_step_id = CS_LAGR_TRACK_STEP_COMPLETED;
    if (cs_glob_lagr_time_scheme->cell_wise_integ == 1)
      p_set.remaining_integ_time(p_id) = -1.;
    cs_real_t *cell_cen = fvq->cell_cen[cell_id];
    cs_real_3_t vect_cen;
    for (int k = 0; k < 3; k++) {
      vect_cen[k] = (cell_cen[k] - intersect_pt[k]);
      particle_velocity[k] = 0.0;
      particle_coord[k] = intersect_pt[k] + bc_epsilon * vect_cen[k];
    }

    p_set.n_part_dep += 1;
    p_set.weight_dep += particle_stat_weight;

    /* Specific treatment in case of particle resuspension modeling */

    p_set.set_flag(p_id, CS_LAGR_PART_DEPOSITED);

    if (cs_glob_lagr_model->resuspension == 0) {

      for (int k = 0; k < 3; k++)
        for (int phase_id = 0; phase_id < n_phases; phase_id++)
          particle_velocity_seen[3 * phase_id + k] = 0.0;

      p_set.set_flag(p_id, CS_LAGR_PART_FIXED);
      particle_state = CS_LAGR_PART_STUCK;
      if (cs_glob_lagr_time_scheme->cell_wise_integ == 1)
        p_set.remaining_integ_time(p_id) = -1.;
      p_info->tracking_step_id = CS_LAGR_TRACK_STEP_COMPLETED;

    }
    else {
      particle_state = CS_LAGR_PART_TREATED;
      if (cs_glob_lagr_time_scheme->cell_wise_integ == 1)
        p_set.remaining_integ_time(p_id) = -1.;
      p_info->tracking_step_id = CS_LAGR_TRACK_STEP_COMPLETED;
    }

    event_flag = event_flag | CS_EVENT_DEPOSITION;

  }

  else if (b_type == CS_LAGR_DEPO_DLVO) {

    cs_real_t particle_diameter
      = p_set.diameter(p_id);

    cs_real_t uxn = particle_velocity[0] * face_norm[0];
    cs_real_t vyn = particle_velocity[1] * face_norm[1];
    cs_real_t wzn = particle_velocity[2] * face_norm[2];

    cs_real_t energ = 0.5 * particle_mass * (uxn+vyn+wzn) * (uxn+vyn+wzn);
    cs_real_t min_porosity;
    cs_real_t limit;

    if (cs_glob_lagr_model->clogging) {

      /* If the clogging modeling is activated,                 */
      /* computation of the number of particles in contact with */
      /* the depositing particle                                */

      surface_coverage = &bound_stat[  bdy_interactions->iscovc * n_b_faces
                                     + face_id];
      deposit_height_mean = &bound_stat[  bdy_interactions->ihdepm * n_b_faces
                                        + face_id];
      deposit_height_var = &bound_stat[  bdy_interactions->ihdepv * n_b_faces
                                       + face_id];
      deposit_diameter_sum = &bound_stat[bdy_interactions->ihsum * n_b_faces
                                         + face_id];

      contact_number = cs_lagr_clogging_barrier(p_set,
                                                p_id,
                                                face_id,
                                                &energt,
                                                surface_coverage,
                                                &limit,
                                                &min_porosity);

      if (contact_number == 0 && cs_glob_lagr_model->roughness > 0) {
        cs_lagr_roughness_barrier(p_set,
                                  p_id,
                                  face_id,
                                  &energt);
      }
    }
    else {

      if (cs_glob_lagr_model->roughness > 0)
        cs_lagr_roughness_barrier(p_set,
                                  p_id,
                                  face_id,
                                  &energt);

      else if (cs_glob_lagr_model->roughness == 0) {
        cs_lagr_barrier(p_set,
                        p_id,
                        face_id,
                        &energt);
      }

    }

     /* Deposition criterion: E_kin > E_barr */
    if (energ > energt * 0.5 * particle_diameter) {

      p_info->tracking_step_id = CS_LAGR_TRACK_STEP_COMPLETED;
      if (cs_glob_lagr_time_scheme->cell_wise_integ == 1)
        p_set.remaining_integ_time(p_id) = -1.;
      cs_real_t *cell_cen = fvq->cell_cen[cell_id];
      cs_real_3_t vect_cen;
      for (int k = 0; k < 3; k++)
        vect_cen[k] = (cell_cen[k] - intersect_pt[k]);

      /* The particle deposits*/
      if (!cs_glob_lagr_model->clogging && !cs_glob_lagr_model->resuspension) {
        p_set.set_flag(p_id, CS_LAGR_PART_DEPOSITED);

        p_set.n_part_dep += 1;
        p_set.weight_dep += particle_stat_weight;

        p_set.set_flag(p_id, CS_LAGR_PART_FIXED);
        particle_state = CS_LAGR_PART_STUCK;
        if (cs_glob_lagr_time_scheme->cell_wise_integ == 1)
          p_set.remaining_integ_time(p_id) = -1.;
        p_info->tracking_step_id = CS_LAGR_TRACK_STEP_COMPLETED;
      }

      if (!cs_glob_lagr_model->clogging && cs_glob_lagr_model->resuspension > 0) {

        p_set.set_flag(p_id, CS_LAGR_PART_DEPOSITED);

        /* The particle is replaced towards the cell center
         * (and not using the normal vector face_norm)
         * to avoid problems where the replacement is out of the cell.
         * This is valid only for star-shaped cells !!! */
        for (int k = 0; k < 3; k++) {
          particle_velocity[k] = 0.0;
          particle_coord[k] = intersect_pt[k] + bc_epsilon * vect_cen[k];
        }
        p_set.n_part_dep += 1;
        p_set.weight_dep += particle_stat_weight;
        particle_state = CS_LAGR_PART_TREATED;
        if (cs_glob_lagr_time_scheme->cell_wise_integ == 1)
          p_set.remaining_integ_time(p_id) = -1.;
        p_info->tracking_step_id = CS_LAGR_TRACK_STEP_COMPLETED;
      }

      if (cs_glob_lagr_model->clogging) {

        bound_stat[bdy_interactions->inclgt
                   * n_b_faces + face_id] += particle_stat_weight;
        *deposit_diameter_sum += particle_diameter;

        cs_real_t particle_height = particle_diameter;
        if (p_set.p_am->count[0][CS_LAGR_HEIGHT] > 0)
          particle_height = p_set.attr_real(p_id, CS_LAGR_HEIGHT);

        cs_real_t depositing_radius = particle_diameter * 0.5;

        if (contact_number == 0) {

          /* The surface coverage increases if the particle
             has deposited on a naked surface */

          *surface_coverage += (pi * pow(depositing_radius,2))
                               *  particle_stat_weight / face_area;

          *deposit_height_mean +=   particle_height* pi * pow(depositing_radius,2)
                                 *  particle_stat_weight / face_area;
          *deposit_height_var +=   pow(particle_height * pi
                                 * particle_stat_weight / face_area, 2)
                                 * pow(depositing_radius,4);

          bound_stat[bdy_interactions->inclg
                     * n_b_faces + face_id] += particle_stat_weight;

          /* The particle is replaced towards the cell center
           * (and not using the normal vector face_norm)
           * to avoid problems where the replacement is out of the cell.
           * This is valid only for star-shaped cells !!! */
          for (int k = 0; k < 3; k++) {
            particle_coord[k] = intersect_pt[k] + bc_epsilon * vect_cen[k];
            particle_velocity[k] = 0.0;
            for (int phase_id = 0; phase_id < n_phases; phase_id++)
              particle_velocity_seen[3 * phase_id + k] = 0.0;
          }

          p_set.set_flag(p_id, CS_LAGR_PART_DEPOSITED);
          p_set.attr_lnum(p_id, CS_LAGR_NEIGHBOR_FACE_ID) = face_id;

          p_set.n_part_dep += 1;
          p_set.weight_dep += particle_stat_weight;
          particle_state = CS_LAGR_PART_TREATED;
          if (cs_glob_lagr_time_scheme->cell_wise_integ == 1)
            p_set.remaining_integ_time(p_id) = -1.;
          p_info->tracking_step_id = CS_LAGR_TRACK_STEP_COMPLETED;
        }
        else {
          cs_lnum_t cur_p_id = 0;
          cs_real_t random = -1;
          cs_real_t scov_cdf;

          /* We choose randomly a deposited particle to interact
             with the depositing one (according to the relative surface coverage
             of each class of particles) */

          cs_random_uniform(1, &random);
          cs_real_t scov_rand =  (random * (*surface_coverage));

          scov_cdf = 0.;

          for (cs_lnum_t i = 0; i < p_set.n_particles; i++) {

            /* FIXME wrong test (don't know what the intent was,
               but compiler warns result may not be as intended)

               was:

               if (CS_LAGR_PART_TREATED
                   <= _get_tracking_info(p_set, i)->state
                   <= CS_LAGR_PART_TO_SYNC)
                 continue;

               evaluates to expression below:
            */

            if (  CS_LAGR_PART_TREATED
                > _get_tracking_info(p_set, i)->state)
              continue;

            cur_p_id = i;

            cs_lnum_t cur_part_flag
              = p_set.attr_lnum(cur_p_id, CS_LAGR_P_FLAG);

            cs_lnum_t cur_part_close_face_id
              = p_set.attr_lnum(cur_p_id, CS_LAGR_NEIGHBOR_FACE_ID);

            cs_real_t cur_part_stat_weight
              = p_set.stat_weight(cur_p_id);

            cs_real_t cur_part_diameter
              = p_set.diameter(cur_p_id);

            if (   (cur_part_flag & CS_LAGR_PART_DEPOSITED)
                && (cur_part_close_face_id == face_id)) {
              scov_cdf +=   (pi * cs_math_pow2(cur_part_diameter) / 4.)
                          *  cur_part_stat_weight / face_area;
              if (scov_cdf >= scov_rand)
                break;
            }
          }

          cs_lnum_t cur_part_close_face_id
            = p_set.attr_lnum(cur_p_id, CS_LAGR_NEIGHBOR_FACE_ID);

          cs_lnum_t particle_close_face_id
            = p_set.attr_lnum(p_id, CS_LAGR_NEIGHBOR_FACE_ID);

          if (cur_part_close_face_id != face_id) {
            bft_error(__FILE__, __LINE__, 0,
                      _(" Error in %s: in the face number %ld \n"
                        "no deposited particle found to form a cluster \n"
                        "using the surface coverage %e (scov_cdf %e) \n"
                        "The particle used thus belongs to another face (%ld) \n"),
                      __func__,
                      (long)particle_close_face_id, *surface_coverage,
                      scov_cdf, (long)cur_part_close_face_id);
          }

          /* The depositing particle is merged with the existing one */
          /* Statistical weight obtained conserving weight*mass*/
          cs_real_t cur_part_stat_weight
            = p_set.stat_weight(cur_p_id);

          cs_real_t cur_part_mass
            = p_set.mass(cur_p_id);

          cs_real_t cur_part_diameter
            = p_set.diameter(cur_p_id);

          cs_real_t cur_part_height = cur_part_diameter;
          if (p_set.p_am->count[0][CS_LAGR_HEIGHT] > 0)
            cur_part_height = p_set.attr_real(cur_p_id, CS_LAGR_HEIGHT);

          cs_real_t cur_part_cluster_nb_part
            = p_set.attr_real( cur_p_id, CS_LAGR_CLUSTER_NB_PART);

          cs_real_t particle_cluster_nb_part
            = p_set.attr_real(p_id, CS_LAGR_CLUSTER_NB_PART);

          *deposit_height_mean -=   cur_part_height*pi*pow(cur_part_diameter, 2)
                                  * cur_part_stat_weight / (4.0*face_area);
          *deposit_height_var -=   pow(cur_part_height*pi
                                 * cur_part_stat_weight / (4.0*face_area), 2)
                                 * pow(cur_part_diameter, 4);

          if (*surface_coverage >= limit) {
            cur_part_height = cur_part_height
                               +  (  pow(particle_diameter, 3)
                                   / cs_math_sq(cur_part_diameter)
                                   * particle_stat_weight
                                  / cur_part_stat_weight);
            if (p_set.p_am->count[0][CS_LAGR_HEIGHT] > 0)
              p_set.attr_real(cur_p_id, CS_LAGR_HEIGHT) = cur_part_height;
          }
          else {
            *surface_coverage -= (pi * pow(cur_part_diameter,2)/4.)
              * cur_part_stat_weight / face_area;

            p_set.diameter(cur_p_id)
              = cbrt( cs_math_pow3(cur_part_diameter)
                    + cs_math_pow3(particle_diameter)
                    * particle_stat_weight
                    / cur_part_stat_weight);

            cur_part_diameter = p_set.diameter(cur_p_id);

            *surface_coverage +=   (pi * pow(cur_part_diameter,2)/4.)
                                 * cur_part_stat_weight / face_area;

            cur_part_height = cur_part_diameter;
            if (p_set.p_am->count[0][CS_LAGR_HEIGHT] > 0)
              p_set.attr_real(cur_p_id, CS_LAGR_HEIGHT) = cur_part_diameter;
          }

          p_set.mass(cur_p_id)
            = cur_part_mass + (  particle_mass
                              * particle_stat_weight
                              / cur_part_stat_weight);
          p_set.attr_real(cur_p_id, CS_LAGR_CLUSTER_NB_PART)
            = cur_part_cluster_nb_part + (  particle_cluster_nb_part
                                         * particle_stat_weight
                                         / cur_part_stat_weight);

          particle_state = CS_LAGR_PART_OUT;
          if (cs_glob_lagr_time_scheme->cell_wise_integ == 1)
            p_set.remaining_integ_time(p_id) = -1.;
          p_info->tracking_step_id = CS_LAGR_TRACK_STEP_COMPLETED;
          p_set.n_part_dep += 1;
          p_set.weight_dep += particle_stat_weight;

          if (p_set.p_am->count[0][CS_LAGR_HEIGHT] > 0)
            cur_part_height = p_set.attr_real(cur_p_id, CS_LAGR_HEIGHT);
          else
            cur_part_height = cur_part_diameter;

          *deposit_height_mean +=   cur_part_height*pi*pow(cur_part_diameter,2)
                                  * cur_part_stat_weight / (4.0*face_area);
          *deposit_height_var +=    pow(cur_part_height*pi
                                  * cur_part_stat_weight / (4.0*face_area),2)
                                  * pow(cur_part_diameter,4);
        }

      }

      event_flag = event_flag | CS_EVENT_DEPOSITION;
    }
    else {

      /*The particle does not deposit:
        It 'rebounds' on the energy barrier*/

      particle_state = CS_LAGR_PART_TO_SYNC;
      p_set.unset_flag(p_id, CS_LAGR_PART_DEPOSITION_FLAGS);

      cs_real_t *cell_cen = fvq->cell_cen[cell_id];
      cs_real_3_t vect_cen;
      for (int k = 0; k < 3; k++) {
        vect_cen[k] = (cell_cen[k] - intersect_pt[k]);
        p_info->start_coords[k] = intersect_pt[k] + bc_epsilon * vect_cen[k];
      }

      /* Modify the ending point. */

      cs_real_t *target_pt
        = (p_info->tracking_step_id == CS_LAGR_TRACK_STEP_VIRTUAL_PARTNER)
        ? p_info->end_coords
        : particle_coord;

      for (int k = 0; k < 3; k++)
        disp[k] = target_pt[k] - intersect_pt[k];

      tmp = 2. * cs_math_3_dot_product(disp, face_norm);

      for (int k = 0; k < 3; k++)
        target_pt[k] -= tmp * face_norm[k];

      /* Modify particle velocity and velocity seen */

      if (p_info->tracking_step_id != CS_LAGR_TRACK_STEP_VIRTUAL_PARTNER) {
        tmp = 2. * cs_math_3_dot_product(particle_velocity, face_norm);

        for (int k = 0; k < 3; k++)
          particle_velocity[k] -= tmp * face_norm[k];

        for (int phase_id = 0; phase_id < n_phases; phase_id++) {
          tmp = 2. * cs_math_3_dot_product(particle_velocity_seen
                                           + 3 * phase_id,
                                           face_norm);

          for (int k = 0; k < 3; k++)
            particle_velocity_seen[3 * phase_id + k] -= tmp * face_norm[k];
        }
      }

      event_flag = event_flag | CS_EVENT_REBOUND;
    }
  }

  /* Anelastic rebound */
  /* Specular rebound reached by the virtual partner after a non-zero
     displacement: the stochastic particle has not crossed the face and must
     not be reflected; it sees the rebound when it reaches the face itself
     (wall sync step). With a zero displacement, the particle lies on the
     face and leaves the domain: it is reflected below. */
  else if (vp_rebound_only) {

    particle_state = CS_LAGR_PART_TO_SYNC;

    cs_real_t *cell_cen = fvq->cell_cen[cell_id];
    for (int k = 0; k < 3; k++)
      p_info->start_coords[k] =   intersect_pt[k]
                                + bc_epsilon * (cell_cen[k] - intersect_pt[k]);
  }

  else if (b_type == CS_LAGR_REBOUND ) {

    particle_state = CS_LAGR_PART_TO_SYNC;

    cs_real_t *cell_cen = fvq->cell_cen[cell_id];
    cs_real_3_t vect_cen;
    for (int k = 0; k < 3; k++) {
      vect_cen[k] = (cell_cen[k] - intersect_pt[k]);
      p_info->start_coords[k] = intersect_pt[k] + bc_epsilon * vect_cen[k];
    }

    /* Modify the ending point. */

    for (int k = 0; k < 3; k++)
      disp[k] = particle_coord[k] - intersect_pt[k];

    tmp = 2. * cs_math_3_dot_product(disp, face_norm);

    for (int k = 0; k < 3; k++)
      particle_coord[k] -= tmp * face_norm[k];

    /* Modify particle velocity and velocity seen */

    tmp = 2. * cs_math_3_dot_product(particle_velocity, face_norm);

    for (int k = 0; k < 3; k++)
      particle_velocity[k] -= tmp * face_norm[k];

    for (int phase_id = 0; phase_id < n_phases; phase_id++) {
      tmp = 2. * cs_math_3_dot_product(particle_velocity_seen + 3 * phase_id,
                                       face_norm);

      /* Wall-resolved computation: R.n / R_nn is singular at the wall
         (R_tn ~ z^3, R_nn ~ z^4), and the transmitted shear vanishes:
         specular reflection of the velocity seen */
      if (   extra_i[phase_id].cvar_rij != nullptr
          && cs_glob_wall_functions->iwallf == CS_WALL_F_DISABLED) {
        for (int k = 0; k < 3; k++)
          particle_velocity_seen[3 * phase_id + k] -= tmp * face_norm[k];
      }

      /* Wall function */
      else if (extra_i[phase_id].cvar_rij != nullptr) {
        /* Reynolds stress tensor (current value) */
        cs_real_t *r_ij = &(extra_i[phase_id].cvar_rij->vals[0][6*cell_id]);
        /* Component Rnn = ni Rij nj */
        cs_real_t r_nn =
            cs_math_3_sym_33_3_dot_product(face_norm, r_ij, face_norm);

        /* Vector Rij.nj */
        cs_real_t r_in[3];
        cs_math_sym_33_3_product(r_ij, face_norm, r_in);

        /* Modify velocity seen */
        for (int k = 0; k < 3; k++)
          particle_velocity_seen[3 * phase_id + k] -= r_in[k] / r_nn * tmp ;

        /* Modify particle temperature seen */
        if (   cs_glob_lagr_model->physical_model != CS_LAGR_PHYS_OFF
            && extra->temperature != nullptr
            && extra->temperature_turbulent_flux != nullptr) {

          cs_real_t temperature_out =
            p_set.attr_real(p_id,
                                       CS_LAGR_TEMPERATURE_SEEN);
          /* Normal thermal turbulent flux */
          cs_real_t *_rit = &extra->temperature_turbulent_flux->val[3*cell_id];
          cs_real_t  r_tn = cs_math_3_dot_product(_rit, face_norm);
          p_set.attr_real(p_id, CS_LAGR_TEMPERATURE_SEEN)
            = temperature_out - r_tn / r_nn * tmp;
        }
      }

      /* else: for EVM u*^2 / r_nn = 1/sqrt(C0) as algebraic closure for SLM */
      else {
        cs_real_3_t r_in_ov_rnn;
        cs_real_3_t fluid_vel_tau;
        for (int k = 0; k < 3; k++)
          fluid_vel_tau[k] = extra_i[phase_id].vel->val[3*cell_id+k];

        cs_real_t fluid_vel_n =
          cs_math_3_dot_product(fluid_vel_tau, face_norm);
        for (int k = 0; k < 3; k++)
          fluid_vel_tau[k] = fluid_vel_tau[k] - fluid_vel_n * face_norm[k];

        cs_real_3_t dir_tau;
        cs_math_3_normalize(fluid_vel_tau, dir_tau);

        for (int k = 0; k < 3; k++) {
          r_in_ov_rnn[k] = face_norm[k] - dir_tau[k] / sqrt(cs_turb_crij_c0);
          particle_velocity_seen[3 * phase_id + k] -= r_in_ov_rnn[k] * tmp;
        }

        if (   cs_glob_lagr_model->physical_model != CS_LAGR_PHYS_OFF
            && extra->temperature != nullptr
            && extra->temperature_variance != nullptr
            && (extra->tstar != nullptr || extra->grad_tempf != nullptr)
            && extra_i[phase_id].cvar_k != nullptr) {
          cs_real_t temperature_out =
            p_set.attr_real(p_id,
                                       CS_LAGR_TEMPERATURE_SEEN);

          /* Modify temperature seen with algebraic solution from SLM--IEM model
           * in the neutral limit (=close to walls, could be poor further away)*/
          cs_real_t rnt_ov_rnn =
            -sqrt(cs_turb_crij_ct * (1.5 * cs_turb_crij_c0 + 1.) /
              (cs_turb_crij_c0 * (cs_turb_crij_ct + 0.75 * cs_turb_crij_c0 + 1.))
                * extra->temperature_variance->val[cell_id]
                / extra_i[phase_id].cvar_k->val[cell_id]);

          /* Estimate the direction of the flux */
          if (extra->grad_tempf != nullptr ) {
            cs_real_t grad_n = cs_math_3_dot_product(extra->grad_tempf[cell_id],
                                                     face_norm);
            if (cs::abs(grad_n) < cs_math_epzero)
              rnt_ov_rnn = 0;
            else if (grad_n < 0.)
              rnt_ov_rnn *= -1.;
          }
          else if (extra->tstar != nullptr) { //define only at walls
            if (cs::abs(extra->tstar->val[face_id]) < cs_math_epzero)
              rnt_ov_rnn = 0;
            else if (extra->tstar->val[face_id] < 0.)
              rnt_ov_rnn *= -1.;
          }
          else
            rnt_ov_rnn = 0;

          p_set.attr_real(p_id, CS_LAGR_TEMPERATURE_SEEN) = temperature_out -  rnt_ov_rnn * tmp;
        }
        else if (   cs_glob_lagr_model->physical_model != CS_LAGR_PHYS_OFF
                 && extra->temperature != nullptr
                 && extra->tstar != nullptr
                 && extra->ustar != nullptr) {
          if (extra->ustar->val[face_id] > cs_math_epzero) {
            cs_real_t temperature_out =
              p_set.attr_real(p_id,
                                         CS_LAGR_TEMPERATURE_SEEN);
            cs_real_t rnt_ov_rnn = - extra->tstar->val[face_id] /
              (sqrt(cs_turb_crij_c0) * extra->ustar->val[face_id]);
            p_set.attr_real(p_id, CS_LAGR_TEMPERATURE_SEEN) = temperature_out -  rnt_ov_rnn * tmp;
          }
        }
      }
    }

    event_flag = event_flag | CS_EVENT_REBOUND;

  }

  /* Elastic rebound */
  else if (b_type == CS_LAGR_SYM) {

    particle_state = CS_LAGR_PART_TO_SYNC;

    cs_real_t *cell_cen = fvq->cell_cen[cell_id];
    cs_real_3_t vect_cen;
    for (int k = 0; k < 3; k++) {
      vect_cen[k] = (cell_cen[k] - intersect_pt[k]);
      p_info->start_coords[k] = intersect_pt[k] + bc_epsilon * vect_cen[k];
    }

    /* Modify the ending point. */

    for (int k = 0; k < 3; k++)
      disp[k] = particle_coord[k] - intersect_pt[k];

    tmp = 2. * cs_math_3_dot_product(disp, face_norm);

    for (int k = 0; k < 3; k++)
      particle_coord[k] -= tmp * face_norm[k];

    /* Modify particle velocity and velocity seen */

    tmp = 2. * cs_math_3_dot_product(particle_velocity, face_norm);

    for (int k = 0; k < 3; k++)
      particle_velocity[k] -= tmp * face_norm[k];

    for (int phase_id = 0; phase_id < n_phases; phase_id++) {
      tmp = 2. * cs_math_3_dot_product(particle_velocity_seen + 3 * phase_id,
                                       face_norm);

      for (int k = 0; k < 3; k++)
        particle_velocity_seen[3 * phase_id + k] -= tmp * face_norm[k];
    }

    event_flag = event_flag | CS_EVENT_REBOUND;
  }
  else if (b_type == CS_LAGR_FOULING) {

    /* Fouling of the particle, if its properties make it possible and
       with respect to a probability
       HERE if  Tp     > TPENC
           if viscp <= VISREF ==> Probability of fouling equal to 1
           if viscp  > VISREF ==> Probability equal to TRAP = 1-VISREF/viscp
                              ==> Fouling if VNORL is between TRAP et 1. */

    cs_real_t  random = -1, viscp = -1, trap = -1;

    /* Selection of the fouling coefficient*/

    const cs_lnum_t p_coal_id
      = p_set.attr_lnum(p_id, CS_LAGR_COAL_ID);
    const cs_lnum_t n_layers = p_am->count[0][CS_LAGR_TEMPERATURE];
    const cs_real_t *particle_temp
      = p_set.attr_real_const_ptr(p_id, CS_LAGR_TEMPERATURE);

    cs_real_t  temp_ext_part = particle_temp[n_layers - 1];
    cs_real_t  tprenc_icoal
      = cs_glob_lagr_encrustation->tprenc[p_coal_id];
    cs_real_t  visref_icoal
      = cs_glob_lagr_encrustation->visref[p_coal_id];
    cs_real_t  enc1_icoal
      = cs_glob_lagr_encrustation->enc1[p_coal_id];
    cs_real_t  enc2_icoal
      = cs_glob_lagr_encrustation->enc2[p_coal_id];

    if (temp_ext_part > tprenc_icoal+cs_physical_constants_celsius_to_kelvin) {

      /* Coal viscosity*/
      tmp = (  (1.0e7*enc1_icoal)
             / ((temp_ext_part-150.e0-cs_physical_constants_celsius_to_kelvin)
               *(temp_ext_part-150.e0-cs_physical_constants_celsius_to_kelvin)))
            + enc2_icoal;
      if (tmp <= 0.0) {
        bft_error
          (__FILE__, __LINE__, 0,
           _("Coal viscosity calculation impossible, tmp = %e is < 0.\n"),
           tmp);
      }
      else
        viscp = 0.1e0 * exp(log(10.e0)*tmp);

      if (viscp >= visref_icoal) {
        cs_random_uniform(1, &random);
        trap = 1.e0- (visref_icoal / viscp);
      }

      if (   (viscp <= visref_icoal)
          || (viscp >= visref_icoal  &&  random >= trap)) {

        event_flag = event_flag | CS_EVENT_FOULING;

        particle_state = CS_LAGR_PART_OUT;
        if (cs_glob_lagr_time_scheme->cell_wise_integ == 1)
          p_set.remaining_integ_time(p_id) = -1.;
        p_info->tracking_step_id = CS_LAGR_TRACK_STEP_COMPLETED;

        /* Recording for log/lagrangian.log */
        p_set.n_part_fou += 1;
        p_set.weight_fou += particle_stat_weight;

        /* Recording for statistics */
        /* FIXME: For post-processing by trajectory purpose */

        for (int k = 0; k < 3; k++) {
          particle_coord[k] = intersect_pt[k];
          particle_velocity[k] = 0.0;
          for (int phase_id = 0; phase_id < n_phases; phase_id++)
            particle_velocity_seen[3 * phase_id + k] = 0.0;
        }
      }
    }

    /*--> if there is no fouling, then it is an elastic rebound */
    if (particle_state == CS_LAGR_PART_TO_SYNC) {

      cs_real_t *cell_cen = fvq->cell_cen[cell_id];
      cs_real_t vect_cen[3];
      for (int k = 0; k < 3; k++) {
        vect_cen[k] = (cell_cen[k] - intersect_pt[k]);
        p_info->start_coords[k] = intersect_pt[k] + bc_epsilon * vect_cen[k];
      }

      /* Modify the ending point. */

      cs_real_t *target_pt
        = (p_info->tracking_step_id == CS_LAGR_TRACK_STEP_VIRTUAL_PARTNER)
        ? p_info->end_coords
        : particle_coord;

      for (int k = 0; k < 3; k++)
        disp[k] = target_pt[k] - intersect_pt[k];

      tmp = 2. * cs_math_3_dot_product(disp, face_norm);

      for (int k = 0; k < 3; k++)
        target_pt[k] -= tmp * face_norm[k];

      /* Modify particle velocity and velocity seen */

      if (p_info->tracking_step_id != CS_LAGR_TRACK_STEP_VIRTUAL_PARTNER) {
        tmp = 2. * cs_math_3_dot_product(particle_velocity, face_norm);

        for (int k = 0; k < 3; k++)
          particle_velocity[k] -= tmp * face_norm[k];

        for (int phase_id = 0; phase_id < n_phases; phase_id++) {
          tmp = 2. * cs_math_3_dot_product(particle_velocity_seen + 3*phase_id,
                                           face_norm);

          /*TODO set anelastic rebound */
          for (int k = 0; k < 3; k++) {
            particle_velocity_seen[3 * phase_id + k] -= tmp * face_norm[k];
            // particle_velocity_seen[k] = 0.0; //FIXME
          }
        }
      }

      event_flag = event_flag | CS_EVENT_REBOUND;
    }

  }

  else if (b_type == CS_LAGR_BC_USER)
    cs_lagr_user_boundary_interaction(p_set,
                                      p_id,
                                      face_id,
                                      face_norm,
                                      intersect_pt,
                                      rel_disp_intersect,
                                      b_z_id,
                                      &event_flag,
                                      &particle_state);

  else
    bft_error(__FILE__, __LINE__, 0,
              _(" Boundary condition %d not recognized.\n"),
              b_type);

  /* Ensure some fields are updated */

  if (p_am->size[CS_LAGR_NEIGHBOR_FACE_ID] > 0) {

    int depo_flag
      = p_set.flag(p_id,
                                   CS_LAGR_PART_DEPOSITED | CS_LAGR_PART_ROLLING);
    if (depo_flag) {
      p_set.attr_lnum(p_id, CS_LAGR_NEIGHBOR_FACE_ID) = face_id;

      if (depo_flag & CS_LAGR_PART_ROLLING)
        event_flag = event_flag | CS_EVENT_ROLL_ON;
    }
  }

  if (events != nullptr) {
    cs_lnum_t *e_flag =
      cs_lagr_events_attr_get_ptr<cs_lnum_t>(events, event_id, CS_LAGR_E_FLAG);

    cs_real_t *e_vel_post =
      cs_lagr_events_attr_get_ptr<cs_real_t>(events, event_id,
                                             CS_LAGR_E_VELOCITY);

    *e_flag = *e_flag | event_flag;

    for (int k = 0; k < 3; k++)
      e_vel_post[k] = particle_velocity[k];

    events->n_events += 1;
  }

  /* Update per-zone flow rate measure for exiting or depositing particles
     (after the displacement step for exiting particles) */

  if (particle_state == CS_LAGR_PART_OUT && p_id < _exit_zone_size)
    _exit_zone[p_id] = b_z_id;
  else if (   particle_state == CS_LAGR_PART_OUT
           || (event_flag & CS_EVENT_DEPOSITION))
    _exit_flow_rate(p_set, p_id, b_z_id);

  if  (   (   b_type == CS_LAGR_DEPO1
           || b_type == CS_LAGR_DEPO2
           || b_type == CS_LAGR_DEPO_DLVO
           || b_type == CS_LAGR_REBOUND
           || b_type == CS_LAGR_FOULING)
       && !vp_rebound_only) {

    /* Number of particle-boundary interactions  */
    if (bdy_interactions->has_part_impact_nbr > 0)
      bound_stat[bdy_interactions->inbr * n_b_faces + face_id]
        += particle_stat_weight;

  }

  return particle_state;
}

/*----------------------------------------------------------------------------
 * Stateless draw of Gaussian random variables for a particle.
 *
 * The values only depend on the rank, time step, particle id, displacement
 * step and draw number, and not on the order in which particles are
 * processed, so that they are the same on host and on device.
 *
 * parameters:
 *   rank_id               <-- rank id
 *   nt_cur                <-- current time step number
 *   p_id                  <-- particle id
 *   displacement_step_id  <-- displacement step (rank or periodicity
 *                             crossings) in current time step
 *   draw_id               <-- draw number for this particle and step
 *   n                     <-- number of values
 *   rv                    --> Gaussian random variables
 *----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE static inline void
_stateless_rv_gaussian(uint32_t   rank_id,
                       uint32_t   nt_cur,
                       cs_lnum_t  p_id,
                       int        displacement_step_id,
                       int        draw_id,
                       int        n,
                       cs_real_t  rv[])
{
  const uint32_t key[2] = {rank_id, 0x4c616772u};
  const uint32_t ctr[3] = {nt_cur,
                           (uint32_t)p_id,
                           (  ((uint32_t)displacement_step_id << 16)
                            | ((uint32_t)draw_id & 0xffffu))};
  cs_random_normal_stateless(key, ctr, n, rv);
}

/*----------------------------------------------------------------------------
 * Move a particle as far as possible while remaining on a given rank.
 *
 * parameters:
 *   p_set                    <-> pointer to particle set
 *   events                   <-> events structure
 *   p_id                     <-- particle id
 *   displacement_step_id     <-- displacement step in current time step
 *   failsafe_mode            <-- with (0) / without (1) failure capability
 *   b_face_zone_id           <-- boundary face zone id
 *   visc_length              <-- viscous layer thickness
 *   resol_sde                <--  true  the sdes will be resolved
 *                                 false only the trajectography is done
 *   car_ctx_prev             <-- characteristics context (fields at
 *                                previous time step)
 *   car_ctx_cur              <-- characteristics context (fields at
 *                                current time step)
 *   sde_ctx                  <-- SDE context
 *   taup                     <-- dynamic characteristic time
 *   tlag                     <-- fluid characteristic time
 *   piil                     <-- term in integration of U-P SDEs
 *   force_p                  <-- forces per mass unit on particles (m/s^2)
 *   bx                       <-- turbulence characteristics
 *   vagaus                   <-- gaussian random variables
 *   n_new_particles
 * returns:
 *   a state associated to the status of the particle (treated, to be deleted,
 *   to be synchonised)
 *----------------------------------------------------------------------------*/

static cs_lagr_tracking_state_t
_local_propagation(cs_lagr_particle_set_t         &p_set,
                   cs_lagr_event_set_t            *events,
                   cs_lnum_t                       p_id,
                   int                             displacement_step_id,
                   int                             failsafe_mode,
                   const int                       b_face_zone_id[],
                   const cs_real_t                 visc_length[],
                   const bool                      resol_sde,
                   const cs_lagr_car_context_t    &car_ctx_prev,
                   const cs_lagr_car_context_t    &car_ctx_cur,
                   const cs_lagr_sde_context_t    &sde_ctx,
                   cs_array<cs_real_t>&            taup,
                   cs_array_2d<cs_real_t>&         tlag,
                   cs_array_2d<cs_real_t>&         piil,
                   cs_real_3_t                     force_p,
                   cs_array_3d<cs_real_t>&         bx,
                   cs_array_2d<cs_real_t>&         vagaus,
                   cs_lnum_t                      *n_new_particles)
{
  cs_real_t fluid_vel[3] = {0, 0, 0};
  cs_lagr_extra_module_t *extra_i = cs_get_lagr_extra_module();
  cs_lagr_extra_module_t *extra = extra_i;
  int n_phases = extra->n_phases;

  cs_lagr_tracking_state_t  particle_state = CS_LAGR_PART_TO_SYNC;

  const cs_mesh_t  *mesh = cs_glob_mesh;
  const cs_mesh_quantities_t  *fvq = cs_glob_mesh_quantities;
  const cs_mesh_adjacencies_t *ma = cs_glob_mesh_adjacencies;

  const cs_nreal_3_t *restrict b_face_u_normal = fvq->b_face_u_normal;

  const cs_real_3_t *restrict i_face_cog = fvq->i_face_cog;
  const cs_real_3_t *restrict b_face_cog = fvq->b_face_cog;

  const cs_lagr_model_t *lagr_model = cs_glob_lagr_model;

  const cs_lagr_attribute_map_t  *p_am = p_set.p_am;
  cs_lagr_tracking_info_t *p_info = _tracking_info(p_set, p_id);

  /* integrated location */
  cs_real_t  *particle_coord
    = p_set.coords(p_id);

  /* starting point for the tracking*/
  cs_real_t  *prev_location = p_info->start_coords;

  /* location tracked  may be different of the integrated position */
  cs_real_3_t  next_location;

  /* Useful to avoid oscillation at face */
  cs_lnum_t save_old_cell_id = -1;
  cs_real_t dt_incremented_in_subiter = 0.;

  int cell_wise_integ = cs_glob_lagr_time_scheme->cell_wise_integ;

  /* Useful for cell_wise_integ == 1
   * when the deterministic virtual partner bounces back on a face */
  cs_real_t sum_t_intersect = 0.;

  /* With particle loops on device, random draws are stateless, so that the
     results do not depend on where and in which order particles are
     processed */
  const bool stateless_rv
    = (cs_glob_lagr_time_scheme->particles_on_device > 0);
  int draw_id = 0;
  cs_real_t rv_sl[3*(CS_LAGR_MAX_CARRIER_PHASES + 2) + 6];

  /* Random stream of SDE sub-models (stateless with particle loops on
     device) */
  cs_random_stream_t rs_buf;
  cs_random_stream_t *rs = _sde_random_stream(&rs_buf, p_id,
                                              displacement_step_id);

 /* trajectory step for (2nd order scheme)
  * 1: 1st order scheme or prediction step for second order moment
  * 2: correction step for second order moment */
  int nor = 1;

  cs_real_t  *particle_velocity_seen
    = p_set.velocity_seen(p_id);

  const cs_real_3_t *vtx_coord
    = (const cs_real_3_t *)(cs_glob_mesh->vtx_coord);

  /* Neighbor face id (allow test even without attribute */
  cs_lnum_t  null_face_id = -1;
  cs_lnum_t  *neighbor_face_id = &null_face_id;
  if (p_am->size[CS_LAGR_NEIGHBOR_FACE_ID] > 0)
    neighbor_face_id
      = p_set.attr_lnum_ptr(p_id, CS_LAGR_NEIGHBOR_FACE_ID);

  /* Particle y+  (allow tes even without attribute */
  cs_real_t  null_yplus = 0.;
  cs_real_t  *particle_yplus = &null_yplus;
  if (p_am->size[CS_LAGR_YPLUS] > 0)
    particle_yplus
      = p_set.attr_real_ptr(p_id, CS_LAGR_YPLUS);

  /* particle properties */
  cs_real_2_t tempct;
  cs_real_t cpgd1, cpgd2, cpght, tsfext;
  cs_real_3_t beta = { 0., 0., 0.};
  cs_real_6_t br_gaus;

 /* limit number of loop to avoid infinite loop */
  cs_lnum_t max_propagation_loops
    = cs_glob_lagr_time_scheme->max_track_propagation_loops;
  /* particle displaced at init can be moved from any cell to any cell*/
  if (!resol_sde)
    max_propagation_loops = cs::max(mesh->n_cells, max_propagation_loops);

  /* local loops on the cell within a given proc
   * if either the deterministic virtual partner or the stochastic particle
   * is blocked on face_treatment the particle is blocked *
   * current tracking step associated to the particle
   *  0 : ghost trajectory associated to deterministic virtual partner
   *  1 : trajectory step associated to the integrated stochastic particle
   *  2 : final location reached
   */
  for (int n_loops_local = 0;
      particle_state == CS_LAGR_PART_TO_SYNC;
      n_loops_local++) {

    cs_lnum_t cell_id = p_set.cell_id(p_id);
    p_set.cell_id_prev(p_id) = cell_id;

    assert(cell_id < mesh->n_cells);
    assert(cell_id > -1);

    /* Manage error */
    if (n_loops_local > max_propagation_loops) {

      _manage_error(failsafe_mode,
                    p_set,
                    p_id,
                    CS_LAGR_TRACKING_ERR_MAX_LOOPS);

      particle_state = CS_LAGR_PART_TREATED;

      cs_real_t *cell_cen = fvq->cell_cen[cell_id];

      for (int k = 0; k < 3; k++) {
        prev_location[k] = cell_cen[k];
        particle_coord[k] = cell_cen[k];
      }

      p_set.tr_reposition(p_id) += 1;

      return particle_state;
    }

    cs_real_t dt_part = -1.;
    if (   p_info->tracking_step_id == CS_LAGR_TRACK_STEP_VIRTUAL_PARTNER
        && sum_t_intersect < cs_math_epzero) {
      /* Integration of deterministic virtual partner for cell_wise_integ
       * No new integration if the last face crossed this iteration is
       * is boundary condition resulting on a rebound*/
      dt_part =   cs_glob_lagr_time_step->dtp
                * p_set.remaining_integ_time(p_id);
      for (int phase_id = 0; phase_id < n_phases; phase_id ++)
        cs_lagr_car(car_ctx_prev, /* fields at previous time step */
                    phase_id,
                    p_set,
                    p_id,
                    nor,
                    dt_part,
                    &taup[phase_id],
                    tlag.sub_array(phase_id),
                    piil.sub_array(phase_id),
                    (cs_real_3_t *)bx.sub_array(phase_id),
                    tempct,
                    beta);

      /* Set random Gaussian variables to 0 */
      _lagr_compute_rv_gaussian(p_set, p_id, nor,
                                n_phases + 2, /* size of vagaus */
                                /* compute vagaus? */
                                false,
                                vagaus,
                                /* compute vagaus? */
                                false,
                                br_gaus);

      cs_lagr_get_force_p(car_ctx_prev, dt_part, p_set, p_id,
                          taup, tlag, piil, bx, tsfext, force_p);

      /* Predict virtual partner target without touching p_set */
      cs_lagr_sde_predict_virtual_partner(sde_ctx,
                                          p_set,
                                          p_id,
                                          dt_part,
                                          nor,
                                          taup,
                                          tlag,
                                          piil,
                                          bx,
                                          force_p,
                                          beta,
                                          p_info->end_coords);
      dt_incremented_in_subiter = 0.;

      /* compute random Gaussian variables */
      const bool draw_vagaus = (cs_glob_lagr_model->idistu == 1);
      const bool draw_br_gaus = (cs_glob_lagr_brownian->lamvbr == 1);
      const cs_real_t *rv_pre = nullptr;
      if (stateless_rv) {
        const int n_rv =   ((draw_vagaus) ? 3 * (n_phases + 2) : 0)
                         + ((draw_br_gaus) ? 6 : 0);
        _stateless_rv_gaussian(cs::max(cs_glob_rank_id, 0),
                               cs_glob_time_step->nt_cur,
                               p_id, displacement_step_id, draw_id,
                               n_rv, rv_sl);
        draw_id += 1;
        rv_pre = rv_sl;
      }
      _lagr_compute_rv_gaussian(p_set, p_id, nor,
                                n_phases + 2, /* size of vagaus */
                                /* compute vagaus? */
                                draw_vagaus,
                                vagaus,
                                /* compute vagaus? */
                                draw_br_gaus,
                                br_gaus,
                                rv_pre);

    }

    /* track the integrated position */
    if (p_info->tracking_step_id == CS_LAGR_TRACK_STEP_VIRTUAL_PARTNER) {
      for (int k = 0; k < 3; k++)
        next_location[k] = p_info->end_coords[k];
    }
    else {
      for (int k = 0; k < 3; k++)
        next_location[k] = particle_coord[k];
    }

    /* Dimension less test: no movement ? */
    const cs_real_t  *cell_vol = cs_glob_mesh_quantities->cell_vol;
    cs_real_t inv_ref_length = 1./cbrt(cell_vol[cell_id]);
    cs_real_t  disp[3];
    for (int k = 0; k < 3; k++)
      disp[k] = next_location[k] - prev_location[k];
    if (   fabs(disp[0] * inv_ref_length) < 1e-15
        && fabs(disp[1] * inv_ref_length) < 1e-15
        && fabs(disp[2] * inv_ref_length) < 1e-15) {


      if (p_info->tracking_step_id == CS_LAGR_TRACK_STEP_VIRTUAL_PARTNER) {
        /* deterministic virtual partner tracked */
        dt_part =   cs_glob_lagr_time_step->dtp
                  * p_set.remaining_integ_time(p_id);
        _integ_particle_quantities(sde_ctx,
                                   p_set,
                                   p_id,
                                   rs,
                                   nor, // 1
                                   dt_part,
                                   taup,
                                   tlag,
                                   piil,
                                   force_p,
                                   bx,
                                   tempct,
                                   &tsfext,
                                   visc_length,
                                   beta,
                                   vagaus,
                                   br_gaus,
                                   &cpgd1,
                                   &cpgd2,
                                   &cpght,
                                   n_new_particles,
                                   false /* loc_rebound */);

        p_set.remaining_integ_time(p_id) = -1;
        p_info->tracking_step_id = CS_LAGR_TRACK_STEP_STOCHASTIC_FINAL;
      }
      else if (p_info->tracking_step_id == CS_LAGR_TRACK_STEP_STOCHASTIC_WALL_SYNC) {
        /* stochastic particle has reached the wall/boundary interaction point */
        for (int i = 0; i < 3; i++)
          prev_location[i] = particle_coord[i];
        p_info->tracking_step_id = CS_LAGR_TRACK_STEP_VIRTUAL_PARTNER;
        /* Update previous state */
        p_set.current_to_previous(p_id);
      }
      else if (p_info->tracking_step_id == CS_LAGR_TRACK_STEP_STOCHASTIC_FINAL) {
        /* stochastic particle final location reached */
        particle_state = CS_LAGR_PART_TREATED;
        p_info->tracking_step_id = CS_LAGR_TRACK_STEP_COMPLETED;
      }

      continue;
    }
    /* Treatment for depositing particles */

    if (lagr_model->deposition > 0 && *particle_yplus < 0.) {

      cs_lagr_test_wall_cell(p_set, p_id, visc_length,
                             particle_yplus, neighbor_face_id);

      if (*particle_yplus < 100.) {

        for (cs_lnum_t phase_id = 0; phase_id < n_phases; phase_id++) {
          for (int i = 0; i < 3; i++)
            fluid_vel[i] = extra_i[phase_id].vel->val[3 * cell_id + i];
          cs_real_t fluid_vel_proj[3];

          /* normal vector coordinates */
          const cs_nreal_t *normal = b_face_u_normal[*neighbor_face_id];

          /* (V . n) * n  */
          cs_real_t v_dot_n =
            cs_math_3_dot_product(particle_velocity_seen + 3 * phase_id,
                                  normal);

          /* tangential projection to the wall:
           * (Id -n (x) n) U */
          cs_math_3_orthogonal_projection(normal, fluid_vel, fluid_vel_proj);

          /* Update of the flow seen velocity */

          for (int i = 0; i < 3; i++)
            particle_velocity_seen[3 * phase_id + i] = v_dot_n * normal[i]
                                                     + fluid_vel_proj[i];
        }
      }
    }

    /* Loop on faces connected to the current cell */

    bool restart = false;

    reloop_cen:;

    cs_lnum_t exit_face = -1; /* id in [interior faces + boundary faces] */

    double adist_min = 2.;
    /* exit_face which originated the new computing */
    cs_real_t t_intersect = 1.;
    cs_real_t rel_disp_intersect = -1;
    cs_real_3_t face_norm = {0, 0, 0};

    int n_in = 0;
    int n_out = 0;

    /* Loop on faces to see if the particle trajectory crosses it*/

    const cs_lnum_t n_cell_i_faces =   ma->cell_cells_idx[cell_id+1]
                                     - ma->cell_cells_idx[cell_id];
    const cs_lnum_t n_cell_b_faces =   ma->cell_b_faces_idx[cell_id+1]
                                     - ma->cell_b_faces_idx[cell_id];

    cs_lnum_t n_cell_faces = n_cell_i_faces + n_cell_b_faces;

    if (ma->cell_hb_faces_idx != nullptr) {
      n_cell_faces +=   ma->cell_hb_faces_idx[cell_id+1]
                      - ma->cell_hb_faces_idx[cell_id];
    }

    for (cs_lnum_t i = 0;
         i < n_cell_faces && particle_state == CS_LAGR_PART_TO_SYNC;
         i++) {

      cs_lnum_t face_id, vtx_start, vtx_end, n_vertices;
      const cs_lnum_t *face_connect;
      const cs_real_t *face_cog;

      /* Outward normal: always well oriented for external faces, depend on the
       * connectivity for internal faces */
      int reorient_face = 1;

      if (i < n_cell_i_faces) { /* Interior face */

        face_id = ma->cell_i_faces[ma->cell_cells_idx[cell_id] + i];

        if (cell_id == mesh->i_face_cells[face_id][1])
          reorient_face = -1;
        vtx_start = mesh->i_face_vtx_idx[face_id];
        vtx_end = mesh->i_face_vtx_idx[face_id+1];
        n_vertices = vtx_end - vtx_start;

        face_connect = mesh->i_face_vtx_lst + vtx_start;
        face_cog = i_face_cog[face_id];
      }
      else { /* Boundary faces */

        cs_lnum_t j = i - n_cell_i_faces;
        if (j < n_cell_b_faces)
          face_id = ma->cell_b_faces[ma->cell_b_faces_idx[cell_id] + j];

        else {
          assert(ma->cell_hb_faces_idx != nullptr);
          j -= n_cell_b_faces;
          face_id = ma->cell_hb_faces[ma->cell_hb_faces_idx[cell_id] + j];
        }

        vtx_start = mesh->b_face_vtx_idx[face_id];
        vtx_end = mesh->b_face_vtx_idx[face_id+1];
        n_vertices = vtx_end - vtx_start;

        face_connect = mesh->b_face_vtx_lst + vtx_start;
        face_cog = b_face_cog[face_id];

      }

      /*
        dimensionless distance estimation of face intersection
        (2 if no chance of intersection)
      */

      int n_crossings[2] = {0, 0};

      double t = cs_geom_segment_intersect_face(reorient_face,
                                                n_vertices,
                                                face_connect,
                                                vtx_coord,
                                                face_cog,
                                                prev_location,
                                                (cs_real_t*)next_location,
                                                n_crossings,
                                                face_norm);

      n_in += n_crossings[0];
      n_out += n_crossings[1];

      /* Store the nearest intersection from the O point...*/
      if (t < adist_min && t >= 0) {
        exit_face = face_id;
        if (i >= n_cell_i_faces)
          exit_face += mesh->n_i_faces;
        rel_disp_intersect = t;
        adist_min = rel_disp_intersect;
      }
    }

    /* We test here if the particle is truly within the current cell
     * (meaning n_in = n_out > 0 )
     * If there is a problem (pb with particle strictly // and on the face ?),
     * the particle initial position is replaced at the cell center
     * and we continue the trajectory analysis. */

    bool test_in = (n_in == 0 && n_out == 0);

    if ((n_in != n_out || test_in)
        && (particle_state == CS_LAGR_PART_TO_SYNC)) {
      cs_real_t *cell_cen = fvq->cell_cen[cell_id];

      for (int k = 0; k < 3; k++)
        prev_location[k] = cell_cen[k];

      p_set.tr_reposition(p_id) += 1;

      if (!(restart))
        restart = true;
      else {
        _manage_error(failsafe_mode,
                      p_set,
                      p_id,
                      CS_LAGR_TRACKING_ERR_LOST_PIC);
        particle_state = CS_LAGR_PART_TREATED;
        if (cell_wise_integ)
          p_set.remaining_integ_time(p_id) = -1.;
        return particle_state;
      }
      goto reloop_cen;
    }

    bool specific_face_interaction = false;

    /* Virtual partner reaching a specular rebound face (wall, symmetry) */
    bool vp_specular_rebound = false;
    cs_lagr_track_step_t prev_tracking_step_id = p_info->tracking_step_id;

    if (lagr_model->deposition && exit_face >= 0) {
      cs_lnum_t b_face_id = p_set.attr_lnum(p_id, CS_LAGR_NEIGHBOR_FACE_ID);
      if (b_face_id > -1 && events != nullptr) {
        if (p_set.flag(p_id, CS_LAGR_PART_ROLLING))
          _roll_off_event(p_set, events, p_id, b_face_id);
      }
    }

    cs_real_t remain_time = 1.;
    t_intersect = cs::min(cs::abs(rel_disp_intersect), 1.);
    /* may be use for cell-wise integration when rebound at boundary occurs */
    sum_t_intersect += t_intersect * (1. - sum_t_intersect);

    if (p_info->tracking_step_id == CS_LAGR_TRACK_STEP_VIRTUAL_PARTNER) {
      /* we have tracked the deterministic virtual partner, the remaining time
       * is obtained thank to the linear interp. based on the previous state */
      remain_time = p_set.remaining_integ_time(p_id);
      dt_part = remain_time * sum_t_intersect * cs_glob_lagr_time_step->dtp;
    }

    if (exit_face >= 0 && exit_face < mesh->n_i_faces) { /* Particle moves to the
                                                           neighbor cell */

      cs_lnum_t face_id = exit_face;

      cs_lnum_t  c_id1 = mesh->i_face_cells[face_id][0];
      cs_lnum_t  c_id2 = mesh->i_face_cells[face_id][1];

      p_info->last_face_id = exit_face;

      /* Neighbor face id needs update */

      if (p_am->size[CS_LAGR_NEIGHBOR_FACE_ID] > 0)
        p_set.attr_lnum(p_id, CS_LAGR_NEIGHBOR_FACE_ID) = -1;

      /* Deposition on internal faces? */

      /* particle / internal condition interaction
         1 - modify particle cell_num: 0 or boundary_cell_num
         2 -

         O -->  *         *  <-- D
         \       /
         \     /
         \   /
         \ /
         ------------------      boundary condition
         K
      */
      assert(!isnan(p_set.mass(p_id)));

      particle_state
        = _internal_treatment(p_set,
                              p_id,
                              face_id,
                              rel_disp_intersect,
                              next_location,
                              &specific_face_interaction);

      if (particle_state == CS_LAGR_PART_TO_SYNC) {

        if (cell_id == c_id1)
          cell_id = c_id2;
        else
          cell_id = c_id1;

        p_set.cell_id(p_id) = cell_id;

        /* Particle changes rank */

        if (cell_id >= mesh->n_cells) {

          particle_state = CS_LAGR_PART_TO_SYNC_NEXT;

          /* Specific treatment for the particle deposition model:
           * mark it so that it will be treated in the next iteration */

          *particle_yplus = - 1.;

        } /* end of case where particle changes rank */

        /* Update values for depositing particles */

        else if (lagr_model->deposition > 0) {

          cs_lagr_test_wall_cell(p_set, p_id, visc_length,
                                 particle_yplus, neighbor_face_id);

          if (*particle_yplus < 100.) {

            for (cs_lnum_t phase_id = 0; phase_id < n_phases; phase_id++) {
              for (cs_lnum_t i = 0; i < 3; i++)
                fluid_vel[i] = extra_i[phase_id].vel->val[3 * cell_id + i];

              cs_real_t fluid_vel_proj[3];

              /* normal vector coordinates */
              const cs_nreal_t *normal = b_face_u_normal[*neighbor_face_id];

              /* (V . n) * n  */
              cs_real_t v_dot_n =
                cs_math_3_dot_product(particle_velocity_seen + 3 * phase_id,
                                      normal);

              /* tangential projection to the wall:
               * (Id -n (x) n) U */
              cs_math_3_orthogonal_projection(normal, fluid_vel, fluid_vel_proj);

              /* Update of the flow seen velocity */

              for (cs_lnum_t i = 0; i < 3; i++)
                particle_velocity_seen[3 * phase_id + i] = v_dot_n * normal[i]
                                                         + fluid_vel_proj[i];
            }
          }

        } /* end of case for deposition model */
      }
    }
    else if (exit_face >=mesh->n_i_faces) {
      /* Particle moves to the boundary through the current face "face_num"
         particle / boundary condition interaction
         1 - modify particle cell_num : 0 or boundary_cell_num
         2 -

         P -->  *         *  <-- Q
         \       /
         \     /
         \   /
         \ /
         ------------------      boundary condition
         K
      */

      cs_lnum_t face_id = exit_face - mesh->n_i_faces;

      assert(!isnan(p_set.mass(p_id)));

      if (p_info->tracking_step_id == CS_LAGR_TRACK_STEP_VIRTUAL_PARTNER) {
        const char b_type = cs_glob_lagr_boundary_conditions->elt_type[face_id];
        vp_specular_rebound = (   (   b_type == CS_LAGR_REBOUND
                                   || b_type == CS_LAGR_SYM)
                               && rel_disp_intersect > 0.);
      }

      particle_state
        = _boundary_treatment(p_set,
                              events,
                              p_id,
                              face_id,
                              face_norm,
                              rel_disp_intersect,
                              b_face_zone_id[face_id]);

      if (cs_glob_lagr_time_scheme->t_order == 2)
        p_set.attr_lnum(p_id, CS_LAGR_REBOUND_ID) = 0;

      specific_face_interaction = true;

      /* update next position */
      if (p_info->tracking_step_id == CS_LAGR_TRACK_STEP_VIRTUAL_PARTNER) {
        for (int k = 0; k < 3; k++)
          next_location[k] = p_info->end_coords[k];
      }
      else {
        for (int k = 0; k < 3; k++)
          next_location[k] = particle_coord[k];
      }
      p_info->last_face_id = face_id;

    } /* end for test on exit_face */
    else if (exit_face < 0) {
      /* no face crossed with trajectography location corresponding
       * to the integrated position */
      if (p_info->tracking_step_id == CS_LAGR_TRACK_STEP_STOCHASTIC_WALL_SYNC) {
        /* stochastic particle has finished reaching the sync position */
        for (int i = 0; i < 3; i++)
          prev_location[i] = particle_coord[i];

        sum_t_intersect = 0.;
        dt_incremented_in_subiter = 0.;
        /* Update previous state */
        p_set.current_to_previous(p_id);

        if (p_set.remaining_integ_time(p_id) <= 0.) {
          particle_state = CS_LAGR_PART_TREATED;
          p_info->tracking_step_id = CS_LAGR_TRACK_STEP_COMPLETED;
        }
        else {
          p_info->tracking_step_id = CS_LAGR_TRACK_STEP_VIRTUAL_PARTNER;
        }
      }
      else if (p_info->tracking_step_id == CS_LAGR_TRACK_STEP_STOCHASTIC_FINAL) {
        /* stochastic particle final location reached */
        particle_state = CS_LAGR_PART_TREATED;
        p_info->tracking_step_id = CS_LAGR_TRACK_STEP_COMPLETED;
      }
      else if (p_info->tracking_step_id == CS_LAGR_TRACK_STEP_VIRTUAL_PARTNER) {
        /* the deterministic virtual partner remains in the cell: the new
         * location to track is the final stochastic particle position */
        for (int i = 0; i < 3; i++)
          next_location[i] = particle_coord[i];

        p_info->tracking_step_id = CS_LAGR_TRACK_STEP_STOCHASTIC_FINAL;
      }
    }

    if (prev_tracking_step_id == CS_LAGR_TRACK_STEP_VIRTUAL_PARTNER) {
      assert(dt_part >= 0);

      /* Avoid spurious oscillation around specific points */
      bool is_micro_crossing = (sum_t_intersect < 1. / max_propagation_loops
                                && exit_face >= 0
                                && exit_face < mesh->n_i_faces
                                && cell_id != save_old_cell_id);

      /* Integrate the stochastic particle over the estimated residence
         time, if no oscillation around a given face, and no boundary
         interaction other than the virtual partner reaching a specular
         rebound face (the particle then advances to the face, and sees the
         rebound in the wall sync step if it crosses it) */
      if (   (!specific_face_interaction || vp_specular_rebound)
          && !is_micro_crossing
          && (   cell_id != save_old_cell_id || exit_face < 0
              || vp_specular_rebound)) {
        assert(!isnan(p_set.mass(p_id)));

        _integ_particle_quantities(sde_ctx,
                                   p_set,
                                   p_id,
                                   rs,
                                   nor, // 1
                                   dt_part,
                                   taup,
                                   tlag,
                                   piil,
                                   force_p,
                                   bx,
                                   tempct,
                                   &tsfext,
                                   visc_length,
                                   beta,
                                   vagaus,
                                   br_gaus,
                                   &cpgd1,
                                   &cpgd2,
                                   &cpght,
                                   n_new_particles,
                                   false /* loc_rebound */);

        /* set back the new cell_id to the particle */

        if (cs_glob_lagr_time_scheme->t_order == 2) {
          nor = 2;

          for (int phase_id =0; phase_id < n_phases; phase_id++)
            cs_lagr_car(car_ctx_cur, /* fields at current time step */
                        phase_id,
                        p_set,
                        p_id,
                        nor,
                        dt_part,
                        &taup[phase_id],
                        tlag.sub_array(phase_id),
                        piil.sub_array(phase_id),
                        (cs_real_3_t *)bx.sub_array(phase_id),
                        tempct,
                        beta);

          /* compute random Gaussian variables */
          _lagr_compute_rv_gaussian(p_set, p_id, nor,
                                    n_phases + 2, /* size of vagaus */
                                    /* compute vagaus? */
                                    (cs_glob_lagr_model->idistu == 1),
                                    vagaus,
                                    /* compute vagaus? */
                                    (cs_glob_lagr_brownian->lamvbr == 1),
                                    br_gaus);

          cs_lagr_get_force_p(car_ctx_cur, dt_part, p_set, p_id,
                              taup, tlag, piil, bx, tsfext, force_p);

          _integ_particle_quantities(sde_ctx,
                                     p_set,
                                     p_id,
                                     rs,
                                     nor, // 2
                                     dt_part, // rel_integ_time
                                     taup,
                                     tlag,
                                     piil,
                                     force_p,
                                     bx,
                                     tempct,
                                     &tsfext,
                                     visc_length,
                                     beta,
                                     vagaus,
                                     br_gaus,
                                     &cpgd1,
                                     &cpgd2,
                                     &cpght,
                                     n_new_particles,
                                     false /* loc_rebound */);
        }
      }

      /* Increment quantities associated to the previous cell if required */

      cs_real_t dt_incr = dt_part - dt_incremented_in_subiter;

      assert(dt_incr >= 0.);
      /* Increment two-way-coupling source terms */
      if (cs_glob_lagr_time_scheme->iilagr == CS_LAGR_TWOWAY_COUPLING) {
        assert(!isnan(p_set.mass(p_id)));

        cs_lagr_coupling_increment_part_contrib(p_set,
                                                p_id,
                                                dt_incr,
                                                specific_face_interaction,
                                                taup[0],
                                                force_p,
                                                tempct);
      }

      /* Increment stat in the previous cell */
      if (cs_glob_time_step->nt_cur >= cs_glob_lagr_stat_options->idstnt) {
        assert(!isnan(p_set.mass(p_id)));

        cs_lagr_stat_update_all_incr(p_set, p_id,
                                     dt_incr / cs_glob_lagr_time_step->dtp);
      }

      /* Returning to the same cell through an INTERIOR face means the
         particle oscillates around that face, and tracking of the virtual
         partner must go on without deducting any time.

         Crossing a BOUNDARY face and staying in the same cell is instead
         the normal outcome of a rebound (symmetry plane, specular wall):
         it must fall through to the specific_face_interaction branch below,
         which deducts the time actually spent reaching the face. The
         interior-face restriction below mirrors the one already applied to
         is_micro_crossing.

         Without it, a parcel rebounding on a boundary face of its own cell
         kept re-intersecting that same face with remain_time frozen, each
         pass consuming a few 1e-7 of the trajectory, until the propagation
         loop limit was reached and the parcel was lost with
         CS_LAGR_TRACKING_ERR_MAX_LOOPS. In a single-cell mesh, where every
         face is a boundary face, this lost nearly the whole population at
         every time step. */

      if (  (   cell_id == save_old_cell_id && exit_face >= 0
             && exit_face < mesh->n_i_faces)
          || is_micro_crossing) {
        /* save the incremented time but continue tracking virtual partner
         * until next face to avoid spurious oscillation around a face */
        dt_incremented_in_subiter = dt_part;

        save_old_cell_id = p_set.cell_id_prev(p_id);
        p_set.cell_id_prev(p_id) = cell_id;

        if ((1. - sum_t_intersect) < 1. / max_propagation_loops) {
          remain_time = -1.;
          p_set.remaining_integ_time(p_id) = -1.;
          p_info->tracking_step_id = CS_LAGR_TRACK_STEP_STOCHASTIC_FINAL;
        }
      }
      else if (specific_face_interaction) {
        /* If we track the deterministic virtual partner and there is a rebound
         * we track the stochastic particle so it sees the rebound condition */
        if (particle_state == CS_LAGR_PART_TO_SYNC)
          p_info->tracking_step_id = CS_LAGR_TRACK_STEP_STOCHASTIC_WALL_SYNC;

        dt_incremented_in_subiter = dt_part;
        save_old_cell_id = p_set.cell_id_prev(p_id);
        p_set.cell_id_prev(p_id) = cell_id;

        /* Strictly deduct the time spent reaching the boundary */
        if (   (1. - sum_t_intersect) < 1. / max_propagation_loops
            || remain_time * (1. - sum_t_intersect) <= 0.) {
          remain_time = -1.;
          p_set.remaining_integ_time(p_id) = -1.;
        }
        else {
          remain_time = remain_time * (1. - sum_t_intersect);
          p_set.remaining_integ_time(p_id) = remain_time;
        }
      }
      else {
        save_old_cell_id = p_set.cell_id_prev(p_id);

        /* Update previous state after integration */
        p_set.current_to_previous(p_id);

        /* update remaining time */
        if (   exit_face < 0
            || (1. - sum_t_intersect) < 1. / max_propagation_loops) {
          /* deterministic local partner has reached its final location no
           * new integration on the position occur */
          p_set.remaining_integ_time(p_id) = -1.;
          /* search directly the final stochastic particle location
           * without intermediate step */
          p_info->tracking_step_id = CS_LAGR_TRACK_STEP_STOCHASTIC_FINAL;
        }
        else {
          /* continue tracking the deterministic virtual partner */
          remain_time = remain_time * (1. - sum_t_intersect);

          p_set.remaining_integ_time(p_id) = remain_time;
        }
        sum_t_intersect = 0.;
      }
    }
  } /* End of while : local displacement */

  assert(particle_state != CS_LAGR_PART_TO_SYNC);
  return particle_state;
}

/*----------------------------------------------------------------------------
 * Exchange counters on the number of particles to send and to receive
 *
 * parameters:
 *  halo        <--  pointer to a cs_halo_t structure
 *  lag_halo    <--  pointer to a cs_lagr_halo_t structure
 *----------------------------------------------------------------------------*/

static void
_exchange_counter(const cs_halo_t  *halo,
                  cs_lagr_halo_t   *lag_halo)
{
  int local_rank_id = (cs_glob_n_ranks == 1) ? 0 : -1;

#if defined(HAVE_MPI)
  if (cs_glob_n_ranks > 1) {

    int  rank;
    int  request_count = 0;
    const int  local_rank = cs_glob_rank_id;

    /* Receive data from distant ranks */

    for (rank = 0; rank < halo->n_c_domains; rank++) {

      if (halo->c_domain_rank[rank] != local_rank)
        MPI_Irecv(&(lag_halo->recv_count[rank]),
                  1,
                  CS_MPI_LNUM,
                  halo->c_domain_rank[rank],
                  halo->c_domain_rank[rank],
                  cs_glob_mpi_comm,
                  &(lag_halo->request[request_count++]));
      else
        local_rank_id = rank;

    }

    /* We wait for posting all receives
       (often recommended in the past, apparently not anymore) */

#if 0
    MPI_Barrier(cs_glob_mpi_comm)
#endif

    /* Send data to distant ranks */

    for (rank = 0; rank < halo->n_c_domains; rank++) {

      /* If this is not the local rank */

      if (halo->c_domain_rank[rank] != local_rank)
        MPI_Isend(&(lag_halo->send_count[rank]),
                  1,
                  CS_MPI_LNUM,
                  halo->c_domain_rank[rank],
                  local_rank,
                  cs_glob_mpi_comm,
                  &(lag_halo->request[request_count++]));

    }

    /* Wait for all exchanges */

    MPI_Waitall(request_count, lag_halo->request, lag_halo->status);

  }
#endif /* defined(HAVE_MPI) */

  /* Copy local values in case of periodicity */

  if (halo->n_transforms > 0)
    if (local_rank_id > -1)
      lag_halo->recv_count[local_rank_id] = lag_halo->send_count[local_rank_id];

}

/*----------------------------------------------------------------------------
 * Exchange particle records: records sent to halo rank r are in send_rec
 * at positions [send_shift[r], send_shift[r] + send_count[r][, and records
 * received from halo rank r are stored in recv_rec at positions
 * [recv_shift[r], recv_shift[r] + recv_count[r][ (local copy in case of
 * periodicity).
 *
 * parameters:
 *  halo        <-- pointer to a cs_halo_t structure
 *  lag_halo    <-> pointer to a cs_lagr_halo_t structure
 *  send_rec    <-- records to send
 *  recv_rec    --> received records
 *  local_copy  <-- copy local records (periodicity) on host
 *----------------------------------------------------------------------------*/

#if defined(__INTEL_COMPILER)
#if __INTEL_COMPILER < 1800
#pragma optimization_level 1 /* Bug with O2 or above with icc 17.0.0 20160721 */
#endif
#endif

static void
_exchange_particle_records(const cs_halo_t       *halo,
                           cs_lagr_halo_t        *lag_halo,
                           const unsigned char   *send_rec,
                           unsigned char         *recv_rec,
                           bool                   local_copy)
{
  int local_rank_id = (cs_glob_n_ranks == 1) ? 0 : -1;

  const size_t tot_extents = lag_halo->extents;

#if defined(HAVE_MPI)

  if (cs_glob_n_ranks > 1) {

    int  rank;
    int  request_count = 0;
    const int  local_rank = cs_glob_rank_id;

    /* Receive data from distant ranks */

    for (rank = 0; rank < halo->n_c_domains; rank++) {

      cs_lnum_t shift = lag_halo->recv_shift[rank];

      if (lag_halo->recv_count[rank] > 0) {

        if (halo->c_domain_rank[rank] != local_rank) {
          void  *recv_buf = recv_rec + tot_extents*shift;
          MPI_Irecv(recv_buf,
                    lag_halo->recv_count[rank],
                    _cs_mpi_particle_type,
                    halo->c_domain_rank[rank],
                    halo->c_domain_rank[rank],
                    cs_glob_mpi_comm,
                    &(lag_halo->request[request_count++]));
        }
        else
          local_rank_id = rank;

      }

    }

    /* We wait for posting all receives
       (often recommended in the past, apparently not anymore) */

#if 0
    MPI_Barrier(cs_glob_mpi_comm);
#endif

    /* Send data to distant ranks */

    for (rank = 0; rank < halo->n_c_domains; rank++) {

      /* If this is not the local rank */

      if (   halo->c_domain_rank[rank] != local_rank
          && lag_halo->send_count[rank] > 0) {
        cs_lnum_t shift = lag_halo->send_shift[rank];
        const void  *send_buf = send_rec + tot_extents*shift;
        MPI_Isend(send_buf,
                  lag_halo->send_count[rank],
                  _cs_mpi_particle_type,
                  halo->c_domain_rank[rank],
                  local_rank,
                  cs_glob_mpi_comm,
                  &(lag_halo->request[request_count++]));

      }

    }

    /* Wait for all exchanges */

    MPI_Waitall(request_count, lag_halo->request, lag_halo->status);

  }
#endif /* defined(HAVE_MPI) */

  /* Copy local values in case of periodicity */

  if (halo->n_transforms > 0 && local_copy) {
    if (local_rank_id > -1) {
      assert(   lag_halo->recv_count[local_rank_id]
             == lag_halo->send_count[local_rank_id]);
      memcpy(recv_rec + tot_extents*lag_halo->recv_shift[local_rank_id],
             send_rec + tot_extents*lag_halo->send_shift[local_rank_id],
             tot_extents*lag_halo->send_count[local_rank_id]);
    }
  }
}

/*----------------------------------------------------------------------------
 * Exchange particles
 *
 * parameters:
 *  halo           <-- pointer to a cs_halo_t structure
 *  lag_halo       <-> pointer to a cs_lagr_halo_t structure
 *  p_set          <-- set of particles to update
 *  particle_range <-> start and past-the-end ids of tracked particles
 *----------------------------------------------------------------------------*/

static void
_exchange_particles(const cs_halo_t         *halo,
                    cs_lagr_halo_t          *lag_halo,
                    cs_lagr_particle_set_t  &p_set,
                    cs_lnum_t                particle_range[2])
{
  const size_t tot_extents = lag_halo->extents;

  /* Particles are exchanged as contiguous records, received in a
     temporary buffer (particle data is stored by structure of arrays) */

  cs_lnum_t n_recv_particles = 0;
  for (int rank = 0; rank < halo->n_c_domains; rank++)
    n_recv_particles += lag_halo->recv_count[rank];

  unsigned char *recv_rec = nullptr;
  CS_MALLOC(recv_rec, tot_extents*n_recv_particles, unsigned char);

  _exchange_particle_records(halo, lag_halo, lag_halo->send_buf, recv_rec,
                             true);

  for (cs_lnum_t i = 0; i < n_recv_particles; i++)
    p_set.unpack(recv_rec + tot_extents*i, p_set.n_particles + i);

  CS_FREE(recv_rec);

  /* Update particle count and weight */

  cs_real_t tot_weight = 0.;

  for (cs_lnum_t i = 0; i < n_recv_particles; i++) {

    cs_lnum_t j = p_set.n_particles + i;

    cs_real_t cur_part_stat_weight
      = p_set.stat_weight(j);

    tot_weight += cur_part_stat_weight;
    _tracking_info(p_set, j)->state = CS_LAGR_PART_TO_SYNC;
  }

  p_set.n_particles += n_recv_particles;
  p_set.weight += tot_weight;

  particle_range[1] += n_recv_particles;
}

/*----------------------------------------------------------------------------
 * Determine particle halo sizes
 *
 * parameters:
 *   mesh           <-- pointer to associated mesh
 *   lag_halo       <-> pointer to particle halo structure to update
 *   p_set          <-- set of particles to update
 *   particle_range <-- start and past-the-end ids of tracked particles
 *----------------------------------------------------------------------------*/

static void
_lagr_halo_count(const cs_mesh_t               *mesh,
                 cs_lagr_halo_t                *lag_halo,
                 cs_lagr_particle_set_t        &p_set,
                 const cs_lnum_t                particle_range[2])
{
  cs_lnum_t  i, ghost_id;

  cs_lnum_t  n_recv_particles = 0, n_send_particles = 0;

  const cs_halo_t  *halo = mesh->halo;

  /* Initialization */

  for (i = 0; i < halo->n_c_domains; i++) {
    lag_halo->send_count[i] = 0;
    lag_halo->recv_count[i] = 0;
  }

  /* Loop on particles to count number of particles to send on each rank */

  for (cs_lnum_t p_id = particle_range[0]; p_id < particle_range[1]; p_id++) {

    if (_get_tracking_info(p_set, p_id)->state == CS_LAGR_PART_TO_SYNC_NEXT) {

      ghost_id =   p_set.cell_id(p_id)
                 - mesh->n_cells;

      assert(ghost_id >= 0);
      lag_halo->send_count[lag_halo->rank[ghost_id]] += 1;

    }

  } /* End of loop on particles */

  /* Exchange counters */

  _exchange_counter(halo, lag_halo);

  for (i = 0; i < halo->n_c_domains; i++) {
    n_recv_particles += lag_halo->recv_count[i];
    n_send_particles += lag_halo->send_count[i];
  }

  lag_halo->send_shift[0] = 0;
  lag_halo->recv_shift[0] = 0;

  for (i = 1; i < halo->n_c_domains; i++) {

    lag_halo->send_shift[i] =  lag_halo->send_shift[i-1]
                             + lag_halo->send_count[i-1];

    lag_halo->recv_shift[i] =  lag_halo->recv_shift[i-1]
                             + lag_halo->recv_count[i-1];

  }

  /* Resize particle set and/or halo only if needed */

  p_set.resize(p_set.n_particles + n_recv_particles);
  _resize_lagr_halo(lag_halo, n_send_particles);
}

/*----------------------------------------------------------------------------
 * Return the id on a distant rank of a face shared with this rank.
 *
 * parameters:
 *   face_ifs     <-- interface set of faces
 *   search_rank  <-- distant rank
 *   face_id      <-- local face id
 *
 * returns:
 *   matching face id on the distant rank
 *----------------------------------------------------------------------------*/

static cs_lnum_t
_distant_face_id(const cs_interface_set_t  *face_ifs,
                 int                        search_rank,
                 cs_lnum_t                  face_id)
{
  assert(face_ifs != nullptr);

  const cs_interface_t  *interface = nullptr;
  const int  n_interfaces = cs_interface_set_size(face_ifs);

  int k;
  for (k = 0; k < n_interfaces; k++) {
    interface = cs_interface_set_get(face_ifs, k);
    if (cs_interface_rank(interface) == search_rank)
      break;
  }

  if (k == n_interfaces)
    bft_error(__FILE__, __LINE__, 0,
              _(" Cannot find the relative distant rank.\n"));

  cs_lnum_t n_entities = cs_interface_size(interface);
  const cs_lnum_t *local_num = cs_interface_get_elt_ids(interface);

  cs_lnum_t id = cs_search_binary(n_entities, face_id, local_num);

  if (id == -1)
    bft_error(__FILE__, __LINE__, 0,
              _(" Cannot find the relative distant face id.\n"));

  const cs_lnum_t *dist_ids = cs_interface_get_match_ids(interface);

  return dist_ids[id];
}

/*----------------------------------------------------------------------------
 * Update particle sets, including halo synchronization.
 *
 * parameters:
 *   p_set          <-> reference to particles to update
 *   particle_range <-> start and past-the-end ids of tracked particles
 *
 * returns:
 *   1 if displacement needs to continue, 0 if finished
 *----------------------------------------------------------------------------*/

static int
_sync_particle_set(cs_lagr_particle_set_t  &p_set,
                   cs_lnum_t                particle_range[2])
{
  CS_PROFILE_FUNC_RANGE();

  cs_lnum_t  tr_id, rank, shift, ghost_id;
  cs_real_t matrix[3][4];

  cs_lnum_t  particle_count = 0;

  cs_lnum_t  n_merged_particles = 0;

  cs_lnum_t  n_exit_particles = 0;
  cs_lnum_t  n_failed_particles = 0;

  cs_real_t  exit_weight = 0.0;
  cs_real_t  merged_weight = 0.0;
  cs_real_t  fail_weight = 0.0;
  cs_real_t  tot_weight = 0.0;

  cs_lagr_track_builder_t  *builder = _particle_track_builder;
  cs_lagr_halo_t  *lag_halo = builder->halo;

  const size_t extents = p_set.p_am->extents;

  const cs_mesh_t  *mesh = cs_glob_mesh;
  const cs_halo_t  *halo = mesh->halo;
  const fvm_periodicity_t *periodicity = mesh->periodicity;
  const cs_interface_set_t  *face_ifs = builder->face_ifs;

  int continue_displacement = 0;

  if (halo != nullptr) {

    _lagr_halo_count(mesh, lag_halo, p_set, particle_range);

    for (cs_lnum_t i = 0; i < halo->n_c_domains; i++) {
      lag_halo->send_count[i] = 0;
    }
  }

  /* Loop on particles, transferring particles to synchronize to send_buf
     for particle set, and removing particles that otherwise exited the domain */

  for (cs_lnum_t p_id = particle_range[0]; p_id < particle_range[1]; p_id++) {

    cs_lagr_tracking_info_t *p_info = _tracking_info(p_set, p_id);
    cs_lagr_tracking_state_t cur_part_state = p_info->state;

    cs_real_t cur_part_stat_weight
      = p_set.stat_weight(p_id);

    /* Particle changes domain */

    if (cur_part_state == CS_LAGR_PART_TO_SYNC_NEXT) {

      continue_displacement = 1;

      ghost_id =   p_set.cell_id(p_id)
                 - halo->n_local_elts;
      rank = lag_halo->rank[ghost_id];
      tr_id = lag_halo->transform_id[ghost_id];

      p_set.cell_id(p_id) = lag_halo->dist_cell_id[ghost_id];

      shift = lag_halo->send_shift[rank] + lag_halo->send_count[rank];

      /* Update if needed last_face_num */

      if (tr_id >= 0) { /* Same initialization as in previous algorithm */

        _tracking_info(p_set, p_id)->last_face_id = -1;

      }

      else {

        if (cs_glob_n_ranks > 1)
          _tracking_info(p_set, p_id)->last_face_id
            = _distant_face_id(face_ifs, halo->c_domain_rank[rank],
                               _get_tracking_info(p_set, p_id)->last_face_id);
      }

      /* Periodicity treatment.
         Note that for purposes such as postprocessing of trajectories,
         we also apply periodicity transformations to values at the previous
         time step, so that previous/current data is consistent relative to the
         new position */

      if (tr_id >= 0) {

        /* Transform coordinates */

        fvm_periodicity_type_t  perio_type
          = fvm_periodicity_get_type(periodicity, tr_id);

        int rev_id = fvm_periodicity_get_reverse_id(mesh->periodicity, tr_id);

        fvm_periodicity_get_matrix(periodicity, rev_id, matrix);

        /* Apply transformation to the coordinates in any case */

        _apply_vector_transfo((const cs_real_t (*)[4])matrix,
          p_set.coords(p_id));

        _apply_vector_transfo((const cs_real_t (*)[4])matrix,
                              _tracking_info(p_set, p_id)->start_coords);

        _apply_vector_transfo
          ((const cs_real_t (*)[4])matrix,
           _tracking_info(p_set, p_id)->end_coords);

        _apply_vector_transfo((const cs_real_t (*)[4])matrix,
          p_set.coords_prev(p_id));

        /* Apply rotation to velocity vectors in case of rotation */

        if (perio_type >= FVM_PERIODICITY_ROTATION) {

          /* Rotation of the velocity */

          _apply_vector_rotation((const cs_real_t (*)[4])matrix,
            p_set.velocity(p_id));

          _apply_vector_rotation((const cs_real_t (*)[4])matrix,
              p_set.velocity_prev(p_id));

          /* Rotation of the velocity seen */

          _apply_vector_rotation((const cs_real_t (*)[4])matrix,
            p_set.velocity_seen(p_id));

          _apply_vector_rotation((const cs_real_t (*)[4])matrix,
            p_set.velocity_seen_prev(p_id));

        } /* Specific treatment in case of rotation for the velocities */

      } /* End of periodicity treatment */

      p_set.pack(p_id, lag_halo->send_buf + extents*shift);

      lag_halo->send_count[rank] += 1;

      /* Remove the particle from the local set (do not copy it) */

    } /* TO_SYNC */

    /* Particle remains in domain */

    else if (cur_part_state == CS_LAGR_PART_MERGED) {
      n_merged_particles++;
      merged_weight += cur_part_stat_weight;
    }

    else if (cur_part_state < CS_LAGR_PART_OUT) {

      if (particle_count + particle_range[0] < p_id) {
        p_set.copy_particle(particle_count + particle_range[0], p_id);
      }

      particle_count += 1;
      tot_weight += cur_part_stat_weight;

    }

    /* Particle exits domain */

    else if (cur_part_state < CS_LAGR_PART_ERR) {
      n_exit_particles++;
      exit_weight += cur_part_stat_weight;
    }

    else {
      n_failed_particles++;
      fail_weight += cur_part_stat_weight;
    }
  } /* End of loop on particles */

  p_set.n_particles += particle_count - particle_range[1]
                                           + particle_range[0];
  particle_range[1] = particle_range[0] + particle_count;
  /* Only the weight of within particle_range if different from the whole set*/
  p_set.weight = tot_weight;

  p_set.n_part_out += n_exit_particles;
  p_set.weight_out += exit_weight;

  p_set.n_failed_part += n_failed_particles;
  p_set.weight_failed += fail_weight;

  p_set.n_part_merged += n_merged_particles;
  p_set.weight_merged += merged_weight;

  /* Exchange particles, then update set */

  if (halo != nullptr)
    _exchange_particles(halo, lag_halo, p_set, particle_range);

  cs_parall_max(1, CS_INT_TYPE, &continue_displacement);

  return continue_displacement;
}

/*----------------------------------------------------------------------------
 * Update particle set structures with dispatch loops: same result as
 * _sync_particle_set, whose counts, weights and destinations are computed on
 * host from small arrays (in the same order), the particle data remaining on
 * the device.
 *
 * Particles changing cell through a periodicity or a rank boundary are
 * updated and packed on the device to contiguous records, exchanged
 * (_exchange_particle_records), then unpacked after the kept particles, in
 * the order of _exchange_particles.
 *
 * parameters:
 *   p_set          <-> reference to particle set
 *   particle_range <-> start and past-the-end ids of tracked particles
 *   recv_s_id      --> id of the first received particle (particles to
 *                      propagate at the next displacement step are in
 *                      [recv_s_id, particle_range[1][)
 *
 * returns:
 *   1 if displacement needs to continue, 0 if finished
 *----------------------------------------------------------------------------*/

static int
_sync_particle_set_dispatch(cs_lagr_particle_set_t  &p_set,
                            cs_lnum_t                particle_range[2],
                            cs_lnum_t               *recv_s_id)
{
  CS_PROFILE_FUNC_RANGE();

  const cs_mesh_t *mesh = cs_glob_mesh;
  const cs_halo_t *halo = mesh->halo;
  const fvm_periodicity_t *periodicity = mesh->periodicity;
  cs_lagr_halo_t *lag_halo = _particle_track_builder->halo;
  const cs_interface_set_t *face_ifs = _particle_track_builder->face_ifs;

  const cs_lnum_t r_s = particle_range[0];
  const cs_lnum_t n_r = particle_range[1] - particle_range[0];
  const size_t extents = p_set.p_am->extents;

  cs_dispatch_context ctx;
  ctx.set_use_gpu(true);

  /* Particle states, weights, cells and last faces, for the host part */

  cs_lnum_t *p_state = nullptr, *p_cell = nullptr, *p_lface = nullptr;
  cs_real_t *p_weight = nullptr;
  CS_MALLOC_HD(p_state, n_r, cs_lnum_t, cs_alloc_mode);
  CS_MALLOC_HD(p_cell, n_r, cs_lnum_t, cs_alloc_mode);
  CS_MALLOC_HD(p_lface, n_r, cs_lnum_t, cs_alloc_mode);
  CS_MALLOC_HD(p_weight, n_r, cs_real_t, cs_alloc_mode);

  {
    const cs::lagr::particle_view pv = p_set.view();
    ctx.parallel_for(n_r, [=] CS_F_HOST_DEVICE (cs_lnum_t i) {
      const cs_lnum_t p_id = r_s + i;
      const cs_lagr_tracking_info_t *p_info
        = reinterpret_cast<const cs_lagr_tracking_info_t *>(pv.data(p_id));
      p_state[i] = p_info->state;
      p_cell[i] = pv.cell_id(p_id);
      p_lface[i] = p_info->last_face_id;
      p_weight[i] = pv.stat_weight(p_id);
    });
    ctx.wait();
  }

  cs_lagr_prefetch_d2h(p_state, n_r * sizeof(cs_lnum_t));
  cs_lagr_prefetch_d2h(p_cell, n_r * sizeof(cs_lnum_t));
  cs_lagr_prefetch_d2h(p_lface, n_r * sizeof(cs_lnum_t));
  cs_lagr_prefetch_d2h(p_weight, n_r * sizeof(cs_real_t));

  /* Send and receive counts (as _lagr_halo_count) */

  cs_lnum_t n_send = 0, n_recv = 0;

  if (halo != nullptr) {
    for (int i = 0; i < halo->n_c_domains; i++) {
      lag_halo->send_count[i] = 0;
      lag_halo->recv_count[i] = 0;
    }
    for (cs_lnum_t i = 0; i < n_r; i++) {
      if (p_state[i] == CS_LAGR_PART_TO_SYNC_NEXT) {
        const cs_lnum_t ghost_id = p_cell[i] - mesh->n_cells;
        assert(ghost_id >= 0);
        lag_halo->send_count[lag_halo->rank[ghost_id]] += 1;
      }
    }

    _exchange_counter(halo, lag_halo);

    lag_halo->send_shift[0] = 0;
    lag_halo->recv_shift[0] = 0;
    for (int i = 0; i < halo->n_c_domains; i++) {
      n_send += lag_halo->send_count[i];
      n_recv += lag_halo->recv_count[i];
      if (i > 0) {
        lag_halo->send_shift[i] =   lag_halo->send_shift[i-1]
                                  + lag_halo->send_count[i-1];
        lag_halo->recv_shift[i] =   lag_halo->recv_shift[i-1]
                                  + lag_halo->recv_count[i-1];
      }
    }

    p_set.resize(p_set.n_particles + n_recv);

    for (int i = 0; i < halo->n_c_domains; i++)
      lag_halo->send_count[i] = 0;
  }

  /* Counts, weights and destinations (as in _sync_particle_set) */

  cs_lnum_t *src_id = nullptr, *s_src = nullptr, *s_pos = nullptr;
  cs_lnum_t *s_tr = nullptr, *s_cell = nullptr, *s_lface = nullptr;
  CS_MALLOC_HD(src_id, n_r, cs_lnum_t, cs_alloc_mode);
  CS_MALLOC_HD(s_src, cs::max(n_send, 1), cs_lnum_t, cs_alloc_mode);
  CS_MALLOC_HD(s_pos, cs::max(n_send, 1), cs_lnum_t, cs_alloc_mode);
  CS_MALLOC_HD(s_tr, cs::max(n_send, 1), cs_lnum_t, cs_alloc_mode);
  CS_MALLOC_HD(s_cell, cs::max(n_send, 1), cs_lnum_t, cs_alloc_mode);
  CS_MALLOC_HD(s_lface, cs::max(n_send, 1), cs_lnum_t, cs_alloc_mode);

  cs_lnum_t particle_count = 0, j = 0;
  cs_lnum_t n_merged_particles = 0, n_exit_particles = 0;
  cs_lnum_t n_failed_particles = 0;
  cs_real_t exit_weight = 0., merged_weight = 0., fail_weight = 0.;
  cs_real_t tot_weight = 0.;
  int continue_displacement = 0;

  for (cs_lnum_t i = 0; i < n_r; i++) {
    const cs_lnum_t state = p_state[i];
    const cs_real_t w = p_weight[i];
    if (state == CS_LAGR_PART_TO_SYNC_NEXT) {
      continue_displacement = 1;
      const cs_lnum_t ghost_id = p_cell[i] - halo->n_local_elts;
      const int rank = lag_halo->rank[ghost_id];
      const int tr_id = lag_halo->transform_id[ghost_id];
      s_src[j] = r_s + i;
      s_pos[j] = lag_halo->send_shift[rank] + lag_halo->send_count[rank];
      s_tr[j] = tr_id;
      s_cell[j] = lag_halo->dist_cell_id[ghost_id];
      if (tr_id >= 0)
        s_lface[j] = -1;
      else if (cs_glob_n_ranks > 1)
        s_lface[j] = _distant_face_id(face_ifs, halo->c_domain_rank[rank],
                                      p_lface[i]);
      else
        s_lface[j] = p_lface[i];
      lag_halo->send_count[rank] += 1;
      j++;
    }
    else if (state == CS_LAGR_PART_MERGED) {
      n_merged_particles++;
      merged_weight += w;
    }
    else if (state < CS_LAGR_PART_OUT) {
      src_id[particle_count] = r_s + i;
      particle_count += 1;
      tot_weight += w;
    }
    else if (state < CS_LAGR_PART_ERR) {
      n_exit_particles++;
      exit_weight += w;
    }
    else {
      n_failed_particles++;
      fail_weight += w;
    }
  }

  assert(j == n_send);

  /* Periodicity transformations (reverse matrices) */

  const int n_tr = (periodicity != nullptr) ? halo->n_transforms : 0;
  cs_real_t *tr_matrix = nullptr;
  int *tr_rotation = nullptr;
  CS_MALLOC_HD(tr_matrix, 12*cs::max(n_tr, 1), cs_real_t, cs_alloc_mode);
  CS_MALLOC_HD(tr_rotation, cs::max(n_tr, 1), int, cs_alloc_mode);
  for (int tr_id = 0; tr_id < n_tr; tr_id++) {
    cs_real_t matrix[3][4];
    const int rev_id = fvm_periodicity_get_reverse_id(periodicity, tr_id);
    fvm_periodicity_get_matrix(periodicity, rev_id, matrix);
    for (int k = 0; k < 3; k++)
      for (int l = 0; l < 4; l++)
        tr_matrix[12*tr_id + 4*k + l] = matrix[k][l];
    tr_rotation[tr_id]
      = (   fvm_periodicity_get_type(periodicity, tr_id)
         >= FVM_PERIODICITY_ROTATION) ? 1 : 0;
  }

  /* Update and pack particles to send */

  unsigned char *send_rec = nullptr, *recv_rec = nullptr;
  CS_MALLOC_HD(send_rec, extents * cs::max(n_send, 1), unsigned char,
               cs_alloc_mode);
  CS_MALLOC_HD(recv_rec, extents * cs::max(n_recv, 1), unsigned char,
               cs_alloc_mode);

  if (n_send > 0) {
    cs_lagr_prefetch_h2d(s_src, n_send * sizeof(cs_lnum_t));
    cs_lagr_prefetch_h2d(s_pos, n_send * sizeof(cs_lnum_t));
    cs_lagr_prefetch_h2d(s_tr, n_send * sizeof(cs_lnum_t));
    cs_lagr_prefetch_h2d(s_cell, n_send * sizeof(cs_lnum_t));
    cs_lagr_prefetch_h2d(s_lface, n_send * sizeof(cs_lnum_t));
    cs_lagr_prefetch_h2d(tr_matrix, 12*cs::max(n_tr, 1) * sizeof(cs_real_t));
    cs_lagr_prefetch_h2d(tr_rotation, cs::max(n_tr, 1) * sizeof(int));

    const cs::lagr::particle_view pv = p_set.view();

    ctx.parallel_for(n_send, [=] CS_F_HOST_DEVICE (cs_lnum_t k) {
      const cs_lnum_t p_id = s_src[k];
      cs_lagr_tracking_info_t *p_info
        = reinterpret_cast<cs_lagr_tracking_info_t *>(pv.data(p_id));

      pv.cell_id(p_id) = s_cell[k];
      p_info->last_face_id = s_lface[k];

      const int tr_id = s_tr[k];
      if (tr_id >= 0) {
        const cs_real_t *m = tr_matrix + 12*tr_id;
        cs_real_t *v_t[4] = {pv.coords(p_id), p_info->start_coords,
                             p_info->end_coords, pv.coords_prev(p_id)};
        for (int l = 0; l < 4; l++) {
          cs_real_t *v = v_t[l];
          const cs_real_t t[4] = {v[0], v[1], v[2], 1};
          for (int a = 0; a < 3; a++)
            v[a] = 0.;
          for (int a = 0; a < 3; a++) {
            for (int b = 0; b < 4; b++)
              v[a] += m[4*a + b]*t[b];
          }
        }

        if (tr_rotation[tr_id]) {
          cs_real_t *v_r[4] = {pv.velocity(p_id), pv.velocity_prev(p_id),
                               pv.velocity_seen(p_id),
                               pv.velocity_seen_prev(p_id)};
          for (int l = 0; l < 4; l++) {
            cs_real_t *v = v_r[l];
            const cs_real_t v_in[3] = {v[0], v[1], v[2]};
            v[0] = m[0]*v_in[0] + m[1]*v_in[1] + m[2]*v_in[2];
            v[1] = m[4]*v_in[0] + m[5]*v_in[1] + m[6]*v_in[2];
            v[2] = m[8]*v_in[0] + m[9]*v_in[1] + m[10]*v_in[2];
          }
        }
      }
    });
    ctx.wait();

    p_set.pack_list(n_send, s_src, s_pos, send_rec, true);
  }

  /* Compact kept particles (particles already at their place are
     skipped) */

  cs_lnum_t k_s = 0;
  while (k_s < particle_count && src_id[k_s] == r_s + k_s)
    k_s++;

  if (k_s < particle_count) {
    cs_lagr_prefetch_h2d(src_id + k_s,
                         (particle_count - k_s) * sizeof(cs_lnum_t));
    p_set.gather(r_s + k_s, particle_count - k_s, src_id + k_s, true);
  }

  p_set.n_particles += particle_count - n_r;
  particle_range[1] = particle_range[0] + particle_count;

  p_set.weight = tot_weight;
  p_set.n_part_out += n_exit_particles;
  p_set.weight_out += exit_weight;
  p_set.n_failed_part += n_failed_particles;
  p_set.weight_failed += fail_weight;
  p_set.n_part_merged += n_merged_particles;
  p_set.weight_merged += merged_weight;

  /* Exchange, then append received particles (as in _exchange_particles) */

  *recv_s_id = p_set.n_particles;

  if (halo != nullptr) {

    /* Records exchanged with other ranks go through the host; records
       of the local rank (periodicity) are copied on the device */

    int local_rank_id = (cs_glob_n_ranks == 1) ? 0 : -1;
    for (int r = 0; r < halo->n_c_domains; r++) {
      if (cs_glob_n_ranks > 1 && halo->c_domain_rank[r] == cs_glob_rank_id)
        local_rank_id = r;
    }
    for (int r = 0; r < halo->n_c_domains; r++) {
      if (r != local_rank_id && lag_halo->send_count[r] > 0)
        cs_lagr_prefetch_d2h(send_rec + extents*lag_halo->send_shift[r],
                             extents*lag_halo->send_count[r]);
    }

    _exchange_particle_records(halo, lag_halo, send_rec, recv_rec, false);

    for (int r = 0; r < halo->n_c_domains; r++) {
      if (r != local_rank_id && lag_halo->recv_count[r] > 0)
        cs_lagr_prefetch_h2d(recv_rec + extents*lag_halo->recv_shift[r],
                             extents*lag_halo->recv_count[r]);
    }

    if (   halo->n_transforms > 0 && local_rank_id > -1
        && lag_halo->send_count[local_rank_id] > 0) {
      assert(   lag_halo->recv_count[local_rank_id]
             == lag_halo->send_count[local_rank_id]);
      const uint32_t *src = reinterpret_cast<const uint32_t *>
        (send_rec + extents*lag_halo->send_shift[local_rank_id]);
      uint32_t *dst = reinterpret_cast<uint32_t *>
        (recv_rec + extents*lag_halo->recv_shift[local_rank_id]);
      const cs_lnum_t n_w = extents*lag_halo->send_count[local_rank_id] / 4;
      ctx.parallel_for(n_w, [=] CS_F_HOST_DEVICE (cs_lnum_t k) {
        dst[k] = src[k];
      });
      ctx.wait();
    }
  }

  if (n_recv > 0) {
    const cs_lnum_t r_recv = p_set.n_particles;
    p_set.unpack_list(n_recv, recv_rec, r_recv, true);

    /* State and weight of received particles (weights summed on host,
       in order) */

    cs_real_t *r_weight = nullptr;
    CS_MALLOC_HD(r_weight, n_recv, cs_real_t, cs_alloc_mode);

    const cs::lagr::particle_view pv = p_set.view();
    ctx.parallel_for(n_recv, [=] CS_F_HOST_DEVICE (cs_lnum_t k) {
      cs_lagr_tracking_info_t *p_info
        = reinterpret_cast<cs_lagr_tracking_info_t *>(pv.data(r_recv + k));
      p_info->state = CS_LAGR_PART_TO_SYNC;
      r_weight[k] = pv.stat_weight(r_recv + k);
    });
    ctx.wait();

    cs_lagr_prefetch_d2h(r_weight, n_recv * sizeof(cs_real_t));
    cs_real_t recv_weight = 0.;
    for (cs_lnum_t k = 0; k < n_recv; k++)
      recv_weight += r_weight[k];
    CS_FREE(r_weight);

    p_set.n_particles += n_recv;
    p_set.weight += recv_weight;
    particle_range[1] += n_recv;
  }

  CS_FREE(recv_rec);
  CS_FREE(send_rec);
  CS_FREE(tr_rotation);
  CS_FREE(tr_matrix);
  CS_FREE(s_lface);
  CS_FREE(s_cell);
  CS_FREE(s_tr);
  CS_FREE(s_pos);
  CS_FREE(s_src);
  CS_FREE(src_id);
  CS_FREE(p_weight);
  CS_FREE(p_lface);
  CS_FREE(p_cell);
  CS_FREE(p_state);

  cs_parall_max(1, CS_INT_TYPE, &continue_displacement);

  return continue_displacement;
}

/*----------------------------------------------------------------------------
 * Update particle set structures: stable ordering of particles by cell
 * (same result as _finalize_displacement), the particle data remaining on
 * the device (ordering computed on host from cell ids).
 *
 * parameters:
 *   p_set      <-> reference to particle set structure
 *----------------------------------------------------------------------------*/

static void
_finalize_displacement_dispatch(cs_lagr_particle_set_t &p_set)
{
  CS_PROFILE_FUNC_RANGE();

  const cs_lnum_t n_cells = cs_glob_mesh->n_cells;
  const cs_lnum_t n_particles = p_set.n_particles;

  cs_dispatch_context ctx;
  ctx.set_use_gpu(true);

  cs_lnum_t *p_cell = nullptr, *src_id = nullptr, *cell_idx = nullptr;
  CS_MALLOC_HD(p_cell, n_particles, cs_lnum_t, cs_alloc_mode);
  CS_MALLOC_HD(src_id, n_particles, cs_lnum_t, cs_alloc_mode);
  CS_MALLOC(cell_idx, n_cells+1, cs_lnum_t);

  {
    const cs::lagr::particle_view pv = p_set.view();
    ctx.parallel_for(n_particles, [=] CS_F_HOST_DEVICE (cs_lnum_t p_id) {
      p_cell[p_id] = pv.cell_id(p_id);
    });
    ctx.wait();
  }
  cs_lagr_prefetch_d2h(p_cell, n_particles * sizeof(cs_lnum_t));

  /* Stable counting sort by cell (as in _finalize_displacement) */

  cs_array_lnum_fill_zero(n_cells + 1, cell_idx);
  for (cs_lnum_t p_id = 0; p_id < n_particles; p_id++)
    cell_idx[p_cell[p_id] + 1] += 1;
  for (cs_lnum_t i = 1; i < n_cells; i++)
    cell_idx[i+1] += cell_idx[i];
  for (cs_lnum_t p_id = 0; p_id < n_particles; p_id++) {
    const cs_lnum_t c_id = p_cell[p_id];
    src_id[cell_idx[c_id]] = p_id;
    cell_idx[c_id] += 1;
  }

  cs_lagr_prefetch_h2d(src_id, n_particles * sizeof(cs_lnum_t));
  p_set.gather(0, n_particles, src_id, true);

  CS_FREE(cell_idx);
  CS_FREE(src_id);
  CS_FREE(p_cell);

  if (cs_glob_mesh->time_dep == CS_MESH_TRANSIENT_CONNECT)
    _particle_track_builder = _destroy_track_builder(_particle_track_builder);
}

/*----------------------------------------------------------------------------
 * Append to the particle set the particles created during the integration
 * of the SDEs (split of a deposited cluster in the multilayer resuspension
 * model, see cs_lagr_sde): they are stored after the last particle, are not
 * moved during the current displacement and are kept by _sync_particle_set.
 *
 * parameters:
 *   p_set           <-> reference to particle set structure
 *   particle_range  <-> start and past-the-end ids of tracked particles
 *   n_new_particles <-> number of created particles (reset to 0)
 *----------------------------------------------------------------------------*/

static void
_append_new_particles(cs_lagr_particle_set_t  &p_set,
                      cs_lnum_t                particle_range[2],
                      cs_lnum_t               *n_new_particles)
{
  if (*n_new_particles < 1)
    return;

  assert(particle_range[1] == p_set.n_particles);

  for (cs_lnum_t i = 0; i < *n_new_particles; i++)
    _tracking_info(p_set, p_set.n_particles + i)->state
      = CS_LAGR_PART_TREATED;

  p_set.n_particles += *n_new_particles;
  particle_range[1] += *n_new_particles;

  *n_new_particles = 0;
}

/*----------------------------------------------------------------------------
 * Prepare for particle movement phase
 *
 * parameters:
 *   p_set          <->  reference to particle set structure
 *   particle_range <--  start and past-the-end ids of tracked particles
 *   resol_sde      <--  true  the sdes will be resolved
 *                       false only the trajectography is done
 *----------------------------------------------------------------------------*/

static void
_initialize_displacement(cs_lagr_particle_set_t  &p_set,
                         const cs_lnum_t          particle_range[2],
                         const bool               resol_sde)
{
  CS_PROFILE_FUNC_RANGE();

  /* Initialize builder if needed */

  if (_particle_track_builder == nullptr)
    _particle_track_builder
      = _init_track_builder(p_set.n_particles_max,
                            p_set.p_am->extents);

  assert(p_set.p_am->lb >= sizeof(cs_lagr_tracking_info_t));

  /* Info for rotor-stator cases; the time step should actually
     be based on the global (non-Lagrangian) time step in case
     the two differ. Currently both are in lock-step; if one
     becomes a mutiplier of the other, the rotor-movement update
     would need to be done at a frequency matching that multiplier. */

  const int *cell_rotor_num = nullptr;
  cs_real_34_t  *rot_m = nullptr;

  if (cs_turbomachinery_get_model() == CS_TURBOMACHINERY_TRANSIENT) {
    cell_rotor_num = cs_turbomachinery_get_cell_rotor_num();
    cs_real_t dt = cs_glob_lagr_time_step->dtp;
    rot_m = cs_turbomachinery_get_rotation_matrices(-1.0 * dt);
  }

  /* Prepare tracking info */

  const int cell_wise_integ = cs_glob_lagr_time_scheme->cell_wise_integ;
  const int resuspension = cs_glob_lagr_model->resuspension;
  const cs_lagr_track_step_t tracking_step_id
    = (cell_wise_integ == 1 && resol_sde) ?
      CS_LAGR_TRACK_STEP_VIRTUAL_PARTNER : CS_LAGR_TRACK_STEP_STOCHASTIC_FINAL;

  const cs_lnum_t p_s_id = particle_range[0];
  const cs_lnum_t n_p = particle_range[1] - particle_range[0];
  const cs::lagr::particle_view pv = p_set.view();

  /* Rotor-stator rotation matrices are host arrays */
  cs_dispatch_context ctx;
  ctx.set_use_gpu(_loops_on_device && cell_rotor_num == nullptr);
  const cs_real_34_t *_rot_m = rot_m;

  ctx.parallel_for(n_p, [=] CS_F_HOST_DEVICE (cs_lnum_t i) {

    const cs_lnum_t p_id = p_s_id + i;

    cs_lagr_tracking_info_t *p_info
      = reinterpret_cast<cs_lagr_tracking_info_t *>(pv.data(p_id));

    const int p_flag = pv.attr_lnum(p_id, CS_LAGR_P_FLAG);

    if (p_flag & CS_LAGR_PART_TO_DELETE)
      p_info->state = CS_LAGR_PART_OUT;

    else if (p_flag & CS_LAGR_PART_FIXED) {
      if (pv.stat_weight(p_id) <= 0.) /* == 0, use <= to avoid warning */
        p_info->state = CS_LAGR_PART_MERGED;
      else
        p_info->state = CS_LAGR_PART_STUCK;
    }

    else if (pv.tr_truncate(p_id) > 1.9) /* from previous displacement */
      p_info->state = CS_LAGR_PART_ERR;

    else {
      p_info->state = CS_LAGR_PART_TO_SYNC;
      int depo_flag = p_flag & CS_LAGR_PART_DEPOSITION_FLAGS;
      /* deposited and no resuspension: no other flag */
      if (depo_flag == CS_LAGR_PART_DEPOSITED && resuspension == 0)
        p_info->state = CS_LAGR_PART_TREATED;
    }

    if (cell_wise_integ == 1 && p_info->state != CS_LAGR_PART_TO_SYNC)
      pv.remaining_integ_time(p_id) = -1;

    p_info->last_face_id = -1;

    /* Coordinates of the particle */

    const cs_real_t *prv_part_coord = pv.coords_prev(p_id);
    for (int k = 0; k < 3; k++)
      p_info->start_coords[k] = prv_part_coord[k];

    if (cell_rotor_num != nullptr) {
      int r_num = cell_rotor_num[pv.cell_id(p_id)];
      if (r_num > 0)
        _apply_vector_transfo((const cs_real_t (*)[4])_rot_m[r_num],
                              p_info->start_coords);
    }

    pv.tr_truncate(p_id) = 0;
    pv.tr_reposition(p_id) = 0;

    /* Track either the deterministic virtual partner (cell-wise
       integration) or directly the stochastic particle */
    p_info->tracking_step_id = tracking_step_id;

  });

  ctx.wait();

  CS_FREE(rot_m);

  if (cs_glob_lagr_model->verbosity >= 2) {
    bft_printf("\n Particle set after %s\n", __func__);
    cs_lagr_particle_set_dump(&p_set);
  }
}

/*----------------------------------------------------------------------------
 * Update particle set structures: compact array.
 *
 * parameters:
 *   p_set      <-> reference to particle set structure
 *----------------------------------------------------------------------------*/

static void
_finalize_displacement(cs_lagr_particle_set_t &p_set)
{
  CS_PROFILE_FUNC_RANGE();

  const cs_lnum_t  n_cells = cs_glob_mesh->n_cells;

  const cs_lnum_t n_particles = p_set.n_particles;

  cs_lnum_t *cell_idx, *dest_id;
  CS_MALLOC(cell_idx, n_cells+1, cs_lnum_t);
  CS_MALLOC(dest_id, n_particles, cs_lnum_t);

  /* Cell index (count first) */

  cs_array_lnum_fill_zero(n_cells + 1, cell_idx);

  for (cs_lnum_t p_id = 0; p_id < n_particles; p_id++) {

    cs_lnum_t cur_part_state = _get_tracking_info(p_set, p_id)->state;

    CS_NO_WARN_IF_UNUSED(cur_part_state);
    assert(   cur_part_state < CS_LAGR_PART_OUT
           && cur_part_state != CS_LAGR_PART_TO_SYNC);

    cs_lnum_t cell_id = p_set.cell_id(p_id);

    cell_idx[cell_id+1] += 1;

  }

  /* Convert count to index */

  for (cs_lnum_t i = 1; i < n_cells; i++)
    cell_idx[i+1] += cell_idx[i];

  assert(n_particles == cell_idx[n_cells]);

  /* New particle ids (stable ordering by cell), and reordering */

  for (cs_lnum_t p_id = 0; p_id < n_particles; p_id++) {

    cs_lnum_t cell_id = p_set.cell_id(p_id);

    assert(cell_id > -1);

    dest_id[p_id] = cell_idx[cell_id];

    cell_idx[cell_id] += 1;

  }

  p_set.reorder(dest_id);

  CS_FREE(dest_id);
  CS_FREE(cell_idx);

  if (cs_glob_lagr_model->verbosity >= 2) {
    bft_printf("\n Particle set after %s\n", __func__);
    cs_lagr_particle_set_dump(&p_set);
  }

  if (cs_glob_mesh->time_dep == CS_MESH_TRANSIENT_CONNECT)
    _particle_track_builder = _destroy_track_builder(_particle_track_builder);
}

/*----------------------------------------------------------------------------
 * Check whether the physical model is available in device loops: thermal
 * model with the temperature seen, the particle temperature (without
 * radiative transfer), diameter and mass equations; cooling tower droplet
 * model with the non cell-wise scheme, without deposition (the water vapour
 * budget of a cell is consumed by its droplets in particle order).
 *----------------------------------------------------------------------------*/

static bool
_physical_model_on_device(void)
{
  const cs_lagr_specific_physics_t *sp = cs_glob_lagr_specific_physics;
  const cs_lagr_model_t *lagr_model = cs_glob_lagr_model;

  if (cs_glob_lagr_extra_module->temperature == nullptr)
    return false;

  if (lagr_model->physical_model == CS_LAGR_PHYS_HEAT)
    return (   sp->solve_temperature == 0
            || cs_glob_lagr_extra_module->radiative_model == 0);

  else if (lagr_model->physical_model == CS_LAGR_PHYS_CTWR)
    return (   cs_glob_lagr_time_scheme->cell_wise_integ == 0
            && lagr_model->deposition == 0);

  return false;
}

/*----------------------------------------------------------------------------
 * Check whether the particle SDEs of the non cell-wise scheme can be
 * integrated with device-callable functions only.
 *
 * This requires the particle loops on device option, and excludes the
 * user per-particle functions (characteristic times, external forces,
 * SDEs of user variables, called afterwards on host), the physical models,
 * non-spherical particles, molecular diffusion, the 2nd order scheme and
 * NEPTUNE_CFD.
 *----------------------------------------------------------------------------*/

static bool
_sde_dispatch_is_available(void)
{
  const cs_lagr_model_t *lagr_model = cs_glob_lagr_model;

  return (   _loops_on_device
          && cs_glob_lagr_time_scheme->t_order == 1
          && lagr_model->cs_used == 1
          && lagr_model->shape == CS_LAGR_SHAPE_SPHERE_MODEL
          && (   lagr_model->physical_model == CS_LAGR_PHYS_OFF
              || _physical_model_on_device())
          && !(   lagr_model->molecular_diffusion_position
               && lagr_model->deposition > 0));
}

/*----------------------------------------------------------------------------
 * Integrate the cooling tower droplet model (non cell-wise scheme) in a
 * dispatch loop over cells, each cell processing its droplets in particle
 * order (same result as cs_lagr_sde_model called for each particle, the
 * water vapour budget of a cell being shared by its droplets).
 *
 * parameters:
 *   ctx  <-> dispatch context
 *   pv   <-- particle view
 *   dtp  <-- Lagrangian time step
 *----------------------------------------------------------------------------*/

static void
_sde_ctwr_dispatch(cs_dispatch_context            &ctx,
                   const cs::lagr::particle_view  &pv,
                   cs_real_t                       dtp)
{
  CS_PROFILE_FUNC_RANGE();

  const cs_lnum_t n_cells = cs_glob_mesh->n_cells;
  const cs_lnum_t n_particles = pv.n_particles;

  /* Starting cell of droplets (-1 for fixed particles, not integrated) */

  cs_lnum_t *p_cell = nullptr, *cell_s = nullptr, *cell_e = nullptr;
  cs_lnum_t *order = nullptr;
  CS_MALLOC_HD(p_cell, n_particles, cs_lnum_t, cs_alloc_mode);
  CS_MALLOC_HD(cell_s, n_cells, cs_lnum_t, cs_alloc_mode);
  CS_MALLOC_HD(cell_e, n_cells, cs_lnum_t, cs_alloc_mode);
  CS_MALLOC_HD(order, n_particles, cs_lnum_t, cs_alloc_mode);

  ctx.parallel_for(n_particles, [=] CS_F_HOST_DEVICE (cs_lnum_t p_id) {
    p_cell[p_id] = (pv.flag(p_id, CS_LAGR_PART_FIXED)) ?
      -1 : pv.cell_id_prev(p_id);
  });
  ctx.wait();
  cs_lagr_prefetch_d2h(p_cell, n_particles * sizeof(cs_lnum_t));

  /* Stable ordering of droplets by cell (on host) */

  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++)
    cell_e[c_id] = 0;
  for (cs_lnum_t p_id = 0; p_id < n_particles; p_id++) {
    if (p_cell[p_id] > -1)
      cell_e[p_cell[p_id]] += 1;
  }
  cs_lnum_t shift = 0;
  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
    cell_s[c_id] = shift;
    shift += cell_e[c_id];
    cell_e[c_id] = cell_s[c_id];
  }
  for (cs_lnum_t p_id = 0; p_id < n_particles; p_id++) {
    const cs_lnum_t c_id = p_cell[p_id];
    if (c_id > -1) {
      order[cell_e[c_id]] = p_id;
      cell_e[c_id] += 1;
    }
  }

  cs_lagr_prefetch_h2d(cell_s, n_cells * sizeof(cs_lnum_t));
  cs_lagr_prefetch_h2d(cell_e, n_cells * sizeof(cs_lnum_t));
  cs_lagr_prefetch_h2d(order, n_particles * sizeof(cs_lnum_t));

  /* Model context and water vapour budget */

  cs::lagr::ctwr_context *c_ctwr = nullptr;
  CS_MALLOC_HD(c_ctwr, 1, cs::lagr::ctwr_context, cs_alloc_mode);
  *c_ctwr = cs_lagr_sde_model_ctwr_context();
  const cs::lagr::ctwr_context *cc = c_ctwr;
  cs_real_t *vapour_budget = cs_lagr_sde_model_vapour_budget();

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
    for (cs_lnum_t k = cell_s[c_id]; k < cell_e[c_id]; k++)
      cs::lagr::sde_ctwr(*cc, pv, order[k], dtp, vapour_budget, false);
  });
  ctx.wait();

  CS_FREE(c_ctwr);
  CS_FREE(order);
  CS_FREE(cell_e);
  CS_FREE(cell_s);
  CS_FREE(p_cell);
}

/*----------------------------------------------------------------------------
 * Integrate the particle SDEs of the non cell-wise scheme (first order) in
 * a single dispatch loop, on the accelerator if available.
 *
 * Particles with an imposed motion (user function) are not handled. With
 * the deposition model, particles in the near-wall region or deposited
 * are left to the host (host_flag set to 1), the others follow the
 * standard model (as in _sde_vels_pos_time_integ_depot).
 *
 * parameters:
 *   car_ctx        <-- characteristics context (fields at previous step)
 *   sde_ctx        <-- SDE context
 *   p_set          <-> particle set
 *   dtp            <-- Lagrangian time step
 *   rv_pre         <-- pre-drawn Gaussian variables (n_rv per particle),
 *                      or nullptr
 *   n_rv           <-- number of pre-drawn variables per particle
 *   draw_vagaus    <-- turbulent dispersion variables pre-drawn
 *   draw_br_gaus   <-- Brownian motion variables pre-drawn
 *   list_taup      --> dynamic characteristic times for two-way coupling,
 *                      or nullptr
 *   list_force_p   --> forces for two-way coupling, or nullptr
 *   list_tempct    --> thermal characteristic times for two-way coupling,
 *                      or nullptr
 *   host_flag      --> 1 for particles left to the host, 0 otherwise
 *                      (with the deposition model), or nullptr
 *   u_taup         --> dynamic characteristic times (all phases) for the
 *                      SDEs of user variables, or nullptr
 *   u_tlag         --> fluid characteristic times (all phases) for the
 *                      SDEs of user variables, or nullptr
 *   u_tempct       --> thermal characteristic times for the SDEs of user
 *                      variables, or nullptr
 *
 * returns:
 *   number of particles with an imposed motion
 *----------------------------------------------------------------------------*/

static cs_gnum_t
_integ_sde_dispatch(const cs_lagr_car_context_t  &car_ctx,
                    const cs_lagr_sde_context_t  &sde_ctx,
                    cs_lagr_particle_set_t       &p_set,
                    cs_real_t                     dtp,
                    const cs_real_t              *rv_pre,
                    cs_lnum_t                     n_rv,
                    bool                          draw_vagaus,
                    bool                          draw_br_gaus,
                    cs_real_t                    *list_taup,
                    cs_real_3_t                  *list_force_p,
                    cs_real_2_t                  *list_tempct,
                    char                         *host_flag,
                    cs_real_t                    *u_taup,
                    cs_real_3_t                  *u_tlag,
                    cs_real_2_t                  *u_tempct)
{
  CS_PROFILE_FUNC_RANGE();

  const cs::lagr::particle_view pv = p_set.view();
  const cs_real_t *cell_vol = cs_glob_mesh_quantities->cell_vol;
  const int n_phases = car_ctx.carrier.n_phases;
  const int n_vagaus = n_phases + 2;

  cs_dispatch_context ctx;
  ctx.set_use_gpu(cs_glob_lagr_time_scheme->particles_on_device > 0);
#if defined(__CUDACC__)
  /* Register-heavy kernel: smaller blocks raise the occupancy */
  ctx.set_cuda_grid(-1, 128);
#endif

  /* The contexts exceed the kernel parameter space: pass them through
     device-accessible memory */

  cs_lagr_car_context_t *_car_ctx = nullptr;
  cs_lagr_sde_context_t *_sde_ctx = nullptr;
  CS_MALLOC_HD(_car_ctx, 1, cs_lagr_car_context_t, cs_alloc_mode);
  CS_MALLOC_HD(_sde_ctx, 1, cs_lagr_sde_context_t, cs_alloc_mode);
  new (_car_ctx) cs_lagr_car_context_t(car_ctx);
  new (_sde_ctx) cs_lagr_sde_context_t(sde_ctx);

  const cs_lagr_car_context_t *c_car = _car_ctx;
  const cs_lagr_sde_context_t *c_sde = _sde_ctx;
  const uint32_t rank_id = cs::max(cs_glob_rank_id, 0);
  const uint32_t nt_cur = cs_glob_time_step->nt_cur;

  /* Particles with a non-positive thermal characteristic time */
  cs_lnum_t *n_temp_err = nullptr;
  CS_MALLOC_HD(n_temp_err, 1, cs_lnum_t, cs_alloc_mode);
  n_temp_err[0] = 0;

  cs_gnum_t n_imposed = 0;

  ctx.parallel_for_reduce_sum
    (pv.n_particles, n_imposed, [=] CS_F_HOST_DEVICE
     (cs_lnum_t p_id, CS_DISPATCH_REDUCER_TYPE(cs_gnum_t) &n_imp)
  {
    cs_lagr_tracking_info_t *p_info
      = reinterpret_cast<cs_lagr_tracking_info_t *>(pv.data(p_id));

    if (host_flag != nullptr)
      host_flag[p_id] = 0;

    /* Already marked out by _initialize_displacement (e.g. droplet fully
       evaporated by the bulk microphysics, with zero diameter); a negative
       relaxation time excludes it from the two-way coupling */
    if (pv.flag(p_id, CS_LAGR_PART_TO_DELETE)) {
      if (list_taup != nullptr)
        list_taup[p_id] = -1.;
      return;
    }

    if (pv.flag(p_id, CS_LAGR_PART_FIXED)) {
      p_info->state = CS_LAGR_PART_STUCK;
      return;
    }
    if (pv.flag(p_id, CS_LAGR_PART_IMPOSED_MOTION)) {
      n_imp += 1;
      return;
    }

    /* Deposition model: near-wall sub-model on host (see
       _sde_vels_pos_time_integ_depot, interface at y+ = 100) */

    const bool integrate = (pv.residence_time(p_id) > 1.e-12 * dtp);

    if (host_flag != nullptr && integrate) {
      const cs_lnum_t face_id = pv.attr_lnum(p_id, CS_LAGR_NEIGHBOR_FACE_ID);
      const cs_real_t yplus = pv.attr_real(p_id, CS_LAGR_YPLUS);
      const int depo_flags = pv.flag(p_id, CS_LAGR_PART_DEPOSITION_FLAGS);
      if (face_id < 0 || (yplus > 100.0 && depo_flags == 0))
        pv.attr_lnum(p_id, CS_LAGR_MARKO_VALUE)
          = CS_LAGR_COHERENCE_STRUCT_BULK;
      else {
        host_flag[p_id] = 1;
        return;
      }
    }

    /* Particle characteristics for each carrier phase; tempct and beta
       are shared by the phases */

    cs_real_t taup[CS_LAGR_MAX_CARRIER_PHASES];
    cs_real_t tlag[CS_LAGR_MAX_CARRIER_PHASES][3];
    cs_real_t piil[CS_LAGR_MAX_CARRIER_PHASES][3];
    cs_real_t bx[CS_LAGR_MAX_CARRIER_PHASES][3][3];
    cs_real_t tempct[2] = {0., 0.};
    cs_real_t beta[3] = {0., 0., 0.};

    for (int phase_id = 0; phase_id < n_phases; phase_id++) {
      cs::lagr::car_result r = {};
      for (int i = 0; i < 3; i++)
        r.beta[i] = beta[i];
      r.tempct[0] = tempct[0];
      r.tempct[1] = tempct[1];

      cs::lagr::car(*c_car, pv, p_id, phase_id, 1, r);

      taup[phase_id] = r.taup;
      for (int i = 0; i < 3; i++) {
        tlag[phase_id][i] = r.tlag[i];
        piil[phase_id][i] = r.piil[i];
        beta[i] = r.beta[i];
        for (int j = 0; j < 3; j++)
          bx[phase_id][i][j] = r.bx[i][j];
      }
      tempct[0] = r.tempct[0];
      tempct[1] = r.tempct[1];
    }

    /* Pre-drawn Gaussian variables */

    cs_real_t vagaus[CS_LAGR_MAX_CARRIER_PHASES + 2][3] = {};
    cs_real_t br_gaus[6] = {0., 0., 0., 0., 0., 0.};

    if (rv_pre != nullptr) {
      const cs_real_t *_rv = rv_pre + n_rv * p_id;
      if (draw_vagaus) {
        for (int k = 0; k < n_vagaus; k++)
          for (int i = 0; i < 3; i++)
            vagaus[k][i] = _rv[3*k + i];
        _rv += 3 * n_vagaus;
      }
      if (draw_br_gaus) {
        for (int i = 0; i < 6; i++)
          br_gaus[i] = _rv[i];
      }
    }

    /* Forces (no user external forces) */

    cs_real_t force_p[3] = {0., 0., 0.};
    cs::lagr::car_force(*c_car, pv, p_id, force_p);

    /* Integration of the SDEs (particles injected during this time step
       have a zero residence time and are integrated at the next one) */

    if (integrate) {
      cs_real_t coords[3], vel[3], vel_seen[3];
      cs::lagr::sde_vels_pos_1st_order(*c_sde, pv, p_id, dtp, 1,
                                       taup, tlag, piil, bx, vagaus,
                                       br_gaus, force_p, beta,
                                       false, /* is_virtual */
                                       coords, vel, vel_seen, nullptr);
      cs_real_t *part_coords = pv.coords(p_id);
      cs_real_t *part_vel = pv.velocity(p_id);
      cs_real_t *part_vel_seen = pv.velocity_seen(p_id);
      for (int i = 0; i < 3; i++) {
        part_coords[i] = coords[i];
        part_vel[i] = vel[i];
        part_vel_seen[i] = vel_seen[i];
      }

      /* Molecular diffusion (same stream as _sde_random_stream) */
      if (c_sde->molecular_diffusion) {
        cs_random_stream_t rs;
        cs_random_stream_init(&rs, rank_id, _SDE_RS_KEY, nt_cur, p_id, 0);
        cs_real_t xi[3];
        for (int i = 0; i < 3; i++)
          xi[i] = cs_random_stream_normal(&rs);
        cs::lagr::sde_molecular_diffusion(*c_sde, pv, p_id, dtp, xi);
      }
    }

    /* Temperature seen (thermal model), for all particles as in
       _integ_particle_quantities */

    if (c_sde->solve_temperature_seen)
      cs::lagr::sde_temperature_seen(*c_sde, pv, p_id, dtp);

    /* Particle temperature, diameter and mass (thermal model) */

    if (c_sde->solve_temperature || c_sde->solve_diameter || c_sde->solve_mass) {
      if (! cs::lagr::sde_thermal_model(*c_sde, pv, p_id, dtp, tempct[0]))
        cs::atomic::fetch_add(n_temp_err, (cs_lnum_t)1);
    }

    /* Save particle characteristics for the SDEs of user variables */

    if (u_taup != nullptr) {
      for (int phase_id = 0; phase_id < n_phases; phase_id++) {
        u_taup[n_phases*p_id + phase_id] = taup[phase_id];
        for (int i = 0; i < 3; i++)
          u_tlag[n_phases*p_id + phase_id][i] = tlag[phase_id][i];
      }
      u_tempct[p_id][0] = tempct[0];
      u_tempct[p_id][1] = tempct[1];
    }

    /* Save particle quantities still needed for two-way coupling */

    if (list_taup != nullptr) {
      list_taup[p_id] = taup[0];
      for (int i = 0; i < 3; i++)
        list_force_p[p_id][i] = force_p[i];
      list_tempct[p_id][0] = tempct[0];
      list_tempct[p_id][1] = tempct[1];
    }

    /* No tracking if the particle has not moved */

    const cs_real_t *particle_coord = pv.coords(p_id);
    const cs_real_t *prev_location = p_info->start_coords;

    const cs_lnum_t cell_id = pv.cell_id(p_id);
    const cs_real_t inv_ref_length = 1. / cbrt(cell_vol[cell_id]);

    bool not_moved = true;
    for (int k = 0; k < 3; k++) {
      if (!(  fabs((particle_coord[k] - prev_location[k]) * inv_ref_length)
            < 1e-15))
        not_moved = false;
    }
    if (not_moved)
      p_info->state = CS_LAGR_PART_TREATED;
  });

  ctx.wait();

  if (n_temp_err[0] > 0)
    bft_error(__FILE__, __LINE__, 0,
              _("%s: the thermal characteristic time should be > 0\n"
                "(%ld particles with a non-positive value)."),
              __func__, (long)n_temp_err[0]);
  CS_FREE(n_temp_err);

  /* Cooling tower droplet model: the water vapour budget of a cell is
     consumed by its droplets in particle order (as in successive calls to
     cs_lagr_sde_model), so droplets are integrated cell by cell */

  if (c_sde->ctwr)
    _sde_ctwr_dispatch(ctx, pv, dtp);

  _car_ctx->~cs_lagr_car_context_t();
  _sde_ctx->~cs_lagr_sde_context_t();
  CS_FREE(_car_ctx);
  CS_FREE(_sde_ctx);

  return n_imposed;
}

/*----------------------------------------------------------------------------
 * Data needed by the device tracking of particles (non cell-wise scheme),
 * built on the host before the displacement loop.
 *----------------------------------------------------------------------------*/

struct _track_context_t {

  cs_lnum_t           n_cells;
  cs_lnum_t           n_i_faces;
  cs_lnum_t           max_propagation_loops;
  bool                wall_resolved;       /* wall functions disabled */
  cs_real_t           c0;                  /* Kolmogorov constant */
  cs_real_t           ct;                  /* thermal turbulence constant */
  cs_real_t           epzero;              /* small value */
  bool                thermal;             /* physical model: temperature
                                              seen modified at rebounds */

  /* Mesh connectivity and geometry */
  const cs_lnum_t    *cell_cells_idx;
  const cs_lnum_t    *cell_i_faces;
  const cs_lnum_t    *cell_b_faces_idx;
  const cs_lnum_t    *cell_b_faces;
  const cs_lnum_t    *cell_hb_faces_idx;   /* or nullptr */
  const cs_lnum_t    *cell_hb_faces;
  const cs_lnum_2_t  *i_face_cells;
  const cs_lnum_t    *i_face_vtx_idx;
  const cs_lnum_t    *i_face_vtx_lst;
  const cs_lnum_t    *b_face_vtx_idx;
  const cs_lnum_t    *b_face_vtx_lst;
  const cs_real_3_t  *vtx_coord;
  const cs_real_3_t  *i_face_cog;
  const cs_real_3_t  *b_face_cog;
  const cs_real_3_t  *cell_cen;
  const cs_real_t    *cell_vol;

  /* Lagrangian boundary and internal conditions */
  const char         *b_type;
  const int          *i_face_zone_id;      /* or nullptr */

  /* Deposition model (closest deposition face and y+ in wall cells) */
  bool                deposition;
  const cs_nreal_3_t *b_face_u_normal;
  const cs_real_t    *visc_length;         /* viscous length per b. face */

  /* Particles exiting through outlet or inlet faces (see _exit_zone) */
  const int          *b_face_zone_id;
  cs_lnum_t          *exit_zone;           /* or nullptr */
  cs_lnum_t           exit_zone_size;

  /* Carrier fields at the current time step */
  cs::lagr::carrier_bundle_view  carrier;

};

/*----------------------------------------------------------------------------
 * Build the device tracking context.
 *
 * parameters:
 *   visc_length  <-- viscous layer thickness (per boundary face)
 *----------------------------------------------------------------------------*/

static _track_context_t
_track_context_build(const cs_real_t  visc_length[])
{
  const cs_mesh_t *m = cs_glob_mesh;
  const cs_mesh_quantities_t *mq = cs_glob_mesh_quantities;
  const cs_mesh_adjacencies_t *ma = cs_glob_mesh_adjacencies;
  const cs_lagr_internal_condition_t *ic = cs_glob_lagr_internal_conditions;

  _track_context_t tc;

  tc.n_cells = m->n_cells;
  tc.n_i_faces = m->n_i_faces;
  tc.max_propagation_loops
    = cs_glob_lagr_time_scheme->max_track_propagation_loops;
  tc.wall_resolved = (cs_glob_wall_functions->iwallf == CS_WALL_F_DISABLED);
  tc.c0 = cs_turb_crij_c0;
  tc.ct = cs_turb_crij_ct;
  tc.epzero = cs_math_epzero;
  tc.thermal = (cs_glob_lagr_model->physical_model != CS_LAGR_PHYS_OFF);

  tc.cell_cells_idx = ma->cell_cells_idx;
  tc.cell_i_faces = ma->cell_i_faces;
  tc.cell_b_faces_idx = ma->cell_b_faces_idx;
  tc.cell_b_faces = ma->cell_b_faces;
  tc.cell_hb_faces_idx = ma->cell_hb_faces_idx;
  tc.cell_hb_faces = ma->cell_hb_faces;
  tc.i_face_cells = (const cs_lnum_2_t *)m->i_face_cells;
  tc.i_face_vtx_idx = m->i_face_vtx_idx;
  tc.i_face_vtx_lst = m->i_face_vtx_lst;
  tc.b_face_vtx_idx = m->b_face_vtx_idx;
  tc.b_face_vtx_lst = m->b_face_vtx_lst;
  tc.vtx_coord = (const cs_real_3_t *)m->vtx_coord;
  tc.i_face_cog = mq->i_face_cog;
  tc.b_face_cog = mq->b_face_cog;
  tc.cell_cen = mq->cell_cen;
  tc.cell_vol = mq->cell_vol;

  tc.b_type = cs_glob_lagr_boundary_conditions->elt_type;
  tc.b_face_zone_id = _b_face_zone_hd;
  tc.exit_zone = (_b_face_zone_hd != nullptr) ? _exit_zone : nullptr;
  tc.exit_zone_size = _exit_zone_size;
  tc.i_face_zone_id = (ic != nullptr) ? ic->i_face_zone_id : nullptr;

  tc.deposition = (cs_glob_lagr_model->deposition > 0);
  tc.b_face_u_normal = mq->b_face_u_normal;
  tc.visc_length = visc_length;

  tc.carrier = cs_lagr_get_carrier_bundle_view(cs_get_lagr_extra_module(), 0);

  return tc;
}

/*----------------------------------------------------------------------------
 * Specular reflection of a vector with respect to a plane of unit normal n.
 *----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE static inline void
_reflect(const cs_real_t  n[3],
         cs_real_t        v[3])
{
  const cs_real_t tmp = 2. * cs_math_3_dot_product(v, n);
  for (int k = 0; k < 3; k++)
    v[k] -= tmp * n[k];
}

/*----------------------------------------------------------------------------
 * Update the closest deposition face and wall-normal distance (y+) of a
 * particle in a cell, and project its velocity seen in the near-wall
 * region (same treatment as cs_lagr_test_wall_cell and _local_propagation
 * for the deposition model).
 *
 * parameters:
 *   tc       <-- device tracking context
 *   pv       <-- particle view
 *   p_id     <-- particle id
 *   cell_id  <-- current cell id
 *----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE static inline void
_track_wall_cell(const _track_context_t         &tc,
                 const cs::lagr::particle_view  &pv,
                 cs_lnum_t                       p_id,
                 cs_lnum_t                       cell_id)
{
  cs_real_t yplus = 10000;
  cs_lnum_t face_id = -1;

  const cs_real_t *particle_coord = pv.coords(p_id);

  for (cs_lnum_t i = tc.cell_b_faces_idx[cell_id];
       i < tc.cell_b_faces_idx[cell_id + 1];
       i++) {
    const cs_lnum_t f_id = tc.cell_b_faces[i];
    const char b_type = tc.b_type[f_id];
    if (   b_type == CS_LAGR_DEPO1
        || b_type == CS_LAGR_DEPO2
        || b_type == CS_LAGR_DEPO_DLVO) {
      const cs_nreal_t *normal = tc.b_face_u_normal[f_id];
      const cs_real_t dist_norm
        =   cs::abs(cs_math_3_distance_dot_product(tc.b_face_cog[f_id],
                                                   particle_coord,
                                                   normal))
          / tc.visc_length[f_id];
      if (dist_norm < yplus) {
        yplus = dist_norm;
        face_id = f_id;
      }
    }
  }

  pv.attr_real(p_id, CS_LAGR_YPLUS) = yplus;
  pv.attr_lnum(p_id, CS_LAGR_NEIGHBOR_FACE_ID) = face_id;

  if (yplus < 100.) {
    cs_real_t *particle_velocity_seen = pv.velocity_seen(p_id);
    const cs_nreal_t *normal = tc.b_face_u_normal[face_id];
    for (int phase_id = 0; phase_id < tc.carrier.n_phases; phase_id++) {
      const cs::lagr::carrier_view &f = tc.carrier.phase[phase_id];
      cs_real_t fluid_vel[3], fluid_vel_proj[3];
      for (int i = 0; i < 3; i++)
        fluid_vel[i] = f.vel(cell_id, i);
      /* (V . n) * n */
      const cs_real_t v_dot_n
        = cs_math_3_dot_product(particle_velocity_seen + 3 * phase_id,
                                normal);
      /* tangential projection to the wall: (Id -n (x) n) U */
      cs_math_3_orthogonal_projection(normal, fluid_vel, fluid_vel_proj);
      for (int i = 0; i < 3; i++)
        particle_velocity_seen[3 * phase_id + i] =   v_dot_n * normal[i]
                                                   + fluid_vel_proj[i];
    }
  }
}

/*----------------------------------------------------------------------------
 * Rebound of a particle on a symmetry or rebound boundary face (same
 * treatment as _boundary_treatment).
 *
 * parameters:
 *   tc            <-- device tracking context
 *   pv            <-- particle view
 *   p_id          <-- particle id
 *   p_info        <-> particle tracking info
 *   b_type        <-- boundary type (CS_LAGR_SYM or CS_LAGR_REBOUND)
 *   cell_id       <-- current cell id
 *   face_id       <-- boundary face id
 *   intersect_pt  <-- intersection point with the face
 *   face_norm     <-- face unit normal
 *----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE static inline void
_specular_rebound(const _track_context_t         &tc,
                  const cs::lagr::particle_view  &pv,
                  cs_lnum_t                       p_id,
                  cs_lagr_tracking_info_t        *p_info,
                  char                            b_type,
                  cs_lnum_t                       cell_id,
                  cs_lnum_t                       face_id,
                  const cs_real_t                 intersect_pt[3],
                  const cs_real_t                 face_norm[3])
{
  const double bc_epsilon = 1.e-6;

  cs_real_t *particle_coord = pv.coords(p_id);
  cs_real_t *particle_velocity = pv.velocity(p_id);
  cs_real_t *particle_velocity_seen = pv.velocity_seen(p_id);

  /* Restart from the face, slightly towards the cell center */
  for (int k = 0; k < 3; k++) {
    cs_real_t vect_cen = tc.cell_cen[cell_id][k] - intersect_pt[k];
    p_info->start_coords[k] = intersect_pt[k] + bc_epsilon * vect_cen;
  }

  /* Ending point and particle velocity */
  cs_real_t disp[3];
  for (int k = 0; k < 3; k++)
    disp[k] = particle_coord[k] - intersect_pt[k];
  const cs_real_t tmp_x = 2. * cs_math_3_dot_product(disp, face_norm);
  for (int k = 0; k < 3; k++)
    particle_coord[k] -= tmp_x * face_norm[k];

  _reflect(face_norm, particle_velocity);

  /* Velocity seen (and temperature seen, from the first carrier phase) */
  const cs::lagr::carrier_view &f0 = tc.carrier.phase[0];
  for (int phase_id = 0; phase_id < tc.carrier.n_phases; phase_id++) {

    const cs::lagr::carrier_view &f = tc.carrier.phase[phase_id];
    cs_real_t *v_s = particle_velocity_seen + 3*phase_id;
    const cs_real_t tmp = 2. * cs_math_3_dot_product(v_s, face_norm);

    if (b_type == CS_LAGR_SYM || (f.rij.size() > 0 && tc.wall_resolved)) {
      /* Symmetry, or wall-resolved computation (R.n / R_nn is singular at
         the wall): specular reflection */
      for (int k = 0; k < 3; k++)
        v_s[k] -= tmp * face_norm[k];
    }
    else if (f.rij.size() > 0) {
      /* Wall function: Rij.n / Rnn */
      const cs_real_t *r_ij = f.rij.data() + 6*cell_id;
      cs_real_t r_nn = cs_math_3_sym_33_3_dot_product(face_norm, r_ij,
                                                      face_norm);
      cs_real_t r_in[3];
      cs_math_sym_33_3_product(r_ij, face_norm, r_in);
      for (int k = 0; k < 3; k++)
        v_s[k] -= r_in[k] / r_nn * tmp;

      /* Temperature seen: normal thermal turbulent flux */
      if (   tc.thermal && f0.temperature.size() > 0
          && f0.temp_turb_flux.size() > 0) {
        const cs_real_t t_out = pv.attr_real(p_id, CS_LAGR_TEMPERATURE_SEEN);
        const cs_real_t *rit = f0.temp_turb_flux.data() + 3*cell_id;
        const cs_real_t r_tn = cs_math_3_dot_product(rit, face_norm);
        pv.attr_real(p_id, CS_LAGR_TEMPERATURE_SEEN)
          = t_out - r_tn / r_nn * tmp;
      }
    }
    else {
      /* EVM: u*^2 / r_nn = 1/sqrt(C0) as algebraic closure for SLM */
      cs_real_3_t fluid_vel_tau;
      for (int k = 0; k < 3; k++)
        fluid_vel_tau[k] = f.vel(cell_id, k);
      cs_real_t fluid_vel_n = cs_math_3_dot_product(fluid_vel_tau, face_norm);
      for (int k = 0; k < 3; k++)
        fluid_vel_tau[k] = fluid_vel_tau[k] - fluid_vel_n * face_norm[k];
      cs_real_3_t dir_tau;
      cs_math_3_normalize(fluid_vel_tau, dir_tau);
      for (int k = 0; k < 3; k++) {
        cs_real_t r_in_ov_rnn = face_norm[k] - dir_tau[k] / sqrt(tc.c0);
        v_s[k] -= r_in_ov_rnn * tmp;
      }

      /* Temperature seen: algebraic solution of the SLM-IEM model in the
         neutral limit, or from the wall temperature scale */
      if (   tc.thermal && f0.temperature.size() > 0
          && f0.temp_var.size() > 0
          && (f0.tstar.size() > 0 || f0.grad_temp_f.size() > 0)
          && f.k.size() > 0) {
        const cs_real_t t_out = pv.attr_real(p_id, CS_LAGR_TEMPERATURE_SEEN);
        cs_real_t rnt_ov_rnn
          = -sqrt(tc.ct * (1.5 * tc.c0 + 1.) /
                  (tc.c0 * (tc.ct + 0.75 * tc.c0 + 1.))
                  * f0.temp_var[cell_id] / f.k[cell_id]);
        if (f0.grad_temp_f.size() > 0) {
          cs_real_t grad_n = 0.;
          for (int k = 0; k < 3; k++)
            grad_n += f0.grad_temp_f(cell_id, k) * face_norm[k];
          if (cs::abs(grad_n) < tc.epzero)
            rnt_ov_rnn = 0;
          else if (grad_n < 0.)
            rnt_ov_rnn *= -1.;
        }
        else {
          if (cs::abs(f0.tstar[face_id]) < tc.epzero)
            rnt_ov_rnn = 0;
          else if (f0.tstar[face_id] < 0.)
            rnt_ov_rnn *= -1.;
        }
        pv.attr_real(p_id, CS_LAGR_TEMPERATURE_SEEN)
          = t_out - rnt_ov_rnn * tmp;
      }
      else if (   tc.thermal && f0.temperature.size() > 0
               && f0.tstar.size() > 0 && f0.ustar.size() > 0) {
        if (f0.ustar[face_id] > tc.epzero) {
          const cs_real_t t_out
            = pv.attr_real(p_id, CS_LAGR_TEMPERATURE_SEEN);
          const cs_real_t rnt_ov_rnn
            = - f0.tstar[face_id] / (sqrt(tc.c0) * f0.ustar[face_id]);
          pv.attr_real(p_id, CS_LAGR_TEMPERATURE_SEEN)
            = t_out - rnt_ov_rnn * tmp;
        }
      }
    }
  }
}

/*----------------------------------------------------------------------------
 * Track a particle of the non cell-wise scheme across cells (same treatment
 * as _local_propagation for the final stochastic location), on host or
 * device.
 *
 * Particles reaching a situation not handled here (boundary type other than
 * symmetry or rebound, internal condition, tracking inconsistency or loop
 * limit) are left before the corresponding treatment, in the TO_SYNC
 * state, so that _local_propagation resumes exactly at that point.
 *
 * parameters:
 *   tc       <-- device tracking context
 *   pv       <-- particle view
 *   p_id     <-- particle id
 *
 * returns:
 *   true if the particle was fully tracked, false if left to the host
 *----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE static inline bool
_track_particle(const _track_context_t         &tc,
                const cs::lagr::particle_view  &pv,
                cs_lnum_t                       p_id)
{
  cs_lagr_tracking_info_t *p_info
    = reinterpret_cast<cs_lagr_tracking_info_t *>(pv.data(p_id));

  cs_real_t *particle_coord = pv.coords(p_id);
  cs_real_t *prev_location = p_info->start_coords;

  const bool has_neighbor_face = pv.has_attr(CS_LAGR_NEIGHBOR_FACE_ID);
  const bool has_yplus = pv.has_attr(CS_LAGR_YPLUS);

  for (cs_lnum_t n_loops = 0; ; n_loops++) {

    cs_lnum_t cell_id = pv.cell_id(p_id);
    pv.cell_id_prev(p_id) = cell_id;

    if (n_loops > tc.max_propagation_loops)
      return false;

    cs_real_t next_location[3];
    for (int k = 0; k < 3; k++)
      next_location[k] = particle_coord[k];

    /* Dimensionless test: no movement ? */

    const cs_real_t inv_ref_length = 1./cbrt(tc.cell_vol[cell_id]);
    if (   fabs((next_location[0] - prev_location[0]) * inv_ref_length)
           < 1e-15
        && fabs((next_location[1] - prev_location[1]) * inv_ref_length)
           < 1e-15
        && fabs((next_location[2] - prev_location[2]) * inv_ref_length)
           < 1e-15) {
      p_info->state = CS_LAGR_PART_TREATED;
      p_info->tracking_step_id = CS_LAGR_TRACK_STEP_COMPLETED;
      return true;
    }

    /* Deposition model: particle entering a local cell */

    if (tc.deposition && pv.attr_real(p_id, CS_LAGR_YPLUS) < 0.)
      _track_wall_cell(tc, pv, p_id, cell_id);

    /* Loop on faces to see if the particle trajectory crosses it */

    cs_lnum_t exit_face = -1; /* id in [interior faces + boundary faces] */
    double adist_min = 2.;
    cs_real_t rel_disp_intersect = -1;
    cs_real_t face_norm[3] = {0, 0, 0};
    int n_in = 0, n_out = 0;

    const cs_lnum_t n_cell_i_faces =   tc.cell_cells_idx[cell_id+1]
                                     - tc.cell_cells_idx[cell_id];
    const cs_lnum_t n_cell_b_faces =   tc.cell_b_faces_idx[cell_id+1]
                                     - tc.cell_b_faces_idx[cell_id];
    cs_lnum_t n_cell_faces = n_cell_i_faces + n_cell_b_faces;
    if (tc.cell_hb_faces_idx != nullptr)
      n_cell_faces +=   tc.cell_hb_faces_idx[cell_id+1]
                      - tc.cell_hb_faces_idx[cell_id];

    for (cs_lnum_t i = 0; i < n_cell_faces; i++) {

      cs_lnum_t face_id, n_vertices;
      const cs_lnum_t *face_connect;
      const cs_real_t *face_cog;
      int reorient_face = 1;

      if (i < n_cell_i_faces) { /* Interior face */
        face_id = tc.cell_i_faces[tc.cell_cells_idx[cell_id] + i];
        if (cell_id == tc.i_face_cells[face_id][1])
          reorient_face = -1;
        cs_lnum_t vtx_start = tc.i_face_vtx_idx[face_id];
        n_vertices = tc.i_face_vtx_idx[face_id+1] - vtx_start;
        face_connect = tc.i_face_vtx_lst + vtx_start;
        face_cog = tc.i_face_cog[face_id];
      }
      else { /* Boundary face */
        cs_lnum_t j = i - n_cell_i_faces;
        if (j < n_cell_b_faces)
          face_id = tc.cell_b_faces[tc.cell_b_faces_idx[cell_id] + j];
        else {
          j -= n_cell_b_faces;
          face_id = tc.cell_hb_faces[tc.cell_hb_faces_idx[cell_id] + j];
        }
        cs_lnum_t vtx_start = tc.b_face_vtx_idx[face_id];
        n_vertices = tc.b_face_vtx_idx[face_id+1] - vtx_start;
        face_connect = tc.b_face_vtx_lst + vtx_start;
        face_cog = tc.b_face_cog[face_id];
      }

      int n_crossings[2] = {0, 0};

      double t = cs_geom_segment_intersect_face(reorient_face,
                                                n_vertices,
                                                face_connect,
                                                tc.vtx_coord,
                                                face_cog,
                                                prev_location,
                                                next_location,
                                                n_crossings,
                                                face_norm);

      n_in += n_crossings[0];
      n_out += n_crossings[1];

      /* Store the nearest intersection */
      if (t < adist_min && t >= 0) {
        exit_face = face_id;
        if (i >= n_cell_i_faces)
          exit_face += tc.n_i_faces;
        rel_disp_intersect = t;
        adist_min = rel_disp_intersect;
      }
    }

    /* Particle not truly within the current cell: repositioning on host */

    if (n_in != n_out || (n_in == 0 && n_out == 0))
      return false;

    if (exit_face >= 0 && exit_face < tc.n_i_faces) {

      /* Particle moves to the neighbor cell */

      const cs_lnum_t face_id = exit_face;

      if (tc.i_face_zone_id != nullptr && tc.i_face_zone_id[face_id] >= 0)
        return false;  /* internal condition: host treatment */

      p_info->last_face_id = exit_face;
      if (has_neighbor_face)
        pv.attr_lnum(p_id, CS_LAGR_NEIGHBOR_FACE_ID) = -1;

      const cs_lnum_t c_id1 = tc.i_face_cells[face_id][0];
      const cs_lnum_t c_id2 = tc.i_face_cells[face_id][1];
      cell_id = (cell_id == c_id1) ? c_id2 : c_id1;
      pv.cell_id(p_id) = cell_id;

      /* Particle changes rank or crosses a periodicity */
      if (cell_id >= tc.n_cells) {
        p_info->state = CS_LAGR_PART_TO_SYNC_NEXT;
        if (has_yplus)
          pv.attr_real(p_id, CS_LAGR_YPLUS) = - 1.;
        return true;
      }

      /* Deposition model: update in the new cell */
      if (tc.deposition)
        _track_wall_cell(tc, pv, p_id, cell_id);

    }
    else if (exit_face >= tc.n_i_faces) {

      /* Particle reaches a boundary face */

      const cs_lnum_t face_id = exit_face - tc.n_i_faces;
      const char b_type = tc.b_type[face_id];

      /* Exit through an outlet or inlet face (as in _boundary_treatment) */
      const bool b_exit
        = (   (b_type == CS_LAGR_OUTLET || b_type == CS_LAGR_INLET)
           && tc.exit_zone != nullptr && p_id < tc.exit_zone_size);

      if (!b_exit && b_type != CS_LAGR_SYM && b_type != CS_LAGR_REBOUND)
        return false;  /* other boundary types: host treatment */

      cs_real_t intersect_pt[3];
      for (int k = 0; k < 3; k++)
        intersect_pt[k] =   (particle_coord[k] - prev_location[k])
                          * rel_disp_intersect + prev_location[k];

      if (b_exit) {
        p_info->state = CS_LAGR_PART_OUT;
        p_info->tracking_step_id = CS_LAGR_TRACK_STEP_COMPLETED;
        for (int k = 0; k < 3; k++)
          particle_coord[k] = intersect_pt[k];
        tc.exit_zone[p_id] = tc.b_face_zone_id[face_id];
        p_info->last_face_id = face_id;
        return true;
      }

      _specular_rebound(tc, pv, p_id, p_info, b_type, cell_id, face_id,
                        intersect_pt, face_norm);

      p_info->last_face_id = face_id;

    }
    else {

      /* Final location reached */

      p_info->state = CS_LAGR_PART_TREATED;
      p_info->tracking_step_id = CS_LAGR_TRACK_STEP_COMPLETED;
      return true;

    }
  }
}

/*----------------------------------------------------------------------------
 * Check whether the particle tracking of the non cell-wise scheme can use
 * the device tracking.
 *
 * parameters:
 *   events   <-- boundary events structure, or nullptr
 *----------------------------------------------------------------------------*/

static bool
_track_dispatch_is_available(const cs_lagr_event_set_t  *events)
{
  const cs_lagr_model_t *lagr_model = cs_glob_lagr_model;
  const cs_lagr_time_scheme_t *time_scheme = cs_glob_lagr_time_scheme;

  return (   _loops_on_device
          && time_scheme->cell_wise_integ == 0
          && time_scheme->t_order == 1
          && time_scheme->max_perio_or_rank_crossed > 1
          && (   lagr_model->physical_model == CS_LAGR_PHYS_OFF
              || _physical_model_on_device())
          && events == nullptr
          && cs_glob_lagr_boundary_interactions->has_part_impact_nbr == 0);
}

/*----------------------------------------------------------------------------
 * Track the particles of the non cell-wise scheme in a single dispatch
 * loop, on the accelerator if available.
 *
 * parameters:
 *   p_set           <-> particle set
 *   particle_range  <-- range of particles to track
 *   visc_length     <-- viscous layer thickness (per boundary face)
 *
 * returns:
 *   number of particles left to the host tracking
 *----------------------------------------------------------------------------*/

static cs_gnum_t
_track_dispatch(cs_lagr_particle_set_t  &p_set,
                const cs_lnum_t          particle_range[2],
                const cs_real_t          visc_length[])
{
  CS_PROFILE_FUNC_RANGE();

  const cs::lagr::particle_view pv = p_set.view();
  const cs_lnum_t p_s_id = particle_range[0];
  const cs_lnum_t n_p = particle_range[1] - particle_range[0];

  cs_dispatch_context ctx;
  ctx.set_use_gpu(cs_glob_lagr_time_scheme->particles_on_device > 0);

  /* The context exceeds the kernel parameter space: pass it through
     device-accessible memory */

  _track_context_t *_tc = nullptr;
  CS_MALLOC_HD(_tc, 1, _track_context_t, cs_alloc_mode);
  new (_tc) _track_context_t(_track_context_build(visc_length));
  const _track_context_t *tc = _tc;

  cs_gnum_t n_host = 0;

  ctx.parallel_for_reduce_sum
    (n_p, n_host, [=] CS_F_HOST_DEVICE
     (cs_lnum_t i, CS_DISPATCH_REDUCER_TYPE(cs_gnum_t) &n_h)
  {
    const cs_lnum_t p_id = p_s_id + i;
    const cs_lagr_tracking_info_t *p_info
      = reinterpret_cast<const cs_lagr_tracking_info_t *>(pv.data(p_id));

    if (p_info->state != CS_LAGR_PART_TO_SYNC)
      return;

    if (! _track_particle(*tc, pv, p_id))
      n_h += 1;
  });

  ctx.wait();

  _tc->~_track_context_t();
  CS_FREE(_tc);

  return n_host;
}

/*----------------------------------------------------------------------------
 * Data needed by the device propagation of particles with the cell-wise
 * scheme, built on the host before the displacement loop.
 *----------------------------------------------------------------------------*/

struct _cw_context_t {

  const _track_context_t        *tc;     /* tracking context */
  const cs_lagr_car_context_t   *car;    /* characteristics (previous step) */
  const cs_lagr_sde_context_t   *sde;    /* SDE context */

  cs_real_t   dtp;                       /* Lagrangian time step */
  cs_real_t   epzero;                    /* small value */
  int         n_phases;                  /* number of carrier phases */
  bool        draw_vagaus;               /* turbulent dispersion draws */
  bool        draw_br_gaus;              /* Brownian motion draws */
  uint32_t    rank_id;                   /* rank id (random draws) */
  uint32_t    nt_cur;                    /* time step number (random draws) */
  int         displacement_step_id;      /* displacement step (random draws) */

  /* Particle data layout (blocks of n_max values, see particle_view) */

  size_t            n_max;               /* maximum number of particles */
  size_t            extents;             /* size of a particle record */
  int               n_fields;            /* number of fields */
  const ptrdiff_t  *field_displ;         /* displacement of fields */
  const size_t     *field_size;          /* size of fields */

  /* Copy of current to previous values */

  int         n_c2p;
  ptrdiff_t   c2p_cur[CS_LAGR_N_ATTRIBUTES];
  ptrdiff_t   c2p_prev[CS_LAGR_N_ATTRIBUTES];
  size_t      c2p_size[CS_LAGR_N_ATTRIBUTES];
  ptrdiff_t   rank_id_prev_displ;

  /* Contributions to particle statistics (see cs_lagr_stat_apply_contribs),
     stored by chunks of _CW_CHUNK_SIZE slots: chunk i is the first chunk of
     the i-th particle, further chunks are taken from a common pool and
     chained */

  bool                          record;         /* stat_active or twoway */
  bool                          stat_active;
  cs_lagr_stat_contrib_desc_t   stat_desc;
  cs_lnum_t                     n_chunks_max;   /* number of chunks */
  cs_lnum_t                    *n_chunks;       /* number of used chunks */
  cs_lnum_t                    *c_next;         /* next chunk, or -1 */
  cs_lnum_t                    *c_cell_id;
  cs_real_t                    *c_weight;
  cs_real_t                    *c_rel_time;
  cs_real_t                    *c_vals;

  /* Contributions to 2-way coupling source terms (same slots, see
     cs_lagr_coupling_apply_contribs) */

  bool                          twoway;
  bool                          twoway_dyn;
  bool                          cpl_k;          /* k source term */
  bool                          cpl_rij;        /* Rij source terms */
  bool                          cpl_mass;       /* mass source term */
  bool                          cpl_thermal;    /* thermal source terms */
  bool                          cpl_any;        /* any source term */
  const cs_real_t              *cell_vol;
  cs_real_t                    *c_cpl;

};

/* Number of contribution slots per chunk */

#define _CW_CHUNK_SIZE  4

/*----------------------------------------------------------------------------
 * Copy current values of a particle to previous values (same as
 * cs_lagr_particle_set_t::current_to_previous), on host or device.
 *----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE static inline void
_cw_current_to_previous(const _cw_context_t            &cw,
                        const cs::lagr::particle_view  &pv,
                        cs_lnum_t                       p_id)
{
  for (int i = 0; i < cw.n_c2p; i++) {
    const size_t s = cw.c2p_size[i];
    memcpy(pv.buffer + cw.n_max*cw.c2p_prev[i] + s*p_id,
           pv.buffer + cw.n_max*cw.c2p_cur[i] + s*p_id,
           s);
  }
  *reinterpret_cast<cs_lnum_t *>(  pv.buffer
                                 + cw.n_max*cw.rank_id_prev_displ
                                 + sizeof(cs_lnum_t)*p_id) = cw.rank_id;
}

/*----------------------------------------------------------------------------
 * Copy the data of a particle to or from a contiguous particle record, on
 * host or device.
 *
 * parameters:
 *   cw       <-- cell-wise propagation context
 *   pv       <-- particle view
 *   p_id     <-- particle id
 *   record   <-> particle record
 *   to_rec   <-- true to copy to the record, false to copy from it
 *----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE static inline void
_cw_record_copy(const _cw_context_t            &cw,
                const cs::lagr::particle_view  &pv,
                cs_lnum_t                       p_id,
                unsigned char                  *record,
                bool                            to_rec)
{
  for (int i = 0; i < cw.n_fields; i++) {
    const ptrdiff_t d = cw.field_displ[i];
    const size_t s = cw.field_size[i];
    unsigned char *p = pv.buffer + cw.n_max*d + s*p_id;
    if (to_rec)
      memcpy(record + d, p, s);
    else
      memcpy(p, record + d, s);
  }
}

/*----------------------------------------------------------------------------
 * Integrate the SDEs of a particle (1st order), on host or device (same as
 * _integ_particle_quantities in the configuration of the device
 * propagation).
 *
 * With the deposition model, particles in the near-wall region or
 * deposited are not handled (near-wall sub-model on host).
 *
 * returns:
 *   true if the particle was integrated, false if left to the host
 *----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE static inline bool
_cw_integ_particle(const _cw_context_t            &cw,
                   const cs::lagr::particle_view  &pv,
                   cs_lnum_t                       p_id,
                   cs_real_t                       dt_part,
                   const cs_real_t                 taup[],
                   const cs_real_3_t               tlag[],
                   const cs_real_3_t               piil[],
                   const cs_real_33_t              bx[],
                   const cs_real_3_t               vagaus[],
                   const cs_real_t                 br_gaus[6],
                   const cs_real_t                 force_p[3],
                   const cs_real_t                 beta[3],
                   cs_real_t                       tempct,
                   cs_random_stream_t             *rs)
{
  /* Deposition model: standard model outside the near-wall region (see
     _sde_vels_pos_time_integ_depot, interface at y+ = 100) */
  if (cw.tc->deposition) {
    const cs_lnum_t face_id = pv.attr_lnum(p_id, CS_LAGR_NEIGHBOR_FACE_ID);
    const cs_real_t yplus = pv.attr_real(p_id, CS_LAGR_YPLUS);
    const int depo_flags = pv.flag(p_id, CS_LAGR_PART_DEPOSITION_FLAGS);
    if (face_id < 0 || (yplus > 100.0 && depo_flags == 0))
      pv.attr_lnum(p_id, CS_LAGR_MARKO_VALUE) = CS_LAGR_COHERENCE_STRUCT_BULK;
    else
      return false;
  }

  cs_real_t coords[3], vel[3], vel_seen[3];
  cs::lagr::sde_vels_pos_1st_order(*cw.sde, pv, p_id, dt_part, 1,
                                   taup, tlag, piil, bx, vagaus,
                                   br_gaus, force_p, beta,
                                   false, /* is_virtual */
                                   coords, vel, vel_seen, nullptr);
  cs_real_t *part_coords = pv.coords(p_id);
  cs_real_t *part_vel = pv.velocity(p_id);
  cs_real_t *part_vel_seen = pv.velocity_seen(p_id);
  for (int i = 0; i < 3; i++) {
    part_coords[i] = coords[i];
    part_vel[i] = vel[i];
    part_vel_seen[i] = vel_seen[i];
  }

  /* Molecular diffusion (stream of sub-models of the particle) */
  if (cw.sde->molecular_diffusion) {
    cs_real_t xi[3];
    for (int i = 0; i < 3; i++)
      xi[i] = cs_random_stream_normal(rs);
    cs::lagr::sde_molecular_diffusion(*cw.sde, pv, p_id, dt_part, xi);
  }

  /* Temperature seen, particle temperature, diameter and mass (thermal
     model; a non-positive characteristic time is reported by the host) */
  if (cw.sde->solve_temperature_seen)
    cs::lagr::sde_temperature_seen(*cw.sde, pv, p_id, dt_part);
  if (   cw.sde->solve_temperature || cw.sde->solve_diameter
      || cw.sde->solve_mass) {
    if (! cs::lagr::sde_thermal_model(*cw.sde, pv, p_id, dt_part, tempct))
      return false;
  }

  return true;
}

/*----------------------------------------------------------------------------
 * Compute the terms of a contribution to 2-way coupling source terms (same
 * formulas as cs_lagr_coupling_increment_part_contrib, first order, see
 * cs_lagr_coupling_apply_contribs for the layout).
 *
 * parameters:
 *   cw       <-- cell-wise propagation context
 *   pv       <-- particle view
 *   p_id     <-- particle id
 *   dt_part  <-- time spent in the previous cell
 *   taup     <-- dynamic characteristic time (first carrier phase)
 *   force_p  <-- forces per mass unit on the particle
 *   tempct   <-- thermal characteristic time
 *   t        --> contribution terms
 *----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE static inline void
_cw_coupling_terms(const _cw_context_t            &cw,
                   const cs::lagr::particle_view  &pv,
                   cs_lnum_t                       p_id,
                   cs_real_t                       dt_part,
                   cs_real_t                       taup,
                   const cs_real_t                 force_p[3],
                   cs_real_t                       tempct,
                   cs_real_t                       t[])
{
  for (int j = 0; j < CS_LAGR_COUPLING_N_CONTRIB_TERMS; j++)
    t[j] = 0.;

  const cs_lnum_t c_id = pv.cell_id_prev(p_id);
  const cs_real_t dvol = 1. / cw.cell_vol[c_id];

  const cs_real_t p_stat_w = pv.stat_weight(p_id);
  const cs_real_t *p_vel = pv.velocity(p_id);
  const cs_real_t *prev_p_vel = pv.velocity_prev(p_id);
  const cs_real_t p_mass = pv.mass(p_id);
  const cs_real_t prev_p_mass = pv.mass_prev(p_id);
  const cs_real_t dtp = cw.dtp;

  const cs_real_t rel_dt = dt_part / dtp;

  /* Mass and thermal source terms */

  if (cw.cpl_mass)
    t[13] = - p_stat_w * (p_mass - prev_p_mass) / dtp * dvol * rel_dt;

  if (cw.cpl_thermal) {
    const cs_real_t p_cp = pv.attr_n_real(p_id, 0, CS_LAGR_CP);
    const cs_real_t prev_p_cp = pv.attr_n_real(p_id, 1, CS_LAGR_CP);
    const cs_real_t p_tmp = pv.attr_n_real(p_id, 0, CS_LAGR_TEMPERATURE);
    const cs_real_t prev_p_tmp = pv.attr_n_real(p_id, 1, CS_LAGR_TEMPERATURE);
    t[14] = - (p_mass * p_tmp * p_cp
               - prev_p_mass * prev_p_tmp * prev_p_cp
              ) / dtp * p_stat_w * dvol * rel_dt;
    t[15] = p_stat_w * p_mass * p_cp * dvol / tempct * rel_dt;
  }

  if (!cw.twoway_dyn)
    return;

  /* Momentum and turbulence source terms */

  const cs_real_t aux1 = dt_part / taup;
  const cs_real_t tsfext = (1.0 - exp(-aux1)) * p_mass * taup;

  cs_real_t auxl[3];
  for (int i = 0; i < 3; i++)
    auxl[i] = p_stat_w * ((p_mass * p_vel[i] - prev_p_mass * prev_p_vel[i])
                          - force_p[i] * tsfext) / dtp * rel_dt;

  const cs_real_t prev_p_diam = pv.diameter_prev(p_id);

  t[0] = p_stat_w * cs_math_pi * pow(prev_p_diam, 3) / 6.0 * rel_dt;
  t[1] = p_stat_w * prev_p_mass * rel_dt;
  for (int i = 0; i < 3; i++)
    t[2+i] = dvol * auxl[i];
  t[5] = 2.0 * dvol * p_stat_w * p_mass / taup * rel_dt;

  const cs_real_t *prev_vel_s = pv.velocity_seen_prev(p_id);
  const cs_real_t *new_vel_s = pv.velocity_seen(p_id);
  const cs_real_t vel_s[3] = {0.5 * (prev_vel_s[0] + new_vel_s[0]),
                              0.5 * (prev_vel_s[1] + new_vel_s[1]),
                              0.5 * (prev_vel_s[2] + new_vel_s[2])};

  if (cw.cpl_k)
    t[6] = dvol * cs_math_3_dot_product(vel_s, auxl);
  else if (cw.cpl_rij) {
    const int iv2t[6] = {0, 1, 2, 0, 1, 0};
    const int jv2t[6] = {0, 1, 2, 1, 2, 2};
    for (int ij = 0; ij < 6; ij++) {
      const int i = iv2t[ij];
      const int j = jv2t[ij];
      t[7+ij] = (vel_s[i] * auxl[j] + vel_s[j] * auxl[i])*dvol;
    }
  }
}

/*----------------------------------------------------------------------------
 * Move a particle with the cell-wise scheme as far as possible while
 * remaining on a given rank (same treatment as _local_propagation), on
 * host or device.
 *
 * Only the configuration checked by _cw_dispatch_is_available is handled,
 * with interior faces without internal condition, symmetry and rebound
 * boundary faces. In any other situation (other boundary type, internal
 * condition, imposed motion, near-wall region with the deposition model,
 * tracking error or loop limit), false is
 * returned: the caller restores the particle, which is then propagated
 * from the start by _local_propagation, with the same random draws.
 *
 * Contributions to particle statistics are recorded starting with chunk
 * chunk_id of the context arrays (if the chunk pool is exhausted, the
 * particle is left to the host).
 *
 * parameters:
 *   cw        <-- cell-wise propagation context
 *   pv        <-- particle view
 *   p_id      <-- particle id
 *   chunk_id  <-- first contribution chunk of the particle
 *
 * returns:
 *   true if the particle was propagated, false if left to the host
 *----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE static bool
_cw_propagate_particle(const _cw_context_t            &cw,
                       const cs::lagr::particle_view  &pv,
                       cs_lnum_t                       p_id,
                       cs_lnum_t                       chunk_id)
{
  const _track_context_t &tc = *cw.tc;
  const int n_phases = cw.n_phases;
  const int n_vagaus = n_phases + 2;
  const cs_real_t dtp = cw.dtp;
  const double bc_epsilon = 1.e-6;

  cs_lagr_tracking_info_t *p_info
    = reinterpret_cast<cs_lagr_tracking_info_t *>(pv.data(p_id));

  if (pv.flag(p_id, CS_LAGR_PART_IMPOSED_MOTION))
    return false;

  cs_real_t *particle_coord = pv.coords(p_id);
  cs_real_t *prev_location = p_info->start_coords;
  cs_real_t next_location[3];

  const bool has_neighbor_face = pv.has_attr(CS_LAGR_NEIGHBOR_FACE_ID);
  const bool has_yplus = pv.has_attr(CS_LAGR_YPLUS);

  /* Useful to avoid oscillation at face */
  cs_lnum_t save_old_cell_id = -1;
  cs_real_t dt_incremented_in_subiter = 0.;

  /* Useful when the deterministic virtual partner bounces back on a face */
  cs_real_t sum_t_intersect = 0.;

  int draw_id = 0;
  int n_contribs = 0;

  /* Random stream of SDE sub-models (as _sde_random_stream) */
  cs_random_stream_t rs;
  cs_random_stream_init(&rs, cw.rank_id, _SDE_RS_KEY, cw.nt_cur, p_id,
                        cw.displacement_step_id);

  /* Particle characteristics, kept between sub-iterations */
  cs_real_t taup[CS_LAGR_MAX_CARRIER_PHASES] = {};
  cs_real_t tlag[CS_LAGR_MAX_CARRIER_PHASES][3] = {};
  cs_real_t piil[CS_LAGR_MAX_CARRIER_PHASES][3] = {};
  cs_real_t bx[CS_LAGR_MAX_CARRIER_PHASES][3][3] = {};
  cs_real_t tempct[2] = {0., 0.};
  cs_real_t beta[3] = {0., 0., 0.};
  cs_real_t force_p[3] = {0., 0., 0.};
  cs_real_t vagaus[CS_LAGR_MAX_CARRIER_PHASES + 2][3] = {};
  cs_real_t br_gaus[6] = {0., 0., 0., 0., 0., 0.};

  const cs_lnum_t max_propagation_loops = tc.max_propagation_loops;

  for (cs_lnum_t n_loops_local = 0;
       p_info->state == CS_LAGR_PART_TO_SYNC;
       n_loops_local++) {

    cs_lnum_t cell_id = pv.cell_id(p_id);
    pv.cell_id_prev(p_id) = cell_id;

    if (n_loops_local > max_propagation_loops)
      return false;

    cs_real_t dt_part = -1.;
    if (   p_info->tracking_step_id == CS_LAGR_TRACK_STEP_VIRTUAL_PARTNER
        && sum_t_intersect < cw.epzero) {

      /* Integration of the deterministic virtual partner */
      dt_part = dtp * pv.remaining_integ_time(p_id);

      for (int phase_id = 0; phase_id < n_phases; phase_id++) {
        cs::lagr::car_result r = {};
        r.taup = taup[phase_id];
        for (int i = 0; i < 3; i++) {
          r.tlag[i] = tlag[phase_id][i];
          r.piil[i] = piil[phase_id][i];
          r.beta[i] = beta[i];
          for (int j = 0; j < 3; j++)
            r.bx[i][j] = bx[phase_id][i][j];
        }
        r.tempct[0] = tempct[0];
        r.tempct[1] = tempct[1];

        cs::lagr::car(*cw.car, pv, p_id, phase_id, 1, r);

        taup[phase_id] = r.taup;
        for (int i = 0; i < 3; i++) {
          tlag[phase_id][i] = r.tlag[i];
          piil[phase_id][i] = r.piil[i];
          beta[i] = r.beta[i];
          for (int j = 0; j < 3; j++)
            bx[phase_id][i][j] = r.bx[i][j];
        }
        tempct[0] = r.tempct[0];
        tempct[1] = r.tempct[1];
      }

      /* Forces (no user external forces) */
      for (int i = 0; i < 3; i++)
        force_p[i] = 0.;
      cs::lagr::car_force(*cw.car, pv, p_id, force_p);

      /* Predict virtual partner target */
      {
        const cs_real_t zero_vagaus[CS_LAGR_MAX_CARRIER_PHASES + 2][3] = {};
        const cs_real_t zero_br_gaus[6] = {0., 0., 0., 0., 0., 0.};
        cs_real_t dummy_vel[3], dummy_vel_seen[3];
        cs::lagr::sde_vels_pos_1st_order(*cw.sde, pv, p_id, dt_part, 1,
                                         taup, tlag, piil, bx, zero_vagaus,
                                         zero_br_gaus, force_p, beta,
                                         true, /* is_virtual */
                                         p_info->end_coords,
                                         dummy_vel, dummy_vel_seen,
                                         nullptr);
      }
      dt_incremented_in_subiter = 0.;

      /* Stateless random Gaussian variables */
      const int n_rv =   ((cw.draw_vagaus) ? 3 * n_vagaus : 0)
                       + ((cw.draw_br_gaus) ? 6 : 0);
      cs_real_t rv[3*(CS_LAGR_MAX_CARRIER_PHASES + 2) + 6];
      _stateless_rv_gaussian(cw.rank_id, cw.nt_cur, p_id,
                             cw.displacement_step_id, draw_id, n_rv, rv);
      draw_id += 1;
      for (int k = 0; k < n_vagaus; k++)
        for (int i = 0; i < 3; i++)
          vagaus[k][i] = (cw.draw_vagaus) ? rv[3*k + i] : 0.;
      const cs_real_t *rv_br = rv + ((cw.draw_vagaus) ? 3 * n_vagaus : 0);
      for (int i = 0; i < 6; i++)
        br_gaus[i] = (cw.draw_br_gaus) ? rv_br[i] : 0.;
    }

    /* Track the integrated position */
    if (p_info->tracking_step_id == CS_LAGR_TRACK_STEP_VIRTUAL_PARTNER) {
      for (int k = 0; k < 3; k++)
        next_location[k] = p_info->end_coords[k];
    }
    else {
      for (int k = 0; k < 3; k++)
        next_location[k] = particle_coord[k];
    }

    /* Dimensionless test: no movement ? */
    const cs_real_t inv_ref_length = 1./cbrt(tc.cell_vol[cell_id]);
    cs_real_t disp[3];
    for (int k = 0; k < 3; k++)
      disp[k] = next_location[k] - prev_location[k];
    if (   fabs(disp[0] * inv_ref_length) < 1e-15
        && fabs(disp[1] * inv_ref_length) < 1e-15
        && fabs(disp[2] * inv_ref_length) < 1e-15) {

      if (p_info->tracking_step_id == CS_LAGR_TRACK_STEP_VIRTUAL_PARTNER) {
        dt_part = dtp * pv.remaining_integ_time(p_id);
        if (! _cw_integ_particle(cw, pv, p_id, dt_part, taup, tlag, piil, bx,
                                 vagaus, br_gaus, force_p, beta,
                                 tempct[0], &rs))
          return false;
        pv.remaining_integ_time(p_id) = -1;
        p_info->tracking_step_id = CS_LAGR_TRACK_STEP_STOCHASTIC_FINAL;
      }
      else if (   p_info->tracking_step_id
               == CS_LAGR_TRACK_STEP_STOCHASTIC_WALL_SYNC) {
        for (int i = 0; i < 3; i++)
          prev_location[i] = particle_coord[i];
        p_info->tracking_step_id = CS_LAGR_TRACK_STEP_VIRTUAL_PARTNER;
        _cw_current_to_previous(cw, pv, p_id);
      }
      else if (   p_info->tracking_step_id
               == CS_LAGR_TRACK_STEP_STOCHASTIC_FINAL) {
        p_info->state = CS_LAGR_PART_TREATED;
        p_info->tracking_step_id = CS_LAGR_TRACK_STEP_COMPLETED;
      }

      continue;
    }

    /* Deposition model: particle entering a local cell */

    if (tc.deposition && pv.attr_real(p_id, CS_LAGR_YPLUS) < 0.)
      _track_wall_cell(tc, pv, p_id, cell_id);

    /* Loop on faces connected to the current cell (with a single
       repositioning at the cell center if the particle is not truly
       within the cell) */

    cs_lnum_t exit_face = -1; /* id in [interior faces + boundary faces] */
    cs_real_t rel_disp_intersect = -1;
    cs_real_t face_norm[3] = {0, 0, 0};

    for (int n_restart = 0; ; n_restart++) {

      exit_face = -1;
      double adist_min = 2.;
      rel_disp_intersect = -1;
      int n_in = 0, n_out = 0;

      const cs_lnum_t n_cell_i_faces =   tc.cell_cells_idx[cell_id+1]
                                       - tc.cell_cells_idx[cell_id];
      const cs_lnum_t n_cell_b_faces =   tc.cell_b_faces_idx[cell_id+1]
                                       - tc.cell_b_faces_idx[cell_id];
      cs_lnum_t n_cell_faces = n_cell_i_faces + n_cell_b_faces;
      if (tc.cell_hb_faces_idx != nullptr)
        n_cell_faces +=   tc.cell_hb_faces_idx[cell_id+1]
                        - tc.cell_hb_faces_idx[cell_id];

      for (cs_lnum_t i = 0; i < n_cell_faces; i++) {

        cs_lnum_t face_id, n_vertices;
        const cs_lnum_t *face_connect;
        const cs_real_t *face_cog;
        int reorient_face = 1;

        if (i < n_cell_i_faces) { /* Interior face */
          face_id = tc.cell_i_faces[tc.cell_cells_idx[cell_id] + i];
          if (cell_id == tc.i_face_cells[face_id][1])
            reorient_face = -1;
          cs_lnum_t vtx_start = tc.i_face_vtx_idx[face_id];
          n_vertices = tc.i_face_vtx_idx[face_id+1] - vtx_start;
          face_connect = tc.i_face_vtx_lst + vtx_start;
          face_cog = tc.i_face_cog[face_id];
        }
        else { /* Boundary face */
          cs_lnum_t j = i - n_cell_i_faces;
          if (j < n_cell_b_faces)
            face_id = tc.cell_b_faces[tc.cell_b_faces_idx[cell_id] + j];
          else {
            j -= n_cell_b_faces;
            face_id = tc.cell_hb_faces[tc.cell_hb_faces_idx[cell_id] + j];
          }
          cs_lnum_t vtx_start = tc.b_face_vtx_idx[face_id];
          n_vertices = tc.b_face_vtx_idx[face_id+1] - vtx_start;
          face_connect = tc.b_face_vtx_lst + vtx_start;
          face_cog = tc.b_face_cog[face_id];
        }

        int n_crossings[2] = {0, 0};

        double t = cs_geom_segment_intersect_face(reorient_face,
                                                  n_vertices,
                                                  face_connect,
                                                  tc.vtx_coord,
                                                  face_cog,
                                                  prev_location,
                                                  next_location,
                                                  n_crossings,
                                                  face_norm);

        n_in += n_crossings[0];
        n_out += n_crossings[1];

        /* Store the nearest intersection */
        if (t < adist_min && t >= 0) {
          exit_face = face_id;
          if (i >= n_cell_i_faces)
            exit_face += tc.n_i_faces;
          rel_disp_intersect = t;
          adist_min = rel_disp_intersect;
        }
      }

      if (n_in == n_out && !(n_in == 0 && n_out == 0))
        break;

      /* Particle not truly within the current cell: restart from the cell
         center once, tracking error otherwise (host treatment) */
      if (n_restart > 0)
        return false;

      for (int k = 0; k < 3; k++)
        prev_location[k] = tc.cell_cen[cell_id][k];
      pv.tr_reposition(p_id) += 1;
    }

    bool specific_face_interaction = false;

    /* Virtual partner reaching a specular rebound face (wall, symmetry) */
    bool vp_specular_rebound = false;
    const cs_lagr_track_step_t prev_tracking_step_id
      = (cs_lagr_track_step_t)p_info->tracking_step_id;

    cs_real_t remain_time = 1.;
    const cs_real_t t_intersect = cs::min(cs::abs(rel_disp_intersect), 1.);
    sum_t_intersect += t_intersect * (1. - sum_t_intersect);

    if (p_info->tracking_step_id == CS_LAGR_TRACK_STEP_VIRTUAL_PARTNER) {
      remain_time = pv.remaining_integ_time(p_id);
      dt_part = remain_time * sum_t_intersect * dtp;
    }

    if (exit_face >= 0 && exit_face < tc.n_i_faces) {

      /* Particle moves to the neighbor cell */

      const cs_lnum_t face_id = exit_face;

      if (tc.i_face_zone_id != nullptr && tc.i_face_zone_id[face_id] >= 0)
        return false;  /* internal condition: host treatment */

      const cs_lnum_t c_id1 = tc.i_face_cells[face_id][0];
      const cs_lnum_t c_id2 = tc.i_face_cells[face_id][1];

      p_info->last_face_id = exit_face;
      if (has_neighbor_face)
        pv.attr_lnum(p_id, CS_LAGR_NEIGHBOR_FACE_ID) = -1;

      /* Stop the integration at the face (as _internal_treatment) */
      {
        const cs_real_t *cell_cen
          = tc.cell_cen[(cell_id == c_id1) ? c_id2 : c_id1];
        for (int k = 0; k < 3; k++) {
          const cs_real_t d = next_location[k] - prev_location[k];
          const cs_real_t intersect_pt = d * rel_disp_intersect
                                         + prev_location[k];
          prev_location[k] =   intersect_pt
                             + bc_epsilon * (cell_cen[k] - intersect_pt);
        }
      }

      cell_id = (cell_id == c_id1) ? c_id2 : c_id1;
      pv.cell_id(p_id) = cell_id;

      /* Particle changes rank or crosses a periodicity */
      if (cell_id >= tc.n_cells) {
        p_info->state = CS_LAGR_PART_TO_SYNC_NEXT;
        if (has_yplus)
          pv.attr_real(p_id, CS_LAGR_YPLUS) = - 1.;
      }

      /* Deposition model: update in the new cell */
      else if (tc.deposition)
        _track_wall_cell(tc, pv, p_id, cell_id);

    }
    else if (exit_face >= tc.n_i_faces) {

      /* Particle reaches a boundary face */

      const cs_lnum_t face_id = exit_face - tc.n_i_faces;
      const char b_type = tc.b_type[face_id];

      /* Exit through an outlet or inlet face (as in _boundary_treatment) */
      const bool b_exit
        = (   (b_type == CS_LAGR_OUTLET || b_type == CS_LAGR_INLET)
           && tc.exit_zone != nullptr && p_id < tc.exit_zone_size);

      if (!b_exit && b_type != CS_LAGR_SYM && b_type != CS_LAGR_REBOUND)
        return false;  /* other boundary types: host treatment */

      const bool is_vp
        = (p_info->tracking_step_id == CS_LAGR_TRACK_STEP_VIRTUAL_PARTNER);
      vp_specular_rebound = (!b_exit && is_vp && rel_disp_intersect > 0.);

      const cs_real_t *target_loc
        = (is_vp) ? p_info->end_coords : particle_coord;
      cs_real_t intersect_pt[3];
      for (int k = 0; k < 3; k++)
        intersect_pt[k] =   (target_loc[k] - prev_location[k])
                          * rel_disp_intersect + prev_location[k];

      if (b_exit) {
        p_info->state = CS_LAGR_PART_OUT;
        p_info->tracking_step_id = CS_LAGR_TRACK_STEP_COMPLETED;
        pv.remaining_integ_time(p_id) = -1.;
        for (int k = 0; k < 3; k++)
          particle_coord[k] = intersect_pt[k];
        tc.exit_zone[p_id] = tc.b_face_zone_id[face_id];
      }
      else if (vp_specular_rebound) {
        /* No interaction of the stochastic particle itself */
        for (int k = 0; k < 3; k++)
          prev_location[k] =   intersect_pt[k]
                             + bc_epsilon * (  tc.cell_cen[cell_id][k]
                                             - intersect_pt[k]);
      }
      else
        _specular_rebound(tc, pv, p_id, p_info, b_type, cell_id,
                          face_id, intersect_pt, face_norm);

      specific_face_interaction = true;
      p_info->last_face_id = face_id;

    }
    else {

      /* No face crossed */

      if (   p_info->tracking_step_id
          == CS_LAGR_TRACK_STEP_STOCHASTIC_WALL_SYNC) {
        /* stochastic particle has finished reaching the sync position */
        for (int i = 0; i < 3; i++)
          prev_location[i] = particle_coord[i];

        sum_t_intersect = 0.;
        dt_incremented_in_subiter = 0.;
        _cw_current_to_previous(cw, pv, p_id);

        if (pv.remaining_integ_time(p_id) <= 0.) {
          p_info->state = CS_LAGR_PART_TREATED;
          p_info->tracking_step_id = CS_LAGR_TRACK_STEP_COMPLETED;
        }
        else
          p_info->tracking_step_id = CS_LAGR_TRACK_STEP_VIRTUAL_PARTNER;
      }
      else if (   p_info->tracking_step_id
               == CS_LAGR_TRACK_STEP_STOCHASTIC_FINAL) {
        p_info->state = CS_LAGR_PART_TREATED;
        p_info->tracking_step_id = CS_LAGR_TRACK_STEP_COMPLETED;
      }
      else if (   p_info->tracking_step_id
               == CS_LAGR_TRACK_STEP_VIRTUAL_PARTNER) {
        /* the virtual partner remains in the cell: track the final
           stochastic particle position */
        p_info->tracking_step_id = CS_LAGR_TRACK_STEP_STOCHASTIC_FINAL;
      }

    }

    if (prev_tracking_step_id == CS_LAGR_TRACK_STEP_VIRTUAL_PARTNER) {

      /* Avoid spurious oscillation around specific points */
      const bool is_micro_crossing
        = (   sum_t_intersect < 1. / max_propagation_loops
           && exit_face >= 0
           && exit_face < tc.n_i_faces
           && cell_id != save_old_cell_id);

      if (   (!specific_face_interaction || vp_specular_rebound)
          && !is_micro_crossing
          && (   cell_id != save_old_cell_id || exit_face < 0
              || vp_specular_rebound)) {
        if (! _cw_integ_particle(cw, pv, p_id, dt_part, taup, tlag, piil, bx,
                                 vagaus, br_gaus, force_p, beta,
                                 tempct[0], &rs))
          return false;
      }

      /* Contributions to 2-way coupling source terms and statistics in the
         previous cell */

      const cs_real_t dt_incr = dt_part - dt_incremented_in_subiter;

      if (cw.record) {
        if (n_contribs == _CW_CHUNK_SIZE) {
          const cs_lnum_t next = cs::atomic::fetch_add(cw.n_chunks,
                                                       (cs_lnum_t)1);
          if (next >= cw.n_chunks_max)
            return false;
          cw.c_next[chunk_id] = next;
          chunk_id = next;
          n_contribs = 0;
        }
        const cs_lnum_t c_id = chunk_id*_CW_CHUNK_SIZE + n_contribs;
        n_contribs += 1;
        cw.c_cell_id[c_id] = pv.cell_id_prev(p_id);
        if (cw.cpl_any)
          _cw_coupling_terms(cw, pv, p_id, dt_incr, taup[0], force_p,
                             tempct[0],
                             cw.c_cpl + (size_t)c_id
                                        * CS_LAGR_COUPLING_N_CONTRIB_TERMS);
        if (cw.stat_active) {
          cw.c_weight[c_id] = pv.stat_weight(p_id);
          cw.c_rel_time[c_id] = dt_incr / dtp;
          cs_real_t *c_v = cw.c_vals + (size_t)cw.stat_desc.n_vals*c_id;
          for (int j = 0; j < cw.stat_desc.n_attrs; j++) {
            const cs_real_t *p_v
              = pv.attr_real_ptr(p_id,
                                 (cs_lagr_attribute_t)cw.stat_desc.attr[j]);
            const int o = cw.stat_desc.offset[cw.stat_desc.attr[j]];
            for (int l = 0; l < cw.stat_desc.n_comp[j]; l++)
              c_v[o + l] = p_v[l];
          }
          if (cw.stat_desc.class_offset > -1)
            c_v[cw.stat_desc.class_offset]
              = pv.attr_lnum(p_id, CS_LAGR_STAT_CLASS);
        }
      }

      if (  (   cell_id == save_old_cell_id && exit_face >= 0
             && exit_face < tc.n_i_faces)
          || is_micro_crossing) {
        dt_incremented_in_subiter = dt_part;

        save_old_cell_id = pv.cell_id_prev(p_id);
        pv.cell_id_prev(p_id) = cell_id;

        if ((1. - sum_t_intersect) < 1. / max_propagation_loops) {
          remain_time = -1.;
          pv.remaining_integ_time(p_id) = -1.;
          p_info->tracking_step_id = CS_LAGR_TRACK_STEP_STOCHASTIC_FINAL;
        }
      }
      else if (specific_face_interaction) {
        if (p_info->state == CS_LAGR_PART_TO_SYNC)
          p_info->tracking_step_id = CS_LAGR_TRACK_STEP_STOCHASTIC_WALL_SYNC;

        dt_incremented_in_subiter = dt_part;
        save_old_cell_id = pv.cell_id_prev(p_id);
        pv.cell_id_prev(p_id) = cell_id;

        if (   (1. - sum_t_intersect) < 1. / max_propagation_loops
            || remain_time * (1. - sum_t_intersect) <= 0.) {
          remain_time = -1.;
          pv.remaining_integ_time(p_id) = -1.;
        }
        else {
          remain_time = remain_time * (1. - sum_t_intersect);
          pv.remaining_integ_time(p_id) = remain_time;
        }
      }
      else {
        save_old_cell_id = pv.cell_id_prev(p_id);

        _cw_current_to_previous(cw, pv, p_id);

        if (   exit_face < 0
            || (1. - sum_t_intersect) < 1. / max_propagation_loops) {
          pv.remaining_integ_time(p_id) = -1.;
          p_info->tracking_step_id = CS_LAGR_TRACK_STEP_STOCHASTIC_FINAL;
        }
        else {
          remain_time = remain_time * (1. - sum_t_intersect);
          pv.remaining_integ_time(p_id) = remain_time;
        }
        sum_t_intersect = 0.;
      }
    }
  }

  return true;
}

/*----------------------------------------------------------------------------
 * Check whether the propagation of particles with the cell-wise scheme can
 * use the device propagation (with particle statistics, only if they can
 * be updated from recorded contributions).
 *
 * parameters:
 *   events   <-- boundary events structure, or nullptr
 *----------------------------------------------------------------------------*/

static bool
_cw_dispatch_is_available(const cs_lagr_event_set_t  *events)
{
  const cs_lagr_time_scheme_t *time_scheme = cs_glob_lagr_time_scheme;
  cs_lagr_stat_contrib_desc_t desc;

  return (   _sde_dispatch_is_available()
          && cs_glob_lagr_model->n_user_variables == 0
          && time_scheme->cell_wise_integ == 1
          && time_scheme->max_perio_or_rank_crossed > 1
          && (   time_scheme->iilagr != CS_LAGR_TWOWAY_COUPLING
              || cs_lagr_coupling_contribs_available())
          && events == nullptr
          && cs_glob_lagr_boundary_interactions->has_part_impact_nbr == 0
          && (   cs_glob_time_step->nt_cur < cs_glob_lagr_stat_options->idstnt
              || cs_lagr_stat_contrib_desc(&desc)));
}

/*----------------------------------------------------------------------------
 * Propagate the particles with the cell-wise scheme in a single dispatch
 * loop, on the accelerator if available.
 *
 * Each particle is first copied to a contiguous record, so that it can be
 * restored when left to the host propagation. Contributions to particle
 * statistics are recorded, then applied cell by cell.
 *
 * parameters:
 *   p_set           <-> particle set
 *   particle_range  <-- range of particles to propagate
 *   displacement_step_id  <-- displacement step in current time step
 *   visc_length     <-- viscous layer thickness (per boundary face)
 *   car_ctx         <-- characteristics context (fields at previous step)
 *   sde_ctx         <-- SDE context
 *
 * returns:
 *   number of particles left to the host propagation
 *----------------------------------------------------------------------------*/

static cs_gnum_t
_cw_dispatch(cs_lagr_particle_set_t       &p_set,
             const cs_lnum_t               particle_range[2],
             int                           displacement_step_id,
             const cs_real_t               visc_length[],
             const cs_lagr_car_context_t  &car_ctx,
             const cs_lagr_sde_context_t  &sde_ctx)
{
  CS_PROFILE_FUNC_RANGE();

  const cs::lagr::particle_view pv = p_set.view();
  const cs_lagr_attribute_map_t *p_am = p_set.p_am;
  const cs_lnum_t p_s_id = particle_range[0];
  const cs_lnum_t n_p = particle_range[1] - particle_range[0];

  cs_dispatch_context ctx;
  ctx.set_use_gpu(cs_glob_lagr_time_scheme->particles_on_device > 0);
#if defined(__CUDACC__)
  /* Register-heavy kernel with uneven work per particle: smaller blocks
     balance the load better at the same occupancy */
  ctx.set_cuda_grid(-1, 128);
#endif

  /* The contexts exceed the kernel parameter space: pass them through
     device-accessible memory */

  _track_context_t *_tc = nullptr;
  cs_lagr_car_context_t *_car_ctx = nullptr;
  cs_lagr_sde_context_t *_sde_ctx = nullptr;
  _cw_context_t *_cw = nullptr;
  CS_MALLOC_HD(_tc, 1, _track_context_t, cs_alloc_mode);
  CS_MALLOC_HD(_car_ctx, 1, cs_lagr_car_context_t, cs_alloc_mode);
  CS_MALLOC_HD(_sde_ctx, 1, cs_lagr_sde_context_t, cs_alloc_mode);
  CS_MALLOC_HD(_cw, 1, _cw_context_t, cs_alloc_mode);
  new (_tc) _track_context_t(_track_context_build(visc_length));
  new (_car_ctx) cs_lagr_car_context_t(car_ctx);
  new (_sde_ctx) cs_lagr_sde_context_t(sde_ctx);

  _cw_context_t &cw = *_cw;
  cw.tc = _tc;
  cw.car = _car_ctx;
  cw.sde = _sde_ctx;
  cw.dtp = cs_glob_lagr_time_step->dtp;
  cw.epzero = cs_math_epzero;
  cw.n_phases = car_ctx.carrier.n_phases;
  cw.draw_vagaus = (cs_glob_lagr_model->idistu == 1);
  cw.draw_br_gaus = (cs_glob_lagr_brownian->lamvbr == 1);
  cw.rank_id = cs::max(cs_glob_rank_id, 0);
  cw.nt_cur = cs_glob_time_step->nt_cur;
  cw.displacement_step_id = displacement_step_id;

  cw.n_max = p_set.n_particles_max;
  cw.extents = p_am->extents;
  cw.n_fields = p_am->n_fields;
  cw.field_displ = p_am->field_displ;
  cw.field_size = p_am->field_size;

  cw.n_c2p = 0;
  for (int i_attr = 0; i_attr < CS_LAGR_N_ATTRIBUTES; i_attr++) {
    if (p_am->count[1][i_attr] > 0 && p_am->count[0][i_attr] > 0) {
      cw.c2p_cur[cw.n_c2p] = p_am->displ[0][i_attr];
      cw.c2p_prev[cw.n_c2p] = p_am->displ[1][i_attr];
      cw.c2p_size[cw.n_c2p] = p_am->size[i_attr];
      cw.n_c2p += 1;
    }
  }
  cw.rank_id_prev_displ = p_am->displ[1][CS_LAGR_RANK_ID];

  /* Contributions to particle statistics (one chunk per particle, and a
     pool for particles with more contributions) */

  cw.stat_active
    = (cs_glob_time_step->nt_cur >= cs_glob_lagr_stat_options->idstnt);
  cw.twoway
    = (cs_glob_lagr_time_scheme->iilagr == CS_LAGR_TWOWAY_COUPLING);
  cw.twoway_dyn
    = (cw.twoway && cs_glob_lagr_source_terms->has_twoway_dyn == 1);
  {
    const cs_lagr_specific_physics_t *sp = cs_glob_lagr_specific_physics;
    const cs_lagr_source_terms_t *lag_st = cs_glob_lagr_source_terms;
    cw.cpl_mass = (   cw.twoway && lag_st->has_twoway_mass == 1
                   && (sp->solve_mass == 1 || sp->solve_diameter == 1));
    cw.cpl_thermal
      = (   cw.twoway && lag_st->has_twoway_thermal == 1
         && cs_glob_lagr_model->physical_model == CS_LAGR_PHYS_HEAT
         && sp->solve_temperature == 1);
    cw.cpl_any = (cw.twoway_dyn || cw.cpl_mass || cw.cpl_thermal);
  }
  {
    const cs_lagr_extra_module_t *extra = cs_glob_lagr_extra_module;
    cw.cpl_k = (   extra->turb_type == CS_TURB_LES
                || (   extra->turb_type == CS_TURB_RANS
                    && extra->turb_order == CS_TURB_FIRST_ORDER
                    && extra->iturb != CS_TURB_SPALART_ALLMARAS));
    cw.cpl_rij = (   !cw.cpl_k && extra->turb_type == CS_TURB_RANS
                  && extra->turb_order == CS_TURB_SECOND_ORDER);
  }
  cw.cell_vol = cs_glob_mesh_quantities->cell_vol;
  cw.c_cpl = nullptr;
  cw.record = (cw.stat_active || cw.twoway);
  cw.n_chunks_max = n_p + n_p/2 + 64;
  const cs_lnum_t n_c = cw.n_chunks_max * _CW_CHUNK_SIZE;
  cw.n_chunks = nullptr;
  cw.c_next = nullptr;
  cw.c_cell_id = nullptr;
  cw.c_weight = nullptr;
  cw.c_rel_time = nullptr;
  cw.c_vals = nullptr;
  if (cw.record) {
    cw.n_chunks = _work_buf<cs_lnum_t>(_WB_CW_N_CHUNKS, 1, cs_alloc_mode);
    cw.c_next = _work_buf<cs_lnum_t>(_WB_CW_C_NEXT, cw.n_chunks_max,
                                     cs_alloc_mode);
    cw.c_cell_id = _work_buf<cs_lnum_t>(_WB_CW_C_CELL_ID, n_c, cs_alloc_mode);
    if (cw.stat_active) {
      cs_lagr_stat_contrib_desc(&(cw.stat_desc));
      cw.c_weight = _work_buf<cs_real_t>(_WB_CW_C_WEIGHT, n_c,
                                         cs_alloc_mode);
      cw.c_rel_time = _work_buf<cs_real_t>(_WB_CW_C_REL_TIME, n_c,
                                           cs_alloc_mode);
      cw.c_vals = _work_buf<cs_real_t>(_WB_CW_C_VALS,
                                       (size_t)n_c * cw.stat_desc.n_vals,
                                       cs_alloc_mode);
    }
    if (cw.cpl_any)
      cw.c_cpl = _work_buf<cs_real_t>(_WB_CW_C_CPL,
                                      (size_t)n_c
                                      * CS_LAGR_COUPLING_N_CONTRIB_TERMS,
                                      cs_alloc_mode);
    cw.n_chunks[0] = n_p;
    cs_lnum_t *c_next = cw.c_next, *c_cell_id = cw.c_cell_id;
    ctx.parallel_for(cw.n_chunks_max, [=] CS_F_HOST_DEVICE (cs_lnum_t i) {
      c_next[i] = -1;
      for (int j = 0; j < _CW_CHUNK_SIZE; j++)
        c_cell_id[i*_CW_CHUNK_SIZE + j] = -1;
    });
  }

  const _cw_context_t *c_cw = _cw;

  /* Particle records for restoration */

  unsigned char *backup
    = _work_buf<unsigned char>(_WB_CW_BACKUP, (size_t)n_p * p_am->extents,
                               cs_alloc_mode_device);
  const size_t extents = p_am->extents;

  cs_gnum_t n_host = 0;

  ctx.parallel_for_reduce_sum
    (n_p, n_host, [=] CS_F_HOST_DEVICE
     (cs_lnum_t i, CS_DISPATCH_REDUCER_TYPE(cs_gnum_t) &n_h)
  {
    const cs_lnum_t p_id = p_s_id + i;
    const cs_lagr_tracking_info_t *p_info
      = reinterpret_cast<const cs_lagr_tracking_info_t *>(pv.data(p_id));

    if (p_info->state != CS_LAGR_PART_TO_SYNC)
      return;

    unsigned char *record = backup + extents*i;
    _cw_record_copy(*c_cw, pv, p_id, record, true);

    if (! _cw_propagate_particle(*c_cw, pv, p_id, i)) {
      _cw_record_copy(*c_cw, pv, p_id, record, false);
      if (c_cw->tc->exit_zone != nullptr && p_id < c_cw->tc->exit_zone_size)
        c_cw->tc->exit_zone[p_id] = -1;
      if (c_cw->record) {
        for (cs_lnum_t c = i; c > -1; c = c_cw->c_next[c]) {
          for (int j = 0; j < _CW_CHUNK_SIZE; j++)
            c_cw->c_cell_id[c*_CW_CHUNK_SIZE + j] = -1;
        }
      }
      n_h += 1;
    }
  });

  ctx.wait();

  /* 2-way coupling source terms and statistics, in the same order as with
     the host propagation (particles left to the host contribute
     afterwards) */

  if (cw.record) {

    /* Order of contributions: by particle, then by chunk */

    cs_lagr_prefetch_d2h(cw.c_next, cw.n_chunks_max * sizeof(cs_lnum_t));
    cs_lagr_prefetch_d2h(cw.c_cell_id, n_c * sizeof(cs_lnum_t));

    cs_lnum_t *seq = _work_buf<cs_lnum_t>(_WB_CW_SEQ, n_c, CS_ALLOC_HOST);
    cs_lnum_t n_seq = 0;
    for (cs_lnum_t i = 0; i < n_p; i++) {
      for (cs_lnum_t c = i; c > -1; c = cw.c_next[c]) {
        for (int j = 0; j < _CW_CHUNK_SIZE; j++) {
          const cs_lnum_t c_id = c*_CW_CHUNK_SIZE + j;
          if (cw.c_cell_id[c_id] > -1)
            seq[n_seq++] = c_id;
        }
      }
    }

    if (cw.cpl_any)
      cs_lagr_coupling_apply_contribs(n_seq, seq, cw.c_cell_id, cw.c_cpl);

    if (cw.stat_active)
      cs_lagr_stat_apply_contribs(&(cw.stat_desc), n_seq, seq, cw.c_cell_id,
                                  cw.c_weight, cw.c_rel_time, cw.c_vals);

  }

  _tc->~_track_context_t();
  _car_ctx->~cs_lagr_car_context_t();
  _sde_ctx->~cs_lagr_sde_context_t();
  CS_FREE(_cw);
  CS_FREE(_tc);
  CS_FREE(_car_ctx);
  CS_FREE(_sde_ctx);

  return n_host;
}

/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*============================================================================
 * Public function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Initialize particle tracking subsystem
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_tracking_initialize(void)
{
  CS_PROFILE_FUNC_RANGE();

  /* Initialize particle set */

  cs_lagr_particle_set_create();

  cs_lagr_particle_set_t &p_set = cs_lagr_get_particle_set_ref();

  if (cs_glob_lagr_model->verbosity >= 2) {
    bft_printf("\n PARTICLE SET AFTER CREATION\n");
    cs_lagr_particle_set_dump(&p_set);
  }

  /* Initialization */

  for (cs_lnum_t p_id = 0; p_id < p_set.n_particles_max; p_id++)
    _tracking_info(p_set, p_id)->state = CS_LAGR_PART_TO_SYNC;

  /* Create all useful MPI_Datatypes */

#if defined(HAVE_MPI)
  if (cs_glob_n_ranks > 1) {
    _cs_mpi_particle_type = _define_particle_datatype(p_set.p_am);
  }
#endif
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Integrate or not SDEs associated to the particle and apply one
 * trajectography step to track the displacement.
 *
 * \param[in]     visc_length     viscous layer thickness
 * \param[in,out] particle_range  start and past-the-end ids of tracked
 * \param[in,out] particle_range  start and past-the-end ids of tracked
 * \param[in]     resol_sde       true  the sdes will be resolved
 *                                false only the trajectography step is done
 *
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_integ_track_particles(const cs_real_t  visc_length[],
                              cs_lnum_t        particle_range[2],
                              const bool       resol_sde)
{
  CS_PROFILE_FUNC_RANGE();
  const cs_mesh_t  *mesh = cs_glob_mesh;

  int  displacement_step_id = 0;
  int  continue_displacement = 1;

  cs_lagr_particle_set_t &p_set = cs_lagr_get_particle_set_ref();
  assert(&p_set != nullptr);
  cs_lagr_event_set_t     *events = nullptr;

  cs_lagr_extra_module_t *extra_i = cs_get_lagr_extra_module();
  cs_lagr_extra_module_t *extra = extra_i;
  int n_phases = extra->n_phases;

  const cs_lagr_model_t *lagr_model = cs_glob_lagr_model;

  const cs_lnum_t  failsafe_mode = lagr_model->failsafe_mode; /* If 1 : stop as soon as an error is
                                                                 detected */

  int t_stat_id = cs_timer_stats_id_by_name("particle_displacement_stage");
  const cs_mesh_quantities_t  *fvq = cs_glob_mesh_quantities;

  int t_top_id = cs_timer_stats_switch(t_stat_id);

  if (cs_lagr_stat_is_active(CS_LAGR_STAT_GROUP_TRACKING_EVENT)) {
    events = cs_lagr_event_set_boundary_interaction();
    /* Event set "expected" size: n boundary faces*2 */
    cs_lnum_t events_min_size = mesh->n_b_faces * 2;
    if (events->n_events_max < events_min_size)
      cs_lagr_event_set_resize(events, events_min_size);
  }

  int cell_wise_integ = cs_glob_lagr_time_scheme->cell_wise_integ;


  const int *b_face_zone_id = cs_boundary_zone_face_class_id();

  /* Non cell-wise scheme: pre-draw the Gaussian variables of all particles,
     in particle order and with the same calls as on-the-fly draws (same
     sequence when no other draw occurs in the loop), so that the SDE
     integration does not depend on the global random generator state.
     Done before the transfer of the particle data to the device, as it
     reads particle flags on host. */

  const bool draw_vagaus = (cs_glob_lagr_model->idistu == 1);
  const bool draw_br_gaus = (cs_glob_lagr_brownian->lamvbr == 1);
  const int n_vagaus = n_phases + 2;
  const cs_lnum_t n_rv =   ((draw_vagaus) ? 3 * n_vagaus : 0)
                         + ((draw_br_gaus) ? 6 : 0);
  const cs_lnum_t n_rv_particles = p_set.n_particles;
  cs_real_t *rv_pre = nullptr;

  if (resol_sde && cell_wise_integ == 0 && n_rv > 0) {
    CS_MALLOC_HD(rv_pre, n_rv * n_rv_particles, cs_real_t, cs_alloc_mode);
    for (cs_lnum_t p_id = 0; p_id < n_rv_particles; p_id++) {
      if (p_set.flag(p_id, CS_LAGR_PART_FIXED))
        continue;
      cs_real_t *_rv = rv_pre + n_rv * p_id;
      if (draw_vagaus)
        cs_random_normal(3 * n_vagaus, _rv);
      if (draw_br_gaus)
        cs_random_normal(6, _rv + ((draw_vagaus) ? 3 * n_vagaus : 0));
    }
  }

  /* With particle loops on device, the particle data is prefetched as a
     whole before the device loops, and back before the (host) tracking,
     rather than migrated page by page on access */

  /* Particle loops on device at this time step */
  _loops_on_device = (resol_sde) ? _decide_loops_on_device(p_set) : false;

  const bool particles_on_device = _loops_on_device;

  if (particles_on_device) {
    CS_PROFILE_RANGE("lagr_particles_h2d");
    p_set.prefetch_h2d(p_set.n_particles);
  }

  _initialize_displacement(p_set, particle_range, resol_sde);

  /* Contexts for the particle characteristics, with carrier fields at the
     previous and current time steps */
  const cs_lagr_car_context_t car_ctx_prev = cs_lagr_car_context(1);
  const cs_lagr_car_context_t car_ctx_cur = cs_lagr_car_context(0);

  /* Context for the integration of the particle SDEs */
  const cs_lagr_sde_context_t sde_ctx = cs_lagr_sde_context();

  int n_new_particles = 0;

  const cs_real_t  *cell_vol = cs_glob_mesh_quantities->cell_vol;

  /* particle properties */
  cs_real_2_t tempct;
  cs_real_t cpgd1, cpgd2, cpght, tsfext;
  cs_real_3_t beta = { 0., 0., 0.};
  cs_real_3_t force_p;
  cs_real_6_t br_gaus;
  /* Work arrays of host loops */
  cs_array<cs_real_t> taup(n_phases, CS_ALLOC_HOST);
  cs_array_2d<cs_real_t> tlag(n_phases, 3, CS_ALLOC_HOST);
  cs_array_2d<cs_real_t> piil(n_phases, 3, CS_ALLOC_HOST);
  cs_array_2d<cs_real_t> vagaus(n_phases + 2, 3, CS_ALLOC_HOST);
  cs_array_3d<cs_real_t> bx(n_phases, 3, 3, CS_ALLOC_HOST);

  int nor = 1;

  cs_real_t   *list_taup = nullptr;
  cs_real_3_t *list_force_p = nullptr;
  cs_real_2_t *list_tempct = nullptr;

  /* Deprecated integration (not cell_wise) */
  if (resol_sde && cell_wise_integ == 0) {
    cs_real_t dtp = cs_glob_lagr_time_step->dtp;
    /* if two-way coupling used: save taup force_p and temcpt for coupling
     * Reinit of t_st_... after cs_lagr_coupling as lagr_st_vel used in piil*/
    if (   cs_glob_lagr_time_scheme->iilagr == CS_LAGR_TWOWAY_COUPLING
        && cs_glob_lagr_time_scheme->t_order == 1) {
      CS_MALLOC_HD(list_taup, p_set.n_particles, cs_real_t, cs_alloc_mode);
      CS_MALLOC_HD(list_force_p, p_set.n_particles, cs_real_3_t,
                   cs_alloc_mode);
      CS_MALLOC_HD(list_tempct, p_set.n_particles, cs_real_2_t,
                   cs_alloc_mode);
    }


    cs_lnum_t n_host_ids = 0;
    cs_lnum_t *host_ids = nullptr;

    if (_sde_dispatch_is_available()) {

      /* Device-callable functions only, single dispatch loop */

      if (rv_pre != nullptr)
        cs_lagr_prefetch_h2d(rv_pre,
                             n_rv * n_rv_particles * sizeof(cs_real_t));

      /* With the deposition model, particles of the near-wall region are
         integrated on host afterwards */
      char *host_flag = nullptr;
      if (cs_glob_lagr_model->deposition > 0)
        CS_MALLOC_HD(host_flag, p_set.n_particles, char, cs_alloc_mode);

      /* With user variables, their SDEs are integrated on host afterwards
         (cs_user_lagr_sde), with saved particle characteristics */
      const int n_user_vars = cs_glob_lagr_model->n_user_variables;
      cs_real_t *u_taup = nullptr;
      cs_real_3_t *u_tlag = nullptr;
      cs_real_2_t *u_tempct = nullptr;
      if (n_user_vars > 0) {
        const cs_lnum_t n_p = p_set.n_particles;
        CS_MALLOC_HD(u_taup, n_p * n_phases, cs_real_t, cs_alloc_mode);
        CS_MALLOC_HD(u_tlag, n_p * n_phases, cs_real_3_t, cs_alloc_mode);
        CS_MALLOC_HD(u_tempct, n_p, cs_real_2_t, cs_alloc_mode);
      }

      cs_gnum_t n_imposed = _integ_sde_dispatch(car_ctx_prev,
                                                sde_ctx,
                                                p_set,
                                                dtp,
                                                rv_pre,
                                                n_rv,
                                                draw_vagaus,
                                                draw_br_gaus,
                                                list_taup,
                                                list_force_p,
                                                list_tempct,
                                                host_flag,
                                                u_taup,
                                                u_tlag,
                                                u_tempct);

      if (n_user_vars > 0) {
        const cs_lnum_t n_p = p_set.n_particles;
        if (host_flag != nullptr)
          cs_lagr_prefetch_d2h(host_flag, n_p);
        cs_lagr_prefetch_d2h(u_taup, n_p * n_phases * sizeof(cs_real_t));
        cs_lagr_prefetch_d2h(u_tlag, n_p * n_phases * sizeof(cs_real_3_t));
        cs_lagr_prefetch_d2h(u_tempct, n_p * sizeof(cs_real_2_t));
        if (particles_on_device)
          p_set.prefetch_d2h(n_p);
        for (cs_lnum_t p_id = 0; p_id < n_p; p_id++) {
          if (   p_set.flag(p_id, CS_LAGR_PART_FIXED)
              || (host_flag != nullptr && host_flag[p_id]))
            continue;
          cs_user_lagr_sde(dtp, p_id, u_taup + n_phases*p_id,
                           u_tlag + n_phases*p_id, u_tempct[p_id], nor);
        }
        if (particles_on_device)
          p_set.prefetch_h2d(n_p);
        CS_FREE(u_tempct);
        CS_FREE(u_tlag);
        CS_FREE(u_taup);
      }

      if (host_flag != nullptr) {
        cs_lagr_prefetch_d2h(host_flag, p_set.n_particles);
        for (cs_lnum_t p_id = 0; p_id < p_set.n_particles; p_id++) {
          if (host_flag[p_id])
            n_host_ids++;
        }
        if (n_host_ids > 0) {
          CS_MALLOC(host_ids, n_host_ids, cs_lnum_t);
          n_host_ids = 0;
          for (cs_lnum_t p_id = 0; p_id < p_set.n_particles; p_id++) {
            if (host_flag[p_id])
              host_ids[n_host_ids++] = p_id;
          }
        }
        CS_FREE(host_flag);
      }

      if (list_taup != nullptr) {
        const size_t n_p = p_set.n_particles;
        cs_lagr_prefetch_d2h(list_taup, n_p * sizeof(cs_real_t));
        cs_lagr_prefetch_d2h(list_force_p, n_p * sizeof(cs_real_3_t));
        cs_lagr_prefetch_d2h(list_tempct, n_p * sizeof(cs_real_2_t));
      }

      cs_parall_counter(&n_imposed, 1);
      if (n_imposed > 0)
        bft_error(__FILE__, __LINE__, 0,
                  _("%s: %llu particles with an imposed motion, which is not\n"
                    "available with particle loops on device."),
                  __func__, (unsigned long long)n_imposed);

    }
    else
      n_host_ids = p_set.n_particles;

    /* Particles integrated on host (all, or those left by the dispatch
       loop) */

    if (host_ids != nullptr && particles_on_device)
      p_set.prefetch_d2h(p_set.n_particles);

    {
      const cs_lnum_t n_loop = n_host_ids;
      for (cs_lnum_t h_id = 0; h_id < n_loop; h_id++) {
        const cs_lnum_t p_id = (host_ids != nullptr) ? host_ids[h_id] : h_id;
        cs_lagr_tracking_info_t *p_info = _tracking_info(p_set, p_id);

        /* Already marked out by _initialize_displacement; a negative
           relaxation time excludes it from the two-way coupling */
        if (p_set.flag(p_id, CS_LAGR_PART_TO_DELETE)) {
          if (list_taup != nullptr)
            list_taup[p_id] = -1.;
          continue;
        }

        if (p_set.flag(p_id, CS_LAGR_PART_FIXED)) {
          _tracking_info(p_set, p_id)->state = CS_LAGR_PART_STUCK;
          continue;
        }
        for (int phase_id = 0; phase_id < n_phases; phase_id ++) {
          cs_lagr_car(car_ctx_prev, /* fields at previous time step */
                      phase_id,
                      p_set,
                      p_id,
                      1, // nor
                      dtp,
                      &(taup[phase_id]),
                      tlag.sub_array(phase_id),
                      piil.sub_array(phase_id),
                      (cs_real_3_t *)bx.sub_array(phase_id),
                      tempct,
                      beta);

          /* Save bx values associated with particles for next pass */
          if (cs_glob_lagr_time_scheme->t_order == 2) {
            cs_real_t *jbx1 =
              p_set.attr_real_ptr(p_id, CS_LAGR_TURB_STATE_1);

            for (cs_lnum_t i = 0; i < 3; i++)
              jbx1[9 * phase_id + i] = bx(phase_id, i, 0);
          }
        }

        /* compute random Gaussian variables */
        _lagr_compute_rv_gaussian(p_set, p_id, nor,
                                  n_vagaus,
                                  draw_vagaus,
                                  vagaus,
                                  draw_br_gaus,
                                  br_gaus,
                                  (rv_pre != nullptr && p_id < n_rv_particles) ?
                                    rv_pre + n_rv * p_id : nullptr);

        cs_lagr_get_force_p(car_ctx_prev, dtp, p_set, p_id,
                            taup, tlag, piil, bx, tsfext, force_p);

        /* Integrate the particle associated SDEs */
        cs_random_stream_t rs_buf;
        cs_random_stream_t *rs = _sde_random_stream(&rs_buf, p_id, 0);
        _integ_particle_quantities(sde_ctx,
                                   p_set,
                                   p_id,
                                   rs,
                                   nor, // 1
                                   dtp,
                                   taup,
                                   tlag,
                                   piil,
                                   force_p,
                                   bx,
                                   tempct,
                                   &tsfext,
                                   visc_length,
                                   beta,
                                   vagaus,
                                   br_gaus,
                                   &cpgd1,
                                   &cpgd2,
                                   &cpght,
                                   &n_new_particles,
                                   true);

        /* The particle set may have been resized (new particles) */
        p_info = _tracking_info(p_set, p_id);

        /* save field particle quantities if still needed for coupling */
        if (   cs_glob_lagr_time_scheme->iilagr == CS_LAGR_TWOWAY_COUPLING
            && cs_glob_lagr_time_scheme->t_order == 1) {
          list_taup[p_id] = taup[0];
          for (int i = 0; i < 3; i++)
            list_force_p[p_id][i] = force_p[i];
          list_tempct[p_id][0] = tempct[0];
          list_tempct[p_id][1] = tempct[1];
        }

        cs_real_t  *particle_coord
          = p_set.coords(p_id);
        /* starting point for the tracking*/
        cs_real_t  *prev_location = p_info->start_coords;

        cs_real_t  disp[3];
        /* Assert if there is a displacement */
        for (int k = 0; k < 3; k++)
          disp[k] = particle_coord[k] - prev_location[k];

        cs_lnum_t cell_id = p_set.cell_id(p_id);
        cs_real_t inv_ref_length = 1. / cbrt(cell_vol[cell_id]);

        if (   fabs(disp[0] * inv_ref_length) < 1e-15
            && fabs(disp[1] * inv_ref_length) < 1e-15
            && fabs(disp[2] * inv_ref_length) < 1e-15) {
          p_info->state = CS_LAGR_PART_TREATED;
        }
      }

    }

    if (host_ids != nullptr && particles_on_device)
      p_set.prefetch_h2d(p_set.n_particles);

    CS_FREE(host_ids);
    CS_FREE(rv_pre);

    if (   cs_glob_lagr_time_scheme->iilagr == CS_LAGR_TWOWAY_COUPLING
        && cs_glob_lagr_time_scheme->t_order == 1) {
      cs_lagr_coupling_initialize();
      if (! cs_lagr_coupling_increment_all(p_set, dtp, list_taup,
                                           list_force_p, list_tempct)) {
        for (cs_lnum_t p_id = 0; p_id < p_set.n_particles; p_id++) {
          if (list_taup[p_id] < 0.) /* not integrated, see above */
            continue;
          cs_lagr_coupling_increment_part_contrib(p_set,
                                                  p_id,
                                                  dtp,
                                                  false,
                                                  list_taup[p_id],
                                                  list_force_p[p_id],
                                                  list_tempct[p_id]);
        }
      }
      CS_FREE(list_taup);
      CS_FREE(list_force_p);
      CS_FREE(list_tempct);
    }
  } /* end resol_sde */

  /* Device tracking of the first displacement stage (the following ones
     only concern the few particles crossing a periodicity or rank
     boundary, and remain on host) */

  const bool track_on_device
    = (resol_sde && _track_dispatch_is_available(events));

  /* Device propagation of the cell-wise scheme (first displacement stage) */

  const bool cw_on_device
    = (resol_sde && _cw_dispatch_is_available(events));

  if (particles_on_device && !track_on_device && !cw_on_device) {
    CS_PROFILE_RANGE("lagr_particles_d2h");
    p_set.prefetch_d2h(p_set.n_particles);
  }

  _append_new_particles(p_set, particle_range, &n_new_particles);

  /* limit number of ranks and periodicity crossed to avoid infinite loop */
  int  max_perio_or_rank_crossed =
    cs_glob_lagr_time_scheme->max_perio_or_rank_crossed;
  if (!resol_sde)
    max_perio_or_rank_crossed = cs::max(cs_glob_n_ranks,
                                        max_perio_or_rank_crossed);
  /* With device propagation, the particle set is also synchronized
     (including exchanges between ranks) and reordered on the device, so
     that particle data remains there (and following displacement steps
     also run on device) */

  const bool device_sync
    = (   (track_on_device || cw_on_device)
       && particle_range[1] == p_set.n_particles
       && cs_glob_lagr_model->verbosity < 2);

  /* Particle data brought back to host during the displacement loop */
  bool data_on_host = false;

  /* Boundary face zone ids for exits treated in device loops */
  const bool device_loops = (track_on_device || cw_on_device);
  if (device_loops) {
    const cs_lnum_t n_b_faces = mesh->n_b_faces;
    CS_MALLOC_HD(_b_face_zone_hd, n_b_faces, int, cs_alloc_mode);
    for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++)
      _b_face_zone_hd[f_id] = b_face_zone_id[f_id];
    cs_lagr_prefetch_h2d(_b_face_zone_hd, n_b_faces * sizeof(int));
  }

  /* Start of particles to propagate on device (after a device
     synchronization, the transferred particles at the end of the set) */
  cs_lnum_t dev_s_id = particle_range[0];

  /* Main loop on particles: global propagation */
  while (continue_displacement) {

    bool host_propagation = true;

    /* Exit zones of the particles of this displacement step */
    {
      _exit_zone_size = particle_range[1];
      CS_MALLOC_HD(_exit_zone, cs::max(_exit_zone_size, 1), cs_lnum_t,
                   cs_alloc_mode);
      cs_lnum_t *exit_zone = _exit_zone;
      cs_dispatch_context ctx;
      ctx.set_use_gpu(device_loops);
      ctx.parallel_for(_exit_zone_size, [=] CS_F_HOST_DEVICE (cs_lnum_t i) {
        exit_zone[i] = -1;
      });
      ctx.wait();
    }

    const bool device_step
      = (   displacement_step_id == 0
         || (   device_sync
             && displacement_step_id < max_perio_or_rank_crossed - 1));

    if ((track_on_device || cw_on_device) && device_step) {
      const cs_lnum_t dev_range[2] = {dev_s_id, particle_range[1]};
      cs_gnum_t n_host = 0;
      if (track_on_device)
        n_host = _track_dispatch(p_set, dev_range, visc_length);
      else
        n_host = _cw_dispatch(p_set, dev_range, displacement_step_id,
                              visc_length, car_ctx_prev, sde_ctx);
      host_propagation = (n_host > 0);
      if (! device_sync || host_propagation) {
        CS_PROFILE_RANGE("lagr_particles_d2h");
        p_set.prefetch_d2h(p_set.n_particles);
        data_on_host = true;
      }
    }
    else if (device_sync) {
      CS_PROFILE_RANGE("lagr_particles_d2h");
      p_set.prefetch_d2h(p_set.n_particles);
      data_on_host = true;
    }

    /* Local propagation */
    for (cs_lnum_t p_id = particle_range[0];
         host_propagation && p_id < particle_range[1];
         p_id++)
    {
      cs_lagr_tracking_info_t *p_info = _tracking_info(p_set, p_id);
      cs_lagr_tracking_state_t cur_part_state = p_info->state;

      /* assert if there is still particles to track and if so propage them*/
      if (cur_part_state == CS_LAGR_PART_TO_SYNC) {

        cs_lnum_t c_id_preloc = p_set.cell_id(p_id);

        /* Main particle displacement stage */
        cur_part_state = _local_propagation(p_set,
                                            events,
                                            p_id,
                                            displacement_step_id,
                                            failsafe_mode,
                                            b_face_zone_id,
                                            visc_length,
                                            resol_sde,
                                            car_ctx_prev,
                                            car_ctx_cur,
                                            sde_ctx,
                                            taup,
                                            tlag,
                                            piil,
                                            force_p,
                                            bx,
                                            vagaus,
                                            &n_new_particles);

        /* The particle set may have been resized (new particles) */
        p_info = _tracking_info(p_set, p_id);

        if(displacement_step_id >= max_perio_or_rank_crossed -1
            && cur_part_state == CS_LAGR_PART_TO_SYNC_NEXT) {
          cs_real_t  *particle_coord
            = p_set.coords(p_id);

          p_set.cell_id(p_id) = c_id_preloc;
          cs_real_t *cell_cen = fvq->cell_cen[c_id_preloc];

          _manage_error(failsafe_mode,
                       p_set,
                       p_id,
                       CS_LAGR_TRACKING_ERR_MAX_LOOPS);

          cur_part_state = CS_LAGR_PART_TREATED;

          p_set.tr_reposition(p_id) += 1;

          for (int k = 0; k < 3; k++) {
            p_info->start_coords[k] = cell_cen[k];
            particle_coord[k] = cell_cen[k];
          }

          /* The last face is no longer meaningful after forcing the
           * particle back into the previous local cell.*/
          p_info->last_face_id = -1;


          /* The remaining trajectory is abandoned only for the current
           * displacement stage.*/
          p_set.remaining_integ_time(p_id) = -1.;
        }
        p_info->state = cur_part_state;

      }
    } /* End of loop on particles */

    _append_new_particles(p_set, particle_range, &n_new_particles);

    /* Flow rates of the particles which exited the domain */

    if (_exit_zone_size > 0)
      cs_lagr_prefetch_d2h(_exit_zone, _exit_zone_size * sizeof(cs_lnum_t));
    _exit_flow_rate_update(p_set, particle_range);
    CS_FREE(_exit_zone);
    _exit_zone_size = 0;

    /* Update of the particle set structure. Delete exited particles,
     update for particles which change domain. */

    if (device_sync && particle_range[1] == p_set.n_particles) {
      if (data_on_host) {
        CS_PROFILE_RANGE("lagr_particles_h2d");
        p_set.prefetch_h2d(p_set.n_particles);
        data_on_host = false;
      }
      continue_displacement = _sync_particle_set_dispatch(p_set,
                                                          particle_range,
                                                          &dev_s_id);
    }
    else {
      continue_displacement = _sync_particle_set(p_set, particle_range);
      dev_s_id = particle_range[0];
    }

    if (cs_glob_lagr_model->verbosity >= 2) {
      bft_printf("\n Particle set after sync\n");
      cs_lagr_particle_set_dump(&p_set);
    }

    /*  assert(j == -1);  After a loop on particles, next_id of the last
        particle must not be defined */

    displacement_step_id++;
  } /* End of while (global displacement) */

  CS_FREE(_b_face_zone_hd);


  /* Log of numer of tracking reposition */
  if (cs_glob_lagr_model->verbosity > 0) {
    cs_lnum_t n_rep = 0;
    for (cs_lnum_t p_id = 0; p_id < p_set.n_particles; p_id++) {
      n_rep += p_set.tr_reposition(p_id);
    }

    cs_parall_sum(1, CS_INT_TYPE, &n_rep);

    bft_printf("ln number of tracking reposition of particles %d\n", n_rep);
  }

  if (   cell_wise_integ == 0
      && cs_glob_lagr_time_scheme->t_order == 2
      && resol_sde) {

    if (cs_glob_lagr_time_scheme->iilagr == CS_LAGR_TWOWAY_COUPLING) {
      CS_MALLOC(list_taup, p_set.n_particles, cs_real_t);
      CS_MALLOC(list_force_p, p_set.n_particles, cs_real_3_t);
      CS_MALLOC(list_tempct, p_set.n_particles, cs_real_2_t);
    }

    cs_real_t dtp = cs_glob_lagr_time_step->dtp;
    nor = 2;

    for (cs_lnum_t p_id = 0; p_id < p_set.n_particles; p_id++) {
      bool has_rebound_occured =
        (p_set.attr_lnum(p_id, CS_LAGR_REBOUND_ID) == 0 );

      for (int phase_id = 0; phase_id < n_phases; phase_id ++) {
      /*   Retrieve bx values associated with particles from previous pass */
        cs_real_t *jbx1 =
          p_set.attr_real_ptr(p_id, CS_LAGR_TURB_STATE_1);

        for (cs_lnum_t i = 0; i < 3; i++)
          bx(phase_id, i, 0) = jbx1[3 * phase_id + i];

        cs_lagr_car(car_ctx_cur, /* fields at current time step */
                    phase_id,
                    p_set,
                    p_id,
                    nor,
                    dtp,
                    &taup[phase_id],
                    tlag.sub_array(phase_id),
                    piil.sub_array(phase_id),
                    (cs_real_3_t *)bx.sub_array(phase_id),
                    tempct,
                    beta);
      }

      /* compute random Gaussian variables */
      _lagr_compute_rv_gaussian(p_set, p_id, nor,
                                n_phases + 2, /* size of vagaus */
                                /* compute vagaus? */
                                (cs_glob_lagr_model->idistu == 1),
                                vagaus,
                                /* compute vagaus? */
                                (cs_glob_lagr_brownian->lamvbr == 1),
                                br_gaus);

      cs_lagr_get_force_p(car_ctx_cur, dtp, p_set, p_id,
                          taup, tlag, piil, bx, tsfext, force_p);

      cs_random_stream_t rs_buf;
      cs_random_stream_t *rs = _sde_random_stream(&rs_buf, p_id, 1 << 16);
      if (!has_rebound_occured)
        _integ_particle_quantities(sde_ctx,
                                   p_set,
                                   p_id,
                                   rs,
                                   nor, // 2
                                   dtp,
                                   taup,
                                   tlag,
                                   piil,
                                   force_p,
                                   bx,
                                   tempct,
                                   &tsfext,
                                   visc_length,
                                   beta,
                                   vagaus,
                                   br_gaus,
                                   &cpgd1,
                                   &cpgd2,
                                   &cpght,
                                   &n_new_particles,
                                   true);

      /* save field particle quantities if still needed for coupling */
      if (   cs_glob_lagr_time_scheme->iilagr == CS_LAGR_TWOWAY_COUPLING) {
        list_taup[p_id] = taup[0];
        for (int i = 0; i < 3; i++)
          list_force_p[p_id][i] = force_p[i];
        list_tempct[p_id][0] = tempct[0];
        list_tempct[p_id][1] = tempct[1];
      }

      /* Increment stat in the previous cell */
      if(    cs_glob_time_step->nt_cur >= cs_glob_lagr_stat_options->idstnt)
        cs_lagr_stat_update_all_incr(p_set, p_id, 1);
    }

    if (cs_glob_lagr_time_scheme->iilagr == CS_LAGR_TWOWAY_COUPLING) {

      cs_lagr_coupling_initialize();

      for (cs_lnum_t p_id = 0; p_id < p_set.n_particles; p_id++) {
        bool has_rebound_occured =
          (p_set.attr_lnum(p_id, CS_LAGR_REBOUND_ID) == 0);

        cs_lagr_coupling_increment_part_contrib(p_set,
                                                p_id,
                                                dtp,
                                                has_rebound_occured,
                                                list_taup[p_id],
                                                list_force_p[p_id],
                                                list_tempct[p_id]);
      }
    }
  }
  CS_FREE(list_taup);
  CS_FREE(list_force_p);
  CS_FREE(list_tempct);

  _append_new_particles(p_set, particle_range, &n_new_particles);

  /* Deposition sub-model additional loop */

  if (lagr_model->deposition > 0) {

    for (cs_lnum_t p_id = particle_range[0]; p_id < particle_range[1]; p_id++) {

      cs_lnum_t *neighbor_face_id
        = p_set.attr_lnum_ptr(p_id, CS_LAGR_NEIGHBOR_FACE_ID);
      cs_real_t *particle_yplus
        = p_set.attr_real_ptr(p_id, CS_LAGR_YPLUS);

      cs_lagr_test_wall_cell(p_set, p_id, visc_length,
                             particle_yplus, neighbor_face_id);

      /* Modification of MARKO pointer */
      if (*particle_yplus > 100.0)
        p_set.attr_lnum(p_id, CS_LAGR_MARKO_VALUE) = CS_LAGR_COHERENCE_STRUCT_BULK;

      else {

        if (  *particle_yplus
            < p_set.attr_real(p_id, CS_LAGR_INTERF)) {

          if (p_set.attr_lnum(p_id, CS_LAGR_MARKO_VALUE) < 0)
            p_set.attr_lnum(p_id, CS_LAGR_MARKO_VALUE) = CS_LAGR_COHERENCE_STRUCT_DEGEN_INNER_ZONE_DIFF;
          else
            p_set.attr_lnum(p_id, CS_LAGR_MARKO_VALUE) = CS_LAGR_COHERENCE_STRUCT_INNER_ZONE_DIFF;

        }
        else {

          if (p_set.attr_lnum(p_id, CS_LAGR_MARKO_VALUE) < 0)
            p_set.attr_lnum(p_id, CS_LAGR_MARKO_VALUE) = CS_LAGR_COHERENCE_STRUCT_DEGEN_SWEEP;

          else if (p_set.attr_lnum(p_id, CS_LAGR_MARKO_VALUE)
              == CS_LAGR_COHERENCE_STRUCT_INNER_ZONE_DIFF
              ||
              p_set.attr_lnum(p_id, CS_LAGR_MARKO_VALUE)
              == CS_LAGR_COHERENCE_STRUCT_DEGEN_INNER_ZONE_DIFF)
            p_set.attr_lnum(p_id, CS_LAGR_MARKO_VALUE) = CS_LAGR_COHERENCE_STRUCT_DEGEN_EJECTION;
        }
      }
    }
  }

  /* If the whole set of particles is tracked rearrange particles */
  if (particle_range[1] - particle_range[0] == p_set.n_particles) {
    if (device_sync)
      _finalize_displacement_dispatch(p_set);
    else
      _finalize_displacement(p_set);
  }

  if (   cs_glob_porous_model == 3
      && lagr_model->deposition == 1)
  cs_lagr_porosity();

  /* Finalization of boundary stats  */
  {
    cs_lagr_zone_data_t *bdy_cond = cs_lagr_get_boundary_conditions();
    int n_stats = cs_glob_lagr_model->n_stat_classes + 1;
    int flow_rate_size = bdy_cond->n_zones*n_stats;
    cs_parall_sum(flow_rate_size,
                  CS_REAL_TYPE,
                  bdy_cond->particle_mass_balance);
    if (bdy_cond->particle_heat_flow != nullptr)
      cs_parall_sum(flow_rate_size, CS_REAL_TYPE, bdy_cond->particle_heat_flow);
  }

  cs_timer_stats_switch(t_top_id);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Finalize Lagrangian module.
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_tracking_finalize(void)
{
  if (cs_glob_lagr_particle_set == nullptr)
    return;

  /* Free work buffers of the device loops */

  _work_bufs_free();

  /* Destroy event structures */

  cs_lagr_event_finalize();

  /* Destroy particle set */

  cs_lagr_particle_finalize();

  /* Destroy builder */
  _particle_track_builder = _destroy_track_builder(_particle_track_builder);

  /* Destroy internal condition structure*/

  cs_lagr_finalize_internal_cond();

  /* Destroy the structure dedicated to dlvo modeling */

  if (cs_glob_lagr_model->dlvo)
    cs_lagr_dlvo_finalize();

  /* Destroy the structure dedicated to clogging modeling */

  if (cs_glob_lagr_model->clogging)
    cs_lagr_clogging_finalize();

  /* Destroy the structure dedicated to roughness surface modeling */

  if (cs_glob_lagr_model->roughness)
    cs_lagr_roughness_finalize();

  /* Delete MPI_Datatypes */

#if defined(HAVE_MPI)
  if (cs_glob_n_ranks > 1)  _delete_particle_datatypes();
#endif
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Return whether particle loops run on device at the current time
 *        step (see cs_lagr_time_scheme_t::particles_on_device,
 *        device_min_particles and device_max_near_wall_fraction).
 *
 * \return  true if particle loops run on device
 */
/*----------------------------------------------------------------------------*/

bool
cs_lagr_tracking_loops_on_device(void)
{
  return _loops_on_device;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Determine the number of the closest wall face from the particle
 *        as well as the corresponding wall normal distance (y_p^+)
 *
 * Used for the deposition model.
 *
 * \param[in]   p_set        particle set
 * \param[in]   p_id         particle id
 * \param[in]   visc_length  viscous layer thickness
 * \param[out]  yplus        associated yplus value
 * \param[out]  face_id      associated neighbor wall face, or -1
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_test_wall_cell(cs_lagr_particle_set_t         &p_set,
                       cs_lnum_t                       p_id,
                       const cs_real_t                 visc_length[],
                       cs_real_t                      *yplus,
                       cs_lnum_t                      *face_id)
{
  cs_lnum_t cell_id
    = p_set.cell_id(p_id);

  *yplus = 10000;
  *face_id = -1;

  cs_lnum_t  *cell_b_face_idx = cs_glob_mesh_adjacencies->cell_b_faces_idx;
  cs_lnum_t  *cell_b_faces = cs_glob_mesh_adjacencies->cell_b_faces;
  const cs_nreal_3_t *restrict b_face_u_normal
    = cs_glob_mesh_quantities->b_face_u_normal;
  const cs_real_3_t *restrict b_face_cog = cs_glob_mesh_quantities->b_face_cog;

  const cs_real_t  *particle_coord
    = p_set.coords(p_id);

  cs_lnum_t  start = cell_b_face_idx[cell_id];
  cs_lnum_t  end =  cell_b_face_idx[cell_id + 1];

  for (cs_lnum_t i = start; i < end; i++) {
    cs_lnum_t f_id = cell_b_faces[i];

    assert(cs_glob_lagr_boundary_conditions != nullptr);

    const char b_type = cs_glob_lagr_boundary_conditions->elt_type[f_id];

    if (   (b_type == CS_LAGR_DEPO1)
        || (b_type == CS_LAGR_DEPO2)
        || (b_type == CS_LAGR_DEPO_DLVO)) {

      /* normal vector coordinates */
      const cs_nreal_t *normal = b_face_u_normal[f_id];

      /* [(x_f - x_p) . n ] / L */
      cs_real_t dist_norm = cs::abs(
          cs_math_3_distance_dot_product(b_face_cog[f_id],
                                         particle_coord,
                                         normal)) / visc_length[f_id];
      if (dist_norm  < *yplus) {
        *yplus = dist_norm;
        *face_id = f_id;
      }
    }

  }

}

/*----------------------------------------------------------------------------*/
