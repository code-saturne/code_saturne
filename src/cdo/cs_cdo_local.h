#ifndef CS_CDO_LOCAL_H
#define CS_CDO_LOCAL_H

/*============================================================================
 * Functions to handle low-level functions related to CDO local quantities:
 * - local matrices (stored in dense format),
 * - local quantities related to a cell.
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

#include "cdo/cs_cdo_connect.h"
#include "cdo/cs_cdo_quantities.h"
#include "cdo/cs_flag.h"
#include "cdo/cs_param_cdo.h"
#include "cdo/cs_sdm.h"

/*============================================================================
 * Macro definitions
 *============================================================================*/

/*============================================================================
 * Type definitions
 *============================================================================*/

/*! \struct cs_cell_builder_t
 *  \brief Set of local and temporary buffers
 *
 *  This set of data is useful for building the algebraic system with a
 *  cellwise process. This structure belongs to one thread and so enable to
 *  build the local systems in a multi-threaded environment.
 */

struct cs_cell_builder_t {

  /*!
   * @name Evaluation times
   * @{
   *
   * \var t_pty_eval
   * Time at which one evaluates the properties
   *
   * \var t_bc_eval
   * Time at which one evaluates the boundary conditions
   *
   * \var t_st_eval
   * Time at which one evaluates the source terms
   *
   * @}
   */

  cs_real_t     t_pty_eval;
  cs_real_t     t_bc_eval;
  cs_real_t     t_st_eval;

  cs_flag_t     cell_flag;    /*!< Metadata related to the current cell */

  /*!
   * @name Scaling coefficients
   * @{
   *
   * \var gpty_val
   * Store the cellwise coefficient value scaling the grad-div term since the
   * associated Hodge operator is linked to the unity property
   *
   * \var tpty_val
   * Store the cellwise coefficient value scaling the unsteady term since the
   * associated Hodge operator is linked to the unity property
   *
   * \var rpty_vals
   * Set of coefficient values for each reaction term. The maximum number of
   * reaction terms associated to an equation is limited to
   * CS_CDO_N_MAX_REACTIONS
   *
   * \var rpty_val
   * Sum of all coefficient values associated to a reaction term
   *
   * @}
   */

  double        gpty_val;
  double        tpty_val;
  double        rpty_vals[CS_CDO_N_MAX_REACTIONS];
  double        rpty_val;

  double       *adv_fluxes; /*!< Values of the advection flux */

  /*!
   * @name Temporary buffers
   * @{
   *
   * \var loc
   * Small dense matrix storing one term like the diffusion term or the
   * advection term. This local matrix is a square matrix of size n_cell_dofs.
   * This buffer is erased and updated several times during the system build.
   *
   * \var aux
   * Additional small dense square matrix of size n_cell_dofs.
   * This buffer is erased and updated several times during the system build.
   */

  int          *ids;     /*!< local ids */
  double       *values;  /*!< local values */
  cs_real_3_t  *vectors; /*!< local 3-dimensional vectors */

  cs_sdm_t     *loc;
  cs_sdm_t     *aux;

  /*!
   * @}
   */

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Check if at least one entity of the cell belongs to the boundary
   *
   * \return true or false
   */
  /*--------------------------------------------------------------------------*/

  inline bool
  has_boundary_elements() const
  {
    if ((this->cell_flag &
         (CS_FLAG_BOUNDARY_CELL_BY_FACE | CS_FLAG_BOUNDARY_CELL_BY_VERTEX |
          CS_FLAG_BOUNDARY_CELL_BY_EDGE)) > 0)
      return true;
    else
      return false;
  };

};

/*!
 * \struct cs_cell_sys_t
 * \brief Set of arrays and local (small) dense matrices related to a mesh cell
 *  This is a key structure for building the local algebraic system.
 *  This structure belongs to one thread and only.
 */

struct cs_cell_sys_t {

  cs_lnum_t   c_id;     /*!< cell id  */

  int         n_dofs;   /*!< Number of Degrees of Freedom (DoFs) in this cell */
  cs_lnum_t  *dof_ids;  /*!< DoF ids */
  cs_flag_t  *dof_flag; /*!< size = number of DoFs */

  cs_sdm_t   *mat;      /*!< cellwise view of the system matrix */
  double     *rhs;      /*!< cellwise view of the right-hand side */
  double     *source;   /*!< cellwise view of the source term array */
  double     *val_n;    /*!< values of the unkown at previous time t_n */
  double     *val_nm1;  /*!< values of the unkown at previous time t_{n-1} */

  /*!
   * @name Boundary conditions for the local system
   * @{
   */

  short int   n_bc_faces;  /*!< Number of border faces associated to a cell */
  short int  *_f_ids;      /*!< List of face ids in the cell numbering */
  cs_lnum_t  *bf_ids;      /*!< List of face ids in the border face numbering */
  cs_flag_t  *bf_flag;     /*!< Boundary face flag; size n_bc_faces */

  bool        has_dirichlet; /*!< Dirichlet BCs ?*/
  double     *dir_values;    /*!< Values of the Dirichlet BCs (size = n_dofs) */

  bool        has_nhmg_neumann; /*!< Non-homogeneous Neumann BCs ? */
  double     *neu_values;       /*!< Neumann BCs values; size = n_dofs */

  bool        has_robin;      /*!< Robin BCs ? */
  double     *rob_values;     /*!< Robin BCs values; size = 3*n_dofs */

  bool        has_sliding;    /*!< Sliding BCs ? */

  bool        has_internal_enforcement; /*<! At least one DoF enforced */
  bool       *dof_is_forced;  /*!< Is enforced (array of size n_dofs) */

  /*!
   * @}
   */

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief  Reset all members related to BC and some other ones in a
   *         \ref cs_cell_sys_t structure
   *
   * \param[in]      n_fbyc     number of faces in a cell
   */
  /*--------------------------------------------------------------------------*/

  void
  reset(int n_fbyc);

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief   Dump a local system for debugging purpose
   *
   * \param[in]       msg     associated message to print
   */
  /*--------------------------------------------------------------------------*/

  void
  dump(const char msg[]) const;

};

/*! \struct cs_cell_mesh_t
 *  \brief Set of local quantities and connectivities related to a mesh cell
 *
 *  This is a key structure for all cellwise processes. This structure belongs
 *  to one thread and only.
 *  This structure used allows one to get a better memory locality.
 *  It maps the existing global mesh and other related structures into a more
 *  compact one dedicated to a cell. Arrays are allocated to the max number of
 *  related entities (e.g. n_max_vbyc or to n_max_ebyc).
 *  The cell-wise numbering is based on the c2v, c2e and c2f connectivity.
 */

struct cs_cell_mesh_t {

  cs_eflag_t     flag;    /*!< indicate which quantities have to be computed */
  fvm_element_t  type;    /*!< type of element related to this cell */

  /* Sizes used to allocate buffers */

  short int      n_max_vbyc;
  short int      n_max_ebyc;
  short int      n_max_fbyc;

  /* Cell information */

  cs_lnum_t      c_id;    /*!< id of related cell */
  cs_real_3_t    xc;      /*!< coordinates of the cell center */
  double         vol_c;   /*!< volume of the current cell */
  double         diam_c;  /*!< diameter of the current cell */

  /* Vertex information */

  short int    n_vc;  /*!< number of vertices in a cell */
  cs_lnum_t   *v_ids; /*!< vertex ids on this rank */
  double      *xv;    /*!< local vertex coordinates (copy) */
  double      *wvc;   /*!< weight |dualvol(v) cap vol_c|/|vol_c|, size: n_vc */

  /* Edge information */

  short int    n_ec;   /*!< number of edges in a cell */
  cs_lnum_t   *e_ids;  /*!< edge ids on this rank */
  cs_quant_t  *edge;   /*!< edge quantities (xe, length and unit vector) */
  cs_nvec3_t  *dface;  /*!< dual face quantities (area and unit normal) */
  cs_real_t   *pvol_e; /*!< volume associated to an edge in the cell */

  /* Face information */

  short int    n_fc;        /*!< number of faces in a cell */
  cs_lnum_t    bface_shift; /*!< shift to get the boundary face numbering */
  cs_lnum_t   *f_ids;       /*!< face ids on this rank */
  short int   *f_sgn;       /*!< incidence number between f and c */
  double      *f_diam;      /*!< diameters of local faces */

  double      *hfc;         /*!< height of the pyramid of basis f and apex c */
  cs_quant_t  *face;        /*!< face quantities (xf, area and unit normal) */
  cs_nvec3_t  *dedge;       /*!< dual edge quantities (length + unit vector) */
  cs_real_t   *pvol_f;      /*!< volume associated to a face in the cell */

  /* Local e2v connectivity: size 2*n_ec (allocated to 2*n_max_ebyc) */

  short int   *e2v_ids;  /*!< cell-wise edge->vertices connectivity */
  short int   *e2v_sgn;  /*!< cell-wise edge->vertices orientation (-1 or +1) */

  /* Local f2v connectivity: size = 2*n_max_ebyc */

  short int   *f2v_idx;  /*!< size n_fc + 1 */
  short int   *f2v_ids;  /*!< size 2*n_max_ebyc */

  /* Local f2e connectivity: size = 2*n_max_ebyc */
  short int   *f2e_idx;  /*!< cellwise face->edges connectivity (size n_fc+1) */
  short int   *f2e_ids;  /*!< cellwise face->edges ids (size 2*n_max_ebyc) */
  short int   *f2e_sgn;  /*!< cellwise face->edges orientation (-1 or +1) */
  double      *tef;      /*!< area of the triangle of base |e| and apex xf */

  /* Local e2f connectivity: size 2*n_ec (allocated to 2*n_max_ebyc) */

  short int   *e2f_ids;  /*!< cell-wise edge -> faces connectivity */
  cs_nvec3_t  *sefc;     /*!< portion of dual faces (2 triangles by edge) */

  /*----------------------------------------------------------------------------*/
  /*!
   * \brief   Retrieve the vertex id in the cellwise numbering associated to the
   *          given vertex id in the mesh numbering
   *
   * \param[in]       v_id    vertex id in the mesh numbering
   *
   * \return the vertex id in the cell numbering or -1 if not found
   */
  /*----------------------------------------------------------------------------*/

  inline short int
  get_vertex(const cs_lnum_t v_id) const
  {
    for (short int v = 0; v < this->n_vc; v++)
      if (this->v_ids[v] == v_id)
        return v;
    return -1;
  };

  /*----------------------------------------------------------------------------*/
  /*!
   * \brief   Retrieve the edge id in the cellwise numbering associated to the
   *          given edge id in the mesh numbering
   *
   * \param[in]       e_id    vertex id in the mesh numbering
   *
   * \return the edge id in the cell numbering or -1 if not found
   */
  /*----------------------------------------------------------------------------*/

  inline short int
  get_edge(const cs_lnum_t e_id) const
  {
    for (short int e = 0; e < this->n_ec; e++)
      if (this->e_ids[e] == e_id)
        return e;
    return -1;
  };

  /*----------------------------------------------------------------------------*/
  /*!
   * \brief   Retrieve the face id in the cellwise numbering associated to the
   *          given face id in the mesh numbering
   *
   * \param[in]       f_id    face id in the mesh numbering
   *
   * \return the face id in the cell numbering or -1 if not found
   */
  /*----------------------------------------------------------------------------*/

  inline short int
  get_face(const cs_lnum_t f_id) const
  {
    for (short int f = 0; f < this->n_fc; f++)
      if (this->f_ids[f] == f_id)
        return f;
    return -1;
  };

  /*----------------------------------------------------------------------------*/
  /*!
   * \brief   Retrieve the list of vertices attached to a face
   *
   * \param[in]       f       face id in the cell numbering
   * \param[in, out]  n_vf    pointer of pointer to a cellwise view of the mesh
   * \param[in, out]  vids   list of vertex ids in the cell numbering
   */
  /*----------------------------------------------------------------------------*/

  void
  get_f2v(short int f, short int *n_vf, short int *vids) const;

  /*----------------------------------------------------------------------------*/
  /*!
   * \brief  Is the face a boundary one ?
   *
   * \param[in]  f      id of the face in the cellwise numbering
   *
   * \return true if this is a boundary face otherwise false
   */
  /*----------------------------------------------------------------------------*/

  inline bool
  is_boundary_face(const short int f) const
  {
    if (this->f_ids[f] - this->bface_shift > -1)
      return true;
    else
      return false;
  };

  /*----------------------------------------------------------------------------*/
  /*!
   * \brief  Initialize to invalid values a cs_cell_mesh_t structure
   *
   */
  /*----------------------------------------------------------------------------*/

  void
  reset();

  /*----------------------------------------------------------------------------*/
  /*!
   * \brief  Dump a cs_cell_mesh_t structure
   *
   */
  /*----------------------------------------------------------------------------*/

  void
  dump() const;

};

/*! \struct cs_face_mesh_t
    \brief Set of local quantities and connectivities related to a mesh face
    Structure used to get a better memory locality. Map existing structure
    into a more compact one dedicated to a face.
    Arrays are allocated to n_max_vbyf (= n_max_ebyf).
    Face-wise numbering is based on the f2e connectivity.
*/

struct cs_face_mesh_t {
  short int n_max_vbyf; /*!< = n_max_ebyf */

  cs_lnum_t   c_id; /*!< id of related cell */
  cs_real_3_t xc;   /*!< pointer to the coordinates of the cell center */

  /* Face information */

  cs_lnum_t  f_id;  /*!< local mesh face id */
  short int  f_sgn; /*!< incidence number between f and c */
  cs_quant_t face;  /*!< face quantities (xf, area and unit normal) */
  cs_nvec3_t dedge; /*!< its dual edge quantities (length and unit vector) */
  double     pvol;  /*!< volume of the pyramid of base f and apex x_c */
  double     hfc;   /*!< height of the pyramid of base f and apex x_c */

  /* Vertex information */

  short int  n_vf;  /*!< local number of vertices on this face */
  cs_lnum_t *v_ids; /*!< vertex ids (in the mesh or cellwise numbering) */
  double    *xv;    /*!< local vertex coordinates (copy) */
  double    *wvf;   /*!< weight related to each vertex */

  /* Edge information */

  short int   n_ef;  /*!< local number of edges in on this face (= n_vf) */
  cs_lnum_t  *e_ids; /*!< edge ids (in the mesh or cellwise numbering) */
  cs_quant_t *edge;  /*!< edge quantities (xe, length and unit vector) */
  double     *tef;   /*!< area of the triangle of base e and apex xf */

  /* Local e2v connectivity: size 2*n_ec (allocated to 2*n_max_ebyf) */

  short int *e2v_ids; /*!< face-wise edge -> vertices connectivity */

};

/*
  A cs_face_mesh_light_t structure is close to a cs_face_mesh_t structure
  There are less members to be buildt quicker.
  Such structure is always associated to a cs_cell_mesh_t structure
*/

struct cs_face_mesh_light_t {
  short int n_max_vbyf; /* Max number of vertices belonging to a face
                           (= n_max_ebyf) */

  cs_lnum_t c_id; /* id of related cell in the mesh numbering */
  short int f;    /* id of the face in the cell mesh numbering */

  /* Vertex information */

  short int  n_vf;  /* local number of vertices on this face */
  short int *v_ids; /* vertex ids in the cellwise numbering */
  double    *wvf;   /* weights related to each vertex */

  /* Edge information */

  short int  n_ef;  /* local number of edges on this face (= n_vf) */
  short int *e_ids; /* edge ids in the cellwise numbering */
  double    *tef;   /* area of the triangle of base e and apex xf */

};

/*============================================================================
 * Global variables
 *============================================================================*/

/* Pointer of pointers to global structures */

extern cs_cell_mesh_t       **cs_cdo_local_cell_meshes;
extern cs_face_mesh_t       **cs_cdo_local_face_meshes;
extern cs_face_mesh_light_t **cs_cdo_local_face_meshes_light;

/*============================================================================
 * Static inline function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get the next three vertices in a row from a face to edge connectivity
 *        and a edge to vertex connectivity
 *
 * \param[in]      f2e_ids  face-edge connectivity
 * \param[in]      e2v_ids  edge-vertex connectivity
 * \param[in, out] v0       id of the first vertex
 * \param[in, out] v1       id of the second vertex
 * \param[in, out] v2       id of the third vertex
 */
/*----------------------------------------------------------------------------*/

static inline void
cs_cell_mesh_get_next_3_vertices(const short int *f2e_ids,
                                 const short int *e2v_ids,
                                 short int       *v0,
                                 short int       *v1,
                                 short int       *v2)
{
  const short int e0  = f2e_ids[0];
  const short int e1  = f2e_ids[1];
  const short int tmp = e2v_ids[2 * e1];

  *v0 = e2v_ids[2 * e0];
  *v1 = e2v_ids[2 * e0 + 1];
  *v2 = ((tmp != *v0) && (tmp != *v1)) ? tmp : e2v_ids[2 * e1 + 1];
};

/*============================================================================
 * Public function prototypes
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*
 * Allocate global structures used for build system with a cellwise or facewise
 * process.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdo_local_initialize(const cs_cdo_connect_t *connect);

/*----------------------------------------------------------------------------*/
/*
 * Free global structures related to cs_cell_mesh_t and cs_face_mesh_t
 * structures.
 */
/*----------------------------------------------------------------------------*/

void
cs_cdo_local_finalize(void);

/*----------------------------------------------------------------------------*/
/*
 * Allocate a cs_cell_sys_t structure.
 */
/*----------------------------------------------------------------------------*/

cs_cell_sys_t *
cs_cell_sys_create(int  n_max_dofbyc,
                   int  n_max_fbyc,
                   int  n_blocks,
                   int *block_sizes);

/*----------------------------------------------------------------------------*/
/*
 * Free a cs_cell_sys_t structure.
 */
/*----------------------------------------------------------------------------*/

void
cs_cell_sys_free(cs_cell_sys_t **p_csys);

/*----------------------------------------------------------------------------*/
/*
 * Allocate cs_cell_builder_t structure.
 */
/*----------------------------------------------------------------------------*/

cs_cell_builder_t *
cs_cell_builder_create(void);

/*----------------------------------------------------------------------------*/
/*
 * Free a cs_cell_builder_t structure.
 */
/*----------------------------------------------------------------------------*/

void
cs_cell_builder_free(cs_cell_builder_t **p_cb);

/*----------------------------------------------------------------------------*/
/*
 * Allocate and initialize a cs_cell_mesh_t structure.
 */
/*----------------------------------------------------------------------------*/

cs_cell_mesh_t *
cs_cell_mesh_create(const cs_cdo_connect_t *connect);

/*----------------------------------------------------------------------------*/
/*
 * Get a pointer to a cs_cell_mesh_t structure corresponding to mesh id.
 */
/*----------------------------------------------------------------------------*/

cs_cell_mesh_t *
cs_cdo_local_get_cell_mesh(int mesh_id);

/*----------------------------------------------------------------------------*/
/*
 * Free a cs_cell_mesh_t structure.
 */
/*----------------------------------------------------------------------------*/

void
cs_cell_mesh_free(cs_cell_mesh_t **p_cm);

/*----------------------------------------------------------------------------*/
/*
 * Define a cs_cell_mesh_t structure for a given cell id. According to the
 * requested level, some quantities may not be defined.
 */
/*----------------------------------------------------------------------------*/

void
cs_cell_mesh_build(cs_lnum_t                  c_id,
                   cs_eflag_t                 build_flag,
                   const cs_cdo_connect_t    *connect,
                   const cs_cdo_quantities_t *quant,
                   cs_cell_mesh_t            *cm);

/*----------------------------------------------------------------------------*/
/*
 * Allocate a cs_face_mesh_t structure.
 */
/*----------------------------------------------------------------------------*/

cs_face_mesh_t *
cs_face_mesh_create(short int n_max_vbyf);

/*----------------------------------------------------------------------------*/
/*
 * Get a pointer to a cs_face_mesh_t structure corresponding to mesh id.
 */
/*----------------------------------------------------------------------------*/

cs_face_mesh_t *
cs_cdo_local_get_face_mesh(int mesh_id);

/*----------------------------------------------------------------------------*/
/*
 * Free a cs_face_mesh_t structure.
 */
/*----------------------------------------------------------------------------*/

void
cs_face_mesh_free(cs_face_mesh_t **p_fm);

/*----------------------------------------------------------------------------*/
/*
 * Define a cs_face_mesh_t structure for a given face/cell id.
 */
/*----------------------------------------------------------------------------*/

void
cs_face_mesh_build(cs_lnum_t                  c_id,
                   cs_lnum_t                  f_id,
                   const cs_cdo_connect_t    *connect,
                   const cs_cdo_quantities_t *quant,
                   cs_face_mesh_t            *fm);

/*----------------------------------------------------------------------------*/
/*
 * Define a cs_face_mesh_t structure for a given cell from a cs_cell_mesh_t
 * structure. v_ids and e_ids are defined in the cell numbering given by cm.
 */
/*----------------------------------------------------------------------------*/

void
cs_face_mesh_build_from_cell_mesh(const cs_cell_mesh_t *cm,
                                  short int             f,
                                  cs_face_mesh_t       *fm);

/*----------------------------------------------------------------------------*/
/*
 * Allocate a cs_face_mesh_light_t structure.
 */
/*----------------------------------------------------------------------------*/

cs_face_mesh_light_t *
cs_face_mesh_light_create(short int n_max_vbyf,
                          short int n_max_vbyc);

/*----------------------------------------------------------------------------*/
/*
 * Get a pointer to a cs_face_mesh_light_t structure corresponding to mesh id.
 */
/*----------------------------------------------------------------------------*/

cs_face_mesh_light_t *
cs_cdo_local_get_face_mesh_light(int mesh_id);

/*----------------------------------------------------------------------------*/
/*
 * Free a cs_face_mesh_light_t structure.
 */
/*----------------------------------------------------------------------------*/

void
cs_face_mesh_light_free(cs_face_mesh_light_t **p_fm);

/*----------------------------------------------------------------------------*/
/*
 * Define a cs_face_mesh_light_t structure starting from a cs_cell_mesh_t
 * structure.
 */
/*----------------------------------------------------------------------------*/

void
cs_face_mesh_light_build(const cs_cell_mesh_t *cm,
                         short int             f,
                         cs_face_mesh_light_t *fm);

/*----------------------------------------------------------------------------*/

#endif /* CS_CDO_LOCAL_H */
