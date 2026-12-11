#ifndef CS_LAGR_PARTICLE_H
#define CS_LAGR_PARTICLE_H

/*============================================================================
 * Lagrangian module particle model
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

#include "assert.h"
#include "stddef.h"
#include "string.h"

/*=============================================================================
 * Macro definitions
 *============================================================================*/

/*=============================================================================
 * Macro definitions
 *============================================================================*/

/*!
 * Flags specifying general event attributes
 */

/*! particle will be deleted */
#define CS_LAGR_PART_TO_DELETE         (1 << 0)

/*! particle is fixed, no resuspension possible */
#define CS_LAGR_PART_FIXED             (1 << 1)

/*! particle is deposited */
#define CS_LAGR_PART_DEPOSITED         (1 << 2)

/*! particle is rolling */
#define CS_LAGR_PART_ROLLING           (1 << 3)

/*! particle motion is prescribed */
#define CS_LAGR_PART_IMPOSED_MOTION    (1 << 4)

/*! Flag sets (useful for cancelling nay flag of a set) */

/*! particle is in flow */
#define CS_LAGR_PART_DEPOSITION_FLAGS \
  (  CS_LAGR_PART_TO_DELETE | CS_LAGR_PART_FIXED | CS_LAGR_PART_DEPOSITED \
   | CS_LAGR_PART_ROLLING | CS_LAGR_PART_IMPOSED_MOTION)

/*============================================================================
 * Type definitions
 *============================================================================*/

/*! Prefedined particle attributes */
/* ------------------------------- */

typedef enum {

  CS_LAGR_P_FLAG,             /*!< local metadata flag */

  CS_LAGR_CELL_ID,             /*!< local cell id (0 to n-1) */
  CS_LAGR_RANK_ID,             /*!< local parallel rank id */

  CS_LAGR_REBOUND_ID,          /*!< number of time steps since rebound, or -1 */

  CS_LAGR_RANDOM_VALUE,        /*!< associated random value (for sampling) */

  CS_LAGR_STAT_WEIGHT,         /*!< statistical weight */
  CS_LAGR_RESIDENCE_TIME,      /*!< time since particle injection */
  CS_LAGR_MASS,
  CS_LAGR_DIAMETER,
  CS_LAGR_TAUP_AUX,
  CS_LAGR_COORDS,
  CS_LAGR_VELOCITY,
  CS_LAGR_VELOCITY_SEEN,
  CS_LAGR_VELOCITY_SEEN_VELOCITY_COV, /*!< tensor array with the covariance usk_i up_j */

  CS_LAGR_TR_TRUNCATE,         /*!< portion of trajectory truncated */
  CS_LAGR_TR_REPOSITION,       /*!< number of times the particle is repositioned
                                    at the cell center, or -1 when lost (to be
                                    discarded at the next displacement step) */

  /* Arrays for 2nd order scheme */

  CS_LAGR_TURB_STATE_1,        /* turbulence characteristics of first pass */
  CS_LAGR_BROWN_STATE_1,       /* Brownian characteristics of first pass */
  CS_LAGR_PRED_VELOCITY,       /* 1st step prediction for particle velocity */
  CS_LAGR_PRED_VELOCITY_SEEN,  /* 1st step prediction for relative velocity */
  CS_LAGR_V_GAUSS,             /* 1st step Gaussian variable */
  CS_LAGR_BR_GAUSS,            /* 1st step Brownian motion Gaussian variable */

  /* Non-spherical particles submodel additoinal parameters */

  CS_LAGR_SHAPE,               /*!< Shape of spheroids */
  CS_LAGR_ORIENTATION,         /*!< Orientation of spheroids */
  CS_LAGR_QUATERNION,          /*!< Quaternion for spheroids */
  CS_LAGR_RADII,               /*!< Radii a, b, c for ellispoids */
  CS_LAGR_ANGULAR_VEL,         /*!< Angular velocity */
  CS_LAGR_EULER,               /*!< Euler four parameters */
  CS_LAGR_SHAPE_PARAM,         /*!< Shape parameters computed from a b c */

  /* Deposition submodel additional parameters */

  CS_LAGR_YPLUS,
  CS_LAGR_INTERF,
  CS_LAGR_NEIGHBOR_FACE_ID,
  CS_LAGR_MARKO_VALUE,
  CS_LAGR_FOULING_INDEX,

  /* Resuspension model additional parameters */

  CS_LAGR_N_LARGE_ASPERITIES,
  CS_LAGR_N_SMALL_ASPERITIES,
  CS_LAGR_ADHESION_FORCE,
  CS_LAGR_ADHESION_TORQUE,
  CS_LAGR_DISPLACEMENT_NORM,

  /* Clogging model additional parameters */

  CS_LAGR_HEIGHT,
  CS_LAGR_CLUSTER_NB_PART,
  CS_LAGR_DEPO_TIME,
  CS_LAGR_CONSOL_HEIGHT,

  /* Thermal model additional parameters */

  CS_LAGR_TEMPERATURE,
  CS_LAGR_TEMPERATURE_SEEN,
  CS_LAGR_CP,

  /* Coal combustion additional parameters */

  CS_LAGR_WATER_MASS,
  CS_LAGR_COAL_MASS,
  CS_LAGR_COKE_MASS,

  CS_LAGR_SHRINKING_DIAMETER,
  CS_LAGR_INITIAL_DIAMETER,

  CS_LAGR_COAL_ID,
  CS_LAGR_COAL_DENSITY,

  /* Radiative model additional parameters */

  CS_LAGR_EMISSIVITY,

  /* Statistical class */

  CS_LAGR_STAT_CLASS,

  /* Agglomeration/fragmentation model parameters */
  CS_LAGR_AGGLO_CLASS_ID,
  CS_LAGR_AGGLO_FRACTAL_DIM,

  CS_LAGR_REMAINING_INTEG_TIME,
  /* User attributes */

  CS_LAGR_USER,

  /* End of attributes */

  CS_LAGR_N_ATTRIBUTES

} cs_lagr_attribute_t;

/*! Particle attribute structure mapping */
/* ------------------------------------- */

typedef struct cs_lagr_attribute_map_t {

  size_t          extents;                         /* size (in bytes) of particle
                                                      structure */
  size_t          lb;                              /* size (in bytes) of lower
                                                      bounds of particle data
                                                      (work area before) */

  int             n_time_vals;                     /* number of time values
                                                      handled */


  size_t          size[CS_LAGR_N_ATTRIBUTES];      /* size (in bytes) of
                                                      attributes in particle
                                                      structure for a given
                                                      time value */
  cs_datatype_t   datatype[CS_LAGR_N_ATTRIBUTES];  /* datatype of associated
                                                      attributes */
  int            (*count)[CS_LAGR_N_ATTRIBUTES];   /* number of values for each
                                                      attribute, per associated
                                                      time_id */
  ptrdiff_t      (*displ)[CS_LAGR_N_ATTRIBUTES];   /* displacement (in bytes) of
                                                      attributes in particle data,
                                                      per associated time_id*/

  ptrdiff_t      *source_term_displ;               /* displacement (in bytes) of
                                                      source term values
                                                      for second-order scheme,
                                                      or NULL */

  const size_t   *size_hd;                         /* copy of size in
                                                      device-accessible
                                                      memory */

  int             n_fields;                        /* number of fields in
                                                      particle data (tracking
                                                      info, attributes per
                                                      time id, source terms) */
  const ptrdiff_t *field_displ;                    /* displacement (in bytes)
                                                      of fields */
  const size_t   *field_size;                      /* size (in bytes) of
                                                      fields */

#if defined(__cplusplus)

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Default constructor
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST_DEVICE
  cs_lagr_attribute_map_t();

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Constructor based on a list of attribute keys
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  cs_lagr_attribute_map_t
  (
    cs_lnum_t attr_keys[CS_LAGR_N_ATTRIBUTES][3] /*!<[in] keys to sort attributes */
  );

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Copy constructor using a shallow copy (no allocation)
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST_DEVICE
  cs_lagr_attribute_map_t
  (
    const cs_lagr_attribute_map_t& other
  );

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Move constructor
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST_DEVICE
  cs_lagr_attribute_map_t
  (
    cs_lagr_attribute_map_t&& other /*!<[in] Original reference to move */
  );

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Default destructor
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST_DEVICE
  ~cs_lagr_attribute_map_t();

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Assignment operator
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST_DEVICE
  cs_lagr_attribute_map_t& operator=(cs_lagr_attribute_map_t other);

  /* Define particle set as a friend which can access private members */
  friend struct cs_lagr_particle_set_t;
private:

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Swap method
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST_DEVICE
  void
  swap_members_
  (
    cs_lagr_attribute_map_t& first,
    cs_lagr_attribute_map_t& second
  );

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Update public pointers based on private objects
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST_DEVICE
  void
  private_to_public_();

  /* Private members */

  cs_array_2d<int>       _count;
  cs_array_2d<ptrdiff_t> _displ;
  cs_array<ptrdiff_t>    _source_term_displ;
  cs_array<size_t>       _size_hd;
  cs_array<ptrdiff_t>    _field_displ;
  cs_array<size_t>       _field_size;

#endif
} cs_lagr_attribute_map_t;

#if defined(__cplusplus)

namespace cs::lagr {

/*----------------------------------------------------------------------------*/
/*!
 * \brief Non-owning view of particle data, capturable by value in
 *        cs_dispatch lambdas (host or device).
 *
 * The view only holds raw pointers (to device-accessible memory when the
 * particle set is allocated in a shared or device mode) and sizes; it is
 * obtained with cs_lagr_particle_set_t::view() and remains valid as long
 * as the particle set is not resized.
 *
 * Accessors mirror those of cs_lagr_particle_set_t. Particle data is
 * stored by structure of arrays: a value of size s at displacement d in
 * the particle record (see cs_lagr_attribute_map_t) is stored for all
 * particles in a block starting at n_particles_max*d, with stride s.
 * The tracking information heading the record forms the first block.
 */
/*----------------------------------------------------------------------------*/

struct particle_view {

  unsigned char    *buffer;       /*!< particles data buffer */
  cs_lnum_t         n_particles;  /*!< number of particles */
  cs_lnum_t         n_max;        /*!< maximum number of particles
                                       (block size) */
  size_t            lb;           /*!< size (in bytes) of the tracking
                                       information */

  /*! size (in bytes) of attributes */
  const size_t     *size;

  /*! displacement (in bytes) of attributes, per time id */
  const ptrdiff_t (*displ)[CS_LAGR_N_ATTRIBUTES];

  /*! number of values of attributes, per time id */
  const int       (*count)[CS_LAGR_N_ATTRIBUTES];

  /* Generic accessors */
  /*-------------------*/

  /*! Pointer to a particle's tracking information */

  CS_F_HOST_DEVICE
  inline unsigned char *
  data(cs_lnum_t  p_id) const
  {
    return buffer + lb*p_id;
  }

  /*! Pointer to attribute values at a given time id */

  template <typename T>
  CS_F_HOST_DEVICE
  inline T *
  attr_n_ptr(cs_lnum_t            p_id,
             int                  time_id,
             cs_lagr_attribute_t  attr) const
  {
    assert(count[time_id][attr] > 0);
    return reinterpret_cast<T *>(  buffer
                                 + (size_t)n_max*displ[time_id][attr]
                                 + size[attr]*p_id);
  }

  /*! Pointer to attribute values at current time */

  template <typename T>
  CS_F_HOST_DEVICE
  inline T *
  attr_ptr(cs_lnum_t            p_id,
           cs_lagr_attribute_t  attr) const
  {
    return attr_n_ptr<T>(p_id, 0, attr);
  }

  /*! Reference to (first) attribute value at current time */

  template <typename T>
  CS_F_HOST_DEVICE
  inline T &
  attr(cs_lnum_t            p_id,
       cs_lagr_attribute_t  attr) const
  {
    return attr_n_ptr<T>(p_id, 0, attr)[0];
  }

  /*! Reference to (first) attribute value at a given time id */

  template <typename T>
  CS_F_HOST_DEVICE
  inline T &
  attr_n(cs_lnum_t            p_id,
         int                  time_id,
         cs_lagr_attribute_t  attr) const
  {
    return attr_n_ptr<T>(p_id, time_id, attr)[0];
  }

  /*! Return true if an attribute is present at a given time id */

  CS_F_HOST_DEVICE
  inline bool
  has_attr(cs_lagr_attribute_t  attr,
           int                  time_id = 0) const
  {
    return (count[time_id][attr] > 0);
  }

  /* Typed shortcuts */
  /*-----------------*/

  CS_F_HOST_DEVICE inline cs_real_t &
  attr_real(cs_lnum_t p_id, cs_lagr_attribute_t a) const
  { return attr<cs_real_t>(p_id, a); }

  CS_F_HOST_DEVICE inline cs_lnum_t &
  attr_lnum(cs_lnum_t p_id, cs_lagr_attribute_t a) const
  { return attr<cs_lnum_t>(p_id, a); }

  CS_F_HOST_DEVICE inline cs_real_t *
  attr_real_ptr(cs_lnum_t p_id, cs_lagr_attribute_t a) const
  { return attr_ptr<cs_real_t>(p_id, a); }

  CS_F_HOST_DEVICE inline cs_real_t &
  attr_n_real(cs_lnum_t p_id, int t_id, cs_lagr_attribute_t a) const
  { return attr_n<cs_real_t>(p_id, t_id, a); }

  CS_F_HOST_DEVICE inline cs_lnum_t &
  attr_n_lnum(cs_lnum_t p_id, int t_id, cs_lagr_attribute_t a) const
  { return attr_n<cs_lnum_t>(p_id, t_id, a); }

  CS_F_HOST_DEVICE inline cs_real_t *
  attr_n_real_ptr(cs_lnum_t p_id, int t_id, cs_lagr_attribute_t a) const
  { return attr_n_ptr<cs_real_t>(p_id, t_id, a); }

  /* Semantic accessors */
  /*--------------------*/

  CS_F_HOST_DEVICE inline cs_real_t *
  coords(cs_lnum_t p_id) const
  { return attr_real_ptr(p_id, CS_LAGR_COORDS); }

  CS_F_HOST_DEVICE inline cs_real_t *
  velocity(cs_lnum_t p_id) const
  { return attr_real_ptr(p_id, CS_LAGR_VELOCITY); }

  CS_F_HOST_DEVICE inline cs_real_t *
  velocity_seen(cs_lnum_t p_id) const
  { return attr_real_ptr(p_id, CS_LAGR_VELOCITY_SEEN); }

  CS_F_HOST_DEVICE inline cs_real_t &
  mass(cs_lnum_t p_id) const
  { return attr_real(p_id, CS_LAGR_MASS); }

  CS_F_HOST_DEVICE inline cs_real_t &
  diameter(cs_lnum_t p_id) const
  { return attr_real(p_id, CS_LAGR_DIAMETER); }

  CS_F_HOST_DEVICE inline cs_real_t &
  stat_weight(cs_lnum_t p_id) const
  { return attr_real(p_id, CS_LAGR_STAT_WEIGHT); }

  CS_F_HOST_DEVICE inline cs_lnum_t &
  cell_id(cs_lnum_t p_id) const
  { return attr_lnum(p_id, CS_LAGR_CELL_ID); }

  CS_F_HOST_DEVICE inline cs_real_t &
  residence_time(cs_lnum_t p_id) const
  { return attr_real(p_id, CS_LAGR_RESIDENCE_TIME); }

  CS_F_HOST_DEVICE inline cs_real_t &
  remaining_integ_time(cs_lnum_t p_id) const
  { return attr_real(p_id, CS_LAGR_REMAINING_INTEG_TIME); }

  CS_F_HOST_DEVICE inline cs_real_t &
  tr_truncate(cs_lnum_t p_id) const
  { return attr_real(p_id, CS_LAGR_TR_TRUNCATE); }

  CS_F_HOST_DEVICE inline cs_lnum_t &
  tr_reposition(cs_lnum_t p_id) const
  { return attr_lnum(p_id, CS_LAGR_TR_REPOSITION); }

  CS_F_HOST_DEVICE inline cs_real_t *
  coords_prev(cs_lnum_t p_id) const
  { return attr_n_real_ptr(p_id, 1, CS_LAGR_COORDS); }

  CS_F_HOST_DEVICE inline cs_lnum_t &
  cell_id_prev(cs_lnum_t p_id) const
  { return attr_n_lnum(p_id, 1, CS_LAGR_CELL_ID); }

  CS_F_HOST_DEVICE inline cs_real_t *
  velocity_prev(cs_lnum_t p_id) const
  { return attr_n_real_ptr(p_id, 1, CS_LAGR_VELOCITY); }

  CS_F_HOST_DEVICE inline cs_real_t *
  velocity_seen_prev(cs_lnum_t p_id) const
  { return attr_n_real_ptr(p_id, 1, CS_LAGR_VELOCITY_SEEN); }

  CS_F_HOST_DEVICE inline cs_real_t &
  mass_prev(cs_lnum_t p_id) const
  { return attr_n_real(p_id, 1, CS_LAGR_MASS); }

  CS_F_HOST_DEVICE inline cs_real_t &
  diameter_prev(cs_lnum_t p_id) const
  { return attr_n_real(p_id, 1, CS_LAGR_DIAMETER); }

  /* Flags */
  /*-------*/

  CS_F_HOST_DEVICE inline int
  flag(cs_lnum_t p_id, int mask) const
  { return (attr_lnum(p_id, CS_LAGR_P_FLAG) & mask); }

  CS_F_HOST_DEVICE inline void
  set_flag(cs_lnum_t p_id, int mask) const
  { attr_lnum(p_id, CS_LAGR_P_FLAG) |= mask; }

  CS_F_HOST_DEVICE inline void
  unset_flag(cs_lnum_t p_id, int mask) const
  { attr_lnum(p_id, CS_LAGR_P_FLAG) &= ~mask; }

};

} // namespace cs::lagr

#endif /* defined(__cplusplus) */

/* Particle set */
/* ------------ */

typedef struct cs_lagr_particle_set_t {

  cs_lnum_t  n_particles;                     /* number of particle in domain */
  cs_lnum_t  n_part_new;
  cs_lnum_t  n_part_out;
  cs_lnum_t  n_part_merged;                   /* number of merged particles */
  cs_lnum_t  n_part_dep;
  cs_lnum_t  n_part_fou;
  cs_lnum_t  n_part_resusp;
  cs_lnum_t  n_failed_part;

  cs_real_t  weight;
  cs_real_t  weight_new;
  cs_real_t  weight_out;
  cs_real_t  weight_merged;
  cs_real_t  weight_dep;
  cs_real_t  weight_fou;
  cs_real_t  weight_resusp;
  cs_real_t  weight_failed;

  cs_lnum_t  n_particles_max;

  const cs_lagr_attribute_map_t  *p_am;       /*!< particle attributes maps
                                                   (p_am + i for time n-i) */
  unsigned char                  *p_buffer;   /*!< Particles data buffer */

#if defined(__cplusplus)

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Default constructor
   */
  /*--------------------------------------------------------------------------*/

  cs_lagr_particle_set_t();

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Constructor
   */
  /*--------------------------------------------------------------------------*/

  cs_lagr_particle_set_t
  (
    cs_lnum_t                      n_part_max, /*!<[in] Maximal number of particles */
    const cs_lagr_attribute_map_t *map         /*!<[in] Attribute map */
  );

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Copy constructor (shallow copy)
   */
  /*--------------------------------------------------------------------------*/

  cs_lagr_particle_set_t
  (
    const cs_lagr_particle_set_t& other /*!<[in] reference to other set */
  );

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Move constructor
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST_DEVICE
  cs_lagr_particle_set_t
  (
    cs_lagr_particle_set_t&& other /*!<[in] && reference for move */
  );

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Default destructor
   */
  /*--------------------------------------------------------------------------*/

  ~cs_lagr_particle_set_t();

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Assignment operator
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST_DEVICE
  cs_lagr_particle_set_t& operator=(cs_lagr_particle_set_t other);

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Resize particles set
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  int
  resize
  (
    const cs_lnum_t n_particles_max_min
  );

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Access attribute based on particle id and a given type
   *
   * \tparam T : type used to cast attribute.
   *
   * \return reference to attribute of type "T"
   */
  /*--------------------------------------------------------------------------*/

  template <typename T>
  CS_F_HOST_DEVICE
  inline
  T&
  attr
  (
    cs_lnum_t           particle_id, /*!<[in] Particle id */
    cs_lagr_attribute_t attr         /*!<[in] attribute id (enum) */
  )
  {
    assert(_p_am._count(0,attr) > 0);
    return get_ptr_<T>(particle_id, 0, attr)[0];
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Access attribute based on particle id and a given type from a const
   * particle set
   *
   * \tparam T : type used to cast attribute.
   *
   * \return reference to attribute of type "T"
   */
  /*--------------------------------------------------------------------------*/

  template <typename T>
  CS_F_HOST_DEVICE
  inline
  const T&
  attr
  (
    cs_lnum_t           particle_id, /*!<[in] Particle id */
    cs_lagr_attribute_t attr         /*!<[in] attribute id (enum) */
  ) const
  {
    assert(_p_am._count(0,attr) > 0);
    return get_const_ptr_<T>(particle_id, 0, attr)[0];
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Access attribute based on particle id, time id and a given type
   *
   * \tparam T : type used to cast attribute.
   *
   * \return reference to attribute of type "T"
   */
  /*--------------------------------------------------------------------------*/

  template <typename T>
  CS_F_HOST_DEVICE
  inline
  T&
  attr_n
  (
    cs_lnum_t           particle_id, /*!<[in] Particle id */
    int                 time_id,     /*!<[in] time id */
    cs_lagr_attribute_t attr         /*!<[in] attribute id (enum) */
  )
  {
    assert(_p_am._count(time_id,attr) > 0);
    return get_ptr_<T>(particle_id, time_id, attr)[0];
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Access attribute based on particle id, time id and a given type
   * for a const particle set
   *
   * \tparam T : type used to cast attribute.
   *
   * \return reference to attribute of type "T"
   */
  /*--------------------------------------------------------------------------*/

  template <typename T>
  CS_F_HOST_DEVICE
  inline
  const T&
  attr_n
  (
    cs_lnum_t           p_id,     /*!<[in] Particle id */
    int                 time_id,  /*!<[in] time id */
    cs_lagr_attribute_t attr      /*!<[in] attribute id (enum) */
  ) const
  {
    assert(_p_am._count(time_id,attr) > 0);
    return get_const_ptr_<T>(p_id, time_id, attr)[0];
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief  Get a pointer to attribute values
   *
   * \tparam T : type used to cast attribute.
   *
   * \return pointer of type T*
   */
  /*--------------------------------------------------------------------------*/

  template <typename T>
  CS_F_HOST_DEVICE
  inline
  T *
  attr_get_ptr
  (
    cs_lnum_t                p_id, /*!<[in] particle id */
    cs_lagr_attribute_t      attr  /*!<[in] attribute id (enum) */
  )
  {
    assert(_p_am._count(0,attr) > 0);

    return reinterpret_cast<T*>(_p_buffer.data() + offset_(p_id, 0, attr));


  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief  Get a const pointer to attribute values
   *
   * \tparam T : type used to cast attribute.
   *
   * \return const pointer of type T*
   */
  /*--------------------------------------------------------------------------*/

  template <typename T>
  CS_F_HOST_DEVICE
  inline
  const T *
  attr_get_const_ptr
  (
    cs_lnum_t                p_id,  /*!<[in] particle id */
    cs_lagr_attribute_t      attr   /*!<[in] attribute id (enum) */
  ) const
  {
    assert(_p_am._count(0,attr) > 0);

    return reinterpret_cast<const T*>(  _p_buffer.data()
                                      + offset_(p_id, 0, attr));
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief  Get a pointer to attribute values
   *
   * \tparam T : type used to cast attribute.
   *
   * \return pointer of type T*
   */
  /*--------------------------------------------------------------------------*/

  template <typename T>
  CS_F_HOST_DEVICE
  inline
  T *
  attr_n_get_ptr
  (
    cs_lnum_t                p_id,     /*!<[in] particle id */
    int                      time_id,  /*!<[in] time id */
    cs_lagr_attribute_t      attr      /*!<[in] attribute id (enum) */
  )
  {
    assert(_p_am._count(time_id, attr) > 0);

    return reinterpret_cast<T*>(  _p_buffer.data()
                                + offset_(p_id, time_id, attr));

  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief  Get a const pointer to attribute values
   *
   * \tparam T : type used to cast attribute.
   *
   * \return const pointer of type T*
   */
  /*--------------------------------------------------------------------------*/

  template <typename T>
  CS_F_HOST_DEVICE
  inline
  const T *
  attr_n_get_const_ptr
  (
    cs_lnum_t                p_id,     /*!<[in] particle id */
    int                      time_id,  /*!<[in] time id */
    cs_lagr_attribute_t      attr      /*!<[in] attribute id (enum) */
  ) const
  {
    assert(_p_am._count(time_id, attr) > 0);

    return reinterpret_cast<const T*>(  _p_buffer.data()
                                      + offset_(p_id, time_id, attr));

  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Check if a flag is set for a given particle based on a mask
   *
   * \return 1 if mask is set, 0 otherwise
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST_DEVICE
  inline
  int
  flag
  (
    cs_lnum_t p_id,  /*!<[in] particle id */
    int       mask   /*!<[in] mask */
  ) const
  {
    int flag = get_const_ptr_<cs_lnum_t>(p_id, 0, CS_LAGR_P_FLAG)[0];

    return (flag & mask);
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Set flag for a given particle
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST_DEVICE
  inline
  void
  set_flag
  (
    cs_lnum_t p_id,        /*!<[in] particle id */
    int       mask         /*!<[in] mask */
  )
  {
    int flag = get_const_ptr_<cs_lnum_t>(p_id, 0, CS_LAGR_P_FLAG)[0];
    flag = flag | mask;
    get_ptr_<cs_lnum_t>(p_id, 0, CS_LAGR_P_FLAG)[0] = flag;
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Unset a flag for a given particle
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST_DEVICE
  inline
  void
  unset_flag
  (
    cs_lnum_t p_id, /*!<[in] particle id */
    int       mask  /*!<[in] mask */
  )
  {
    int flag = get_const_ptr_<cs_lnum_t>(p_id, 0, CS_LAGR_P_FLAG)[0];
    flag = (flag | mask) - mask;
    get_ptr_<cs_lnum_t>(p_id, 0, CS_LAGR_P_FLAG)[0] = flag;
  }

  /*----------------------------------------------------------------------------*/
  /*!
   * \brief Get pointer to 2nd order scheme source terms for an attribute
   *        of a given particle in a set.
   *
   * \param[in]  p_id          particle id
   * \param[in]  attr          requested attribute id
   *
   * \return    pointer to current attribute data
   */
  /*----------------------------------------------------------------------------*/

  CS_F_HOST_DEVICE
  inline
  cs_real_t *
  source_terms
  (
    cs_lnum_t                p_id,
    cs_lagr_attribute_t      attr
  )
  {
    assert(_p_am._source_term_displ(attr) >= 0);

    return (cs_real_t *)(  _p_buffer.data()
                         +   (size_t)n_particles_max
                           * _p_am._source_term_displ(attr)
                         + _p_am.size[attr]*p_id);
  }

  /*----------------------------------------------------------------------------*/
  /*!
   * \brief Get pointer to 2nd order scheme source terms for an attribute
   *        of a given particle in a set.
   *
   * \param[in]  p_id          particle id
   * \param[in]  attr          requested attribute id
   *
   * \return    pointer to current attribute data
   */
  /*----------------------------------------------------------------------------*/

  CS_F_HOST_DEVICE
  inline
  const cs_real_t *
  source_terms_const
  (
    cs_lnum_t                p_id,
    cs_lagr_attribute_t      attr
  )
  {
    assert(_p_am._source_term_displ(attr) >= 0);

    return (const cs_real_t *)(  _p_buffer.data()
                               +   (size_t)n_particles_max
                                 * _p_am._source_term_displ(attr)
                               + _p_am.size[attr]*p_id);
  }

  /*--------------------------------------------------------------------------*/
  /* Aliases to templated methods for shorter names used in code */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST_DEVICE
  inline cs_real_t&
  attr_real(cs_lnum_t p_id, cs_lagr_attribute_t attr)
  {
    return this->attr<cs_real_t>(p_id, attr);
  }

  CS_F_HOST_DEVICE
  inline const cs_real_t&
  attr_real(cs_lnum_t p_id, cs_lagr_attribute_t attr) const
  {
    return this->attr<cs_real_t>(p_id, attr);
  }

  CS_F_HOST_DEVICE
  inline cs_lnum_t&
  attr_lnum(cs_lnum_t p_id, cs_lagr_attribute_t attr)
  {
    return this->attr<cs_lnum_t>(p_id, attr);
  }

  CS_F_HOST_DEVICE
  inline const cs_lnum_t&
  attr_lnum(cs_lnum_t p_id, cs_lagr_attribute_t attr) const
  {
    return this->attr<cs_lnum_t>(p_id, attr);
  }

  CS_F_HOST_DEVICE
  inline cs_gnum_t&
  attr_gnum(cs_lnum_t p_id, cs_lagr_attribute_t attr)
  {
    return this->attr<cs_gnum_t>(p_id, attr);
  }

  CS_F_HOST_DEVICE
  inline const cs_gnum_t&
  attr_gnum(cs_lnum_t p_id, cs_lagr_attribute_t attr) const
  {
    return this->attr<cs_gnum_t>(p_id, attr);
  }

  CS_F_HOST_DEVICE
  inline cs_real_t&
  attr_n_real(cs_lnum_t p_id, int time_id, cs_lagr_attribute_t attr)
  {
    return attr_n<cs_real_t>(p_id, time_id, attr);
  }

  CS_F_HOST_DEVICE
  inline const cs_real_t&
  attr_n_real(cs_lnum_t p_id, int time_id, cs_lagr_attribute_t attr) const
  {
    return attr_n<cs_real_t>(p_id, time_id, attr);
  }

  CS_F_HOST_DEVICE
  inline cs_lnum_t&
  attr_n_lnum(cs_lnum_t p_id, int time_id, cs_lagr_attribute_t attr)
  {
    return attr_n<cs_lnum_t>(p_id, time_id, attr);
  }

  CS_F_HOST_DEVICE
  inline const cs_lnum_t&
  attr_n_lnum(cs_lnum_t p_id, int time_id, cs_lagr_attribute_t attr) const
  {
    return attr_n<cs_lnum_t>(p_id, time_id, attr);
  }

  CS_F_HOST_DEVICE
  inline cs_gnum_t&
  attr_n_gnum(cs_lnum_t p_id, int time_id, cs_lagr_attribute_t attr)
  {
    return attr_n<cs_gnum_t>(p_id, time_id, attr);
  }

  CS_F_HOST_DEVICE
  inline const cs_gnum_t&
  attr_n_gnum(cs_lnum_t p_id, int time_id, cs_lagr_attribute_t attr) const
  {
    return attr_n<cs_gnum_t>(p_id, time_id, attr);
  }

  CS_F_HOST_DEVICE
  inline cs_real_t *
  attr_real_ptr(cs_lnum_t p_id, cs_lagr_attribute_t attr)
  {
    return attr_get_ptr<cs_real_t>(p_id, attr);
  }

  CS_F_HOST_DEVICE
  inline const cs_real_t *
  attr_real_const_ptr(cs_lnum_t p_id, cs_lagr_attribute_t attr) const
  {
    return attr_get_const_ptr<cs_real_t>(p_id, attr);
  }

  CS_F_HOST_DEVICE
  inline cs_lnum_t *
  attr_lnum_ptr(cs_lnum_t p_id, cs_lagr_attribute_t attr)
  {
    return attr_get_ptr<cs_lnum_t>(p_id, attr);
  }

  CS_F_HOST_DEVICE
  inline const cs_lnum_t *
  attr_lnum_const_ptr(cs_lnum_t p_id, cs_lagr_attribute_t attr) const
  {
    return attr_get_const_ptr<cs_lnum_t>(p_id, attr);
  }

  CS_F_HOST_DEVICE
  inline cs_gnum_t *
  attr_gnum_ptr(cs_lnum_t p_id, cs_lagr_attribute_t attr)
  {
    return attr_get_ptr<cs_gnum_t>(p_id, attr);
  }

  CS_F_HOST_DEVICE
  inline const cs_gnum_t *
  attr_gnum_const_ptr(cs_lnum_t p_id, cs_lagr_attribute_t attr) const
  {
    return attr_get_const_ptr<cs_gnum_t>(p_id, attr);
  }

  CS_F_HOST_DEVICE
  inline cs_real_t *
  attr_n_real_ptr(cs_lnum_t p_id, int time_id, cs_lagr_attribute_t attr)
  {
    return attr_n_get_ptr<cs_real_t>(p_id, time_id, attr);
  }

  CS_F_HOST_DEVICE
  inline const cs_real_t *
  attr_n_real_const_ptr(cs_lnum_t           p_id,
                        int                 time_id,
                        cs_lagr_attribute_t attr) const
  {
    return attr_n_get_const_ptr<cs_real_t>(p_id, time_id, attr);
  }

  CS_F_HOST_DEVICE
  inline cs_lnum_t *
  attr_n_lnum_ptr(cs_lnum_t p_id, int time_id, cs_lagr_attribute_t attr)
  {
    return attr_n_get_ptr<cs_lnum_t>(p_id, time_id, attr);
  }

  CS_F_HOST_DEVICE
  inline const cs_lnum_t *
  attr_n_lnum_const_ptr(cs_lnum_t           p_id,
                        int                 time_id,
                        cs_lagr_attribute_t attr) const
  {
    return attr_n_get_const_ptr<cs_lnum_t>(p_id, time_id, attr);
  }

  CS_F_HOST_DEVICE
  inline cs_gnum_t *
  attr_n_gnum_ptr(cs_lnum_t p_id, int time_id, cs_lagr_attribute_t attr)
  {
    return attr_n_get_ptr<cs_gnum_t>(p_id, time_id, attr);
  }

  CS_F_HOST_DEVICE
  inline const cs_gnum_t *
  attr_n_gnum_const_ptr(cs_lnum_t           p_id,
                        int                 time_id,
                        cs_lagr_attribute_t attr) const
  {
    return attr_n_get_const_ptr<cs_gnum_t>(p_id, time_id, attr);
  }

  /*--------------------------------------------------------------------------*/
  /* Semantic member accessors for particles */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST_DEVICE
  inline
  cs_real_t *
  coords(cs_lnum_t p_id)
  {
    return attr_real_ptr(p_id, CS_LAGR_COORDS);
  }

  CS_F_HOST_DEVICE
  inline
  const cs_real_t *
  coords(cs_lnum_t p_id) const
  {
    return attr_real_const_ptr(p_id, CS_LAGR_COORDS);
  }

  CS_F_HOST_DEVICE
  inline
  cs_real_t *
  velocity(cs_lnum_t p_id)
  {
    return attr_real_ptr(p_id, CS_LAGR_VELOCITY);
  }

  CS_F_HOST_DEVICE
  inline
  const cs_real_t *
  velocity(cs_lnum_t p_id) const
  {
    return attr_real_const_ptr(p_id, CS_LAGR_VELOCITY);
  }

  CS_F_HOST_DEVICE
  inline
  cs_real_t *
  velocity_seen(cs_lnum_t p_id)
  {
    return attr_real_ptr(p_id, CS_LAGR_VELOCITY_SEEN);
  }

  CS_F_HOST_DEVICE
  inline
  const cs_real_t *
  velocity_seen(cs_lnum_t p_id) const
  {
    return attr_real_const_ptr(p_id, CS_LAGR_VELOCITY_SEEN);
  }

  CS_F_HOST_DEVICE
  inline
  cs_real_t&
  mass(cs_lnum_t p_id)
  {
    return attr_real(p_id, CS_LAGR_MASS);
  }

  CS_F_HOST_DEVICE
  inline
  cs_real_t
  mass(cs_lnum_t p_id) const
  {
    return attr_real(p_id, CS_LAGR_MASS);
  }

  CS_F_HOST_DEVICE
  inline
  cs_real_t&
  diameter(cs_lnum_t p_id)
  {
    return attr_real(p_id, CS_LAGR_DIAMETER);
  }

  CS_F_HOST_DEVICE
  inline
  cs_real_t
  diameter(cs_lnum_t p_id) const
  {
    return attr_real(p_id, CS_LAGR_DIAMETER);
  }

  CS_F_HOST_DEVICE
  inline
  cs_real_t&
  stat_weight(cs_lnum_t p_id)
  {
    return attr_real(p_id, CS_LAGR_STAT_WEIGHT);
  }

  CS_F_HOST_DEVICE
  inline
  cs_real_t
  stat_weight(cs_lnum_t p_id) const
  {
    return attr_real(p_id, CS_LAGR_STAT_WEIGHT);
  }

  CS_F_HOST_DEVICE
  inline
  cs_lnum_t&
  cell_id(cs_lnum_t p_id)
  {
    return attr_lnum(p_id, CS_LAGR_CELL_ID);
  }

  CS_F_HOST_DEVICE
  inline
  cs_lnum_t
  cell_id(cs_lnum_t p_id) const
  {
    return attr_lnum(p_id, CS_LAGR_CELL_ID);
  }

  CS_F_HOST_DEVICE
  inline
  cs_real_t&
  residence_time(cs_lnum_t p_id)
  {
    return attr_real(p_id, CS_LAGR_RESIDENCE_TIME);
  }

  CS_F_HOST_DEVICE
  inline
  cs_real_t
  residence_time(cs_lnum_t p_id) const
  {
    return attr_real(p_id, CS_LAGR_RESIDENCE_TIME);
  }

  CS_F_HOST_DEVICE
  inline
  cs_real_t&
  remaining_integ_time(cs_lnum_t p_id)
  {
    return attr_real(p_id, CS_LAGR_REMAINING_INTEG_TIME);
  }

  CS_F_HOST_DEVICE
  inline
  cs_real_t
  remaining_integ_time(cs_lnum_t p_id) const
  {
    return attr_real(p_id, CS_LAGR_REMAINING_INTEG_TIME);
  }

  CS_F_HOST_DEVICE
  inline
  cs_real_t&
  tr_truncate(cs_lnum_t p_id)
  {
    return attr_real(p_id, CS_LAGR_TR_TRUNCATE);
  }

  CS_F_HOST_DEVICE
  inline
  cs_real_t
  tr_truncate(cs_lnum_t p_id) const
  {
    return attr_real(p_id, CS_LAGR_TR_TRUNCATE);
  }

  CS_F_HOST_DEVICE
  inline
  cs_lnum_t&
  tr_reposition(cs_lnum_t p_id)
  {
    return attr_lnum(p_id, CS_LAGR_TR_REPOSITION);
  }

  CS_F_HOST_DEVICE
  inline
  cs_lnum_t
  tr_reposition(cs_lnum_t p_id) const
  {
    return attr_lnum(p_id, CS_LAGR_TR_REPOSITION);
  }

  /* Values at previous time step (time_id = 1) */

  CS_F_HOST_DEVICE
  inline
  cs_real_t *
  coords_prev(cs_lnum_t p_id)
  {
    return attr_n_real_ptr(p_id, 1, CS_LAGR_COORDS);
  }

  CS_F_HOST_DEVICE
  inline
  const cs_real_t *
  coords_prev(cs_lnum_t p_id) const
  {
    return attr_n_real_const_ptr(p_id, 1, CS_LAGR_COORDS);
  }

  CS_F_HOST_DEVICE
  inline
  cs_lnum_t&
  cell_id_prev(cs_lnum_t p_id)
  {
    return attr_n_lnum(p_id, 1, CS_LAGR_CELL_ID);
  }

  CS_F_HOST_DEVICE
  inline
  cs_lnum_t
  cell_id_prev(cs_lnum_t p_id) const
  {
    return attr_n_lnum(p_id, 1, CS_LAGR_CELL_ID);
  }

  CS_F_HOST_DEVICE
  inline
  cs_real_t *
  velocity_prev(cs_lnum_t p_id)
  {
    return attr_n_real_ptr(p_id, 1, CS_LAGR_VELOCITY);
  }

  CS_F_HOST_DEVICE
  inline
  const cs_real_t *
  velocity_prev(cs_lnum_t p_id) const
  {
    return attr_n_real_const_ptr(p_id, 1, CS_LAGR_VELOCITY);
  }

  CS_F_HOST_DEVICE
  inline
  cs_real_t *
  velocity_seen_prev(cs_lnum_t p_id)
  {
    return attr_n_real_ptr(p_id, 1, CS_LAGR_VELOCITY_SEEN);
  }

  CS_F_HOST_DEVICE
  inline
  const cs_real_t *
  velocity_seen_prev(cs_lnum_t p_id) const
  {
    return attr_n_real_const_ptr(p_id, 1, CS_LAGR_VELOCITY_SEEN);
  }

  CS_F_HOST_DEVICE
  inline
  cs_real_t &
  mass_prev(cs_lnum_t p_id)
  {
    return attr_n_real(p_id, 1, CS_LAGR_MASS);
  }

  CS_F_HOST_DEVICE
  inline
  const cs_real_t &
  mass_prev(cs_lnum_t p_id) const
  {
    return *attr_n_real_const_ptr(p_id, 1, CS_LAGR_MASS);
  }

  CS_F_HOST_DEVICE
  inline
  cs_real_t &
  diameter_prev(cs_lnum_t p_id)
  {
    return attr_n_real(p_id, 1, CS_LAGR_DIAMETER);
  }

  CS_F_HOST_DEVICE
  inline
  const cs_real_t &
  diameter_prev(cs_lnum_t p_id) const
  {
    return *attr_n_real_const_ptr(p_id, 1, CS_LAGR_DIAMETER);
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Non-owning view of the particle data, for cs_dispatch lambdas.
   *
   * \return particle view (valid until the particle set is resized)
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  inline
  cs::lagr::particle_view
  view()
  {
    cs::lagr::particle_view v;
    v.buffer = _p_buffer.data();
    v.n_particles = n_particles;
    v.n_max = n_particles_max;
    v.lb = _p_am.lb;
    v.size = _p_am.size_hd;
    v.displ = _p_am.displ;
    v.count = _p_am.count;
    return v;
  }

  /* Utility operations */

  CS_F_HOST
  inline
  void
  attributes_fill_zero(cs_lnum_t p_id)
  {
    unsigned char *buf = _p_buffer.data();
    const size_t n_max = n_particles_max;
    for_each_field_([&](ptrdiff_t displ, size_t size) {
      memset(buf + n_max*displ + size*p_id, 0, size);
    });
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Pointer to the tracking information of a particle.
   *
   * \param[in]  p_id  particle id
   *
   * \return pointer to the tracking information (cs_lagr_tracking_info_t)
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  inline
  unsigned char *
  tracking_info_ptr(cs_lnum_t p_id)
  {
    return _p_buffer.data() + _p_am.lb*p_id;
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Prefetch the data of the first particles of the set to the
   *        device, on the stream of the dispatch loops on particles.
   *
   * \param[in]  n  number of particles
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  void
  prefetch_h2d(cs_lnum_t  n) const;

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Prefetch the data of a range of particles of the set to the
   *        device, on the stream of the dispatch loops on particles.
   *
   * \param[in]  p_s  first particle id
   * \param[in]  n    number of particles
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  void
  prefetch_h2d(cs_lnum_t  p_s,
               cs_lnum_t  n) const;

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Prefetch the data of a range of particles of the set to the host
   *        after the dispatch loops on particles, and wait for completion.
   *
   * \param[in]  p_s  first particle id
   * \param[in]  n    number of particles
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  void
  prefetch_d2h(cs_lnum_t  p_s,
               cs_lnum_t  n);

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Prefetch the data of the first particles of the set to the host
   *        after the dispatch loops on particles, and wait for completion.
   *
   * \param[in]  n  number of particles
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  void
  prefetch_d2h(cs_lnum_t  n);

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Reorder the particles of the set.
   *
   * \param[in]  dest_id  new id of each particle (permutation of
   *                      [0, n_particles[)
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  void
  reorder(const cs_lnum_t  dest_id[]);

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Gather particles of the set: particle r_s + i (0 <= i < n) of
   *        the result is particle src_id[i] of the current set, in a
   *        dispatch loop (on the accelerator if use_gpu is true).
   *
   * Source ids may be anywhere in the set (and in device-accessible
   * memory); other particles are unchanged.
   *
   * \param[in]  r_s      first destination id
   * \param[in]  n        number of gathered particles
   * \param[in]  src_id   source id of each gathered particle
   * \param[in]  use_gpu  use the accelerator if available
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  void
  gather(cs_lnum_t        r_s,
         cs_lnum_t        n,
         const cs_lnum_t  src_id[],
         bool             use_gpu);

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Copy the data of particles to contiguous particle records (same
   *        layout as pack): record dest_pos[i] is particle src_id[i]
   *        (0 <= i < n), in a dispatch loop (on the accelerator if use_gpu
   *        is true).
   *
   * Arrays must be accessible where the loop runs.
   *
   * \param[in]   n         number of packed particles
   * \param[in]   src_id    id of each packed particle
   * \param[in]   dest_pos  position of each record in records
   * \param[out]  records   particle records
   * \param[in]   use_gpu   use the accelerator if available
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  void
  pack_list(cs_lnum_t        n,
            const cs_lnum_t  src_id[],
            const cs_lnum_t  dest_pos[],
            unsigned char    records[],
            bool             use_gpu) const;

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Copy contiguous particle records (see pack) to the data of
   *        particles: particle r_s + i is record i (0 <= i < n), in a
   *        dispatch loop (on the accelerator if use_gpu is true).
   *
   * \param[in]  n        number of unpacked particles
   * \param[in]  records  particle records (accessible where the loop runs)
   * \param[in]  r_s      first destination id
   * \param[in]  use_gpu  use the accelerator if available
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  void
  unpack_list(cs_lnum_t             n,
              const unsigned char   records[],
              cs_lnum_t             r_s,
              bool                  use_gpu);

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Copy current values to previous values for the first particles
   *        of the set (same as current_to_previous for each), block by
   *        block in dispatch loops (on the accelerator if use_gpu is true).
   *
   * \param[in]  n        number of particles
   * \param[in]  use_gpu  use the accelerator if available
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  void
  current_to_previous_all(cs_lnum_t  n,
                          bool       use_gpu);

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Copy the data of a particle to another one in the set.
   *
   * \param[in]  dest  id of destination particle
   * \param[in]  src   id of source particle
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  inline
  void
  copy_particle(cs_lnum_t  dest,
                cs_lnum_t  src)
  {
    unsigned char *buf = _p_buffer.data();
    const size_t n_max = n_particles_max;
    for_each_field_([&](ptrdiff_t displ, size_t size) {
      unsigned char *b = buf + n_max*displ;
      memcpy(b + size*dest, b + size*src, size);
    });
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Copy the data of a particle to a contiguous particle record
   *        (layout described by the attribute map, size: p_am->extents),
   *        used for exchanges.
   *
   * \param[in]   p_id    particle id
   * \param[out]  record  particle record
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  inline
  void
  pack(cs_lnum_t       p_id,
       unsigned char  *record) const
  {
    const unsigned char *buf = _p_buffer.data();
    const size_t n_max = n_particles_max;
    for_each_field_([&](ptrdiff_t displ, size_t size) {
      memcpy(record + displ, buf + n_max*displ + size*p_id, size);
    });
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Copy a contiguous particle record (see pack) to the data of a
   *        particle.
   *
   * \param[in]  record  particle record
   * \param[in]  p_id    particle id
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  inline
  void
  unpack(const unsigned char  *record,
         cs_lnum_t             p_id)
  {
    unsigned char *buf = _p_buffer.data();
    const size_t n_max = n_particles_max;
    for_each_field_([&](ptrdiff_t displ, size_t size) {
      memcpy(buf + n_max*displ + size*p_id, record + displ, size);
    });
  }

  CS_F_HOST_DEVICE
  inline
  void
  set_coords(cs_lnum_t p_id, const cs_real_t c[3])
  {
    cs_real_t *coord = coords(p_id);
    coord[0] = c[0];
    coord[1] = c[1];
    coord[2] = c[2];
  }

  CS_F_HOST_DEVICE
  inline
  void
  set_velocity(cs_lnum_t p_id, const cs_real_t v[3])
  {
    cs_real_t *vel = velocity(p_id);
    vel[0] = v[0];
    vel[1] = v[1];
    vel[2] = v[2];
  }

  CS_F_HOST_DEVICE
  inline
  void
  set_cell_id(cs_lnum_t p_id, cs_lnum_t c)
  {
    cell_id(p_id) = c;
  }

  CS_F_HOST
  inline
  void
  current_to_previous(cs_lnum_t p_id)
  {
    unsigned char *p_buf = _p_buffer.data();

    for (int i_attr = 0; i_attr < CS_LAGR_N_ATTRIBUTES; i_attr++) {
      auto attr = static_cast<cs_lagr_attribute_t>(i_attr);
      if (_p_am._count(1, attr) > 0 && _p_am._count(0, attr) > 0) {
        memcpy(p_buf + offset_(p_id, 1, attr),
               p_buf + offset_(p_id, 0, attr),
               _p_am.size[attr]);
      }
    }
    *((cs_lnum_t *)(p_buf + offset_(p_id, 1, CS_LAGR_RANK_ID)))
      = cs_glob_rank_id;
  }

private:

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Swap method
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST_DEVICE
  void
  swap_members_
  (
    cs_lagr_particle_set_t& first,
    cs_lagr_particle_set_t& second
  );

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Update public pointers based on private objects
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST_DEVICE
  void
  private_to_public_();

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Private method to access a pointer based on particle id, time id
   * and attribute (enum).
   *
   * \tparam T : type used to cast pointer
   *
   * \return pointer of type T*
   */
  /*--------------------------------------------------------------------------*/

  template <typename T>
  CS_F_HOST_DEVICE
  inline
  T *
  get_ptr_
  (
    cs_lnum_t           p_id,     /*!<[in] particle id */
    int                 time_id,  /*!<[in] time id */
    cs_lagr_attribute_t attr      /*!<[in] attribute id (enum) */
  )
  {
    return reinterpret_cast<T*>(  _p_buffer.data()
                                + offset_(p_id, time_id, attr));
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Private method to access a const pointer based on particle id,
   * time id and attribute (enum).
   *
   * \tparam T : type used to cast pointer
   *
   * \return const pointer of type T*
   */
  /*--------------------------------------------------------------------------*/

  template <typename T>
  CS_F_HOST_DEVICE
  inline
  const T *
  get_const_ptr_
  (
    cs_lnum_t           p_id,    /*!<[in] particle id */
    int                 time_id, /*!<[in] time id */
    cs_lagr_attribute_t attr     /*!<[in] attribute id (enum) */
  ) const
  {
    return reinterpret_cast<const T*>(  _p_buffer.data()
                                      + offset_(p_id, time_id, attr));
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Offset (in bytes) of an attribute value of a particle in the
   *        buffer (structure of arrays: block of the attribute, starting
   *        at n_particles_max times its displacement in the particle
   *        record, with a stride equal to its size).
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST_DEVICE
  inline
  size_t
  offset_
  (
    cs_lnum_t           p_id,     /*!<[in] particle id */
    int                 time_id,  /*!<[in] time id */
    cs_lagr_attribute_t attr      /*!<[in] attribute id (enum) */
  ) const
  {
    return   (size_t)n_particles_max*_p_am._displ(time_id, attr)
           + _p_am.size[attr]*p_id;
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Apply a function to each field of the particle record
   *        (tracking information, attributes for each time value, source
   *        terms), given its displacement and size in the record.
   */
  /*--------------------------------------------------------------------------*/

  template <typename F>
  CS_F_HOST
  inline
  void
  for_each_field_(F  f) const
  {
    for (int i = 0; i < _p_am.n_fields; i++)
      f(_p_am.field_displ[i], _p_am.field_size[i]);
  }

  /* Private members */

  cs_array<unsigned char> _p_buffer;
  cs_lagr_attribute_map_t _p_am;

#endif
} cs_lagr_particle_set_t;

#if defined(__cplusplus)

/*=============================================================================
 * C++ Semantic particle accessors in namespace cs::lagr
 *============================================================================*/

namespace cs::lagr {

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get pointer to particle coordinates.
 *
 * \param[in, out] p_set  particle set reference
 * \param[in]      p_id   particle id
 *
 * \return pointer to particle coordinates (x, y, z)
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE
inline cs_real_t *
coords(cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.coords(p_id);
}

CS_F_HOST_DEVICE
inline const cs_real_t *
coords(const cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.coords(p_id);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get pointer to particle velocity.
 *
 * \param[in, out] p_set  particle set reference
 * \param[in]      p_id   particle id
 *
 * \return pointer to particle velocity (u, v, w)
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE
inline cs_real_t *
velocity(cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.velocity(p_id);
}

CS_F_HOST_DEVICE
inline const cs_real_t *
velocity(const cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.velocity(p_id);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get pointer to particle seen fluid velocity.
 *
 * \param[in, out] p_set  particle set reference
 * \param[in]      p_id   particle id
 *
 * \return pointer to fluid velocity seen by particle
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE
inline cs_real_t *
velocity_seen(cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.velocity_seen(p_id);
}

CS_F_HOST_DEVICE
inline const cs_real_t *
velocity_seen(const cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.velocity_seen(p_id);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Access particle mass.
 *
 * \param[in, out] p_set  particle set reference
 * \param[in]      p_id   particle id
 *
 * \return reference to particle mass
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE
inline cs_real_t&
mass(cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.mass(p_id);
}

CS_F_HOST_DEVICE
inline cs_real_t
mass(const cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.mass(p_id);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Access particle diameter.
 *
 * \param[in, out] p_set  particle set reference
 * \param[in]      p_id   particle id
 *
 * \return reference to particle diameter
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE
inline cs_real_t&
diameter(cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.diameter(p_id);
}

CS_F_HOST_DEVICE
inline cs_real_t
diameter(const cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.diameter(p_id);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Access particle statistical weight.
 *
 * \param[in, out] p_set  particle set reference
 * \param[in]      p_id   particle id
 *
 * \return reference to particle statistical weight
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE
inline cs_real_t&
stat_weight(cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.stat_weight(p_id);
}

CS_F_HOST_DEVICE
inline cs_real_t
stat_weight(const cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.stat_weight(p_id);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Access particle cell id.
 *
 * \param[in, out] p_set  particle set reference
 * \param[in]      p_id   particle id
 *
 * \return reference to particle cell id
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE
inline cs_lnum_t&
cell_id(cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.cell_id(p_id);
}

CS_F_HOST_DEVICE
inline cs_lnum_t
cell_id(const cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.cell_id(p_id);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Access particle residence time.
 *
 * \param[in, out] p_set  particle set reference
 * \param[in]      p_id   particle id
 *
 * \return reference to particle residence time
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE
inline cs_real_t&
residence_time(cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.residence_time(p_id);
}

CS_F_HOST_DEVICE
inline cs_real_t
residence_time(const cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.residence_time(p_id);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Access particle remaining integration time.
 *
 * \param[in, out] p_set  particle set reference
 * \param[in]      p_id   particle id
 *
 * \return reference to particle remaining integration time
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE
inline cs_real_t&
remaining_integ_time(cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.remaining_integ_time(p_id);
}

CS_F_HOST_DEVICE
inline cs_real_t
remaining_integ_time(const cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.remaining_integ_time(p_id);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Access particle tracking truncation indicator.
 *
 * \param[in, out] p_set  particle set reference
 * \param[in]      p_id   particle id
 *
 * \return reference to particle truncation indicator
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE
inline cs_real_t&
tr_truncate(cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.tr_truncate(p_id);
}

CS_F_HOST_DEVICE
inline cs_real_t
tr_truncate(const cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.tr_truncate(p_id);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Access particle tracking reposition count.
 *
 * \param[in, out] p_set  particle set reference
 * \param[in]      p_id   particle id
 *
 * \return reference to particle reposition count
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE
inline cs_lnum_t&
tr_reposition(cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.tr_reposition(p_id);
}

CS_F_HOST_DEVICE
inline cs_lnum_t
tr_reposition(const cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.tr_reposition(p_id);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get pointer to particle coordinates at previous time step (n-1).
 *
 * \param[in, out] p_set  particle set reference
 * \param[in]      p_id   particle id
 *
 * \return pointer to particle coordinates at time n-1
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE
inline cs_real_t *
coords_prev(cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.coords_prev(p_id);
}

CS_F_HOST_DEVICE
inline const cs_real_t *
coords_prev(const cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.coords_prev(p_id);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Access particle cell id at previous time step (n-1).
 *
 * \param[in, out] p_set  particle set reference
 * \param[in]      p_id   particle id
 *
 * \return reference to particle cell id at time n-1
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE
inline cs_lnum_t&
cell_id_prev(cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.cell_id_prev(p_id);
}

CS_F_HOST_DEVICE
inline cs_lnum_t
cell_id_prev(const cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.cell_id_prev(p_id);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get pointer to particle velocity at previous time step (n-1).
 *
 * \param[in, out] p_set  particle set reference
 * \param[in]      p_id   particle id
 *
 * \return pointer to particle velocity at time n-1
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE
inline cs_real_t *
velocity_prev(cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.velocity_prev(p_id);
}

CS_F_HOST_DEVICE
inline const cs_real_t *
velocity_prev(const cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.velocity_prev(p_id);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get pointer to fluid velocity seen at previous time step (n-1).
 *
 * \param[in, out] p_set  particle set reference
 * \param[in]      p_id   particle id
 *
 * \return pointer to fluid velocity seen at time n-1
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE
inline cs_real_t *
velocity_seen_prev(cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.velocity_seen_prev(p_id);
}

CS_F_HOST_DEVICE
inline const cs_real_t *
velocity_seen_prev(const cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.velocity_seen_prev(p_id);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Mass of a particle at time n-1.
 *
 * \param[in]  p_set  particle set
 * \param[in]  p_id   particle id
 *
 * \return reference to particle mass at time n-1
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE
inline cs_real_t &
mass_prev(cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.mass_prev(p_id);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Diameter of a particle at time n-1.
 *
 * \param[in]  p_set  particle set
 * \param[in]  p_id   particle id
 *
 * \return reference to particle diameter at time n-1
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE
inline cs_real_t &
diameter_prev(cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  return p_set.diameter_prev(p_id);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set particle coordinates (x, y, z).
 *
 * \param[in, out] p_set  particle set reference
 * \param[in]      p_id   particle id
 * \param[in]      c      coordinates array of 3 components
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE
inline void
set_coords(cs_lagr_particle_set_t &p_set, cs_lnum_t p_id, const cs_real_t c[3])
{
  p_set.set_coords(p_id, c);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set particle velocity (u, v, w).
 *
 * \param[in, out] p_set  particle set reference
 * \param[in]      p_id   particle id
 * \param[in]      v      velocity array of 3 components
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE
inline void
set_velocity(cs_lagr_particle_set_t  &p_set,
             cs_lnum_t                p_id,
             const cs_real_t          v[3])
{
  p_set.set_velocity(p_id, v);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set particle cell id.
 *
 * \param[in, out] p_set  particle set reference
 * \param[in]      p_id   particle id
 * \param[in]      c      cell id
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE
inline void
set_cell_id(cs_lagr_particle_set_t &p_set, cs_lnum_t p_id, cs_lnum_t c)
{
  p_set.set_cell_id(p_id, c);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Fill all attributes of a particle with zero.
 *
 * \param[in, out] p_set  particle set reference
 * \param[in]      p_id   particle id
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST
inline void
attributes_fill_zero(cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  p_set.attributes_fill_zero(p_id);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Copy current time step attributes to previous time step (n -> n-1).
 *
 * \param[in, out] p_set  particle set reference
 * \param[in]      p_id   particle id
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST
inline void
current_to_previous(cs_lagr_particle_set_t &p_set, cs_lnum_t p_id)
{
  p_set.current_to_previous(p_id);
}

} // namespace cs::lagr

#endif

/*=============================================================================
 * Global variables
 *============================================================================*/

/*! Names of particle attributes */

extern const char *cs_lagr_attribute_name[];

/*! Pointer to the main particle set */

extern cs_lagr_particle_set_t  *cs_glob_lagr_particle_set;

/*============================================================================
 * Public function prototypes for Fortran API
 *============================================================================*/

/*============================================================================
 * Public function prototypes
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Define particle map based on defined options.
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_particle_attr_initialize(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Return const pointer to the main particle attribute map structure.
 *
 * \return pointer to current particle attribute map, or NULL
 */
/*----------------------------------------------------------------------------*/

const cs_lagr_attribute_map_t *
cs_lagr_particle_get_attr_map(void);

/*----------------------------------------------------------------------------*/
/*!
 * Allocate main cs_lagr_particle_set_t structure.
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_particle_set_create(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Destroy main particle set and map if they exist.
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_particle_finalize(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Copy attributes from one particle to another
 *
 * The random value associated with the particle is modified.
 *
 * \param  dest  id (0-based) of destination particle
 * \param  src   id (0-based) of source particle
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_part_copy(cs_lnum_t  dest,
                  cs_lnum_t  src);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get data extents for a given particle attribute.
 *
 * For attributes not currently present, the displacement and data
 * size should be -1 and 0 respectively.
 *
 * \param[in]   p_set      associated particle set
 * \param[in]   time_id    associated time id (0: current, 1: previous)
 * \param[in]   attr       particle attribute
 * \param[out]  extents    size (in bytes) of particle structure, or NULL
 * \param[out]  size       size (in bytes) of attribute in particle structure,
 *                         or NULL
 * \param[out]  displ      displacement (in bytes) in particle structure,
 *                         or NULL
 * \param[out]  datatype   datatype of associated attribute, or NULL
 * \param[out]  count      number of type values associated with attribute,
 *                         or NULL
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_get_attr_info(const cs_lagr_particle_set_t  *p_set,
                      int                            time_id,
                      cs_lagr_attribute_t            attr,
                      size_t                        *extents,
                      size_t                        *size,
                      ptrdiff_t                     *displ,
                      cs_datatype_t                 *datatype,
                      int                           *count);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Check that query for a given particle attribute is valid.
 *
 * \param[in]   p_set                 associated particle set
 * \param[in]   attr                  attribute whose values are required
 * \param[in]   datatype              associated value type
 * \param[in]   stride                number of values per particle
 * \param[in]   component_id          if -1 : extract the whole attribute
 *                                    if >0 : id of the component to extract
 *
 * \return 0 in case of success, 1 in case of error
 */
/*----------------------------------------------------------------------------*/

int
cs_lagr_check_attr_query(const cs_lagr_particle_set_t  *p_set,
                         cs_lagr_attribute_t            attr,
                         cs_datatype_t                  datatype,
                         int                            stride,
                         int                            component_id);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Check if a particle attribute is in a valid range.
 *
 * If this is not the case, a fatal error is provoked.

 * \param[in]   attr       particle attribute
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_particle_attr_in_range(int  attr);

/*----------------------------------------------------------------------------
 * Return pointer to the main cs_lagr_particle_set_t structure.
 *
 * returns:
 *   pointer to current particle set, or NULL
 *----------------------------------------------------------------------------*/

cs_lagr_particle_set_t  *
cs_lagr_get_particle_set(void);

/*----------------------------------------------------------------------------
 * Return reference to the main cs_lagr_particle_set_t structure.
 *
 * returns:
 *   reference to current particle set, or NULL
 *----------------------------------------------------------------------------*/

#if defined(__cplusplus)
cs_lagr_particle_set_t&
cs_lagr_get_particle_set_ref(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get pointer to a current attribute of a given particle in a set.
 *
 * \param[in]  particle_set  pointer to particle set
 * \param[in]  particle_id   particle id
 * \param[in]  attr          requested attribute id
 *
 * \return    pointer to current attribute data
 */
/*----------------------------------------------------------------------------*/

[[deprecated("use the methods of cs_lagr_particle_set_t")]]
inline static void *
cs_lagr_particles_attr(cs_lagr_particle_set_t  *particle_set,
                       cs_lnum_t                particle_id,
                       cs_lagr_attribute_t      attr)
{
  assert(particle_set->p_am->count[0][attr] > 0);

  return   (unsigned char *)particle_set->p_buffer
         + particle_set->p_am->size[attr]*particle_id
         +   (size_t)particle_set->n_particles_max
           * particle_set->p_am->displ[0][attr];
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get const pointer to current attribute data
 *        of a given particle in a set.
 *
 * \param[in]  particle_set  pointer to particle set
 * \param[in]  particle_id   particle id
 * \param[in]  attr          requested attribute id
 *
 * \return    pointer to current attribute data
 */
/*----------------------------------------------------------------------------*/

[[deprecated("use the methods of cs_lagr_particle_set_t")]]
inline static const void *
cs_lagr_particles_attr_const(const cs_lagr_particle_set_t  *particle_set,
                             cs_lnum_t                      particle_id,
                             cs_lagr_attribute_t            attr)
{
  assert(particle_set->p_am->count[0][attr] > 0);

  return   particle_set->p_buffer
         + particle_set->p_am->size[attr]*particle_id
         +   (size_t)particle_set->n_particles_max
           * particle_set->p_am->displ[0][attr];
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get pointer to attribute data of a given particle in a set
 *        at a given time.
 *
 * \param[in]  particle_set  pointer to particle set
 * \param[in]  particle_id   particle id
 * \param[in]  time_id       0 for current, 1 for previous
 * \param[in]  attr          requested attribute id
 *
 * \return    pointer to attribute data at given time
 */
/*----------------------------------------------------------------------------*/

[[deprecated("use the methods of cs_lagr_particle_set_t")]]
inline static void *
cs_lagr_particles_attr_n(cs_lagr_particle_set_t  *particle_set,
                         cs_lnum_t                particle_id,
                         int                      time_id,
                         cs_lagr_attribute_t      attr)
{
  assert(particle_set->p_am->count[time_id][attr] > 0);

  return   particle_set->p_buffer
         + particle_set->p_am->size[attr]*particle_id
         +   (size_t)particle_set->n_particles_max
           * particle_set->p_am->displ[time_id][attr];
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get const pointer to attribute data of a given particle in a set
 *        at a given time.
 *
 * \param[in]  particle_set  pointer to particle set
 * \param[in]  particle_id   particle id
 * \param[in]  time_id       0 for current, 1 for previous
 * \param[in]  attr          requested attribute id
 *
 * \return    pointer to attribute data at given time
 */
/*----------------------------------------------------------------------------*/

[[deprecated("use the methods of cs_lagr_particle_set_t")]]
inline static const void *
cs_lagr_particles_attr_n_const(const cs_lagr_particle_set_t  *particle_set,
                               cs_lnum_t                      particle_id,
                               int                            time_id,
                               cs_lagr_attribute_t            attr)
{
  assert(particle_set->p_am->count[time_id][attr] > 0);

  return   particle_set->p_buffer
         + particle_set->p_am->size[attr]*particle_id
         +   (size_t)particle_set->n_particles_max
           * particle_set->p_am->displ[time_id][attr];
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get flag value with a selected mask for a given particle in a set.
 *
 * \param[in]  particle_set  pointer to particle set
 * \param[in]  particle_id   particle id
 * \param[in]  mask          requested attribute flag value
 *
 * \return  attribute value
 */
/*----------------------------------------------------------------------------*/

[[deprecated("use the methods of cs_lagr_particle_set_t")]]
inline static int
cs_lagr_particles_get_flag(const cs_lagr_particle_set_t  *particle_set,
                           cs_lnum_t                      particle_id,
                           int                            mask)
{
  int flag
    = *((const cs_lnum_t *)(  particle_set->p_buffer
                            +   particle_set->p_am->size[CS_LAGR_P_FLAG]
                              * particle_id
                            +   (size_t)particle_set->n_particles_max
                              * particle_set->p_am->displ[0][CS_LAGR_P_FLAG]));

  return (flag & mask);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set flag value with a selected mask for a given particle in a set.
 *
 * \param[in]  particle_set  pointer to particle set
 * \param[in]  particle_id   particle id
 * \param[in]  mask          attribute flag value to set
 */
/*----------------------------------------------------------------------------*/

[[deprecated("use the methods of cs_lagr_particle_set_t")]]
inline static void
cs_lagr_particles_set_flag(const cs_lagr_particle_set_t  *particle_set,
                           cs_lnum_t                      particle_id,
                           int                            mask)
{
  int flag
    = *((const cs_lnum_t *)(  particle_set->p_buffer
                            +   particle_set->p_am->size[CS_LAGR_P_FLAG]
                              * particle_id
                            +   (size_t)particle_set->n_particles_max
                              * particle_set->p_am->displ[0][CS_LAGR_P_FLAG]));

  flag = flag | mask;

  *((cs_lnum_t *)(  particle_set->p_buffer
                  +   particle_set->p_am->size[CS_LAGR_P_FLAG]
                    * particle_id
                  +   (size_t)particle_set->n_particles_max
                    * particle_set->p_am->displ[0][CS_LAGR_P_FLAG])) = flag;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Unset flag value with a selected mask for a given particle in a set.
 *
 * \param[in]  particle_set  pointer to particle set
 * \param[in]  particle_id   particle id
 * \param[in]  mask          attribute flag value to set
 */
/*----------------------------------------------------------------------------*/

[[deprecated("use the methods of cs_lagr_particle_set_t")]]
inline static void
cs_lagr_particles_unset_flag(const cs_lagr_particle_set_t  *particle_set,
                             cs_lnum_t                      particle_id,
                             int                            mask)
{
  int flag
    = *((const cs_lnum_t *)(  particle_set->p_buffer
                            +   particle_set->p_am->size[CS_LAGR_P_FLAG]
                              * particle_id
                            +   (size_t)particle_set->n_particles_max
                              * particle_set->p_am->displ[0][CS_LAGR_P_FLAG]));

  flag = (flag | mask) - mask;

  *((cs_lnum_t *)(  particle_set->p_buffer
                  +   particle_set->p_am->size[CS_LAGR_P_FLAG]
                    * particle_id
                  +   (size_t)particle_set->n_particles_max
                    * particle_set->p_am->displ[0][CS_LAGR_P_FLAG])) = flag;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get attribute value of type cs_lnum_t of a given particle in a set.
 *
 * \param[in]  particle_set  pointer to particle set
 * \param[in]  particle_id   particle id
 * \param[in]  attr          requested attribute id
 *
 * \return  attribute value
 */
/*----------------------------------------------------------------------------*/

[[deprecated("use the methods of cs_lagr_particle_set_t")]]
inline static cs_lnum_t
cs_lagr_particles_get_lnum(const cs_lagr_particle_set_t  *particle_set,
                           cs_lnum_t                      particle_id,
                           cs_lagr_attribute_t            attr)
{
  assert(particle_set->p_am->count[0][attr] > 0);

  return *((const cs_lnum_t *)(  particle_set->p_buffer
                               + particle_set->p_am->size[attr]*particle_id
                               +   (size_t)particle_set->n_particles_max
                                 * particle_set->p_am->displ[0][attr]));
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get attribute value of type cs_lnum_t of a given particle in a set
 *        at a given time.
 *
 * \param[in]  particle_set  pointer to particle set
 * \param[in]  particle_id   particle id
 * \param[in]  time_id       0 for current, 1 for previous
 * \param[in]  attr          requested attribute id
 *
 * \return  attribute value
 */
/*----------------------------------------------------------------------------*/

[[deprecated("use the methods of cs_lagr_particle_set_t")]]
inline static cs_lnum_t
cs_lagr_particles_get_lnum_n(const cs_lagr_particle_set_t  *particle_set,
                             cs_lnum_t                      particle_id,
                             int                            time_id,
                             cs_lagr_attribute_t            attr)
{
  assert(particle_set->p_am->count[time_id][attr] > 0);

  return *((const cs_lnum_t *)(  particle_set->p_buffer
                               + particle_set->p_am->size[attr]*particle_id
                               +   (size_t)particle_set->n_particles_max
                                 * particle_set->p_am->displ[time_id][attr]));
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set attribute value of type cs_lnum_t of a given particle in a set.
 *
 * \param[in, out]   particle_set  pointer to particle set
 * \param[in]        particle_id   particle id
 * \param[in]        attr          requested attribute id
 * \param[in]        value         value to assign
 */
/*----------------------------------------------------------------------------*/

[[deprecated("use the methods of cs_lagr_particle_set_t")]]
inline static void
cs_lagr_particles_set_lnum(cs_lagr_particle_set_t  *particle_set,
                           cs_lnum_t                particle_id,
                           cs_lagr_attribute_t      attr,
                           cs_lnum_t                value)
{
  assert(particle_set->p_am->count[0][attr] > 0);

  *((cs_lnum_t *)(  particle_set->p_buffer
                  + particle_set->p_am->size[attr]*particle_id
                  +   (size_t)particle_set->n_particles_max
                    * particle_set->p_am->displ[0][attr])) = value;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set attribute value of type cs_lnum_t of a given particle in a set
 *        at a given time.
 *
 * \param[in, out]   particle_set  pointer to particle set
 * \param[in]        particle_id   particle id
 * \param[in]        time_id       0 for current, 1 for previous
 * \param[in]        attr          requested attribute id
 * \param[in]        value         value to assign
 */
/*----------------------------------------------------------------------------*/

[[deprecated("use the methods of cs_lagr_particle_set_t")]]
inline static void
cs_lagr_particles_set_lnum_n(cs_lagr_particle_set_t  *particle_set,
                             cs_lnum_t                particle_id,
                             int                      time_id,
                             cs_lagr_attribute_t      attr,
                             cs_lnum_t                value)
{
  assert(particle_set->p_am->count[time_id][attr] > 0);

  *((cs_lnum_t *)(  particle_set->p_buffer
                  + particle_set->p_am->size[attr]*particle_id
                  +   (size_t)particle_set->n_particles_max
                    * particle_set->p_am->displ[time_id][attr])) = value;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get attribute value of type cs_gnum_t of a given particle in a set.
 *
 * \param[in]  particle_set  pointer to particle set
 * \param[in]  particle_id   particle id
 * \param[in]  attr          requested attribute id
 *
 * \return  attribute value
 */
/*----------------------------------------------------------------------------*/

[[deprecated("use the methods of cs_lagr_particle_set_t")]]
inline static cs_gnum_t
cs_lagr_particles_get_gnum(const cs_lagr_particle_set_t  *particle_set,
                           cs_lnum_t                      particle_id,
                           cs_lagr_attribute_t            attr)
{
  assert(particle_set->p_am->count[0][attr] > 0);

  return *((const cs_gnum_t *)(  particle_set->p_buffer
                               + particle_set->p_am->size[attr]*particle_id
                               +   (size_t)particle_set->n_particles_max
                                 * particle_set->p_am->displ[0][attr]));
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get attribute value of type cs_gnum_t of a given particle in a set
 *        at a given time.
 *
 * \param[in]  particle_set  pointer to particle set
 * \param[in]  particle_id   particle id
 * \param[in]  time_id       0 for current, 1 for previous
 * \param[in]  attr          requested attribute id
 *
 * \return  attribute value
 */
/*----------------------------------------------------------------------------*/

[[deprecated("use the methods of cs_lagr_particle_set_t")]]
inline static cs_gnum_t
cs_lagr_particles_get_gnum_n(const cs_lagr_particle_set_t  *particle_set,
                             cs_lnum_t                      particle_id,
                             int                            time_id,
                             cs_lagr_attribute_t            attr)
{
  assert(particle_set->p_am->count[time_id][attr] > 0);

  return *((const cs_gnum_t *)(  particle_set->p_buffer
                               + particle_set->p_am->size[attr]*particle_id
                               +   (size_t)particle_set->n_particles_max
                                 * particle_set->p_am->displ[time_id][attr]));
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set attribute value of type cs_gnum_t of a given particle in a set.
 *
 * \param[in, out]   particle_set  pointer to particle set
 * \param[in]        particle_id   particle id
 * \param[in]        attr          requested attribute id
 * \param[in]        value         value to assign
 */
/*----------------------------------------------------------------------------*/

[[deprecated("use the methods of cs_lagr_particle_set_t")]]
inline static void
cs_lagr_particles_set_gnum(cs_lagr_particle_set_t  *particle_set,
                           cs_lnum_t                particle_id,
                           cs_lagr_attribute_t      attr,
                           cs_gnum_t                value)
{
  assert(particle_set->p_am->count[0][attr] > 0);

  *((cs_gnum_t *)(  particle_set->p_buffer
                  + particle_set->p_am->size[attr]*particle_id
                  +   (size_t)particle_set->n_particles_max
                    * particle_set->p_am->displ[0][attr])) = value;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set attribute value of type cs_gnum_t of a given particle in a set
 *        at a given time.
 *
 * \param[in, out]   particle_set  pointer to particle set
 * \param[in]        particle_id   particle id
 * \param[in]        time_id       0 for current, 1 for previous
 * \param[in]        attr          requested attribute id
 * \param[in]        value         value to assign
 */
/*----------------------------------------------------------------------------*/

[[deprecated("use the methods of cs_lagr_particle_set_t")]]
inline static void
cs_lagr_particles_set_gnum_n(cs_lagr_particle_set_t  *particle_set,
                             cs_lnum_t                particle_id,
                             int                      time_id,
                             cs_lagr_attribute_t      attr,
                             cs_gnum_t                value)
{
  assert(particle_set->p_am->count[time_id][attr] > 0);

  *((cs_gnum_t *)(  particle_set->p_buffer
                  + particle_set->p_am->size[attr]*particle_id
                  +   (size_t)particle_set->n_particles_max
                    * particle_set->p_am->displ[time_id][attr])) = value;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get attribute value of type cs_real_t of a given particle in a set.
 *
 * \param[in]  particle_set  pointer to particle set
 * \param[in]  particle_id   particle id
 * \param[in]  attr          requested attribute id
 *
 * \return  attribute value
 */
/*----------------------------------------------------------------------------*/

[[deprecated("use the methods of cs_lagr_particle_set_t")]]
inline static cs_real_t
cs_lagr_particles_get_real(const cs_lagr_particle_set_t  *particle_set,
                           cs_lnum_t                      particle_id,
                           cs_lagr_attribute_t            attr)
{
  assert(particle_set->p_am->count[0][attr] > 0);

  return *((const cs_real_t *)(  particle_set->p_buffer
                               + particle_set->p_am->size[attr]*particle_id
                               +   (size_t)particle_set->n_particles_max
                                 * particle_set->p_am->displ[0][attr]));
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get attribute value of type cs_real_t of a given particle in a set
 *        at a given time.
 *
 * \param[in]  particle_set  pointer to particle set
 * \param[in]  particle_id   particle id
 * \param[in]  time_id       0 for current, 1 for previous
 * \param[in]  attr          requested attribute id
 *
 * \return  attribute value
 */
/*----------------------------------------------------------------------------*/

[[deprecated("use the methods of cs_lagr_particle_set_t")]]
inline static cs_real_t
cs_lagr_particles_get_real_n(const cs_lagr_particle_set_t  *particle_set,
                             cs_lnum_t                      particle_id,
                             int                            time_id,
                             cs_lagr_attribute_t            attr)
{
  assert(particle_set->p_am->count[time_id][attr] > 0);

  return *((const cs_real_t *)(  particle_set->p_buffer
                               + particle_set->p_am->size[attr]*particle_id
                               +   (size_t)particle_set->n_particles_max
                                 * particle_set->p_am->displ[time_id][attr]));
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set attribute value of type cs_real_t of a given particle in a set.
 *
 * \param[in, out]   particle_set  pointer to particle set
 * \param[in]        particle_id   particle id
 * \param[in]        attr          requested attribute id
 * \param[in]        value         value to assign
 */
/*----------------------------------------------------------------------------*/

[[deprecated("use the methods of cs_lagr_particle_set_t")]]
inline static void
cs_lagr_particles_set_real(cs_lagr_particle_set_t  *particle_set,
                           cs_lnum_t                particle_id,
                           cs_lagr_attribute_t      attr,
                           cs_real_t                value)
{
  assert(particle_set->p_am->count[0][attr] > 0);

  *((cs_real_t *)(  particle_set->p_buffer
                  + particle_set->p_am->size[attr]*particle_id
                  +   (size_t)particle_set->n_particles_max
                    * particle_set->p_am->displ[0][attr])) = value;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set attribute value of type cs_real_t of a given particle in a set
 *        at a given time.
 *
 * \param[in, out]   particle_set  pointer to particle set
 * \param[in]        particle_id   particle id
 * \param[in]        time_id       0 for current, 1 for previous
 * \param[in]        attr          requested attribute id
 * \param[in]        value         value to assign
 */
/*----------------------------------------------------------------------------*/

[[deprecated("use the methods of cs_lagr_particle_set_t")]]
inline static void
cs_lagr_particles_set_real_n(cs_lagr_particle_set_t  *particle_set,
                             cs_lnum_t                particle_id,
                             int                      time_id,
                             cs_lagr_attribute_t      attr,
                             cs_real_t                value)
{
  assert(particle_set->p_am->count[time_id][attr] > 0);

  *((cs_real_t *)(  particle_set->p_buffer
                  + particle_set->p_am->size[attr]*particle_id
                  +   (size_t)particle_set->n_particles_max
                    * particle_set->p_am->displ[time_id][attr])) = value;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Fill all attributes of a given particle with zero.
 *
 * \param[in, out]   p_set         pointer to particle set
 * \param[in]        p_id          particle id
 */
/*----------------------------------------------------------------------------*/

[[deprecated("use the methods of cs_lagr_particle_set_t")]]
inline static void
cs_lagr_particles_attributes_fill_zero(cs_lagr_particle_set_t  *p_set,//TODO C++ by ref
                                       cs_lnum_t                p_id)
{
  p_set->attributes_fill_zero(p_id);
}

/*----------------------------------------------------------------------------*/
/*----------------------------------------------------------------------------
 * Set reallocation factor for particle sets.
 *
 * This factor determines the multiplier used for reallocations when
 * the particle set's buffers are too small to handle the new number of
 * particles.
 *
 * parameters:
 *  f <-- reallocation size multiplier
 *----------------------------------------------------------------------------*/

void
cs_lagr_set_reallocation_factor(double f);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get global maximum number of particles.
 *
 * By default, the number is limited only by local \ref cs_lnum_t and global
 * \ref cs_gnum_t data representation limits.
 *
 * \return  global maximum number of particles
 */
/*----------------------------------------------------------------------------*/

unsigned long long
cs_lagr_get_n_g_particles_max(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set global maximum number of particles.
 *
 * By default, the number is limited only by local \ref cs_lnum_t and global
 * \ref cs_gnum_t data representation limits.
 *
 * \param[in]  n_g_particles_max  global maximum number of particles
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_set_n_g_particles_max(unsigned long long  n_g_particles_max);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Copy current attributes to previous attributes.
 *
 * \param[in, out]  p_set        associated particle set
 * \param[in]       p_id         id of particle
 */
/*----------------------------------------------------------------------------*/

[[deprecated("use the methods of cs_lagr_particle_set_t")]]
void
cs_lagr_particles_current_to_previous(cs_lagr_particle_set_t  &p_set,
                                      cs_lnum_t                p_id);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Prefetch an array in shared memory to the device, on the stream of
 *        the dispatch loops on particles (so that it is ordered before
 *        them).
 *
 * \param[in]  ptr   pointer to data to prefetch
 * \param[in]  size  number of bytes to prefetch
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_prefetch_h2d(const void  *ptr,
                     size_t       size);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Prefetch an array in shared memory to the host after the dispatch
 *        loops on particles, and wait for completion.
 *
 * \param[in]  ptr   pointer to data to prefetch
 * \param[in]  size  number of bytes to prefetch
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_prefetch_d2h(void    *ptr,
                     size_t   size);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Dump a cs_lagr_particle_set_t structure
 *
 * \param[in]  p_set  cs_lagr_particle_t structure to dump
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_particle_set_dump(const cs_lagr_particle_set_t  *p_set);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Dump attributes of a single particle.
 *
 * \param[in]  p_set  cs_lagr_particle_t structure containing the particle
 * \param[in]  p_id   particle index/ID
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_particle_dump(const cs_lagr_particle_set_t  *p_set,
                      cs_lnum_t                      p_id);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set number of user particle variables.
 *
 * \param[in]  n_user_variables  number of user variables
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_set_n_user_variables(int  n_user_variables);

/*----------------------------------------------------------------------------*/

/*============================================================================
 * Public C++ templates
 *============================================================================*/

template <typename T>
[[deprecated("use the methods of cs_lagr_particle_set_t")]]
T *
cs_lagr_particles_attr_get_ptr(cs_lagr_particle_set_t  *particle_set,
                               cs_lnum_t                particle_id,
                               cs_lagr_attribute_t      attr)
{
  assert(particle_set->p_am->count[0][attr] > 0);

  return   (T *)( particle_set->p_buffer
                           + particle_set->p_am->size[attr]*particle_id
                           +   (size_t)particle_set->n_particles_max
                             * particle_set->p_am->displ[0][attr]);
}

template <typename T>
[[deprecated("use the methods of cs_lagr_particle_set_t")]]
const T *
cs_lagr_particles_attr_get_const_ptr(const cs_lagr_particle_set_t  *particle_set,
                                     cs_lnum_t                      particle_id,
                                     cs_lagr_attribute_t            attr)
{
  assert(particle_set->p_am->count[0][attr] > 0);

  return   (const T *)( particle_set->p_buffer
                                 + particle_set->p_am->size[attr]*particle_id
                                 +   (size_t)particle_set->n_particles_max
                                   * particle_set->p_am->displ[0][attr]);
}

template <typename T>
[[deprecated("use the methods of cs_lagr_particle_set_t")]]
T *
cs_lagr_particles_attr_n_get_ptr(cs_lagr_particle_set_t  *particle_set,
                                 cs_lnum_t                particle_id,
                                 int                      time_id,
                                 cs_lagr_attribute_t      attr)
{
  assert(particle_set->p_am->count[time_id][attr] > 0);

  return (T *)( particle_set->p_buffer
                         + particle_set->p_am->size[attr]*particle_id
                         +   (size_t)particle_set->n_particles_max
                           * particle_set->p_am->displ[time_id][attr]);
}

template <typename T>
[[deprecated("use the methods of cs_lagr_particle_set_t")]]
const T *
cs_lagr_particles_attr_n_get_const_ptr(const cs_lagr_particle_set_t *particle_set,
                                       cs_lnum_t                     particle_id,
                                       int                           time_id,
                                       cs_lagr_attribute_t           attr)
{
  assert(particle_set->p_am->count[time_id][attr] > 0);

  return (const T *)( particle_set->p_buffer
                               + particle_set->p_am->size[attr]*particle_id
                               +   (size_t)particle_set->n_particles_max
                                 * particle_set->p_am->displ[time_id][attr]);
}

template <typename T>
[[deprecated("use the methods of cs_lagr_particle_set_t")]]
T
cs_lagr_particles_attr_get_val(const cs_lagr_particle_set_t  *particle_set,
                               cs_lnum_t                      particle_id,
                               cs_lagr_attribute_t            attr)
{
  assert(particle_set->p_am->count[0][attr] > 0);

  return *(T *)( particle_set->p_buffer
                         + particle_set->p_am->size[attr]*particle_id
                         +   (size_t)particle_set->n_particles_max
                           * particle_set->p_am->displ[0][attr]);
}

template <typename T>
[[deprecated("use the methods of cs_lagr_particle_set_t")]]
void
cs_lagr_particles_attr_set_val(cs_lagr_particle_set_t  *particle_set,
                               cs_lnum_t                particle_id,
                               cs_lagr_attribute_t      attr,
                               T                        value)
{
  assert(particle_set->p_am->count[0][attr] > 0);

  *(T *)( particle_set->p_buffer
                  + particle_set->p_am->size[attr]*particle_id
                  +   (size_t)particle_set->n_particles_max
                    * particle_set->p_am->displ[0][attr]) = value;
}

template <typename T>
[[deprecated("use the methods of cs_lagr_particle_set_t")]]
T
cs_lagr_particles_attr_n_get_val(const cs_lagr_particle_set_t  *particle_set,
                                 cs_lnum_t                      particle_id,
                                 int                            time_id,
                                 cs_lagr_attribute_t            attr)
{
  assert(particle_set->p_am->count[time_id][attr] > 0);

  return *(T *)( particle_set->p_buffer
                         + particle_set->p_am->size[attr]*particle_id
                         +   (size_t)particle_set->n_particles_max
                           * particle_set->p_am->displ[time_id][attr]);
}

template <typename T>
[[deprecated("use the methods of cs_lagr_particle_set_t")]]
void
cs_lagr_particles_attr_n_set_val(cs_lagr_particle_set_t  *particle_set,
                                 cs_lnum_t                particle_id,
                                 int                      time_id,
                                 cs_lagr_attribute_t      attr,
                                 T                        value)
{
  assert(particle_set->p_am->count[time_id][attr] > 0);

  *(T *)( particle_set->p_buffer
        + particle_set->p_am->size[attr]*particle_id
        +   (size_t)particle_set->n_particles_max
          * particle_set->p_am->displ[time_id][attr]) = value;
}

#endif

/*----------------------------------------------------------------------------*/

#endif /* CS_LAGR_PARTICLE_H */
