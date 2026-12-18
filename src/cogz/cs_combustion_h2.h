#ifndef __COMBUSTION_H2__H__
#define __COMBUSTION_H2__H__

/*----------------------------------------------------------------------------*/

/* VERS */

/*
  This file is part of code_saturne, a general-purpose CFD tool.

  Copyright (C) 1998-2023 EDF S.A.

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
#include "base/cs_array.h"
#include "base/cs_field.h"

/*----------------------------------------------------------------------------*/

namespace cs {

namespace comb_h2 {

/*============================================================================
 * Types definitions
 *============================================================================*/

/*!
 * \brief Enum definitions for the different models.
 */

enum class model_type {
  Undefined, /*!< Undefined */
  EBU,       /*!< EBU model */
  TFC        /*!< TFC model */
};

/*============================================================================
 * class definitions
 *============================================================================*/

/*--------------------------------------------------------------------------*/
/*!
 * \brief H2 combustion model class
 */
/*--------------------------------------------------------------------------*/

class model {
public:

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Constructor
   */
  /*--------------------------------------------------------------------------*/

  model() = default;

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Destructor
   */
  /*--------------------------------------------------------------------------*/

  ~model() = default;

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Initialize arrays
   */
  /*--------------------------------------------------------------------------*/
  CS_F_HOST
  void
  init(void);

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Free all internal arrays
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  void
  clear()
  {
    _varc.clear();
    _burn.clear();
    _front.clear();
    _y0.clear();
    _yvap0.clear();
    _T0.clear();
    _dmh2dt.clear();
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Set model choice (EBU or TFC)
   */
  /*--------------------------------------------------------------------------*/
  CS_F_HOST
  void
  set_model_choice
  (
    model_type choice /*!<[in] Combustion model to use */
  )
  {
    _model_choice = choice;
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Activate the H2 model
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  void
  activate()
  { _activated = true; }

  // ---------------------------------------------------------------------------
  // Accessors
  // ---------------------------------------------------------------------------

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Is the H2 model activated ?
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  bool
  activated() const
  {
    return _activated;
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Has the H2 model been initialized ?
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  bool
  initialized() const
  {
    return _initialized;
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Get the combustion model which is used
   *
   * \return Enum value corresponding to activated combustion model
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  model_type
  model_choice() const
  { return _model_choice; }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Get view of H2 fraction
   *
   * \return cs_span<cs_real_t>
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  cs_span<cs_real_t>
  get_y_h2_view(void)
  {
    return cs_field(_h2_f_id)->get_val_s();
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Get view of vapor mass fraction
   *
   * \return cs_span<cs_real_t>
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  cs_span<cs_real_t>
  get_y_vap_view(void)
  {
    return cs_field(_yvap_f_id)->get_val_s();
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Get view of burnt/unburnt flag array
   *
   * \return cs_span<int>
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  cs_span<int>
  burn()
  {
    return _burn.view_1d();
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Get view of flame front tag array
   *
   * \return cs_span<int>
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  cs_span<int>
  front()
  {
    return _front.view_1d();
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Get view of varc
   *
   * \return cs_span<cs_real_t>
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  cs_span<cs_real_t>
  varc()
  {
    return _varc.view_1d();
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Get y0 values array view
   *
   * \return cs_span<cs_real_t>
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  cs_span<cs_real_t>
  y0()
  {
    return _y0.view_1d();
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Get y_vap0 values array view
   *
   * \return cs_span<cs_real_t>
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  cs_span<cs_real_t>
  y_vap0()
  {
    return _yvap0.view_1d();
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Get T0 values array view
   *
   * \return cs_span<cs_real_t>
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  cs_span<cs_real_t>
  T0()
  {
    return _T0.view_1d();
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Get reaction source term values array view
   *
   * \return cs_span<cs_real_t>
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  cs_span<cs_real_t>
  dmh2dt()
  {
    return _dmh2dt.view_1d();
  }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Get field id of the H2 mass fraction
   *
   * \return field id (int)
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  int
  h2_f_id() const
  { return _h2_f_id; }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Get field id of the water vapor mass fraction
   *
   * \return field id (int)
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  int
  y_vap_f_id() const
  { return _yvap_f_id; }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Get field id of the O2 mass fraction
   *
   * \return field id (int)
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  int
  o2_f_id() const
  { return _o2_f_id; }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Set field id of the H2 mass fraction
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  void
  set_h2_f_id
  (
    int new_id /*!<[in] field id to set */
  )
  { _h2_f_id = new_id; }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Set field id of the water vapor mass fraction
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  void
  set_y_vap_f_id
  (
    int new_id /*!<[in] field id to set */
  )
  { _yvap_f_id = new_id; }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Set field id of the O2 mass fraction
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  void
  set_o2_f_id
  (
    int new_id /*!<[in] field id to set */
  )
  { _o2_f_id = new_id; }

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief  Tag cells which are within the flame front
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  void
  tag_flame_front_cells(void);

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Compute reaction source term
   */
  /*--------------------------------------------------------------------------*/

  CS_F_HOST
  void compute_source_terms
  (
    cs_real_t xc,
    cs_real_t yc,
    cs_real_t zc,
    cs_real_t radius
  );

 // ----------------------------------------------------------------------------
 // Private members
 // ----------------------------------------------------------------------------

private:
  bool _activated {false};
  bool _initialized {false};
  model_type _model_choice {model_type::Undefined};
  int _h2_f_id {-1};
  int _yvap_f_id {-1};
  int _o2_f_id {-1};
  cs_array<int> _burn;
  cs_array<int> _front;
  cs_array<cs_real_t> _varc;
  cs_array<cs_real_t> _y0;
  cs_array<cs_real_t> _yvap0;
  cs_array<cs_real_t> _T0;
  cs_array<cs_real_t> _dmh2dt;
};

/*============================================================================
 * Public function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief variable allocation and initialization
 */
/*----------------------------------------------------------------------------*/

void
init(void);

/*--------------------------------------------------------------------------*/
/*!
 * \brief Free all allocated structures
 */
/*--------------------------------------------------------------------------*/

void
finalize(void);

/*--------------------------------------------------------------------------*/
/*!
 * \brief Activate H2 combustion model
 */
/*--------------------------------------------------------------------------*/

void
activate(void);

/*--------------------------------------------------------------------------*/
/*!
 * \brief Check if H2 combustion model is active
 *
 * \return true if activated, false otherwise
 */
/*--------------------------------------------------------------------------*/

bool
is_active(void);

/*--------------------------------------------------------------------------*/
/*!
 * \brief Set id for h2 concentration field
 */
/*--------------------------------------------------------------------------*/

void
set_h2_f_id
(
  int new_id /*!<[in] field id to set */
);

/*--------------------------------------------------------------------------*/
/*!
 * \brief Set id for water vapor concentration field
 */
/*--------------------------------------------------------------------------*/

void
set_y_vap_f_id
(
  int new_id /*!<[in] field id to set */
);

/*--------------------------------------------------------------------------*/
/*!
 * \brief Set id for o2 concentration field
 */
/*--------------------------------------------------------------------------*/

void
set_o2_f_id
(
  int new_id /*!<[in] field id to set */
);

/*--------------------------------------------------------------------------*/
/*!
 * \brief Set model to use (TFC or EBU)
 */
/*--------------------------------------------------------------------------*/

void
set_model_choice
(
  model_type model_choice /*!<[in] Model choice */
);

/*--------------------------------------------------------------------------*/
/*!
 * \brief Compute source terms
 */
/*--------------------------------------------------------------------------*/

void
compute_source_terms
(
  cs_real_t xc,    /*!<[in] Center x coordinate */
  cs_real_t yc,    /*!<[in] Center y coordinate */
  cs_real_t zc,    /*!<[in] Center z coordinate */
  cs_real_t radius /*!<[in] sphere radius */
);

/*--------------------------------------------------------------------------*/
/*!
 * \brief Get array of compute source terms
 *
 * \return cs_span<cs_real_t> containing values of source term
 */
/*--------------------------------------------------------------------------*/

cs_span<cs_real_t>
get_dmh2dt(void);

/*--------------------------------------------------------------------------*/
/*!
 * \brief Get reference of h2 combustion model
 *
 * \return Reference to the class object
 */
/*--------------------------------------------------------------------------*/

CS_F_HOST
model&
get_model(void);

} /* namespace comb_h2 */
} /* namespace cs */

#endif /* __COMBUSTION_H2__H__ */
