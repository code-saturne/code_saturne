/*============================================================================
 * Radiation solver operations.
 *============================================================================*/

/* This file is part of code_saturne, a general-purpose CFD tool.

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
  Street, Fifth Floor, Boston, MA 02110-1301, USA. */

/*----------------------------------------------------------------------------*/

#include "base/cs_defs.h"

/*----------------------------------------------------------------------------
 * Standard C library headers
 *----------------------------------------------------------------------------*/

#include <assert.h>
#include <errno.h>
#include <stdio.h>
#include <stdarg.h>
#include <string.h>
#include <math.h>
#include <float.h>

#if defined(HAVE_MPI)
#include <mpi.h>
#endif

/*----------------------------------------------------------------------------
 *  Local headers
 *----------------------------------------------------------------------------*/

#include "bft/bft_error.h"
#include "bft/bft_printf.h"

#include "base/cs_boundary_zone.h"
#include "base/cs_log.h"
#include "base/cs_mem.h"
#include "mesh/cs_mesh.h"
#include "mesh/cs_mesh_quantities.h"
#include "base/cs_parall.h"
#include "base/cs_parameters.h"
#include "alge/cs_sles.h"
#include "alge/cs_sles_it.h"
#include "base/cs_timer.h"

#include "rayt/cs_rad_transfer_adf_models.h"

/*----------------------------------------------------------------------------
 *  Header for the current file
 *----------------------------------------------------------------------------*/

#include "rayt/cs_rad_transfer.h"

/*=============================================================================
 * Additional Doxygen documentation
 *============================================================================*/

/*! \file  cs_rad_transfer.cpp
           Radiation solver operations.
*/

/*----------------------------------------------------------------------------*/

/*!

  \struct cs_rad_transfer_params_t

  \brief Structure containing the radiation module parameters.

 \var  cs_rad_transfer_params_t::nrphas
        Phase which radiates (bulk by default, but may be coal class or fuel
        droplets phase).
  \var  cs_rad_transfer_params_t::iimpar
        Verbosity level in the log concerning the calculation of
        the wall temperatures:
        - 0: no display
        - 1: standard
        - 2: complete
  \var  cs_rad_transfer_params_t::verbosity
        Verbosity level in the log concerning the calculation of
        the radiative transfer equation:
        - 0: no display
        - 1: standard
        - 2: complete
  \var  cs_rad_transfer_params_t::imgrey
        When gas or coal combustion is activated, \ref imgrey indicates whether
        the absorption coefficient shall be calculated "automatically" (=1)
        using Modak's model or read from the data file (=0).
  \var  cs_rad_transfer_params_t::imoadf
        ADF model:
        - 0 no ADF model
        - 1 ADF model with 8 intervals of wave length
        - 2 ADF model with 50 intervals of wave length
  \var  cs_rad_transfer_params_t::iwrp1t
        P1 model transparency warnings counter.
  \var  cs_rad_transfer_params_t::imfsck
        FSCK model:
        - 0 no FSCK model
        - 1 FSCK model activated
  \var  cs_rad_transfer_params_t::imrcfsk
        RCFSK model:
        - 0 no RCFSK model
        - 1 RCFSK model activated
  \var  cs_rad_transfer_params_t::xnp1mx
        For the P-1 model, percentage of cells for which we allow the optical
        thickness to exceed unity, although this should be avoided.
        (more precisely, where \f$ KL \f$ is lower than 1, where \f$ K \f$ is
        the absorption coefficient of the medium and \f$ L \f$ is a
        characteristic length of the domain).
  \var  cs_rad_transfer_params_t::idiver
        Indicates the method used to calculate the radiative source term:
        - -1: no renormalization
        - 0: semi-analytic calculation (compulsory with transparent media)
        - 1: conservative calculation (divergence of the upwind face fluxes
        of the DOM; default for the atmospheric radiation)
        - 2: semi-analytic calculation corrected in order to be globally
        conservative\n
        Options 1 and 2 are not available with the P-1 model (reset to 0).
  \var  cs_rad_transfer_params_t::i_quadrature
        Index of the quadrature and number of directions for a single octant.\n
        Sn quadrature (n(n+2) directions)
        - 1: S4 (24 directions)
        - 2: S6 (48 directions)
        - 3: S8 (80 directions)\n
        Tn quadrature (8n^2 directions)
        - 4: T2 (32 directions)
        - 5: T4 (128 directions)
        - 6: Tn (8*ndirec^2 directions)
        - 7: 120 directions (LC11)
        - 8: 48 directions (DCT020-2468)
  \var  cs_rad_transfer_params_t::ndirec
        Number of directions for the angular discretisation of the radiation
        propagation with the DOM model.\n
        No other possible value, because of the way the directions are calculated.\n
        The calculation with 32 directions may break the symmetry of physically
        axi-symmetric cases (but the cost in CPU time is much lower than with
        128 directions).\n
        Useful if and only if the radiation module is activated with the DOM method.
  \var  cs_rad_transfer_params_t::ndirs
        For the Tn quadrature, \ref ndirec squared
  \var  cs_rad_transfer_params_t::vect_s
        Direction vectors of angular values of the quadrature sx, sy, sz.
  \var  cs_rad_transfer_params_t::angsol
        Weight of the solid angle.
  \var  cs_rad_transfer_params_t::restart
        Indicates whether the radiation variables should be initialized or
        read from a restart file.
  \var  cs_rad_transfer_params_t::nwsgg
        Spectral radiation models (ADF and FSCK).\n
        Number of ETRs to solve.
  \var  cs_rad_transfer_params_t::wq
        Weights of the Gaussian quadrature
  \var  cs_rad_transfer_params_t::itpimp
        \deprecated See CS_BOUNDARY_RAD_WALL_GRAY.
  \var  cs_rad_transfer_params_t::ipgrno
        \deprecated See CS_BOUNDARY_RAD_WALL_GRAY_EXTERIOR_T.
  \var  cs_rad_transfer_params_t::iprefl
        \deprecated See CS_BOUNDARY_RAD_WALL_REFL_EXTERIOR_T.
  \var  cs_rad_transfer_params_t::ifgrno
        \deprecated See CS_BOUNDARY_RAD_WALL_GRAY_COND_FLUX.
  \var  cs_rad_transfer_params_t::ifrefl
        \deprecated see CS_BOUNDARY_RAD_WALL_REFL_COND_FLUX.
  \var  cs_rad_transfer_params_t::itpt1d
        See CS_BOUNDARY_RAD_WALL_GRAY_1D_T
  \var  cs_rad_transfer_params_t::ifinfe
        Modeling of an infinite extrusion for open boundaries.
  \var  cs_rad_transfer_params_t::time_control
        Determines at which time steps the variables are updated
        Also, in order to have proper initialization of the variables,
        the radiation module should always be called at
        the first time step of a calculation (restart or not).
  \var  cs_rad_transfer_params_t::save_radiance_dir
        False by default (true for atmo), if activated, the radiance field
        is savec by direction and therefore it is solved by increment
        (solving is simplified).
  \var  cs_rad_transfer_params_t::atmo_3d_diagnostic
        False by default. If activated with the atmospheric 3D radiation
        and the 1D radiative model, the 3D model is solved as a diagnostic
        (for comparison with the 1D model): the thermal scalar and the
        ground model use the radiative source terms and fluxes of the
        1D model.
  \var  cs_rad_transfer_params_t::exp_scheme
        False by default (true for atmo). If activated, the extinction and
        the volume sources of each direction are multiplied by
        (exp(tau) - 1) / tau, with tau = ck V / A_out the optical thickness
        of the cell along the direction (A_out: outgoing projected area),
        so that the upwind scheme gives the exponential transmission across
        a cell. The cell value is then the outgoing radiance, so the scheme
        is not applied to the atmospheric diffuse solar bands, whose
        scattering source couples the directions. For the atmospheric
        radiation (plane-parallel assumption), A_out = |s.g| H_c, with
        H_c = 1/2 sum_f |n_f.g| S_f the horizontal projected area of the
        cell (g: unit gravity vector), so that the transmission of a
        horizontally homogeneous layer is exact whatever the shape of the
        cells. When active at the creation of the radiance fields, their
        linear solver precision (epsilo) is set to 1e-12, the scaled rows of
        optically thick cells dominating the normalization of the residual
        (to be set by the user if the scheme is activated afterwards).

*/

/*----------------------------------------------------------------------------*/

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*=============================================================================
 * Local Macro Definitions
 *============================================================================*/

/*=============================================================================
 * Local type definitions
 *============================================================================*/

/*=============================================================================
 * Local static variables
 *============================================================================*/

namespace cs {
namespace rad {

/* ids used for modular definition of fields needed in the radiation solver */

/*! temperature field id */
static int _temp_f_id = -1;

/*! boundary temperature field id */
static int _b_temp_f_id = -1;

/*! water vapor field id */
static int _h2o_f_id = -1;

/*! CO2 field id */
static int _co2_f_id = -1;

/*! gaseous density field id */
static int _rho_f_id = -1;

/*! droplets temperature field id */
static int _droplets_temp_f_id = -1;

/*! droplets diameter field id */
static int _droplets_diam_f_id = -1;

/*! droplets fraction field id */
static int _droplets_frac_f_id = -1;
}
}

/*============================================================================
 * Global variables
 *============================================================================*/

/*! Model name */
const char *cs_rad_transfer_model_name[] = {
  N_("<none>"),
  N_("DOM (Discrete Ordinates Method)"),
  N_("P-1")};

/*! Quadrature name */
const char *cs_rad_transfer_quadrature_name[] = {
  "",
  "S4 (24 directions)",
  "S6 (48 directions)",
  "S8 (80 directions)",
  "T2 (32 directions)",
  "T4 (128 directions)",
  "TN (8*ndirec^2 directions)",
  "LC11",
  "DCT020_2468"};

cs_rad_transfer_params_t _rt_params = {
  .type = CS_RAD_TRANSFER_NONE,
  .nrphas = 1,
  .iimpar = 1,
  .verbosity = 0,
  .imgrey = 0,
  .imoadf = 0,
  .iwrp1t = 0,
  .imfsck = 0,
  .imrcfsk = 0,
  .immadfs = 0,
  .xnp1mx = 10.,
  .idiver = -1,
  .i_quadrature = 1,
  .ndirec = 3,
  .ndirs = 0,
  .vect_s = nullptr,
  .angsol = nullptr,
  .restart = 0,
  .nwsgg = 1,
  .wq = nullptr,
  .itpimp = CS_BOUNDARY_RAD_WALL_GRAY,
  .ipgrno = CS_BOUNDARY_RAD_WALL_GRAY_EXTERIOR_T,
  .iprefl = CS_BOUNDARY_RAD_WALL_REFL_EXTERIOR_T,
  .ifgrno = CS_BOUNDARY_RAD_WALL_GRAY_COND_FLUX,
  .ifrefl = CS_BOUNDARY_RAD_WALL_REFL_COND_FLUX,
  .itpt1d = CS_BOUNDARY_RAD_WALL_GRAY_1D_T,
  .ifinfe = 5,
  .atmo_model = CS_RAD_ATMO_3D_NONE,
  .atmo_dr_id = -1,
  .atmo_dr_o3_id = -1,
  .atmo_df_id = -1,
  .atmo_df_o3_id = -1,
  .atmo_ir_id = -1,
  .dispersion = false,
  .dispersion_coeff = 1.,
  .save_radiance_dir = false,
  .atmo_3d_diagnostic = false,
  .exp_scheme = false,
  .time_control = cs_time_control_t(-1, -1, 1, true, true)
};

cs_rad_transfer_params_t *cs_glob_rad_transfer_params = &_rt_params;

/*============================================================================
 * Prototypes for functions intended for use only by Fortran wrappers.
 * (descriptions follow, with function bodies).
 *============================================================================*/

extern "C" void
cs_rad_transfer_get_pointers(int  **p_rad_atmo_model);

/*============================================================================
 * Fortran wrapper function definitions
 *============================================================================*/

extern "C" void
cs_rad_transfer_get_pointers(int  **p_rad_atmo_model)
{
  *p_rad_atmo_model = &_rt_params.atmo_model;
}

/*============================================================================
 * Private function definitions
 *============================================================================*/

/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*=============================================================================
 * Public function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Finalize radiative transfer module.
 */
/*----------------------------------------------------------------------------*/

void
cs_rad_transfer_finalize(void)
{
  CS_FREE(_rt_params.vect_s);
  CS_FREE(_rt_params.angsol);
  CS_FREE(_rt_params.wq);

  /* Ensure ADF arrays are freed*/
  cs_rad_transfer_adf_finalize();
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Is time step for radiative transfer active?
 *
 * \return  true if active, false otherwise.
 */
/*----------------------------------------------------------------------------*/

bool
cs_rad_time_is_active(void)
{
  cs_rad_transfer_params_t *rt_params = cs_glob_rad_transfer_params;
  const cs_time_step_t *ts = cs_glob_time_step;
  return cs_time_control_is_active(&(rt_params->time_control), ts);
}

/*----------------------------------------------------------------------------*/
/*----------------------------------------------------------------------------*/

namespace cs {
namespace rad {

/*--------------------------------------------------------------------------*/
/*!
 * \brief Is the radiation solver module activated ?
 *
 * \return true if activated, false otherwise
 */
/*--------------------------------------------------------------------------*/

bool
is_active()
{
  return (_rt_params.type > CS_RAD_TRANSFER_NONE);
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Getter function for gaseous temperature field id
 *
 * \return gaseous temperature field id
 */
/*--------------------------------------------------------------------------*/

int
get_temp_id()
{
  return _temp_f_id;
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Setter function for gaseous temperature field id
 */
/*--------------------------------------------------------------------------*/

void
set_temp_id
(
  int new_id /*!<[in] field id value */
)
{
  _temp_f_id = new_id;
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Getter function for boundary temperature field id
 *
 * \return boundary temperature field id
 */
/*--------------------------------------------------------------------------*/

int
get_b_temp_id()
{
  return _b_temp_f_id;
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Setter function for boundary temperature field id
 */
/*--------------------------------------------------------------------------*/

void
set_b_temp_id
(
  int new_id /*!<[in] field id value */
)
{
  _b_temp_f_id = new_id;
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Getter function for water vapor (H2O) field id
 *
 * \return water vapor (H2O) field id
 */
/*--------------------------------------------------------------------------*/

int
get_h2o_id()
{
  return _h2o_f_id;
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Setter function for water vapor (H2O) field id
 */
/*--------------------------------------------------------------------------*/

void
set_h2o_id
(
  int new_id /*!<[in] field id value */
)
{
  _h2o_f_id = new_id;
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Getter function for CO2 field id
 *
 * \return CO2 field id
 */
/*--------------------------------------------------------------------------*/

int
get_co2_id()
{
  return _co2_f_id;
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Setter function for CO2 field id
 */
/*--------------------------------------------------------------------------*/

void
set_co2_id
(
  int new_id /*!<[in] field id value */
)
{
  _co2_f_id = new_id;
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Getter function for gaseous density field id
 *
 * \return gaseous density field id
 */
/*--------------------------------------------------------------------------*/

int
get_rho_id()
{
  return _rho_f_id;
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Setter function for gaseous density field id
 */
/*--------------------------------------------------------------------------*/

void
set_rho_id
(
  int new_id /*!<[in] field id value */
)
{
  _rho_f_id = new_id;
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Getter function for droplets temperature field id
 *
 * \return droplets temperature field id
 */
/*--------------------------------------------------------------------------*/

int
get_drop_temp_id()
{
  return _droplets_temp_f_id;
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Setter function for droplets temperature field id
 */
/*--------------------------------------------------------------------------*/

void
set_drop_temp_id
(
  int new_id /*!<[in] field id value */
)
{
  _droplets_temp_f_id = new_id;
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Getter function for droplets fraction field id
 *
 * \return droplets fraction field id
 */
/*--------------------------------------------------------------------------*/

int
get_drop_frac_id()
{
  return _droplets_frac_f_id;
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Setter function for droplets fraction field id
 */
/*--------------------------------------------------------------------------*/

void
set_drop_frac_id
(
  int new_id /*!<[in] field id value */
)
{
  _droplets_frac_f_id = new_id;
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Getter function for droplets diameter field id
 *
 * \return droplets diameter field id
 */
/*--------------------------------------------------------------------------*/

int
get_drop_diam_id()
{
  return _droplets_diam_f_id;
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Setter function for droplets diameter field id
 */
/*--------------------------------------------------------------------------*/

void
set_drop_diam_id
(
  int new_id /*!<[in] field id value */
)
{
  _droplets_diam_f_id = new_id;
}

} /* namespace rad */
} /* namespace cs */
/*----------------------------------------------------------------------------*/
