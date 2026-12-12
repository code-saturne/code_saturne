/*============================================================================
 * Specific laws for air properties (temperature, enthalpy)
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
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/*----------------------------------------------------------------------------
 * Local headers
 *----------------------------------------------------------------------------*/

#include "base/cs_base.h"
#include "base/cs_math.h"
#include "base/cs_mem.h"
#include "base/cs_physical_constants.h"

#include "atmo/cs_atmo.h"

/*----------------------------------------------------------------------------
 *  Header for the current file
 *----------------------------------------------------------------------------*/

#include "atmo/cs_air_props.h"

/*----------------------------------------------------------------------------*/

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*============================================================================
 * Static global variables
 *============================================================================*/

/* main physical constants structure and associated pointer */

static cs_air_fluid_props_t _props = {
  .humidity0 = 0.,
  .cp_a = 1006.,
  .cp_v = 1877.196, /* 1.866 * cp_a */
  .cp_l = 4217.8,
  .hv0 = 2501600.0,
  .rho_l = 998.360,
  .lambda_h = 0.0242,
  .lambda_l = 0.006,
  .droplet_diam = 5.0e-3,
  .molar_mass_dry_air = 28.9647e-3,
  .molmass_rat = 0.621973644, /* 18.01528 / 28.9647 (usual value 0.622) */
  .sigma = 0.073 /* Usual value for air / water surface tension */
};

/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*============================================================================
 *  Global variables
 *============================================================================*/

cs_air_fluid_props_t *cs_glob_air_props = &_props;

/*============================================================================
 * Prototypes for functions intended for use only by Fortran wrappers.
 * (descriptions follow, with function bodies).
 *============================================================================*/

extern "C" void
cs_air_glob_properties_get_pointers(double  **cp_a,
                                    double  **cp_v);

/*============================================================================
 *  Public functions for Fortran API
 *============================================================================*/

extern "C" void
cs_air_glob_properties_get_pointers(double  **cp_a,
                                    double  **cp_v)
{
  *cp_a         = &(_props.cp_a);
  *cp_v         = &(_props.cp_v);
}

/*============================================================================
 * Public function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Calculation water mass enthalpy
 *
 * \return Liquid water mass enthalpy
 *
 * \param[in]     t_l          water temperature in Celsius degree
 */
/*----------------------------------------------------------------------------*/

cs_real_t
cs_air_h_l(cs_real_t  t_l)
{
  return cs_air_h_l(*cs_glob_air_props, t_l);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Calculation water vapor mass enthalpy
 *
 * \return water vapor mass enthalpy
 *
 * \param[in]     t_vap          water vapor temperature in Celsius
 */
/*----------------------------------------------------------------------------*/

cs_real_t
cs_air_hvap(cs_real_t  t_vap)
{
  return cs_air_hvap(*cs_glob_air_props, t_vap);
}


/*----------------------------------------------------------------------------*/
/*!
 * \brief Calculation of the Cp of humid air
 *
 * \return specific heat of humid air
 *
 * \param[in]     x             absolute humidity of humid air
 * \param[in]     x_s           absolute humidity of saturated humid air
 */
/*----------------------------------------------------------------------------*/

cs_real_t
cs_air_cp_humidair(cs_real_t  x,
                   cs_real_t  x_s)
{
  return cs_air_cp_humidair(*cs_glob_air_props, x, x_s);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Calculation of the specific enthalpy of humid air
 *
 * \return specific enthalpy of humid air
 *
 * \param[in]     cp_h          Cp of humid air
 * \param[in]     x             absolute humidity of humid air
 * \param[in]     x_s           absolute humidity of saturated humid air
 * \param[in]     t_h           temperature of humid air in Celsius
 */
/*----------------------------------------------------------------------------*/

cs_real_t
cs_air_h_humidair(cs_real_t  cp_h,
                  cs_real_t  x,
                  cs_real_t  x_s,
                  cs_real_t  t_h)
{
  return cs_air_h_humidair(*cs_glob_air_props, cp_h, x, x_s, t_h);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Calculation of the temperature of humid air
 *
 * \return temperature of humid air (in Celsius)
 *
 * \param[in]     cp_h          Cp of humid air
 * \param[in]     x             absolute humidity of humid air
 * \param[in]     x_s           absolute humidity of saturated humid air
 * \param[in]     h_h           humid air enthalpy
 */
/*----------------------------------------------------------------------------*/

cs_real_t
cs_air_t_humidair(cs_real_t  cp_h,
                  cs_real_t  x,
                  cs_real_t  x_s,
                  cs_real_t  h_h)
{
  return cs_air_t_humidair(*cs_glob_air_props, cp_h, x, x_s, h_h);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Calculation of the temperature of liquid water
 *
 * \return liquid water temperature (in Celsius)
 *
 * \param[in]     h_l           specific enthalpy of liquid water
 */
/*----------------------------------------------------------------------------*/

cs_real_t
cs_liq_h_to_t(cs_real_t  h_l)
{
  return cs_liq_h_to_t(*cs_glob_air_props, h_l);
}


/*----------------------------------------------------------------------------*/
/*!
 * \brief Calculation of the specific enthalpy of liquid water
 *
 * \return specific enthalpy of liquid water
 *
 * \param[in]     t_l            liquid water temperature (in Celsius)
 */
/*----------------------------------------------------------------------------*/

cs_real_t
cs_liq_t_to_h(cs_real_t  t_l)
{
  return cs_liq_t_to_h(*cs_glob_air_props, t_l);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Calculation of the density of humid air
 *
 * \param[in]     yw_h          air water mass fraction
 * \param[in]     theta_l       liquid potential temperature (K)
 * \param[in]     p             pressure
 * \param[out]    yw_liq        liquid water mass fraction
 * \param[out]    t_h           temperature of humid air in Celsius
 * \param[out]    rho_h         density of humid air
 * \param[out]    beta_h        thermal expansion of the bulk
 */
/*----------------------------------------------------------------------------*/

void
cs_rho_humidair(cs_real_t   yw_h,
                cs_real_t   theta_l,
                cs_real_t   p,
                cs_real_t  *yw_liq,
                cs_real_t  *t_h,
                cs_real_t  *rho_h,
                cs_real_t  *beta_h)
{
  const cs_fluid_properties_t *phys_pro = cs_get_glob_fluid_properties();

  /* Mixture equivalent R perfect gas constant */
  cs_real_t lrhum;

  cs_real_t rair = phys_pro->r_pg_cnst;
  cs_real_t rvsra = phys_pro->rvsra;
  cs_real_t clatev = phys_pro->clatev;
  cs_real_t cp0 = phys_pro->cp0;

  /* Compute liquid temperature from potential temperature
   * Approximation used as explained in Jacobson book
   * we use here Rd/Cpd instead of Rm/Cpm */
  cs_real_t ps = cs_glob_atmo_constants->ps;
  cs_real_t t_liq = theta_l * pow(p / ps, rair/cp0);

  cs_real_t t_c = t_liq - cs_physical_constants_celsius_to_kelvin;
  /* Saturated vapor content */
  cs_real_t yw_sat = cs_air_yw_sat(t_c, p);
  cs_real_t delta_yw = yw_h - yw_sat;

  /* Temperature of the mixture in Kelvin */
  cs_real_t t_h_k = t_liq;

  /* Initialize virtual potential temperature */
  cs_real_t theta_virt = theta_l;

  /* Density of the air parcel
   * ------------------------- */

  /* Unsaturated air parcel */
  if (delta_yw <= 0.) {
    /* Rm/Rd */
    cs_real_t rmdrd = (1. + (rvsra - 1.)*yw_h);
    lrhum = rair * rmdrd;
    theta_virt *= rmdrd;
    *yw_liq = 0.;
  }
  /* Saturated (ie. with liquid water) air parcel */
  else {
    *yw_liq = delta_yw
      / (1. + yw_sat * cs_math_pow2(clatev)
      / (rair*rvsra*cp0*cs_math_pow2(t_h_k))); //FIXME rair * rvsra =rvap
    /* Rm/Rd */
    cs_real_t rmdrd = (1. - *yw_liq + (rvsra - 1.)*(yw_h - *yw_liq));
    lrhum = rair * rmdrd;
    theta_virt *= rmdrd;
    t_h_k += (clatev/cp0) * *yw_liq;
  }

  /* Temperature of the mixture in Celsius */
  *t_h = t_h_k - cs_physical_constants_celsius_to_kelvin;
  /* Perfect gas law */
  *rho_h = p / (lrhum * t_h_k);

  /* Thermal expansion used for turbulent production
    "delta rho = - beta rho delta theta" gives
    "beta = 1 / theta_v", theta_v the virtual temperature */
  *beta_h = 1. / theta_virt;

}

/*----------------------------------------------------------------------------*/
