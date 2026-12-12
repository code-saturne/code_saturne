#ifndef CS_AIR_PROPS_H
#define CS_AIR_PROPS_H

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

/*----------------------------------------------------------------------------
 * Standard library headers
 *----------------------------------------------------------------------------*/

#include <math.h>

/*----------------------------------------------------------------------------
 * Local headers
 *----------------------------------------------------------------------------*/

#include "base/cs_base.h"
#include "base/cs_math.h"
#include "base/cs_physical_constants.h"

/*============================================================================
 * Structure definition
 *============================================================================*/

/* Structure associated to general properties */

typedef struct {

  cs_real_t   humidity0;       /*! Reference humidity */
  cs_real_t   cp_a;            /*! Specific heat of dry air */
  cs_real_t   cp_v;            /*! Specific heat of vapor */
  cs_real_t   cp_l;            /*! Specific heat of liquid water */
  cs_real_t   hv0;             /*! Latent heat */
  cs_real_t   rho_l;           /*! liquid water density */
  cs_real_t   lambda_h;        /*! Humid air conductivity */
  cs_real_t   lambda_l;        /*! Water conductivity */
  cs_real_t   droplet_diam;    /*! Drop diameter for rain zones */
  cs_real_t   molar_mass_dry_air; /*! Molar mass of dry air constant (Kg/mol) */
  cs_real_t   molmass_rat;     /*! Ratio of the molar mass (H2O) over the
                                  molar mass (air) */
  cs_real_t   sigma;           /*! Surface tension between water and air */

} cs_air_fluid_props_t;

extern  cs_air_fluid_props_t  *cs_glob_air_props;

/*============================================================================
 * Device-callable functions with explicit air properties (the functions
 * without this argument use cs_glob_air_props, on host only)
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Liquid water mass enthalpy (device-callable variant of cs_air_h_l
 *        with explicit air properties).
 *
 * \param[in]  props  air properties
 * \param[in]  t_l    water temperature in Celsius degree
 *
 * \return  liquid water mass enthalpy
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline cs_real_t
cs_air_h_l(const cs_air_fluid_props_t  &props,
           cs_real_t                    t_l)
{
  cs_real_t h_l = props.cp_l * t_l;

  return  h_l;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Water vapor mass enthalpy (device-callable variant of cs_air_hvap
 *        with explicit air properties).
 *
 * \param[in]  props  air properties
 * \param[in]  t_vap  water vapor temperature in Celsius
 *
 * \return  water vapor mass enthalpy
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline cs_real_t
cs_air_hvap(const cs_air_fluid_props_t  &props,
            cs_real_t                    t_vap)
{
  cs_real_t h_vap;

  h_vap = props.hv0 + props.cp_v * t_vap;

  return  h_vap;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Cp of humid air (device-callable variant of cs_air_cp_humidair
 *        with explicit air properties).
 *
 * \param[in]  props  air properties
 * \param[in]  x      absolute humidity of humid air
 * \param[in]  x_s    absolute humidity of saturated humid air
 *
 * \return  specific heat of humid air
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline cs_real_t
cs_air_cp_humidair(const cs_air_fluid_props_t  &props,
                   cs_real_t                    x,
                   cs_real_t                    x_s)
{
  cs_real_t  cp_h;

  if (x <= x_s) {
    cp_h = props.cp_a + x*props.cp_v;
  } else {
    cp_h = props.cp_a + x_s*props.cp_v + (x-x_s)*props.cp_l;
  } //FIXME + dX_s * hv ?

  cp_h = cp_h / (1.0+x);

  return cp_h;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Specific enthalpy of humid air (device-callable variant of
 *        cs_air_h_humidair with explicit air properties).
 *
 * \param[in]  props  air properties
 * \param[in]  cp_h   Cp of humid air
 * \param[in]  x      absolute humidity of humid air
 * \param[in]  x_s    absolute humidity of saturated humid air
 * \param[in]  t_h    temperature of humid air in Celsius
 *
 * \return  specific enthalpy of humid air
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline cs_real_t
cs_air_h_humidair(const cs_air_fluid_props_t  &props,
                  cs_real_t                    cp_h,
                  cs_real_t                    x,
                  cs_real_t                    x_s,
                  cs_real_t                    t_h)
{
  cs_real_t h_h;

  cs_real_t tk_h = t_h + cs_physical_constants_celsius_to_kelvin;

  if (x <= x_s) {
    h_h  = cp_h*tk_h + x*props.hv0/(1.0+x);
  } else {
    h_h  = cp_h*tk_h + x_s*props.hv0/(1.0+x);
  }

  return  h_h;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Temperature of humid air (device-callable variant of
 *        cs_air_t_humidair with explicit air properties).
 *
 * \param[in]  props  air properties
 * \param[in]  cp_h   Cp of humid air
 * \param[in]  x      absolute humidity of humid air
 * \param[in]  x_s    absolute humidity of saturated humid air
 * \param[in]  h_h    specific enthalpy of humid air
 *
 * \return  temperature of humid air (in Celsius)
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline cs_real_t
cs_air_t_humidair(const cs_air_fluid_props_t  &props,
                  cs_real_t                    cp_h,
                  cs_real_t                    x,
                  cs_real_t                    x_s,
                  cs_real_t                    h_h)
{
  cs_real_t t_h;

  if (x <= x_s) {
    t_h = (h_h - x     * props.hv0/(1.0+x))/cp_h;
  } else {
    t_h = (h_h - x_s * props.hv0/(1.0+x))/cp_h;
  }

  return  t_h;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Temperature of liquid water (device-callable variant of
 *        cs_liq_h_to_t with explicit air properties).
 *
 * \param[in]  props  air properties
 * \param[in]  h_l    specific enthalpy of liquid water
 *
 * \return  liquid water temperature (in Celsius)
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline cs_real_t
cs_liq_h_to_t(const cs_air_fluid_props_t  &props,
              cs_real_t                    h_l)
{
  cs_real_t tkelvi = cs_physical_constants_celsius_to_kelvin;

  cs_real_t t_l = h_l/props.cp_l - tkelvi;

  return  t_l;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Specific enthalpy of liquid water (device-callable variant of
 *        cs_liq_t_to_h with explicit air properties).
 *
 * \param[in]  props  air properties
 * \param[in]  t_l    liquid water temperature (in Celsius)
 *
 * \return  specific enthalpy of liquid water
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline cs_real_t
cs_liq_t_to_h(const cs_air_fluid_props_t  &props,
              cs_real_t                    t_l)
{
  cs_real_t tkelvi = cs_physical_constants_celsius_to_kelvin;

  cs_real_t h_l = props.cp_l * (t_l + tkelvi);

  return  h_l;
}

/*============================================================================
 *  Public function prototypes for Fortran API
 *============================================================================*/

/*============================================================================
 *  Prototypes of public function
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
cs_air_h_l(cs_real_t  t_l);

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
cs_air_hvap(cs_real_t  t_vap);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Calculation of the derivate of the absolute humidity at saturation
 *
 * \return derivative of the humidity of saturated air
 *
 * \param[in]     th            temperature in Celsius degree
 * \param[in]     p0            reference pressure
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline cs_real_t
cs_air_dxsath(cs_real_t  th,
              cs_real_t  p0)
{
  cs_real_t   a1,b1,c1,ps,pv,grpim;
  cs_real_t   dxsath = 0.;

  /* T between -20 and 0 degrees C */
  /* Warning if T less than -20 degrees C */
  if (th >= -20. && th <= 0.) {

    a1 = 6.4147;
    b1 = 22.376;
    c1 = 271.68;
    ps = a1 + (b1 * th)/(c1 + th);
    pv = exp(ps);
    grpim =  b1 *   c1 / cs::pow2(c1 + th);

    dxsath = 0.622 * pv * p0 * grpim /cs::pow2(p0 - pv);

  }

  /* T between 0 and 40 degrees C */

  else if (th >=0. && th <= 40.) {

    a1 = 6.4147;
    b1 = 17.438;
    c1 = 239.78;
    ps = a1 + (b1 * th)/(c1 + th);
    pv = exp(ps);
    grpim =  b1 *   c1 / cs::pow2(c1 + th);

    dxsath =0.622 * pv * p0 * grpim /cs::pow2(p0 - pv);

  }

  /* T between 40 and 80 degrees C */

  else if (th >= 40. && th <= 80.) {

    const cs_real_t  T0 = 273.16;
    const cs_real_t  Ax = 8.2969;
    const cs_real_t  Ay = 4.76955;
    const cs_real_t  A0 = 0.78614;
    const cs_real_t  A2 = 5.028;
    const cs_real_t  A3 = 0.000150475;
    const cs_real_t  A4 = 0.00042873;
    cs_real_t  tt, px, px10, py, py10, pspr, pvpr,
               g1, g1pr, g2, g2pr, g3, g3pr, g4, g4pr;

    a1 = 10.7954;

    tt = th / T0 ;
    px = Ax * tt;
    px10 = pow( 10., px );
    py = Ay *tt / (1. + tt );
    py10 = pow( 10., py );
    g1 = a1 * tt / (1. + tt);
    g1pr = a1 / (T0 * cs::pow2(1. + tt) );
    g2 = - A2 * log10(1. + tt );
    g2pr = - A2 /(T0 * log(10.)*(1. + tt));
    g3 = A3 *(1. - 1. /px10);
    g3pr = A3 * Ax * log(10.) / (T0 * px10);
    g4 = A4 *(py10 - 1.);
    g4pr = A4 * Ay * log (10.) * py10 / (T0* cs::pow2(1. + tt));
    ps = A0 + g1 + g2 + g3 + g4;
    pspr = g1pr + g2pr + g3pr + g4pr;
    pv = pow(10., ps) *100.;
    pvpr  = log(10.) * pspr * pv;
    dxsath= p0 * pvpr * 0.622 / pow (p0 - pv, 2);

  }
  else if (th > 80.) {

    dxsath =  0.001;

  }

  return dxsath ;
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
                   cs_real_t  x_s);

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
                  cs_real_t  t_h);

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
                  cs_real_t  h_h);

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
cs_liq_h_to_t(cs_real_t  h_l);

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
cs_liq_t_to_h(cs_real_t  t_l);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Computes the saturation water vapor pressure function of the
 *      temperature (in Celsius)
 *
 * \return the saturation water vapor pressure (=esatliq)
 *
 * \param[in]  t_c   temperature in Celsius degree
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline cs_real_t
cs_air_pwv_sat(cs_real_t  t_c)
{
  cs_real_t  a1, b1, c1, ps, pv;

  /* T between -20 and 0 degrees C */

  if (t_c <= 0.) {

    a1  = 6.4147;
    b1  = 22.376;
    c1  = 271.68;

    /* Warning if T less than -20 degrees C */

    ps  = a1 + (b1 * t_c)/(c1 + t_c);
    pv  = exp(ps);

  }

  /* T between 0 and 40 degrees C */

  else if (t_c <= 40.) {

    a1  = 6.4147;
    b1  = 17.438;
    c1  = 239.78;
    ps  = a1 + (b1 * t_c)/(c1 + t_c);
    pv  = exp(ps);
  }

  /* T between 40 and 80 degrees C */

  else {

    const cs_real_t  t0 = 273.16;
    const cs_real_t  ax = 8.2969;
    const cs_real_t  ay = 4.76955;
    const cs_real_t  a0 = 0.78614;
    const cs_real_t  a2 = 5.028;
    const cs_real_t  a3 = 0.000150475;
    const cs_real_t  a4 = 0.00042873;
    cs_real_t  tt, px, py, g1, g2, g3, g4;

    a1 = 10.7954;

    tt = t_c/t0;
    /* T greater than 80 degrees C, clipped at 80°C */
    if (t_c > 80.)
      tt = 80./t0;
    px = ax * tt;
    py = ay * tt/(1. + tt);
    g1 = a1 * tt/(1. + tt);
    g2 = -a2 * log10(1. + tt);
    g3 = a3 * (1. - 1./pow(10.,px));
    g4 = a4 * (pow(10., py) - 1.);
    ps = a0 + g1 + g2 + g3 + g4;
    pv = pow(10., ps) * 100.;

  }

  return pv;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Calculation of the air humidity at saturation for a given temperature
 *
 * \return absolute humidity of saturated air
 *
 * \param[in]     t_c          temperature in Celsius degree
 * \param[in]     p            reference pressure
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline cs_real_t
cs_air_x_sat(cs_real_t  t_c,
             cs_real_t  p)
{
  cs_real_t  pv;
  cs_real_t  x_s = 0.;

  /* Warning if T less than -20 degrees C */
  /* T between -20 and 80 degrees C */

  if ((t_c <= 80.)) {

    pv = cs_air_pwv_sat(t_c);
    x_s = 0.622 * pv/(p-pv);

  }

  /* T more than 80 degrees C */

  else if (t_c > 80.) {

    x_s = 0.5 + 0.001*t_c;

  }

  return x_s;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Drag coefficient of a falling water droplet, accounting for its
 *        deformation (Dreyer, 1994).
 *
 * The sphere drag coefficient (Schiller-Naumann, 0.44 above Re = 1000) is
 * corrected according to the droplet elongation E, which goes from 1 at rest
 * to E_lim = 1/(1 + 0.148 Eo^0.85) at the terminal relative velocity:
 *   E = 1 - (u_rel / u_rel,lim)^2 (1 - E_lim),
 *   C_D = C_D0 [1 - 0.17185 (1-E) + 6.692 (1-E)^2 - 6.605 (1-E)^3].
 * The terminal relative velocity u_rel,lim of the sphere is computed by
 * fixed point iterations.
 *
 * \return drag coefficient (based on the droplet cross-section)
 *
 * \param[in]  rel_vel  norm of the droplet velocity relative to the air
 * \param[in]  diam     droplet diameter
 * \param[in]  rho_h    humid air density
 * \param[in]  mu_h     humid air dynamic viscosity
 * \param[in]  rho_l    liquid water density
 * \param[in]  sigma    air / water surface tension
 * \param[in]  g        gravity norm
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline cs_real_t
cs_air_droplet_drag_coefficient(cs_real_t  rel_vel,
                                cs_real_t  diam,
                                cs_real_t  rho_h,
                                cs_real_t  mu_h,
                                cs_real_t  rho_l,
                                cs_real_t  sigma,
                                cs_real_t  g)
{
  const cs_real_t re = rho_h * rel_vel * diam / mu_h;
  if (re <= 0.)
    return 0.;

  /* Sphere drag coefficient */
  auto cd_sphere = [](cs_real_t r) -> cs_real_t {
    return (r <= 1000.) ? 24. / r * (1. + 0.15 * pow(r, 0.687)) : 0.44;
  };

  const cs_real_t cd0 = cd_sphere(re);

  /* Terminal relative velocity of the sphere (fixed point) */
  const cs_real_t v_coef = 4. * (rho_l - rho_h) * diam * g / (3. * rho_h);
  cs_real_t v_lim = sqrt(v_coef / 0.44);
  for (int it = 0; it < 20; it++) {
    cs_real_t re_lim = rho_h * v_lim * diam / mu_h;
    v_lim = sqrt(v_coef / cd_sphere(re_lim));
  }

  /* Elongation */
  const cs_real_t e_o = g * diam * diam * (rho_l - rho_h) / sigma;
  const cs_real_t e_lim = 1. / (1. + 0.148 * pow(e_o, 0.85));
  cs_real_t r_v = rel_vel / v_lim;
  if (r_v > 1.)
    r_v = 1.;
  const cs_real_t ome = r_v * r_v * (1. - e_lim);  /* 1 - E */

  return cd0 * (1. - 0.17185 * ome + 6.692 * ome * ome
                - 6.605 * ome * ome * ome);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Terminal velocity of a falling water droplet in still air, with
 *        the drag coefficient of the deformed droplet
 *        (see \ref cs_air_droplet_drag_coefficient).
 *
 * \return terminal velocity
 *
 * \param[in]  diam     droplet diameter
 * \param[in]  rho_h    humid air density
 * \param[in]  mu_h     humid air dynamic viscosity
 * \param[in]  rho_l    liquid water density
 * \param[in]  sigma    air / water surface tension
 * \param[in]  g        gravity norm
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline cs_real_t
cs_air_droplet_terminal_velocity(cs_real_t  diam,
                                 cs_real_t  rho_h,
                                 cs_real_t  mu_h,
                                 cs_real_t  rho_l,
                                 cs_real_t  sigma,
                                 cs_real_t  g)
{
  /* Balance between weight and drag: C_D(v) v^2 = 4 rho_l d g / (3 rho_h) */
  const cs_real_t v_coef = 4. * (rho_l - rho_h) * diam * g / (3. * rho_h);
  cs_real_t v = sqrt(v_coef / 0.44);
  for (int it = 0; it < 50; it++) {
    cs_real_t cd = cs_air_droplet_drag_coefficient(v, diam, rho_h, mu_h,
                                                   rho_l, sigma, g);
    cs_real_t v_new = sqrt(v_coef / cd);
    /* Under-relaxation for robustness near the terminal velocity */
    v_new = 0.5 * (v + v_new);
    if (fabs(v_new - v) < 1.e-6 * v) {
      v = v_new;
      break;
    }
    v = v_new;
  }
  return v;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Calculation of the air water mass fraction at saturation for a
 * given temperature
 *
 * \return the air water mass fraction at saturation
 *
 * \param[in]  t_c   temperature in Celsius degree
 * \param[in]  p     reference pressure
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline cs_real_t
cs_air_yw_sat(cs_real_t  t_c,
              cs_real_t  p)
{
  cs_real_t  x_s = 0.;
  cs_real_t  y_s = 0.;

  x_s = cs_air_x_sat(t_c, p);
  y_s = x_s/(1. + x_s);

  return y_s;

}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Convert the absolute humidity of humid air to the air
 *  water mass fraction qwt = Ym = mw/mh
 *
 * \return air water mass fraction
 *
 * \param[in]     x             absolute humidity of humid air
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline cs_real_t
cs_air_x_to_yw(cs_real_t  x)
{
  cs_real_t  qw = 0.;

  qw = x / (1. + x);

  return qw;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Convert the air water mass fraction qwt = Ym = mw/mh to the absolute
 * humidity of humid air
 *
 * \return absolute humidity of humid air
 *
 * \param[in]     qw             air water mass fraction
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline cs_real_t
cs_air_yw_to_x(cs_real_t  qw)
{
  cs_real_t  x = 0.;

  x = qw / (1. - qw);

  return x;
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
                cs_real_t   t_liq,
                cs_real_t   p,
                cs_real_t  *yw_liq,
                cs_real_t  *t_h,
                cs_real_t  *rho_h,
                cs_real_t  *beta_h);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Calculation of the density of humid air
 *
 * \return density of humid air
 *
 * \param[in]     x             absolute humidity of humid air
 * \param[in]     rho0          reference density of humid air
 * \param[in]     p0            reference pressure
 * \param[in]     t0            reference temperature of humid air
 * \param[in]     molmassrat    dry air to water vapor molecular mass ratio
 * \param[in]     t_h           temperature of humid air in Celsius
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline cs_real_t
cs_air_rho_humidair(cs_real_t  x,
                    cs_real_t  rho0,
                    cs_real_t  p0,
                    cs_real_t  t0,
                    cs_real_t  molmassrat,
                    cs_real_t  t_h)
{
  cs_real_t  rho_h;

  cs_real_t tkelvi = cs_physical_constants_celsius_to_kelvin;

  cs_real_t x_s = cs_air_x_sat(t_h, p0);

  if (x <= x_s)
    rho_h = rho0*(t0/(t_h+tkelvi))*molmassrat / (molmassrat+x);
  else {
    rho_h = rho0*(t0/(t_h+tkelvi))*molmassrat / (molmassrat+x_s);
    cs_real_t rho_l;
    if (t_h <= 0.)
      rho_l = 917.0;
    else
      rho_l = 998.36 - 0.4116 * (t_h-20.)
            - 2.24 * (t_h - 20.) * (t_h - 70.)/625.; //FIXME clip if > 100 deg?

    rho_h  = 1. / (1. / rho_h + (x - x_s)/rho_l);
  }

  /* humid air */
  rho_h *= (1. + x);

  return rho_h;
}

/*----------------------------------------------------------------------------*/

#endif /* CS_AIR_PROPERTIES_H */
