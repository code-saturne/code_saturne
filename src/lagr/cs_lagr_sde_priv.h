#ifndef CS_LAGR_SDE_PRIV_H
#define CS_LAGR_SDE_PRIV_H

/*============================================================================
 * Private functions for the integration of the particle SDEs, callable on
 * host or device.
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

#include <math.h>
#include <assert.h>

#include "base/cs_math.h"
#include "base/cs_physical_constants.h"
#include "base/cs_thermal_model.h"
#include "lagr/cs_lagr.h"
#include "lagr/cs_lagr_particle.h"
#include "lagr/cs_lagr_sde.h"

/*----------------------------------------------------------------------------*/

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*============================================================================
 * Local constants
 *============================================================================*/

/* Boltzmann constant */
static constexpr double _k_boltz = 1.38e-23;

/*============================================================================
 * Private function definitions
 *============================================================================*/

/* f(x) = x * (1 - exp(-1/x)) */
CS_F_HOST_DEVICE static inline double
_x_expm1(double x) {
  // use expm1 for stability
  return -x * expm1(-1.0 / x);
}


// secant slope (f(b)-f(a)) / (b-a), numerically stable
CS_F_HOST_DEVICE static inline double
_secant_ter2p(double a,
              double b)
{
  const double eps = 1e-12;
  double h = b - a;
  if (cs::abs(h) < eps * 0.5 * (a + b)) {
    // if b ≈ a: use average of derivatives for stability
    return 0.5 * ((1./(a*a)) * exp(-1./a) + (1./(b*b)) * exp(-1./b));
  } else {
    // standard difference quotient
    return (exp(-1./b) - exp(-1./a)) / h;
  }
}

CS_F_HOST_DEVICE static inline double
_secant_ter2x(double a,
              double b) {
  const double eps = 1e-12;
  double h = b - a;
  if (cs::abs(h) < eps * 0.5 * (a + b)) {
    // if b ≈ a: use average of derivatives for stability
    return 0.5 * (1 - (1 + 1./a)*exp(-1/a) + 1 - (1 + 1./b)*exp(-1./b));
  } else {
    // standard difference quotient
    return (_x_expm1(b) - _x_expm1(a)) / h;
  }
}

/* Secant quotient for <gamma, Gamma> integral:
 * (I(tlag) - I(taup)) / (tlag - taup)
 * where I(s) = \int_0^{dt} exp(-u/tlag) exp(-u/s) du
 */
CS_F_HOST_DEVICE static inline double
_secant_cov_gam_ggam(double taup,
                     double tlag,
                     double dt_part)
{
  const double eps = 1e-4;
  const double h = tlag - taup;
  const double tau_m = 0.5 * (tlag + taup);

  auto i_func = [tlag, dt_part](double s) -> double {
    const double om_exp = -expm1(-dt_part * (1.0 / tlag + 1.0 / s));
    return (s * tlag / (s + tlag)) * om_exp;
  };

  auto i_deriv = [tlag, dt_part](double s) -> double {
    const double lam = 1.0 / tlag + 1.0 / s;
    const double om_exp = -expm1(-lam * dt_part);
    const double exp_term = exp(-lam * dt_part);
    const double int_u = (1.0 / (lam * lam))
                       * (om_exp - lam * dt_part * exp_term);
    return (1.0 / (s * s)) * int_u;
  };

  if (cs::abs(h) < eps * tau_m)
    return 0.5 * (i_deriv(taup) + i_deriv(tlag));
  else
    return (i_func(tlag) - i_func(taup)) / h;
}

/* Secant quotient for <gamma, Omega> integral:
 * (J(tlag) - J(taup)) / (tlag - taup)
 * where J(s) = s * tlag * (1 - exp(-dt/tlag)) - s * I(s)
 */
CS_F_HOST_DEVICE static inline double
_secant_cov_gam_omega(double taup,
                      double tlag,
                      double dt_part)
{
  const double eps = 1e-4;
  const double h = tlag - taup;
  const double tau_m = 0.5 * (tlag + taup);
  const double om_exp_tlag = -expm1(-dt_part / tlag);

  auto i_func = [tlag, dt_part](double s) -> double {
    const double om_exp = -expm1(-dt_part * (1.0 / tlag + 1.0 / s));
    return (s * tlag / (s + tlag)) * om_exp;
  };

  auto i_deriv = [tlag, dt_part](double s) -> double {
    const double lam = 1.0 / tlag + 1.0 / s;
    const double om_exp = -expm1(-lam * dt_part);
    const double exp_term = exp(-lam * dt_part);
    const double int_u = (1.0 / (lam * lam))
                       * (om_exp - lam * dt_part * exp_term);
    return (1.0 / (s * s)) * int_u;
  };

  auto j_func = [tlag, om_exp_tlag, &i_func](double s) -> double {
    return s * tlag * om_exp_tlag - s * i_func(s);
  };

  auto j_deriv = [tlag, om_exp_tlag, &i_func, &i_deriv](double s) -> double {
    return tlag * om_exp_tlag - i_func(s) - s * i_deriv(s);
  };

  if (cs::abs(h) < eps * tau_m)
    return 0.5 * (j_deriv(taup) + j_deriv(tlag));
  else
    return (j_func(tlag) - j_func(taup)) / h;
}

/* Secant quotient for <Gamma^2> integral:
 * (I(tlag, tlag) - 2 * I(tlag, taup) + I(taup, taup)) / (tlag - taup)^2
 * where I(s1, s2) = \int_0^{dt} exp(-u/s1) exp(-u/s2) du
 */
CS_F_HOST_DEVICE static inline double
_secant_var_ggam(double taup,
                 double tlag,
                 double dt_part)
{
  const double eps = 1e-4;
  const double h = tlag - taup;
  const double tau_m = 0.5 * (tlag + taup);

  if (cs::abs(h) < eps * tau_m) {
    const double x = dt_part / tau_m;
    const double om_exp_2x = -expm1(-2.0 * x);
    const double exp_2x = exp(-2.0 * x);
    return (0.25 / tau_m) * (om_exp_2x - 2.0 * x * (1.0 + x) * exp_2x);
  }
  else {
    auto i_func = [dt_part](double s1, double s2) -> double {
      const double om_exp = -expm1(-dt_part * (1.0 / s1 + 1.0 / s2));
      return (s1 * s2 / (s1 + s2)) * om_exp;
    };
    const double num = i_func(tlag, tlag)
                     - 2.0 * i_func(tlag, taup)
                     + i_func(taup, taup);
    return num / (h * h);
  }
}

/* Secant quotient for <Gamma, Omega> integral:
 * (N(tlag, tlag) - N(tlag, taup) - N(taup, tlag) + N(taup, taup)) / (tlag - taup)^2
 * where N(s1, s2) = \int_0^{dt} exp(-u/s1) * s2*(1 - exp(-u/s2)) du
 */
CS_F_HOST_DEVICE static inline double
_secant_cov_ggam_omega(double taup,
                       double tlag,
                       double dt_part)
{
  const double eps = 1e-4;
  const double h = tlag - taup;
  const double tau_m = 0.5 * (tlag + taup);

  if (cs::abs(h) < eps * tau_m) {
    const double x = dt_part / tau_m;
    const double om_exp_x = -expm1(-x);
    const double exp_x = exp(-x);
    return 0.5 * cs_math_pow2(om_exp_x - x * exp_x);
  }
  else {
    auto n_func = [dt_part](double s1, double s2) -> double {
      const double om_exp1 = -expm1(-dt_part / s1);
      const double om_cross = -expm1(-dt_part * (1.0 / s1 + 1.0 / s2));
      const double i_cross = (s1 * s2 / (s1 + s2)) * om_cross;
      return s2 * (s1 * om_exp1 - i_cross);
    };
    const double num = n_func(tlag, tlag)
                     - n_func(tlag, taup)
                     - n_func(taup, tlag)
                     + n_func(taup, taup);
    return num / (h * h);
  }
}

/* Secant quotient for <Omega^2> integral:
 * (M(tlag, tlag) - 2 * M(tlag, taup) + M(taup, taup)) / (tlag - taup)^2
 * where M(s1, s2) = \int_0^{dt} s1*(1 - exp(-u/s1)) * s2*(1 - exp(-u/s2)) du
 */
CS_F_HOST_DEVICE static inline double
_secant_var_omega(double taup,
                  double tlag,
                  double dt_part)
{
  const double eps = 1e-4;
  const double h = tlag - taup;
  const double tau_m = 0.5 * (tlag + taup);

  if (cs::abs(h) < eps * tau_m) {
    const double x = dt_part / tau_m;
    if (x < 0.1) {
      const double int_g2 = cs_math_pow2(x) * x * cs_math_pow2(x)
        * (1.0 / 20.0 - x / 18.0 + (5.0 / 252.0) * x * x
           - (1.0 / 192.0) * x * x * x + (7.0 / 6480.0) * cs_math_pow2(x * x));
      return tau_m * int_g2;
    } else {
      const double exp_x = exp(-x);
      const double exp_2x = exp(-2.0 * x);
      return 0.25 * tau_m
        * (4.0 * x - 11.0 + 8.0 * (2.0 + x) * exp_x
           - (5.0 + 6.0 * x + 2.0 * x * x) * exp_2x);
    }
  }
  else {
    auto m_func = [dt_part](double s1, double s2) -> double {
      const double om_exp1 = -expm1(-dt_part / s1);
      const double om_exp2 = -expm1(-dt_part / s2);
      const double om_cross = -expm1(-dt_part * (1.0 / s1 + 1.0 / s2));
      const double i_cross = (s1 * s2 / (s1 + s2)) * om_cross;
      return s1 * s2 * (dt_part - s1 * om_exp1 - s2 * om_exp2 + i_cross);
    };
    const double num = m_func(tlag, tlag)
                     - 2.0 * m_func(tlag, taup)
                     + m_func(taup, taup);
    return num / (h * h);
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Discretization coefficients and analytical covariances for
 *        the coupled (gamma, Gamma, Omega) SDE system along one spatial
 *        direction (Minier & Peirano 2006, Tables 3 and 4).
 */
/*----------------------------------------------------------------------------*/

struct cs_lagr_sde_step_coeffs_t {

  /* Exponential relaxation factors */
  cs_real_t exp_taup; /* exp(-dt / tau_p) */
  cs_real_t exp_tlag; /* exp(-dt / T_L)   */

  /* Deterministic integration coefficients (Table 4) */
  cs_real_t a1; /* A_1 = tau_p * (1 - exp_taup) */
  cs_real_t b1; /* B_1: position coefficient for fluid velocity seen */
  cs_real_t c1; /* C_1 = dt - A_1 - B_1 */
  cs_real_t d1; /* D_1: velocity coefficient for fluid velocity seen */
  cs_real_t e1; /* E_1 = 1 - exp_taup */

  /* Stochastic variances and covariances (Table 3, Eqs. 140-145) */
  cs_real_t var_gam;           /* <gamma^2>, Eq. 140 */
  cs_real_t var_ggam;          /* <Gamma^2>, Eq. 141 */
  cs_real_t var_omega;         /* <Omega^2>, Eq. 142 */
  cs_real_t cov_gam_ggam;      /* <gamma, Gamma>, Eq. 143 */
  cs_real_t cov_gam_omega;     /* <gamma, Omega>, Eq. 144 */
  cs_real_t cov_ggam_omega;    /* <Gamma, Omega>, Eq. 145 */

};

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute analytical discretization coefficients and covariances
 *        for a single carrier component.
 *
 * \param[in]  dt_part  particle integration time step
 * \param[in]  taup     particle relaxation time scale
 * \param[in]  tlag     fluid Lagrangian integral time scale
 * \param[in]  bx       diffusion coefficient (root of turbulent acceleration variance)
 * \param[out] c        output coefficients structure
 */
/*----------------------------------------------------------------------------*/
CS_F_HOST_DEVICE static inline void
_lagr_sde_compute_step_coeffs(cs_real_t                    dt_part,
                              cs_real_t                    taup,
                              cs_real_t                    tlag,
                              cs_real_t                    bx,
                              cs_lagr_sde_step_coeffs_t   *c)
{
  const cs_real_t taup_ddt = taup / dt_part;
  const cs_real_t tlag_ddt = tlag / dt_part;

  c->exp_taup = exp(-dt_part / taup);
  c->exp_tlag = exp(-dt_part / tlag);

  const cs_real_t om_exp_taup = -expm1(-dt_part / taup);
  const cs_real_t om_exp_tlag = -expm1(-dt_part / tlag);

  c->a1 = taup * om_exp_taup;
  c->e1 = om_exp_taup;

  c->b1 = tlag * _secant_ter2x(taup_ddt, tlag_ddt);
  c->c1 = dt_part - c->a1 - c->b1;
  c->d1 = tlag_ddt * _secant_ter2p(taup_ddt, tlag_ddt);

  const cs_real_t b_sq = cs_math_pow2(bx);
  const cs_real_t b_sq_tlag = b_sq * tlag;
  const cs_real_t b_sq_tlag2 = b_sq_tlag * tlag;

  /* Variances and covariances evaluated via dedicated secant helpers */
  c->var_gam = b_sq * 0.5 * tlag * om_exp_tlag * (1.0 + c->exp_tlag);
  c->cov_gam_ggam = b_sq_tlag * _secant_cov_gam_ggam(taup, tlag, dt_part);
  c->cov_gam_omega = b_sq_tlag * _secant_cov_gam_omega(taup, tlag, dt_part);
  c->var_ggam = b_sq_tlag2 * _secant_var_ggam(taup, tlag, dt_part);
  c->cov_ggam_omega = b_sq_tlag2 * _secant_cov_ggam_omega(taup, tlag, dt_part);
  c->var_omega = b_sq_tlag2 * _secant_var_omega(taup, tlag, dt_part);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the Cholesky decomposition of the (gamma, Gamma, Omega)
 *        covariance system for single-phase flow and evaluate stochastic
 *        particle velocity and position increments.
 *
 * Ordered as:
 *   1. gamma : fluid velocity seen increment
 *   2. Gamma : particle velocity increment
 *   3. Omega : particle position increment
 *
 * \param[in]  p11          sqrt(<gamma^2>)
 * \param[in]  gam_gagam    covariance <gamma, Gamma>
 * \param[in]  gam_ome      covariance <gamma, Omega>
 * \param[in]  gagam2       variance <Gamma^2>
 * \param[in]  gagam_ome    covariance <Gamma, Omega>
 * \param[in]  ome2         variance <Omega^2>
 * \param[in]  vagaus_fluid Gaussian draw for fluid velocity seen
 * \param[in]  vagaus_vel   Gaussian draw for particle velocity
 * \param[in]  vagaus_pos   Gaussian draw for particle position
 * \param[out] ter5p        stochastic velocity increment
 * \param[out] ter5x        stochastic position increment
 */
/*----------------------------------------------------------------------------*/
CS_F_HOST_DEVICE static inline void
_lagr_sde_cholesky_increments(cs_real_t   p11,
                              cs_real_t   gam_gagam,
                              cs_real_t   gam_ome,
                              cs_real_t   gagam2,
                              cs_real_t   gagam_ome,
                              cs_real_t   ome2,
                              cs_real_t   vagaus_fluid,
                              cs_real_t   vagaus_vel,
                              cs_real_t   vagaus_pos,
                              cs_real_t  *ter5p,
                              cs_real_t  *ter5x)
{
  cs_real_t p21 = 0.0;
  cs_real_t p31 = 0.0;

  if (cs::abs(p11) > cs_math_epzero) {
    p21 = gam_gagam / p11;
    p31 = gam_ome   / p11;
  }

  cs_real_t p22 = gagam2 - cs_math_pow2(p21);
  cs_real_t p32 = gagam_ome - p31 * p21;
  cs_real_t p33 = ome2 - cs_math_pow2(p31);

  p22 = sqrt(cs::max(0.0, p22));
  p32 = (p22 > cs_math_epzero) ? (p32 / p22) : 0.0;

  p33 -= cs_math_pow2(p32);
  p33 = sqrt(cs::max(0.0, p33));

  *ter5p = p21 * vagaus_fluid + p22 * vagaus_vel;
  *ter5x = p31 * vagaus_fluid + p32 * vagaus_vel + p33 * vagaus_pos;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the Cholesky decomposition of the (gamma_k, Gamma, Omega)
 *        covariance system for multi-phase flow and evaluate stochastic
 *        particle velocity and position increments.
 *
 * \param[in]  n_phases         number of carrier fluid phases
 * \param[in]  p11              array of sqrt(<gamma_k^2>)
 * \param[in]  gam_gagam        array of <gamma_k, Gamma>
 * \param[in]  gam_ome          array of <gamma_k, Omega>
 * \param[in]  gagam2           variance <Gamma^2>
 * \param[in]  gagam_ome        covariance <Gamma, Omega>
 * \param[in]  ome2             variance <Omega^2>
 * \param[in]  get_vagaus_phase accessor/lambda returning vagaus for phase k
 * \param[in]  vagaus_vel       Gaussian draw for particle velocity
 * \param[in]  vagaus_pos       Gaussian draw for particle position
 * \param[out] ter5p            stochastic velocity increment
 * \param[out] ter5x            stochastic position increment
 */
/*----------------------------------------------------------------------------*/
template<typename VagausPhaseFunc>
CS_F_HOST_DEVICE static inline void
_lagr_sde_cholesky_increments(int              n_phases,
                              const cs_real_t  p11[],
                              const cs_real_t  gam_gagam[],
                              const cs_real_t  gam_ome[],
                              cs_real_t        gagam2,
                              cs_real_t        gagam_ome,
                              cs_real_t        ome2,
                              VagausPhaseFunc  get_vagaus_phase,
                              cs_real_t        vagaus_vel,
                              cs_real_t        vagaus_pos,
                              cs_real_t       *ter5p,
                              cs_real_t       *ter5x)
{
  cs_real_t p22 = gagam2;
  cs_real_t p32 = gagam_ome;
  cs_real_t p33 = ome2;

  cs_real_t d_vel = 0.0;
  cs_real_t d_pos = 0.0;

  for (int phase_id = 0; phase_id < n_phases; phase_id++) {
    cs_real_t p21 = 0.0;
    cs_real_t p31 = 0.0;

    if (cs::abs(p11[phase_id]) > cs_math_epzero) {
      p21 = gam_gagam[phase_id] / p11[phase_id];
      p31 = gam_ome[phase_id]   / p11[phase_id];
    }

    p22 -= cs_math_pow2(p21);
    p32 -= p31 * p21;
    p33 -= cs_math_pow2(p31);

    cs_real_t g_p = get_vagaus_phase(phase_id);
    d_vel += p21 * g_p;
    d_pos += p31 * g_p;
  }

  p22 = sqrt(cs::max(0.0, p22));
  p32 = (p22 > cs_math_epzero) ? (p32 / p22) : 0.0;

  p33 -= cs_math_pow2(p32);
  p33 = sqrt(cs::max(0.0, p33));

  d_vel += p22 * vagaus_vel;
  d_pos += p32 * vagaus_vel + p33 * vagaus_pos;

  *ter5p = d_vel;
  *ter5x = d_pos;
}

/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*============================================================================
 * Public inline function definitions
 *============================================================================*/

namespace cs::lagr {

/*----------------------------------------------------------------------------*/
/*!
 * \brief Part of the time step spent in the domain by a particle.
 *
 * A particle injected during the time step (continuous injection) has a
 * negative residence time -r dtp and only spends (1 - r) dtp in the domain.
 *
 * \param[in]  pv    particle view
 * \param[in]  p_id  particle id
 * \param[in]  dtp   time step
 *
 * \return  time spent in the domain during the step
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline cs_real_t
time_in_step(const particle_view  &pv,
             cs_lnum_t             p_id,
             cs_real_t             dtp)
{
  return cs::max(dtp + cs::min(pv.residence_time(p_id), 0.), 0.);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Integrate the temperature seen by a particle (first order, same
 *        formulas as _sde_i_temp_seen in cs_lagr_sde_model.cpp).
 *
 * \param[in]  c        SDE context
 * \param[in]  pv       particle view
 * \param[in]  p_id     particle id
 * \param[in]  dt_part  time step associated to the particle
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline void
sde_temperature_seen(const sde_context    &c,
                     const particle_view  &pv,
                     cs_lnum_t             p_id,
                     cs_real_t             dt_part)
{
  const carrier_view &f = c.carrier.phase[0];

  /* Cell at the previous time step (first order) */
  const cs_lnum_t cell_id = pv.cell_id_prev(p_id);

  /* Mean temperature seen in degrees C */
  cs_real_t loc_tempf = f.temperature[cell_id] - c.temp_seen_shift;

  if (c.temp_seen_interp) {
    const cs_real_t *old_part_coords = pv.coords_prev(p_id);
    for (int i = 0; i < 3; i++)
      loc_tempf +=   f.grad_temp_f(cell_id, i)
                   * (old_part_coords[i] - c.cell_cen(cell_id, i));
  }

  const cs_real_t daux1 =   (0.5 + 0.75 * c.c0) / c.ct
                          * f.lagr_time[cell_id] / dt_part;
  cs_real_t aux2 = 0.;
  if (daux1 > cs_math_epzero)
    aux2 = exp(-1. / daux1);

  const cs_real_t ter1
    = aux2 * pv.attr_n_real(p_id, 1, CS_LAGR_TEMPERATURE_SEEN);
  const cs_real_t ter2 = loc_tempf * (1.0 - aux2);
  pv.attr_real(p_id, CS_LAGR_TEMPERATURE_SEEN) = ter1 + ter2;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Lewis factor of the cooling tower droplet model (same as in
 *        cs_ctwr.cpp): unity with the Merkel model, Bosnjakovic hypothesis
 *        with the Poppe model.
 *
 * \param[in]  poppe       Poppe evaporation model (Merkel otherwise)
 * \param[in]  molmassrat  dry air to water vapor molecular mass ratio
 * \param[in]  x           humidity
 * \param[in]  x_s_tl      saturation humidity at the liquid temperature
 *
 * \return  Lewis factor
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline cs_real_t
ctwr_lewis_factor(bool       poppe,
                  cs_real_t  molmassrat,
                  cs_real_t  x,
                  cs_real_t  x_s_tl)
{
  /* Merkel Model
     Hypothesis of unity Lewis factor */
  cs_real_t xlew = 1.;

  if (poppe) {
    /* Poppe evaporation model
       Compute Lewis factor using Bosnjakovic hypothesis
       NB: clippings ensuring xi > 1 and xlew > 0 */
    cs_real_t xi = (molmassrat + x_s_tl)/(molmassrat + cs::min(x, x_s_tl));
    if ((xi - 1.) < 1.e-15)
      xlew = pow(0.866,(2./3.));
    else
      xlew = pow(0.866,(2./3.))*(xi-1.)/log(xi);
  }

  return xlew;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief True when a droplet of the cooling tower model belongs to the humid
 *        air bulk (Lagrangian cloud microphysics), false for the rain.
 *
 * \param[in]  c     cooling tower model context
 * \param[in]  pv    particle view
 * \param[in]  p_id  particle id
 *
 * \return  true for a bulk droplet
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline bool
ctwr_is_bulk(const ctwr_context   &c,
             const particle_view  &pv,
             cs_lnum_t             p_id)
{
  return (c.microphysics && pv.diameter_prev(p_id) <= c.bulk_d_max);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Free mass transfer of a droplet of the cooling tower model over a
 *        time step, i.e. not bounded by the water vapour of the cell.
 *
 * \param[in]  c        cooling tower model context
 * \param[in]  pv       particle view
 * \param[in]  p_id     particle id
 * \param[in]  dt_part  time step associated to the particle
 *
 * \return  transfer coefficients, and the squared diameter at the end of
 *          the step (non-positive for a fully evaporated droplet)
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline ctwr_transfer
ctwr_free_transfer(const ctwr_context   &c,
                   const particle_view  &pv,
                   cs_lnum_t             p_id,
                   cs_real_t             dt_part)
{
  ctwr_transfer t;

  const cs_real_t lambda_h = c.air.lambda_h;
  const cs_real_t rho_l = c.air.rho_l;
  const cs_real_t p0 = c.p0;

  const cs_lnum_t cell_id = pv.cell_id_prev(p_id);

  const cs_real_t dia = pv.diameter_prev(p_id);
  assert(isfinite(dia));

  /* Drop diameter based Reynolds number */
  const cs_real_t *vel_p = pv.velocity(p_id);
  const cs_real_t *vel_s = pv.velocity_seen(p_id);
  const cs_real_t rho_h = c.rho_f[cell_id];
  const cs_real_t mu_h  = c.mu_f[cell_id];

  const cs_real_t re_p = rho_h * cs_math_3_distance(vel_p, vel_s) * dia / mu_h;

  /* Local absolute humidity, from the cooling tower fields when present,
     from the atmospheric total and liquid water otherwise. */

  cs_real_t x_c, x_s_c;

  if (c.x != nullptr && c.x_s != nullptr) {
    x_c   = c.x[cell_id];
    x_s_c = c.x_s[cell_id];
  }
  else {
    cs_real_t q_v = c.qw[cell_id];
    if (c.ql != nullptr)
      q_v -= c.ql[cell_id];
    q_v = cs::max(q_v, 0.);

    x_c   = q_v / cs::max(1. - q_v, c.epzero);
    x_s_c = (c.tc != nullptr) ? cs_air_x_sat(c.tc[cell_id], p0) : x_c;
  }

  const cs_real_t cp_h = cs_air_cp_humidair(c.air, x_c, x_s_c);
  const cs_real_t pr   = cp_h * mu_h / lambda_h;

  t.temp_p = pv.attr_n_real(p_id, 1, CS_LAGR_TEMPERATURE);
  assert(isfinite(t.temp_p));

  const cs_real_t x_s_tl = cs_air_x_sat(t.temp_p, p0);
  const cs_real_t xlew
    = ctwr_lewis_factor(c.poppe, c.air.molmass_rat, x_c, x_s_tl);

  /* Nusselt number correlations */
  /* Ranz-Marshall or Hughmark when re_p <= 776.06 && pr <= 250. */
  t.nusselt = 2. + 0.6*sqrt(re_p) * cbrt(pr);
  /* Hughmark when re_p > 776.06 && pr <= 250. */
  if (re_p > 776.06 && pr <= 250.)
    t.nusselt = 2. + 0.27*pow(re_p, 0.62) * cbrt(pr);

  /* Vapour diffusion coefficient in the carrier phase */
  const cs_real_t Dv = lambda_h / (rho_h * cp_h * xlew);

  /* Schmidt and Sherwood numbers */
  const cs_real_t prt = (mu_h / rho_h) / Dv;
  const cs_real_t sherw = 2. + 0.55 * sqrt(re_p) * cbrt(prt);

  /* Latent heat of vaporisation at the droplet temperature (Kirchhoff) */
  t.lv = c.air.hv0 + (c.air.cp_v - c.air.cp_l) * t.temp_p;

  /* Vapor mass fractions at the surface and in the far field */
  t.y_v_s = x_s_tl / (1. + x_s_tl);
  const cs_real_t y_v_far = x_c / (1.0 + x_c);

  /* Spalding mass transfer number (Abramzon and Sirignano 1989) */
  const cs_real_t log_1_p_b_m = log((1.0 - y_v_far) / (1.0 - t.y_v_s));

  /* d^2 law, with a_p = d_p^2 */
  t.k_p = 4. * rho_h * Dv * sherw / rho_l;

  t.a_p = cs_math_pow2(dia) - dt_part * t.k_p * log_1_p_b_m;
  assert(isfinite(t.a_p));

  return t;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Integrate the heat and mass transfer due to the evaporation or
 *        condensation of a droplet of the cooling tower model (first order,
 *        same formulas as _sde_i_ct in cs_lagr_sde_model.cpp).
 *
 * The condensation is bounded by the water vapour of the cell (if
 * cond_factor is given): every condensing droplet of a cell receives the
 * same fraction of its free growth, so that the result does not depend on
 * the order in which droplets are integrated.
 *
 * \param[in]       c               cooling tower model context
 * \param[in]       pv              particle view
 * \param[in]       p_id            particle id
 * \param[in]       dt_part         time step associated to the particle
 * \param[in]       cond_factor     fraction of the free condensation allowed
 *                                  per cell, or nullptr
 * \param[in]       bulk_pass       integrate the bulk droplets (Eulerian
 *                                  microphysics step) or the rain
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline void
sde_ctwr(const ctwr_context   &c,
         const particle_view  &pv,
         cs_lnum_t             p_id,
         cs_real_t             dt_part,
         const cs_real_t      *cond_factor,
         bool                  bulk_pass)
{
  /* Split between the two droplet populations (see _sde_i_ct) */

  if (ctwr_is_bulk(c, pv, p_id) != bulk_pass)
    return;

  const cs_real_t lambda_h = c.air.lambda_h;
  const cs_real_t rho_l = c.air.rho_l;
  const cs_real_t p0 = c.p0;

  const cs_lnum_t cell_id = pv.cell_id_prev(p_id);

  const ctwr_transfer t = ctwr_free_transfer(c, pv, p_id, dt_part);

  const cs_real_t nusselt = t.nusselt;
  const cs_real_t k_p = t.k_p;
  const cs_real_t lv = t.lv;
  const cs_real_t y_v_s = t.y_v_s;
  cs_real_t temp_p = t.temp_p;

  /* Fully evaporated droplet; its water goes back to the vapour */

  if (t.a_p <= 0.) {
    pv.diameter(p_id) = 0.;
    pv.mass(p_id) = 0.;
    pv.set_flag(p_id, CS_LAGR_PART_TO_DELETE);
    return;
  }

  const cs_real_t mass = pv.mass_prev(p_id);

  cs_real_t dia = sqrt(t.a_p);
  cs_real_t new_mass = cs_math_pi * rho_l * cs_math_pow3(dia) / 6.;

  /* Condensation bounded by the water vapour of the cell */

  if (cond_factor != nullptr && new_mass > mass) {
    new_mass = mass + cond_factor[cell_id] * (new_mass - mass);
    dia = cbrt(6. * new_mass / (cs_math_pi * rho_l));
  }

  assert(isfinite(dia));
  pv.diameter(p_id) = dia;

  /* Mass transfer rate, positive for evaporation */

  cs_real_t mass_evap = (mass - new_mass) / dt_part;

  /* Particle's temperature */

  pv.mass(p_id) = new_mass;

  cs_real_t cp = pv.attr_n_real(p_id, 1, CS_LAGR_CP);

  /* Convective heat conductance of the droplet [W/K] */
  const cs_real_t h_conv = cs_math_pi*nusselt*lambda_h*dia;

  /* Radiative term */
  cs_real_t Srad = 0.0;

  cs_real_t temp_s = pv.attr_n_real(p_id, 1, CS_LAGR_TEMPERATURE_SEEN);

  /* Sensitivity of the evaporation rate to the droplet temperature,
     d(mdot)/dT_p = (pi/4) rho_l d k_p (dy_s/dT_p) / (1 - y_s) >= 0,
     with dy_s/dT_p from the saturation law (finite difference). */

  const cs_real_t d_t = 0.01;
  const cs_real_t x_s_dt = cs_air_x_sat(temp_p + d_t, p0);
  const cs_real_t dys_dt = (x_s_dt/(1. + x_s_dt) - y_v_s) / d_t;
  const cs_real_t dmdot_dt
    = cs::max(0.25*cs_math_pi*rho_l*dia*k_p*dys_dt
              / cs::max(1. - y_v_s, c.epzero), 0.);

  /* Energy balance with the latent heat flux linearised around T_p^n,
       m c_p dT/dt = h (T_s - T) + S_rad - L [mdot^n + mdot' (T - T^n)],
     integrated exactly over the step: relaxation towards the wet-bulb
     temperature xi with time scale tau = m c_p / (h + L mdot'). An explicit
     latent heat flux iterates T = xi(T^n) with a gain L mdot'/h of order
     1.5 once tau << dt, which diverges. */

  const cs_real_t h_eff = h_conv + lv*dmdot_dt;
  cs_real_t time_temp_p = mass*cp/h_eff;
  cs_real_t xi = (  h_conv*temp_s + Srad
                  - lv*(mass_evap - dmdot_dt*temp_p)) / h_eff;
  cs_real_t aux = exp(- dt_part / time_temp_p);

  cs_real_t ter1 = temp_p * aux;
  cs_real_t ter2 = xi * (1. - aux);

  temp_p = ter1 + ter2;
  assert(isfinite(temp_p));
  pv.attr_real(p_id, CS_LAGR_TEMPERATURE) = temp_p;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Integrate the SDE of a particle attribute relaxing towards a given
 *        value with a characteristic time (first order, same formulas as
 *        cs_lagr_sde_attr).
 *
 * \param[in]  cell_wise_integ  cell-wise integration scheme
 * \param[in]  pv               particle view
 * \param[in]  p_id             particle id
 * \param[in]  attr             particle attribute
 * \param[in]  dt_part          time step associated to the particle
 * \param[in]  tcarac           characteristic time
 * \param[in]  pip              value towards which the attribute relaxes
 *
 * \return  false if the characteristic time is not positive (attribute
 *          not integrated), true otherwise
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline bool
sde_attr_relax(int                   cell_wise_integ,
               const particle_view  &pv,
               cs_lnum_t             p_id,
               cs_lagr_attribute_t   attr,
               cs_real_t             dt_part,
               cs_real_t             tcarac,
               cs_real_t             pip)
{
  if (tcarac <= 0.0)
    return false;

  cs_real_t aux1 = dt_part / tcarac;
  if (cell_wise_integ == 1)
    aux1 *= pv.remaining_integ_time(p_id);
  const cs_real_t aux2 = exp(-aux1);

  const cs_real_t ter1 = pv.attr_n_real(p_id, 1, attr)*aux2;
  const cs_real_t ter2 = pip * (1.0 - aux2);
  pv.attr_real(p_id, attr) = ter1 + ter2;

  return true;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Integrate the temperature, diameter and mass of a particle with
 *        the thermal model (first order, without radiative transfer, same
 *        sequence and formulas as cs_lagr_sde_model).
 *
 * \param[in]  c        SDE context
 * \param[in]  pv       particle view
 * \param[in]  p_id     particle id
 * \param[in]  dt_part  time step associated to the particle
 * \param[in]  tempct   thermal characteristic time
 *
 * \return  false if a characteristic time is not positive, true otherwise
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline bool
sde_thermal_model(const sde_context    &c,
                  const particle_view  &pv,
                  cs_lnum_t             p_id,
                  cs_real_t             dt_part,
                  cs_real_t             tempct)
{
  bool retval = true;

  /* Particle temperature, towards the temperature seen at the previous
     time step (_sde_i_temp) */
  if (c.solve_temperature)
    retval = sde_attr_relax(c.cell_wise_integ, pv, p_id, CS_LAGR_TEMPERATURE,
                            dt_part, tempct,
                            pv.attr_n_real(p_id, 1, CS_LAGR_TEMPERATURE_SEEN));

  /* Diameter and mass (_sde_i_diam, _sde_i_mass) */
  if (c.solve_diameter)
    sde_attr_relax(c.cell_wise_integ, pv, p_id, CS_LAGR_DIAMETER,
                   dt_part, 1.0, pv.diameter(p_id));
  if (c.solve_mass)
    sde_attr_relax(c.cell_wise_integ, pv, p_id, CS_LAGR_MASS,
                   dt_part, 1.0, pv.mass(p_id));

  return retval;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Apply the molecular diffusion of a particle position (first order
 *        scheme).
 *
 * S.B. Pope, Turbulent Flows (2000), section 12.7.2, Eq. (12.275):
 *   dX = ... + sqrt(2 Gamma) dW',  Gamma = nu / sc_molecular,
 * with dW' independent of the turbulent increments. Following
 * Eq. (12.277), the same displacement shifts the velocity seen by
 * grad<U>.dX' when the fluid velocity gradient is available
 * (see also T.D. Dreeben and S.B. Pope, J. Fluid Mech. 357, 1998).
 * TODO: Eq. (12.277) also requires a 2 nu Lap<U> drift, whereas
 * viscous_terms only adds nu Lap<U> to the mean drift.
 *
 * \param[in]  c        SDE context
 * \param[in]  pv       particle view
 * \param[in]  p_id     particle id
 * \param[in]  dt_part  time step associated to the particle
 * \param[in]  xi       independent normal random variables
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline void
sde_molecular_diffusion(const sde_context    &c,
                        const particle_view  &pv,
                        cs_lnum_t             p_id,
                        cs_real_t             dt_part,
                        const cs_real_t       xi[3])
{
  const carrier_view &f = c.carrier.phase[0];

  const cs_lnum_t cell_id = pv.cell_id(p_id);
  const cs_real_t nu = f.mu_l[cell_id] / f.rho_f[cell_id];
  const cs_real_t c_diff = sqrt(2. * nu / c.sc_molecular * dt_part);

  cs_real_t *part_coords = pv.coords(p_id);
  cs_real_t dx_m[3];
  for (int i = 0; i < 3; i++) {
    dx_m[i] = c_diff * xi[i];
    part_coords[i] += dx_m[i];
  }

  if (f.grad_vel.size() > 0) {
    cs_real_t *part_vel_seen = pv.velocity_seen(p_id);
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++)
        part_vel_seen[i] += f.grad_vel(cell_id, i, j) * dx_m[j];
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Factors of the extended exponential scheme in the tracer limit
 *        (Minier), for h = dt / T_L: the velocity seen receives d f_u(h)
 *        and the position d T_L g_x(h), where d = sigma^2 T_L dT_L/dx / 2
 *        is the drift of the diffusive limit. f_u = O(h^3) and
 *        g_x = O(h^4) for h << 1, while f_u -> 1 and T_L g_x -> dt for
 *        h >> 1. Small values of h use the Taylor expansions, free of
 *        cancellations.
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE static inline cs_real_t
_ext_tracer_fu(cs_real_t  h)
{
  if (h < 1.e-2)
    return h*h*h / 3. * (1. - h);
  return 1. - exp(-2.*h) - 2.*h*exp(-h);
}

CS_F_HOST_DEVICE static inline cs_real_t
_ext_tracer_gx(cs_real_t  h)
{
  if (h < 1.e-2)
    return h*h*h*h / 12. - h*h*h*h*h / 15.;
  return h + 2.*h*exp(-h) + 2.*expm1(-h) + 0.5*expm1(-2.*h);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Convolution chain of decreasing exponentials,
 *
 * E[l_1, ..., l_n](t) = (exp(-l_1 s) * ... * exp(-l_n s))(t)
 *                     = t^(n-1) int_{simplex} exp(-t sum_i theta_i l_i)
 *
 * (Hermite-Genocchi), with l_i >= 0 and n <= 7. E is the (1, n) entry of
 * exp(t A), A upper bidiagonal with A_ii = -l_i and A_i,i+1 = 1, and it is
 * regular for any coincidence of the rates.
 *
 * The rates are sorted and E is computed on ranges of increasing length:
 * by the recurrence E[l_i..l_j] = (E[l_i..l_j-1] - E[l_i+1..l_j])
 * / (l_j - l_i) when (l_j - l_i) t > 1, by the series around the mean
 * rate m otherwise:
 *
 * E[l_i..l_j](t) = t^(k-1) exp(-m t)
 *                  sum_p (-1)^p h_p((l - m) t) / (k - 1 + p)!,
 *
 * with k = j - i + 1 and h_p the complete homogeneous symmetric
 * polynomials (|(l - m) t| <= 1/2, 18 terms).
 *
 * \param[in]  n       number of rates
 * \param[in]  lam_in  rates
 * \param[in]  t       time
 *
 * \return E[lam_in](t)
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE static inline cs_real_t
_exp_chain(int              n,
           const cs_real_t  lam_in[],
           cs_real_t        t)
{
  const int n_terms = 18;

  cs_real_t lam[7];
  for (int i = 0; i < n; i++) {
    cs_real_t v = lam_in[i];
    int j = i;
    for (; j > 0 && lam[j-1] > v; j--)
      lam[j] = lam[j-1];
    lam[j] = v;
  }

  cs_real_t e[7][7];

  for (int len = 1; len <= n; len++) {
    for (int i = 0; i + len <= n; i++) {
      const int j = i + len - 1;
      const cs_real_t spread = lam[j] - lam[i];
      if (len == 1)
        e[i][j] = exp(-lam[i]*t);
      else if (spread*t > 1.)
        e[i][j] = (e[i][j-1] - e[i+1][j]) / spread;
      else {
        const cs_real_t m = 0.5 * (lam[i] + lam[j]);
        cs_real_t h[n_terms + 1];
        h[0] = 1.;
        for (int p = 1; p <= n_terms; p++)
          h[p] = 0.;
        for (int k = i; k <= j; k++) {
          const cs_real_t x = (lam[k] - m) * t;
          for (int p = 1; p <= n_terms; p++)
            h[p] += x * h[p-1];
        }
        cs_real_t fac = 1.;               /* 1 / (len - 1 + p)! */
        for (int q = 2; q < len; q++)
          fac /= q;
        cs_real_t sum = fac, sgn = 1.;
        for (int p = 1; p <= n_terms; p++) {
          fac /= (len - 1 + p);
          sgn = -sgn;
          sum += sgn * h[p] * fac;
        }
        cs_real_t t_pow = 1.;
        for (int q = 1; q < len; q++)
          t_pow *= t;
        e[i][j] = t_pow * exp(-m*t) * sum;
      }
    }
  }

  return e[0][n-1];
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Additional terms of the extended exponential scheme due to the
 *        gradient of the Lagrangian time scale (Minier), in one direction
 *        of the local frame.
 *
 * With s = sigma^2 dT/dx (T = T_L, tp = tau_p, dt the time step),
 * Minier writes them with beta = s / (T - tp):
 *
 *   ST_Us = beta T (T - tp) [1 - (1 + dt/T) e^{-dt/T}]
 *         - beta T^2 / 2 [1 - e^{-dt/T}]^2
 *         + beta tp^2 / (T + tp)
 *           [T (1 - e^{-dt/T}) - tp e^{-dt/T} (1 - e^{-dt/tp})]
 *
 *   ST_Up = beta T tp^2 / (T + tp) [1 - e^{-dt/tp} e^{-dt/T}]
 *         - beta T dt e^{-dt/T}
 *         + beta T (T - 2 tp) / 2 [1 - e^{-dt/tp}]
 *         + beta T tp (2 T - tp) / (T - tp) [e^{-dt/T} - e^{-dt/tp}]
 *         - beta T^3 / (2 (T - 2 tp)) [e^{-2 dt/T} - e^{-dt/tp}]
 *
 *   ST_x  = beta T tp^2 / (T + tp) dt
 *         + beta T^2 dt e^{-dt/T} - beta T^3 [1 - e^{-dt/T}]
 *         + beta T (T - 2 tp) / 2 [dt - tp (1 - e^{-dt/tp})]
 *         + beta T tp (2 T - tp) / (T - tp)
 *           [T (1 - e^{-dt/T}) - tp (1 - e^{-dt/tp})]
 *         - beta T^3 / (2 (T - 2 tp))
 *           [T / 2 (1 - e^{-2 dt/T}) - tp (1 - e^{-dt/tp})]
 *         - beta T^2 tp^3 / (T + tp)^2 [1 - e^{-dt/tp} e^{-dt/T}]
 *
 * The poles T = tp and T = 2 tp cancel in the sums but each term is
 * singular. With the rates a = 1/T and b = 1/tp, the impulse responses of
 * U_s, U_p and x to the noise are E[a], b E[a, b] and b E[0, a, b]
 * (see _exp_chain), the correlation <gamma Omega>(s) used by the scheme is
 * sigma^2 b E[0, a, 2a, a+b](s), and the same terms read, without pole,
 *
 *   ST_Us = s a^2 b   E[0, a, a, 2a, a+b](dt)
 *   ST_Up = s a^2 b^2 E[0, a, a, 2a, b, a+b](dt)
 *   ST_x  = s a^2 b^2 E[0, 0, a, a, 2a, b, a+b](dt)
 *
 * In the tracer limit tp -> 0, each factor b removes the node b or a+b:
 * ST_Us = ST_Up = s a^2 E[0, a, a, 2a](dt) = s T/2 f_u(dt/T) and
 * ST_x = s a^2 E[0, 0, a, a, 2a](dt) = s T^2/2 g_x(dt/T).
 *
 * \param[in]   s       sigma^2 dT/dx
 * \param[in]   tl      Lagrangian time scale T
 * \param[in]   tp      particle relaxation time tau_p
 * \param[in]   dt      time step
 * \param[out]  st_us   ST_Us
 * \param[out]  st_up   ST_Up
 * \param[out]  st_x    ST_x
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE static inline void
_ext_scheme_terms(cs_real_t   s,
                  cs_real_t   tl,
                  cs_real_t   tp,
                  cs_real_t   dt,
                  cs_real_t  *st_us,
                  cs_real_t  *st_up,
                  cs_real_t  *st_x)
{
  const cs_real_t a = 1. / tl;

  if (tp <= cs_math_epzero * tl) {
    const cs_real_t h = dt * a;
    *st_us = 0.5 * s * tl * _ext_tracer_fu(h);
    *st_up = *st_us;
    *st_x = 0.5 * s * tl * tl * _ext_tracer_gx(h);
    return;
  }

  const cs_real_t b = 1. / tp;
  const cs_real_t lam_x[7] = {0., 0., a, a, 2.*a, b, a + b};
  const cs_real_t lam_p[6] = {0., a, a, 2.*a, b, a + b};
  const cs_real_t lam_s[5] = {0., a, a, 2.*a, a + b};

  const cs_real_t c = s * a * a * b;
  *st_us = c * _exp_chain(5, lam_s, dt);
  *st_up = c * b * _exp_chain(6, lam_p, dt);
  *st_x = c * b * _exp_chain(7, lam_x, dt);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Integral of exp(-r s) over [0, dt], r >= 0.
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE static inline cs_real_t
_glm_exp_integral(cs_real_t  r,
                  cs_real_t  dt)
{
  const cs_real_t x = r * dt;
  if (x < 1.e-8)
    return dt * (1.0 - 0.5 * x);
  return -expm1(-x) / r;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Response kernels of the velocity seen, particle velocity and
 *        position of one mode to its Wiener increment, as sums of
 *        exponentials: k_alpha(s) = sum_i cf[alpha][i] exp(-rate[i] s),
 *        s being the time between the increment and the end of the step.
 *
 * \param[in]   tl    Lagrangian time scale of the mode
 * \param[in]   tp    particle relaxation time
 * \param[out]  rate  rates (0, 1/tl, 1/tp)
 * \param[out]  cf    coefficients for (U_s, U_p, X)
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE static inline void
_glm_response_kernels(cs_real_t  tl,
                      cs_real_t  tp,
                      cs_real_t  rate[3],
                      cs_real_t  cf[3][3])
{
  /* Equal time scales: the kernels have a finite limit, approached by a
     relative shift whose cancellation error remains negligible */
  if (cs::abs(tl - tp) < 1.e-6 * tl)
    tp = tl * (1.0 - 1.e-6);

  const cs_real_t c = tl / (tl - tp);

  rate[0] = 0.;
  rate[1] = 1. / tl;
  rate[2] = 1. / tp;

  cf[0][0] = 0.;      cf[0][1] = 1.;          cf[0][2] = 0.;
  cf[1][0] = 0.;      cf[1][1] = c;           cf[1][2] = -c;
  cf[2][0] = tl;      cf[2][1] = -c * tl;     cf[2][2] = c * tp;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Correlated stochastic increments of the velocity seen, particle
 *        velocity and position of the three modes of a generalized Langevin
 *        model integrated in the eigenbasis of its symmetric drift.
 *
 * The noise of mode a is sum_j L_aj dW_j with L L^T = Qt, the diffusion
 * tensor in the eigenbasis, so that the covariance of the functionals
 * (alpha, a) and (beta, b) is Qt_ab int_0^dt k_alpha,a(s) k_beta,b(s) ds.
 * The 9x9 covariance is factorized by a Cholesky decomposition tolerant of
 * semi-definite matrices.
 *
 * \param[in]   dt      time step
 * \param[in]   tl      Lagrangian time scales of the modes
 * \param[in]   tp      particle relaxation times of the modes
 * \param[in]   qt      diffusion tensor in the eigenbasis of the drift
 * \param[in]   vagaus  Gaussian draws vagaus[alpha][a]
 * \param[out]  incr    increments incr[a][alpha], alpha = U_s, U_p, X
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE static inline void
_glm_noise_increments(cs_real_t        dt,
                      const cs_real_t  tl[3],
                      const cs_real_t  tp[3],
                      const cs_real_t  qt[3][3],
                      const cs_real_t  vagaus[][3],
                      cs_real_t        incr[3][3])
{
  cs_real_t rate[3][3], cf[3][3][3];
  for (int a = 0; a < 3; a++)
    _glm_response_kernels(tl[a], tp[a], rate[a], cf[a]);

  cs_real_t cov[9][9];
  for (int a = 0; a < 3; a++) {
    for (int b = 0; b < 3; b++) {
      for (int al = 0; al < 3; al++) {
        for (int be = 0; be < 3; be++) {
          cs_real_t s = 0.;
          for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++)
              s +=   cf[a][al][i] * cf[b][be][j]
                   * _glm_exp_integral(rate[a][i] + rate[b][j], dt);
          }
          cov[3*a + al][3*b + be] = qt[a][b] * s;
        }
      }
    }
  }

  /* Cholesky factorization, null columns for vanishing pivots */

  cs_real_t tol = 0.;
  for (int m = 0; m < 9; m++)
    tol += cs::abs(cov[m][m]);
  tol *= 1.e-14;

  cs_real_t l[9][9];
  for (int i = 0; i < 9; i++)
    for (int j = 0; j < 9; j++)
      l[i][j] = 0.;

  for (int j = 0; j < 9; j++) {
    cs_real_t d = cov[j][j];
    for (int k = 0; k < j; k++)
      d -= l[j][k] * l[j][k];
    if (d <= tol)
      continue;
    l[j][j] = sqrt(d);
    for (int i = j+1; i < 9; i++) {
      cs_real_t v = cov[i][j];
      for (int k = 0; k < j; k++)
        v -= l[i][k] * l[j][k];
      l[i][j] = v / l[j][j];
    }
  }

  cs_real_t xi[9];
  for (int a = 0; a < 3; a++)
    for (int al = 0; al < 3; al++)
      xi[3*a + al] = vagaus[al][a];

  for (int a = 0; a < 3; a++) {
    for (int al = 0; al < 3; al++) {
      const int m = 3*a + al;
      cs_real_t v = 0.;
      for (int k = 0; k <= m; k++)
        v += l[m][k] * xi[k];
      incr[a][al] = v;
    }
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Integrate the velocity seen, velocity and position SDEs of a
 *        particle over a time step with the 1st order exponential scheme
 *        (Minier & Peirano 2006), for the first carrier phase.
 *
 * With null random variables, this gives the deterministic virtual partner
 * target. Particles with an imposed motion are handled by the caller.
 *
 * \param[in]   c             SDE context
 * \param[in]   pv            particle view
 * \param[in]   p_id          particle id
 * \param[in]   dt_part       time step associated to the particle
 * \param[in]   nor           current step id (for 2nd order scheme)
 * \param[in]   taup          dynamic characteristic time, per phase
 * \param[in]   tlag          fluid Lagrangian time scale, per phase
 * \param[in]   piil          drift term of the velocity seen, per phase
 * \param[in]   bx            diffusion coefficients, per phase
 * \param[in]   vagaus        Gaussian random variables
 * \param[in]   brgaus        Gaussian random variables (Brownian motion)
 * \param[in]   force_p       forces per unit mass on the particle (m/s^2)
 * \param[in]   beta          extended scheme term
 * \param[in]   is_virtual    true for the virtual partner prediction
 * \param[out]  out_coords    new particle coordinates
 * \param[out]  out_vel       new particle velocity
 * \param[out]  out_vel_seen  new velocity seen
 * \param[out]  out_brown_1   Brownian state for the 2nd order scheme,
 *                            or nullptr
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline void
sde_vels_pos_1st_order(const sde_context    &c,
                       const particle_view  &pv,
                       cs_lnum_t             p_id,
                       cs_real_t             dt_part,
                       int                   nor,
                       const cs_real_t       taup[],
                       const cs_real_t       tlag[][3],
                       const cs_real_t       piil[][3],
                       const cs_real_t       bx[][3][3],
                       const cs_real_t       vagaus[][3],
                       const cs_real_t       brgaus[6],
                       const cs_real_t       force_p[3],
                       const cs_real_t       beta[3],
                       bool                  is_virtual,
                       cs_real_t             out_coords[3],
                       cs_real_t             out_vel[3],
                       cs_real_t             out_vel_seen[3],
                       cs_real_t            *out_brown_1)
{
  /* use previous step for t_order == 1 or prediction step
   * and current one for correction step; use current cell for cell-wise */
  const cs_lnum_t cell_id = (c.cell_wise_integ == 1)
                            ? pv.cell_id(p_id)
                            : pv.attr_n_lnum(p_id, 2-nor, CS_LAGR_CELL_ID);

  if (cell_id < 0) {
    for (int i = 0; i < 3; i++) {
      out_coords[i] = 0.;
      out_vel[i] = 0.;
      out_vel_seen[i] = 0.;
    }
    return;
  }

  const int phase_id = 0;
  const carrier_view &f = c.carrier.phase[phase_id];

  /* Initializations*/

  const cs_real_t tkelvi = cs_physical_constants_celsius_to_kelvin;

  cs_real_t ter1f, ter2f, ter3f;
  cs_real_t ter1p, ter2p, ter3p, ter4p, ter5p;
  cs_real_t ter1x, ter2x, ter3x, ter4x, ter5x;
  cs_real_t p11;
  cs_real_t tbrix1, tbrix2, tbriu;
  cs_real_t ter7x = 0., ter7p = 0., ter7f = 0.;

  /* Fluid particles need no change of reference frame, others do */

  bool local_reference_frame = true;
  if (c.shape == CS_LAGR_SHAPE_SPHERE_MODEL && c.modcpl == 0)
    local_reference_frame = false;

  /* Diffusion coefficients and Tl gradient drift, in the local frame */

  cs_real_t bx_r[3], beta_r[3];
  for (int i = 0; i < 3; i++) {
    bx_r[i] = bx[phase_id][i][nor-1];
    beta_r[i] = beta[i];
  }

  /* Whole viscous diffusion of the Reynolds stresses in the noise:
     B.B^T = (C_R - 1) 2/3 eps I + D^nu = b^2 I + D^nu, with the Rotta
     constant C_R raised locally to 1 - 3/(2 eps) lambda_min(D^nu) when
     needed for B.B^T to be positive semi-definite; the drift 1/Tl, which
     scales as C_R, follows. The drift being isotropic, the SDEs are
     integrated exactly in the eigenbasis of B.B^T */

  if (c.visc_noise || c.glm)
    local_reference_frame = true;

  /* Generalized Langevin model: diffusion tensor in the eigenbasis of the
     symmetric drift, filled with the change of reference frame */
  cs_real_t glm_qt[3][3] = {{0., 0., 0.}, {0., 0., 0.}, {0., 0., 0.}};
  cs_real_t glm_d_r[3] = {0., 0., 0.};  /* drift correction, eigenbasis */

  cs_real_3_t loc_fluid_vel;
  cs_real_3_t part_vel_seen_r;
  cs_real_3_t old_part_vel_seen_r;
  cs_real_3_t fluid_vel_r;

  /* Local copies; piil_r is filled in the local reference frame below,
     tlag is already in the local reference frame */
  const int n_phases_r = c.carrier.n_phases;
  assert(n_phases_r <= CS_LAGR_MAX_CARRIER_PHASES);
  cs_real_t piil_r[CS_LAGR_MAX_CARRIER_PHASES][3];
  cs_real_t tlag_r[CS_LAGR_MAX_CARRIER_PHASES][3];
  for (int k = 0; k < n_phases_r; k++) {
    for (int a = 0; a < 3; a++) {
      piil_r[k][a] = piil[k][a];
      tlag_r[k][a] = tlag[k][a];
    }
  }
  cs_real_3_t taup_r;

  /* Get particle coordinates, velocity and velocity seen*/

  const cs_real_t *old_part_vel = pv.velocity_prev(p_id);
  const cs_real_t *old_part_vel_seen = pv.velocity_seen_prev(p_id);
  const cs_real_t *old_part_coords = pv.coords_prev(p_id);
  const cs_real_t *part_vel = pv.velocity(p_id);
  const cs_real_t *part_vel_seen = pv.velocity_seen(p_id);
  const cs_real_t *part_coords = pv.coords(p_id);

  const cs_real_t *start_coords
    = (c.cell_wise_integ == 1) ? part_coords : old_part_coords;

  /* Initialize (without change of frame)*/

  cs_real_t part_vel_r[3] = {part_vel[0], part_vel[1], part_vel[2]};
  cs_real_t old_part_vel_r[3] = {old_part_vel[0],
                                 old_part_vel[1],
                                 old_part_vel[2]};

  cs_real_t force_p_r[3] = {force_p[0], force_p[1], force_p[2]};

  cs_real_t displ_r[3];
  cs_real_t trans_m[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};

  const cs_real_t *ref_coords = part_coords;

  /* Carrier velocity seen at the particle position (previous time step) */

  if (   c.interpol_field == CS_LAGR_INTERPOL_P1
      || c.interpol_field == CS_LAGR_INTERPOL_RT0) {
    for (int i = 0; i < 3; i++) {
      loc_fluid_vel[i] = f.vel(cell_id, i);
      for (int j = 0; j < 3; j++)
        loc_fluid_vel[i] += f.grad_vel(cell_id, i, j)
                          * (ref_coords[j] - c.cell_cen(cell_id, j));
      if (   c.interpol_field_limiter == CS_LAGR_INTERPOL_LIMITER_LOCAL
          && f.cell_vel_min.size() > 0) {
        loc_fluid_vel[i] = cs::clamp(loc_fluid_vel[i],
                                     f.cell_vel_min(cell_id, i),
                                     f.cell_vel_max(cell_id, i));
      }
      else if (c.interpol_field_limiter == CS_LAGR_INTERPOL_LIMITER_GLOBAL) {
        loc_fluid_vel[i] = cs::clamp(loc_fluid_vel[i],
                                     f.vel_min[i],
                                     f.vel_max[i]);
      }
    }
  }
  else {
    for (int i = 0; i < 3; i++)
      loc_fluid_vel[i] = f.vel(cell_id, i);
  }

  for (int i = 0; i < 3; i++) {
    part_vel_seen_r[i] = part_vel_seen[i];
    old_part_vel_seen_r[i] = old_part_vel_seen[i];
    fluid_vel_r[i] = loc_fluid_vel[i];
  }

  for (int i = 0; i < 3; i ++)
    taup_r[i] = taup[phase_id];

  if (local_reference_frame) {

    /* Global reference frame --> local reference frame depending on model
       =================================================================== */

    if (c.glm) {

      /* Symmetric drift G = V diag(g) V^T, g < 0: each mode relaxes with
         the Lagrangian time scale -1/g_a; the noise Q is correlated between
         the modes and is integrated in _glm_noise_increments */
      const cs_real_t g_mat[3][3]
        = {{c.glm_drift(cell_id, 0), c.glm_drift(cell_id, 3),
            c.glm_drift(cell_id, 5)},
           {c.glm_drift(cell_id, 3), c.glm_drift(cell_id, 1),
            c.glm_drift(cell_id, 4)},
           {c.glm_drift(cell_id, 5), c.glm_drift(cell_id, 4),
            c.glm_drift(cell_id, 2)}};
      const cs_real_t q_mat[3][3]
        = {{c.glm_noise(cell_id, 0), c.glm_noise(cell_id, 3),
            c.glm_noise(cell_id, 5)},
           {c.glm_noise(cell_id, 3), c.glm_noise(cell_id, 1),
            c.glm_noise(cell_id, 4)},
           {c.glm_noise(cell_id, 5), c.glm_noise(cell_id, 4),
            c.glm_noise(cell_id, 2)}};
      cs_real_t g_norm = 0.;
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
          g_norm += cs_math_pow2(g_mat[i][j]);

      cs_real_t g_val[3], g_vec[3][3];
      cs_math_33_eig_val_vec(g_mat, 1.e-14 * sqrt(g_norm), g_val, g_vec);

      for (int a = 0; a < 3; a++) {
        tlag_r[phase_id][a] = 1. / cs::max(-g_val[a], cs_math_epzero);
        bx_r[a] = 0.;
        beta_r[a] = 0.;
        for (int i = 0; i < 3; i++)
          trans_m[a][i] = g_vec[i][a];
      }

      for (int a = 0; a < 3; a++) {
        for (int b = 0; b < 3; b++) {
          glm_qt[a][b] = 0.;
          for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
              glm_qt[a][b] += trans_m[a][i] * q_mat[i][j] * trans_m[b][j];
        }
      }

      /* Drift correction of the extended scheme in the eigenbasis */
      if (c.ext_drift.size() > 0) {
        for (int a = 0; a < 3; a++) {
          glm_d_r[a] = 0.;
          for (int i = 0; i < 3; i++)
            glm_d_r[a] += trans_m[a][i] * c.ext_drift(cell_id, i);
        }
      }
    }

    else if (c.visc_noise) {
      const cs_real_t d_mat[3][3]
        = {{c.rij_visc_diff(cell_id, 0), c.rij_visc_diff(cell_id, 3),
            c.rij_visc_diff(cell_id, 5)},
           {c.rij_visc_diff(cell_id, 3), c.rij_visc_diff(cell_id, 1),
            c.rij_visc_diff(cell_id, 4)},
           {c.rij_visc_diff(cell_id, 5), c.rij_visc_diff(cell_id, 4),
            c.rij_visc_diff(cell_id, 2)}};
      cs_real_t d_norm = 0.;
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
          d_norm += cs_math_pow2(d_mat[i][j]);

      cs_real_t q_val[3], q_vec[3][3];
      cs_math_33_eig_val_vec(d_mat, 1.e-14 * sqrt(d_norm), q_val, q_vec);

      /* Local Rotta constant: C_R* / C_R = (1 + 3/2 C0 b*^2/b^2)
         / (1 + 3/2 C0), with b*^2 = max(b^2, -lambda_min(D^nu)) */
      const cs_real_t b2 = cs_math_pow2(bx[phase_id][0][nor-1]);
      const cs_real_t b2_loc = cs::max(b2, -q_val[0]);
      if (b2_loc > b2 && b2 > 0.) {
        const cs_real_t cr_ratio = (1. + 1.5 * c.c0 * b2_loc / b2)
                                 / (1. + 1.5 * c.c0);
        for (int a = 0; a < 3; a++)
          tlag_r[phase_id][a] /= cr_ratio;
      }
      for (int a = 0; a < 3; a++)
        q_val[a] += b2_loc;

      /* Rows of trans_m are the eigenvectors of B.B^T */
      for (int a = 0; a < 3; a++) {
        bx_r[a] = sqrt(cs::max(q_val[a], 0.));
        for (int i = 0; i < 3; i++)
          trans_m[a][i] = q_vec[i][a];
      }

      /* Tl gradient drift B.B^T grad(Tl), taken as 2 d / Tl, d the grouped
         drift of the diffusive limit */
      if (c.extended_t_scheme != 0 && c.ext_drift.size() > 0) {
        const cs_real_t tl = tlag_r[phase_id][0];
        for (int a = 0; a < 3; a++) {
          cs_real_t d_a = 0.;
          for (int i = 0; i < 3; i++)
            d_a += trans_m[a][i] * c.ext_drift(cell_id, i);
          beta_r[a] = 2. * d_a / tl;
        }
      }
    }

    else if (c.shape == CS_LAGR_SHAPE_SPHERE_MODEL) {

      /* Main direction: relative mean velocity <u_p> - <u_s> = <u_r>
         (Minier et al. 2024) */
      cs_real_t dir[3];
      for (int i = 0; i < 3; i++)
        dir[i] = c.stat_vel(cell_id, i) - c.stat_vel_seen(cell_id, i);

      cs_math_3_normalize(dir, dir);

      /* Rotate the frame of reference to the mean relative velocity
         direction, (1, 0, 0) in the local frame by convention, using the
         quaternion (cos(theta/2), sin(theta/2) n_rot) with
         n_rot = dir ^ dir_r normalized, so also dir ^ (dir + dir_r),
         and cos(theta/2) = || dir + dir_r || / 2 */
      cs_real_t n_rot[3];
      const cs_real_t dir_r[3] = {1.0, 0.0, 0.0};

      cs_real_t dir_p_dir_r[3] = {dir[0] + dir_r[0],
                                  dir[1] + dir_r[1],
                                  dir[2] + dir_r[2]};
      cs_real_t dir_p_dir_r_normed[3];
      cs_math_3_normalize(dir_p_dir_r, dir_p_dir_r_normed);

      /* dir ^ (dir + dir_r) / || dir + dir_r || = sin(theta/2) n_rot */
      cs_math_3_cross_product(dir, dir_p_dir_r_normed, n_rot);

      /* The division handles the degenerate case where dir is null */
      const cs_real_t euler[4] =
      {  cs_math_3_norm(dir_p_dir_r)
        / (cs_math_3_norm(dir) + cs_math_3_norm(dir_r)),
            n_rot[0],
            n_rot[1],
            n_rot[2]};

      trans_m[0][0] = 2.*(euler[0]*euler[0]+euler[1]*euler[1]-0.5);
      trans_m[0][1] = 2.*(euler[1]*euler[2]+euler[0]*euler[3]);
      trans_m[0][2] = 2.*(euler[1]*euler[3]-euler[0]*euler[2]);
      trans_m[1][0] = 2.*(euler[1]*euler[2]-euler[0]*euler[3]);
      trans_m[1][1] = 2.*(euler[0]*euler[0]+euler[2]*euler[2]-0.5);
      trans_m[1][2] = 2.*(euler[2]*euler[3]+euler[0]*euler[1]);
      trans_m[2][0] = 2.*(euler[1]*euler[3]+euler[0]*euler[2]);
      trans_m[2][1] = 2.*(euler[2]*euler[3]-euler[0]*euler[1]);
      trans_m[2][2] = 2.*(euler[0]*euler[0]+euler[3]*euler[3]-0.5);

    }

    else if (c.shape == CS_LAGR_SHAPE_SPHEROID_JEFFERY_MODEL) {

      /* Euler parameters of the spheroid (Jeffery) */
      const cs_real_t *euler = pv.attr_real_ptr(p_id, CS_LAGR_EULER);

      trans_m[0][0] = 2.*(euler[0]*euler[0]+euler[1]*euler[1]-0.5);
      trans_m[0][1] = 2.*(euler[1]*euler[2]+euler[0]*euler[3]);
      trans_m[0][2] = 2.*(euler[1]*euler[3]-euler[0]*euler[2]);
      trans_m[1][0] = 2.*(euler[1]*euler[2]-euler[0]*euler[3]);
      trans_m[1][1] = 2.*(euler[0]*euler[0]+euler[2]*euler[2]-0.5);
      trans_m[1][2] = 2.*(euler[2]*euler[3]+euler[0]*euler[1]);
      trans_m[2][0] = 2.*(euler[1]*euler[3]+euler[0]*euler[2]);
      trans_m[2][1] = 2.*(euler[2]*euler[3]-euler[0]*euler[1]);
      trans_m[2][2] = 2.*(euler[0]*euler[0]+euler[3]*euler[3]-0.5);

    }

    else { /* CS_LAGR_SHAPE_SPHEROID_STOC_MODEL (checked on host) */

      assert(c.shape == CS_LAGR_SHAPE_SPHEROID_STOC_MODEL);

      /* Rotation matrix for the stochastic model */
      const cs_real_t *orient_loc = pv.attr_real_ptr(p_id, CS_LAGR_ORIENTATION);
      cs_real_t singularity_axis[3] = {1.0, 0.0, 0.0};

      /* Rotation vector and angle */
      cs_real_t n_rot[3];
      cs_math_3_cross_product(orient_loc, singularity_axis, n_rot);
      cs_math_3_normalize(n_rot, n_rot);
      cs_real_t cosa = cs_math_3_dot_product(orient_loc, singularity_axis);
      cs_real_t sina = sin(acos(cosa));

      trans_m[0][0] = cosa + cs_math_pow2(n_rot[0])*(1.0 - cosa);
      trans_m[0][1] = n_rot[0]*n_rot[1]*(1.0 - cosa) - n_rot[2]*sina;
      trans_m[0][2] = n_rot[0]*n_rot[2]*(1.0 - cosa) + n_rot[1]*sina;
      trans_m[1][0] = n_rot[0]*n_rot[1]*(1.0 - cosa) + n_rot[2]*sina;
      trans_m[1][1] = cosa + cs_math_pow2(n_rot[1])*(1.0 - cosa);
      trans_m[1][2] = n_rot[1]*n_rot[2]*(1.0 - cosa) - n_rot[0]*sina;
      trans_m[2][0] = n_rot[0]*n_rot[2]*(1.0 - cosa) - n_rot[1]*sina;
      trans_m[2][1] = n_rot[1]*n_rot[2]*(1.0 - cosa) + n_rot[0]*sina;
      trans_m[2][2] = cosa + cs_math_pow2(n_rot[2])*(1.0 - cosa);

    }

    /* 1.1 - particle velocity */

    cs_math_33_3_product(trans_m, old_part_vel, old_part_vel_r);

    /* 1.2 - flow-seen velocity  */

    cs_math_33_3_product(trans_m, old_part_vel_seen, old_part_vel_seen_r);

    /* 1.3 Particle force: - pressure gradient/romp + external force + g */

    cs_math_33_3_product(trans_m, force_p, force_p_r);

    /* 1.4 - flow velocity  (current and previous) */

    cs_math_33_3_product(trans_m, loc_fluid_vel, fluid_vel_r);

    /* 1.5 - "piil" term    */

    cs_math_33_3_product(trans_m, piil[phase_id], piil_r[phase_id]);

    /* 1.6 - taup  */

    if (   c.shape == CS_LAGR_SHAPE_SPHEROID_STOC_MODEL
        || c.shape == CS_LAGR_SHAPE_SPHEROID_JEFFERY_MODEL) {

      const cs_real_t *radii = pv.attr_real_ptr(p_id, CS_LAGR_RADII);
      const cs_real_t *s_p = pv.attr_real_ptr(p_id, CS_LAGR_SHAPE_PARAM);

      taup_r[0] = 3.0 / 8.0 * taup[phase_id]
        * (radii[0] * radii[0] * s_p[0] + s_p[3])
        / pow(radii[0] * radii[1] * radii[2], 2.0 / 3.0);
      taup_r[1] = 3.0 / 8.0 * taup[phase_id]
        * (radii[1] * radii[1] * s_p[1] + s_p[3])
        / pow(radii[0] * radii[1] * radii[2], 2.0 / 3.0);
      taup_r[2] = 3.0 / 8.0 * taup[phase_id]
        * (radii[2] * radii[2] * s_p[2] + s_p[3])
        / pow(radii[0] * radii[1] * radii[2], 2.0 / 3.0);
    }
  }

  /* Correlated stochastic increments of the generalized Langevin model */

  cs_real_t glm_incr[3][3] = {{0., 0., 0.}, {0., 0., 0.}, {0., 0., 0.}};
  if (c.glm)
    _glm_noise_increments(dt_part,
                          tlag_r[phase_id],
                          taup_r,
                          glm_qt,
                          vagaus,
                          glm_incr);

  /* Integration of the SDE on the particles
   * ======================================= */

  for (int id = 0; id < 3; id++) {

    /* Velocity induced by a force by unit mass */
    cs_real_t v_lim = force_p_r[id] * taup_r[id];

    /* Analytical coefficients and covariances (Minier & Peirano 2006) */
    cs_lagr_sde_step_coeffs_t sc;
    _lagr_sde_compute_step_coeffs(dt_part,
                                  taup_r[id],
                                  tlag_r[phase_id][id],
                                  bx_r[id],
                                  &sc);

    /* Carrier fluid velocity seen mean drift */
    cs_real_t tci =   piil_r[phase_id][id] * tlag_r[phase_id][id]
                    + fluid_vel_r[id];

    /* Flow-seen velocity terms (Table 4) */
    ter1f = old_part_vel_seen_r[id] * sc.exp_tlag;
    ter2f = tci * (1.0 - sc.exp_tlag);
    p11   = sqrt(cs::max(0.0, sc.var_gam));
    ter3f = (c.glm) ? glm_incr[id][0] : p11 * vagaus[0][id];

    /* Particle velocity terms (Table 4) */
    ter1p = old_part_vel_r[id] * sc.exp_taup;
    ter2p = old_part_vel_seen_r[id] * sc.d1;
    ter3p = tci * (sc.e1 - sc.d1);
    ter4p = v_lim * sc.e1;

    /* Particle position terms (Table 4) */
    ter1x = sc.a1 * old_part_vel_r[id];
    ter2x = sc.b1 * old_part_vel_seen_r[id];
    ter3x = sc.c1 * tci;
    ter4x = (dt_part - sc.a1) * v_lim;

    /* Additional drift terms when gradient of Tl is not negligible
       (extended scheme, see _ext_scheme_terms); beta = sigma^2 grad(Tl) */
    if (c.glm) {
      /* Generalized model: sigma^2 grad(Tl) = 2 d / Tl, d the drift of the
         diffusive limit, in the tracer limit (the particle velocity follows
         the velocity seen) */
      const cs_real_t tl = tlag_r[phase_id][id];
      _ext_scheme_terms(2. * glm_d_r[id] / tl, tl, 0., dt_part,
                        &ter7f, &ter7p, &ter7x);
    }
    else if (c.drsm && cs::abs(beta_r[id]) > 0.) {
      _ext_scheme_terms(beta_r[id], tlag_r[0][id], taup_r[id], dt_part,
                        &ter7f, &ter7p, &ter7x);
    }
    else {
      ter7x = 0.0;
      ter7p = 0.0;
      ter7f = 0.0;
    }

    /* Stochastic increments via Cholesky decomposition */
    if (c.glm) {
      ter5p = glm_incr[id][1];
      ter5x = glm_incr[id][2];
    }
    else
      _lagr_sde_cholesky_increments(p11,
                                    sc.cov_gam_ggam,
                                    sc.cov_gam_omega,
                                    sc.var_ggam,
                                    sc.cov_ggam_omega,
                                    sc.var_omega,
                                    vagaus[0][id],
                                    vagaus[1][id],
                                    vagaus[2][id],
                                    &ter5p,
                                    &ter5x);

    /* Brownian motion (based on the first carrier phase) */
    if (c.lamvbr == 1) {

      /* Temperature seen */
      cs_real_t tempf;
      if (f.temperature.size() > 0) {
        if (c.temperature_scale == CS_TEMPERATURE_SCALE_KELVIN)
          tempf = f.temperature(cell_id);
        else /* if (t_scl == CS_TEMPERATURE_SCALE_CELSIUS) */
          tempf = f.temperature(cell_id) + tkelvi;
      }
      else {
        tempf = c.t0;
        if (c.temperature_scale == CS_TEMPERATURE_SCALE_CELSIUS)
          tempf += tkelvi;
      }

      const cs_real_t p_mass = pv.mass(p_id);

      cs_real_t ddbr = sqrt(2.0 * _k_boltz * tempf / (p_mass * taup_r[id]));

      cs_real_t tix2 =   cs_math_pow2((taup_r[id] * ddbr))
        * (dt_part - taup_r[id] * (1.0 - sc.exp_taup) * (3.0 - sc.exp_taup)
                   / 2.0);
      cs_real_t tiu2 =   ddbr * ddbr * taup_r[id]
                       * (1.0 - exp(-2.0 * dt_part / taup_r[id])) / 2.0;

      cs_real_t tixiu =
        cs_math_pow2((ddbr * taup_r[id] * (1.0 - sc.exp_taup))) / 2.0;

      tbrix2 = tix2 - (tixiu * tixiu) / tiu2;

      if (tbrix2 > 0.0)
        tbrix2 = sqrt(tbrix2) * brgaus[id];
      else
        tbrix2 = 0.0;

      if (tiu2 > 0.0)
        tbrix1 = tixiu / sqrt(tiu2) * brgaus[id + 3];
      else
        tbrix1 = 0.0;

      if (tiu2 > 0.0) {
        tbriu = sqrt(tiu2) * brgaus[id + 3];
        if (!is_virtual && c.t_order == 2 && out_brown_1 != nullptr)
          *out_brown_1 = sqrt(tiu2);
      }
      else {
        tbriu = 0.0;
        if (!is_virtual && c.t_order == 2 && out_brown_1 != nullptr)
          *out_brown_1 = 0.;
      }
    }
    else {
      tbrix1 = 0.0;
      tbrix2 = 0.0;
      tbriu  = 0.0;
    }

    /* Finalize increments */

    /* trajectory */
    displ_r[id] = ter1x + ter2x + ter3x + ter4x + ter5x + ter7x
                + tbrix1 + tbrix2;

    /* particle velocity */
    part_vel_r[id] = ter1p + ter2p + ter3p + ter4p + ter5p + ter7p + tbriu;

    /* flow-seen velocity */
    part_vel_seen_r[id] = ter1f + ter2f + ter3f + ter7f;

  }

  /* Reference frame change: --> back to global reference frame
   * NB: Inverse transformation: transpose of trans_m
   * ================================================ */

  if (local_reference_frame) {

    cs_real_t displ[3];
    cs_math_33t_3_product(trans_m, displ_r, displ);
    for (int id = 0; id < 3; id++)
      out_coords[id] = start_coords[id] + displ[id];

    cs_math_33t_3_product(trans_m, part_vel_r, out_vel);
    cs_math_33t_3_product(trans_m, part_vel_seen_r, out_vel_seen);
  }

  else {
    for (int id = 0; id < 3; id++) {
      out_coords[id] = start_coords[id] + displ_r[id];
      out_vel[id] = part_vel_r[id];
      out_vel_seen[id] = part_vel_seen_r[id];
    }
  }
}

} // namespace cs::lagr

/*----------------------------------------------------------------------------*/

#endif /* CS_LAGR_SDE_PRIV_H */
