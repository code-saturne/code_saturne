/*============================================================================
 * Methods for particle deposition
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
 * Functions dealing with particle deposition
 *============================================================================*/

#include "base/cs_defs.h"
#include "base/cs_math.h"

/*----------------------------------------------------------------------------
 * Standard C library headers
 *----------------------------------------------------------------------------*/

#include <math.h>

/*----------------------------------------------------------------------------
 *  Local headers
 *----------------------------------------------------------------------------*/

#include "bft/bft_printf.h"

#include "base/cs_math.h"
#include "base/cs_mem.h"
#include "mesh/cs_mesh.h"
#include "mesh/cs_mesh_quantities.h"
#include "base/cs_physical_constants.h"
#include "pprt/cs_physical_model.h"
#include "base/cs_profiling.h"
#include "base/cs_prototypes.h"
#include "base/cs_random.h"
#include "base/cs_rotation.h"
#include "base/cs_thermal_model.h"
#include "turb/cs_turbulence_model.h"

#include "lagr/cs_lagr.h"
#include "lagr/cs_lagr_adh.h"
#include "lagr/cs_lagr_deposition_model.h"
#include "lagr/cs_lagr_event.h"
#include "lagr/cs_lagr_roughness.h"
#include "lagr/cs_lagr_tracking.h"
#include "lagr/cs_lagr_prototypes.h"

/*----------------------------------------------------------------------------
 *  Header for the current file
 *----------------------------------------------------------------------------*/

#include "lagr/cs_lagr_sde.h"

/*----------------------------------------------------------------------------*/

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*============================================================================
 * Static global variables
 *============================================================================*/

/* Boltzmann constant */
static const double _k_boltz = 1.38e-23;
static constexpr cs_real_t f_corr   = 1.7009;
static constexpr cs_real_t g_corr = 0.73999;
/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*============================================================================
 * Private function prototypes (definitions follow)
 *============================================================================*/

/*============================================================================
 * Private function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add a resulspension event
 *
 * TODO add additional info to events.
 *
 * \param[in]  events             pointer to events set
 * \param[in]  p_set              reference to particle set
 * \param[in]  p_id               particle id
 * \param[in]  face_id            associated face id
 * \param[in]  particle_velocity  velocity after event
 */
/*----------------------------------------------------------------------------*/

static void
_add_resuspension_event(cs_lagr_event_set_t     *events,
                        cs_lagr_particle_set_t  &p_set,
                        cs_lnum_t                p_id,
                        cs_lnum_t                face_id,
                        const cs_real_t          particle_velocity[3])
{
  cs_lnum_t event_id = events->n_events;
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

  auto *e_flag = cs_lagr_events_attr_get_ptr<cs_lnum_t>(events,
                                                        event_id,
                                                        CS_LAGR_E_FLAG);

  auto *e_vel_post = cs_lagr_events_attr_get_ptr<cs_real_t>(events,
                                                            event_id,
                                                            CS_LAGR_E_VELOCITY);

  *e_flag = *e_flag | CS_EVENT_RESUSPENSION;

  for (int k = 0; k < 3; k++)
    e_vel_post[k] = particle_velocity[k];

  events->n_events += 1;
}

/*============================================================================
 * Private function definitions
 *============================================================================*/

/* f(x) = x * (1 - exp(-1/x)) */
static inline double
_x_expm1(double x) {
  // use expm1 for stability
  return -x * expm1(-1.0 / x);
}

/* f'(x) = 1 - exp(-1/x) + exp(-1/x)/x
         = - expm1(-1/x) + exp(-1/x)/x
*/
static inline double
_x_expm1_p(double x)
{
  double invx = 1.0 / x;
  double e = exp(-invx);
  return -expm1(-invx) - e * invx;
}


// secant slope (f(b)-f(a)) / (b-a), numerically stable
static inline double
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

static inline double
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

static inline double
_secant_ter7x(double a,
              double b) {
  const double eps = 1e-12;
  double h = b - a;
  if (cs::abs(h) < eps * 0.5 * (a + b)) {
    // if b ≈ a: use average of derivatives for stability
    return 0.5 * (_x_expm1_p(a) + _x_expm1_p(b));
  } else {
    // standard difference quotient
    return (_x_expm1(b) - _x_expm1(a)) / h;
  }
}

static inline double
_secant_ter7p(double a,
              double b) {
  const double eps = 1e-12;
  double h = b - a;
  if (cs::abs(h) < eps * 0.5 * (a + b)) {
    // if b ≈ a: use average of derivatives for stability
    return 0.5 * (exp(-1./a)/(a*a) + exp(-1./b)/(b*b));
  } else {
    // standard difference quotient
    return (exp(-1./b) - exp(-1./a)) / h;
  }
}

/* Secant quotient for <gamma, Gamma> integral:
 * (I(tlag) - I(taup)) / (tlag - taup)
 * where I(s) = \int_0^{dt} exp(-u/tlag) exp(-u/s) du
 */
static inline double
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
static inline double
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
static inline double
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
static inline double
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
static inline double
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
static inline void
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
static inline void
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
static inline void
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

/*----------------------------------------------------------------------------*/
/*! \brief Integration of SDEs by 1st order time scheme for one particle
 *  multiphase variant
 *
 * \param[in]  p_set     reference to particle set
 * \param[in]  p_id      particle index in set
 * \param[in]  dt_part   remaining time step associated to the particle
 * \param[in]  nor       current step id (for 2nd order scheme)
 * \param[in]  taup      dynamic characteristic time
 * \param[in]  tlag      lagrangian fluid characteristic time
 * \param[in]  piil      term in integration of up sdes
 * \param[in]  bx        turbulence characteristics
 * \param[in]  vagaus    gaussian random variables
 * \param[in]  brgaus    gaussian random variables
 * \param[in]  force_p   forces per mass unit on particles (m/s^2)
 * \param[in]  beta      proportional to the gradient of T_lag
 */
/*----------------------------------------------------------------------------*/
void
_sde_vels_pos_1_st_order_time_integ_mp(cs_lagr_particle_set_t         &p_set,
                                       cs_lnum_t                       p_id,
                                       cs_real_t                       dt_part,
                                       int                             nor,
                                       const cs_array<cs_real_t>&      taup,
                                       const cs_array_2d<cs_real_t>&   tlag,
                                       const cs_array_2d<cs_real_t>&   piil,
                                       const cs_array_3d<cs_real_t>&   bx,
                                       const cs_array_2d<cs_real_t>&   vagaus,
                                       const cs_real_6_t               brgaus,
                                       const cs_real_3_t               force_p,
                                       const cs_real_3_t               beta)
{

  CS_PROFILE_FUNC_RANGE();

  /* use previous step for t_order == 1 or prediction step
   * and current one for correction step; use current cell for cell-wise */
  cs_lnum_t cell_id = (cs_glob_lagr_time_scheme->cell_wise_integ == 1)
                      ? p_set.attr_lnum(p_id, CS_LAGR_CELL_ID)
                      : p_set.attr_n_lnum(p_id, 2-nor, CS_LAGR_CELL_ID);

  if (cell_id < 0)
    return;
  cs_lagr_extra_module_t *extra_i = cs_get_lagr_extra_module();
  cs_lagr_extra_module_t *extra = extra_i;
  const int n_phases = extra->n_phases;

  /* Initializations*/

  cs_real_t tkelvi = cs_physical_constants_celsius_to_kelvin;

  cs_real_t aux1 = 0., aux2 = 0., aux3 = 0., aux4 = 0., aux5 = 0., aux7 = 0.;
  cs_real_t aux1m, aux3m, aux44, aux6, aux8, aux9, aux10, aux11;
  cs_real_t ter1f[n_phases], ter2f[n_phases], ter3f[n_phases];
  cs_real_t ter1p, ter2p[n_phases], ter3p[n_phases], ter4p, ter5p;
  cs_real_t ter6p[n_phases];
  cs_real_t ter1x, ter2x[n_phases], ter3x[n_phases], ter4x, ter5x;
  cs_real_t ter6x[n_phases];

  // Terms of the reduction matrix
  cs_real_t p11[n_phases];
  // Terms of the covariance matrix for the Gauss vector
  cs_real_t gam2[n_phases];
  cs_real_t gam_gagam[n_phases], gagam2;
  cs_real_t gam_ome[n_phases], gagam_ome, ome2;
  cs_real_t tbrix1, tbrix2, tbriu;
  cs_real_t ter7x, ter7p, ter7f;
  ter7x = 0.;
  ter7p = 0.;
  ter7f = 0.;

  const int _prev_id = (extra->vel->n_time_vals > 1) ? 1 : 0;

  const cs_temperature_scale_t t_scl = cs_glob_thermal_model->temperature_scale;

  /* cvar_vel cannot be arrayed for now because we would need to get n_cells ? */
  const cs_real_3_t **cvar_vel = nullptr;
  CS_MALLOC(cvar_vel, n_phases, const cs_real_3_t *);
  for (int phase_id = 0; phase_id < n_phases; phase_id++)
    cvar_vel[phase_id] =
      (const cs_real_3_t *)(extra_i[phase_id].vel->vals[_prev_id]);

  /* Fluid particles need no change of reference frame, others do */

  bool local_reference_frame = true;
  if (   cs_glob_lagr_model->shape == CS_LAGR_SHAPE_SPHERE_MODEL
      && cs_glob_lagr_model->modcpl == 0)
    local_reference_frame = false;

  /* Obtain the mean particle velocity for each cell, if present */

  cs_field_t *stat_vel = nullptr;
  cs_field_t *stat_vel_s = nullptr;

  if (   cs_glob_lagr_model->shape == CS_LAGR_SHAPE_SPHERE_MODEL
      && cs_glob_lagr_model->modcpl) {
    int stat_type = cs_lagr_stat_type_from_attr_id(CS_LAGR_VELOCITY);
    stat_vel = cs_lagr_stat_get_moment(stat_type,
                                       CS_LAGR_STAT_GROUP_PARTICLE,
                                       CS_LAGR_MOMENT_MEAN,
                                       0, -1);
    stat_type = cs_lagr_stat_type_from_attr_id(CS_LAGR_VELOCITY_SEEN);
    stat_vel_s = cs_lagr_stat_get_moment(stat_type,
                                       CS_LAGR_STAT_GROUP_PARTICLE,
                                       CS_LAGR_MOMENT_MEAN,
                                       0, -1);
  }

  /* Local arrays on the stack (no allocation in this per-particle
     function); tlag is already in the local reference frame */
  assert(n_phases <= CS_LAGR_MAX_CARRIER_PHASES);
  cs_real_t lambda[CS_LAGR_MAX_CARRIER_PHASES] = {};
  cs_real_t loc_fluid_vel[CS_LAGR_MAX_CARRIER_PHASES][3] = {};
  cs_real_t part_vel_seen_r[CS_LAGR_MAX_CARRIER_PHASES][3] = {};
  cs_real_t old_part_vel_seen_r[CS_LAGR_MAX_CARRIER_PHASES][3] = {};
  cs_real_t fluid_vel_r[CS_LAGR_MAX_CARRIER_PHASES][3] = {};
  cs_real_t tlag_r[CS_LAGR_MAX_CARRIER_PHASES][3];
  cs_real_t piil_r[CS_LAGR_MAX_CARRIER_PHASES][3];
  cs_real_t taup_r[CS_LAGR_MAX_CARRIER_PHASES][3] = {};
  for (int k = 0; k < n_phases; k++) {
    for (int a = 0; a < 3; a++) {
      tlag_r[k][a] = tlag(k, a);
      piil_r[k][a] = piil(k, a);
    }
  }

  /* Integrate SDE's over particles
   * Note: new particles will be integrated at the next time step, otherwise
   * positions might be overwritten */

  const cs_real_t *cell_cen = cs_glob_mesh_quantities->cell_cen[cell_id];

  /* Get particle coordinates, velocity and velocity seen*/

  /* --> lambda represents the fraction of time spent in phase_id (normalized)
  In this variable we can take into account several different physical Properties
  such as: "the particle cannot exit phase x" for example */
  for (int phase_id = 0; phase_id < n_phases; phase_id++) {
    if (cs_glob_lagr_model->cs_used == 0)
      lambda[phase_id] = extra_i[phase_id].alpha->val[cell_id];
    else
      lambda[phase_id] = 1.;
  }

  /* Get particle coordinates, velocity and velocity seen*/

  auto *old_part_vel      =
    p_set.attr_n_real_ptr(p_id, 1, CS_LAGR_VELOCITY);
  auto *old_part_vel_seen =
    p_set.attr_n_real_ptr(p_id, 1, CS_LAGR_VELOCITY_SEEN);
  auto *old_part_coords   =
    p_set.attr_n_real_ptr(p_id, 1, CS_LAGR_COORDS);
  auto *part_vel          =
    p_set.attr_real_ptr(p_id, CS_LAGR_VELOCITY);
  auto *part_vel_seen     =
    p_set.attr_real_ptr(p_id, CS_LAGR_VELOCITY_SEEN);
  auto *part_coords       =
    p_set.attr_real_ptr(p_id, CS_LAGR_COORDS);

  int imposed_motion = p_set.flag(p_id, CS_LAGR_PART_IMPOSED_MOTION);
  if (imposed_motion) {
    cs_real_t disp[3] = {0., 0., 0.};

    cs_user_lagr_imposed_motion(p_set,
                                p_id,
                                old_part_coords,
                                dt_part,
                                disp);

    for (cs_lnum_t id = 0; id < 3; id++) {

      part_coords[id] = old_part_coords[id] + disp[id];

      for (int phase_id = 0; phase_id < n_phases; phase_id++)
        part_vel_seen[3 * phase_id + id] =  0.0;

      part_vel[id] = disp[id] / dt_part;

    }
    return;
  } /* End IMPOSED_MOTION */

  /* Initialize (without change of frame)*/

  cs_real_t part_vel_r[3] = {part_vel[0], part_vel[1], part_vel[2]};
  cs_real_t old_part_vel_r[3] = {old_part_vel[0],
                                 old_part_vel[1],
                                 old_part_vel[2]};

  cs_real_t force_p_r[3] = {force_p[0], force_p[1], force_p[2]};
  cs_real_t taup_rm[3] = {0., 0., 0.};

  cs_real_t displ_r[3];
  cs_real_t trans_m[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};

  /* resolve SDEs*/
  for (int phase_id = 0; phase_id < n_phases; phase_id++) {
    if (   cs_glob_lagr_time_scheme->interpol_field == CS_LAGR_INTERPOL_P1
        || cs_glob_lagr_time_scheme->interpol_field == CS_LAGR_INTERPOL_RT0) {
      for (int i = 0; i < 3; i++) {
        loc_fluid_vel[phase_id][i] = cvar_vel[phase_id][cell_id][i];
        for (int j = 0; j < 3; j++)
          loc_fluid_vel[phase_id][i] += extra_i[phase_id].grad_vel[cell_id][i][j]
                            * (part_coords[j] - cell_cen[j]);
        if (cs_glob_lagr_time_scheme->interpol_field_limiter
            == CS_LAGR_INTERPOL_LIMITER_LOCAL
            && extra_i[phase_id].cell_vel_min != nullptr) {
          loc_fluid_vel[phase_id][i]
            = cs::clamp(loc_fluid_vel[phase_id][i],
                        extra_i[phase_id].cell_vel_min[cell_id][i],
                        extra_i[phase_id].cell_vel_max[cell_id][i]);
        }
        else if (cs_glob_lagr_time_scheme->interpol_field_limiter
                 == CS_LAGR_INTERPOL_LIMITER_GLOBAL) {
          loc_fluid_vel[phase_id][i]
            = cs::clamp(loc_fluid_vel[phase_id][i],
                        extra_i[phase_id].vel_min[i],
                        extra_i[phase_id].vel_max[i]);
        }
      }
    }
    else {
      for (int i = 0; i < 3; i++) {
        loc_fluid_vel[phase_id][i] = cvar_vel[phase_id][cell_id][i];
      }
    }

    for (int i = 0; i < 3; i++) {
      part_vel_seen_r[phase_id][i] = part_vel_seen[phase_id * 3 + i];
      old_part_vel_seen_r[phase_id][i] = old_part_vel_seen[phase_id * 3 + i];
      fluid_vel_r[phase_id][i] = loc_fluid_vel[phase_id][i];
    }

    for (int i = 0; i < 3; i ++) {
      taup_r[phase_id][i] = taup(phase_id);
      taup_rm[i] += lambda[phase_id] / taup_r[phase_id][i];
    }
  }

  for (int i = 0; i < 3; i ++)
    taup_rm[i] = 1./taup_rm[i];

  if (local_reference_frame) {

    /* Global reference frame --> local reference frame depending on model
       =================================================================== */

    switch (cs_glob_lagr_model->shape) {

    case CS_LAGR_SHAPE_SPHERE_MODEL:
      {
        /* Compute the main direction in the global reference
         * frame */
        cs_real_t dir[3];

        /* Obtain the mean particle velocity for each cell */
        const cs_real_t *mean_part_vel_p = stat_vel->val + (cell_id * 3);
        const cs_real_t *mean_part_vel_s = stat_vel_s->val + (cell_id * 3);

        /* Get Relative mean velocity */
        /* Relative mean velocity
         * <u_p> - <u_s> = <u_r>
         * See Minier et al 2024.
         * */
        for (cs_lnum_t i = 0; i < 3; i++)
          dir[i] = mean_part_vel_p[i] - mean_part_vel_s[i];

        cs_math_3_normalize(dir, dir);

        // Rotate the frame of reference with respect to the
        // mean relative velocity direction.

        // The rotation axis is the result of the cross product between
        // the new direction vector and the main axis.
        cs_real_t n_rot[3];
        /* the direction in the local reference frame "_r" is (1, 0, 0)
         * by convention */
        const cs_real_t dir_r[3] = {1.0, 0.0, 0.0};

        // Use quaternion (cos(theta/2), sin(theta/2) n_rot)
        // where n_rot = dir ^ dir_r normalised
        // so also       dir ^ (dir + dir_r)
        //
        // cos(theta/2) = || dir + dir_r|| / 2
        cs_real_t dir_p_dir_r[3] = {dir[0] + dir_r[0],
                                    dir[1] + dir_r[1],
                                    dir[2] + dir_r[2]};
        cs_real_t dir_p_dir_r_normed[3];
        cs_math_3_normalize(dir_p_dir_r, dir_p_dir_r_normed);

        /* dir ^(dir + dir_r) / || dir + dir_r|| = sin(theta/2) n_rot
         * for the quaternion */
        cs_math_3_cross_product(dir, dir_p_dir_r_normed, n_rot);

        /* quaternion, could be normalized afterwards
         *
         * Note that the division seems stupid but is not
         * in case of degenerated case where dir is null
         * */
        const cs_real_t euler[4]
          = {cs_math_3_norm(dir_p_dir_r) / (cs_math_3_norm(dir)
              + cs_math_3_norm(dir_r)),
            n_rot[0],
            n_rot[1],
            n_rot[2]};
        // Compute the matrix to change the Frame of Reference
        // using the function to transform the 4 euler parameters into a rotation
        cs_math_quaternions_into_33_rotation(euler, trans_m);

      }
      break;

    case CS_LAGR_SHAPE_SPHEROID_JEFFERY_MODEL:
      {
        // Use Euler angles for spheroids (Jeffery)
        const cs_real_t *euler = p_set.attr_real_ptr(p_id, CS_LAGR_EULER);

        // Call function to transform the 4 euler parameters into a rotation
        cs_math_quaternions_into_33_rotation(euler, trans_m);
      }
      break;

    case CS_LAGR_SHAPE_SPHEROID_STOC_MODEL:
      {
        // Use rotation matrix for stochastic model
        cs_real_t *orient_loc = p_set.attr_real_ptr(p_id, CS_LAGR_ORIENTATION);
        cs_real_t singularity_axis[3] = {1.0, 0.0, 0.0};
        // Get vector for rotation
        cs_real_t n_rot[3];
        cs_math_3_cross_product(orient_loc, singularity_axis, n_rot);
        cs_math_3_normalize(n_rot, n_rot);
        // Compute rotation angle
        cs_real_t cosa = cs_math_3_dot_product(orient_loc, singularity_axis);
        cs_real_t sina = sin(acos(cosa));

        // Compute the rotation matrix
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
        break;

      default:
        assert(0);
        bft_error
          (__FILE__, __LINE__, 0,
           _("Change of reference frame not implemented\n"));

      }

    /* 1.1 - particle velocity */

    cs_math_33_3_product(trans_m, old_part_vel, old_part_vel_r);

    /* 1.2 - flow-seen velocity  */

    for (int phase_id = 0; phase_id < n_phases; phase_id++)
      cs_math_33_3_product(trans_m,
          old_part_vel_seen + 3*phase_id,
          old_part_vel_seen_r[phase_id]);

    /* 1.3 Particle force: - pressure gradient/romp + external force + g */

    cs_math_33_3_product(trans_m, force_p, force_p_r);

    for (int phase_id = 0; phase_id < n_phases; phase_id ++) {
      /* 1.4 - flow velocity  (current and previous) */

      cs_math_33_3_product(trans_m,
                           loc_fluid_vel[phase_id],
                           fluid_vel_r[phase_id]);

      /* 1.5 - "piil" term    */

      cs_math_33_3_product(trans_m, piil.sub_array(phase_id), piil_r[phase_id]);

    }

    /* 1.6 - taup  */

    if (   cs_glob_lagr_model->shape == CS_LAGR_SHAPE_SPHEROID_STOC_MODEL
        || cs_glob_lagr_model->shape == CS_LAGR_SHAPE_SPHEROID_JEFFERY_MODEL) {

        cs_real_t *radii =
          p_set.attr_real_ptr(p_id, CS_LAGR_RADII);

      cs_real_t *s_p =
        p_set.attr_real_ptr(p_id, CS_LAGR_SHAPE_PARAM);

      for (int phase_id = 0; phase_id < n_phases; phase_id ++) {
        for (int i = 0; i < 3; i++) {
          taup_r[phase_id][i] = 3.0 / 8.0 * taup[phase_id]
            * (radii[i] * radii[i] * s_p[i] + s_p[3])
            / pow(radii[0] * radii[1] * radii[2], 2.0 / 3.0);
        }
      }
    }
  }

  /* Integration of the SDE on the particles
   * ======================================= */

  for (cs_lnum_t id = 0; id < 3; id++) {
    gagam2 = 0.;
    gagam_ome = 0.;
    ome2 = 0.;

    /* Preliminary computation:
       ------------------------ */

    cs_real_t tci;
    /* velocity induced by a force by unit mass */
    cs_real_t v_lim = force_p_r[id] * taup_rm[id];

    /* Compute deterministic coefficients/terms
       ---------------------------------------- */

    aux1m = exp(-dt_part / taup_rm[id]);
    cs_real_t bb, cc, dd, ff;

    cs_real_t aa = taup_rm[id] * (1.0 - aux1m);
    cs_real_t ee = 1.0 - aux1m;

    /* --> first and second increment for particle velocity */
    ter1p = old_part_vel_r[id] * aux1m;
    ter4p = v_lim * ee;

    /* --> first and second increment for particle position */
    ter1x = aa * old_part_vel_r[id];
    ter4x = (dt_part - aa) * v_lim;

    /* Integral for the particles velocity */
    aux10 = 0.5 * taup_rm[id] * (1.0 - aux1m * aux1m);

    for (int phase_id = 0; phase_id < n_phases; phase_id ++) {
      tci = piil_r[phase_id][id] * tlag_r[phase_id][id];
      if (cs_glob_lagr_model->cs_used == 1)
        tci += fluid_vel_r[phase_id][id];

      cs_real_t multiphase_coef = lambda[phase_id] * taup_rm[id] / taup_r[phase_id][id];
      cs_real_t multiphase_coef2 = cs_math_pow2(multiphase_coef);

      /* Compute deterministic coefficients/terms
      ---------------------------------------- */

      cs_real_t taup_ddt = taup_r[phase_id][id] / dt_part;
      cs_real_t tlag_ddt = tlag_r[phase_id][id] / dt_part;
      aux1 = exp(-dt_part / taup_r[phase_id][id]);
      aux2 = exp(-dt_part / tlag_r[phase_id][id]);
      aux3 = tlag_r[phase_id][id]
        / (tlag_r[phase_id][id] - taup_r[phase_id][id]);
      aux3m = tlag_r[phase_id][id]
        / (tlag_r[phase_id][id] - taup_rm[id]);
      aux4 = tlag_r[phase_id][id]
        / (tlag_r[phase_id][id] + taup_r[phase_id][id]);
      aux44 = taup_rm[id] / (tlag_r[phase_id][id] + taup_rm[id]);

      aux5 = tlag_r[phase_id][id] * (1.0 - aux2);
      aux6 = cs_math_pow2(bx(phase_id, id, nor-1))
        * tlag_r[phase_id][id];
      aux7 = tlag_r[phase_id][id] - taup_r[phase_id][id];
      aux8 = cs_math_pow2(bx(phase_id, id, nor-1))
        * cs_math_pow2(aux3m);
      /* --> trajectory terms */
      bb = tlag_r[phase_id][id] * _secant_ter2x(taup_ddt, tlag_ddt);
      cc = dt_part - aa - bb;
      ff = lambda[phase_id] / taup_r[phase_id][id] * taup_rm[id];

      ter2f[phase_id] = tci * (1.0 - aux2);

      /* Integral on flow velocity seen */
      gam2[phase_id]  = 0.5 * (1.0 - aux2 * aux2);
      p11[phase_id]   = sqrt(gam2[phase_id] * aux6);
      ter3f[phase_id] = p11[phase_id] * vagaus(phase_id, id);

      /* Terms for particle velocity */
      dd = tlag_ddt * _secant_ter2p(taup_ddt, tlag_ddt);

      ter3p[phase_id] = tci * ff * (ee - dd);

      /* Integral for the particles velocity */
      aux9 = 0.5 * tlag_r[phase_id][id] * (1.0 - aux2 * aux2);
      aux11 =   taup_rm[id] * tlag_r[phase_id][id]
              * (1.0 - aux1m * aux2)
              / (taup_rm[id] + tlag_r[phase_id][id]);

      ter6p[phase_id] = lambda[phase_id] / taup_r[phase_id][id]
        * aa * fluid_vel_r[phase_id][id];

      ter6x[phase_id] = ff * (dt_part - aa) * fluid_vel_r[phase_id][id];

      ter3x[phase_id] = ff * cc * tci;

      if (cs_glob_lagr_model->cs_used == 1) {
        /* Flow-seen velocity terms */
        ter1f[phase_id] = old_part_vel_seen_r[phase_id][id] * aux2;

        /* Terms for particle velocity */
        ter2p[phase_id] = old_part_vel_seen_r[phase_id][id] * dd;
        ter6p[phase_id] = 0.0;
        ter6x[phase_id] = 0.0;

        /* Terms for particle position */
        ter2x[phase_id] = bb * old_part_vel_seen_r[phase_id][id];

        /* Compute the other terms for the covariance matrix of the Gauss vector */
        gam_gagam[phase_id] = (aux9 - aux11) * (aux8 / aux3);

        gagam2 = (aux9 - 2.0 * aux11 + aux10) * aux8;

        gam_ome[phase_id] = ( (tlag_r[phase_id][id] - taup_r[phase_id][id])
            * (aux5 - aa)
              - tlag_r[phase_id][id] * aux9
              - taup_r[phase_id][id] * aux10
              + (tlag_r[phase_id][id] + taup_r[phase_id][id]) * aux11)
              * aux8;

        gagam_ome = aux3 * (  (tlag_r[phase_id][id] - taup_r[phase_id][id])
            * (1.0 - aux2)
                     - 0.5 * tlag_r[phase_id][id] * (1.0 - aux2 * aux2)
                     + cs_math_pow2(taup_r[phase_id][id])
                     / (tlag_r[phase_id][id] + taup_r[phase_id][id])
                     * (1.0 - aux1 * aux2)) * aux6;

        ome2 = aux7 * (aux7 * dt_part - 2.0
              * (tlag_r[phase_id][id] * aux5 - taup_r[phase_id][id] * aa))
             + 0.5 * tlag_r[phase_id][id] * tlag_r[phase_id][id] * aux5
             * (1.0 + aux2)
             + 0.5 * taup_r[phase_id][id] * taup_r[phase_id][id] * aa * (1.0 + aux1)
             - 2.0 * aux4 * tlag_r[phase_id][id]
             * taup_r[phase_id][id] * taup_r[phase_id][id]
                   * (1.0 - aux1 * aux2);
        ome2 = ome2 * aux8;
      } else {
        /* Flow-seen velocity terms */
        ter1f[phase_id] = (old_part_vel_seen_r[phase_id][id]
                          - fluid_vel_r[phase_id][id]) * aux2;

        /* Terms for particle velocity */
        ter2p[phase_id] = (old_part_vel_seen_r[phase_id][id]
            - fluid_vel_r[phase_id][id])
          * dd * ff;

        /* Terms for particle position */
        ter2x[phase_id] = ff * bb
          * (old_part_vel_seen_r[phase_id][id] - fluid_vel_r[phase_id][id]);

        /* Compute the other terms for the covariance matrix of the Gauss vector */
        gam_gagam[phase_id] = aux6 * multiphase_coef * aux3m
                      * (0.5 * (1. - aux2 * aux2)
                      - aux44 * (1 - aux1m * aux2));

        gagam2 += multiphase_coef2 * cs_math_pow2(aux3m) * aux6
                * (0.5 * (1. - aux2 * aux2)
                - 2 * aux44 * (1. - aux2 * aux1m)
                + 0.5 * taup_rm[id] / tlag_r[phase_id][id] * (1. - aux1m * aux1m));

        gam_ome[phase_id] = multiphase_coef * aux6 * aux3m *
              (- 0.5 * tlag_r[phase_id][id] * (1. - aux2 * aux2)
               + tlag_r[phase_id][id] * (1. - aux2)
               + taup_rm[id] * aux44 * (1. - aux2 * aux1m)
               - taup_rm[id] * (1. - aux2));

        gagam_ome += multiphase_coef2 * cs_math_pow2(aux3m)
          * aux6 / tlag_r[phase_id][id]
               *((tlag_r[phase_id][id] - taup_rm[id]) * (aux5 - aa)
               - 0.5*cs_math_pow2(tlag_r[phase_id][id]) * (1. - aux2 * aux2)
               - 0.5*cs_math_pow2(taup_rm[id]) * (1. - aux1m * aux1m)
               + tlag_r[phase_id][id] * taup_rm[id]*(1. - aux1m * aux2 ));

        ome2 += multiphase_coef2 * cs_math_pow2(aux3m)
          * aux6 / tlag_r[phase_id][id]
               *((tlag_r[phase_id][id] - taup_rm[id])
                   * ((tlag_r[phase_id][id] - taup_rm[id]) * dt_part
                     - 2.*(tlag_r[phase_id][id]*aux5 - taup_rm[id]*aa))
               +0.5*cs_math_pow2(tlag_r[phase_id][id]) * aux5 * (1 + aux2)
               +0.5*cs_math_pow2(taup_rm[id]) * aa * (1 + aux1m)
               -2.*tlag_r[phase_id][id] * tlag_r[phase_id][id] * taup_rm[id] * taup_rm[id]
                        /(tlag_r[phase_id][id] + taup_rm[id]) * (1 - aux1m * aux2));

      }
    }

    /* Additional terms when gradient of Tl is not negligible
     * Only valid in the single phase model.
     * */
    cs_real_t taup_ddt = taup_r[0][id] / dt_part;
    cs_real_t tlag_ddt = tlag_r[0][id] / dt_part;
    /* particle positions term */
    cs_real_t aux5b = taup_r[0][id] * (1.0 - aux1);
    ter7x = beta[id] * (
        aux4 * cs_math_pow2(taup_r[0][id]) * dt_part
      + cs_math_pow2(tlag_r[0][id]) * dt_part * aux2
      - cs_math_pow3(tlag_r[0][id])*(1. - aux2)
      + 0.5 * tlag_r[0][id] * (tlag_r[0][id] - 2. * taup_r[0][id])
            * (dt_part - taup_r[0][id] * (1. - aux2))
      + aux3 * taup_r[0][id] * (2. * tlag_r[0][id] - taup_r[0][id]) * (aux5 - aux5b)
      - 0.25 * cs_math_pow3(tlag_r[0][id])
             * _secant_ter7x(taup_ddt, 0.5*tlag_ddt)
      - cs_math_pow2(aux4) * cs_math_pow3(taup_r[0][id]) * (1. - aux1*aux2)
      );

    /* particle velocity term */
    ter7p = beta[id] * (
      cs_math_pow2(taup_r[0][id]) * aux4 * (1. - aux1 * aux2)
      - tlag_r[0][id] * dt_part * aux2
      + 0.5 * tlag_r[0][id] * (tlag_r[0][id] - 2. * taup_r[0][id]) * (1. - aux1)
      + taup_r[0][id] * aux3 * (2. * tlag_r[0][id] - taup_r[0][id]) * (aux2 - aux1)
      - 0.25 * cs_math_pow3(tlag_r[0][id]) / dt_part
             * _secant_ter7p(taup_ddt, 0.5*tlag_ddt)
      );

    /* velocity seen by the particle */
    ter7f = beta[id] * (
        tlag_r[0][id] * aux7 * (1. - (1. + dt_part / tlag_r[0][id]) * aux2)
        - 0.5 *cs_math_pow2(aux5)
        + cs_math_pow2(taup_r[0][id]) / (tlag_r[0][id] + taup_r[0][id])
          * (aux5 - aux2 * aux5b)
        );

    /* Now we can compute ter5p, ter5x via Cholesky decomposition */
    _lagr_sde_cholesky_increments(n_phases,
                                  p11,
                                  gam_gagam,
                                  gam_ome,
                                  gagam2,
                                  gagam_ome,
                                  ome2,
                                  [&vagaus, id](int p) { return vagaus(p, id); },
                                  vagaus(n_phases, id),
                                  vagaus(n_phases + 1, id),
                                  &ter5p,
                                  &ter5x);

    /* (2.3) Compute terms in the Brownian movement case */
    /* TODO: Warning based on the first carrier phase with N fluids */
    if (cs_glob_lagr_brownian->lamvbr == 1) {

      /* Compute temperature seen */
      cs_real_t tempf;
      if (extra->temperature != nullptr) {
        if (t_scl == CS_TEMPERATURE_SCALE_KELVIN)
          tempf = extra->temperature->val[cell_id];
        else /* if (t_scl == CS_TEMPERATURE_SCALE_CELSIUS) */
          tempf = extra->temperature->val[cell_id] + tkelvi;
      }

      else {
        tempf = cs_glob_fluid_properties->t0;
        if (t_scl == CS_TEMPERATURE_SCALE_CELSIUS)
          tempf += tkelvi;
      }

      cs_real_t p_mass = p_set.attr_real(p_id, CS_LAGR_MASS);

      cs_real_t ddbr = sqrt(2.0 * _k_boltz * tempf / (p_mass * taup_r[0][id]));

      cs_real_t tix2 =   cs_math_pow2((taup_r[0][id] * ddbr))
        * (dt_part - taup_r[0][id] * (1.0 - aux1) * (3.0 - aux1) / 2.0);
      cs_real_t tiu2 =   ddbr * ddbr * taup_r[0][id]
                       * (1.0 - exp(-2.0 * dt_part / taup_r[0][id])) / 2.0;

      cs_real_t tixiu  =
        cs_math_pow2((ddbr * taup_r[0][id] * (1.0 - aux1))) / 2.0;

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
        if (cs_glob_lagr_time_scheme->t_order == 2)
          p_set.attr_real(p_id, CS_LAGR_BROWN_STATE_1) = sqrt(tiu2);

      }
      else {
        tbriu = 0.0;
        if (cs_glob_lagr_time_scheme->t_order == 2)
          p_set.attr_real(p_id, CS_LAGR_BROWN_STATE_1) = 0.;
      }
    }
    else {
      tbrix1 = 0.0;
      tbrix2 = 0.0;
      tbriu = 0.0;
    }

    /* Finalize increments */

    /* trajectory  */
    /* Initialized with the four terms not depending on continuous phases */
    displ_r[id] = ter1x + ter4x + ter5x + ter7x + tbrix1 + tbrix2;

    /* particles velocity */
    /* Initialized with the four terms not depending on phases */
    part_vel_r[id] = ter1p + ter4p + ter5p + ter7p + tbriu;

    for (int phase_id = 0; phase_id < n_phases; phase_id++) {
      /* trajectory  */
      displ_r[id] += ter2x[phase_id] + ter3x[phase_id] + ter6x[phase_id];

      /* flow-seen velocity */
      part_vel_seen_r[phase_id][id]
        = ter1f[phase_id] + ter2f[phase_id] + ter3f[phase_id] + ter7f;
      if (cs_glob_lagr_model->cs_used == 0)
        part_vel_seen_r[phase_id][id] += fluid_vel_r[phase_id][id];

      /* particles velocity */
      part_vel_r[id] += ter2p[phase_id] + ter3p[phase_id] + ter6p[phase_id];
    }
  }

  /* Reference frame change: --> back to global reference frame
   * NB: Inverse transformation: transpose of trans_m
   * ================================================ */

  if (local_reference_frame) {

    /* Displacement */
    cs_real_t displ[3];
    cs_math_33t_3_product(trans_m, displ_r, displ);
    for (cs_lnum_t id = 0; id < 3; id++)
      part_coords[id] = old_part_coords[id] + displ[id];

    /* Particle velocity */
    cs_math_33t_3_product(trans_m, part_vel_r, part_vel);

    /* Flow-seen velocity */
    for (int phase_id = 0; phase_id < n_phases; phase_id++) {
      cs_real_t part_vel_seen_p[3] = {0., 0., 0.};
      cs_math_33t_3_product(trans_m,
                            part_vel_seen_r[phase_id],
                            part_vel_seen_p);
      for (int id = 0; id < 3; id++) {
        if (lambda[phase_id] < 1.e-8) {
          part_vel_seen[phase_id * 3 + id] = cvar_vel[phase_id][cell_id][id];
        } else {
          part_vel_seen[phase_id * 3 + id] = part_vel_seen_p[id];
        }
      }
    }
  }

  else { /* local_reference_frame == false */
    for (cs_lnum_t id = 0; id < 3; id++) {
      part_coords[id] = old_part_coords[id] + displ_r[id];
      part_vel[id] = part_vel_r[id];
      for (int phase_id = 0; phase_id < n_phases; phase_id ++) {
        if (lambda[phase_id] < 1.0e-8) {
          part_vel_seen[phase_id * 3 + id] = cvar_vel[phase_id][cell_id][id];
        } else {
          part_vel_seen[phase_id * 3 + id] = part_vel_seen_r[phase_id][id];
        }
      }
    }
  }

  /* Save the covariance field for model determination in neptune_cfd */
  if (   cs_glob_time_step->nt_cur > cs_glob_lagr_stat_options->idstnt
      && cs_glob_lagr_model->cs_used == 0) {
    cs_real_t *vel_seen_vel_cov
      = p_set.attr_real_ptr(p_id, CS_LAGR_VELOCITY_SEEN_VELOCITY_COV);
    for (int phase_id = 0; phase_id < n_phases; phase_id++) {
      for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
          vel_seen_vel_cov[9 * phase_id + (3 * i + j)]
            = (part_vel_seen[phase_id * 3 + i] - cvar_vel[phase_id][cell_id][i])
            * (part_vel[j] - stat_vel->val[cell_id * 3 + j]);
        }
      }
    }
  }
  CS_FREE(cvar_vel);
}

/*----------------------------------------------------------------------------*/
/*! \brief Integration of SDEs by 1st order time scheme for one particle
 *
 * \param[in]  p_set     reference to particle set
 * \param[in]  p_id      particle index in set
 * \param[in]  dt_part   remaining time step associated to the particle
 * \param[in]  nor       current step id (for 2nd order scheme)
 * \param[in]  taup      dynamic characteristic time
 * \param[in]  tlag      lagrangian fluid characteristic time
 * \param[in]  piil      term in integration of up sdes
 * \param[in]  bx        turbulence characteristics
 * \param[in]  vagaus    gaussian random variables
 * \param[in]  brgaus    gaussian random variables
 * \param[in]  force_p   forces per mass unit on particles (m/s^2)
 * \param[in]  beta      proportional to the gradient of T_lag
 */
/*----------------------------------------------------------------------------*/
/*----------------------------------------------------------------------------*/
/*! \brief Kernel for integration of SDEs by 1st order scheme for one particle
 *
 * \param[in]  p_set             reference to particle set
 * \param[in]  p_id              particle index in set
 * \param[in]  dt_part           remaining time step associated to the particle
 * \param[in]  nor               current step id (for 2nd order scheme)
 * \param[in]  taup              dynamic characteristic time
 * \param[in]  tlag              lagrangian fluid characteristic time
 * \param[in]  piil              term in integration of up sdes
 * \param[in]  bx                turbulence characteristics
 * \param[in]  vagaus            gaussian random variables
 * \param[in]  brgaus            gaussian random variables
 * \param[in]  force_p           forces per mass unit on particles (m/s^2)
 * \param[in]  beta              proportional to the gradient of T_lag
 * \param[in]  is_virtual        true if virtual partner prediction
 * \param[out] out_coords        integrated/predicted position
 * \param[out] out_vel           integrated/predicted particle velocity
 * \param[out] out_vel_seen      integrated/predicted fluid velocity seen
 * \param[out] out_brown_1       optional brownian state 1 (can be nullptr)
 */
/*----------------------------------------------------------------------------*/

static void
_sde_vels_pos_1_st_order_kernel(cs_lagr_particle_set_t        &p_set,
                                cs_lnum_t                      p_id,
                                cs_real_t                      dt_part,
                                int                            nor,
                                const cs_array<cs_real_t>     &taup,
                                const cs_array_2d<cs_real_t>  &tlag,
                                const cs_array_2d<cs_real_t>  &piil,
                                const cs_array_3d<cs_real_t>  &bx,
                                const cs_array_2d<cs_real_t>  &vagaus,
                                const cs_real_6_t              brgaus,
                                const cs_real_3_t              force_p,
                                const cs_real_3_t              beta,
                                bool                           is_virtual,
                                cs_real_3_t                    out_coords,
                                cs_real_3_t                    out_vel,
                                cs_real_3_t                    out_vel_seen,
                                cs_real_t                     *out_brown_1)
{
  /* use previous step for t_order == 1 or prediction step
   * and current one for correction step; use current cell for cell-wise */
  cs_lnum_t cell_id = (cs_glob_lagr_time_scheme->cell_wise_integ == 1)
                      ? p_set.attr_lnum(p_id, CS_LAGR_CELL_ID)
                      : p_set.attr_n_lnum(p_id, 2-nor, CS_LAGR_CELL_ID);

  if (cell_id < 0) {
    for (int i = 0; i < 3; i++) {
      out_coords[i] = 0.;
      out_vel[i] = 0.;
      out_vel_seen[i] = 0.;
    }
    return;
  }

  cs_lagr_extra_module_t *extra_i = cs_get_lagr_extra_module();
  cs_lagr_extra_module_t *extra = extra_i;

  int phase_id = 0;

  /* Initializations*/

  cs_real_t tkelvi = cs_physical_constants_celsius_to_kelvin;

  cs_real_t ter1f, ter2f, ter3f;
  cs_real_t ter1p, ter2p, ter3p, ter4p, ter5p;
  cs_real_t ter1x, ter2x, ter3x, ter4x, ter5x;
  cs_real_t p11;
  cs_real_t tbrix1, tbrix2, tbriu;
  cs_real_t ter7x = 0., ter7p = 0., ter7f = 0.;

  const int _prev_id = (extra->vel->n_time_vals > 1) ? 1 : 0;

  const cs_temperature_scale_t t_scl = cs_glob_thermal_model->temperature_scale;

  const cs_real_3_t *cvar_vel =
    (const cs_real_3_t *)(extra_i[0].vel->vals[_prev_id]);

  /* Fluid particles need no change of reference frame, others do */

  bool local_reference_frame = true;
  if (   cs_glob_lagr_model->shape == CS_LAGR_SHAPE_SPHERE_MODEL
      && cs_glob_lagr_model->modcpl == 0)
    local_reference_frame = false;

  /* Diffusion coefficients and Tl gradient drift, in the local frame */

  cs_real_t bx_r[3], beta_r[3];
  for (int i = 0; i < 3; i++) {
    bx_r[i] = bx(phase_id, i, nor-1);
    beta_r[i] = beta[i];
  }

  /* Whole viscous diffusion of the Reynolds stresses in the noise:
     B.B^T = (C_R - 1) 2/3 eps I + D^nu = b^2 I + D^nu, with the Rotta
     constant C_R raised locally to 1 - 3/(2 eps) lambda_min(D^nu) when
     needed for B.B^T to be positive semi-definite; the drift 1/Tl, which
     scales as C_R, follows. The drift being isotropic, the SDEs are
     integrated exactly in the eigenbasis of B.B^T */

  const bool visc_noise
    = (cs_glob_lagr_model->viscous_rij == CS_LAGR_VISCOUS_RIJ_NOISE);
  if (visc_noise)
    local_reference_frame = true;

  /* Obtain the mean particle velocity for each cell, if present */

  cs_field_t *stat_vel = nullptr;
  cs_field_t *stat_vel_s = nullptr;

  if (   cs_glob_lagr_model->shape == CS_LAGR_SHAPE_SPHERE_MODEL
      && cs_glob_lagr_model->modcpl) {
    int stat_type = cs_lagr_stat_type_from_attr_id(CS_LAGR_VELOCITY);
    stat_vel = cs_lagr_stat_get_moment(stat_type,
                                       CS_LAGR_STAT_GROUP_PARTICLE,
                                       CS_LAGR_MOMENT_MEAN,
                                       0, -1);
    stat_type = cs_lagr_stat_type_from_attr_id(CS_LAGR_VELOCITY_SEEN);
    stat_vel_s = cs_lagr_stat_get_moment(stat_type,
                                       CS_LAGR_STAT_GROUP_PARTICLE,
                                       CS_LAGR_MOMENT_MEAN,
                                       0, -1);
  }

  cs_real_3_t loc_fluid_vel;
  cs_real_3_t part_vel_seen_r;
  cs_real_3_t old_part_vel_seen_r;
  cs_real_3_t fluid_vel_r;
  /* Local copies on the stack (no allocation in this per-particle kernel);
     piil_r is filled in the local reference frame below,
     tlag is already in the local reference frame */
  const cs_lnum_t n_phases_r = tlag.extent(0);
  assert(n_phases_r <= CS_LAGR_MAX_CARRIER_PHASES);
  cs_real_t piil_r[CS_LAGR_MAX_CARRIER_PHASES][3];
  cs_real_t tlag_r[CS_LAGR_MAX_CARRIER_PHASES][3];
  for (cs_lnum_t k = 0; k < n_phases_r; k++) {
    for (int a = 0; a < 3; a++) {
      piil_r[k][a] = piil(k, a);
      tlag_r[k][a] = tlag(k, a);
    }
  }
  cs_real_3_t taup_r;

  /* Integrate SDE's over particles
   * Note: new particles will be integrated at the next time step, otherwise
   * positions might be overwritten */

  const cs_real_t *cell_cen = cs_glob_mesh_quantities->cell_cen[cell_id];

  /* Get particle coordinates, velocity and velocity seen*/

  auto *old_part_vel      =
    p_set.attr_n_real_ptr(p_id, 1, CS_LAGR_VELOCITY);
  auto *old_part_vel_seen =
    p_set.attr_n_real_ptr(p_id, 1, CS_LAGR_VELOCITY_SEEN);
  auto *old_part_coords   =
    p_set.attr_n_real_ptr(p_id, 1, CS_LAGR_COORDS);
  auto *part_vel          =
    p_set.attr_real_ptr(p_id, CS_LAGR_VELOCITY);
  auto *part_vel_seen     =
    p_set.attr_real_ptr(p_id, CS_LAGR_VELOCITY_SEEN);
  auto *part_coords       =
    p_set.attr_real_ptr(p_id, CS_LAGR_COORDS);

  const cs_real_t *start_coords
    = (cs_glob_lagr_time_scheme->cell_wise_integ == 1)
      ? part_coords : old_part_coords;

  int imposed_motion = p_set.flag(p_id, CS_LAGR_PART_IMPOSED_MOTION);
  if (imposed_motion) {
    cs_real_t disp[3] = {0., 0., 0.};

    cs_user_lagr_imposed_motion(p_set,
                                p_id,
                                start_coords,
                                dt_part,
                                disp);

    for (cs_lnum_t id = 0; id < 3; id++) {

      out_coords[id] = start_coords[id] + disp[id];

      out_vel_seen[id] =  0.0;

      out_vel[id] = disp[id] / dt_part;

    }
    return;
  } /* End IMPOSED_MOTION */

  /* Initialize (without change of frame)*/

  cs_real_t part_vel_r[3] = {part_vel[0], part_vel[1], part_vel[2]};
  cs_real_t old_part_vel_r[3] = {old_part_vel[0],
                                 old_part_vel[1],
                                 old_part_vel[2]};

  cs_real_t force_p_r[3] = {force_p[0], force_p[1], force_p[2]};

  cs_real_t displ_r[3];
  cs_real_t trans_m[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};

  const cs_real_t *ref_coords = part_coords;

  const cs_real_t *u0 = cvar_vel[cell_id];

  /* resolve SDEs*/
  if (   cs_glob_lagr_time_scheme->interpol_field == CS_LAGR_INTERPOL_P1
      || cs_glob_lagr_time_scheme->interpol_field == CS_LAGR_INTERPOL_RT0) {
    for (int i = 0; i < 3; i++) {
      loc_fluid_vel[i] = u0[i];
      for (int j = 0; j < 3; j++)
        loc_fluid_vel[i] += extra_i[phase_id].grad_vel[cell_id][i][j]
                          * (ref_coords[j] - cell_cen[j]);
      if (cs_glob_lagr_time_scheme->interpol_field_limiter
          == CS_LAGR_INTERPOL_LIMITER_LOCAL
          && extra_i[phase_id].cell_vel_min != nullptr) {
        loc_fluid_vel[i]
          = cs::clamp(loc_fluid_vel[i],
                      extra_i[phase_id].cell_vel_min[cell_id][i],
                      extra_i[phase_id].cell_vel_max[cell_id][i]);
      }
      else if (cs_glob_lagr_time_scheme->interpol_field_limiter
               == CS_LAGR_INTERPOL_LIMITER_GLOBAL) {
        loc_fluid_vel[i]
          = cs::clamp(loc_fluid_vel[i],
                      extra_i[phase_id].vel_min[i],
                      extra_i[phase_id].vel_max[i]);
      }
    }
  }
  else {
    for (int i = 0; i < 3; i++) {
      loc_fluid_vel[i] = cvar_vel[cell_id][i];
    }
  }

  for (int i = 0; i < 3; i++) {
    part_vel_seen_r[i] = part_vel_seen[i];
    old_part_vel_seen_r[i] = old_part_vel_seen[i];
    fluid_vel_r[i] = loc_fluid_vel[i];
  }

  for (int i = 0; i < 3; i ++) {
    taup_r[i] = taup[phase_id];
  }

  if (local_reference_frame) {

    /* Global reference frame --> local reference frame depending on model
       =================================================================== */

    if (visc_noise) {
      const cs_real_t *d_nu
        = cs_field_by_name("lagr_rij_viscous_diffusion")->val + 6*cell_id;
      const cs_real_t d_mat[3][3] = {{d_nu[0], d_nu[3], d_nu[5]},
                                     {d_nu[3], d_nu[1], d_nu[4]},
                                     {d_nu[5], d_nu[4], d_nu[2]}};
      cs_real_t d_norm = 0.;
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
          d_norm += cs_math_pow2(d_mat[i][j]);

      cs_real_t q_val[3], q_vec[3][3];
      cs_math_33_eig_val_vec(d_mat, 1.e-14 * sqrt(d_norm), q_val, q_vec);

      /* Local Rotta constant: C_R* / C_R = (1 + 3/2 C0 b*^2/b^2)
         / (1 + 3/2 C0), with b*^2 = max(b^2, -lambda_min(D^nu)) */
      const cs_real_t b2 = cs_math_pow2(bx(phase_id, 0, nor-1));
      const cs_real_t b2_loc = cs::max(b2, -q_val[0]);
      if (b2_loc > b2 && b2 > 0.) {
        const cs_real_t c0 = cs_turb_crij_c0;
        const cs_real_t cr_ratio = (1. + 1.5 * c0 * b2_loc / b2)
                                 / (1. + 1.5 * c0);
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

      /* Tl gradient drift: B.B^T grad(Tl) / (Tl - taup) */
      if (   cs_glob_lagr_time_scheme->extended_t_scheme != 0
          && extra->grad_lagr_time != nullptr) {
        const cs_real_t *grad_tl = extra->grad_lagr_time[cell_id];
        const cs_real_t tl = tlag_r[phase_id][0];
        const cs_real_t diff_t = tl - taup[phase_id];
        for (int a = 0; a < 3; a++) {
          beta_r[a] = 0.;
          if (cs::abs(diff_t) >= cs_math_epzero * taup[phase_id])
            beta_r[a] = q_val[a] * cs_math_3_dot_product(trans_m[a], grad_tl)
                      / diff_t;
        }
      }
    }

    else switch (cs_glob_lagr_model->shape) {

    case CS_LAGR_SHAPE_SPHERE_MODEL:
      {
        /* Compute the main direction in the global reference
         * frame */
        cs_real_t dir[3];

        /* Obtain the mean particle velocity for each cell */
        const cs_real_t *mean_part_vel_p = stat_vel->val + (cell_id * 3);
        const cs_real_t *mean_part_vel_s = stat_vel_s->val + (cell_id * 3);

        /* Get Relative mean velocity */
        /* Relative mean velocity
         * <u_p> - <u_s> = <u_r>
         * See Minier et al 2024.
         * */
        for (cs_lnum_t i = 0; i < 3; i++)
          dir[i] = mean_part_vel_p[i] - mean_part_vel_s[i];

        cs_math_3_normalize(dir, dir);

        // Rotate the frame of reference with respect to the
        // mean relative velocity direction.

        // The rotation axis is the result of the cross product between
        // the new direction vector and the main axis.
        cs_real_t n_rot[3];
        /* the direction in the local reference frame "_r" is (1, 0, 0)
         * by convention */
        const cs_real_t dir_r[3] = {1.0, 0.0, 0.0};

        // Use quaternion (cos(theta/2), sin(theta/2) n_rot)
        // where n_rot = dir ^ dir_r normalised
        // so also       dir ^ (dir + dir_r)
        //
        // cos(theta/2) = || dir + dir_r|| / 2
        cs_real_t dir_p_dir_r[3] = {dir[0] + dir_r[0],
                                    dir[1] + dir_r[1],
                                    dir[2] + dir_r[2]};
        cs_real_t dir_p_dir_r_normed[3];
        cs_math_3_normalize(dir_p_dir_r, dir_p_dir_r_normed);

        /* dir ^(dir + dir_r) / || dir + dir_r|| = sin(theta/2) n_rot
         * for the quaternion */
        cs_math_3_cross_product(dir, dir_p_dir_r_normed, n_rot);

        /* quaternion, could be normalized afterwards
         *
         * Note that the division seems stupid but is not
         * in case of degenerated case where dir is null
         * */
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
      break;

    case CS_LAGR_SHAPE_SPHEROID_JEFFERY_MODEL:
      {
        // Use Euler angles for spheroids (Jeffery)
        const cs_real_t *euler =
          p_set.attr_real_ptr(p_id, CS_LAGR_EULER);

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
      break;

    case CS_LAGR_SHAPE_SPHEROID_STOC_MODEL:
      {
        // Use rotation matrix for stochastic model
          cs_real_t *orient_loc  =
            p_set.attr_real_ptr(p_id, CS_LAGR_ORIENTATION);
        cs_real_t singularity_axis[3] = {1.0, 0.0, 0.0};
        // Get vector for rotation
        cs_real_t n_rot[3];
        cs_math_3_cross_product(orient_loc, singularity_axis, n_rot);
        cs_math_3_normalize(n_rot, n_rot);
        // Compute rotation angle
        cs_real_t cosa = cs_math_3_dot_product(orient_loc, singularity_axis);
        cs_real_t sina = sin(acos(cosa));

        // Compute the rotation matrix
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
        break;

      default:
        assert(0);
        bft_error
          (__FILE__, __LINE__, 0,
           _("Change of reference frame not implemented\n"));

      }

    /* 1.1 - particle velocity */

    cs_math_33_3_product(trans_m, old_part_vel, old_part_vel_r);

    /* 1.2 - flow-seen velocity  */

    cs_math_33_3_product(trans_m,
        old_part_vel_seen,
        old_part_vel_seen_r);

    /* 1.3 Particle force: - pressure gradient/romp + external force + g */

    cs_math_33_3_product(trans_m, force_p, force_p_r);

    /* 1.4 - flow velocity  (current and previous) */

    cs_math_33_3_product(trans_m,
                         loc_fluid_vel,
                         fluid_vel_r);

    /* 1.5 - "piil" term    */

    cs_math_33_3_product(trans_m, piil.sub_array(phase_id), piil_r[phase_id]);

    /* 1.6 - taup  */

    if (   cs_glob_lagr_model->shape == CS_LAGR_SHAPE_SPHEROID_STOC_MODEL
          || cs_glob_lagr_model->shape == CS_LAGR_SHAPE_SPHEROID_JEFFERY_MODEL) {

        cs_real_t *radii =
          p_set.attr_real_ptr(p_id, CS_LAGR_RADII);

      cs_real_t *s_p =
        p_set.attr_real_ptr(p_id, CS_LAGR_SHAPE_PARAM);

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

  /* Integration of the SDE on the particles
   * ======================================= */

  for (cs_lnum_t id = 0; id < 3; id++) {
    /* Preliminary computation:
       ------------------------ */

    /* Velocity induced by a force by unit mass */
    cs_real_t v_lim = force_p_r[id] * taup_r[id];

    /* Analytical coefficients and covariances (Minier & Peirano 2006) */
    cs_lagr_sde_step_coeffs_t c;
    _lagr_sde_compute_step_coeffs(dt_part,
                                  taup_r[id],
                                  tlag_r[phase_id][id],
                                  bx_r[id],
                                  &c);

    /* Carrier fluid velocity seen mean drift */
    cs_real_t tci = piil_r[phase_id][id] * tlag_r[phase_id][id] + fluid_vel_r[id];

    /* Flow-seen velocity terms (Table 4) */
    ter1f = old_part_vel_seen_r[id] * c.exp_tlag;
    ter2f = tci * (1.0 - c.exp_tlag);
    p11   = sqrt(cs::max(0.0, c.var_gam));
    ter3f = p11 * vagaus(0, id);

    /* Particle velocity terms (Table 4) */
    ter1p = old_part_vel_r[id] * c.exp_taup;
    ter2p = old_part_vel_seen_r[id] * c.d1;
    ter3p = tci * (c.e1 - c.d1);
    ter4p = v_lim * c.e1;

    /* Particle position terms (Table 4) */
    ter1x = c.a1 * old_part_vel_r[id];
    ter2x = c.b1 * old_part_vel_seen_r[id];
    ter3x = c.c1 * tci;
    ter4x = (dt_part - c.a1) * v_lim;

    /* Additional drift terms when gradient of Tl is not negligible */
    if (extra->itytur == 3 && cs::abs(beta_r[id]) > cs_math_epzero) {
      const cs_real_t taup_ddt = taup_r[id] / dt_part;
      const cs_real_t tlag_ddt = tlag_r[0][id] / dt_part;
      const cs_real_t theta    = tlag_r[0][id] / (tlag_r[0][id] - taup_r[id]);
      const cs_real_t harm_tl  = tlag_r[0][id] / (tlag_r[0][id] + taup_r[id]);
      const cs_real_t aux5     = tlag_r[0][id] * (1.0 - c.exp_tlag);
      const cs_real_t aux5b    = c.a1;
      const cs_real_t diff_t   = tlag_r[0][id] - taup_r[id];

      ter7x = beta_r[id] * (
          harm_tl * cs_math_pow2(taup_r[id]) * dt_part
        + cs_math_pow2(tlag_r[0][id]) * dt_part * c.exp_tlag
        - cs_math_pow3(tlag_r[0][id]) * (1.0 - c.exp_tlag)
        + 0.5 * tlag_r[0][id] * (tlag_r[0][id] - 2.0 * taup_r[id])
              * (dt_part - taup_r[id] * (1.0 - c.exp_tlag))
        + theta * taup_r[id] * (2.0 * tlag_r[0][id] - taup_r[id]) * (aux5 - aux5b)
        - 0.25 * cs_math_pow3(tlag_r[0][id])
               * _secant_ter7x(taup_ddt, 0.5 * tlag_ddt)
        - cs_math_pow2(harm_tl) * cs_math_pow3(taup_r[id]) * (1.0 - c.exp_taup * c.exp_tlag)
      );

      ter7p = beta_r[id] * (
        cs_math_pow2(taup_r[id]) * harm_tl * (1.0 - c.exp_taup * c.exp_tlag)
        - tlag_r[0][id] * dt_part * c.exp_tlag
        + 0.5 * tlag_r[0][id] * (tlag_r[0][id] - 2.0 * taup_r[id]) * (1.0 - c.exp_taup)
        + taup_r[id] * theta * (2.0 * tlag_r[0][id] - taup_r[id]) * (c.exp_tlag - c.exp_taup)
        - 0.25 * cs_math_pow3(tlag_r[0][id]) / dt_part
               * _secant_ter7p(taup_ddt, 0.5 * tlag_ddt)
      );

      ter7f = beta_r[id] * (
          tlag_r[0][id] * diff_t * (1.0 - (1.0 + dt_part / tlag_r[0][id]) * c.exp_tlag)
          - 0.5 * cs_math_pow2(aux5)
          + cs_math_pow2(taup_r[id]) / (tlag_r[0][id] + taup_r[id])
            * (aux5 - c.exp_tlag * aux5b)
      );
    } else {
      ter7x = 0.0;
      ter7p = 0.0;
      ter7f = 0.0;
    }

    /* Now we can compute ter5p, ter5x via Cholesky decomposition */
    _lagr_sde_cholesky_increments(p11,
                                  c.cov_gam_ggam,
                                  c.cov_gam_omega,
                                  c.var_ggam,
                                  c.cov_ggam_omega,
                                  c.var_omega,
                                  vagaus(0, id),
                                  vagaus(1, id),
                                  vagaus(2, id),
                                  &ter5p,
                                  &ter5x);

    /* (2.3) Compute terms in the Brownian movement case */
    /* TODO: Warning based on the first carrier phase with N fluids */
    if (cs_glob_lagr_brownian->lamvbr == 1) {

      /* Compute temperature seen */
      cs_real_t tempf;
      if (extra->temperature != nullptr) {
        if (t_scl == CS_TEMPERATURE_SCALE_KELVIN)
          tempf = extra->temperature->val[cell_id];
        else /* if (t_scl == CS_TEMPERATURE_SCALE_CELSIUS) */
          tempf = extra->temperature->val[cell_id] + tkelvi;
      }

      else {
        tempf = cs_glob_fluid_properties->t0;
        if (t_scl == CS_TEMPERATURE_SCALE_CELSIUS)
          tempf += tkelvi;
      }

      cs_real_t p_mass = p_set.attr_real(p_id, CS_LAGR_MASS);

      cs_real_t ddbr = sqrt(2.0 * _k_boltz * tempf / (p_mass * taup_r[id]));

      cs_real_t tix2 =   cs_math_pow2((taup_r[id] * ddbr))
        * (dt_part - taup_r[id] * (1.0 - c.exp_taup) * (3.0 - c.exp_taup) / 2.0);
      cs_real_t tiu2 =   ddbr * ddbr * taup_r[id]
                       * (1.0 - exp(-2.0 * dt_part / taup_r[id])) / 2.0;

      cs_real_t tixiu  =
        cs_math_pow2((ddbr * taup_r[id] * (1.0 - c.exp_taup))) / 2.0;

      tbrix2 = tix2 - (tixiu * tixiu) / tiu2;

      if (tbrix2 > 0.0)
        tbrix2    = sqrt(tbrix2) * brgaus[id];
      else
        tbrix2    = 0.0;

      if (tiu2 > 0.0)
        tbrix1    = tixiu / sqrt(tiu2) * brgaus[id + 3];
      else
        tbrix1    = 0.0;

      if (tiu2 > 0.0) {
        tbriu      = sqrt(tiu2) * brgaus[id + 3];
        if (   !is_virtual
            && cs_glob_lagr_time_scheme->t_order == 2
            && out_brown_1 != nullptr)
          *out_brown_1 = sqrt(tiu2);

      }
      else {
        tbriu     = 0.0;
        if (   !is_virtual
            && cs_glob_lagr_time_scheme->t_order == 2
            && out_brown_1 != nullptr)
          *out_brown_1 = 0.;
      }
    }
    else {
      tbrix1  = 0.0;
      tbrix2  = 0.0;
      tbriu   = 0.0;
    }

    /* Finalize increments */

    /* trajectory  */
    /* Initialized with the four terms not depending on continuous phases */
    displ_r[id] = ter1x + ter2x + ter3x + ter4x + ter5x + ter7x
                + tbrix1 + tbrix2;

    /* particles velocity */
    /* Initialized with the four terms not depending on phases */
    part_vel_r[id] = ter1p + ter2p + ter3p + ter4p + ter5p + ter7p + tbriu;


    /* flow-seen velocity */
    part_vel_seen_r[id] = ter1f + ter2f + ter3f + ter7f;

  }

  /* Reference frame change: --> back to global reference frame
   * NB: Inverse transformation: transpose of trans_m
   * ================================================ */

  if (local_reference_frame) {

    /* Displacement */
    cs_real_t displ[3];
    cs_math_33t_3_product(trans_m, displ_r, displ);
    for (cs_lnum_t id = 0; id < 3; id++)
      out_coords[id] = start_coords[id] + displ[id];

    /* Particle velocity */
    cs_math_33t_3_product(trans_m, part_vel_r, out_vel);

    /* Flow-seen velocity */
    cs_math_33t_3_product(trans_m, part_vel_seen_r, out_vel_seen);
  }

  else { /* local_reference_frame == false */
    for (cs_lnum_t id = 0; id < 3; id++) {
      out_coords[id] = start_coords[id] + displ_r[id];
      out_vel[id] = part_vel_r[id];
      out_vel_seen[id] = part_vel_seen_r[id];
    }
  }

}

/*----------------------------------------------------------------------------*/
/*! \brief Integration of SDEs by 1st order time scheme for one particle
 *
 * \param[in, out] p_set     reference to particle set
 * \param[in]      p_id      particle index in set
 * \param[in]      dt_part   remaining time step associated to the particle
 * \param[in]      nor       current step id (for 2nd order scheme)
 * \param[in]      taup      dynamic characteristic time
 * \param[in]      tlag      lagrangian fluid characteristic time
 * \param[in]      piil      term in integration of up sdes
 * \param[in]      bx        turbulence characteristics
 * \param[in]      vagaus    gaussian random variables
 * \param[in]      brgaus    gaussian random variables
 * \param[in]      force_p   forces per mass unit on particles (m/s^2)
 * \param[in]      beta      proportional to the gradient of T_lag
 */
/*----------------------------------------------------------------------------*/

void
cs_sde_vels_pos_1_st_order_time_integ(cs_lagr_particle_set_t         &p_set,
                                      cs_lnum_t                       p_id,
                                      cs_real_t                       dt_part,
                                      int                             nor,
                                      const cs_array<cs_real_t>&      taup,
                                      const cs_array_2d<cs_real_t>&   tlag,
                                      const cs_array_2d<cs_real_t>&   piil,
                                      const cs_array_3d<cs_real_t>&   bx,
                                      const cs_array_2d<cs_real_t>&   vagaus,
                                      const cs_real_6_t               brgaus,
                                      const cs_real_3_t               force_p,
                                      const cs_real_3_t               beta)
{
  CS_PROFILE_FUNC_RANGE();

  cs_real_3_t out_coords, out_vel, out_vel_seen;
  cs_real_t brown_state_1 = 0.;

  _sde_vels_pos_1_st_order_kernel(p_set,
                                  p_id,
                                  dt_part,
                                  nor,
                                  taup,
                                  tlag,
                                  piil,
                                  bx,
                                  vagaus,
                                  brgaus,
                                  force_p,
                                  beta,
                                  false, /* is_virtual */
                                  out_coords,
                                  out_vel,
                                  out_vel_seen,
                                  &brown_state_1);

  auto *part_coords   = p_set.attr_real_ptr(p_id, CS_LAGR_COORDS);
  auto *part_vel      = p_set.attr_real_ptr(p_id, CS_LAGR_VELOCITY);
  auto *part_vel_seen = p_set.attr_real_ptr(p_id, CS_LAGR_VELOCITY_SEEN);

  for (cs_lnum_t id = 0; id < 3; id++) {
    part_coords[id] = out_coords[id];
    part_vel[id] = out_vel[id];
    part_vel_seen[id] = out_vel_seen[id];
  }

  if (   cs_glob_lagr_brownian->lamvbr == 1
      && cs_glob_lagr_time_scheme->t_order == 2)
    p_set.attr_real(p_id, CS_LAGR_BROWN_STATE_1) = brown_state_1;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute deterministic position for the virtual partner
 *        (cell_wise_integ == 1) without modifying the particle state in p_set.
 *
 * \param[in]  p_set     reference to particle set (read-only)
 * \param[in]  p_id      particle index in set
 * \param[in]  dt_part   remaining time step associated to the particle
 * \param[in]  nor       current step id
 * \param[in]  taup      dynamic characteristic time
 * \param[in]  tlag      lagrangian fluid characteristic time
 * \param[in]  piil      term in integration of up sdes
 * \param[in]  bx        turbulence characteristics
 * \param[in]  force_p   forces per mass unit on particles (m/s^2)
 * \param[in]  beta      proportional to the gradient of T_lag
 * \param[out] target    computed target coordinates of virtual partner
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_sde_predict_virtual_partner(const cs_lagr_particle_set_t    &p_set,
                                    cs_lnum_t                        p_id,
                                    cs_real_t                        dt_part,
                                    int                              nor,
                                    const cs_array<cs_real_t>&       taup,
                                    const cs_array_2d<cs_real_t>&    tlag,
                                    const cs_array_2d<cs_real_t>&    piil,
                                    const cs_array_3d<cs_real_t>&    bx,
                                    const cs_real_3_t                force_p,
                                    const cs_real_3_t                beta,
                                    cs_real_3_t                      target)
{
  CS_PROFILE_FUNC_RANGE();

  static const cs_real_6_t zero_brgaus = {0., 0., 0., 0., 0., 0.};
  /* Non-owning view on a stack buffer (no per-particle allocation) */
  assert(taup.size() <= CS_LAGR_MAX_CARRIER_PHASES);
  cs_real_t zero_vagaus_buf[(CS_LAGR_MAX_CARRIER_PHASES + 2) * 3] = {0};
  cs_array_2d<cs_real_t> zero_vagaus(zero_vagaus_buf, taup.size() + 2, 3);

  cs_real_3_t dummy_vel, dummy_vel_seen;

  _sde_vels_pos_1_st_order_kernel(const_cast<cs_lagr_particle_set_t &>(p_set),
                                  p_id,
                                  dt_part,
                                  nor,
                                  taup,
                                  tlag,
                                  piil,
                                  bx,
                                  zero_vagaus,
                                  zero_brgaus,
                                  force_p,
                                  beta,
                                  true, /* is_virtual */
                                  target,
                                  dummy_vel,
                                  dummy_vel_seen,
                                  nullptr);
}

/*----------------------------------------------------------------------------*/
/*! \brief Integration of SDEs by 2nd order scheme
 *
 * When there has beed interaction with a boundary face, the velocity and
 * velocity seen computations are forced to 1st order.
 *
 * \param[in]  p_id      particle index in set
 * \param[in]  dt_part   remaining time step associated to the particle
 * \param[in]  nor       current step id (for 2nd order scheme)
 * \param[in]  taup      dynamic characteristic time
 * \param[in]  tlag      lagrangian fluid characteristic time
 * \param[in]  piil      term in integration of up sdes
 * \param[in]  bx        turbulence characteristics
 * \param[out] tsfext    info for return coupling source terms
 * \param[in]  vagaus    gaussian random variables
 * \param[in]  brgaus    gaussian random variables
 * \param[in]  force_p   forces per mass unit on particles (m/s^2)
 * \param[in]  beta      proportional to the gradient of T_lag
 */
/*----------------------------------------------------------------------------*/

static void
_sde_vels_pos_2_nd_order_time_integ(cs_lagr_particle_set_t         &p_set,
                                    cs_lnum_t                       p_id,
                                    cs_real_t                       dt_part,
                                    int                             nor,
                                    const cs_array<cs_real_t>&      taup,
                                    const cs_array_2d<cs_real_t>&   tlag,
                                    const cs_array_2d<cs_real_t>&   piil,
                                    const cs_array_3d<cs_real_t>&   bx,
                                    cs_real_t                      *tsfext,
                                    const cs_array_2d<cs_real_t>&   vagaus,
                                    const cs_real_6_t               brgaus,
                                    const cs_real_3_t               force_p,
                                    const cs_real_3_t               beta)
{
  cs_real_t  aux0, aux1, aux2, aux3, aux4, aux5, aux6, aux7, aux8, aux9;
  cs_real_t  aux10, aux11, aux12, aux17, aux18, aux19;
  cs_real_t  aux20;
  cs_real_t  ter1, ter2, ter3, ter4, ter5;
  cs_real_t  sige, tapn, gamma2;
  cs_real_t  grgam2, gagam;
  cs_real_t  p11, p21, p22;
  cs_real_t  tbriu = 0.;

  cs_lagr_extra_module_t *extra_i = cs_get_lagr_extra_module();
  cs_lagr_extra_module_t *extra = extra_i;

  /* Initializations
     ===========================================================================*/

  /* Integration of the SDE on partilces
     ===========================================================================*/

  /* Computation each sub-time step
     ---------------------------------------------------------------------------*/
  /* Compute tau_p*A_p and II*TL+<u>:
   * ------------------------------- */
  cs_real_6_t auxl;

  /* use previous step for t_order == 1 or prediction step
   * and current one for correction step; use current cell for cell-wise */
  cs_lnum_t cell_id = (cs_glob_lagr_time_scheme->cell_wise_integ == 1)
                      ? p_set.attr_lnum(p_id, CS_LAGR_CELL_ID)
                      : p_set.attr_n_lnum(p_id, 2-nor, CS_LAGR_CELL_ID);

  for (cs_lnum_t id = 0; id < 3; id++) {
    auxl[id] = force_p[id];

    if (nor == 1)
      auxl[id + 3] =   piil(0, id) * tlag(0, id)
                     + extra->vel->vals[1][cell_id * 3 + id];
    else
      auxl[id + 3] =   piil(0, id) * tlag(0, id)
                     + extra->vel->vals[0][cell_id * 3 + id];

  }

  /* Prediction step
  ===========================================================================*/

  if (nor == 1) {

    /* Save tau_p^n */
    p_set.attr_real(p_id, CS_LAGR_TAUP_AUX) = taup[0];

    /* Save coupling */
    if (cs_glob_lagr_time_scheme->iilagr == CS_LAGR_TWOWAY_COUPLING) {

      aux0     = -dt_part / taup[0];
      aux1     =  exp(aux0);
      *tsfext  =   taup[0]
                   * p_set.attr_real(p_id, CS_LAGR_MASS)
                   * (-aux1 + (aux1 - 1.0) / aux0);
    }

    /* Load terms at t = t_n : */
    auto *old_part_vel      =
      p_set.attr_n_real_ptr(p_id, 1, CS_LAGR_VELOCITY);
    auto *old_part_vel_seen =
      p_set.attr_n_real_ptr(p_id, 1, CS_LAGR_VELOCITY_SEEN);
    auto *pred_part_vel_seen =
      p_set.attr_real_ptr(p_id, CS_LAGR_PRED_VELOCITY_SEEN);
    auto *pred_part_vel =
      p_set.attr_real_ptr(p_id, CS_LAGR_PRED_VELOCITY);

    for (cs_lnum_t id = 0; id < 3; id++) {

      aux0    =  -dt_part / taup[0];
      aux1    =  -dt_part / tlag(0, id);
      aux2    = exp(aux0);
      aux3    = exp(aux1);
      aux4    = tlag(0, id) / (tlag(0, id) - taup[0]);
      aux5    = aux3 - aux2;

      pred_part_vel_seen[id] =   0.5 * old_part_vel_seen[id]
                               * aux3 + auxl[id + 3]
                               * (-aux3 + (aux3 - 1.0) / aux1);

      ter1    = 0.5 * old_part_vel[id] * aux2;
      ter2    = 0.5 * old_part_vel_seen[id] * aux4 * aux5;
      ter3    =   auxl[id + 3]
                * (  -aux2 + ((tlag(0, id) + taup[0]) / dt_part) * (1.0 - aux2)
                   - (1.0 + tlag(0, id) / dt_part) * aux4 * aux5);
      ter4    = auxl[id] * (-aux2 + (aux2 - 1.0) / aux0);
      pred_part_vel[id] = ter1 + ter2 + ter3 + ter4;

    }

    /* Euler scheme */

    cs_sde_vels_pos_1_st_order_time_integ(p_set,
                                          p_id,
                                          dt_part,
                                          nor,
                                          taup,
                                          tlag,
                                          piil,
                                          bx,
                                          vagaus,
                                          brgaus,
                                          force_p,
                                          beta);
  }
  else {

    /* Correction stage  (not called if a specific treatment at a face has
     *                    occured during previous trajectography step)
     * ----------------*/

    /* Compute Us */
    /* FIXME bugged? should not be CS_LAGR_REBOUND_ID != 0 */
    if (   !p_set.flag(p_id, CS_LAGR_PART_IMPOSED_MOTION)
        && p_set.attr_lnum(p_id, CS_LAGR_REBOUND_ID) == 0) {
      cs_real_t *part_vel
        = p_set.attr_real_ptr(p_id, CS_LAGR_VELOCITY);
      cs_real_t *part_vel_seen
        = p_set.attr_real_ptr(p_id, CS_LAGR_VELOCITY_SEEN);
      cs_real_t *old_part_vel
        = p_set.attr_n_real_ptr(p_id, 1, CS_LAGR_VELOCITY);
      cs_real_t *old_part_vel_seen
        = p_set.attr_n_real_ptr(p_id, 1, CS_LAGR_VELOCITY_SEEN);
      cs_real_t *pred_part_vel_seen
        = p_set.attr_real_ptr(p_id, CS_LAGR_PRED_VELOCITY_SEEN);
      cs_real_t *pred_part_vel
        = p_set.attr_real_ptr(p_id, CS_LAGR_PRED_VELOCITY);

      for (cs_lnum_t id = 0; id < 3; id++) {

        aux0    =  -dt_part / taup[0];
        aux1    =  -dt_part / tlag(0, id);
        aux2    = exp(aux0);
        aux3    = exp(aux1);
        aux4    = tlag(0, id) / (tlag(0, id) - taup[0]);
        aux5    = aux3 - aux2;
        aux6    = aux3 * aux3;

        ter1    = 0.5 * old_part_vel_seen[id] * aux3;
        ter2    = auxl[id + 3] * (1.0 - (aux3 - 1.0) / aux1);
        ter3    =  -aux6 + (aux6 - 1.0) / (2.0 * aux1);
        ter4    = 1.0 - (aux6 - 1.0) / (2.0 * aux1);

        sige    =   (  ter3 * bx(0, id, 0)
                     + ter4 * bx(0, id, 1) )
                  * (1.0 / (1.0 - aux6));

        ter5    = 0.5 * tlag(0, id) * (1.0 - aux6);

        part_vel_seen[id] =   pred_part_vel_seen[id] + ter1 + ter2
                            + sige * sqrt(ter5) * vagaus(0, id);

        /* compute Up */
        ter1    = 0.5 * old_part_vel[id] * aux2;
        ter2    = 0.5 * old_part_vel_seen[id] * aux4 * aux5;
        ter3    =   auxl[id + 3]
                * (   1.0 - ((tlag(0, id) + taup[0]) / dt_part) * (1.0 - aux2)
                    + (tlag(0, id) / dt_part) * aux4 * aux5)
          + auxl[id] * (1.0 - (aux2 - 1.0) / aux0);

        tapn    = p_set.attr_real(p_id, CS_LAGR_TAUP_AUX);

        aux7    = exp(-dt_part / tapn);
        aux8    = 1.0 - aux3 * aux7;
        aux9    = 1.0 - aux6;
        aux10   = 1.0 - aux7 * aux7;
        aux11   = tapn / (tlag(0, id) + tapn);
        aux12   = tlag(0, id) / (tlag(0, id) - tapn);
        aux17   = sige * sige * aux12 * aux12;
        aux18   = 0.5 * tlag(0, id) * aux9;
        aux19   = 0.5 * tapn * aux10;
        aux20   = tlag(0, id) * aux11 * aux8;

        /* compute correlation matrix */
        gamma2  = sige * sige * aux18;
        grgam2  = aux17 * (aux18 - 2.0 * aux20 + aux19);
        gagam   = sige * sige * aux12 * (aux18 - aux20);

        /* Gaussian vector simulation */

        p11  = sqrt(cs::max(0.0, gamma2));
        if (p11 > cs_math_epzero) {
          p21  = gagam / p11;
          p22  = grgam2 - p21 * p21;
          p22  = sqrt(cs::max(0.0, p22));
        }
        else {
          p21  = 0.0;
          p22  = 0.0;
        }

        ter4    = p21 * vagaus(0, id) + p22 * vagaus(1, id);

        /* Compute terms in Brownian movement */
        if (cs_glob_lagr_brownian->lamvbr == 1)
          tbriu = brgaus[id + 3]
            * p_set.attr_real(p_id, CS_LAGR_BROWN_STATE_1);
        else
          tbriu = 0.0;

        /* finalize writing */

        part_vel[id] = pred_part_vel[id] + ter1 + ter2 + ter3 + ter4 + tbriu;

      }
    }
  }
}


/*----------------------------------------------------------------------------*/
/*!
 * \brief Torque about the pivot point of a force acting at the centre of a
 *        particle at the wall (local frame of the boundary face).
 *
 * As for the other torques of the wall submodel, the torque is written as
 * a wall-parallel vector (force times lever arm, positive when it drives
 * the particle in the corresponding direction):
 * - the wall-normal component acts with the lever arm arm_n (horizontal
 *   distance between the pivot point and the centre) and is projected on
 *   the direction of the velocity of the fluid seen (the pivot point is
 *   downstream); a force towards the wall (> 0) opposes rolling;
 * - each wall-parallel component acts with the lever arm arm_t (height of
 *   the centre above the pivot point) and keeps its sign.
 *
 * \param[in]   force   force in the local frame
 * \param[in]   arm_n   lever arm of the wall-normal component
 * \param[in]   arm_t   lever arm of the wall-parallel components
 * \param[in]   vvue    velocity of the fluid seen in the local frame
 * \param[out]  torque  torque (components 1 and 2)
 */
/*----------------------------------------------------------------------------*/

static inline void
_wall_centre_force_torque(const cs_real_t  force[3],
                          cs_real_t        arm_n,
                          cs_real_t        arm_t,
                          const cs_real_t  vvue[3],
                          cs_real_t        torque[3])
{
  cs_real_t vt = sqrt(cs_math_pow2(vvue[1]) + cs_math_pow2(vvue[2]));
  cs_real_t inv_vt = (vt > 0.) ? 1. / vt : 0.;

  torque[0] = 0.;
  for (int id = 1; id < 3; id++)
    torque[id] = - force[0] * arm_n * vvue[id] * inv_vt + force[id] * arm_t;
}


/*----------------------------------------------------------------------------*/
/*! \brief Near-wall deposition submodel (Guingo & Minier, 2007)
 *
 *  1/ Modification of the coordinate system (global -> local)
 *  2/ Integration of wall-normal stochastic dynamics and boundary interaction
 *  3/ Integration of the stochastic differential equations in the 2 tangential
 *     directions along the boundary face
 *  4/ Modification of the coordinate system (local -> global)
 *  5/ Update of the particle position
 *
 * \param[in]  p_set     reference to particle set
 * \param[in]  p_id      particle index in set
 * \param[in]  dt_part   remaining time step associated to the particle
 * \param[in]  nor       current step id (for 2nd order scheme)
 * \param[in]  taup      dynamic characteristic time
 * \param[in]  piil      term in integration of UP SDEs
 * \param[in]  vagaus    gaussian random variables
 * \param[in]  romp      particles associated density
 * \param[in]  force_p   forces per mass unit on particles (m/s^2)
 * \param[in]  tempf     temperature of the fluid (K)
 * \param[in]  vislen    FIXME
 * \param[in]  events    associated events set
 * \param[in]  depint    interface location near-wall/core-flow
 * \param[in]  n_new_particles
 *
 */
/*----------------------------------------------------------------------------*/

static void
_sde_vels_pos_near_wall_submodel(cs_lagr_particle_set_t         &p_set,
                                 cs_lnum_t                       p_id,
                                 cs_real_t                       dt_part,
                                 int                             nor,
                                 const cs_real_t                 taup,
                                 const cs_real_3_t               piil,
                                 const cs_real_3_t              *vagaus,
                                 const cs_real_t                 romp,
                                 const cs_real_3_t               force_p,
                                 cs_real_t                       tempf,
                                 const cs_real_t                 vislen[],
                                 cs_lagr_event_set_t            *events,
                                 cs_real_t                      *depint,
                                 cs_lnum_t                      *n_new_particles)
{
  /* mesh and mesh quantities */
  cs_mesh_quantities_t *mq = cs_glob_mesh_quantities;

  cs_lagr_extra_module_t *extra_i = cs_get_lagr_extra_module();
  cs_lagr_extra_module_t *extra = extra_i;

  cs_lagr_boundary_interactions_t  *bi = cs_glob_lagr_boundary_interactions;

  /* Hydrodynamic drag and torque on a deposited particle     */
  cs_real_t drag_force[3] = {0, 0, 0};
  cs_real_t drag_torque[3] = {0, 0, 0};

  /* Lift force and torque on a deposited particle   */
  cs_real_t lift_force[1] = {0};
  cs_real_t lift_torque[3] = {0, 0, 0};

  /* Volume force (apparent weight + pressure gradient) and torque
   * on a deposited particle */
  cs_real_t pg_force[3] = {0, 0, 0};
  cs_real_t pg_torque[3] = {0, 0, 0};

  /* Adhesion force and torque on a deposited particle   */
  cs_real_t adhes_torque[3] = {0, 0, 0};

  /* Map field arrays */
  const int _prev_id = (extra->vel->n_time_vals > 1) ? 1 : 0;
  const cs_real_3_t *cvar_vel
    = (const cs_real_3_t *)(extra->vel->vals[_prev_id]);

  /* ===========================================================================
   * 1. INITIALIZATIONS
   * ======================================================================== */

  const cs_real_t  *grav  = cs_glob_physical_constants->gravity;

  cs_real_t p_mass = p_set.attr_real(p_id, CS_LAGR_MASS);
  cs_real_t p_diam = p_set.attr_real(p_id, CS_LAGR_DIAMETER);
  cs_real_t p_stat_w = p_set.attr_real(p_id, CS_LAGR_STAT_WEIGHT);

  /* use previous step for t_order == 1 or prediction step
   * and current one for correction step; use current cell for cell-wise */
  cs_lnum_t cell_id = (cs_glob_lagr_time_scheme->cell_wise_integ == 1)
                      ? p_set.attr_lnum(p_id, CS_LAGR_CELL_ID)
                      : p_set.attr_n_lnum(p_id, 2-nor, CS_LAGR_CELL_ID);

  cs_lnum_t face_id = p_set.attr_lnum(p_id, CS_LAGR_NEIGHBOR_FACE_ID);

  assert(face_id > -1);

  cs_real_t ustar = extra->ustar->val[face_id];
  cs_real_t lvisq = vislen[face_id];

  cs_real_t tvisq;
  if (ustar > 0.0)
    tvisq = lvisq / ustar;
  else
    tvisq = cs_math_big_r;

  /* Constants for the calculation of bxp and tlp  */
  cs_real_t c0 = cs_turb_crij_c0;

  cs_real_t cl = 1.0 / (0.5 + 0.75 * c0);

  /* Pointer on the density w.r.t the flow    */
  cs_real_t romf = extra->cromf->val[cell_id];

  cs_real_t visccf = extra->viscl->val[cell_id] / romf;

  cs_real_t yplus = p_set.attr_real(p_id, CS_LAGR_YPLUS);

  /* Turbulent kinetic energy and dissipation w.r.t y+  */
  cs_real_t energi, dissip;
  if (yplus <= 5.0) {

    energi = 0.1 * cs_math_pow2(yplus) * cs_math_pow2(ustar);
    dissip = 0.2 * cs_math_pow4(ustar) / visccf;

  }

  else if (yplus <= 30.0) {

    energi = cs_math_pow2(ustar) / sqrt(0.09);
    dissip = 0.2 * cs_math_pow4(ustar) / visccf;

  }
  else {

    assert(yplus <= 100.0); /* should not arrive here otherwise */

    energi   = cs_math_pow2(ustar) / sqrt(0.09);
    dissip   = cs_math_pow4(ustar) / (0.41 * yplus * visccf);

  }

  /* ===========================================================================
   * 2. Reference frame change:
   * --------------------------
   * global reference frame --> local reference frame for the boundary face
   * ======================================================================== */

  const cs_real_3_t *rot_m
    = (const cs_real_3_t *)cs_glob_lagr_b_face_proj[face_id];

  /* 2.1 - particle velocity   */

  cs_real_t *old_part_vel =
    p_set.attr_n_real_ptr(p_id, 1, CS_LAGR_VELOCITY);
  cs_real_t vpart[3];

  cs_math_33_3_product(rot_m, old_part_vel, vpart);

  cs_real_t vpart0[3] = {vpart[0], vpart[1], vpart[2]};

  /* 2.2 - flow-seen velocity  */

  cs_real_t *old_part_vel_seen =
    p_set.attr_n_real_ptr(p_id, 1, CS_LAGR_VELOCITY_SEEN);
  cs_real_t vvue[3];

  cs_math_33_3_product(rot_m, old_part_vel_seen, vvue);

  /* 2.3 - Gravity vector */

  cs_real_t grav_r[3];

  cs_math_33_3_product(rot_m, grav, grav_r);

  /* 2.4 - flow velocity  */

  cs_real_t vflui[3];

  cs_math_33_3_product(rot_m, cvar_vel[cell_id], vflui);

  cs_real_t norm = sqrt(cs_math_pow2(vflui[1]) + cs_math_pow2(vflui[2]));
  cs_real_t inv_norm = ((norm > cs_math_zero_threshold) ?  1. / norm : 0);

  /* Velocity norm w.r.t y+ */
  cs_real_t norm_vit;

  if (yplus <= 5.0)
    norm_vit = yplus * ustar;

  else if (yplus <= 30.0)
    norm_vit = ( -3.05 + 5.0 * log(yplus)) * ustar;

  else {
    assert(yplus < 100.0);
    norm_vit = (2.5 * log (yplus) + 5.5) * ustar;
  }

  vflui[1] = norm_vit * vflui[1] * inv_norm;
  vflui[2] = norm_vit * vflui[2] * inv_norm;

  /* 2.5 Particle force: - pressure gradient/romp + external force + g   */

  cs_real_t force_p_r[3];

  cs_math_33_3_product(rot_m, force_p, force_p_r);

  /* 2.6 - "piil" term    */

  cs_real_t piilp[3];

  cs_math_33_3_product(rot_m, piil, piilp);

  /* 2.7 - tlag */

  cs_real_t tlp = cs_math_epzero;
  if (dissip > cs_math_zero_threshold) {

    tlp = cl * energi / dissip;
    tlp = cs::max(tlp, cs_math_epzero);

  }

  /* 2.8 - bx   */
  cs_real_t bxp = sqrt(c0 * dissip);

  /* =========================================================================
   * 3. Integration of the EDS on the particles
   * =========================================================================*/

  /* Retrieve of the turbulent kinetic energy */
  cs_real_t  enertur;
  if (extra->itytur == 2 || extra->itytur == 4 ||
      extra->iturb == 50 || extra->iturb == 60)
    enertur  = extra->cvar_k->vals[_prev_id][cell_id];

  else if (extra->itytur == 3) {
    enertur  = 0.5 * (  extra->cvar_rij->vals[_prev_id][6*cell_id    ]
                      + extra->cvar_rij->vals[_prev_id][6*cell_id + 1]
                      + extra->cvar_rij->vals[_prev_id][6*cell_id + 2]);
  }

  cs_lnum_t marko  = p_set.attr_lnum(p_id, CS_LAGR_MARKO_VALUE);
  cs_real_t interf = p_set.attr_real(p_id, CS_LAGR_INTERF);
  cs_real_t depl[3];

  cs_lagr_deposition(dt_part,
                     &marko,
                     tempf,
                     lvisq,
                     tvisq,
                     vpart,
                     vvue,
                     depl,
                     &p_diam,
                     romp,
                     taup,
                     &yplus,
                     &interf,
                     &enertur,
                     grav_r,
                     vflui,
                     force_p_r,
                     piilp,
                     depint);

  p_set.attr_lnum(p_id, CS_LAGR_MARKO_VALUE) = marko;

  if (p_set.flag(p_id, CS_LAGR_PART_DEPOSITION_FLAGS)) {

    depl[0]  = 0.0;
    vpart[0] = 0.0;

    if (cs_glob_lagr_reentrained_model->wall_seen_model == 1) {

      /* Henry & Minier (2014), Eq. (8)-(9): Ornstein-Uhlenbeck process for
       * the fluctuation of the tangential velocity seen around the mean
       * fluid velocity, with timescale T+ = 5 and the streamwise and
       * spanwise rms of Matida et al. (2000) at the particle centre;
       * exact integration over the time step */

      const cs_real_t t_seen = 5.0 * tvisq;
      const cs_real_t aux2 = exp(-dt_part / t_seen);
      const cs_real_t g_sd = sqrt(1.0 - aux2 * aux2);

      const cs_real_t sig_x
        = ustar * 0.40 * yplus / (1.0 + 0.0239 * pow(yplus, 1.496));
      const cs_real_t sig_z
        = ustar * 0.19 * yplus / (1.0 + 0.0361 * pow(yplus, 1.322));

      /* Streamwise (e_x) and spanwise (e_z) unit vectors in the wall plane */
      cs_real_t e_x[2] = {1.0, 0.0};
      cs_real_t n_fl = sqrt(cs_math_pow2(vflui[1]) + cs_math_pow2(vflui[2]));
      if (n_fl > cs_math_zero_threshold) {
        e_x[0] = vflui[1] / n_fl;
        e_x[1] = vflui[2] / n_fl;
      }
      const cs_real_t e_z[2] = {-e_x[1], e_x[0]};

      cs_real_t f_x =   (vvue[1] - vflui[1]) * e_x[0]
                      + (vvue[2] - vflui[2]) * e_x[1];
      cs_real_t f_z =   (vvue[1] - vflui[1]) * e_z[0]
                      + (vvue[2] - vflui[2]) * e_z[1];

      f_x = f_x * aux2 + sig_x * g_sd * vagaus[0][0];
      f_z = f_z * aux2 + sig_z * g_sd * vagaus[0][1];

      for (cs_lnum_t id = 1; id < 3; id++)
        vvue[id] = vflui[id] + f_x * e_x[id-1] + f_z * e_z[id-1];

    }

    else {

      /* Integration in the 2 other directions */

      for (cs_lnum_t id = 1; id < 3; id++) { // FIXME seems strange

        cs_lnum_t i0 = id-1;

        cs_real_t tci   = piilp[id] * tlp + vflui[id];
        cs_real_t aux2  = exp(-dt_part / tlp);
        cs_real_t aux6  = bxp * bxp * tlp;

        /* --> Terms for the flow-seen velocity     */
        cs_real_t ter1f = vvue[id] * aux2;
        cs_real_t ter2f = tci * (1.0 - aux2);

        /* --> (2.3) Coefficients computation for the stochastic integrals:  */
        cs_real_t gama2 = 0.5 * (1.0 - aux2 * aux2);

        /* --> Integral for the flow-seen velocity  */
        cs_real_t p11   = sqrt (gama2 * aux6);
        cs_real_t ter3f = p11 * vagaus[0][i0];

        /* --> flow-seen velocity    */
        vvue[id] = ter1f + ter2f + ter3f;

      }

    }

  }

  else { /* Particle in flow */

    for (cs_lnum_t id = 1; id < 3; id++) {

      cs_lnum_t i0 = id-1;

      cs_real_t tci   = piilp[id] * tlp + vflui[id];
      cs_real_t v_lim = force_p_r[id] * taup;

      /* Analytical coefficients and covariances (Minier & Peirano 2006) */
      cs_lagr_sde_step_coeffs_t c;
      _lagr_sde_compute_step_coeffs(dt_part,
                                    taup,
                                    tlp,
                                    bxp,
                                    &c);

      /* --> Terms for the trajectory (Table 4) */
      cs_real_t ter1x = c.a1 * vpart[id];
      cs_real_t ter2x = c.b1 * vvue[id];
      cs_real_t ter3x = c.c1 * tci;
      cs_real_t ter4x = (dt_part - c.a1) * v_lim;

      /* --> Terms for the flow-seen velocity (Table 4) */
      cs_real_t ter1f = vvue[id] * c.exp_tlag;
      cs_real_t ter2f = tci * (1.0 - c.exp_tlag);
      cs_real_t p11   = sqrt(cs::max(0.0, c.var_gam));
      cs_real_t ter3f = p11 * vagaus[0][i0];

      /* --> Terms for the particles velocity (Table 4) */
      cs_real_t ter1p = vpart[id] * c.exp_taup;
      cs_real_t ter2p = vvue[id] * c.d1;
      cs_real_t ter3p = tci * (c.e1 - c.d1);
      cs_real_t ter4p = v_lim * c.e1;

      cs_real_t ter5p = 0.0, ter5x = 0.0;
      _lagr_sde_cholesky_increments(p11,
                                    c.cov_gam_ggam,
                                    c.cov_gam_omega,
                                    c.var_ggam,
                                    c.cov_ggam_omega,
                                    c.var_omega,
                                    vagaus[0][i0],
                                    vagaus[1][i0],
                                    vagaus[2][i0],
                                    &ter5p,
                                    &ter5x);

      /* --> trajectory  */
      depl[id] = ter1x + ter2x + ter3x + ter4x + ter5x;

      /* --> flow-seen velocity    */
      vvue[id] = ter1f + ter2f + ter3f;

      /* --> particles velocity    */
      vpart[id] = ter1p + ter2p + ter3p + ter4p + ter5p;

    }

  }

  if (cs_glob_lagr_model->resuspension == 1) {

    cs_real_t p_height = p_diam;
    if (p_set.p_am->count[0][CS_LAGR_HEIGHT] > 0)
      p_height = p_set.attr_real(p_id, CS_LAGR_HEIGHT);

    cs_lnum_t iresusp = 0;

    if (p_set.flag(p_id, CS_LAGR_PART_DEPOSITION_FLAGS)) {

      cs_lnum_t n_f_id
        = p_set.attr_lnum(p_id, CS_LAGR_NEIGHBOR_FACE_ID);

      cs_lnum_t nfabor = cs_glob_mesh->n_b_faces;

      /* Resuspension model
       * differentiation between monolayer and multilayer resuspension
       * based on the mean deposit height
       * (another possibility is to use the jamming limit...) */
      cs_real_t diam_mean = cs_glob_lagr_clogging_model->diam_mean;

      if (   (cs_glob_lagr_model->clogging == 0 && iresusp == 0)
          || (   cs_glob_lagr_model->clogging == 1
              &&   bound_stat[n_f_id + nfabor * bi->ihdepm]
                 < diam_mean && iresusp == 0)) {

        /* Monolayer resuspension */

        /* Calculation of the hydrodynamic drag and torque
         * applied on the deposited particle   */

        drag_force[0] =  3.0 * cs_math_pi * p_diam
          * (vvue[0] - vpart[0]) * visccf * romf * 3.39;
        drag_torque[0] = 0.0;

        for (cs_lnum_t id = 1; id < 3; id++) {

          drag_force[id]   =  3.0 * cs_math_pi * p_diam
            * (vvue[id] - vpart[id]) * visccf * romf * f_corr;
          drag_torque[id] = g_corr * drag_force[id] * p_diam * 0.5;

        }

        /* Calculation of lift force (torque computed below) */
        lift_force[0] = - 20.0 * cs_math_pow2(visccf) * romf *
          pow(ustar * p_diam * 0.5 / visccf, 2.31);

        /* Calculation of unified volume force (apparent weight, dynamic
           pressure gradient, and external forces) */
        for (cs_lnum_t id = 0; id < 3; id++) {
          pg_force[id] = p_mass * force_p_r[id];
        }

        /* Case with consolidation */
        cs_real_t p_consol_h = 0.0;
        if (p_set.p_am->count[0][CS_LAGR_CONSOL_HEIGHT] > 0)
          p_consol_h = p_set.attr_real(p_id, CS_LAGR_CONSOL_HEIGHT);

        if (    cs_glob_lagr_consolidation_model->iconsol > 0
             && p_consol_h > 0.01 * diam_mean) {

          p_set.attr_real(p_id, CS_LAGR_ADHESION_FORCE)
            = cs_glob_lagr_consolidation_model->force_consol;
          p_set.attr_real(p_id, CS_LAGR_ADHESION_TORQUE)
            = cs_glob_lagr_consolidation_model->force_consol * p_diam * 0.5;

        }

        cs_real_t adhes_force =
          p_set.attr_real(p_id, CS_LAGR_ADHESION_FORCE);

        /* Lever arm of the wall-normal forces (lift, apparent weight,
           pressure gradient) about the pivot point: these forces act through
           the particle centre, so their lever arm is the distance a0 between
           the pivot point (where the particle is in contact with the asperity)
           and the projection of the centre on the wall, i.e.
           the lever arm of the adhesion force (ADH_TORQUE / adh_force).
           The pivot point lies on the particle surface, so the lever arm of
           the wall-parallel components (apparent weight, pressure gradient)
           is the height of the centre above it, sqrt(R^2 - a0^2); these
           components keep their sign (a wall-parallel force opposed to the
           flow opposes rolling). */

        cs_real_t norm_arm = 0.0;
        if (adhes_force > 0.0)
          norm_arm =   p_set.attr_real(p_id, CS_LAGR_ADHESION_TORQUE)
                     / adhes_force;

        for (cs_lnum_t id = 1; id < 3; id++) {

          lift_torque[id] = -lift_force[0] * norm_arm
            * vvue[id] / sqrt(cs_math_pow2(vvue[1]) + cs_math_pow2(vvue[2]) );

        }

        cs_real_t tang_arm =
          sqrt(cs::max(cs_math_pow2(p_diam * 0.5) - cs_math_pow2(norm_arm),
                       0.0));

        _wall_centre_force_torque(pg_force, norm_arm, tang_arm,
                                  vvue, pg_torque);

        /* Is there direct wall-normal lift-off of the particle ? */
        if (   (adhes_force + pg_force[0] + lift_force[0] + drag_force[0]) < 0
            && iresusp == 0) {

          /* Update of the number and weight of resuspended particles     */
          p_set.n_part_resusp += 1;
          p_set.weight_resusp += p_stat_w;

          if (events != nullptr) {
            const cs_real_t *part_vel
              = p_set.attr_real_const_ptr(p_id, CS_LAGR_VELOCITY);
            _add_resuspension_event(events,
                                    p_set,
                                    p_id,
                                    face_id,
                                    part_vel);
          }

          /* Update of surface covered and deposit height
           * (for non-rolling particles) */
          if (p_set.flag(p_id, CS_LAGR_PART_DEPOSITED)) {

            if (bi->iscovc > -1)
              bound_stat[n_f_id + nfabor * bi->iscovc]
                -=   cs_math_pi * cs_math_pow2(p_diam) * p_stat_w
                   * 0.25 / mq->b_face_surf[n_f_id];

            if (bi->ihdepm > -1)
              bound_stat[n_f_id + nfabor * bi->ihdepm]
                -=   cs_math_pi * p_height * cs_math_pow2(p_diam) * p_stat_w
                   * 0.25 / mq->b_face_surf[n_f_id];

            if (bi->ihdepv > -1)
              bound_stat[n_f_id + nfabor * bi->ihdepv]
                -=   cs_math_pow2(  cs_math_pi * p_height
                                  * cs_math_pow2(p_diam) * p_stat_w
                                  * 0.25 / mq->b_face_surf[n_f_id]);

            if (bi->inclg > -1)
              bound_stat[n_f_id + nfabor * bi->inclg] -= p_stat_w;

          }

          /* The particle is resuspended  */
          vpart[0] = cs::min(-1.0 / p_mass * dt_part
                             * cs::abs(drag_force[0] - adhes_force),
                             0.001);
          if (p_set.flag(p_id, CS_LAGR_PART_DEPOSITED)) {
            vpart[1] = 0.0;
            vpart[2] = 0.0;
          }

          p_set.unset_flag(p_id, CS_LAGR_PART_DEPOSITION_FLAGS);
          p_set.attr_real(p_id, CS_LAGR_ADHESION_FORCE) = 0.0;
          p_set.attr_real(p_id, CS_LAGR_ADHESION_TORQUE) = 0.0;

          if (cs_glob_lagr_model->clogging == 1) {
            if (cs::abs(p_height-p_diam)/p_diam > 1.0e-6) {
              cs_real_t d_resusp = cbrt(0.75 * cs_math_pow2(p_diam) * p_height);
              p_set.attr_real(p_id, CS_LAGR_DIAMETER) = d_resusp;
              if (p_set.p_am->count[0][CS_LAGR_HEIGHT] > 0)
                p_set.attr_real(p_id, CS_LAGR_HEIGHT) = d_resusp;
            }
          }

          if (p_set.p_am->count[0][CS_LAGR_N_LARGE_ASPERITIES] > 0)
            p_set.attr_lnum(p_id, CS_LAGR_N_LARGE_ASPERITIES) = 0;

          if (p_set.p_am->count[0][CS_LAGR_N_SMALL_ASPERITIES] > 0)
            p_set.attr_lnum(p_id, CS_LAGR_N_SMALL_ASPERITIES) = 0;

          if (p_set.p_am->count[0][CS_LAGR_DISPLACEMENT_NORM] > 0)
            p_set.attr_real(p_id, CS_LAGR_DISPLACEMENT_NORM) = 0.0;

          iresusp = 1;
        }
        /* No direct normal lift-off */
        else if (iresusp == 0) {

          /* Calculation of the norm of the hydrodynamic
           * torque and drag (tangential) */

          for (cs_lnum_t id = 1; id < 3; id++) {

            adhes_torque[id]  = - p_set.attr_real(p_id, CS_LAGR_ADHESION_TORQUE)
              * vvue[id] / sqrt(cs_math_pow2(vvue[1]) + cs_math_pow2(vvue[2]));
          }

          cs_real_t iner_tor = (7.0 / 5.0) * p_mass * cs_math_pow2((p_diam * 0.5));
          cs_real_t cst_1, cst_4;
          cst_4 =   6 * cs_math_pi * visccf
            * romf * f_corr * g_corr
            * cs_math_pow2(p_diam * 0.5);
          cst_1 = cst_4 * (p_diam * 0.5) / iner_tor;

          for (cs_lnum_t id = 1; id < 3; id++) {

            vpart0[id] = vpart[id];
            vpart[id]  =  vpart0[id] * exp(-cst_1 * dt_part)
                        + (vvue[id] + (adhes_torque[id] + lift_torque[id]
                                       + pg_torque[id]) / cst_4)
                        * (1.0 - exp(-cst_1 * dt_part) );

          }

          cs_real_t scalax  = vpart[1] * vvue[1] + vpart[2] * vvue[2];

          if (scalax > 0.0) {

            /* The calculated particle velocity is aligned   */
            /* with the flow seen   */
            /* --> The particle starts or keep on rolling    */

            /* If the particle stars rolling:
             * update of the surface covered and deposit height */

            if (p_set.flag(p_id, CS_LAGR_PART_DEPOSITED)) {

              if (bi->iscovc > -1)
                bound_stat[n_f_id + nfabor * bi->iscovc]
                  -=   cs_math_pi * cs_math_pow2(p_diam) * p_stat_w
                     * 0.25 / mq->b_face_surf[n_f_id];

              if (bi->ihdepm > -1)
                bound_stat[n_f_id + nfabor * bi->ihdepm]
                  -=   cs_math_pi * p_height * cs_math_pow2(p_diam) * p_stat_w
                     * 0.25 / mq->b_face_surf[n_f_id];

              if (bi->ihdepv > -1)
                bound_stat[n_f_id + nfabor * bi->ihdepv]
                  -=   cs_math_pow2(cs_math_pi * p_height
                     * cs_math_pow2(p_diam) * p_stat_w
                     * 0.25 / mq->b_face_surf[n_f_id]);

              if (bi->inclg > -1)
                bound_stat[n_f_id + nfabor * bi->inclg]
                  -= p_stat_w;

            }

            p_set.unset_flag(p_id, CS_LAGR_PART_DEPOSITION_FLAGS);
            p_set.set_flag(p_id, CS_LAGR_PART_ROLLING);

            vpart[0] = 0.0;

            for (cs_lnum_t id = 1; id < 3; id++) {

              if (cs::abs (vpart[id]) > cs::abs (vvue[id]))
                /* The velocity of the rolling particle cannot   */
                /* exceed the surrounding fluid velocity    */
                vpart[id] = vvue[id];

              /* Displacement: integral over the time step of the velocity
                 given above (same torques) */
              cs_real_t kkk =   vvue[id]
                              + (  adhes_torque[id] + lift_torque[id]
                                 + pg_torque[id]) / cst_4;
              cs_real_t kk  = vpart0[id] - kkk;

              depl[id]
                = (kkk * dt_part + kk / cst_1 * (1. - exp(-cst_1 * dt_part)));

            }

            iresusp = 1;

          }
          /* if (scalax..) */
          else {

            /* The particle is not set into motion or stops:
             * velocity and displacement are null */

            /* A rolling particle that stops is deposited again
             * (it keeps its adhesion force, see cs_lagr_resuspension):
             * update of the surface covered and deposit height */

            if (p_set.flag(p_id, CS_LAGR_PART_ROLLING)) {

              if (bi->iscovc > -1)
                bound_stat[n_f_id + nfabor * bi->iscovc]
                  +=   cs_math_pi * cs_math_pow2(p_diam) * p_stat_w
                     * 0.25 / mq->b_face_surf[n_f_id];

              if (bi->ihdepm > -1)
                bound_stat[n_f_id + nfabor * bi->ihdepm]
                  +=   cs_math_pi * p_height * cs_math_pow2(p_diam) * p_stat_w
                     * 0.25 / mq->b_face_surf[n_f_id];

              if (bi->ihdepv > -1)
                bound_stat[n_f_id + nfabor * bi->ihdepv]
                  +=   cs_math_pow2(cs_math_pi * p_height
                     * cs_math_pow2(p_diam) * p_stat_w
                     * 0.25 / mq->b_face_surf[n_f_id]);

              if (bi->inclg > -1)
                bound_stat[n_f_id + nfabor * bi->inclg]
                  += p_stat_w;

              p_set.unset_flag(p_id, CS_LAGR_PART_DEPOSITION_FLAGS);
              p_set.set_flag(p_id, CS_LAGR_PART_DEPOSITED);

              iresusp = 1;

            }

            for (cs_lnum_t id = 1; id < 3; id++) {
              depl[id]     = 0.0;
              vpart[id]    = 0.0;
            }

          } /* if (scalax..)   */

        }

      } /* End of monolayer resuspension*/

      else if (   cs_glob_lagr_model->clogging == 1
               &&    bound_stat[n_f_id + nfabor * bi->ihdepm]
                  >= diam_mean
               && iresusp == 0) {

        /* Multilayer resuspension model */

        cs_real_t mean_depo_height
          = bound_stat[n_f_id + nfabor * bi->ihdepm];
        /* Calculation of the hydrodynamic forces and torques
         * applied on the deposited cluster :
         * Principle: drag>0 for protruding clusters, 0 otherwise */

        if (   p_height > mean_depo_height
            && p_set.flag(p_id, CS_LAGR_PART_DEPOSITED)) {

          /* Calculation of drag force and torque*/
          drag_force[0] =   3.0 * cs_math_pi * (p_height - mean_depo_height)
            * (vvue[0] - vpart[0]) * visccf * romf * 3.39;
          drag_torque[0] = 0.0;

          for (cs_lnum_t id = 1; id < 3; id++) {

            drag_force[id]  =   3.0 * cs_math_pi * (p_height - mean_depo_height)
              * (vvue[id] - vpart[id]) * visccf * romf * f_corr;
            drag_torque[id] = g_corr * drag_force[id] * p_diam * 0.5;

          }

          /* Calculation of lift force and torque */
          lift_force[0] = - 20.0 * cs_math_pow2(visccf) * romf *
            pow(ustar * (p_height - mean_depo_height) * 0.5 / visccf, 2.31);

          for (cs_lnum_t id = 1; id < 3; id++) {

            lift_torque[id] = -lift_force[0] * p_diam * 0.5
              * vvue[id] / sqrt(cs_math_pow2(vvue[1]) + cs_math_pow2(vvue[2]) );

          }

          /* Volume force (apparent weight and dynamic pressure gradient)
             for protruding part of the cluster */
          const cs_real_t h_ratio = (p_height - mean_depo_height) / p_height;
          for (cs_lnum_t id = 0; id < 3; id++) {
            pg_force[id] = p_mass * force_p_r[id] * h_ratio;
          }

          /* Lever arm R for all components (as for the adhesion torque of
             a cluster); wall-parallel components keep their sign */
          _wall_centre_force_torque(pg_force, p_diam * 0.5, p_diam * 0.5,
                                    vvue, pg_torque);

        }
        else if (   p_height <= mean_depo_height
            && p_set.flag(p_id, CS_LAGR_PART_DEPOSITED)) {

          /* Calculation of drag force and torque*/
          for (cs_lnum_t id = 0; id < 3; id++) {
            drag_force[id]  = 0.0;
            drag_torque[id] = 0.0;
          }

          /* Calculation of lift force and torque */
          lift_force[0] = 0.0;

          for (cs_lnum_t id = 1; id < 3; id++) {
            lift_torque[id] = 0.0;
          }

          for (cs_lnum_t id = 0; id < 3; id++) {
            pg_force[id] = p_mass * force_p_r[id];
          }

          /* Lever arm R for all components (as for the adhesion torque of
             a cluster); wall-parallel components keep their sign */
          _wall_centre_force_torque(pg_force, p_diam * 0.5, p_diam * 0.5,
                                    vvue, pg_torque);

        }
        else if (p_set.flag(p_id, CS_LAGR_PART_ROLLING)) {

          /* Calculation of drag force and torque*/
          drag_force[0] =  3.0 * cs_math_pi * p_diam
            * (vvue[0] - vpart[0]) * visccf * romf * 3.39;
          drag_torque[0] = 0.0;

          for (cs_lnum_t id = 1; id < 3; id++) {

            drag_force[id]   =  3.0 * cs_math_pi * p_diam
              * (vvue[id] - vpart[id]) * visccf * romf * f_corr;
            drag_torque[id] = g_corr * drag_force[id] * p_diam * 0.5;

          }

          /* Calculation of lift force and torque */
          lift_force[0] = - 20.0 * cs_math_pow2(visccf) * romf *
            pow(ustar * p_diam * 0.5 / visccf, 2.31);

          for (cs_lnum_t id = 1; id < 3; id++) {

            lift_torque[id] = -lift_force[0] * p_diam * 0.5
              * vvue[id] / sqrt(cs_math_pow2(vvue[1]) + cs_math_pow2(vvue[2]) );

          }

          for (cs_lnum_t id = 0; id < 3; id++) {
            pg_force[id] = p_mass * force_p_r[id];
          }

          /* Lever arm R for all components (as for the adhesion torque of
             a cluster); wall-parallel components keep their sign */
          _wall_centre_force_torque(pg_force, p_diam * 0.5, p_diam * 0.5,
                                    vvue, pg_torque);
        }

        /* Adhesion force and torque for multilayered structures:
         * equal to adhesion force between single particles
         * times the number of particle-particle contacts  */

        cs_real_t adhes_energ, adhes_force;
        cs_lagr_adh_pp(p_diam, tempf, &adhes_energ, &adhes_force);
        /* Average number of contact in a cluster */
        cs_real_t ncont_pp = cs_math_pow2(p_diam/diam_mean);

        /* Case with consolidation */
        if (   cs_glob_lagr_consolidation_model->iconsol > 0
            && p_set.flag(p_id, CS_LAGR_PART_DEPOSITED)) {

          cs_real_t consol_height = 0.0;
          if (p_set.p_am->count[0][CS_LAGR_CONSOL_HEIGHT] > 0)
            consol_height = p_set.attr_real(p_id, CS_LAGR_CONSOL_HEIGHT);

          if (consol_height > 0.01 * diam_mean) {
            adhes_force = cs_glob_lagr_consolidation_model->force_consol +
              (adhes_force - cs_glob_lagr_consolidation_model->force_consol)
              * 0.5 * (1.0 + tanh((mean_depo_height - consol_height)
                                  /(0.1 * consol_height)));
          }
          else {
            adhes_force *= ncont_pp;
          }
          p_set.attr_lnum(p_id, CS_LAGR_N_SMALL_ASPERITIES) = ncont_pp;
          p_set.attr_real(p_id, CS_LAGR_ADHESION_FORCE) = adhes_force;
          cs_real_t adhes_tor = adhes_force * p_diam * 0.5;
          p_set.attr_real(p_id, CS_LAGR_ADHESION_TORQUE) = adhes_tor;
        }
        else {
          /* Case without consolidation */

          int ncont = 1;

          if (ncont_pp > 600.0) {

            cs_real_t rtmp;

            cs_random_normal(1, &rtmp);

            ncont = (int)ncont_pp + sqrt(ncont_pp) * rtmp;

          }
          else {

            cs_random_poisson(1, ncont_pp, &ncont);

          }
          ncont = cs::max(1, ncont);
          p_set.attr_lnum(p_id, CS_LAGR_N_SMALL_ASPERITIES) = ncont;

          adhes_energ *= ncont;
          adhes_force *= ncont;
          p_set.attr_real(p_id, CS_LAGR_ADHESION_FORCE) = adhes_force;

          cs_real_t adhes_tor = adhes_force * p_diam * 0.5;
          p_set.attr_real(p_id, CS_LAGR_ADHESION_TORQUE) = adhes_tor;

        }

        for (cs_lnum_t id = 1; id < 3; id++) {
          adhes_torque[id] =
            - p_set.attr_real(p_id, CS_LAGR_ADHESION_TORQUE)
            * vvue[id] / sqrt(cs_math_pow2(vvue[1]) + cs_math_pow2(vvue[2]) );
        }


        /* Is there direct wall-normal lift-off of the cluster ?  */
        if (   (adhes_force + pg_force[0] + lift_force[0] + drag_force[0]) < 0
            && iresusp == 0) {

          /* Update of the number and weight of resuspended particles     */
          p_set.n_part_resusp += 1;
          p_set.weight_resusp += p_stat_w;

          if (events != nullptr) {
            const cs_real_t *part_vel
              = p_set.attr_real_const_ptr(p_id, CS_LAGR_VELOCITY);
            _add_resuspension_event(events,
                                    p_set,
                                    p_id,
                                    face_id,
                                    part_vel);
          }

          /* Update of surface covered and deposit height
           * (for non-rolling particles) */
          if (p_set.flag(p_id, CS_LAGR_PART_DEPOSITED)) {

            bound_stat[n_f_id + nfabor * bi->iscovc] -=
              cs_math_pi * cs_math_pow2(p_diam) * p_stat_w
              * 0.25 / mq->b_face_surf[n_f_id];

            bound_stat[n_f_id + nfabor * bi->ihdepm] -=
              cs_math_pi * p_height * cs_math_pow2(p_diam) * p_stat_w
              * 0.25 / mq->b_face_surf[n_f_id];

            bound_stat[n_f_id + nfabor * bi->ihdepv] -=
              cs_math_pow2(cs_math_pi * p_height * cs_math_pow2(p_diam) * p_stat_w
                   * 0.25 / mq->b_face_surf[n_f_id]);

            bound_stat[n_f_id + nfabor * bi->inclg] -=
              p_stat_w;

          }

          /* The particle is resuspended    */
          vpart[0] = cs::min(-1.0 / p_mass * dt_part
                            * cs::abs(-lift_force[0] - drag_force[0]
                                      - adhes_force - pg_force[0]),
                            0.001);
          if (p_set.flag(p_id, CS_LAGR_PART_DEPOSITED)) {
            vpart[1] = 0.0;
            vpart[2] = 0.0;
          }

          p_set.unset_flag(p_id, CS_LAGR_PART_DEPOSITION_FLAGS);
          p_set.attr_real(p_id, CS_LAGR_ADHESION_FORCE) = 0.0;
          p_set.attr_real(p_id, CS_LAGR_ADHESION_TORQUE) = 0.0;

          if (cs::abs(p_height-p_diam)/p_diam > 1.0e-6) {
            cs_real_t d_resusp = cbrt(0.75 * cs_math_pow2(p_diam) * p_height);
            p_set.attr_real(p_id, CS_LAGR_DIAMETER) = d_resusp;
            if (p_set.p_am->count[0][CS_LAGR_HEIGHT] > 0)
              p_set.attr_real(p_id, CS_LAGR_HEIGHT) = d_resusp;
          }

          if (p_set.p_am->count[0][CS_LAGR_N_LARGE_ASPERITIES] > 0)
            p_set.attr_lnum(p_id, CS_LAGR_N_LARGE_ASPERITIES) = 0;

          if (p_set.p_am->count[0][CS_LAGR_N_SMALL_ASPERITIES] > 0)
            p_set.attr_lnum(p_id, CS_LAGR_N_SMALL_ASPERITIES) = 0;

          if (p_set.p_am->count[0][CS_LAGR_DISPLACEMENT_NORM] > 0)
            p_set.attr_real(p_id, CS_LAGR_DISPLACEMENT_NORM) = 0.0;

          iresusp = 1;
        }

        /* No direct normal lift-off */
        else if (iresusp == 0) {

          /* Calculation of the norm of the hydrodynamic
           * torque and drag (tangential) */

          cs_real_t drag_tor_norm  = sqrt(  cs_math_pow2(drag_torque[1])
                                          + cs_math_pow2(drag_torque[2]));
          cs_real_t lift_tor_norm  = sqrt(  cs_math_pow2(lift_torque[1])
                                          + cs_math_pow2(lift_torque[2]));
          cs_real_t pg_tor_norm    = sqrt(  cs_math_pow2(pg_torque[1])
                                          + cs_math_pow2(pg_torque[2]));

          /* Differentiation between two cases:
           *  a) Already rolling clusters
           *  b) Deposited clusters being broken */

          if (p_set.flag(p_id, CS_LAGR_PART_ROLLING)) {

            cs_real_t iner_tor = (7.0 / 5.0) * p_mass
                               * cs_math_pow2((p_diam * 0.5));
            cs_real_t cst_1, cst_4;
            cst_4 =   6 * cs_math_pi * visccf
              * romf * f_corr * g_corr
              * cs_math_pow2(p_diam * 0.5);
            cst_1 = cst_4 * (p_diam * 0.5) / iner_tor;

            for (cs_lnum_t id = 1; id < 3; id++) {

              vpart0[id] = vpart[id];
              vpart[id]  =  vpart0[id] * exp(-cst_1 * dt_part)
                + (   vvue[id] + (adhes_torque[id] + lift_torque[id]
                    + pg_torque[id]) / cst_4)
                * (1.0 - exp(-cst_1 * dt_part) );

            }

            cs_real_t scalax  = vpart[1] * vvue[1] + vpart[2] * vvue[2];

            if (scalax > 0.0) {

              /* The cluster continues to roll (depo_flag = 2)  */

              vpart[0] = 0.0;

              for (cs_lnum_t id = 1; id < 3; id++) {

                if (cs::abs (vpart[id]) > cs::abs (vvue[id]))
                  /* The velocity of the rolling particle cannot   */
                  /* exceed the surrounding fluid velocity    */
                  vpart[id] = vvue[id];

                cs_real_t kkk =   vvue[id]
                                + (  adhes_torque[id] + pg_torque[id]
                                     + lift_torque[id]) / cst_4;
                cs_real_t kk  = vpart0[id] - kkk;

                depl[id] = kkk * dt_part + kk / cst_1
                                              * (1. - exp(-cst_1 * dt_part));

              }

              iresusp = 1;

            }
            /* if (scalax..) */
            else {

              /* The cluster stops moving
               * the flag is set to 1 and velocity and displacement are null */

              /* Simplified treatment:
               * no update of iscovc, ihdepm for particles that stop */
              iresusp = 1;

              for (cs_lnum_t id = 1; id < 3; id++) {

                depl[id]     = 0.0;
                vpart[id]    = 0.0;

              }

            } /* if (scalax..)   */

          }

          else if (   p_set.flag(p_id, CS_LAGR_PART_DEPOSITED)
                   && iresusp == 0 ) {
            /* Cluster being broken:
             * we first check if there is resuspension */
            cs_real_t cond_resusp[2];
            for (cs_lnum_t id = 0; id < 2; id++) {
              cond_resusp[id] = (  adhes_torque[id+1] + pg_torque[id+1]
                                 + lift_torque[id+1] + drag_torque[id+1])
                                * vvue[id+1];
            }

            if (cond_resusp[0] > 0.0 || cond_resusp[1] > 0.0) {
              iresusp = 1;
              cs_real_t clust_consol_height;
              cs_real_t height_reent;
              cs_real_t random;

              cs_real_t consol_h = 0.0;
              if (p_set.p_am->count[0][CS_LAGR_CONSOL_HEIGHT] > 0)
                consol_h = p_set.attr_real(p_id, CS_LAGR_CONSOL_HEIGHT);

              /* Sample of a possible break line */
              if (consol_h < diam_mean) {
                cs_random_uniform(1, &random);
                clust_consol_height = 0.0;
              }
              else {
                cs_real_t param
                  = 1.0 - ((drag_tor_norm + lift_tor_norm - pg_tor_norm)
                           / p_diam - 2.0 * adhes_force)
                  / (cs_glob_lagr_consolidation_model->force_consol
                     - adhes_force);
                if (param >= 1.)
                  clust_consol_height = p_height; // Very high consolidation
                else if (param <= -1.)
                  clust_consol_height = 0.; // Very high hydrodynamic forces
                else
                  clust_consol_height =
                    consol_h
                    * (1 + cs_glob_lagr_consolidation_model->slope_consol
                       * 0.5 * log((1.0+param)/(1.0-param) ) );
              }
              cs_random_uniform(1, &random);
              height_reent = random * (p_height - clust_consol_height);
              height_reent = cs::min(height_reent, p_height);
              height_reent = cs::max(height_reent, 0.0);

              /* Treatment of the new rolling particle */
              cs_lnum_t itreated = 0;
              cs_lnum_t nb_part_reent = height_reent / p_height *
              p_set.attr_real(p_id, CS_LAGR_CLUSTER_NB_PART);

              if (nb_part_reent < 1.0 && itreated == 0) {
                /* No resuspension (cluster too small)*/
                itreated = 1;

                for (cs_lnum_t id = 0; id < 3; id++) {
                  vpart[id] = 0.0;
                  depl[id]  = 0.0;
                }
              }
              else if ((p_set.attr_real(p_id, CS_LAGR_CLUSTER_NB_PART)
                         -nb_part_reent) < 1.0 && itreated == 0) {
                /* The whole cluster starts rolling*/
                p_set.unset_flag(p_id, CS_LAGR_PART_DEPOSITION_FLAGS);
                p_set.set_flag(p_id, CS_LAGR_PART_ROLLING);

                /* Update of surface covered and deposit height */
                bound_stat[n_f_id + nfabor * bi->iscovc] -=
                  cs_math_pi * cs_math_pow2(p_diam) * p_stat_w
                  * 0.25 / mq->b_face_surf[n_f_id];

                bound_stat[n_f_id + nfabor * bi->ihdepm] -=
                  cs_math_pi * p_height * cs_math_pow2(p_diam) * p_stat_w
                  * 0.25 / mq->b_face_surf[n_f_id];

                bound_stat[n_f_id + nfabor * bi->ihdepv] -=
                  cs_math_pow2(cs_math_pi * p_height * cs_math_pow2(p_diam) * p_stat_w
                       * 0.25 / mq->b_face_surf[n_f_id]);

                bound_stat[n_f_id + nfabor * bi->inclg] -=
                  p_stat_w;

                itreated = 1;
                cs_real_t d_resusp
                  = cbrt(0.75 * cs_math_pow2(p_diam) * p_height);
                p_set.attr_real(p_id, CS_LAGR_DIAMETER) = d_resusp;
                if (p_set.p_am->count[0][CS_LAGR_HEIGHT] > 0)
                  p_set.attr_real(p_id, CS_LAGR_HEIGHT) = d_resusp;

                /* Treatment of cluster motion */
                cs_real_t iner_tor = (7.0 / 5.0) * p_mass * cs_math_pow2((p_diam * 0.5));
                cs_real_t cst_1, cst_4;
                cst_4 =   6 * cs_math_pi * visccf
                  * romf * f_corr * g_corr
                  * cs_math_pow2(p_diam * 0.5);
                cst_1 = cst_4 * (p_diam * 0.5) / iner_tor;

                for (cs_lnum_t id = 1; id < 3; id++) {
                  vpart0[id] = vpart[id];
                  vpart[id]  =  vpart0[id] * exp(-cst_1 * dt_part)
                    + (vvue[id] + (  adhes_torque[id] + pg_torque[id]
                                   + lift_torque[id]) / cst_4)
                    * (1.0 - exp(-cst_1 * dt_part) );
                }

                vpart[0] = 0.0;
                for (cs_lnum_t id = 1; id < 3; id++) {
                  if (cs::abs (vpart[id]) > cs::abs (vvue[id]))
                    /* The velocity of the rolling particle cannot   */
                    /* exceed the surrounding fluid velocity    */
                    vpart[id] = vvue[id];
                  cs_real_t kkk = vvue[id] + adhes_torque[id] / cst_4;
                  cs_real_t kk  = vpart0[id] - kkk;
                  depl[id] = kkk * dt_part + kk / cst_1
                                                * (1. - exp(-cst_1 * dt_part));
                }

              }
              else if (itreated == 0) {
                /* Duplication of the particle */
                cs_lnum_t new_p_id = p_set.n_particles + *n_new_particles;
                *n_new_particles = *n_new_particles + 1;
                p_set.resize(p_set.n_particles + *n_new_particles);
                cs_lagr_part_copy(new_p_id, p_id);

                /* We split both particles:
                * Part p_id stays while the new one starts rolling */
                cs_real_t nb_resusp =  height_reent / p_height
                  * p_set.attr_real(p_id, CS_LAGR_CLUSTER_NB_PART);
                p_set.attr_real(new_p_id, CS_LAGR_CLUSTER_NB_PART) = nb_resusp;
                cs_real_t m_resusp = p_set.attr_real(p_id, CS_LAGR_MASS)
                  * p_set.attr_real(new_p_id, CS_LAGR_CLUSTER_NB_PART)
                  / p_set.attr_real(p_id, CS_LAGR_CLUSTER_NB_PART);
                p_set.attr_real(new_p_id, CS_LAGR_MASS) = m_resusp;
                cs_real_t d_resusp
                  = cbrt(0.75 * cs_math_pow2(p_diam) * height_reent);
                p_set.attr_real(new_p_id, CS_LAGR_DIAMETER) = d_resusp;
                if (p_set.p_am->count[0][CS_LAGR_HEIGHT] > 0)
                  p_set.attr_real(new_p_id, CS_LAGR_HEIGHT) = d_resusp;

                p_set.unset_flag(p_id, CS_LAGR_PART_DEPOSITION_FLAGS);
                p_set.set_flag(p_id, CS_LAGR_PART_DEPOSITED);
                vpart[0] = 0.0;
                for (cs_lnum_t id = 1; id < 3; id++) {
                  vpart[id] = 0.0;
                  depl[id]  = 0.0;
                }

                /* Update of deposit height */
                if (p_set.p_am->count[0][CS_LAGR_HEIGHT] > 0) {
                  cs_real_t d_stay = p_height - height_reent;
                  p_set.attr_real(p_id, CS_LAGR_HEIGHT) = d_stay;
                }

                bound_stat[n_f_id + nfabor * bi->ihdepm]
                  -= cs_math_pi * height_reent * cs_math_pow2(p_diam) * p_stat_w
                     * 0.25 / mq->b_face_surf[n_f_id];

                bound_stat[n_f_id + nfabor * bi->ihdepv]
                  -= cs_math_pow2(cs_math_pi * height_reent * cs_math_pow2(p_diam) * p_stat_w
                    * 0.25 / mq->b_face_surf[n_f_id]);

                cs_real_t nb_stay
                  =   p_set.attr_real(p_id, CS_LAGR_CLUSTER_NB_PART)
                    - p_set.attr_real(new_p_id, CS_LAGR_CLUSTER_NB_PART);
                p_set.attr_real(p_id, CS_LAGR_CLUSTER_NB_PART) = nb_stay;

                cs_real_t mp_stay
                  = p_mass - p_set.attr_real(new_p_id, CS_LAGR_MASS);
                p_set.attr_real(p_id, CS_LAGR_MASS) = mp_stay;

                /* The new particle starts rolling */
                p_set.unset_flag(new_p_id, CS_LAGR_PART_DEPOSITION_FLAGS);
                p_set.set_flag(new_p_id, CS_LAGR_PART_ROLLING);
                p_set.attr_real(new_p_id, CS_LAGR_ADHESION_FORCE) = adhes_force;
                p_set.attr_lnum(new_p_id, CS_LAGR_N_SMALL_ASPERITIES)
                  = cs::max(1,ncont_pp);
                p_set.attr_real(new_p_id, CS_LAGR_ADHESION_TORQUE)
                  = adhes_force * d_resusp * 0.5;
                p_set.attr_real(new_p_id, CS_LAGR_DEPO_TIME) = 0.0;
                if (p_set.p_am->count[0][CS_LAGR_CONSOL_HEIGHT] > 0)
                  p_set.attr_real(new_p_id, CS_LAGR_CONSOL_HEIGHT) = 0.0;

                itreated = 1;
              }

            } /* End of condition for resuspension */

            else {
              /* No rolling occurs */
              iresusp = 1;
              for (cs_lnum_t id = 1; id < 3; id++) {
                vpart[id] = 0.0;
                depl[id]  = 0.0;
              }
            }

          }

        }

      } /* End of multilayer resuspension */

    }

  }
  /* if ireent.eq.0 --> Motionless deposited particle */
  else {

    if (p_set.flag(p_id, CS_LAGR_PART_DEPOSITION_FLAGS)) {
      for (cs_lnum_t id = 1; id < 3; id++) {
        vpart[id] = 0.0;
        vvue[id]  = 0.0;
        depl[id]  = 0.0;
      }
    }

  }

  /* Reference frame change:
   * -----------------------
   * local reference frame for the boundary face --> global reference frame
   * NB: Inverse transformation: transpose of rot_m
   * ============================================== */

  /* 3.1 - Displacement   */

  cs_real_t depg[3];

  cs_math_33t_3_product(rot_m, depl, depg);

  /* Update displacement norm needed for resuspension */
  if (p_set.p_am->count[0][CS_LAGR_DISPLACEMENT_NORM] > 0)
    p_set.attr_real(p_id, CS_LAGR_DISPLACEMENT_NORM) += cs_math_3_norm(depl);

  /* 3.2 - Particle velocity   */

  cs_real_t *part_vel =
    p_set.attr_real_ptr(p_id, CS_LAGR_VELOCITY);

  cs_math_33t_3_product(rot_m, vpart, part_vel);

  /* 3.3 - flow-seen velocity  */

  cs_real_t *part_vel_seen =
    p_set.attr_real_ptr(p_id, CS_LAGR_VELOCITY_SEEN);

  cs_math_33t_3_product(rot_m, vvue, part_vel_seen);

  /* Computation of the new particle position
   * ======================================== */

  cs_real_t *part_coords =
    p_set.attr_real_ptr(p_id, CS_LAGR_COORDS);
  for (cs_lnum_t id = 0; id < 3; id++)
    part_coords[id] += depg[id];
}

/*----------------------------------------------------------------------------*/
/*! \brief Deposition submodel
 *
 *  Main subroutine of the submodel
 *   1/ Calculation of the normalized wall-normal distance of
 *           the boundary-cell particles
 *   2/ Sorting of the particles with respect to their normalized
 *           wall-normal distance
 *         * If y^+ > depint : the standard Langevin model is applied
 *         * If y^+ < depint : the deposition submodel is applied
 *
 * \param[in]  p_set     reference to particle set
 * \param[in]  p_id      particle index in set
 * \param[in]  dt_part   remaining time step associated to the particle
 * \param[in]  nor       current step id (for 2nd order scheme)
 * \param[in]  taup      dynamic characteristic time
 * \param[in]  tlag      lagrangian fluid characteristic time
 * \param[in]  piil      term in integration of up sdes
 * \param[in]  bx        turbulence characteristics
 * \param[in]  vagaus    gaussian random variables
 * \param[in]  romp      particles associated density
 * \param[in]  force_p   forces per mass unit on particles (m/s^2)
 * \param[in]  vislen    nu/u* = y/y+
 * \param[out] n_new_particles
 *
 */
/*----------------------------------------------------------------------------*/

static void
_sde_vels_pos_time_integ_depot(cs_lagr_particle_set_t         &p_set,
                               cs_lnum_t                       p_id,
                               cs_real_t                       dt_part,
                               int                             nor,
                               const cs_array<cs_real_t>&      taup,
                               const cs_array_2d<cs_real_t>&   tlag,
                               const cs_array_2d<cs_real_t>&   piil,
                               const cs_array_3d<cs_real_t>&   bx,
                               const cs_array_2d<cs_real_t>&   vagaus,
                               const cs_real_6_t               brgaus,
                               const cs_real_3_t               force_p,
                               const cs_real_3_t               beta,
                               const cs_real_t                 romp,
                               const cs_real_t                 vislen[],
                               cs_lnum_t                      *n_new_particles)
{
  cs_lagr_extra_module_t *extra = cs_get_lagr_extra_module();
  int phase_id = 0;

  const cs_temperature_scale_t t_scl = cs_glob_thermal_model->temperature_scale;
  cs_real_t tkelvi = cs_physical_constants_celsius_to_kelvin;

  /* Interface location between near-wall region */
  /* and core of the flow (normalized units) */
  cs_real_t depint = 100.0;

  /* Tracking events if requested */
  cs_lagr_event_set_t *events = nullptr;
  if (cs_lagr_stat_is_active(CS_LAGR_STAT_GROUP_TRACKING_EVENT))
    events = cs_lagr_event_set_boundary_interaction();

  int imposed_motion = p_set.flag(p_id, CS_LAGR_PART_IMPOSED_MOTION);

  if (! imposed_motion) {

    /* If y^+ is greater than the interface location,
       the standard model is applied directly
       ============================================== */
    cs_lnum_t face_id = p_set.attr_lnum(p_id, CS_LAGR_NEIGHBOR_FACE_ID);
    cs_real_t yplus = p_set.attr_real(p_id, CS_LAGR_YPLUS);

    int deposition_flags
      = p_set.flag(p_id, CS_LAGR_PART_DEPOSITION_FLAGS);

    if (face_id < 0 || (yplus > depint && deposition_flags == 0)) {

      p_set.attr_lnum(p_id, CS_LAGR_MARKO_VALUE) = CS_LAGR_COHERENCE_STRUCT_BULK;

      cs_sde_vels_pos_1_st_order_time_integ(p_set,
                                            p_id,
                                            dt_part,
                                            nor,
                                            taup,
                                            tlag,
                                            piil,
                                            bx,
                                            vagaus,
                                            brgaus,
                                            force_p,
                                            beta);
      return;
    }

    /* Otherwise, the deposition submodel is applied
     * ============================================= */
    else if (! (deposition_flags & CS_LAGR_PART_TO_DELETE)) {

      /* use previous step for t_order == 1 or prediction step
       * and current one for correction step; use current cell for cell-wise */
      cs_lnum_t cell_id = (cs_glob_lagr_time_scheme->cell_wise_integ == 1)
                          ? p_set.attr_lnum(p_id, CS_LAGR_CELL_ID)
                          : p_set.attr_n_lnum(p_id, 2-nor, CS_LAGR_CELL_ID);

      /* Fluid temperature computation depending on the type of flow */
      cs_real_t tempf;
      if (extra->temperature != nullptr && t_scl == CS_TEMPERATURE_SCALE_CELSIUS)
        tempf = extra->temperature->val[cell_id] + tkelvi;
      else if (extra->temperature != nullptr && t_scl == CS_TEMPERATURE_SCALE_KELVIN)
        tempf = extra->temperature->val[cell_id];
      else {
        tempf = cs_glob_fluid_properties->t0;
        if (t_scl == CS_TEMPERATURE_SCALE_CELSIUS)
          tempf += tkelvi;
      }

      cs_lnum_t *marko_value = p_set.attr_lnum_ptr(p_id, CS_LAGR_MARKO_VALUE);

      if (yplus < p_set.attr_real(p_id, CS_LAGR_INTERF)) {

        if (*marko_value < 0)
          *marko_value = CS_LAGR_COHERENCE_STRUCT_DEGEN_INNER_ZONE_DIFF;
        else
          *marko_value = CS_LAGR_COHERENCE_STRUCT_INNER_ZONE_DIFF;

      }
      else {

        if (*marko_value < 0)
          *marko_value = CS_LAGR_COHERENCE_STRUCT_DEGEN_SWEEP;

        else if (*marko_value == CS_LAGR_COHERENCE_STRUCT_INNER_ZONE_DIFF)
          *marko_value = CS_LAGR_COHERENCE_STRUCT_DEGEN_EJECTION;

      }

      _sde_vels_pos_near_wall_submodel(p_set,
                                       p_id,
                                       dt_part,
                                       nor,
                                       taup[phase_id],
                                       piil.sub_array(phase_id),
                                       vagaus.data<cs_real_3_t>(),
                                       romp,
                                       force_p,
                                       tempf,
                                       vislen,
                                       events,
                                       &depint,
                                       n_new_particles);

    }

  }

  /* Specific treatment for particles with imposed motion */

  else if (imposed_motion) {

    cs_real_t disp[3] = {0., 0., 0.};

    cs_real_t *old_part_coords =
      p_set.attr_n_real_ptr(p_id, 1, CS_LAGR_COORDS);
    cs_real_t *part_coords =
      p_set.attr_real_ptr(p_id, CS_LAGR_COORDS);

    cs_real_t *part_vel_seen =
      p_set.attr_real_ptr(p_id, CS_LAGR_VELOCITY_SEEN);

    cs_real_t *part_vel =
      p_set.attr_real_ptr(p_id, CS_LAGR_VELOCITY);

    cs_user_lagr_imposed_motion(p_set,
                                p_id,
                                old_part_coords,
                                dt_part,
                                disp);

    for (cs_lnum_t id = 0; id < 3; id++) {

      part_coords[id] = old_part_coords[id] + disp[id];

      part_vel_seen[id] =  0.0;

      part_vel[id] = disp[id] / dt_part;

    }
  }

}


/*----------------------------------------------------------------------------*/
/*!
 * \brief Integration of particle equations of motion:
 *
 * - Standard Model : First or second order
 * - Deposition submodel (Guingo & Minier, 2007) if needed
 *
 * \param[in]  p_set            reference to particle set
 * \param[in]  p_id             particle index in set
 * \param[in]  dt_part          remaining time step associated to the particle
 * \param[in]  nor              current step id (for 2nd order scheme)
 * \param[in]  taup             dynamic characteristic time
 * \param[in]  tlag             fluid characteristic time
 * \param[in]  piil             term in integration of U-P SDEs
 * \param[in]  bx               turbulence characteristics
 * \param[out] tsfext           info for return coupling source terms
 * \param[out] force_p          forces per mass unit on particles (m/s^2)
 * \param[in]  vislen           nu/u* = y/y+
 * \param[in]  beta             proportional to the gradient of T_lag
 * \param[out] vagaus           gaussian random variables
 * \param[out] brgaus           gaussian random variables
 * \param[in]  n_new_particles  number of new particles
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_sde(cs_lagr_particle_set_t          &p_set,
            cs_lnum_t                        p_id,
            cs_real_t                        dt_part,
            int                              nor,
            const cs_array<cs_real_t>&       taup,
            const cs_array_2d<cs_real_t>&    tlag,
            const cs_array_2d<cs_real_t>&    piil,
            const cs_array_3d<cs_real_t>&    bx,
            cs_real_t                       *tsfext,
            const cs_real_3_t                force_p,
            const cs_real_t                  vislen[],
            const cs_real_3_t                beta,
            cs_array_2d<cs_real_t>&          vagaus,
            cs_real_6_t                      brgaus,
            cs_lnum_t                       *n_new_particles)
{
  cs_real_t romp;

  /* Computation of particle density */
  cs_real_t aa = 6.0 / cs_math_pi;
  cs_real_t d3 = cs_math_pow3(p_set.attr_real(p_id, CS_LAGR_DIAMETER));
  romp = aa * p_set.attr_real(p_id, CS_LAGR_MASS) / d3;

  /* First order
     ----------- */

  if (cs_glob_lagr_time_scheme->t_order == 1) {

    /* If no deposition sub-model is activated, call of subroutine lages1
       for every particle */

    /* Multiphase variant */
    if (cs_glob_lagr_model->cs_used == 0)
      _sde_vels_pos_1_st_order_time_integ_mp(p_set,
                                             p_id,
                                             dt_part,
                                             nor,
                                             taup,
                                             tlag,
                                             piil,
                                             bx,
                                             vagaus,
                                             brgaus,
                                             force_p,
                                             beta);

    else if (cs_glob_lagr_model->deposition <= 0)
      cs_sde_vels_pos_1_st_order_time_integ(p_set,
                                            p_id,
                                            dt_part,
                                            nor,
                                            taup,
                                            tlag,
                                            piil,
                                            bx,
                                            vagaus,
                                            brgaus,
                                            force_p,
                                            beta);

    /* Management of the deposition submodel */

    /* TODO extend to multiphase flow */
    else
      _sde_vels_pos_time_integ_depot(p_set,
                                     p_id,
                                     dt_part,
                                     nor,
                                     taup,
                                     tlag,
                                     piil,
                                     bx,
                                     vagaus,
                                     brgaus,
                                     force_p,
                                     beta,
                                     romp,
                                     vislen,
                                     n_new_particles);

  }

  /* Second order
     ------------ */

  else {
    /* TODO extend to multiphase flow */
    _sde_vels_pos_2_nd_order_time_integ(p_set,
                                        p_id,
                                        dt_part,
                                        nor,
                                        taup,
                                        tlag,
                                        piil,
                                        bx,
                                        tsfext,
                                        vagaus,
                                        brgaus,
                                        force_p,
                                        beta);
  }
}


/*----------------------------------------------------------------------------*/
/*!
 * \brief Integration of a stochastic differential equation (SDE) for
 *        a user particle variable (attribute).
 *
 * \f[
 *  \frac{dV}{dt} = \frac{V - PIP}{TCARAC}
 * \f]
 *
 * When there is interaction with a boundary face, the integration
 * degenerates to order 1 (even if the 2nd order scheme is active).
 *
 * \param[in]  attr    attribute/variable
 * \param[in]  p_id    particle id
 * \param[in]  nor     current step id (for 2nd order scheme)
 * \param[in]  dt_part remaining time step associated to the particle
 * \param[in]  tcarac  variable characteristic time
 * \param[in]  pip     right-hand side associated with SDE
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_sde_attr(cs_lagr_attribute_t   attr,
                 const cs_lnum_t       p_id,
                 int                   nor,
                 const cs_real_t       dt_part,
                 cs_real_t             tcarac,
                 cs_real_t             pip)
{
  /* Particles management */
  cs_lagr_particle_set_t& p_set = cs_lagr_get_particle_set_ref();

  int ltsvar = 0;

  if (p_set.p_am->source_term_displ != nullptr) {
    if (p_set.p_am->source_term_displ[attr] >= 0)
      ltsvar = 1;
  }

  assert(nor == 1 || nor == 2);

  if (nor == 1) {

    if (tcarac <= 0.0)
      bft_error
        (__FILE__, __LINE__, 0,
         _("The characteristic time for the stochastic differential equation\n"
           "of variable %d should be > 0.\n\n"
           "Here, for particle %ld, its value is %e11.4."),
         attr, (long)p_id, tcarac);

    cs_real_t aux1 = dt_part / tcarac;
    if (cs_glob_lagr_time_scheme->cell_wise_integ == 1)
      aux1 *= p_set.attr_real(p_id, CS_LAGR_REMAINING_INTEG_TIME);
    cs_real_t aux2 = exp(-aux1);

    cs_real_t ter1 = p_set.attr_n_real(p_id, 1, attr)*aux2;
    cs_real_t ter2 = pip * (1.0 - aux2);

    /* Pour le cas NORDRE= 1 ou s'il y a rebond,     */
    /* le ETTP suivant est le resultat final    */
    p_set.attr_real(p_id, attr) = ter1 + ter2;

    /* Pour le cas NORDRE= 2, on calcule en plus TSVAR pour NOR= 2  */
    if (ltsvar) {
      cs_real_t *part_ptsvar = p_set.source_terms(p_id, attr);
      cs_real_t ter3 = (-aux2 + (1.0 - aux2) / aux1) * pip;
      *part_ptsvar = 0.5 * ter1 + ter3;

    }

  }
  else if (nor == 2) {

    if (p_set.attr_lnum(p_id, CS_LAGR_REBOUND_ID) > 0)
      return;

    if (tcarac <= 0.0)
      bft_error
        (__FILE__, __LINE__, 0,
         _("The characteristic time for the stochastic differential equation\n"
           "of variable %d should be > 0.\n\n"
           "Here, for particle %ld, its value is %e11.4."),
         attr, (long)p_id, tcarac);

    cs_real_t aux1   = dt_part / tcarac;
    if (cs_glob_lagr_time_scheme->cell_wise_integ == 1)
      aux1 *= p_set.attr_real(p_id, CS_LAGR_REMAINING_INTEG_TIME);
    cs_real_t aux2   = exp(-aux1);
    cs_real_t ter1   = 0.5 * p_set.attr_n_real(p_id, 1, attr) * aux2;
    cs_real_t ter2   = pip  * (1.0 - (1.0 - aux2) / aux1);

    /* Pour le cas NORDRE= 2, le ETTP suivant est le resultat final */
    cs_real_t *part_ptsvar = p_set.source_terms(p_id, attr);
    p_set.attr_real(p_id, attr) = *part_ptsvar + ter1 + ter2;

  }
}

/*----------------------------------------------------------------------------*/
