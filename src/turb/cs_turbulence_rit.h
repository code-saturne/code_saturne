#ifndef CS_TURBULENCE_RIT_H
#define CS_TURBULENCE_RIT_H

/*============================================================================
 * Turbulence transport equation.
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
 * Local headers
 *----------------------------------------------------------------------------*/

#include "base/cs_defs.h"
#include "base/cs_math.h"
#include <cmath>

/*=============================================================================
 * Public function prototypes
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add the divergence of turbulent flux to a scalar transport equation.
 *
 * \param[in]   field_id  transported field id
 * \param[in]   xcpp      Cp
 * \param[out]  vistet    diffusivity tensor
 * \param[out]  rhs       right hand side to update
 */
/*----------------------------------------------------------------------------*/

extern "C" void
cs_turbulence_rit_div(const int        field_id,
                      const cs_real_t  xcpp[],
                      cs_real_t        vistet[][6],
                      cs_real_t        rhs[]);

/*---------------------------------------------------------------------------*/
/* Portable safe math helpers in device code                                 */
/*---------------------------------------------------------------------------*/

static inline CS_F_HOST_DEVICE cs_real_t
_safe_exp(cs_real_t x)
{
  if (x > 700.)
    return exp(700.);
  if (x < -700.)
    return 0.;
  return exp(x);
}

static inline CS_F_HOST_DEVICE cs_real_t
_expm1_ratio(cs_real_t x)
{
  if (fabs(x) < 1.e-6)
    return 1. + 0.5*x + (1./6.)*x*x;
  return expm1(x)/x;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief First divided difference of x -> exp(x t) at (x0, x1):
 *        (exp(x0 t) - exp(x1 t)) / (x0 - x1)
 *        = integral_0^t exp(x0 (t - s)) exp(x1 s) ds.
 */
/*----------------------------------------------------------------------------*/

static inline CS_F_HOST_DEVICE cs_real_t
_bfh_src_dd1(cs_real_t  x0,
             cs_real_t  x1,
             cs_real_t  t)
{
  const cs_real_t xm = (x0 > x1) ? x0 : x1;
  const cs_real_t xn = (x0 > x1) ? x1 : x0;

  /* t exp(xm t) (1 - exp(-d)) / d, d = (xm - xn) t >= 0, bounded factor */
  const cs_real_t d = (xm - xn)*t;
  const cs_real_t f = (d < 1.e-6) ? 1. - 0.5*d + d*d/6. : -expm1(-d)/d;

  return t * _safe_exp(xm*t) * f;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Second divided difference of x -> exp(x t) at (x0, x1, x2), i.e.
 *        the convolution over [0, t] of the three exponentials.
 */
/*----------------------------------------------------------------------------*/

static inline CS_F_HOST_DEVICE cs_real_t
_bfh_src_dd2(cs_real_t  x0,
             cs_real_t  x1,
             cs_real_t  x2,
             cs_real_t  t)
{
  /* Sort, so that the difference is taken over the widest interval */
  cs_real_t a = x0, b = x1, c = x2, s;
  if (a > b) { s = a; a = b; b = s; }
  if (b > c) { s = b; b = c; c = s; }
  if (a > b) { s = a; a = b; b = s; }

  if ((c - a)*t < 1.e-4) {
    const cs_real_t m = (a + b + c)/3.;
    return 0.5*t*t*_safe_exp(m*t);
  }

  return (_bfh_src_dd1(b, c, t) - _bfh_src_dd1(a, b, t)) / (c - a);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Exact source step of the second moments, the variance and epsilon
 *        over dt, with frozen rates and frozen buoyancy ratio B_k0/k0.
 *
 * The relaxation, dissipation and buoyancy terms
 *   dR/dt = - omega R + 2/3 sigma k I
 *           + (1 - C_B) B + C_B B_k R / k,     B = - beta (g q^T + q g^T)
 *   dq/dt = - (omega + rate_v)/2 q + C_B/2 B_k/k q - (1 - C_B) beta g V
 *   dV/dt = - rate_v V
 *   deps/dt = - rate_e eps + C_eps3 B_k^+ eps/k
 * (q = u'theta', V = theta'^2) are the moments of the linear model
 *   du' = a u' dt - gamma g theta' dt + isotropic noise,
 *   dtheta' = b theta' dt,
 * a = - omega/2 + C_B B_k/(2 k), b = - rate_v/2, gamma = (1 - C_B) beta,
 * integrated exactly: the homogeneous part of R is the covariance of
 * u'(dt) = A u'_0 + b_v theta'_0, hence positive semi-definite, and the
 * isotropic part 2/3 (k(dt) - k_h) is non-negative when sigma >= 0. The new
 * state is realisable for any time step.
 *
 * Rotta closure: omega = C_R/tau, sigma = (C_R - 1)/tau (tau = k/eps), so
 * that the heat flux relaxes at C_theta1/tau = (C_R + 1/r)/(2 tau) with
 * rate_v = 1/(r tau).
 *
 * \param[in]   omega     damping rate of R
 * \param[in]   sigma     isotropic source rate (2/3 sigma k I), >= 0
 * \param[in]   rate_v    dissipation rate of the variance
 * \param[in]   rate_e    destruction rate of epsilon
 * \param[in]   ceps3     constant C_eps3 (applied to the positive part
 *                        of B_k)
 * \param[in]   c_b       buoyancy redistribution constant C_B
 * \param[in]   beta      thermal expansion coefficient
 * \param[in]   grav      gravity
 * \param[in]   dt        time step
 * \param[in]   r0        Reynolds stresses (11, 22, 33, 12, 23, 13)
 * \param[in]   q0        turbulent heat flux
 * \param[in]   v0        variance
 * \param[in]   eps0      dissipation rate
 * \param[out]  r1        new Reynolds stresses
 * \param[out]  q1        new turbulent heat flux
 * \param[out]  v1        new variance
 * \param[out]  eps1      new dissipation rate
 */
/*----------------------------------------------------------------------------*/

inline CS_F_HOST_DEVICE void
cs_turbulence_rit_source_step(cs_real_t        omega,
                              cs_real_t        sigma,
                              cs_real_t        rate_v,
                              cs_real_t        rate_e,
                              cs_real_t        ceps3,
                              cs_real_t        c_b,
                              cs_real_t        beta,
                              const cs_real_t  grav[3],
                              cs_real_t        dt,
                              const cs_real_t  r0[6],
                              const cs_real_t  q0[3],
                              cs_real_t        v0,
                              cs_real_t        eps0,
                              cs_real_t        r1[6],
                              cs_real_t        q1[3],
                              cs_real_t       *v1,
                              cs_real_t       *eps1)
{
  const cs_real_t k0 = 0.5*(r0[0] + r0[1] + r0[2]);

  if (!(k0 > 0.) || !(eps0 > 0.)) {
    for (int ij = 0; ij < 6; ij++)
      r1[ij] = r0[ij];
    for (int i = 0; i < 3; i++)
      q1[i] = q0[i];
    *v1 = v0;
    *eps1 = eps0;
    return;
  }

  const cs_real_t gq0 = grav[0]*q0[0] + grav[1]*q0[1] + grav[2]*q0[2];
  const cs_real_t gg = grav[0]*grav[0] + grav[1]*grav[1] + grav[2]*grav[2];

  /* Frozen buoyancy ratio B_k / k, bounded by 20 / dt so that the
     exponentials stay finite in near-laminar cells (k -> 0 with a finite
     buoyancy flux) */
  const cs_real_t bk_lim = 20./dt;
  cs_real_t bk_ov_k = - beta*gq0/k0;
  if (bk_ov_k > bk_lim)
    bk_ov_k = bk_lim;
  else if (bk_ov_k < -bk_lim)
    bk_ov_k = -bk_lim;
  const cs_real_t c = c_b*bk_ov_k;

  const cs_real_t gamma = (1. - c_b)*beta;
  const cs_real_t a = - 0.5*omega + 0.5*c;
  const cs_real_t b = - 0.5*rate_v;
  const cs_real_t lambda = c - omega + sigma;

  /* Variance and turbulent heat flux */
  *v1 = v0*_safe_exp(2.*b*dt);

  const cs_real_t e_ab = _safe_exp((a + b)*dt);
  const cs_real_t d_q = _bfh_src_dd1(a + b, 2.*b, dt);
  for (int i = 0; i < 3; i++)
    q1[i] = e_ab*q0[i] - gamma*v0*d_q*grav[i];

  /* Homogeneous part of R: covariance of A u'_0 + b_v theta'_0 */
  const cs_real_t aa = _safe_exp(a*dt);
  const cs_real_t d_b = - gamma*_bfh_src_dd1(a, b, dt);
  const cs_real_t bv[3] = {d_b*grav[0], d_b*grav[1], d_b*grav[2]};

  const int iv2t[6] = {0, 1, 2, 0, 1, 0};
  const int jv2t[6] = {0, 1, 2, 1, 2, 2};

  cs_real_t rh[6];
  for (int ij = 0; ij < 6; ij++) {
    const int i = iv2t[ij], j = jv2t[ij];
    rh[ij] =   aa*aa*r0[ij] + aa*(q0[i]*bv[j] + bv[i]*q0[j])
             + v0*bv[i]*bv[j];
  }
  const cs_real_t kh = 0.5*(rh[0] + rh[1] + rh[2]);

  /* Turbulent kinetic energy:
     dk/dt = lambda k - gamma g.q, g.q(t) known */
  const cs_real_t k1 =   _safe_exp(lambda*dt)*k0
                       - gamma*(  gq0*_bfh_src_dd1(lambda, a + b, dt)
                                - gamma*gg*v0
                                  *_bfh_src_dd2(lambda, a + b, 2.*b, dt));

  /* Isotropic part, non-negative (up to round-off) */
  const cs_real_t iso = 2./3.*(k1 - kh);
  const cs_real_t iso_p = (iso > 0.) ? iso : 0.;

  for (int ij = 0; ij < 6; ij++)
    r1[ij] = rh[ij] + ((ij < 3) ? iso_p : 0.);

  /* Epsilon */
  const cs_real_t bk_p = (bk_ov_k > 0.) ? bk_ov_k : 0.;
  *eps1 = eps0*_safe_exp((- rate_e + ceps3*bk_p)*dt);
}

/*----------------------------------------------------------------------------*/

#endif /* CS_TURBULENCE_RIT_H */
