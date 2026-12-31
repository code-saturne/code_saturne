/*============================================================================
 * Godunov-type projection of the convective subsystem of second-moment
 * turbulence closures.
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

#include "base/cs_defs.h"

/*----------------------------------------------------------------------------
 * Standard C library headers
 *----------------------------------------------------------------------------*/

#include <assert.h>
#include <math.h>
#include <string>

/*----------------------------------------------------------------------------
 * Local headers
 *----------------------------------------------------------------------------*/

#include "bft/bft_error.h"
#include "bft/bft_printf.h"

#include "base/cs_array.h"
#include "base/cs_boundary_conditions.h"
#include "base/cs_dispatch.h"
#include "base/cs_field.h"
#include "base/cs_field_default.h"
#include "base/cs_field_pointer.h"
#include "base/cs_halo.h"
#include "base/cs_log.h"
#include "base/cs_math.h"
#include "base/cs_mem.h"
#include "base/cs_parall.h"
#include "base/cs_parameters.h"
#include "base/cs_reducers.h"
#include "base/cs_physical_constants.h"
#include "base/cs_thermal_model.h"
#include "base/cs_time_step.h"
#include "mesh/cs_mesh.h"
#include "mesh/cs_mesh_quantities.h"
#include "turb/cs_turbulence_model.h"
#include "turb/cs_turbulence_rij.h"
#include "atmo/cs_atmo.h"
#include "base/cs_wall_functions.h"
#include "base/cs_field_operator.h"
#include "pprt/cs_physical_model.h"

/*----------------------------------------------------------------------------
 *  Header for the current file
 *----------------------------------------------------------------------------*/

#include "turb/cs_turbulence_rij_projection.h"

/*----------------------------------------------------------------------------*/

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*=============================================================================
 * Local Macro Definitions
 *============================================================================*/

/* Tensor to vector (t2v) and vector to tensor (v2t) mask arrays */

#undef _T2V
#undef _IV2T
#undef _JV2T
#define _T2V {{0, 3, 5}, {3, 1, 4}, {5, 4, 2}};
#define _IV2T {0, 1, 2, 0, 1, 0};
#define _JV2T {0, 1, 2, 1, 2, 2};

/* Largest number of sub-steps of the projection in one time step */

#define _N_SUB_STEPS_MAX 1000

/*=============================================================================
 * Local Structure Definitions
 *============================================================================*/

/* One state of a face split into its normal and orthogonal parts, in the
   global components (no tangential basis) */

template <int D>
struct _proj_side_t {

  cs_real_t  un;         /* normal velocity U.n */
  cs_real_t  a;          /* sqrt(2 C_nn) */
  cs_real_t  up[D];      /* U_perp = U - u_n n */
  cs_real_t  c[D];       /* C_perp,n / sqrt(C_nn), zero if C_nn = 0 */
  cs_real_t  pi[D][D];   /* Schur complement C_perp,perp - c (x) c */

};

/* Solution of the Riemann problem of a face, frozen advection speed and
   jump relation J_T */

template <int D>
struct _proj_rp_t {

  _proj_side_t<D>  l;    /* left state */
  _proj_side_t<D>  r;    /* right state */

  cs_real_t  v;          /* frozen advection speed */
  cs_real_t  a_s;        /* intermediate sqrt(2 C_nn) */
  cs_real_t  u_s;        /* intermediate normal velocity */
  cs_real_t  up2[D];     /* U_perp in regions II and III */
  cs_real_t  c2[D];      /* C_perp,n / sqrt(C_nn) in regions II and III */
  cs_real_t  xi[7];      /* wave positions, in increasing order */

};

/* Integrals over a strip of the averaged quantities */

template <int D>
struct _proj_mean_t {

  cs_real_t  u[D];       /* U */
  cs_real_t  s;          /* sqrt(C_nn) */
  cs_real_t  c[D];       /* C_perp,n / sqrt(C_nn) */
  cs_real_t  cpp[D][D];  /* C_perp,perp */

};

/*============================================================================
 * Static global variables
 *============================================================================*/

/* Log-law (well-balanced) data passed to the scalar sub-step */

typedef struct {

  const cs_real_t    *y_c;   /* wall distance of the cells */
  const cs_real_3_t  *n_w;   /* wall-normal direction of the cells */
  const cs_real_t    *i_lu;  /* velocity states of the interior faces */
  const cs_real_t    *b_lu;  /* velocity states of the boundary faces */
  const cs_real_t    *s_log; /* wall shear (kappa b_t)^2 t of the faces */
  const cs_real_t    *r_star; /* algebraic equilibrium stresses of the wall
                                 faces (proj_wall_balance), or nullptr */
  const cs_real_t    *b_eq;  /* equilibrium state of the wall faces: valid,
                                r_sz, Pr_t, beta2, A_theta, Ri_f, R */
  bool                is_mo; /* Monin-Obukhov universal functions */
  cs_real_t           dlmo;  /* inverse Obukhov length */

} _proj_log_t;

/* Time step at which the projection was last computed */

static int _nt_last = -1;

/*============================================================================
 * Private function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Split a state into its normal and orthogonal parts.
 *
 * \param[in]   n   unit normal
 * \param[in]   u   mean state
 * \param[in]   c   generalised covariance
 * \param[out]  k   split state
 */
/*----------------------------------------------------------------------------*/

template <int D>
static CS_F_HOST_DEVICE void
_proj_split(const cs_real_t   n[D],
            const cs_real_t   u[D],
            const cs_real_t   c[D][D],
            _proj_side_t<D>  &k)
{
  cs_real_t cn[D];
  cs_real_t cnn = 0.;

  k.un = 0.;
  for (int i = 0; i < D; i++) {
    k.un += u[i]*n[i];
    cn[i] = 0.;
    for (int j = 0; j < D; j++)
      cn[i] += c[i][j]*n[j];
  }
  for (int i = 0; i < D; i++)
    cnn += n[i]*cn[i];

  const cs_real_t sq = sqrt(cs::max(cnn, 0.));
  const cs_real_t inv_sq = (sq > 0.) ? 1./sq : 0.;

  k.a = sqrt(2.)*sq;

  for (int i = 0; i < D; i++) {
    k.up[i] = u[i] - k.un*n[i];
    k.c[i] = (cn[i] - cnn*n[i])*inv_sq;
  }

  for (int i = 0; i < D; i++) {
    for (int j = 0; j < D; j++)
      k.pi[i][j] =   c[i][j] - n[i]*cn[j] - cn[i]*n[j] + cnn*n[i]*n[j]
                   - k.c[i]*k.c[j];
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add the integral, over a piece of a strip, of the states connected
 *        to one side of the face by its genuinely nonlinear wave alone.
 *
 * These states depend on a = sqrt(2 C_nn) only. Over the piece, U, sqrt(C_nn)
 * and C_perp,n / sqrt(C_nn) are affine in a, and C_perp,perp in a^2.
 *
 * \param[in]       n    unit normal
 * \param[in]       k    split state of the side
 * \param[in]       sgn  -1 for the left side, +1 for the right side
 * \param[in]       am   mean of a over the piece
 * \param[in]       a2m  mean of a^2 over the piece
 * \param[in]       l    length of the piece
 * \param[in, out]  m    integrals
 */
/*----------------------------------------------------------------------------*/

template <int D>
static CS_F_HOST_DEVICE void
_proj_add_wave_state(const cs_real_t         n[D],
                     const _proj_side_t<D>  &k,
                     cs_real_t               sgn,
                     cs_real_t               am,
                     cs_real_t               a2m,
                     cs_real_t               l,
                     _proj_mean_t<D>        &m)
{
  const cs_real_t r = (k.a > 0.) ? am/k.a : 0.;
  const cs_real_t r2 = (k.a > 0.) ? a2m/(k.a*k.a) : 0.;
  const cs_real_t un = k.un + sgn*(am - k.a);
  const cs_real_t cu = sgn*sqrt(2.)*(r - 1.);

  for (int i = 0; i < D; i++) {
    m.u[i] += l*(un*n[i] + k.up[i] + cu*k.c[i]);
    m.c[i] += l*r*k.c[i];
  }
  m.s += l*am/sqrt(2.);

  for (int i = 0; i < D; i++) {
    for (int j = 0; j < D; j++)
      m.cpp[i][j] += l*(k.pi[i][j] + r2*k.c[i]*k.c[j]);
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Solve the Riemann problem of a face.
 *
 * \param[in]   n    unit normal, from the left to the right state
 * \param[in]   v    frozen advection speed
 * \param[in]   ul   left mean state
 * \param[in]   cl   left generalised covariance
 * \param[in]   ur   right mean state
 * \param[in]   cr   right generalised covariance
 * \param[out]  rp   solution
 */
/*----------------------------------------------------------------------------*/

template <int D>
static CS_F_HOST_DEVICE void
_proj_solve(const cs_real_t  n[D],
            cs_real_t        v,
            const cs_real_t  ul[D],
            const cs_real_t  cl[D][D],
            const cs_real_t  ur[D],
            const cs_real_t  cr[D][D],
            _proj_rp_t<D>   &rp)
{
  _proj_split<D>(n, ul, cl, rp.l);
  _proj_split<D>(n, ur, cr, rp.r);

  const cs_real_t al = rp.l.a;
  const cs_real_t ar = rp.r.a;

  /* Intermediate normal state; a_s = 0 when the two sides separate */

  const cs_real_t as = cs::max(0.5*(al + ar + rp.l.un - rp.r.un), 0.);
  rp.v = v;
  rp.a_s = as;
  rp.u_s = 0.5*(rp.l.un + rp.r.un) - 0.5*(ar - al);

  /* Regions I and IV, then II and III between the shear waves */

  const cs_real_t r_1 = (al > 0.) ? as/al : 0.;
  const cs_real_t r_4 = (ar > 0.) ? as/ar : 0.;

  for (int i = 0; i < D; i++) {
    const cs_real_t up_1 = rp.l.up[i] - sqrt(2.)*(r_1 - 1.)*rp.l.c[i];
    const cs_real_t up_4 = rp.r.up[i] + sqrt(2.)*(r_4 - 1.)*rp.r.c[i];
    const cs_real_t c_1 = r_1*rp.l.c[i];
    const cs_real_t c_4 = r_4*rp.r.c[i];
    rp.up2[i] = 0.5*(up_1 + up_4) + 0.5*(c_1 - c_4);
    rp.c2[i] = 0.5*(c_1 + c_4) + 0.5*(up_1 - up_4);
  }

  /* Wave positions: genuinely nonlinear waves (head and tail of a
     rarefaction, or shock), shear waves (put on the shock when slower)
     and contact */

  cs_real_t h_1, t_1, t_4, h_4;
  if (as > al) {
    h_1 = v - 0.5*(as + al);
    t_1 = h_1;
  }
  else {
    h_1 = v - al;
    t_1 = v - as;
  }
  if (as > ar) {
    h_4 = v + 0.5*(as + ar);
    t_4 = h_4;
  }
  else {
    h_4 = v + ar;
    t_4 = v + as;
  }

  const cs_real_t s = as/sqrt(2.);

  rp.xi[0] = h_1;
  rp.xi[1] = t_1;
  rp.xi[2] = cs::max(v - s, t_1);
  rp.xi[3] = v;
  rp.xi[4] = cs::min(v + s, t_4);
  rp.xi[5] = t_4;
  rp.xi[6] = h_4;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Normal stress vector C n and velocity of a state connected to one
 *        side of the face by its genuinely nonlinear wave alone, at a.
 *
 * \param[in]   n    unit normal
 * \param[in]   k    split state of the side
 * \param[in]   sgn  -1 for the left side, +1 for the right side
 * \param[in]   a    sqrt(2 C_nn) of the state
 * \param[out]  u    velocity
 * \param[out]  cn   C n
 */
/*----------------------------------------------------------------------------*/

template <int D>
static CS_F_HOST_DEVICE void
_proj_side_state(const cs_real_t         n[D],
                 const _proj_side_t<D>  &k,
                 cs_real_t               sgn,
                 cs_real_t               a,
                 cs_real_t               u[D],
                 cs_real_t               cn[D])
{
  const cs_real_t r = (k.a > 0.) ? a/k.a : 0.;
  const cs_real_t s = a/sqrt(2.);
  const cs_real_t un = k.un + sgn*(a - k.a);
  for (int i = 0; i < D; i++) {
    u[i] = un*n[i] + k.up[i] + sgn*sqrt(2.)*(r - 1.)*k.c[i];
    cn[i] = s*s*n[i] + s*r*k.c[i];
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Exact production of the waves of the Riemann problem of a face
 *        lying in a strip [xa, xb]:
 *          sum_w (Rbar_w n) (x) du_w + du_w (x) (Rbar_w n),
 *        du_w being the velocity jump across the wave in increasing xi.
 *
 * Along a rarefaction, U is affine in a, so that the integral of
 * (C n) (x) dU is exact with the mean of C n in a (C n is quadratic in a);
 * across a discontinuity (shock, shear wave), Rbar is the mean of both
 * states (jump relation J_T); the contact carries no velocity jump. With
 * the outward normal of the cell, the production of the cell is
 * -|f| / |K| times this value, for the strip of its side.
 *
 * \param[in]   n    unit normal, from the left to the right state
 * \param[in]   rp   solution of the Riemann problem
 * \param[in]   xa   lower bound of the strip in xi
 * \param[in]   xb   upper bound of the strip in xi
 * \param[out]  pw   production (symmetric, full)
 */
/*----------------------------------------------------------------------------*/

template <int D>
static CS_F_HOST_DEVICE void
_proj_strip_production(const cs_real_t       n[D],
                       const _proj_rp_t<D>  &rp,
                       cs_real_t             xa,
                       cs_real_t             xb,
                       cs_real_t             pw[D][D])
{
  for (int i = 0; i < D; i++)
    for (int j = 0; j < D; j++)
      pw[i][j] = 0.;

  const cs_real_t v = rp.v;
  const cs_real_t as = rp.a_s;
  const cs_real_t s2 = as/sqrt(2.);

  auto add = [&](const cs_real_t cb[D], const cs_real_t du[D]) {
    for (int i = 0; i < D; i++)
      for (int j = 0; j < D; j++)
        pw[i][j] += cb[i]*du[j] + du[i]*cb[j];
  };

  /* Region states: L, I (left, a_s), II-III (between the shear waves),
     IV (right, a_s), R */
  cs_real_t u_l[D], cn_l[D], u_1[D], cn_1[D], u_4[D], cn_4[D];
  cs_real_t u_r[D], cn_r[D], u_23[D], cn_2[D], cn_3[D];
  _proj_side_state<D>(n, rp.l, -1., rp.l.a, u_l, cn_l);
  _proj_side_state<D>(n, rp.l, -1., as, u_1, cn_1);
  _proj_side_state<D>(n, rp.r, 1., rp.r.a, u_r, cn_r);
  _proj_side_state<D>(n, rp.r, 1., as, u_4, cn_4);
  for (int i = 0; i < D; i++) {
    u_23[i] = rp.u_s*n[i] + rp.up2[i];
    cn_2[i] = s2*s2*n[i] + s2*rp.c2[i];
    cn_3[i] = cn_2[i];
  }

  auto in_strip = [&](cs_real_t x) { return (x > xa && x < xb); };

  /* Jump between two states */
  auto jump = [&](const cs_real_t um[D], const cs_real_t cm[D],
                  const cs_real_t up[D], const cs_real_t cp[D]) {
    cs_real_t cb[D], du[D];
    for (int i = 0; i < D; i++) {
      cb[i] = 0.5*(cm[i] + cp[i]);
      du[i] = up[i] - um[i];
    }
    add(cb, du);
  };

  /* Part of a rarefaction of side k between positions x0 < x1 (clipped to
     the strip), a = v - xi (left) or xi - v (right) */
  auto fan = [&](const _proj_side_t<D> &k, cs_real_t sgn,
                 cs_real_t x0, cs_real_t x1) {
    const cs_real_t y0 = cs::max(x0, xa), y1 = cs::min(x1, xb);
    if (!(y1 > y0))
      return;
    const cs_real_t a0 = (sgn < 0.) ? v - y0 : y0 - v;
    const cs_real_t a1 = (sgn < 0.) ? v - y1 : y1 - v;
    const cs_real_t a2m = (a0*a0 + a0*a1 + a1*a1)/3.;
    cs_real_t u0[D], c0[D], u1[D], c1[D], cb[D], du[D];
    _proj_side_state<D>(n, k, sgn, a0, u0, c0);
    _proj_side_state<D>(n, k, sgn, a1, u1, c1);
    const cs_real_t ika = (k.a > 0.) ? 1./k.a : 0.;
    for (int i = 0; i < D; i++) {
      cb[i] = 0.5*a2m*n[i] + a2m*ika/sqrt(2.)*k.c[i];
      du[i] = u1[i] - u0[i];
    }
    add(cb, du);
  };

  const cs_real_t *xi = rp.xi;

  /* left genuinely nonlinear wave */
  if (xi[1] > xi[0])
    fan(rp.l, -1., xi[0], xi[1]);
  else if (in_strip(xi[0]))
    jump(u_l, cn_l, u_1, cn_1);

  /* left shear wave, right shear wave */
  if (in_strip(xi[2]))
    jump(u_1, cn_1, u_23, cn_2);
  if (in_strip(xi[4]))
    jump(u_23, cn_3, u_4, cn_4);

  /* right genuinely nonlinear wave */
  if (xi[6] > xi[5])
    fan(rp.r, 1., xi[5], xi[6]);
  else if (in_strip(xi[6]))
    jump(u_4, cn_4, u_r, cn_r);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Largest wave speed of a face.
 *
 * \param[in]  n    unit normal, from the left to the right state
 * \param[in]  v    frozen advection speed
 * \param[in]  ul   left mean state
 * \param[in]  cl   left generalised covariance
 * \param[in]  ur   right mean state
 * \param[in]  cr   right generalised covariance
 *
 * \return  largest absolute position of the heads or shocks of the
 *          genuinely nonlinear waves
 */
/*----------------------------------------------------------------------------*/

template <int D>
static CS_F_HOST_DEVICE cs_real_t
_proj_wave_speed(const cs_real_t  n[D],
                 cs_real_t        v,
                 const cs_real_t  ul[D],
                 const cs_real_t  cl[D][D],
                 const cs_real_t  ur[D],
                 const cs_real_t  cr[D][D])
{
  cs_real_t unl = 0., unr = 0., cnnl = 0., cnnr = 0.;

  for (int i = 0; i < D; i++) {
    unl += ul[i]*n[i];
    unr += ur[i]*n[i];
    for (int j = 0; j < D; j++) {
      cnnl += n[i]*cl[i][j]*n[j];
      cnnr += n[i]*cr[i][j]*n[j];
    }
  }

  const cs_real_t al = sqrt(2.*cs::max(cnnl, 0.));
  const cs_real_t ar = sqrt(2.*cs::max(cnnr, 0.));
  const cs_real_t as = cs::max(0.5*(al + ar + unl - unr), 0.);

  const cs_real_t h_1 = (as > al) ? v - 0.5*(as + al) : v - al;
  const cs_real_t h_4 = (as > ar) ? v + 0.5*(as + ar) : v + ar;

  return cs::max(cs::abs(h_1), cs::abs(h_4));
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Mean of the solution of a Riemann problem over a strip, and
 *        rebuilt state.
 *
 * The quantities averaged are U, sqrt(C_nn), C_perp,n / sqrt(C_nn) and
 * C_perp,perp; the means are exact (piecewise affine or quadratic in xi).
 *
 * \param[in]   n    unit normal, from the left to the right state
 * \param[in]   rp   solution of the Riemann problem
 * \param[in]   xa   lower bound of the strip in xi
 * \param[in]   xb   upper bound of the strip in xi (xb > xa)
 * \param[out]  u    rebuilt mean state
 * \param[out]  c    rebuilt generalised covariance
 */
/*----------------------------------------------------------------------------*/

template <int D>
static CS_F_HOST_DEVICE void
_proj_strip_mean(const cs_real_t       n[D],
                 const _proj_rp_t<D>  &rp,
                 cs_real_t             xa,
                 cs_real_t             xb,
                 cs_real_t             u[D],
                 cs_real_t             c[D][D])
{
  _proj_mean_t<D> m;

  for (int i = 0; i < D; i++) {
    m.u[i] = 0.;
    m.c[i] = 0.;
    for (int j = 0; j < D; j++)
      m.cpp[i][j] = 0.;
  }
  m.s = 0.;

  /* The wave positions, clipped to the strip, cut it into pieces:
     L, left fan, I, II, III, IV, right fan, R */

  cs_real_t p[9];
  p[0] = xa;
  for (int k = 0; k < 7; k++)
    p[k+1] = cs::min(cs::max(rp.xi[k], xa), xb);
  p[8] = xb;

  const cs_real_t v = rp.v;
  const cs_real_t as = rp.a_s;

  for (int k = 0; k < 8; k++) {

    const cs_real_t l = p[k+1] - p[k];
    if (!(l > 0.))
      continue;

    switch (k) {

    case 0:
      _proj_add_wave_state<D>(n, rp.l, -1., rp.l.a, rp.l.a*rp.l.a, l, m);
      break;

    case 1:
      {
        const cs_real_t a0 = v - p[k], a1 = v - p[k+1];
        _proj_add_wave_state<D>(n, rp.l, -1.,
                                0.5*(a0 + a1),
                                (a0*a0 + a0*a1 + a1*a1)/3.,
                                l, m);
      }
      break;

    case 2:
      _proj_add_wave_state<D>(n, rp.l, -1., as, as*as, l, m);
      break;

    case 3:
      [[fallthrough]];
    case 4:
      {
        const cs_real_t (*pi)[D] = (k == 3) ? rp.l.pi : rp.r.pi;
        for (int i = 0; i < D; i++) {
          m.u[i] += l*(rp.u_s*n[i] + rp.up2[i]);
          m.c[i] += l*rp.c2[i];
          for (int j = 0; j < D; j++)
            m.cpp[i][j] += l*(pi[i][j] + rp.c2[i]*rp.c2[j]);
        }
        m.s += l*as/sqrt(2.);
      }
      break;

    case 5:
      _proj_add_wave_state<D>(n, rp.r, 1., as, as*as, l, m);
      break;

    case 6:
      {
        const cs_real_t a0 = p[k] - v, a1 = p[k+1] - v;
        _proj_add_wave_state<D>(n, rp.r, 1.,
                                0.5*(a0 + a1),
                                (a0*a0 + a0*a1 + a1*a1)/3.,
                                l, m);
      }
      break;

    case 7:
      _proj_add_wave_state<D>(n, rp.r, 1., rp.r.a, rp.r.a*rp.r.a, l, m);
      break;

    default:
      assert(0);
      break;
    }

  }

  /* Rebuilt state: C_nn = (mean of sqrt(C_nn))^2,
     C_perp,n = (mean of sqrt(C_nn)) (mean of C_perp,n / sqrt(C_nn)) */

  const cs_real_t inv_w = 1./(xb - xa);
  const cs_real_t s = m.s*inv_w;

  cs_real_t cp[D];
  for (int i = 0; i < D; i++) {
    u[i] = m.u[i]*inv_w;
    cp[i] = s*m.c[i]*inv_w;
  }

  for (int i = 0; i < D; i++) {
    for (int j = 0; j < D; j++)
      c[i][j] =   s*s*n[i]*n[j] + n[i]*cp[j] + cp[i]*n[j]
                + m.cpp[i][j]*inv_w;
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Mean over a strip of a quantity of the cell states which only
 *        jumps at the contact (left value on its left, right value on its
 *        right).
 *
 * \param[in]  v    frozen advection speed (position of the contact)
 * \param[in]  xa   lower bound of the strip in xi
 * \param[in]  xb   upper bound of the strip in xi (xb > xa)
 * \param[in]  wl   left value
 * \param[in]  wr   right value
 *
 * \return  mean value over the strip
 */
/*----------------------------------------------------------------------------*/

static CS_F_HOST_DEVICE cs_real_t
_proj_strip_mean_contact(cs_real_t  v,
                         cs_real_t  xa,
                         cs_real_t  xb,
                         cs_real_t  wl,
                         cs_real_t  wr)
{
  const cs_real_t f = (cs::min(cs::max(v, xa), xb) - xa)/(xb - xa);

  return f*wl + (1. - f)*wr;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Full symmetric tensor from its 6 components (11, 22, 33, 12, 23, 13).
 *
 * \param[in]   r6   symmetric tensor, compact storage
 * \param[out]  r    full tensor
 */
/*----------------------------------------------------------------------------*/

static CS_F_HOST_DEVICE void
_proj_sym_to_full(const cs_real_t  r6[6],
                  cs_real_t        r[3][3])
{
  r[0][0] = r6[0]; r[1][1] = r6[1]; r[2][2] = r6[2];
  r[0][1] = r6[3]; r[1][0] = r6[3];
  r[1][2] = r6[4]; r[2][1] = r6[4];
  r[0][2] = r6[5]; r[2][0] = r6[5];
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Whether the shear stress, rather than the tangential velocity, is
 *        imposed at a boundary face: walls, and faces with a (homogeneous
 *        or not) Neumann condition on the tangential velocity.
 *
 * \param[in]  bc_type  boundary condition type
 * \param[in]  n        unit outward normal
 * \param[in]  coefb_u  velocity boundary coefficient b
 *
 * \return  true if the shear stress is imposed
 */
/*----------------------------------------------------------------------------*/

static CS_F_HOST_DEVICE bool
_proj_shear_bc(int              bc_type,
               const cs_real_t  n[3],
               const cs_real_t  coefb_u[3][3])
{
  if (bc_type == CS_SMOOTHWALL || bc_type == CS_ROUGHWALL)
    return true;
  if (bc_type == CS_SYMMETRY)
    return false;

  /* Trace of the tangential part of B: 2 for a Neumann condition on the
     tangential velocity, 0 for a Dirichlet condition */
  cs_real_t tr = 0.;
  for (int i = 0; i < 3; i++) {
    for (int j = 0; j < 3; j++)
      tr += ((i == j) ? 1. : 0.)*coefb_u[i][j] - n[i]*coefb_u[i][j]*n[j];
  }
  return (tr > 1.);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Exterior state of a boundary face.
 *
 * Symmetry: mirror state. Imposed shear stress s (wall, with s the wall
 * function value, or Neumann condition on the tangential velocity, with s
 * = (R_f.n)_t from the Reynolds stress condition): the only incoming
 * characteristic of the shear waves, (R.n)_t - sqrt(R_nn) u_t, is set so
 * that the face value of (R.n)_t is s: exterior Reynolds stresses equal to
 * the cell ones (hence realisable), normal velocity mirrored about its
 * face value and tangential velocity u_t + 2 ((R.n)_t - s) / sqrt(R_nn).
 * Dirichlet condition on the tangential velocity: velocity mirrored about
 * its face value (2 u_f - u), so that the Riemann problem gives u_f at the
 * face; Reynolds stresses equal to their face value, which keeps them
 * realisable.
 *
 * \param[in]   bc_type    boundary condition type
 * \param[in]   n          unit outward normal
 * \param[in]   shear      wall shear stress (R.n)_t (walls only)
 * \param[in]   u          cell velocity
 * \param[in]   r6         cell Reynolds stresses
 * \param[in]   coefa_u    velocity boundary coefficient a
 * \param[in]   coefb_u    velocity boundary coefficient b
 * \param[in]   coefa_r    Reynolds stress boundary coefficient a
 * \param[in]   coefb_r    Reynolds stress boundary coefficient b
 * \param[in]   r_star     walls: algebraic equilibrium stresses of the
 *                         wall law, used as exterior stresses, or nullptr
 *                         (proj_wall_balance)
 * \param[out]  u_ext      exterior velocity
 * \param[out]  r_ext      exterior Reynolds stresses (full tensor)
 */
/*----------------------------------------------------------------------------*/

static CS_F_HOST_DEVICE void
_proj_boundary_state(int              bc_type,
                     const cs_real_t  n[3],
                     const cs_real_t  shear[3],
                     const cs_real_t  u[3],
                     const cs_real_t  r6[6],
                     const cs_real_t  coefa_u[3],
                     const cs_real_t  coefb_u[3][3],
                     const cs_real_t  coefa_r[6],
                     const cs_real_t  coefb_r[6][6],
                     const cs_real_t *r_star,
                     cs_real_t        u_ext[3],
                     cs_real_t        r_ext[3][3])
{
  if (bc_type == CS_SYMMETRY) {
    cs_real_t r[3][3], rn[3];
    _proj_sym_to_full(r6, r);
    const cs_real_t un = u[0]*n[0] + u[1]*n[1] + u[2]*n[2];
    for (int i = 0; i < 3; i++) {
      u_ext[i] = u[i] - 2.*un*n[i];
      rn[i] = r[i][0]*n[0] + r[i][1]*n[1] + r[i][2]*n[2];
    }
    const cs_real_t rnn = rn[0]*n[0] + rn[1]*n[1] + rn[2]*n[2];
    for (int i = 0; i < 3; i++) {
      for (int j = 0; j < 3; j++)
        r_ext[i][j] =   r[i][j] - 2.*n[i]*rn[j] - 2.*rn[i]*n[j]
                      + 4.*rnn*n[i]*n[j];
    }
  }

  else {
    /* Face values given by the boundary condition coefficients */
    cs_real_t u_f[3], r6_f[6];
    for (int i = 0; i < 3; i++) {
      u_f[i] = coefa_u[i];
      for (int j = 0; j < 3; j++)
        u_f[i] += coefb_u[i][j]*u[j];
    }
    for (int ij = 0; ij < 6; ij++) {
      r6_f[ij] = coefa_r[ij];
      for (int kl = 0; kl < 6; kl++)
        r6_f[ij] += coefb_r[ij][kl]*r6[kl];
    }

    if (_proj_shear_bc(bc_type, n, coefb_u)) {
      cs_real_t s_f[3], rn[3];
      if (bc_type == CS_SMOOTHWALL || bc_type == CS_ROUGHWALL) {
        for (int i = 0; i < 3; i++)
          s_f[i] = shear[i];
      }
      else {
        cs_real_t r_f[3][3];
        _proj_sym_to_full(r6_f, r_f);
        for (int i = 0; i < 3; i++)
          s_f[i] = r_f[i][0]*n[0] + r_f[i][1]*n[1] + r_f[i][2]*n[2];
      }
      _proj_sym_to_full(r6, r_ext);
      const cs_real_t un = u[0]*n[0] + u[1]*n[1] + u[2]*n[2];
      const cs_real_t ufn = u_f[0]*n[0] + u_f[1]*n[1] + u_f[2]*n[2];
      for (int i = 0; i < 3; i++)
        rn[i] = r_ext[i][0]*n[0] + r_ext[i][1]*n[1] + r_ext[i][2]*n[2];
      cs_real_t rnn = rn[0]*n[0] + rn[1]*n[1] + rn[2]*n[2];
      const cs_real_t sn = s_f[0]*n[0] + s_f[1]*n[1] + s_f[2]*n[2];
      /* Walls (proj_wall_balance): exterior stresses given by the algebraic
         equilibrium of the wall law (all the components, level set by the
         wall shear stress): no wave at equilibrium, and the waves carry
         the departure of the wall cell from it */
      if (   r_star != nullptr
          && (bc_type == CS_SMOOTHWALL || bc_type == CS_ROUGHWALL)) {
        _proj_sym_to_full(r_star, r_ext);
        for (int i = 0; i < 3; i++)
          rn[i] = r_ext[i][0]*n[0] + r_ext[i][1]*n[1] + r_ext[i][2]*n[2];
        rnn = rn[0]*n[0] + rn[1]*n[1] + rn[2]*n[2];
      }
      const cs_real_t c = (rnn > 0.) ? 2./sqrt(rnn) : 0.;
      for (int i = 0; i < 3; i++)
        u_ext[i] =   u[i] + 2.*(ufn - un)*n[i]
                   + c*((rn[i] - rnn*n[i]) - (s_f[i] - sn*n[i]));
    }
    else {
      for (int i = 0; i < 3; i++)
        u_ext[i] = 2.*u_f[i] - u[i];
      _proj_sym_to_full(r6_f, r_ext);
    }
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Transformation of the boundary strip giving the production by the
 *        velocity gradient at a face with an imposed shear stress.
 *
 * The face value of the velocity seen by the velocity gradient (slip
 * velocity u_F with a wall function, gradient boundary coefficients)
 * differs from the one giving the imposed shear stress. The production of the
 * wall half of the cell, -(G R + R G^t) with G = (u - u_F) x (-n) |f| / |K|,
 * is applied to the strip covariance as the congruence A C A^t, with
 * A = I + (u - u_F) x n / w, w the strip width: it is linear in the slip,
 * as the logarithmic profile it stands for, and keeps C realisable (a shear
 * wave of amplitude u - u_F would add a production quadratic in the slip).
 *
 * \param[in]   n        unit outward normal
 * \param[in]   u_l      velocity of the cell at the face (reconstructed)
 * \param[in]   u        cell velocity
 * \param[in]   coefa_u  velocity boundary coefficient a
 * \param[in]   coefb_u  velocity boundary coefficient b
 * \param[in]   w        strip width
 * \param[out]  a        transformation A
 */
/*----------------------------------------------------------------------------*/

static CS_F_HOST_DEVICE void
_proj_wall_production(const cs_real_t  n[3],
                      const cs_real_t  u_l[3],
                      const cs_real_t  u[3],
                      const cs_real_t  coefa_u[3],
                      const cs_real_t  coefb_u[3][3],
                      cs_real_t        w,
                      cs_real_t        a[3][3])
{
  cs_real_t du[3];
  for (int i = 0; i < 3; i++) {
    du[i] = u_l[i] - coefa_u[i];
    for (int j = 0; j < 3; j++)
      du[i] -= coefb_u[i][j]*u[j];
  }
  const cs_real_t dun = du[0]*n[0] + du[1]*n[1] + du[2]*n[2];
  const cs_real_t c = (w > 0.) ? 1./w : 0.;
  for (int i = 0; i < 3; i++) {
    for (int j = 0; j < 3; j++)
      a[i][j] = ((i == j) ? 1. : 0.) + c*(du[i] - dun*n[i])*n[j];
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Exterior state of the scalar part (mean value, variance and
 *        turbulent flux) at a boundary face.
 *
 * Symmetry and wall: scalars unchanged, turbulent flux mirrored like a
 * vector (the wall fluxes are imposed by the scalar equations); other
 * types: state given by the boundary condition coefficients.
 *
 * \param[in]   bc_type    boundary condition type
 * \param[in]   n          unit outward normal
 * \param[in]   t          cell mean value of the scalar
 * \param[in]   tv         cell variance
 * \param[in]   q          cell turbulent flux
 * \param[in]   coefa_t    scalar boundary coefficient a
 * \param[in]   coefb_t    scalar boundary coefficient b
 * \param[in]   coefa_tv   variance boundary coefficient a
 * \param[in]   coefb_tv   variance boundary coefficient b
 * \param[in]   coefa_q    turbulent flux boundary coefficient a
 * \param[in]   coefb_q    turbulent flux boundary coefficient b
 * \param[out]  t_ext      exterior mean value
 * \param[out]  tv_ext     exterior variance
 * \param[out]  q_ext      exterior turbulent flux
 */
/*----------------------------------------------------------------------------*/

static CS_F_HOST_DEVICE void
_proj_boundary_state_scalar(int              bc_type,
                            const cs_real_t  n[3],
                            cs_real_t        t,
                            cs_real_t        tv,
                            const cs_real_t  q[3],
                            cs_real_t        coefa_t,
                            cs_real_t        coefb_t,
                            cs_real_t        coefa_tv,
                            cs_real_t        coefb_tv,
                            const cs_real_t  coefa_q[3],
                            const cs_real_t  coefb_q[3][3],
                            cs_real_t       *t_ext,
                            cs_real_t       *tv_ext,
                            cs_real_t        q_ext[3])
{
  if (   bc_type == CS_SYMMETRY
      || bc_type == CS_SMOOTHWALL || bc_type == CS_ROUGHWALL) {
    const cs_real_t qn = q[0]*n[0] + q[1]*n[1] + q[2]*n[2];
    *t_ext = t;
    *tv_ext = tv;
    for (int i = 0; i < 3; i++)
      q_ext[i] = q[i] - 2.*qn*n[i];
  }

  else {
    *t_ext = coefa_t + coefb_t*t;
    *tv_ext = coefa_tv + coefb_tv*tv;
    for (int i = 0; i < 3; i++) {
      q_ext[i] = coefa_q[i];
      for (int j = 0; j < 3; j++)
        q_ext[i] += coefb_q[i][j]*q[j];
    }
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Mean state U and generalised covariance C of a cell.
 *
 * U = (u, theta) and C = [[R, u'theta'], [u'theta', theta'^2]] when D = 4,
 * U = u and C = R when D = 3.
 *
 * \param[in]   u    velocity
 * \param[in]   r6   Reynolds stresses (11, 22, 33, 12, 23, 13)
 * \param[in]   t    scalar mean value (D = 4 only)
 * \param[in]   tv   scalar variance (D = 4 only)
 * \param[in]   q    turbulent flux (D = 4 only)
 * \param[out]  uu   mean state
 * \param[out]  cc   generalised covariance
 */
/*----------------------------------------------------------------------------*/

template <int D>
static CS_F_HOST_DEVICE void
_proj_cell_state(const cs_real_t  u[3],
                 const cs_real_t  r6[6],
                 cs_real_t        t,
                 cs_real_t        tv,
                 const cs_real_t  q[3],
                 cs_real_t        uu[D],
                 cs_real_t        cc[D][D])
{
  cs_real_t r[3][3];
  _proj_sym_to_full(r6, r);

  for (int i = 0; i < 3; i++) {
    uu[i] = u[i];
    for (int j = 0; j < 3; j++)
      cc[i][j] = r[i][j];
  }

  if constexpr (D == 4) {
    uu[3] = t;
    for (int i = 0; i < 3; i++) {
      cc[i][3] = q[i];
      cc[3][i] = q[i];
    }
    cc[3][3] = tv;
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Scalar part (mean value, turbulent flux, variance) of a rebuilt
 *        strip state, with weight s_f.
 *
 * \param[in]   u_s    rebuilt mean state (D = 4)
 * \param[in]   c_s    rebuilt generalised covariance (D = 4)
 * \param[in]   s_f    weight
 * \param[out]  a_s    weighted values (5)
 */
/*----------------------------------------------------------------------------*/

static CS_F_HOST_DEVICE void
_proj_scalar_strip_values(const cs_real_t  u_s[4],
                          const cs_real_t  c_s[4][4],
                          cs_real_t        s_f,
                          cs_real_t        a_s[5])
{
  a_s[0] = s_f*u_s[3];
  for (int i = 0; i < 3; i++)
    a_s[1 + i] = s_f*0.5*(c_s[i][3] + c_s[3][i]);
  a_s[4] = s_f*c_s[3][3];
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Limited slopes of the second-order (MUSCL) reconstruction of a
 *        cell field of dimension D.
 *
 * Green gradient with the weighted mean of the two cells at interior faces
 * and the given face values at boundary faces; the face states are
 * v_f = v + grad.(x_f - x_c - d_c), where the offset d_c, the mean of
 * x_f - x_c with the strip weights |f| speed_f / sum, makes the weighted
 * mean of the face states equal to the cell value, so that the new cell
 * state remains a convex combination of strip states. Each component is
 * limited (Barth-Jespersen) so that the face states stay within the
 * values of the neighbours and boundary faces.
 *
 * \param[in]   val      cell values (D per cell)
 * \param[in]   b_val    boundary face values (D per face)
 * \param[in]   i_speed  largest wave speed of the interior faces
 * \param[in]   b_speed  largest wave speed of the boundary faces
 * \param[in]   s_sum    sum of |f| speed_f over the faces of the cells
 * \param[out]  grad     limited gradient (3 D per cell, [i][j] = d_j v_i)
 * \param[out]  d_c      offset of the face states (3 per cell)
 */
/*----------------------------------------------------------------------------*/

template <int D>
static void
_proj_muscl_slopes(const cs_real_t  val[],
                   const cs_real_t  b_val[],
                   const cs_real_t  i_speed[],
                   const cs_real_t  b_speed[],
                   const cs_real_t  s_sum[],
                   cs_real_t        grad[],
                   cs_real_t        d_c[])
{
  const cs_mesh_t *m = cs_glob_mesh;
  const cs_mesh_quantities_t *mq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;
  const cs_lnum_t n_i_faces = m->n_i_faces;
  const cs_lnum_t n_b_faces = m->n_b_faces;
  const cs_lnum_2_t *i_face_cells = m->i_face_cells;
  const cs_lnum_t *b_face_cells = m->b_face_cells;
  const cs_nreal_3_t *i_face_u_normal = mq->i_face_u_normal;
  const cs_nreal_3_t *b_face_u_normal = mq->b_face_u_normal;
  const cs_real_t *i_face_surf = mq->i_face_surf;
  const cs_real_t *b_face_surf = mq->b_face_surf;
  const cs_real_3_t *i_face_cog = mq->i_face_cog;
  const cs_real_3_t *b_face_cog = mq->b_face_cog;
  const cs_real_3_t *cell_cen = mq->cell_cen;
  const cs_real_t *weight = mq->weight;
  const cs_real_t *cell_vol = mq->cell_vol;

  cs_array<cs_real_t> v_min(D*n_cells_ext), v_max(D*n_cells_ext);
  cs_array<cs_real_t> phi(D*n_cells_ext);

  for (cs_lnum_t c_id = 0; c_id < n_cells_ext; c_id++) {
    for (int i = 0; i < D; i++) {
      v_min[D*c_id + i] = val[D*c_id + i];
      v_max[D*c_id + i] = val[D*c_id + i];
      phi[D*c_id + i] = 1.;
      for (int j = 0; j < 3; j++)
        grad[3*(D*c_id + i) + j] = 0.;
    }
    for (int j = 0; j < 3; j++)
      d_c[3*c_id + j] = 0.;
  }

  /* Green gradient, offsets and bounds */

  for (cs_lnum_t f_id = 0; f_id < n_i_faces; f_id++) {
    const cs_lnum_t c_l = i_face_cells[f_id][0];
    const cs_lnum_t c_r = i_face_cells[f_id][1];
    const cs_real_t s_f = i_face_surf[f_id];
    const cs_real_t pnd = weight[f_id];
    for (int i = 0; i < D; i++) {
      const cs_real_t vl = val[D*c_l + i], vr = val[D*c_r + i];
      const cs_real_t v_f = pnd*vl + (1. - pnd)*vr;
      for (int j = 0; j < 3; j++) {
        grad[3*(D*c_l + i) + j] += v_f*i_face_u_normal[f_id][j]*s_f;
        grad[3*(D*c_r + i) + j] -= v_f*i_face_u_normal[f_id][j]*s_f;
      }
      v_min[D*c_l + i] = cs::min(v_min[D*c_l + i], vr);
      v_max[D*c_l + i] = cs::max(v_max[D*c_l + i], vr);
      v_min[D*c_r + i] = cs::min(v_min[D*c_r + i], vl);
      v_max[D*c_r + i] = cs::max(v_max[D*c_r + i], vl);
    }
    const cs_real_t w_f = i_speed[f_id]*s_f;
    for (int j = 0; j < 3; j++) {
      d_c[3*c_l + j] += w_f*(i_face_cog[f_id][j] - cell_cen[c_l][j]);
      d_c[3*c_r + j] += w_f*(i_face_cog[f_id][j] - cell_cen[c_r][j]);
    }
  }

  for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {
    const cs_lnum_t c_id = b_face_cells[f_id];
    const cs_real_t s_f = b_face_surf[f_id];
    for (int i = 0; i < D; i++) {
      const cs_real_t v_f = b_val[D*f_id + i];
      for (int j = 0; j < 3; j++)
        grad[3*(D*c_id + i) + j] += v_f*b_face_u_normal[f_id][j]*s_f;
      v_min[D*c_id + i] = cs::min(v_min[D*c_id + i], v_f);
      v_max[D*c_id + i] = cs::max(v_max[D*c_id + i], v_f);
    }
    const cs_real_t w_f = b_speed[f_id]*s_f;
    for (int j = 0; j < 3; j++)
      d_c[3*c_id + j] += w_f*(b_face_cog[f_id][j] - cell_cen[c_id][j]);
  }

  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
    for (int k = 0; k < 3*D; k++)
      grad[3*D*c_id + k] /= cell_vol[c_id];
    for (int j = 0; j < 3; j++)
      d_c[3*c_id + j] = (s_sum[c_id] > 0.) ? d_c[3*c_id + j]/s_sum[c_id] : 0.;
  }

  /* Barth-Jespersen limiter, one factor per component and cell */

  auto limit = [&](cs_lnum_t c_id, const cs_real_t x_f[3]) {
    for (int i = 0; i < D; i++) {
      cs_real_t dv = 0.;
      for (int j = 0; j < 3; j++)
        dv += grad[3*(D*c_id + i) + j]
              *(x_f[j] - cell_cen[c_id][j] - d_c[3*c_id + j]);
      const cs_real_t v = val[D*c_id + i];
      cs_real_t r = 1.;
      if (dv > 0.)
        r = (v_max[D*c_id + i] - v)/dv;
      else if (dv < 0.)
        r = (v_min[D*c_id + i] - v)/dv;
      phi[D*c_id + i] = cs::min(phi[D*c_id + i], cs::max(r, 0.));
    }
  };

  for (cs_lnum_t f_id = 0; f_id < n_i_faces; f_id++) {
    for (int side = 0; side < 2; side++) {
      const cs_lnum_t c_id = i_face_cells[f_id][side];
      if (c_id < n_cells)
        limit(c_id, i_face_cog[f_id]);
    }
  }
  for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++)
    limit(b_face_cells[f_id], b_face_cog[f_id]);

  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
    for (int i = 0; i < D; i++) {
      for (int j = 0; j < 3; j++)
        grad[3*(D*c_id + i) + j] *= phi[D*c_id + i];
    }
  }

  if (m->halo != nullptr) {
    cs_halo_sync_var_strided(m->halo, CS_HALO_STANDARD, grad, 3*D);
    cs_halo_sync_var_strided(m->halo, CS_HALO_STANDARD, d_c, 3);
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Reconstructed face state of a cell field of dimension D.
 *
 * \param[in]   val   cell value (D)
 * \param[in]   grad  limited gradient of the cell (3 D)
 * \param[in]   d_c   offset of the cell (3)
 * \param[in]   x_c   cell center
 * \param[in]   x_f   face center
 * \param[out]  v_f   face state (D)
 */
/*----------------------------------------------------------------------------*/

template <int D>
static inline CS_F_HOST_DEVICE void
_proj_muscl_face(const cs_real_t  val[],
                 const cs_real_t  grad[],
                 const cs_real_t  d_c[],
                 const cs_real_t  x_c[3],
                 const cs_real_t  x_f[3],
                 cs_real_t        v_f[])
{
  for (int i = 0; i < D; i++) {
    v_f[i] = val[i];
    for (int j = 0; j < 3; j++)
      v_f[i] += grad[3*i + j]*(x_f[j] - x_c[j] - d_c[j]);
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Wall distance of the cells for the Monin-Obukhov coordinate.
 *
 * The distance of the wall cells is the exact one (cell centre to wall
 * face, b_dist); the Poisson-based "wall_distance" field is off by an
 * offset of order h^2 (h^2 / 400 in a column), which biases the wall law
 * of the log-law reconstruction: the offset measured on the wall cells is
 * removed from the other cells.
 *
 * \param[in]   f_y  wall distance field
 * \param[out]  y    corrected wall distance (with ghosts)
 */
/*----------------------------------------------------------------------------*/

static void
_proj_wall_distance(const cs_field_t  *f_y,
                    cs_real_t          y[])
{
  const cs_mesh_t *m = cs_glob_mesh;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;
  const cs_lnum_t n_b_faces = m->n_b_faces;
  const cs_lnum_t *b_face_cells = m->b_face_cells;
  const cs_real_t *b_dist = cs_glob_mesh_quantities->b_dist;
  const int *bc_type = cs_glob_bc_type;

  cs_real_t d_s[2] = {0., 0.};
  for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {
    if (bc_type[f_id] == CS_ROUGHWALL || bc_type[f_id] == CS_SMOOTHWALL) {
      d_s[0] += f_y->val[b_face_cells[f_id]] - b_dist[f_id];
      d_s[1] += 1.;
    }
  }
  cs_parall_sum(2, CS_REAL_TYPE, d_s);
  const cs_real_t d_off = (d_s[1] > 0.) ? d_s[0]/d_s[1] : 0.;

  for (cs_lnum_t c_id = 0; c_id < n_cells_ext; c_id++)
    y[c_id] = cs::max(f_y->val[c_id] - d_off, 0.);
  for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {
    if (bc_type[f_id] == CS_ROUGHWALL || bc_type[f_id] == CS_SMOOTHWALL)
      y[b_face_cells[f_id]] = b_dist[f_id];
  }
  if (m->halo != nullptr)
    cs_halo_sync_var(m->halo, CS_HALO_STANDARD, y);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Projected fields of a scalar with a DFM turbulent flux.
 *
 * \param[in]   f      scalar field
 * \param[out]  p_th   projected mean value
 * \param[out]  p_tv   projected variance
 * \param[out]  p_ut   projected turbulent flux
 */
/*----------------------------------------------------------------------------*/

static void
_proj_scalar_fields(const cs_field_t   *f,
                    cs_field_t        **p_th,
                    cs_field_t        **p_tv,
                    cs_field_t        **p_ut)
{
  const std::string name = std::string("algo:proj_") + f->name;
  *p_th = cs_field_by_name(name.c_str());
  *p_tv = cs_field_by_name((name + "_variance").c_str());
  *p_ut = cs_field_by_name((name + "_turbulent_flux").c_str());
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief One sub-step of the projection of a scalar with a DFM turbulent
 *        flux.
 *
 * The Riemann problem decouples scalar by scalar: the waves (positions
 * and strips) are those of (u, R), and the scalar components of the
 * solution only involve the scalar itself. The scalar is projected with
 * the Riemann problem of (u, theta, R, u'theta', theta'^2), from the
 * velocity and Reynolds stresses at the beginning of the sub-step.
 *
 * \param[in]       f        scalar field
 * \param[in]       vel      velocity at the beginning of the sub-step
 * \param[in]       rij      Reynolds stresses at the beginning of the
 *                           sub-step
 * \param[in]       i_speed  largest wave speed of the interior faces
 * \param[in]       b_speed  largest wave speed of the boundary faces
 * \param[in]       s_sum    sum of |f| speed_f over the faces of the cells
 * \param[in]       g_u      limited velocity gradient (second order), or
 *                           nullptr (first order)
 * \param[in]       d_c      offsets of the face states (second order)
 * \param[in]       lg       log-law data, or nullptr
 * \param[in]       r_n      Reynolds stresses at the beginning of the time
 *                           step
 * \param[in]       q_n      turbulent flux at the beginning of the time step
 * \param[in]       dt_s     sub-step
 * \param[in, out]  q_corr   accumulated difference between the in-cell
 *                           production of the turbulent flux and its rate
 *                           with r_n and q_n
 * \param[in, out]  v_corr   same for the variance
 * \param[in, out]  acc      work array (5 values per cell)
 */
/*----------------------------------------------------------------------------*/

static void
_proj_scalar_sub_step(const cs_field_t   *f,
                      const cs_real_3_t   vel[],
                      const cs_real_6_t   rij[],
                      const cs_real_t     i_speed[],
                      const cs_real_t     b_speed[],
                      const cs_real_t     s_sum[],
                      const cs_real_t     g_u[],
                      const cs_real_t     d_c[],
                      const _proj_log_t  *lg,
                      const cs_real_6_t   r_n[],
                      const cs_real_3_t   q_n[],
                      cs_real_t           dt_s,
                      cs_real_3_t         q_corr[],
                      cs_real_t           v_corr[],
                      cs_real_t           acc[],
                      cs_real_t           dth[])
{
  constexpr int stride = 5;

  const cs_mesh_t *m = cs_glob_mesh;
  const cs_mesh_quantities_t *mq = cs_glob_mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;

  const cs_lnum_2_t *i_face_cells = m->i_face_cells;
  const cs_lnum_t *b_face_cells = m->b_face_cells;
  const cs_nreal_3_t *i_face_u_normal = mq->i_face_u_normal;
  const cs_nreal_3_t *b_face_u_normal = mq->b_face_u_normal;
  const cs_real_t *i_face_surf = mq->i_face_surf;
  const cs_real_t *b_face_surf = mq->b_face_surf;
  const cs_real_t *weight = mq->weight;
  const cs_real_t *cell_vol = mq->cell_vol;

  const int *bc_type = cs_glob_bc_type;

  cs_field_t *f_vel = CS_F_(vel);
  cs_field_t *f_rij = CS_F_(rij);

  const cs_real_t *crom = CS_F_(rho)->val;
  const cs_real_t *brom = CS_F_(rho_b)->val;

  const int kimasf = cs_field_key_id("inner_mass_flux_id");
  const int kbmasf = cs_field_key_id("boundary_mass_flux_id");
  const cs_real_t *imasfl
    = cs_field_by_id(f_vel->get_key_int(kimasf))->val;
  const cs_real_t *bmasfl
    = cs_field_by_id(f_vel->get_key_int(kbmasf))->val;

  const cs_real_3_t *coefa_u = (const cs_real_3_t *)f_vel->bc_coeffs->a;
  const cs_real_33_t *coefb_u = (const cs_real_33_t *)f_vel->bc_coeffs->b;
  const cs_real_6_t *coefa_r = (const cs_real_6_t *)f_rij->bc_coeffs->a;
  const cs_real_66_t *coefb_r = (const cs_real_66_t *)f_rij->bc_coeffs->b;
  const cs_real_3_t *b_shear = (const cs_real_3_t *)
    cs_field_by_name("algo:proj_b_wall_shear")->val;

  /* Scalar, variance and turbulent flux: projected fields (work arrays)
     and boundary coefficients of the transported fields */

  const cs_field_t *f_tv = cs_field_get_variance(f);
  const cs_field_t *f_ut = cs_field_by_composite_name(f->name,
                                                      "turbulent_flux");

  cs_field_t *p_th, *p_tv, *p_ut;
  _proj_scalar_fields(f, &p_th, &p_tv, &p_ut);

  cs_real_t *th = p_th->val;
  cs_real_t *tv = p_tv->val;
  cs_real_3_t *ut = (cs_real_3_t *)p_ut->val;

  const cs_real_t *coefa_t = f->bc_coeffs->a;
  const cs_real_t *coefb_t = f->bc_coeffs->b;
  const cs_real_t *coefa_tv = f_tv->bc_coeffs->a;
  const cs_real_t *coefb_tv = f_tv->bc_coeffs->b;
  const cs_real_3_t *coefa_q = (const cs_real_3_t *)f_ut->bc_coeffs->a;
  const cs_real_33_t *coefb_q = (const cs_real_33_t *)f_ut->bc_coeffs->b;

  const cs_real_3_t *i_face_cog = mq->i_face_cog;
  const cs_real_3_t *b_face_cog = mq->b_face_cog;
  const cs_real_3_t *cell_cen = mq->cell_cen;
  const cs_lnum_t n_b_faces = m->n_b_faces;

  /* Second order: limited slopes of the scalar (the velocity slopes are
     given); the face states of the cells with a zero slope are the cell
     values */

  const bool is_muscl = (g_u != nullptr);
  cs_array<cs_real_t> g_t(3*n_cells_ext), b_t(n_b_faces);
  cs_array<cs_real_t> g_0(9*n_cells_ext), d_0(3*n_cells_ext);
  if (is_muscl) {
    for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {
      const cs_lnum_t c_id = b_face_cells[f_id];
      const cs_real_t nb[3] = {b_face_u_normal[f_id][0],
                               b_face_u_normal[f_id][1],
                               b_face_u_normal[f_id][2]};
      b_t[f_id] = (_proj_shear_bc(bc_type[f_id], nb, coefb_u[f_id])) ?
        th[c_id] : coefa_t[f_id] + coefb_t[f_id]*th[c_id];
    }
    cs_array<cs_real_t> d_t(3*n_cells_ext);
    _proj_muscl_slopes<1>(th, b_t.data(), i_speed, b_speed, s_sum,
                          g_t.data(), d_t.data());
  }
  else {
    g_t.zero();
    g_0.zero();
    d_0.zero();
  }
  /* Log-law reconstruction of the scalar near rough walls, in the
     coordinate Psi_h(y) = psi_h(y + z0t, z0t, L) of the thermal wall law:
     theta = theta_c + b (Psi_h - Psi_h(y_c)), b the minmod of the
     neighbour slopes, the wall-law slope (theta_c - theta_w) / Psi_h(y_c)
     in the wall cells; the face states, the in-cell gradient
     b Psi_h'(y_c) n_w and the strip-mean bias b (mean Psi_h - Psi_h(y_c))
     follow */
  const cs_lnum_t n_i_faces = m->n_i_faces;
  cs_array<cs_real_t> i_lt, b_lt, b_lc;
  if (lg != nullptr && is_muscl) {
    i_lt.reshape(2*n_i_faces);
    b_lt.reshape(n_b_faces);
    b_lc.reshape(n_cells_ext);

    const cs_field_t *f_r = cs_field_by_name_try("boundary_thermal_roughness");
    if (f_r == nullptr)
      f_r = cs_field_by_name_try("boundary_roughness");
    cs_real_t z0_s[2] = {0., 0.};
    for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {
      if (bc_type[f_id] == CS_ROUGHWALL && f_r != nullptr) {
        z0_s[0] += f_r->val[f_id];
        z0_s[1] += 1.;
      }
    }
    cs_parall_sum(2, CS_REAL_TYPE, z0_s);
    const cs_real_t z0 = (z0_s[1] > 0.) ? z0_s[0]/z0_s[1] : 0.;
    const cs_real_t prt = f->get_key_double("turbulent_schmidt");
    const bool is_mo = lg->is_mo;
    const cs_real_t dlmo = lg->dlmo;
    auto psi = [&](cs_real_t y) {
      return (is_mo) ? cs_mo_psih(y + z0, z0, dlmo, prt)
                     : prt*log((y + z0)/z0);
    };
    auto dpsi = [&](cs_real_t y) {
      const cs_real_t z = y + z0;
      return ((is_mo) ? cs_mo_phih(z, dlmo, prt) : prt)/z;
    };

    cs_array<cs_real_t> psi_c(n_cells_ext), i_psi(2*n_i_faces);
    cs_array<cs_real_t> b_psi(n_b_faces);
    for (cs_lnum_t c_id = 0; c_id < n_cells_ext; c_id++)
      psi_c[c_id] = psi(lg->y_c[c_id]);
    for (cs_lnum_t f_id = 0; f_id < n_i_faces; f_id++) {
      for (int side = 0; side < 2; side++) {
        const cs_lnum_t c = i_face_cells[f_id][side];
        cs_real_t y_f = lg->y_c[c];
        for (int j = 0; j < 3; j++)
          y_f += (i_face_cog[f_id][j] - cell_cen[c][j])*lg->n_w[c][j];
        i_psi[2*f_id + side] = psi(cs::max(y_f, 0.));
      }
    }
    for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {
      const cs_lnum_t c = b_face_cells[f_id];
      if (bc_type[f_id] == CS_ROUGHWALL || bc_type[f_id] == CS_SMOOTHWALL)
        b_psi[f_id] = 0.;
      else {
        cs_real_t y_f = lg->y_c[c];
        for (int j = 0; j < 3; j++)
          y_f += (b_face_cog[f_id][j] - cell_cen[c][j])*lg->n_w[c][j];
        b_psi[f_id] = psi(cs::max(y_f, 0.));
      }
    }

    /* Minmod slopes of the neighbour differences */
    cs_array<cs_real_t> b_min(n_cells_ext);
    cs_array<int> b_sgn(n_cells_ext);
    for (cs_lnum_t c = 0; c < n_cells_ext; c++) {
      b_min[c] = HUGE_VAL;
      b_sgn[c] = 0;
    }
    auto cand = [&](cs_lnum_t c, cs_real_t sl) {
      const int sg = (sl > 0.) ? 1 : ((sl < 0.) ? -1 : 2);
      if (b_sgn[c] == 0)
        b_sgn[c] = sg;
      else if (b_sgn[c] != sg)
        b_sgn[c] = 2;
      b_min[c] = cs::min(b_min[c], cs::abs(sl));
    };
    for (cs_lnum_t f_id = 0; f_id < n_i_faces; f_id++) {
      const cs_lnum_t c_l = i_face_cells[f_id][0];
      const cs_lnum_t c_r = i_face_cells[f_id][1];
      const cs_real_t dp = psi_c[c_r] - psi_c[c_l];
      if (!(cs::abs(dp) > 1.e-10*(1. + cs::abs(psi_c[c_l]))))
        continue;
      const cs_real_t sl = (th[c_r] - th[c_l])/dp;
      if (c_l < n_cells) cand(c_l, sl);
      if (c_r < n_cells) cand(c_r, sl);
    }
    for (cs_lnum_t c = 0; c < n_cells_ext; c++)
      b_lc[c] = (c < n_cells && (b_sgn[c] == 1 || b_sgn[c] == -1)) ?
        b_sgn[c]*b_min[c] : 0.;

    /* Wall cells: wall-law slope, with the wall value of the diffusive
       flux (af + bf theta_w = 0) */
    const cs_real_t *af = f->bc_coeffs->af;
    const cs_real_t *bf = f->bc_coeffs->bf;
    const int *ut_icodcl = f_ut->bc_coeffs->icodcl;
    const int *t_icodcl = f->bc_coeffs->icodcl;
    const cs_real_t *ut_rcodcl1 = f_ut->bc_coeffs->rcodcl1;
    for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {
      if (bc_type[f_id] != CS_ROUGHWALL && bc_type[f_id] != CS_SMOOTHWALL)
        continue;
      const cs_lnum_t c = b_face_cells[f_id];
      if (!(psi_c[c] > 0.))
        continue;
      /* wall value: zero diffusive flux, or face value of the gradient
         coefficients when the flux is carried by the projection */
      /* imposed turbulent flux (Dirichlet on u'theta', the diffusive
         flux of the scalar being zero): slope of the wall law giving the
         flux leaving the fluid */
      if (   ut_icodcl != nullptr && ut_icodcl[f_id] == 1
          && t_icodcl != nullptr && cs::abs(t_icodcl[f_id]) == 3) {
        const cs_real_t u_s = sqrt(cs_math_3_norm(lg->s_log + 3*f_id));
        cs_real_t q_imp = 0.;
        for (int j = 0; j < 3; j++)
          q_imp += ut_rcodcl1[j*n_b_faces + f_id]*b_face_u_normal[f_id][j];
        b_lc[c] = (u_s > 0.) ? q_imp/(u_s*cs_turb_xkappa) : 0.;
        continue;
      }
      cs_real_t t_w = th[c];
      if (cs::abs(bf[f_id]) > 0.)
        t_w = -af[f_id]/bf[f_id];
      else if (coefb_t[f_id] < 1.)
        t_w = coefa_t[f_id]/(1. - coefb_t[f_id]);
      b_lc[c] = (th[c] - t_w)/psi_c[c];
    }
    if (m->halo != nullptr)
      cs_halo_sync(m->halo, false, b_lc.data());

    /* Face states, in-cell gradient and mean Psi_h of the strips */
    for (cs_lnum_t f_id = 0; f_id < n_i_faces; f_id++) {
      for (int side = 0; side < 2; side++) {
        const cs_lnum_t c = i_face_cells[f_id][side];
        i_lt[2*f_id + side]
          = th[c] + b_lc[c]*(i_psi[2*f_id + side] - psi_c[c]);
      }
    }
    for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {
      const cs_lnum_t c = b_face_cells[f_id];
      b_lt[f_id] = th[c] + b_lc[c]*(b_psi[f_id] - psi_c[c]);
    }
    for (cs_lnum_t c = 0; c < n_cells_ext; c++) {
      const cs_real_t dp = (c < n_cells) ? dpsi(lg->y_c[c]) : 0.;
      for (int j = 0; j < 3; j++)
        g_t[3*c + j] = b_lc[c]*dp*lg->n_w[c][j];
    }
    /* proj_wall_balance: the production of the scalar flux and variance
       of the wall cell is carried by the wall face, with the gradient that
       gives the production of the wall law, - h_n G = q_w theta* phi_h /
       (kappa (y + z0)), h_n the flux of the cell along the inward normal,
       q_w = u* kappa b_theta the wall flux: a cell flux larger than the
       wall one gets less production */
    if (lg->b_eq != nullptr) {
      for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {
        if (bc_type[f_id] != CS_ROUGHWALL && bc_type[f_id] != CS_SMOOTHWALL)
          continue;
        if (!(lg->b_eq[7*f_id] > 0.))
          continue;
        const cs_lnum_t c = b_face_cells[f_id];
        const cs_real_t *sl = lg->s_log + 3*f_id;
        const cs_real_t u_s = sqrt(cs_math_3_norm(sl));
        const cs_real_t q_w = u_s*cs_turb_xkappa*b_lc[c];
        const cs_real_t h_n = cs_math_3_dot_product(ut[c], lg->n_w[c]);
        if (!(-h_n > 0.) || !(q_w > 0.))
          continue;
        const cs_real_t a = cs::min(cs::max(q_w/(-h_n), 0.5), 2.);
        for (int j = 0; j < 3; j++)
          g_t[3*c + j] *= a;
      }
    }
  }
  const bool is_log = (lg != nullptr && is_muscl);
  const cs_real_t *ilt = (is_log) ? i_lt.data() : nullptr;
  const cs_real_t *blt = (is_log) ? b_lt.data() : nullptr;
  const cs_real_t *blc = (is_log) ? b_lc.data() : nullptr;
  const cs_real_t *ilu = (is_log) ? lg->i_lu : nullptr;
  const cs_real_t *blu = (is_log) ? lg->b_lu : nullptr;

  const cs_real_t *gt = g_t.data();
  const cs_real_t *gu = (is_muscl) ? g_u : g_0.data();
  const cs_real_t *dc = (is_muscl) ? d_c : d_0.data();

  cs_dispatch_context ctx;
  const cs_dispatch_sum_type_t i_sum_type
    = ctx.get_parallel_for_i_faces_sum_type(m);
  const cs_dispatch_sum_type_t b_sum_type
    = ctx.get_parallel_for_b_faces_sum_type(m);

  ctx.parallel_for(n_cells_ext, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
    for (int i = 0; i < stride; i++)
      acc[stride*c_id + i] = 0.;
    dth[c_id] = 0.;
  });
  ctx.wait();

  /* Strip means, accumulated with the weights |f| speed_f.
     Mean value: the transfer of each side through the face,
       G = |K| s_f (strip mean - face state) / sum -/+ dt_s |f| F_side
     (F_side = v t_side + u'theta'.n of the side, - left, + right), is
     - dt_s |f| F* on the left and + dt_s |f| F* on the right when the
     strips hold the whole Riemann fan; when a strip is narrower than the
     fan (wave speeds limited by proj_tnti, or faster waves of the face
     states), the two transfers differ: their half difference is
     exchanged, as rho theta, which conserves the scalar and leaves the
     scheme unchanged otherwise */

  ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t f_id) {
    const cs_real_t sp = i_speed[f_id];
    if (!(sp > 0.))
      return;

    const cs_lnum_t c_l = i_face_cells[f_id][0];
    const cs_lnum_t c_r = i_face_cells[f_id][1];

    const cs_real_t n[4] = {i_face_u_normal[f_id][0],
                            i_face_u_normal[f_id][1],
                            i_face_u_normal[f_id][2],
                            0.};
    const cs_real_t rho_f
      = weight[f_id]*crom[c_l] + (1. - weight[f_id])*crom[c_r];
    const cs_real_t v = imasfl[f_id]/(rho_f*i_face_surf[f_id]);
    const cs_real_t s_f = sp*i_face_surf[f_id];

    /* Face states of the mean values (second order) */
    cs_real_t vl[3], vr[3], tl, tr;
    if (ilu != nullptr) {
      for (int i = 0; i < 3; i++) {
        vl[i] = ilu[6*f_id + i];
        vr[i] = ilu[6*f_id + 3 + i];
      }
      tl = ilt[2*f_id];
      tr = ilt[2*f_id + 1];
    }
    else {
      _proj_muscl_face<3>(vel[c_l], gu + 9*c_l, dc + 3*c_l, cell_cen[c_l],
                          i_face_cog[f_id], vl);
      _proj_muscl_face<3>(vel[c_r], gu + 9*c_r, dc + 3*c_r, cell_cen[c_r],
                          i_face_cog[f_id], vr);
      _proj_muscl_face<1>(th + c_l, gt + 3*c_l, dc + 3*c_l, cell_cen[c_l],
                          i_face_cog[f_id], &tl);
      _proj_muscl_face<1>(th + c_r, gt + 3*c_r, dc + 3*c_r, cell_cen[c_r],
                          i_face_cog[f_id], &tr);
    }

    cs_real_t ul[4], cl[4][4], ur[4], cr[4][4];
    _proj_cell_state<4>(vl, rij[c_l], tl, tv[c_l], ut[c_l], ul, cl);
    _proj_cell_state<4>(vr, rij[c_r], tr, tv[c_r], ut[c_r], ur, cr);

    _proj_rp_t<4> rp;
    _proj_solve<4>(n, v, ul, cl, ur, cr, rp);

    cs_real_t g_s[2], f_s[2];
    for (int side = 0; side < 2; side++) {
      const cs_lnum_t c_id = i_face_cells[f_id][side];

      /* Strip width in xi: thickness |K| speed_f / sum / dt_s */
      const cs_real_t w = cell_vol[c_id]*sp/(s_sum[c_id]*dt_s);
      const cs_real_t xa = (side == 0) ? -w : 0.;
      const cs_real_t xb = (side == 0) ? 0. : w;

      cs_real_t u_s[4], c_s[4][4], a_s[stride];
      _proj_strip_mean<4>(n, rp, xa, xb, u_s, c_s);

      const cs_real_t t_f = (side == 0) ? tl : tr;
      f_s[side] =   v*t_f + ut[c_id][0]*n[0] + ut[c_id][1]*n[1]
                  + ut[c_id][2]*n[2];
      g_s[side] =   cell_vol[c_id]*s_f*(u_s[3] - t_f)/s_sum[c_id]
                  + ((side == 0) ? -1. : 1.)*dt_s*i_face_surf[f_id]*f_s[side];

      if (c_id < n_cells) {
        _proj_scalar_strip_values(u_s, c_s, s_f, a_s);
        cs_dispatch_sum<stride>(&acc[stride*c_id], a_s, i_sum_type);
      }
    }

    /* Exchanged quantity rho theta: transfer weighted by rho_f / rho */
    const cs_real_t t_x = 0.5*(g_s[0] - g_s[1]);
    if (c_l < n_cells)
      cs_dispatch_sum(&dth[c_l],
                      (  t_x*rho_f/crom[c_l]
                       + dt_s*i_face_surf[f_id]*f_s[0])/cell_vol[c_l],
                      i_sum_type);
    if (c_r < n_cells)
      cs_dispatch_sum(&dth[c_r],
                      (- t_x*rho_f/crom[c_r]
                       - dt_s*i_face_surf[f_id]*f_s[1])/cell_vol[c_r],
                      i_sum_type);
  });

  /* Wall heat flux leaving the fluid (u'theta'.n, n outward) of the thermal
     scalar, for diagnostics and heat budgets */
  cs_real_t *b_q_wall = nullptr;
  if (f == cs_thermal_model_field()) {
    cs_field_t *f_qw = cs_field_by_name_try("algo:proj_b_wall_heat_flux");
    if (f_qw != nullptr)
      b_q_wall = f_qw->val;
  }

  const cs_real_t kappa = cs_turb_xkappa;

  ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t f_id) {
    const cs_real_t sp = b_speed[f_id];
    if (!(sp > 0.))
      return;

    const cs_lnum_t c_id = b_face_cells[f_id];

    const cs_real_t n[4] = {b_face_u_normal[f_id][0],
                            b_face_u_normal[f_id][1],
                            b_face_u_normal[f_id][2],
                            0.};
    const cs_real_t v = bmasfl[f_id]/(brom[f_id]*b_face_surf[f_id]);
    const cs_real_t s_f = sp*b_face_surf[f_id];
    const cs_real_t w = cell_vol[c_id]*sp/(s_sum[c_id]*dt_s);

    /* Face states of the mean values (second order) */
    cs_real_t vl[3], tl;
    if (blu != nullptr) {
      for (int i = 0; i < 3; i++)
        vl[i] = blu[3*f_id + i];
      tl = blt[f_id];
    }
    else {
      _proj_muscl_face<3>(vel[c_id], gu + 9*c_id, dc + 3*c_id,
                          cell_cen[c_id], b_face_cog[f_id], vl);
      _proj_muscl_face<1>(th + c_id, gt + 3*c_id, dc + 3*c_id,
                          cell_cen[c_id], b_face_cog[f_id], &tl);
    }

    cs_real_t u_ext[3], r_ext[3][3];
    _proj_boundary_state(bc_type[f_id], n, b_shear[f_id],
                         vl, rij[c_id],
                         coefa_u[f_id], coefb_u[f_id],
                         coefa_r[f_id], coefb_r[f_id],
                         (lg != nullptr && lg->r_star != nullptr) ?
                           lg->r_star + 6*f_id : nullptr,
                         u_ext, r_ext);

    cs_real_t t_ext, tv_ext, q_ext[3];
    _proj_boundary_state_scalar(bc_type[f_id], n, tl, tv[c_id],
                                ut[c_id], coefa_t[f_id], coefb_t[f_id],
                                coefa_tv[f_id], coefb_tv[f_id],
                                coefa_q[f_id], coefb_q[f_id],
                                &t_ext, &tv_ext, q_ext);

    /* Log-law reconstruction, wall face: the ghost state keeps the
       turbulent flux and variance of the cell, and its mean value is set
       so that the turbulent flux of the intermediate state is the wall
       flux u* theta* = u* kappa b_theta, u* = kappa |b_t| (u'theta'.n,
       n outward):
       no wave at equilibrium, as the velocity with the wall shear */
    if (   blc != nullptr
        && (bc_type[f_id] == CS_ROUGHWALL || bc_type[f_id] == CS_SMOOTHWALL)) {
      const cs_real_t *sl = lg->s_log + 3*f_id;
      const cs_real_t u_s = sqrt(sqrt(sl[0]*sl[0] + sl[1]*sl[1]
                                      + sl[2]*sl[2]));
      const cs_real_t q_w = u_s*kappa*blc[c_id];
      if (b_q_wall != nullptr)
        b_q_wall[f_id] = q_w;
      cs_real_t r[3][3];
      _proj_sym_to_full(rij[c_id], r);
      cs_real_t r_nn = 0., q_nn = 0.;
      for (int i = 0; i < 3; i++) {
        q_nn += ut[c_id][i]*n[i];
        for (int j = 0; j < 3; j++)
          r_nn += n[i]*r[i][j]*n[j];
      }
      t_ext = tl;
      if (r_nn > 0.)
        t_ext += 2./sqrt(r_nn)*(q_nn - q_w);
      tv_ext = tv[c_id];
      for (int i = 0; i < 3; i++)
        q_ext[i] = ut[c_id][i];

      /* proj_wall_balance: whole augmented covariance of the algebraic
         equilibrium of the wall law: normal flux q_w (n outward), shear
         direction flux h_t = h_n (Pr_t + 1 - beta2) / (r_sz A_theta) with
         h_n = - q_w along the inward normal, variance
         2 R theta*^2 Pr_t / ((1 - Ri_f) |r_sz|), theta* = q_w / u*; the
         mean value keeps the wall flux q_w in the intermediate state */
      const cs_real_t *eq
        = (lg->b_eq != nullptr) ? lg->b_eq + 7*f_id : nullptr;
      if (eq != nullptr && eq[0] > 0. && u_s > 0.) {
        const cs_real_t sn = cs_math_3_norm(sl);
        const cs_real_t h_n = - q_w;
        const cs_real_t h_t = h_n*(eq[2] + 1. - eq[3])/(eq[1]*eq[4]);
        for (int i = 0; i < 3; i++)
          q_ext[i] = q_w*n[i] + h_t*sl[i]/sn;
        const cs_real_t th_s = q_w/u_s;
        tv_ext = 2.*eq[6]*th_s*th_s*eq[2]/((1. - eq[5])*(-eq[1]));
        t_ext = tl;
        if (r_nn > 0.)
          t_ext += (q_nn - q_w)/sqrt(r_nn);
      }
    }

    const cs_real_t r6_ext[6] = {r_ext[0][0], r_ext[1][1], r_ext[2][2],
                                 r_ext[0][1], r_ext[1][2], r_ext[0][2]};

    cs_real_t ul[4], cl[4][4], ur[4], cr[4][4];
    _proj_cell_state<4>(vl, rij[c_id], tl, tv[c_id], ut[c_id], ul, cl);
    _proj_cell_state<4>(u_ext, r6_ext, t_ext, tv_ext, q_ext, ur, cr);

    _proj_rp_t<4> rp;
    _proj_solve<4>(n, v, ul, cl, ur, cr, rp);

    cs_real_t u_s[4], c_s[4][4], a_s[stride];
    _proj_strip_mean<4>(n, rp, -w, 0., u_s, c_s);

    /* Mean value, conservative form: without normal velocity, the face is
       the contact and its flux that of the intermediate state,
       C_theta,n = sqrt(C_nn) c2 (wall flux exactly) */
    {
      const cs_real_t f_c =   v*tl + ut[c_id][0]*n[0] + ut[c_id][1]*n[1]
                            + ut[c_id][2]*n[2];
      cs_real_t t_x =   cell_vol[c_id]*s_f*(u_s[3] - tl)/s_sum[c_id]
                      - dt_s*b_face_surf[f_id]*f_c;
      if (!(cs::abs(v) > 0.))
        t_x = - dt_s*b_face_surf[f_id]*rp.a_s/sqrt(2.)*rp.c2[3];
      cs_dispatch_sum(&dth[c_id],
                      (  t_x*brom[f_id]/crom[c_id]
                       + dt_s*b_face_surf[f_id]*f_c)/cell_vol[c_id],
                      b_sum_type);
    }

    /* Imposed shear stress: production of the turbulent flux by the face
       velocity of the gradient, q -> A q (with the log-law reconstruction,
       the in-cell gradient holds the wall production) */
    if (   blu == nullptr
        && _proj_shear_bc(bc_type[f_id], n, coefb_u[f_id])) {
      cs_real_t a_w[3][3], q_s[3];
      _proj_wall_production(n, vl, vel[c_id], coefa_u[f_id], coefb_u[f_id],
                            w, a_w);
      for (int i = 0; i < 3; i++)
        q_s[i] =   a_w[i][0]*c_s[0][3] + a_w[i][1]*c_s[1][3]
                 + a_w[i][2]*c_s[2][3];
      for (int i = 0; i < 3; i++) {
        c_s[i][3] = q_s[i];
        c_s[3][i] = q_s[i];
      }
    }

    _proj_scalar_strip_values(u_s, c_s, s_f, a_s);

    cs_dispatch_sum<stride>(&acc[stride*c_id], a_s, b_sum_type);
  });

  ctx.wait();

  /* New cell states: convex combination of the strip states */

  ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
    if (!(s_sum[c_id] > 0.))
      return;

    const cs_real_t inv_s = 1./s_sum[c_id];
    const cs_real_t *a_c = acc + stride*c_id;

    /* Mean value: conservative increment (equal to the mean of the strip
       states minus the bias of the face states when the strips hold the
       whole fans) */
    th[c_id] += dth[c_id];
    for (int i = 0; i < 3; i++)
      ut[c_id][i] = a_c[1 + i]*inv_s;
    tv[c_id] = a_c[4]*inv_s;

    /* Second order: production by the slopes of the mean values inside
       the cell, congruence of the covariance of (u', theta') with
       A = [[I - dt G, 0], [- dt grad(theta)^t, 1]] */
    if (is_muscl) {
      const cs_real_t *g = gu + 9*c_id;
      const cs_real_t *gth = gt + 3*c_id;
      cs_real_t r[3][3], rg[3], q0[3], q1[3];
      _proj_sym_to_full(rij[c_id], r);
      for (int i = 0; i < 3; i++)
        rg[i] = r[i][0]*gth[0] + r[i][1]*gth[1] + r[i][2]*gth[2];
      for (int i = 0; i < 3; i++)
        q0[i] = ut[c_id][i] - dt_s*rg[i];
      for (int i = 0; i < 3; i++)
        q1[i] = q0[i] - dt_s*(  g[3*i]*q0[0] + g[3*i + 1]*q0[1]
                              + g[3*i + 2]*q0[2]);
      const cs_real_t gq =   gth[0]*ut[c_id][0] + gth[1]*ut[c_id][1]
                           + gth[2]*ut[c_id][2];
      const cs_real_t grg = gth[0]*rg[0] + gth[1]*rg[1] + gth[2]*rg[2];
      const cs_real_t dtv = - 2.*dt_s*gq + dt_s*dt_s*grg;

      /* Difference with the rates -(R^n grad(theta) + G q^n) and
         -2 grad(theta).q^n, removed at the end of the time step */
      if (q_corr != nullptr) {
        cs_real_t r0[3][3];
        _proj_sym_to_full(r_n[c_id], r0);
        const cs_real_t *q0n = q_n[c_id];
        for (int i = 0; i < 3; i++) {
          const cs_real_t rate
            = - (r0[i][0]*gth[0] + r0[i][1]*gth[1] + r0[i][2]*gth[2])
              - (g[3*i]*q0n[0] + g[3*i + 1]*q0n[1] + g[3*i + 2]*q0n[2]);
          q_corr[c_id][i] += (q1[i] - ut[c_id][i]) - dt_s*rate;
        }
        const cs_real_t gqn
          = gth[0]*q0n[0] + gth[1]*q0n[1] + gth[2]*q0n[2];
        v_corr[c_id] += dtv + 2.*dt_s*gqn;
      }

      tv[c_id] += dtv;
      for (int i = 0; i < 3; i++)
        ut[c_id][i] = q1[i];
    }
  });
  ctx.wait();
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Projection over one time step.
 *
 * The projected fields ("algo:proj_*") hold the states at the beginning of
 * the time step on input, and the projected states on output (local
 * cells). The velocity, Reynolds stresses and epsilon are projected with
 * the Riemann problem of (u, R); then, in each sub-step, every scalar with
 * a DFM turbulent flux is projected in turn (see _proj_scalar_sub_step).
 *
 * \param[in]  n_dfm    number of scalars with a DFM turbulent flux
 * \param[in]  dfm_ids  ids of these scalar fields
 *
 * \return  number of sub-steps
 */
/*----------------------------------------------------------------------------*/

static int
_projection(int        n_dfm,
            const int  dfm_ids[])
{
  /* Accumulated values per cell: U (3), R (6), and the means of k tau
     and of k (tau = k / eps) of the states on each side of the
     contact */
  constexpr int stride = 11;

  const cs_real_t ce1 = cs_turb_ce1;

  const cs_mesh_t *m = cs_glob_mesh;
  const cs_mesh_quantities_t *mq = cs_glob_mesh_quantities;
  const cs_halo_t *halo = m->halo;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;
  const cs_lnum_t n_i_faces = m->n_i_faces;
  const cs_lnum_t n_b_faces = m->n_b_faces;

  const cs_lnum_2_t *i_face_cells = m->i_face_cells;
  const cs_lnum_t *b_face_cells = m->b_face_cells;
  const cs_nreal_3_t *i_face_u_normal = mq->i_face_u_normal;
  const cs_nreal_3_t *b_face_u_normal = mq->b_face_u_normal;
  const cs_real_t *i_face_surf = mq->i_face_surf;
  const cs_real_t *b_face_surf = mq->b_face_surf;
  const cs_real_t *weight = mq->weight;
  const cs_real_t *cell_vol = mq->cell_vol;

  const int *bc_type = cs_glob_bc_type;


  cs_field_t *f_vel = CS_F_(vel);
  cs_field_t *f_rij = CS_F_(rij);
  cs_field_t *f_eps = CS_F_(eps);

  const cs_real_t *crom = CS_F_(rho)->val;
  const cs_real_t *brom = CS_F_(rho_b)->val;

  const int kimasf = cs_field_key_id("inner_mass_flux_id");
  const int kbmasf = cs_field_key_id("boundary_mass_flux_id");
  const cs_real_t *imasfl
    = cs_field_by_id(f_vel->get_key_int(kimasf))->val;
  const cs_real_t *bmasfl
    = cs_field_by_id(f_vel->get_key_int(kbmasf))->val;

  const cs_real_3_t *coefa_u = (const cs_real_3_t *)f_vel->bc_coeffs->a;
  const cs_real_33_t *coefb_u = (const cs_real_33_t *)f_vel->bc_coeffs->b;
  const cs_real_6_t *coefa_r = (const cs_real_6_t *)f_rij->bc_coeffs->a;
  const cs_real_66_t *coefb_r = (const cs_real_66_t *)f_rij->bc_coeffs->b;
  const cs_real_3_t *b_shear = (const cs_real_3_t *)
    cs_field_by_name("algo:proj_b_wall_shear")->val;
  const bool wall_bal
    = (cs_glob_turb_rans_model->proj_wall_balance == 1);
  const cs_real_t *coefa_e = f_eps->bc_coeffs->a;
  const cs_real_t *coefb_e = f_eps->bc_coeffs->b;

  /* Projected fields, used as work arrays */

  cs_real_3_t *vel
    = (cs_real_3_t *)cs_field_by_name("algo:proj_velocity")->val;
  cs_real_6_t *rij = (cs_real_6_t *)cs_field_by_name("algo:proj_rij")->val;
  cs_real_t *eps = cs_field_by_name("algo:proj_epsilon")->val;

  /* Uniform time step (local time steps are refused at setup) */

  const cs_real_t dt = CS_F_(dt)->val[0];

  cs_dispatch_context ctx;
  const cs_dispatch_sum_type_t i_sum_type
    = ctx.get_parallel_for_i_faces_sum_type(m);
  const cs_dispatch_sum_type_t b_sum_type
    = ctx.get_parallel_for_b_faces_sum_type(m);

  cs_real_t *w_c = nullptr, *kc_c = nullptr;
  cs_real_t *i_speed = nullptr, *b_speed = nullptr;
  cs_real_t *s_sum = nullptr, *acc = nullptr, *acc_s = nullptr;
  cs_real_t *d_vel = nullptr, *d_th = nullptr;

  CS_MALLOC_HD(w_c, n_cells_ext, cs_real_t, cs_alloc_mode);
  CS_MALLOC_HD(kc_c, n_cells_ext, cs_real_t, cs_alloc_mode);
  CS_MALLOC_HD(i_speed, n_i_faces, cs_real_t, cs_alloc_mode);
  CS_MALLOC_HD(b_speed, n_b_faces, cs_real_t, cs_alloc_mode);
  CS_MALLOC_HD(s_sum, n_cells_ext, cs_real_t, cs_alloc_mode);
  CS_MALLOC_HD(acc, stride*n_cells_ext, cs_real_t, cs_alloc_mode);
  CS_MALLOC_HD(d_vel, 3*n_cells_ext, cs_real_t, cs_alloc_mode);
  if (n_dfm > 0) {
    CS_MALLOC_HD(acc_s, 5*n_cells_ext, cs_real_t, cs_alloc_mode);
    CS_MALLOC_HD(d_th, n_cells_ext, cs_real_t, cs_alloc_mode);
  }

  /* Wall production target of the wall law, eps_w = u*^3 phi_m(z) /
     (kappa z), z = d + z0, u* from the cell velocity: it does not depend on
     the turbulence of the wall cell (with uk, a decrease of k lowers the
     target, and the wall cell collapses) */
  const cs_real_t *b_ustar = nullptr, *b_rough = nullptr;
  {
    const cs_field_t *f = cs_field_by_name_try("boundary_ustar");
    if (f != nullptr && f->location_id == CS_MESH_LOCATION_BOUNDARY_FACES)
      b_ustar = f->val;
    f = cs_field_by_name_try("boundary_roughness");
    if (f != nullptr) b_rough = f->val;
  }
  const cs_real_t *b_dist = mq->b_dist;
  const bool is_mo =    cs_glob_physical_model_flag[CS_ATMOSPHERIC] >= 0
                     &&    cs_glob_wall_functions->iwalfs
                        == CS_WALL_F_S_MONIN_OBUKHOV;
  const cs_real_t dlmo = (is_mo) ? cs_glob_atmo_option->meteo_dlmo : 0.;

  /* Wall strips (faces with an imposed shear stress): strip covariance and
     weight, and cell k and eps at the beginning of the sub-step, for the
     wall production */
  cs_real_t *b_cs = nullptr, *b_sf = nullptr, *k_0 = nullptr, *e_0 = nullptr;
  CS_MALLOC(b_cs, 6*n_b_faces, cs_real_t);
  CS_MALLOC(b_sf, n_b_faces, cs_real_t);
  CS_MALLOC(k_0, n_cells_ext, cs_real_t);

  /* The projected Reynolds stresses are only used for the production,
     which must be -(G R^n + R^n G^t) as with the other schemes: the
     congruences inside the cells act on the evolving stresses and add
     terms of order dt G (second-order part dt_s^2 G R G^t and growth of R
     over the sub-steps); their difference with the rate taken with R^n is
     accumulated in r_quad and removed at the end */
  cs_real_6_t *r_quad = nullptr, *r_n = nullptr;
  CS_MALLOC(r_quad, n_cells_ext, cs_real_6_t);

  /* Exact production of the projection, accumulated over the sub-steps:
     waves of the Riemann problems of the faces (_proj_strip_production)
     and in-cell term -(G R^n + R^n G^t) */
  cs_real_6_t *p_acc = nullptr;
  CS_MALLOC(p_acc, n_cells_ext, cs_real_6_t);
  cs_array_real_fill_zero(6*n_cells_ext, (cs_real_t *)p_acc);
  CS_MALLOC(r_n, n_cells_ext, cs_real_6_t);
  cs_array_real_fill_zero(6*n_cells_ext, (cs_real_t *)r_quad);
  cs_array_real_copy(6*n_cells_ext, (const cs_real_t *)rij, (cs_real_t *)r_n);

  /* Same for the turbulent fluxes and variances of the DFM scalars:
     fluxes at the beginning of the time step, accumulated differences */
  cs_real_t *s_qn = nullptr, *s_qc = nullptr, *s_vc = nullptr;
  CS_MALLOC(s_qn, 3*n_dfm*n_cells_ext + 1, cs_real_t);
  CS_MALLOC(s_qc, 3*n_dfm*n_cells_ext + 1, cs_real_t);
  CS_MALLOC(s_vc, n_dfm*n_cells_ext + 1, cs_real_t);
  cs_array_real_fill_zero(3*n_dfm*n_cells_ext, s_qc);
  cs_array_real_fill_zero(n_dfm*n_cells_ext, s_vc);
  for (int s_id = 0; s_id < n_dfm; s_id++) {
    cs_field_t *p_th, *p_tv, *p_ut;
    _proj_scalar_fields(cs_field_by_id(dfm_ids[s_id]), &p_th, &p_tv, &p_ut);
    cs_array_real_copy(3*n_cells_ext, p_ut->val, s_qn + 3*s_id*n_cells_ext);
  }
  CS_MALLOC(e_0, n_cells_ext, cs_real_t);

  /* Second-order (MUSCL) or first-order reconstruction of the velocity */
  const bool is_muscl = (cs_glob_turb_rans_model->proj_order != 1);

  cs_array<cs_real_t> g_u(9*n_cells_ext), d_u(3*n_cells_ext);
  cs_array<cs_real_t> b_u(3*n_b_faces);
  g_u.zero();
  d_u.zero();
  cs_real_t *gu = g_u.data();
  cs_real_t *dc = d_u.data();
  const cs_real_3_t *i_face_cog = mq->i_face_cog;
  const cs_real_3_t *b_face_cog = mq->b_face_cog;
  const cs_real_3_t *cell_cen = mq->cell_cen;

  /* Log-law (well-balanced) reconstruction of the velocity near rough
     walls: in the wall-normal coordinate Psi(y) = psi_m(y + z0, z0, L) of
     the Monin-Obukhov law, u = u_c + b (Psi_f - Psi(y_c)), b = du/dPsi,
     u_c being the value at the cell centre.
     The equilibrium u = (u_* / kappa) Psi is then reproduced exactly: the face
     states are continuous (no numerical stress of the Riemann problems),
     the production by the slope inside the cell, with the gradient
     b Psi'(y_c) at the cell centre, equals eps, and the wall shear is
     (kappa b)^2 (proj_log_reconstruction) */
  bool is_log = false;
  cs_real_t *y_c = nullptr, *dpsi_c = nullptr;
  cs_real_t *i_psi = nullptr, *b_psi = nullptr, *b_lu = nullptr;
  cs_real_t *i_lu = nullptr, *s_log = nullptr, *psi_c = nullptr;
  cs_real_t *b_rstar = nullptr, *b_eq = nullptr;
  cs_real_t *b_lc = nullptr;
  cs_real_3_t *n_w = nullptr;
  {
    const cs_field_t *f_y = cs_field_by_name_try("wall_distance");
    cs_real_t z0_s[2] = {0., 0.};
    if (b_rough != nullptr) {
      for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {
        if (bc_type[f_id] == CS_ROUGHWALL) {
          z0_s[0] += b_rough[f_id];
          z0_s[1] += 1.;
        }
      }
    }
    cs_parall_sum(2, CS_REAL_TYPE, z0_s);
    is_log =    cs_glob_turb_rans_model->proj_log_reconstruction == 1
             && f_y != nullptr && z0_s[1] > 0. && z0_s[0] > 0.
             && is_muscl;
    if (is_log) {
      const cs_real_t z0 = z0_s[0]/z0_s[1];
      CS_MALLOC(y_c, n_cells_ext, cs_real_t);
      CS_MALLOC(dpsi_c, n_cells_ext, cs_real_t);
      CS_MALLOC(n_w, n_cells_ext, cs_real_3_t);
      CS_MALLOC(i_psi, n_i_faces, cs_real_t);
      CS_MALLOC(b_psi, n_b_faces, cs_real_t);
      CS_MALLOC(i_lu, 6*n_i_faces, cs_real_t);
      CS_MALLOC(b_lu, 3*n_b_faces, cs_real_t);
      CS_MALLOC(s_log, 3*n_b_faces, cs_real_t);
      if (wall_bal) {
        CS_MALLOC(b_rstar, 6*n_b_faces, cs_real_t);
        CS_MALLOC(b_eq, 7*n_b_faces, cs_real_t);
      }
      CS_MALLOC(psi_c, n_cells_ext, cs_real_t);
      CS_MALLOC(b_lc, 3*n_cells_ext, cs_real_t);
      cs_real_3_t *g_y;
      CS_MALLOC(g_y, n_cells_ext, cs_real_3_t);
      cs_field_gradient_scalar(f_y, false, 1, g_y);
      auto psi = [&](cs_real_t y) {
        return (is_mo) ? cs_mo_psim(y + z0, z0, dlmo) : log((y + z0)/z0);
      };
      _proj_wall_distance(f_y, y_c);
      for (cs_lnum_t c_id = 0; c_id < n_cells_ext; c_id++) {
        const cs_real_t nn = cs_math_3_norm(g_y[c_id]);
        for (int j = 0; j < 3; j++)
          n_w[c_id][j] = (nn > 0.) ? g_y[c_id][j]/nn : 0.;
        const cs_real_t z = y_c[c_id] + z0;
        dpsi_c[c_id] = ((is_mo) ? cs_mo_phim(z, dlmo) : 1.)/z;
        psi_c[c_id] = psi(y_c[c_id]);
      }
      CS_FREE(g_y);
      for (cs_lnum_t f_id = 0; f_id < n_i_faces; f_id++) {
        cs_real_t y_f = 0.;
        for (int side = 0; side < 2; side++) {
          const cs_lnum_t c = i_face_cells[f_id][side];
          y_f += 0.5*(  y_c[c]
                      + (i_face_cog[f_id][0] - cell_cen[c][0])*n_w[c][0]
                      + (i_face_cog[f_id][1] - cell_cen[c][1])*n_w[c][1]
                      + (i_face_cog[f_id][2] - cell_cen[c][2])*n_w[c][2]);
        }
        i_psi[f_id] = psi(cs::max(y_f, 0.));
      }
      for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {
        const cs_lnum_t c = b_face_cells[f_id];
        cs_real_t y_f = 0.;
        if (bc_type[f_id] != CS_ROUGHWALL && bc_type[f_id] != CS_SMOOTHWALL)
          y_f = y_c[c] + (b_face_cog[f_id][0] - cell_cen[c][0])*n_w[c][0]
                       + (b_face_cog[f_id][1] - cell_cen[c][1])*n_w[c][1]
                       + (b_face_cog[f_id][2] - cell_cen[c][2])*n_w[c][2];
        b_psi[f_id] = psi(cs::max(y_f, 0.));
      }
    }
  }

  cs_real_t t_done = 0.;
  int n_sub_steps = 0;

  while (t_done < dt && n_sub_steps < _N_SUB_STEPS_MAX) {

    if (halo != nullptr) {
      cs_halo_sync_r(halo, ctx.use_gpu(), vel);
      cs_halo_sync_r(halo, ctx.use_gpu(), rij);
      cs_halo_sync(halo, ctx.use_gpu(), eps);
      for (int s_id = 0; s_id < n_dfm; s_id++) {
        cs_field_t *p_th, *p_tv, *p_ut;
        _proj_scalar_fields(cs_field_by_id(dfm_ids[s_id]),
                            &p_th, &p_tv, &p_ut);
        cs_halo_sync(halo, ctx.use_gpu(), p_th->val);
        cs_halo_sync(halo, ctx.use_gpu(), p_tv->val);
        cs_halo_sync_r(halo, ctx.use_gpu(), (cs_real_3_t *)p_ut->val);
      }
    }

    /* Time scale tau = k / eps, frozen over the step: k tau and k */

    ctx.parallel_for(n_cells_ext, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      const cs_real_t k = 0.5*(rij[c_id][0] + rij[c_id][1] + rij[c_id][2]);
      const bool has_tau = (k > 0. && eps[c_id] > 0.);
      w_c[c_id] = (has_tau) ? k*k/eps[c_id] : 0.;
      kc_c[c_id] = (has_tau) ? k : 0.;
      k_0[c_id] = k;
      e_0[c_id] = eps[c_id];
      s_sum[c_id] = 0.;
      for (int i = 0; i < stride; i++)
        acc[stride*c_id + i] = 0.;
      for (int i = 0; i < 3; i++)
        d_vel[3*c_id + i] = 0.;
    });
    ctx.wait();

    for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++)
      b_sf[f_id] = 0.;

    /* Largest wave speed of every face (it depends on u_n and R_nn only),
       and their sums over the faces of every cell, weighted by the face
       areas */
    const int tnti_mode = cs_glob_turb_rans_model->proj_tnti;

    /* proj_tnti = 2: largest k, the limitation acting where k is below
       half of it */
    cs_real_t k_lim = 0.;
    if (tnti_mode == 2) {
      for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++)
        k_lim = cs::max(k_lim, k_0[c_id]);
      cs_parall_max(1, CS_REAL_TYPE, &k_lim);
      k_lim *= 0.5;
    }

    const cs_real_t csrij = cs_turb_csrij;

    ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t f_id) {
      const cs_lnum_t c_l = i_face_cells[f_id][0];
      const cs_lnum_t c_r = i_face_cells[f_id][1];

      const cs_real_t n[3] = {i_face_u_normal[f_id][0],
                              i_face_u_normal[f_id][1],
                              i_face_u_normal[f_id][2]};
      const cs_real_t rho_f
        = weight[f_id]*crom[c_l] + (1. - weight[f_id])*crom[c_r];
      const cs_real_t v = imasfl[f_id]/(rho_f*i_face_surf[f_id]);

      cs_real_t rl[3][3], rr[3][3];
      _proj_sym_to_full(rij[c_l], rl);
      _proj_sym_to_full(rij[c_r], rr);

      cs_real_t sp
        = _proj_wave_speed<3>(n, v, vel[c_l], rl, vel[c_r], rr);

      /* proj_tnti = 1: no exchange through a face between a turbulent
         and a non-turbulent cell (R_nn ratio below 1e-6) */
      if (tnti_mode == 1) {
        cs_real_t rnl = 0., rnr = 0.;
        for (int i = 0; i < 3; i++)
          for (int j = 0; j < 3; j++) {
            rnl += n[i]*rl[i][j]*n[j];
            rnr += n[i]*rr[i][j]*n[j];
          }
        if (cs::min(rnl, rnr) < 1.e-6*cs::max(rnl, rnr))
          sp = 0.;
      }

      /* proj_tnti = 2: at the edge of a turbulent region, k -> 0 and the
         numerical exchange of the face, of viscosity about sp d / 2 (d
         distance between the cell centres), exceeds the turbulent
         (Daly-Harlow) viscosity C_s k R_nn / eps of the less turbulent
         side: the wave speed is limited to it, with the weight
         1 - k_min / (k_max / 2), none where k exceeds half its maximum */
      else if (tnti_mode == 2 && sp > 0.) {
        cs_real_t rnl = 0., rnr = 0.;
        for (int i = 0; i < 3; i++)
          for (int j = 0; j < 3; j++) {
            rnl += n[i]*rl[i][j]*n[j];
            rnr += n[i]*rr[i][j]*n[j];
          }
        const cs_real_t kl = 0.5*(rl[0][0] + rl[1][1] + rl[2][2]);
        const cs_real_t kr = 0.5*(rr[0][0] + rr[1][1] + rr[2][2]);
        const cs_real_t nul = (eps[c_l] > 0.) ?
          csrij*kl/eps[c_l]*cs::max(rnl, 0.) : 0.;
        const cs_real_t nur = (eps[c_r] > 0.) ?
          csrij*kr/eps[c_r]*cs::max(rnr, 0.) : 0.;
        cs_real_t d = 0.;
        for (int i = 0; i < 3; i++)
          d += (cell_cen[c_r][i] - cell_cen[c_l][i])*n[i];
        const cs_real_t nu_num = 0.5*sp*cs::abs(d);
        cs_real_t phi = 1.;
        if (nu_num > 0.)
          phi = cs::min(1., cs::min(nul, nur)/nu_num);
        const cs_real_t a_w
          = cs::max(0., 1. - cs::min(kl, kr)/cs::max(k_lim, 1.e-30));
        sp *= 1. - a_w*(1. - phi);
      }
      i_speed[f_id] = sp;

      const cs_real_t s_f = sp*i_face_surf[f_id];
      if (c_l < n_cells)
        cs_dispatch_sum(&s_sum[c_l], s_f, i_sum_type);
      if (c_r < n_cells)
        cs_dispatch_sum(&s_sum[c_r], s_f, i_sum_type);
    });

    ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t f_id) {
      const cs_lnum_t c_id = b_face_cells[f_id];

      const cs_real_t n[3] = {b_face_u_normal[f_id][0],
                              b_face_u_normal[f_id][1],
                              b_face_u_normal[f_id][2]};
      const cs_real_t v = bmasfl[f_id]/(brom[f_id]*b_face_surf[f_id]);

      cs_real_t rl[3][3], u_ext[3], r_ext[3][3];
      _proj_sym_to_full(rij[c_id], rl);
      _proj_boundary_state(bc_type[f_id], n, b_shear[f_id],
                           vel[c_id], rij[c_id],
                           coefa_u[f_id], coefb_u[f_id],
                           coefa_r[f_id], coefb_r[f_id],
                           nullptr,
                           u_ext, r_ext);

      const cs_real_t sp
        = _proj_wave_speed<3>(n, v, vel[c_id], rl, u_ext, r_ext);
      b_speed[f_id] = sp;

      cs_dispatch_sum(&s_sum[c_id], sp*b_face_surf[f_id], b_sum_type);
    });

    ctx.wait();

    /* Ghost cells: the conservative scalar transfer uses both sides */
    if (halo != nullptr)
      cs_halo_sync(halo, ctx.use_gpu(), s_sum);

    /* Sub-step: dt_s sum_f |f| speed_f <= |K| in every cell, which keeps
       the waves inside the strips */

    cs_real_t r_max = 0.;
    for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++)
      r_max = cs::max(r_max, s_sum[c_id]/cell_vol[c_id]);
    cs_parall_max(1, CS_REAL_TYPE, &r_max);

    const cs_real_t t_rem = dt - t_done;
    const bool last_sub_step = !(r_max*t_rem > 1.);
    const cs_real_t dt_s = (last_sub_step) ? t_rem : t_rem/ceil(r_max*t_rem);

    /* Limited velocity slopes, with the face values of the velocity
       boundary conditions; at faces with an imposed shear stress, the slip
       of the face velocity is carried by the boundary strip, so that the
       slope uses the cell value there */

    if (is_log) {

      /* Slopes b = du/dPsi: minmod of the neighbour differences, the wall
         (u = 0 at Psi = 0) being a neighbour */
      /* sign of the candidates: 0 none yet, +-1 all of this sign,
         2 mixed signs or zero slope (b = 0) */
      cs_array<cs_real_t> b_min(3*n_cells_ext), b_max(3*n_cells_ext);
      cs_array<int> b_sgn(3*n_cells_ext);
      for (cs_lnum_t k = 0; k < 3*n_cells_ext; k++) {
        b_min[k] = HUGE_VAL;
        b_max[k] = 0.;
        b_sgn[k] = 0;
      }
      /* minmod, or harmonic mean of the extreme candidates (van Leer) */
      const int lim_type = cs_glob_turb_rans_model->proj_limiter;
      auto cand = [&](cs_lnum_t c, int i, cs_real_t sl) {
        const int sg = (sl > 0.) ? 1 : ((sl < 0.) ? -1 : 2);
        if (b_sgn[3*c + i] == 0)
          b_sgn[3*c + i] = sg;
        else if (b_sgn[3*c + i] != sg)
          b_sgn[3*c + i] = 2;
        b_min[3*c + i] = cs::min(b_min[3*c + i], cs::abs(sl));
        b_max[3*c + i] = cs::max(b_max[3*c + i], cs::abs(sl));
      };
      for (cs_lnum_t f_id = 0; f_id < n_i_faces; f_id++) {
        const cs_lnum_t c_l = i_face_cells[f_id][0];
        const cs_lnum_t c_r = i_face_cells[f_id][1];
        const cs_real_t dp = psi_c[c_r] - psi_c[c_l];
        if (!(cs::abs(dp) > 1.e-10*(1. + cs::abs(psi_c[c_l]))))
          continue;
        for (int i = 0; i < 3; i++) {
          const cs_real_t sl = (vel[c_r][i] - vel[c_l][i])/dp;
          if (c_l < n_cells) cand(c_l, i, sl);
          if (c_r < n_cells) cand(c_r, i, sl);
        }
      }
      /* Wall cells: slope of the wall law, b = u_c / Psi(y_c) (u = 0 at the
         wall), without limiter: the wall shear (kappa b)^2 and the
         production of the cell then follow the cell velocity as with the
         classical wall functions (a slope limited by the interior
         neighbour couples the wall shear to it, which is unstable) */
      cs_array<int> is_wc(n_cells_ext);
      for (cs_lnum_t c_id = 0; c_id < n_cells_ext; c_id++)
        is_wc[c_id] = 0;
      cs_array<cs_real_t> b_w(3*n_cells_ext);
      for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {
        if (bc_type[f_id] != CS_ROUGHWALL && bc_type[f_id] != CS_SMOOTHWALL)
          continue;
        const cs_lnum_t c = b_face_cells[f_id];
        const cs_real_t dp = psi_c[c] - b_psi[f_id];
        if (!(dp > 0.))
          continue;
        is_wc[c] = 1;
        for (int i = 0; i < 3; i++)
          b_w[3*c + i] = vel[c][i]/dp;
      }

      /* Gradient of the slope inside the cell (production), at the cell
         centre */
      cs_array<cs_real_t> b_c(3*n_cells_ext);
      for (cs_lnum_t c_id = 0; c_id < n_cells_ext; c_id++) {
        for (int i = 0; i < 3; i++) {
          const int sg = b_sgn[3*c_id + i];
          const cs_real_t b_lo = b_min[3*c_id + i];
          const cs_real_t b_hi = b_max[3*c_id + i];
          cs_real_t b = 0.;
          if (sg == 1 || sg == -1)
            b = (lim_type == 1 && b_lo > 0.) ?
              sg*2.*b_lo*b_hi/(b_lo + b_hi) : sg*b_lo;
          if (is_wc[c_id] == 1)
            b = b_w[3*c_id + i];
          b_c[3*c_id + i] = (c_id < n_cells) ? b : 0.;
          for (int j = 0; j < 3; j++)
            gu[9*c_id + 3*i + j] = b_c[3*c_id + i]*dpsi_c[c_id]*n_w[c_id][j];
        }
      }

      /* Well-balanced wall cells (proj_wall_balance): the production of
         the wall cell is carried by the wall face, as a tangential jump
         G = S t (x) n whose amplitude gives the production of the wall law,
           - R_nt S = P_w = eps_w - B_w = u*^3 phi_m / (kappa (y + z0)),
         u* = kappa |b_t| (wall shear), with the stresses of the cell: the
         source terms are balanced by a non-conservative wall contribution,
         as the friction in well-balanced shallow water schemes, and a cell
         shear stress larger than the wall one gets less production
         (the wall law sets the level of the stresses) */
      if (wall_bal) {
        const cs_real_t kappa = cs_turb_xkappa;
        for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
          if (is_wc[c_id] == 0)
            continue;
          const cs_real_t *nw = n_w[c_id];
          const cs_real_t bn =   b_c[3*c_id]*nw[0] + b_c[3*c_id+1]*nw[1]
                               + b_c[3*c_id+2]*nw[2];
          cs_real_t t[3];
          for (int i = 0; i < 3; i++)
            t[i] = b_c[3*c_id + i] - bn*nw[i];
          const cs_real_t tn = cs_math_3_norm(t);
          if (!(tn > 0.))
            continue;
          for (int i = 0; i < 3; i++)
            t[i] /= tn;
          cs_real_t r[3][3];
          _proj_sym_to_full(rij[c_id], r);
          cs_real_t r_nt = 0.;
          for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
              r_nt += nw[i]*r[i][j]*t[j];
          const cs_real_t u_s = kappa*tn;
          const cs_real_t p_w = u_s*u_s*u_s*dpsi_c[c_id]/kappa;
          const cs_real_t s_w = (-r_nt > 0.) ? p_w/(-r_nt) : 0.;
          for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
              gu[9*c_id + 3*i + j] = s_w*t[i]*nw[j];
        }
      }

      if (halo != nullptr)
        cs_halo_sync_var_strided(halo, CS_HALO_STANDARD, b_c.data(), 3);
      for (cs_lnum_t k = 0; k < 3*n_cells_ext; k++)
        b_lc[k] = b_c[k];

      /* Face states and wall shear (kappa b_t)^2 */
      for (cs_lnum_t f_id = 0; f_id < n_i_faces; f_id++) {
        const cs_lnum_t c_l = i_face_cells[f_id][0];
        const cs_lnum_t c_r = i_face_cells[f_id][1];
        for (int i = 0; i < 3; i++) {
          i_lu[6*f_id + i]
            = vel[c_l][i] + b_c[3*c_l + i]*(i_psi[f_id] - psi_c[c_l]);
          i_lu[6*f_id + 3 + i]
            = vel[c_r][i] + b_c[3*c_r + i]*(i_psi[f_id] - psi_c[c_r]);
        }
      }
      for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {
        const cs_lnum_t c = b_face_cells[f_id];
        for (int i = 0; i < 3; i++)
          b_lu[3*f_id + i] = vel[c][i] + b_c[3*c + i]*(b_psi[f_id] - psi_c[c]);
        const cs_real_t *nb = b_face_u_normal[f_id];
        const cs_real_t bn =   b_c[3*c]*nb[0] + b_c[3*c+1]*nb[1]
                             + b_c[3*c+2]*nb[2];
        cs_real_t bt[3];
        for (int i = 0; i < 3; i++)
          bt[i] = b_c[3*c + i] - bn*nb[i];
        const cs_real_t btn = cs_math_3_norm(bt);
        for (int i = 0; i < 3; i++)
          s_log[3*f_id + i] = cs_turb_xkappa*cs_turb_xkappa*btn*bt[i];
      }

      /* Algebraic equilibrium stresses of the wall law (proj_wall_balance):
         r_s, r_t, r_z, r_sz of the BFH equilibrium at the local Ri_f of the
         wall cell, level k = u*^2 / |r_sz| set by the wall shear; the cell
         stresses otherwise (unstable or no equilibrium) */
      if (b_rstar != nullptr) {
        const bool is_bfh
          = (cs_glob_turb_model->model == CS_TURB_RIJ_EPSILON_BFH);
        /* time-scale ratio of the thermal variance */
        cs_real_t r_th = 0.5;
        const cs_field_t *f_thm = cs_thermal_model_field();
        if (f_thm != nullptr) {
          const cs_field_t *f_tv = cs_field_get_variance(f_thm);
          if (f_tv != nullptr)
            r_th = f_tv->get_key_double("variance_dissipation");
        }
        for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {
          const cs_lnum_t c = b_face_cells[f_id];
          cs_real_t *rs = b_rstar + 6*f_id;
          cs_real_t *eq = b_eq + 7*f_id;
          eq[0] = 0.;
          for (int ij = 0; ij < 6; ij++)
            rs[ij] = rij[c][ij];
          if (   !is_bfh || dlmo < 0.
              || (bc_type[f_id] != CS_ROUGHWALL
                  && bc_type[f_id] != CS_SMOOTHWALL))
            continue;
          const cs_real_t *sl = s_log + 3*f_id;
          const cs_real_t u2 = cs_math_3_norm(sl);
          if (!(u2 > 0.))
            continue;
          const cs_real_t z0 = (b_rough != nullptr) ? b_rough[f_id] : 0.;
          const cs_real_t y = b_dist[f_id] + z0;
          const cs_real_t rif
            = (dlmo > 0.) ? y*dlmo/cs_mo_phim(y, dlmo) : 0.;
          cs_real_t st[6];
          if (!cs_turbulence_rij_bfh_equilibrium(rif, st) || !(st[4] < 0.))
            continue;
          cs_real_t t[3], nw[3], sp[3];
          for (int i = 0; i < 3; i++) {
            t[i] = sl[i]/u2;
            nw[i] = - b_face_u_normal[f_id][i];
          }
          cs_math_3_cross_product(nw, t, sp);
          const cs_real_t k = u2/(-st[4]);
          const int iv[6] = {0, 1, 2, 0, 1, 0}, jv[6] = {0, 1, 2, 1, 2, 2};
          for (int ij = 0; ij < 6; ij++) {
            const int i = iv[ij], j = jv[ij];
            rs[ij] = k*(  st[1]*t[i]*t[j] + st[2]*sp[i]*sp[j]
                        + st[3]*nw[i]*nw[j]
                        + st[4]*(t[i]*nw[j] + nw[i]*t[j]));
          }
          /* thermal part: C_B of the equilibrium, A_theta */
          const cs_real_t c_b
            = (cs_glob_turb_rans_model->bfh_cb_model == 1) ?
              cs_turb_crij3*st[0]/cs_turb_bfh_get_beta2_iso() : cs_turb_crij3;
          eq[0] = 1.;
          eq[1] = st[4];
          eq[2] = st[5];
          eq[3] = st[0];
          eq[4] = cs_turb_c1trit*(1. - rif) - st[0] + 0.5*c_b*rif;
          eq[5] = rif;
          eq[6] = r_th;
        }
      }
    }

    else if (is_muscl) {
      for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {
        const cs_lnum_t c_id = b_face_cells[f_id];
        const cs_real_t nb[3] = {b_face_u_normal[f_id][0],
                                 b_face_u_normal[f_id][1],
                                 b_face_u_normal[f_id][2]};
        const bool is_shear = _proj_shear_bc(bc_type[f_id], nb, coefb_u[f_id]);
        for (int i = 0; i < 3; i++) {
          b_u[3*f_id + i] = (is_shear) ? vel[c_id][i] : coefa_u[f_id][i];
          if (is_shear)
            continue;
          for (int j = 0; j < 3; j++)
            b_u[3*f_id + i] += coefb_u[f_id][i][j]*vel[c_id][j];
        }
      }
      _proj_muscl_slopes<3>((const cs_real_t *)vel, b_u.data(), i_speed,
                            b_speed, s_sum, gu, dc);
    }

    /* Velocity, Reynolds stresses and epsilon: strip means, accumulated
       with the weights |f| speed_f */

    ctx.parallel_for_i_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t f_id) {
      const cs_real_t sp = i_speed[f_id];
      if (!(sp > 0.))
        return;

      const cs_lnum_t c_l = i_face_cells[f_id][0];
      const cs_lnum_t c_r = i_face_cells[f_id][1];

      const cs_real_t n[3] = {i_face_u_normal[f_id][0],
                              i_face_u_normal[f_id][1],
                              i_face_u_normal[f_id][2]};
      const cs_real_t rho_f
        = weight[f_id]*crom[c_l] + (1. - weight[f_id])*crom[c_r];
      const cs_real_t v = imasfl[f_id]/(rho_f*i_face_surf[f_id]);
      const cs_real_t s_f = sp*i_face_surf[f_id];

      cs_real_t rl[3][3], rr[3][3];
      _proj_sym_to_full(rij[c_l], rl);
      _proj_sym_to_full(rij[c_r], rr);

      _proj_rp_t<3> rp;
      cs_real_t vl[3], vr[3];
      if (is_log) {
        for (int i = 0; i < 3; i++) {
          vl[i] = i_lu[6*f_id + i];
          vr[i] = i_lu[6*f_id + 3 + i];
        }
      }
      else {
        _proj_muscl_face<3>(vel[c_l], gu + 9*c_l, dc + 3*c_l, cell_cen[c_l],
                            i_face_cog[f_id], vl);
        _proj_muscl_face<3>(vel[c_r], gu + 9*c_r, dc + 3*c_r, cell_cen[c_r],
                            i_face_cog[f_id], vr);
      }

      _proj_solve<3>(n, v, vl, rl, vr, rr, rp);

      /* Velocity, conservative form (see the scalars): transfer of each
         side G = |K| s_f (strip mean - face state) / sum -/+ dt_s |f| F,
         F = v u + R n of the side; the half difference is exchanged, as
         rho u (weights rho_f / rho) */
      cs_real_t g_s[2][3], f_s[2][3];

      for (int side = 0; side < 2; side++) {
        const cs_lnum_t c_id = i_face_cells[f_id][side];

        /* Strip width in xi: thickness |K| speed_f / sum / dt_s */
        const cs_real_t w = cell_vol[c_id]*sp/(s_sum[c_id]*dt_s);
        const cs_real_t xa = (side == 0) ? -w : 0.;
        const cs_real_t xb = (side == 0) ? 0. : w;

        cs_real_t u_s[3], c_s[3][3], a_s[stride];
        _proj_strip_mean<3>(n, rp, xa, xb, u_s, c_s);

        {
          const cs_real_t *v_f = (side == 0) ? vl : vr;
          const cs_real_t (*r_c)[3] = (side == 0) ? rl : rr;
          const cs_real_t sgn = (side == 0) ? -1. : 1.;
          for (int i = 0; i < 3; i++) {
            f_s[side][i] =   v*v_f[i] + r_c[i][0]*n[0] + r_c[i][1]*n[1]
                           + r_c[i][2]*n[2];
            g_s[side][i] =   cell_vol[c_id]*s_f*(u_s[i] - v_f[i])/s_sum[c_id]
                           + sgn*dt_s*i_face_surf[f_id]*f_s[side][i];
          }
        }
        if (c_id >= n_cells)
          continue;

        for (int i = 0; i < 3; i++)
          a_s[i] = s_f*u_s[i];
        a_s[3] = s_f*c_s[0][0];
        a_s[4] = s_f*c_s[1][1];
        a_s[5] = s_f*c_s[2][2];
        a_s[6] = s_f*0.5*(c_s[0][1] + c_s[1][0]);
        a_s[7] = s_f*0.5*(c_s[1][2] + c_s[2][1]);
        a_s[8] = s_f*0.5*(c_s[0][2] + c_s[2][0]);
        a_s[9] = s_f*_proj_strip_mean_contact(v, xa, xb,
                                              w_c[c_l], w_c[c_r]);
        a_s[10] = s_f*_proj_strip_mean_contact(v, xa, xb,
                                               kc_c[c_l], kc_c[c_r]);

        cs_dispatch_sum<stride>(&acc[stride*c_id], a_s, i_sum_type);

        /* Exact production of the waves of the strip */
        cs_real_t pw[3][3], p_s[6];
        _proj_strip_production<3>(n, rp, xa, xb, pw);
        const cs_real_t c_p = -dt_s*i_face_surf[f_id]/cell_vol[c_id];
        p_s[0] = c_p*pw[0][0];
        p_s[1] = c_p*pw[1][1];
        p_s[2] = c_p*pw[2][2];
        p_s[3] = c_p*pw[0][1];
        p_s[4] = c_p*pw[1][2];
        p_s[5] = c_p*pw[0][2];
        cs_dispatch_sum<6>(p_acc[c_id], p_s, i_sum_type);
      }

      cs_real_t d_l[3], d_r[3];
      for (int i = 0; i < 3; i++) {
        const cs_real_t t_x = 0.5*(g_s[0][i] - g_s[1][i]);
        d_l[i] = (  t_x*rho_f/crom[c_l]
                  + dt_s*i_face_surf[f_id]*f_s[0][i])/cell_vol[c_l];
        d_r[i] = (- t_x*rho_f/crom[c_r]
                  - dt_s*i_face_surf[f_id]*f_s[1][i])/cell_vol[c_r];
      }
      if (c_l < n_cells)
        cs_dispatch_sum<3>(d_vel + 3*c_l, d_l, i_sum_type);
      if (c_r < n_cells)
        cs_dispatch_sum<3>(d_vel + 3*c_r, d_r, i_sum_type);
    });

    const cs_real_t *b_rs = b_rstar;
    ctx.parallel_for_b_faces(m, [=] CS_F_HOST_DEVICE (cs_lnum_t f_id) {
      const cs_real_t sp = b_speed[f_id];
      if (!(sp > 0.))
        return;

      const cs_lnum_t c_id = b_face_cells[f_id];

      const cs_real_t n[3] = {b_face_u_normal[f_id][0],
                              b_face_u_normal[f_id][1],
                              b_face_u_normal[f_id][2]};
      const cs_real_t v = bmasfl[f_id]/(brom[f_id]*b_face_surf[f_id]);
      const cs_real_t s_f = sp*b_face_surf[f_id];
      const cs_real_t w = cell_vol[c_id]*sp/(s_sum[c_id]*dt_s);

      cs_real_t vl[3];
      if (is_log) {
        for (int i = 0; i < 3; i++)
          vl[i] = b_lu[3*f_id + i];
      }
      else
        _proj_muscl_face<3>(vel[c_id], gu + 9*c_id, dc + 3*c_id,
                            cell_cen[c_id], b_face_cog[f_id], vl);

      cs_real_t shear_f[3] = {b_shear[f_id][0], b_shear[f_id][1],
                              b_shear[f_id][2]};
      if (is_log && (   bc_type[f_id] == CS_ROUGHWALL
                     || bc_type[f_id] == CS_SMOOTHWALL)) {
        for (int i = 0; i < 3; i++)
          shear_f[i] = s_log[3*f_id + i];
      }

      cs_real_t rl[3][3], u_ext[3], r_ext[3][3];
      _proj_sym_to_full(rij[c_id], rl);
      _proj_boundary_state(bc_type[f_id], n, shear_f,
                           vl, rij[c_id],
                           coefa_u[f_id], coefb_u[f_id],
                           coefa_r[f_id], coefb_r[f_id],
                           (b_rs != nullptr) ? b_rs + 6*f_id : nullptr,
                           u_ext, r_ext);

      /* k tau and k of the exterior state */
      cs_real_t w_ext = w_c[c_id], kc_ext = kc_c[c_id];
      if (   bc_type[f_id] != CS_SYMMETRY
          && bc_type[f_id] != CS_SMOOTHWALL
          && bc_type[f_id] != CS_ROUGHWALL) {
        const cs_real_t k_ext
          = 0.5*(r_ext[0][0] + r_ext[1][1] + r_ext[2][2]);
        const cs_real_t e_ext = coefa_e[f_id] + coefb_e[f_id]*eps[c_id];
        const bool has_tau = (k_ext > 0. && e_ext > 0.);
        w_ext = (has_tau) ? k_ext*k_ext/e_ext : 0.;
        kc_ext = (has_tau) ? k_ext : 0.;
      }

      _proj_rp_t<3> rp;
      _proj_solve<3>(n, v, vl, rl, u_ext, r_ext, rp);

      cs_real_t u_s[3], c_s[3][3], a_s[stride];
      _proj_strip_mean<3>(n, rp, -w, 0., u_s, c_s);

      /* Velocity, conservative form: without normal velocity, the face is
         the contact and its flux that of the intermediate state,
         C n = s^2 n + s c2, s = sqrt(C_nn) (imposed shear exactly) */
      {
        cs_real_t d_b[3];
        const cs_real_t s_i = rp.a_s/sqrt(2.);
        for (int i = 0; i < 3; i++) {
          const cs_real_t f_c =   v*vl[i] + rl[i][0]*n[0] + rl[i][1]*n[1]
                                + rl[i][2]*n[2];
          cs_real_t t_x =   cell_vol[c_id]*s_f*(u_s[i] - vl[i])/s_sum[c_id]
                          - dt_s*b_face_surf[f_id]*f_c;
          if (!(cs::abs(v) > 0.))
            t_x = - dt_s*b_face_surf[f_id]*(s_i*s_i*n[i] + s_i*rp.c2[i]);
          d_b[i] = (  t_x*brom[f_id]/crom[c_id]
                    + dt_s*b_face_surf[f_id]*f_c)/cell_vol[c_id];
        }
        cs_dispatch_sum<3>(d_vel + 3*c_id, d_b, b_sum_type);
      }

      /* Exact production of the waves of the strip */
      {
        cs_real_t pw[3][3], p_s[6];
        _proj_strip_production<3>(n, rp, -w, 0., pw);
        const cs_real_t c_p = -dt_s*b_face_surf[f_id]/cell_vol[c_id];
        p_s[0] = c_p*pw[0][0];
        p_s[1] = c_p*pw[1][1];
        p_s[2] = c_p*pw[2][2];
        p_s[3] = c_p*pw[0][1];
        p_s[4] = c_p*pw[1][2];
        p_s[5] = c_p*pw[0][2];
        cs_dispatch_sum<6>(p_acc[c_id], p_s, b_sum_type);
      }

      /* Imposed shear stress: the wall strip is stored, its production is
         set after the cell update (wall production) */
      if (_proj_shear_bc(bc_type[f_id], n, coefb_u[f_id])) {
        b_cs[6*f_id + 0] = c_s[0][0];
        b_cs[6*f_id + 1] = c_s[1][1];
        b_cs[6*f_id + 2] = c_s[2][2];
        b_cs[6*f_id + 3] = 0.5*(c_s[0][1] + c_s[1][0]);
        b_cs[6*f_id + 4] = 0.5*(c_s[1][2] + c_s[2][1]);
        b_cs[6*f_id + 5] = 0.5*(c_s[0][2] + c_s[2][0]);
        b_sf[f_id] = s_f;
      }

      for (int i = 0; i < 3; i++)
        a_s[i] = s_f*u_s[i];
      a_s[3] = s_f*c_s[0][0];
      a_s[4] = s_f*c_s[1][1];
      a_s[5] = s_f*c_s[2][2];
      a_s[6] = s_f*0.5*(c_s[0][1] + c_s[1][0]);
      a_s[7] = s_f*0.5*(c_s[1][2] + c_s[2][1]);
      a_s[8] = s_f*0.5*(c_s[0][2] + c_s[2][0]);
      a_s[9] = s_f*_proj_strip_mean_contact(v, -w, 0., w_c[c_id], w_ext);
      a_s[10] = s_f*_proj_strip_mean_contact(v, -w, 0., kc_c[c_id], kc_ext);

      cs_dispatch_sum<stride>(&acc[stride*c_id], a_s, b_sum_type);
    });

    ctx.wait();

    /* Scalars with a DFM turbulent flux, one after the other, from the
       velocity and Reynolds stresses at the beginning of the sub-step */

    _proj_log_t lg_s = {y_c, (const cs_real_3_t *)n_w, i_lu, b_lu, s_log,
                        (wall_bal && is_log) ? b_rstar : nullptr,
                        (wall_bal && is_log) ? b_eq : nullptr,
                        is_mo, dlmo};
    for (int s_id = 0; s_id < n_dfm; s_id++)
      _proj_scalar_sub_step(cs_field_by_id(dfm_ids[s_id]),
                            vel, rij, i_speed, b_speed, s_sum,
                            (is_muscl) ? gu : nullptr, dc,
                            (is_log) ? &lg_s : nullptr,
                            (const cs_real_6_t *)r_n,
                            (const cs_real_3_t *)(s_qn + 3*s_id*n_cells_ext),
                            dt_s,
                            (cs_real_3_t *)(s_qc + 3*s_id*n_cells_ext),
                            s_vc + s_id*n_cells_ext,
                            acc_s, d_th);

    /* New cell states: convex combination of the strip states; then
       eps = (k / tau) (k / k_m)^(C_eps1 - 1) with the new cell k: the time
       scale tau is averaged with the weights k of the states, so that a
       state without turbulence (k -> 0) does not contribute its
       undetermined time scale, and the production of k from the mean k_m
       of the states gives the production C_eps1 P eps / k of eps */

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      if (!(s_sum[c_id] > 0.))
        return;

      const cs_real_t inv_s = 1./s_sum[c_id];
      const cs_real_t *a_c = acc + stride*c_id;

      /* Velocity: conservative increment (the mean of the strip states
         minus the bias of the face states when the strips hold the whole
         fans) */
      for (int i = 0; i < 3; i++)
        vel[c_id][i] += d_vel[3*c_id + i];
      for (int ij = 0; ij < 6; ij++)
        rij[c_id][ij] = a_c[3 + ij]*inv_s;

      const cs_real_t kk = 0.5*(rij[c_id][0] + rij[c_id][1] + rij[c_id][2]);
      if (kk > 0. && a_c[9] > 0. && a_c[10] > 0.)
        eps[c_id] =   kk*a_c[10]/a_c[9]
                    * pow(kk/(a_c[10]*inv_s), ce1 - 1.);

      /* Second order: production by the velocity slope inside the cell,
         congruence R -> A R A^t with A = I - dt G (realisable), and eps
         following k with the exponent C_eps1 */
      if (is_muscl) {
        const cs_real_t *g = gu + 9*c_id;
        cs_real_t r[3][3], ar[3][3], a[3][3];
        _proj_sym_to_full(rij[c_id], r);
        for (int i = 0; i < 3; i++) {
          for (int j = 0; j < 3; j++)
            a[i][j] = ((i == j) ? 1. : 0.) - dt_s*g[3*i + j];
        }
        for (int i = 0; i < 3; i++) {
          for (int j = 0; j < 3; j++)
            ar[i][j] = a[i][0]*r[0][j] + a[i][1]*r[1][j] + a[i][2]*r[2][j];
        }
        /* increment of the congruence minus -dt_s (G R^n + R^n G^t) */
        cs_real_t r0[3][3], gr0[3][3];
        _proj_sym_to_full(r_n[c_id], r0);
        for (int i = 0; i < 3; i++) {
          for (int j = 0; j < 3; j++)
            gr0[i][j] =   g[3*i]*r0[0][j] + g[3*i + 1]*r0[1][j]
                        + g[3*i + 2]*r0[2][j];
        }
        const int ii[6] = {0, 1, 2, 0, 1, 0};
        const int jj[6] = {0, 1, 2, 1, 2, 2};
        for (int ij = 0; ij < 6; ij++) {
          const int i = ii[ij], j = jj[ij];
          r_quad[c_id][ij] += dt_s*(gr0[i][j] + gr0[j][i]) - r[i][j];
          p_acc[c_id][ij] -= dt_s*(gr0[i][j] + gr0[j][i]);
        }
        for (int i = 0; i < 3; i++) {
          for (int j = 0; j < 3; j++)
            r[i][j] = ar[i][0]*a[j][0] + ar[i][1]*a[j][1] + ar[i][2]*a[j][2];
        }
        for (int ij = 0; ij < 6; ij++)
          r_quad[c_id][ij] += r[ii[ij]][jj[ij]];
        rij[c_id][0] = r[0][0];
        rij[c_id][1] = r[1][1];
        rij[c_id][2] = r[2][2];
        rij[c_id][3] = r[0][1];
        rij[c_id][4] = r[1][2];
        rij[c_id][5] = r[0][2];
        const cs_real_t k1 = 0.5*(r[0][0] + r[1][1] + r[2][2]);
        if (kk > 0. && k1 > 0.)
          eps[c_id] *= pow(k1/kk, ce1);
      }
    });
    ctx.wait();

    /* Wall production: in a cell with a wall strip, the production of k over
       the sub-step must equal eps_w dt_s (P = eps_w in the wall cell, as
       cofimp with the classical schemes). The wall strip C is transformed by
       the congruence A C A^t, A = I + x t (x) n, t the direction of the wall
       shear (C_tn >= 0); it adds alpha (x C_tn + x^2 C_nn / 2) to k, alpha
       being the weight of the strip, and x = (u_l - u_F) / w gives the
       interface velocity u_F of the production. No production is removed
       (x = 0 when the strips already produce more than eps_w dt_s) */

    for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {
      if (is_log || !(b_sf[f_id] > 0.))
        continue;
      const cs_lnum_t c_id = b_face_cells[f_id];
      if (!(s_sum[c_id] > 0.))
        continue;

      if (b_ustar == nullptr)
        continue;
      const cs_real_t z_w
        = b_dist[f_id] + ((b_rough != nullptr) ? b_rough[f_id] : 0.);
      const cs_real_t phim = (is_mo) ? cs_mo_phim(z_w, dlmo) : 1.;
      const cs_real_t eps_w =   cs_math_pow3(b_ustar[f_id])*phim
                              / (cs_turb_xkappa*z_w);

      const cs_real_t k_1
        = 0.5*(rij[c_id][0] + rij[c_id][1] + rij[c_id][2]);
      const cs_real_t dk = eps_w*dt_s - (k_1 - k_0[c_id]);
      if (!(dk > 0.))
        continue;

      const cs_real_t n[3] = {b_face_u_normal[f_id][0],
                              b_face_u_normal[f_id][1],
                              b_face_u_normal[f_id][2]};
      cs_real_t c[3][3], cn[3];
      _proj_sym_to_full(b_cs + 6*f_id, c);
      for (int i = 0; i < 3; i++)
        cn[i] = c[i][0]*n[0] + c[i][1]*n[1] + c[i][2]*n[2];
      const cs_real_t cnn = cn[0]*n[0] + cn[1]*n[1] + cn[2]*n[2];
      cs_real_t t[3] = {cn[0] - cnn*n[0], cn[1] - cnn*n[1], cn[2] - cnn*n[2]};
      const cs_real_t ctn = sqrt(t[0]*t[0] + t[1]*t[1] + t[2]*t[2]);
      if (!(ctn > 0.))
        continue;
      for (int i = 0; i < 3; i++)
        t[i] /= ctn;

      const cs_real_t alpha = b_sf[f_id]/s_sum[c_id];
      const cs_real_t q = dk/alpha;
      const cs_real_t x = (cnn > 0.) ?
        (sqrt(ctn*ctn + 2.*cnn*q) - ctn)/cnn : q/ctn;

      cs_real_t a[3][3], ac[3][3], cac[3][3];
      for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++)
          a[i][j] = ((i == j) ? 1. : 0.) + x*t[i]*n[j];
      }
      for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++)
          ac[i][j] = a[i][0]*c[0][j] + a[i][1]*c[1][j] + a[i][2]*c[2][j];
      }
      for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++)
          cac[i][j] = ac[i][0]*a[j][0] + ac[i][1]*a[j][1] + ac[i][2]*a[j][2];
      }

      rij[c_id][0] += alpha*(cac[0][0] - c[0][0]);
      rij[c_id][1] += alpha*(cac[1][1] - c[1][1]);
      rij[c_id][2] += alpha*(cac[2][2] - c[2][2]);
      rij[c_id][3] += alpha*(cac[0][1] - c[0][1]);
      rij[c_id][4] += alpha*(cac[1][2] - c[1][2]);
      rij[c_id][5] += alpha*(cac[0][2] - c[0][2]);

      /* eps follows k with the exponent C_eps1 */
      const cs_real_t k_2
        = 0.5*(rij[c_id][0] + rij[c_id][1] + rij[c_id][2]);
      if (k_1 > 0. && k_2 > 0.)
        eps[c_id] *= pow(k_2/k_1, ce1);
    }

    t_done = (last_sub_step) ? dt : t_done + dt_s;
    n_sub_steps += 1;

  }

  if (t_done < dt)
    bft_error(__FILE__, __LINE__, 0,
              _("%s: the projection needs more than %d sub-steps\n"
                "to cover the time step."),
              __func__, _N_SUB_STEPS_MAX);

  /* Frozen in-cell rate: the congruence increments beyond
     dt_s (G R^n + R^n G^t) are removed */
  if (cs_glob_turb_rans_model->proj_frozen_rate == 1) {
    for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
      for (int ij = 0; ij < 6; ij++)
        rij[c_id][ij] -= r_quad[c_id][ij];
    }
    for (int s_id = 0; s_id < n_dfm; s_id++) {
      cs_field_t *p_th, *p_tv, *p_ut;
      _proj_scalar_fields(cs_field_by_id(dfm_ids[s_id]), &p_th, &p_tv,
                          &p_ut);
      const cs_real_t *qc = s_qc + 3*s_id*n_cells_ext;
      const cs_real_t *vc = s_vc + s_id*n_cells_ext;
      for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
        for (int i = 0; i < 3; i++)
          p_ut->val[3*c_id + i] -= qc[3*c_id + i];
        p_tv->val[c_id] -= vc[c_id];
      }
    }
  }
  /* Exact production per unit time */
  {
    cs_field_t *f_p = cs_field_by_name_try("algo:proj_rij_production");
    if (f_p != nullptr) {
      cs_real_6_t *p_f = (cs_real_6_t *)f_p->val;
      for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++)
        for (int ij = 0; ij < 6; ij++)
          p_f[c_id][ij] = p_acc[c_id][ij]/dt;
    }
  }
  CS_FREE(p_acc);
  CS_FREE(r_quad);
  CS_FREE(r_n);
  CS_FREE(s_qn);
  CS_FREE(s_qc);
  CS_FREE(s_vc);

  CS_FREE(w_c);
  CS_FREE(kc_c);
  CS_FREE(i_speed);
  CS_FREE(b_speed);
  CS_FREE(s_sum);
  CS_FREE(acc);
  CS_FREE(acc_s);
  CS_FREE(d_vel);
  CS_FREE(d_th);
  CS_FREE(b_cs);
  CS_FREE(b_sf);
  CS_FREE(y_c);
  CS_FREE(dpsi_c);
  CS_FREE(n_w);
  CS_FREE(i_psi);
  CS_FREE(b_psi);
  CS_FREE(i_lu);
  CS_FREE(b_lu);
  CS_FREE(s_log);
  CS_FREE(b_rstar);
  CS_FREE(b_eq);
  CS_FREE(psi_c);
  CS_FREE(b_lc);
  CS_FREE(k_0);
  CS_FREE(e_0);

  return n_sub_steps;
}

/*! (end of DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*============================================================================
 * Public function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Project the mean velocity, the Reynolds stresses and the
 *        dissipation rate (and the scalars with a DFM turbulent flux, their
 *        variances and their turbulent fluxes) over one time step of the
 *        convective subsystem.
 *
 * The projected states are stored in the cell fields
 * "algo:proj_velocity", "algo:proj_rij", "algo:proj_epsilon" and, for each
 * DFM scalar, "algo:proj_<scalar>", "algo:proj_<scalar>_variance" and
 * "algo:proj_<scalar>_turbulent_flux" (created in cs_setup.cpp when
 * rij_discretization_scheme == CS_RIJ_SCHEME_GODUNOV_PROJECTION). They are
 * computed once per time step, from the fields at the beginning of the time
 * step; further calls in the same time step return immediately.
 *
 * The convective subsystem gathers the convection by the mass flux of the
 * mean velocity, of the scalars, of the second moments and of epsilon, the
 * divergence of the second moments in the mean equations, the production
 * of the second moments by the mean gradients and the production of
 * epsilon. The Riemann problem of each face is solved exactly with the
 * jump relation J_T; its solution is averaged over one strip in each
 * adjacent cell, whose thickness is proportional to the largest wave speed
 * of the face, and the new cell state is the convex combination of the
 * strip states. The projection is sub-cycled when the time step exceeds
 * the Courant condition of the strips. The covariances between different
 * scalars are not transported; they do not enter the projection of the
 * other components.
 */
/*----------------------------------------------------------------------------*/
/*!
 * \brief Whether the scalars with a DFM turbulent flux are projected with
 *        the Reynolds stresses (otherwise they keep their standard
 *        transport, production and convection terms), set by
 *        proj_scalars.
 *
 * \return  true if the DFM scalars are projected
 */
/*----------------------------------------------------------------------------*/

bool
cs_turbulence_rij_projection_scalars(void)
{
  if (   cs_glob_turb_rans_model->rij_discretization_scheme
      != CS_RIJ_SCHEME_GODUNOV_PROJECTION)
    return false;
  return (cs_glob_turb_rans_model->proj_scalars == 1);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Well-balanced wall-normal gradient of the velocity or of a scalar
 *        near rough walls, consistent with the log-law reconstruction of the
 *        projection.
 *
 * In the wall-normal coordinate Psi(y) of the Monin-Obukhov law
 * (Psi = psi_m(y + z0, z0, L) for the velocity, psi_h(y + z0t, z0t, L)
 * for a scalar, Psi = 0 at the wall), the value is reconstructed as
 * a = a_c + b (Psi(y) - Psi(y_c)). The slope b is the least-squares fit
 * of the neighbour differences, b = sum (a_j - a_i) dPsi / sum dPsi^2,
 * dPsi = Psi_j - Psi_i, exact for a profile linear in Psi and without
 * limiter (a limited slope in a production term feeds back on the
 * fluxes and builds up jumps); in the wall cells,
 * it is the wall-law slope b = (a_c - a_w) / Psi(y_c), a_w being 0 for the
 * velocity and the wall value of the scalar (Dirichlet). The wall-normal
 * component of the gradient is replaced by b Psi'(y_c), so that the
 * productions using this gradient are those of the equilibrium profile.
 * Only active with the Godunov-type projection, rough walls and the wall
 * distance, and with proj_wb_gradient = 1.
 *
 * \param[in]       f     field (velocity or scalar)
 * \param[in]       dim   1 (scalar) or 3 (velocity)
 * \param[in]       val   cell values (with ghosts), dim per cell
 * \param[in, out]  grad  gradient, dim x 3 per cell
 *
 * \return  true if the gradient was modified
 */
/*----------------------------------------------------------------------------*/

static bool
_wb_gradient(const cs_field_t  *f,
             int                dim,
             const cs_real_t    val[],
             bool               wall_only,
             cs_real_t          grad[],
             cs_real_t          psi_out[] = nullptr,
             cs_real_t          b_out[] = nullptr,
             cs_real_t          psi_f_out[] = nullptr);

bool
cs_turbulence_rij_projection_wb_gradient(const cs_field_t  *f,
                                         int                dim,
                                         const cs_real_t    val[],
                                         cs_real_t          grad[])
{
  if (   cs_glob_turb_rans_model->rij_discretization_scheme
      != CS_RIJ_SCHEME_GODUNOV_PROJECTION)
    return false;
  const cs_turb_rans_model_t *rm = cs_glob_turb_rans_model;
  if (   rm->proj_wb_gradient != 1 || rm->proj_log_reconstruction != 1
      || rm->proj_order == 1)
    return false;
  return _wb_gradient(f, dim, val, false, grad);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Wall-cell gradient of the velocity or of a scalar near rough
 *        Monin-Obukhov walls, for the classical schemes: in the wall cells,
 *        the wall-normal component of the gradient used by the productions
 *        is the wall-law slope (a_c - a_w) Psi'(y_c) / Psi(y_c) (Psi_m or
 *        Psi_h, a_w = 0 for the velocity), which only depends on the
 *        cell value and is exact at equilibrium; the other cells keep their
 *        gradient. With a face-interpolated turbulent flux, a wall cell out
 *        of its local equilibrium would otherwise feed an undamped odd-even
 *        mode of the flux and of the scalar. The cells of the other
 *        boundaries (except symmetries) take the least-squares slope of
 *        their interior neighbours. Set by wall_cell_grad.
 *
 * \param[in]       f     field (velocity or scalar)
 * \param[in]       dim   1 (scalar) or 3 (velocity)
 * \param[in]       val   cell values (with ghosts)
 * \param[in, out]  grad  gradient, dim x 3 per cell
 *
 * \return  true if the gradient was modified
 */
/*----------------------------------------------------------------------------*/

bool
cs_turbulence_rij_wall_cell_gradient(const cs_field_t  *f,
                                     int                dim,
                                     const cs_real_t    val[],
                                     cs_real_t          grad[])
{
  if (   cs_glob_turb_rans_model->rij_discretization_scheme
      == CS_RIJ_SCHEME_GODUNOV_PROJECTION)
    return false;
  const int wcg = cs_glob_turb_rans_model->wall_cell_grad;
  if (wcg == 0)
    return false;
  /* wall_cell_grad = 2: slope in Psi in all cells */
  const bool wall_only = (wcg != 2);
  return _wb_gradient(f, dim, val, wall_only, grad);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Monin-Obukhov coordinate Psi_h of the cells and least-squares
 *        slopes b = d a / d Psi_h of a scalar (wall-law slope in the wall
 *        cells), near rough Monin-Obukhov walls.
 *
 * \param[in]   f      scalar field
 * \param[in]   val    cell values (with ghosts)
 * \param[out]  psi_c  Psi_h of the cells (with ghosts)
 * \param[out]  b_c    slopes (with ghosts)
 * \param[out]  psi_f  Psi_h of the interior faces, or nullptr
 *
 * \return  true if available (rough walls, wall distance)
 */
/*----------------------------------------------------------------------------*/

bool
cs_turbulence_rij_wb_psi_slopes(const cs_field_t  *f,
                                const cs_real_t    val[],
                                cs_real_t          psi_c[],
                                cs_real_t          b_c[],
                                cs_real_t          psi_f[])
{
  return _wb_gradient(f, 1, val, false, nullptr, psi_c, b_c, psi_f);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Well-balanced gradient (see
 *        cs_turbulence_rij_projection_wb_gradient), in all cells or in the
 *        wall cells only.
 */
/*----------------------------------------------------------------------------*/

static bool
_wb_gradient(const cs_field_t  *f,
             int                dim,
             const cs_real_t    val[],
             bool               wall_only,
             cs_real_t          grad[],
             cs_real_t          psi_out[],
             cs_real_t          b_out[],
             cs_real_t          psi_f_out[])
{
  const cs_field_t *f_y = cs_field_by_name_try("wall_distance");
  if (f_y == nullptr || !(dim == 1 || dim == 3))
    return false;

  const cs_mesh_t *m = cs_glob_mesh;
  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;
  const cs_lnum_t n_i_faces = m->n_i_faces;
  const cs_lnum_t n_b_faces = m->n_b_faces;
  const cs_lnum_2_t *i_face_cells = m->i_face_cells;
  const cs_lnum_t *b_face_cells = m->b_face_cells;
  const int *bc_type = cs_glob_bc_type;

  /* Roughness lengths of the rough walls (mean) */
  const cs_field_t *f_r = cs_field_by_name_try("boundary_roughness");
  if (dim == 1) {
    const cs_field_t *f_rt = cs_field_by_name_try("boundary_thermal_roughness");
    if (f_rt != nullptr)
      f_r = f_rt;
  }
  if (f_r == nullptr)
    return false;
  cs_real_t z0_s[2] = {0., 0.};
  for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {
    if (bc_type[f_id] == CS_ROUGHWALL) {
      z0_s[0] += f_r->val[f_id];
      z0_s[1] += 1.;
    }
  }
  cs_parall_sum(2, CS_REAL_TYPE, z0_s);
  if (!(z0_s[1] > 0.) || !(z0_s[0] > 0.))
    return false;
  const cs_real_t z0 = z0_s[0]/z0_s[1];

  const bool is_mo =    cs_glob_physical_model_flag[CS_ATMOSPHERIC] >= 0
                     &&    cs_glob_wall_functions->iwalfs
                        == CS_WALL_F_S_MONIN_OBUKHOV;
  const cs_real_t dlmo = (is_mo) ? cs_glob_atmo_option->meteo_dlmo : 0.;
  const cs_real_t prt = (dim == 1) ?
    f->get_key_double("turbulent_schmidt") : 1.;

  auto psi = [&](cs_real_t y) {
    if (!is_mo)
      return ((dim == 1) ? prt : 1.) * log((y + z0)/z0);
    return (dim == 1) ? cs_mo_psih(y + z0, z0, dlmo, prt)
                      : cs_mo_psim(y + z0, z0, dlmo);
  };
  auto dpsi = [&](cs_real_t y) {
    const cs_real_t z = y + z0;
    if (!is_mo)
      return ((dim == 1) ? prt : 1.)/z;
    return ((dim == 1) ? cs_mo_phih(z, dlmo, prt) : cs_mo_phim(z, dlmo))/z;
  };

  /* Wall-normal direction and Psi at the cell centres */
  cs_array<cs_real_t> g_y(3*n_cells_ext), psi_c(n_cells_ext);
  cs_array<cs_real_t> y_w(n_cells_ext);
  cs_field_gradient_scalar(f_y, false, 1, (cs_real_3_t *)g_y.data());
  _proj_wall_distance(f_y, y_w.data());
  for (cs_lnum_t c_id = 0; c_id < n_cells_ext; c_id++) {
    cs_real_t *n = g_y.data() + 3*c_id;
    const cs_real_t nn = cs_math_3_norm(n);
    for (int j = 0; j < 3; j++)
      n[j] = (nn > 0.) ? n[j]/nn : 0.;
    psi_c[c_id] = psi(y_w[c_id]);
  }

  /* Least-squares slopes in Psi */
  cs_array<cs_real_t> s_ap(dim*n_cells_ext), s_pp(n_cells_ext);
  s_ap.zero();
  s_pp.zero();
  for (cs_lnum_t f_id = 0; f_id < n_i_faces; f_id++) {
    const cs_lnum_t c_l = i_face_cells[f_id][0];
    const cs_lnum_t c_r = i_face_cells[f_id][1];
    const cs_real_t dp = psi_c[c_r] - psi_c[c_l];
    s_pp[c_l] += dp*dp;
    s_pp[c_r] += dp*dp;
    for (int i = 0; i < dim; i++) {
      const cs_real_t da = (val[dim*c_r + i] - val[dim*c_l + i])*dp;
      s_ap[dim*c_l + i] += da;
      s_ap[dim*c_r + i] += da;
    }
  }

  cs_array<cs_real_t> b_c(dim*n_cells_ext);
  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
    for (int i = 0; i < dim; i++)
      b_c[dim*c_id + i] = (s_pp[c_id] > 0.) ?
        s_ap[dim*c_id + i]/s_pp[c_id] : 0.;
  }

  /* Wall cells: wall-law slope, without limiter */
  const cs_real_t *af = (dim == 1) ? f->bc_coeffs->af : nullptr;
  const cs_real_t *bf = (dim == 1) ? f->bc_coeffs->bf : nullptr;

  /* Imposed turbulent flux of a scalar (Dirichlet on u'a', zero diffusive
     flux on a): wall-law slope giving that flux, b = q / (kappa u*) */
  const cs_field_t *f_ua = (dim == 1) ?
    cs_field_by_composite_name_try(f->name, "turbulent_flux") : nullptr;
  const cs_field_t *f_rij = CS_F_(rij);
  const int *ua_icodcl = (f_ua != nullptr && f_rij != nullptr) ?
    f_ua->bc_coeffs->icodcl : nullptr;
  const cs_nreal_3_t *b_face_u_normal
    = cs_glob_mesh_quantities->b_face_u_normal;

  for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {
    if (bc_type[f_id] != CS_ROUGHWALL && bc_type[f_id] != CS_SMOOTHWALL)
      continue;
    const cs_lnum_t c = b_face_cells[f_id];
    if (!(psi_c[c] > 0.))
      continue;
    if (dim == 3) {
      for (int i = 0; i < 3; i++)
        b_c[3*c + i] = val[3*c + i]/psi_c[c];
    }
    else {
      /* wall value with a zero diffusive flux af + bf a_w, or face value
         of the gradient coefficients when the flux is carried by the
         projection */
      const cs_real_t *a_g = f->bc_coeffs->a;
      const cs_real_t *b_g = f->bc_coeffs->b;
      if (   ua_icodcl != nullptr && ua_icodcl[f_id] == 1
          && f->bc_coeffs->icodcl != nullptr
          && cs::abs(f->bc_coeffs->icodcl[f_id]) == 3) {
        const cs_real_t *ua_w = f_ua->bc_coeffs->rcodcl1;
        cs_real_t q_imp = 0.;
        for (int j = 0; j < 3; j++)
          q_imp += ua_w[j*n_b_faces + f_id]*b_face_u_normal[f_id][j];
        /* friction velocity of the wall cell, |R n - (n.R.n) n| = u*^2 */
        const cs_real_t *r = f_rij->val + 6*c;
        const cs_nreal_t *nw = b_face_u_normal[f_id];
        const cs_real_t rn[3] = {r[0]*nw[0] + r[3]*nw[1] + r[5]*nw[2],
                                 r[3]*nw[0] + r[1]*nw[1] + r[4]*nw[2],
                                 r[5]*nw[0] + r[4]*nw[1] + r[2]*nw[2]};
        const cs_real_t r_nn = cs_math_3_dot_product(rn, nw);
        cs_real_t tw[3];
        for (int j = 0; j < 3; j++)
          tw[j] = rn[j] - r_nn*nw[j];
        const cs_real_t u_s = sqrt(cs_math_3_norm(tw));
        b_c[c] = (u_s > 0.) ? q_imp/(cs_turb_xkappa*u_s) : 0.;
        continue;
      }
      cs_real_t a_w = val[c];
      if (cs::abs(bf[f_id]) > 0.)
        a_w = -af[f_id]/bf[f_id];
      else if (b_g[f_id] < 1.)
        a_w = a_g[f_id]/(1. - b_g[f_id]);
      b_c[c] = (val[c] - a_w)/psi_c[c];
    }
  }

  /* Psi and slopes only */
  if (psi_out != nullptr) {
    for (cs_lnum_t c_id = 0; c_id < n_cells_ext; c_id++)
      psi_out[c_id] = psi_c[c_id];
    /* Psi at the interior faces, from the wall distance of the face
       seen from each side */
    if (psi_f_out != nullptr) {
      const cs_real_3_t *i_face_cog = cs_glob_mesh_quantities->i_face_cog;
      const cs_real_3_t *cell_cen = cs_glob_mesh_quantities->cell_cen;
      for (cs_lnum_t f_id = 0; f_id < n_i_faces; f_id++) {
        cs_real_t y_f = 0.;
        for (int side = 0; side < 2; side++) {
          const cs_lnum_t c = i_face_cells[f_id][side];
          const cs_real_t *n = g_y.data() + 3*c;
          y_f += 0.5*(  y_w[c]
                      + (i_face_cog[f_id][0] - cell_cen[c][0])*n[0]
                      + (i_face_cog[f_id][1] - cell_cen[c][1])*n[1]
                      + (i_face_cog[f_id][2] - cell_cen[c][2])*n[2]);
        }
        psi_f_out[f_id] = psi(cs::max(y_f, 0.));
      }
    }
    for (cs_lnum_t k = 0; k < dim*n_cells; k++)
      b_out[k] = b_c[k];
    if (m->halo != nullptr)
      cs_halo_sync_var_strided(m->halo, CS_HALO_STANDARD, b_out, dim);
    return true;
  }

  /* Wall-normal component of the gradient: b Psi'(y_c) */
  /* wall cells, and cells of the other boundaries (except symmetries),
     where the face value of the classical gradient (zero gradient, or a
     Dirichlet value) also biases the gradient: the slope there is the
     least-squares slope of the interior neighbours */
  cs_array<int> is_wall_c(n_cells_ext);
  is_wall_c.zero();
  for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {
    if (bc_type[f_id] != CS_SYMMETRY)
      is_wall_c[b_face_cells[f_id]] = 1;
  }
  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
    if (wall_only && is_wall_c[c_id] == 0)
      continue;
    const cs_real_t *n = g_y.data() + 3*c_id;
    const cs_real_t dp = dpsi(y_w[c_id]);
    for (int i = 0; i < dim; i++) {
      cs_real_t *g = grad + 3*(dim*c_id + i);
      const cs_real_t gn = g[0]*n[0] + g[1]*n[1] + g[2]*n[2];
      const cs_real_t d = b_c[dim*c_id + i]*dp - gn;
      for (int j = 0; j < 3; j++)
        g[j] += d*n[j];
    }
  }

  return true;
}

/*----------------------------------------------------------------------------*/

void
cs_turbulence_rij_projection(void)
{
  const cs_time_step_t *ts = cs_glob_time_step;

  if (ts->nt_cur == _nt_last)
    return;
  _nt_last = ts->nt_cur;

  const cs_mesh_t *m = cs_glob_mesh;
  const cs_lnum_t n_cells = m->n_cells;

  cs_dispatch_context ctx;
  cs_host_context &h_ctx = static_cast<cs_host_context&>(ctx);

  /* Scalars with a DFM turbulent flux, if they are projected */

  const int k_tfm = cs_field_key_id("turbulent_flux_model");
  const int n_fields = cs_field_n_fields();
  const bool proj_scalars = cs_turbulence_rij_projection_scalars();

  int n_dfm = 0;
  for (int f_id = 0; f_id < n_fields && proj_scalars; f_id++) {
    const cs_field_t *f = cs_field_by_id(f_id);
    if ((f->type & CS_FIELD_VARIABLE) && f->get_key_int(k_tfm) / 10 == 3)
      n_dfm += 1;
  }

  cs_array<int> dfm_ids(n_dfm);
  n_dfm = 0;
  for (int f_id = 0; f_id < n_fields && proj_scalars; f_id++) {
    const cs_field_t *f = cs_field_by_id(f_id);
    if ((f->type & CS_FIELD_VARIABLE) && f->get_key_int(k_tfm) / 10 == 3)
      dfm_ids[n_dfm++] = f_id;
  }

  /* Projected fields initialised with the states at the beginning of the
     time step */

  cs_real_3_t *vel
    = (cs_real_3_t *)cs_field_by_name("algo:proj_velocity")->val;
  cs_real_6_t *rij = (cs_real_6_t *)cs_field_by_name("algo:proj_rij")->val;
  cs_real_t *eps = cs_field_by_name("algo:proj_epsilon")->val;

  {
    const cs_real_3_t *vel_pre = (const cs_real_3_t *)CS_F_(vel)->val_pre;
    const cs_real_6_t *rij_pre = (const cs_real_6_t *)CS_F_(rij)->val_pre;
    const cs_real_t *eps_pre = CS_F_(eps)->val_pre;

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      for (int i = 0; i < 3; i++)
        vel[c_id][i] = vel_pre[c_id][i];
      for (int ij = 0; ij < 6; ij++)
        rij[c_id][ij] = rij_pre[c_id][ij];
      eps[c_id] = eps_pre[c_id];
    });
    ctx.wait();
  }

  for (int s_id = 0; s_id < n_dfm; s_id++) {
    const cs_field_t *f = cs_field_by_id(dfm_ids[s_id]);
    cs_field_t *p_th, *p_tv, *p_ut;
    _proj_scalar_fields(f, &p_th, &p_tv, &p_ut);

    cs_real_t *th = p_th->val, *tv = p_tv->val;
    cs_real_3_t *ut = (cs_real_3_t *)p_ut->val;
    const cs_real_t *th_pre = f->val_pre;
    const cs_real_t *tv_pre = cs_field_get_variance(f)->val_pre;
    const cs_real_3_t *ut_pre = (const cs_real_3_t *)
      cs_field_by_composite_name(f->name, "turbulent_flux")->val_pre;

    ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
      th[c_id] = th_pre[c_id];
      tv[c_id] = tv_pre[c_id];
      for (int i = 0; i < 3; i++)
        ut[c_id][i] = ut_pre[c_id][i];
    });
    ctx.wait();
  }

  const int n_sub_steps = _projection(n_dfm, dfm_ids.data());

  /* Realisability: smallest eigenvalue of the projected Reynolds
     stresses, relative to k, and sign of the projected variances */

  if (cs_glob_turb_rans_model->verbosity >= 1) {

    cs_array<bool> is_neg(n_cells, cs_alloc_mode);

    struct cs_data_double_n<1> lambda_min;
    struct cs_reduce_min_nr<1> reducer_lambda;

    /* FIXME: cs_math_sym_33_eigen needs to run on GPU first.
     * The following loop cannot be compiled in device code since
     * cs_math_sym_33_eigen does not exist there. We only compile
     * its cpu version.
     */

    h_ctx.parallel_for_reduce(n_cells, lambda_min, reducer_lambda, CS_LAMBDA
                            (cs_lnum_t c_id, cs_data_double_n<1> &res) {
      cs_real_t ev[3];
      cs_math_sym_33_eigen(rij[c_id], ev);
      const cs_real_t k = 0.5*(rij[c_id][0] + rij[c_id][1] + rij[c_id][2]);
      const cs_real_t l_min = cs::min(ev[0], cs::min(ev[1], ev[2]));
      const cs_real_t l_rel = (k > 0.) ? l_min/k : l_min;
      res.r[0] = l_rel;
      is_neg[c_id] = (l_rel < -1.e-12);
    });
    h_ctx.wait();

    cs_parall_min(1, CS_DOUBLE, &lambda_min.r[0]);

    for (int s_id = 0; s_id < n_dfm; s_id++) {
      const cs_field_t *f = cs_field_by_id(dfm_ids[s_id]);
      cs_field_t *p_th, *p_tv, *p_ut;
      _proj_scalar_fields(f, &p_th, &p_tv, &p_ut);
      const cs_real_t * val = f->val;

      ctx.parallel_for(n_cells, [=] CS_F_HOST_DEVICE (cs_lnum_t c_id) {
        if (val[c_id] < 0.)
          is_neg[c_id] = true;
      });
    }

    cs_gnum_t n_neg = 0;
    ctx.parallel_for_reduce_sum(n_cells, n_neg, [=] CS_F_HOST_DEVICE
                                (cs_lnum_t c_id,
                                 CS_DISPATCH_REDUCER_TYPE(cs_gnum_t) &sum)
    {
      if (is_neg[c_id])
        sum += 1;
    });
    ctx.wait();
    cs_parall_counter(&n_neg, 1);

    bft_printf(_(" ** Godunov-type projection of the convective subsystem\n"
                 "    ----------------------------------------------------\n"
                 "    sub-steps: %d, smallest eigenvalue of R / k: %12.5e,"
                 " non-realisable cells: %llu\n"),
               n_sub_steps, lambda_min.r[0], (unsigned long long)n_neg);
  }
}

/*----------------------------------------------------------------------------*/
