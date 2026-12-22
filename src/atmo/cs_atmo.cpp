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
#include <errno.h>
#include <ctype.h>
#include <stdio.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#if defined(HAVE_MPI)
#include <mpi.h>
#endif

#if defined(HAVE_DLOPEN)
#include <dlfcn.h>
#endif

/*----------------------------------------------------------------------------
 * Local headers
 *----------------------------------------------------------------------------*/

#include "bft/bft_error.h"
#include "bft/bft_printf.h"

#include "atmo/cs_air_props.h"
#include "base/cs_array.h"
#include "atmo/cs_atmo_profile_std.h"
#include "base/cs_base.h"
#include "base/cs_boundary_conditions.h"
#include "base/cs_boundary_conditions_set_coeffs.h"
#include "base/cs_boundary_zone.h"
#include "cdo/cs_domain.h"
#include "base/cs_field.h"
#include "base/cs_field_default.h"
#include "base/cs_field_pointer.h"
#include "alge/cs_gradient.h"
#include "base/cs_field_operator.h"
#include "base/cs_halo.h"
#include "base/cs_log.h"
#include "base/cs_math.h"
#include "base/cs_mem.h"
#include "mesh/cs_mesh.h"
#include "mesh/cs_mesh_location.h"
#include "mesh/cs_mesh_quantities.h"
#include "base/cs_measures_util.h"
#include "base/cs_parall.h"
#include "base/cs_equation_iterative_solve.h"
#include "base/cs_parameters_check.h"
#include "base/cs_physical_constants.h"
#include "pprt/cs_physical_model.h"
#include "base/cs_post.h"
#include "base/cs_prototypes.h"
#include "rayt/cs_rad_transfer.h"
#include "base/cs_thermal_model.h"
#include "turb/cs_turbulence_bc.h"
#include "turb/cs_turbulence_model.h"
#include "base/cs_volume_zone.h"
#include "alge/cs_balance.h"
#include "alge/cs_blas.h"
#include "alge/cs_convection_diffusion.h"
#include "base/cs_parameters.h"
#include "base/cs_porous_model.h"
#include "base/cs_timer.h"
#include "alge/cs_matrix_building.h"
#include "alge/cs_sles.h"
#include "alge/cs_sles_default.h"
#include "alge/cs_face_viscosity.h"
#include "alge/cs_divergence.h"
#include "base/cs_restart.h"
#include "base/cs_restart_default.h"
#include "base/cs_velocity_pressure.h"
#include "base/cs_pressure_correction.h"
#include "atmo/cs_intprf.h"

#include "base/cs_porosity_from_scan.h"

/*----------------------------------------------------------------------------
 *  Header for the current file
 *----------------------------------------------------------------------------*/

#include "atmo/cs_atmo.h"
#include "atmo/cs_atmo_chemistry.h"
#include "atmo/cs_atmo_imbrication.h"
#include "atmo/cs_atmo_1d_rad.h"
#include "atmo/cs_at_data_assim.h"

/*----------------------------------------------------------------------------*/

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*=============================================================================
 * Local Macro Definitions
 *============================================================================*/

/*=============================================================================
 * Local Type Definitions
 *============================================================================*/

/* global atmo options structure */
static cs_atmo_option_t _atmo_option;

static const char *_univ_fn_name[] = {N_("Cheng 2005"),
                                      N_("Hogstrom 1988"),
                                      N_("Businger 1971"),
                                      N_("Hartogensis 2007"),
                                      N_("Carl 1973"),
                                      N_("user tabulated")};

/* User tabulated stable universal function: phi is linear between the
   tabulated points, linearly extrapolated towards zeta = 0 and
   proportional to zeta beyond the last point (z-less limit) */

typedef struct {

  int         n;      /* number of tabulated points */
  cs_real_t  *x;      /* zeta, strictly increasing and positive */
  cs_real_t  *phi;    /* phi(zeta) */
  cs_real_t  *g;      /* int_0^x (phi - phi0) / xi dxi at each point */
  cs_real_t   phi0;   /* phi(0) */

} _univ_fn_table_t;

static _univ_fn_table_t _univ_fn_user_m = {0, nullptr, nullptr, nullptr, 1.};
static _univ_fn_table_t _univ_fn_user_h = {0, nullptr, nullptr, nullptr, 1.};

/* Monin-Obukhov near-wall gradient ratios (momentum, heat) and normals */
static cs_real_t   *_wall_grad_r = nullptr;
static cs_real_3_t *_wall_grad_n = nullptr;

/* global atmo constants structure */
static cs_atmo_constants_t _atmo_constants = {
  .ps = 1.e5
};

/*============================================================================
 * Static global variables
 *============================================================================*/

cs_atmo_option_t *cs_glob_atmo_option = &_atmo_option;
cs_atmo_constants_t *cs_glob_atmo_constants = &_atmo_constants;

extern "C" void
cs_atmo_get_ground_zone(cs_lnum_t         *n_elts,
                        int               *n_ground_cat,
                        const cs_lnum_t  **elt_ids);

/*============================================================================
 * Private function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set a user tabulated universal function.
 *
 * \param[in, out]  t    table
 * \param[in]       n    number of points
 * \param[in]       x    zeta, strictly increasing and positive
 * \param[in]       phi  phi(zeta)
 */
/*----------------------------------------------------------------------------*/

static void
_univ_fn_table_set(_univ_fn_table_t  *t,
                   int                n,
                   const cs_real_t    x[],
                   const cs_real_t    phi[])
{
  if (n < 2)
    bft_error(__FILE__, __LINE__, 0,
              _("A user universal function needs at least 2 points (%d)."), n);

  for (int i = 0; i < n; i++) {
    if (x[i] <= 0. || (i > 0 && x[i] <= x[i-1]))
      bft_error(__FILE__, __LINE__, 0,
                _("User universal function: zeta must be positive and"
                  " strictly increasing (point %d)."), i);
  }

  t->n = n;
  CS_REALLOC(t->x, n, cs_real_t);
  CS_REALLOC(t->phi, n, cs_real_t);
  CS_REALLOC(t->g, n, cs_real_t);

  for (int i = 0; i < n; i++) {
    t->x[i] = x[i];
    t->phi[i] = phi[i];
  }

  /* phi(0) by linear extrapolation of the first segment */
  const cs_real_t b0 = (phi[1] - phi[0]) / (x[1] - x[0]);
  t->phi0 = phi[0] - b0 * x[0];

  /* Exact integral of (phi - phi0) / xi for the piecewise linear phi:
     on [x1, x2] with phi = a + b xi, (a - phi0) ln(x2/x1) + b (x2 - x1) */
  t->g[0] = b0 * x[0];
  for (int i = 1; i < n; i++) {
    const cs_real_t b = (phi[i] - phi[i-1]) / (x[i] - x[i-1]);
    const cs_real_t a = phi[i-1] - b * x[i-1];
    t->g[i] =   t->g[i-1] + (a - t->phi0) * log(x[i] / x[i-1])
              + b * (x[i] - x[i-1]);
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Free a user tabulated universal function.
 */
/*----------------------------------------------------------------------------*/

static void
_univ_fn_table_free(_univ_fn_table_t  *t)
{
  CS_FREE(t->x);
  CS_FREE(t->phi);
  CS_FREE(t->g);
  t->n = 0;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Locate zeta in a user table: segment index, or -1 below the first
 *        point, or n-1 beyond the last one.
 */
/*----------------------------------------------------------------------------*/

static int
_univ_fn_table_locate(const _univ_fn_table_t  *t,
                      cs_real_t                x)
{
  if (t->n < 2)
    bft_error(__FILE__, __LINE__, 0,
              _("User universal function selected (CS_ATMO_UNIV_FN_USER)\n"
                "but not defined with cs_atmo_set_univ_fn_user."));

  if (x < t->x[0])
    return -1;
  if (x >= t->x[t->n - 1])
    return t->n - 1;

  int lo = 0, hi = t->n - 1;
  while (hi - lo > 1) {
    const int mid = (lo + hi) / 2;
    if (t->x[mid] <= x)
      lo = mid;
    else
      hi = mid;
  }
  return lo;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief User tabulated universal function phi(zeta).
 */
/*----------------------------------------------------------------------------*/

static cs_real_t
_univ_fn_table_phi(const _univ_fn_table_t  *t,
                   cs_real_t                x)
{
  const int i = _univ_fn_table_locate(t, x);
  const int n = t->n;

  if (i < 0)
    return t->phi0 + (t->phi[0] - t->phi0) * x / t->x[0];
  if (i == n - 1)
    return t->phi[n-1] * x / t->x[n-1];

  const cs_real_t w = (x - t->x[i]) / (t->x[i+1] - t->x[i]);
  return t->phi[i] + w * (t->phi[i+1] - t->phi[i]);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Primitive int_0^x (phi - phi0) / xi dxi of a user table.
 */
/*----------------------------------------------------------------------------*/

static cs_real_t
_univ_fn_table_g(const _univ_fn_table_t  *t,
                 cs_real_t                x)
{
  const int i = _univ_fn_table_locate(t, x);
  const int n = t->n;

  if (i < 0)
    return (t->phi[0] - t->phi0) * x / t->x[0];

  if (i == n - 1) {
    /* phi = c xi beyond the last point */
    const cs_real_t c = t->phi[n-1] / t->x[n-1];
    return   t->g[n-1] + c * (x - t->x[n-1])
           - t->phi0 * log(x / t->x[n-1]);
  }

  const cs_real_t b = (t->phi[i+1] - t->phi[i]) / (t->x[i+1] - t->x[i]);
  const cs_real_t a = t->phi[i] - b * t->x[i];
  return   t->g[i] + (a - t->phi0) * log(x / t->x[i])
         + b * (x - t->x[i]);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Integrated user universal function between z0 and z:
 *        int_x0^x phi / xi dxi = phi0 ln(z/z0) + G(x) - G(x0).
 */
/*----------------------------------------------------------------------------*/

static cs_real_t
_univ_fn_table_psi(const _univ_fn_table_t  *t,
                   cs_real_t                z,
                   cs_real_t                z0,
                   cs_real_t                x,
                   cs_real_t                x0)
{
  return   t->phi0 * log(z / z0)
         + _univ_fn_table_g(t, x) - _univ_fn_table_g(t, x0);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Initialize fluid properties p0_face_id and p0_rank_id.
 *
 * This function is needed because fluid_props->xyzp0 is currently filled in
 * cs_boundary_counditions_type(), which is called for the first time
 * AFTER cs_atmo_init().
 *
 * TODO: This behaviour can be simplified.
 */
/*----------------------------------------------------------------------------*/

static void
_atmo_init_pressure_face(void)
{
  const cs_mesh_t *m = cs_glob_domain->mesh;
  const cs_mesh_quantities_t *mq = cs_glob_domain->mesh_quantities;
  cs_fluid_properties_t *fluid_props = cs_get_glob_fluid_properties();
  cs_lnum_t n_b_faces = m->n_b_faces;
  cs_real_3_t *b_face_cog = mq->b_face_cog;

  cs_real_t d0_min = cs_math_infinite_r;
  cs_lnum_t face_id = -1;
  int rank_id = cs_glob_rank_id;

  for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {
    const cs_real_t d0 = cs_math_3_square_distance(fluid_props->xyzp0,
                                                   b_face_cog[f_id]);
    if (d0 < d0_min) {
      face_id = f_id;
      d0_min = d0;
    }
  }

  cs_parall_min_id_rank_r(&face_id, &rank_id, d0_min);
  fluid_props->p0_face_id = face_id;
  fluid_props->p0_rank_id = rank_id;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Convert coordinates from Lambert-93 to WGS84 inside atmo options
 */
/*----------------------------------------------------------------------------*/

static void
_convert_from_l93_to_wgs84(void)
{
  cs_atmo_option_t *at_opt = &_atmo_option;

  //computation from https://georezo.net/forum/viewtopic.php?id=94465
  cs_real_t c = 11754255.426096; // projection constant
  cs_real_t e = 0.0818191910428158; // ellipsoid excentricity
  cs_real_t n = 0.725607765053267; // projection exponent
  cs_real_t xs = 700000; // projection's pole x-coordinate
  cs_real_t ys = 12655612.049876;  // projection's pole y-coordinate
  cs_real_t a = (log(c/(sqrt(  cs_math_pow2(at_opt->x_l93-xs)
                             + cs_math_pow2(at_opt->y_l93-ys))))/n);

  cs_real_t t1 = a + e*atanh(e*(tanh(a+e*atanh(e*sin(1)))));
  cs_real_t t2 = e*tanh(a+e*atanh(e*(tanh(t1))));
  cs_real_t t3 = a+e*atanh(e*tanh(a+e*atanh(e*tanh(a+e*atanh(t2)))));

  at_opt->longitude = ((atan(-(at_opt->x_l93-xs)
                             /(at_opt->y_l93-ys)))/n
                       + 3.*cs_math_pi/180.)/cs_math_pi*180.;
  at_opt->latitude
    = asin(tanh((log(c/sqrt(  cs_math_pow2(at_opt->x_l93-xs)
                            + cs_math_pow2(at_opt->y_l93-ys)))/n)
                +e*atanh(e*tanh(t3))))/cs_math_pi*180.;

  cs_real_t lambda_0 = 3.; // longitude of the reference meridian in degrees

  // domain_orientation is the angle between the geographic north and the
  // positive y-axis in the direct (right-handed) frame of code_saturne.
  at_opt->domain_orientation = n * (at_opt->longitude - lambda_0);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Convert coordinates from WGS84 to Lambert-93 inside atmo options
 */
/*----------------------------------------------------------------------------*/

static void
_convert_from_wgs84_to_l93(void)
{
  cs_atmo_option_t *at_opt = &_atmo_option;

  //computation from https://georezo.net/forum/viewtopic.php?id=94465
  cs_real_t  c = 11754255.426096; // projection constant
  cs_real_t  e = 0.0818191910428158; // ellipsoid excentricity
  cs_real_t  n = 0.725607765053267; // projection exponent
  cs_real_t  xs = 700000; // projection's pole x-coordinate
  cs_real_t  ys = 12655612.049876;  // projection's pole y-coordinate

  //latitude in rad
  cs_real_t lat_rad = at_opt->latitude*cs_math_pi / 180;
  // isometric latitude
  cs_real_t lat_iso = atanh(sin(lat_rad)) - e*atanh(e*sin(lat_rad));

  at_opt->x_l93= ((c*exp(-n*(lat_iso)))
                               *sin(n*(at_opt->longitude-3)
                                    *cs_math_pi/180)+xs);
  at_opt->y_l93= (ys-(c*exp(-n*(lat_iso)))
                               *cos(n*(at_opt->longitude-3)
                                    *cs_math_pi/180));

  cs_real_t lambda_0 = 3.; // longitude of the reference meridian in degrees

  // domain_orientation is the angle between the geographic north and the
  // positive y-axis in the direct (right-handed) frame of code_saturne.
  at_opt->domain_orientation = n* (at_opt->longitude - lambda_0);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Universal functions, for neutral
 *        (derivative function Phi_m and Phi_h)
 *
 * \param[in]  z             altitude
 * \param[in]  dlmo          Inverse Monin Obukhov length
 *
 * \return coef
 */
/*----------------------------------------------------------------------------*/

static cs_real_t
_mo_phim_n([[maybe_unused]] cs_real_t  z,
           [[maybe_unused]] cs_real_t  dlmo)
{
  return 1.0;
}

static cs_real_t
_mo_phih_n([[maybe_unused]] cs_real_t  z,
           [[maybe_unused]] cs_real_t  dlmo,
           cs_real_t                   prt)
{
  return prt;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Universal functions, for neutral
 *        (Integrated version from z0 to z)
 *
 * \param[in]  z             altitude
 * \param[in]  z0            altitude of the starting point integration
 * \param[in]  dlmo          Inverse Monin Obukhov length
 *
 * \return coef
 */
/*----------------------------------------------------------------------------*/

static cs_real_t
_mo_psim_n(cs_real_t                   z,
           cs_real_t                   z0,
           [[maybe_unused]] cs_real_t  dlmo)
{
  return log(z/z0);
}

static cs_real_t
_mo_psih_n(cs_real_t                   z,
           cs_real_t                   z0,
           [[maybe_unused]] cs_real_t  dlmo,
           cs_real_t                   prt)
{
  return prt*log(z/z0);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Universal functions for stable
 *        (derivative function Phi_m and Phi_h)
 *
 * \param[in]  z     altitude
 * \param[in]  dlmo  inverse Monin Obukhov length
 *
 * \return coef
 */
/*----------------------------------------------------------------------------*/

static cs_real_t
_mo_phim_s(cs_real_t  z,
           cs_real_t  dlmo)
{
  cs_real_t x = z * dlmo;

  switch(cs_glob_atmo_option->meteo_phim_s) {

  case CS_ATMO_UNIV_FN_USER:
    return _univ_fn_table_phi(&_univ_fn_user_m, x);

  case CS_ATMO_UNIV_FN_CHENG:
    {
      cs_real_t a = 6.1;
      cs_real_t b = 2.5;

      return 1. + a*(x+(pow(x,b))*( pow(1.+pow(x,b),(1.-b)/b) ))
             / (x+ pow(1.+ pow(x,b),1./b));
    }

  case CS_ATMO_UNIV_FN_HOGSTROM:
    {
      if (x < 0.5) {
        cs_real_t b = 4.8;

        return 1. + b*x;
      }
      else if (x < 10.) {
        cs_real_t a = 7.9;

        return a - 4.25/x + 1./cs::pow2(x);
      }
      else {
        cs_real_t a = 0.7485;

        return a*x;
      }
    }

  case CS_ATMO_UNIV_FN_BUSINGER:
    {
      if (x < 0.5) {
        cs_real_t b = 4.7;

        return 1. + b*x;
      }
      else if (x < 10.) {
        cs_real_t a = 7.85;

        return a - 4.25/x + 1./cs::pow2(x);
      }
      else {
        cs_real_t a = 0.7435;

        return a*x;
      }
    }

  case CS_ATMO_UNIV_FN_HARTOGENSIS:
    {
      cs_real_t a = 1.;
      cs_real_t b = 2./3.;
      cs_real_t c = 5.;
      cs_real_t d = 0.35;

      return 1. + x*(a + b*exp(-d*x) - b*d*(x - c/d)*exp(-d*x));
    }

  default:
    assert(0);
    return -1;
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Universal functions for unstable
 *        (derivative function)
 *
 * \param[in]  z             altitude
 * \param[in]  dlmo          inverse Monin Obukhov length
 *
 * \return coef
 */
/*----------------------------------------------------------------------------*/

static cs_real_t
_mo_phih_s(cs_real_t              z,
           cs_real_t              dlmo,
           cs_real_t              prt)
{
  cs_real_t x = z * dlmo;

  switch(cs_glob_atmo_option->meteo_phih_s) {

  case CS_ATMO_UNIV_FN_USER:  /* the table includes Pr_t, prt is unused */
    return _univ_fn_table_phi(&_univ_fn_user_h, x);

  case CS_ATMO_UNIV_FN_CHENG:
    {
      cs_real_t a = 5.3;
      cs_real_t b = 1.1;

      return   prt+a*(x+(pow(x,b))*(pow((1.+pow(x,b)), ((1.-b)/b))))
             / (x + pow((1.+pow(x,b)),1./b));
    }

  case CS_ATMO_UNIV_FN_HOGSTROM:
    {
      cs_real_t a = prt; /* Prt should be 0.95 to be coherent with Hogstrom */
      cs_real_t b = 7.8;

      return a + b*x;
    }

  case CS_ATMO_UNIV_FN_BUSINGER:
    {
      cs_real_t a = prt; /* Prt should be 0.74 to be coherent with Businger */
      cs_real_t b = 4.7;

      return a + b*x;
    }

  case CS_ATMO_UNIV_FN_HARTOGENSIS:
    {
      cs_real_t a = 1.;
      cs_real_t b = 2./3.;
      cs_real_t c = 5.;
      cs_real_t d = 0.35;

      /* Note: prt should be 1. to be coherent with Hartogensis */
      return prt + x*(a*sqrt((1. + 2./3. * a * x))
             + b*exp(-d*x) - b*d*(x - c/d)*exp(-d*x));
    }

  default:
    assert(0);
    return -1;
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Universal functions for unstable
 *        (derivative function)
 *
 * \param[in]  z             altitude
 * \param[in]  dlmo          inverse Monin Obukhov length
 *
 * \return coef
 */
/*----------------------------------------------------------------------------*/

static cs_real_t
_mo_phim_u(cs_real_t              z,
           cs_real_t              dlmo)
{
  cs_real_t x = z * dlmo;

  switch (cs_glob_atmo_option->meteo_phim_u) {

  case  CS_ATMO_UNIV_FN_HOGSTROM:
    {
      cs_real_t a = 1.;
      cs_real_t b = 19.3;
      cs_real_t e = -0.25;

      return a*pow((1.-b*x),e);
    }

  case CS_ATMO_UNIV_FN_BUSINGER:
    {
      cs_real_t a = 1.;
      cs_real_t b = 15.;
      cs_real_t e = -0.25;

      return a*pow((1.-b*x),e);
    }

  case CS_ATMO_UNIV_FN_CARL:
    {
      cs_real_t a = 1.;
      cs_real_t b = 16.;
      cs_real_t e = -1./3.;

      return a*pow((1.-b*x),e);
    }

  default:
    assert(0);
    return -1;
  }
}

static cs_real_t
_mo_phih_u(cs_real_t              z,
           cs_real_t              dlmo,
           cs_real_t              prt)
{
  cs_real_t x = z * dlmo;

  switch(cs_glob_atmo_option->meteo_phih_u) {

  case CS_ATMO_UNIV_FN_HOGSTROM:
    {
      /* Note Prt should be 0.95 to be coherent with Hogstrom */
      cs_real_t a = prt;
      cs_real_t b = 11.6;
      cs_real_t e = -0.5;

      return a*pow(1.-b*x, e);
    }

  case CS_ATMO_UNIV_FN_BUSINGER:
    {
      /* Note: Prt should be 0.74 to be coherent with Businger */
      cs_real_t a = prt;
      cs_real_t b = 9.;
      cs_real_t e = -0.5;

      return a*pow(1.-b*x, e);
    }

  case CS_ATMO_UNIV_FN_CARL:
    {
      /* Note: Prt should be 0.74 to be coherent with Carl */
      cs_real_t a = prt;
      cs_real_t b = 16.;
      cs_real_t e = -0.5;

      return a*pow(1.-b*x, e);
    }

  default:
    assert(0);
    return -1;
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Universal functions for stable
 *        (integral functions Psi_m and Psi_h, integrated version from z0 to z)
 *
 * \param[in]  z             altitude
 * \param[in]  z0            altitude of the starting point integration
 * \param[in]  dlmo          inverse Monin Obukhov length
 *
 * \return coef
 */
/*----------------------------------------------------------------------------*/

static cs_real_t
_mo_psim_s(cs_real_t              z,
           cs_real_t              z0,
           cs_real_t              dlmo)
{
  cs_real_t x = z * dlmo;
  cs_real_t x0 = z0 * dlmo;

  switch(cs_glob_atmo_option->meteo_phim_s) {

  case CS_ATMO_UNIV_FN_USER:
    return _univ_fn_table_psi(&_univ_fn_user_m, z, z0, x, x0);

  case CS_ATMO_UNIV_FN_CHENG:
    {
      cs_real_t a = 6.1;
      cs_real_t b = 2.5;

      return log(z/z0) + a*log(x + pow((1. + pow(x,b)),1./b))
         - a*log(x0 + pow((1. + pow(x0,b)),1./b));
    }

    case CS_ATMO_UNIV_FN_HOGSTROM:
      {
        if (x < 0.5) {
          cs_real_t b = 4.8;

          return log(z/z0) + b*(x - x0);
        }
        else if (x < 10.) {
          cs_real_t a = 7.9;
          cs_real_t b = 4.8;
          cs_real_t c = 4.1;

          return a*log(2.*x) + 4.25/x - 0.5/cs::pow2(x) - log(2.*x0) - b*x0 - c;
        }
        else {
          cs_real_t a = 0.7485;
          cs_real_t b = 7.9;
          cs_real_t c = 4.8;

          return a*x + b*log(20.) - 11.165 - log(2.*x0) - c*x0;
        }
      }

  case CS_ATMO_UNIV_FN_BUSINGER:
    {
      if (x < 0.5) {
        cs_real_t b = 4.7;

        return log(z/z0) + b*(x - x0);
      }
      else if (x < 10.) {
        cs_real_t a = 7.85;
        cs_real_t b = 4.7;
        cs_real_t c = 4.15;

        return a*log(2.*x) + 4.25/x - 0.5/cs::pow2(x) - log(2.*x0) - b*x0 - c;
      }
      else {
        cs_real_t a = 0.7435;
        cs_real_t b = 7.85;
        cs_real_t c = 4.7;

        return a*x + b*log(20.) - 11.165 - log(2.*x0) - c*x0;
      }
    }

  case CS_ATMO_UNIV_FN_HARTOGENSIS:
    {
      cs_real_t a = 1.;
      cs_real_t b = 2./3.;
      cs_real_t c = 5.;
      cs_real_t d = 0.35;

      return log(z/z0) + a*(x - x0)
             + b*(x - c/d)*exp(-d*x) - b*(x0 - c/d)*exp(-d*x0);
    }

  default:
    assert(0);
    return -1;
  }
}

static cs_real_t
_mo_psih_s(cs_real_t              z,
           cs_real_t              z0,
           cs_real_t              dlmo,
           cs_real_t              prt)
{
  cs_real_t x = z * dlmo;
  cs_real_t x0 = z0 * dlmo;

  switch(cs_glob_atmo_option->meteo_phih_s) {

  case CS_ATMO_UNIV_FN_USER:  /* the table includes Pr_t, prt is unused */
    return _univ_fn_table_psi(&_univ_fn_user_h, z, z0, x, x0);

  case CS_ATMO_UNIV_FN_CHENG:
    {
      cs_real_t a = 5.3;
      cs_real_t b = 1.1;

      return prt*log(z/z0) + a*log(x + pow((1. + pow(x,b)),1./b))
        - a*log(x0 + pow((1. + pow(x0,b)),1./b));
    }

  case CS_ATMO_UNIV_FN_HOGSTROM:
    {
      cs_real_t a = prt; /* Prt should be 0.95 to be coherent with Hogstrom */
      cs_real_t b = 7.8;

      return a*log(z/z0) + b*(x - x0);
    }

  case CS_ATMO_UNIV_FN_BUSINGER:
    {
      cs_real_t a = prt; /* Prt should be 0.74 to be coherent with Businger */
      cs_real_t b = 4.7;

      return a*log(z/z0) + b*(x - x0);
    }

  case CS_ATMO_UNIV_FN_HARTOGENSIS:
    {
      cs_real_t a = 1.;
      cs_real_t b = 2./3.;
      cs_real_t c = 5.;
      cs_real_t d = 0.35;

      /* Note: prt should be 1. to be coherent with Hartogensis */
      return prt*log(z/z0) + cs::pow3ov2((1. + 2./3. * a * x))
        + b*(x - c/d)*exp(-d*x) - cs::pow3ov2((1. + 2./3. * a * x0))
        - b*(x0 - c/d)*exp(-d*x0);
    }

  default:
    assert(0);
    return -1;
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Universal functions for unstable
 *        (integral functions Psi_m and Psi_h, integrated version from z0 to z)
 *
 * \param[in]  z             altitude
 * \param[in]  z0            altitude of the starting point integration
 * \param[in]  dlmo          inverse Monin Obukhov length
 *
 * \return coef
 */
/*----------------------------------------------------------------------------*/

static cs_real_t
_mo_psim_u(cs_real_t              z,
           cs_real_t              z0,
           cs_real_t              dlmo)
{
  switch (cs_glob_atmo_option->meteo_phim_u) {

  case CS_ATMO_UNIV_FN_HOGSTROM:
    {
      cs_real_t b = 19.3;
      cs_real_t e = 0.25;
      cs_real_t x = pow((1. - b*z*dlmo), e);
      cs_real_t x0 = pow((1. - b*z0*dlmo), e);

      return log(z/z0) - 2.*log((1. + x)/(1. + x0))
            - log((1. + cs::pow2(x))/(1. + cs::pow2(x0)))
            + 2.*atan(x) - 2.*atan(x0);
    }

  case CS_ATMO_UNIV_FN_BUSINGER:
    {
      cs_real_t b = 15.;
      cs_real_t e = 0.25;
      cs_real_t x = pow((1. - b*z*dlmo), e);
      cs_real_t x0 = pow((1. - b*z0*dlmo), e);

      return log(z/z0) - 2.*log((1. + x)/(1. + x0))
        - log((1. + cs::pow2(x))/(1. + cs::pow2(x0))) + 2.*atan(x) - 2.*atan(x0);
    }

  case CS_ATMO_UNIV_FN_CARL:
    {
      cs_real_t b = 16.;
      cs_real_t e = 1./3.;
      cs_real_t x = pow((1. - b*z*dlmo), e);
      cs_real_t x0 = pow((1. - b*z0*dlmo), e);

      constexpr cs_real_t c_sqrt_3 = 1.7320508075688772; // sqrt(3.0) (sqrt not constexpr);

      return log(z/z0) - 1.5*log((1. + x + cs::pow2(x))/3.)
        + c_sqrt_3*atan((1. + 2.*x)/c_sqrt_3)
        + 1.5*log((1. + x0 + cs::pow2(x0))/3.)
        - c_sqrt_3*atan((1. + 2.*x0)/c_sqrt_3);
    }

  default:
    assert(0);
    return -1;
  }
}

static cs_real_t
_mo_psih_u(cs_real_t              z,
           cs_real_t              z0,
           cs_real_t              dlmo,
           cs_real_t              prt)
{
   switch (cs_glob_atmo_option->meteo_phih_u) {

     case CS_ATMO_UNIV_FN_HOGSTROM:
       {
         /* Prt should be 0.95 to be coherent with Hogstrom */
         cs_real_t a = prt;
         cs_real_t b = 11.6;
         cs_real_t e = 0.5;
         cs_real_t x = pow((1. - b*z*dlmo), e);
         cs_real_t x0 = pow((1. - b*z0*dlmo), e);

         return a*(log(z/z0) - 2.*log((1. + x)/(1. + x0)));
       }

   case  CS_ATMO_UNIV_FN_BUSINGER:
     {
       /* Prt should be 0.74 to be coherent with Businger */
       cs_real_t a = prt;
       cs_real_t b = 9.;
       cs_real_t e = 0.5;
       cs_real_t x = pow((1. - b*z*dlmo), e);
       cs_real_t x0 = pow((1. - b*z0*dlmo), e);

       return a*(log(z/z0) - 2.*log((1. + x)/(1. + x0)));
     }

   case  CS_ATMO_UNIV_FN_CARL:
     {
       /* Prt should be 0.74 to be coherent with Carl */
       cs_real_t a = prt;
       cs_real_t b = 16.;
       cs_real_t e = 0.5;
       cs_real_t x = pow((1. - b*z*dlmo), e);
       cs_real_t x0 = pow((1. - b*z0*dlmo), e);

       return a*(log(z/z0) - 2.*log((1. + x)/(1. + x0)));
     }

   default:
     assert(0);
     return -1;
   }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute hydro pressure profile  (Laplace integration)
 *
 *        If hydrostatic_pressure_model = 0 (default) : bottom to top Laplace
 *        integration based on pressure atsea level
 *        If hydrostatic_pressure_model = 1 top to bottom Laplace integration
 *        based on pressure at the top of the domain (z_temp_met[nbmaxt])
 *        for the standard atmosphere
 *
 * \param[in]  itp            index on numbers of time steps of meteo profil
 * \param[in]  ih2o           flag to take into account the humidity
 * \param[in]  fp             pointer sturture to fluid properties
 * \param[in]  at_opt         pointer sturture to atmopheric option
 *
 */
/*----------------------------------------------------------------------------*/

static void
 _compute_hydro_pressure_profile(int                    itp,
                                 int                    ih2o,
                                 cs_fluid_properties_t  *fp,
                                 cs_atmo_option_t       *at_opt)
{
  const int nbmaxt = at_opt->met_1d_nlevels_max_t;

  const cs_real_t t_ref = 288.150;
  const cs_real_t p_ref = 101325.0;
  const cs_real_t gz = cs_glob_physical_constants->gravity[2];
  const cs_real_t tkelvi = cs_physical_constants_celsius_to_kelvin;

  at_opt->hyd_p_met[itp*nbmaxt] = at_opt->xyp_met[2 + itp*3];

  cs_real_2_t q_01;
  if (at_opt->hydrostatic_pressure_model == 0) {
    for (int kk = 1; kk < nbmaxt; kk++) {
      const cs_real_t tmoy = 0.5*(  at_opt->temp_met[kk-1+itp*nbmaxt]
                                  + at_opt->temp_met[kk+itp*nbmaxt]) + tkelvi;
      if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] == CS_ATMO_HUMID) {
        // take liquid water into account
        cs_real_t l_w0 = cs_air_yw_sat(at_opt->temp_met [kk-1 + itp*nbmaxt],
                                       at_opt->hyd_p_met[kk-1 + itp*nbmaxt]);
        cs_real_t l_w1 = cs_air_yw_sat(at_opt->temp_met [kk + itp*nbmaxt],
                                       at_opt->hyd_p_met[kk-1 + itp*nbmaxt]);
        /* !in  l_w1 =  ...hyd_p_met[kk-1 + itp*nbmaxt] is not a mistake:
           we can not use hyd_p_met[kk + itp*nbmaxt] since this is what we
           want to estimate */
        q_01[0] = fmin(at_opt->qw_met[kk-1 + itp*nbmaxt], l_w0);
        q_01[1] = fmin(at_opt->qw_met[kk + itp*nbmaxt], l_w1);
      }
      else {
        q_01[0] = at_opt->qw_met[kk-1 + itp*nbmaxt];
        q_01[1] = at_opt->qw_met[kk + itp*nbmaxt];
      }

      const cs_real_t rhmoy
        = fp->r_pg_cnst*(1.0 + (fp->rvsra-1.0)*(q_01[0] + q_01[1])/2.0*ih2o);
      const cs_real_t rap
        = -fabs(gz)*(at_opt->z_temp_met[kk]-at_opt->z_temp_met[kk-1])/rhmoy/tmoy;
      at_opt->hyd_p_met[kk + itp*nbmaxt]
        = at_opt->hyd_p_met[kk-1 + itp*nbmaxt]*exp(rap);
    }
  }
  else {
    // Standard pressure profile above the domain
    cs_real_t dum1, dum2, pptop;
    cs_atmo_profile_std(0., /* z_ref */
                        p_ref,
                        t_ref,
                        at_opt->z_temp_met[nbmaxt-1],
                        &pptop, &dum1, &dum2);
    at_opt->hyd_p_met[(itp+1)*nbmaxt - 1] = pptop;

    for (int kk = nbmaxt - 2; kk > -1; kk--) {
      const cs_real_t tmoy = 0.5*(  at_opt->temp_met[kk+1+itp*nbmaxt]
                                  + at_opt->temp_met[kk+itp*nbmaxt]) + tkelvi;
      if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] == CS_ATMO_HUMID) {
        // take liquid water into account
        cs_real_t l_w0 = cs_air_yw_sat(at_opt->temp_met [kk + itp*nbmaxt],
                                       at_opt->hyd_p_met[kk+1 + itp*nbmaxt]);
        cs_real_t l_w1 = cs_air_yw_sat(at_opt->temp_met [kk+1 + itp*nbmaxt],
                                       at_opt->hyd_p_met[kk+1 + itp*nbmaxt]);
        /* !in  l_w0 =  ... hyd_p_met[kk+1 + itp*nbmaxt] is not a mistake:
           we can not use hyd_p_met[kk+1 + itp*nbmaxt] since this is what we
           want to estimate */
        q_01[0] = fmin(at_opt->qw_met[kk + itp*nbmaxt], l_w0);
        q_01[1] = fmin(at_opt->qw_met[kk+1 + itp*nbmaxt], l_w1);
      }
      else {
        q_01[0] = at_opt->qw_met[kk + itp*nbmaxt];
        q_01[1] = at_opt->qw_met[kk+1 + itp*nbmaxt];
      }

      const cs_real_t rhmoy
        = fp->r_pg_cnst*(1.0 + (fp->rvsra-1.0)*(q_01[0] + q_01[1])/2.0*ih2o);
      const cs_real_t rap
        = fabs(gz)*(at_opt->z_temp_met[kk+1]-at_opt->z_temp_met[kk])/rhmoy/tmoy;
      at_opt->hyd_p_met[kk + itp*nbmaxt]
        = at_opt->hyd_p_met[kk+1 + itp*nbmaxt]*exp(rap);
    }
  }

}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the pot. temperature profile and the density profile
 *
 * \param[in]  itp            index on numbers of time steps of meteo profile
 * \param[in]  ih2o           flag to take into account the humidity
 * \param[in]  fp             pointer structure to fluid properties
 * \param[in]  at_opt         pointer structure to atmospheric option
 *
 */
/*----------------------------------------------------------------------------*/

static void
_compute_pot_temperature_density_profile(int                    itp,
                                         int                    ih2o,
                                         cs_fluid_properties_t  *fp,
                                         cs_atmo_option_t       *at_opt)
{
  const int nbmaxt = at_opt->met_1d_nlevels_max_t;
  cs_air_fluid_props_t *ct_prop = cs_glob_air_props;

  const cs_real_t cpvcpa = ct_prop->cp_v / ct_prop->cp_a;

  const cs_real_t cst = fp->rvsra - 1.0;
  const cs_real_t rscp = fp->r_pg_cnst/fp->cp0;
  const cs_real_t cst1 = fp->rvsra - cpvcpa;
  const cs_real_t ps = cs_glob_atmo_constants->ps;
  const cs_real_t tkelvi = cs_physical_constants_celsius_to_kelvin;

  for (int kk = 0; kk < nbmaxt; kk++) {

    const cs_real_t rhum
      = fp->r_pg_cnst*(1.0+(cst)*at_opt->qw_met[kk + itp*nbmaxt]*ih2o);

    if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] == CS_ATMO_CONSTANT_DENSITY)
      at_opt->rho_met[kk + itp*nbmaxt]
        = at_opt->hyd_p_met[itp*nbmaxt]
                  /(at_opt->temp_met[kk + itp*nbmaxt] + tkelvi)/rhum;
    else
      at_opt->rho_met[kk + itp*nbmaxt]
        = at_opt->hyd_p_met[kk+itp*nbmaxt]
                  /(at_opt->temp_met[kk + itp*nbmaxt] + tkelvi)/rhum;
    const cs_real_t _rscp
      = rscp*(1.0 + cst1*at_opt->qw_met[kk + itp*nbmaxt]*ih2o);
    at_opt->pot_t_met[kk + itp*nbmaxt]
      =   (at_opt->temp_met[kk + itp*nbmaxt]+tkelvi)
        * pow((ps/at_opt->hyd_p_met[kk + itp*nbmaxt]), _rscp);

  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Print informations read in meteo profil file
 *
 * \param[in]  itp            index on numbers of time steps of meteo profile
 * \param[in]  date           array contains date (year hour ...)
 * \param[in]  at_opt         pointer structure to atmospheric option
 *
 */
/*----------------------------------------------------------------------------*/

static void
_log_meteo_profile(int                    itp,
                   const int              date[],
                   cs_atmo_option_t       *at_opt)
{
  if (at_opt->meteo_profile != 1)
    return;

  const int nbmetd = at_opt->met_1d_nlevels_d;
  const int nbmaxt = at_opt->met_1d_nlevels_max_t;

  if (itp == 0)
    bft_printf("===================================================\n"
               "printing meteo profiles\n");
  bft_printf("year, quant-day, hour, minute, second\n"
             "%d  %d  %d %d  %10.2lf\n", date[0], date[1],
                                         date[2], date[3], (cs_real_t)date[4]);
  bft_printf("time_met[%d]\n%lf\n",itp, at_opt->time_met[itp]);
  bft_printf("z_dyn_met  u_met  v_met  ek_met ep_met\n");
  for (int ii = 0; ii < nbmetd; ii++)
    bft_printf("%10.5lf  %10.5lf  %10.5lf  %10.5lf %10.5lf\n",
               at_opt->z_dyn_met[ii],
               at_opt->u_met [ii + itp*nbmetd],
               at_opt->v_met [ii + itp*nbmetd],
               at_opt->ek_met[ii + itp*nbmetd],
               at_opt->ep_met[ii + itp*nbmetd]);

  if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] == CS_ATMO_CONSTANT_DENSITY)
    bft_printf("===================================================\n"
               "Warning: constant density option\n"
               "Warning: thermal profile will be ignored\n"
               "===================================================\n");

  if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] == CS_ATMO_HUMID) {
    bft_printf("z_temp_met  temp_met  pot_t_met rho_met hyd_p_met"
               "  qw_met  qsat  ndrop_met\n");
    for (int ii = 0; ii < nbmaxt; ii++) {
      const cs_real_t qsat = cs_air_yw_sat(at_opt->temp_met [ii + itp*nbmaxt],
                                           at_opt->hyd_p_met[ii + itp*nbmaxt]);
      bft_printf("%10.5lf  %10.5lf  %10.5lf  %10.5lf %10.5lf %10.5lf"
                 "  %10.5lf %10.5lf\n",
                 at_opt->z_temp_met[ii],
                 at_opt->temp_met[ii + itp*nbmaxt],
                 at_opt->pot_t_met[ii + itp*nbmaxt],
                 at_opt->rho_met[ii + itp*nbmaxt],
                 at_opt->hyd_p_met[ii + itp*nbmaxt],
                 at_opt->qw_met[ii + itp*nbmaxt],
                 qsat,
                 at_opt->ndrop_met[ii + itp*nbmaxt]);
    }
  }
  else {
    bft_printf("z_temp_met  temp_met  pot_t_met rho_met hyd_p_met"
               "  qw_met\n");
    for (int ii = 0; ii < nbmaxt; ii++) {
      bft_printf("%8.2lf  %8.2lf  %8.2lf  %8.4lf %10.3lf %10.3lf\n",
                 at_opt->z_temp_met[ii],
                 at_opt->temp_met[ii + itp*nbmaxt],
                 at_opt->pot_t_met[ii + itp*nbmaxt],
                 at_opt->rho_met[ii + itp*nbmaxt],
                 at_opt->hyd_p_met[ii + itp*nbmaxt],
                 at_opt->qw_met[ii + itp*nbmaxt]);
    }
  }

}

/*----------------------------------------------------------------------------*/
/*!
 * \brief  Allocate arrays for meteo profile data.
 */
/*----------------------------------------------------------------------------*/

static void
_cs_atmo_alloc_meteo_profile_arrays(void)
{
  int n_level = cs::max(1, _atmo_option.met_1d_nlevels_d);
  int n_level_t = cs::max(1, _atmo_option.met_1d_nlevels_max_t);
  int n_times = cs::max(1, _atmo_option.met_1d_ntimes);

  CS_REALLOC(_atmo_option.z_dyn_met, n_level, cs_real_t);
  CS_REALLOC(_atmo_option.z_temp_met, n_level_t, cs_real_t);
  CS_REALLOC(_atmo_option.xyp_met, n_times*3, cs_real_t);
  CS_REALLOC(_atmo_option.u_met, n_level*n_times, cs_real_t);
  CS_REALLOC(_atmo_option.v_met, n_level*n_times, cs_real_t);
  CS_REALLOC(_atmo_option.w_met, n_level*n_times, cs_real_t);
  CS_REALLOC(_atmo_option.time_met, n_times, cs_real_t);
  CS_REALLOC(_atmo_option.hyd_p_met, n_times * n_level_t, cs_real_t);
  CS_REALLOC(_atmo_option.pot_t_met, n_level_t*n_times, cs_real_t);
  CS_REALLOC(_atmo_option.ek_met, n_level*n_times, cs_real_t);
  CS_REALLOC(_atmo_option.ep_met, n_level*n_times, cs_real_t);
  CS_REALLOC(_atmo_option.temp_met, n_level_t*n_times, cs_real_t);
  CS_REALLOC(_atmo_option.rho_met, n_level_t*n_times, cs_real_t);
  CS_REALLOC(_atmo_option.qw_met, n_level_t*n_times, cs_real_t);
  CS_REALLOC(_atmo_option.ndrop_met, n_level_t*n_times, cs_real_t);
  CS_REALLOC(_atmo_option.dpdt_met, n_level, cs_real_t);
  CS_REALLOC(_atmo_option.mom_met, n_level, cs_real_3_t);
  CS_REALLOC(_atmo_option.mom_cs, n_level, cs_real_3_t);
}

/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*============================================================================
 * Public function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Universal function phim for neutral, stable and unstable
 *
 * \param[in]  z             altitude
 * \param[in]  dlmo          Inverse Monin Obukhov length
 *
 * \return                   factor
 */
/*----------------------------------------------------------------------------*/

cs_real_t
cs_mo_phim(cs_real_t              z,
           cs_real_t              dlmo)
{
  cs_real_t dlmoneutral = 1.e-12;
  cs_real_t coef;

  if (cs::abs(dlmo) < dlmoneutral)
    coef = _mo_phim_n(z,dlmo);
  else if (dlmo >= 0.)
    coef = _mo_phim_s(z,dlmo);
  else
    coef = _mo_phim_u(z,dlmo);

  return coef;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Universal function phih for neutral, stable and unstable
 *
 * \param[in]  z             altitude
 * \param[in]  dlmo          Inverse Monin Obukhov length
 * \param[in]  prt           Turbulent Prandtl number
 *
 * \return                   factor
 */
/*----------------------------------------------------------------------------*/

cs_real_t
cs_mo_phih(cs_real_t              z,
           cs_real_t              dlmo,
           cs_real_t              prt)
{
  cs_real_t dlmoneutral = 1.e-12;
  cs_real_t coef;

  if (cs::abs(dlmo) < dlmoneutral)
    coef = _mo_phih_n(z,dlmo,prt);
  else if (dlmo >= 0.)
    coef = _mo_phih_s(z,dlmo,prt);
  else
    coef = _mo_phih_u(z,dlmo,prt);

  return coef;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Universal function psim for neutral, stable and unstable
 *
 * \param[in]  z             altitude
 * \param[in]  z0            altitude of the starting point integration
 * \param[in]  dlmo          Inverse Monin Obukhov length
 *
 * \return                   factor
 */
/*----------------------------------------------------------------------------*/

cs_real_t
cs_mo_psim(cs_real_t              z,
           cs_real_t              z0,
           cs_real_t              dlmo)
{
  cs_real_t dlmoneutral = 1.e-12;
  cs_real_t coef;

  if (cs::abs(dlmo) < dlmoneutral)
    coef = _mo_psim_n(z, z0, dlmo);
  else if (dlmo >= 0.)
    coef = _mo_psim_s(z, z0, dlmo);
  else
    coef = _mo_psim_u(z, z0, dlmo);

  return coef;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Universal function psih for neutral, stable and unstable
 *
 * \param[in]  z             altitude
 * \param[in]  z0            altitude of the starting point integration
 * \param[in]  dlmo          Inverse Monin Obukhov length
 * \param[in]  prt           Turbulent Prandtl number
 *
 * \return                   factor
 */
/*----------------------------------------------------------------------------*/

cs_real_t
cs_mo_psih(cs_real_t              z,
           cs_real_t              z0,
           cs_real_t              dlmo,
           cs_real_t              prt)
{
  cs_real_t dlmoneutral = 1.e-12;
  cs_real_t coef;

  if (cs::abs(dlmo) < dlmoneutral)
    coef = _mo_psih_n(z, z0, dlmo, prt);
  else if (dlmo >= 0.)
    coef = _mo_psih_s(z, z0, dlmo, prt);
  else
    coef = _mo_psih_u(z, z0, dlmo, prt);

  return coef;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Define the user tabulated stable universal functions, used when
 *        meteo_phim_s or meteo_phih_s is CS_ATMO_UNIV_FN_USER.
 *
 * phi is linear between the points, linearly extrapolated towards
 * zeta = 0 and proportional to zeta beyond the last point (z-less
 * limit). The integrated functions are computed exactly for this
 * piecewise linear phi. phi_h includes the turbulent Prandtl number, so
 * the prt argument of cs_mo_phih and cs_mo_psih is not used.
 *
 * \param[in]  n     number of points (>= 2)
 * \param[in]  zeta  z / L_MO, strictly increasing and positive
 * \param[in]  phim  momentum universal function, or nullptr
 * \param[in]  phih  heat universal function, or nullptr
 */
/*----------------------------------------------------------------------------*/

void
cs_atmo_set_univ_fn_user(int              n,
                         const cs_real_t  zeta[],
                         const cs_real_t  phim[],
                         const cs_real_t  phih[])
{
  if (phim != nullptr)
    _univ_fn_table_set(&_univ_fn_user_m, n, zeta, phim);
  if (phih != nullptr)
    _univ_fn_table_set(&_univ_fn_user_h, n, zeta, phih);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Rescale the wall-normal component of a cell gradient so that it
 *        matches the Monin-Obukhov profile at the discrete level.
 *
 * For a cell at wall distance y, the ratio
 *   r = (phi(y + z0) / (y + z0)) / (G[psi] . n)
 * compares the exact derivative of the Monin-Obukhov profile psi with its
 * discrete gradient G (same operator as the velocity), n being the wall
 * normal. Cells adjacent to a wall are left unchanged, their gradient
 * being set by the wall function. The ratios are computed once.
 *
 * \param[in]       kind  0: momentum (psi_m), 1: heat (psi_h)
 * \param[in]       dim   number of field components
 * \param[in, out]  grad  cell gradient (size: n_cells_ext * dim * 3)
 */
/*----------------------------------------------------------------------------*/

void
cs_atmo_wall_gradient_correct(int        kind,
                              int        dim,
                              cs_real_t  grad[])
{
  const cs_mesh_t *m = cs_glob_mesh;
  const cs_mesh_quantities_t *mq = cs_glob_mesh_quantities;
  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_ext = m->n_cells_with_ghosts;
  const cs_lnum_t n_b_faces = m->n_b_faces;
  const cs_lnum_t *b_face_cells = m->b_face_cells;
  const cs_real_3_t *cell_cen = mq->cell_cen;
  const cs_real_3_t *b_face_cog = mq->b_face_cog;

  if (_wall_grad_r == nullptr) {

    CS_MALLOC(_wall_grad_r, 2*n_cells, cs_real_t);
    CS_MALLOC(_wall_grad_n, n_cells, cs_real_3_t);
    cs_arrays_set_value<cs_real_t, 1>(2*n_cells, 1., _wall_grad_r);

    cs_field_t *f_y = cs_field_by_name_try("wall_distance");
    const int *bc_type = cs_glob_bc_type;

    /* Roughness: mean over wall faces */
    cs_real_t z0_s[2] = {0., 0.};
    const cs_field_t *f_rough = cs_field_by_name_try("boundary_roughness");
    for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {
      if (bc_type[f_id] == CS_ROUGHWALL && f_rough != nullptr) {
        z0_s[0] += f_rough->val[f_id];
        z0_s[1] += 1.;
      }
    }
    cs_parall_sum(2, CS_REAL_TYPE, z0_s);
    const cs_real_t z0 = (z0_s[1] > 0.) ?
      z0_s[0] / z0_s[1] : _atmo_option.meteo_z0;

    if (f_y == nullptr || z0 <= 0.) {
      cs_arrays_set_value<cs_real_t, 1>(3*n_cells, 0.,
                                        (cs_real_t *)_wall_grad_n);
      bft_printf(_("Monin-Obukhov wall gradients: no wall distance or "
                   "roughness, not applied\n"));
    }
    else {
      const cs_real_t dlmo = _atmo_option.meteo_dlmo;
      const cs_field_t *f_th = cs_thermal_model_field();
      const cs_real_t prt = (f_th != nullptr) ?
        f_th->get_key_double("turbulent_schmidt") : 1.;
      const cs_real_t *y = f_y->val;

      cs_real_3_t *grad_y, *grad_psi;
      CS_MALLOC(grad_y, n_cells_ext, cs_real_3_t);
      CS_MALLOC(grad_psi, n_cells_ext, cs_real_3_t);
      cs_field_gradient_scalar(f_y, false, 1, grad_y);
      for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
        const cs_real_t nrm = cs_math_3_norm(grad_y[c_id]);
        for (int i = 0; i < 3; i++)
          _wall_grad_n[c_id][i] = (nrm > 0.) ? grad_y[c_id][i] / nrm : 0.;
      }

      bool *is_wall_cell;
      CS_MALLOC(is_wall_cell, n_cells, bool);
      for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++)
        is_wall_cell[c_id] = false;
      for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++)
        if (bc_type[f_id] == CS_ROUGHWALL || bc_type[f_id] == CS_SMOOTHWALL)
          is_wall_cell[b_face_cells[f_id]] = true;

      cs_halo_type_t halo_type = CS_HALO_STANDARD;
      cs_gradient_type_t gradient_type = CS_GRADIENT_GREEN_ITER;
      const cs_equation_param_t *eqp_u
        = cs_field_get_equation_param_const(CS_F_(vel));
      cs_gradient_type_by_imrgra(eqp_u->imrgra, &gradient_type, &halo_type);

      cs_real_t *psi;
      CS_MALLOC(psi, n_cells_ext, cs_real_t);
      cs_field_bc_coeffs_t bc_psi;
      cs_field_bc_coeffs_init(&bc_psi);
      CS_MALLOC(bc_psi.a, n_b_faces, cs_real_t);
      CS_MALLOC(bc_psi.b, n_b_faces, cs_real_t);
      CS_MALLOC(bc_psi.af, n_b_faces, cs_real_t);
      CS_MALLOC(bc_psi.bf, n_b_faces, cs_real_t);
      CS_MALLOC(bc_psi.val_f, n_b_faces, cs_real_t);
      CS_MALLOC(bc_psi.flux_diff, n_b_faces, cs_real_t);

      for (int k = 0; k < 2; k++) {

        auto psi_f = [&](cs_real_t z) {
          return (k == 0) ? cs_mo_psim(z, z0, dlmo)
                          : cs_mo_psih(z, z0, dlmo, prt);
        };

        for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++)
          psi[c_id] = psi_f(y[c_id] + z0);
        if (m->halo != nullptr)
          cs_halo_sync_var(m->halo, halo_type, psi);

        /* Dirichlet on all faces with the profile value */
        for (cs_lnum_t f_id = 0; f_id < n_b_faces; f_id++) {
          const cs_lnum_t c_id = b_face_cells[f_id];
          cs_real_t y_f = 0.;
          if (bc_type[f_id] != CS_ROUGHWALL && bc_type[f_id] != CS_SMOOTHWALL) {
            const cs_real_t d[3] = {b_face_cog[f_id][0] - cell_cen[c_id][0],
                                    b_face_cog[f_id][1] - cell_cen[c_id][1],
                                    b_face_cog[f_id][2] - cell_cen[c_id][2]};
            y_f = cs::max(  y[c_id]
                          + cs_math_3_dot_product(d, _wall_grad_n[c_id]),
                          0.);
          }
          bc_psi.a[f_id] = psi_f(y_f + z0);
          bc_psi.b[f_id] = 0.;
          bc_psi.af[f_id] = 0.;
          bc_psi.bf[f_id] = 0.;
          bc_psi.val_f[f_id] = bc_psi.a[f_id];
          bc_psi.flux_diff[f_id] = 0.;
        }

        cs_gradient_scalar("psi_mo", gradient_type, halo_type, 1,
                           eqp_u->nswrgr, 0, 1, 0,
                           static_cast<cs_gradient_limit_t>(eqp_u->imligr),
                           eqp_u->epsrgr, eqp_u->climgr, nullptr,
                           &bc_psi, psi, nullptr, nullptr, grad_psi);

        cs_real_t r_min = 1., r_max = 1.;
        for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
          if (is_wall_cell[c_id])
            continue;
          const cs_real_t z = y[c_id] + z0;
          const cs_real_t phi = (k == 0) ? cs_mo_phim(z, dlmo)
                                         : cs_mo_phih(z, dlmo, prt);
          const cs_real_t g_n = cs_math_3_dot_product(grad_psi[c_id],
                                                      _wall_grad_n[c_id]);
          if (g_n > 0.) {
            const cs_real_t r = cs::min(cs::max(phi / z / g_n, 0.5), 1.5);
            _wall_grad_r[2*c_id + k] = r;
            r_min = cs::min(r_min, r);
            r_max = cs::max(r_max, r);
          }
        }
        cs_parall_min(1, CS_REAL_TYPE, &r_min);
        cs_parall_max(1, CS_REAL_TYPE, &r_max);
        bft_printf(_("Monin-Obukhov wall gradients (%s): z0 = %g, "
                     "ratio in [%g, %g]\n"),
                   (k == 0) ? "momentum" : "heat", z0, r_min, r_max);
      }

      CS_FREE(psi);
      CS_FREE(bc_psi.a);
      CS_FREE(bc_psi.b);
      CS_FREE(bc_psi.af);
      CS_FREE(bc_psi.bf);
      CS_FREE(bc_psi.val_f);
      CS_FREE(bc_psi.flux_diff);
      CS_FREE(is_wall_cell);
      CS_FREE(grad_y);
      CS_FREE(grad_psi);
    }
  }

  /* grad_n <- r grad_n for each component */
  for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
    const cs_real_t r = _wall_grad_r[2*c_id + kind];
    if (!(cs::abs(r - 1.) > 0.))
      continue;
    const cs_real_t *n = _wall_grad_n[c_id];
    for (int i = 0; i < dim; i++) {
      cs_real_t *g = grad + 3*(dim*c_id + i);
      const cs_real_t g_n = cs_math_3_dot_product(g, n);
      for (int j = 0; j < 3; j++)
        g[j] += (r - 1.) * g_n * n[j];
    }
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute LMO, friction velocity ustar
 *        from a thermal difference using Monin Obukhov
 *
 * \param[in]  z             altitude
 * \param[in]  z0
 * \param[in]  du            velocity difference
 * \param[in]  buoyant_param beta g
 * \param[in]  dt            thermal difference
 * \param[out] dlmo          Inverse Monin Obukhov length
 * \param[out] ustar         friction velocity
 */
/*----------------------------------------------------------------------------*/

void
cs_mo_compute_from_thermal_diff(cs_real_t   z,
                                cs_real_t   z0,
                                cs_real_t   du,
                                cs_real_t   buoyant_param,
                                cs_real_t   dt,
                                cs_real_t   *dlmo,
                                cs_real_t   *ustar)
{
  /* Local variables */
  cs_real_t kappa = cs_turb_xkappa;
  cs_real_t coef_mom_old = 0.;
  cs_real_t coef_moh_old = 0.;
  cs_real_t dlmoclip = 1.0;

  /* Precision initialization */
  cs_real_t prec_ustar = 1.e-2;
  cs_real_t prec_tstar = 1.e-2;

  /* Initial LMO */
  *dlmo = 0.;

  cs_real_t prt = 1.;
  if (CS_F_(t) != nullptr)
    prt = CS_F_(t)->get_key_double("turbulent_schmidt");

  /* Call universal functions */
  cs_real_t zref = z+z0;
  cs_real_t coef_mom = cs_mo_psim(zref,z0, *dlmo);
  cs_real_t coef_moh = cs_mo_psih(zref,z0, *dlmo, prt);

  /* Initial ustar and tstar */
  *ustar = kappa * du / coef_mom;

  for (int icompt = 0;
      icompt < 1000 &&
      /* Convergence test */
      (   fabs(coef_mom-coef_mom_old) >= prec_ustar
       || fabs(coef_moh-coef_moh_old) >= prec_tstar
       || icompt == 0);
      icompt++) {

    /* Storage previous values */
    coef_mom_old = coef_mom;
    coef_moh_old = coef_moh;

    /* Update LMO */
    cs_real_t num = buoyant_param * cs_math_pow2(coef_mom) * dt;
    cs_real_t denom = cs_math_pow2(du) * coef_moh;
    if (fabs(denom) > (cs_math_epzero * fabs(num)))
      *dlmo = num / denom;
    else
      *dlmo = 0.; //FIXME

    /* Clipping dlmo (we want |LMO| > 1 m  ie 1/|LMO| < 1 m^-1) */
    if (fabs(*dlmo) >= dlmoclip) {
      if (*dlmo >= 0.)
        *dlmo =   dlmoclip;
      if (*dlmo <= 0.)
        *dlmo = - dlmoclip;
    }

    /* Evaluate universal functions */
    coef_mom = cs_mo_psim((z+z0),z0, *dlmo);
    coef_moh = cs_mo_psih(z+z0,z0, *dlmo, prt);

    /* Update ustarr */
    *ustar = kappa*du/coef_mom;
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute LMO, friction velocity ustar
 *        from a thermal flux using Monin Obukhov
 *
 * \param[in]  z             altitude
 * \param[in]  z0
 * \param[in]  du            velocity difference
 * \param[in]  buoyant_param  beta g
 * \param[in]  flux          thermal flux
 * \param[out] dlmo          Inverse Monin Obukhov length
 * \param[out] ustar         friction velocity
 */
/*----------------------------------------------------------------------------*/

void
cs_mo_compute_from_thermal_flux(cs_real_t   z,
                                cs_real_t   z0,
                                cs_real_t   du,
                                cs_real_t   buoyant_param,
                                cs_real_t   flux,
                                cs_real_t   *dlmo,
                                cs_real_t   *ustar)
{
  /* Local variables */
  cs_real_t kappa = cs_turb_xkappa;
  cs_real_t coef_mom_old = 0.;
  cs_real_t dlmoclip = 1.0;

  /* Precision initialization */
  cs_real_t prec_ustar = 1.e-2;

  /* Initial LMO */
  *dlmo = 0.;

  /* Call universal functions */
  cs_real_t zref = z+z0;
  cs_real_t coef_mom = cs_mo_psim(zref,z0, *dlmo);

  /* Initial ustar and tstar */
  *ustar = kappa * du / coef_mom;

  for (int icompt = 0;
      icompt < 1000 &&
      /* Convergence test */
      (   fabs(coef_mom-coef_mom_old) >= prec_ustar
       || icompt == 0);
      icompt++) {

    /* Storage previous values */
    coef_mom_old = coef_mom;

    /* Update LMO */
    cs_real_t num = buoyant_param * cs_math_pow3(coef_mom) * flux;
    cs_real_t denom = cs_math_pow3(du) * cs_math_pow2(kappa);

    if (fabs(denom) > (cs_math_epzero * fabs(num)))
      *dlmo = num / denom;
    else
      *dlmo = 0.; //FIXME other clipping ?

    /* Clipping dlmo (we want |LMO| > 1 m  ie 1/|LMO| < 1 m^-1) */
    if (fabs(*dlmo) >= dlmoclip) {
      if (*dlmo >= 0.)
        *dlmo =   dlmoclip;
      if (*dlmo <= 0.)
        *dlmo = - dlmoclip;
    }

    /* Evaluate universal functions */
    coef_mom = cs_mo_psim((z+z0),z0, *dlmo);

    /* Update ustar */
    *ustar = kappa*du/coef_mom;
  }
}

/*----------------------------------------------------------------------------
 * initialize fields, stage 0
 *----------------------------------------------------------------------------*/

void
cs_atmo_fields_init0(void)
{
  cs_mesh_t *m = cs_glob_domain->mesh;
  cs_mesh_quantities_t *mq = cs_glob_domain->mesh_quantities;

  const cs_lnum_t n_cells = m->n_cells;
  const cs_real_3_t *cell_cen = mq->cell_cen;

  int has_restart = cs_restart_present();
  cs_atmo_option_t *at_opt = cs_glob_atmo_option;
  cs_atmo_1d_rad_t *at_1d_rad = cs_glob_atmo_1d_rad;
  cs_atmo_chemistry_t *at_chem = cs_glob_atmo_chemistry;

  const char input_param_desc[] = N_("Atmospheric module input data");

  /* Reading the meteo profile file (if meteo_profile==1) */

  if (at_opt->meteo_profile == 1) {
    cs_atmo_read_meteo_profile(1);

    /* Check latitude / longitude from meteo file */
    int n_times = cs::max(1, at_opt->met_1d_ntimes);
    cs_real_t xyp_met_max = at_opt->xyp_met[0];
    for (int i = 0; i < n_times; i++) {
      if (at_opt->xyp_met[3 * i] > xyp_met_max)
        xyp_met_max = at_opt->xyp_met[3 * i];
      if (at_opt->xyp_met[3 * i + 1] > xyp_met_max)
        xyp_met_max = at_opt->xyp_met[3 * i + 1];
    }
    if (xyp_met_max >= cs_math_infinite_r*0.5)
      cs_parameters_error(CS_ABORT_DELAYED,
                          _(input_param_desc),
                          _("Wrong coordinates for the meteo profile.\n"
                            "Check your data and parameters."));

  }
  else if (at_opt->meteo_profile == 2) {
    cs_atmo_compute_meteo_profiles();
  }

  /* Atmospheric gaseous chemistry */
  if (at_chem->model > 0) {

    // Second reading of chemical profiles file
    cs_atmo_read_chemistry_profile(1);

    const int chem_stride = at_chem->n_z_profiles * at_chem->nt_step_profiles;
    /* Check latitude / longitude from chemistry file */
    cs_real_t xy_chem[2] = {at_chem->x_conc_profiles[0],
                            at_chem->y_conc_profiles[0]};

    for (int ii = 1; ii < at_chem->nt_step_profiles; ii++) {
      if (xy_chem[0] <= at_chem->x_conc_profiles[ii])
        xy_chem[0] = at_chem->x_conc_profiles[ii];
      if (xy_chem[1] <= at_chem->y_conc_profiles[ii])
        xy_chem[1] = at_chem->y_conc_profiles[ii];
    }

    if (   xy_chem[0] >= cs_math_infinite_r*0.5
        || xy_chem[1] >= cs_math_infinite_r*0.5)
      cs_parameters_error
        (CS_ABORT_DELAYED,
         _(input_param_desc),
         _("Wrong coordinates for the concentration profile.\n"
           "Check your data and parameters."));

    /* Volume initialization with profiles
       for species present in the chemical profiles file */
    for (int kk = 0; kk < at_chem->n_species_profiles; kk++) {

      const int f_id = at_chem->species_profiles_to_field_id[kk];
      cs_real_t *cvar_despgi = cs_field(f_id)->val;

      for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++)
        cvar_despgi[c_id]= cs_intprf(at_chem->n_z_profiles,
                                     at_chem->nt_step_profiles,
                                     at_chem->z_conc_profiles,
                                     at_chem->t_conc_profiles,
                                     at_chem->conc_profiles + kk * chem_stride,
                                     cell_cen[c_id][2],
                                     cs_glob_time_step->t_cur);

    }

    /* Computation of the conversion factor
     *  matrix used for the reaction rates Jacobian matrix */
    for (int ii = 0; ii < at_chem->n_species; ii++)
      for (int kk = 0; kk < at_chem->n_species; kk++) {
        const int sp_id = (at_chem->chempoint[kk]-1)*at_chem->n_species
                        +  at_chem->chempoint[ii] - 1;
        at_chem->conv_factor_jac[sp_id]
          = at_chem->molar_mass[ii]/at_chem->molar_mass[kk];
      }
  }

  /* Atmospheric aerosol chemistry */
  if (at_chem->aerosol_model != CS_ATMO_AEROSOL_OFF) {

    /* Reading initial concentrations
       and numbers from file or from the aerosol library */
    cs_atmo_read_aerosol();

    if (has_restart == 0) {

      const int n_aer = at_chem->n_size;
      const int nlayer_aer = at_chem->n_layer;
      const int size = n_aer*(1+nlayer_aer);

      const cs_equation_param_t *eqp_p
        = cs_field_get_equation_param_const(CS_F_(p));
      const cs_equation_param_t *eqp_vel
        = cs_field_get_equation_param_const(CS_F_(vel));

      if (eqp_vel->verbosity > 0 || eqp_p->verbosity > 0)
        bft_printf("   ** INIT ATMO CHEMISTRY VARIABLE FROM FILE\n"
                   "      --------------------------------------\n");

      for (int ii = 0; ii < size; ii++) {
        int f_id = at_chem->species_to_field_id[at_chem->n_species + ii];
        cs_real_t *cvar_sc = cs_field(f_id)->val;
        for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++)
          cvar_sc[c_id] = at_chem->dlconc0[ii];
      }
    }
  }

  /*-------------------------------------------------------------------------
   * Check simulation times used by atmo
   * radiative transfer or chemistry models
   *-------------------------------------------------------------------------*/

  if (   (   at_1d_rad->radiative_model_1d == 1 || at_chem->model > 0)
      && (   at_opt->syear == -1 || at_opt->squant == -1
          || at_opt->shour == -1 || at_opt->smin  == -1 || at_opt->ssec <= -1.0)  )
    cs_parameters_error
      (CS_ABORT_IMMEDIATE,
       _(input_param_desc),
       _("The simulation time is wrong\n"
         "Check variables syear, squant, shour, smin, ssec\n"
         "By decreasing priority, these variables can be defined\n"
         "in cs_user_parameters or the meteo file or the chemistry file."));

  /* Only if the simulation is not a restart from another one */
  if (has_restart != 0)
    return;

  /* Meteo large scale fields */
  cs_real_3_t *cpro_met_vel = nullptr;
  cs_field_t *f_met_vel = cs_field_try("meteo_velocity");
  if (f_met_vel != nullptr)
    cpro_met_vel = (cs_real_3_t *) (f_met_vel->val);

  cs_real_t *cpro_met_potemp = nullptr;
  cs_field_t *f_met_potemp = cs_field_try("meteo_pot_temperature");
  if (f_met_potemp != nullptr)
    cpro_met_potemp = f_met_potemp->val;

  cs_real_t *cpro_met_k = nullptr;
  cs_field_t *f_met_k = cs_field_try("meteo_tke");
  if (f_met_k != nullptr)
    cpro_met_k = f_met_k->val;

  cs_real_t *cpro_met_eps = nullptr;
  cs_field_t *f_met_eps = cs_field_try("meteo_eps");
  if (f_met_eps != nullptr)
    cpro_met_eps = f_met_eps->val;

  cs_real_6_t *cpro_met_rij = nullptr;
  cs_field_t *f_met_rij = cs_field_try("meteo_rij");
  if (f_met_rij != nullptr)
    cpro_met_rij = (cs_real_6_t *) (f_met_rij->val);

  cs_real_t *cpro_met_qv = nullptr;
  cs_field_t *f_met_qv = cs_field_try("meteo_humidity");
  if (f_met_qv != nullptr)
    cpro_met_qv = f_met_qv->val;

  cs_real_t *cpro_met_nc = nullptr;
  cs_field_t *f_met_nc = cs_field_try("meteo_drop_nb");
  if (f_met_nc != nullptr)
    cpro_met_nc = f_met_nc->val;

  cs_fluid_properties_t *phys_pro = cs_get_glob_fluid_properties();

  /* Atmospheric fields, velocity and turbulence  */

  cs_real_t *cvar_k = nullptr;
  if (CS_F_(k) != nullptr)
    cvar_k = CS_F_(k)->val;
  cs_real_t *cvar_eps = nullptr;
  if (CS_F_(eps) != nullptr)
    cvar_eps = CS_F_(eps)->val;

  cs_real_t *cvar_phi = nullptr;
  if (CS_F_(phi) != nullptr)
    cvar_phi = CS_F_(phi)->val;

  cs_real_t *cvar_omg = nullptr;
  if (CS_F_(omg) != nullptr)
    cvar_omg = CS_F_(omg)->val;

  cs_real_t *cvar_nusa = nullptr;
  if (CS_F_(nusa) != nullptr)
    cvar_nusa = CS_F_(nusa)->val;

  cs_real_6_t *cvar_rij = nullptr;
  if (CS_F_(rij) != nullptr)
    cvar_rij = (cs_real_6_t *)(CS_F_(rij)->val);

  cs_real_3_t *cvar_vel = (cs_real_3_t *)(CS_F_(vel)->val);
  cs_field_t *f_th = cs_thermal_model_field();

  cs_real_t *cvar_totwt = nullptr;
  cs_real_t *cvar_ntdrp = nullptr;
  if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] == CS_ATMO_HUMID) {
    cvar_totwt = cs_field("ym_water")->val;
    cvar_ntdrp = cs_field("number_of_droplets")->val;
  }

  if (at_opt->meteo_profile == 0) {

    cs_atmo_option_t *aopt = &_atmo_option;
    if (f_th != nullptr) {
      /* Reference fluid properties set from meteo values */
      cs_real_t ps = cs_glob_atmo_constants->ps;
      cs_real_t rair = phys_pro->r_pg_cnst;
      cs_real_t cp0 = phys_pro->cp0;
      cs_real_t rscp = rair/cp0;
      cs_real_t clatev = phys_pro->clatev;
      cs_real_t theta0 = (phys_pro->t0 - clatev/cp0 * aopt->meteo_ql0)
                       * pow(ps/ phys_pro->p0, rscp);

      cs_array_real_set_value(m->n_cells_with_ghosts, 1, &theta0, f_th->val);
    }

    /* Note: cvar_totwt and cvar_ntdrp are already initialized by 0 */
  }
  /* When using meteo data */
  else {
    cs_equation_param_t *eqp_vel = cs_field_get_equation_param(CS_F_(vel));

    if (eqp_vel->verbosity > 0)
      bft_printf("   ** INIT DYNAMIC VARIABLES FROM METEO FILE\n"
                 "      --------------------------------------\n");

    /* Meteo profile or meteo data */
    for (cs_lnum_t cell_id = 0; cell_id < m->n_cells; cell_id++) {

      cs_real_t k_in, eps_in;
      cs_real_6_t rij_loc;
      if (at_opt->meteo_profile == 1) {
        cs_real_t z_in = cell_cen[cell_id][2];

        /* Velocity */
        for (cs_lnum_t i = 0; i < 2; i++) {
          cs_real_t *vel_met;
          if (i == 0)
            vel_met = at_opt->u_met;
          if (i == 1)
            vel_met = at_opt->v_met;
          cvar_vel[cell_id][i]
            = cs_intprf(at_opt->met_1d_nlevels_d,
                        at_opt->met_1d_ntimes,
                        at_opt->z_dyn_met,
                        at_opt->time_met,
                        vel_met,
                        z_in,
                        cs_glob_time_step->t_cur);
        }

        /* Turbulence TKE and dissipation */
        k_in = cs_intprf(at_opt->met_1d_nlevels_d,
                         at_opt->met_1d_ntimes,
                         at_opt->z_dyn_met,
                         at_opt->time_met,
                         at_opt->ek_met,
                         z_in,
                         cs_glob_time_step->t_cur);

        eps_in = cs_intprf(at_opt->met_1d_nlevels_d,
                           at_opt->met_1d_ntimes,
                           at_opt->z_dyn_met,
                           at_opt->time_met,
                           at_opt->ep_met,
                           z_in,
                           cs_glob_time_step->t_cur);

        /* Theta */
        if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] >= 1) {
          f_th->val[cell_id] = cs_intprf(at_opt->met_1d_nlevels_t,
                                         at_opt->met_1d_ntimes,
                                         at_opt->z_temp_met,
                                         at_opt->time_met,
                                         at_opt->pot_t_met,
                                         z_in,
                                         cs_glob_time_step->t_cur);

        }

        /*  Humid Atmosphere */
        if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] == CS_ATMO_HUMID) {
          cvar_totwt[cell_id] = cs_intprf(at_opt->met_1d_nlevels_t,
                                          at_opt->met_1d_ntimes,
                                          at_opt->z_temp_met,
                                          at_opt->time_met,
                                          at_opt->qw_met,
                                          z_in,
                                          cs_glob_time_step->t_cur);

          cvar_ntdrp[cell_id] = cs_intprf(at_opt->met_1d_nlevels_t,
                                          at_opt->met_1d_ntimes,
                                          at_opt->z_temp_met,
                                          at_opt->time_met,
                                          at_opt->ndrop_met,
                                          z_in,
                                          cs_glob_time_step->t_cur);

        }

      }
      else {
        for (cs_lnum_t i = 0; i < 3; i++)
          cvar_vel[cell_id][i] =cpro_met_vel[cell_id][i];

        /* Turbulence TKE and dissipation */
        k_in = cpro_met_k[cell_id];
        eps_in = cpro_met_eps[cell_id];
        if (f_th != nullptr)
          f_th->val[cell_id] = cpro_met_potemp[cell_id];

        if (cvar_totwt != nullptr)
          cvar_totwt[cell_id]= cpro_met_qv[cell_id];

        if (cvar_ntdrp != nullptr)
          cvar_ntdrp[cell_id] = cpro_met_nc[cell_id];

      }

      cs_real_t vel_dir[3];
      cs_math_3_normalize(cvar_vel[cell_id], vel_dir);

      if (f_met_rij == nullptr) {
        rij_loc[0] = 2. / 3. * k_in;
        rij_loc[1] = 2. / 3. * k_in;
        rij_loc[2] = 2. / 3. * k_in;
        rij_loc[3] = 0.; // Rxy
        rij_loc[4] = -sqrt(cs_turb_cmu) * k_in * vel_dir[1]; // Ryz
        rij_loc[5] = -sqrt(cs_turb_cmu) * k_in * vel_dir[0]; // Rxz

      }
      else
        for (cs_lnum_t i = 0; i < 6; i++)
          rij_loc[i] = cpro_met_rij[cell_id][i]; //TODO give a value

      /* Initialize turbulence from TKE, dissipation and anisotropy if needed */
      if (cvar_k != nullptr)
        cvar_k[cell_id]= k_in;

      if (cvar_eps != nullptr)
        cvar_eps[cell_id] = eps_in;

      if (cvar_rij != nullptr) {
        for (cs_lnum_t i = 0; i < 6; i++)
          cvar_rij[cell_id][i] = rij_loc[i];
      }

      /* Note cvar_fb is already 0. */
      if (cvar_phi != nullptr)
        cvar_phi[cell_id] = 2./3.;

      if (cvar_omg != nullptr)
        cvar_omg[cell_id] = eps_in / k_in / cs_turb_cmu;

      if (cvar_nusa != nullptr)
        cvar_nusa[cell_id] = cs_turb_cmu * k_in * k_in / eps_in ;
    }

  }
}

/*----------------------------------------------------------------------------
 * Automatic boundary condition for atmospheric flows
 *----------------------------------------------------------------------------*/

void
cs_atmo_bcond(void)
{
  cs_atmo_option_t *at_opt = cs_glob_atmo_option;
  cs_atmo_chemistry_t *at_chem = cs_glob_atmo_chemistry;
  cs_atmo_imbrication_t *at_imbr = cs_glob_atmo_imbrication;

  bool rain = at_opt->rain;

  /* Mesh-related data */
  cs_mesh_quantities_t *mq = cs_glob_domain->mesh_quantities;
  const cs_lnum_t n_b_faces = cs_glob_mesh->n_b_faces;
  int *bc_type = cs_boundary_conditions_get_bc_type();
  const cs_lnum_t *b_face_cells = cs_glob_mesh->b_face_cells;
  const cs_real_3_t *restrict b_face_cog = mq->b_face_cog;
  const cs_real_3_t *cell_cen = mq->cell_cen;
  const cs_nreal_3_t *restrict b_face_u_normal = mq->b_face_u_normal;

  cs_physical_constants_t *phys_cst = cs_get_glob_physical_constants();
  const cs_fluid_properties_t *phys_pro = cs_glob_fluid_properties;
  cs_real_t *grav = phys_cst->gravity;
  cs_real_t ps = cs_glob_atmo_constants->ps;
  cs_real_t rair = phys_pro->r_pg_cnst;
  cs_real_t cp0 = phys_pro->cp0;
  cs_real_t rscp = rair/cp0;

  cs_field_t *th_f = cs_thermal_model_field();
  cs_field_t *ym_w = cs_field_try("ym_water");

  /* Ground atmosphere boundary conditions
   *------------------------------------ */

  if (at_opt->ground_model > 0) {
    const cs_zone_t *z = cs_boundary_zone_by_id(at_opt->ground_zone_id);
    const cs_real_t *bvar_tempp
      = cs_field("ground_pot_temperature")->val;
    const cs_real_t *bvar_total_water
      = cs_field("ground_total_water")->val;

    for (cs_lnum_t ii = 0; ii < z->n_elts; ii++) {

      const cs_lnum_t face_id = z->elt_ids[ii];

      // Rough wall if no specified
      // Note: roughness and thermal roughness are computed in solmoy
      if (bc_type[face_id] == 0)
        bc_type[face_id] = CS_ROUGHWALL;

      if (th_f != nullptr) {
        if (th_f->bc_coeffs->rcodcl1[face_id] > cs_math_infinite_r*0.5) {
          // Dirichlet with wall function Expressed directly in term of
          // potential temperature
          th_f->bc_coeffs->icodcl[face_id]  = - CS_BC_ROUGH_WALL_MODELLED;
          th_f->bc_coeffs->rcodcl1[face_id] = bvar_tempp[ii];
        }
      }
      if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] == CS_ATMO_HUMID) {
        // If not yet specified
        if (ym_w->bc_coeffs->rcodcl1[face_id] > cs_math_infinite_r*0.5) {
          ym_w->bc_coeffs->icodcl[face_id]  = CS_BC_ROUGH_WALL_MODELLED;
          ym_w->bc_coeffs->rcodcl1[face_id] = bvar_total_water[ii];
        }
      }

    }
  }

  /* Imbrication
     ----------- */

  if (at_imbr->imbrication_flag) {

    const int id_type = 2; // interpolation on boundary faces
    const cs_lnum_t n_b_faces_max
      = (cs_lnum_t)cs::max(100.0, (cs_real_t)n_b_faces);

    cs_summon_cressman(cs_glob_time_step->t_cur);
    if (at_imbr->cressman_u) {
      cs_real_t *rcodcl1 = CS_F_(vel)->bc_coeffs->rcodcl1;
      cs_measures_set_t *ms = cs_measures_set_by_id(at_imbr->id_u);
      cs_cressman_interpol(ms, rcodcl1, id_type);

      if (at_imbr->imbrication_verbose)
        for (cs_lnum_t face_id = 0; face_id < n_b_faces_max; face_id++)
          bft_printf("%s:: xbord, ybord, zbord, ubord = %10.14e %10.14e"
                     "%10.14e %10.14e\n",
                     __func__,
                     b_face_cog[face_id][0], b_face_cog[face_id][1],
                     b_face_cog[face_id][2], rcodcl1[face_id]);
    }

    if (at_imbr->cressman_v) {
      cs_real_t *rcodcl1 = CS_F_(vel)->bc_coeffs->rcodcl1 + n_b_faces;
      cs_measures_set_t *ms = cs_measures_set_by_id(at_imbr->id_v);
      cs_cressman_interpol(ms, rcodcl1, id_type);

      if (at_imbr->imbrication_verbose)
        for (cs_lnum_t face_id = 0; face_id < n_b_faces_max; face_id++)
          bft_printf("%s:: xbord, ybord, zbord, vbord = %10.14e %10.14e"
                     "%10.14e %10.14e\n",
                     __func__,
                     b_face_cog[face_id][0], b_face_cog[face_id][1],
                     b_face_cog[face_id][2], rcodcl1[face_id]);
    }

    if (at_imbr->cressman_tke) {
      cs_real_t *rcodcl1 = CS_F_(k)->bc_coeffs->rcodcl1;
      cs_measures_set_t *ms = cs_measures_set_by_id(at_imbr->id_tke);
      cs_cressman_interpol(ms, rcodcl1, id_type);

      if (at_imbr->imbrication_verbose)
        for (cs_lnum_t face_id = 0; face_id < n_b_faces_max; face_id++)
          bft_printf("%s:: xbord, ybord, zbord, tkebord = %10.14e %10.14e"
                     "%10.14e %10.14e\n",
                     __func__,
                     b_face_cog[face_id][0], b_face_cog[face_id][1],
                     b_face_cog[face_id][2], rcodcl1[face_id]);

    }

    if (at_imbr->cressman_eps) {
      cs_real_t *rcodcl1 = CS_F_(eps)->bc_coeffs->rcodcl1;
      cs_measures_set_t *ms = cs_measures_set_by_id(at_imbr->id_eps);
      cs_cressman_interpol(ms, rcodcl1, id_type);

      if (at_imbr->imbrication_verbose)
        for (cs_lnum_t face_id = 0; face_id < n_b_faces_max; face_id++)
          bft_printf("%s:: xbord, ybord, zbord, epsbord = %10.14e %10.14e"
                     "%10.14e %10.14e\n",
                     __func__,
                     b_face_cog[face_id][0], b_face_cog[face_id][1],
                     b_face_cog[face_id][2], rcodcl1[face_id]);
    }

    if (   at_imbr->cressman_theta
        && (   cs_glob_physical_model_flag[CS_ATMOSPHERIC] == CS_ATMO_DRY
            || cs_glob_physical_model_flag[CS_ATMOSPHERIC] == CS_ATMO_HUMID)) {
      cs_real_t *rcodcl1 = th_f->bc_coeffs->rcodcl1;
      cs_measures_set_t *ms = cs_measures_set_by_id(at_imbr->id_theta);
      cs_cressman_interpol(ms, rcodcl1, id_type);

      if (at_imbr->imbrication_verbose)
        for (cs_lnum_t face_id = 0; face_id < n_b_faces_max; face_id++)
          bft_printf("%s:: xbord, ybord, zbord, thetabord = %10.14e %10.14e"
                     "%10.14e %10.14e\n",
                     __func__,
                     b_face_cog[face_id][0], b_face_cog[face_id][1],
                     b_face_cog[face_id][2], rcodcl1[face_id]);
    }

    if (   at_imbr->cressman_qw
        && cs_glob_physical_model_flag[CS_ATMOSPHERIC] == CS_ATMO_HUMID) {
      cs_real_t *rcodcl1 = ym_w->bc_coeffs->rcodcl1;
      cs_measures_set_t *ms = cs_measures_set_by_id(at_imbr->id_qw);
      cs_cressman_interpol(ms, rcodcl1, id_type);

      if (at_imbr->imbrication_verbose)
        for (cs_lnum_t face_id = 0; face_id < n_b_faces_max; face_id++)
          bft_printf("%s:: xbord, ybord, zbord, thetabord = %10.14e %10.14e"
                     "%10.14e %10.14e\n",
                     __func__,
                     b_face_cog[face_id][0], b_face_cog[face_id][1],
                     b_face_cog[face_id][2], rcodcl1[face_id]);
    }

    if (   at_imbr->cressman_nc
        && cs_glob_physical_model_flag[CS_ATMOSPHERIC] == CS_ATMO_HUMID) {
      cs_field_t *f = cs_field("number_of_droplets");
      cs_real_t *rcodcl1 = f->bc_coeffs->rcodcl1;
      cs_measures_set_t *ms = cs_measures_set_by_id(at_imbr->id_nc);
      cs_cressman_interpol(ms, rcodcl1, id_type);

      if (at_imbr->imbrication_verbose)
        for (cs_lnum_t face_id = 0; face_id < n_b_faces_max; face_id++)
          bft_printf("%s:: xbord, ybord, zbord, thetabord = %10.14e %10.14e"
                     "%10.14e %10.14e\n",
                     __func__,
                     b_face_cog[face_id][0], b_face_cog[face_id][1],
                     b_face_cog[face_id][2], rcodcl1[face_id]);
    }

  } //  imbrication_flag

  /*  Atmospheric gaseous chemistry
      ----------------------------- */
  if (at_chem->model > 0) {

    const int chem_stride = at_chem->n_z_profiles
                          * at_chem->nt_step_profiles;

    for (cs_lnum_t face_id = 0; face_id < n_b_faces; face_id++) {

      if (bc_type[face_id] != CS_INLET)
        continue;

      /* For species present in the concentration profiles chemistry file,
         profiles are used here as boundary conditions if boundary
         conditions have not been treated earlier
         (eg, in cs_user_boundary_conditions) */
      for (int ii = 0; ii < at_chem->n_species_profiles; ii++) {
        const int f_id = at_chem->species_profiles_to_field_id[ii];
        cs_field_t *f = cs_field(f_id);
        if (f->bc_coeffs->rcodcl1[face_id] <= cs_math_infinite_r*0.5)
          continue;
        const cs_real_t xcent = cs_intprf(at_chem->n_z_profiles,
                                          at_chem->nt_step_profiles,
                                          at_chem->z_conc_profiles,
                                          at_chem->t_conc_profiles,
                                          at_chem->conc_profiles
                                          + ii * chem_stride,
                                          b_face_cog[face_id][2],
                                          cs_glob_time_step->t_cur);
        f->bc_coeffs->rcodcl1[face_id] = xcent;
      }

      /* For other species zero Dirichlet conditions are imposed,
       * unless they have already been treated earlier
       (eg, in cs_user_boundary_conditions) */
      for (int ii = 0; ii < at_chem->n_species; ii++) {
        const int f_id = at_chem->species_to_field_id[ii];
        cs_field_t *f = cs_field(f_id);
        if (f->bc_coeffs->rcodcl1[face_id] > cs_math_infinite_r*0.5)
          f->bc_coeffs->rcodcl1[face_id] = 0.0;
      }

    }

  }

  // Atmospheric aerosol chemistry
  if (at_chem->aerosol_model != CS_ATMO_AEROSOL_OFF) {

    const int n_aer = at_chem->n_size;
    const int nespg = at_chem->n_species;
    const int nlayer_aer = at_chem->n_layer;

    for (cs_lnum_t face_id = 0; face_id < n_b_faces; face_id++) {

      if (bc_type[face_id] != CS_INLET)
        continue;

      for (int ii = 0; ii < nlayer_aer*n_aer+n_aer; ii++) {
        const int f_id = at_chem->species_to_field_id[ii];
        cs_field_t *f = cs_field(f_id);
        if (f->bc_coeffs->rcodcl1[face_id] > cs_math_infinite_r*0.5)
          f->bc_coeffs->rcodcl1[face_id] = at_chem->dlconc0[ii];
      }

      /* For other species zero dirichlet conditions are imposed,
         unless they have already been treated earlier */
      for (int ii = 0; ii < nlayer_aer*n_aer+n_aer; ii++) {
        const int f_id = at_chem->species_to_field_id[ii];
        cs_field_t *f = cs_field(f_id);
        if (f->bc_coeffs->rcodcl1[face_id] > cs_math_infinite_r*0.5)
          f->bc_coeffs->rcodcl1[face_id] = 0.0;
      }

      /* For gaseous species which have not been treated earlier
         (for example species not present in the third gaseous scheme,
         which can be treated in usatcl of with the file chemistry)
         zero Dirichlet conditions are imposed */
      for (int ii = 0; ii < nespg; ii++) {
        const int f_id = at_chem->species_to_field_id[ii];
        cs_field_t *f = cs_field(f_id);
        if (f->bc_coeffs->rcodcl1[face_id] > cs_math_infinite_r*0.5)
          f->bc_coeffs->rcodcl1[face_id] = 0.0;
      }
    }

  }

  /* Boundary condition for rain phase */
  if (rain == true) {
    cs_field_t *yr= cs_field("ym_l_r");

    for (cs_lnum_t face_id = 0; face_id < n_b_faces; face_id++) {

      if (   bc_type[face_id] == CS_SMOOTHWALL
          || bc_type[face_id] == CS_ROUGHWALL) {

        yr->bc_coeffs->icodcl[face_id] = CS_BC_DIRICHLET;
        yr->bc_coeffs->rcodcl1[face_id] = 0.;
      }
    }
  }

  /* Inlet BCs from meteo profiles
   * ----------------------------- */

  int *iautom = cs_glob_bc_pm_info->iautom;
  int *icodcl_vel = CS_F_(vel)->bc_coeffs->icodcl;
  int *icodcl_p = CS_F_(p)->bc_coeffs->icodcl;
  cs_real_t *rcodcl1_vel = CS_F_(vel)->bc_coeffs->rcodcl1;
  cs_real_t *rcodcl1_p = CS_F_(p)->bc_coeffs->rcodcl1;

  cs_real_t *rcodcl1_k = nullptr;
  if (CS_F_(k) != nullptr)
    rcodcl1_k = CS_F_(k)->bc_coeffs->rcodcl1;
  cs_real_t *rcodcl1_eps = nullptr;
  if (CS_F_(eps) != nullptr)
    rcodcl1_eps = CS_F_(eps)->bc_coeffs->rcodcl1;

  cs_field_t *f_th = cs_thermal_model_field();
  int *icodcl_theta = nullptr;
  cs_real_t *rcodcl1_theta = nullptr;
  if (f_th  != nullptr) {
    icodcl_theta = f_th->bc_coeffs->icodcl;
    rcodcl1_theta = f_th->bc_coeffs->rcodcl1;
  }

  cs_real_t *rcodcl1_qw = nullptr;
  cs_real_t *rcodcl1_nc = nullptr;
  if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] == CS_ATMO_HUMID) {
    rcodcl1_qw = cs_field("ym_water")->bc_coeffs->rcodcl1;
    rcodcl1_nc = cs_field("number_of_droplets")->bc_coeffs->rcodcl1;
  }

  /* Meteo large scale fields */
  cs_real_3_t *cpro_met_vel = nullptr;
  cs_field_t *f_met_vel = cs_field_try("meteo_velocity");
  if (f_met_vel != nullptr)
    cpro_met_vel = (cs_real_3_t *) (f_met_vel->val);

  cs_real_t *cpro_met_potemp = nullptr;
  cs_field_t *f_met_potemp = cs_field_try("meteo_pot_temperature");
  if (f_met_potemp != nullptr)
    cpro_met_potemp = f_met_potemp->val;

  cs_real_t *cpro_met_p = nullptr;
  cs_field_t *f_met_p = cs_field_try("meteo_pressure");
  if (f_met_p != nullptr)
    cpro_met_p = f_met_p->val;

  cs_real_t *cpro_met_rho = nullptr;
  cs_field_t *f_met_rho = cs_field_try("meteo_density");
  if (f_met_rho != nullptr)
    cpro_met_rho = f_met_rho->val;

  cs_real_t *cpro_met_k = nullptr;
  cs_field_t *f_met_k = cs_field_try("meteo_tke");
  if (f_met_k != nullptr)
    cpro_met_k = f_met_k->val;

  cs_real_t *cpro_met_eps = nullptr;
  cs_field_t *f_met_eps = cs_field_try("meteo_eps");
  if (f_met_eps != nullptr)
    cpro_met_eps = f_met_eps->val;

  cs_real_6_t *cpro_met_rij = nullptr;
  cs_field_t *f_met_rij = cs_field_try("meteo_rij");
  if (f_met_rij != nullptr)
    cpro_met_rij = (cs_real_6_t *) (f_met_rij->val);

  cs_real_t *cpro_met_qv = nullptr;
  cs_field_t *f_met_qv = cs_field_try("meteo_humidity");
  if (f_met_qv != nullptr)
    cpro_met_qv = f_met_qv->val;

  cs_real_t *cpro_met_nc = nullptr;
  cs_field_t *f_met_nc = cs_field_try("meteo_drop_nb");
  if (f_met_nc != nullptr)
    cpro_met_nc = f_met_nc->val;

  for (cs_lnum_t face_id = 0; face_id < n_b_faces; face_id++) {

    cs_lnum_t cell_id = b_face_cells[face_id];

    /* If meteo profile is on, we take the value and store it in rcolcl if not
     * already modified
     * It will be used for inlet or backflows */

    if (at_opt->meteo_profile >= 1) {
      cs_real_t z_in = b_face_cog[face_id][2];
      cs_real_t vel_in[3] = {0., 0., 0.};

      /* If specified by the user or by code-code coupling */
      for (cs_lnum_t i = 0; i < 3; i++) {
        if (rcodcl1_vel[i*n_b_faces + face_id] < 0.5 * cs_math_infinite_r)
          vel_in[i] = rcodcl1_vel[i*n_b_faces + face_id];
        else if (at_opt->meteo_profile == 1) {
          cs_real_t *vel_met;
          if (i == 0)
            vel_met = at_opt->u_met;
          if (i == 1)
            vel_met = at_opt->v_met;

          if (i != 2)
            vel_in[i] = cs_intprf(at_opt->met_1d_nlevels_d,
                                  at_opt->met_1d_ntimes,
                                  at_opt->z_dyn_met,
                                  at_opt->time_met,
                                  vel_met,
                                  z_in,
                                  cs_glob_time_step->t_cur);
        }
        else
          vel_in[i] = cpro_met_vel[cell_id][i];
      }

      cs_real_t k_in = cs_math_infinite_r;
      if (CS_F_(k) != nullptr) {
        if (rcodcl1_k[face_id] < 0.5 * cs_math_infinite_r)
          k_in = rcodcl1_k[face_id];
      }
      if (k_in > 0.5 * cs_math_infinite_r) {
        if (at_opt->meteo_profile == 1)
          k_in = cs_intprf(at_opt->met_1d_nlevels_d,
                           at_opt->met_1d_ntimes,
                           at_opt->z_dyn_met,
                           at_opt->time_met,
                           at_opt->ek_met,
                           z_in,
                           cs_glob_time_step->t_cur);

        else
          k_in = cpro_met_k[cell_id];
      }

      cs_real_t eps_in = cs_math_infinite_r;
      if (CS_F_(eps) != nullptr) {
        if (rcodcl1_eps[face_id] < 0.5 * cs_math_infinite_r)
          eps_in = rcodcl1_eps[face_id];
      }
      if (eps_in > 0.5 * cs_math_infinite_r) {
        if (at_opt->meteo_profile == 1)
          eps_in = cs_intprf(at_opt->met_1d_nlevels_d,
                             at_opt->met_1d_ntimes,
                             at_opt->z_dyn_met,
                             at_opt->time_met,
                             at_opt->ep_met,
                             z_in,
                             cs_glob_time_step->t_cur);

        else
          eps_in = cpro_met_eps[cell_id];
      }

      cs_real_t theta_in = 0.;
      if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] >= 1) {
        if (rcodcl1_theta[face_id] < 0.5 * cs_math_infinite_r)
          theta_in = rcodcl1_theta[face_id];
        else if (at_opt->meteo_profile == 1)
          theta_in = cs_intprf(at_opt->met_1d_nlevels_t,
                               at_opt->met_1d_ntimes,
                               at_opt->z_temp_met,
                               at_opt->time_met,
                               at_opt->pot_t_met,
                               z_in,
                               cs_glob_time_step->t_cur);

        else
          theta_in = cpro_met_potemp[cell_id];
      }

      cs_real_t vel_dot_n =
        cs_math_3_dot_product(vel_in, b_face_u_normal[face_id]);

      /* We update the boundary type if automatic setting is on
       * We update the Dirichlet value if not already specified by the user
       * */
      if (iautom[face_id] >= 1) {
        if (vel_dot_n > cs_math_epzero)
          bc_type[face_id] = CS_OUTLET;
        else
          if (bc_type[face_id] == 0)
            bc_type[face_id] = CS_INLET;
      }

      cs_real_t vel_dir[3];

      /* Normalized velocity direction */
      cs_math_3_normalize(vel_in, vel_dir);

      cs_real_t rij_loc[6];
      if (f_met_rij == nullptr) {
        rij_loc[0] = 2. / 3. * k_in;
        rij_loc[1] = 2. / 3. * k_in;
        rij_loc[2] = 2. / 3. * k_in;
        rij_loc[3] = 0.; // Rxy
        rij_loc[4] = -sqrt(cs_turb_cmu) * k_in * vel_dir[1]; // Ryz
        rij_loc[5] = -sqrt(cs_turb_cmu) * k_in * vel_dir[0]; // Rxz

      }
      else
        for (cs_lnum_t i = 0; i < 6; i++)
          rij_loc[i] = cpro_met_rij[cell_id][i];

      if (   bc_type[face_id] == CS_INLET
          || bc_type[face_id] == CS_CONVECTIVE_INLET) {

        /* If not already specified */
        for (cs_lnum_t i = 0; i < 3; i++) {
          if (rcodcl1_vel[i*n_b_faces + face_id] > cs_math_infinite_r * 0.5)
            rcodcl1_vel[i*n_b_faces + face_id] = vel_in[i];
        }

        /* Turbulence inlet */
        cs_turbulence_bc_set_uninit_inlet(face_id, k_in, rij_loc, eps_in);

        /* Thermal scalar and humid atmosphere variables */
        if (f_th != nullptr) {

          if (rcodcl1_theta[face_id] > 0.5 * cs_math_infinite_r)
            rcodcl1_theta[face_id] = theta_in;

          /*  Humid Atmosphere */
          if (rcodcl1_qw != nullptr) {
            if (rcodcl1_qw[face_id] > 0.5 * cs_math_infinite_r) {
              cs_real_t qw_in;
              if (at_opt->meteo_profile == 1)
                qw_in = cs_intprf(at_opt->met_1d_nlevels_t,
                                  at_opt->met_1d_ntimes,
                                  at_opt->z_temp_met,
                                  at_opt->time_met,
                                  at_opt->qw_met,
                                  z_in,
                                  cs_glob_time_step->t_cur);

              else
                qw_in = cpro_met_qv[cell_id];
              rcodcl1_qw[face_id] = qw_in;

            }
          }
          if (rcodcl1_nc != nullptr) {
            if (rcodcl1_nc[face_id] > 0.5 * cs_math_infinite_r) {
              cs_real_t nc_in;
              if (at_opt->meteo_profile == 1)
                nc_in = cs_intprf(at_opt->met_1d_nlevels_t,
                                  at_opt->met_1d_ntimes,
                                  at_opt->z_temp_met,
                                  at_opt->time_met,
                                  at_opt->ndrop_met,
                                  z_in,
                                  cs_glob_time_step->t_cur);

              else
                nc_in = cpro_met_nc[cell_id];
              rcodcl1_nc[face_id] = nc_in;
            }
          }

        }

      } /* End of inlets */

      /* Large scale forcing with momentum source terms
       * ---------------------------------------------- */
      if (at_opt->open_bcs_treatment > 0) {

        if (iautom[face_id] >= 1) {

          /* Dirichlet on the pressure: expressed in solved pressure directly
           * (not in total pressure), that is why -1 is used
           * (transformed as 1 in cs_boundary_conditions_type). */
          icodcl_p[face_id] = -1;
          rcodcl1_p[face_id] = CS_F_(p)->bc_coeffs->a[face_id];

          /* Dirichlet on turbulent variables */
          cs_turbulence_bc_set_uninit_inlet(face_id, k_in, rij_loc, eps_in);

          if (iautom[face_id] == 1) {

            /* Homogeneous Neumann on the velocity */
            icodcl_vel[face_id] = 3;
            for (cs_lnum_t i = 0; i < 3; i++)
              rcodcl1_vel[i*n_b_faces + face_id] = 0.;
          }
          else if (iautom[face_id] == 2) {

            /* Dirichlet on the velocity */
            icodcl_vel[face_id] = 1;
            for (cs_lnum_t i = 0; i < 3; i++)
              rcodcl1_vel[i*n_b_faces + face_id] = vel_in[i];
          }
        }
      } /* End of open BCs */
    }

    /* Conversion Temperature to potential temperature for Dirichlet and
     * wall boundary conditions
     *
     * if icodcl < 0 it is directly expressed in term of potential temperature
     * so no need of conversion. */
    if (icodcl_theta != nullptr) {

      if (icodcl_theta[face_id] < 0)
        icodcl_theta[face_id] = cs::abs(icodcl_theta[face_id]);
      else if (  (icodcl_theta[face_id] == 1
               || icodcl_theta[face_id] == 5 || icodcl_theta[face_id] == 6)
         && rcodcl1_theta[face_id] < 0.5 * cs_math_infinite_r) {

        cs_real_t z_in = b_face_cog[face_id][2];
        cs_real_t pp;
        cs_real_t dum1;
        cs_real_t dum2;
        if (at_opt->meteo_profile == 0)
          cs_atmo_profile_std(0., /* z_ref */
                              phys_pro->p0,
                              phys_pro->t0,
                              z_in,
                              &pp, &dum1, &dum2);

        /* Pressure profile from meteo file: */
        else if (at_opt->meteo_profile == 1)
          pp = cs_intprf(at_opt->met_1d_nlevels_t,
                         at_opt->met_1d_ntimes,
                         at_opt->z_temp_met,
                         at_opt->time_met,
                         at_opt->hyd_p_met,
                         z_in,
                         cs_glob_time_step->t_cur);

        else
          pp = cpro_met_p[cell_id]
            - cpro_met_rho[cell_id] * grav[2] * (cell_cen[cell_id][2] - z_in);

        /* Convert from temperature in Kelvin to potential temperature */
        rcodcl1_theta[face_id] *= pow(ps/pp, rscp);
      }
    }
  } /* End loop of boundary faces */

  /* Inlet BCs for thermal turbulent fluxes
   * -------------------------------------- */
  if (at_opt->meteo_profile == 2) {

    cs_field_t *f_tf
      = cs_field_by_composite_name_try("temperature", "turbulent_flux");

    if (f_tf != nullptr) {
      int *icodcl_tf = f_tf->bc_coeffs->icodcl;
      cs_real_t *rcodcl1_tf = f_tf->bc_coeffs->rcodcl1;

      cs_real_3_t *muptp =
        (cs_real_3_t *)(cs_field("meteo_temperature_turbulent_flux")->val);
      for (cs_lnum_t face_id = 0; face_id < n_b_faces; face_id++) {

        if (   bc_type[face_id] == CS_INLET
            || bc_type[face_id] == CS_CONVECTIVE_INLET) {

          cs_lnum_t cell_id = b_face_cells[face_id];
          icodcl_tf[face_id] = 1;
          for (cs_lnum_t k = 0; k < f_tf->dim; k++)
            rcodcl1_tf[k*n_b_faces+face_id] = muptp[cell_id][k];
        }
      }
    }

  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Initialize meteo profiles if no meteo file is given.
 */
/*----------------------------------------------------------------------------*/

void
cs_atmo_init_meteo_profiles(void)
{
  /* Some turbulence constants */
  cs_real_t kappa = cs_turb_xkappa;

  cs_atmo_option_t *aopt = &_atmo_option;
  cs_fluid_properties_t *phys_pro = cs_get_glob_fluid_properties();

  /* potential temp at ref */
  cs_real_t ps = cs_glob_atmo_constants->ps;
  cs_real_t rair = phys_pro->r_pg_cnst;
  cs_real_t cp0 = phys_pro->cp0;
  cs_real_t rscp = rair/cp0;
  cs_real_t g = cs_math_3_norm(cs_glob_physical_constants->gravity);
  if (g <= 0.)
    bft_error(__FILE__, __LINE__, 0,
              _("Atmo meteo profiles: gravity must not be 0."));

  /* Reference fluid properties set from meteo values */
  phys_pro->p0 = aopt->meteo_psea;
  phys_pro->t0 = aopt->meteo_t0; /* ref temp T0 */

  /* Compute reference q_l, theta_liq and rho */
  cs_real_t t_c = aopt->meteo_t0 - cs_physical_constants_celsius_to_kelvin;
  cs_real_t q_sat = cs_air_yw_sat(t_c, aopt->meteo_psea);
  aopt->meteo_ql0 = cs::max(aopt->meteo_qw0 - q_sat, 0.);
  cs_real_t rvsra = phys_pro->rvsra;
  cs_real_t rhum = rair*(1. + (rvsra - 1.)*(aopt->meteo_qw0 - aopt->meteo_ql0)
                        - aopt->meteo_ql0);
  phys_pro->ro0 = phys_pro->p0/(rhum * aopt->meteo_t0); /* ref density T0 */
  cs_real_t clatev = phys_pro->clatev;
  cs_real_t theta0 = (aopt->meteo_t0 - clatev/cp0 * aopt->meteo_ql0)
                   * pow(ps/ aopt->meteo_psea, rscp);

  cs_real_t z0 = aopt->meteo_z0;
  cs_real_t zref = aopt->meteo_zref;
  bool is_humid = (cs_glob_physical_model_flag[CS_ATMOSPHERIC] == 2);

  cs_real_t prt = 1.;
  if (CS_F_(t) != nullptr)
    prt = CS_F_(t)->get_key_double("turbulent_schmidt");

  cs_real_t scht = 1.;
  cs_field_t *f_qw = cs_field_try("ym_water");
  if (f_qw != nullptr)
    scht = f_qw->get_key_double("turbulent_schmidt");

  if (!is_humid)
    aopt->meteo_qwstar = 0.;

  if (aopt->meteo_ustar0 <= 0. && aopt->meteo_uref <= 0. && aopt->meteo_u1 <= 0.
      && aopt->meteo_u2 <= 0.)
    bft_error(__FILE__,
              __LINE__,
              0,
              _("Meteo preprocessor: meteo_ustar0 or meteo_uref"
                " or velocity measurements."));

  if (aopt->meteo_ustar0 > 0. && aopt->meteo_uref > 0.) {
  /* Recompute LMO inverse */

    /* U+ */
    cs_real_t up = aopt->meteo_uref / aopt->meteo_ustar0;

    /* U+ if neutral, dlmo = 0 */
    cs_real_t up_l = cs_mo_psim(zref + z0,
                                z0,
                                0.) / kappa;

    cs_real_t dlmo = 0.;
    cs_real_t error = up_l - up;

    /* Bisection */
    cs_real_t dl_min = -1.e6;
    cs_real_t dl_max =  1.e6;
    cs_real_t tol = 1e-6;
    int it;
    int it_max = 1000;
    for (it = 0;
         it < it_max && cs::abs(error) > tol && 0.5*(dl_max - dl_min) > tol;
         it++) {
      cs_real_t dl_mid = 0.5 * (dl_min + dl_max);

      cs_real_t error_min = cs_mo_psim(zref + z0,
                                       z0,
                                       dl_min) / kappa - up;
      cs_real_t error_mid = cs_mo_psim(zref + z0,
                                       z0,
                                       dl_mid) / kappa - up;

      /* The solution is between min and mid */
      if (error_min * error_mid < 0) {
        dl_max = dl_mid;
        if (cs::abs(error_min) < cs::abs(error_mid)) {
          dlmo = dl_min;
          error = error_min;
        }
        else {
          dlmo = dl_mid;
          error = error_mid;
        }
      }
      /* The solution is between mid and max */
      else {
        cs_real_t error_max = cs_mo_psim(zref + z0,
                                         z0,
                                         dl_max) / kappa - up;
        dl_min = dl_mid;
        if (cs::abs(error_mid) < cs::abs(error_max)) {
          dlmo = dl_mid;
          error = error_mid;
        }
        else {
          dlmo = dl_max;
          error = error_max;
        }
      }
#if 0
      bft_printf("IT %d: dlmo = %f, error = %f\n", it, dlmo, error);
#endif
    }

    if (it == it_max) {
      cs_base_warn(__FILE__, __LINE__);
      bft_printf
        (_("Meteo preprocessor did not converge to find inverse\n"
           "of LMO length, current value is %f.\n"
           "Please, check reference velocity, reference altitude and ustar\n"),
         dlmo);
    }

    aopt->meteo_dlmo = dlmo;
  }

  /* Compute ground friction velocity from dlmo and uref */
  if (aopt->meteo_ustar0 < 0.)
    aopt->meteo_ustar0 =
      aopt->meteo_uref * kappa
      / cs_mo_psim(zref + z0,
                   z0,
                   aopt->meteo_dlmo);

  /* Compute uref from ground friction velocity and dlmo */
  if (aopt->meteo_uref < 0. && zref > 0.)
    aopt->meteo_uref =   aopt->meteo_ustar0 / kappa
                       * cs_mo_psim(zref + z0, z0, aopt->meteo_dlmo);

  /* LMO inverse, ustar at ground */
  cs_real_t dlmo = aopt->meteo_dlmo;
  cs_real_t ustar0 = aopt->meteo_ustar0;

  /* Compute qwstar from evaporation */
  if ((aopt->meteo_qwstar > 0.5*DBL_MAX) && (aopt->meteo_evapor < 0.5*DBL_MAX))
    aopt->meteo_qwstar = aopt->meteo_evapor / (ustar0 * phys_pro->ro0);

  /* Deduce evaporation */
  if (aopt->meteo_evapor > 0.5*DBL_MAX)
    aopt->meteo_evapor = aopt->meteo_qwstar * (ustar0 * phys_pro->ro0);

  /* Note: rvsra - 1 = 0.61 */
  aopt->meteo_tstar = cs_math_pow2(ustar0) * theta0 * dlmo / (kappa * g)
                      - (phys_pro->rvsra - 1.) * theta0 * aopt->meteo_qwstar;
  if ((aopt->meteo_zu1 < 0. && aopt->meteo_u1 > 0.)
      || (aopt->meteo_zu2 < 0. && aopt->meteo_u2 > 0.))
    bft_error(__FILE__,
              __LINE__,
              0,
              _("When computing idealised atmospheric profiles,\n"
                "No heights are provided for velocities u1 and u2."));
  if ((aopt->meteo_zu1 > 0. && aopt->meteo_t1 < 0.)
      || (aopt->meteo_zu2 > 0. && aopt->meteo_t2 < 0.))
    bft_error(__FILE__,
              __LINE__,
              0,
              _("When computing idealised atmospheric profiles,\n"
                "No temperature measurements are provided."));
  if ((aopt->meteo_zu1 > 0. && aopt->meteo_qw1 > 0.5*DBL_MAX && is_humid)
      || (aopt->meteo_zu2 > 0. && aopt->meteo_qw2 > 0.5*DBL_MAX && is_humid))
    bft_error(__FILE__,
              __LINE__,
              0,
              _("When computing idealised atmospheric profiles,\n"
                "No humidity measurements are provided, though humid "
                "atmosphere is selected."));
  cs_real_t u1  = aopt->meteo_u1;
  cs_real_t u2  = aopt->meteo_u2;
  cs_real_t z1  = aopt->meteo_zu1;
  cs_real_t z2  = aopt->meteo_zu2;
  cs_real_t t1  = aopt->meteo_t1;
  cs_real_t t2  = aopt->meteo_t2;
  cs_real_t qw1 = aopt->meteo_qw1;
  cs_real_t qw2 = aopt->meteo_qw2;
  if ((u1 > 0.) || (u2 > 0.)) {
    cs_base_warn(__FILE__, __LINE__);
    bft_printf(_("Meteo preprocessor uses u1=%17.9e, u2=%17.9e\n"
                 "collected at z1=%17.9e [m], z2=%17.9e [m]\n"),
               u1,
               u2,
               z1,
               z2);

    cs_real_t du1u2 = u2 - u1;
    cs_real_t dt1t2 = t2 - t1; /* Should be negative for unstable case */
    cs_real_t tmoy  = (t1 + t2) * 0.5; /* Proxy for Lmo */

    cs_real_t dqw1qw2 = qw2 - qw1; /* is zero by default */

    cs_real_t tol = 1e-12;
    int it;
    int it_max = 1000;

    /* Neutral Assumption */
    cs_real_t dlmos = 0.; /* dlmos = dlmo starts */
    cs_real_t dlmou = 0.; /* dlmou = dlmo updated */
    cs_real_t err   = 1.; /* in order to enter the loop */
    for (it = 0; it < it_max && cs::abs(err) > tol; it++) {
      if (it != 0) {
        dlmos = dlmou;
      }
      cs_real_t ustaru  = kappa * du1u2 / (cs_mo_psim(z2, z1, dlmos));
      cs_real_t tstaru  = kappa * dt1t2 / (cs_mo_psih(z2, z1, dlmos, prt));
      cs_real_t qwstaru = kappa * dqw1qw2 / (cs_mo_psih(z2, z1, dlmos, scht));
      /* Note: rvsra - 1 = 0.61 */
      dlmou = kappa * (g / tmoy) * (tstaru
                                   + (phys_pro->rvsra - 1.) * tmoy * qwstaru)
              / (ustaru * ustaru);
      err = dlmou - dlmos;
    }
    if (it == it_max) {
      cs_base_warn(__FILE__, __LINE__);
      bft_printf(_("Meteo preprocessor did not converge to find inverse\n"
                   "of LMO length, current value is %f.\n"),
                 dlmou);
    }

    /* Update ustar and tstar */
    aopt->meteo_dlmo   = dlmou;
    aopt->meteo_ustar0 = kappa * du1u2 / (cs_mo_psim(z2, z1, dlmou));
    aopt->meteo_tstar  = kappa * dt1t2 / (cs_mo_psih(z2, z1, dlmou, prt));
    aopt->meteo_qwstar = kappa * dqw1qw2 / (cs_mo_psih(z2, z1, dlmou, scht));
    aopt->meteo_evapor = aopt->meteo_qwstar * (ustar0 * phys_pro->ro0);
    //FIXME conversion theta->T
    aopt->meteo_t0     = t1
      - aopt->meteo_tstar * cs_mo_psih(z1 + z0, z0, dlmo, prt) / kappa;
    aopt->meteo_qw0    = qw1
      - aopt->meteo_qwstar * cs_mo_psih(z1 + z0, z0, dlmo, scht) / kappa;
    aopt->meteo_z0     = z1 * exp(-cs_turb_xkappa * u1
        / aopt->meteo_ustar0);
  }

  switch (aopt->projection_type) {
  case CS_ATMO_PROJ_UNDEF:
      bft_printf(" No projection type set.\n");
      aopt->x_origin = 0.;
      aopt->y_origin = 0.;
      break;
  case CS_ATMO_PROJ_LAMBERT_93:
      bft_printf(" Projection is Lambert 93\n");
      break;

  case CS_ATMO_PROJ_UTM:
      if (aopt->utm_zone > 0)
          bft_printf(" Projection is UTM zone %d\n", aopt->utm_zone);
      else
          bft_printf(" Projection is UTM with auto zone detection\n");
      break;

  case CS_ATMO_PROJ_TAN:
      bft_printf(" Projection is tangential\n");
      break;

  default:
      bft_printf(" Unknown projection type: %d\n", aopt->projection_type);
      break;
  }

  bool l93_coord_defined = (
    (aopt->x_l93 < 0.5*cs_math_big_r) &&
    (aopt->y_l93 < 0.5*cs_math_big_r)
  );

  bool origin_coord_defined = (
    (aopt->x_origin < 0.5*cs_math_big_r) &&
    (aopt->y_origin < 0.5*cs_math_big_r)
  );

  bool wgs_coord_defined= (
    (aopt->longitude < 0.5*cs_math_big_r) &&
    (aopt->latitude  < 0.5*cs_math_big_r)
  );

  if (l93_coord_defined && !origin_coord_defined) {
    aopt->x_origin = aopt->x_l93;
    aopt->y_origin = aopt->y_l93;
    origin_coord_defined = (
      (aopt->x_origin < 0.5*cs_math_big_r) &&
      (aopt->y_origin < 0.5*cs_math_big_r)
    );
  }

  /* Center of the domain */
  /* if neither latitude/longitude nor lambert coordinates are given */
  if (!origin_coord_defined && !wgs_coord_defined) {
    bft_printf(" Neither latitude nor center of domain origin was given \n");
    bft_printf(" It is set by default to 45°N 3°E\n");
    aopt->latitude = 45.;
    aopt->longitude = 3.;

    if (aopt->projection_type == CS_ATMO_PROJ_LAMBERT_93)
      _convert_from_wgs84_to_l93();

    cs_atmo_projection(CS_ATMO_PROJ_WGS84,
                       aopt->projection_type,
                       aopt->latitude,
                       aopt->longitude,
                       &aopt->x_origin,
                       &aopt->y_origin,
                       aopt->utm_zone);
  }
  /* else if latitude/longitude are given */
  else if (!origin_coord_defined && wgs_coord_defined) {
    bft_printf(" Latitude and longitude were given,\n"
               " domain origin's coordinates are automatically computed\n");

    if (aopt->projection_type == CS_ATMO_PROJ_LAMBERT_93)
      _convert_from_wgs84_to_l93();

    cs_atmo_projection(CS_ATMO_PROJ_WGS84,
                       aopt->projection_type,
                       aopt->latitude,
                       aopt->longitude,
                       &aopt->x_origin,
                       &aopt->y_origin,
                       aopt->utm_zone);
  }
  /* All other cases */
  else{
    bft_printf(" Lambert coordinates were given,\n"
               " latitude and longitude are automatically computed\n");

    if (aopt->projection_type == CS_ATMO_PROJ_LAMBERT_93)
      _convert_from_l93_to_wgs84();

    cs_atmo_projection(aopt->projection_type,
                       CS_ATMO_PROJ_WGS84,
                       aopt->x_origin,
                       aopt->y_origin,
                       &aopt->longitude,
                       &aopt->latitude,
                       aopt->utm_zone);
  }

  /* BL height according to Marht 1982 formula */
  /* value of C=0.2, 0.185, 0.06, 0.14, 0.07, 0.04 */

  if (aopt->meteo_zi < 0) {
    cs_real_t zi_coef = 0.2;
    cs_real_t corio_f = 4. * cs_math_pi / 86164.
                         * sin(aopt->latitude * cs_math_pi / 180.);
    aopt->meteo_zi = zi_coef * ustar0 / fabs(corio_f);
  }

  /* Force the computation of z_ground */
  aopt->compute_z_ground = true;

  if (is_humid && aopt->meteo_qw0 < 0. && aopt->meteo_qw1 < 0
      && aopt->meteo_qw2 < 0)
    bft_error(__FILE__,
              __LINE__,
              0,
              _("Meteo preprocessor: at least one information is required\n"
                "for humidity field preprocessing (qw0 || qw1 || qw2)."));

  bft_printf("\n Meteo preprocessing values for computation:\n"
             " dlmo=%17.9e\n z0=%17.9e\n ustar=%17.9e\n tstar=%17.9e\n"
             " qwstar=%17.9e\n t0=%17.9e\n qw0=%17.9e\n ql0=%17.9e\n"
             " zi=%17.9e\n"
             " longitude=%17.9e\n latitude=%17.9e\n"
             " x_l93=%17.9e\n y_l93=%17.9e\n"
             " domain_orientation=%17.9e\n",
             aopt->meteo_dlmo,
             aopt->meteo_z0,
             aopt->meteo_ustar0,
             aopt->meteo_tstar,
             aopt->meteo_qwstar,
             aopt->meteo_t0,
             aopt->meteo_qw0,
             aopt->meteo_ql0,
             aopt->meteo_zi,
             aopt->longitude,
             aopt->latitude,
             aopt->x_l93,
             aopt->y_l93,
             aopt->domain_orientation);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute meteo profiles if no meteo file is given.
 */
/*----------------------------------------------------------------------------*/

void
cs_atmo_compute_meteo_profiles(void)
{
  cs_domain_t *domain = cs_glob_domain;
  cs_mesh_t *m = domain->mesh;
  cs_mesh_quantities_t *mq = domain->mesh_quantities;

  const int *restrict c_disable_flag = (mq->has_disable_flag) ?
    mq->c_disable_flag : nullptr;

  const cs_real_3_t *restrict cell_cen = mq->cell_cen;

  /* In the log */
  bft_printf(" Computing meteo profiles from large scale meteo data\n\n");

  /* Get fields */
  cs_real_t *cpro_met_potemp = cs_field("meteo_pot_temperature")->val;
  cs_real_3_t *cpro_met_vel
    = (cs_real_3_t *) (cs_field("meteo_velocity")->val);
  cs_real_t *cpro_met_k = cs_field("meteo_tke")->val;
  cs_real_t *cpro_met_eps = cs_field("meteo_eps")->val;
  cs_field_t *f_met_qw = cs_field_try("meteo_humidity");

  /* Some turbulence constants */
  cs_real_t kappa = cs_turb_xkappa;
  cs_real_t cmu = cs_turb_cmu;

  cs_atmo_option_t *aopt = &_atmo_option;
  cs_real_t z0 = aopt->meteo_z0;

  const cs_fluid_properties_t *phys_pro = cs_get_glob_fluid_properties();
  /* potential temp at ref */
  cs_real_t ps = cs_glob_atmo_constants->ps;
  cs_real_t rair = phys_pro->r_pg_cnst;
  cs_real_t cp0 = phys_pro->cp0;
  cs_real_t rscp = rair/cp0;
  cs_real_t clatev = phys_pro->clatev;
  cs_real_t theta0 = (aopt->meteo_t0 - clatev/cp0 * aopt->meteo_ql0)
                   * pow(ps/ aopt->meteo_psea, rscp);

  /* LMO inverse, ustar at ground */
  cs_real_t dlmo = aopt->meteo_dlmo;
  cs_real_t ustar0 = aopt->meteo_ustar0;
  cs_real_t angle = (aopt->meteo_angle - aopt->domain_orientation);

  /* Friction temperature */
  cs_real_t tstar = aopt->meteo_tstar;
  cs_real_t prt = 1.;
  if (CS_F_(t) != nullptr)
    prt = CS_F_(t)->get_key_double("turbulent_schmidt");

  /* Humidity field */

  cs_real_t qw0    = aopt->meteo_qw0;
  cs_real_t qwstar = aopt->meteo_qwstar;

  /* Variables used for clipping */
  cs_real_t ri_max = cs_math_big_r;
  cs_real_t z_lim = cs_math_big_r;
  cs_real_t u_met_min= cs_math_big_r;
  cs_real_t theta_met_min= cs_math_big_r;

  cs_real_t *z_ground = nullptr;
  if (aopt->compute_z_ground == true) {

    cs_field_t *f_z_ground = cs_field("z_ground");

    /* Do not recompute in case of restart */
    int nt_loc = cs_glob_time_step->nt_cur - cs_glob_time_step->nt_prev;
    int has_restart = cs_restart_present();
    if (has_restart == 1 && nt_loc <= 1) {
      cs_restart_t *rp = cs_restart_create("main.csc",
                                           nullptr,
                                           CS_RESTART_MODE_READ);

      int retval = cs_restart_read_field_vals(rp,
                                              f_z_ground->id,
                                              0);    /* current value */

      cs_restart_destroy(&rp);
      if (retval != CS_RESTART_SUCCESS)
        has_restart = 0;
    }

    /* z_ground needs to be computed? */
    if (has_restart == 0 && nt_loc <= 1)
      cs_atmo_z_ground_compute();

    z_ground = f_z_ground->val;
  }

  cs_array<cs_real_t> dlmo_var(m->n_cells_with_ghosts);

  for (cs_lnum_t cell_id = 0; cell_id < m->n_cells_with_ghosts; cell_id++) {
    dlmo_var[cell_id] = 0.0;
  }

  /* For DRSM models store Rxz/k */
  cs_real_6_t *cpro_met_rij = nullptr;
  cs_field_t *f_met_rij = cs_field_try("meteo_rij");
  if (f_met_rij != nullptr)
    cpro_met_rij = (cs_real_6_t *) (f_met_rij->val);

  /* Turbulent heat flux of the surface layer (used at inlets) */
  cs_real_3_t *cpro_met_ut = nullptr;
  cs_field_t *f_met_ut = cs_field_try("meteo_temperature_turbulent_flux");
  if (f_met_ut != nullptr)
    cpro_met_ut = (cs_real_3_t *)(f_met_ut->val);

  if (dlmo > 0)
    ri_max = 0.75; // Value chosen to limit buoyancy vs shear production

  /* Profiles */
  for (cs_lnum_t cell_id = 0; cell_id < m->n_cells; cell_id++) {

    cs_real_t z_grd = 0.;
    if (z_ground != nullptr)
      z_grd = z_ground[cell_id];

    /* Local elevation */
    cs_real_t z = cs::max(cell_cen[cell_id][2] - z_grd, 0.);

    if (c_disable_flag != nullptr)
      if (c_disable_flag[cell_id] == 1)
        z = 0.;

    /* Velocity profile */
    cs_real_t u_norm = ustar0 / kappa * cs_mo_psim(z+z0, z0, dlmo);

    cpro_met_vel[cell_id][0] = - sin(angle * cs_math_pi/180.) * u_norm;
    cpro_met_vel[cell_id][1] = - cos(angle * cs_math_pi/180.) * u_norm;

    /* Potential temperature profile
     * Note: same roughness as dynamics */
    cpro_met_potemp[cell_id] = theta0
                             + tstar / kappa * cs_mo_psih(z+z0, z0, dlmo,prt);

    /* Richardson flux number profile */
    // Note : ri_f = z/(Pr_t L) * phih/phim^2 = z/Lmo / phim
    cs_real_t ri_f = (z+z0) * dlmo / cs_mo_phim(z+z0, dlmo);

    /* TKE profile */
    cpro_met_k[cell_id] = cs_math_pow2(ustar0) / sqrt(cmu)
      * sqrt(1. - cs::min(ri_f, 1.));

    if (f_met_rij != nullptr) {
      cs_real_t vel_dir[3];
      cs_math_3_normalize(cpro_met_vel[cell_id], vel_dir);

      cs_real_t axz = -sqrt(cmu / (1. - cs::min(ri_f, ri_max)));
      cs_real_t k_in = cpro_met_k[cell_id];
      cpro_met_rij[cell_id][0] = 2. / 3. * k_in;
      cpro_met_rij[cell_id][1] = 2. / 3. * k_in;
      cpro_met_rij[cell_id][2] = 2. / 3. * k_in;
      cpro_met_rij[cell_id][3] = 0.; // Rxy
      cpro_met_rij[cell_id][4] = axz * k_in * vel_dir[1]; // Ryz
      cpro_met_rij[cell_id][5] = axz * k_in * vel_dir[0]; // Rxz
    }

    /* Constant flux layer: w'theta' = - u* theta* */
    if (cpro_met_ut != nullptr) {
      cpro_met_ut[cell_id][0] = 0.;
      cpro_met_ut[cell_id][1] = 0.;
      cpro_met_ut[cell_id][2] = - ustar0 * tstar;
    }

    /* epsilon profile */
    cpro_met_eps[cell_id] = cs_math_pow3(ustar0) / (kappa * (z+z0))
       * cs_mo_phim(z+z0, dlmo)*(1.-cs::min(ri_f, 1.));

    /* Very stable cases */
    if (ri_f > ri_max) {
      if (z < z_lim) {
        //Ri_f is an increasing monotonic function, so the lowest value of
        //z for which Ri_f>Ri_max is needed
        z_lim = z;
        u_met_min=u_norm;
        theta_met_min=cpro_met_potemp[cell_id];
      }
    }
  }

  cs::parall::min(z_lim, u_met_min, theta_met_min);
  if (f_met_qw != nullptr) {
    cs_real_t scht = 1.;
    cs_field_t *f_qw = cs_field_try("ym_water");
    if (f_qw != nullptr)
      scht = f_qw->get_key_double("turbulent_schmidt");

    for (cs_lnum_t cell_id = 0; cell_id < m->n_cells; cell_id++) {
      if (c_disable_flag != nullptr)
        if (c_disable_flag[cell_id] == 1)
          continue;

      cs_real_t z_grd = 0.;
      if (z_ground != nullptr)
        z_grd = z_ground[cell_id];
      cs_real_t z = cs::max(cell_cen[cell_id][2] - z_grd, 0.);

      f_met_qw->val[cell_id]
        = qw0 + qwstar / kappa * cs_mo_psih(z + z0, z0, dlmo, scht);
    }
  }

  /* Very stable cases, corresponding to mode 0 in the Python prepro */
  if (z_lim < 0.5*cs_math_big_r) {
    // Clipping only if there are cells to be clipped
    bft_printf("Switching to very stable clipping for meteo profile.\n");
    bft_printf("All altitudes above %f have been modified by clipping.\n",
               z_lim);
    for (cs_lnum_t cell_id = 0; cell_id < m->n_cells; cell_id++) {

      cs_real_t z_grd = 0.;
      if (z_ground != nullptr)
        z_grd = z_ground[cell_id];

      cs_real_t z = cs::max(cell_cen[cell_id][2] - z_grd, 0.);
      if (z >= z_lim) {
         /* mode = 0 is ustar=cst */
        dlmo_var[cell_id] = dlmo * (z_lim + z0) / (z + z0);

        /* Velocity profile */
        cs_real_t u_norm =   u_met_min + ustar0 / kappa
                           * cs_mo_phim(z_lim + z0, dlmo)
                           * log((z+z0) / (z_lim+z0));

        cpro_met_vel[cell_id][0] = - sin(angle * cs_math_pi/180.) * u_norm;
        cpro_met_vel[cell_id][1] = - cos(angle * cs_math_pi/180.) * u_norm;

       /* Potential temperature profile
        * Note: same roughness as dynamics */
        cpro_met_potemp[cell_id] =   theta_met_min
                                   + tstar * (z_lim+z0) / kappa
                                     * cs_mo_phih(z_lim+z0, dlmo, prt)
                                     * (-1./(z+z0) + 1./(z_lim+z0));
       /* TKE profile
          ri_max is necessarily lower than 1, but cs::min might be useful if
          that changes in the future */
        cpro_met_k[cell_id] = cs_math_pow2(ustar0) / sqrt(cmu)
          * sqrt(1. - cs::min(ri_max, 1.));

        if (f_met_rij != nullptr) {
          cs_real_t vel_dir[3];
          cs_math_3_normalize(cpro_met_vel[cell_id], vel_dir);

          cs_real_t axz = -sqrt(cmu / (1. - cs::min(ri_max, 1.)));
          cs_real_t k_in = cpro_met_k[cell_id];
          cpro_met_rij[cell_id][0] = 2. / 3. * k_in;
          cpro_met_rij[cell_id][1] = 2. / 3. * k_in;
          cpro_met_rij[cell_id][2] = 2. / 3. * k_in;
          cpro_met_rij[cell_id][3] = 0.; // Rxy
          cpro_met_rij[cell_id][4] = axz * k_in * vel_dir[1]; // Ryz
          cpro_met_rij[cell_id][5] = axz * k_in * vel_dir[0]; // Rxz
        }

        /* epsilon profile */
        cpro_met_eps[cell_id]
          =   cs_math_pow3(ustar0) / kappa  * dlmo_var[cell_id]
            * (1- cs::min(ri_max, 1.)) / cs::min(ri_max, 1.);
      }
    }
  }
  _atmo_init_pressure_face();
  cs_atmo_hydrostatic_profiles_compute();
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the ground elevation.
 *
 *  This function solves the following transport equation on \f$ \varia \f$:
 *  \f[
 *  \dfrac{\partial \varia}{\partial t} + \divs \left( \varia \vect{g} \right)
 *      - \divs \left( \vect{V} \right) \varia = 0
 *  \f]
 *  where \f$ \vect{g} \f$ is the gravity field
 *
 *  The boundary conditions on \f$ \varia \f$ read:
 *  \f[
 *   \varia = z \textrm{ on walls}
 *  \f]
 *  \f[
 *   \dfrac{\partial \varia}{\partial n} = 0 \textrm{ elsewhere}
 *  \f]
 *
 *  Remarks:
 *  - a steady state is looked for.
 */
/*----------------------------------------------------------------------------*/

void
cs_atmo_z_ground_compute(void)
{
  /* Initialization
   * ============== */

  if (!_atmo_option.compute_z_ground)
    return;

  const cs_domain_t *domain = cs_glob_domain;
  const cs_mesh_t *m = domain->mesh;
  const cs_mesh_quantities_t *mq = domain->mesh_quantities;
  const cs_mesh_quantities_t *mq_g = cs_glob_mesh_quantities_g;
  const cs_lnum_t n_cells = m->n_cells;

  const cs_nreal_3_t *restrict i_face_u_normal = mq->i_face_u_normal;
  const cs_nreal_3_t *restrict b_face_u_normal = mq->b_face_u_normal;
  const cs_real_3_t *restrict b_face_cog = mq->b_face_cog;

  const int *bc_type = cs_glob_bc_type;

  const cs_real_t *restrict i_face_surf = mq->i_face_surf;
  const cs_real_3_t *restrict i_face_cog = mq_g->i_face_cog;
  const cs_real_t *restrict i_face_surf_g = mq_g->i_face_surf;
  const cs_real_t *restrict b_face_surf = mq->b_face_surf;
  const cs_mesh_adjacencies_t *ma = cs_glob_mesh_adjacencies;
  const cs_lnum_t *c2c = ma->cell_cells;
  const cs_lnum_t *c2c_idx = ma->cell_cells_idx;
  const cs_lnum_t *cell_i_faces = ma->cell_i_faces;
  const short int *cell_i_faces_sgn = ma->cell_i_faces_sgn;

  /* Pointer to z_ground field */
  cs_field_t *f = cs_field_try("z_ground");

  cs_real_t *restrict i_massflux
    = cs_field(f->get_key_int("inner_mass_flux_id"))->val;
  cs_real_t *restrict b_massflux
    = cs_field(f->get_key_int("boundary_mass_flux_id"))->val;

  cs_equation_param_t *eqp_p = cs_field_get_equation_param(f);

  cs_real_t normal[3];
  /* Normal direction is given by the gravity */
  cs_math_3_normalize((const cs_real_t *)(cs_glob_physical_constants->gravity),
                      normal);

  for (int i = 0; i < 3; i++)
    normal[i] *= -1.;

  /* Compute the mass flux due to V = - g / ||g||
   * ============================================ */

  for (cs_lnum_t face_id = 0; face_id < m->n_i_faces; face_id++) {
    i_massflux[face_id] =   cs_math_3_dot_product(normal,
                                                  i_face_u_normal[face_id])
                          * i_face_surf[face_id];
  }

  for (cs_lnum_t face_id = 0; face_id < m->n_b_faces; face_id++) {
    b_massflux[face_id] =   cs_math_3_dot_product(normal,
                                                  b_face_u_normal[face_id])
                          * b_face_surf[face_id];
  }

  /* Boundary conditions
   * =================== */

  cs_real_t *coefa = f->bc_coeffs->a;
  cs_real_t *coefb = f->bc_coeffs->b;
  cs_real_t *cofaf = f->bc_coeffs->af;
  cs_real_t *cofbf = f->bc_coeffs->bf;

  cs_real_t norm = 0.;
  cs_real_t ground_surf = 0.;

  /* Dirichlet at walls, homogeneous Neumann elsewhere */

  for (cs_lnum_t face_id = 0; face_id < m->n_b_faces; face_id++) {
    /* Dirichlet BCs */
    if ((bc_type[face_id] == CS_SMOOTHWALL || bc_type[face_id] == CS_ROUGHWALL)
        && b_massflux[face_id] <= 0.) {

      eqp_p->ndircl = 1;
      cs_real_t hint = 1. / mq->b_dist[face_id];
      cs_real_t pimp = cs_math_3_dot_product(b_face_cog[face_id], normal);

      cs_boundary_conditions_set_dirichlet_scalar(coefa[face_id],
                                                  cofaf[face_id],
                                                  coefb[face_id],
                                                  cofbf[face_id],
                                                  pimp,
                                                  hint,
                                                  cs_math_infinite_r);
      norm += cs_math_pow2(f->bc_coeffs->a[face_id]) * mq->b_face_surf[face_id];
      ground_surf += mq->b_face_surf[face_id];
    }
    /* Neumann Boundary Conditions */
    else {

      cs_real_t hint = 1. / mq->b_dist[face_id];
      cs_real_t qimp = 0.;

      cs_boundary_conditions_set_neumann_scalar(coefa[face_id],
                                                cofaf[face_id],
                                                coefb[face_id],
                                                cofbf[face_id],
                                                qimp,
                                                hint);

    }
  }

  /* Matrix
   * ====== */

  cs_array<cs_real_t> rovsdt(m->n_cells_with_ghosts, cs_alloc_mode);
  cs_array<cs_real_t> dpvar(m->n_cells_with_ghosts, cs_alloc_mode);
  cs_array<cs_real_t> rhs(m->n_cells_with_ghosts, cs_alloc_mode);

  for (cs_lnum_t cell_id = 0; cell_id < m->n_cells_with_ghosts; cell_id++) {
    rhs[cell_id] = 0.;
    rovsdt[cell_id] = 0.;
    dpvar[cell_id] = 0.;
  }

  if (cs_glob_porosity_from_scan_opt->use_staircase) {
    for (cs_lnum_t c_id = 0; c_id < n_cells; c_id++) {
      if (mq->c_disable_flag[c_id] != 0)
        continue;

      /* Interior faces */
      const cs_lnum_t s_id_i = c2c_idx[c_id];
      const cs_lnum_t e_id_i = c2c_idx[c_id+1];

      /* Loop on interior faces of cell c_id */
      for (cs_lnum_t cidx = s_id_i; cidx < e_id_i; cidx++) {
        const cs_lnum_t face_id = cell_i_faces[cidx];
        const short int sign = cell_i_faces_sgn[cidx];

        const cs_lnum_t c_id_adj = c2c[cidx]; /*adjacent cell address*/

        if (mq->c_disable_flag[c_id_adj] != 1)
          continue;

        /*cs_real_t i_wall_dist
          = - sign * cs_math_3_distance_dot_product(cell_cen[c_id_adj],
                                                    i_face_cog[face_id],
                                                    i_face_u_normal[face_id]);*/

        eqp_p->ndircl = 1;
        cs_real_t pimp = cs_math_3_dot_product(i_face_cog[face_id], normal);

        cs_real_t dot_ng
          = cs_math_3_dot_product(i_face_u_normal[face_id], normal);
        cs_real_t tsimp =   cs::max(- sign * dot_ng, 0.)
                          * i_face_surf_g[face_id];

        rhs[c_id] += tsimp * (pimp - f->val[c_id]); //explicit term
        rovsdt[c_id] += cs::max(tsimp, 0.); //implicit term

        norm += cs_math_pow2(pimp) * i_face_surf[face_id];
        ground_surf += i_face_surf[face_id];
      } /* loop on interior faces */
    } /* loop on cells */
  }

  cs::parall::max((eqp_p->ndircl));

  /* Norm
   * ==== */

  cs::parall::sum(norm, ground_surf);

  if (ground_surf > 0.)
    norm = sqrt(norm / ground_surf) * mq->tot_vol;
  else {
    bft_printf("No ground BC or no gravity:"
               " no computation of ground elevation.\n");
    return;
  }

  /* Solving
   * ======= */

  /* In case of a theta-scheme, set theta = 1;
     no relaxation in steady case either */
  cs_real_t inf_norm = 1.;

  /* Overall loop in order to ensure convergence */
  for (int sweep = 0; sweep < eqp_p->nswrsm && inf_norm > eqp_p->epsrsm;
       sweep++) {

    cs_equation_iterative_solve_scalar(0,   /* idtvar: no steady state algo */
                                       -1,  /* no over loops */
                                       f->id,
                                       nullptr,
                                       0,   /* iescap */
                                       0,   /* imucpp */
                                       norm,
                                       eqp_p,
                                       f->val_pre,
                                       f->val,
                                       f->bc_coeffs,
                                       i_massflux,
                                       b_massflux,
                                       i_massflux, /* viscosity, not used */
                                       b_massflux, /* viscosity, not used */
                                       i_massflux, /* viscosity, not used */
                                       b_massflux, /* viscosity, not used */
                                       nullptr,
                                       nullptr,
                                       nullptr,
                                       nullptr, /* icvfli (upwind) */
                                       rovsdt,
                                       rhs,
                                       f->val,
                                       dpvar,
                                       nullptr,
                                       nullptr);

    /* Compute the L_infinity norm */
    inf_norm = 0.;
    for (cs_lnum_t cell_id = 0; cell_id < n_cells; cell_id++) {
      //FIXME make this dimensionless
      inf_norm = fmax(inf_norm, fabs(f->val[cell_id]-f->val_pre[cell_id]));

      /* Current to previous */
      f->val_pre[cell_id] = f->val[cell_id];
    }

    cs::parall::max(inf_norm);
  }

}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute hydrostatic profiles of density and pressure.
 *
 *  This function solves the following transport equation on \f$ \varia \f$:
 *  \f[
 *  \divs \left( \grad \varia \right)
 *      = \divs \left( \dfrac{\vect{g}}{c_p \theta} \right)
 *  \f]
 *  where \f$ \vect{g} \f$ is the gravity field and \f$ \theta \f$
 *  is the potential temperature.
 *
 *  The solved variable is the pressure deviation from the reference
 *  hydrostatic pressure (based on the reference density \f$ \rho_0 \f$):
 *  \f$ \varia = P - p_0 - \rho_0 \vect{g} \cdot (\vect{x}-\vect{x}_0) \f$.
 *
 *  The boundary conditions on \f$ \varia \f$ read:
 *  \f[
 *   \varia = 0 \textrm{on the reference pressure face}
 *  \f]
 *  and Neumann elsewhere.
 */
/*----------------------------------------------------------------------------*/

void
cs_atmo_hydrostatic_profiles_compute(void)
{
  /* Initialization
   * ============== */

  cs_mesh_t *m = cs_glob_mesh;
  cs_mesh_quantities_t *mq = cs_glob_mesh_quantities;

  const cs_real_3_t *restrict cell_cen = mq->cell_cen;

  cs_physical_constants_t *phys_cst = cs_get_glob_physical_constants();
  cs_field_t *meteo_p_hyd = cs_field("algo:meteo_pressure_corrected");
  cs_field_t *meteo_pressure = cs_field("meteo_pressure");
  cs_field_t *potemp = cs_field("meteo_pot_temperature");
  cs_field_t *density = cs_field("meteo_density");
  cs_field_t *temp = cs_field("meteo_temperature");
  cs_equation_param_t *eqp_p = cs_field_get_equation_param(meteo_p_hyd);
  cs_atmo_option_t *aopt = &_atmo_option;
  cs_real_t *g_vec = phys_cst->gravity;
  cs_real_t g = cs_math_3_norm(g_vec);

  const cs_fluid_properties_t *fluid_props = cs_get_glob_fluid_properties();
  /* potential temp at ref */
  cs_real_t ps   = cs_glob_atmo_constants->ps;
  cs_real_t rair = fluid_props->r_pg_cnst;
  cs_real_t cp0  = fluid_props->cp0;
  cs_real_t ro0  = fluid_props->ro0;
  cs_real_t rscp = rair/cp0; /* Around 2/7 */
  cs_real_t tropopause_height = 11000.; /* in meters */

  const cs_velocity_pressure_model_t  *vp_model
    = cs_glob_velocity_pressure_model;
  const int idilat = vp_model->idilat;

  /* Reference pressure, applied at the reference point xyzp0 */

  cs_real_t p_ground = fluid_props->p0;

  int has_restart = cs_restart_present();
  int nt_loc = cs_glob_time_step->nt_cur - cs_glob_time_step->nt_prev;

  /* Indicate whether the pressure deviation field could be read;
     older checkpoints only hold the total meteo pressure. */
  int p_hyd_read = 0;

  if (has_restart == 1 &&  nt_loc <= 1) {
    cs_restart_t *rp = cs_restart_create("main.csc",
                                         nullptr,
                                         CS_RESTART_MODE_READ);

    int retval = cs_restart_read_field_vals(rp,
                                            meteo_p_hyd->id,
                                            0);    /* current value */

    if (retval == CS_RESTART_SUCCESS)
      p_hyd_read = 1;
    else
      retval = cs_restart_read_field_vals(rp,
                                          meteo_pressure->id,
                                          0);    /* current value */

    cs_restart_destroy(&rp);
    if (retval != CS_RESTART_SUCCESS)
      has_restart = 0;

  }

  /* Initialize temperature, pressure and density from neutral conditions
   *
   * p(z) = p0 (1 - g z / (Cp T0))^(Cp/R)
   * Note: Cp/R = gamma/(gamma-1)
   *=====================================================================*/

  for (cs_lnum_t cell_id = 0; cell_id < m->n_cells; cell_id++) {

    cs_real_t g_dot_x = cs_math_3_distance_dot_product(fluid_props->xyzp0,
                                                       cell_cen[cell_id],
                                                       g_vec);
    cs_real_t height = - g_dot_x / g;
    cs_real_t zt = fmin(height, tropopause_height);
    cs_real_t factor = fmax(1. - g * zt / (cp0 * aopt->meteo_t0), 0.);
    temp->val[cell_id] = aopt->meteo_t0 * factor;

    /* Do not overwrite pressure in case of restart */
    if (has_restart == 0) {
      meteo_pressure->val[cell_id] = p_ground * pow(factor, 1./rscp)
                          /* correction factor for z > 11000m */
                        * exp(- g/(rair*temp->val[cell_id]) * (height - zt));

      meteo_p_hyd->val[cell_id] =   meteo_pressure->val[cell_id]
                                  - p_ground - ro0 * g_dot_x;
    }
    else if (p_hyd_read == 1) {
      /* meteo_p_hyd has been read from the checkpoint:
         rebuild the meteo pressure from it */
      meteo_pressure->val[cell_id] =   p_ground + meteo_p_hyd->val[cell_id]
                                     + ro0 * g_dot_x;
    }
    else {
      /* Legacy checkpoint: only the total meteo pressure was read */
      meteo_p_hyd->val[cell_id] =   meteo_pressure->val[cell_id]
                                  - p_ground - ro0 * g_dot_x;
    }

    if (idilat > 0)
      temp->val[cell_id] =   potemp->val[cell_id]
                           * pow((meteo_pressure->val[cell_id]/ps), rscp);
    if (cs_glob_physical_model_flag[CS_ATMOSPHERIC]
        != CS_ATMO_CONSTANT_DENSITY)
      density->val[cell_id] =   meteo_pressure->val[cell_id]
                              / (rair * temp->val[cell_id]);
    else
      density->val[cell_id] = ro0;
  } // end init loop

  if (   (has_restart == 1 && nt_loc <= 1)
      || (cs_glob_physical_model_flag[CS_ATMOSPHERIC]
          == CS_ATMO_CONSTANT_DENSITY))
    return;

  /* Boussinesq hypothesis */
  if (idilat == 0) {
    bft_printf
      ("Meteo profiles are computed according to Boussinesq approximation.\n"
       "Using adiabatic profiles for temperature and pressure."
       "Density is computed accordingly.\n");
  }

  cs_array<cs_real_t> i_massflux(m->n_i_faces, cs_alloc_mode);
  cs_array<cs_real_t> b_massflux(m->n_b_faces, cs_alloc_mode);

  for (cs_lnum_t face_id = 0; face_id < m->n_i_faces; face_id++)
    i_massflux[face_id] = 0.;

  for (cs_lnum_t face_id = 0; face_id < m->n_b_faces; face_id++)
    b_massflux[face_id] = 0.;

  cs_array<cs_real_t> i_viscm(m->n_i_faces, cs_alloc_mode);

  cs_array<cs_real_t> b_viscm(m->n_b_faces, cs_alloc_mode);

  for (cs_lnum_t face_id = 0; face_id < m->n_i_faces; face_id++)
    i_viscm[face_id] = 0.;

  for (cs_lnum_t face_id = 0; face_id < m->n_b_faces; face_id++)
    b_viscm[face_id] = 0.;

  cs_array_2d<cs_real_t> f_ext(m->n_cells_with_ghosts, 3, cs_alloc_mode);
  cs_array_2d<cs_real_t> dfext(m->n_cells_with_ghosts, 3, cs_alloc_mode);

  /* The forcing is the deviation from the reference hydrostatic
     equilibrium: dfext = (rho - rho0) * g, and f_ext is kept at 0
     (_hydrostatic_pressure_compute uses f_ext + dfext). */

  for (cs_lnum_t cell_id = 0; cell_id < m->n_cells; cell_id++) {
    f_ext(cell_id, 0) = 0.;
    dfext(cell_id, 0) = (density->val[cell_id] - ro0)
                           * phys_cst->gravity[0];
    f_ext(cell_id, 1) = 0.;
    dfext(cell_id, 1) = (density->val[cell_id] - ro0)
                           * phys_cst->gravity[1];
    f_ext(cell_id, 2) = 0.;
    dfext(cell_id, 2) = (density->val[cell_id] - ro0)
                           * phys_cst->gravity[2];
  }

  /* Solving
   * ======= */

  cs_array<cs_real_t> rhs(m->n_cells_with_ghosts, cs_alloc_mode);

  cs_array<cs_real_t> dpvar(m->n_cells_with_ghosts, cs_alloc_mode);

  for (cs_lnum_t cell_id = 0; cell_id < m->n_cells; cell_id++) {
    dpvar[cell_id] = 0.;
    rhs[cell_id] = 0.;
  }

  cs_real_t inf_norm = 1.;
  int indhyd = 0;

  /* Loop to compute pressure profile */
  for (int sweep = 0;
       sweep < eqp_p->nswrsm && inf_norm > eqp_p->epsrsm;
       sweep++) {
    //FIXME 100 or nswrsm

    /* Update previous values of pressure for the convergence test */
    cs_field_current_to_previous(meteo_p_hyd);

    cs_hydrostatic_pressure_compute( m,
                                     mq,
                                    &indhyd,
                                     0, // iterns
                                     f_ext.data<cs_real_3_t>(),
                                     dfext.data<cs_real_3_t>(),
                                     meteo_p_hyd,
                                     i_massflux,
                                     b_massflux,
                                     dpvar,
                                     rhs);

    /* L infinity residual computation and forcing update */
    inf_norm = 0.;
    for (cs_lnum_t cell_id = 0; cell_id < m->n_cells; cell_id++) {
      inf_norm = fmax(fabs(  meteo_p_hyd->val[cell_id]
                           - meteo_p_hyd->val_pre[cell_id])/ps,
                      inf_norm);

      meteo_pressure->val[cell_id] =   p_ground + meteo_p_hyd->val[cell_id]
                                     + ro0 * cs_math_3_distance_dot_product
                                              (fluid_props->xyzp0,
                                               cell_cen[cell_id],
                                               g_vec);

      /* Boussinesq hypothesis: do not update adiabatic temperature profile */
      if (idilat > 0) {
        //TODO call cs_rho_humidair() instead, to be coherent in humid atmosphere
        temp->val[cell_id] =   potemp->val[cell_id]
                             * pow((meteo_pressure->val[cell_id]/ps), rscp);
      }

      /* dfext = (rho^k - rho0) * g */
      cs_real_t rho_k =   meteo_pressure->val[cell_id]
                        / (rair * temp->val[cell_id]);
      density->val[cell_id] = rho_k;

      dfext(cell_id, 0) = (rho_k - ro0) * g_vec[0];
      dfext(cell_id, 1) = (rho_k - ro0) * g_vec[1];
      dfext(cell_id, 2) = (rho_k - ro0) * g_vec[2];
    }

    if (cs_log_default_is_active()) {
      cs::parall::max(inf_norm);
      bft_printf
        (_("Meteo profiles: iterative process to compute hydrostatic pressure\n"
           "  sweep %d, L infinity norm (delta p) / ps =%e\n"), sweep, inf_norm);
    }
  } // end sweep loop

}

/*----------------------------------------------------------------------------*/
/*!
 * \brief This function set the file name of the meteo file.
 *
 * \param[in] file_name  name of the file.
 */
/*----------------------------------------------------------------------------*/

void
cs_atmo_set_meteo_file_name(const char *file_name)
{
  if (file_name == nullptr) {
    return;
  }

  CS_REALLOC(_atmo_option.meteo_file_name,
             strlen(file_name) + 1,
             char);

  strcpy(_atmo_option.meteo_file_name, file_name);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief 1D Radiative scheme - Solar data + zenithal angle)
 *
 * Compute:
 *   - zenithal angle
 *   - solar contant (with correction for earth - solar length)
 *   - albedo if above the sea
 *   (Use analytical formulae of Paltrige and Platt
 *              dev.in atm. science no 5)
 * \param[in]   latitude    latitude
 * \param[in]   longitude   longitude
 * \param[in]   squant      start day in the year
 * \param[in]   utc         Universal time (hour)
 * \param[in]   sea_id      sea index
 * \param[out]  albedo      albedo
 * \param[out]  za          zenithal angle
 * \param[out]  muzero      cosin of zenithal angle
 * \param[out]  omega       solar azimut angle
 * \param[out]  fo          solar constant
 */
/*----------------------------------------------------------------------------*/

void
cs_atmo_compute_solar_angles(cs_real_t latitude,
                             cs_real_t longitude,
                             cs_real_t squant,
                             cs_real_t utc,
                             int       sea_id,
                             cs_real_t *albedo,
                             cs_real_t *za,
                             cs_real_t *muzero,
                             cs_real_t *omega,
                             cs_real_t *fo)
{
  cs_atmo_option_t *at_opt = &_atmo_option;

  /* 1 - initializations */
  *fo = 1370.;

  /* Conversions sexagesimal-decimal */

  cs_real_t flat = latitude  *cs_math_pi/180.;
  cs_real_t flong = longitude * 4. / 60.;

  cs_real_t t00 = 2. * cs_math_pi * squant/365.;

  /* 2 - compute declinaison (maximum error < 3 mn) */

  cs_real_t decl
    =   0.006918 - 0.399912*cos(t00) + 0.070257*sin(t00)
      - 0.006758*cos(2.*t00) + 0.000907*sin(2.*t00) - 0.002697*cos(3.*t00)
      + 0.001480*sin(3.*t00);

  /* 3 - compute local solar hour
   * equation du temps     erreur maxi    35 secondes
   */

  cs_real_t eqt
    = (  0.000075 + 0.001868*cos(t00) - 0.032077*sin(t00)
       - 0.014615*cos(2.*t00) - 0.040849*sin(2.*t00)) * 12./cs_math_pi;

  cs_real_t local_time = utc + flong + eqt;

  /* Transformation local_time-radians */

  /* On retire cs_math_pi et on prend le modulo 2pi du resultat */
  cs_real_t hr = (local_time - 12.)*cs_math_pi/12.;
  if (local_time < 12.)
    hr = (local_time + 12.)*cs_math_pi/12.;

  /* 4 - compute of cosinus of the zenithal angle */

  *muzero = sin(decl)*sin(flat) + cos(decl)*cos(flat)*cos(hr);

  *za = acos(*muzero);

  /* 5 - compute solar azimut */
  *omega = 0.;
  if (cs::abs(sin(*za)) > cs_math_epzero) {
    /* Cosinus of the zimut angle */
    cs_real_t co = (sin(decl)*cos(flat)-cos(decl)*sin(flat)*cos(hr))/sin(*za);
    *omega = acos(co);
    if (local_time > 12.)
      *omega = 2. * cs_math_pi - acos(co);
  }
  *omega -= at_opt->domain_orientation * cs_math_pi / 180.;

  /* 5 - compute albedo at sea which depends on the zenithal angle */

  if (sea_id == 1) {
    cs_real_t ho = acos(*muzero);
    ho = 180.*(cs_math_pi/2. - ho)/cs_math_pi;
    if (ho < 8.5)
      ho = 8.5;
    if (ho > 60.)
      ho = 60.;
    *albedo = 3./ho;
  }

 /* 6 - Compute solar constant
    distance correction earth-sun
    corfo=(r0/r)**2
    precision better than e-04 */

  cs_real_t corfo
    =   1.000110 + 0.034221*cos(t00) + 0.001280*sin(t00)
      + 0.000719*cos(2.*t00) + 0.000077*sin(2.*t00);
  *fo *= corfo;

   /* Correction for very low zenithal angle */
   /* Optical air mass
    * cf. Kasten, F., Young, A.T., 1989. Revised optical air mass tables and
    * approximation formula.
    *
    * Note: old formula (LH74)
    * m = 35.0/sqrt(1224.0*muzero*muzero + 1.0) */
#if 1
   if (*muzero > 0)
     *muzero += 0.50572 * pow(96.07995-180./cs_math_pi * *za, -1.6364);
#endif
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set the Cohard and Pinty (1998) activation spectrum constants from
 *        a standard aerosol background.
 *
 * \param[in]  aerosol  aerosol background
 */
/*----------------------------------------------------------------------------*/

void
cs_atmo_set_cohard_pinty_aerosol(cs_atmo_cp_aerosol_t  aerosol)
{
  cs_atmo_option_t *at_opt = cs_glob_atmo_option;

  switch (aerosol) {

  case CS_ATMO_CP_AEROSOL_CONTINENTAL:
    at_opt->nucleation_cp_c    = 3270.;
    at_opt->nucleation_cp_k    = 1.56;
    at_opt->nucleation_cp_mu   = 0.7;
    at_opt->nucleation_cp_beta = 136.;
    break;

  case CS_ATMO_CP_AEROSOL_MARITIME:
    at_opt->nucleation_cp_c    = 1.3e8;
    at_opt->nucleation_cp_k    = 4.16;
    at_opt->nucleation_cp_mu   = 2.76;
    at_opt->nucleation_cp_beta = 1370.;
    break;

  case CS_ATMO_CP_AEROSOL_POLLUTED:
    /* Hudson and Li (1995); C = 8700 was used with Cohard and Pinty on
       the ParisFog case. */
    at_opt->nucleation_cp_c    = 1865.;
    at_opt->nucleation_cp_k    = 0.86;
    at_opt->nucleation_cp_mu   = 1.50;
    at_opt->nucleation_cp_beta = 6.80;
    break;

  default:
    bft_error(__FILE__, __LINE__, 0,
              _("%s: unknown aerosol background %d."),
              __func__, (int)aerosol);
    break;
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Print the atmospheric module options to setup.log.
 */
/*----------------------------------------------------------------------------*/

void
cs_atmo_log_setup(void)
{
  if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] == CS_ATMO_OFF)
    return;

  cs_atmo_option_t *at_opt = &_atmo_option;

  cs_log_printf(CS_LOG_SETUP,
                _("\n"
                  "Atmospheric module options\n"
                  "--------------------------\n\n"));

  switch(cs_glob_physical_model_flag[CS_ATMOSPHERIC]) {
    case CS_ATMO_CONSTANT_DENSITY:
      /* Constant density */
      cs_log_printf(CS_LOG_SETUP,
                  _("  Constant density\n\n"));
      break;
    case CS_ATMO_DRY:
      /* Dry */
      cs_log_printf(CS_LOG_SETUP,
                  _("  Dry atmosphere\n\n"));
      break;
    case CS_ATMO_HUMID:
      /* Humid */
      cs_log_printf(CS_LOG_SETUP,
                  _("  Humid atmosphere\n\n"));
      break;
    default:
      break;
  }

  if (at_opt->compute_z_ground > 0)
    cs_log_printf(CS_LOG_SETUP,
        _("  Compute ground elevation\n\n"));

  if (at_opt->open_bcs_treatment > 0)
    cs_log_printf(CS_LOG_SETUP,
        _("  Impose open BCs with momentum source terms\n"));

  if (at_opt->open_bcs_treatment == 2)
    cs_log_printf(CS_LOG_SETUP,
        _("  and impose profiles at ingoing faces\n\n"));

  /* Projection system */
  const char *proj_name = _("undefined");
  if (at_opt->projection_type == CS_ATMO_PROJ_WGS84)
    proj_name = _("WGS-84");
  else if (at_opt->projection_type == CS_ATMO_PROJ_LAMBERT_93)
    proj_name = _("Lambert-93");
  else if (at_opt->projection_type == CS_ATMO_PROJ_UTM)
    proj_name = _("UTM");
  else if (at_opt->projection_type == CS_ATMO_PROJ_TAN)
    proj_name = _("Tangential");

  cs_log_printf(CS_LOG_SETUP,
                _("  Projection system:                     %s\n"),
                proj_name);
  if (at_opt->projection_type == CS_ATMO_PROJ_UTM) {
    cs_log_printf(CS_LOG_SETUP,
                  _("    UTM Zone:                            %d\n"),
                  at_opt->utm_zone);
  }
  cs_log_printf(CS_LOG_SETUP, "\n");

  /* Sedimentation and deposition models */
  cs_log_printf(CS_LOG_SETUP,
                _("  Sedimentation model:                   %s\n"
                  "  Deposition model:                      %s\n\n"),
                (at_opt->sedimentation_model > 0) ? _("active")
                                                  : _("inactive"),
                (at_opt->deposition_model > 0) ? _("active")
                                                : _("inactive"));

  /* Ground model options */
  if (at_opt->ground_model > 0) {
    const char *ground_cat_name = _("unknown");
    if (at_opt->ground_cat == CS_ATMO_GROUND_5_CAT)
      ground_cat_name = _("5 categories");
    else if (at_opt->ground_cat == CS_ATMO_GROUND_7_CAT)
      ground_cat_name = _("7 categories");
    else if (at_opt->ground_cat == CS_ATMO_GROUND_23_CAT)
      ground_cat_name = _("23 categories (Corine Land Cover)");

    const char *meb_model_name = _("unknown");
    if (at_opt->ground_meb_model == CS_ATMO_GROUND_GENUINE)
      meb_model_name = _("genuine force-restore");
    else if (at_opt->ground_meb_model == CS_ATMO_GROUND_PHOTOVOLTAICS)
      meb_model_name = _("photovoltaics");
    else if (at_opt->ground_meb_model == CS_ATMO_GROUND_VEGETATION)
      meb_model_name = _("vegetation");

    cs_log_printf(CS_LOG_SETUP,
                  _("  Ground model:                          active\n"
                    "    Categories:                          %s\n"
                    "    MEB model:                           %s\n"
                    "    Zone ID:                             %d\n\n"),
                  ground_cat_name,
                  meb_model_name,
                  at_opt->ground_zone_id);
  }
  else {
    cs_log_printf(CS_LOG_SETUP,
                  _("  Ground model:                          "
                    "inactive\n\n"));
  }

  /* Humidity options and microphysics */
  if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] == CS_ATMO_HUMID) {
    const char *dist_model_name = _("unknown");
    if (at_opt->distribution_model == 1)
      dist_model_name = _("all or nothing");
    else if (at_opt->distribution_model == 2)
      dist_model_name = _("Gaussian");

    const char *subgrid_model_name = _("none");
    if (at_opt->subgrid_model == 0)
      subgrid_model_name = _("simplest parameterization");
    else if (at_opt->subgrid_model == 1)
      subgrid_model_name = _("Bechtold et al. 1995");
    else if (at_opt->subgrid_model == 2)
      subgrid_model_name = _("Bouzereau et al. 2004");
    else if (at_opt->subgrid_model == 3)
      subgrid_model_name = _("Sommeria-Deardorff 1977");

    const char *nucl_model_name = _("none");
    if (at_opt->nucleation_model == CS_ATMO_NUCLEATION_PRUPPACHER_KLETT)
      nucl_model_name = _("Pruppacher and Klett 1997");
    else if (at_opt->nucleation_model == CS_ATMO_NUCLEATION_COHARD_PINTY)
      nucl_model_name = _("Cohard et al. 1998, 1999");
    else if (at_opt->nucleation_model == CS_ATMO_NUCLEATION_ABDUL_RAZZAK)
      nucl_model_name = _("Abdul-Razzak et al. 1998, 2000");

    cs_log_printf(CS_LOG_SETUP,
                  _("  Humid atmosphere options:\n"
                    "    Water distribution model:            %s\n"
                    "    Cloud subgrid model:                 %s\n"
                    "    Nucleation model:                    %s\n"
                    "    Cloud type:                          %s\n"
                    "    Rain processes:                      %s\n"),
                  dist_model_name,
                  subgrid_model_name,
                  nucl_model_name,
                  (at_opt->cloud_type == 0) ? _("Continental")
                                            : _("Maritime"),
                  at_opt->rain ? _("active") : _("inactive"));

    if (at_opt->rain) {
      cs_log_printf(CS_LOG_SETUP,
                    _("    Rain process parameters:\n"
                      "      Accretion:                         %s\n"
                      "      Autoconversion:                    %s\n"
                      "      Autocollection cloud:              %s\n"
                      "      Autocollection rain:               %s\n"
                      "      Precipitation:                     %s\n"
                      "      Evaporation:                       %s\n"
                      "      Rupture:                           %s\n"),
                    at_opt->accretion ? _("yes") : _("no"),
                    at_opt->autoconversion ? _("yes") : _("no"),
                    at_opt->autocollection_cloud ? _("yes") : _("no"),
                    at_opt->autocollection_rain ? _("yes") : _("no"),
                    at_opt->precipitation ? _("yes") : _("no"),
                    at_opt->evaporation ? _("yes") : _("no"),
                    at_opt->rupture ? _("yes") : _("no"));
    }

    if (at_opt->nucleation_model == CS_ATMO_NUCLEATION_COHARD_PINTY) {
      cs_log_printf(CS_LOG_SETUP,
                    _("    Cohard and Pinty activation spectrum:\n"
                      "      C:                                 %12.5e\n"
                      "      k:                                 %12.5e\n"
                      "      mu:                                %12.5e\n"
                      "      beta:                              %12.5e\n"),
                    at_opt->nucleation_cp_c,
                    at_opt->nucleation_cp_k,
                    at_opt->nucleation_cp_mu,
                    at_opt->nucleation_cp_beta);
    }

    cs_log_printf(CS_LOG_SETUP,
                  _("    Lagrangian cloud microphysics:       %s\n"),
                  (at_opt->lagrangian_microphysics == 1) ? _("active")
                                                         : _("inactive"));

    if (at_opt->lagrangian_microphysics == 1) {
      cs_log_printf(CS_LOG_SETUP,
                    _("      Liquid water from:                 "
                      "Lagrangian droplets\n"
                      "      Number of aerosol modes:           %d\n"
                      "      Bulk droplet diameter limit:       "
                      "%12.5e m\n"),
                    at_opt->n_aerosol_modes,
                    at_opt->bulk_droplet_d_max);
    }

    cs_log_printf(CS_LOG_SETUP, "\n");
  }

  /* Humidity profile and hydrostatic pressure options */
  cs_log_printf(CS_LOG_SETUP,
                _("  Humidity profile type:                 %s\n"
                  "  Ground total water content (qw0):      %e kg/kg\n"
                  "  Hydrostatic pressure model:            %d\n\n"),
                (at_opt->qv_profile == 1) ? _("decreasing exponential")
                                          : _("constant"),
                at_opt->meteo_qw0,
                at_opt->hydrostatic_pressure_model);

  /* CUT */
  cs_log_printf
    (CS_LOG_SETUP,
     _("\n"
       "  Starting Coordinated Universal Time (CUT):\n"
       "    Year:      %4d\n"
       "    Quant:     %4d\n"
       "    Hour:      %4d\n"
       "    Min:       %4d\n"
       "    Sec:       %4f\n\n"),
     at_opt->syear,
     at_opt->squant,
     at_opt->shour,
     at_opt->smin,
     at_opt->ssec);

  /* Centre of the domain latitude */
  cs_log_printf
    (CS_LOG_SETUP,
     _("  Domain center:\n"
       "    latitude:  %6f\n"
       "    longitude: %6f\n"
       "    x center (in Lambert-93): %6f\n"
       "    y center (in Lambert-93): %6f\n"
       "    domain_orientation (in degree): %6f\n\n"),
     at_opt->latitude,
     at_opt->longitude,
     at_opt->x_l93,
     at_opt->y_l93,
     at_opt->domain_orientation);

  if (at_opt->meteo_profile == 1) {
    cs_log_printf
      (CS_LOG_SETUP,
       _("  Large scale Meteo file: %s\n\n"),
       at_opt->meteo_file_name);
  }

  if (at_opt->meteo_profile == 2) {
    cs_log_printf
      (CS_LOG_SETUP,
       _("  Large scale Meteo profile info:\n"
         "    roughness: %12f [m]\n"
         "    LMO inv:   %12f [m^-1]\n"
         "    ustar0:    %12f [m/s]\n"
         "    uref:      %12f [m/s]\n"
         "    zref:      %12f [m]\n"
         "    angle:     %12f [°]\n"
         "    P sea:     %12f [Pa]\n"
         "    T0:        %12f [K]\n"
         "    Tstar:     %12f [K]\n"
         "    qw0:       %12e [kg/kg]\n"
         "    qwstar:    %12e [kg/kg]\n"
         "    BL height: %12f [m]\n"
         "    phim_s:    %s\n"
         "    phih_s:    %s\n"
         "    phim_u:    %s\n"
         "    phih_u:    %s\n\n"),
       at_opt->meteo_z0,
       at_opt->meteo_dlmo,
       at_opt->meteo_ustar0,
       at_opt->meteo_uref,
       at_opt->meteo_zref,
       at_opt->meteo_angle,
       at_opt->meteo_psea,
       at_opt->meteo_t0,
       at_opt->meteo_tstar,
       at_opt->meteo_qw0,
       at_opt->meteo_qwstar,
       at_opt->meteo_zi,
       _univ_fn_name[at_opt->meteo_phim_s],
       _univ_fn_name[at_opt->meteo_phih_s],
       _univ_fn_name[at_opt->meteo_phim_u],
       _univ_fn_name[at_opt->meteo_phih_u]);
  }

  /* 1D Radiative Model setup log */
  if (cs_glob_atmo_1d_rad->radiative_model_1d == 1) {
    const cs_atmo_1d_rad_t *rad = cs_glob_atmo_1d_rad;
    cs_log_printf(CS_LOG_SETUP,
                  _("  1-D Radiative Model Options:\n"
                    "    Has aerosol:                         %s\n"
                    "    Verbosity:                           %d\n"
                    "    Black carbon fraction:               %e\n"
                    "    Max aerosol height (m):              %f\n\n"
                    "    Solar Options:\n"
                    "      AOD O3 total:                      %f\n"
                    "      AOD H2O total:                     %f\n"
                    "      Gaero O3:                          %f\n"
                    "      Gaero H2O:                         %f\n"
                    "      Piaero O3:                         %f\n"
                    "      Piaero H2O:                        %f\n\n"
                    "    Infrared Options:\n"
                    "      AOD IR total:                      %f\n"
                    "      CO2 concentration parameter:       %f\n\n"),
                  (rad->has_aerosol > 0) ? _("active") : _("inactive"),
                  rad->verbosity,
                  rad->black_carbon_frac,
                  rad->zaero,
                  rad->aod_o3_tot,
                  rad->aod_h2o_tot,
                  rad->gaero_o3,
                  rad->gaero_h2o,
                  rad->piaero_o3,
                  rad->piaero_h2o,
                  rad->aod_ir,
                  rad->conco2);
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute day number of year (quantile) from year, month, day.
 *
 * \param[in]  year   year
 * \param[in]  month  month (1-12)
 * \param[in]  day    day of month (1-31)
 *
 * \return  calendar day number (1-366)
 */
/*----------------------------------------------------------------------------*/

int
cs_atmo_comp_quantile(int year,
                      int month,
                      int day)
{
  static const int days_before_month[12] = {
    0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334
  };
  int leap = 0;
  if ((year % 4 == 0 && year % 100 != 0) || (year % 400 == 0))
    leap = 1;
  int quant = days_before_month[month - 1] + day;
  if (month > 2)
    quant += leap;
  return quant;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute astronomical Julian Day Number for a year and day-of-year.
 *
 * This implements the astronomical Julian Day Number (at 12:00 UTC) based on
 * the Fliegel & Van Flandern (1968) algorithm adapted for day-of-year.
 *
 * \param[in]  year   calendar year
 * \param[in]  quant  day of year (1-366)
 *
 * \return astronomical Julian Day Number (at 12:00 UTC)
 */
/*----------------------------------------------------------------------------*/

cs_real_t
cs_atmo_julian_day(int year,
                   int quant)
{
  const int y = year + 4799;
  const int jdn = quant + (1461 * y) / 4 - (3 * ((year + 4899) / 100)) / 4
                  - 31739;
  return (cs_real_t)jdn;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Reads the meteo profile data for the atmospheric
 *
 * \param[in]  mode     0: reading for dimensions and starting time only
 *                      1: reading actual meteo data
 */
/*----------------------------------------------------------------------------*/

void
cs_atmo_read_meteo_profile(int mode)
{
  cs_atmo_option_t *at_opt = &_atmo_option;
  cs_atmo_1d_rad_t *at_1d_rad = cs_glob_atmo_1d_rad;
  cs_fluid_properties_t *fp = cs_get_glob_fluid_properties();

  int ih2o = 0;
  int itp = -1;
  char line[256];
  const char *name = at_opt->meteo_file_name;
  if (name == nullptr)  // default name
    name = "meteo";

  FILE *file = fopen(name, "r");

  if (file == nullptr)
    bft_error(__FILE__, __LINE__, 0,
        _("Could not find meteo file of name %s. Check your DATA.\n"), name);

  // flag to take into account the humidity
  if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] == CS_ATMO_HUMID)
    ih2o = 1;

  if (mode == 1)
    bft_printf("Reading meteo profiles data\n");
  else
    bft_printf("Reading dimensions for meteo profiles\n");

  while (fgets(line, 256, file) != nullptr) {

    itp ++;

    /* Read the comments
     * ------------------ */
    char *s = line;
    char fisrt_caracter = *s;
    while(fisrt_caracter == '/') {
      fgets(line, 256, file);
      char *_s = line;
      fisrt_caracter = *_s;
    }

    /* Read the time of the profile
       ---------------------------- */

    /* clean line */
    line[strcspn(line, "\r\n")] = '\0';
    for (int i = 0; line[i] != '\0'; i++) {
      if (line[i] == '/') {
        line[i] = '\0';
        break;
      }
      if (line[i] == ',')
        line[i] = ' ';
      if (line[i] == 'd' || line[i] == 'D')
        line[i] = 'e';
    }

    /* Count whitespace-separated tokens on line */
    int n_date_tokens = 0;
    for (char *p = line; *p != '\0';) {
      while (isspace((unsigned char)*p))
        p++;
      if (*p == '\0')
        break;
      n_date_tokens++;
      while (*p != '\0' && !isspace((unsigned char)*p))
        p++;
    }

    cs_real_t seconde = -1.0;
    int year = -1, month = -1, day = -1, quant = -1, hour = -1, minute = -1;

    if (n_date_tokens == 6) {
      if (sscanf(line, "%d %d %d %d %d %lf",
                 &year, &month, &day, &hour, &minute, &seconde) != 6)
        cs_parameters_error
          (CS_ABORT_DELAYED,
           _("Meteorological profile data"),
           _("Error in the date of meteo profile file:\n"
             "Check format: year, month, day, hour, minute, second."));

      if (month < 1 || month > 12 || day < 1 || day > 31)
        cs_parameters_error
          (CS_ABORT_DELAYED,
           _("Meteorological profile data"),
           _("Invalid date format in meteo file "
             "(month > 12 or day > 31)."));

      quant = cs_atmo_comp_quantile(year, month, day);
    }
    else if (n_date_tokens == 5) {
      if (sscanf(line, "%d %d %d %d %lf",
                 &year, &quant, &hour, &minute, &seconde) != 5)
        cs_parameters_error
          (CS_ABORT_DELAYED,
           _("Meteorological profile data"),
           _("Error in the date of meteo profile file:\n"
             "Check format: year, quant, hour, minute, second."));
    }
    else {
      cs_parameters_error
        (CS_ABORT_DELAYED,
         _("Meteorological profile data"),
         _("Error in the date of meteo profile file:\n"
           "Check the format (integers, real) for the date."));
    }

    if (seconde < 0.0 || quant < 0 || quant > 366)
      cs_parameters_error
        (CS_ABORT_DELAYED,
         _("Meteorological profile data"),
         _("Error in the date of meteo profile file:\n"
           "Check the format (integers, real) for the date."));

    /* if the date and time are not completed in cs_user_model
     * the date and time of the first meteo profile are taken as the
     * starting time of the simulation */
    if (at_opt->syear < 0.0) {
      at_opt->syear  = year;
      at_opt->squant = quant;
      at_opt->shour  = hour;
      at_opt->smin   = minute;
      at_opt->ssec   = seconde;
    }

    if (mode == 1) {
      /* Compute the julian day for the starting day of the simulation
       * (julian day at 12h) and for current profile */
      const cs_real_t sjday
        = cs_atmo_julian_day(at_opt->syear, at_opt->squant);
      const cs_real_t jday
        = cs_atmo_julian_day(year, quant);

      at_opt->time_met[itp] = (jday - sjday)*86400.0
                            + (hour - at_opt->shour)*3600.0
                            + (  minute - at_opt->smin)*60.0
                              + (seconde - at_opt->ssec);

      if (itp > 0)
        if (at_opt->time_met[itp] < at_opt->time_met[itp-1])
          cs_parameters_error
            (CS_ABORT_IMMEDIATE,
             _("Error in the meteo profile file:\n"),
             _("check that the chronogical order of"
               "the profiles are respected"));

    }

    /* Read the position of the profile
       -------------------------------- */
    fgets(line, 256, file);
    s = line;
    fisrt_caracter = *s;
    while(fisrt_caracter == '/') {
      fgets(line, 256, file);
      char *_s = line;
      fisrt_caracter = *_s;
    }

    if (mode == 1) {
      /* clean line */
      for (int i = 0; line[i] != '\0'; i++) {
        if (line[i] == ',')
          line[i] = ' ';
        if (line[i] == 'd' || line[i] == 'D')
          line[i] = 'e';
      }
      sscanf(line, "%lf %lf", &at_opt->xyp_met[3*itp],
                              &at_opt->xyp_met[1 + 3*itp]);
    }

    /* Read the sea-level pressure
       --------------------------- */
    fgets(line, 256, file);
    s = line;
    fisrt_caracter = *s;
    while(fisrt_caracter == '/') {
      fgets(line, 256, file);
      char *_s = line;
      fisrt_caracter = *_s;
    }

    cs_real_t pres = -1.0;
    sscanf(line, "%lf", &pres);
    if (itp == 0)
      fp->p0 = pres;
    if (mode == 1)
      at_opt->xyp_met[2 + 3*itp] = pres;

    /* Read the temperature and humidity profiles
       ------------------------------------------ */
    fgets(line, 256, file);
    s = line;
    fisrt_caracter = *s;
    while(fisrt_caracter == '/') {
      fgets(line, 256, file);
      char *_s = line;
      fisrt_caracter = *_s;
    }

    if (mode == 0) {
      cs_real_t zzmax, temp, qv;
      sscanf(line, " %d", &at_opt->met_1d_nlevels_t);
      for (int ii = 0; ii < at_opt->met_1d_nlevels_t; ii++) {
        fgets(line, 256, file);
        /* clean line */
        for (int i = 0; line[i] != '\0'; i++) {
          if (line[i] == ',')
            line[i] = ' ';
          if (line[i] == 'd' || line[i] == 'D')
            line[i] = 'e';
        }
        sscanf(line, " %lf %lf %lf", &zzmax, &temp, &qv);
        if(ii == 0 && itp == 0) {
          fp->t0 = temp + cs_physical_constants_celsius_to_kelvin;
          const cs_real_t rhum = fp->r_pg_cnst*(1.0+(fp->rvsra-1.0)*qv*ih2o);
          fp->ro0 = fp->p0 / fp->t0 /rhum;
        }
      }

      /* Computes met_1d_nlevels_max_t */
      at_opt->met_1d_nlevels_max_t = at_opt->met_1d_nlevels_t;
      if (at_1d_rad->radiative_model_1d == 1) {
        const cs_real_t ztop = 11000.0;
        while(zzmax <= (ztop-1000.0)) {
          zzmax += 1000.0;
          at_opt->met_1d_nlevels_max_t += 1;
        }
      }

    }

    else {

      const int nbmaxt = at_opt->met_1d_nlevels_max_t;

      for (int ii = 0; ii < at_opt->met_1d_nlevels_t; ii++) {

        fgets(line, 256, file);
        /* clean line */
        for (int i = 0; line[i] != '\0'; i++) {
          if (line[i] == ',')
            line[i] = ' ';
          if (line[i] == 'd' || line[i] == 'D')
            line[i] = 'e';
        }

        //  Altitude, temperature, humidite
        if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] == CS_ATMO_HUMID) {
          sscanf(line, " %le %le %le %le", &at_opt->z_temp_met[ii],
                 &at_opt->temp_met[ii + itp*nbmaxt],
                 &at_opt->qw_met[ii + itp*nbmaxt],
                 &at_opt->ndrop_met[ii + itp*nbmaxt]);
        }
        else {
          sscanf(line, " %le %le %le", &at_opt->z_temp_met[ii],
                 &at_opt->temp_met[ii + itp*nbmaxt],
                 &at_opt->qw_met[ii + itp*nbmaxt]);
        }
        // Initialize p0, rho0 and theta0 at the first level
        if (itp == 0 && ii == 0) {
          const cs_real_t qv = at_opt->qw_met[0];
          fp->t0 = at_opt->temp_met[0] + cs_physical_constants_celsius_to_kelvin;
          const cs_real_t rhum = fp->r_pg_cnst*(1.0+(fp->rvsra-1.0)*qv*ih2o);
          fp->ro0 = fp->p0 / fp->t0 /rhum;
        }

        // Check the unity of the specific humidity (kg/kg) when used
        if (   at_opt->qw_met[ii + itp*nbmaxt] > 0.1
            || at_opt->qw_met[ii + itp*nbmaxt] < 0.0 )
          cs_parameters_error
            (CS_ABORT_IMMEDIATE,
             _("Meteo profile file"),
             _("the values for the specific humidity are not realistic;"
               " check the unit (kg/kg)."));
        if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] == CS_ATMO_HUMID)
          if (at_opt->ndrop_met[ii + itp*nbmaxt] < 0.0)
            cs_parameters_error
              (CS_ABORT_IMMEDIATE,
               _("Meteo profile file"),
               _("Number of droplets read < 0."));

      } // end for

      /* If 1D radiative model, complete the
         temperatureand humidity profiles up to 11000m */
      if (at_1d_rad->radiative_model_1d == 1) {
        int ii = at_opt->met_1d_nlevels_t - 1;
        cs_real_t tlkelv, dum;
        const cs_real_t ztop  = 11000.00;
        const cs_real_t p_ref = 101325.0;
        const cs_real_t t_ref = 288.1500;
        cs_real_t zzmax = ((int)at_opt->z_temp_met[ii]/1000)*1000.0;
        while(zzmax <= (ztop-1000.0)) {
          ii ++;
          zzmax += 1000.0;
          at_opt->z_temp_met[ii] = zzmax;
          // standard temperature profile above the domaine
          int _size = at_opt->met_1d_nlevels_t-1+itp*at_opt->met_1d_nlevels_max_t;
          cs_real_t ttmet = at_opt->temp_met[_size]
                          + cs_physical_constants_celsius_to_kelvin;
          if (at_opt->hydrostatic_pressure_model == 0)
            cs_atmo_profile_std(at_opt->z_temp_met[at_opt->met_1d_nlevels_max_t - 1],
                                fp->p0,
                                ttmet,
                                at_opt->z_temp_met[ii],
                                &dum,
                                &tlkelv,
                                &dum);
          else
            cs_atmo_profile_std(0.0,
                                p_ref,
                                t_ref,
                                at_opt->z_temp_met[ii],
                                &dum,
                                &tlkelv,
                                &dum);
          at_opt->temp_met[ii + itp*at_opt->met_1d_nlevels_max_t]
            = tlkelv - cs_physical_constants_celsius_to_kelvin;
          if (at_opt->qv_profile == 0)
            at_opt->qw_met[ii + itp*at_opt->met_1d_nlevels_max_t] = 0.0;
          else
            at_opt->qw_met[ii + itp*at_opt->met_1d_nlevels_max_t]
              = at_opt->qw_met[_size]
              * exp((  at_opt->z_temp_met[at_opt->met_1d_nlevels_t-1]
                      -at_opt->z_temp_met[ii])/2.5e3);

          at_opt->ndrop_met[ii + itp*at_opt->met_1d_nlevels_max_t] = 0.0;
        } // end while

      }

    } // if (mode == 1)

    if (mode == 1) {

      _compute_hydro_pressure_profile(itp, ih2o, fp, at_opt);

      _compute_pot_temperature_density_profile(itp, ih2o, fp, at_opt);
    }

    /* Read the velocity profile
       ------------------------- */
    fgets(line, 256, file);
    s = line;
    fisrt_caracter = *s;
    while(fisrt_caracter == '/') {
      fgets(line, 256, file);
      char *_s = line;
      fisrt_caracter = *_s;
    }

    /* clean line */
    for (int i = 0; line[i] != '\0'; i++) {
      if (line[i] == ',')
        line[i] = ' ';
      if (line[i] == 'd' || line[i] == 'D')
        line[i] = 'e';
    }

    if (mode == 0) {
      sscanf(line, " %d", &at_opt->met_1d_nlevels_d);
      for (int ii = 0; ii < at_opt->met_1d_nlevels_d; ii++)
        fgets(line, 256, file);

      if (at_opt->met_1d_nlevels_d < 2 || at_opt->met_1d_nlevels_t < 2)
        cs_parameters_error
          (CS_ABORT_DELAYED,
           _("Meteo profile file"),
           _("The number of temperature or velocity measurements "
             "must be larger than 2."));
    }
    else {
      const int nbmetd = at_opt->met_1d_nlevels_d;
      for (int ii = 0; ii < nbmetd; ii++) {
        fgets(line, 256, file);
        for (int i = 0; line[i] != '\0'; i++) {
          if (line[i] == ',')
            line[i] = ' ';
          if (line[i] == 'd' || line[i] == 'D')
            line[i] = 'e';
        }
        sscanf(line, " %le %le  %le %le %le",
               &at_opt->z_dyn_met[ii],
               &at_opt->u_met[ii + itp*nbmetd],
               &at_opt->v_met[ii + itp*nbmetd],
               &at_opt->ek_met[ii + itp*nbmetd],
               &at_opt->ep_met[ii + itp*nbmetd]);
      }
    }

    /* Logging
       ------- */
    if (mode == 1) {
      const int date[5] = {year, quant, hour, minute, (int)seconde};
      _log_meteo_profile(itp, date, at_opt);
    }

  } // end loop

  if (mode == 0) {
    at_opt->met_1d_ntimes = itp + 1;
    _cs_atmo_alloc_meteo_profile_arrays();
  }

  fclose(file);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Deallocate arrays for atmo module
 */
/*----------------------------------------------------------------------------*/

void
cs_atmo_finalize(void)
{
  _univ_fn_table_free(&_univ_fn_user_m);
  _univ_fn_table_free(&_univ_fn_user_h);
  CS_FREE(_wall_grad_r);
  CS_FREE(_wall_grad_n);

  if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] < 0)
    return;

  if (_atmo_option.meteo_profile > 0) {
    if (cs_glob_atmo_1d_rad->radiative_model_1d == 1) {
      cs_measures_sets_destroy();
      cs_interpol_grids_destroy();
    }
  }

  if (cs_glob_atmo_imbrication->imbrication_flag)
    cs_finalize_imbrication();

  cs_at_data_assim_finalize();

  if (cs_glob_atmo_chemistry->model > 0)
    cs_atmo_chemistry_finalize();

  CS_FREE(_atmo_option.meteo_file_name);
  CS_FREE(_atmo_option.z_dyn_met);
  CS_FREE(_atmo_option.z_temp_met);
  CS_FREE(_atmo_option.xyp_met);
  CS_FREE(_atmo_option.u_met);
  CS_FREE(_atmo_option.v_met);
  CS_FREE(_atmo_option.w_met);
  CS_FREE(_atmo_option.time_met);
  CS_FREE(_atmo_option.hyd_p_met);
  CS_FREE(_atmo_option.pot_t_met);
  CS_FREE(_atmo_option.ek_met);
  CS_FREE(_atmo_option.ep_met);
  CS_FREE(_atmo_option.temp_met);
  CS_FREE(_atmo_option.rho_met);
  CS_FREE(_atmo_option.qw_met);
  CS_FREE(_atmo_option.ndrop_met);
  CS_FREE(_atmo_option.dpdt_met);
  CS_FREE(_atmo_option.mom_met);
  CS_FREE(_atmo_option.mom_cs);

  CS_FREE(_atmo_option.ground_cat_r1);
  CS_FREE(_atmo_option.ground_cat_r2);
  CS_FREE(_atmo_option.ground_cat_vegeta);
  CS_FREE(_atmo_option.ground_cat_albedo);
  CS_FREE(_atmo_option.ground_cat_emissi);
  CS_FREE(_atmo_option.ground_cat_roughness);
  CS_FREE(_atmo_option.ground_cat_w1);
  CS_FREE(_atmo_option.ground_cat_w2);
  CS_FREE(_atmo_option.ground_cat_thermal_inertia);
  CS_FREE(_atmo_option.ground_cat_thermal_roughness);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Convert geographic coordinates (WGS84) to Lambert-93 (RFG93).
 *
 * Converts longitude/latitude in degrees (WGS84) to Lambert-93 (Lambert Conic
 * Conformal) easting/northing in meters using the official IGN constants and
 * the GRS80 ellipsoid parameters. This function follows the forward
 * projection formulas and places the results in the output pointers.
 *
 * \param[in]  lon_deg Longitude in degrees (East positive).
 * \param[in]  lat_deg Latitude in degrees.
 * \param[out] x       Easting in meters (Lambert-93).
 * \param[out] y       Northing in meters (Lambert-93).
 *
 * \note Uses GRS80 ellipsoid parameters and the standard Lambert-93
 *       standard parallels and false origins.
 *
 */
/*----------------------------------------------------------------------------*/

static void
_wgs84_to_l93(cs_real_t   lon_deg,
              cs_real_t   lat_deg,
              cs_real_t  *x,
              cs_real_t  *y)
{
  const cs_real_t rad_to_deg = cs_math_pi / 180.0;

  // Convert degrees to radians
  cs_real_t lon = lon_deg * rad_to_deg;
  cs_real_t lat = lat_deg * rad_to_deg;

  // Ellipsoid parameters (GRS80)
  cs_real_t e = 0.08181919132;
  cs_real_t a = 6378137.0;

  // Projection parameters
  cs_real_t lon0 = 3.0  * rad_to_deg;
  cs_real_t lat0 = 46.5 * rad_to_deg;
  cs_real_t lat1 = 44.0 * rad_to_deg;
  cs_real_t lat2 = 49.0 * rad_to_deg;
  cs_real_t x0 = 700000.0;
  cs_real_t y0 = 6600000.0;

  // Helper functions
  auto t = [e](cs_real_t phi) {
    return   tan(cs_math_pi/4.0 - phi/2.0)
           / pow((1.0 - e*sin(phi)) / (1.0 + e*sin(phi)), e/2.0);
  };

  auto m = [e](cs_real_t phi) {
    return cos(phi) / sqrt(1 - cs::pow2(e*sin(phi)));
  };

  // Compute constants
  cs_real_t m1 = m(lat1);
  cs_real_t m2 = m(lat2);
  cs_real_t t1 = t(lat1);
  cs_real_t t2 = t(lat2);
  cs_real_t n  = log(m1/m2) / log(t1/t2);
  cs_real_t f  = m1 / (n * pow(t1, n));
  cs_real_t rho = a * f * pow(t(lat), n);
  cs_real_t rho0 = a * f * pow(t(lat0), n);

  // Final coordinates
  *x = x0 + rho * sin(n * (lon - lon0));
  *y = y0 + rho0 - rho * cos(n * (lon - lon0));
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Convert Lambert-93 (RFG93) coordinates to geographic (WGS84).
 *
 * Inverse of the Lambert-93 projection: given easting/northing in meters
 * (Lambert-93), compute longitude and latitude in degrees on the WGS84
 * ellipsoid. Uses an iterative method (Newton-like fixed-point) to recover
 * latitude from the conformal latitude term.
 *
 * \param[in]  x       Easting in meters (Lambert-93).
 * \param[in]  y       Northing in meters (Lambert-93).
 * \param[out] lon_deg Longitude in degrees (East positive).
 * \param[out] lat_deg Latitude in degrees.
 */
/*----------------------------------------------------------------------------*/

static void
_l93_to_wgs84(cs_real_t   x,
              cs_real_t   y,
              cs_real_t  *lon_deg,
              cs_real_t  *lat_deg)
{
  // --- Lambert-93 parameters (official IGN / RGF93 constants) ---
  const cs_real_t deg_to_rad = cs_math_pi / 180.0;
  //  const cs_real_t a = 6378137.0;           // GRS80 semi-major axis [m]
  const cs_real_t f = 1.0 / 298.257222101;     // GRS80 flattening
  const cs_real_t e = std::sqrt(2 * f - f * f); // eccentricity
  const cs_real_t n = 0.7256077650532670;
  const cs_real_t c = 11754255.426096;         // constant of projection
  const cs_real_t xs = 700000.0;               // false Easting [m]
  const cs_real_t ys = 12655612.049876;        // false Northing [m]
  const cs_real_t lambda0 = 3.0 * deg_to_rad;  // central meridian [rad] (3°E)

  // --- Compute intermediate values ---
  cs_real_t dx = x - xs;
  cs_real_t dy = y - ys;
  cs_real_t r = std::hypot(dx, dy);

  // handle singular case (at projection origin)
  if (fabs(r) < 1e-35) {
    *lon_deg = lambda0 / deg_to_rad;
    *lat_deg = (cs_math_pi / 2.0) / deg_to_rad;
    return;
  }

  // use atan2 for correct quadrant: gamma = atan2(x - xs, ys - y)
  cs_real_t gamma = std::atan2(dx, ys - y);

  // inverse: t = (r / c)^(1/n)
  cs_real_t t = std::pow(r / c, 1.0 / n);

  // --- Iteratively compute latitude (phi) ---
  cs_real_t phi = cs_math_pi / 2.0 - 2.0 * std::atan(t);
  for (int i = 0; i < 20; ++i) {
    cs_real_t e_sinphi = e * std::sin(phi);
    cs_real_t phi_new
      =   cs_math_pi / 2.0
        - 2.0 * std::atan(t * std::pow((1.0 - e_sinphi) / (1.0 + e_sinphi),
                                       e / 2.0));

    if (std::abs(phi - phi_new) < 1e-13) break;
    phi = phi_new;
  }

  cs_real_t lambda = lambda0 + gamma / n;

  // Convert radians -> degrees
  *lon_deg = lambda / deg_to_rad;
  *lat_deg = phi / deg_to_rad;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Convert geographic coordinates (WGS84) to UTM coordinates.
 *
 * \param[in]  lon_deg        Longitude in degrees (East positive)
 * \param[in]  lat_deg        Latitude in degrees
 * \param[out] x              Easting (m)
 * \param[out] y              Northing (m)
 * \param[in]  fixed_utm_zone Optional fixed UTM zone (1–60).
 *             If <= 0, auto-detect.
 */
/*----------------------------------------------------------------------------*/

static void
_wgs84_to_utm(cs_real_t  lon_deg,
              cs_real_t  lat_deg,
              cs_real_t  *x,
              cs_real_t  *y,
              int         fixed_utm_zone)
{
  cs_real_t a = 6378137.0;             // Semi-major axis
  cs_real_t f = 1.0 / 298.257223563;   // Flattening
  cs_real_t k0 = 0.9996;               // Scale factor
  cs_real_t e2 = f * (2.0 - f);        // Square of eccentricity
  cs_real_t e_prime2 = e2 / (1.0 - e2); // Secondary eccentricity squared

  const cs_real_t deg_to_rad = cs_math_pi / 180.0;

  // Check validity of inputs
  if (lat_deg < -80.0 || lat_deg > 84.0)
    bft_error(__FILE__, __LINE__, 0,
              _("Latitude outside UTM bounds ([-80, +84]"));

  // Compute UTM zone automatically if not fixed
  int zone;
  if (fixed_utm_zone >= 1 && fixed_utm_zone <= 60)
    zone = fixed_utm_zone;
  else
    zone = static_cast<int>(std::floor((lon_deg + 180.0) / 6.0)) + 1;

  // helper function for the calculation of the meridian arc
  auto _meridian_arc = [=](cs_real_t  phi)
  {
    return a * ((1 - e2 / 4 - 3 * cs::pow2(e2) / 64 - 5 * cs::pow3(e2) / 256) * phi
    - (3 * e2 / 8 + 3 * cs::pow2(e2) / 32 + 45 * cs::pow3(e2) / 1024) * sin(2 * phi)
    + (15 * cs::pow2(e2) / 256 + 45 * cs::pow3(e2) / 1024) * sin(4 * phi)
    - (35 * cs::pow3(e2) / 3072) * sin(6 * phi));
  };

  // Longitude of central meridian for this zone
  cs_real_t lon0_deg = -183.0 + 6.0 * zone;
  cs_real_t lon0_rad = lon0_deg * deg_to_rad;

  // Convert to radians
  cs_real_t lat_rad = lat_deg * deg_to_rad;
  cs_real_t lon_rad = lon_deg * deg_to_rad;

  // Precompute trigs
  cs_real_t sin_lat = sin(lat_rad);
  cs_real_t cos_lat = cos(lat_rad);
  cs_real_t tan_lat = tan(lat_rad);

  cs_real_t n = a / sqrt(1.0 - e2 * sin_lat * sin_lat);  // Radius of curvature
  cs_real_t t = tan_lat * tan_lat;
  cs_real_t c = e_prime2 * cos_lat * cos_lat;
  a = (lon_rad - lon0_rad) * cos_lat;
  cs_real_t m = _meridian_arc(lat_rad);

  // Easting (x)
  *x =   k0 * n * (a + (1 - t + c) * cs::pow3(a) / 6.0
       + (5 - 18 * t + t * t + 72 * c - 58 * e_prime2) * pow(a, 5) / 120.0)
       + 500000.0;

  // northing (y)
  *y =   k0 * (m + n * tan_lat * (cs::pow2(a) / 2.0
       + (5 - t + 9 * c + 4 * c * c) * cs::pow4(a) / 24.0
       + (61 - 58 * t + t * t + 600 * c - 330 * e_prime2) * pow(a, 6) / 720.0));

  // False northing for southern hemisphere
  if (lat_deg < 0)
    *y += 10000000.0;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Convert UTM coordinates to geographic coordinates (WGS84).
 *
 * Inverse of the UTM projection. Assumes zone 31N central meridian when the
 * implementation is used without a zone parameter. Computes latitude and
 * longitude in degrees from Easting (E) and Northing (N) using the standard
 * series expansions for the footprint latitude.
 *
 * \param[in]  easting   Easting in meters (UTM).
 * \param[in]  northing  Northing in meters (UTM).
 * \param[out] lon_deg   Longitude in degrees (East positive).
 * \param[out] lat_deg   Latitude in degrees.
 * \param[in]  zone      UTM zone number.
 */
/*----------------------------------------------------------------------------*/

static void
_utm_to_wgs84(cs_real_t  easting,
              cs_real_t  northing,
              cs_real_t *lon_deg,
              cs_real_t *lat_deg,
              int        zone)
{
  const cs_real_t rad_to_deg = 180 / cs_math_pi;

  // --- Ellipsoid parameters for WGS84 ---
  const cs_real_t a = 6378137.0;              // semi-major axis [m]
  const cs_real_t f = 1.0 / 298.257223563;    // flattening
  const cs_real_t e2 = 2 * f - f * f;         // eccentricity squared
  // const cs_real_t e = std::sqrt(e2);

  // --- UTM projection parameters ---
  const cs_real_t k0 = 0.9996;   // scale factor
  const cs_real_t e0 = 500000.0; // false easting [m]
  const cs_real_t n0 = 0.0;      // false northing [m] (for northern hemisphere)
  // central meridian [rad] (3°E)
  const cs_real_t lambda0 = (-183.0 + 6.0 * zone) /rad_to_deg;

  // --- Remove false origins ---
  cs_real_t x = easting  - e0;
  cs_real_t y = northing - n0;

  // --- Compute footprint latitude ---
  cs_real_t m = y / k0;
  cs_real_t mu = m / (a * (  1 - e2 / 4.0 - 3 * e2 * e2 / 64.0
                           - 5 * e2 * e2 * e2 / 256.0));

  // Series expansion for footprint latitude
  cs_real_t e1 = (1 - std::sqrt(1 - e2)) / (1 + std::sqrt(1 - e2));

  cs_real_t j1 = (3.0 / 2.0) * e1 - (27.0 / 32.0) * cs::pow3(e1);
  cs_real_t j2 = (21.0 / 16.0) * e1 * e1 - (55.0 / 32.0) * cs::pow4(e1);
  cs_real_t j3 = (151.0 / 96.0) * cs::pow3(e1);
  cs_real_t j4 = (1097.0 / 512.0) * cs::pow4(e1);

  cs_real_t fp = mu + j1 * std::sin(2 * mu)
                    + j2 * std::sin(4 * mu)
                    + j3 * std::sin(6 * mu)
                    + j4 * std::sin(8 * mu);

  // --- Compute latitude and longitude ---
  cs_real_t sinfp = std::sin(fp);
  cs_real_t cosfp = std::cos(fp);
  cs_real_t tanfp = std::tan(fp);

  cs_real_t c1 = e2 / (1 - e2) * cosfp * cosfp;
  cs_real_t t1 = tanfp * tanfp;
  cs_real_t n1 = a / std::sqrt(1 - e2 * sinfp * sinfp);
  cs_real_t r1 = a * (1 - e2) / cs::pow3ov2(1 - e2 * sinfp * sinfp);
  cs_real_t d = x / (n1 * k0);

  cs_real_t lat = fp - (n1 * tanfp / r1) *
    (d * d / 2
     - (5 + 3 * t1 + 10 * c1 - 4 * c1 * c1 - 9 * e2 / (1 - e2)) * cs::pow4(d) / 24
     +   (  61 + 90 * t1 + 298 * c1 + 45 * t1 * t1
          - 252 * e2 / (1 - e2) - 3 * c1 * c1)
       * std::pow(d, 6) / 720);

  cs_real_t lon = lambda0
    + (d - (1 + 2 * t1 + c1) * cs::pow3(d) / 6
       + (5 - 2 * c1 + 28 * t1 - 3 * c1 * c1
          + 8 * e2 / (1 - e2) + 24 * t1 * t1) * std::pow(d, 5) / 120) / cosfp;

  // --- Convert to degrees ---
  *lat_deg = lat * rad_to_deg;
  *lon_deg = lon * rad_to_deg;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Convert geographic coordinates to local tangential (gnomonic-like) coords.
 *
 * Performs a simple tangential (local) projection using a spherical Earth
 * approximation. The projection origin (reference longitude/latitude) is read
 * from the global atmospheric options structure (`cs_glob_atmo_option`).
 *
 * \param[in] lon Longitude in degrees (WGS84).
 * \param[in] lat Latitude in degrees (WGS84).
 * \param[out] x  Local tangential X (meters) relative to origin.
 * \param[out] y  Local tangential Y (meters) relative to origin.
 *
 * \note This uses a simplistic spherical approximation and is intended for
 *       small-area local projections. For accurate large-scale conversions
 *       prefer UTM or Lambert-93.
 */
/*----------------------------------------------------------------------------*/

static void
_wgs84_to_tangential(cs_real_t  lon,
                     cs_real_t  lat,
                     cs_real_t  *x,
                     cs_real_t  *y)
{
  cs_real_t deg_to_rad = cs_math_pi / 180.0;
  cs_real_t earth_radius = 6370000.; // in m

  cs_real_t xlon0 = cs_glob_atmo_option->longitude;
  cs_real_t xlat0 = cs_glob_atmo_option->latitude;

  *x = earth_radius * sin(deg_to_rad * (lon - xlon0)) * cos(deg_to_rad * (lat));
  *y = earth_radius * sin(deg_to_rad * (lat - xlat0));
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Inverse of the tangential local projection (NOT IMPLEMENTED).
 *
 * This function is a placeholder and currently returns zeros. A proper
 * inverse would recover longitude/latitude from the local tangential
 * coordinates using the same spherical approximation as the forward
 * projection.
 *
 * \param[in]  x   Local tangential X (meters).
 * \param[in]  y   Local tangential Y (meters).
 * \param[out] lon Longitude in degrees (WGS84) (currently set to 0).
 * \param[out] lat Latitude in degrees (WGS84) (currently set to 0).
 */
/*----------------------------------------------------------------------------*/

static void
_tangential_to_wgs84(cs_real_t  x,
                     cs_real_t  y,
                     cs_real_t  *lon,
                     cs_real_t  *lat)
{
  cs_real_t xlon0 = cs_glob_atmo_option->longitude;
  cs_real_t xlat0 = cs_glob_atmo_option->latitude;

  cs_real_t rad_to_deg = 180.0 / cs_math_pi;
  cs_real_t earth_radius = 6370000.0; // in m

  *lat = xlat0 + asin(y/earth_radius) * rad_to_deg;
  *lon = xlon0 + asin(x/earth_radius/cos(*lat/rad_to_deg)) * rad_to_deg;
}

/*============================================================================
 * Public function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Reproject coordinates between supported atmosphere projections.
 *
 * This convenience wrapper converts coordinates from an origin projection to
 * a target projection. Supported projections include WGS84 (geographic
 * lon/lat in degrees), Lambert-93, UTM and a local tangential projection.
 * The function may perform an intermediate conversion to WGS84 when a direct
 * transformation is not available.
 *
 * \param[in]  origin_projection   Input projection enum (cs_atmo_projection_t).
 * \param[in]  target_projection   Desired output projection enum
 *                                 (cs_atmo_projection_t).
 * \param[in]  x_origin            X coordinate in the origin projection
 *                                 (lon for WGS84).
 * \param[in]  y_origin            Y coordinate in the origin projection
 *                                 (lat for WGS84).
 * \param[out] x_target            Resulting X coordinate in target projection.
 * \param[out] y_target            Resulting Y coordinate in target projection.
 * \param[in]  utm_fixed_zone      Optional forced UTM zone number when
 *                                 converting to UTM.
 */
/*----------------------------------------------------------------------------*/

void
cs_atmo_projection(cs_atmo_projection_t origin_projection,
                   cs_atmo_projection_t target_projection,
                   cs_real_t            x_origin,
                   cs_real_t            y_origin,
                   cs_real_t*           x_target,
                   cs_real_t*           y_target,
                   int                  utm_fixed_zone)
{

  /* If no projection defined, nothing to do. */
  if (origin_projection == CS_ATMO_PROJ_UNDEF)
    return;

  if (origin_projection == target_projection) {
    *x_target = x_origin;
    *y_target = y_origin;
    return;
  }

  cs_real_t lon_dummy = 0;
  cs_real_t lat_dummy = 0;

  switch (origin_projection) {
  case (CS_ATMO_PROJ_WGS84):
    switch (target_projection) {
    case (CS_ATMO_PROJ_LAMBERT_93):
      _wgs84_to_l93(x_origin, y_origin, x_target, y_target);
      break;
    case (CS_ATMO_PROJ_UTM):
      _wgs84_to_utm(x_origin, y_origin, x_target, y_target, utm_fixed_zone);
      break;
    case (CS_ATMO_PROJ_TAN):
      _wgs84_to_tangential(x_origin, y_origin, x_target, y_target);
      break;
    default:
      bft_error(__FILE__, __LINE__, 0,
                _("Unknown target projection type."));
    }
    break;

  case (CS_ATMO_PROJ_LAMBERT_93):
    _l93_to_wgs84(x_origin, y_origin,  &lon_dummy,  &lat_dummy);
    switch (target_projection) {
    case (CS_ATMO_PROJ_WGS84):
      *x_target = lon_dummy;
      *y_target = lat_dummy;
      break;
    case (CS_ATMO_PROJ_UTM):
      _wgs84_to_utm(lon_dummy, lat_dummy, x_target, y_target, utm_fixed_zone);
      break;
    case (CS_ATMO_PROJ_TAN):
      _wgs84_to_tangential(lon_dummy, lat_dummy, x_target, y_target);
      break;
    default:
      bft_error(__FILE__, __LINE__, 0,
                _("Unknown target projection type."));
    }
    break;

  case (CS_ATMO_PROJ_UTM):
    _utm_to_wgs84(x_origin, y_origin,  &lon_dummy,  &lat_dummy, utm_fixed_zone);
    switch (target_projection) {
    case (CS_ATMO_PROJ_WGS84):
      *x_target = lon_dummy;
      *y_target = lat_dummy;
      break;
    case (CS_ATMO_PROJ_LAMBERT_93):
      _wgs84_to_l93(lon_dummy, lat_dummy, x_target, y_target);
      break;
    case (CS_ATMO_PROJ_TAN):
      _wgs84_to_tangential(lon_dummy, lat_dummy, x_target, y_target);
      break;
    default:
      bft_error(__FILE__, __LINE__, 0,
                _("Unknown target projection type."));
    }
    break;

  case (CS_ATMO_PROJ_TAN):
    _tangential_to_wgs84(x_origin, y_origin, &lon_dummy, &lat_dummy);
    switch (target_projection) {
    case (CS_ATMO_PROJ_WGS84):
      *x_target = lon_dummy;
      *y_target = lat_dummy;
      break;
    case (CS_ATMO_PROJ_LAMBERT_93):
      _wgs84_to_l93(lon_dummy, lat_dummy, x_target, y_target);
      break;
    case (CS_ATMO_PROJ_UTM):
      _wgs84_to_utm(lon_dummy, lat_dummy, x_target, y_target, utm_fixed_zone);
      break;
    default:
      bft_error(__FILE__, __LINE__, 0,
                _("Unknown target projection type."));
    }
    break;

  default:
    bft_error(__FILE__, __LINE__, 0,
              _("Unknown target projection type."));
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get ground zone info
 */
/*----------------------------------------------------------------------------*/

void
cs_atmo_get_ground_zone(cs_lnum_t         *n_elts,
                        int               *n_ground_cat,
                        const cs_lnum_t  **elt_ids)
{
  *n_elts = 0;
  *elt_ids = nullptr;

  cs_atmo_option_t *at_opt = &_atmo_option;

  /* Not defined */
  if (at_opt->ground_zone_id < 0) {
    *n_ground_cat = 0;
    return;
  }

  const cs_zone_t *z = cs_boundary_zone_by_id(at_opt->ground_zone_id);
  *elt_ids = z->elt_ids;
  *n_elts = z->n_elts;
  switch (at_opt->ground_cat) {
    case CS_ATMO_GROUND_5_CAT:
      *n_ground_cat = 5;
      break;
    case CS_ATMO_GROUND_7_CAT:
      *n_ground_cat = 7;
      break;
    case CS_ATMO_GROUND_23_CAT:
      *n_ground_cat = 23;
      break;
    default:
      *n_ground_cat = 0;
      break;
  }
}

/*----------------------------------------------------------------------------*/
