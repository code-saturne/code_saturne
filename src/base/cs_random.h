#ifndef CS_RANDOM_H
#define CS_RANDOM_H

/*============================================================================
 * Random number generation.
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

#if defined(HAVE_MPI)
#include <mpi.h>
#endif

/*----------------------------------------------------------------------------
 * Local headers
 *----------------------------------------------------------------------------*/

#include "base/cs_defs.h"

#include <math.h>

/*=============================================================================
 * Macro definitions
 *============================================================================*/

/*============================================================================
 * Type definitions
 *============================================================================*/

/*=============================================================================
 * Global variables
 *============================================================================*/

/*=============================================================================
 * Public inline function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Philox4x32-10 counter-based pseudo-random block function.
 *
 * Stateless generator from Salmon et al. (Random123, SC'11): the output
 * only depends on the key and counter, so that random numbers may be drawn
 * in any order, in parallel, and on accelerators.
 *
 * \param[in]   key  key (stream identifier)
 * \param[in]   ctr  counter
 * \param[out]  out  pseudo-random 32-bit words
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline void
cs_random_philox4x32(const uint32_t  key[2],
                     const uint32_t  ctr[4],
                     uint32_t        out[4])
{
  const uint32_t m0 = 0xD2511F53u, m1 = 0xCD9E8D57u;
  const uint32_t w0 = 0x9E3779B9u, w1 = 0xBB67AE85u;

  uint32_t k0 = key[0], k1 = key[1];
  uint32_t c0 = ctr[0], c1 = ctr[1], c2 = ctr[2], c3 = ctr[3];

  for (int r = 0; r < 10; r++) {
    if (r > 0) {
      k0 += w0;
      k1 += w1;
    }
    const uint64_t p0 = (uint64_t)m0 * c0;
    const uint64_t p1 = (uint64_t)m1 * c2;
    const uint32_t hi0 = (uint32_t)(p0 >> 32), lo0 = (uint32_t)p0;
    const uint32_t hi1 = (uint32_t)(p1 >> 32), lo1 = (uint32_t)p1;
    c0 = hi1 ^ c1 ^ k0;
    c1 = lo1;
    c2 = hi0 ^ c3 ^ k1;
    c3 = lo0;
  }

  out[0] = c0; out[1] = c1; out[2] = c2; out[3] = c3;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Stateless normal (Gaussian) random number generator.
 *
 * Values are obtained by the Box-Muller transform of uniform values in
 * ]0, 1] built from 53-bit Philox4x32-10 outputs, one Philox block per
 * pair of values. The block index is used as the last counter word, so
 * that a given (key, ctr) pair yields a reproducible sequence.
 *
 * \param[in]   key  key (stream identifier)
 * \param[in]   ctr  first three counter words
 * \param[in]   n    number of values to compute
 * \param[out]  x    pseudo-random numbers following a normal distribution
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline void
cs_random_normal_stateless(const uint32_t  key[2],
                           const uint32_t  ctr[3],
                           cs_lnum_t       n,
                           cs_real_t       x[])
{
  const double r53 = 1.0 / 9007199254740992.0;  /* 2^-53 */
  const double two_pi = 6.28318530717958647692;

  for (cs_lnum_t i = 0; i < n; i += 2) {
    const uint32_t c[4] = {ctr[0], ctr[1], ctr[2], (uint32_t)(i / 2)};
    uint32_t b[4];
    cs_random_philox4x32(key, c, b);

    const uint64_t a0 = ((uint64_t)b[0] << 32 | b[1]) >> 11;
    const uint64_t a1 = ((uint64_t)b[2] << 32 | b[3]) >> 11;
    const double u0 = ((double)a0 + 1.) * r53;  /* in ]0, 1] */
    const double u1 = (double)a1 * r53;         /* in [0, 1[ */

    const double r = sqrt(-2. * log(u0));
    x[i] = r * cos(two_pi * u1);
    if (i + 1 < n)
      x[i+1] = r * sin(two_pi * u1);
  }
}

/*=============================================================================
 * Public function prototypes
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Initialize random number generator.
 *
 * Generates initial seed buffer by linear congruential method.
 * Taken from Marsaglia, FSU report FSU-SCRI-87-50.
 *
 * \param[in]  seed  variable seed, with 0 < seed < 31328
 */
/*----------------------------------------------------------------------------*/

void
cs_random_seed(int  seed);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Uniform distribution random number generator.
 *
 * Portable lagged Fibonacci series uniform random number generator
 * with "lags" -273 und -607:
 * W.P. Petersen, IPS, ETH Zuerich, 19 Mar. 92
 *
 * \param[in]   n  number of values to compute
 * \param[out]  a  pseudo-random numbers following uniform distribution
 */
/*----------------------------------------------------------------------------*/

void
cs_random_uniform(cs_lnum_t  n,
                  cs_real_t  a[]);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Normal distribution random number generator.
 *
 * Box-Muller method for Gaussian random numbers.
 *
 * \param[in]   n  number of values to compute
 * \param[out]  x  pseudo-random numbers following normal distribution
 */
/*----------------------------------------------------------------------------*/

void
cs_random_normal(cs_lnum_t  n,
                 cs_real_t  x[]);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Poisson distribution random number generator.
 *
 * q(mu,p) = exp(-mu) mu**p/p!
 *
 * \param[in]   n   number of values to compute
 * \param[in]   mu  Poisson distribution parameter
 * \param[out]  p   pseudo-random numbers following Poisson distribution
 */
/*----------------------------------------------------------------------------*/

void
cs_random_poisson(cs_lnum_t  n,
                  cs_real_t  mu,
                  int        p[]);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Save static variables used by random number generator.
 *
 * \param[out]  save_block  saved state values
 */
/*----------------------------------------------------------------------------*/

void
cs_random_save(cs_real_t  save_block[1634]);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Restore static variables used by random number generator.
 *
 * \param[out]  save_block  saved state values
 */
/*----------------------------------------------------------------------------*/

void
cs_random_restore(cs_real_t  save_block[1634]);

/*----------------------------------------------------------------------------*/

#endif /* CS_RANDOM_H */
