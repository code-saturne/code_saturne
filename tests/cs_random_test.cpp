/*============================================================================
 * Unit test for random number generator.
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
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "bft/bft_error.h"
#include "bft/bft_printf.h"

#include "base/cs_timer.h"

#include "base/cs_random.h"

/*---------------------------------------------------------------------------*/

#define NPTS 5000

/*---------------------------------------------------------------------------*/

static void
_uniform_test(cs_lnum_t   n,
              cs_real_t  *a)
{
  double diff;
  double b[607];
  double svblk[1634];
  double t1, t2, t3;
  int i, k, ii;
  int ia[20];

  /* number of iterations of test: nits */

  int nits = 128;

  for (k = 0; k < 20; ++k) {
    ia[k] = 0;
  }

  t1 = 100.;
  for (k = 0; k < nits; ++k) {
    t2 = cs_timer_wtime();
    cs_random_uniform(n, a);
    t3 = cs_timer_wtime();
    t2 = t3 - t2;
    t1 = CS_MIN(t2, t1);
    for (i = 0; i < n; ++i) {
      ii = (int) (a[i] * (double)20.);
      ++ia[ii];
    }

    /*  last time, save klotz0 for save/resore test */

    if (k == nits - 2) {
      cs_random_save(svblk);
    }
  }

  /*  test save/restore sequence */

  cs_random_restore(svblk);
  cs_random_uniform(607, b);
  diff = 0.;
  for (i = 0; i < (CS_MIN(n, 607)); ++i) {
    diff += (b[i] - a[i])*(b[i] - a[i]);
  }

  if (fabs(diff) > 1e-18)
    printf("ERROR in start/restart: diff = %e\n", diff);
  else
    printf("  cs_random save/restore test OK \n");

  t1 = t1 / ((float)n);
  printf("\n    time/uniform = %e \n",t1);
  printf("\n    Histogram of uniform distribution:\n");
  printf("    --------- -- ------- ------------ \n");
  for (k = 0; k < 20; ++k) {
    if(k<9) printf("    bin[%d]  = %d\n",k+1,ia[k]);
    else    printf("    bin[%d] = %d\n",k+1,ia[k]);
  }
}

static void
_normal_test(cs_lnum_t   n,
             cs_real_t  *x)
{
  double diff;
  int i, k;
  double y[128], boxsv[1634];
  cs_real_t t1, t2, t3;
  double  x1, x2, x3, x4, x5, x6;
  int kk;
  double xx2, xx4;
  int bin[21];

  /* number of iterations of test */

  int nits = 128;

  /* initialize moments */

  x1 = 0.;
  x2 = 0.;
  x3 = 0.;
  x4 = 0.;
  x5 = 0.;
  x6 = 0.;

  cs_random_normal(n, x);
  for (i = 0; i < 21; ++i) {
    bin[i] = 0;
  }

  t1 = 100.;
  for (k = 0; k < nits; ++k) {

    /*  save seeds and pointers for save/restore test */

    if (k == nits-1) {
      cs_random_save(boxsv);
    }

    t2 = cs_timer_wtime();
    cs_random_normal(n, x);
    t3 = cs_timer_wtime();
    /* t2 = t3 - t2; */
    t1 = CS_MIN(t1,t3-t2);

    for (i = 0; i < n; ++i) {
      kk = (int) ((x[i] + 5.25) * 2.);
      ++bin[kk];
    }
    for (i = 0; i < n; ++i) {
      x1 += x[i];
      xx2 = x[i] * x[i];
      x2 += xx2;
      x3 += xx2 * x[i];
      xx4 = xx2 * xx2;
      x4 += xx4;
      x5 += xx4 * x[i];
      x6 += xx4 * xx2;
    }

    /*  restore previous seeds and pointers for save/restore test */

    if (k == nits-1) {
      cs_random_restore(boxsv);
      cs_random_normal(128, y);
    }
  }

  /*  save/restore check: */

  diff = 0.;
  for (i = 0; i < (CS_MIN(n,128)); ++i) {
    diff += (y[i] - x[i])*(y[i] - x[i]);
  }
  if (fabs(diff) > 1e-18)
    printf("ERROR in normalsv/normalrs: diff = %e\n",diff);
  else
    printf("    normal law save/restore test OK\n");

  x1 /= (double) (n * nits);
  x2 /= (double) (n * nits);
  x3 /= (double) (n * nits);
  x4 /= (double) (n * nits);
  x5 /= (double) (n * nits);
  x6 /= (double) (n * nits);

  t1 = t1 / ((float) n);
  printf("\n    Time/normal = %e seconds \n",t1);
  printf("    Moments: \n");
  printf("      Compare to (0.0)               (1.0) \n");
  printf("              %e       %e \n",x1,x2);
  printf("      Compare to (0.0)               (3.0) \n");
  printf("              %e       %e \n",x3,x4);
  printf("      Compare to (0.0)              (15.0) \n");
  printf("              %e       %e \n",x5,x6);
  printf("\n    Histogram of gaussian distribution:\n");
  printf("    --------- -- --------- ------------ \n");
  for (k = 0; k < 21; ++k) {
    if (k<9) printf("    bin[%d]  = %d \n",k+1,bin[k]);
    else     printf("    bin[%d] = %d \n",k+1,bin[k]);
  }
}

static void
_poisson_test(cs_lnum_t   n,
              int        *p)
{
  int nits, i, k;
  double p1,p2,p3,p4,x1,x2,x3,x4,fp;
  float t1,t2,t3;
  int kk;
  double mu;
  int bin[20];

  mu = 2.;
  nits = 128;

  for (k = 0; k < 20; ++k) {
    bin[k] = 0;
  }

  /* moment comparison values */

  p1 = mu;
  p2 = mu + mu * mu;
  p3 = mu + mu * (double)3. * mu + mu * mu * mu;
  p4 = mu + 7.*mu*mu + 6.*mu*mu*mu + mu*mu*mu*mu;

  x1 = 0.;
  x2 = 0.;
  x3 = 0.;
  x4 = 0.;

  t1 = 10.;
  for (k = 0; k < nits; ++k) {

    t2 = cs_timer_wtime();
    cs_random_poisson(n, mu, p);
    t3 = cs_timer_wtime();
    t2 = t3 - t2;
    t1 = CS_MIN(t1,t2);

    for (i = 0; i < n; ++i) {
      kk = p[i];
      ++bin[kk];
    }

    for (i = 0; i < n; ++i) {
      fp = (double) p[i];
      x1 += fp;
      x2 += fp * fp;
      x3 += fp * fp * fp;
      x4 += fp * fp * fp * fp;
    }

  }

  x1 /= (double) (n * nits);
  x2 /= (double) (n * nits);
  x3 /= (double) (n * nits);
  x4 /= (double) (n * nits);

  t1 = t1 / (float) n;
  printf("\n    Time/poisson = %e seconds \n",t1);
  printf("    Moments: \n");
  printf("       Compare: (%e)           (%e)\n",p1,p2);
  printf("                 %e             %e \n",x1,x2);
  printf("       Compare: (%e)           (%e)\n",p3,p4);
  printf("                 %e             %e \n",x3,x4);
  printf("\n    Histogram of Poisson distribution: mu = %e\n",mu);
  printf("    --------- -- ------- ------------ \n");
  for (k = 0; k < 20; ++k) {
    if(k<9) printf("    bin[%d]  = %d \n",k+1,bin[k]);
    else     printf("    bin[%d] = %d \n",k+1,bin[k]);
  }
}

/*----------------------------------------------------------------------------
 * Test of the stateless generator: Philox4x32-10 known answers (Random123
 * test vectors) and moments of the normal distribution.
 *----------------------------------------------------------------------------*/

static int
_stateless_test(void)
{
  int retval = 0;

  const uint32_t kat[3][3][4]
    = {{{0, 0, 0, 0}, {0, 0, 0, 0},
        {0x6627e8d5, 0xe169c58d, 0xbc57ac4c, 0x9b00dbd8}},
       {{0xffffffff, 0xffffffff, 0, 0},
        {0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff},
        {0x408f276d, 0x41c83b0e, 0xa20bc7c6, 0x6d5451fd}},
       {{0xa4093822, 0x299f31d0, 0, 0},
        {0x243f6a88, 0x85a308d3, 0x13198a2e, 0x03707344},
        {0xd16cfe09, 0x94fdcceb, 0x5001e420, 0x24126ea1}}};

  for (int t = 0; t < 3; t++) {
    uint32_t out[4];
    cs_random_philox4x32(kat[t][0], kat[t][1], out);
    for (int i = 0; i < 4; i++) {
      if (out[i] != kat[t][2][i]) {
        printf("ERROR in Philox4x32-10 known answer test %d\n", t);
        retval = 1;
        break;
      }
    }
  }
  if (retval == 0)
    printf("  Philox4x32-10 known answer tests OK\n");

  /* Moments over many counters (3 values per counter, as for a draw of
     a 3-component vector) */

  const uint32_t key[2] = {12345, 0};
  const int n_ctr = 200000;
  double s1 = 0, s2 = 0, s3 = 0, s4 = 0;
  for (int c = 0; c < n_ctr; c++) {
    const uint32_t ctr[3] = {(uint32_t)c, 7, 0};
    double x[3];
    cs_random_normal_stateless(key, ctr, 3, x);
    for (int i = 0; i < 3; i++) {
      s1 += x[i];
      s2 += x[i]*x[i];
      s3 += x[i]*x[i]*x[i];
      s4 += x[i]*x[i]*x[i]*x[i];
    }
  }
  const double n = 3. * n_ctr;
  s1 /= n; s2 /= n; s3 /= n; s4 /= n;
  printf("\n    Stateless normal distribution moments (%d values):\n"
         "    mean %f, variance %f, skewness %f, kurtosis %f\n",
         (int)n, s1, s2 - s1*s1, s3, s4);

  if (   fabs(s1) > 0.01 || fabs(s2 - 1.) > 0.01
      || fabs(s3) > 0.03 || fabs(s4 - 3.) > 0.05) {
    printf("ERROR in stateless normal distribution moments\n");
    retval = 1;
  }

  /* Reproducibility */

  {
    const uint32_t ctr[3] = {3, 7, 0};
    double x[4], y[4];
    cs_random_normal_stateless(key, ctr, 4, x);
    cs_random_normal_stateless(key, ctr, 3, y);
    double d = 0.;
    for (int i = 0; i < 3; i++)
      d += fabs(x[i] - y[i]);
    if (d > 0.) {
      printf("ERROR in stateless normal distribution reproducibility\n");
      retval = 1;
    }
  }

  /* Random streams: moments of uniform, normal and Poisson draws */

  {
    const int n_streams = 20000, n_draws = 10;
    const double mu = 3.5;
    double su = 0, su2 = 0, sn = 0, sn2 = 0, sp = 0, sp2 = 0;
    for (int i = 0; i < n_streams; i++) {
      cs_random_stream_t rs;
      cs_random_stream_init(&rs, 12345, 1, 7, (uint32_t)i, 0);
      for (int j = 0; j < n_draws; j++) {
        const double u = cs_random_stream_uniform(&rs);
        const double x = cs_random_stream_normal(&rs);
        const double p = cs_random_stream_poisson(&rs, mu);
        su += u; su2 += u*u;
        sn += x; sn2 += x*x;
        sp += p; sp2 += p*p;
      }
    }
    const double n_v = (double)n_streams * n_draws;
    su /= n_v; su2 /= n_v; sn /= n_v; sn2 /= n_v; sp /= n_v; sp2 /= n_v;
    printf("\n    Random streams (%d values per distribution):\n"
           "    uniform mean %f, variance %f (1/12 = %f)\n"
           "    normal mean %f, variance %f\n"
           "    Poisson (mu = %g) mean %f, variance %f\n",
           (int)n_v, su, su2 - su*su, 1./12., sn, sn2 - sn*sn,
           mu, sp, sp2 - sp*sp);
    if (   fabs(su - 0.5) > 0.005 || fabs(su2 - su*su - 1./12.) > 0.002
        || fabs(sn) > 0.01 || fabs(sn2 - sn*sn - 1.) > 0.015
        || fabs(sp - mu) > 0.03 || fabs(sp2 - sp*sp - mu) > 0.08) {
      printf("ERROR in random stream moments\n");
      retval = 1;
    }
  }

  return retval;
}

/*---------------------------------------------------------------------------*/

int
main (int argc, char *argv[])
{
  CS_UNUSED(argc);
  CS_UNUSED(argv);

  int p[NPTS];
  double a[NPTS];
  double wt0, wt1;

  /* Initialize the seeds for the uniform random number generator */

  int seed = 0;

  wt0 = cs_timer_wtime();

  cs_random_seed(seed);

  wt1 = cs_timer_wtime();

  printf("Random number generator initialized in %f seconds\n",
         wt1 - wt0);

  wt0 = cs_timer_wtime();

  _uniform_test(NPTS, a);

  wt1 = cs_timer_wtime();

  printf("Uniform distribution for %d values in %f seconds\n",
         NPTS, wt1 - wt0);

  wt0 = cs_timer_wtime();

  _normal_test(NPTS, a);

  wt1 = cs_timer_wtime();

  printf("Normal (Gaussian) distribution for %d values in %f seconds\n",
         NPTS, wt1 - wt0);

  wt0 = cs_timer_wtime();

  _poisson_test(NPTS, p);

  wt1 = cs_timer_wtime();

  printf("Fischer distribution for %d values in %f seconds\n",
         NPTS, wt1 - wt0);

  if (_stateless_test() != 0)
    exit(EXIT_FAILURE);

  exit(EXIT_SUCCESS);
}
