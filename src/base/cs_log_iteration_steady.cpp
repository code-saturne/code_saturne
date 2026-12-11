/*============================================================================
 * Log field signals for time control pseudo-steady algorithm.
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
 * Standard C library headers
 *----------------------------------------------------------------------------*/

#include <assert.h>
#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/*----------------------------------------------------------------------------
 * Local headers
 *----------------------------------------------------------------------------*/

#include "bft/bft_printf.h"

#include "mesh/cs_mesh.h"

#include "base/cs_field.h"
#include "base/cs_field_default.h"
#include "base/cs_field_pointer.h"
#include "base/cs_steady_time_step_control.h"
#include "base/cs_thermal_model.h"
#include "base/cs_time_step.h"

/*----------------------------------------------------------------------------
 * Header for the current file
 *----------------------------------------------------------------------------*/

#include "base/cs_log_iteration_steady.h"

/*=============================================================================
 * Additional doxygen documentation
 *============================================================================*/

/*!
  \file cs_log_iteration_steady.cpp

  \brief Log field signals for time control pseudo-steady algorithm.
*/

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*============================================================================
 * Type and macro definitions
 *============================================================================*/

/*----------------------------------------------------------------------------
 * Prototypes for local static functions
 *----------------------------------------------------------------------------*/

cs_steady_log_t  *cs_glob_steady_log = nullptr;

/*============================================================================
 * Private function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------
 * Ensure buffer is large enough for upcoming data.
 *
 * The buffer is reallocated if necessary.
 *
 * parameters:
 *   p        <-> file handler
 *   min_size <-- minimum buffer size
 *----------------------------------------------------------------------------*/

static void
_ensure_buffer_size(cs_steady_log_t  *p,
                    size_t            min_size)
{
  /* Write data to line buffer */

  if (p->buffer_size < min_size) {
    p->buffer_size = cs::max(1., p->buffer_size);
    while (p->buffer_size < min_size)
      p->buffer_size *= 2;
    CS_REALLOC(p->buffer, p->buffer_size, char);
  }
}

/*----------------------------------------------------------------------------*/
/*
 * \brief Analyze convergence signals for the pseudo steady algorithm.
 *
 * \param[in,out] p                     steady log handler
 * \param[in,out] is_vel_activated      true if the velocity signal is active
 * \param[in,out] n_active_signal       number of active signals
 * \param[in,out] n_converged_signal    number of converged signals
 * \param[in,out] n_tot_peak            total number of detected peaks
 * \param[in,out] slope_sign_change     true if all signals have changed their
 *                                      direction of variation sufficiently
 * \param[in,out] kaufman_mean          mean Kaufman coefficient
 * \param[in,out] amplitude_ratio_mean  mean amplitude-ratio coefficient
 *
 * \return n_signal the number of signal
 */
/*----------------------------------------------------------------------------*/

static int
_log_signal_analysis(cs_steady_log_t  *p,
                     bool             &is_vel_activated,
                     int              &n_active_signal,
                     int              &n_converged_signal,
                     int              &n_tot_peak,
                     bool             &slope_sign_change,
                     cs_real_t        &kaufman_mean,
                     cs_real_t        &amplitude_ratio_mean)
{
  const int icompt = cs_glob_time_step->nt_cur - 1;

  cs_field_t *available_signal_list[5] = {CS_F_(rho), CS_F_(vel),
                                          CS_F_(p), CS_F_(mu_t),
                                          cs_thermal_model_field()};

  cs_field_t *f_signal[5];
  int n_signal = 0;

  for (int ii = 0; ii < 5; ii++) {
    cs_field_t *f = available_signal_list[ii];

    /* Map pointers for later access */
    if (f != nullptr) {
      f_signal[n_signal] = f;
      n_signal += 1;
    }
  }

  int n_extrema_max = 5;
  const char *signal_name = nullptr;
  cs_real_t tol_var = 1.e-8;

  int n_slope_sign_change_max = 3;

  cs_lnum_t n_max_samples = CS_STEADY_TIME_CONTROL_N_MAX_SAMPLES;

  for (int ii = 0; ii < n_signal; ii++) {

    signal_name = f_signal[ii]->name;

    double amplitude_ratio = 1., kaufman = 1.;

    cs_real_t *mean_signal = cs_glob_steady_time_step_control->derive[ii];
    cs_real_t *derivh = cs_glob_steady_time_step_control->derivh;
    int *n_peak_signal = cs_glob_steady_time_step_control->derivg;
    int *derivp = cs_glob_steady_time_step_control->derivp;
    bool is_activate = false;


    if (icompt >= CS_STEADY_TIME_CONTROL_N_MAX_SAMPLES - 1) {

      double total_variation = 0.;
      cs_real_t window_min =  1.e+20;
      cs_real_t window_max = -1.e+20;

      double n = static_cast<double>(n_max_samples);
      double mean_x = 0.5 * (n - 1.0);

      double sxx = 0.0;
      double sxy = 0.0;

      for (int i = 0; i < n_max_samples-1; i++) {
        total_variation += cs::abs(mean_signal[i+1] - mean_signal[i]);
        window_min = cs::min(window_min, mean_signal[i]);
        window_max = cs::max(window_max, mean_signal[i]);

        const cs_real_t dx = static_cast<double>(i) - mean_x;
        sxx += dx * dx;
        sxy += dx * mean_signal[i];
      }

      window_min = cs::min(window_min, mean_signal[n_max_samples-1]);
      window_max = cs::max(window_max, mean_signal[n_max_samples-1]);

      const cs_real_t dx = (n-1) - mean_x;
      sxx += dx * dx;
      sxy += dx * mean_signal[n_max_samples - 1];

      double net_variation
        = cs::abs(mean_signal[n_max_samples - 1] - mean_signal[0]);

      cs_real_t der0 = mean_signal[n_max_samples - 9];
      cs_real_t der1 = mean_signal[n_max_samples - 8];
      cs_real_t der2 = mean_signal[n_max_samples - 7];
      cs_real_t der3 = mean_signal[n_max_samples - 6];
      cs_real_t der4 = mean_signal[n_max_samples - 5];
      cs_real_t der6 = mean_signal[n_max_samples - 3];
      cs_real_t der8 = mean_signal[n_max_samples - 1];

      cs_real_t ders012 = (der1-der0) * (der2-der1);
      cs_real_t ders123 = (der2-der1) * (der3-der2);
      cs_real_t ders234 = (der3-der2) * (der4-der3);
      cs_real_t ders024 = (der2-der0) * (der4-der2);
      cs_real_t ders246 = (der4-der2) * (der6-der4);
      cs_real_t ders468 = (der6-der4) * (der8-der6);

      bool has_peak_delta_1 = (ders012 > 0 && ders123 < 0 && ders234 > 0);
      bool has_peak_delta_2 = (ders024 > 0 && ders246 < 0 && ders468 > 0);

      if (has_peak_delta_1 || has_peak_delta_2)
        n_peak_signal[ii] += 1;

      derivh[2*ii]
        = cs::min(derivh[2*ii], mean_signal[n_max_samples - 1]);
      derivh[2*ii + 1]
        = cs::max(derivh[2*ii + 1], mean_signal[n_max_samples - 1]);

      if (total_variation > tol_var * (n-1)) {
        n_active_signal += 1;
        is_activate = true;

        if (f_signal[ii] == CS_F_(vel))
          is_vel_activated = true;

        kaufman = net_variation / total_variation;

        bool signal_is_bounded
          = (   mean_signal[n_max_samples - 1] > derivh[2 * ii]
             && mean_signal[n_max_samples - 1] < derivh[2 * ii + 1]);

        if (signal_is_bounded && n_peak_signal[ii] > n_extrema_max)
          n_converged_signal += 1;

        n_tot_peak += n_peak_signal[ii];
      }
      else {
        kaufman = 0.;
      }

      double signal_amp = derivh[2*ii + 1] - derivh[2*ii];
      amplitude_ratio = (window_max-window_min) / cs::max(signal_amp, 1.e-20);
      amplitude_ratio = cs::min(amplitude_ratio, 1.);

      // Slope estimation + variation

      const cs_real_t reg = sxy / sxx;

      if (derivp[ii] == 0) {
        if (reg < 0.)
          derivp[ii] = -1;
        else if (reg > 0.)
          derivp[ii] = +1;
      }
      else { // Slope sign change detection
        if (derivp[ii] < 0 && reg > 0)
          derivp[ii] = -derivp[ii] + 1;
        else if (derivp[ii] > 0 && reg < 0)
          derivp[ii] = -derivp[ii] - 1;
      }

    } /* End test on icompt >= N-1 */
    else {
      n_active_signal = n_signal;
      is_vel_activated = true;
      slope_sign_change = false;
    }

    if (is_activate) {
      amplitude_ratio_mean += amplitude_ratio;
      kaufman_mean += kaufman;

      if (cs::abs(derivp[ii]) < n_slope_sign_change_max)
        slope_sign_change = false;
    }

    _ensure_buffer_size(p, p->buffer_end + 120);

    int comp = (icompt < n_max_samples) ?
                icompt : n_max_samples - 1;

    /*p->buffer_end += sprintf(p->buffer + p->buffer_end,
                             "%s: %d %.4e %.4f %.4f %d\n",
                             signal_name,
                             cs_glob_time_step->nt_cur,
                             mean_signal[comp],
                             kaufman,
                             amplitude_ratio,
                             n_peak_signal[ii]);*/

    p->buffer_end += sprintf(p->buffer + p->buffer_end,
                             "%s: %d %.4e %.4e %.4f %d %d %d\n",
                             signal_name,
                             //cs_glob_steady_time_step_control->t_cur_mean,
                             cs_glob_time_step->nt_cur,
                             mean_signal[comp],
                             kaufman,
                             amplitude_ratio,
                             derivp[ii],
                             n_peak_signal[ii],
                             is_activate);

  } /* End loop on signal */

  if (icompt >= n_max_samples - 1 && n_active_signal > 0) {
    amplitude_ratio_mean /= (cs_real_t)(n_active_signal);
    kaufman_mean /= (cs_real_t)(n_active_signal);
  }
  else {
    amplitude_ratio_mean = 1.;
    kaufman_mean = 1.;
  }

  return n_signal;
}

/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*============================================================================
 * Public function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Log signal analysis and study convergence for the steady algorithm
 */
/*----------------------------------------------------------------------------*/

void
cs_log_convergence_steady(void)
{
  if (cs_glob_steady_time_step_control == nullptr)
    return;

  cs_steady_log_write(cs_glob_steady_log);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Initialize a file writer for steady algorithm informations
 *  Called before first time step.
 *
 * \param[inout]  file_name   steady file name
 *
 */
/*----------------------------------------------------------------------------*/

cs_steady_log_t *
cs_steady_log_create(const char *file_name)
{
  if (cs_glob_steady_time_step_control == nullptr)
    return nullptr;

  FILE *_f;

  cs_steady_log_t *p = nullptr;
  CS_MALLOC(p, 1, cs_steady_log_t);
  CS_MALLOC(p->file_name, strlen(file_name) + 1, char);

  strcpy(p->file_name, file_name);

  _f = fopen(p->file_name, "w");
  if (_f == nullptr) {

    bft_error(__FILE__, __LINE__, errno,
              _("Error opening file: \"%s\""), file_name);

    return p;
  }

  p->f = _f;
  p->buffer_size = 256;
  p->buffer_end = 0;

  CS_MALLOC(p->buffer, p->buffer_size, char);

  return p;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Finalize a file writer for steady algorithm informations
 *
 * \param[inout]  p   pointer to steady file handler
 */
/*----------------------------------------------------------------------------*/

void
cs_steady_log_finalize(cs_steady_log_t  *p)
{
  if (p != nullptr) {
    if (p->f != nullptr) {
      if (fclose(p->f) != 0)
        bft_error(__FILE__, __LINE__, errno,
                  _("Error closing file: \"%s\""), p->file_name);
    }

    CS_FREE(p->file_name);
    CS_FREE(p->buffer);

    CS_FREE(p);
  }
}


/*----------------------------------------------------------------------------*/
/*!
 * \brief Write values to file if applicable
 *
 * \param[inout]  p   pointer to steady file handler
 */
/*----------------------------------------------------------------------------*/

void
cs_steady_log_write(cs_steady_log_t  *p)
{
  int icompt = cs_glob_time_step->nt_cur - 1;
  /* Return at the first iteration */
  if (icompt < 0)
    return;
  if (p == nullptr)
    return;
  if (p->f == nullptr)
    return;

  cs_time_step_t *ts = cs_get_glob_time_step();

  _ensure_buffer_size(p, p->buffer_end + 64);

  p->buffer_end += sprintf(p->buffer + p->buffer_end,
                           "MEAN TIME: %.3f s, "
                           "ITERATION: %i, time step mean: %.3e s,"
                           " CFL_max = %.2f\n",
                           cs_glob_steady_time_step_control->t_cur_mean,
                           cs_glob_time_step->nt_cur,
                           cs_glob_steady_time_step_control->dt_mean,
                           cs_glob_time_step_options->coumax);

  p->buffer_end += sprintf(p->buffer + p->buffer_end,
                           "predicted_velocity_divergence_norm_max: %d %.8f\n",
                           cs_glob_time_step->nt_cur,
                           cs_glob_steady_time_step_control->max_predicted_mass_divergence);

  int n_active_signal = 0, n_converged_signal = 0, n_tot_peak = 0;
  cs_real_t kaufman_mean = 0., amplitude_ratio_mean = 0.;
  bool is_vel_activated = false, slope_sign_change = true;

  int n_signal = _log_signal_analysis(p,
                                      is_vel_activated,
                                      n_active_signal,
                                      n_converged_signal,
                                      n_tot_peak,
                                      slope_sign_change,
                                      kaufman_mean,
                                      amplitude_ratio_mean);

  static bool init = false;
  if ((n_active_signal == 0 || is_vel_activated == false) && !(init)) {
    ts->nt_max = ts->nt_cur+1;
    init = true;
    cs_log_printf(CS_LOG_DEFAULT, _("\n%s\n"),
                  "Computation stop because all signal seems converged");
  }

  if (   (n_active_signal == n_converged_signal && n_converged_signal > 0)
      || slope_sign_change)
    cs_glob_steady_time_step_control->relax
      = cs::min(cs_glob_steady_time_step_control->relax, kaufman_mean);

  /* Forcage éventuel de l'algo stationnaire en mode 0 (si l'utilisateur
     force relax_min > 0.25) */
  cs_glob_steady_time_step_control->relax
    = cs::max(cs_glob_steady_time_step_control->relax,
              cs_glob_steady_time_step_control->relax_min);

  _ensure_buffer_size(p, p->buffer_end + 78);
  p->buffer_end += sprintf(p->buffer + p->buffer_end,
                           "relax: n_sig=%d r=%.3f k=%.3f a=%.3f"
                           " nac=%d ncv=%d npeak=%d nssc=%d, step=%d step_ite=%d\n",
                           n_signal,
                           cs_glob_steady_time_step_control->relax,
                           kaufman_mean, amplitude_ratio_mean,
                           n_active_signal, n_converged_signal,
                           n_tot_peak, slope_sign_change,
                           cs_glob_steady_time_step_control->steady_step,
                           cs_glob_steady_time_step_control->steady_step_1_to_2);

  p->buffer_end += sprintf(p->buffer + p->buffer_end, "\n");

  size_t n_written = fwrite(p->buffer, 1, p->buffer_end, p->f);

  if (n_written < p->buffer_end)
    bft_error(__FILE__, __LINE__, ferror(p->f),
              _("Error writing file: \"%s\""), p->file_name);

  p->buffer_end = 0;
  fflush(p->f);

  /* bascule de l'etat stationnaire en mode 1 */
  if (   (   cs_glob_steady_time_step_control->relax <= 0.25
          || amplitude_ratio_mean < 0.1)
      && cs_glob_steady_time_step_control->steady_step == 0)
     cs_glob_steady_time_step_control->steady_step = 1;

  if (   cs_glob_steady_time_step_control->steady_step >= 1
      && cs_glob_steady_time_step_control->steady_step <= 5
      && cs_glob_steady_time_step_control->steady_step_1_to_2
         >= cs_glob_steady_time_step_control->steady_sub_step_max) {
    cs_glob_steady_time_step_control->steady_step += 1;
    cs_glob_steady_time_step_control->steady_step_1_to_2 = 0;
  }

  if (cs_glob_steady_time_step_control->steady_step >= 1)
    cs_glob_steady_time_step_control->steady_step_1_to_2++;

  if (cs_glob_steady_time_step_control->steady_step_1_to_2
      > cs_glob_steady_time_step_control->steady_sub_step_max) {
    ts->nt_max = ts->nt_cur+1;
    cs_log_printf(CS_LOG_DEFAULT, _("\n%s\n"),
                  "Computation stop after the last steady iteration");
    cs_glob_steady_time_step_control->steady_step_1_to_2 = 1;
  }

}

/*----------------------------------------------------------------------------*/
