/*============================================================================
 * Cooling towers related functions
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
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(HAVE_MPI)
#include <mpi.h>
#endif

/*----------------------------------------------------------------------------
 * Local headers
 *----------------------------------------------------------------------------*/

#include "bft/bft_error.h"
#include "bft/bft_printf.h"

#include "atmo/cs_air_props.h"
#include "atmo/cs_atmo.h"
#include "atmo/cs_atmo_profile_std.h"
#include "base/cs_base.h"
#include "base/cs_boundary_conditions.h"
#include "base/cs_boundary_zone.h"
#include "base/cs_field.h"
#include "base/cs_field_default.h"
#include "base/cs_field_operator.h"
#include "base/cs_field_pointer.h"
#include "base/cs_halo.h"
#include "base/cs_halo_perio.h"
#include "atmo/cs_intprf.h"
#include "base/cs_log.h"
#include "base/cs_math.h"
#include "base/cs_mem.h"
#include "mesh/cs_mesh.h"
#include "mesh/cs_mesh_location.h"
#include "mesh/cs_mesh_quantities.h"
#include "base/cs_parameters.h"
#include "base/cs_parall.h"
#include "base/cs_physical_constants.h"
#include "pprt/cs_physical_model.h"
#include "base/cs_prototypes.h"
#include "base/cs_restart_default.h"
#include "base/cs_thermal_model.h"
#include "base/cs_volume_zone.h"

#include "ctwr/cs_ctwr.h"

/*----------------------------------------------------------------------------
 *  Header for the current file
 *----------------------------------------------------------------------------*/

#include "ctwr/cs_ctwr_physical_properties.h"

/*----------------------------------------------------------------------------*/

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*=============================================================================
 * Public function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute cell reference pressure
 *
 * \param[in]     cell_id       Cell index
 * \param[in]     p0            Fluid properties reference pressure
 * \param[in]     ref_pressure  Atmospheric reference pressure
 * \return        pphy          Reference pressure
 */
/*----------------------------------------------------------------------------*/

cs_real_t
cs_ctwr_compute_reference_pressure(cs_lnum_t  cell_id,
                                   cs_real_t  p0,
                                   cs_field_t *ref_pressure)
{
  const cs_real_3_t *cell_cen = (const cs_real_3_t *)cs_glob_mesh_quantities->cell_cen;

  if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] == CS_ATMO_OFF) {
    return p0;
  }

  else {
    cs_real_t pphy = 0;
    cs_real_t dum = 0;
    const cs_fluid_properties_t *fluid_props = cs_glob_fluid_properties;
    if (cs_glob_atmo_option->meteo_profile == 0) {
      cs_atmo_profile_std(0., /* z_ref */
                          fluid_props->p0,
                          fluid_props->t0,
                          cell_cen[cell_id][2], &pphy, &dum, &dum);
    }
    else if (cs_glob_atmo_option->meteo_profile == 1) {
      int nbmett = cs_glob_atmo_option->met_1d_nlevels_t;
      int nbmetm = cs_glob_atmo_option->met_1d_ntimes;
      pphy = cs_intprf(nbmett,
          nbmetm,
          cs_glob_atmo_option->z_temp_met,
          cs_glob_atmo_option->time_met,
          cs_glob_atmo_option->hyd_p_met,
          cell_cen[cell_id][2],
          cs_glob_time_step->t_cur);
    }
    else {
      pphy = ref_pressure->val[cell_id];
    }
    return pphy;
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Reset the field variables based on the restart values
 *
 * \param[in]     rho0        Reference density of humid air
 * \param[in]     t0          Reference temperature of humid air (Kelvin)
 * \param[in]     p0          Reference pressure
 * \param[in]     humidity0   Reference humidity
 * \param[in]     molmassrat  Dry air to water vapor molecular mass ratio
 */
/*----------------------------------------------------------------------------*/

void
cs_ctwr_restart_field_vars(cs_real_t  rho0,
                           cs_real_t  t0,
                           cs_real_t  p0,
                           cs_real_t  humidity0,
                           cs_real_t  molmassrat)
{
  const cs_mesh_t *m = cs_glob_mesh;
  const cs_halo_t *halo = m->halo;
  const cs_lnum_t n_cells = m->n_cells;
  const cs_lnum_t n_cells_with_ghosts = m->n_cells_with_ghosts;

  cs_ctwr_option_t *ct_opt = cs_get_glob_ctwr_option();

  /* Fields necessary for humid atmosphere model */
  cs_field_t *meteo_pressure = cs_field_try("meteo_pressure");
  cs_field_t *yw_liq = cs_field_try("liquid_water");
  cs_field_t *real_temp = cs_field_try("real_temperature");
  cs_field_t *beta_h = cs_field_try("thermal_expansion");

  /* Initialize the fields - based on map */
  auto cp_h = CS_F_(cp)->get_val_s();     /* Humid air (bulk) Cp */
  cs_span<cs_real_t> t_h;
  cs_span<cs_real_t> t_h_a;
  cs_span<cs_real_t> theta_liq;
  if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] == CS_ATMO_HUMID) {
    t_h = cs_field("real_temperature")->get_val_s(); /* Humid air temp */
    theta_liq = cs_field("temperature")->get_val_s(); /* Liq. pot. temp. */
  }
  else {
    t_h = cs_field("temperature")->get_val_s(); /* Humid air temp */
    t_h_a = cs_field("temperature")->get_val_s(1); /* Humid air temp */
  }

  auto h_h = CS_F_(h)->get_val_s();     /* Humid air enthalpy */
  auto ym_w = CS_F_(ym_w)->get_val_s(); /* Water mass fraction in humid air */
  auto x_s = cs_field("x_s")->get_val_s(); /* Saturated humidity */
  auto x = CS_F_(humid)->get_val_s();      /* Absolute humidity in
                                              humid air (bulk) */

  /* Packing liquid quantities */
  auto t_l_p = CS_F_(t_l_pack)->get_val_s();   /* Liquid temperature */
  auto yh_l_p = CS_F_(yh_l_pack)->get_val_s(); /* Liquid enthalpy */
  auto y_l_p = CS_F_(y_l_pack)->get_val_s();   /* Liquid mass per
                                                  unit cell volume */

  auto vel_l = cs_field("vertvel_l")->get_val_s(); /* Liquid vertical velocity */

  /* Rain variables */
  cs_field_t *cfld_yp = nullptr;
  if (ct_opt->mixture_model)
    cfld_yp = cs_field_try("x_p_01"); /* Rain mass fraction */
  else
    cfld_yp = cs_field_try("ym_l_r"); /* Rain mass fraction */

  cs_field_t *cfld_taup = cs_field_by_composite_name(cfld_yp->name,"drift_tau");
  cs_field_t *cfld_drift_vel = cs_field_by_composite_name(cfld_yp->name,"drift_vel");
  cs_span<cs_real_t> cpro_taup;
  cs_array<cs_real_t> _cpro_taup;
  if (cfld_taup != nullptr)
    cpro_taup = cfld_taup->get_val_s();
  else {
    _cpro_taup = cs_array<cs_real_t>(n_cells_with_ghosts, cs_alloc_mode);
    cpro_taup = _cpro_taup.view_1d();
  }

  /* Check if droplet relaxation time was already read from restart file */
  const bool read_taup
    = (   cfld_taup != nullptr
       && cs_restart_get_field_read_status(cfld_taup->id) > 0);

  /* Get ct zones information */

  int *_n_ct_zones = cs_get_glob_ctwr_n_zones();
  cs_ctwr_zone_t **_ct_zone = cs_get_glob_ctwr_zone();

  /* Check if there are any leaking packing zones, if yes, there is rain */
  for (int ict = 0; ict < *_n_ct_zones && !(ct_opt->has_rain); ict++) {
    cs_ctwr_zone_t *ct = _ct_zone[ict];
    if (ct->xleak_fac > 0.0)
      ct_opt->has_rain = true;
  }

  const cs_air_fluid_props_t  *air_prop = cs_glob_air_props;
  cs_real_t rho_l = air_prop->rho_l;
  cs_real_t visc = cs_glob_fluid_properties->viscl0;
  cs_real_t droplet_diam = air_prop->droplet_diam;

  cs_real_t gravity[] = {cs_glob_physical_constants->gravity[0],
                         cs_glob_physical_constants->gravity[1],
                         cs_glob_physical_constants->gravity[2]};

  /* Recompute the initial values which were used in the initialization of
   * the calculation which is being restarted */
  cs_real_t ym_w_ini = humidity0 / (1.0 + humidity0); // From 'ctiniv'
  if (ym_w_ini < 0.0)
    ym_w_ini = 0;

  if (ym_w_ini >= 1.0)
    ym_w_ini = 1. - cs_math_epzero;

  cs_real_t x_ini = ym_w_ini/(1.0-ym_w_ini);

  cs_real_t t_h_ini = t0 - cs_physical_constants_celsius_to_kelvin;

  cs_real_t rho_h_ini = cs_air_rho_humidair(x_ini,
                                            rho0,
                                            p0,
                                            t0,
                                            molmassrat,
                                            t_h_ini);

  /* Clip counters for humidity / water variables */
  int nclip_yw_min = 0;
  int nclip_yw_max = 0;

  /* drift vel view if needed */
  cs_span_2d<cs_real_t> drift_vel;
  if (ct_opt->has_rain && cfld_drift_vel != nullptr)
    drift_vel = cfld_drift_vel->get_val_v();
  
  /* Initialize the cooling towers variables */

  for (cs_lnum_t cell_id = 0; cell_id < n_cells; cell_id++) {

    /* Update humidity field */

    /* Clippings of water mass fraction */
    if (ym_w[cell_id] < 0.0) {
      ym_w[cell_id] = 0;
      nclip_yw_min += 1;
    }

    if (ym_w[cell_id] >= 1.0) {
      ym_w[cell_id] = 1. - cs_math_epzero;
      nclip_yw_max += 1;
    }

    if (ct_opt->mixture_model)
      x[cell_id] = ym_w[cell_id]/(1.0 - ym_w[cell_id] - cfld_yp->val[cell_id]);
    else
      x[cell_id] = ym_w[cell_id]/(1.0 - ym_w[cell_id]);

    /* Compute cell reference pressure and humid air density / temperature */
    const cs_real_t pphy
      = cs_ctwr_compute_reference_pressure(cell_id, p0, meteo_pressure);

    cs_real_t rho_h_loc = rho_h_ini;
    if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] == CS_ATMO_HUMID) {
      cs_rho_humidair(ym_w[cell_id],
                      theta_liq[cell_id],
                      pphy,
                      &(yw_liq->val[cell_id]),
                      &(real_temp->val[cell_id]),
                      &rho_h_loc,
                      &(beta_h->val[cell_id]));
    }
    else {
      if (t_h_a != nullptr)
        t_h_a[cell_id] = t_h[cell_id];
    }

    /* Update the humid air enthalpy based on the solved value of T_h */
    x_s[cell_id] = cs_air_x_sat(t_h[cell_id], pphy);

    cp_h[cell_id] = cs_air_cp_humidair(x[cell_id], x_s[cell_id]);

    h_h[cell_id] = cs_air_h_humidair(cp_h[cell_id],
                                     x[cell_id],
                                     x_s[cell_id],
                                     t_h[cell_id]);

    /* Update the liquid temperature based on the solved liquid enthalpy
     * NB: May not be required as it is also done in 'cs_ctwr_phyvar_update'?
     * No, it must be done here because here we sweep over the entire
     * computational domain whereas 'cs_ctwr_phyvar_update' updates
     * T_l only over the packing zones */
    t_l_p[cell_id]
      = (cs_glob_physical_model_flag[CS_ATMOSPHERIC] == CS_ATMO_OFF)
        ? (t0 - cs_physical_constants_celsius_to_kelvin) : 0.;
    if (y_l_p[cell_id] > 0.) {
      cs_real_t h_liq = yh_l_p[cell_id] / y_l_p[cell_id];
      t_l_p[cell_id] = cs_liq_h_to_t(h_liq);
    }

    /* Initialize the liquid vertical velocity component
     * this is correct for droplet and extended for other packing zones
     * NB: this value is the terminal velocity of the droplets, computed
     * with the drag coefficient of the deformed droplets (Dreyer), as in
     * the rain velocity equation */

    if (!read_taup) {
      cs_real_t v_lim
        = cs_air_droplet_terminal_velocity(droplet_diam, rho_h_loc, visc, rho_l,
                                           cs_glob_air_props->sigma,
                                           cs_math_3_norm(gravity));

      cpro_taup[cell_id] = v_lim / cs_math_3_norm(gravity);
    }

    /* Initialize rain variable */
    if (ct_opt->has_rain) {//FIXME useless
      drift_vel(cell_id, 0) = cpro_taup[cell_id] * gravity[0];
      drift_vel(cell_id, 1) = cpro_taup[cell_id] * gravity[1];
      drift_vel(cell_id, 2) = cpro_taup[cell_id] * gravity[2];
    }

  }

  cs_gnum_t n_g_clip_yw_min = nclip_yw_min;
  cs_gnum_t n_g_clip_yw_max = nclip_yw_max;

  cs::parall::sum(n_g_clip_yw_min, n_g_clip_yw_max);

  /* Printing clips in listing */
  if (n_g_clip_yw_min >= 1 || n_g_clip_yw_max >= 1) {
    bft_printf("WARNING : clipping on water mass fraction at restart in"
               "cs_ctwr_restart_field_vars : min_clip = %lu, max_clip = %lu\n",
               (unsigned long)n_g_clip_yw_min, (unsigned long)n_g_clip_yw_max);
  }

  /* Loop over exchange zones */
  for (int ict = 0; ict < *_n_ct_zones; ict++) {
    cs_ctwr_zone_t *ct = _ct_zone[ict];

    const cs_lnum_t *ze_cell_ids = cs_volume_zone_by_name(ct->name)->elt_ids;
    for (cs_lnum_t i = 0; i < ct->n_cells; i++) {
      cs_lnum_t cell_id = ze_cell_ids[i];

      /* Initialize the liquid vertical velocity component
       * this is correct for droplet and extended for other packing zones */
      vel_l[cell_id] = ct->v_liq_pack;
    }
  }

  //Check enthalpies
  cs_real_t h_max = -1.e12;
  cs_real_t h_min = 1.e12;
  for (cs_lnum_t cell_id = 0; cell_id < n_cells; cell_id++) {
    h_min = cs::min(h_min,h_h[cell_id]);
    h_max = cs::max(h_max,h_h[cell_id]);
  }

  /* Parallel synchronization */
  if (halo != nullptr) {
    cs_halo_sync(halo, CS_HALO_STANDARD, vel_l);
    cs_halo_sync(halo, CS_HALO_STANDARD, cpro_taup);
    if (cfld_yp != nullptr)
      cs_halo_sync_var(halo, CS_HALO_STANDARD, cfld_yp->val);
    if (cfld_drift_vel != nullptr) {
      cs_halo_sync_var_strided(halo, CS_HALO_STANDARD, cfld_drift_vel->val, 3);
      if (m->n_init_perio > 0)
        cs_halo_perio_sync_var_vect(halo, CS_HALO_STANDARD,
                                    cfld_drift_vel->val, 3);
    }
  }

}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Update the thermo physical properties fields for the humid air and
 *        the liquid.
 *
 * \param[in]     rho0        Reference density of humid air
 * \param[in]     t0          Reference temperature of humid air (Kelvin)
 * \param[in]     p0          Reference pressure
 */
/*----------------------------------------------------------------------------*/

void
cs_ctwr_phyvar_update(cs_real_t  rho0,
                      cs_real_t  t0,
                      cs_real_t  p0)
{
  const cs_lnum_2_t *i_face_cells = cs_glob_mesh->i_face_cells;
  const cs_lnum_t *b_face_cells = cs_glob_mesh->b_face_cells;
  const cs_halo_t *halo = cs_glob_mesh->halo;

  const int *bc_type = cs_glob_bc_type;

  const cs_real_t *cell_f_vol = cs_glob_mesh_quantities->cell_vol;
  cs_air_fluid_props_t *air_prop = cs_glob_air_props;

  cs_ctwr_option_t *ct_opt = cs_get_glob_ctwr_option();
  /* Fields necessary for humid atmosphere model */
  cs_field_t *meteo_pressure = cs_field_try("meteo_pressure");
  cs_field_t *yw_liq = cs_field_try("liquid_water");
  cs_field_t *real_temp = cs_field_try("real_temperature");
  cs_field_t *beta_h = cs_field_try("thermal_expansion");

  /* Water / air molar mass ratio */
  const cs_real_t molmassrat = air_prop->molmass_rat;

  /* Reference density is either :
   * - The mixture density (air + rain) if mixture model activated
   * - Humid air density otherwise */
  cs_span<cs_real_t> rho;
  cs_span<cs_real_t> rho_h;
  if (ct_opt->mixture_model) {
    rho = CS_F_(rho)->get_val_s(); /* Humid air + rain (bulk) density */
    rho_h = cs_field("rho_humid_air")->get_val_s(); /* Humid air density */
  }
  else {
    rho = CS_F_(rho)->get_val_s();
    rho_h = CS_F_(rho)->get_val_s();
  }

  cs_real_t rho_l = air_prop->rho_l;  /* Liquid density */
  auto cp_h = CS_F_(cp)->get_val_s(); /* Humid air (bulk) Cp */

  /* Fields based on maps */

  cs_span<cs_real_t> t_h;
  cs_span<cs_real_t> theta_liq;
  if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] == CS_ATMO_HUMID) {
    t_h = cs_field("real_temperature")->get_val_s(); /* Humid air temp */
    theta_liq = cs_field("temperature")->get_val_s(); /* Liq. pot. temp. */
  }
  else
    t_h = cs_field("temperature")->get_val_s(); /* Humid air temp */

  auto h_h = CS_F_(h)->get_val_s(); /* Humid air enthalpy */
  auto therm_diff_h = cs_field("thermal_conductivity")->get_val_s();
  auto cpro_x1 = cs_field("x_c")->get_val_s();
  auto bpro_x1 = cs_field("b_x_c")->get_val_s();
  auto ym_w = CS_F_(ym_w)->get_val_s(); /* Water mass fraction in humid air */

  cs_span<cs_real_t> vol_f_c;
  if (ct_opt->mixture_model)
    vol_f_c = cs_field("vol_f_c")->get_val_s(); /* Vol frac.  cont. phase */

  auto x = CS_F_(humid)->get_val_s();      /* Absolute humidity
                                                         in bulk air */
  auto x_s = cs_field("x_s")->get_val_s();      /* Saturated humidity */
  auto x_rel = cs_field("x_rel")->get_val_s();  /* Relative humidity */

/* Packing zone variables */
  auto t_l_p = CS_F_(t_l_pack)->get_val_s();     /* Liquid temp */
  auto h_l_p = cs_field("h_l_packing")->get_val_s();  /* Liquid enthalpy */
  auto yh_l_p = CS_F_(yh_l_pack)->get_val_s();   /* Ylp.hlp */
  auto y_l_p = CS_F_(y_l_pack)->get_val_s(); /* Liquid mass per unit
                                                         cell volume*/
  auto ym_l_p = cs_field("ym_l_packing")->get_val_s(); /* Liquid mass
                                                                * fraction in
                                                                * packing */
  auto vel_l = cs_field("vertvel_l")->get_val_s(); /* Liquid vertical
                                                            velocity */
  auto mf_l = cs_field("mass_flux_l")->get_val_s(); /* Liquid mass flux */

  auto liq_mass_flow
    = cs_field("inner_mass_flux_y_l_packing")->get_val_s(); //FIXME

  /* Variable and properties for rain zones */
  cs_field_t *cfld_yp = nullptr;
  if (ct_opt->mixture_model)
    cfld_yp = cs_field_try("x_p_01");   /* Rain mass fraction */
  else
    cfld_yp = cs_field_try("ym_l_r");   /* Rain mass fraction */

  auto vol_f_r = cs_field("vol_f_r")->get_val_s(); /* Vol frac. rain */

  auto ymh_l_r = cs_field("ymh_l_r")->get_val_s();  /* Ylr time hlr */
  auto h_l_r   = cs_field("h_l_r")->get_val_s();    /* Rain enthalpy */
  auto t_l_r   = cs_field("temp_l_r")->get_val_s(); /* Rain temperature */

  cs_real_t *ym_l_r = nullptr;
  cs_real_t *ym_l_r_pre = nullptr;
  if (cfld_yp != nullptr) {
    ym_l_r = cfld_yp->val;
    ym_l_r_pre = cfld_yp->val_pre;
  }

  cs_real_t *rain_b_mass_flow
    = cs_field_by_composite_name("boundary_mass_flux",cfld_yp->name)->val;

  cs_lnum_t n_cells = cs_glob_mesh->n_cells;
  cs_lnum_t n_b_faces = cs_glob_mesh->n_b_faces;

  cs_real_t lambda_h = cs_glob_air_props->lambda_h;

  /* Clipping counters for water / humidity variables */
  int nclip_yw_min = 0;
  int nclip_yw_max = 0;
  int nclip_yr_min = 0;
  int nclip_yr_max = 0;

  cs_real_t pphy = p0;

  for (cs_lnum_t cell_id = 0; cell_id < n_cells; cell_id++) {

    /* Clippings of water mass fraction */
    if (ym_w[cell_id] < 0.0) {
      ym_w[cell_id] = 0;
      nclip_yw_min += 1;
    }
    if (ym_w[cell_id] >= 1.0) {
      ym_w[cell_id] = 1. - cs_math_epzero;
      nclip_yw_max += 1;
    }

    /* Clippings of rain mass fraction */
    if (ym_l_r != nullptr) {
      if (ym_l_r[cell_id] < 0.0) {
        ym_l_r[cell_id] = 0;
        nclip_yr_min += 1;
      }

      if (ct_opt->mixture_model) {
        if ((ym_l_r[cell_id] + ym_w[cell_id]) >= 1.0) {
          ym_l_r[cell_id] = 1. - ym_w[cell_id] - cs_math_epzero;
          nclip_yr_max += 1;
        }
      }

      /* Recompute rain enthalpy and temperature from Ylr.hlr */
      if (ym_l_r[cell_id] > 1.e-6) {
        h_l_r[cell_id] = ymh_l_r[cell_id]/ym_l_r[cell_id];
        t_l_r[cell_id] = cs_liq_h_to_t(h_l_r[cell_id]);
      }
      else {
        h_l_r[cell_id] = h_h[cell_id];
        t_l_r[cell_id] = t_h[cell_id];
      }
    }

    /* Continuous phase mass fraction */
    if (ct_opt->mixture_model)
      cpro_x1[cell_id] = 1. - ym_l_r[cell_id];
    else
      cpro_x1[cell_id] = 1. - (ym_l_r[cell_id] / (1 + ym_l_r[cell_id]));

    //TODO not one for rain zones - Why not?
    //If it represents the humid air, then it should be one?  If it represents
    //the dry air, then it should account for both ym_l_r and ym_w
    //

    /* Update humidity field depending if rain contributed to bulk (mixture)
     * or not (must be computed before humid air density in non-atmo mode) */
    if (ct_opt->mixture_model)
      x[cell_id] = ym_w[cell_id] / (1.0 - ym_w[cell_id] - ym_l_r[cell_id]);
    else
      x[cell_id] = ym_w[cell_id] / (1.0 - ym_w[cell_id]);

    /* Compute cell reference pressure */
    pphy = cs_ctwr_compute_reference_pressure(cell_id, p0, meteo_pressure);
    /* Compute humid air density -> stored in reference density rho first */
    if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] == CS_ATMO_HUMID) {
      cs_rho_humidair(ym_w[cell_id],
                      theta_liq[cell_id],
                      pphy,
                      &(yw_liq->val[cell_id]),
                      &(real_temp->val[cell_id]),
                      &(rho[cell_id]),
                      &(beta_h->val[cell_id]));
    }
    else {
      rho[cell_id] = cs_air_rho_humidair(x[cell_id],
                                         rho0,
                                         pphy,
                                         t0,
                                         molmassrat,
                                         t_h[cell_id]);
    }

    /* If mixture model activated, humid air density is stored in associated
     * field, mixture density is then computed as reference density */
    if (ct_opt->mixture_model) {
      rho_h[cell_id] = rho[cell_id];
      /* Homogeneous mixture density */
      rho[cell_id] = 1. / ((1. - ym_l_r[cell_id])/rho_h[cell_id]
                     + ym_l_r[cell_id]/rho_l);
    }

    /* Update volume fractions for each phase */
    /* If no mixture model, continuous phase vol. frac. is 1 */
    if (ct_opt->mixture_model)
      vol_f_c[cell_id] = cpro_x1[cell_id] * rho[cell_id] / rho_h[cell_id];

    vol_f_r[cell_id] = ym_l_r[cell_id] * rho[cell_id] / rho_l;

    // FIXME for drops - This should be the proportion of 'gaseous' water
    // (dissolved and condensate) in the humid air:
    //   Y(dry air)+ Y(gasesous water) + Y(drops) = 1 in all computational cells
    //   If we do that, then the density needs to be revised as well and the
    //   temperatures of both the bulk (dry air + gaseous water +drops) and the
    //   humid air must be solved for.
    // Here, the approximation is that Y(drops) is negligible
    // This is NOT generally true : on MISTRAL, we reach Y(drops) > 0.5

    /* Saturated humidity */
    x_s[cell_id] = cs_air_x_sat(t_h[cell_id], pphy);

    /*Relative humidity */
    x_rel[cell_id] = x[cell_id] / x_s[cell_id];


    /* Update the humid air temperature using new enthalpy but old
     * Specific heat */

    cp_h[cell_id] = cs_air_cp_humidair(x[cell_id], x_s[cell_id]);

    h_h[cell_id] = cs_air_h_humidair(cp_h[cell_id],
                                     x[cell_id],
                                     x_s[cell_id],
                                     t_h[cell_id]);

    // Update the humid air enthalpy diffusivity lambda_h if solve for T_h?
    // Need to update since a_0 is variable as a function of T and humidity
    therm_diff_h[cell_id] = lambda_h;

  }
  cs_gnum_t n_g_clip_count[4] = {(cs_gnum_t)nclip_yw_min,
                                 (cs_gnum_t)nclip_yw_max,
                                 (cs_gnum_t)nclip_yr_min,
                                 (cs_gnum_t)nclip_yr_max};

  cs_parall_sum(4, CS_GNUM_TYPE, n_g_clip_count);

  /* Printing clips in listing */
  if (n_g_clip_count[0] >= 1 || n_g_clip_count[1] >= 1) {
    bft_printf("WARNING : clipping on rain mass fraction"
               "in cs_ctwr_phyvar_update: min_clip = %lu, max_clip = %lu\n",
               (unsigned long)n_g_clip_count[0],
               (unsigned long)n_g_clip_count[1]);
  }
  if (n_g_clip_count[2] >= 1 || n_g_clip_count[2] >= 1) {
    bft_printf("WARNING : clipping on water mass fraction"
                "in cs_ctwr_phyvar_update: min_clip = %lu, max_clip = %lu\n",
               (unsigned long)n_g_clip_count[2],
               (unsigned long)n_g_clip_count[3]);
  }

  /* If solving rain velocity */
  if (ct_opt->solve_rain_velocity) {
    int class_id = 1;
    char vg_lim_name[80];
    sprintf(vg_lim_name, "vg_lim_p_%02d", class_id);

    /* Drops terminal velocity fields */
    cs_field_t *vg_lim_p = cs_field(vg_lim_name);
    cs_real_t gravity[] = {cs_glob_physical_constants->gravity[0],
                           cs_glob_physical_constants->gravity[1],
                           cs_glob_physical_constants->gravity[2]};
    cs_field_t *cfld_taup = cs_field_by_composite_name(cfld_yp->name,"drift_tau");
    cs_real_t *cpro_taup = nullptr;
    if (cfld_taup != nullptr)
      cpro_taup = cfld_taup->val;

    /* Continuous phase drift velocity */
    cs_field_t *vd_c = cs_field("vd_c");

    /* Continuous phase velocity */
    cs_field_t *v_c = nullptr;
    if (ct_opt->mixture_model)
      v_c = cs_field("v_c");

    /* Rain drift velocity variables */
    char f_name[80];
    sprintf(f_name, "vd_p_%02d", class_id);
    cs_field_t *vd_p = cs_field(f_name);
    sprintf(f_name, "v_p_%02d", class_id);
    cs_field_t *vp = cs_field(f_name);
    cs_real_3_t *vel = (cs_real_3_t *)CS_F_(vel)->val;

    for (cs_lnum_t cell_id = 0; cell_id < n_cells; cell_id++) {
      for (cs_lnum_t i = 0; i < 3; i++) {

      /* Drops terminal velocity */
      vg_lim_p->val[cell_id * 3 + i] = cpro_taup[cell_id] * gravity[i];

      /* Continuous phase drift velocity */
      vd_c->val[cell_id * 3 + i] = 0.;

      /* Rain drops drift velocity calculation */
      if (ym_l_r[cell_id] > 1.e-9) {
        vd_p->val[cell_id*3 + i] = vp->val[cell_id*3 + i] - vel[cell_id][i];
      }
      else {
        vd_p->val[cell_id * 3 + i] = 0.;
      }
      vd_c->val[cell_id * 3 + i] -= ym_l_r[cell_id]
        * vd_p->val[cell_id * 3 + i];
      vd_c->val[cell_id * 3 + i] /= cpro_x1[cell_id];
      if (ct_opt->mixture_model)
        v_c->val[cell_id * 3 + i] = vel[cell_id][i] + vd_c->val[cell_id * 3 + i];
      }
    }
  }

  /* Cooling tower zones */
  cs_ctwr_zone_t **_ct_zone = cs_get_glob_ctwr_zone();
  const int *_n_ct_zones = cs_get_glob_ctwr_n_zones();

  /* Loop over Cooling tower zones */
  for (int ict = 0; ict < *_n_ct_zones; ict++) {
    cs_ctwr_zone_t *ct = _ct_zone[ict];

    const cs_lnum_t *ze_cell_ids = cs_volume_zone_by_name(ct->name)->elt_ids;

    /* Packing zone */
    for (cs_lnum_t i = 0; i < ct->n_cells; i++) {
      cs_lnum_t cell_id = ze_cell_ids[i];

      /* Update the injected liquid temperature
       * NB: (y_l_p.h_l) is transported and not (h_l) */
      if (y_l_p[cell_id] > 0.) {
        h_l_p[cell_id] = yh_l_p[cell_id] / y_l_p[cell_id];
        t_l_p[cell_id] = cs_liq_h_to_t(h_l_p[cell_id]);
        mf_l[cell_id] = y_l_p[cell_id] * rho_l * vel_l[cell_id];
        ym_l_p[cell_id] = y_l_p[cell_id] / (1 + y_l_p[cell_id]);
      }
    }

    /* Update Inlet packing zone temperature if imposed */
    if (ct->delta_t > 0) {
      /* Recompute outgoing temperature */
      ct->t_l_out = 0.0;

      /* Compute liquid water quantities
       * And humid air quantities at liquid outlet */
      for (cs_lnum_t i = 0; i < ct->n_outlet_faces; i++) {

        cs_lnum_t face_id = ct->outlet_faces_ids[i];
        cs_lnum_t cell_id_l;

        /* Convention: outlet is positive mass flux
         * Then upwind cell for liquid is i_face_cells[][0] */
        int sign = 1;
        if (liq_mass_flow[face_id] < 0) {
          sign = -1;
          cell_id_l = i_face_cells[face_id][1];
        }
        else {
          cell_id_l = i_face_cells[face_id][0];
        }

        /* h_l is in fact (y_l. h_l),
         * and the transport field is (y_l*liq_mass_flow) */
        ct->t_l_out += sign * t_l_p[cell_id_l]
          * y_l_p[cell_id_l] * liq_mass_flow[face_id];
        ct->q_l_out += sign * y_l_p[cell_id_l] * liq_mass_flow[face_id];
      }

      cs_parall_sum_scalars(ct->t_l_out, ct->q_l_out);

      ct->t_l_out /= ct->q_l_out;

      /* Relaxation of ct->t_l_bc */
      ct->t_l_bc = (1. - ct->relax) * ct->t_l_bc
                 + ct->relax * (ct->t_l_out + ct->delta_t);

      /* Clipping between 0 and 100 */
      ct->t_l_bc = cs::max(cs::min(ct->t_l_bc, 100.), 0.);
    }
  }

  /* Parallel synchronization */
  if (halo != nullptr) {
    cs_halo_sync(halo, CS_HALO_STANDARD, x);
    cs_halo_sync(halo, CS_HALO_STANDARD, x_s);
    cs_halo_sync(halo, CS_HALO_STANDARD, cpro_x1);
    cs_halo_sync(halo, CS_HALO_STANDARD, cp_h);
    cs_halo_sync(halo, CS_HALO_STANDARD, h_h);
    cs_halo_sync(halo, CS_HALO_STANDARD, rho);
    cs_halo_sync(halo, CS_HALO_STANDARD, t_l_p);
    cs_halo_sync(halo, CS_HALO_STANDARD, yh_l_p);
    cs_halo_sync(halo, CS_HALO_STANDARD, h_l_p);
  }

  for (cs_lnum_t face_id = 0; face_id < n_b_faces; face_id++) {
    bpro_x1[face_id] = cpro_x1[b_face_cells[face_id]];
  }

  /* Compute the rain mass change in the domain */
  if (cs_log_default_is_active()) {
    cs_real_t mass_rain = 0.;
    cs_real_t mass_rain_pre = 0.;

    for (cs_lnum_t cell_id = 0; cell_id < n_cells; cell_id++) {
      mass_rain += ym_l_r[cell_id] * rho_h[cell_id] * cell_f_vol[cell_id];
      mass_rain_pre += ym_l_r_pre[cell_id] * rho_h[cell_id] * cell_f_vol[cell_id];
    }

    cs_real_t mf_rain_walls = 0.;

    for (cs_lnum_t face_id = 0; face_id < n_b_faces; face_id++) {
      if (   bc_type[face_id] == CS_SMOOTHWALL
          || bc_type[face_id] == CS_ROUGHWALL) {
        cs_lnum_t cell_id = b_face_cells[face_id];
        mf_rain_walls += ym_l_r[cell_id] * rain_b_mass_flow[face_id];
      }
    }

    cs::parall::sum(mass_rain_pre, mass_rain, mf_rain_walls);

    bft_printf("  ** Cooling tower model: rain mass balance\n");
    bft_printf("     --------------------------------------\n\n");
    bft_printf("Total mass of rain at previous timestep:   %12.5e kg\n",
               mass_rain_pre);
    bft_printf("Total mass of rain at current timestep :   %12.5e kg\n",
               mass_rain);
    bft_printf("Rain mass rate of change in the domain :   %12.5e kg/s\n",
               (mass_rain - mass_rain_pre) / cs_glob_time_step->dt_ref);
    bft_printf("Outgoing rain mass flux through walls  :   %12.5e kg/s\n",
               mf_rain_walls);
  }
}

/*----------------------------------------------------------------------------*/
