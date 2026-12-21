/*============================================================================
 * Radiation solver operations.
 *============================================================================*/

/* This file is part of code_saturne, a general-purpose CFD tool.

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
  Street, Fifth Floor, Boston, MA 02110-1301, USA. */

/*----------------------------------------------------------------------------*/

#include "base/cs_defs.h"
#include "base/cs_math.h"

/*----------------------------------------------------------------------------
 * Standard C library headers
 *----------------------------------------------------------------------------*/

#include <assert.h>
#include <errno.h>
#include <stdio.h>
#include <stdarg.h>
#include <string.h>
#include <math.h>
#include <float.h>

#if defined(HAVE_MPI)
#include <mpi.h>
#endif

/*----------------------------------------------------------------------------
 *  Local headers
 *----------------------------------------------------------------------------*/

#include "base/cs_log.h"
#include "mesh/cs_mesh.h"
#include "mesh/cs_mesh_location.h"

#include "base/cs_field.h"
#include "base/cs_field_default.h"
#include "base/cs_field_pointer.h"
#include "gui/cs_gui_output.h"
#include "gui/cs_gui_radiative_transfer.h"

#include "base/cs_parameters.h"
#include "base/cs_parameters_check.h"
#include "base/cs_post.h"
#include "base/cs_prototypes.h"
#include "base/cs_thermal_model.h"

#include "rayt/cs_rad_transfer.h"

/*----------------------------------------------------------------------------
 *  Header for the current file
 *----------------------------------------------------------------------------*/

#include "rayt/cs_rad_transfer_fields.h"
#include "pprt/cs_physical_model.h"

/*=============================================================================
 * Additional Doxygen documentation
 *============================================================================*/

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*  \file cs_rad_transfer_fields.cpp
 *
 * \brief Properties definitions for radiative model.
*/

/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*=============================================================================
 * Public function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Create variable fields for radiative solver
 */
/*----------------------------------------------------------------------------*/

void
cs_rad_transfer_add_variable_fields(void)
{
  cs_rad_transfer_params_t *rt_params = cs_glob_rad_transfer_params;
  if (rt_params->type <= CS_RAD_TRANSFER_NONE)
    return;

  /* Coherency check with thermal model */
  if (   rt_params->type == CS_RAD_TRANSFER_DOM
      || rt_params->type == CS_RAD_TRANSFER_P1)
    cs_parameters_is_in_range_int
      (CS_ABORT_DELAYED,
       _("in Radiative module"),
       _("Thermal model option (cs_glob_thermal model->thermal_variable)"),
       cs_glob_thermal_model->thermal_variable,
       CS_THERMAL_MODEL_TEMPERATURE, CS_THERMAL_MODEL_TOTAL_ENERGY);

  cs_parameters_error_barrier();

  const int keyvis = cs_field_key_id("post_vis");

  /* radiance (per band) */
  char f_name[80];
  char f_label[80];
  char suffix[16];

  if (rt_params->save_radiance_dir) {
    for (int gg_id = 0; gg_id < rt_params->nwsgg; gg_id ++) {
      bool one_dir = false;
      bool finished = false;
      int kdir = 0;
      /* For direct solar radiation */
      if ((gg_id == rt_params->atmo_dr_id)
          || (gg_id == rt_params->atmo_dr_o3_id)) {
        one_dir = true;
      }

      for (int kk = -1; kk <= 1 && !finished; kk+=2) {
        for (int ii = -1; ii <= 1 && !finished; ii+=2) {
          for (int jj = -1; jj <= 1 && !finished; jj+=2) {

            for (int dir_id = 0;
                dir_id < rt_params->ndirs && !finished;
                dir_id++, kdir++) {

              int n_dirs = 8 * rt_params->ndirs;
              if (one_dir) {
                finished = true;
                n_dirs = 1;
              }
              int rad_id = n_dirs * gg_id + kdir;


              snprintf(suffix,  15, "_%02d_%02d", gg_id, kdir);
              suffix[15] = '\0';

              snprintf(f_name, 63, "radiance%s", suffix); f_name[63] = '\0';
              snprintf(f_label, 63, "Radiance%s", suffix); f_label[63]  = '\0';
              int f_id = cs_variable_field_create(f_name,
                                                  f_label,
                                                  CS_MESH_LOCATION_CELLS,
                                                  1);

              cs_field_t *f = cs_field_by_id(f_id);

              cs_field_pointer_map_indexed(CS_ENUMF_(radiance), rad_id, f);

              f->set_key_int(keyvis, 0);

              /* Equation parameters */
              cs_equation_param_t *eqp = cs_field_get_equation_param(f);
              eqp->verbosity =  rt_params->verbosity - 1;
              eqp->iconv = 1; /* pure convection */
              eqp->idiff  = 0; /* no diffusion */
              eqp->istat = 0; /* no unsteady term */
              eqp->idircl= 0; /* No reinforcement of diagonal */
              eqp->idifft = 0;
              eqp->isstpc =  0;
              eqp->nswrsm =  1; /* One sweep is sufficient because of the upwind scheme */
              eqp->imrgra =  cs_glob_space_disc->imrgra;
              eqp->blencv =  0; /* Pure upwind...*/
              eqp->epsrsm =  1e-05; /* should not be smaller than epsilo... */
              /* Exponential scheme: the scaled rows of optically thick cells
                 dominate the normalization of the residual */
              if (rt_params->exp_scheme)
                eqp->epsilo = 1e-12;

              if (rt_params->dispersion) {
                eqp->idiff  =  1; /* Added face diffusion */
                eqp->nswrgr = 20;
                eqp->nswrsm =  2;
              }
            }
          }
        }
      }
    }
  }
  else {
    /* radiance (per band) */
    for (int gg_id = 0; gg_id < rt_params->nwsgg; gg_id ++) {
      snprintf(suffix,  15, "_%02d", gg_id);
      suffix[15] = '\0';

      snprintf(f_name, 63, "radiance%s", suffix); f_name[63] = '\0';
      snprintf(f_label, 63, "Radiance%s", suffix); f_label[63]  = '\0';
      int f_id = cs_variable_field_create(f_name,
                                          f_label,
                                          CS_MESH_LOCATION_CELLS,
                                          1);

      cs_field_t *f = cs_field_by_id(f_id);

      cs_field_pointer_map_indexed(CS_ENUMF_(radiance), gg_id, f);

      f->set_key_int(keyvis, 0);

      /* Equation parameters */
      cs_equation_param_t *eqp = cs_field_get_equation_param(f);
      eqp->verbosity =  rt_params->verbosity - 1;
      eqp->iconv = 1; /* pure convection */
      eqp->idiff  = 0; /* no diffusion */
      eqp->istat = 0; /* no unsteady term */
      eqp->idircl= 0; /* No reinforcement of diagonal */
      eqp->idifft = 0;
      eqp->isstpc =  0;
      eqp->nswrsm =  1; /* One sweep is sufficient because of the upwind scheme */
      eqp->imrgra =  cs_glob_space_disc->imrgra;
      eqp->blencv =  0; /* Pure upwind...*/
      eqp->epsrsm =  1e-05; /* should not be smaller than epsilo... */
      /* Exponential scheme: the scaled rows of optically thick cells
         dominate the normalization of the residual */
      if (rt_params->exp_scheme)
        eqp->epsilo = 1e-12;

      if (rt_params->dispersion) {
        eqp->idiff  =  1; /* Added face diffusion */
        eqp->nswrgr = 20;
        eqp->nswrsm =  2;
      }
    }
  }

}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Create property fields for radiative solver
 */
/*----------------------------------------------------------------------------*/

void
cs_rad_transfer_add_property_fields(void)
{
  cs_rad_transfer_params_t *rt_params = cs_glob_rad_transfer_params;
  if (rt_params->type <= CS_RAD_TRANSFER_NONE)
    return;

  const int keylbl = cs_field_key_id("label");
  const int keyvis = cs_field_key_id("post_vis");
  const int keylog = cs_field_key_id("log");

  cs_field_t *f = nullptr;

  int field_type = CS_FIELD_INTENSIVE | CS_FIELD_PROPERTY;
  int location_id = CS_MESH_LOCATION_CELLS;

  {
    f = cs_field_create("rad_energy",
                        field_type,
                        location_id,
                        1,
                        false);

    /* hide property */
    f->set_key_int(keyvis, 0);
    f->set_key_int(keylog, 0);

    /* set label */
    f->set_key_str(keylbl, "Rad energy");

    cs_field_pointer_map(CS_ENUMF_(rad_energy), f);
  }

  {
    f = cs_field_create("radiative_flux",
                        field_type,
                        location_id,
                        3,
                        false);

    /* hide property */
    f->set_key_int(keyvis, 0);
    f->set_key_int(keylog, 0);

    /* set label */
    f->set_key_str(keylbl, "Qrad");

    cs_field_pointer_map(CS_ENUMF_(rad_q), f);
  }

  for (int irphas = 0; irphas < rt_params->nrphas; irphas++) {

    char suffix[16];

    if (irphas > 0)
      snprintf(suffix,  15, "_%02d", irphas+1);
    else
      suffix[0]  = '\0';

    suffix[15] = '\0';

    char f_name[64], f_label[64];
    {
      snprintf(f_name, 63, "rad_st%s", suffix); f_name[63] = '\0';
      snprintf(f_label, 63, "Srad%s", suffix); f_label[63]  = '\0';
      f = cs_field_create(f_name,
                          field_type,
                          location_id,
                          1,
                          false);

      /* hide property */
      f->set_key_int(keyvis, 0);
      f->set_key_int(keylog, 0);

      /* set label */
      f->set_key_str(keylbl, f_label);

      cs_field_pointer_map_indexed(CS_ENUMF_(rad_est), irphas, f);
    }

    {
      snprintf(f_name, 63, "rad_st_implicit%s", suffix); f_name[63] = '\0';
      snprintf(f_label, 63, "ITSRI%s", suffix); f_label[63]  = '\0';
      f = cs_field_create(f_name,
                          field_type,
                          location_id,
                          1,
                          false);

      /* hide property */
      f->set_key_int(keyvis, 0);
      f->set_key_int(keylog, 0);

      /* set label */
      f->set_key_str(keylbl, f_label);

      cs_field_pointer_map_indexed(CS_ENUMF_(rad_ist), irphas, f);
    }

    {
      snprintf(f_name, 63, "rad_absorption%s", suffix); f_name[63] = '\0';
      snprintf(f_label, 63, "Absorp%s", suffix); f_label[63]  = '\0';
      f = cs_field_create(f_name,
                          field_type,
                          location_id,
                          1,
                          false);

      /* hide property */
      f->set_key_int(keyvis, 0);
      f->set_key_int(keylog, 0);

      /* set label */
      f->set_key_str(keylbl, f_label);

      cs_field_pointer_map_indexed(CS_ENUMF_(rad_abs), irphas, f);
    }

    {
      snprintf(f_name, 63, "rad_emission%s", suffix); f_name[63] = '\0';
      snprintf(f_label, 63, "Emiss%s", suffix); f_label[63]  = '\0';
      f = cs_field_create(f_name,
                          field_type,
                          location_id,
                          1,
                          false);

      /* hide property */
      f->set_key_int(keyvis, 0);
      f->set_key_int(keylog, 0);

      /* set label */
      f->set_key_str(keylbl, f_label);

      cs_field_pointer_map_indexed(CS_ENUMF_(rad_emi), irphas, f);
    }

    {
      snprintf(f_name, 63, "rad_absorption_coeff%s", suffix); f_name[63] = '\0';
      snprintf(f_label, 63, "CoefAb%s", suffix); f_label[63]  = '\0';
      f = cs_field_create(f_name,
                          field_type,
                          location_id,
                          1,
                          false);
      /* hide property */
      f->set_key_int(keyvis, 0);
      f->set_key_int(keylog, 0);

      /* set label */
      f->set_key_str(keylbl, f_label);

      cs_field_pointer_map_indexed(CS_ENUMF_(rad_cak), irphas, f);
    }
  }

  /* SLFM gas combustion radiation or atmospheric:
   * add cell fields per band */
  if (   cs_glob_physical_model_flag[CS_COMBUSTION_SLFM] == 1
      || cs_glob_physical_model_flag[CS_COMBUSTION_SLFM] == 3
      || rt_params->atmo_model != CS_RAD_ATMO_3D_NONE) {

    for (int gg_id = 0; gg_id < rt_params->nwsgg; gg_id ++) {

      char suffix[16];

      snprintf(suffix,  15, "_%02d", gg_id + 1);

      suffix[15] = '\0';

      char f_name[64], f_label[64];

      snprintf(f_name, 63, "spectral_absorption%s", suffix); f_name[63] ='\0';
      snprintf(f_label, 63, "Spectral Absorption%s", suffix); f_label[63] ='\0';

      f = cs_field_create(f_name,
                          field_type,
                          location_id,
                          1,
                          false);

      f->set_key_str(keylbl, f_label);
      f->set_key_int(keyvis, 0);
      f->set_key_int(keylog, 1);

      //TODO map it as
      // cs_field_pointer_map_indexed(CS_ENUMF_(rad_abs), gg_id, f);
      // Note: would be in conflict with rad_abs

      snprintf(f_name, 63, "spectral_absorption_coeff%s", suffix);
      f_name[63] ='\0';
      snprintf(f_label, 63, "Spectral Abs coef%s", suffix); f_label[63] ='\0';

      f = cs_field_create(f_name,
                          field_type,
                          location_id,
                          1,
                          false);

      f->set_key_str(keylbl, f_label);
      f->set_key_int(keyvis, 0);
      f->set_key_int(keylog, 1);


      snprintf(f_name, 63, "spectral_emission%s", suffix); f_name[63] ='\0';
      snprintf(f_label, 63, "Spectral Emission%s", suffix); f_label[63] ='\0';

      f = cs_field_create(f_name,
                          field_type,
                          location_id,
                          1,
                          false);

      f->set_key_str(keylbl, f_label);
      f->set_key_int(keyvis, 0);
      f->set_key_int(keylog, 1);
      //TODO map it as
      //cs_field_pointer_map_indexed(CS_ENUMF_(rad_emi), gg_id, f);
      // Note: would be in conflict with rad_abs
    }
  }

  int vis_gg = (rt_params->nwsgg == 1) ? 1 : 0;

  /* Atmospheric radiation: add cells field by band */
  if (rt_params->atmo_model != CS_RAD_ATMO_3D_NONE) {

    /* Upward rad flux by band */
    f = cs_field_create("rad_flux_up",
                        field_type,
                        location_id,
                        rt_params->nwsgg,
                        false);
    f->set_key_str(keylbl, "Upward radiative flux");
    cs_field_pointer_map(CS_ENUMF_(fup), f);

    f->set_key_int(keyvis, vis_gg);
    f->set_key_int(keylog, 1);

    /* Downward rad flux by band */
    // TODO sould be "class" fields as
    // cs_field_pointer_map_indexed(CS_ENUMF_(rad_cak), irphas, f);
    f = cs_field_create("rad_flux_down",
                        field_type,
                        location_id,
                        rt_params->nwsgg,
                        false);
    f->set_key_str(keylbl, "Downward radiative flux");
    cs_field_pointer_map(CS_ENUMF_(fdown), f);

    f->set_key_int(keyvis, vis_gg);
    f->set_key_int(keylog, 1);

    /* Upward absorption coefficient by band */
    f = cs_field_create("rad_absorption_coeff_up",
                        field_type,
                        location_id,
                        rt_params->nwsgg,
                        false);
    cs_field_pointer_map(CS_ENUMF_(rad_ck_up), f);

    f->set_key_int(keyvis, vis_gg);
    f->set_key_int(keylog, 1);

    /* Asymmetry factor (for solar only...)  per band */
    f = cs_field_create("asymmetry_factor",
                        field_type,
                        location_id,
                        rt_params->nwsgg,
                        false);

    f->set_key_int(keyvis, vis_gg);
    f->set_key_int(keylog, 1);

    /* Simple diffusion albedo (for solar only...)  per band */
    f = cs_field_create("simple_diffusion_albedo",
                        field_type,
                        location_id,
                        rt_params->nwsgg,
                        false);

    f->set_key_int(keyvis, vis_gg);
    f->set_key_int(keylog, 1);

    /* Upward absorption coefficient by band */
    f = cs_field_create("rad_absorption_coeff_down",
                        field_type,
                        location_id,
                        rt_params->nwsgg,
                        false);
    cs_field_pointer_map(CS_ENUMF_(rad_ck_down), f);

    f->set_key_int(keyvis, vis_gg);
    f->set_key_int(keylog, 1);
  }

  /* Boundary face fields */
  location_id = CS_MESH_LOCATION_BOUNDARY_FACES;

  /* Albedo Fields for atmospheric diFfuse Solar (FS) model */
  if (rt_params->atmo_model & CS_RAD_ATMO_3D_DIFFUSE_SOLAR) {
    f = cs_field_by_name_try("boundary_albedo");
    if (f == nullptr) {
      f = cs_field_create("boundary_albedo",
                          field_type,
                          location_id,
                          1,
                          false);

      f->set_key_str(keylbl, "Albedo");
      f->set_key_int(keyvis, 1);
      f->set_key_int(keylog, 1);
    }
  }

  {
    f = cs_field_by_name_try("boundary_temperature");
    if (f == nullptr)
      f = cs_parameters_add_boundary_temperature();

    if (!cs_field_is_key_set(f, keylog))
      f->set_key_int(keylog, 1);
    if (!cs_field_is_key_set(f, keyvis))
      f->set_key_int(keyvis, CS_POST_ON_LOCATION);
  }

  {
    f = cs_field_create("rad_incident_flux",
                        field_type,
                        location_id,
                        1,
                        false);
    f->set_key_str(keylbl, "Incident_flux");
    cs_field_pointer_map(CS_ENUMF_(qinci), f);
  }

  if (   rt_params->imoadf >= 1
      || rt_params->immadfs >= 1
      || rt_params->imfsck >= 1
      || rt_params->imrcfsk >= 1
      || rt_params->atmo_model != CS_RAD_ATMO_3D_NONE) {
    f = cs_field_create("spectral_rad_incident_flux",
                        field_type,
                        location_id,
                        rt_params->nwsgg,
                        false);
    f->set_key_str(keylbl, "Spectral_incident_flux");
    cs_field_pointer_map(CS_ENUMF_(qinsp), f);

    f->set_key_int(keyvis, vis_gg);
    f->set_key_int(keylog, 1);
  }

  {
    f = cs_field_create("wall_thermal_conductivity",
                        field_type,
                        location_id,
                        1,
                        false);
    f->set_key_str(keylbl, "Th_conductivity");
    cs_field_pointer_map(CS_ENUMF_(xlam), f);
  }

  {
    f = cs_field_create("wall_thickness",
                        field_type,
                        location_id,
                        1,
                        false);
    f->set_key_str(keylbl, "Thickness");
    cs_field_pointer_map(CS_ENUMF_(epa), f);
  }

  {
    f = cs_field_by_name_try("emissivity");
    if (f == nullptr)
      f = cs_field_create("emissivity",
                          field_type,
                          location_id,
                          1,
                          false);
    f->set_key_str(keylbl, "Emissivity");
    cs_field_pointer_map(CS_ENUMF_(emissivity), f);
  }

  {
    f = cs_field_create("rad_net_flux",
                        field_type,
                        location_id,
                        1,
                        false);
    f->set_key_str(keylbl, "Net_flux");
    cs_field_pointer_map(CS_ENUMF_(fnet), f);
  }

  {
    f = cs_field_create("rad_convective_flux",
                        field_type,
                        location_id,
                        1,
                        false);
    f->set_key_str(keylbl, "Convective_flux");
    cs_field_pointer_map(CS_ENUMF_(fconv), f);
  }

  {
    f = cs_field_create("rad_exchange_coefficient",
                        field_type,
                        location_id,
                        1,
                        false);
    f->set_key_str(keylbl, "Convective_exch_coef");
    cs_field_pointer_map(CS_ENUMF_(hconv), f);
  }

  /* Postprocessing */

  cs_gui_radiative_transfer_postprocess();
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Set default values for field ids which are needed in the rad transfer
 * solver.
 */
/*--------------------------------------------------------------------------*/

void
cs_rad_transfer_set_default_ids(void)
{
  /* Default initialization of external fields' ids which may be needed */
  if (CS_F_(t) != nullptr)
    cs::rad::set_temp_id(CS_F_(t)->id);

  cs_field_t *f = nullptr;
  f = cs_field_try("ym_co2");
  if (f != nullptr)
    cs::rad::set_co2_id(f->id);

  f = cs_field_try("ym_h2o");
  if (f != nullptr)
    cs::rad::set_h2o_id(f->id);

  if (CS_F_(t_b) != nullptr)
    cs::rad::set_b_temp_id(CS_F_(t_b)->id);

  if (CS_F_(rho) != nullptr)
    cs::rad::set_rho_id(CS_F_(rho)->id);
}
/*----------------------------------------------------------------------------*/
