/*============================================================================
 * Setup computation based on provided user data and functions.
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
 * Standard library headers
 *----------------------------------------------------------------------------*/

#include <assert.h>
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <string>

/*----------------------------------------------------------------------------
 * Local headers
 *----------------------------------------------------------------------------*/

#include "bft/bft_printf.h"
#include "base/cs_ale.h"
#include "base/cs_coupling.h"
#include "base/cs_fan.h"
#include "base/cs_field.h"
#include "base/cs_field_default.h"
#include "base/cs_field_operator.h"
#include "base/cs_field_pointer.h"
#include "base/cs_function_default.h"
#include "base/cs_gas_mix.h"
#include "base/cs_ibm.h"
#include "base/cs_internal_coupling.h"
#include "base/cs_mobile_structures.h"
#include "base/cs_parameters.h"
#include "base/cs_parameters_check.h"
#include "base/cs_physical_constants.h"
#include "base/cs_physical_properties.h"
#include "base/cs_porous_model.h"
#include "base/cs_porosity_from_scan.h"
#include "base/cs_post.h"
#include "base/cs_pressure_correction.h"
#include "base/cs_prototypes.h"
#include "base/cs_restart.h"
#include "base/cs_restart_map.h"
#include "base/cs_runaway_check.h"
#include "base/cs_syr_coupling.h"
#include "base/cs_thermal_model.h"
#include "base/cs_turbomachinery.h"
#include "base/cs_velocity_pressure.h"
#include "base/cs_vof.h"
#include "base/cs_wall_condensation.h"
#include "base/cs_wall_distance.h"
#include "base/cs_wall_functions.h"
#include "cdo/cs_domain_setup.h"
#include "gui/cs_gui.h"
#include "gui/cs_gui_boundary_conditions.h"
#include "gui/cs_gui_mobile_mesh.h"
#include "gui/cs_gui_output.h"
#include "gui/cs_gui_radiative_transfer.h"
#include "gui/cs_gui_specific_physics.h"
#include "lagr/cs_lagr.h"
#include "lagr/cs_lagr_options.h"
#include "mesh/cs_mesh_location.h"
#include "rayt/cs_rad_transfer.h"
#include "rayt/cs_rad_transfer_fields.h"
#include "rayt/cs_rad_transfer_options.h"
#include "turb/cs_turbulence_model.h"
#include "turb/cs_les_balance.h"

#include "pprt/cs_physical_model.h"
#include "atmo/cs_atmo.h"
#include "atmo/cs_atmo_variables.h"
#include "atmo/cs_at_data_assim.h"
#include "atmo/cs_atmo_ground_model.h"
#include "cfbl/cs_cf_thermo.h"
#include "cogz/cs_combustion_gas.h"
#include "cogz/cs_combustion_read_data.h"
#include "comb/cs_coal_read_data.h"
#include "ctwr/cs_ctwr.h"
#include "ctwr/cs_ctwr_variables.h"
#include "elec/cs_elec_model.h"
#include "gwf/cs_gwf.h"

/*----------------------------------------------------------------------------
 * Header for the current file
 *----------------------------------------------------------------------------*/

#include "base/cs_setup.h"
#include "model/cs_fields_rules_manager.h"
#include "model/cs_turbulent_flux_rules_manager.h"

/*----------------------------------------------------------------------------*/

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*----------------------------------------------------------------------------
 * Local type definitions
 *----------------------------------------------------------------------------*/

/*============================================================================
 * Private function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief First initialization stages
 */
/*----------------------------------------------------------------------------*/

static void
_init_setup(void)
{
  cs_log_printf
    (CS_LOG_DEFAULT,
     _("\n\n"
       "===============================================================\n\n\n"
       "                   CALCULATION PREPARATION\n"
       "                   =======================\n\n\n"
       "===============================================================\n\n\n"));

  /* Handle some reference and physical values */

  cs_fluid_properties_t *fp = cs_get_glob_fluid_properties();
  fp->pther = fp->p0;

  /* Other mappings */

  cs_set_glob_turb_model(); /* set global pointer to turbulence model */
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Disable logging and visualization for a given field.
 *
 * \param (in, out]  f  pointer to field
 */
/*----------------------------------------------------------------------------*/

static void
_hide_field(cs_field_t *f)
{
  const int keyvis = cs_field_key_id("post_vis");
  const int keylog = cs_field_key_id("log");

  f->set_key_int(keyvis, 0);
  f->set_key_int(keylog, 0);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add a property field at cells.
 */
/*----------------------------------------------------------------------------*/

static cs_field_t *
_add_property_field
(
  const char *f_name,       /*!< field name */
  const char *f_label,      /*!< field label, or nullptr */
  int         dim,          /*!< field dimension */
  bool        has_previous  /*!< do we maintain time step values */
)
{
  const int keyvis = cs_field_key_id("post_vis");
  const int keylog = cs_field_key_id("log");
  const int keylbl = cs_field_key_id("label");

  if (cs_field_by_name_try(f_name) != nullptr)
    cs_parameters_error(CS_ABORT_IMMEDIATE,
                        _("initial data setup"),
                        _("Field %s has already been assigned.\n"),
                        f_name);

  cs_physical_property_define_from_field(f_name,
                                         CS_FIELD_INTENSIVE | CS_FIELD_PROPERTY,
                                         CS_MESH_LOCATION_CELLS,
                                         dim,
                                         has_previous);

  int f_id = cs_physical_property_field_id_by_name(f_name);
  cs_field_t *f = cs_field_by_id(f_id);

  f->set_key_int(keyvis, 0);
  f->set_key_int(keylog, 1);
  if (f_label != nullptr)
    f->set_key_str(keylbl, f_label);

  cs_field_set_default_units(f);

  return f;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add an associted property field at boundary.
 */
/*----------------------------------------------------------------------------*/

static cs_field_t *
_add_property_field_boundary
(
  const char *f_name,       /*!< field name */
  const char *f_label,      /*!< field label, or nullptr */
  int         dim,          /*!< field dimension */
  bool        has_previous  /*!< do we maintain time step values */
)
{
  const int keyvis = cs_field_key_id("post_vis");
  const int keylog = cs_field_key_id("log");
  const int keylbl = cs_field_key_id("label");

  if (cs_field_by_name_try(f_name) != nullptr)
    cs_parameters_error(CS_ABORT_IMMEDIATE,
                        _("initial data setup"),
                        _("Field %s has already been assigned.\n"),
                        f_name);

  cs_field_t *f = cs_field_create(f_name,
                                  CS_FIELD_INTENSIVE | CS_FIELD_PROPERTY,
                                  CS_MESH_LOCATION_BOUNDARY_FACES,
                                  dim,
                                  has_previous);

  f->set_key_int(keyvis, 0);
  f->set_key_int(keylog, 1);
  if (f_label != nullptr)
    f->set_key_str(keylbl, f_label);

  cs_field_set_default_units(f);

  return f;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add field defining previous source term values for a given field.
 */
/*----------------------------------------------------------------------------*/

static void
_add_source_term_prev_field(cs_field_t *f)
{
  const int kstprv = cs_field_key_id("source_term_prev_id");

  cs_field_t *fld
    = cs_field_create_by_composite_name(f->name,
                                        "prev_st",
                                        CS_FIELD_EXTENSIVE | CS_FIELD_PROPERTY,
                                        CS_MESH_LOCATION_CELLS,
                                        f->dim,
                                        false);

  f->set_key_int(kstprv, fld->id);
  _hide_field(fld);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add field defining previous source term values for a given field.
 */
/*----------------------------------------------------------------------------*/

static void
_add_source_term_field(cs_field_t *f)
{
  const int kst = cs_field_key_id("source_term_id");

  cs_field_t *fld
    = cs_field_create_by_composite_name(f->name,
                                        "st",
                                        CS_FIELD_EXTENSIVE | CS_FIELD_PROPERTY,
                                        CS_MESH_LOCATION_CELLS,
                                        f->dim,
                                        false);

  f->set_key_int(kst, fld->id);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add a simple variable field.
 */
/*----------------------------------------------------------------------------*/

static cs_field_t *
_add_variable_field
(
  const char *f_name,
  const char *f_label,
  int         dim
)
{
  cs_field_t *f
    = cs_field_by_id(cs_variable_field_create(f_name,
                                              f_label,
                                              CS_MESH_LOCATION_CELLS,
                                              dim));
  return f;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add a variable field resolved in CDO.
 */
/*----------------------------------------------------------------------------*/

static cs_field_t *
_add_variable_cdo_field(const char *f_name, const char *f_label, int dim)
{
  bool        has_previous = true;
  cs_field_t *f =
    cs_field_by_id(cs_variable_cdo_field_create(f_name,
                                                f_label,
                                                CS_MESH_LOCATION_CELLS,
                                                dim,
                                                has_previous));
  return f;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add a model scalar field.
 */
/*----------------------------------------------------------------------------*/

static cs_field_t *
_add_model_scalar_field
(
  const char *f_name,
  const char *f_label,
  int         dim
)
{
  cs_field_t *f
    = cs_field_by_id(cs_variable_field_create(f_name,
                                              f_label,
                                              CS_MESH_LOCATION_CELLS,
                                              dim));

  cs_add_model_field_indexes(f);

  return f;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Variables definition initialization based on active model.
 */
/*----------------------------------------------------------------------------*/

static void
_init_variable_fields(void)
{
  /* Set turbulence model type to allow for simpler tests */
  cs_turb_model_t *turb_model = cs_get_glob_turb_model();
  turb_model->itytur = turb_model->model / 10;

  /* Check models compatibility (this test should be improved,
     as allowed ranges vary from one model to another). */

  int nmodpp = 0;
  for (int ipp = CS_PHYSICAL_MODEL_FLAG +1;
       ipp < CS_N_PHYSICAL_MODEL_TYPES;
       ipp++) {
    if (cs_glob_physical_model_flag[ipp] != -1) {
      nmodpp += 1;
      if (   cs_glob_physical_model_flag[ipp] < -1
          || cs_glob_physical_model_flag[ipp] > 8) {
        cs_parameters_error
          (CS_ABORT_DELAYED,
           _("initial data verification"),
           _("Incorrect physical model selection.\n\n"
             "Out-of bounds value (%d) for cs_glob_physical model flag[%d].\n"),
           cs_glob_physical_model_flag[ipp], ipp);
      }
    }
  }

  int nmodpp_compatibility = nmodpp;

  /* Compressible module and gas mix are compatible */
  if (   cs_glob_physical_model_flag[CS_GAS_MIX] != -1
      && cs_glob_physical_model_flag[CS_COMPRESSIBLE] != -1) {
    nmodpp_compatibility -= 1;
  }

  /* Compressible module and gas mix are compatible */
  if (   cs_glob_physical_model_flag[CS_GAS_MIX] != -1
      && cs_glob_physical_model_flag[CS_ATMOSPHERIC] != -1) {
    nmodpp_compatibility -= 1;
  }

  /* Atmo in humid atmosphere et Cooling tower (iaeros) coupling */
  if (   cs_glob_physical_model_flag[CS_ATMOSPHERIC] == 2
      && cs_glob_physical_model_flag[CS_COOLING_TOWERS] != -1) {
    nmodpp_compatibility -= 1;
  }

  if (nmodpp_compatibility > 1) {
    cs_parameters_error
      (CS_ABORT_DELAYED,
       _("initial data verification"),
       _("%d incompatible physical models are enabled simultaneously.\n"),
       nmodpp_compatibility);
  }

  cs_parameters_error_barrier();

  /* Set global indicator */

  cs_glob_physical_model_flag[CS_PHYSICAL_MODEL_FLAG] = (nmodpp > 0) ? 1 : 0;

  /* In case ideal gas mix specific physics was enabled by the user
     together with the compressible module, the equation of state
     indicator is reset to the approprate value automatically (eos_model=3)
     and the user is warned. */
  if (   cs_glob_physical_model_flag[CS_GAS_MIX] >= 0
      && cs_glob_physical_model_flag[CS_COMPRESSIBLE] >= 0
      && cs_glob_cf_model->eos_model != CS_EOS_GAS_MIX) {
    cs_cf_model_t *cf_model = cs_get_glob_cf_model();
    cf_model->eos_model = CS_EOS_GAS_MIX;
    cs_parameters_error
      (CS_WARNING,
       _("initial data verification"),
       _("Equation of state incompatible with selected physical model.\n"
         "\n"
         "The compressible and gas mix models are  enabled but the selected\n"
         "equation of state is not ideal gas mix.\n"
         "\n"
         "cs_glob_cf_model->eos_model is forced to CS_EOS_GAS_MIX.\n"));
  }

  /* Enable VoF model if free surface or mass transfer modeling enabled */
  int vof_mask = CS_VOF_FREE_SURFACE | CS_VOF_MERKLE_MASS_TRANSFER;
  if ((cs_glob_vof_parameters->vof_model & vof_mask) != 0) {
    cs_vof_parameters_t *vof_parameters = cs_get_glob_vof_parameters();
    vof_parameters->vof_model |= CS_VOF_ENABLED;
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Helper for equation parameters from cs_field_creation_rule_t
 *         read in FieldsRules.xml.
 */
/*----------------------------------------------------------------------------*/

static void
_apply_field_eqp_from_rule(cs_field_t                      *f,
                           const cs_field_creation_rule_t   &rule)
{
  if (f == nullptr) return;

  if (!rule.units.empty())
    f->set_units(rule.units.c_str());
  else
    cs_field_set_default_units(f);

  cs_equation_param_t *eqp = cs_field_get_equation_param(f);
  if (eqp == nullptr) return;

  if (rule.no_time_term)  eqp->istat  = 0;
  if (rule.no_convection) eqp->iconv  = 0;
  if (rule.no_diag_shift) eqp->idircl = 0;
  if (rule.no_diffusion)  eqp->idiff  = 0;
  if (rule.convection_scheme > 0) eqp->ischcv = rule.convection_scheme;
  if (rule.slope_test > 0) eqp->isstpc = rule.slope_test;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Create variable fields based on active model.
 */
/*----------------------------------------------------------------------------*/

static void
_create_variable_fields(void)
{
  const int *pm_flag = cs_glob_physical_model_flag;
  const int keycpl = cs_field_key_id("coupled");

  int dyn_field_id_start = cs_field_n_fields();

  /*! Velocity */

  {
    cs_field_t *f = cs_param_cdo_has_fv_main()
                      ? _add_variable_field("velocity", "Velocity", 3)
                      : _add_variable_cdo_field("velocity", "Velocity", 3);
    f->set_key_int(keycpl, 1);
    cs_field_pointer_map(CS_ENUMF_(vel), f);

    /* Force AMR interpolation scheme to 1 for velocity */
    f->set_key_int("amr_interpolation_scheme", 1);
  }

  /* Pressure */

  {
    cs_field_t *f = cs_param_cdo_has_fv_main()
                      ? _add_variable_field("pressure", "Pressure", 1)
                      : _add_variable_cdo_field("pressure", "Pressure", 1);
    cs_field_pointer_map(CS_ENUMF_(p), f);

    cs_equation_param_t *eqp = cs_field_get_equation_param(f);

    // elliptic equation
    eqp->iconv = 0;

    // compressible algorithm
    if (pm_flag[CS_COMPRESSIBLE] >= 0
        || (cs_glob_velocity_pressure_model->idilat == 2
            && cs_glob_cf_model->eos_model != CS_EOS_NONE))
      eqp->istat = 1;
    else
      eqp->istat = 0;

    // VoF algorithm: activate the weighting for the pressure
    if (cs_glob_vof_parameters->vof_model > 0)
      eqp->iwgrec = 1;
  }

  /* void_fraction: Condition="vof_active" in FieldsRules.xml Module Base */
  /* NoDiffusion=1, ConvectionScheme=4 (NVD/TVD), Limiter=11 (CICSAM),   */
  /* SlopeTest=2 (Beta Limiter), ScalarMin=0, ScalarMax=1                 */

  if (cs_glob_vof_parameters->vof_model > 0) {

    cs_field_t *f = _add_variable_field("void_fraction", "Void Fraction", 1);
    cs_field_pointer_map(CS_ENUMF_(void_f),  f);

    cs_equation_param_t *eqp = cs_field_get_equation_param(f);
    eqp->idiff   = 0;  /* NoDiffusion=1 in XML: convection pure */
    eqp->ischcv  = 4;  /* ConvectionScheme=4: NVD/TVD */
    eqp->isstpc  = 2;  /* SlopeTest=2: Beta Limiter */
    f->set_key_int("limiter_choice", 11);       /* Limiter=11: CICSAM */
    f->set_key_double("min_scalar", 0.);        /* ScalarMin=0.0 */
    f->set_key_double("max_scalar", 1.);        /* ScalarMax=1.0 */

  }

  /* Turbulence.

     The creation of turbulence fiels is not described by FieldsRules.xml
     and controlled using cs_get_fields_rules_manager(). */

  {
    const int order  = cs_glob_turb_model->order;
    const cs_turb_model_type_t model
      = (cs_turb_model_type_t)cs_glob_turb_model->model;

    cs_fields_rules_manager *frm = cs_get_fields_rules_manager();


    /* Determine based on active model */
    const char *turb_condition = nullptr;
    if (cs_turb_model_is_k_epsilon(model))
      turb_condition = "turb_family_k_epsilon";
    else if (order == CS_TURB_SECOND_ORDER)
      turb_condition = "second_order";
    else if (cs_turb_model_is_v2f(model))
      turb_condition = "turb_family_v2f";
    else if (model == CS_TURB_K_OMEGA)
      turb_condition = "model_eq_CS_TURB_K_OMEGA";
    else if (model == CS_TURB_SPALART_ALLMARAS)
      turb_condition = "model_eq_CS_TURB_SPALART_ALLMARAS";

    if (turb_condition != nullptr) {
      const auto *fields = frm->get_fields("Turbulence", turb_condition);
      if (fields != nullptr) {
        for (const auto &rule : *fields) {
          /* Ignore if models is excluded. */
          if (!rule.exclude_model.empty()) {
            /* Epsilon excluded for CS_TURB_LES_TAUSGS */
            if (model == CS_TURB_LES_TAUSGS
                && rule.exclude_model == "CS_TURB_LES_TAUSGS")
              continue;
          }

          if (model == CS_TURB_RIJ_OMEGA && rule.name == "epsilon")
            continue;

          cs_field_t *f = _add_variable_field(rule.name.c_str(),
                                              rule.label.c_str(),
                                              rule.dimension);
          _apply_field_eqp_from_rule(f, rule);

          if (rule.coupled)
            f->set_key_int(keycpl, 1);
        }
      }
    }

    /* Additional cases based on the exact model. */

    /* Rij-omega: specific dissipation rate omega */
    if (model == CS_TURB_RIJ_OMEGA) {
      const auto *fields
        = frm->get_fields("Turbulence",
                          "model_eq_CS_TURB_RIJ_OMEGA");
      if (fields != nullptr) {
        for (const auto &rule : *fields) {
          cs_field_t *f = _add_variable_field(rule.name.c_str(),
                                              rule.label.c_str(),
                                              rule.dimension);
          _apply_field_eqp_from_rule(f, rule);
        }
      }
    }

    /* EBRSM: elliptical alpha field */
    if (model == CS_TURB_RIJ_EPSILON_EBRSM) {
      const auto *fields
        = frm->get_fields("Turbulence",
                          "model_eq_CS_TURB_RIJ_EPSILON_EBRSM");
      if (fields != nullptr) {
        for (const auto &rule : *fields) {
          cs_field_t *f = _add_variable_field(rule.name.c_str(),
                                              rule.label.c_str(),
                                              rule.dimension);
          _apply_field_eqp_from_rule(f, rule);
        }
      }
    }

    /* v2f-phi: f_bar */
    if (model == CS_TURB_V2F_PHI) {
      const auto *fields = frm->get_fields("Turbulence",
                                           "model_eq_CS_TURB_V2F_PHI");
      if (fields != nullptr) {
        for (const auto &rule : *fields) {
          cs_field_t *f = _add_variable_field(rule.name.c_str(),
                                              rule.label.c_str(),
                                              rule.dimension);
          _apply_field_eqp_from_rule(f, rule);
        }
      }
    }

    /* v2f-BL-v2/k: alpha */
    if (model == CS_TURB_V2F_BL_V2K) {
      const auto *fields = frm->get_fields("Turbulence",
                                           "model_eq_CS_TURB_V2F_BL_V2K");
      if (fields != nullptr) {
        for (const auto &rule : *fields) {
          cs_field_t *f = _add_variable_field(rule.name.c_str(),
                                              rule.label.c_str(),
                                              rule.dimension);
          _apply_field_eqp_from_rule(f, rule);
        }
      }
    }

    /* Update global pointers after creation */
    cs_field_t *f_k   = cs_field_by_name_try("k");
    cs_field_t *f_eps = cs_field_by_name_try("epsilon");
    cs_field_t *f_rij = cs_field_by_name_try("rij");
    cs_field_t *f_omg = cs_field_by_name_try("omega");
    cs_field_t *f_nu  = cs_field_by_name_try("nu_tilda");
    cs_field_t *f_phi = cs_field_by_name_try("phi");
    cs_field_t *f_fbar= cs_field_by_name_try("f_bar");
    cs_field_t *f_alp = cs_field_by_name_try("alpha");

    if (f_k)    cs_field_pointer_map(CS_ENUMF_(k),      f_k);
    if (f_eps)  cs_field_pointer_map(CS_ENUMF_(eps),    f_eps);
    if (f_rij)  cs_field_pointer_map(CS_ENUMF_(rij),    f_rij);
    if (f_omg)  cs_field_pointer_map(CS_ENUMF_(omg),    f_omg);
    if (f_nu)   cs_field_pointer_map(CS_ENUMF_(nusa),   f_nu);
    if (f_phi)  cs_field_pointer_map(CS_ENUMF_(phi),    f_phi);
    if (f_fbar) cs_field_pointer_map(CS_ENUMF_(f_bar),  f_fbar);
    if (f_alp)  cs_field_pointer_map(CS_ENUMF_(alp_bl), f_alp);
  }

  /* Mesh velocity with ALE */

  if (cs_glob_ale != CS_ALE_NONE) {
    cs_field_t *f;

    // field defined on vertices if CDO-Vb scheme is used
    if (cs_glob_ale == CS_ALE_CDO) {
      int f_id = cs_variable_cdo_field_create("mesh_velocity",
                                              "Mesh Velocity",
                                              CS_MESH_LOCATION_VERTICES,
                                              3,
                                              1);
      f = cs_field_by_id(f_id);
    }
    else
      f = _add_variable_field("mesh_velocity", "Mesh Velocity", 3);

    cs_field_pointer_map(CS_ENUMF_(mesh_u), f);

    f->set_key_int(keycpl, 1);

    cs_equation_param_t *eqp = cs_field_get_equation_param(f);
    eqp->istat = 0;
    eqp->iconv = 0;
    eqp->idifft = 0;
    eqp->relaxv = 1;
  }

  int dyn_field_id_end = cs_field_n_fields();

  /* Lock time step multiplier for all "dynamic" model fields.
     (used only for user or model scalars or similar fields). */

  const int keycdt = cs_field_key_id("time_step_factor");

  for (int i = dyn_field_id_start; i < dyn_field_id_end; i++) {
    cs_field_t *f = cs_field_by_id(i);
    cs_field_lock_key(f, keycdt);
  }

  /* Variable fields for specific physical models */

  {
    if (pm_flag[CS_COMPRESSIBLE] >= 0)
      cs_cf_add_variable_fields();

    if (pm_flag[CS_COMBUSTION_COAL] >= 0)
      cs_coal_add_variable_fields();

    // Gas combustion
    if (   pm_flag[CS_COMBUSTION_3PT] != -1
        || pm_flag[CS_COMBUSTION_SLFM] != -1
        || pm_flag[CS_COMBUSTION_EBU] != -1
        || pm_flag[CS_COMBUSTION_EDM] != -1
        || pm_flag[CS_COMBUSTION_LW] != -1)
      cs_combustion_gas_add_variable_fields();

    if (pm_flag[CS_ATMOSPHERIC] >= 0)
      cs_atmo_add_variable_fields();

    if (pm_flag[CS_JOULE_EFFECT] >= 1 || pm_flag[CS_ELECTRIC_ARCS] >= 1)
      cs_elec_add_variable_fields();

    if (pm_flag[CS_COOLING_TOWERS] >= 0)
      cs_ctwr_add_variable_fields();

    if (pm_flag[CS_GAS_MIX] >= 0)
      cs_gas_mix_add_variable_fields();
  }

  /* Add thermal variable if not already present, map pointers */

  {
    const char *tf_name[] = {"temperature", "enthalpy", "internal_energy"};
    const char *tf_label[] = {"Temperature", "Enthalpy", "Eint"};

    int name_idx = -1;
    cs_field_pointer_id_t fp_id = CS_FIELD_N_POINTERS;

    switch(cs_glob_thermal_model->thermal_variable) {
    case CS_THERMAL_MODEL_TEMPERATURE:
      name_idx = 0;
      fp_id = CS_ENUMF_(t);
      break;
    case CS_THERMAL_MODEL_ENTHALPY:
      name_idx = 1;
      fp_id = CS_ENUMF_(h);
      break;
    case
      CS_THERMAL_MODEL_INTERNAL_ENERGY:
      name_idx = 2;
      break;
    default:
      break;
    }

    if (name_idx > -1) {
      cs_field_t *f = cs_field_by_name_try(tf_name[name_idx]);
      if (f == nullptr) {
        int f_id = cs_variable_field_create(tf_name[name_idx],
                                            tf_label[name_idx],
                                            CS_MESH_LOCATION_CELLS,
                                            1);
        f = cs_field_by_id(f_id);
        cs_add_model_field_indexes(f);
      }

      if (fp_id != CS_FIELD_N_POINTERS)
        cs_field_pointer_map(fp_id, f);

      if (name_idx == 0) {
        if (   cs_glob_thermal_model->temperature_scale
            == CS_TEMPERATURE_SCALE_CELSIUS)
          f->set_units("degC");
        else
          f->set_units("K");
      }
      else if (name_idx == 1 || name_idx == 2)
        f->set_units("J/kg");
    }
  }

  /* Radiative transfer fields can now be determined */

  cs_rad_transfer_add_variable_fields();

  /* Add user scalars last, so that if a field name is already used by the
     model, the error report will blame the user field, not the model field. */

  cs_parameters_create_added_variables();
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Create variable fields based on active model.
 */
/*----------------------------------------------------------------------------*/

static void
_create_property_fields(void)
{
  const int keyvis = cs_field_key_id("post_vis");
  const int keylog = cs_field_key_id("log");

  const int *pm_flag = cs_glob_physical_model_flag;
  const cs_turb_model_t *turb_model = cs_glob_turb_model;

  cs_field_t *f;

  /* Main properties
     -------------- */

  // Base properties, always present.

  /* Property fields are described in FieldsRules.xml and managed with
   * cs_get_fields_rules_manager(). */
  {
    cs_fields_rules_manager *frm = cs_get_fields_rules_manager();

    {
      auto always_fields = frm->get_all_fields("Properties", "always");
      for (const auto &rule : always_fields) {

        if (rule.name == "density") {
          f = _add_property_field(rule.name.c_str(),
                                  rule.label.c_str(), 1, false);
          cs_field_pointer_map(CS_ENUMF_(rho), f);
          f->set_key_int(keyvis, CS_POST_ON_LOCATION); /* PostProcess=1 */
          f->set_key_int(keylog, 1);                   /* Log=1 */
        }
        else if (rule.name == "boundary_density") {
          /* Location="boundary_faces" in XML */
          f = _add_property_field_boundary(rule.name.c_str(),
                                           rule.label.c_str(), 1, false);
          cs_field_pointer_map(CS_ENUMF_(rho_b), f);
        }
        else if (rule.name == "molecular_viscosity") {
          f = _add_property_field(rule.name.c_str(),
                                  rule.label.c_str(), 1, false);
          cs_field_pointer_map(CS_ENUMF_(mu), f);
        }
        else if (rule.name == "turbulent_viscosity") {
          f = _add_property_field(rule.name.c_str(),
                                  rule.label.c_str(), 1, false);
          cs_field_pointer_map(CS_ENUMF_(mu_t), f);
          /* HideIfModel="CS_TURB_NONE" in XML */
          if (turb_model->model == CS_TURB_NONE)
            _hide_field(f);
        }
      }
    }

    /* epsilon SGS: Condition="model_eq_CS_TURB_LES_TAUSGS_OR_KSGS" in XML */
    /* HasBoundary=1 (second arg true) */
    if (turb_model->model == CS_TURB_LES_TAUSGS
        || turb_model->model == CS_TURB_LES_KSGS) {
      const auto *sgs_fields
        = frm->get_fields("Properties",
                          "model_eq_CS_TURB_LES_TAUSGS_OR_KSGS");
      if (sgs_fields != nullptr) {
        for (const auto &rule : *sgs_fields) {
          if (rule.name == "epsilon") {
            f = _add_property_field(rule.name.c_str(),
                                    rule.label.c_str(), 1, true);
            cs_field_pointer_map(CS_ENUMF_(eps), f);
          }
        }
      }
    }

    /* Courant_number + Fourier_number: hidden for pseudo-steady. */
    {
      int idtvar = cs_glob_time_step_options->idtvar;
      auto base_fields = frm->get_all_fields("Properties", "always");
      for (const auto &rule : base_fields) {
        if (rule.name == "courant_number" || rule.name == "fourier_number") {
          f = _add_property_field(rule.name.c_str(),
                                  rule.label.c_str(), 1, false);
          if (idtvar < 0) _hide_field(f);
        }
      }

      /* Colume_courant_number: only for VoF */
      if (cs_glob_vof_parameters->vof_model > 0) {
        const auto *vof_fields = frm->get_fields("Properties", "vof_active");
        if (vof_fields != nullptr) {
          for (const auto &rule : *vof_fields) {
            if (rule.name == "volume_courant_number") {
              f = _add_property_field(rule.name.c_str(),
                                      rule.label.c_str(), 1, false);
              if (idtvar < 0) _hide_field(f);
            }
          }
        }
      }
    }

    /* total_pressure: only if incompressible */
    if (pm_flag[CS_COMPRESSIBLE] < 0) {
      const auto *nc_fields = frm->get_fields("Properties", "non_compressible");
      if (nc_fields != nullptr) {
        for (const auto &rule : *nc_fields) {
          if (rule.name == "total_pressure") {
            f = _add_property_field(rule.name.c_str(),
                                    rule.label.c_str(), 1, false);
            if (!rule.restart_file.empty()) {
              int k_restart_id = cs_field_key_id("restart_file");
              f->set_key_int(k_restart_id, CS_RESTART_AUXILIARY);
            }
          }
        }
      }
    }

    /* Dynamic LES: smagorinsky_constant^2 */
    if (turb_model->model == CS_TURB_LES_SMAGO_DYN) {
      const auto *les_fields
        = frm->get_fields("Properties",
                          "model_eq_CS_TURB_LES_SMAGO_DYN");
      if (les_fields != nullptr) {
        for (const auto &rule : *les_fields)
          _add_property_field(rule.name.c_str(), rule.label.c_str(), 1, false);
      }
    }
  }
  /* Hybrid RANS/LES and k-omega conditions in FieldsRules.xml
   * Module "Properties":
   * - hybrid_blend_active  : hybrid_blend
   * - hybrid_turb_eq_3     : hybrid_sas_source_term (CS_HYBRID_SAS)
   * - hybrid_turb_eq_4     : k_tot, k_mod, k_res, eps_mod, htles_*
   * - hybrid_turb_eq_4_and_komega: omg_mod, f1_kwsst
   * - model_eq_CS_TURB_K_OMEGA: s2, vel_gradient_trace (Hidden=1)
   * - model_eq_CS_TURB_RIJ_EPSILON_BFH: algo:rij_beta2
   * ================================================================ */

  {
    cs_fields_rules_manager *frm2 = cs_get_fields_rules_manager();

    /* hybrid_blend: for hybrid convective scheme or hybrid turbulence */
    if (cs_param_cdo_has_fv_main()) {
      cs_equation_param_t *eqp_u = cs_field_get_equation_param(CS_F_(vel));
      if (eqp_u->ischcv == 3 || turb_model->hybrid_turb > 0) {
        const auto *hb_fields = frm2->get_fields("Properties",
                                                 "hybrid_blend_active");
        if (hb_fields != nullptr)
          for (const auto &rule : *hb_fields)
            _add_property_field(rule.name.c_str(), rule.label.c_str(),
                                1, false);
      }
    }

    /* hybrid_sas_source_term: hybrid_turb == CS_HYBRID_SAS */
    if (turb_model->hybrid_turb == CS_HYBRID_SAS) {
      const auto *sas_fields = frm2->get_fields("Properties",
                                                "hybrid_turb_eq_3");
      if (sas_fields != nullptr)
        for (const auto &rule : *sas_fields)
          _add_property_field(rule.name.c_str(), rule.label.c_str(),
                              1, false);
    }

    /* HTLES fields: hybrid_turb == CS_HYBRID_HTLES */
    else if (turb_model->hybrid_turb == CS_HYBRID_HTLES) {
      const auto *htles_fields = frm2->get_fields("Properties",
                                                  "hybrid_turb_eq_4");
      if (htles_fields != nullptr)
        for (const auto &rule : *htles_fields)
          _add_property_field(rule.name.c_str(), rule.label.c_str(),
                              rule.dimension, false);

      /* omg_mod + f1_kwsst: k-omega + HTLES */
      if (turb_model->model == CS_TURB_K_OMEGA) {
        const auto *ko_htles = frm2->get_fields("Properties",
                                                "hybrid_turb_eq_4_and_komega");
        if (ko_htles != nullptr)
          for (const auto &rule : *ko_htles)
            _add_property_field(rule.name.c_str(), rule.label.c_str(),
                                1, false);
      }
    }

    /* s2 + vel_gradient_trace: k-omega SST seulement, Hidden=1 */
    if (turb_model->model == CS_TURB_K_OMEGA) {
      const auto *ko_fields = frm2->get_fields("Properties",
                                               "model_eq_CS_TURB_K_OMEGA");
      if (ko_fields != nullptr) {
        for (const auto &rule : *ko_fields) {
          f = _add_property_field(rule.name.c_str(), rule.label.c_str(),
                                  1, false);
          _hide_field(f); /* Hidden=1 in XML */
        }
      }
    }

    /* algo:rij_beta2: BFH only */
    if (turb_model->model == CS_TURB_RIJ_EPSILON_BFH
        || turb_model->model == CS_TURB_LES_TAUSGS) {
      const auto *bfh_fields
        = frm2->get_fields("Properties",
                           "model_eq_CS_TURB_RIJ_EPSILON_BFH");
      if (bfh_fields != nullptr)
        for (const auto &rule : *bfh_fields)
          _add_property_field(rule.name.c_str(), rule.label.c_str(),
                              1, false);
    }
  }

  /* Additions for specific models
     ----------------------------- */

  // Gas combustion
  if (   pm_flag[CS_COMBUSTION_3PT] != -1
      || pm_flag[CS_COMBUSTION_SLFM] != -1
      || pm_flag[CS_COMBUSTION_EBU] != -1
      || pm_flag[CS_COMBUSTION_EDM] != -1
      || pm_flag[CS_COMBUSTION_LW] != -1)
    cs_combustion_gas_add_property_fields();

  // Compressible model
  if (pm_flag[CS_COMPRESSIBLE] >= 0) {
    cs_cf_set_thermo_options();
    cs_cf_add_property_fields();
  }

  // Electric models
  if (pm_flag[CS_JOULE_EFFECT] >= 1 || pm_flag[CS_ELECTRIC_ARCS] >= 1)
    cs_elec_add_property_fields();

  // Atmospheric modules
  if (pm_flag[CS_ATMOSPHERIC] >= 0)
    cs_atmo_add_property_fields();

  if (pm_flag[CS_COMBUSTION_COAL] >= 0)
    cs_coal_add_property_fields();

  // Cooling towers model
  if (pm_flag[CS_COOLING_TOWERS] >= 0)
    cs_ctwr_add_property_fields();

  // Add the mixture molar mass fraction field
  if (pm_flag[CS_GAS_MIX] >= 0)
    cs_gas_mix_add_property_fields();

  if (cs_glob_vof_parameters->vof_model & CS_VOF_FREE_SURFACE) {
    cs_vof_parameters_t *vof_parameters = cs_get_glob_vof_parameters();
    vof_parameters->idrift = 2;
    _add_property_field("drift_velocity", "Drift Velocity", 3, false);
  }

  // Auxiliary property fields dedicated to ALE model
  if (cs_glob_ale != CS_ALE_NONE)
    cs_ale_add_property_fields();

  /* Other properties and fields
     --------------------------- */

  cs_parameters_define_auxiliary_fields();

  // User-defined properties
  cs_parameters_create_added_properties();

  /* Ensure some field pointers are mapped */

  cs_field_pointer_map_base();
  cs_field_pointer_map_boundary();
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Create additional fields based on user options.
 */
/*----------------------------------------------------------------------------*/

static void
_additional_fields_stage_1(void)
{
  /* Initialization
     -------------- */

  const int keyvis = cs_field_key_id("post_vis");
  const int keylog = cs_field_key_id("log");
  const int keylbl = cs_field_key_id("label");
  const int keysca = cs_field_key_id("scalar_id");
  const int kisso2t = cs_field_key_id("scalar_time_scheme");
  const int kturt = cs_field_key_id("turbulent_flux_model");
  const int key_buoyant_id = cs_field_key_id_try("coupled_with_vel_p");

  const char *stage_desc = N_("initial data setup");

  cs_field_t *f_th = cs_thermal_model_field();
  const int n_fields = cs_field_n_fields();

  const int pflag = CS_POST_ON_LOCATION | CS_POST_MONITOR;

  const int *pm_flag = cs_glob_physical_model_flag;
  const cs_turb_model_t *turb_model = cs_glob_turb_model;
  cs_turb_rans_model_t *turb_rans_model = cs_get_glob_turb_rans_model();
  cs_fluid_properties_t *fluid_props = cs_get_glob_fluid_properties();

  cs_velocity_pressure_param_t *vp_p = cs_get_glob_velocity_pressure_param();
  const cs_velocity_pressure_model_t *vp_m = cs_glob_velocity_pressure_model;
  cs_time_scheme_t *time_scheme = cs_get_glob_time_scheme();

  const cs_real_t *gxyz = cs_get_glob_physical_constants()->gravity;
  const cs_rad_transfer_params_t *rt_params = cs_glob_rad_transfer_params;

  /* Determine itycor now that irccor is known (model known much earlier)
     type of rotation/curvature correction for turbulent viscosity models. */

  if (turb_rans_model->irccor == 1) {
    if (   turb_model->type == CS_TURB_RANS
        && turb_model->order == CS_TURB_FIRST_ORDER
        && cs::none_eq(turb_model->model, CS_TURB_K_OMEGA,
                       CS_TURB_SPALART_ALLMARAS))
      turb_rans_model->itycor = 1;
    else if (   turb_model->model == CS_TURB_K_OMEGA
             || turb_model->model == CS_TURB_SPALART_ALLMARAS)
      turb_rans_model->itycor = 2;
  }

  /* Additional physical properties
     ------------------------------ */

  if (cs_glob_vof_parameters->vof_model != 0) {
    // variable density
    fluid_props->irovar = 1;
    fluid_props->ivivar = 1;
  }

  // CP when variable
  if (fluid_props->icp >= 0) {
    cs_field_t *f_cp = _add_property_field("specific_heat",
                                           "Specific Heat",
                                           1,
                                           false);

    f_cp->set_key_int(keyvis, 1);
    f_cp->set_key_int(keylog, 1);

    fluid_props->icp = f_cp->id;
  }

  // ALE mesh viscosity
  if (cs_glob_ale != CS_ALE_NONE) {
    const cs_equation_param_t *eqp
      = cs_field_get_equation_param_const(CS_F_(mesh_u));
    const int idftnp = eqp->idften;

    if (idftnp & CS_ISOTROPIC_DIFFUSION)
      _add_property_field("mesh_viscosity", "Mesh Visc", 1, false);

    else if (idftnp & CS_ANISOTROPIC_LEFT_DIFFUSION)
      _add_property_field("mesh_viscosity", "Mesh Visc", 6, false);
  }

  if (turb_rans_model->irccor == 1 && cs_glob_time_step_options->idtvar >= 0) {
    // Strain rate tensor at the previous time step
    cs_field_t *f = _add_property_field("strain_rate_tensor",
                                        "Strain Rate Tensor",
                                        6,
                                        false);
    f->set_key_int(keyvis, 1);
  }

  /*---------------------------------------------------------
   * Time-scheme related properties
   *---------------------------------------------------------

   When using 2nd order time schemes, one needs to prepare
   properties at time n-1. This is done during last call.

   When calculating momentums, one needs to prepare the number
   of tables needed for the cumulatated time average storage.
   One assumes that the info located in the header of restart
   files can help preparing (if the restart is made using non-
   reset momentums).

   Additional properties for time schemes
   --------------------------------------

   Default initializations and verification of options
   used thereafter to decide wether one set additional
   tables for the quantities from the previous time step.
   ------------------------------------------------------*/

  /* Hydrostatic pressure */
  if (vp_p->iphydr == 1 && vp_p->icalhy == -1) {
    const cs_real_t gravn2 = cs_math_3_square_norm(gxyz);
    if (gravn2 < cs_math_pow2(cs_math_epzero)) {
      vp_p->icalhy = 0;
    }
    else {
      vp_p->icalhy = 1;
    }
  }
  else {
    vp_p->icalhy = 0;
  }

  /* Global time stepping
     For LES: 2nd order; 1st order otherwise
     (2nd order forbidden for "coupled" k-epsilon) */
  if (time_scheme->time_order == -1) {
    if (   turb_model->type == CS_TURB_LES
        || turb_model->hybrid_turb == CS_HYBRID_HTLES) {
      time_scheme->time_order = 2;
    }
    else {
      time_scheme->time_order = 1;
    }
  }

  /* Time schemes: deducted variables
     Mass flux scheme */
  if (time_scheme->istmpf == -999) {
    if (time_scheme->time_order == 1) {
      time_scheme->istmpf = 1;
    }
    else if (time_scheme->time_order == 2) {
      time_scheme->istmpf = 2;
    }
  }

  /* Collocated time scheme for gas combustion */
  if (vp_p->itpcol == -1) {
    if (   time_scheme->time_order == 2
        && pm_flag[CS_COMBUSTION_SLFM] >= 0) {
      vp_p->itpcol = 1;
    }
    else {
      vp_p->itpcol = 0;
    }
  }

  /* Source terms NS */
  if (time_scheme->isno2t == -999) {
    if (time_scheme->time_order == 1)
      time_scheme->isno2t = 0;
    else if (time_scheme->time_order == 2)
      /* 2nd order at the moment */
      time_scheme->isno2t = 1;
  }

  /* Turbulent source terms (k-eps, Rij, v2f or k-omega)
     ISTO2T can only be changed with Rij model
     (otherwise issue with k-eps/omega coupling) */

  if (time_scheme->isto2t == -999) {
    if (time_scheme->time_order == 1) {
      time_scheme->isto2t = 0;
    }
    else if (time_scheme->time_order == 2) {
      /* 2nd order not taken by default */
      time_scheme->isto2t = 0;
    }
  }
  else if (   cs_turb_model_is_k_epsilon(turb_model->model)
           || turb_model->model == CS_TURB_V2F_PHI
           || turb_model->model != CS_TURB_K_OMEGA) {
    cs_parameters_error
      (CS_ABORT_IMMEDIATE, _(stage_desc),
       _("With the chosen turbulence model (%s),\n"
         "the value of isto2t (extrapolation of the source terms\n"
         "for the turbulent variables) cannot be modified\n"
         "yet isto2t has been forced to %d.\n"),
       cs_turbulence_model_name((cs_turb_model_type_t)turb_model->model),
       time_scheme->isto2t);
  }

  for (int ii = 0; ii < n_fields; ii++) {
    cs_field_t *f_scal = cs_field_by_id(ii);
    if (!(f_scal->type & CS_FIELD_VARIABLE))
      continue;
    if (f_scal->get_key_int(keysca) <= 0)
      continue;

    /* Scalar source terms */
    int isso2t = f_scal->get_key_int(kisso2t);

    if (isso2t == -1) {
      if (time_scheme->time_order == 1) {
        f_scal->set_key_int(kisso2t, 0);
      }
      else if (time_scheme->time_order == 2) {
        /* One uses order 2 for coherence with NS. Either way, order 2 implies
           an LES simulation and thus no scalar source term to interpolate. */
        f_scal->set_key_int(kisso2t, 1);

        if (f_scal == f_th && rt_params->type > 0) {
          f_scal->set_key_int(kisso2t, 0);
        }
      }
    }

    int turb_flux_model = f_scal->get_key_int(kturt);

    if (f_scal == f_th) {
      cs_field_t *f_beta = cs_field_by_name_try("thermal_expansion");
      if (turb_flux_model > 0 && fluid_props->irovar == 1 && f_beta == nullptr) {
         _add_property_field("thermal_expansion",
                             "Beta",
                             1,
                             false);
      }
    }
  } /* End loop on scalars */

  /* Time schemes */

  /* Global time scheme */
  cs_parameters_is_in_range_int(CS_ABORT_IMMEDIATE,
                                _(stage_desc),
                                _("time order (ischtp)"),
                                time_scheme->time_order,
                                1, 3);
  if (time_scheme->time_order == 2 && cs_glob_time_step_options->idtvar != 0) {
    cs_parameters_error
      (CS_ABORT_IMMEDIATE, _(stage_desc),
       _("With a 2nd order scheme in time: time_order = %d\n"
         "It is necessary to use a constant and uniform time step\n"
         "but idtvar = %d.\n"),
       time_scheme->time_order, cs_glob_time_step_options->idtvar);
  }
  if (time_scheme->time_order == 2) {
    bool compatible = true;
    if (   cs_turb_model_is_k_epsilon(turb_model->model)
        || turb_model->model == CS_TURB_V2F_PHI
        || (   turb_model->model == CS_TURB_V2F_BL_V2K
            && turb_model->hybrid_turb != CS_HYBRID_HTLES))
      compatible = false;
    else if (   turb_model->model == CS_TURB_K_OMEGA
             && turb_model->hybrid_turb != CS_HYBRID_HTLES)
      compatible = false;
    else if (turb_model->model == CS_TURB_SPALART_ALLMARAS)
      compatible = false;

    if (compatible == false)
      cs_parameters_error
        (CS_ABORT_IMMEDIATE, _(stage_desc),
         _("A 2nd order scheme has been selected (time_order = %d)\n"
           "with the %s turbulence model.\n\n"
           "The current version does not support the 2nd order with\n"
           "coupling of the source terms of this model.\n"),
         time_scheme->time_order,
         cs_turbulence_model_name((cs_turb_model_type_t)turb_model->model));
  }
  if (time_scheme->time_order == 1 && turb_model->type == CS_TURB_LES) {
    cs_parameters_error
      (CS_ABORT_IMMEDIATE, _(stage_desc),
       _("A 1st order scheme has been selected (time_order = %d)\n"
         "with the %s turbulence model.\n"),
       time_scheme->time_order,
       cs_turbulence_model_name((cs_turb_model_type_t)turb_model->model));
  }

  /* Time scheme for mass flux */
  cs_parameters_is_in_range_int(CS_ABORT_IMMEDIATE,
                                _(stage_desc),
                                "cs_glob_time_scheme->istmpf",
                                time_scheme->istmpf,
                                0, 3);

  /* Time scheme for NS source terms */
  cs_parameters_is_in_range_int(CS_ABORT_IMMEDIATE,
                                _(stage_desc),
                                "cs_glob_time_scheme->isno2t",
                                time_scheme->isno2t,
                                0, 3);

  /* Time scheme for turbulent quantities source terms */
  cs_parameters_is_in_range_int(CS_ABORT_IMMEDIATE,
                                _(stage_desc),
                                "cs_glob_time_scheme->isto2t",
                                time_scheme->isto2t,
                                0, 3);

  /* Time scheme for scalar source terms */
  for (int ii = 0; ii < n_fields; ii++) {
    cs_field_t *f_scal = cs_field_by_id(ii);

    if (!(f_scal->type & CS_FIELD_VARIABLE))
      continue;
    if (f_scal->get_key_int(keysca) <= 0)
      continue;

    int isso2t = f_scal->get_key_int(kisso2t);
    if (isso2t != 0 && isso2t != 1 && isso2t != 2) {
      cs_parameters_error
        (CS_ABORT_IMMEDIATE, _(stage_desc),
         _("For the variable %s,\n"
           "isso2t must be an integer equal to 0, 1 or 2.\n"
           "Here it is %d.\n"),
         f_scal->name, isso2t);
    }
  }

  /* Add thermal expansion field for Boussinesq approximation
     if not already added and thermal model is active */
  if (vp_m->idilat == 0 && cs_thermal_model_field() != nullptr) {
    cs_field_t *f_beta = cs_field_by_name_try("thermal_expansion");
    if (f_beta == nullptr) {
      _add_property_field("thermal_expansion",
                          "Beta",
                          1,
                          false);
    }
  }

  /* One needs a table for the source terms of NS that needs to be extrapolated.
     This table is NDIM in general and NDIM+1 if one extrapolates the source
     terms of the void fraction equation of the VOF algorithm. */
  if (time_scheme->isno2t > 0) {
    if (cs_param_cdo_has_fv_main()) {
      _add_source_term_prev_field(CS_F_(vel));
    }
    if (cs_glob_vof_parameters->vof_model > 0)
      _add_source_term_prev_field(CS_F_(void_f));
  }

  if (time_scheme->isto2t > 0) {
    /* The dimension of this array depends on turbulence model */
    if (cs_turb_model_is_k_epsilon(turb_model->model)) {
      _add_source_term_prev_field(CS_F_(k));
      _add_source_term_prev_field(CS_F_(eps));
    }
    else if (turb_model->order == CS_TURB_SECOND_ORDER) {
      _add_source_term_prev_field(CS_F_(rij));
      if (turb_model->model == CS_TURB_RIJ_OMEGA)
        _add_source_term_prev_field(CS_F_(omg));
      else
        _add_source_term_prev_field(CS_F_(eps));

      if (turb_model->model == CS_TURB_RIJ_EPSILON_EBRSM)
        _add_source_term_prev_field(CS_F_(alp_bl));
    }
    else if (cs_turb_model_is_v2f(turb_model->model)) {
      _add_source_term_prev_field(CS_F_(k));
      _add_source_term_prev_field(CS_F_(eps));
      _add_source_term_prev_field(CS_F_(phi));

      if (turb_model->model == CS_TURB_V2F_PHI)
        _add_source_term_prev_field(CS_F_(f_bar));
      else if (turb_model->model == CS_TURB_V2F_BL_V2K)
        _add_source_term_prev_field(CS_F_(alp_bl));
    }
    else if (turb_model->model == CS_TURB_K_OMEGA) {
      _add_source_term_prev_field(CS_F_(k));
      _add_source_term_prev_field(CS_F_(omg));
    }
    else if (turb_model->model == CS_TURB_SPALART_ALLMARAS) {
      _add_source_term_prev_field(CS_F_(nusa));
    }
  }

  /* Scalar properties: source terms for theta scheme */

  for (int ii = 0; ii < n_fields; ii++) {
    cs_field_t *f_scal = cs_field_by_id(ii);

    if (!(f_scal->type & CS_FIELD_VARIABLE))
      continue;
    if (f_scal->get_key_int(keysca) <= 0)
      continue;

    int isso2t = f_scal->get_key_int(kisso2t);

    if (isso2t > 0) {
      /* For buoyant scalars, save the current user source term */

      const int coupled_with_vel_p_fld
        = f_scal->get_key_int(key_buoyant_id);

      if (coupled_with_vel_p_fld == 1) {
        _add_source_term_field(f_scal);
      }

      _add_source_term_prev_field(f_scal);
    }
    /* Only useful for min/max limiter */
    cs_equation_param_t *eqp = cs_field_get_equation_param(f_scal);

    if (eqp->isstpc == 2)
      _add_source_term_field(f_scal);
  }

  /* Porosity
     -------- */

  if (cs_glob_porous_model >= 1) {

    const char porosity_name[] = "porosity";
    cs_field_t *f = nullptr;

    if (   cs_glob_porosity_from_scan_opt->compute_porosity_from_scan
        || cs_glob_porosity_ibm_opt->porosity_mode > 0) {

      // TODO move it to _create_variable_fields() ?
      f = _add_variable_field(porosity_name, nullptr, 1);

      // Pure convection equation (no time term)
      cs_equation_param_t *eqp = cs_field_get_equation_param(f);
      eqp->iconv = 1;
      eqp->blencv= 0.; // Pure upwind
      eqp->istat = 0;
      eqp->nswrsm = 1;
      eqp->idiff  = 0;
      eqp->idifft = 0;
      eqp->relaxv = 1.; // No relaxation, even for steady algorithm.

      // Activate the drift for all scalars with key "drift" > 0
      int iscdri =   CS_DRIFT_SCALAR_ON
                   | CS_DRIFT_SCALAR_ADD_DRIFT_FLUX
                   | CS_DRIFT_SCALAR_IMPOSED_MASS_FLUX;

      int keydri = cs_field_key_id("drift_scalar_model");
      f->set_key_int(keydri, iscdri);

    }
    else {
      f = cs_field_create(porosity_name,
                          CS_FIELD_INTENSIVE | CS_FIELD_PROPERTY,
                          CS_MESH_LOCATION_CELLS,
                          1,
                          false);
      f->set_key_int(keylog, 1);
      f->set_key_int(keyvis, pflag);
    }

    f = cs_field_create("cell_f_vol",
                        CS_FIELD_EXTENSIVE,
                        CS_MESH_LOCATION_CELLS,
                        1,
                        false);

    if (cs_glob_porous_model == 2) {
      f = cs_field_create("tensorial_porosity",
                          CS_FIELD_INTENSIVE | CS_FIELD_PROPERTY,
                          CS_MESH_LOCATION_CELLS,
                          6,
                          false);
    }
    else if (cs_glob_porous_model == 3) {
      const int key_restart_file = cs_field_key_id("restart_file");

      f = cs_field_create("poro_div_duq",
                          CS_FIELD_INTENSIVE | CS_FIELD_PROPERTY,
                          CS_MESH_LOCATION_CELLS,
                          3,
                          false);

      f = cs_field_create("i_poro_duq_0",
                          CS_FIELD_INTENSIVE | CS_FIELD_PROPERTY,
                          CS_MESH_LOCATION_INTERIOR_FACES,
                          1,
                          false);
      f = cs_field_create("i_poro_duq_1",
                          CS_FIELD_INTENSIVE | CS_FIELD_PROPERTY,
                          CS_MESH_LOCATION_INTERIOR_FACES,
                          1,
                          false);

      f = cs_field_create("b_poro_duq",
                          CS_FIELD_INTENSIVE | CS_FIELD_PROPERTY,
                          CS_MESH_LOCATION_BOUNDARY_FACES,
                          1,
                          false);

      f = cs_field_create("i_f_face_normal",
                          CS_FIELD_EXTENSIVE,
                          CS_MESH_LOCATION_INTERIOR_FACES,
                          3,
                          false);

      f = cs_field_create("i_f_face_surf",
                          CS_FIELD_EXTENSIVE,
                          CS_MESH_LOCATION_INTERIOR_FACES,
                          1,
                          false);

      f = cs_field_create("i_f_face_cog",
                          0,
                          CS_MESH_LOCATION_INTERIOR_FACES,
                          3,
                          false);

      f = cs_field_create("b_f_face_normal",
                          CS_FIELD_EXTENSIVE,
                          CS_MESH_LOCATION_BOUNDARY_FACES,
                          3,
                          false);

      f = cs_field_create("b_f_face_surf",
                          CS_FIELD_EXTENSIVE,
                          CS_MESH_LOCATION_BOUNDARY_FACES,
                          1,
                          false);

      f = cs_field_create("b_f_face_cog",
                          0,
                          CS_MESH_LOCATION_BOUNDARY_FACES,
                          3,
                          false);

      f = cs_field_create("i_f_face_factor",
                          CS_FIELD_INTENSIVE,
                          CS_MESH_LOCATION_INTERIOR_FACES,
                          2,  // 2 values per face
                          false);

      f = cs_field_create("b_f_face_factor",
                          CS_FIELD_INTENSIVE,
                          CS_MESH_LOCATION_BOUNDARY_FACES,
                          1,
                          false);

      // Interior faces weighting factor with new cell cog
      f = cs_field_create("i_f_weight",
                          CS_FIELD_INTENSIVE,
                          CS_MESH_LOCATION_INTERIOR_FACES,
                          2,  // 2 values per face
                          false);

      // Solid surface normal immersed in the cells
      f = cs_field_create("c_w_face_normal",
                          CS_FIELD_EXTENSIVE,
                          CS_MESH_LOCATION_CELLS,
                          3,
                          false);
      f->set_key_int(key_restart_file, CS_RESTART_IBM);

      // Center of gravity of solid face immersed in the cells
      f = cs_field_create("c_w_face_cog",
                          0,
                          CS_MESH_LOCATION_CELLS,
                          3,
                          false);

      // Solid surface of cells
      f = cs_field_create("c_w_face_surf",
                          CS_FIELD_EXTENSIVE,
                          CS_MESH_LOCATION_CELLS,
                          1,
                          false);

      // Distance between the centers of the cell and the solid face
      f = cs_field_create("c_w_dist_inv",
                          0,
                          CS_MESH_LOCATION_CELLS,
                          1,
                          false);

      // Cell fluid center coordinates
      f = cs_field_create("cell_f_cen",
                          0,
                          CS_MESH_LOCATION_CELLS,
                          3,
                          false);

      // Cell solid center coordinates
      f = cs_field_create("cell_s_cen",
                          0,
                          CS_MESH_LOCATION_CELLS,
                          3,
                          false);

      // Porosity at internal faces
      f = cs_field_create("i_face_porosity",
                          CS_FIELD_INTENSIVE,
                          CS_MESH_LOCATION_INTERIOR_FACES,
                          1,
                          false);

      // Porosity at boundary faces
      f = cs_field_create("b_face_porosity",
                          CS_FIELD_INTENSIVE,
                          CS_MESH_LOCATION_BOUNDARY_FACES,
                          1,
                          false);

      // Porosity at holes
      if (cs_glob_porosity_from_scan_opt->compute_porosity_from_scan) {
        f = _add_variable_field("porosity_holes", nullptr, 1);

        // Pure convection equation (no time term)
        cs_equation_param_t *eqp = cs_field_get_equation_param(f);
        eqp->iconv = 1;
        eqp->blencv= 0.; // Pure upwind
        eqp->istat = 0;
        eqp->nswrsm = 1;
        eqp->idiff  = 0;
        eqp->idifft = 0;
        eqp->relaxv = 1.; // No relaxation, even for steady algorithm.

        // Activate the drift for all scalars with key "drift" > 0
        int iscdri =   CS_DRIFT_SCALAR_ON
                     | CS_DRIFT_SCALAR_ADD_DRIFT_FLUX
                     | CS_DRIFT_SCALAR_IMPOSED_MASS_FLUX;

        int keydri = cs_field_key_id("drift_scalar_model");
        f->set_key_int(keydri, iscdri);
      }
    }

  }

  /* Local time step and postprocessing fields
     ----------------------------------------- */

  /* Local time step */

  {
    cs_field_t *f = cs_field_create("dt",
                                    CS_FIELD_INTENSIVE,
                                    CS_MESH_LOCATION_CELLS,
                                    1,
                                    false);

    f->set_key_str(keylbl, "Local Time Step");

    if (cs_glob_time_step_options->idtvar == 2) {
      f->set_key_int(keylog, 1);
      f->set_key_int(keyvis, pflag);
    }
  }

  if (cs_param_cdo_has_fv_main()) {
    /* Transient velocity/pressure coupling, postprocessing field
       (variant used for computation is a tensorial field, not this one) */

    int ncpdct = cs_volume_zone_n_type_zones(CS_VOLUME_ZONE_HEAD_LOSS);

    const cs_velocity_pressure_param_t *vp_param =
      cs_glob_velocity_pressure_param;

    if (vp_param->ipucou != 0 || ncpdct > 0 || cs_glob_porous_model == 2) {
      cs_field_t *f = cs_field_create("dttens",
                                      CS_FIELD_INTENSIVE,
                                      CS_MESH_LOCATION_CELLS,
                                      6,
                                      false);
      if (vp_param->ipucou != 0 || ncpdct > 0)
        f->set_key_int(keyvis, CS_POST_ON_LOCATION);
      f->set_key_int(keylog, 1);
      if (cs_glob_porous_model == 2) {
        int kwgrec = cs_field_key_id("gradient_weighting_id");
        CS_F_(p)->set_key_int(kwgrec, f->id);
      }

      /* Tensorial diffusivity */

      if (cs_glob_porous_model == 2) {
        cs_equation_param_t *eqp = cs_field_get_equation_param(CS_F_(vel));
        eqp->idften              = CS_ANISOTROPIC_LEFT_DIFFUSION;
      }

      /* Diagonal cell tensor for the pressure solving when needed */

      if (vp_param->ipucou == 1 || ncpdct > 0 || cs_glob_porous_model == 2) {
        cs_equation_param_t *eqp = cs_field_get_equation_param(CS_F_(p));
        eqp->idften              = CS_ANISOTROPIC_LEFT_DIFFUSION;
      }
    }

    /* Velocity-pressure reinforced coupling pseudo time step */

    if (vp_param->ipucou == 1) {
      cs_field_t *f_pcoup =
        _add_variable_field("algo:vel_p_coupling_pseu_time",
                            "vel_p_coupling_pseu_time",
                            3);
      int keycpl = cs_field_key_id("coupled");
      f_pcoup->set_key_int(keycpl, 1);
    }
  }

  /* Map to field pointers
     --------------------- */

  cs_field_pointer_map_base();
  cs_field_pointer_map_boundary();
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Create additional fields based on user options.
 */
/*----------------------------------------------------------------------------*/

static void
_additional_fields_stage_2(void)
{
  const int *pm_flag = cs_glob_physical_model_flag;
  const int n_fields = cs_field_n_fields();
  cs_turb_les_model_t *turb_les_param = cs_get_glob_turb_les_model();

  int field_type = CS_FIELD_INTENSIVE | CS_FIELD_VARIABLE;

  /* Keys not stored globally */
  const int kturt = cs_field_key_id("turbulent_flux_model");
  const int kfturt = cs_field_key_id("turbulent_flux_id");
  const int kfturt_alpha = cs_field_key_id("alpha_turbulent_flux_id");
  const int keycpl = cs_field_key_id("coupled");
  const int kscavr = cs_field_key_id("first_moment_id");
  const int ks = cs_field_key_id_try("scalar_id");
  const int keyvis = cs_field_key_id("post_vis");
  const int kwgrec = cs_field_key_id("gradient_weighting_id");
  const int kivisl = cs_field_key_id("diffusivity_id");
  const int kscacp = cs_field_key_id("is_temperature");
  const int key_turb_diff = cs_field_key_id("turbulent_diffusivity_id");
  const int key_sgs_sca_coef = cs_field_key_id("sgs_scalar_flux_coef_id");
  const int key_clipping_id = cs_field_key_id("clipping_id");
  const int key_turb_schmidt = cs_field_key_id("turbulent_schmidt_id");
  const int kromsl = cs_field_key_id_try("density_id");

  /* Key id for drift scalar */
  const int keydri = cs_field_key_id("drift_scalar_model");

  /* Time interpolation ? */
  const int key_t_ext_id = cs_field_key_id("time_extrapolated");

  /* Restart file key */
  const int key_restart_id = cs_field_key_id("restart_file");

  /* Initialization */
  const int keylog = cs_field_key_id("log");
  const int keylbl = cs_field_key_id("label");

  /* Additional variable fields
     -------------------------- */

  /* Create turbulent flux fields defined in TurbulentFluxRules.xml
     using cs_get_turbulent_flux_rules_manager().
     For each scalar, reads the SGDH/GGDH/AFM/DFM... flux model
     and created the matching ({scalar}_turbulent_flux, _alpha). */
  {
    cs_turbulent_flux_rules_manager *tfrm
      = cs_get_turbulent_flux_rules_manager();

    for (int f_id = 0; f_id < n_fields; f_id++) {
      cs_field_t *f = cs_field_by_id(f_id);
      if (!(f->type & CS_FIELD_VARIABLE) || f->type & CS_FIELD_CDO)
        continue;
      int scalar_id = (ks > -1) ? f->get_key_int(ks) - 1 : -1;
      if (scalar_id < 0)
        continue;

      cs_equation_param_t *eqp = cs_field_get_equation_param(f);
      if (eqp == nullptr) continue;

      int post_flag = f->get_key_int(keyvis);
      int log_flag  = f->get_key_int(keylog);
      int turb_flux_model      = f->get_key_int(kturt);
      int turb_flux_model_type = turb_flux_model / 10;

      if (turb_flux_model_type == 0) continue;

      /* Read rule in TurbulentFluxRules.xml */
      const cs_turb_flux_rule_t *rule
        = tfrm->get_rule_by_value(turb_flux_model);

      /* Name of turbulent flux field */
      std::string scalar_name = f->name;
      std::string tf_name
        = cs_turbulent_flux_rules_manager::resolve_name
                                             ("{scalar}_turbulent_flux",
                                              scalar_name);

      cs_field_t *f_turb_flux = nullptr;

      if (turb_flux_model_type == 3) {
        /* DFM/EB-DFM: coupled vector variable */
        f_turb_flux = _add_variable_field(tf_name.c_str(),
                                          tf_name.c_str(), 3);
        if (rule && !rule->fields.empty() && rule->fields[0].coupled)
          f_turb_flux->set_key_int(keycpl, 1);
        if (rule && !rule->fields.empty() && rule->fields[0].clipping)
          f_turb_flux->set_key_int(key_clipping_id, 1);

        /* Tensorial diffusivity for DFM */
        cs_equation_param_t *eqp_tf
          = cs_field_get_equation_param(f_turb_flux);
        eqp_tf->idften = CS_ANISOTROPIC_RIGHT_DIFFUSION;

        /* Variance if gravity + variable density */
        cs_real_t grav
          = cs_math_3_norm(cs_glob_physical_constants->gravity);
        if (   (   cs_glob_fluid_properties->irovar > 0
                || cs_glob_velocity_pressure_model->idilat == 0)
            && grav > cs_math_epzero) {
          std::string var_name
            = cs_turbulent_flux_rules_manager::resolve_name
                                                 ("{scalar}_variance",
                                                  scalar_name);
          cs_field_t *f_var = cs_field_by_name_try(var_name.c_str());
          if (f_var == nullptr) {
            f_var = _add_model_scalar_field(var_name.c_str(),
                                            var_name.c_str(), 1);
            f_var->set_key_int(kscavr, f_id);
          }
        }
      }
      else {
        /* GGDH/AFM/EB-GGDH/EB-AFM: vector property */
        f_turb_flux = cs_field_create(tf_name.c_str(),
                                      CS_FIELD_INTENSIVE | CS_FIELD_PROPERTY,
                                      CS_MESH_LOCATION_CELLS,
                                      3, true);
        f_turb_flux->set_key_int(keyvis, post_flag);
        f_turb_flux->set_key_int(keylog, log_flag);
      }

      f->set_key_int(kfturt, f_turb_flux->id);

      /* Elliptic Blending: alpha field if EB-GGDH, EB-AFM, EB-DFM */
      if (rule && tfrm->creates_alpha_field(rule->model_name)) {
        std::string alp_name
          = cs_turbulent_flux_rules_manager::resolve_name(
              "{scalar}_alpha", scalar_name);
        cs_field_t *f_alpha
          = _add_variable_field(alp_name.c_str(), alp_name.c_str(), 1);

        cs_equation_param_t *eqp_alp
          = cs_field_get_equation_param(f_alpha);
        eqp_alp->iconv = 0;
        eqp_alp->istat = 0;

        f->set_key_int(kfturt_alpha, f_alpha->id);
      }
    }
  }

  /* Hydrostatic pressure used to update pressure BCs */
  if (cs_glob_velocity_pressure_param->icalhy == 1) {
    cs_field_t *f = _add_variable_field("hydrostatic_pressure",
                                        "Hydrostatic Pressure",
                                        1);
    f->set_key_int(keyvis, 0);

    /* Elliptic equation (no convection, no time term) */
    cs_equation_param_t *eqp_pr = cs_field_get_equation_param(CS_F_(p));
    cs_equation_param_t *eqp = cs_field_get_equation_param(f);
    eqp->iconv = 0;
    eqp->istat = 0;
    eqp->nswrsm = 2;
    eqp->idifft = 0;
    eqp->relaxv = 1.; /* No relaxation even for steady algorithm */

    /* Align some options with pressure equation */
    eqp->verbosity = eqp_pr->verbosity;
    eqp->nswrgr = eqp_pr->nswrgr;
    eqp->epsrgr = eqp_pr->epsrgr;
    eqp->climgr = eqp_pr->climgr;
    eqp->b_rc_clip_factor = eqp_pr->b_rc_clip_factor;
    eqp->b_rc_gradient = eqp_pr->b_rc_gradient;
    eqp->rc_clip_factor = eqp_pr->rc_clip_factor;  // unused in call path
  }

  /* Head losses weighting field in case of Lagrangian deposition and
   * reentrainment model (general case in varpos, but the Lagrangian
   * options are not known yet at the call site, so we have a similar
   * code block here for this special case. */
  cs_field_t *f_dttens = cs_field_by_name_try("dttens");
  if (   cs_glob_lagr_reentrained_model->iflow > 0
      && f_dttens == nullptr) {
    cs_field_t *f = cs_field_create("dttens",
                                    field_type,
                                    CS_MESH_LOCATION_CELLS,
                                    6,
                                    false);
    f->set_key_int(keyvis, CS_POST_ON_LOCATION);
    f->set_key_int(keylog, 1);
    CS_F_(p)->set_key_int(kwgrec, f->id);
  }

  /* Additional property fields
     --------------------------

     Add a scalar diffusivity when defined as variable.
     The kivisl key should be equal to -1 for constant diffusivity,
     and f_id for a variable diffusivity defined by field f_id
     Assuming the first field created is not a diffusivity property
     (we define variables first), f_id > 0, so we use 0 to indicate
     the diffusivity is variable but its field has not been created yet. */

  cs_field_t *thm_field = cs_thermal_model_field();

  for (int f_id = 0; f_id < n_fields; f_id++) {
    cs_field_t *f = cs_field_by_id(f_id);
    if (!(f->type & CS_FIELD_VARIABLE) || f->type & CS_FIELD_CDO)
      continue;
    int scalar_id = (ks > -1) ? f->get_key_int(ks) -1 : -1;
    if (scalar_id < 0)
      continue;
    int ifcvsl = f->get_key_int(kivisl);
    int var_f_id = f->get_key_int(kscavr);
    if (ifcvsl == 0 && var_f_id < 0) {
      /* Build name and label, using a general rule, with
       * a fixed name for temperature or enthalpy */
      const char th_name[] = "thermal";
      const char th_label[] = "Th";
      const char *f_name = f->name;
      const char *f_label = cs_field_get_label(f);
      if (f == thm_field) {
        f_name = th_name;
        f_label = th_label;
      }
      char s_name[128];
      char s_label[128];
      int iscacp = f->get_key_int(kscacp);
      if (iscacp > 0) {
        snprintf(s_name, 127, "%s_conductivity", f_name);
        snprintf(s_label, 127, "%s Cond", f_label);
      }
      else {
        snprintf(s_name, 127, "%s_diffusivity", f_name);
        snprintf(s_label, 127, "%s Diff", f_label);
      }
      /* Special case for electric arcs: real and imaginary electric
       * conductivity is the same (and ipotr < ipoti) */
      if (   pm_flag[CS_JOULE_EFFECT] == 2
          || pm_flag[CS_JOULE_EFFECT] == 4) {
        cs_field_t *f_elec_port_r = cs_field_by_name_try("elec_port_r");
        cs_field_t *f_elec_port_i = cs_field_by_name_try("elec_port_i");
        if (f == f_elec_port_r) {
          snprintf(s_name, 127, "elec_sigma");
          snprintf(s_label, 127, "Sigma");
        }
        else if(f == f_elec_port_i) {
          int potr_ifcvsl = f_elec_port_r->get_key_int(kivisl);
          f->set_key_int(kivisl, potr_ifcvsl);
          continue; /* go to next scalar in loop, avoid creating a property */
        }
      }
      s_name[127] = '\0';
      s_label[127] = '\0';

      /* Now create matching property */
      cs_field_t *f_s = _add_property_field(s_name,
                                            s_label,
                                            1,
                                            false);
      f->set_key_int(kivisl, f_s->id);
    }
  }

  /* For variances, the diffusivity is that of the associated scalar,
   * and must not be initialized first. */
  for (int f_id = 0; f_id < n_fields; f_id++) {
    cs_field_t *f = cs_field_by_id(f_id);
    if (!(f->type & CS_FIELD_VARIABLE) || f->type & CS_FIELD_CDO)
      continue;
    const int iscavr = f->get_key_int(kscavr);
    if (iscavr < 0)
      continue;
    int ifcvsl = cs_field_by_id(iscavr)->get_key_int(kivisl);
    if (cs_field_is_key_set(f, kivisl) == true)
      cs_parameters_error
        (CS_ABORT_DELAYED,
         _("initial data verification"),
         _("The field %d, represents the variance\n"
           "of fluctuations of the field %d.\n"
           "The diffusivity must not be set, it will\n"
           "automatically set equal to that of the associated scalar.\n"),
         f_id, iscavr);
    else
      f->set_key_int(kivisl, ifcvsl);
  }

  /* Add a scalar turbulent diffusivity field */
  for (int f_id = 0; f_id < n_fields; f_id++) {
    cs_field_t *f = cs_field_by_id(f_id);
    if (!(f->type & CS_FIELD_VARIABLE) || f->type & CS_FIELD_CDO)
      continue;
    int ifcdep = f->get_key_int(key_turb_diff);
    int var_f_id = f->get_key_int(kscavr);
    if (ifcdep >= 0 && var_f_id < 0) {
      /* Build name and label, using a general rule, with
       * a fixed name for temperature or enthalpy */
      char s_name[128];
      char s_label[128];
      snprintf(s_name, 127, "%s_turb_diffusivity", f->name);
      snprintf(s_label, 127, "%s Turb Diff", cs_field_get_label(f));
      s_name[127] = '\0';
      s_label[127] = '\0';

      /* Now create matching property */
      cs_field_t *f_s = _add_property_field(s_name,
                                            s_label,
                                            1,
                                            false);
      f->set_key_int(key_turb_diff, f_s->id);
    }
  }

  /* For variances, the turbulent diffusivity is that of the associated scalar,
   * and must not be initialized first */
  for (int f_id = 0; f_id < n_fields; f_id++) {
    cs_field_t *f = cs_field_by_id(f_id);
    if (!(f->type & CS_FIELD_VARIABLE) || f->type & CS_FIELD_CDO)
      continue;
    const int iscavr = f->get_key_int(kscavr);
    if (iscavr < 0)
      continue;
    int ifcdep = cs_field_by_id(iscavr)->get_key_int(key_turb_diff);
    if (cs_field_is_key_set(f, key_turb_diff) == true)
      cs_parameters_error
        (CS_ABORT_DELAYED,
         _("initial data verification"),
         _("The field %d, represents the variance\n"
           "of fluctuations of the field %d.\n"
           "The diffusivity must not be set, it will\n"
           "automatically set equal to that of the associated scalar.\n"),
         f_id, iscavr);
    else
      f->set_key_int(key_turb_diff, ifcdep);
  }

  if (cs_glob_turb_model->model == CS_TURB_LES_SMAGO_DYN) {
    /* Add a subgrid-scale scalar flux coefficient field */
    for (int f_id = 0; f_id < n_fields; f_id++) {
      cs_field_t *f = cs_field_by_id(f_id);
      if (!(f->type & CS_FIELD_VARIABLE) || f->type & CS_FIELD_CDO)
        continue;
      int ifcdep = f->get_key_int(key_sgs_sca_coef);
      int var_f_id = f->get_key_int(kscavr);
      if (ifcdep >= 0 && var_f_id < 0) {
        /* Build name and label using a general rule */
        char s_name[128];
        char s_label[128];
        snprintf(s_name, 127, "%s_sgs_flux_coef", f->name);
        snprintf(s_label, 127, "%s SGS Flux Coef", cs_field_get_label(f));
        s_name[127] = '\0';
        s_label[127] = '\0';

        /* Now create matching property */
        cs_field_t *f_s = _add_property_field(s_name,
                                              s_label,
                                              1,
                                              false);
        f->set_key_int(key_sgs_sca_coef, f_s->id);
      }
    }

    /* For variances, the subgrid scale flux is that of the associated scalar,
     * and must not be initialized first */
    for (int f_id = 0; f_id < n_fields; f_id++) {
      cs_field_t *f = cs_field_by_id(f_id);
      if (!(f->type & CS_FIELD_VARIABLE) || f->type & CS_FIELD_CDO)
        continue;
      const int iscavr = f->get_key_int(kscavr);
      if (iscavr > -1) {
        int ifcdep = cs_field_by_id(iscavr)->get_key_int(key_sgs_sca_coef);
        if (cs_field_is_key_set(f, key_sgs_sca_coef) == true)
          cs_parameters_error
            (CS_ABORT_DELAYED,
             _("initial data verification"),
             _("The field %d, represents the variance\n"
               "of fluctuations of the field %d.\n"
               "The diffusivity must not be set, it will\n"
               "automatically set equal to that of the associated scalar.\n"),
             f_id, iscavr);
        else
          f->set_key_int(key_sgs_sca_coef, ifcdep);
      }
    }
  } /* End for CS_TURB_LES_SMAGO_DYN) */

  /* Add a scalar density when defined as variable and different from the bulk.
   * WARNING: it must be consitent with continuity equation, this is used
   * for fluid solid computation with passive scalars with different
   * density in the solid.
   * The kromsl key should be equal to -1 for constant density
   * and f_id for a variable density defined by field f_id
   * Assuming the first field created is not a density property
   * (we define variables first), f_id > 0, so we use 0 to indicate */
  for (int f_id = 0; f_id < n_fields; f_id++) {
    cs_field_t *f = cs_field_by_id(f_id);
    if (!(f->type & CS_FIELD_VARIABLE) || f->type & CS_FIELD_CDO)
      continue;
    int scalar_id = (ks > -1) ? f->get_key_int(ks) -1 : -1;
    if (scalar_id < 0)
      continue;
    int ifcdep = f->get_key_int(kromsl);
    int var_f_id = f->get_key_int(kscavr);
    if (ifcdep == 0 && var_f_id < 0) {
      char f_name[128];
      char f_label[128];
      snprintf(f_name, 127, "%s_density", f->name);
      snprintf(f_label, 127, "%s Rho", cs_field_get_label(f));
      f_name[127] = '\0';
      f_label[127] = '\0';

      /* Now create matching property */
      cs_field_t *f_s = _add_property_field(f_name,
                                            f_label,
                                            1,
                                            false);
      f->set_key_int(kromsl, f_s->id);
    }
  }

  /* For variances, the density is that associated to the scalar,
   * and must not be initialized first */
  for (int f_id = 0; f_id < n_fields; f_id++) {
    cs_field_t *f = cs_field_by_id(f_id);
    if (!(f->type & CS_FIELD_VARIABLE) || f->type & CS_FIELD_CDO)
      continue;
    const int iscavr = f->get_key_int(kscavr);
    if (iscavr < 0)
      continue;
    int ifcdep = cs_field_by_id(iscavr)->get_key_int(kromsl);
    if (cs_field_is_key_set(f, kromsl) == true)
      cs_parameters_error
        (CS_ABORT_DELAYED,
         _("initial data verification"),
         _("The field %d, represents the variance\n"
           "of fluctuations of the field %d.\n"
           "The diffusivity must not be set, it will\n"
           "automatically set equal to that of the associated scalar.\n"),
         f_id, iscavr);
    else
      f->set_key_int(kromsl, ifcdep);
  }

  /* Add a scalar turbulent Schmidt field. */
  for (int f_id = 0; f_id < n_fields; f_id++) {
    cs_field_t *f = cs_field_by_id(f_id);
    if (!(f->type & CS_FIELD_VARIABLE) || f->type & CS_FIELD_CDO)
      continue;
    const int iscavr = f->get_key_int(kscavr);
    if (iscavr < 0)
      continue;
    int ifcdep = f->get_key_int(key_turb_schmidt);
    int var_f_id = f->get_key_int(kscavr);
    if (ifcdep == 0 && var_f_id < 0) {
      char f_name[128];
      char f_label[128];
      snprintf(f_name, 127, "%s_turb_schmidt", f->name);
      snprintf(f_label, 127, "%s ScT", cs_field_get_label(f));
      f_name[127] = '\0';
      f_label[127] = '\0';

      /* Now create matching property */
      cs_field_t *f_s = _add_property_field(f_name,
                                            f_label,
                                            1,
                                            false);
      f->set_key_int(key_turb_schmidt, f_s->id);
    }
  }

  /* For variances, the Schmidt is that associated to the scalar,
   * and must not be initialized first */
  for (int f_id = 0; f_id < n_fields; f_id++) {
    cs_field_t *f = cs_field_by_id(f_id);
    if (!(f->type & CS_FIELD_VARIABLE) || f->type & CS_FIELD_CDO)
      continue;
    const int iscavr = f->get_key_int(kscavr);
    if (iscavr < 0)
      continue;
    int ifcdep = cs_field_by_id(iscavr)->get_key_int(key_turb_schmidt);
    if (cs_field_is_key_set(f, key_turb_schmidt) == true)
      cs_parameters_error
        (CS_ABORT_DELAYED,
         _("initial data verification"),
         _("The field %d, represents the variance\n"
           "of fluctuations of the field %d.\n"
           "The diffusivity must not be set, it will\n"
           "automatically set equal to that of the associated scalar.\n"),
         f_id, iscavr);
    else
      f->set_key_int(key_turb_schmidt, ifcdep);
  }

  /* Boundary roughness (may be already created by the atmospheric module) */
  if (   cs_glob_wall_functions->iwallf == CS_WALL_F_2SCALES_VDRIEST
      || cs_glob_wall_functions->iwallf == CS_WALL_F_2SCALES_SMOOTH_ROUGH) {
    cs_field_find_or_create("boundary_roughness",
                            CS_FIELD_INTENSIVE | CS_FIELD_PROPERTY,
                            CS_MESH_LOCATION_BOUNDARY_FACES,
                            1,
                            false);
  }

  /* Van Driest damping */
  if (cs_glob_turb_les_model->idries == -1) {
    if (cs_glob_turb_model->model == CS_TURB_LES_SMAGO_CONST
        || cs_glob_turb_model->model == CS_TURB_LES_KSGS
        || cs_glob_turb_model->model == CS_TURB_LES_TAUSGS)
      turb_les_param->idries = 1;
    else if (   cs_glob_turb_model->model == CS_TURB_LES_SMAGO_DYN
             || cs_glob_turb_model->model == CS_TURB_LES_WALE)
      turb_les_param->idries = 0;
  }

  /* Wall distance for some turbulence models
   * and for Lagrangian multilayer deposition for DRSM models, needed for inlets */
  cs_wall_distance_options_t *wdo = cs_get_glob_wall_distance_options();
  if (   cs_glob_turb_model->model == CS_TURB_K_EPSILON_QUAD
      || cs_glob_turb_model->model == CS_TURB_K_EPSILON_CUBIC
      || cs_glob_turb_model->order == CS_TURB_SECOND_ORDER
      || (   cs_glob_turb_model->model == CS_TURB_RIJ_EPSILON_LRR
          && cs_glob_turb_rans_model->irijec == 1)
      || (   cs_glob_turb_model->type == CS_TURB_LES
          && cs_glob_turb_les_model->idries == 1)
      || cs_glob_turb_model->model == CS_TURB_K_OMEGA
      || cs_glob_turb_model->model == CS_TURB_SPALART_ALLMARAS
      || cs_glob_turb_model->model == CS_TURB_RIJ_EPSILON_BFH
      || cs_glob_lagr_reentrained_model->iflow == 1
      || cs_glob_turb_model->hybrid_turb == CS_HYBRID_HTLES)
    wdo->need_compute = 1;

  if (wdo->need_compute == 1) {
    cs_field_t *f_wd = _add_variable_field("wall_distance",
                                           "Wall distance",
                                           1);
    f_wd->set_key_int(key_restart_id, CS_RESTART_AUXILIARY);

    /* Elliptic equation (no convection, no time term) */
    cs_equation_param_t *eqp_wd = cs_field_get_equation_param(f_wd);
    eqp_wd->iconv = 0;
    eqp_wd->istat = 0;
    eqp_wd->nswrsm = 2;
    eqp_wd->idifft = 0;
    eqp_wd->relaxv = 1.; // No relaxation, even for steady algorithm.

    /* Working field to store value of the solved variable at the previous
       time step if needed (ALE) */
    int model = cs_turbomachinery_get_model();
    if (cs_glob_ale != CS_ALE_NONE || model > 0) {
      cs_field_t *f_wd_aux_pre = _add_property_field("wall_distance_aux_pre",
                                                     nullptr,
                                                     1,
                                                     false);
      f_wd_aux_pre->set_key_int(keyvis, 0);
      f_wd_aux_pre->set_key_int(keylog, 0);
    }

    /* Dimensionless wall distance "y+"
     * non-dimensional distance \f$y^+\f$ between a given volume and the
     * closest wall, when it is necessary (LES with van Driest wall damping */
    if (   cs_glob_turb_model->type == CS_TURB_LES
        && cs_glob_turb_les_model->idries == 1) {
      cs_field_t *f_yp = _add_variable_field("wall_yplus",
                                             "Wall Y+",
                                             1);
      f_yp->set_key_int(keyvis, CS_POST_ON_LOCATION);
      f_yp->set_key_int(keylog, 1);

      /* Pure convection (no time term) */
      cs_equation_param_t *eqp_yp = cs_field_get_equation_param(f_yp);
      eqp_yp->iconv = 1;
      eqp_yp->istat = 0;
      eqp_yp->idiff = 0;
      eqp_yp->idifft = 0;
      eqp_yp->relaxv = 1.; // No relaxation, even for steady algorithm.
      eqp_yp->blencv = 0.; // Pure upwind
      eqp_yp->epsilo = 1.e-5; // By default, not a high precision

      int drift = CS_DRIFT_SCALAR_ON + CS_DRIFT_SCALAR_ADD_DRIFT_FLUX
        + CS_DRIFT_SCALAR_IMPOSED_MASS_FLUX;
      f_yp->set_key_int(keydri, drift);
    }
  }

  if (   pm_flag[CS_ATMOSPHERIC] >= 0
      && cs_glob_atmo_option->compute_z_ground > 0) {
    cs_field_t *f_ground = _add_variable_field("z_ground",
                                               "Z ground",
                                               1);
    cs_equation_param_t *eqp_ground = cs_field_get_equation_param(f_ground);
    eqp_ground->iconv = 1;
    eqp_ground->blencv = 0.; // Pure upwind
    eqp_ground->istat = 0;
    eqp_ground->nswrsm = 100;
    eqp_ground->epsrsm = 1.e-3;
    eqp_ground->idiff = 0;
    eqp_ground->idifft = 0;
    eqp_ground->relaxv = 1.; // No relaxation, even for steady algorithm.

    int drift = CS_DRIFT_SCALAR_ON + CS_DRIFT_SCALAR_ADD_DRIFT_FLUX
      + CS_DRIFT_SCALAR_IMPOSED_MASS_FLUX;
    f_ground->set_key_int(keydri, drift);
  }

  if (cs_glob_atmo_option->meteo_profile >= 2) {

    cs_field_t *f = _add_variable_field("algo:meteo_pressure_corrected",
                                        "algo:meteo_pressure_corrected",
                                        1);

    f->set_key_int(keyvis, 0);
    f->set_key_int(keylog, 0);
    f->set_key_str(keylbl, "algo:meteo_pressure_corrected");

    cs_equation_param_t *eqp = cs_field_get_equation_param(f);
    eqp->iconv = 0;
    eqp->blencv = 0.; // Pure upwind
    eqp->istat = 0;
    eqp->idircl = 1;
    eqp->nswrsm = 100;
    eqp->nswrgr = 100;
    eqp->imrgra = 0;
    eqp->imligr = -1;
    eqp->epsilo = 0.000001;
    eqp->epsrsm = 1.e-3;
    eqp->epsrgr = 0.0001;
    eqp->climgr = 1.5;
    eqp->idiff = 1;
    eqp->idifft = 0;
    eqp->idften = 1;
    eqp->relaxv = 1.; // No relaxation, even for steady algorithm
    eqp->theta = 1;

    _add_property_field("meteo_pressure",
                        "Meteo pressure",
                        1,
                        false);

    _add_property_field("meteo_density",
                        "Meteo density",
                        1,
                        false);

    _add_property_field("meteo_temperature",
                        "Meteo temperature",
                        1,
                        false);

    _add_property_field("meteo_pot_temperature",
                        "Meteo pot temperature",
                        1,
                        false);

    if (pm_flag[CS_ATMOSPHERIC] == 2) {
      _add_property_field("meteo_humidity",
                          "Meteo humidity",
                          1,
                          false);

      _add_property_field("meteo_drop_nb",
                          "Meteo drop nb",
                          1,
                          false);
    }

    _add_property_field("meteo_velocity",
                        "Meteo velocity",
                        3,
                        false);

    _add_property_field("meteo_tke",
                        "Meteo TKE",
                        1,
                        false);

    _add_property_field("meteo_eps",
                        "Meteo epsilon",
                        1,
                        false);

    /* DRSM models, store Rxz/k */
    if (cs_glob_turb_model->order == CS_TURB_SECOND_ORDER) {
      _add_property_field("meteo_rij",
                          "Meteo Rij",
                          6,
                          false);


      /* For DFM for temperature */
      cs_field_t *f_tf
        = cs_field_by_composite_name_try("temperature", "turbulent_flux");

      if (f_tf != nullptr)
        _add_property_field("meteo_temperature_turbulent_flux",
                            "Meteo u'Theta'",
                            3,
                            false);

    }
  }

  if (cs_glob_porosity_from_scan_opt->compute_porosity_from_scan) {
    cs_field_t *f;

    /* general case without vegetation */
    f = _add_property_field("nb_scan_points",
                            "nb scan points",
                            1,
                            false);
    f->set_key_int(keyvis, CS_POST_ON_LOCATION);
    f->set_key_int(cs_field_key_id("restart_file"), CS_RESTART_IBM);

    f = _add_property_field("solid_roughness",
                            "solid roughness",
                            1,
                            false);
    f->set_key_int(keyvis, CS_POST_ON_LOCATION);

    f = _add_property_field("cell_scan_points_cog",
                            "Point centers",
                            3,
                            false);
    f->set_key_int(keyvis, CS_POST_ON_LOCATION);
    f->set_key_int(key_restart_id, CS_RESTART_IBM);

    f = _add_property_field("cell_scan_points_color",
                            "Cell color",
                            3,
                            false);
    f->set_key_int(keyvis, CS_POST_ON_LOCATION);

    /* for vegetation */
    f = _add_property_field("nb_scan_points_no_ibm",
                            "nb scan points_no_ibm",
                            1,
                            false);
    f->set_key_int(keyvis, CS_POST_ON_LOCATION);

    /* for classification */
    if (cs_glob_porosity_from_scan_opt->has_classification) {
      for (int i = 0;
           i < cs_glob_porosity_from_scan_opt->n_classifications;
           i++) {
        char field_name[64];
        snprintf(field_name, sizeof(field_name), "nb_scan_points_class_%d",
            (int)cs_glob_porosity_from_scan_opt->classification_values[i]);

        cs_field_t *f_class = _add_property_field(field_name,
                                                  field_name,
                                                  1,
                                                  false);

        f_class->set_key_int(keyvis, CS_POST_ON_LOCATION);
      }
    }
  }

  /* Additional postprocessing fields
     -------------------------------- */

  /* Fields used to save postprocessing data */

  /* Boundary efforts postprocessing for immersed boundaries, create field */
  if (cs_glob_porous_model == 3) {
    cs_field_t *f = cs_field_create("immersed_pressure_force",
                                    CS_FIELD_EXTENSIVE | CS_FIELD_POSTPROCESS,
                                    CS_MESH_LOCATION_CELLS,
                                    3,
                                    false);

    if (cs_glob_turb_model->model != 0) {
      f = cs_field_create("immersed_boundary_uk",
                          CS_FIELD_EXTENSIVE | CS_FIELD_POSTPROCESS,
                          CS_MESH_LOCATION_CELLS,
                          1,
                          false);
      f->set_key_int(keyvis, CS_POST_ON_LOCATION);
      f = cs_field_create("immersed_boundary_yplus",
                          CS_FIELD_EXTENSIVE | CS_FIELD_POSTPROCESS,
                          CS_MESH_LOCATION_CELLS,
                          1,
                          false);
      f->set_key_int(keyvis, CS_POST_ON_LOCATION);
      f->set_key_int(keylog, 1);
      f = cs_field_create("immersed_boundary_dplus",
                          CS_FIELD_EXTENSIVE | CS_FIELD_POSTPROCESS,
                          CS_MESH_LOCATION_CELLS,
                          1,
                          false);
      f->set_key_int(keyvis, CS_POST_ON_LOCATION);
    }
  }

  /* In case of ALE or postprocessing, ensure boundary forces are tracked */
  if (cs_glob_ale != CS_ALE_NONE) {
    cs_field_find_or_create("boundary_stress",
                            CS_FIELD_INTENSIVE | CS_FIELD_POSTPROCESS,
                            CS_MESH_LOCATION_BOUNDARY_FACES,
                            3,
                            false);
  }

  if (   cs_glob_wall_condensation->icondb >= 0
      || cs_glob_wall_condensation->icondv >= 0) {
    int f_id = cs_field_by_name_try("yplus")->id;
    cs_field_t *f = cs_field_find_or_create
                      ("yplus",
                       CS_FIELD_INTENSIVE | CS_FIELD_PROPERTY,
                       CS_MESH_LOCATION_BOUNDARY_FACES,
                       1,
                       false);
    if (f_id < 0) { // Set some properties if the field is new
      f->set_key_str(keylbl, "Yplus");
      f->set_key_int(keylog, 1);
    }
  }

  /* Some mappings */
  cs_field_pointer_map_boundary();

  /* Cooling towers mapping */
  if (pm_flag[CS_COOLING_TOWERS] >= 0) {
    cs_ctwr_field_pointer_map();
  }

  cs_field_t *f_temp_b = cs_field_by_name_try("boundary_temperature");
  if (f_temp_b != nullptr) {
    cs_field_t *f_temp = cs_field_by_name_try("temperature");
    if (f_temp != nullptr)
      f_temp_b->set_key_str(keylbl, cs_field_get_label(f_temp));
  }

  /* Set some field keys and number of previous values if needed
     ----------------------------------------------------------- */

  /* Density at the second previous time step for VOF algorithm
   * or dilatable algorithm */
  if (   cs_glob_vof_parameters->vof_model > 0
      || (   cs_glob_velocity_pressure_model->idilat > 1
          && cs_glob_velocity_pressure_param->ipredfl == 0)
      || cs_glob_fluid_properties->irovar == 1) {
    cs_field_set_n_time_vals(CS_F_(rho), 3);
    cs_field_set_n_time_vals(CS_F_(rho_b), 3);
  }
  else if (   cs_glob_velocity_pressure_param->icalhy > 0
           || cs_glob_fluid_properties->ipthrm == 1
           || pm_flag[CS_COMPRESSIBLE] >= 0
           || cs_glob_velocity_pressure_model->idilat > 1) {
    cs_field_set_n_time_vals(CS_F_(rho), 2);
    cs_field_set_n_time_vals(CS_F_(rho_b), 2);
  }

  /* Time extrapolation */

  /* Density */
  int t_ext = CS_F_(rho)->get_key_int(key_t_ext_id);
  if (t_ext == -1) {
    if (cs_glob_time_scheme->time_order == 1)
      t_ext = 0;
    else if (cs_glob_time_scheme->time_order == 2)
      t_ext = 0;
    CS_F_(rho)->set_key_int(key_t_ext_id, t_ext);
  }

  /* Molecular viscosity */
  t_ext = CS_F_(mu)->get_key_int(key_t_ext_id);
  if (t_ext == -1) {
    if (cs_glob_time_scheme->time_order == 1)
      t_ext = 0;
    else if (cs_glob_time_scheme->time_order == 2)
      t_ext = 0;
    CS_F_(mu)->set_key_int(key_t_ext_id, t_ext);
  }

  /* Turbulent viscosity */
  t_ext = CS_F_(mu_t)->get_key_int(key_t_ext_id);
  if (t_ext == -1) {
    if (cs_glob_time_scheme->time_order == 1)
      t_ext = 0;
    else if (cs_glob_time_scheme->time_order == 2)
      t_ext = 0;
    CS_F_(mu_t)->set_key_int(key_t_ext_id, t_ext);
  }

  /* Specific heat */
  if (CS_F_(cp) != nullptr) {
    t_ext = CS_F_(cp)->get_key_int(key_t_ext_id);
    if (t_ext == -1) {
      if (cs_glob_time_scheme->time_order == 1)
        t_ext = 0;
      else if (cs_glob_time_scheme->time_order == 2)
        t_ext = 0;
    }
    CS_F_(cp)->set_key_int(key_t_ext_id, t_ext);
  }

  /* Scalar diffusivity time extrapolation */
  for (int f_id = 0; f_id < n_fields; f_id++) {
    cs_field_t *f = cs_field_by_id(f_id);
    if (!(f->type & CS_FIELD_VARIABLE) || f->type & CS_FIELD_CDO)
      continue;
    int scalar_id = (ks > -1) ? f->get_key_int(ks) -1 : -1;
    if (scalar_id < 0)
      continue;
    int f_s_id = f->get_key_int(kivisl);
    if (f_s_id >= 0) {
      cs_field_t *f_s = cs_field_by_id(f_s_id);
      t_ext = f_s->get_key_int(key_t_ext_id);
      if (t_ext == -1) {
        if (cs_glob_time_scheme->time_order == 1)
          t_ext = 0;
        else if (cs_glob_time_scheme->time_order == 2)
          t_ext = 0;
      }
      f_s->set_key_int(key_t_ext_id, t_ext);
    }
  }

  /* If time extrapolation, set previous values */
  for (int f_id = 0; f_id < n_fields; f_id++) {
    cs_field_t *f = cs_field_by_id(f_id);
    t_ext = f->get_key_int(key_t_ext_id);
    if (t_ext > 0) {
      int nprev = f->n_time_vals - 1;
      if (nprev < 1)
        cs_field_set_n_time_vals(f, nprev + 1);
    }
  }

  /* Stop the calculation if needed once all checks have been done */
  cs_parameters_error_barrier();

  /* Map some field pointers (could be deone "on the fly") */
  cs_field_pointer_map_base();
  cs_field_pointer_map_boundary();
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Read specific physical model data file
 */
/*----------------------------------------------------------------------------*/

static void
_read_specific_physics_data(void)
{
  const int *pm_flag = cs_glob_physical_model_flag;

  /* Diffusion flame - 3-point chemistry
   * premix flame    - EBU model
   * diffusion flame - EDM model
   * premix flame    - LWC model */
  if (   pm_flag[CS_COMBUSTION_3PT] != -1
      || pm_flag[CS_COMBUSTION_EBU] != -1
      || pm_flag[CS_COMBUSTION_EDM] != -1
      || pm_flag[CS_COMBUSTION_LW] != -1)
    cs_combustion_read_data();

  /* Diffusion flame - steady laminar flamelet approach */
  if (pm_flag[CS_COMBUSTION_SLFM] != -1) {
    cs_combustion_slfm_read_library();
  }

  /* Pulverized coal combustion */
  if (pm_flag[CS_COMBUSTION_COAL] != -1) {
    cs_gui_coal_model();
    cs_coal_read_data();
  }

  /* Joule effect, electric arc or ionic conduction */
  if (   pm_flag[CS_JOULE_EFFECT] >= 1
      || pm_flag[CS_ELECTRIC_ARCS] >= 1) {
    cs_electrical_model_initialize();
    cs_electrical_properties_read();
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Function calling the user-defined functions for the definition
 *        of computation parameters: we run through here in any case.
 */
/*----------------------------------------------------------------------------*/

static void
_init_user(void)
{
  const int *pm_flag = cs_glob_physical_model_flag;
  cs_fluid_properties_t *fluid_props = cs_get_glob_fluid_properties();

  int icondb = cs_glob_wall_condensation->icondb;
  int condv = cs_glob_wall_condensation->icondv;

  /* Check for restart and read matching time steps and notebook values */
  cs_parameters_read_restart_info();

  /* read time step parameter */
  cs_gui_dt();

  /* Flow model selection through GUI */
  cs_gui_physical_model_select();

  /* User-defined function only for wall condensation */
  cs_wall_condensation_set_onoff_state(icondb, condv);

  /* ALE parameters */
  cs_gui_ale_params();

  /* Thermal model */
  cs_gui_thermal_model();

  /* Turbulence model */
  cs_gui_turb_model();

  cs_gui_cp_params();
  cs_gui_hydrostatic_pressure();

  /* Gravity and Coriolis
   * Presence or not of gravity may be needed to determine whether some fields
   * are created, so this is called before cs_user_model (to provide a
   * user call site allowing to modify GUI-defined value programatically
   * before property fields are created). */
  cs_gui_physical_constants();

  /* Activate radiative transfer model */
  cs_gui_radiative_transfer_parameters();

  /* Flow and other model selection through user C routines */
  cs_user_model();

  /* Set additional members of turbulence model and RANS
     turbulence model strucutre */
  cs_turbulence_init_models();

  /* If CDO is active, initialize the context structures for models which
   * have been activated */
  if (!cs_param_cdo_has_fv_only()) {
    /* Groundwater flow module */
    if (cs_gwf_is_activated())
      cs_gwf_init_model_context();
  }

  /* Activate CDO for ALE */
  if (cs_glob_ale == CS_ALE_CDO)
    cs_ale_activate();

  if (cs_glob_ale != CS_ALE_NONE)
    cs_gui_mobile_mesh_structures_add();

  /* Read thermomechanical data for specific physics */
  _read_specific_physics_data();

  /* Other model parameters, including user-defined scalars */
  cs_gui_user_variables();
  cs_gui_user_arrays();
  cs_gui_calculator_functions();

  if (!cs_param_cdo_has_cdo_only()) {

    /* Solid zones */
    cs_velocity_pressure_set_solid();

    /* Initialize parameters for specific physics */
    cs_rad_transfer_options();

    _init_variable_fields();
    _create_variable_fields();

    /* Map pointers */
    cs_field_pointer_map_base();
    cs_field_pointer_map_boundary();

    /* Activate pressure correction model if CDO mode is not stand-alone */
    cs_pressure_correction_model_activate();

  }

  if (cs_glob_ale != CS_ALE_NONE)
    cs_gui_ale_diffusion_type();

  if (pm_flag[CS_HEAT_TRANSFER] == -1) {
    /* Dont run these functions if HTS mode is activated */
    cs_gui_laminar_viscosity();

    /* Compressible flows */
    cs_gui_hydrostatic_equ_param();
    const cs_field_t *f_id = cs_field_by_name_try("velocity");

    if (f_id != nullptr) {
      if (pm_flag[CS_COMPRESSIBLE] != -1)
        cs_runaway_check_define_field_max(f_id->id, 1.e5);
      else
        cs_runaway_check_define_field_max(f_id->id, 1.e4);
    }
  }
  else {
    /* Ensure mapping of base fields is done in cs_gui functions for HTSolver */
    cs_field_pointer_map_base();
  }

  /* Initialization of global parameters */
  cs_gui_output_boundary();

  if (cs_glob_param_cdo_mode != CS_PARAM_CDO_MODE_ONLY)
    _create_property_fields();

  /* If rad solver is active, set default id's of external fields */
  if (cs::rad::is_active())
    cs_rad_transfer_set_default_ids();

  /* Initialization of additional user parameters */
  cs_gui_checkpoint_parameters();

  cs_gui_dt_param();

  /* Local numerical options */
  cs_gui_equation_parameters();

  if (cs_glob_param_cdo_mode != CS_PARAM_CDO_MODE_ONLY)
    cs_gui_numerical_options();

  /* Physical properties */
  cs_gui_physical_properties();

  /* Turbulence reference values (uref, almax) */
  cs_gui_turb_ref_values();

  /* Set turbulence constants according to model choices.
   * This can be overwritten by the user in cs_user_parameters() */
  cs_turb_compute_constants(-1);

  /* Scamin, scamax, turbulent flux model, diffusivities
   * (may change physical properties for some scalars, so called
   * after cs_gui_physical_properties). */
  cs_gui_scalar_model_settings();

  /* Porosity model */
  cs_gui_porous_model();

  /* Init fan */
  cs_gui_define_fans();

  /* Init error estimator */
  cs_gui_error_estimator();

  /* Initialize base evaluation functions */
  cs_function_default_define();

  /* Specific physics modules
   * Note: part of what is inside ppini1 could be moved here
   * so that cs_user_parameters can be used by the user
   * to modify default settings */

  /* Atmospheric flows */
  if (pm_flag[CS_ATMOSPHERIC] != -1) {
    cs_atmo_init_variables_1();

    if (cs_glob_atmo_option->meteo_profile == 2)
      cs_atmo_init_meteo_profiles();

    /* Advanced init/allocation for the ground model */
    if (cs_glob_atmo_option->ground_cat >= 0)
      cs_atmo_ground_cat(1);
  }

  /* If thermal solver, set appropriate flags for coupling if needed,
   * We do this before cs_user_parameters to allow the user to potentially
   * modify this behavior if needed.
   */
  if (pm_flag[CS_HEAT_TRANSFER] > -1) {
    if (cs_syr_coupling_n_couplings() > 0) {
      /* We use minimal time step size while following the one
       * "imposed" by the fluid solvers.
       */
      cs_log_printf(CS_LOG_DEFAULT,
                    _("\n"
                      " Setting Heat Transfer Solver to follow the time step\n"
                      " value imposed by the fluid solver. This can be undone\n"
                      " in cs_user_parameters if needed.\n"));
      int _flag = PLE_COUPLING_TS_MIN | PLE_COUPLING_TS_FOLLOWER;
      cs_coupling_set_sync_flag(_flag);
    }
  }

  /* User functions */
  cs_user_parameters(cs_glob_domain);

  /* Synchronize initial reference pressure */
  cs_get_glob_fluid_properties()->p0_prev = cs_glob_fluid_properties->p0;

  /* If time step is local or variable, pass information to C layer, as it
   * may be needed for some field (or moment) definitions */
  if (cs_glob_time_step_options->idtvar != 0)
    cs_time_step_define_variable(1);

  if (cs_glob_time_step_options->idtvar == 2
    || cs_glob_time_step_options->idtvar == -1)
    cs_time_step_define_local(1);

  /* Default value of physical properties for the compressible model */
  if (pm_flag[CS_COMPRESSIBLE] != -1) {
    /* EOS has been set above with the GUI or in cs_user_model.
     * The variability of the thermal conductivity
     * (diffusivity_id for itempk) and the volume viscosity (iviscv) has
     * been set in fldprp.
     *
     * Compute cv0 according to chosen EOS */

    cs_real_t l_cp[1] = {fluid_props->cp0};
    cs_real_t l_xmasmr[1] = {fluid_props->xmasmr};
    cs_real_t l_cv[1] = {-1};
    cs_cf_thermo_cv(l_cp, l_xmasmr, l_cv, 1);
    fluid_props->cv0 = l_cv[0];
  }

  if (cs_glob_porosity_ibm_opt->porosity_mode > 0)
    cs_porous_model_set_model(3);

  /* Varpos
   * If CDO mode only, skip this stage */
  if (cs_glob_param_cdo_mode != CS_PARAM_CDO_MODE_ONLY)
    _additional_fields_stage_1();

  /* Internal coupling */
  cs_gui_internal_coupling();
  cs_user_internal_coupling();

  cs_internal_coupling_setup();

  /* Mobile structures
   * After call to cs_gui_mobile_mesh_structures_add possible
   * call by user to cs_mobile_structures_add_n_int_structures */
  if (cs_glob_ale != CS_ALE_NONE)
    cs_mobile_structures_setup();

  /* Gas Mixture: Finalize setup after all are created by GUI,
     options or user */
  if (cs_glob_physical_model_flag[CS_GAS_MIX] != -1)
    cs_gas_mix_setup_finalize();
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Initialize variable options based on the physical model type.
 */
/*----------------------------------------------------------------------------*/

static void
_init_physical_models_1(void)
{
  const int *pm_flag = cs_glob_physical_model_flag;

  /* Set "is_temperature" flag based on thermal model if not already done */

  int t_f_id = -1;
  if (cs_glob_thermal_model->thermal_variable == CS_THERMAL_MODEL_TEMPERATURE) {
    const cs_field_t *f_th = cs_thermal_model_field();
    if (f_th != nullptr)
      t_f_id = f_th->id;
  }

  const int n_fld = cs_field_n_fields();
  const int k_sca = cs_field_key_id("scalar_id");
  const int kscacp  = cs_field_key_id("is_temperature");

  for (int f_id = 0; f_id < n_fld; f_id++) {
    cs_field_t *f = cs_field_by_id(f_id);

    if (!(f->type & CS_FIELD_VARIABLE) || f->type & CS_FIELD_CDO)
      continue;
    if (f->get_key_int(k_sca) < 1)
      continue;

    int iscacp = f->get_key_int(kscacp);
    if (iscacp < 0) {
      iscacp = (f->id == t_f_id) ? 1 : 0;
      f->set_key_int(kscacp, iscacp);
    }
  }

  /* Specific physical models initializations */

  if (pm_flag[CS_ATMOSPHERIC] != -1)
    cs_atmo_init_variables_2();

  if (   pm_flag[CS_COMBUSTION_3PT] != -1
      || pm_flag[CS_COMBUSTION_SLFM] != -1
      || pm_flag[CS_COMBUSTION_EBU] != -1
      || pm_flag[CS_COMBUSTION_EDM] != -1
      || pm_flag[CS_COMBUSTION_LW] != -1)
    cs_combustion_gas_setup();

  if (pm_flag[CS_COMBUSTION_COAL] >= 0)
    cs_coal_setup();

  if (pm_flag[CS_COMPRESSIBLE] >= 0)
    cs_cf_setup();

  if (pm_flag[CS_JOULE_EFFECT] >= 1 || pm_flag[CS_ELECTRIC_ARCS] >= 1)
    cs_electrical_model_specific_initialization();
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Create some additional fields which depend on main field options.
 */
/*----------------------------------------------------------------------------*/

static void
_additional_fields_stage_3(void)
{
  /* Get ids */
  const int k_log = cs_field_key_id("log");
  const int k_vis = cs_field_key_id("post_vis");
  const int k_sca = cs_field_key_id("scalar_id");

  // Keys not stored globally
  const int k_turt = cs_field_key_id("turbulent_flux_model");

  // Key id for mass flux
  const int k_imasf = cs_field_key_id("inner_mass_flux_id");
  const int k_bmasf = cs_field_key_id("boundary_mass_flux_id");

  // Key id of the coal scalar class
  const int k_ccl = cs_field_key_id("scalar_class");

  // Key id for drift scalar
  const int k_dri = cs_field_key_id("drift_scalar_model");

  // Key id for restart file
  const int k_restart_id = cs_field_key_id("restart_file");

  // Get number of fields
  const int n_fld = cs_field_n_fields();

  /* Global param */

  cs_velocity_pressure_param_t *vp_param
    = cs_get_glob_velocity_pressure_param();

  /* Equation param */

  const cs_equation_param_t *eqp_u
    = cs_field_get_equation_param_const(CS_F_(vel));

  /* Set keywords and add some additional fields
     ------------------------------------------- */

  /* User variables */

  int idfm = 0, iggafm = 0;

  for (int f_id = 0; f_id < n_fld; f_id++) {
    cs_field_t *f = cs_field_by_id(f_id);
    if (!(f->type & CS_FIELD_VARIABLE) || f->type & CS_FIELD_CDO)
      continue;
    int scalar_id = f->get_key_int(k_sca) -1;
    if (scalar_id < 0)
      continue;

    const cs_equation_param_t *eqp_f = cs_field_get_equation_param_const(f);

    const int turb_flux_model      = f->get_key_int(k_turt);
    const int turb_flux_model_type = turb_flux_model / 10;

    if (turb_flux_model_type != CS_TURB_TYPE_NONE) {
      if (turb_flux_model_type == 3)
        idfm = 1;

      /* GGDH or AFM on current scalar and if DFM, GGDH on the scalar variance
       */
      iggafm = 1;
    }
    else if (eqp_f->idften & CS_ANISOTROPIC_DIFFUSION) {
      /* If the user has chosen a tensorial diffusivity */
      idfm = 1;
    }

    /* Additional fields for Drift scalars
       is done in _additional_fields_stage_2 */
  }

  /* Reserved fields whose ids are not saved (may be queried by name) */

  const int iphydr = cs_glob_velocity_pressure_param->iphydr;
  if (iphydr == 1) {
    cs_field_t *f_vf = cs_field_find_or_create("volume_forces",
                                               CS_FIELD_INTENSIVE,
                                               CS_MESH_LOCATION_CELLS,
                                               3,
                                               false);

    f_vf->set_key_int(k_log, 1);
    f_vf->set_key_int(k_vis, 0);
    f_vf->set_key_int(k_restart_id, CS_RESTART_AUXILIARY);
  }
  else if (iphydr == 2) {
    cs_field_t *f_hp = cs_field_find_or_create("hydrostatic_pressure_prd",
                                               CS_FIELD_INTENSIVE,
                                               CS_MESH_LOCATION_CELLS,
                                               1,
                                               false);

    f_hp->set_key_int(k_restart_id, CS_RESTART_AUXILIARY);
  }

  /* Hybrid blending field */

  if (eqp_u->ischcv == 3) {
    cs_field_find_or_create("hybrid_blend",
                            CS_FIELD_INTENSIVE | CS_FIELD_PROPERTY,
                            CS_MESH_LOCATION_CELLS,
                            1,
                            false);
  }

  /* Friction velocity at the wall, in the case of a LES calculation
   * with van Driest-wall damping (delayed here rather than placed in
   * addfld, as idries may be set in cs_parameters_*_complete). */

  if (   cs_glob_turb_model->type == CS_TURB_LES
      && cs_glob_turb_les_model->idries == 1) {
    cs_field_find_or_create("boundary_ustar",
                            CS_FIELD_INTENSIVE | CS_FIELD_PROPERTY,
                            CS_MESH_LOCATION_BOUNDARY_FACES,
                            1,
                            false);
  }

  if (vp_param->staggered == 1) {

    /* Head loss on interior faces */

    cs_field_create("inner_face_head_loss",
                    CS_FIELD_PROPERTY,
                    CS_MESH_LOCATION_INTERIOR_FACES,
                    1,
                    false);

    /* Head loss on boundary faces */

    cs_field_create("boundary_face_head_loss",
                    CS_FIELD_PROPERTY,
                    CS_MESH_LOCATION_BOUNDARY_FACES,
                    1,
                    false);

    /* Source term on interior faces */

    cs_field_create("inner_face_source_term",
                    CS_FIELD_PROPERTY,
                    CS_MESH_LOCATION_INTERIOR_FACES,
                    1,
                    false);
  }

  /* Interior mass flux field */

  bool previous_val = false;
  if (cs_glob_time_scheme->istmpf != 1 || vp_param->staggered == 1) {
    previous_val = true;
  }

  cs_field_t *f_imf = cs_field_create("inner_mass_flux",
                                      CS_FIELD_EXTENSIVE,
                                      CS_MESH_LOCATION_INTERIOR_FACES,
                                      1,
                                      previous_val);

  f_imf->set_key_int(k_log, 0);
  f_imf->set_key_int(k_vis, 0);

  /* Same mass flux for every variable, an other mass flux
   * might be defined hereafterwards */

  for (int f_id = 0; f_id < n_fld; f_id++) {
    cs_field_t *f = cs_field_by_id(f_id);
    if ((f->type & CS_FIELD_VARIABLE)) {
      f->set_key_int(k_imasf, f_imf->id);
    }
  }

  /* Rusanov flux */

  const int rij_scheme
    = cs_glob_turb_rans_model->rij_discretization_scheme;

  if (rij_scheme == CS_RIJ_SCHEME_RUSANOV) {
    cs_field_create("i_rusanov_diff",
                    CS_FIELD_EXTENSIVE,
                    CS_MESH_LOCATION_INTERIOR_FACES,
                    1,
                    false);

    cs_field_create("b_rusanov_diff",
                    CS_FIELD_EXTENSIVE,
                    CS_MESH_LOCATION_BOUNDARY_FACES,
                    1,
                    false);
  }

  /* Godunov scheme flux */

  if (rij_scheme == CS_RIJ_SCHEME_GODUNOV) {

    cs_field_create("algo:i_rij_z1",
                    CS_FIELD_EXTENSIVE,
                    CS_MESH_LOCATION_INTERIOR_FACES,
                    1,
                    false);

    cs_field_create("algo:b_rij_z1",
                    CS_FIELD_EXTENSIVE,
                    CS_MESH_LOCATION_BOUNDARY_FACES,
                    1,
                    false);

    cs_field_create("i_velocity",
                    CS_FIELD_EXTENSIVE,
                    CS_MESH_LOCATION_INTERIOR_FACES,
                    3,
                    false);

    cs_field_create("i_reynolds_stress",
                    CS_FIELD_EXTENSIVE,
                    CS_MESH_LOCATION_INTERIOR_FACES,
                    6,
                    false);

    cs_field_create("b_velocity",
                    CS_FIELD_EXTENSIVE,
                    CS_MESH_LOCATION_BOUNDARY_FACES,
                    3,
                    false);

    cs_field_create("b_reynolds_stress",
                    CS_FIELD_EXTENSIVE,
                    CS_MESH_LOCATION_BOUNDARY_FACES,
                    6,
                    false);

    /* Interface-state fields for scalars with DFM model activated:
     * create i_<field_name> and b_<field_name> fields,
     * plus variance and turbulent flux extensions, computed alongside
     * {u, R} for exact Riemann solvers. */
    const int n_fields = cs_field_n_fields();
    for (int i = 0; i < n_fields; i++) {
      cs_field_t *f = cs_field_by_id(i);
      if (!(f->type & CS_FIELD_VARIABLE))
        continue;
      int t_flux_model = f->get_key_int("turbulent_flux_model");
      int t_flux_model_type = t_flux_model / 10;
      if (t_flux_model_type >= 1) {
        std::string name_i = std::string("i_") + f->name;
        std::string name_b = std::string("b_") + f->name;
        std::string name_i_var = std::string("i_") + f->name + "_variance";
        std::string name_b_var = std::string("b_") + f->name + "_variance";
        std::string name_i_flux =
          std::string("i_") + f->name + "_turbulent_flux";
        std::string name_b_flux =
          std::string("b_") + f->name + "_turbulent_flux";

        cs_field_create(name_i.c_str(),
                        CS_FIELD_EXTENSIVE,
                        CS_MESH_LOCATION_INTERIOR_FACES,
                        1,
                        false);

        cs_field_create(name_b.c_str(),
                        CS_FIELD_EXTENSIVE,
                        CS_MESH_LOCATION_BOUNDARY_FACES,
                        1,
                        false);

        cs_field_create(name_i_var.c_str(),
                        CS_FIELD_EXTENSIVE,
                        CS_MESH_LOCATION_INTERIOR_FACES,
                        1,
                        false);

        cs_field_create(name_b_var.c_str(),
                        CS_FIELD_EXTENSIVE,
                        CS_MESH_LOCATION_BOUNDARY_FACES,
                        1,
                        false);

        cs_field_create(name_i_flux.c_str(),
                        CS_FIELD_EXTENSIVE,
                        CS_MESH_LOCATION_INTERIOR_FACES,
                        3,
                        false);

        cs_field_create(name_b_flux.c_str(),
                        CS_FIELD_EXTENSIVE,
                        CS_MESH_LOCATION_BOUNDARY_FACES,
                        3,
                        false);
      }
    }

  }

  /* Godunov-type projection: projected cell states */

  if (rij_scheme == CS_RIJ_SCHEME_GODUNOV_PROJECTION) {

    cs_field_create("algo:proj_velocity",
                    CS_FIELD_INTENSIVE,
                    CS_MESH_LOCATION_CELLS,
                    3,
                    false);

    cs_field_create("algo:proj_rij",
                    CS_FIELD_INTENSIVE,
                    CS_MESH_LOCATION_CELLS,
                    6,
                    false);

    cs_field_create("algo:proj_epsilon",
                    CS_FIELD_INTENSIVE,
                    CS_MESH_LOCATION_CELLS,
                    1,
                    false);

    /* Exact production of the projection (waves of the faces and in-cell
       term), used as the production of the Reynolds stresses */
    cs_field_create("algo:proj_rij_production",
                    CS_FIELD_INTENSIVE,
                    CS_MESH_LOCATION_CELLS,
                    6,
                    false);

    cs_field_create("algo:proj_b_wall_shear",
                    CS_FIELD_INTENSIVE,
                    CS_MESH_LOCATION_BOUNDARY_FACES,
                    3,
                    false);

    /* Wall heat flux of the projected thermal scalar (u'theta'.n, n
       outward) */
    cs_field_create("algo:proj_b_wall_heat_flux",
                    CS_FIELD_INTENSIVE,
                    CS_MESH_LOCATION_BOUNDARY_FACES,
                    1,
                    false);

    /* Wall friction velocity, for the wall production of the projection
       (unless a field of that name is already defined) */
    if (cs_field_by_name_try("boundary_ustar") == nullptr)
      cs_field_create("boundary_ustar",
                      CS_FIELD_INTENSIVE | CS_FIELD_PROPERTY,
                      CS_MESH_LOCATION_BOUNDARY_FACES,
                      1,
                      false);

    /* Scalar with a DFM turbulent flux model, its variance and its
       turbulent flux */
    const int n_fields = cs_field_n_fields();
    for (int i = 0; i < n_fields; i++) {
      cs_field_t *f = cs_field_by_id(i);
      if (!(f->type & CS_FIELD_VARIABLE))
        continue;
      if (f->get_key_int("turbulent_flux_model") / 10 != 3)
        continue;
      const std::string name = std::string("algo:proj_") + f->name;
      cs_field_create(name.c_str(),
                      CS_FIELD_INTENSIVE,
                      CS_MESH_LOCATION_CELLS,
                      1,
                      false);
      cs_field_create((name + "_variance").c_str(),
                      CS_FIELD_INTENSIVE,
                      CS_MESH_LOCATION_CELLS,
                      1,
                      false);
      cs_field_create((name + "_turbulent_flux").c_str(),
                      CS_FIELD_INTENSIVE,
                      CS_MESH_LOCATION_CELLS,
                      3,
                      false);
    }

  }

  /* Exact source step of the Reynolds stress models: rates of the
     increments over the time step of Rij, epsilon and, for the thermal
     scalar, of its turbulent flux and its variance */

  if (   cs_glob_turb_rans_model->source_time_stepping
         == CS_TURB_RIJ_SOURCE_TS_EXPONENTIAL
      && CS_F_(rij) != nullptr) {

    const cs_field_t *f_ss[4] = {CS_F_(rij), CS_F_(eps), nullptr, nullptr};
    const cs_field_t *f_t = cs_thermal_model_field();
    if (f_t != nullptr) {
      f_ss[2] = cs_field_by_composite_name_try(f_t->name, "turbulent_flux");
      f_ss[3] = cs_field_get_variance(f_t);
    }

    for (int i = 0; i < 4; i++) {
      if (f_ss[i] == nullptr)
        continue;
      const std::string name
        = std::string("algo:") + f_ss[i]->name + "_source_step";
      cs_field_t *f = cs_field_create(name.c_str(),
                                      CS_FIELD_INTENSIVE,
                                      CS_MESH_LOCATION_CELLS,
                                      f_ss[i]->dim,
                                      false);
      f->set_key_int(k_log, 0);
    }

  }

  /* Boundary mass flux field */

  previous_val = false;
  if (cs_glob_time_scheme->istmpf != 1 || vp_param->staggered == 1) {
    previous_val = true;
  }

  cs_field_t *f_bmf = cs_field_create("boundary_mass_flux",
                                      CS_FIELD_EXTENSIVE,
                                      CS_MESH_LOCATION_BOUNDARY_FACES,
                                      1,
                                      previous_val);

  f_bmf->set_key_int(k_log, 0);
  f_bmf->set_key_int(k_vis, 0);

  /* The same mass flux for every variable, an other mass flux
   * might be defined here afterwards */

  for (int f_id = 0; f_id < n_fld; f_id++) {
    cs_field_t *f = cs_field_by_id(f_id);
    if ((f->type & CS_FIELD_VARIABLE)) {
      f->set_key_int(k_bmasf, f_bmf->id);
    }
  }

  /* Add mass flux for scalar with a drift (one mass flux per class) */

  for (int f_id = 0; f_id < n_fld; f_id++) {
    cs_field_t *f = cs_field_by_id(f_id);

    if (!(f->type & CS_FIELD_VARIABLE) || f->type & CS_FIELD_CDO)
      continue;

    const int iscdri = f->get_key_int(k_dri);

    if (iscdri & CS_DRIFT_SCALAR_ADD_DRIFT_FLUX) {

      /* Mass flux for the class on interior faces */

      char f_imf_name[60];
      snprintf(f_imf_name, 60, "inner_mass_flux_%s", f->name);

      cs_field_t *f_imf_d = cs_field_create(f_imf_name,
                                            CS_FIELD_PROPERTY,
                                            CS_MESH_LOCATION_INTERIOR_FACES,
                                            1,
                                            false);

      f_imf_d->set_key_int(k_log, 0);

      /* Set the inner mass flux index */
      f->set_key_int(k_imasf, f_imf_d->id);

      /* Mass flux for the class on boundary faces */

      char f_bmf_name[60];
      snprintf(f_bmf_name, 60, "boundary_mass_flux_%s", f->name);

      cs_field_t *f_bmf_d = cs_field_create(f_bmf_name,
                                            CS_FIELD_PROPERTY,
                                            CS_MESH_LOCATION_BOUNDARY_FACES,
                                            1,
                                            false);

      f_bmf_d->set_key_int(k_log, 0);

      /* Set the inner mass flux index */
      f->set_key_int(k_bmasf, f_bmf_d->id);

      /* Index of the class, all member of the class share the same mass flux */
      const int icla = f->get_key_int(k_ccl);

      /* If the scalar is the representant of a class, then
       * set the mass flux index to all members of the class */
      if (icla != 0) {
        for (int fj_id = 0; fj_id < n_fld; fj_id++) {
          cs_field_t *fj    = cs_field_by_id(fj_id);
          const int   iclap = fj->get_key_int(k_ccl);

          if (icla == iclap
              && ((fj->type & CS_FIELD_VARIABLE) == CS_FIELD_VARIABLE)) {
            fj->set_key_int(k_imasf, f_imf_d->id);
            fj->set_key_int(k_bmasf, f_bmf_d->id);
          }
        }
      }

      /* Get the scalar's output options
       * (except non-reconstructed boundary output) */

      int       iopchr = f->get_key_int(k_vis);
      const int ilog   = f->get_key_int(k_log);

      if (iopchr & CS_POST_BOUNDARY_NR) {
        iopchr -= CS_POST_BOUNDARY_NR;
      }

      /* If the mass flux is imposed, no need of drift_tau nor drift_vel */
      if (!(iscdri & CS_DRIFT_SCALAR_IMPOSED_MASS_FLUX)) {
        /* Relaxation time */

        cs_field_t *f_dt = cs_field_create_by_composite_name
                             (f->name,
                              "drift_tau",
                              CS_FIELD_PROPERTY,
                              CS_MESH_LOCATION_CELLS,
                              1,
                              false);

        /* Set the same visualization options as the scalar */
        f_dt->set_key_int(k_log, ilog);
        f_dt->set_key_int(k_vis, iopchr);

        /* Drift velocity */

        cs_field_t *f_dv = cs_field_create_by_composite_name
                             (f->name,
                              "drift_vel",
                              CS_FIELD_PROPERTY,
                              CS_MESH_LOCATION_CELLS,
                              3,
                              false);

        /* Set the same visualization options as the scalar */
        f_dv->set_key_int(k_log, ilog);
        f_dv->set_key_int(k_vis, iopchr);
      }

      /* Interaction time particle--eddies */
      if (iscdri & CS_DRIFT_SCALAR_TURBOPHORESIS) {
        cs_field_t *f_ddt = cs_field_create_by_composite_name
                              (f->name,
                               "drift_turb_tau",
                               CS_FIELD_PROPERTY,
                               CS_MESH_LOCATION_CELLS,
                               1,
                               false);

        /* Set the same visualization options as the scalar */
        f_ddt->set_key_int(k_log, ilog);
        f_ddt->set_key_int(k_vis, iopchr);
      }
    }

    /* Index of the class, all member of the class share the same mass flux */
    const int icla = f->get_key_int(k_ccl);
    const int kromsl = cs_field_key_id("density_id");
    int rho_id = f->get_key_int(kromsl);

    if (rho_id != -1 && icla !=0) {
      for (int fj_id = 0; fj_id < n_fld; fj_id++) {
        cs_field_t *fj    = cs_field_by_id(fj_id);
        const int   iclap = fj->get_key_int(k_ccl);

        if (icla == iclap
            && ((fj->type & CS_FIELD_VARIABLE) == CS_FIELD_VARIABLE)) {
          fj->set_key_int(kromsl, rho_id);
        }
      }
    }
  }

  /* Fan id visualization */

  cs_fan_field_create();

  /* VOF */

  cs_vof_field_create();

  /* Turbulent anisotropic viscosity or user defined tensor diffusivity
   * for a scalar (exclusive or).*/

  if (idfm == 1 || iggafm == 1
      || (   cs_glob_turb_model->order == CS_TURB_SECOND_ORDER
          && cs_glob_turb_rans_model->idirsm == 1)) {

    cs_field_t *f_atv = cs_field_create("anisotropic_turbulent_viscosity",
                                        CS_FIELD_INTENSIVE | CS_FIELD_PROPERTY,
                                        CS_MESH_LOCATION_CELLS,
                                        6,
                                        false);

    f_atv->set_key_int(k_log, 0);

    if ((    cs_glob_turb_model->model == CS_TURB_RIJ_EPSILON_EBRSM
          || cs_glob_turb_model->model == CS_TURB_RIJ_EPSILON_BFH)
        && iggafm == 1) {
      cs_field_t *f_atvs
        = cs_field_create("anisotropic_turbulent_viscosity_scalar",
                          CS_FIELD_INTENSIVE | CS_FIELD_PROPERTY,
                          CS_MESH_LOCATION_CELLS,
                          6,
                          false);

      f_atvs->set_key_int(k_log, 0);
    }
  }

  /* Change some field settings
     -------------------------- */

  if (cs_glob_ale != CS_ALE_NONE) {
    cs_field_t *f_imasf = cs_field_by_id(CS_F_(p)->get_key_int(k_imasf));
    cs_field_set_n_time_vals(f_imasf, 2);
    cs_field_t *f_bmasf = cs_field_by_id(CS_F_(p)->get_key_int(k_bmasf));
    cs_field_set_n_time_vals(f_bmasf, 2);
  }

  /* Set some field keys
     ------------------- */

  /* Copy imrgra into the field structure if still at default */

  for (int f_id = 0; f_id < n_fld; f_id++) {
    cs_field_t *f = cs_field_by_id(f_id);
    if (!(f->type & CS_FIELD_VARIABLE) || f->type & CS_FIELD_CDO)
      continue;

    cs_equation_param_t *eqp_f = cs_field_get_equation_param(f);

    if (eqp_f->imrgra < 0) {
      eqp_f->imrgra = cs_glob_space_disc->imrgra;
    }
  }

  /* Check if scalars are buoyant and set n_buoyant_scal accordingly.
   * It is then used in tridim to update buoyant scalars and density
   * in U-P loop */

  cs_velocity_pressure_set_n_buoyant_scalars();

  /* For Low Mach and compressible (increment) algorithms, particular care
   * must be taken when dealing with density in the unsteady term in the
   * velocity pressure loop */

  if (cs_glob_fluid_properties->irovar == 1
      && (cs_glob_velocity_pressure_model->idilat > 1
          || cs_glob_vof_parameters->vof_model > 0
          || cs_glob_physical_model_flag[CS_COMPRESSIBLE] == 3)) {

    /* EOS density, imposed after the correction step, so we need
     * to keep the previous one, which is in balance with the mass */

    cs_field_t *f_dm = cs_field_create("density_mass",
                                       CS_FIELD_PROPERTY,
                                       CS_MESH_LOCATION_CELLS,
                                       1,
                                       false);
    f_dm->set_key_int(k_log, 0);
    f_dm->set_key_int(k_vis, 0);

    cs_field_t *f_bdm = cs_field_create("boundary_density_mass",
                                        CS_FIELD_PROPERTY,
                                        CS_MESH_LOCATION_BOUNDARY_FACES,
                                        1,
                                        false);
    f_bdm->set_key_int(k_log, 0);
    f_bdm->set_key_int(k_vis, 0);
  }

  /* Update field pointer mappings
     ----------------------------- */
  cs_field_pointer_map_base();
  cs_field_pointer_map_boundary();
}


/*----------------------------------------------------------------------------*/
/*!
 * \brief Create some additional fields which depend on main field options.
 */
/*----------------------------------------------------------------------------*/

static void
_additional_fields_stage_4(void)
{
   /* Get ids */
  const int k_log = cs_field_key_id("log");
  const int k_vis = cs_field_key_id("post_vis");

  // Key id for gradient weighting
  const int k_wgrec = cs_field_key_id("gradient_weighting_id");

  // Key id for slope test
  const int k_slts = cs_field_key_id("slope_test_upwind_id");

  // Get number of fields
  const int n_fld = cs_field_n_fields();

  /* Add various associated fields for variables */

  for (int f_id = 0; f_id < n_fld; f_id++) {
    cs_field_t *f = cs_field_by_id(f_id);
    if (!(f->type & CS_FIELD_VARIABLE) || f->type & CS_FIELD_CDO)
      continue;

    cs_equation_param_t *eqp_f = cs_field_get_equation_param(f);

    /* Add weight fields for variables to compute gradient */

    if (eqp_f->iwgrec == 1 && eqp_f->idiff > 0) {
      int idimf = -1;
      if (eqp_f->idften & CS_ISOTROPIC_DIFFUSION)
        idimf = 1;
      else if (eqp_f->idften & CS_ANISOTROPIC_DIFFUSION)
        idimf = 6;

      const int fl_id = f->get_key_int(k_wgrec);

      if (fl_id > -1) {
        const cs_field_t *fl = cs_field_by_id(fl_id);
        if (fl->dim != idimf) {
          cs_parameters_error(CS_ABORT_IMMEDIATE,
                              _("initial data setup"),
                              _("Variable %s should be assigned a\n"
                                "gradient_weighting_field of dimension %d\n"
                                "but has already been assigned field %s \n"
                                "of dimension %d.\n"),
                              f->name,
                              idimf,
                              fl->name,
                              fl->dim);
        }
      }
      else {
        char f_name[128];
        snprintf(f_name, 127, "gradient_weighting_%s", f->name);
        f_name[127] = '\0';

        cs_field_t *f_gw = cs_field_create(f_name,
                                           0,
                                           CS_MESH_LOCATION_CELLS,
                                           idimf,
                                           false);
        f->set_key_int(k_wgrec, f_gw->id);
      }
    }

    /* Postprocessing of slope tests */

    const int ifctsl = f->get_key_int(k_slts);
    if (ifctsl != -1
        && eqp_f->iconv > 0 && eqp_f->blencv > 0 && eqp_f->isstpc == 0) {
      char f_name[128];
      snprintf(f_name, 127, "%s_slope_upwind", f->name);
      f_name[127] = '\0';

      cs_field_t *f_su = cs_field_create(f_name,
                                         CS_FIELD_POSTPROCESS,
                                         CS_MESH_LOCATION_CELLS,
                                         1,
                                         false);

      f_su->set_key_int(k_vis, CS_POST_ON_LOCATION);
      f->set_key_int(k_slts, f_su->id);
    }

    /* Diffusion limiter */

    const int ikdf = eqp_f->diffusion_limiter_id;
    if (ikdf != -1) {
      char f_name[128];
      snprintf(f_name, 60, "%s_diff_lim", f->name);
      f_name[127] = '\0';

      cs_field_t *f_dflim = cs_field_create(f_name,
                                            CS_FIELD_PROPERTY,
                                            CS_MESH_LOCATION_CELLS,
                                            f->dim,
                                            false);

      f_dflim->set_key_int(k_log, 1);
      f_dflim->set_key_int(k_vis, CS_POST_ON_LOCATION);
      eqp_f->diffusion_limiter_id = f_dflim->id;
    }

    /* Convection limiter */

    const int icv = eqp_f->convection_limiter_id;
    if (eqp_f->isstpc == 2 || icv != -1) {
      char f_name[128];
      snprintf(f_name, 127, "%s_conv_lim", f->name);
      f_name[127] = '\0';

      cs_field_t *f_cvlim = cs_field_create(f_name,
                                            CS_FIELD_PROPERTY,
                                            CS_MESH_LOCATION_CELLS,
                                            f->dim,
                                            false);

      f_cvlim->set_key_int(k_log, 1);
      eqp_f->convection_limiter_id = f_cvlim->id;
    }

  } /* End of loop on fields */
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Create additional fields based on user options.
 */
/*----------------------------------------------------------------------------*/

static void
_log_variable_counts(void)
{
  const int keysca = cs_field_key_id("scalar_id");

  const int n_fields = cs_field_n_fields();

  int n_var = 0, n_var_dims = 0, n_scal_user = 0, n_scal_model = 0;
  int n_cdo = 0;

  for (int fld_id = 0; fld_id < n_fields; fld_id++) {
    cs_field_t *f = cs_field_by_id(fld_id);
    if (!(f->type & CS_FIELD_VARIABLE))
      continue;
    n_var += 1;
    n_var_dims += f->dim;
    if (f->type & CS_FIELD_CDO)
      n_cdo++;
    if (f->get_key_int(keysca) <= 0)
      continue;
    if (f->type & CS_FIELD_USER)
      n_scal_user++;
    else
      n_scal_model++;
  }

  cs_log_printf(CS_LOG_SETUP,
                _("\n"
                  "Solved variables\n"
                  "----------------\n\n"));

  cs_log_printf(CS_LOG_SETUP,
                _("  Total variables:   %2d\n"
                  "  Total dimensions:  %2d (nvar)\n"
                  "  User quantities:   %2d (nscaus)\n"
                  "  Model quantities:  %2d (nscapp)\n"),
                n_var, n_var_dims, n_scal_user, n_scal_model);

  if (n_cdo > 0)
    cs_log_printf(CS_LOG_SETUP,
                  _("  CDO variables:     %d\n"), n_cdo);
}

/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*============================================================================
 * Public function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Setup computation based on provided user data and functions.
 */
/*----------------------------------------------------------------------------*/

void
cs_setup(void)
{
  /* Initialize modules before user has access */
  _init_setup();

  /* User input, variable definitions */
  _init_user();

  _init_physical_models_1();

  /* Map Fortran pointers to C global data */
  if (cs_glob_physical_model_flag[CS_ATMOSPHERIC] != -1)
    cs_at_data_assim_initialize();

  /* Initialize lagr structures */
  cs_lagr_map_specific_physics();

  int have_thermal_model = 0;
  if (cs_thermal_model_field() != nullptr)
    have_thermal_model = 1;

  int is_restart = cs_restart_present();
  cs_real_t dtref = cs_glob_time_step->dt_ref;
  cs_time_scheme_t *time_scheme = cs_get_glob_time_scheme();
  cs_time_step_init_dt_from_ref();

  cs_lagr_options_definition(is_restart,
                             have_thermal_model,
                             dtref,
                             &time_scheme->iccvfg);
  cs_lagr_add_fields();

  if (!cs_param_cdo_has_cdo_only()) {
    /* Additional fields if not in CDO mode only */
    _additional_fields_stage_2();

    /* Changes after user initialization and additional fields dependent on
     * main fields options. */
    cs_parameters_global_complete();

    _additional_fields_stage_3();
  }

  cs_parameters_eqp_complete();

  /* Those additional fields have to be called after
   * cs_parameters_eqp_complete  */
  if (cs_param_cdo_has_fv_main())
    _additional_fields_stage_4();

  /* Time moments called after additional creation */
  cs_gui_time_moments();
  cs_user_time_moments();

  if (cs_glob_les_balance->i_les_balance > 0)
    cs_les_balance_create();

  /* GUI based boundary condition definitions */
  cs_gui_boundary_conditions_define(cs_glob_domain->boundaries);

  /* Some final settings */
  cs_gui_output(cs_glob_domain);

  /* Avoid a second spurious call to this function
   * called in the C part if CDO is activated */
  if (cs_param_cdo_has_fv_only()) {
    cs_user_boundary_conditions_setup(cs_glob_domain);
    cs_user_finalize_setup(cs_glob_domain);
  }

  cs_parameters_output_complete();

  /* Coherency checks */
  if (cs_param_cdo_has_fv_main())
    cs_parameters_check();

  cs_log_printf(CS_LOG_DEFAULT,
                "\n"
                "No error detected during the data verification.\n");

  /* Log output */
  _log_variable_counts();

  /* Additional setup actions */
  if (cs_glob_ale != CS_ALE_NONE) {
    cs_restart_map_set_locations(true, true);
    cs_gui_mobile_mesh_get_boundaries(cs_glob_domain);
    if (cs_glob_mesh->time_dep < CS_MESH_TRANSIENT_COORDS)
      cs_glob_mesh->time_dep = CS_MESH_TRANSIENT_COORDS;
  }
}

/*-----------------------------------------------------------------------------*/
