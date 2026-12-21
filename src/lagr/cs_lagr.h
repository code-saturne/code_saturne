#ifndef CS_LAGR_H
#define CS_LAGR_H

/*============================================================================
 * Functions and types for the Lagrangian module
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

#include "assert.h"

/*----------------------------------------------------------------------------
 * Local headers
 *----------------------------------------------------------------------------*/

#include "base/cs_base.h"
#include "base/cs_field.h"
#include "base/cs_mdspan.h"
#include "base/cs_thermal_model.h"

#include "lagr/cs_lagr_injection.h"

/*============================================================================
 * Type definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Function pointer for computation of particle injection profile.
 *
 * Note: if the input pointer is non-null, it must point to valid data
 * when the selection function is called, so that value or structure should
 * not be temporary (i.e. local);
 *
 * \param[in]   zone_id      id of associated mesh zone
 * \param[in]   location_id  id of associated mesh location
 * \param[in]   input        pointer to optional (untyped) value or structure.
 * \param[in]   n_elts       number of zone elements
 * \param[in]   elt_ids      ids of zone elements
 * \param[out]  profile      weight of a given zone element (size: n_elts)
 */
/*----------------------------------------------------------------------------*/

typedef void
(cs_lagr_injection_profile_compute_t) (int               zone_id,
                                       int               location_id,
                                       const void       *input,
                                       cs_lnum_t         n_elts,
                                       const cs_lnum_t   elt_ids[],
                                       cs_real_t         profile[]);

/*! Lagrangian boundary condition types */
/*--------------------------------------*/

typedef enum {

  CS_LAGR_BC_UNDEFINED,  /*!< undefined conditions */
  CS_LAGR_SYM,           /*!< symmetry */
  CS_LAGR_INLET,         /*!< inlet */
  CS_LAGR_OUTLET,        /*!< outlet */
  CS_LAGR_REBOUND,       /*!< elastic rebound */
  CS_LAGR_DEPO1,         /*!< immediate deposition and elimination */
  CS_LAGR_DEPO2,         /*!< deposition */
  CS_LAGR_DEPO_DLVO,     /*!< deposition based on DLVO theory */
  CS_LAGR_FOULING,       /*!< fouling (combustion) */
  CS_LAGR_BC_USER        /*!< user-defined */

} cs_lagr_bc_type_t;

typedef cs_lagr_bc_type_t cs_lagr_bc_type;

/*! Lagrangian injection condition types */
/*---------------------------------------*/

enum {
  CS_LAGR_IN_IMPOSED_FLUID_VALUE = -1,  /*!< impose fluid value
                                          for the injected particles */
  CS_LAGR_IN_IMPOSED_NORM = 0,          /*!< impose norm */
  CS_LAGR_IN_IMPOSED_COMPONENTS = 1     /*!< impose components (for vectors) */
};

/*! Lagrangian module status.
   the different values correspond to the following coupling:
   - CS_LAGR_OFF: Lagrangian module off
   - CS_LAGR_ONEWAY_COUPLING: Lagrangian two-phase flow in one-way coupling
       (no influence of the particles on the continuous phase)
   - CS_LAGR_TWOWAY_COUPLING: Lagrangian two-phase flow with two-way coupling
       (influence of the particles on the dynamics of the continuous phase).
       Dynamics, temperature and mass may be coupled independently.
   - CS_LAGR_FROZEN_CONTINUOUS_PHASE: Lagrangian two-phase flow on frozen i
       continuous phase. This option
       only only be used in case of a calculation restart. All the
       Eulerian fields are frozen (including the scalar fields).
       This option automatically implies \ref iccvfg = 1 */

typedef enum {
  CS_LAGR_OFF = 0,
  CS_LAGR_ONEWAY_COUPLING = 1,
  CS_LAGR_TWOWAY_COUPLING = 2,
  CS_LAGR_FROZEN_CONTINUOUS_PHASE = 3
} cs_lagr_module_status_t;

/*! Particle shape condition types */
/*---------------------------------*/

typedef enum {

  /*! Impose spherical particles */
  CS_LAGR_SHAPE_SPHERE_MODEL = 0,

  /*! Impose spheroids (stochastic model for transport) */
  CS_LAGR_SHAPE_SPHEROID_STOC_MODEL = 1,

  /*< Impose spheroids (Jeffery equations for transport) */
  CS_LAGR_SHAPE_SPHEROID_JEFFERY_MODEL = 2,

} cs_lagr_module_shape_t;

/*! Lagrangian additional physical model */
/*---------------------------------------*/

enum {
  CS_LAGR_PHYS_OFF = 0,
  CS_LAGR_PHYS_HEAT = 1,
  CS_LAGR_PHYS_COAL = 2,
  CS_LAGR_PHYS_CTWR = 3
};

/*! Mean carrier velocity interpolation mode at particle location */
/*-----------------------------------------------------------------*/

typedef enum {
  CS_LAGR_INTERPOL_NONE = 0, /*!< No interpolation (cell-centered value) */
  CS_LAGR_INTERPOL_P1   = 1, /*!< P1 linear reconstruction (Green-Gauss) */
  CS_LAGR_INTERPOL_RT0  = 2  /*!< RT0 divergence-free flux reconstruction */
} cs_lagr_interpol_field_t;

/*! Mean carrier velocity interpolation limiter mode */
/*----------------------------------------------------*/

typedef enum {
  CS_LAGR_INTERPOL_LIMITER_NONE        = 0, /*!< No limiter */
  CS_LAGR_INTERPOL_LIMITER_SLOPE_VTX   = 1, /*!< Limiter on vertices */
  CS_LAGR_INTERPOL_LIMITER_SLOPE_FACES = 2, /*!< Limiter on face centers */
  CS_LAGR_INTERPOL_LIMITER_GLOBAL      = 3, /*!< Global velocity clamp */
  CS_LAGR_INTERPOL_LIMITER_LOCAL       = 4  /*!< Local neighborhood clamp */
} cs_lagr_interpol_limiter_t;

/*! Viscous diffusion of the Reynolds stresses in the velocity seen SDE */
/*----------------------------------------------------------------------*/

typedef enum {
  CS_LAGR_VISCOUS_RIJ_OFF   = 0, /*!< Not taken into account */
  CS_LAGR_VISCOUS_RIJ_NOISE = 1  /*!< Whole \f$ \tens{D}^\nu \f$ in the
                                      diffusion: \f$ \tens{B}\tens{B}^T =
                                      \frac{2}{3}(C_R-1) \varepsilon
                                      \tens{I} + \tens{D}^\nu \f$ */
} cs_lagr_viscous_rij_t;

/*! Langevin model for the velocity seen by fluid particles */
/*----------------------------------------------------------*/

typedef enum {
  CS_LAGR_LANGEVIN_SLM     = 0, /*!< Simplified Langevin model (Rotta) */
  CS_LAGR_LANGEVIN_GLM_BFH = 1  /*!< Generalized Langevin model consistent
                                     with the BFH wall closure */
} cs_lagr_langevin_model_t;

/*! Fixed maximum sizes */
/*----------------------*/

typedef struct {

  int nusbrd;  /*!< maximum number of additional user
                    particle/boundary interactions */

  int ndlaim;  /*!< maximum number of particle integer data */

  int ncharm2; /*!< maximum number of coal classes */
  int nlayer;  /*!< maximum number of coal layers */

} cs_lagr_const_dim_t;

/*! General dimensions */
/*---------------------*/

typedef struct {

  int   n_boundary_stats;  /*!< number of boundary statistics */

} cs_lagr_dim_t;

/*! Time and coupling scheme for the Lagrangian module */
/*-----------------------------------------------------*/

typedef struct {

  /*! Lagrangian module status.
     - CS_LAGR_OFF: Lagrangian module off
     - CS_LAGR_ONEWAY_COUPLING: Lagrangian two-phase flow in one-way coupling
         (no influence of the particles on the continuous phase)
     - CS_LAGR_TWOWAY_COUPLING: Lagrangian two-phase flow with two-way coupling
         (influence of the particles on the dynamics of the continuous phase).
         Dynamics, temperature and mass may be coupled independently.
     - CS_LAGR_FROZEN_CONTINUOUS_PHASE: Lagrangian two-phase flow on frozen i
         continuous phase. This option may
         only be used in the case of a calculation restart. All the
         Eulerian fields are frozen (including the scalar fields).
         This option automatically implies \ref iccvfg = 1 */
  int  iilagr;

  /*  indicates the steady (=1) or unsteady (=0) state of the
      continuous phase flow
      in particular, \ref isttio = 1 is needed in order to:
      calculate steady statistics in the volume or at the boundaries
      (starting respectively from the iterations
      \ref cs_lagr_stat_options_t::nstist "nstist")
      and calculate time-averaged two-way coupling source terms (from the
      time step \ref nstits).
      Useful if \c iilagr = CS_LAGR_ONEWAY_COUPLING
      or \c iilagr = CS_LAGR_TWOWAY_COUPLING
      (if \c iilagr
          = CS_LAGR_FROZEN_CONTINUOUS_PHASE,
      then \ref isttio=1 automatically) */
  int  isttio;

  /*! activation (=1) or not (=0) of a Lagrangian calculation restart.
    The calculation restart file read when this option is activated
    only contains the data related to the particles;
    the global calculation must also be a restart calculation
  */
  int  isuila;

  /*! trajectory algorithm order in time */
  int  t_order;

  /*! Extended exponential scheme taking into account the gradient of T_lag
   * (0 off, 1 on) */
  int  extended_t_scheme;

  /*! Mean carrier velocity interpolation mode at particle location */
  cs_lagr_interpol_field_t  interpol_field;

  /*! Limiter mode for interpolated carrier velocity */
  cs_lagr_interpol_limiter_t  interpol_field_limiter;

  /*! activation (=1) or not (=0) of the solution of a Poisson's equation for
    the correction of the particle instantaneous velocities
    (in order to obtain a null divergence).
    this option is not validated and reserved to the development team.
    Do not change the default value */
  int     ilapoi;

  /*! activation (=1) or not (=0) of the added-mass term.
   \f[ \DP{u_p} = - \dfrac{1}{\rho_p} \grad P + \dfrac{u_s-u_p}{\tau_p}
         + g
         +1/2 C_A \dfrac{\rho_f}{\rho_p} \left( \dfrac{Du}{Dt}-\DP{u_p} \right)
   \f]
   and
    \f[ \rho_f \dfrac{Du}{Dt} \simeq  - \grad P + \rho_f g \f]
   with \f$ C_A = 1\f$. Then
    \f[ \DP{u_p} = - \dfrac{1}{\rho_p} \dfrac{1+C_A/2}
                                        {1+C_A/2\dfrac{\rho_f}{\rho_p}} \grad P
            + \dfrac{u_s-u_p}{\widetilde{\tau}_p}
            + g
    \f]
   with
   \f[ \widetilde{\tau_p} = (1 + C_A /2 \dfrac{\rho_f}{\rho_p}) \tau_p \f] */
  int     iadded_mass;

  /*! Added-mass constant (\f$ C_A = 1\f$) */
  cs_real_t        added_mass_const;

  /*! 0 no reintegration in the trajecto
   *  1 Use cell-wise alogorithm (see Balvet et al. 2023)*/
  int cell_wise_integ;

  /* maximum number of tracking in _local_propagation for each particle
   * (without change of rank or periodicity)*/
  cs_lnum_t max_track_propagation_loops;

  /* maximum number of change of rank or periodicity crossing over a time step*/
  int max_perio_or_rank_crossed;

  /*! 1: run ported particle loops on the accelerator (if available);
   *  0 (default): keep them on host, avoiding unified-memory migrations of
   *  the particle buffer while parts of the displacement stage run on host.
   *  With the cell-wise algorithm, random draws of the displacement are
   *  then stateless (counter-based), so that results do not depend on
   *  where and in which order particles are processed. */
  int particles_on_device;

  /*! with particle loops on device, minimum (global) number of particles
   *  for a time step to run them on device (default 10000); below, the
   *  transfers and kernel launches are not worthwhile */
  cs_gnum_t device_min_particles;

  /*! with particle loops on device and the deposition model, maximum
   *  fraction of particles in the near-wall region (handled on host) for a
   *  time step to run them on device (default 0.5) */
  cs_real_t device_max_near_wall_fraction;

} cs_lagr_time_scheme_t;

/*! Main physical model parameters for the Lagrangian module */
/*-----------------------------------------------------------*/

typedef struct {

  /*! activates (>0) or deactivates (=0) the physical models associated to the
    particles:
    - CS_LAGR_PHYS_HEAT: allows to associate with the particles evolution
      equations on  their temperature (in degrees Celsius), their diameter and
      their mass
    - CS_LAGR_PHYS_COAL: the particles are pulverised coal particles.
      Evolution equations on temperature (in degree Celsius), mass of
      reactive coal, mass of char and diameter of the shrinking core are
      associated with the particles. This option is available only if the
      continuous phase represents a pulverised coal flame.
    - CS_LAGR_PHYS_CTWR: cooling tower model in the context
      of an Lagrangian formulation.*/
  int  physical_model;
  int  n_temperature_layers;

  /*! Activates (1) or not (0) the assumption that we are using code_saturne or not.
    When set to 0 the lagrangian is used within neptune_cfd. When equal to 1, the Lagrangian
    is used within code_saturne. */
  int cs_used;

  /*! Activates (1) or not (0) the assumption that we have regular particles.
    When set to, 0 then the particles are assumed to be fluid particles
    (and only the turbulence dispersion model is taken into account by default,
    but not crossing trajectory effects).
    Since this model uses volume statistics, is use forces their
    activation even if not otherwise requested
    (see \ref cs_lagr_stat_options_t::idstnt "idstnt"). */
  int modcpl;

  /*! Activation of the turbulent dispersion (on: 1; off).
     Default is on;
     This is compatible with RANS  and LES turbulent models
     (\f$k-\varepsilon\f$, \f$R_{ij}-\varepsilon\f$, v2f or \f$k-\omega\f$). */
  int idistu;

  /*! Suppress the crossing trajectory effect (if set to 1), making
    turbulent dispersion for the particles identical to the turbulent
    diffusion of fluid particles.
    Default is off if \ref modcpl = 1, on if \ref modcpl = 0). */
  int idiffl;

  /*!- 0: no deposition model
     - 1: depositionion model */
  int  deposition;

  int  dlvo;

  /*! - 0: no DLVO conditions with roughness surface
      - 1: DLVO conditions with roughness surface */
  int  roughness;

  /*!- 0: no resuspension model
     - 1: resuspension model */
  int  resuspension;

  /*!- 0: no clogging model
     - 1: clogging model */
  int  clogging;

  /*!- 0: spherical particles (default)
     - 1: spheroid particles
     - 2: ellipsoids */
  int  shape;

  /*! - 0: no consolidation model
      - 1: consolidation model */
  int  consolidation;

  int  precipitation;
  int  fouling;

  /*! - 0: no agglomeration model
      - 1: agglomeration model used */
  int agglomeration;

  /*! - 0: no fragmentation model
      - 1: fragmentation model used */
  int fragmentation;

  int  n_stat_classes;

  int  n_user_variables;

  /* Handle transport with a generic GLM */
  bool transport_GLM_rotated;

  /*! Take viscous terms into account */
  bool viscous_terms;

  /*! Viscous diffusion of the Reynolds stresses
      \f$ D^\nu_{ij} = \partial_k (\nu \partial_k R_{ij}) \f$
      in the velocity seen SDE (second order turbulence models, fluid
      particles, first order time scheme) for the simplified Langevin model
      (the generalized model always includes it). With
      \ref CS_LAGR_VISCOUS_RIJ_NOISE, the diffusion tensor of the velocity
      seen is \f$ \tens{B}\tens{B}^T = \frac{2}{3}(C_R-1) \varepsilon
      \tens{I} + \tens{D}^\nu \f$, the Rotta constant
      \f$ C_R = 1 + \frac{3}{2}C_0 \f$ (and the drift \f$ 1/T_L \f$)
      being raised locally to
      \f$ 1 - \frac{3}{2\varepsilon} \lambda_{\min}(\tens{D}^\nu) \f$
      when needed for \f$ \tens{B}\tens{B}^T \f$ to be positive
      semi-definite. */
  cs_lagr_viscous_rij_t viscous_rij;

  /*! Langevin model for the velocity seen of fluid particles. With
      \ref CS_LAGR_LANGEVIN_GLM_BFH (BFH Reynolds stress model, Rotta slow
      term), the drift \f$ \tens{G} \f$ (symmetric, negative
      semi-definite) and the diffusion \f$ \tens{B}\tens{B}^T \f$
      (positive semi-definite) satisfy
      \f$ \tens{G}\tens{R} + \tens{R}\tens{G}^T + \tens{B}\tens{B}^T
      = (\tens{\Phi} - \tens{\varepsilon})^{\mathrm{BFH}} + \tens{D}^\nu \f$:
      the whole viscous term
      \f$ \tens{\Theta}^\nu = \tens{D}^\nu - \tens{\varepsilon} \f$ (before
      integration by parts) is carried by the drift, so that the second
      order moments correspond exactly to BFH (\ref viscous_rij concerns
      the simplified model only). The deviatoric return
      rate is raised locally where needed for the drift not to amplify the
      fluctuations. A viscous decorrelation, \f$ -c\tens{I} \f$ in the drift
      and \f$ 2c\tens{R} \f$ in the diffusion with
      \f$ c = 1 / \min(k/\varepsilon, z^2/(2\nu)) \f$, leaves the Reynolds
      stress budget unchanged and bounds the Lagrangian time scale by the
      viscous time near walls. */
  cs_lagr_langevin_model_t langevin_model;

  /*! Molecular diffusion of particle positions (tracer limit):
      dX = U_p dt + sqrt(2 Gamma) dW', with Gamma = nu / sc_molecular
      and dW' independent of the turbulent Wiener increments.
      The particle position then models the position of a molecule (or of a
      marker such as heat) diffusing with coefficient Gamma, see
      S.B. Pope, Turbulent Flows, Cambridge University Press (2000),
      section 12.7.2, Eqs. (12.275)-(12.277), and T.D. Dreeben and
      S.B. Pope, J. Fluid Mech. 357, 141-166 (1998). */
  bool molecular_diffusion_position;

  /*! Molecular Schmidt (or Prandtl) number used for the molecular
      diffusivity of particle positions (Gamma = nu / sc_molecular) */
  cs_real_t sc_molecular;

  /*! Mean pressure gradient seen by the particles made consistent with their
      own mean momentum balance (frozen carrier phase):
      grad P^c / rho = grad P / rho - div(R^p - R), with R^p the Reynolds
      stresses of the particles averaged over the time scale
      glm_consistent_pressure_t and R those of the carrier phase.
      0 (default) disables the correction. */
  cs_real_t glm_consistent_pressure_t;

  /*! Failsafe mode:
      - 0: continue calculation with warning if tracking error occurs
      - 1: stop calculation if tracking error occurs */
  int  failsafe_mode;

  /*! Verbosity level:
      - 0: standard output (default)
      - 1: log basic physical and numerical initialization parameters
           (DLVO, Roughness, Clogging)
      - 2: log full diagnostic and structured dumps of event/particle sets
           (creation, sync, displacement) */
  int  verbosity;
} cs_lagr_model_t;

/*! Particle counters for the Lagrangian module */
/*----------------------------------------------*/

typedef struct {

  /*! total number of injected particles, since the beginning,
    including calculation restarts */
  cs_gnum_t   n_g_cumulative_total;

  /*! total number of failed particles, since the beginning,
    including calculation restarts */
  cs_gnum_t   n_g_cumulative_failed;

  /*! total number of particles */
  cs_gnum_t   n_g_total;

  /*! total number of particles*/
  cs_gnum_t   n_g_new;

  /*! number of exited particles*/
  cs_gnum_t   n_g_exit;

  /*! number of merged particles*/
  cs_gnum_t   n_g_merged;

  /*! number of deposited particles */
  cs_gnum_t   n_g_deposited;

  /*! number of fouling particles */
  cs_gnum_t   n_g_fouling;

  /*! number of re-entrained particles*/
  cs_gnum_t   n_g_resuspended;

  /*! total number of failed particles */
  cs_gnum_t   n_g_failed;

  /*! total weight of particles*/
  cs_real_t   w_total;

  /*! weight of new particles*/
  cs_real_t   w_new;

  /*! weight of exited particles*/
  cs_real_t   w_exit;

  /*! weight of merged particles*/
  cs_real_t   w_merged;

  /*! weight of deposited particles */
  cs_real_t   w_deposited;

  /*! number of fouling particles */
  cs_real_t   w_fouling;

  /*! weight of resuspended particles */
  cs_real_t   w_resuspended;

} cs_lagr_particle_counter_t;

/*! Specific physical model options for the Lagrangian module */
/* ---------------------------------------------------------- */

struct cs_lagr_specific_physics_t {

  /*--------------------------------------------------------------------------*/
  /*!
   * \brief Default constructor with suppression of deprecated declarations,
   *        needed to hide warnings simply induced by including this header
   *        file.
   */
  /*--------------------------------------------------------------------------*/

  /*! \cond DOXYGEN_SHOULD_SKIP_THIS */
  DISABLE_WARNING_PUSH
  DISABLE_WARNING(-Wdeprecated-declarations)
  /*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

  cs_lagr_specific_physics_t(){}

  /*! \cond DOXYGEN_SHOULD_SKIP_THIS */
  DISABLE_WARNING_POP
  /*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

  /*  activation (=1) or not (=0) of an evolution equation on the particle
      temperature seen (in degrees Celsius).
      Useful if \ref physical_model=1 and if there is a thermal scalar
      associated with the continuous phase.
  */
  int   solve_temperature_seen{0};

  /*  activation (=1) or not (=0) of an evolution equation on the particle
      temperature (in degrees Celsius).
      Useful if \ref physical_model=1 and if there is a thermal scalar
      associated with the continuous phase.
  */
  int   solve_temperature{0};

  [[deprecated("renamed to solve_temperature")]] \
  int&  itpvar{solve_temperature};

  /*  activation (=1) or not (=0) of an evolution equation on the particle
      diameter. Useful if \ref physical_model = 1.
  */
  int   solve_diameter{0};
  [[deprecated("renamed to solve_diameter")]] \
  int&   idpvar{solve_diameter};

  /*  activation (=1) or not (=0) of an evolution equation on the particle mass
      Useful if \ref physical_model = 1
  */
  int   solve_mass{0};
  [[deprecated("renamed to solve_mass")]] \
  int&   impvar{solve_mass};

  /*  initialization temperature (in degree Celsius) for the particles already
      present in the calculation domain when an evolution equation on
      the particle temperature is activated during a calculation
      (\ref physical_model = 1 and \ref solve_temperature = 1).
      Useful if \ref isuila = 1 and \ref solve_temperature = 0 in the previous
      calculation.
  */
  cs_real_t          tpart{-999.};

  /* initialization value for the specific heat (\f$ J.kg^{-1}.K^{-1} \f$)
     of the particles already present
     in the calculation domain when an evolution equation
     on the particle temperature is activated during a calculation
     (\ref physical_model = 1 and \ref solve_temperature = 1).
     Useful if \ref isuila = 1 and \ref solve_temperature = 0 in the previous
     calculation
  */
  cs_real_t          cppart{-999.};

};

/*! Parameters of the reentrainment model */
/* -------------------------------------- */

typedef struct {

  /* - 0: no resuspension model
     - 1: resuspension model */
  int   ireent;

  /*  - 0: no head losses calculation for influence of the deposit on the flow
      - 1: head losses calculation for influence of the deposit on the flow */
  int   iflow;

  /* Parameters of the particle resuspension model*/
  cs_real_t          espasg;
  cs_real_t          denasp;
  cs_real_t          modyeq;
  cs_real_t          rayasp;
  cs_real_t          rayasg;

  /* Fluid velocity seen by deposited or rolling particles:
     - 0: Langevin model with the near-wall k and epsilon of the
          deposition submodel (default)
     - 1: Henry & Minier (J. Aerosol Sci. 77, 2014, Eq. 8-9): Ornstein-
          Uhlenbeck process around the mean velocity, timescale
          T+ = 5, streamwise and spanwise rms of Matida et al. (2000)
     Both rely on smooth-wall, attached, equilibrium boundary layer laws
     (y+ of the particle centre below about 5). */
  int                wall_seen_model;

  /* Resuspension of rolling particles by rocking over large-scale asperities:
     - 0: Guingo & Minier (2008): large asperities alter the adhesion force;
          when their number changes from 0 to >0, the particle resuspends if
          its kinetic energy exceeds the adhesion energy (default)
     - 1: Henry & Minier (2014, Sec. 2.3 & 3.4): large asperities do not alter
          the adhesion force; each step of rolling over d_cont samples a Poisson
          event of collision with a large asperity */
  int                rocking_model;

} cs_lagr_reentrained_model_t;

/*! Parameters of the precipitation model */
/* -------------------------------------- */

typedef struct {

  /* number of particle classes*/
  int   nbrclas;
  /* diameter of particles formed by precipitation*/
  cs_real_t          diameter;
  /* density of particles formed by precipitation*/
  cs_real_t          rho;
  /* number of precipitated particles */
  int   *nbprec;
  /*  */
  cs_real_t          *solub;
  /* number of precipitated particles */
  cs_real_t          *mp_diss;

} cs_lagr_precipitation_model_t;

/*! Parameters of the particle clogging model */
/* ------------------------------------------ */

typedef struct {

  cs_real_t          jamlim;
  cs_real_t          mporos;
  cs_real_t          csthpp;
  cs_real_t          diam_mean;
  cs_real_t          scovapp;

} cs_lagr_clogging_model_t;

/*! Parameters of model for non-spherical particles */
/* ------------------------------------------------ */

typedef struct {

  cs_real_t          param_chmb;

} cs_lagr_shape_model_t;

/*! Parameters of the particle agglomeration model */
/* ------------------------------------------ */

typedef struct {

  cs_lnum_t          n_max_classes;
  cs_real_t          min_stat_weight;
  cs_real_t          max_stat_weight;
  cs_real_t          scalar_kernel;
  cs_real_t          base_diameter;

} cs_lagr_agglomeration_model_t;

/*! Parameters of the particle fragmentation model */
/* ------------------------------------------ */

typedef struct {

  cs_real_t          scalar_kernel;
  cs_real_t          base_diameter;
  cs_real_t          (*function_kernel)(cs_lnum_t);

} cs_lagr_fragmentation_model_t;

/*! Parameters of the particle consolidation model */
/* ----------------------------------------------- */

typedef struct {

  cs_lnum_t          iconsol;
  cs_real_t          rate_consol;
  cs_real_t          slope_consol;
  cs_real_t          force_consol;

} cs_lagr_consolidation_model_t;

/*! Lagrangian time stepping status */
/*----------------------------------*/

typedef struct {

  /* duration of a Lagrangian iteration */
  cs_real_t          dtp;

  /* physical time of the Lagrangian simulation */
  cs_real_t          ttclag;

} cs_lagr_time_step_t;

/*! Particle injection parameters for a given zone and particle set */
/*------------------------------------------------------------------*/

class cs_lagr_injection_set_t {

public:

  int         zone_id;               /*!< associated zone id */
  int         set_id;                /*!< associated set id */
  int         location_id;           /*!< associated mesh location id */

  cs_gnum_t   n_inject;              /*!< number of particles injected
                                          at a time for this class and zone */

  int         injection_frequency;   /*!< injection frequency
                                          (if =< 0, only at first iteration) */

  /*! optional injection profile computation function, or NULL */
  cs_lagr_injection_profile_compute_t  *injection_profile_func;

  /*! optional injection profile input data, or NULL */
  void                                 *injection_profile_input;

  /*! velocity condition type:
    - -1 imposed fluid velocity (from cell velocity)
    -  0 imposed velocity along the normal of the boundary face
    -  1 imposed velocity: \ref velocity must be set. */
  int         velocity_profile;

  /*! temperature condition type:
    - 0 temperature seen
    - 1 imposed temperature */
  int         temperature_profile;

  int         coal_number;          /*!< particle coal number (if
                                      \ref cs_lagr_model_t::physical_model
                                      "physical_model" = 2) */

  int         cluster;              /*!< statistical cluster id */

  int         aggregat_class_id;    /*!< aggregate class id */
  cs_real_t   aggregat_fractal_dim; /*!< aggregate fractal dimension */

  cs_real_t   velocity_magnitude;   /*!< particle velocity magnitude */
  cs_real_t   velocity[3];          /*!< particle velocity components */

  cs_real_t   temperature;          /*!< particle temperature */

  cs_real_t   diameter;             /*!< particle diameter */
  cs_real_t   diameter_variance;    /*!< particle diameter variance */

  cs_real_t   shape;                /*!< particle shape for spheroids
                                        (if shape model is activated */
  cs_real_t   orientation[3];       /*!< particle orintation for spheroids */
  cs_real_t   radii[3];             /*!< particle radii for ellispoids */
  cs_real_t   angular_vel[3];       /*!< particle angular velocity
                                         (if shape model is activated */

  cs_real_t   euler[4];             /*!< particle four Euler parameters
                                         (if shape model is activated */
  cs_real_t   shape_param[4];       /*!< particle shape parameters
                                         for ellispoids
                                         (alpha_0, beta_0, gamma_0, chi _0)
                                         in Brenner 1964
                                         (if shape model is activated */
  cs_real_t   density;              /*!< particle density */

  cs_real_t   fouling_index;        /*!< fouling index */

  cs_real_t   cp;                   /*!< particle specific heat */

  cs_real_t   stat_weight;          /*!< particle statitistical weight */

  cs_real_t   flow_rate;            /*!< flow rate */

  cs_real_t   emissivity;           /*!< particle emissivity */

};

/*! 2-way coupling and source term information. */
/*----------------------------------------------*/

class cs_lagr_source_terms_t {

public:

  /*! activation (=1) or not (=0) of the two-way coupling on the dynamics
    of the continuous phase.
    Useful if \ref iilagr = CS_LAGR_TWOWAY_COUPLING and \ref iccvfg = 0 */
  int  has_twoway_dyn{0};
  [[deprecated("renamed to has_twoway_dyn")]] \
  int& ltsdyn{has_twoway_dyn};

  /*! activation (=1) or not (=0) of the two-way coupling on the mass.
    Useful if \ref iilagr = CS_LAGR_TWOWAY_COUPLING,
    \ref cs_lagr_model_t::physical_model "physical_model" = 1 and
    \ref cs_lagr_specific_physics_t::solve_mass "solve_mass" = 1 */
  int  has_twoway_mass{0};
  [[deprecated("renamed to has_twoway_mass")]] \
  int& ltsmas{has_twoway_mass};

  /* if \ref cs_lagr_model_t::physical_model "physical_model" = 1 and
     \ref cs_lagr_specific_physics_t::solve_temperature "solve_temperature" = 1,
     \c ltsthe activates (=1) or not (=0) the two-way coupling on temperature.
     if \ref cs_lagr_model_t::physical_model "physical_model" = 2,
     \c ltsthe activates (=1) or not (=0) the two-way coupling on the eulerian
     variables related to pulverised coal combustion.
     Useful if \ref iilagr = CS_LAGR_TWOWAY_COUPLING */
  int  has_twoway_thermal{0};
  [[deprecated("renamed to has_twoway_thermal")]] \
  int& ltsthe{has_twoway_thermal};

  /*! activation (=1) or not (=0) of the two-way coupling on evaporation
    (water released by the droplets added to the carrier humidity).
    Useful if \ref iilagr = CS_LAGR_TWOWAY_COUPLING,
    and \ref cs_lagr_model_t::physical_model "physical_model"
    = CS_LAGR_PHYS_CTWR.
    Automatic (-1, default): activated for the cooling tower model
    in two-way coupling unless \ref has_twoway_mass is set. */
  int  has_twoway_evap{-1};

  /*! number of absolute time steps (including the restarts)
    after which a time-average of the two-way coupling source terms is
    calculated. Indeed, if the flow is steady
    (\ref cs_lagr_time_scheme_t::isttio "isttio"=1),
    the average quantities that appear in the two-way coupling source terms can
    be calculated over different time steps, in order to get a better precision.
    if the number of absolute time steps is strictly inferior to
    \ref nstits, the code considers that the flow has not yet reached its
    steady state (transition period) and the averages appearing in the source
    terms are reinitialized at each time step, as it is the case for unsteady
    flows (\ref cs_lagr_time_scheme_t::isttio "isttio"=0).
    Useful if \ref iilagr = CS_LAGR_TWOWAY_COUPLING and
    \ref cs_lagr_time_scheme_t::isttio "isttio"=1 */
  int  nstits{0};

  /*! number of time steps for source terms accumulations */
  int  npts{0};

  /*! number of cells, whose volumetric rate DODO
      (concentration ?)is greater than 0.8 */
  int  ntxerr{0};

  /*! maximum volumetric concentration reached */
  cs_real_t      vmax{0.};

  /*! maximum mass concentration reached */
  cs_real_t      tmamax{0.};

  /* volume occupied by the particles in each cell*/
  cs_real_t     *volp{nullptr};

  /* mass of particle in each cell*/
  cs_real_t     *volm{nullptr};

  /* Langrangian source term for the pressure over one time step */
  cs_real_t     *t_st_p{nullptr};

  /* explicit Langrangian source term for the velocity over one time step */
  cs_real_3_t   *t_st_vel{nullptr};

  /* implicit Langrangian source term for the velocity over one time step */
  cs_real_t     *t_st_imp_vel{nullptr};

  /* Langrangian source term for the TKE over one time step */
  cs_real_t     *t_st_k{nullptr};

  /* Langrangian source term for the Reynolds tensor over one time step */
  cs_real_6_t   *t_st_rij{nullptr};

  /* explicit Langrangian source term for the temperature over one time step */
  cs_real_t     *t_st_t_e{nullptr};

  /* implicit Langrangian source term for the temperature over one time step */
  cs_real_t     *t_st_t_i{nullptr};

  /* Langrangian source term for evaporation over one time step */
  cs_real_t     *t_st_evap{nullptr};

};

/*! Boundary or volume condition definitions and data */
/*----------------------------------------------------*/

typedef struct {

  int                         location_id;         /*!< mesh location id */

  int                         n_zones;             /*!< number of zones */
  int                        *zone_type;           /*!< zone type */

  int                        *n_injection_sets;    /*!< number of injection
                                                        sets per zone */
  cs_lagr_injection_set_t   **injection_set;       /*!< injection data per
                                                        set per zone */

  char                       *elt_type;            /*! zone type per
                                                       element, or NULL */

  cs_real_t                  *particle_mass_balance;/*!< particle mass balance
                                                        per zone per
                                                        statistical class */

  cs_real_t                  *particle_heat_flow;  /*!< particle heat flow
                                                        per zone per
                                                        statistical class */

} cs_lagr_zone_data_t;

/*! Internal face condition definitions */
/*---------------------------------------*/

typedef struct {

  int  *i_face_zone_id;

} cs_lagr_internal_condition_t;

/*! Encrustation model parameters */
/*--------------------------------*/

typedef struct {

  /* Activates (=1) or not (=0) the option of coal particle fouling.
     It then is necessary to specify the domain boundaries
     on which fouling may take place. Useful if \ref physical_model = 2*/
  int  iencra;

  /* encrustation data*/
  int  npencr;
  // TODO cf particles->n_part_fou in cs_lagr_tracking.c

  /* encrustation data*/
  cs_real_t  *enc1;  // size: ncharm2
  /* encrustation data*/
  cs_real_t  *enc2;  // size: ncharm2

  /* Limit temperature (in degree Celsius) below which the coal particles do
     not cause any fouling (if the fouling model is activated).
     Useful if \ref physical_model = 2 and \ref iencra = 1*/
  cs_real_t  *tprenc; // size: ncharm2

  /* Ash critical viscosity in \f$ kg.m^{-1}.s^{-1} \f$, in the fouling model
     cf J.D. Watt et T. Fereday (J.Inst.Fuel, Vol.42-p99).
     Useful if \ref physical_model = 2 and \ref iencra = 1*/
  cs_real_t  *visref;  // size: ncharm2

  /* encrustation data */
  cs_real_t  dnpenc;

} cs_lagr_encrustation_t;

/*! Physical and chemical model parameters */
/*-----------------------------------------*/

typedef struct {

  /*! Hamaker constant for the particle/fluid/substrate system */
  cs_real_t  cstham;

  /*! Retardation wavelength for VDW forces
      for the particle/fluid/substrate system */
  cs_real_t  lambda_vdw;

  /*! Dielectric constant of the fluid */
  cs_real_t  epseau;

  /*! Electrokinetic potential of the first solid - particle */
  cs_real_t  phi_p;

  /*! Electrokinetic potential of the second solid - surface */
  cs_real_t  phi_s;

  /*! Valence of ions in the solution (used for EDL forces) */
  cs_real_t  valen;

  /*! Ionic force */
  cs_real_t  fion;

} cs_lagr_physico_chemical_t;

/*! Brownian movement parameters */
/*-------------------------------*/

typedef struct {

  int  lamvbr;  /*!< brownian motion activation */

} cs_lagr_brownian_t;

/*! Boundary interactions statistics parameters */
/*----------------------------------------------*/

typedef struct {

  /*! Number of iterations during which steady boundary statistics have
    been accumulated.
    Useful if \ref cs_lagr_time_scheme_t::isttio "isttio"=1 and
    \ref cs_lagr_stat_options_t::nstist "nstist" inferior
    or equal to the current time step.
    \ref npstf is initialized and updated automatically by the code,
    its value is not to be modified by the user */
  int  npstf;

  /*! number of iterations during which boundary statistics have
    been calculated
    (the potential iterations during which unsteady
    statistics have been calculated are counted in \ref npstft).
    \ref npstft is initialized and updated automatically by the code,
    its value is not to be modified by the user */
  int  npstft;

  /*! activation (=1) or not (=0) of the recording of the number of
    particle/boundary interactions, and of the calculation of the associated
    boundary statistics. */
  int  has_part_impact_nbr;

  /*!  activation (=1) or not (=0) of the recording of clogging parameters
    involved in a particle/boundary interaction, and of the calculation of
    the associated boundary statistics. */
  int  iclgst;

  /*!  id for number of particle/boundary interactions */
  int  inbr;

  /*! id for number of deposited particles */
  int  inclg;

  /*! id for particle deposition part */
  int  inclgt;

  /*! id for particle deposition time */
  int  iclogt;

  /*! id for particle consolidation height */
  int  iclogh;

  /*! id for particle surface coverage */
  int  iscovc;

  /* id for mean of particle deposition height */
  int  ihdepm;

  /* id for variance of particle deposition height */
  int  ihdepv;

  /* id for mean diameter of deposited particles */
  int  ihdiam;

  /* id for sum of deposited particle diameters */
  int  ihsum;

  /*! If the recording of the boundary statistics is steady, \ref tstatp
    contains the cumulated physical duration of the recording of the boundary
    statistics.
    If the recording of the boundary statistics is unsteady, then
    \ref tstatp = dtp (it is the Lagrangian time step, because the
    statistics are reset to zero at every time step). */
  cs_real_t tstatp;

  /*!  name of the boundary statistics, displayed in the log
    and the post-processing files.
    Warning: this name is also used to reference information in the restart
    file. If the name of a variable is changed between two
    calculations, it will not be possible to read its value from the restart
    file */
  char  **nombrd;

} cs_lagr_boundary_interactions_t;

/*! Pointers to external (Eulerian solver) data. */
/*-----------------------------------------------*/

typedef struct {
  /* number of carrier phases */
  int n_phases;

  /* Turbulence model (model, type and order, see cs_turb_model_t);
     if turb_type and turb_order are not set, they are deduced from iturb,
     or else from itytur */
  int iturb;
  int turb_type;
  int turb_order;
  int itytur;      /* deprecated: model class (iturb/10) */
  int turb_model;

  /* cpincl */
  int ncharb;

  /* cs_coal.h */
  int ncharm;

  /* radiation */
  int radiative_model;

  /* icp */
  int icp;

  /* cmu */
  cs_real_t cmu;

  /* visls0 */
  cs_real_t visls0;

  /* Referenced fields
     ----------------- */

  /* wall ustar */
  cs_field_t *ustar;

  /* alpha: fluid volume fraction */
  cs_field_t *alpha;

  /* wall tstar */
  cs_field_t *tstar;

  /* Fluid density */
  cs_field_t *cromf;

  /* Fluid pressure */
  cs_field_t *pressure;

  /* Fluid temperature */
  cs_field_t *scal_t;
  cs_field_t *temperature;

  /* Scale of the temperature field (the real temperature, in Celsius, for
     the humid atmosphere, whose thermal variable is a potential
     temperature) */
  cs_temperature_scale_t temperature_scale;

  /* Fluid temperature variance */
  cs_field_t *temperature_variance;

  /* Turbulent heat flux */
  cs_field_t *temperature_turbulent_flux;

  /* Fluid velocity */
  cs_field_t *vel;

  /* Fluid viscosity */
  cs_field_t *viscl;

  /* Fluid viscosity */
  cs_field_t *cpro_viscls;

  /* Fluid specific heat capacity */
  cs_field_t *cpro_cp;

  /* Radiative energy */
  cs_field_t *rad_energy;

  /* Combustion    */
  cs_field_t *x_oxyd;
  cs_field_t *x_eau;
  cs_field_t *x_m;

  /* Turbulence */
  /* Turbulent intensity */
  cs_field_t *cvar_k;

  /* gradient turbulent intensity */
  cs_field_t *cvar_gradk;

  /* Turbulent dissipation */
  cs_field_t *cvar_ep;

  /* Omega from k-omega SST model*/
  cs_field_t *cvar_omg;

  /* Reynolds Stress Tensor */
  cs_field_t *cvar_rij;

  /* Reynolds gradient Stress Tensor */
  cs_field_t *cvar_gradrij;

  /* Total pressure gradient */
  cs_real_3_t *grad_pr;

  /* velocity gradient */
  cs_real_33_t *grad_vel;

  /* fluid temperature gradient */
  cs_real_3_t *grad_tempf;

  /* Lagrangian time field */
  cs_field_t *lagr_time;

  /* (if viscous_rij) diffusion tensor of the velocity seen including the
     viscous diffusion of the Reynolds stresses (post-processing) */
  cs_field_t *rij_visc_noise;

  /* (if extended_t_scheme) gradient of Lagrangien time */
  cs_real_3_t *grad_lagr_time;

  /* fluid seen/fluid seen covariance gradient */
  cs_real_3_t *grad_cov_skp[9];

  /* fluid seen/particle velocity covariance gradient */
  cs_real_3_t *grad_cov_sk[6];

  /* (if modcpl) anistropic Lagrangian time gradient tlag / bbi */
  cs_real_3_t *anisotropic_lagr_time;

  /* (if modcpl) anistropic diffusion term */
  cs_real_3_t *anisotropic_bx;

  /* (if extended_t_scheme && modcpl) gradient of anistropic Lagrangien time
   * int the relative basis used to compute beta */
  cs_real_3_t *grad_lagr_time_r_et;

  /* (if transport_GLM_generic) save the Euler parameters associated to the
   * eigenvectors for the rotation matrix (where G is diagonal) */
  cs_real_4_t *anisotropic_euler;

  /* Carrier velocity physical bounds for interpolation limiting */
  cs_real_3_t vel_min;
  cs_real_3_t vel_max;

  /* Local cell-neighborhood velocity bounds (if limiter == LOCAL) */
  cs_real_3_t *cell_vel_min;
  cs_real_3_t *cell_vel_max;

} cs_lagr_extra_module_t;

/* Carrier Eulerian fields and parameters view for GPU/Host loops */

#if defined(__cplusplus)

namespace cs::lagr {

/*----------------------------------------------------------------------------*/
/*!
 * \brief Carrier Eulerian fields and parameters view using mdspan for GPU/Host
 */
/*----------------------------------------------------------------------------*/

struct carrier_view {

  /* Fluid velocity (carrier 3D vector: vel(c_id, 0..2)) */
  cs_span_2d<cs_real_t>  vel;

  /* Pressure and density */
  cs_span<cs_real_t>     pressure;
  cs_span<cs_real_t>     rho_f;
  cs_real_t              rho0;

  /* Molecular dynamic viscosity and specific heat */
  cs_span<cs_real_t>     mu_l;
  cs_real_t              mu0;
  cs_span<cs_real_t>     cp;
  cs_real_t              cp0;

  /* Temperature and thermal properties */
  cs_span<cs_real_t>     temperature;
  cs_span<cs_real_t>     temp_var;
  cs_span_2d<cs_real_t>  temp_turb_flux;
  cs_span<cs_real_t>     lambda_f;
  cs_real_t              lambda0;

  /* Turbulence quantities */
  cs_span<cs_real_t>     k;
  cs_span<cs_real_t>     ep;
  cs_span<cs_real_t>     omg;
  cs_span_2d<cs_real_t>  rij;
  cs_span_2d<cs_real_t>  grad_k;

  /* Gradients */
  cs_span_2d<cs_real_t>  grad_p;
  cs_span_3d<cs_real_t>  grad_vel;
  cs_span_2d<cs_real_t>  grad_temp_f;

  /* Boundary layer fields */
  cs_span<cs_real_t>     ustar;
  cs_span<cs_real_t>     tstar;

  /* Two-phase fraction */
  cs_span<cs_real_t>     alpha;

  /* Lagrangian time scale and associated quantities */
  cs_span<cs_real_t>     lagr_time;
  cs_span_2d<cs_real_t>  grad_lagr_time;
  cs_span_2d<cs_real_t>  grad_lagr_time_r_et;   /* local frame */
  cs_span_2d<cs_real_t>  anisotropic_lagr_time;
  cs_span_2d<cs_real_t>  anisotropic_bx;

  /* Gradients of the fluid-particle covariances (grad_cov_skp[3*i + j]) */
  cs_span_2d<cs_real_t>  grad_cov_skp[9];

  /* Velocity bounds */
  cs_real_3_t            vel_min;
  cs_real_3_t            vel_max;
  cs_span_2d<cs_real_t>  cell_vel_min;
  cs_span_2d<cs_real_t>  cell_vel_max;

  /* Continuous phase and time identifiers */
  int                    phase_id;
  int                    time_id;

  /* Scalar parameters */
  int                    iturb;
  int                    turb_model;
  int                    n_phases;
  int                    radiative_model;

};

/* Maximum continuous phases supported in fixed-size carrier bundle */
#define CS_LAGR_MAX_CARRIER_PHASES 4

/* Carrier bundle view for multiphase continuous carrier flows */

struct carrier_bundle_view {

  int           n_phases;
  carrier_view  phase[CS_LAGR_MAX_CARRIER_PHASES];

};

} // namespace cs::lagr

typedef cs::lagr::carrier_view cs_lagr_carrier_view_t;
typedef cs::lagr::carrier_bundle_view cs_lagr_carrier_bundle_view_t;

#endif

/*============================================================================
 * Global variables
 *============================================================================*/

/*! Fixed constants */

extern const cs_lagr_const_dim_t          *cs_glob_lagr_const_dim;

/*! General dimensions */

extern cs_lagr_dim_t                      *cs_glob_lagr_dim;

/*! Time and Lagrangian-Eulerian coupling scheme */
extern cs_lagr_time_scheme_t              *cs_glob_lagr_time_scheme;

/*! Main Lagragian physical model parameters */
extern cs_lagr_model_t                    *cs_glob_lagr_model;

/*! Read-only pointer to global particle counter */
extern const cs_lagr_particle_counter_t   *cs_glob_lagr_particle_counter;

/* Lagrangian log output every frequency_n time steps */

extern int cs_glob_lagr_log_frequency_n;

/* Statisics on boundaries */

extern cs_real_t *bound_stat;

extern cs_lagr_specific_physics_t            *cs_glob_lagr_specific_physics;
extern cs_lagr_reentrained_model_t           *cs_glob_lagr_reentrained_model;
extern cs_lagr_precipitation_model_t         *cs_glob_lagr_precipitation_model;
extern cs_lagr_clogging_model_t              *cs_glob_lagr_clogging_model;
extern cs_lagr_shape_model_t                 *cs_glob_lagr_shape_model;

extern cs_lagr_agglomeration_model_t         *cs_glob_lagr_agglomeration_model;
extern cs_lagr_fragmentation_model_t         *cs_glob_lagr_fragmentation_model;

extern cs_lagr_consolidation_model_t         *cs_glob_lagr_consolidation_model;
extern cs_lagr_time_step_t                   *cs_glob_lagr_time_step;
extern cs_lagr_source_terms_t                *cs_glob_lagr_source_terms;
extern cs_lagr_encrustation_t                *cs_glob_lagr_encrustation;
extern cs_lagr_physico_chemical_t            *cs_glob_lagr_physico_chemical;
extern cs_lagr_brownian_t                    *cs_glob_lagr_brownian;
extern cs_lagr_boundary_interactions_t       *cs_glob_lagr_boundary_interactions;

extern cs_lagr_extra_module_t                *cs_glob_lagr_extra_module;

extern const cs_lagr_zone_data_t             *cs_glob_lagr_boundary_conditions;
extern const cs_lagr_zone_data_t             *cs_glob_lagr_volume_conditions;
extern cs_lagr_internal_condition_t          *cs_glob_lagr_internal_conditions;

/* Projection matrices for global to local coordinates on boundary faces */
extern cs_real_33_t  *cs_glob_lagr_b_face_proj;

/*============================================================================
 * Public function prototypes
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Map specific phyical model features to Lagrangian structures.
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_map_specific_physics(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Provide access to injection set structure.
 *
 * This access method ensures the strucure is initialized for the given
 * zone and injection set.
 *
 * \param[in]  zone_data  pointer to boundary or volume conditions structure
 * \param[in]  zone_id    zone id
 * \param[in]  set_id     injection set id
 *
 * \return pointer to injection set data structure
 */
/*----------------------------------------------------------------------------*/

cs_lagr_injection_set_t *
cs_lagr_get_injection_set(cs_lagr_zone_data_t  *zone_data,
                          int                   zone_id,
                          int                   set_id);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Initialize injection set data structure fields to defaults.
 *
 * \param[in, out]   zis  pointer to structure to initialize
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_injection_set_default(cs_lagr_injection_set_t  *zis);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Get read/write pointer to global particle counter
 *
 * \return  pointer to lagrangian particle counter structure
 */
/*----------------------------------------------------------------------------*/

cs_lagr_particle_counter_t *
cs_lagr_get_particle_counter(void);

/*----------------------------------------------------------------------------*/
/*!
  \brief Update global particle counter
 *
 * All fields handled in the local particle set are updated relative
 * to that data (using global sums).
 *
 * \return  pointer to lagrangian particle counter structure
 */
/*----------------------------------------------------------------------------*/

cs_lagr_particle_counter_t *
cs_lagr_update_particle_counter(void);

/*----------------------------------------------------------------------------
 * Provide access to cs_lagr_particle_counter_t
 *
 * needed to initialize structure with GUI
 *----------------------------------------------------------------------------*/

cs_lagr_specific_physics_t *
cs_get_lagr_specific_physics(void);

/*----------------------------------------------------------------------------
 * Provide access to cs_lagr_reentrained_model_t
 *
 * needed to initialize structure with GUI
 *----------------------------------------------------------------------------*/

cs_lagr_reentrained_model_t *
cs_get_lagr_reentrained_model(void);

/*----------------------------------------------------------------------------
 * Provide access to cs_lagr_precipitation_model_t
 *
 * needed to initialize structure with GUI
 *----------------------------------------------------------------------------*/

cs_lagr_precipitation_model_t *
cs_get_lagr_precipitation_model(void);

/*----------------------------------------------------------------------------
 * Provide access to cs_lagr_clogging_model_t
 *
 * needed to initialize structure with GUI
 *----------------------------------------------------------------------------*/

cs_lagr_clogging_model_t *
cs_get_lagr_clogging_model(void);

/*----------------------------------------------------------------------------
 * Provide access to cs_lagr_shape_model_t
 *
 * needed to initialize structure with GUI
 *----------------------------------------------------------------------------*/

cs_lagr_shape_model_t *
cs_get_lagr_shape_model(void);

/*----------------------------------------------------------------------------
 * Provide access to cs_lagr_agglomeration_model_t
 *
 * needed to initialize structure with GUI
 *----------------------------------------------------------------------------*/

cs_lagr_agglomeration_model_t *
cs_get_lagr_agglomeration_model(void);

/*----------------------------------------------------------------------------
 * Provide access to cs_lagr_consolidation_model_t
 *
 * needed to initialize structure with GUI
 *----------------------------------------------------------------------------*/

cs_lagr_consolidation_model_t *
cs_get_lagr_consolidation_model(void);

/*----------------------------------------------------------------------------
 * Provide access to cs_lagr_time_step_t
 *
 * needed to initialize structure with GUI
 *----------------------------------------------------------------------------*/

cs_lagr_time_step_t *
cs_get_lagr_time_step(void);

/*----------------------------------------------------------------------------
 * Provide access to cs_lagr_source_terms_t
 *
 * needed to initialize structure with GUI
 *----------------------------------------------------------------------------*/

cs_lagr_source_terms_t *
cs_get_lagr_source_terms(void);

/*----------------------------------------------------------------------------
 * Provide access to cs_lagr_encrustation_t
 *
 * needed to initialize structure with GUI
 *----------------------------------------------------------------------------*/

cs_lagr_encrustation_t *
cs_get_lagr_encrustation(void);

/*----------------------------------------------------------------------------
 * Provide access to cs_lagr_physico_chemical_t
 *
 * needed to initialize structure with GUI
 *----------------------------------------------------------------------------*/

cs_lagr_physico_chemical_t *
cs_get_lagr_physico_chemical(void);

/*----------------------------------------------------------------------------
 * Provide access to cs_lagr_brownian_t
 *
 * needed to initialize structure with GUI
 *----------------------------------------------------------------------------*/

cs_lagr_brownian_t *
cs_get_lagr_brownian(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Return pointer to the main boundary conditions structure.
 *
 * \return  pointer to current boundary zone data structure
 */
/*----------------------------------------------------------------------------*/

cs_lagr_zone_data_t  *
cs_lagr_get_boundary_conditions(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Return pointer to the main volume conditions structure.
 *
 * \return pointer to current volume zone data structure
 */
/*----------------------------------------------------------------------------*/

cs_lagr_zone_data_t  *
cs_lagr_get_volume_conditions(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Return pointer to the main internal conditions structure.
 *
 * The structure is allocated on demand, when this function is first called.
 *
 * \return pointer to current internal_conditions structure
 */
/*----------------------------------------------------------------------------*/

cs_lagr_internal_condition_t  *
cs_lagr_get_internal_conditions(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Finalize the global boundary and volume condition structures.
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_finalize_zone_conditions(void);

/*----------------------------------------------------------------------------
 * Destroy finalize the global cs_lagr_internal_condition_t structure.
 *----------------------------------------------------------------------------*/

void
cs_lagr_finalize_internal_cond(void);

/*----------------------------------------------------------------------------
 * Provide access to cs_lagr_boundary_interactions_t
 *
 * needed to initialize structure with GUI
 *----------------------------------------------------------------------------*/

cs_lagr_boundary_interactions_t *
cs_get_lagr_boundary_interactions(void);

/*----------------------------------------------------------------------------
 * Provide access to cs_lagr_extra_module_t
 *----------------------------------------------------------------------------*/

cs_lagr_extra_module_t *
cs_get_lagr_extra_module(void);

#if defined(__cplusplus)

/*----------------------------------------------------------------------------*/
/*!
 * \brief Build a POD carrier view with device-accessible raw pointers from
 *        the extra module structure for a specific continuous phase and time.
 *
 * \param[in]  extra     pointer to extra module structure (or array)
 * \param[in]  phase_id  continuous phase id (default: 0)
 * \param[in]  time_id   velocity time index (0: current, 1: previous,
 *                       default: 0); other fields are current values
 *
 * \return carrier view POD structure
 */
/*----------------------------------------------------------------------------*/

cs_lagr_carrier_view_t
cs_lagr_get_carrier_view(const cs_lagr_extra_module_t *extra,
                         int                           phase_id = 0,
                         int                           time_id = 0);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Build a POD carrier bundle view containing all continuous phases.
 *
 * \param[in]  extra     pointer to extra module array
 * \param[in]  time_id   velocity time index (0: current, 1: previous,
 *                       default: 0); other fields are current values
 *
 * \return carrier bundle view POD structure
 */
/*----------------------------------------------------------------------------*/

cs_lagr_carrier_bundle_view_t
cs_lagr_get_carrier_bundle_view(const cs_lagr_extra_module_t *extra,
                                int                           time_id = 0);

#endif

/*----------------------------------------------------------------------------
 * Prepare for execution of the Lagrangian model.
 *
 * This should be called before the fist call to cs_lagr_solve_time_step.
 *
 *  parameters:
 *    dt     <-- time step (per cell)
 *----------------------------------------------------------------------------*/

void
cs_lagr_solve_initialize(const cs_real_t  *dt);

/*----------------------------------------------------------------------------
 * Initialize lagrangian arrays
 *----------------------------------------------------------------------------*/

void
cs_lagr_init_arrays(void);

/*----------------------------------------------------------------------------
 * Free lagrangian arrays
 *----------------------------------------------------------------------------*/

void
cs_lagr_finalize(void);

/*----------------------------------------------------------------------------*/

void
cs_lagr_initialize_extra(cs_lnum_t n_continuous_phases);

/*!
 * \brief Create additional fields needed by the Lagrangien model
 *
 * Most additional fields can be defined directly in
 * \ref cs_lagr_options_definition, but some fields may be mapped to
 * different fields based on the calling module (i.e. code_saturne or
 * neptune_cfd), and possibly defined after that call.
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_add_fields(void);

/*--------------------------------------------------------------------
 * Execute one time step of the Lagrangian model.
 *
 * This is the main function for that model.
 *
 *  parameters:
 *    itypfb <-- boundary face types
 *    dt     <-- time step (per cell)
 *-------------------------------------------------------------------- */

void
cs_lagr_solve_time_step(const int         itypfb[],
                        const cs_real_t  *dt);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Integrate mass and temperature of the humid air bulk droplets.
 *
 * With the Lagrangian cloud microphysics, the plume condensate belongs to
 * the humid air bulk: its water is part of the transported total water, so
 * its condensation is an internal transfer and must be integrated together
 * with the Eulerian microphysics, at the point where the liquid water
 * content is built, rather than during the Lagrangian tracking. The cooling
 * tower rain is a separate phase and stays on the tracking path.
 *
 * Integrates at most once per time step, the Eulerian physical properties
 * being possibly updated several times.
 *
 * \param[in]  dt  time step
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_droplet_bulk_microphysics(const cs_real_t  dt);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Liquid water carried by the Lagrangian droplets, per unit volume.
 *
 * Computes, for every cell,
 * \f[ \frac{1}{V_c} \sum_{p \in c} w_p m_p \f]
 * in kg/m^3, the instantaneous liquid water concentration of the droplet
 * population. Dividing by the humid air density gives the liquid water mass
 * fraction \f$ q_l^{Lag} \f$ of the cell.
 *
 * This is deliberately a direct sum over the particle set rather than the
 * "particle_volume_fraction" statistic, which may be a time average: the
 * thermodynamic coupling needs the instantaneous value.
 *
 * \param[out]  m_l  liquid water concentration, size n_cells
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_droplet_liquid_concentration(cs_real_t  m_l[]);

/*----------------------------------------------------------------------------*/

#endif /* CS_LAGR_H */
