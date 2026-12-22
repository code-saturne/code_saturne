#ifndef CS_ATMO_H
#define CS_ATMO_H

/*============================================================================
 * Main for atmospheric related functions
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

#include "base/cs_base.h"
#include "base/cs_math.h"

/*============================================================================
 * Local Macro definitions
 *============================================================================*/

/*============================================================================
 * Type definitions
 *============================================================================*/

/*----------------------------------------------------------------------------
 * Atmospheric models
 *----------------------------------------------------------------------------*/

typedef enum {

  CS_ATMO_OFF = -1,
  CS_ATMO_CONSTANT_DENSITY = 0,
  CS_ATMO_DRY = 1,
  CS_ATMO_HUMID = 2,

} cs_atmo_model_t;

/*----------------------------------------------------------------------------
 * Atmospheric nucleation models
 *----------------------------------------------------------------------------*/

typedef enum {

  CS_ATMO_NUC_OFF = 0,
  CS_ATMO_NUC_PRUPPACHER_KLETT = 1,
  CS_ATMO_NUC_COHARD = 2,
  CS_ATMO_NUC_ABDUL_RAZZAK = 3

} cs_atmo_nucleation_type_t;

/*----------------------------------------------------------------------------
 * Atmospheric universal functions
 *----------------------------------------------------------------------------*/

typedef enum {

  CS_ATMO_UNIV_FN_CHENG = 0,
  CS_ATMO_UNIV_FN_HOGSTROM = 1,
  CS_ATMO_UNIV_FN_BUSINGER = 2,
  CS_ATMO_UNIV_FN_HARTOGENSIS = 3,
  CS_ATMO_UNIV_FN_CARL = 4,
  CS_ATMO_UNIV_FN_USER = 5,    /*!< tabulated by the user with
                                    cs_atmo_set_univ_fn_user,
                                    stable functions only */

} cs_atmo_universal_functions_t;

/*----------------------------------------------------------------------------
 * Cloud droplet nucleation (activation) model
 *----------------------------------------------------------------------------*/

typedef enum {

  /*! No nucleation */
  CS_ATMO_NUCLEATION_NONE = 0,
  /*! Pruppacher and Klett 1997 */
  CS_ATMO_NUCLEATION_PRUPPACHER_KLETT = 1,
  /*! Cohard and Pinty 1998, 1999 */
  CS_ATMO_NUCLEATION_COHARD_PINTY = 2,
  /*! Abdul-Razzak et al. 1998, 2000 */
  CS_ATMO_NUCLEATION_ABDUL_RAZZAK = 3,

} cs_atmo_nucleation_model_t;

/*----------------------------------------------------------------------------
 * Aerosol background for the Cohard and Pinty activation spectrum
 *----------------------------------------------------------------------------*/

typedef enum {

  /*! Continental air parcel, the general case of Cohard and Pinty (1998) */
  CS_ATMO_CP_AEROSOL_CONTINENTAL = 0,
  /*! Maritime air parcel */
  CS_ATMO_CP_AEROSOL_MARITIME = 1,
  /*! Polluted air, Hudson and Li (1995) */
  CS_ATMO_CP_AEROSOL_POLLUTED = 2,

} cs_atmo_cp_aerosol_t;

/*----------------------------------------------------------------------------
 * Atmospheric ground model
 *----------------------------------------------------------------------------*/

typedef enum {

  /*! 5 categories: water, forest, diverse, mineral, building */
  CS_ATMO_GROUND_5_CAT = 0,
  /*! 7 categories: water, forest, diverse, mineral, diffuse buildings,
     mixtie buildings, dense buildings  */
  CS_ATMO_GROUND_7_CAT = 1,
  /*! Roughness length classification of Corine land cover classes
      Julieta Silva et al. doi=10.1.1.608.2707 */
  CS_ATMO_GROUND_23_CAT = 2,

} cs_atmo_ground_cat_t;

/*----------------------------------------------------------------------------
 * Atmospheric ground micro-scale options
 *----------------------------------------------------------------------------*/

typedef enum {

  /*! Genuine Force-restore model (bare-ground or equivalent only) */
  CS_ATMO_GROUND_GENUINE = 0,
  /*! Force-restore model including photovoltaic layer */
  CS_ATMO_GROUND_PHOTOVOLTAICS = 1,
  /*! Force-restore model including vegetation layer */
  CS_ATMO_GROUND_VEGETATION = 2,

} cs_atmo_ground_meb_model_t;

/*----------------------------------------------------------------------------
 * Atmospheric ground micro-scale options
 *----------------------------------------------------------------------------*/

typedef enum {

  CS_ATMO_PROJ_UNDEF = -1,
  CS_ATMO_PROJ_WGS84 = 0,
  /* Lambert93 projection type */
  CS_ATMO_PROJ_LAMBERT_93 = 1,
  /* Universal transverse mercator, zone  needs to be indicated*/
  CS_ATMO_PROJ_UTM = 2,
  /* Tangantial */
  CS_ATMO_PROJ_TAN = 3,

} cs_atmo_projection_t;

/*============================================================================
 * Type definitions
 *============================================================================*/

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*----------------------------------------------------------------------------
 * Atmospheric model options descriptor
 *----------------------------------------------------------------------------*/

struct cs_atmo_option_t {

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

  cs_atmo_option_t(){}

  /*! \cond DOXYGEN_SHOULD_SKIP_THIS */
  DISABLE_WARNING_POP
  /*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

  /* Space and time reference of the run */
  /*! Starting year */
  int syear{-1};
  /*! Starting quantile */
  int squant{-1};
  /*! Starting hour */
  int shour{-1};
  /*! Starting minute */
  int smin{-1};
  /*! Starting second */
  cs_real_t ssec{-1.};
  /*! longitude of the domain origin */
  cs_real_t longitude{1e12};
  /*! latitude of the domain origin */
  cs_real_t latitude{1e12};
  /*! altitude of the domain origin */
  cs_real_t altitude{0.};
  /*! x coordinate of the domain origin in Lambert-93 */
  cs_real_t x_l93{1e12}; // conserved for retrocompatibility
  /*! y coordinate of the domain origin in Lambert-93 */
  cs_real_t y_l93{1e12}; //
  /*! numbers of altitudes for the dynamics */

  /*! XY  coordinates of the domain origin in current projection system */
  cs_real_t x_origin{1e12}; // similar to l93 but more general
  cs_real_t y_origin{1e12}; //

  /*! Projection system used in computation */
  cs_atmo_projection_t projection_type{CS_ATMO_PROJ_UNDEF};
  int utm_zone{0}; // If using utm, a zone needs to be specified

  int met_1d_nlevels_d{0};
  [[deprecated("Use met_1d_nlevels_d instead")]]
  int& nbmetd{met_1d_nlevels_d};

  /*! numbers of altitudes for the temperature and specific humidity */
  int met_1d_nlevels_t{0};
  [[deprecated("Use met_1d_nlevels_t instead")]]
  int& nbmett{met_1d_nlevels_t};

  /*! numbers of time steps for the meteo profiles */
  int met_1d_ntimes{0};
  [[deprecated("Use met_1d_ntimes instead")]]
  int& nbmetm{met_1d_ntimes};

  /*! Number of vertical levels */
  int met_1d_nlevels_max_t{0};
  [[deprecated("Use met_1d_nlevels_max_t instead")]]
  int& nbmaxt{met_1d_nlevels_max_t};

  /*! Domain orientation (angle in degree between y direction and north),
   * 0 by default */
  cs_real_t domain_orientation{0.};

  /*! Option to compute ground elevation in the domain */
  bool compute_z_ground{false};

  int open_bcs_treatment{0};
  int theo_interp{0};

  /* Model options */
  /*! Sedimentation flag */
  int sedimentation_model{0};
  /*! Deposition flag */
  int deposition_model{0};
  /*! Cloud droplet nucleation (activation) model */
  cs_atmo_nucleation_model_t
    nucleation_model{CS_ATMO_NUCLEATION_NONE};
  /*! Constants of the Cohard and Pinty (1998) activation spectrum
   *
   *  \f[ N = C\,S^k\,F(\mu, k/2, k/2+1, -\beta S^2) \f]
   *
   *  They describe the aerosol background and are therefore
   *  case-dependent. Default is the continental air parcel; use
   *  \ref cs_atmo_set_cohard_pinty_aerosol to select another background,
   *  or set the four values directly.
   */
  cs_real_t nucleation_cp_c{3270.};
  /*! Exponent k of the Cohard and Pinty activation spectrum */
  cs_real_t nucleation_cp_k{1.56};
  /*! Exponent mu of the Cohard and Pinty activation spectrum */
  cs_real_t nucleation_cp_mu{0.7};
  /*! Coefficient beta of the Cohard and Pinty activation spectrum */
  cs_real_t nucleation_cp_beta{136.};
  /*!  Option for subgrid models
   *   0: the simplest parameterization (for numerical verifications)
   *   1: Bechtold et al. 1995 (Luc Musson-Genon)
   *   2: Bouzereau et al. 2004
   *   3: Cuijpers and Duynkerke 1993, Deardorff 1976, Sommeria and
   *      Deardorff 1977
   */
  int subgrid_model{0};
  /*! Option for liquid water content distribution models
   *  1: all or nothing
   *  2: Gaussian distribution
   */
  int distribution_model{1};
  /*! Lagrangian cloud microphysics.
   *  - 0: off, the liquid water content is diagnosed from the Eulerian
   *       thermodynamic state by the saturation adjustment (default,
   *       unchanged behaviour)
   *  - 1: on, the liquid water content is reconstructed from the Lagrangian
   *       droplet population, q_l = sum_p w_p m_p / (rho V), and feeds the
   *       real temperature and the humid air density. The saturation
   *       adjustment no longer transfers mass, so supersaturation can live
   *       and drive the activation; condensation then goes exclusively
   *       through the droplet mass transfer.
   *  Requires the Lagrangian cooling tower droplet model
   *  (CS_LAGR_PHYS_CTWR) together with the humid atmosphere model.
   */
  int lagrangian_microphysics{0};
  /*! Largest droplet diameter, in m, for a Lagrangian droplet to be counted
   *  as part of the humid air bulk.
   *
   *  The cooling tower rain (large drops released by the packing) and the
   *  plume condensate (small droplets nucleated on the aerosols) are not
   *  the same phase. The condensate is small enough to follow the humid
   *  air, so its water belongs to the bulk: its mass is part of the
   *  transported total water "ym_water" and its condensation is an internal
   *  transfer, with no mass source term on the carrier phase. The rain is a
   *  separate phase, outside "ym_water", and keeps exchanging mass with the
   *  humid air through the usual two-way coupling source terms.
   *
   *  Only used when lagrangian_microphysics = 1. By default all the
   *  Lagrangian droplets form the condensed phase: the liquid water of the
   *  humid air is their mean over all classes, and a droplet does not leave
   *  the bulk by growing. A finite value separates a Lagrangian rain.
   */
  cs_real_t bulk_droplet_d_max{cs_math_infinite_r};
  /*! Number of log-normal modes describing the dry aerosol population fed
   *  to the activation parameterization.
   *
   *  Each mode is injected as its own Lagrangian class, with its own number
   *  of parcels and its own statistical weight w_i = N_i V / n_i, so that
   *  the droplet number of the mode is represented exactly whatever the
   *  number of parcels. Only the convergence of the liquid mass depends on
   *  that number, and the modes cannot share a single global parcel count:
   *  their mass weighting reverses along the plume, the coarse mode
   *  carrying almost all the condensate at activation while the d^2 growth
   *  law brings every droplet to the same size further downstream, where
   *  the mass follows the number instead.
   *
   *  The Abdul-Razzak parameterization is currently implemented for three
   *  modes only.
   */
  int n_aerosol_modes{3};
  /*! Use meteo profile:
   *  - 0: not use
   *  - 1: use a meteo file
   *  - 2: directly enter values large scale values
   *  - 3: fill directly meteo_* fields
   *  */
  int meteo_profile{0};

  /*! Meteo file */
  char *meteo_file_name{nullptr};

  /*! Meteo Monin obukhov inverse length */
  cs_real_t meteo_dlmo{0.};
  /*! Meteo reference roughness */
  cs_real_t meteo_z0{-1.};
  /*! Meteo reference elevation for reference velocity */
  cs_real_t meteo_zref{-1.};
  /*! Meteo Boundary layer elevation */
  cs_real_t meteo_zi{-1.};
  /*! Meteo reference elevation for reference velocity 1 */
  cs_real_t meteo_zu1{-1.};
  /*! Meteo reference elevation for reference velocity 2 */
  cs_real_t meteo_zu2{-1.};
  /*! Meteo reference elevation for reference temperature 1 */
  cs_real_t meteo_zt1{-1.};
  /*! Meteo reference elevation for reference temperature 2 */
  cs_real_t meteo_zt2{-1.};
  /*! Meteo reference velocity */
  cs_real_t meteo_uref{-1.};
  /*! Meteo reference velocity 1 */
  cs_real_t meteo_u1{-1.};
  /*! Meteo reference velocity 2 */
  cs_real_t meteo_u2{-1.};
  /*! Meteo reference ground friction velocity */
  cs_real_t meteo_ustar0{-1.};
  /*! Meteo reference convective velocity */
  cs_real_t meteo_wstar0{-1.};
  /*! Meteo wind direction */
  cs_real_t meteo_angle{-1.};
  /*! Meteo reference temperature (ground temperature) */
  cs_real_t meteo_t0{284.15}; /* 11 deg C */
  /*! Meteo reference temperature 1 */
  cs_real_t meteo_t1{0.};
  /*! Meteo reference temperature 2 */
  cs_real_t meteo_t2{0.};
  /*! Meteo reference ground friction temperature */
  cs_real_t meteo_tstar{0.};
  /*! Meteo pressure at sea level */
  cs_real_t meteo_psea{101325.};

  /*! Meteo reference mass fraction at 2m */
  cs_real_t meteo_qw0{0.};
  /*! Meteo reference ground friction mass fraction */
  cs_real_t meteo_qwstar{cs_dbl_max};
  /*! Meteo reference mass fraction 1 */
  cs_real_t meteo_qw1{cs_dbl_max};
  /*! Meteo reference mass fraction 2 */
  cs_real_t meteo_qw2{cs_dbl_max};
  /*! Meteo reference mass fraction at 2m */
  cs_real_t meteo_ql0{0.};
  /*! Meteo reference evaporation  */
  cs_real_t meteo_evapor{cs_dbl_max};
  /*! Meteo reference sensible heat */
  cs_real_t meteo_sensi{cs_dbl_max};
  /*! Universal function Phi_m for stable condition */
  int meteo_phim_s{0};
  /*! Universal function Phi_h for stable condition */
  int meteo_phih_s{0};
  /*! Universal function Phi_m for unstable condition */
  int meteo_phim_u{1};
  /*! Universal function Phi_h for unstable condition */
  int meteo_phih_u{1};

  /* 1D meteo profiles */
  /*! meteo x, y, p at sea levels */
  cs_real_t *xyp_met{nullptr};
  /*! meteo u profiles */
  cs_real_t *u_met{nullptr};
  /*! meteo v profiles */
  cs_real_t *v_met{nullptr};
  /*! meteo w profiles */
  cs_real_t *w_met{nullptr};
  /*! meteo turbulent kinetic energy profile */
  cs_real_t *ek_met{nullptr};
  /*! meteo turbulent dissipation profile */
  cs_real_t *ep_met{nullptr};
  /*! meteo temperature profile */
  cs_real_t *temp_met{nullptr};
  /*! meteo density profile */
  cs_real_t *rho_met{nullptr};
  /*! meteo water mass fraction profile */
  cs_real_t *qw_met{nullptr};
  /*! meteo number of droplets profile */
  cs_real_t *ndrop_met{nullptr};
  /*! flag to compute the hydrostatic pressure by Laplace integration
   *  in the meteo profiles
   *  0: based on P (sea level) value by default
   *  1: based on P computed for the standard atmosphere
   */

  /*! Altitudes of the dynamic profiles */
  cs_real_t *z_dyn_met{nullptr};
  /*! Altitudes of the temperature profile */
  cs_real_t *z_temp_met{nullptr};
  /*! Time (in seconds) of the meteo profile */
  cs_real_t *time_met{nullptr};
  /*! Hydrostatic pressure from Laplace integration */
  cs_real_t *hyd_p_met{nullptr};
  /*! potential temperature profile */
  cs_real_t *pot_t_met{nullptr};
  /*! Pressure drop integrated over a time step
     (used for automatic open boundaries) profile */
  cs_real_t *dpdt_met{nullptr};
  /*! Momentum for each level (used for automatic open boundaries) */
  cs_real_3_t *mom_met{nullptr};
  /*! code_saturne momentum for each level */
  cs_real_3_t *mom_cs{nullptr};
  int hydrostatic_pressure_model{0};
  /*! flag for the standard atmo humidity profile
   *  qv_profile = 0 (default)
   *  qv_profile = 1 decreasing exponential */
  int qv_profile{0};

  /*! Ground model (1: on, 0: off) */
  int ground_model{0}; /* off or user defined */
  /*! Ground categories:
   * - CS_ATMO_GROUND_5_CAT
   * - CS_ATMO_GROUND_7_CAT
   * - CS_ATMO_GROUND_23_CAT */
  cs_atmo_ground_cat_t ground_cat{(cs_atmo_ground_cat_t) 0}; /* CS_ATMO_GROUND_5_CAT */
  /*! Ground zone id (or -1 if inactive) */
  int ground_zone_id{-1};
  /*! Solve supplementary heat budget equation (multi energy budget):
   * - CS_ATMO_GROUND_GENUINE
   * - CS_ATMO_GROUND_PHOTOVOLTAICS
   * - CS_ATMO_GROUND_VEGETATION */
  cs_atmo_ground_meb_model_t ground_meb_model{(cs_atmo_ground_meb_model_t) 0};

  bool rain{false};
  int cloud_type{0}; /* 0 Continental, 1 Maritime */
  bool accretion{false};
  bool autoconversion{false};
  bool autocollection_cloud{false};
  bool autocollection_rain{false};
  bool precipitation{false};
  bool evaporation{false};
  bool rupture{false};

  /*! initial ground surface temperature
   *  for Sea, it is also the surface temperature */
  cs_real_t ground_surf_temp{20.0};
  /*! initial deep ground temperature */
  cs_real_t ground_temperature{20.0};
  /*! initial ground specific humidity */
  cs_real_t ground_humidity{0.0};
  /*! initial water content of the first reservoir */
  cs_real_t ground_w1_ini{0.0};
  /*! initial water content of the second reservoir */
  cs_real_t ground_w2_ini{0.0};
  /*! Thermal inertia of the ground */
  cs_real_t *ground_cat_thermal_inertia{nullptr};
  /*! Dynamic roughness length */
  cs_real_t *ground_cat_roughness{nullptr};
  /*! Thermal roughness length*/
  cs_real_t *ground_cat_thermal_roughness{nullptr};
  /*! Albedo per ground category */
  cs_real_t *ground_cat_albedo{nullptr};
  /*! emissivity per ground category */
  cs_real_t *ground_cat_emissi{nullptr};
  /*! Vegetation index per ground category */
  cs_real_t *ground_cat_vegeta{nullptr};
  /*! maximum water capacity of shallow reservoir*/
  cs_real_t *ground_cat_w1{nullptr};
  /*! ratio of the maximum water capacity of the shallow
   *  reservoir to the deep reservoir [0,1]*/
  cs_real_t *ground_cat_w2{nullptr};
  /*! Rij value for Rij1*/
  cs_real_t *ground_cat_r1{nullptr};
  /*! Rij value for Rij2*/
  cs_real_t *ground_cat_r2{nullptr};
 /*! adimensional : sigc=0.53 other referenced values are 0.28, 0.15 */
  cs_real_t sigc{0.53};
  /*! 1D infrared profile id */
  int infrared_1D_profile{-1};
  /*! 1D solar profile id */
  int solar_1D_profile{-1};
  /*! id of grid formed by 1D profiles */
  int profiles_grid_id{-1};

};// cs_atmo_option_t;

/*----------------------------------------------------------------------------
 * Atmospheric model constants descriptor
 *----------------------------------------------------------------------------*/

typedef struct {

  /* Space and time reference of the run */
  /*! Reference pressure (to compute potential temp: 1.0e+5) */
  cs_real_t ps;

} cs_atmo_constants_t;

/*============================================================================
 * Static global variables
 *============================================================================*/

/* Pointer to atmo options structure */
extern cs_atmo_option_t *cs_glob_atmo_option;

/* Pointer to atmo constants structure */
extern cs_atmo_constants_t *cs_glob_atmo_constants;

/*============================================================================
 * Public function definitions
 *============================================================================*/

void
cs_atmo_phyvar_update(void);

/*----------------------------------------------------------------------------
 * initialize fields, stage 0
 *----------------------------------------------------------------------------*/

void
cs_atmo_fields_init0(void);

/*----------------------------------------------------------------------------
 * Automatic boundary condition for cooling towers
 *----------------------------------------------------------------------------*/

void
cs_atmo_bcond(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Initialize meteo profiles if no meteo file is given.
 */
/*----------------------------------------------------------------------------*/

void
cs_atmo_init_meteo_profiles(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute meteo profiles if no meteo file is given.
 */
/*----------------------------------------------------------------------------*/

void
cs_atmo_compute_meteo_profiles(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief This function computes the ground elevation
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
cs_atmo_z_ground_compute(void);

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
 *  The boundary conditions on \f$ \varia \f$ read:
 *  \f[
 *   \varia = \left(\dfrac{P_{sea}}{p_s}\right)^{R/C_p} \textrm{on the ground}
 *  \f]
 *  and Neumann elsewhere.
 */
/*----------------------------------------------------------------------------*/

void
cs_atmo_hydrostatic_profiles_compute(void);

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
                      int day);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute astronomical Julian Day Number for a year and day-of-year.
 *
 * \param[in]  year   calendar year
 * \param[in]  quant  day of year (1-366)
 *
 * \return astronomical Julian Day Number (at 12:00 UTC)
 */
/*----------------------------------------------------------------------------*/

cs_real_t
cs_atmo_julian_day(int year,
                   int quant);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Reads the meteo profile data for the atmospheric
 *
 * \param[in]  mode     0: reading for dimensions and starting time only
 *                      1: reading actual meteo data
 */
/*----------------------------------------------------------------------------*/

void
cs_atmo_read_meteo_profile(int mode);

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
           cs_real_t              dlmo);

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
           cs_real_t              prt);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Universal function psim for neutral, stable and unstable
 *
 * \param[in]  z             altitude
 * \param[in]  z0            roughness
 * \param[in]  dlmo          Inverse Monin Obukhov length
 *
 * \return                   factor
 */
/*----------------------------------------------------------------------------*/

cs_real_t
cs_mo_psim(cs_real_t              z,
           cs_real_t              z0,
           cs_real_t              dlmo);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Universal function psih for neutral, stable and unstable
 *
 * \param[in]  z             altitude
 * \param[in]  z0            roughness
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
           cs_real_t              prt);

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
                         const cs_real_t  phih[]);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Rescale the wall-normal component of a cell gradient so that it
 *        matches the Monin-Obukhov profile at the discrete level.
 *
 * \param[in]       kind  0: momentum (psi_m), 1: heat (psi_h)
 * \param[in]       dim   number of field components
 * \param[in, out]  grad  cell gradient (size: n_cells_ext * dim * 3)
 */
/*----------------------------------------------------------------------------*/

void
cs_atmo_wall_gradient_correct(int        kind,
                              int        dim,
                              cs_real_t  grad[]);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute LMO, friction velocity ustar, friction temperature
 *        tstar from a thermal difference using Monin Obukhov
 *
 * \param[in]  z             altitude
 * \param[in]  z0
 * \param[in]  du            velocity difference
 * \param[in]  buoyant_param  beta g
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
                                cs_real_t   *ustar);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute LMO, friction velocity ustar, friction temperature
 *        tstar from a thermal flux using Monin Obukhov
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
                                cs_real_t   *ustar);

/*----------------------------------------------------------------------------*/
/*!
 * \brief This function set the file name of the meteo file.
 *
 * \param[in] file_name  name of the file.
 */
/*----------------------------------------------------------------------------*/

void
cs_atmo_set_meteo_file_name(const char *file_name);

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
 *
 * \param[in]   latitude    latitude
 * \param[in]   longitude   longitude
 * \param[in]   squant      day in the year
 * \param[in]   utc         Universal time (hour)
 * \param[in]   sea_id      sea index
 * \param[out]  albedo      albedo
 * \param[out]  za          zenithal angle
 * \param[out]  muzero      cosin of zenithal angle
 *                          (+ correction due to Earth curvature)
 * \param[out]  omega       solar azimut angle
 * \param[out]  fo          solar constant
 */
/*----------------------------------------------------------------------------*/

extern "C" void
cs_atmo_compute_solar_angles(cs_real_t  latitude,
                             cs_real_t  longitude,
                             cs_real_t  squant,
                             cs_real_t  utc,
                             int        sea_id,
                             cs_real_t *albedo,
                             cs_real_t *za,
                             cs_real_t *muzero,
                             cs_real_t *omega,
                             cs_real_t *fo);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Print the atmospheric module options to setup.log.
 */
/*----------------------------------------------------------------------------*/

void
cs_atmo_log_setup(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Set the Cohard and Pinty (1998) activation spectrum constants from
 *        a standard aerosol background.
 *
 * The four constants C, k, mu and beta of
 * \f$ N = C\,S^k\,F(\mu, k/2, k/2+1, -\beta S^2) \f$ describe the aerosol
 * population and are case-dependent. This sets them to published values;
 * they may also be assigned individually in cs_glob_atmo_option.
 *
 * \param[in]  aerosol  aerosol background
 */
/*----------------------------------------------------------------------------*/

void
cs_atmo_set_cohard_pinty_aerosol(cs_atmo_cp_aerosol_t  aerosol);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Deallocate arrays for atmo module
 */
/*----------------------------------------------------------------------------*/

void
cs_atmo_finalize(void);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Allow call of cs_user fonctions during ground model computation
 */
/*----------------------------------------------------------------------------*/

void
cs_user_ground_model(void);

/*----------------------------------------------------------------------------*/

extern "C" void
cs_atmo_get_ground_zone(cs_lnum_t         *n_elts,
                        int               *n_ground_cat,
                        const cs_lnum_t  **elt_ids);

/*----------------------------------------------------------------------------*/

void
cs_atmo_projection
(
  cs_atmo_projection_t origin_projection,
  cs_atmo_projection_t target_projection,
  cs_real_t            x_origin,
  cs_real_t            y_origin,
  cs_real_t*           x_target,
  cs_real_t*           y_target,
  int                  utm_fixed_zone
);

/*----------------------------------------------------------------------------*/

#endif /* CS_ATMO_H */
