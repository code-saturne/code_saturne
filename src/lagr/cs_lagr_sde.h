#ifndef CS_LAGR_LAGESP_H
#define CS_LAGR_LAGESP_H

/*============================================================================
 * Functions and types for LAGESP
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
#include "base/cs_mdspan.h"
#include "base/cs_random.h"
#include "atmo/cs_air_props.h"
#include "lagr/cs_lagr.h"
#include "lagr/cs_lagr_particle.h"

/*----------------------------------------------------------------------------*/

#if defined(__cplusplus)

/*============================================================================
 * Type definitions
 *============================================================================*/

namespace cs::lagr {

/*----------------------------------------------------------------------------*/
/*!
 * \brief Data needed to integrate the particle SDEs, built once per time
 *        step on the host (see cs_lagr_sde_context) and captured by value
 *        in device loops.
 */
/*----------------------------------------------------------------------------*/

struct sde_context {

  /* Carrier fields (velocity at the previous time step) */
  carrier_bundle_view    carrier;
  cs_span_2d<cs_real_t>  cell_cen;

  /* Options */
  int                    cell_wise_integ;
  int                    t_order;
  int                    shape;              /* particle shape model */
  int                    modcpl;             /* anisotropic dispersion */
  bool                   visc_noise;         /* viscous Rij in the noise */
  bool                   glm;                /* generalized Langevin model */
  int                    interpol_field;
  int                    interpol_field_limiter;
  int                    extended_t_scheme;
  bool                   drsm;               /* second order RANS model */
  int                    lamvbr;             /* Brownian motion */
  int                    temperature_scale;
  cs_real_t              t0;                 /* reference temperature */
  cs_real_t              c0;                 /* Kolmogorov constant */

  /* Mean particle velocity and velocity seen (spheres with modcpl) */
  cs_span_2d<cs_real_t>  stat_vel;
  cs_span_2d<cs_real_t>  stat_vel_seen;

  /* Viscous diffusion of the Reynolds stresses (visc_noise) */
  cs_span_2d<cs_real_t>  rij_visc_diff;

  /* Drift and diffusion tensors of the generalized Langevin model (glm) */
  cs_span_2d<cs_real_t>  glm_drift;
  cs_span_2d<cs_real_t>  glm_noise;

  /* Drift of the diffusive limit (extended scheme, fluid particles) */
  cs_span_2d<cs_real_t>  ext_drift;

  /* Temperature seen (thermal model) */
  int                    solve_temperature_seen;
  bool                   temp_seen_interp;   /* gradient interpolation */
  cs_real_t              temp_seen_shift;    /* Kelvin to Celsius shift */
  cs_real_t              ct;                 /* thermal turbulence constant */

  /* Particle temperature (thermal model without radiative transfer),
     diameter and mass */
  bool                   solve_temperature;
  bool                   solve_diameter;
  bool                   solve_mass;

  /* Molecular diffusion of particle positions */
  bool                   molecular_diffusion;
  cs_real_t              sc_molecular;       /* molecular Schmidt number */

  /* Cooling tower droplet model (non cell-wise device loops) */
  bool                   ctwr;

};

/* Cooling tower droplet model: properties and carrier fields needed by
   cs::lagr::sde_ctwr (built by cs_lagr_sde_model_ctwr_context) */

struct ctwr_context {

  cs_air_fluid_props_t   air;                /* air properties */
  cs_real_t              p0;                 /* reference pressure */
  cs_real_t              epzero;             /* small value */
  bool                   poppe;              /* Poppe evaporation model
                                                (Merkel otherwise) */
  bool                   microphysics;       /* Lagrangian microphysics */
  cs_real_t              bulk_d_max;         /* bulk droplet diameter */

  const cs_real_t       *x;                  /* humidity, or nullptr */
  const cs_real_t       *x_s;                /* saturated humidity, or
                                                nullptr */
  const cs_real_t       *qw;                 /* total water, if no x */
  const cs_real_t       *ql;                 /* liquid water, or nullptr */
  const cs_real_t       *tc;                 /* real temperature, or
                                                nullptr */
  const cs_real_t       *rho_f;              /* carrier density */
  const cs_real_t       *mu_f;               /* carrier viscosity */

};

/* Cooling tower droplet model: free mass transfer of a droplet over a time
   step (built by cs::lagr::ctwr_free_transfer) */

struct ctwr_transfer {

  cs_real_t              temp_p;             /* droplet temperature */
  cs_real_t              nusselt;            /* Nusselt number */
  cs_real_t              k_p;                /* d^2 law coefficient */
  cs_real_t              lv;                 /* latent heat */
  cs_real_t              y_v_s;              /* vapour mass fraction at
                                                the droplet surface */
  cs_real_t              a_p;                /* squared diameter at the
                                                end of the step */

};

} // namespace cs::lagr

typedef cs::lagr::sde_context  cs_lagr_sde_context_t;

/*============================================================================
 * Public function prototypes
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Build the context used to integrate the particle SDEs
 *        (to be called once per time step, before the particle loops).
 *
 * \return SDE context
 */
/*----------------------------------------------------------------------------*/

cs_lagr_sde_context_t
cs_lagr_sde_context(void);

/*----------------------------------------------------------------------------*/
/*! \brief Integration of SDEs by 1st order time scheme for one particle
 *
 * \param[in]  p_set     reference to particle set
 * \param[in]  p_id      particle index in set
 * \param[in]  dt_part   remaining time step associated to the particle
 * \param[in]  nor       current step id (for 2nd order scheme)
 * \param[in]  taup      dynamic characteristic time
 * \param[in]  tlag      lagrangian fluid characteristic time
 * \param[in]  piil      term in integration of up sdes
 * \param[in]  bx        turbulence characteristics
 * \param[in]  vagaus    gaussian random variables
 * \param[in]  brgaus    gaussian random variables
 * \param[in]  force_p   forces per mass unit on particles (m/s^2)
 * \param[in]  beta      proportional to the gradient of T_lag
 */
/*----------------------------------------------------------------------------*/

void
cs_sde_vels_pos_1_st_order_time_integ(const cs_lagr_sde_context_t     &sde_ctx,
                                      cs_lagr_particle_set_t          &p_set,
                                      cs_lnum_t                       p_id,
                                      cs_real_t                       dt_part,
                                      int                             nor,
                                      const cs_array<cs_real_t>&      taup,
                                      const cs_array_2d<cs_real_t>&   tlag,
                                      const cs_array_2d<cs_real_t>&   piil,
                                      const cs_array_3d<cs_real_t>&   bx,
                                      const cs_array_2d<cs_real_t>&   vagaus,
                                      const cs_real_6_t               brgaus,
                                      const cs_real_3_t               force_p,
                                      const cs_real_3_t               beta);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute deterministic position for the virtual partner
 *        (cell_wise_integ == 1) without modifying the particle state in p_set.
 *
 * \param[in]  p_set     reference to particle set (read-only)
 * \param[in]  p_id      particle index in set
 * \param[in]  dt_part   remaining time step associated to the particle
 * \param[in]  nor       current step id
 * \param[in]  taup      dynamic characteristic time
 * \param[in]  tlag      lagrangian fluid characteristic time
 * \param[in]  piil      term in integration of up sdes
 * \param[in]  bx        turbulence characteristics
 * \param[in]  force_p   forces per mass unit on particles (m/s^2)
 * \param[in]  beta      proportional to the gradient of T_lag
 * \param[out] target    computed target coordinates of virtual partner
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_sde_predict_virtual_partner(const cs_lagr_sde_context_t     &sde_ctx,
                                    const cs_lagr_particle_set_t    &p_set,
                                    cs_lnum_t                        p_id,
                                    cs_real_t                        dt_part,
                                    int                              nor,
                                    const cs_array<cs_real_t>&       taup,
                                    const cs_array_2d<cs_real_t>&    tlag,
                                    const cs_array_2d<cs_real_t>&    piil,
                                    const cs_array_3d<cs_real_t>&    bx,
                                    const cs_real_3_t                force_p,
                                    const cs_real_3_t                beta,
                                    cs_real_3_t                      target);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Integration of particle equations of motion:
 *
 * - Standard Model : First or second order
 * - Deposition submodel (Guingo & Minier, 2007) if needed
 *
 * \param[in]  p_set            reference to particle set
 * \param[in]  p_id             particle index in set
 * \param[in,out] rs            random stream, or nullptr (global generator)
 * \param[in]  dt_part          remaining time step associated to the particle
 * \param[in]  nor              current step id (for 2nd order scheme)
 * \param[in]  taup             dynamic characteristic time
 * \param[in]  tlag             fluid characteristic time
 * \param[in]  piil             term in integration of U-P SDEs
 * \param[in]  bx               turbulence characteristics
 * \param[out] tsfext           info for return coupling source terms
 * \param[out] force_p          forces per mass unit on particles (m/s^2)
 * \param[in]  vislen           nu/u* = y/y+
 * \param[in]  beta             proportional to the gradient of T_lag
 * \param[out] vagaus           gaussian random variables
 * \param[out] brgaus           gaussian random variables
 * \param[in]  n_new_particles  number of new particles
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_sde(const cs_lagr_sde_context_t     &sde_ctx,
            cs_lagr_particle_set_t          &p_set,
            cs_lnum_t                        p_id,
            cs_random_stream_t              *rs,
            cs_real_t                        dt_part,
            int                              nor,
            const cs_array<cs_real_t>&       taup,
            const cs_array_2d<cs_real_t>&    tlag,
            const cs_array_2d<cs_real_t>&    piil,
            const cs_array_3d<cs_real_t>&    bx,
            cs_real_t                       *tsfext,
            const cs_real_3_t                force_p,
            const cs_real_t                  vislen[],
            const cs_real_3_t                beta,
            cs_array_2d<cs_real_t>&          vagaus,
            cs_real_6_t                      brgaus,
            cs_lnum_t                       *n_new_particles);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Integration of a stochastic differential equation (SDE) for
 *        a user particle variable (attribute).
 *
 * \f[
 *  \frac{dV}{dt} = \frac{V - PIP}{TCARAC}
 * \f]
 *
 * When there is interaction with a boundary face, the integration
 * degenerates to order 1 (even if the 2nd order scheme is active).
 *
 * \param[in]  attr    attribute/variable
 * \param[in]  p_id    particle id
 * \param[in]  nor     current step id (for 2nd order scheme)
 * \param[in]  dt_part remaining time step associated to the particle
 * \param[in]  tcarac  variable characteristic time
 * \param[in]  pip     right-hand side associated with SDE
 *----------------------------------------------------------------------------*/

void
cs_lagr_sde_attr(cs_lagr_attribute_t   attr,
                 const cs_lnum_t       p_id,
                 int                   nor,
                 const cs_real_t       dt_part,
                 cs_real_t             tcarac,
                 cs_real_t             pip);

/*----------------------------------------------------------------------------*/

#endif /* __cplusplus */

#endif /* CS_LAGR_LAGESP_H */
