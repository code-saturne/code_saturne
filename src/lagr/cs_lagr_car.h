#ifndef CS_LAGR_LAGCAR_H
#define CS_LAGR_LAGCAR_H

/*============================================================================
 * Compute particle characteristics: Tp, TL et PI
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
#include "atmo/cs_air_props.h"
#include "base/cs_math.h"
#include "base/cs_rotation.h"
#include "lagr/cs_lagr.h"
#include "lagr/cs_lagr_particle.h"

/*----------------------------------------------------------------------------*/

/*=============================================================================
 * Macro definitions
 *============================================================================*/

/*============================================================================
 * Type definitions
 *============================================================================*/

/*=============================================================================
 * Global variables
 *============================================================================*/

#if defined(__cplusplus)

namespace cs::lagr {

/*----------------------------------------------------------------------------*/
/*!
 * \brief Data needed to compute particle characteristics, built once per
 *        time step on the host (see cs_lagr_car_context) and captured by
 *        value in device loops.
 */
/*----------------------------------------------------------------------------*/

struct car_context {

  /* Carrier fields (velocity at the time index requested) */
  carrier_bundle_view    carrier;

  /* Model constants */
  cs_real_t              c0;              /* Kolmogorov constant */
  cs_real_t              cl;              /* 1 / (0.5 + 0.75 c0) */
  cs_real_3_t            grav;            /* gravity */
  cs_real_t              diftl0;          /* reference enthalpy diffusivity
                                             (< 0 if not used) */
  cs_real_t              added_mass_const;
  cs_real_t              cp0;             /* reference fluid Cp */

  /* Options */
  int                    iadded_mass;
  int                    idistu;          /* turbulent dispersion */
  int                    idiffl;          /* crossing trajectory effect off */
  int                    extended_t_scheme;
  int                    cs_used;         /* 0 with NEPTUNE_CFD */
  bool                   turb_disp_model; /* anisotropic model active */
  bool                   solve_thermal;   /* thermal characteristic time */
  bool                   has_variable_cp;

  /* Particle statistics (turb_disp_model with code_saturne) */
  cs_span<cs_real_t>     stat_weight;
  cs_real_t              stat_threshold;
  cs_span_2d<cs_real_t>  stat_vel;
  cs_span_2d<cs_real_t>  stat_vel_seen;

  /* Buoyancy (Boussinesq) seen by the particles */
  bool                   buoyancy;
  bool                   buoyancy_interp; /* interpolate hydrostatic grad. */
  cs_real_t              temp_ref;
  cs_span<cs_real_t>     thermal_expansion;
  cs_span<cs_real_t>     theta_f;         /* potential temperature when the
                                             temperature seen is the real
                                             one (humid atmosphere) */
  cs_real_t              theta_shift;     /* scale shift of theta_f to C */
  cs_span_2d<cs_real_t>  cell_cen;

  /* Coriolis effect */
  bool                   coriolis;
  cs_rotation_t          rotation;

  /* Water droplets (cooling tower rain): drag of deformed droplets */
  bool                   droplet_drag;
  cs_real_t              surf_tension;    /* air / water surface tension */

  /* Two-way coupling: mean particle back-effect on the fluid seen */
  bool                   twoway_dyn;
  cs_span_2d<cs_real_t>  lagr_st_vel;

  /* Drift of the diffusive limit (extended scheme, fluid particles) */
  cs_span_2d<cs_real_t>  ext_drift;

};

/*----------------------------------------------------------------------------*/
/*!
 * \brief Particle characteristics for one carrier phase.
 *
 * Intermediate quantities are kept for the (host) user functions.
 */
/*----------------------------------------------------------------------------*/

struct car_result {

  cs_real_t     taup;          /* dynamic characteristic time */
  cs_real_2_t   tempct;        /* thermal characteristic times */
  cs_real_3_t   tlag;          /* fluid Lagrangian time scale */
  cs_real_3_t   piil;          /* drift term of the velocity seen */
  cs_real_33_t  bx;            /* diffusion coefficients */
  cs_real_3_t   beta;          /* extended scheme term */

  /* Intermediate quantities */
  cs_real_t     re_p;          /* particle Reynolds number */
  cs_real_t     rel_vel_norm;  /* norm of velocity seen - velocity */
  cs_real_t     rho_f;         /* fluid density */
  cs_real_t     rho_p;         /* particle density */
  cs_real_t     nu_f;          /* fluid kinematic viscosity */
  cs_real_t     cp_f;          /* fluid Cp (thermal model) */
  cs_real_t     diff_f;        /* fluid dynamic diffusivity (thermal model) */

};

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the dynamic and thermal characteristic times of a particle
 *        (taup, tempct) for a given carrier phase.
 *
 * Fields of r not concerned by the active models are left unchanged.
 *
 * \param[in]       c         characteristics context
 * \param[in]       pv        particle view
 * \param[in]       p_id      particle id
 * \param[in]       phase_id  carrier phase id
 * \param[in, out]  r         particle characteristics
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline void
car_relaxation_times(const car_context    &c,
                     const particle_view  &pv,
                     cs_lnum_t             p_id,
                     int                   phase_id,
                     car_result           &r)
{
  const carrier_view &f = c.carrier.phase[phase_id];
  const carrier_view &f0 = c.carrier.phase[0];

  const cs_real_t rec = 1000.0;          /* drag law switch Reynolds */
  const cs_real_t d6spi = 6.0 / cs_math_pi;

  const cs_lnum_t cell_id = pv.cell_id(p_id);
  const cs_real_t p_diam = pv.diameter(p_id);
  const cs_real_t p_rom = pv.mass(p_id) * d6spi / cs_math_pow3(p_diam);

  const cs_real_t romf = f.rho_f(cell_id);
  const cs_real_t mu_f = f.mu_l(cell_id);
  const cs_real_t xnul = mu_f / romf;

  const cs_real_t *part_vel_seen = pv.velocity_seen(p_id);
  const cs_real_t *part_vel = pv.velocity(p_id);

  cs_real_t rel_vel_norm = 0.;
  for (int i = 0; i < 3; i++) {
    rel_vel_norm += (part_vel_seen[3*phase_id + i] - part_vel[i])
                  * (part_vel_seen[3*phase_id + i] - part_vel[i]);
  }
  rel_vel_norm = sqrt(rel_vel_norm);

  /* Local Reynolds number and drag */

  const cs_real_t rep = rel_vel_norm * p_diam / xnul;
  const cs_real_t d2 = cs_math_sq(p_diam);

  cs_real_t fdr;
  if (c.droplet_drag) {
    /* Deformed water droplets (Dreyer), as for the Eulerian rain model:
       1/taup = 3/4 C_D rho_f |u_r| / (rho_p d) */
    const cs_real_t cd
      = cs_air_droplet_drag_coefficient(rel_vel_norm, p_diam, romf, mu_f,
                                        p_rom, c.surf_tension,
                                        cs_math_3_norm(c.grav));
    fdr = 0.75 * cd * rel_vel_norm / p_diam;
  }
  else if (rep <= rec)
    fdr = 18.0 * xnul * (1.0 + 0.15 * pow(rep, 0.687)) / d2;
  else
    fdr = 0.44 * 3.0 / 4.0 * rel_vel_norm / p_diam;

  /* Dynamic characteristic time, with optional added mass */

  r.taup = p_rom / romf / fdr;

  if (c.iadded_mass == 1)
    r.taup *= (1.0 + 0.5 * c.added_mass_const * romf / p_rom);

  r.re_p = rep;
  r.rel_vel_norm = rel_vel_norm;
  r.rho_f = romf;
  r.rho_p = p_rom;
  r.nu_f = xnul;

  /* Thermal characteristic time (first phase only) */

  if (c.solve_thermal && phase_id == 0) {

    const cs_real_t xcp = (c.has_variable_cp) ? f0.cp(0) : c.cp0;

    /* In gas or pulverized coal combustion, the diffusivity is constant */
    cs_real_t diff_f, lambda_f;
    if (c.diftl0 >= 0) {
      diff_f = c.diftl0;
      lambda_f = diff_f * xcp;
    }
    else if (f0.lambda_f.size() > 0) {
      lambda_f = f0.lambda_f(cell_id);
      diff_f = f0.lambda_f(cell_id) / (xcp);
    }
    else {
      lambda_f = f0.lambda0;
      diff_f = f0.lambda0 / (xcp);
    }

    const cs_real_t prt = mu_f / diff_f;
    const cs_real_t fnus = 2.0 + 0.55 * sqrt(rep) * cbrt(prt);
    const cs_real_t p_cp = pv.attr_real(p_id, CS_LAGR_CP);

    r.tempct[0] = d2 * p_rom * p_cp / (fnus * 6.0 * lambda_f);

    /* Implicit source term for return thermal coupling */
    r.tempct[1] = p_rom * p_cp * d2 /(6. * fnus *  lambda_f);

    r.cp_f = xcp;
    r.diff_f = diff_f;
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the characteristics of the fluid seen by a particle for a
 *        given carrier phase: Lagrangian time scale (tlag), diffusion (bx),
 *        drift (piil) and extended scheme term (beta).
 *
 * Requires r.taup and r.rho_f (see car_relaxation_times). Fields of r not
 * concerned by the active models are left unchanged.
 *
 * \param[in]       c         characteristics context
 * \param[in]       pv        particle view
 * \param[in]       p_id      particle id
 * \param[in]       phase_id  carrier phase id
 * \param[in]       nor       current step id (for 2nd order scheme)
 * \param[in, out]  r         particle characteristics
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline void
car_fluid_seen(const car_context    &c,
               const particle_view  &pv,
               cs_lnum_t             p_id,
               int                   phase_id,
               int                   nor,
               car_result           &r)
{
  const carrier_view &f = c.carrier.phase[phase_id];
  const carrier_view &f0 = c.carrier.phase[0];

  const cs_real_t cb = 0.8;              /* crossing trajectory constant */

  const cs_lnum_t cell_id = pv.cell_id(p_id);
  const cs_real_t romf = r.rho_f;
  const cs_real_t taup = r.taup;

  const cs_real_t *part_vel_seen = pv.velocity_seen(p_id);
  const cs_real_t *part_vel = pv.velocity(p_id);

  /* Lagrangian time scale and diffusion coefficients
     ------------------------------------------------ */

  if (c.idistu == 1) {

    const cs_real_t energi = f.k(cell_id);

    if (f.lagr_time(cell_id) > cs_math_epzero && energi > cs_math_epzero) {

      if (c.turb_disp_model) {

        for (int id = 0; id < 3; id++) {
          r.tlag[id] = cs::max(f.anisotropic_lagr_time(cell_id, id),
                               cs_math_epzero);
          const cs_real_t bxi = f.anisotropic_bx(cell_id, id);
          r.bx[id][nor-1] = (bxi > 0.0) ? sqrt(bxi) : 0.0;
        }

        /* beta_i in the local frame (first phase). Only the grad(Tl)/b_i
           term of grad(Tl*_i) is kept, to avoid computing grad(b_i) where
           no particles are present. */
        if (c.extended_t_scheme != 0 && phase_id == 0) {
          for (int id = 0; id < 3; id++) {
            if (cs::abs(r.tlag[id] - taup) < cs_math_epzero * taup)
              r.beta[id] = 0.;
            else
              r.beta[id] = f.grad_lagr_time_r_et(cell_id, id)
                           * cs_math_pow2(r.bx[id][nor-1])
                           / (r.tlag[id] - taup);
          }
        }

      }
      else { /* isotropic (fluid particles) */

        r.tlag[0] = f.lagr_time(cell_id);
        r.tlag[0] = cs::max(r.tlag[0], cs_math_epzero);

        if (c.idiffl == 0) {   /* crossing trajectory effect */
          cs_real_t uvwdif = 0.;
          for (int id = 0; id < 3; id++)
            uvwdif += cs_math_sq(part_vel_seen[id] - part_vel[id]);
          uvwdif = sqrt((3.0 * uvwdif) / (2.0 * energi));
          r.tlag[0] /= (1.0 + cb * uvwdif);
        }

        r.tlag[1] = r.tlag[0];
        r.tlag[2] = r.tlag[0];

        r.bx[0][nor-1] = sqrt(c.c0 * c.cl * energi / r.tlag[0]);
        r.bx[1][nor-1] = r.bx[0][nor-1];
        r.bx[2][nor-1] = r.bx[0][nor-1];

        /* beta_i in the global frame: b^2 grad(Tl) / (Tl - taup), with
           b^2 grad(Tl) taken as 2 d / Tl, d the grouped drift of the
           diffusive limit (div(b^2 Tl^2 / 2) - Tl Pi) */
        if (c.extended_t_scheme != 0 && phase_id == 0) {
          const cs_real_t tl_c = cs::max(f.lagr_time(cell_id),
                                         cs_math_epzero);
          for (int id = 0; id < 3; id++) {
            if (cs::abs(r.tlag[id] - taup) < cs_math_epzero * taup)
              r.beta[id] = 0.;
            else if (c.ext_drift.size() > 0)
              r.beta[id] = 2. * c.ext_drift(cell_id, id)
                           / (tl_c * (r.tlag[id] - taup));
            else
              r.beta[id] = f0.grad_lagr_time(cell_id, id)
                           * cs_math_pow2(r.bx[id][nor-1])
                           / (r.tlag[id] - taup);
          }
        }
      }

    }
    else { /* no turbulence */
      for (int id = 0; id < 3; id++) {
        r.tlag[id] = cs_math_epzero;
        r.bx[id][nor-1] = 0.0;
      }
      if (f0.grad_lagr_time_r_et.size() > 0 && phase_id == 0) {
        for (int id = 0; id < 3; id++)
          r.beta[id] = 0.;
      }
    }

  }
  else { /* no turbulent dispersion */
    if (f0.grad_lagr_time_r_et.size() > 0) {
      for (int id = 0; id < 3; id++)
        r.beta[id] = 0.;
    }
    for (int id = 0; id < 3; id++) {
      r.tlag[id] = cs_math_epzero;
      r.bx[id][nor-1] = 0.0;
    }
  }

  /* Drift term of the velocity seen
     ------------------------------- */

  if (c.turb_disp_model && c.cs_used == 0) {

    /* Arcen & Tanière (2009) model (turbulence model checked on host) */
    for (int id = 0; id < 3; id++) {
      r.piil[id] = 0.;
      for (int j = 0; j < 3; j++)
        r.piil[id] += f.grad_cov_skp[3*id + j](cell_id, j);
    }

    /* Instantaneous velocity model */
    for (int id = 0; id < 3; id++) {
      for (int j = 0; j < 3; j++)
        r.piil[id] -= (part_vel_seen[3*phase_id + j] - f.vel(cell_id, j))
                      * f.grad_vel(cell_id, id, j);
    }

  }
  else if (c.cs_used == 0) {

    for (int id = 0; id < 3; id++) {
      r.piil[id] = - f.grad_p(cell_id, id) / romf + c.grav[id];
      for (int j = 0; j < 3; j++)
        r.piil[id] -= (part_vel_seen[3*phase_id + j] - f.vel(cell_id, j))
                      * f.grad_vel(cell_id, id, j);
    }

  }
  else { /* code_saturne models */

    /* II = -grad(P)/rho_f + g */
    for (int id = 0; id < 3; id++)
      r.piil[id] = - f0.grad_p(cell_id, id) / romf + c.grav[id];

    /* + grad(<Vf>).(<Up> - <Us>) if there are enough particles */
    if (c.turb_disp_model && c.stat_weight(cell_id) > c.stat_threshold) {
      for (int id = 0; id < 3; id++) {
        for (int i = 0; i < 3; i++) {
          const cs_real_t vpm = c.stat_vel(cell_id, i);
          const cs_real_t vsm = c.stat_vel_seen(cell_id, i);
          r.piil[id] += f0.grad_vel(cell_id, id, i) * (vpm - vsm);
        }
      }
    }

    /* Buoyancy effects (Boussinesq approximation) */
    if (c.buoyancy) {
      cs_real_t temp_s = pv.attr_real(p_id, CS_LAGR_TEMPERATURE_SEEN);

      /* Real temperature seen: buoyancy acts on the potential temperature,
         theta_s = T_s + (theta_f - T_f) in the cell */
      if (c.theta_f.size() > 0)
        temp_s += c.theta_f(cell_id) - c.theta_shift - f0.temperature(cell_id);

      const cs_real_t expansion_coef = c.thermal_expansion(cell_id);
      const cs_real_t buoyancy_fac = - expansion_coef * (temp_s - c.temp_ref);

      for (int id = 0; id < 3; id++)
        r.piil[id] += buoyancy_fac * c.grav[id];

      /* Hydrostatic pressure gradient in equilibrium with the temperature
         interpolated at the particle position */
      if (c.buoyancy_interp) {
        const cs_real_t *part_coord = pv.coords(p_id);
        for (int id = 0; id < 3; id++) {
          for (int i = 0; i < 3; i++)
            r.piil[id] +=   expansion_coef * c.grav[id]
                          * f0.grad_temp_f(cell_id, i)
                          * (part_coord[i] - c.cell_cen(cell_id, i));
        }
      }
    }

    /* Coriolis effect */
    if (c.coriolis)
      cs_rotation_add_coriolis_v(&(c.rotation), -2., part_vel_seen, r.piil);

    /* Two-way coupling: II += -alpha_p rho_p <(U_s -U_p)/tau_p>
                                / (alpha_f rho_f) */
    if (c.twoway_dyn) {
      for (int id = 0; id < 3; id++)
        r.piil[id] += c.lagr_st_vel(cell_id, id) / romf;
    }
  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the characteristics of a particle for a given carrier
 *        phase (without user modifications, see cs_lagr_car).
 *
 * Fixed particles are not modified.
 *
 * \param[in]       c         characteristics context
 * \param[in]       pv        particle view
 * \param[in]       p_id      particle id
 * \param[in]       phase_id  carrier phase id
 * \param[in]       nor       current step id (for 2nd order scheme)
 * \param[in, out]  r         particle characteristics
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline void
car(const car_context    &c,
    const particle_view  &pv,
    cs_lnum_t             p_id,
    int                   phase_id,
    int                   nor,
    car_result           &r)
{
  if (pv.flag(p_id, CS_LAGR_PART_FIXED))
    return;

  car_relaxation_times(c, pv, p_id, phase_id, r);
  car_fluid_seen(c, pv, p_id, phase_id, nor, r);
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the forces per unit mass on a particle: pressure gradient
 *        (with optional added mass), gravity, external forces and Coriolis
 *        effect.
 *
 * \param[in]       c         characteristics context
 * \param[in]       pv        particle view
 * \param[in]       p_id      particle id
 * \param[in, out]  force_p   external forces on input (m/s^2),
 *                            total forces on output
 */
/*----------------------------------------------------------------------------*/

CS_F_HOST_DEVICE inline void
car_force(const car_context    &c,
          const particle_view  &pv,
          cs_lnum_t             p_id,
          cs_real_t             force_p[3])
{
  /* The added mass effect is based on the first carrier phase */
  const carrier_view &f0 = c.carrier.phase[0];

  const cs_real_t d6spi = 6.0 / cs_math_pi;

  const cs_lnum_t cell_id = pv.cell_id(p_id);
  const cs_real_t p_rom
    = pv.mass(p_id) * d6spi / cs_math_pow3(pv.diameter(p_id));
  const cs_real_t romf = f0.rho_f(cell_id);

  /* - pressure gradient / p_rom + external forces + g */

  if (c.iadded_mass == 0) {
    for (int id = 0; id < 3; id++)
      force_p[id] = (- f0.grad_p(cell_id, id) / p_rom
                     + c.grav[id] + force_p[id]);
  }
  else {
    const cs_real_t cam = c.added_mass_const;
    for (int id = 0; id < 3; id++)
      force_p[id] = (- f0.grad_p(cell_id, id) / p_rom
                       * (1.0 + 0.5 * cam)
                       / (1.0 + 0.5 * cam * romf / p_rom)
                     + c.grav[id] + force_p[id]);
  }

  /* Coriolis effect */
  if (c.cs_used == 1 && c.coriolis)
    cs_rotation_add_coriolis_v(&(c.rotation), -2., pv.velocity(p_id), force_p);
}

} // namespace cs::lagr

typedef cs::lagr::car_context  cs_lagr_car_context_t;

/*=============================================================================
 * Public function prototypes
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Build the context used to compute particle characteristics
 *        (to be called once per time step, before the particle loops).
 *
 * \param[in] iprev  time step indicator for fields
 *                     0: use fields at current time step
 *                     1: use fields at previous time step
 *
 * \return characteristics context
 */
/*----------------------------------------------------------------------------*/

cs_lagr_car_context_t
cs_lagr_car_context(int  iprev);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute particle characteristics (except force_p): Tp, TL and PI
 * as well as covariance and variance tensors for the stochastic model,
 * including user modifications (host only).
 *
 * Values of the output arrays not concerned by the active models are left
 * unchanged.
 *
 * \param[in]  car_ctx             characteristics context
 * \param[in]  phase_id            carrier phase id
 * \param[in]  p_set               reference to particle set
 * \param[in]  p_id                particle index in set
 * \param[in]  nor                 current step id (for 2nd order scheme)
 * \param[in]  dt_part             time step associated to the particle
 * \param[out] taup                dynamic characteristic time
 * \param[out] tlag                fluid characteristic Lagrangian time scale
 * \param[out] piil                term in integration of up sde
 * \param[out] bx                  turbulence characteristics
 * \param[out] tempct              thermal characteristic time
 * \param[out] beta                for the extended scheme
 *
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_car(const cs_lagr_car_context_t  &car_ctx,
            int                           phase_id,
            cs_lagr_particle_set_t       &p_set,
            cs_lnum_t                     p_id,
            int                           nor,
            const cs_real_t               dt_part,
            cs_real_t                    *taup,
            cs_real_3_t                   tlag,
            cs_real_3_t                   piil,
            cs_real_33_t                  bx,
            cs_real_2_t                   tempct,
            cs_real_3_t                   beta);

/*----------------------------------------------------------------------------*/
/*!
 * \brief Compute the forces per unit mass on a particle, including user
 * external forces (host only)
 *
 * \param[in]  car_ctx             characteristics context
 * \param[in]  dt_part             time step associated to the particle
 * \param[in]  p_set               reference to particle set
 * \param[in]  p_id                particle index in set
 * \param[in]  taup                dynamic characteristic time
 * \param[in]  tlag                fluid characteristic Lagrangian time scale
 * \param[in]  piil                term in integration of up sde
 * \param[in]  bx                  turbulence characteristics
 * \param[in]  tsfext              info for return coupling source terms
 * \param[in]  force_p             user external force field (m/s^2)$
 *
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_get_force_p(const cs_lagr_car_context_t  &car_ctx,
                    const cs_real_t             dt_part,
                    cs_lagr_particle_set_t     &p_set,
                    cs_lnum_t                   p_id,
                    cs_array<cs_real_t>&        taup,
                    cs_array_2d<cs_real_t>&     tlag,
                    cs_array_2d<cs_real_t>&     piil,
                    cs_array_3d<cs_real_t>&     bx,
                    cs_real_t                   tsfext,
                    cs_real_3_t                 force_p);

/*----------------------------------------------------------------------------*/

#endif /* __cplusplus */

#endif /* CS_LAGR_LAGCAR_H */
