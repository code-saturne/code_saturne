/*============================================================================
 * Methods for particle resuspension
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

/*============================================================================
 * Functions dealing with lagrangian resuspension
 *============================================================================*/

#include "base/cs_defs.h"

/*----------------------------------------------------------------------------
 * Standard C library headers
 *----------------------------------------------------------------------------*/

#include <limits.h>
#include <stdio.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <ctype.h>
#include <float.h>
#include <assert.h>

/*----------------------------------------------------------------------------
 *  Local headers
 *----------------------------------------------------------------------------*/

#include "base/cs_base.h"
#include "base/cs_math.h"
#include "base/cs_mem.h"
#include "mesh/cs_mesh.h"
#include "mesh/cs_mesh_quantities.h"

#include "bft/bft_error.h"

#include "base/cs_physical_constants.h"
#include "base/cs_profiling.h"
#include "base/cs_prototypes.h"
#include "base/cs_random.h"
#include "base/cs_thermal_model.h"

#include "lagr/cs_lagr.h"
#include "lagr/cs_lagr_stat.h"
#include "lagr/cs_lagr_tracking.h"
#include "lagr/cs_lagr_roughness.h"
#include "lagr/cs_lagr_adh.h"
#include "lagr/cs_lagr_event.h"

/*----------------------------------------------------------------------------
 *  Header for the current file
 *----------------------------------------------------------------------------*/

#include "lagr/cs_lagr_resuspension.h"

/*=============================================================================
 * Additional doxygen documentation
 *============================================================================*/

/*!
  \file cs_lagr_resuspension.cpp
        Lagrangian resuspension model.
*/

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*============================================================================
 * Local type definitions
 *============================================================================*/


/*----------------------------------------------------------------------------
 * Initialize the random stream used for a particle in the resuspension
 * model.
 *
 * With particle loops on device, draws are stateless (see
 * cs_lagr_time_scheme_t::particles_on_device); otherwise, the global
 * generator is used.
 *
 * parameters:
 *   rs    --> random stream
 *   p_id  <-- particle id
 *   salt  <-- key distinguishing the calling algorithm
 *
 * returns:
 *   pointer to the random stream, or nullptr (global generator)
 *----------------------------------------------------------------------------*/

static inline cs_random_stream_t *
_resusp_random_stream(cs_random_stream_t  *rs,
                      cs_lnum_t            p_id,
                      uint32_t             salt)
{
  if (cs_glob_lagr_time_scheme->particles_on_device <= 0)
    return nullptr;

  cs_random_stream_init(rs, cs::max(cs_glob_rank_id, 0), salt,
                        cs_glob_time_step->nt_cur, p_id, 0);
  return rs;
}

/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*=============================================================================
 * Private function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Add a resulspension event
 *
 * TODO add additional info to events.
 *
 * \param[in]  events             pointer to events set
 * \param[in]  particles          pointer to particle set
 * \param[in]  p_id               particle id
 * \param[in]  face_id            associated face id
 * \param[in]  particle_velocity  velocity after event
 */
/*----------------------------------------------------------------------------*/

static void
_add_resuspension_event(cs_lagr_event_set_t     *events,
                        cs_lagr_particle_set_t  *particles,
                        cs_lnum_t                p_id,
                        cs_lnum_t                face_id,
                        cs_real_t                particle_velocity[3])
{
  cs_lnum_t event_id = events->n_events;
  if (event_id >= events->n_events_max) {
    /* flush events */
    cs_lagr_stat_update_event(events,
                              CS_LAGR_STAT_GROUP_TRACKING_EVENT);
    events->n_events = 0;
    event_id = 0;
  }

  cs_lagr_event_init_from_particle(events, particles, event_id, p_id);

  cs_lagr_events_set_lnum(events,
                          event_id,
                          CS_LAGR_E_FACE_ID,
                          face_id);

  cs_lnum_t *e_flag = cs_lagr_events_attr_get_ptr<cs_lnum_t>(events,
                                                             event_id,
                                                             CS_LAGR_E_FLAG);

  cs_real_t *e_vel_post =
    cs_lagr_events_attr_get_ptr<cs_real_t>(events,
                                           event_id,
                                           CS_LAGR_E_VELOCITY);

  *e_flag = *e_flag | CS_EVENT_RESUSPENSION;

  for (int k = 0; k < 3; k++)
    e_vel_post[k] = particle_velocity[k];

  events->n_events += 1;
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Update boundary mass balance when a particle is resuspended
 *
 * \param[in]  p_set    reference to particle set
 * \param[in]  p_id     particle id
 * \param[in]  face_id  boundary face id
 */
/*----------------------------------------------------------------------------*/

static void
_update_resuspension_balance(cs_lagr_particle_set_t  &p_set,
                             cs_lnum_t                p_id,
                             cs_lnum_t                face_id)
{
  if (face_id < 0)
    return;

  cs_lagr_zone_data_t *bdy_conditions = cs_lagr_get_boundary_conditions();
  if (bdy_conditions == nullptr)
    return;

  const cs_lnum_t *b_face_zone_id = cs_boundary_zone_face_zone_id();
  cs_lnum_t b_z_id = (b_face_zone_id != nullptr) ? b_face_zone_id[face_id] : 0;
  int n_stats = cs_glob_lagr_model->n_stat_classes + 1;

  cs_real_t fr = p_set.attr_real(p_id, CS_LAGR_STAT_WEIGHT)
               * p_set.attr_real(p_id, CS_LAGR_MASS);

  /* Particle is resuspended from wall back into fluid: increase mass balance */
  bdy_conditions->particle_mass_balance[b_z_id * n_stats] += fr;

  if (n_stats > 1) {
    int class_id = p_set.attr_lnum(p_id, CS_LAGR_STAT_CLASS);
    if (class_id > 0 && class_id < n_stats)
      bdy_conditions->particle_mass_balance[b_z_id * n_stats + class_id] += fr;
  }

  if (bdy_conditions->particle_heat_flow != nullptr) {
    cs_real_t hf = fr
      * p_set.attr_real(p_id, CS_LAGR_TEMPERATURE)
      * p_set.attr_real(p_id, CS_LAGR_CP);
    bdy_conditions->particle_heat_flow[b_z_id * n_stats] += hf;

    if (n_stats > 1) {
      int class_id = p_set.attr_lnum(p_id, CS_LAGR_STAT_CLASS);
      if (class_id > 0 && class_id < n_stats)
        bdy_conditions->particle_heat_flow[b_z_id * n_stats + class_id] += hf;
    }
  }
}

/*=============================================================================
 * Public function definitions
 *============================================================================*/

/*----------------------------------------------------------------------------*/
/*!
 * \brief Calculation of the adhesion force of the particles lying on a
 *        monolayer deposit whose adhesion force is not known yet.
 *
 * With the cell-wise integration (cell_wise_integ = 1), particles injected
 * during the current time step are integrated over the whole time step, so
 * that a particle injected in the deposited state goes through the
 * resuspension tests of the near-wall sub-model before
 * cs_lagr_resuspension, called after the trajectory step, has computed its
 * adhesion force. This function computes this force before the trajectory
 * step, as cs_lagr_resuspension would do for a particle that has just
 * deposited (the deprecated integration scheme does not integrate the
 * particles in their injection time step).
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_resuspension_init_deposited(void)
{
  cs_lagr_particle_set_t& p_set = cs_lagr_get_particle_set_ref();

  const cs_lagr_boundary_interactions_t *lag_bi
    = cs_glob_lagr_boundary_interactions;
  const cs_lnum_t n_faces = cs_glob_mesh->n_b_faces;
  const cs_lagr_extra_module_t *extra = cs_glob_lagr_extra_module;
  const cs_real_t diam_mean = cs_glob_lagr_clogging_model->diam_mean;

  cs_real_t xmtk = 0;
  if (cs_glob_thermal_model->temperature_scale == CS_TEMPERATURE_SCALE_CELSIUS)
    xmtk = cs_physical_constants_celsius_to_kelvin;

  for (cs_lnum_t p_id = 0; p_id < p_set.n_particles; p_id++) {

    cs_lnum_t face_id = p_set.attr_lnum(p_id, CS_LAGR_NEIGHBOR_FACE_ID);

    if (   face_id < 0
        || !p_set.flag(p_id, CS_LAGR_PART_DEPOSITED)
        || p_set.attr_real(p_id, CS_LAGR_ADHESION_FORCE) > 0.)
      continue;

    /* Same condition as the monolayer branch of cs_lagr_resuspension
       (the multilayer branch computes the adhesion in the near-wall
       sub-model) */
    if (   cs_glob_lagr_model->clogging == 1)
      if (bound_stat[face_id + n_faces * lag_bi->ihdepm] >= diam_mean)
        continue;

    cs_lnum_t iel = p_set.attr_lnum(p_id, CS_LAGR_CELL_ID);

    cs_real_t temp;
    if (extra->temperature != nullptr)
      temp = extra->temperature->val[iel] + xmtk;
    else
      temp = cs_glob_fluid_properties->t0 + xmtk;

    cs_random_stream_t rs_buf;
    cs_random_stream_t *rs = _resusp_random_stream(&rs_buf, p_id,
                                                   0x4c616749u);

    cs_real_t adhesion_energ;
    cs_lagr_adh(rs, p_id, temp, &adhesion_energ);

  }
}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Calculation of the particle resuspension
 */
/*----------------------------------------------------------------------------*/

void
cs_lagr_resuspension(void)
{
  CS_PROFILE_FUNC_RANGE();

  cs_lagr_particle_set_t& p_set = cs_lagr_get_particle_set_ref();

  cs_lagr_boundary_interactions_t *lag_bi = cs_glob_lagr_boundary_interactions;
  const cs_mesh_t  *mesh = cs_glob_mesh;
  const cs_mesh_quantities_t  *fvq = cs_glob_mesh_quantities;

  cs_lnum_t n_faces = mesh->n_b_faces;

  cs_lagr_extra_module_t *extra_i = cs_glob_lagr_extra_module;
  cs_lagr_extra_module_t *extra = extra_i;

  const cs_real_t *restrict i_face_surf = fvq->i_face_surf;
  const cs_nreal_3_t *restrict i_face_u_normal = fvq->i_face_u_normal;
  const cs_nreal_3_t *restrict b_face_u_normal = fvq->b_face_u_normal;

  cs_lagr_event_set_t  *events = nullptr;

  if (cs_lagr_stat_is_active(CS_LAGR_STAT_GROUP_TRACKING_EVENT)) {
    events = cs_lagr_event_set_boundary_interaction();
    /* Event set "expected" size: n boundary faces*2 */
    cs_lnum_t events_min_size = mesh->n_b_faces * 2;
    if (events->n_events_max < events_min_size)
      cs_lagr_event_set_resize(events, events_min_size);
  }

  /* ================================================================  */
  /* 1.    Resuspension sub model   */
  /* ================================================================  */

  cs_lnum_t test_colli;
  cs_real_t adhesion_energ;

  cs_real_t xmtk = 0;
  if (cs_glob_thermal_model->temperature_scale == CS_TEMPERATURE_SCALE_CELSIUS)
    xmtk = cs_physical_constants_celsius_to_kelvin;

  for (cs_lnum_t p_id = 0; p_id < p_set.n_particles; p_id++) {

    cs_random_stream_t rs_buf;
    cs_random_stream_t *rs = _resusp_random_stream(&rs_buf, p_id,
                                                   0x4c616752u);

    cs_lnum_t face_id = p_set.attr_lnum(p_id, CS_LAGR_NEIGHBOR_FACE_ID);
    cs_real_t p_mass = p_set.attr_real(p_id, CS_LAGR_MASS);
    cs_real_t p_stat_weight = p_set.attr_real(p_id, CS_LAGR_STAT_WEIGHT);
    cs_real_t p_diam = p_set.attr_real(p_id, CS_LAGR_DIAMETER);

    cs_real_t *part_vel = p_set.attr_real_ptr(p_id, CS_LAGR_VELOCITY);
    cs_real_t *prev_part_vel
      = p_set.attr_n_get_ptr<cs_real_t>(p_id, 1, CS_LAGR_VELOCITY);

    test_colli = 0;

    cs_lnum_t iel = p_set.attr_lnum(p_id, CS_LAGR_CELL_ID);

    cs_real_t temp;

    if (extra->temperature != nullptr) {
      temp = extra->temperature->val[iel] + xmtk;
    }
    else
      temp = cs_glob_fluid_properties->t0 + xmtk;

    cs_lnum_t flag = p_set.attr_lnum(p_id, CS_LAGR_P_FLAG);
    cs_real_t diam_mean = cs_glob_lagr_clogging_model->diam_mean;

    /* Treatment of internal deposition and user imposed motion */
    if ((flag & CS_LAGR_PART_IMPOSED_MOTION) && face_id > -1) {

      /* Reorient the face so that it is the outwarding normal */
      int reorient_face = 1;
      if (iel == mesh->i_face_cells[face_id][1])
        reorient_face = -1;

      /* Adhesion forces not implemented */

      /* Gravity forces */
      cs_real_3_t gravity = {cs_glob_physical_constants->gravity[0],
        cs_glob_physical_constants->gravity[1],
        cs_glob_physical_constants->gravity[2]};

      cs_real_t fgrav
        =   p_mass * reorient_face * i_face_surf[face_id]
          * cs_math_3_dot_product(gravity, i_face_u_normal[face_id]);

      /* Forces due to pressure difference */
      cs_lnum_t c_id1 = mesh->i_face_cells[face_id][0];
      cs_lnum_t c_id2 = mesh->i_face_cells[face_id][1];

      if (iel == c_id2) {
        c_id2 = c_id1;
        c_id1 = iel;
      }

      /* Warning: dynamic pressure, FIXME for iphydr = 1 */
      cs_real_t press_out = cs_glob_lagr_extra_module->pressure->val[c_id1];
      cs_real_t press_in = cs_glob_lagr_extra_module->pressure->val[c_id2];

      cs_real_t fpres =   (press_out - press_in)
                        * cs_math_pi * cs_math_pow2(p_diam) * 0.25
                        * p_set.attr_real(p_id, CS_LAGR_FOULING_INDEX);

      /* Resuspension criterion: Fgrav + Fpres < 0 */
      if ((fgrav + fpres) < 0.) {
        p_set.unset_flag(p_id, CS_LAGR_PART_DEPOSITION_FLAGS);
        /* TODO: impose particle velocity? Do some stats? */
      }
    }

    /* Monolayer resuspension model */
    if ((    cs_glob_lagr_model->clogging == 0 && face_id > -1)
         || (   cs_glob_lagr_model->clogging == 1 && face_id > -1
             && bound_stat[face_id + n_faces * lag_bi->ihdepm] < diam_mean)) {

      /* Diameter of the particle-surface contact area (Henry & Minier,
         J. Aerosol Sci. 77, 2014, Sec. 3): the asperities in contact with
         the particle, hence its adhesion force and moment, only change when
         the particle has moved by about this distance */
      const cs_real_t rayasp = cs_glob_lagr_reentrained_model->rayasp;
      const cs_real_t d_cont = 2.0 * sqrt((p_diam + rayasp) * rayasp);

      /* Computation of mean number of rocking events (denoted n_orck_mean)
       * on large-scale asperities over the distance d_cont (rocking_model = 1,
       * Henry & Minier 2014, Eq. 34):
       * n_mean_rock = rho_asg S_disp, with
         - R_cont,asg = sqrt(R_asg (R_asg + 2 R_part)) the radius of the
           contact area with a large-scale asperity,
         - S_cont,asg = pi R_cont,asg^2 and D_cont,asg = 2 R_cont,asg,
         - S_disp = S_cont,asg d_cont / D_cont,asg the surface swept by the
           particle over the distance d_cont,
         - rho_asg = 1 / espasg^2 the surface density of large-scale
           asperities */

      cs_real_t n_mean_rock = 0.;

      if (   cs_glob_lagr_reentrained_model->rocking_model == 1
          && cs_glob_lagr_reentrained_model->espasg > 0.) {

         const cs_real_t rayasg = cs_glob_lagr_reentrained_model->rayasg;
         const cs_real_t espasg = cs_glob_lagr_reentrained_model->espasg;

        /* R_cont,asg */
        const cs_real_t rayasg_cont = sqrt(rayasg * (rayasg + p_diam));

        /* S_cont,asg */
        const cs_real_t surfasg_cont
          = cs_math_pi * cs_math_pow2(rayasg_cont);

        /* S_disp */
        const cs_real_t surf_disp
          = surfasg_cont * d_cont / (2.0 * rayasg_cont);

        /* Number of large-scale asperities per unit surface */
        const cs_real_t rho_asg = 1.0 / cs_math_pow2(espasg);

        /* Poisson mean of N_rock */
        n_mean_rock = rho_asg * surf_disp;
      }

      if (flag & CS_LAGR_PART_DEPOSITED) {

        /* The particle has just deposited: the adhesion force is calculated.
           A particle at rest (deposited, or stopped after rolling) keeps its
           adhesion force, since its contact area does not change */
        if (p_set.attr_real(p_id, CS_LAGR_ADHESION_FORCE) <= 0.)
          cs_lagr_adh(rs, p_id, temp, &adhesion_energ);

      }
      else if (flag & CS_LAGR_PART_ROLLING) {

        /* The particle is rolling: the adhesion force is calculated again
           each time the particle has moved by the contact area diameter */

        cs_real_t disp_norm = p_set.attr_real(p_id, CS_LAGR_DISPLACEMENT_NORM);
        cs_lnum_t n_renew = (cs_lnum_t)(disp_norm / d_cont);

        if (n_renew > 0)
          p_set.attr_real(p_id, CS_LAGR_DISPLACEMENT_NORM)
            = disp_norm - n_renew * d_cont;

        for (cs_lnum_t ii = 0;
             ii < n_renew && p_set.flag(p_id, CS_LAGR_PART_ROLLING);
             ii++) {

          bool rocking = false;

          if (cs_glob_lagr_reentrained_model->rocking_model == 1) {

            /* Henry & Minier (2014), Sec. 3.4: number of large-scale
               asperities hit over the distance d_cont (Poisson law) */
            cs_lagr_adh(rs, p_id, temp, &adhesion_energ);

            int n_rock = 0;
            if (n_mean_rock > 0.)
              cs_random_poisson(rs, 1, n_mean_rock, &n_rock);
            rocking = (n_rock > 0);

          }
          else {

            /* If the number of large-scale asperities is null,
               the particle is marked for a possible collision */
            const cs_lnum_t n_large
              = p_set.attr_lnum(p_id, CS_LAGR_N_LARGE_ASPERITIES);
            test_colli = (n_large == 0) ? 1 : 0;

            cs_lagr_adh(rs, p_id, temp, &adhesion_energ);

            rocking = (   test_colli == 1
                       && p_set.attr_lnum(p_id,
                                          CS_LAGR_N_LARGE_ASPERITIES) > 0);

          }

          if (rocking) {

            cs_real_t kinetic_energy
              =  0.5 * p_mass * cs_math_3_dot_product(part_vel, part_vel);

            if (kinetic_energy > adhesion_energ) {

              /* The particle is resuspended with an angle
                 (determined using the large-scale asperity radius) */

              p_set.unset_flag(p_id, CS_LAGR_PART_DEPOSITION_FLAGS);
              p_set.attr_real(p_id, CS_LAGR_ADHESION_FORCE) = 0.0;
              p_set.attr_real(p_id, CS_LAGR_ADHESION_TORQUE) = 0.0;
              p_set.attr_lnum(p_id, CS_LAGR_N_LARGE_ASPERITIES) = 0;
              p_set.attr_lnum(p_id, CS_LAGR_N_SMALL_ASPERITIES) = 0;
              p_set.attr_real(p_id, CS_LAGR_DISPLACEMENT_NORM) = 0.0;

              cs_real_t norm_velocity = cs_math_3_norm(part_vel);

              cs_real_t norm_reent = sqrt((kinetic_energy-adhesion_energ)
                                          *2.0/p_mass);
              cs_real_t angle_reent =
                acos(p_diam * 0.5 /
                     (p_diam * 0.5 + cs_glob_lagr_reentrained_model->rayasg));

              for (cs_lnum_t id = 0; id < 3; id++) {
                part_vel[id] *= norm_reent / norm_velocity * cos(angle_reent);
                part_vel[id] -=   norm_reent * sin(angle_reent)
                                * b_face_u_normal[face_id][id];
              }

              /* Update of the number and weight of resuspended particles */
              p_set.n_part_resusp += 1;
              p_set.weight_resusp += p_stat_weight;

              _update_resuspension_balance(p_set, p_id, face_id);

              if (events != nullptr)
                _add_resuspension_event(events,
                                        &p_set,
                                        p_id,
                                        face_id,
                                        part_vel);

            }

          }

        }

      }
    } /* Enf of monolayer resuspension */
    else if (    cs_glob_lagr_model->clogging == 1
             && bound_stat[face_id + n_faces * lag_bi->ihdepm] >= diam_mean) {

      /* Treatment of multilayer resuspension */

      if (flag == CS_LAGR_PART_DEPOSITED)
        /* The particle has just deposited     */
        /* The adhesion force is calculated    */
        cs_lagr_adh(rs, p_id, temp, &adhesion_energ);

      else if (flag == CS_LAGR_PART_ROLLING) {

        /* The cluster is rolling   */

        cs_real_t norm_face = cs_glob_mesh_quantities->b_face_surf[face_id];

        /*  Mean distance between protruding clusters */
        cs_real_t cluster_spacing;
        if (bound_stat[face_id + n_faces * lag_bi->inclg] <= 0)
          cluster_spacing = sqrt(norm_face);

        else
          cluster_spacing = sqrt( 2.0 * norm_face /
                                  bound_stat[face_id + n_faces * lag_bi->inclg] );

        cs_real_t disp_norm = p_set.attr_real(p_id,
                                              CS_LAGR_DISPLACEMENT_NORM);

        cs_lnum_t ndiam = (cs_lnum_t)(disp_norm / cluster_spacing);

        /* The distance travelled since the last rocking test is kept
           below cluster_spacing (as for monolayer resuspension) */
        if (ndiam > 0)
          p_set.attr_real(p_id, CS_LAGR_DISPLACEMENT_NORM)
            = disp_norm - ndiam * cluster_spacing;

        cs_lnum_t ii = 1;
        while (   ii <= ndiam
               && (p_set.flag(p_id, CS_LAGR_PART_ROLLING))) {

          /* Reconstruct an estimate of the kinetic energy   */
          /* at the current sub-time-step assuming a linear variation  */

          cs_real_t kinetic_energy_prev = 0.5 * p_mass
            * cs_math_3_square_norm(prev_part_vel);
          cs_real_t kinetic_energy_cur = 0.5 * p_mass
            * cs_math_3_square_norm(part_vel);

          cs_real_t kinetic_energy = kinetic_energy_prev
            + (cs_real_t)ii / ndiam * (kinetic_energy_cur - kinetic_energy_prev);

          /* Adhesion energy upon rocking */

          cs_real_t adhes_energ, adhes_force, adhes_torque;
          cs_lagr_adh_pp(p_diam, temp, &adhes_energ, &adhes_force);
          /* Average number of contact in a cluster */
          cs_real_t ncont_pp = pow(p_diam/diam_mean, 2);

          int ncont = 1;

          if (ncont_pp > 600.0) {
            cs_real_t rtmp;
            cs_random_normal(rs, 1, &rtmp);
            ncont = (int)ncont_pp + sqrt(ncont_pp) * rtmp;
          }
          else {
            cs_random_poisson(rs, 1, ncont_pp, &ncont);
          }
          ncont = cs::max(1, ncont);
          p_set.attr_lnum(p_id, CS_LAGR_N_SMALL_ASPERITIES) = ncont;

          adhes_energ *= ncont;
          adhes_force *= ncont ;
          p_set.attr_real(p_id, CS_LAGR_ADHESION_FORCE) = adhes_force;

          adhes_torque = adhes_force * p_diam * 0.5;
          p_set.attr_real(p_id, CS_LAGR_ADHESION_TORQUE) = adhes_torque;

          if (kinetic_energy > adhes_energ) {

            /* The particle is resuspended    */
            /* and its kinetic energy is totally converted   */
            /* along the wall-normal distance */
            p_set.unset_flag(p_id, CS_LAGR_PART_DEPOSITION_FLAGS);
            p_set.attr_real(p_id, CS_LAGR_ADHESION_FORCE) = 0.0;
            p_set.attr_real(p_id, CS_LAGR_ADHESION_TORQUE) = 0.0;
            p_set.attr_lnum(p_id, CS_LAGR_N_LARGE_ASPERITIES) = 0;
            p_set.attr_lnum(p_id, CS_LAGR_N_SMALL_ASPERITIES) = 0;
            p_set.attr_real(p_id, CS_LAGR_DISPLACEMENT_NORM) = 0.0;

            cs_real_t norm_velocity = cs_math_3_norm(part_vel);

            cs_real_t norm_reent = sqrt((kinetic_energy-adhes_energ)
                                        *2.0/p_mass);
            cs_real_t angle_reent =
              acos(p_diam * 0.5 /
                   (p_diam * 0.5 + cs_glob_lagr_reentrained_model->rayasg));

            for (cs_lnum_t id = 0; id < 3; id++) {
              part_vel[id] *= norm_reent / norm_velocity * cos(angle_reent);
              part_vel[id] -= norm_reent * sin(angle_reent)
                * cs_glob_mesh_quantities->b_face_u_normal[face_id][id];
            }

            /* Update of the number and weight of resuspended particles     */
            p_set.n_part_resusp += 1;
            p_set.weight_resusp += p_stat_weight;

            _update_resuspension_balance(p_set, p_id, face_id);

            if (events != nullptr)
              _add_resuspension_event(events,
                                      &p_set,
                                      p_id,
                                      face_id,
                                      part_vel);

          }

          ii++;

        }

      }

    } /* End of multilayer resuspension */

  }
}

/*----------------------------------------------------------------------------*/
