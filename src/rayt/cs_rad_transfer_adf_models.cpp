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

#include "bft/bft_error.h"
#include "bft/bft_printf.h"

#include "base/cs_log.h"
#include "base/cs_mem.h"
#include "mesh/cs_mesh.h"
#include "mesh/cs_mesh_quantities.h"
#include "base/cs_parall.h"
#include "base/cs_parameters.h"
#include "alge/cs_sles.h"
#include "alge/cs_sles_it.h"
#include "base/cs_thermal_model.h"
#include "base/cs_physical_constants.h"

#include "rayt/cs_rad_transfer.h"

/*----------------------------------------------------------------------------
 *  Header for the current file
 *----------------------------------------------------------------------------*/

#include "rayt/cs_rad_transfer_adf_models.h"

/*=============================================================================
 * Additional Doxygen documentation
 *============================================================================*/

/* \file cs_rad_transfer_adf_models.cpp */

/*! \cond DOXYGEN_SHOULD_SKIP_THIS */

/*=============================================================================
 * Local static variables
 *============================================================================*/

/* Common statics */
static int  ntsto = 0;
static int  ipass = 0;
static cs_array<cs_real_t> tsto;
static cs_array_3d<cs_real_t> asto;
static cs_array_3d<cs_real_t> ksto2;

/* ADF08 model specifics */
static int        nysto = 0;
static cs_array<cs_real_t> ysto;

/* ADF50 model specifics */
static int        nxh2osto = 0;
static cs_array<cs_real_t> xh2osto;
static cs_array_2d<cs_real_t> ksto1;

/* MMADFS specifics */
static int  nrsto = 0;
static cs_array<cs_real_t> rsto;
static cs_array_2d<cs_real_t> mmadfs_ksto1;
static cs_array_2d<cs_real_t> mmadfs_ksto2;
static cs_array_3d<cs_real_t> avsto;
static cs_array_3d<cs_real_t> adsto;
static cs_array_4d<cs_real_t> awsto;

static std::string adf_file_str;

/*----------------------------------------------------------------------------*/
/*!
 * \brief Convert a line of values in a file into an array of cs_real_t and
 *         returns the number of values read
 *
 * Parameters
 * \param[in]  radfile     pointer to file for reading values
 * \param[in]  values      array for values storage
 * \param[in]  nvalues     number of values read
 */
/*----------------------------------------------------------------------------*/

static inline void
_line_to_array(FILE      *radfile,
               cs_real_t  values[],
               int       *nvalues)
{
  char line[256];
  fgets(line, 256, radfile);
  int index = 0;

  /* now read all info along the line */
  while (strlen(line) > 1) {
    char temp[256];
    /* store next value in string format */
    sscanf(line, "%s", temp);
    /* read and convert to double precision */
    sscanf(temp, "%lf", &(values[index]));
    /* increase index in array */
    index++;

    int l = strlen(temp);
    int i = 0;
    while (line[i] == ' ')
      i++;
    snprintf(temp, 256, "%s", &line[l+i]);
    strcpy(line, temp);
  }

  *nvalues = index;
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Private function to read lines in MMADFS data file
 *
 * \param[] values[]
 * \param[] nvalues
 * \param[] line
 */
/*--------------------------------------------------------------------------*/

static inline void
_line_to_array_mmadfs
(
  char       *line,     /*!<[in] line to parse */
  cs_real_t   values[], /*!<[in,out] array for values storage */
  int        *nvalues   /*!<[in] number of values read */
)
{

  char *ptr = line;
  char *endptr;
  int index = 0;
  while (index <= 256) {
    cs_real_t val = strtod(ptr, &endptr);
    if (ptr == endptr){
      break;
    }
    values[index++] = val;
    ptr = endptr;
    if (index == 256){
      bft_printf(line);
      bft_printf("BOUCLE INFINIE");
    }
  }
  *nvalues = index;
}

/*! (DOXYGEN_SHOULD_SKIP_THIS) \endcond */

/*=============================================================================
 * Public function definitions
 *============================================================================*/

/*--------------------------------------------------------------------------*/
/*!
 * \brief set MMADFS data file
 */
/*--------------------------------------------------------------------------*/

void
cs_rad_transfer_set_mmadfs_file
(
  const std::string& file_name
)
{
  adf_file_str = file_name;
}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Determine the radiation coefficients of the MMADFS (multiphase ADF)
 *        model, as well as the corresponding weights.
 */
/*--------------------------------------------------------------------------*/

void
cs_rad_transfer_mmadfs
(
  const cs_real_t  tvloc[], /*!<[in] Vapor temperature */
  const cs_real_t  tdloc[], /*!<[in] Droplets temperature */
  const cs_real_t  rdloc[], /*!<[in] Droplets diameter */
  const cs_real_t  fdloc[], /*!<[in] Droplets fraction */
  cs_real_t        kvloc[], /*!<[in] Radiation coefficients of the different
                                     vapor gases. */
  cs_real_t        kdloc[], /*!<[in] Radiation coefficients of the different
                                     droplets gases */
  cs_real_t        avloc[], /*!<[in] weights of the different vapor gases in
                                     cells */
  cs_real_t        adloc[], /*!<[in] weights of the different droplets gases
                                     in cells */
  cs_real_t        awloc[]  /*!<[in] weights of the different gases at boundaries */
)
{
  /* droplets temperature is currently neglected (since < 100°C) but could
   * be taken into account in a future version of the tables.
   */
  CS_UNUSED(tdloc);

  cs_lnum_t nfabor = cs_glob_mesh->n_b_faces;
  cs_lnum_t ncells = cs_glob_mesh->n_cells;

  int nwsgg = cs_glob_rad_transfer_params->nwsgg;

  /* if fdloc == nullprt alors nwsgg = 10*/

  cs_real_t  tkelvi = 273.15;

  cs_real_t  rt, rx;

  /* Memory allocation and initialization */

  cs_span<cs_real_t> tpaadf;
  cs_array<cs_real_t> _tpaadf;

  cs_field_t *f_b_temp = cs_field(cs::rad::get_b_temp_id());

  if (cs_glob_thermal_model->temperature_scale == CS_TEMPERATURE_SCALE_CELSIUS) {

    _tpaadf = cs_array<cs_real_t>(nfabor);
    tpaadf = _tpaadf.view_1d();

    auto cpro_t_b = f_b_temp->get_val_s();

    for (cs_lnum_t ifac = 0; ifac < nfabor; ifac++)
      tpaadf[ifac] = cpro_t_b[ifac] + tkelvi;
  }
  else
    tpaadf = f_b_temp->get_val_s();

  /* Absorption coefficient of gas mix (m-1)
     --------------------------------------- */

  ipass++;

  /* The ADF data base is read only once during the very first iteration */

  if (ipass == 1) {

    FILE *radfile = nullptr;

    if (!adf_file_str.empty()) {
      radfile = fopen(adf_file_str.c_str(), "r");
    }
    else {
      // Default value
      const char *pathdatadir = cs_base_get_pkgdatadir();
      char filepath[256];
      snprintf(filepath, 256, "%s/data/thch/Table_saturne_MMADFS.dat", pathdatadir);
      radfile = fopen(pathdatadir, "r");
    }

    char line[256];
    fgets(line, 256, radfile);
    fgets(line, 256, radfile);
    fgets(line, 256, radfile);
    fgets(line, 256, radfile);
    cs_real_t tempn[2];
    int nvalues;
    _line_to_array_mmadfs(line, tempn, &nvalues);
    ntsto = int(tempn[0]);
    nrsto = int(tempn[1]);

    /* Number of tabulated gas phase temperatures */
    tsto = cs_array<cs_real_t>(ntsto);

    fgets(line, 256, radfile);

    /* Tabulated gas phase temperatures    */

    cs_array<cs_real_t> temp(ntsto);
    cs_array<cs_real_t> temp2(nrsto);

    fgets(line, 256, radfile);
    _line_to_array_mmadfs(line, temp, &nvalues);
    for (int i = 0; i < nvalues; i++) {
      tsto[i] = temp[i];
    }

    rsto = cs_array<cs_real_t>(nrsto);

    fgets(line, 256, radfile);
    /* Tabulated ratios ph2o/pco2     */
    fgets(line, 256, radfile);
    _line_to_array_mmadfs(line, temp2, &nvalues);
    for (int i = 0; i < nvalues; i++) {
      rsto[i] = temp2[i];
    }

    fgets(line, 256, radfile);

    /* Reference temperature */
    cs_real_t tempref;

    _line_to_array_mmadfs(line, &tempref, &nvalues);
    fgets(line, 256, radfile);
    avsto = cs_array_3d<cs_real_t>(nrsto, ntsto, nwsgg);
    adsto = cs_array_3d<cs_real_t>(nrsto, ntsto, nwsgg);
    awsto = cs_array_4d<cs_real_t>(nrsto, ntsto, ntsto, nwsgg);

    //CK ?? PK ntsto au carré ?
    mmadfs_ksto1 = cs_array_2d<cs_real_t>(ntsto, nwsgg);
    mmadfs_ksto2 = cs_array_2d<cs_real_t>(nrsto, nwsgg);


    /*    READING THE PARAMETERS */
    fgets(line, 256, radfile);
    for (int i = 0; i < nwsgg; i++) {
      // Read gaz header
      fgets(line, 256, radfile);

      // kg
      fgets(line, 256, radfile);
      _line_to_array_mmadfs(line, temp, &nvalues);
      for (int k = 0; k < ntsto; k++){
        mmadfs_ksto1(k, i) = temp[k];
      }

      // kd
      fgets(line, 256, radfile);
      _line_to_array_mmadfs(line, temp2, &nvalues);
      for (int k = 0; k < nrsto; k++){
        mmadfs_ksto2(k, i) = temp2[k];
      }

      // aijg
      for (int j = 0; j < nrsto; j++){
        fgets(line, 256, radfile);
        _line_to_array_mmadfs(line, temp, &nvalues);
        for (int k = 0; k < ntsto; k++){
          avsto(j, k, i) = temp[k];
        }
      }

      // aijw
      for (int jr = 0; jr < nrsto; jr++){
        for (int jt = 0; jt < ntsto; jt++){
          fgets(line, 256, radfile);
          _line_to_array_mmadfs(line, temp, &nvalues);
          for (int k = 0; k < ntsto; k++){
            awsto(jr, jt, k, i) = temp[k];
          }
        }
      }

      // aijd
      for (int j = 0; j < nrsto; j++){
        fgets(line, 256, radfile);
        _line_to_array_mmadfs(line, temp, &nvalues);
        for (int k = 0; k < ntsto; k++){
          adsto(j, k, i) = temp[k];
        }
      }
    }
    fclose(radfile);
  }

  int it, ix, l;

  for (cs_lnum_t iel = 0; iel < ncells; iel++) {

    /* Interpolation temperature */
    if (tvloc[iel] <= tsto[0]) {
      rt = 0.0;
      it = 0;
    }
    else if (tvloc[iel] >= tsto[ntsto - 1]) {
      rt = 1.0;
      it = ntsto - 2;
    }
    else {
      l = 0;
      while (tvloc[iel] > tsto[l])
        l++;
      it = l - 1;
      rt = (tvloc[iel] - tsto[it]) / (tsto[it + 1] - tsto[it]);
    }

    /* Interpolation H2O-molefraction */
    const cs_real_t drop_rad = 0.5*rdloc[iel];
    if (drop_rad <= rsto[0]) {
      rx = 0.0;
      ix = 0;
    }
    else if (drop_rad >= rsto[nrsto - 1]) {
      rx = 1.0;
      ix = nrsto - 2;
    }
    else {
      l = 0;
      while (drop_rad > rsto[l])
        l++;
      ix = l - 1;
      rx = (drop_rad - rsto[ix]) / (rsto[ix + 1] - rsto[ix]);
    }

    /* Absortion Coefficient */
    for (int i = 0; i < nwsgg; i++) {
      cs_real_t kvloct = mmadfs_ksto1(it, i)
                       + rt * ( mmadfs_ksto1(it + 1, i) - mmadfs_ksto1(it, i));
      cs_real_t kdloct = mmadfs_ksto2(ix, i)
                       + rx * (mmadfs_ksto2(ix + 1, i) - mmadfs_ksto2(ix, i));
      avloc[iel + i * ncells] = (1.0 - rt) * (1.0 - rx)
                              * avsto(ix, it, i)
                              +  (1.0 - rt) * rx
                              * avsto(ix+1, it, i)
                              +  rt * (1.0 - rx)
                              * avsto(ix, it+1, i)
                              +  rt * rx
                              * avsto(ix+1, it+1, i);
      adloc[iel + i * ncells] = (1.0 - rt) * (1.0 - rx)
                              * adsto(ix, it, i)
                              +  (1.0 - rt) * rx
                              * adsto(ix+1, it, i)
                              +  rt * (1.0 - rx)
                              * adsto(ix, it+1, i)
                              +  rt * rx
                              * adsto(ix+1, it+1, i);

      kvloc[iel + i * ncells] =  kvloct;
      kdloc[iel + i * ncells] =  kdloct * fdloc[iel] * 0.75;
    }

  }

  for (cs_lnum_t ifac = 0; ifac < nfabor; ifac++) {
    cs_lnum_t iel = cs_glob_mesh->b_face_cells[ifac];

    /* Interpolation temperature */
    int itw;
    cs_real_t rtw;
    if (tpaadf[ifac] <= tsto[0]) {
      rtw = 0.0;
      itw = 0;
    }
    else if (tpaadf[ifac] >= tsto[ntsto - 1]) {
      rtw = 1.0;
      itw = ntsto - 2;
    }
    else {
      l = 0;
      while (tpaadf[ifac] > tsto[l])
        l++;
      itw = l - 1;
      rtw = (tpaadf[ifac] - tsto[itw]) / (tsto[itw + 1] - tsto[itw]);
    }

    /* Interpolation temperature */
    if (tvloc[iel] <= tsto[0]) {
      rt = 0.0;
      it = 0;
    }
    else if (tvloc[iel] >= tsto[ntsto - 1]) {
      rt = 1.0;
      it = ntsto - 2;
    }
    else {
      l = 0;
      while (tvloc[iel] > tsto[l])
        l++;
      it = l - 1;
      rt = (tvloc[iel] - tsto[it]) / (tsto[it + 1] - tsto[it]);
    }

    /* Interpolation H2O-molefraction */
    const cs_real_t drop_rad = 0.5*rdloc[iel];
    if (drop_rad <= rsto[0]) {
      rx = 0.0;
      ix = 0;
    }
    else if (drop_rad >= rsto[nrsto - 1]) {
      rx = 1.0;
      ix = nrsto - 2;
    }
    else {
      l = 0;
      while (drop_rad > rsto[l])
        l++;
      ix = l - 1;
      rx = (drop_rad - rsto[ix]) / (rsto[ix + 1] - rsto[ix]);
    }

    for (int i = 0; i < nwsgg; i++) {
      awloc[ifac + i * nfabor] = (1.0 - rt) * (1.0 - rx) * (1.0 - rtw)
                                * awsto(ix, itw, it, i)
                               +  (1.0 - rt) * rx * (1.0 - rtw)
                                * awsto(ix+1, itw, it, i)
                               +  rt * (1.0 - rx) * (1.0 - rtw)
                                * awsto(ix, itw, it+1, i)
                               +  rt * rx * (1.0 - rtw)
                                * awsto(ix+1, itw, it+1, i)
                               + (1.0 - rt) * (1.0 - rx) * rtw
                                * awsto(ix, itw+1, it, i)
                               +  (1.0 - rt) * rx * rtw
                                * awsto(ix+1, itw+1, it, i)
                               +  rt * (1.0 - rx) * rtw
                                * awsto(ix, itw+1, it+1, i)
                               +  rt * rx * rtw
                                * awsto(ix+1, itw+1, it+1, i);
    }
  }

}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Determine the radiation coefficients of the ADF 08 model
 *        as well as the corresponding weights.
 *
 * \param[in]     pco2       CO2 volume fraction
 * \param[in]     ph2o       H2O volume fraction
 * \param[in]     teloc      gas temperature
 * \param[out]    kloc       radiation coefficient of the i different gases
 * \param[out]    aloc       weights of the i different gases in cells
 * \param[out]    alocb      weights of the i different gases at boundaries
 */
/*----------------------------------------------------------------------------*/

void
cs_rad_transfer_adf08
(
  const cs_real_t  pco2[],
  const cs_real_t  ph2o[],
  const cs_real_t  teloc[],
  cs_span_2d<cs_real_t>& kloc,
  cs_span_2d<cs_real_t>& aloc,
  cs_span_2d<cs_real_t>& alocb
)
{
  cs_lnum_t nfabor = cs_glob_mesh->n_b_faces;
  cs_lnum_t ncells = cs_glob_mesh->n_cells;

  int nwsgg = cs_glob_rad_transfer_params->nwsgg;
  cs_real_t  tkelvi = 273.15;

  cs_real_t  tref, xh2oref, rt, rx;

  /* Memory allocation and initialization */

  cs_field_t *f_b_temp = cs_field(cs::rad::get_b_temp_id());

  cs_array<cs_real_t> tpaadf;
  cs_array<cs_real_t> y(cs_glob_mesh->n_cells_with_ghosts);

  if (cs_glob_thermal_model->temperature_scale == CS_TEMPERATURE_SCALE_CELSIUS) {

    tpaadf.reshape(nfabor);
    for (cs_lnum_t ifac = 0; ifac < nfabor; ifac++)
      tpaadf[ifac] = f_b_temp->val[ifac] + tkelvi;

  }
  else
    tpaadf = cs_array<cs_real_t>(f_b_temp->val, nfabor);

  /* Absorption coefficient of gas mix (m-1)
     --------------------------------------- */

  ipass++;

  /* The ADF data base is read only once during the very first iteration */

  if (ipass == 1) {

    const char *pathdatadir = cs_base_get_pkgdatadir();
    char filepath[256];
    snprintf(filepath, 256, "%s/data/thch/dp_radiat_ADF8", pathdatadir);
    FILE *radfile = fopen(filepath, "r");

    char line[256];
    fgets(line, 256, radfile);
    fgets(line, 256, radfile);
    fgets(line, 256, radfile);
    fscanf(radfile, "%d", &ntsto);

    /* Number of tabulated gas phase temperatures    */
    tsto = cs_array<cs_real_t>(ntsto);

    fgets(line, 256, radfile);
    fgets(line, 256, radfile);
    /* Tabulated gas phase temperatures    */
    int itsto = 0;
    while (itsto < ntsto - 1) {
      cs_real_t temp[20] = {0.};
      int nvalues;
      _line_to_array(radfile, temp, &nvalues);
      for (int i = 0; i < nvalues; i++) {
        tsto[itsto] = temp[i];
        itsto++;
      }
    }

    fgets(line, 256, radfile);

    /* Number of tabulated ratios ph2o/pco2     */
    fscanf(radfile, "%d", &nysto);

    ysto = cs_array<cs_real_t>(nysto);

    fgets(line, 256, radfile);
    fgets(line, 256, radfile);
    /* Tabulated ratios ph2o/pco2     */
    int iysto = 0;
    while (iysto < nysto - 1) {
      cs_real_t temp[20] = {0.};
      int nvalues;
      _line_to_array(radfile, temp, &nvalues);
      for (int i = 0; i < nvalues; i++) {
        ysto[iysto] = temp[i];
        iysto++;
      }
    }

    fgets(line, 256, radfile);

    /* Reference temperature and h2o volume fraction */
    fscanf(radfile, "%lf %lf", &tref, &xh2oref);
    fgets(line, 256, radfile);

    asto  = cs_array_3d<cs_real_t>(ntsto, nysto, nwsgg);
    ksto2 = cs_array_3d<cs_real_t>(ntsto, nysto, nwsgg);

    /*    READING THE PARAMETERS */
    fgets(line, 256, radfile);
    for (int i = 0; i < nwsgg; i++) {

      fgets(line, 256, radfile);

      for (int j = 0; j < ntsto; j++) {
        cs_array_2d<cs_real_t>temp(2, nysto);
        int nvalues;
        _line_to_array(radfile, temp, &nvalues);
        assert(nvalues == nysto * 2);
        for (int k = 0; k < nysto; k++) {
          ksto2(j, k, i) = temp(0, k);
          /* ksto2(i,k,j): Radiation coefficient of the i-th grey gas, */
          /*               the k-th ratio of ph2o/pco2, and */
          /*               the j-th tabulated temperature   */
          asto(j, k, i) = temp(1, k);
          /* asto2(i,k,j): Weight of the i-th grey gas,     */
          /*               the k-th ratio of ph2o/pco2, and */
          /*               the j-th tabulated temperature   */
        }
      }
    }
  }

  int it, ix, l;
  for (cs_lnum_t iel = 0; iel < ncells; iel++) {
    if (pco2[iel] > 0.0)
      y[iel] = ph2o[iel] / pco2[iel];
    else
      y[iel] = ysto[nysto - 1];

    /* Interpolation temperature */
    if (teloc[iel] <= tsto[0]) {
      rt = 0.0;
      it = 0;
    }
    else if (teloc[iel] >= tsto[ntsto - 1]) {
      rt = 1.0;
      it = ntsto - 2;
    }
    else {
      l = 0;
      while (teloc[iel] > tsto[l])
        l++;
      it = l - 1;
      rt = (teloc[iel] - tsto[it]) / (tsto[it + 1] - tsto[it]);
    }

    /* Interpolation H2O-molefraction */
    if (y[iel] <= ysto[0]) {
      rx = 0.0;
      ix = 0;
    }
    else if (y[iel] >= ysto[nysto - 1]) {
      rx = 1.0;
      ix = nysto - 2;
    }
    else {
      l = 0;
      while (y[iel] > ysto[l])
        l++;
      ix = l - 1;
      rx = (y[iel] - ysto[ix]) / (ysto[ix + 1] - ysto[ix]);
    }

    /* Absortion Coefficient */

    for (int i = 0; i < nwsgg; i++) {
      cs_real_t kmloc =   (1.0 - rt) * (1.0 - rx) * ksto2(it, ix, i)
                      +   (1.0 - rt) * (rx) * ksto2(it, ix + 1, i)
                      +   rt * (1.0 - rx) * ksto2(it + 1, ix, i)
                      + rt * rx * ksto2(it + 1, ix + 1, i);

      kloc(i, iel) = pco2[iel] * kmloc * 100.0
                   * (cs_glob_fluid_properties->p0 / 100000.0);

      /* Local radiation coefficient of the i-th grey gas    */
      aloc(i, iel)
        =   (1.0 - rt) * (1.0 - rx) * asto(it, ix, i)
          + (1.0 - rt) * (rx) * asto(it, ix + 1, i)
          + rt * (1.0 - rx) * asto(it + 1, ix, i)
          + rt * rx * asto(it + 1, ix + 1, i);
      /* Local weight of the i-th grey gas   */
    }

  }

  for (cs_lnum_t ifac = 0; ifac < nfabor; ifac++) {
    cs_lnum_t iel = cs_glob_mesh->b_face_cells[ifac];
    if (pco2[iel] > 0.0)
      y[iel] = ph2o[iel] / pco2[iel];
    else
      y[iel] = ysto[nysto - 1];

    /* Interpolation temperature */
    if (tpaadf[ifac] <= tsto[0]) {
      rt = 0.0;
      it = 0;
    }
    else if (tpaadf[ifac] >= tsto[ntsto - 1]) {
      rt = 1.0;
      it = ntsto - 2;
    }
    else {
      l = 0;
      while (tpaadf[ifac] > tsto[l])
        l++;
      it = l - 1;
      rt = (tpaadf[ifac] - tsto[it]) / (tsto[it + 1] - tsto[it]);
    }

    /* Interpolation H2O-molefraction */
    if (y[iel] <= ysto[0]) {
      rx = 0.0;
      ix = 0;
    }
    else if (y[iel] >= ysto[nysto - 1]) {
      rx = 1.0;
      ix = nysto - 2;
    }
    else {
      l = 0;
      while (y[iel] > ysto[l])
        l++;
      ix = l - 1;
      rx = (y[iel] - ysto[ix]) / (ysto[ix + 1] - ysto[ix]);
    }

    /* Absortion Coefficient     */

    for (int i = 0; i < nwsgg; i++)
      alocb(i, ifac)
        =   (1.0 - rt) * (1.0 - rx) * asto(it, ix, i)
          + (1.0 - rt) * rx * asto(it, ix + 1, i)
          + rt * (1.0 - rx) * asto(it + 1, ix, i)
          + rt * rx * asto(it + 1, ix + 1, i);

    /* Local weight of the i-th grey gas   */

  }

}

/*----------------------------------------------------------------------------*/
/*!
 * \brief Determine the radiation coefficients of the ADF 50 model
 *        as well as the corresponding weights.
 *
 * \param[in]     pco2       CO2 volume fraction
 * \param[in]     ph2o       H2O volume fraction
 * \param[in]     teloc      gas temperature
 * \param[out]    kloc       radiation coefficient of the i different gases
 * \param[out]    aloc       weights of the i different gases in cells
 * \param[out]    alocb      weights of the i different gases at boundaries
 */
/*----------------------------------------------------------------------------*/

void
cs_rad_transfer_adf50
(
  const cs_real_t  pco2[],
  const cs_real_t  ph2o[],
  const cs_real_t  teloc[],
  cs_span_2d<cs_real_t>& kloc,
  cs_span_2d<cs_real_t>& aloc,
  cs_span_2d<cs_real_t>& alocb
)
{
  cs_lnum_t nfabor = cs_glob_mesh->n_b_faces;
  cs_lnum_t ncells = cs_glob_mesh->n_cells;

  int nwsgg = cs_glob_rad_transfer_params->nwsgg;
  cs_real_t  tkelvi = 273.15;

  cs_real_t  tref, xh2oref, rt, rx;

  /* Memory allocation and initialization */

  cs_array<cs_real_t> tpaadf;
  cs_field_t *f_b_temp = cs_field(cs::rad::get_b_temp_id());

  if (cs_glob_thermal_model->temperature_scale == CS_TEMPERATURE_SCALE_CELSIUS) {

    tpaadf.reshape(nfabor);
    for (cs_lnum_t ifac = 0; ifac < nfabor; ifac++)
      tpaadf[ifac] = f_b_temp->val[ifac] + tkelvi;

  }
  else
    tpaadf = cs_array<cs_real_t>(f_b_temp->val, nfabor);

  /* Absorption coefficient of gas mix (m-1)
     --------------------------------------- */

  ipass++;

  /* The ADF data base is read only once during the very first iteration */

  if (ipass == 1) {

    const char *pathdatadir = cs_base_get_pkgdatadir();
    char filepath[256];
    snprintf(filepath, 256, "%s/data/thch/dp_radiat_ADF50", pathdatadir);
    FILE *radfile = fopen(filepath, "r");

    char line[256];
    fgets(line, 256, radfile);
    fgets(line, 256, radfile);
    fgets(line, 256, radfile);
    fscanf(radfile, "%d", &ntsto);

    /* Number of tabulated gas phase temperatures */
    tsto = cs_array<cs_real_t>(ntsto);

    fgets(line, 256, radfile);
    fgets(line, 256, radfile);
    /* Tabulated gas phase temperatures    */
    int itsto = 0;
    while (itsto < ntsto - 1) {
      cs_real_t temp[20] = {0.};
      int nvalues;
      _line_to_array(radfile, temp, &nvalues);
      for (int i = 0; i < nvalues; i++) {
        tsto[itsto] = temp[i];
        itsto++;
      }
    }

    fgets(line, 256, radfile);

    /* Number of tabulated h2o volume fractions  */
    fscanf(radfile, "%d", &nxh2osto);

    xh2osto = cs_array<cs_real_t>(nxh2osto);

    fgets(line, 256, radfile);
    fgets(line, 256, radfile);
    /* Tabulated ratios ph2o/pco2     */
    int ixh2osto = 0;
    while (ixh2osto < nxh2osto - 1) {
      cs_real_t temp[20] = {0.};
      int nvalues;
      _line_to_array(radfile, temp, &nvalues);
      for (int i = 0; i < nvalues; i++) {
        xh2osto[ixh2osto] = temp[i];
        ixh2osto++;
      }
    }

    fgets(line, 256, radfile);

    /* Reference temperature and h2o volume fraction */
    fscanf(radfile, "%lf %lf", &tref, &xh2oref);
    fgets(line, 256, radfile);

    asto  = cs_array_3d<cs_real_t>(ntsto, nxh2osto, nwsgg);
    ksto1 = cs_array_2d<cs_real_t>(ntsto, nwsgg);
    ksto2 = cs_array_3d<cs_real_t>(ntsto, nxh2osto, nwsgg);

    /*    READING THE PARAMETERS */
    fgets(line, 256, radfile);
    for (int i = 0; i < nwsgg; i++) {

      fgets(line, 256, radfile);

      for (int j = 0; j < ntsto; j++) {
        cs_real_t *temp;
        CS_MALLOC(temp, 2*nxh2osto, cs_real_t);
        int nvalues;
        _line_to_array(radfile, temp, &nvalues);
        assert(nvalues == nxh2osto * 2);

        ksto1(j, i) = temp[0];
        /*ksto1(i,j): Radiation coefficient CO2 of the i-th grey gas,
         *            and the j-th tabulated temperature.*/
        for (int k = 0; k < nxh2osto; k++) {
          ksto2(j, k, i) = temp[k + 1];
          /* ksto2(i,k,j): Radiation coefficient of h2o of the i-th grey gas,
           *               the k-th h2o volume fraction, and
           *               the j-th tabulated temperature.*/
          asto(j, k, i) = temp[k + nxh2osto + 1];
          /* asto2(i,k,j): Weight of the i-th grey gas,
           *               the k-th h2o volume fraction, and
           *               the j-th tabulated temperature   */
        }
        CS_FREE(temp);
      }
    }
  }

  int it, ix, l;
  for (cs_lnum_t iel = 0; iel < ncells; iel++) {

    /* Interpolation temperature */
    if (teloc[iel] <= tsto[0]) {
      rt = 0.0;
      it = 0;
    }
    else if (teloc[iel] >= tsto[ntsto - 1]) {
      rt = 1.0;
      it = ntsto - 2;
    }
    else {
      l = 0;
      while (teloc[iel] > tsto[l])
        l++;
      it = l - 1;
      rt = (teloc[iel] - tsto[it]) / (tsto[it + 1] - tsto[it]);
    }

    /* Interpolation H2O-molefraction */
    if (ph2o[iel] <= xh2osto[0]) {
      rx = 0.0;
      ix = 0;
    }
    else if (ph2o[iel] >= xh2osto[nxh2osto - 1]) {
      rx = 1.0;
      ix = nxh2osto - 2;
    }
    else {
      l = 0;
      while (ph2o[iel] > xh2osto[l])
        l++;
      ix = l - 1;
      rx = (ph2o[iel] - xh2osto[ix]) / (xh2osto[ix + 1] - xh2osto[ix]);
    }

    /* Absortion Coefficient */
    for (int i = 0; i < nwsgg; i++) {
      cs_real_t kco2loc =  ksto1(it, i)
                         + rt * (  ksto1(it + 1, i) - ksto1(it, i));
      cs_real_t kh2oloc =   (1.0 - rt) * (1.0 - rx) * ksto2(it, ix, i)
                         +  (1.0 - rt) * (rx) * ksto2(it, ix + 1, i)
                         +  rt * (1.0 - rx) * ksto2(it + 1, ix, i)
                         +  rt * rx * ksto2(it + 1, ix + 1, i);

      kloc(i, iel) =  (pco2[iel] * kco2loc + ph2o[iel] * kh2oloc) * 100.0
                    * (cs_glob_fluid_properties->p0 / 100000.0);

      /* Local radiation coefficient of the i-th grey gas */
      aloc(i, iel) =   (1.0 - rt) * (1.0 - rx) * asto(it, ix, i)
                              +  (1.0 - rt) * (rx) * asto(it, ix + 1, i)
                              +  rt * (1.0 - rx) * asto(it + 1, ix, i)
                              +  rt * rx * asto(it + 1, ix + 1, i);
                              /* Local weight of the i-th grey gas */
    }

  }

  for (cs_lnum_t ifac = 0; ifac < nfabor; ifac++) {
    cs_lnum_t iel = cs_glob_mesh->b_face_cells[ifac];

    /* Interpolation temperature */
    if (tpaadf[ifac] <= tsto[0]) {
      rt = 0.0;
      it = 0;
    }
    else if (tpaadf[ifac] >= tsto[ntsto - 1]) {
      rt = 1.0;
      it = ntsto - 2;
    }
    else {
      l = 0;
      while (tpaadf[ifac] > tsto[l])
        l++;
      it = l - 1;
      rt = (tpaadf[ifac] - tsto[it]) / (tsto[it + 1] - tsto[it]);
    }

    /* Interpolation H2O-molefraction */
    if (ph2o[iel] <= xh2osto[0]) {
      rx = 0.0;
      ix = 0;
    }
    else if (ph2o[iel] >= xh2osto[nxh2osto - 1]) {
      rx = 1.0;
      ix = nxh2osto - 2;
    }
    else {
      l = 0;
      while (ph2o[iel] > xh2osto[l])
        l++;
      ix = l - 1;
      rx = (ph2o[iel] - xh2osto[ix]) / (xh2osto[ix + 1] - xh2osto[ix]);
    }

    /* Absortion Coefficient     */

    for (int i = 0; i < nwsgg; i++) {
      alocb(i, ifac)
        =      (1.0 - rt) * (1.0 - rx) * asto(it, ix, i)
          +    (1.0 - rt) * rx * asto(it, ix + 1, i)
          +    rt * (1.0 - rx) * asto(it + 1, ix, i)
          +    rt * rx * asto(it + 1, ix + 1, i);
              /* Local weight of the i-th grey gas   */
    }
  }

}

/*--------------------------------------------------------------------------*/
/*!
 * \brief Finalize and free in allocated memory in ADF models
 */
/*--------------------------------------------------------------------------*/

void
cs_rad_transfer_adf_finalize(void)
{
  /* Common */
  ntsto = 0;
  ipass = 0;
  tsto.clear();
  asto.clear();
  ksto2.clear();

  /* ADF08 */
  nysto = 0;
  ysto.clear();

  /* ADF50 */
  nxh2osto = 0;
  xh2osto.clear();
  ksto1.clear();

  /* MMADFS */
  nrsto = 0;
  rsto.clear();
  mmadfs_ksto1.clear();
  mmadfs_ksto2.clear();
  avsto.clear();
  adsto.clear();
  awsto.clear();
  std::string().swap(adf_file_str); /* clear string */
}

/*----------------------------------------------------------------------------*/
