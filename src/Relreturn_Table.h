/*
   This file is part of the RELXILL model code.

   RELXILL is free software: you can redistribute it and/or modify it
   under the terms of the GNU General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   any later version.

   RELXILL is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
   GNU General Public License for more details.
   For a copy of the GNU General Public License see
   <http://www.gnu.org/licenses/>.

    Copyright 2022 Thomas Dauser, Remeis Observatory & ECAP
*/
#ifndef RELRETURN_TABLE_H_
#define RELRETURN_TABLE_H_

#define RMAX_RELRET 1000

#include "Types.h"
#include "Relxill_errorhandling.h"

typedef struct {

  double a;  // store the spin here as well ?!

  double *rlo;      // grid for r_i and r_e
  double *rhi;
  int nrad;

  /*  2d array of fractions, first dimension is r_i, second is r_e; definitions: doc/returnrad_table.md */
  double **frac_e;  // not necessary, only use for debugging
  // tf_r = f_ret(r_e) frac_e r_e dr_e / (r_i dr_i); T_f of Dauser+22 (Eq. 7) = tf_r frac_g / (g dg*) r_e / dr_e
  double **tf_r;

  /* extending to the 3rd dimension to g */
  double ***frac_g;
  int ng;

  double **gmin;
  double **gmax;

  /* return fraction, depending on r_e */
  double *f_ret;
  double *f_inf;
  double *f_bh;

} tabulatedReturnFractions;

typedef struct {

  double *spin;
  int nspin;

  tabulatedReturnFractions **retFrac;

} returnTable;


typedef struct {
  double a;  // store the spin here as well ?!

  VecD rlo;
  VecD rhi;
  VecD rad; // grid for r_i and r_e
  int nrad;

  // index of the table zone for each zone of the model (length nrad): the zones of the model are a subset of the
  //  zones of tabData, with rlo[ii] = tabData->rlo[ind_rad_table[ii]]; use it for all arrays of tabData
  VecI ind_rad_table;

  /*  2d array of fractions, first dimension is r_incident, second is r_emitted */
  VecD_2D tf_r; // tf_r of the table (tabulatedReturnFractions) on this grid

  VecD f_ret; // fraction of returning photons [dimension r_incident]
  VecD f_inf; // fraction of photons reaching the observed [dimension r_incident]

  /* everything we do not interpolate we directly take from the table */
  const tabulatedReturnFractions *tabData;

} returningFractions;


/* Routines */

returnTable *get_returnrad_table(int *status);

void delete_2d(double*** vals, int n1);
void free_2d(double ***vals, int n1);
void free_cached_returnTable(void);
void delete_returningFractions(returningFractions **dat);

returningFractions *get_rrad_fractions(double spin, double rin, double rout, int *status);

#endif /* RELRETURN_TABLE_H_ */
