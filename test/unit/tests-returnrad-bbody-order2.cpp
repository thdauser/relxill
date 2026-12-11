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

// Unit tests of the test mode RELXILL_RRAD_BBODY_SWITCH_ORDER2_INCIDENT (2nd order of the returning radiation of
// relxillBB): the incident spectrum of the 2nd order is the returning radiation of the xillver reflection of order 1
// ("reflected-order1") or of order 1 re-emitted unchanged ("mirrored-order1"); the 2nd order is re-emitted unchanged
// (calc_returned_order1_emission() in src/Relreturn_BlackBody.cpp). Run with bin/tests "[order2]".

#include "catch2/catch_amalgamated.hpp"
#include "LocalModel.h"
#include "XspecSpectrum.h"
#include "Relreturn_BlackBody.h"
#include "Relreturn_Datastruct.h"
#include "Xillspec.h"
#include "Relphysics.h"

#include <cstdlib>
#include <string>
#include <utility>
#include <vector>

extern "C" {
#include "relutility.h"
}

namespace {

// parameters of the mock table xillverRTR_v0.3.fits (fixed for relxillBB, check_parameter_bounds_relxillbb())
constexpr double SPIN_ORDER2 = 0.998;
constexpr double KT_ORDER2 = 2.0;
constexpr double ROUT_ORDER2 = 1000.0;

const std::vector<std::string> ENV_ORDER2 = {"RELXILL_RRAD_BBODY_ORDER",
                                             "RELXILL_RRAD_BBODY_MIRRORED",
                                             "RELXILL_RRAD_BBODY_SWITCH_ORDER2_INCIDENT"};

// unsets the environment variables of the returning radiation when the test ends (also if it fails)
struct EnvGuardOrder2 {
  EnvGuardOrder2() { reset(); }
  ~EnvGuardOrder2() { reset(); }
  static void reset() {
    for (const auto &name : ENV_ORDER2) {
      unsetenv(name.c_str());
    }
  }
};

// energy flux of a spectrum [cts/bin] in 0.1-1000 keV, i.e., proportional to N_xill
double energy_flux(const double *spec, const double *ener, int n_ener) {
  double flux = 0.0;
  for (int jj = 0; jj < n_ener; jj++) {
    if (ener[jj] >= 0.1 && ener[jj + 1] <= 1000.0) {
      flux += spec[jj] * 0.5 * (ener[jj] + ener[jj + 1]);
    }
  }
  return flux;
}

// returning spectra of the zones of relxillBB (order of RELXILL_RRAD_BBODY_ORDER) on the convolution grid
returnSpec2D *get_returnspec_order2_test(int *status) {
  auto ener_grid = get_relxill_conv_energy_grid();
  return spec_returnrad_blackbody(ener_grid->ener, ener_grid->nbins, KT_ORDER2, kerr_rms(SPIN_ORDER2), ROUT_ORDER2,
                                  SPIN_ORDER2, status);
}

xillParam get_xill_param_order2_test() {
  LocalModel lmod(ModelName::relxillBB);
  xillParam *xill_param = get_xill_params(lmod.get_model_params());
  xillParam xill_param_copy = *xill_param;
  delete xill_param;
  xill_param_copy.lxi = 2.0;
  xill_param_copy.dens = 18.0;
  return xill_param_copy;
}

// energy flux of the model spectrum [cts/bin] in [emin, emax] keV
double model_energy_flux(const XspecSpectrum &spec, double emin = 0.1, double emax = 1000.0) {
  double flux = 0.0;
  for (size_t jj = 0; jj < spec.num_flux_bins(); jj++) {
    if (spec.energy[jj] >= emin && spec.energy[jj + 1] <= emax) {
      flux += spec.flux[jj] * 0.5 * (spec.energy[jj] + spec.energy[jj + 1]);
    }
  }
  return flux;
}

// energy flux of the reflection of relxillBB (boost=-1) with the given environment
double model_refl_energy_flux(LocalModel &lmod, XspecSpectrum &spec, const char *order, const char *order2_mode,
                              const char *mirrored, double emin = 0.1, double emax = 1000.0) {
  setenv("RELXILL_RRAD_BBODY_ORDER", order, 1);
  setenv("RELXILL_RRAD_BBODY_SWITCH_ORDER2_INCIDENT", order2_mode, 1);
  setenv("RELXILL_RRAD_BBODY_MIRRORED", mirrored, 1);
  lmod.eval_model(spec);
  return model_energy_flux(spec, emin, emax);
}

} // namespace


TEST_CASE (
"returning radiation, 2nd order: the returned mirror equals RELXILL_RRAD_BBODY_ORDER=2"
,
"[rrad-bbody][order2]"
)
 {
  // checks the conversion of the emitted flux (cts/bin on the convolution grid) to the bbody grid and back: with the
  // mirror, order 1 + the returned order-1 emission is the returning flux of RELXILL_RRAD_BBODY_ORDER=2
  EnvGuardOrder2 env_guard;
  int status = EXIT_SUCCESS;

  setenv("RELXILL_RRAD_BBODY_ORDER", "2", 1);
  returnSpec2D *spec_mirror_order2 = get_returnspec_order2_test(&status);
  REQUIRE(status == EXIT_SUCCESS);

  setenv("RELXILL_RRAD_BBODY_ORDER", "1", 1);
  returnSpec2D *spec_order1 = get_returnspec_order2_test(&status);
  REQUIRE(status == EXIT_SUCCESS);

  VecD_2D spec_returned = calc_returned_order1_emission(spec_order1, get_xill_param_order2_test(), nullptr, true,
                                                        SPIN_ORDER2, kerr_rms(SPIN_ORDER2), ROUT_ORDER2, &status);
  REQUIRE(status == EXIT_SUCCESS);
  REQUIRE(static_cast<int>(spec_returned.size()) == spec_order1->nrad);

  const int n_ener = spec_order1->n_ener;
  const double *ener = spec_order1->ener;
  for (int izone = 0; izone < spec_order1->nrad; izone++) {
    double flux_order2 = energy_flux(spec_mirror_order2->specRet[izone], ener, n_ener);
    double flux_sum = energy_flux(spec_order1->specRet[izone], ener, n_ener)
        + energy_flux(spec_returned[izone].data(), ener, n_ener);
    INFO("zone " << izone << ": energy flux ORDER=2: " << flux_order2 << ", order 1 + returned mirror: " << flux_sum);
    REQUIRE(flux_sum == Catch::Approx(flux_order2).epsilon(1e-4));
  }

  delete_returnSpec2D(&spec_mirror_order2);
  delete_returnSpec2D(&spec_order1);
}


TEST_CASE (
"returning radiation, 2nd order: the returned reflection is less than the returned mirror"
,
"[rrad-bbody][order2]"
)
 {
  // the reflection emits less energy than the mirror (albedo < 1), and the transfer is linear, so the returned
  // reflection is less than the returned mirror for each zone
  EnvGuardOrder2 env_guard;
  int status = EXIT_SUCCESS;

  returnSpec2D *spec_order1 = get_returnspec_order2_test(&status);
  REQUIRE(status == EXIT_SUCCESS);
  const xillParam xill_param = get_xill_param_order2_test();
  VecD_2D spec_ret_refl = calc_returned_order1_emission(spec_order1, xill_param, nullptr, false,
                                                        SPIN_ORDER2, kerr_rms(SPIN_ORDER2), ROUT_ORDER2, &status);
  VecD_2D spec_ret_mirror = calc_returned_order1_emission(spec_order1, xill_param, nullptr, true,
                                                          SPIN_ORDER2, kerr_rms(SPIN_ORDER2), ROUT_ORDER2, &status);
  REQUIRE(status == EXIT_SUCCESS);

  const int n_ener = spec_order1->n_ener;
  const double *ener = spec_order1->ener;
  for (int izone = 0; izone < spec_order1->nrad; izone++) {
    double flux_order1 = energy_flux(spec_order1->specRet[izone], ener, n_ener);
    double flux_refl = energy_flux(spec_ret_refl[izone].data(), ener, n_ener);
    double flux_mirror = energy_flux(spec_ret_mirror[izone].data(), ener, n_ener);
    INFO("zone " << izone << ": energy flux relative to order 1: returned mirror: " << flux_mirror / flux_order1
                 << ", returned reflection: " << flux_refl / flux_order1);
    REQUIRE(flux_refl > 0.0);
    REQUIRE(flux_refl < flux_mirror);
  }

  delete_returnSpec2D(&spec_order1);
}


TEST_CASE (
"relxillBB, 2nd order: with the mirror, the model equals RELXILL_RRAD_BBODY_ORDER=2"
,
"[rrad-bbody][order2][model]"
)
 {
  // with RELXILL_RRAD_BBODY_MIRRORED=1, order 1 and the re-emitted 2nd order are both mirrors, i.e., the mirror of
  // the sum of order 1 and 2 (RELXILL_RRAD_BBODY_ORDER=2); checks the re-emission of the 2nd order in the kernel
  EnvGuardOrder2 env_guard;
  LocalModel lmod(ModelName::relxillBB);
  DefaultSpec default_spec{};
  XspecSpectrum spec = default_spec.get_xspec_spectrum();
  lmod.set_par(XPar::boost, -1);

  double flux_order2 = model_refl_energy_flux(lmod, spec, "2", "off", "1");
  double flux_returned_refl = model_refl_energy_flux(lmod, spec, "1", "reflected-order1", "1");
  double flux_returned_mirror = model_refl_energy_flux(lmod, spec, "1", "mirrored-order1", "1");

  REQUIRE(flux_order2 > 1e-8);
  REQUIRE(flux_returned_refl == Catch::Approx(flux_order2).epsilon(1e-4));
  REQUIRE(flux_returned_mirror == Catch::Approx(flux_order2).epsilon(1e-4));
}


TEST_CASE (
"relxillBB, 2nd order: the returned reflection adds less than the returned mirror, also in the hard tail"
,
"[rrad-bbody][order2][model]"
)
 {
  // order 1 is the xillver reflection with N_xill of order 1 in all cases; the 2nd order is re-emitted as a mirror
  EnvGuardOrder2 env_guard;
  LocalModel lmod(ModelName::relxillBB);
  DefaultSpec default_spec{};
  XspecSpectrum spec = default_spec.get_xspec_spectrum();
  lmod.set_par(XPar::boost, -1);

  for (const auto &band : std::vector<std::pair<double, double>>{{0.1, 1000.0}, {30.0, 100.0}}) {
    double flux_order1 = model_refl_energy_flux(lmod, spec, "1", "off", "0", band.first, band.second);
    double flux_refl = model_refl_energy_flux(lmod, spec, "1", "reflected-order1", "0", band.first, band.second);
    double flux_mirror = model_refl_energy_flux(lmod, spec, "1", "mirrored-order1", "0", band.first, band.second);

    INFO(band.first << "-" << band.second << " keV: reflection relative to order 1: + returned mirror: "
                    << flux_mirror / flux_order1 << ", + returned reflection: " << flux_refl / flux_order1);
    REQUIRE(flux_order1 > 0.0);
    REQUIRE(flux_refl > flux_order1);
    REQUIRE(flux_refl < flux_mirror);
    if (band.first >= 30.0) {
      // the hard tail of the returned spectrum of the inner zones (a = 0.998)
      REQUIRE(flux_mirror > 3.0 * flux_order1);
    }
  }
}


TEST_CASE (
"relxillBB, 2nd order: the returned reflection does not depend on the boost parameter"
,
"[rrad-bbody][order2][model]"
)
 {
  // the returned order-1 emission is calculated for |boost| = 1, so the observed reflection scales with |boost|
  EnvGuardOrder2 env_guard;
  LocalModel lmod(ModelName::relxillBB);
  DefaultSpec default_spec{};
  XspecSpectrum spec = default_spec.get_xspec_spectrum();
  setenv("RELXILL_RRAD_BBODY_SWITCH_ORDER2_INCIDENT", "reflected-order1", 1);

  lmod.set_par(XPar::boost, -1);
  lmod.eval_model(spec);
  double flux_boost1 = model_energy_flux(spec);

  lmod.set_par(XPar::boost, -2);
  lmod.eval_model(spec);
  double flux_boost2 = model_energy_flux(spec);

  REQUIRE(flux_boost1 > 1e-8);
  REQUIRE(flux_boost2 == Catch::Approx(2.0 * flux_boost1).epsilon(1e-6));
}


TEST_CASE (
"relxillBB, 2nd order: RELXILL_RRAD_BBODY_ORDER is set to 1"
,
"[rrad-bbody][order2][model]"
)
 {
  // the returned order-1 emission is the 2nd order, so a higher RELXILL_RRAD_BBODY_ORDER is ignored (with a warning)
  EnvGuardOrder2 env_guard;
  LocalModel lmod(ModelName::relxillBB);
  DefaultSpec default_spec{};
  XspecSpectrum spec = default_spec.get_xspec_spectrum();
  lmod.set_par(XPar::boost, -1);

  double flux_order1 = model_refl_energy_flux(lmod, spec, "1", "reflected-order1", "0");
  double flux_order2 = model_refl_energy_flux(lmod, spec, "2", "reflected-order1", "0");

  REQUIRE(flux_order1 > 1e-8);
  REQUIRE(flux_order2 == Catch::Approx(flux_order1).epsilon(1e-10));
}
