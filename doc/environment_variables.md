# RELXILL Environment Variables

Environment variables that control runtime behavior of the RELXILL model.
All variables are optional and fall back to their default values if unset.

## Table Path

| Variable | Default | Values | Description |
|----------|---------|--------|-------------|
| `RELXILL_TABLE_PATH` | set by the script to compile-time path | directory path | Path to the reflection table FITS files |

## Debug and Output

| Variable | Default | Values | Description |
|----------|---------|--------|-------------|
| `DEBUG_RELXILL` | 0 | 0, 1 | Enable debug mode |
| `RELXILL_PRINT_DETAILS` | 0 | 0, 1 | Print auxiliary model info |
| `RELXILL_WRITE_FILES` | 0 | 0, 1 | Write (many) additional output files |

## Model Configuration

| Variable | Default | Values | Description |
|----------|---------|--------|-------------|
| `RELXILL_NUM_RZONES` | not set | 1–50 | Override the number of radial zones (ignored if 0 or unset) |
| `RELXILL_CONSTANT_DENSITY` | 0 | 0, 1 | Use constant disk density |
| `RELLINE_PHYSICAL_NORM` | 0 | 0, 1 | Return the physical normalization for relline/relconv |

## Blackbody Return Radiation

| Variable                      | Default | Values | Description                                                                                                                                                     |
|-------------------------------|---------|--------|-----------------------------------------------------------------------------------------------------------------------------------------------------------------|
| `RELXILL_RRAD_BBODY_ORDER`    | 1       | 0–3    | Order of the blackbody return radiation calculation                                                                                                             |
| `RELXILL_RRAD_BBODY_TPROFILE` | 1       | 1–3    | Temperature profile of the disk for blackbody return radiation: 1 = alpha disk (zero torque), 2 = diskbb, 3 = Novikov-Thorne (see \ref returnrad_disk_emission) |
| `RELXILL_BBRET_NOREFL`        | 0       | 0, 1   | Skip xillver reflection calculation for blackbody return radiation                                                                                              |
| `RELXILL_RRAD_BBODY_MIRRORED` | 0       | 0, 1   | Testing: the returning radiation is mirrored (re-emitted with the same spectrum, isotropic intensity) instead of reflected with xillver                         |
| `RELXILL_RRAD_BBODY_IONGRAD`  | 0       | 0, 1   | Use the ionization gradient calculated from the returning radiation of the zones for the xillver reflection                                                     |
| `RELXILL_RRAD_BBODY_ORDER2_REFLECTED` | 0 | 0–2 | Testing (relxillBB): 2nd order of the returning radiation re-emitted as a mirror on top of the order-1 reflection; 1 = the returned xillver reflection of the zones, 2 = the returned mirror; sets `RELXILL_RRAD_BBODY_ORDER=1` (see below) |

With `RELXILL_RRAD_BBODY_ORDER=N`, the incident spectrum of each zone is the sum of the orders 1..N, where order k+1 is
the returning radiation of order k re-emitted unchanged (a mirror with albedo 1), and this sum is reflected (N_xill of
the sum, with the table of the order-1 incident spectra), i.e., the shape of the higher orders does not enter the
reflection.

`RELXILL_RRAD_BBODY_ORDER2_REFLECTED` (test mode for the mock table `xillverRTR_v0.3.fits`) separates the orders:
order 1 is the xillver reflection of the returning flux \f$F_1\f$ of the primary (N_xill of \f$F_1\f$), and the
2nd-order flux incident on each zone, \f$F_2 = R[E(F_1)]\f$, is re-emitted as a mirror (its reflection is not
tabulated, so this is an upper limit). The emission \f$E\f$ of the zones that returns is the angle-averaged xillver
reflection of \f$F_1\f$ (`=1`) or \f$F_1\f$ itself (`=2`, the same \f$F_2\f$ as `RELXILL_RRAD_BBODY_ORDER=2`); see
`calc_returned_order1_emission()` in `src/Relreturn_BlackBody.cpp`. Approximations: the returning fractions assume an
isotropic emitter (the angle dependence of the reflected intensity is neglected for `=1`), and the 2nd order is
mirrored. The returned emission is calculated for |boost| = 1. With `RELXILL_RRAD_BBODY_MIRRORED=1`, order 1 is also
mirrored, and both values give the same model as `RELXILL_RRAD_BBODY_ORDER=2`. Results:
`test/manual/returnrad/order2_reflected.md`.
