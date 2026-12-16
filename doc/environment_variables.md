# RELXILL Environment Variables {#environment_variables}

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

## Blackbody Return Radiation (relxillBB)

| Variable                                    | Default | Values                                  | Description                                                                                       |
|---------------------------------------------|---------|-----------------------------------------|---------------------------------------------------------------------------------------------------|
| `RELXILL_RRAD_BBODY_TPROFILE`               | 1       | 1, 2, 3                                 | Temperature profile of the disk: 1 = alpha disk (zero torque), 2 = diskbb, 3 = Novikov-Thorne (see \ref returnrad_disk_emission) |
| `RELXILL_RRAD_BBODY_IONGRAD`                | 0       | 0, 1                                    | Use the ionization gradient calculated from the returning radiation of the zones                  |
| `RELXILL_RRAD_BBODY_ORDER`                  | 1       | 0–3                                     | Number of orders of the returning radiation (0 = none). Only 1 is fully implemented, see below    |
| `RELXILL_RRAD_BBODY_MIRRORED`               | 0       | 0, 1                                    | Testing: the zones re-emit their incident spectrum unchanged (mirror) instead of its xillver reflection |
| `RELXILL_RRAD_BBODY_SWITCH_ORDER2_INCIDENT` | off     | off, reflected-order1, mirrored-order1  | Testing: adds a 2nd order on top of order 1, with the selected incident spectrum, see below       |

**Orders.** Only `ORDER=1` is fully implemented: the returning radiation of the disk emission is reflected with
xillver. Higher orders need a xillver table for their incident spectra, which does not exist yet. With `ORDER>1` they
are added to the order-1 incident spectrum, which only increases its normalization (N_xill); their spectral shape is
lost. With `MIRRORED=1` no xillver table is needed, so any number of orders is consistent; this is used to calculate
the incident spectra for the xillver table.

**`SWITCH_ORDER2_INCIDENT`** (with `ORDER=1`, for the mock table `xillverRTR_v0.3.fits`). Order 1 is unchanged. In
addition, the zones receive a 2nd-order incident spectrum, the returning radiation of

- `reflected-order1`: the xillver reflection of order 1 (the physical case),
- `mirrored-order1`: order 1 re-emitted unchanged (the 2nd order of `ORDER=2`).

There is no xillver table for this 2nd-order incident spectrum, so the zones re-emit it unchanged, with its spectral
shape. Implementation: `calc_returned_order1_emission()` in `src/Relreturn_BlackBody.cpp`; results:
`test/manual/returnrad/order2_incident.md`.
