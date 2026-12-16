# Tables Used by relxill {#tables}

relxill reads its tables from the folder given by `RELXILL_TABLE_PATH` (see @ref environment_variables). The file names
are set in `src/common.h` and `src/Rellp_Extended.h`; a file name always identifies one table. "Since" is the first
release of relxill that uses the file up to relxill v1.0.

## Released

| file | content | reference | since |
|---|---|---|---|
| `rel_table_v0.5a.fits` | relativistic transfer function disk -> observer | Dauser et al. 2010, 2013 | < 1.0 |
| `rel_lp_table_v0.5b.fits` | lamp-post geometry: photons from the source to the disk and the observer | Dauser et al. 2013 | ≤ 1.1.0-pre4 |
| `rel_ext_table_disk_sph_v0.2.fits` | ring-like corona -> disk (`relxilllpext`) | Nekrasov et al. 2025 | v2.7 |
| `rel_ext_table_obs_sph_v0.2.fits` | ring-like corona -> observer (`relxilllpext`) | Nekrasov et al. 2025 | v2.7 |
| `table_returnRad_v20220301.fits` | returning radiation: transfer between the radial zones of the disk (@ref returnrad_table) | Dauser et al. 2022 | v2.0 |
| `xillver-a-Ec5.fits` | xillver, cutoff power-law illumination | García et al. 2013, 2014 | < 1.0 |
| `xillverCp_v3.4.fits` | xillver, nthcomp illumination | --- | v2.0 |
| `xillverNS-2.fits` | xillver, black-body illumination (neutron stars) | Garcia et al., 2022 | v1.3.7 |
| `xillverCO.fits` | xillver, C/O-rich disk (ultra-compact X-ray binaries) | unpublished | v1.3.6 |

## Development

| file | content | branch | page |
|---|---|---|---|
| `xillverRTR_v0.3.fits` | reflection of the returning thermal radiation (`relxillBB`); mock version | relxillBB | @ref xillver_RTR |

## Details on single tables

- @subpage returnrad_table — content of the returning-radiation table (how it is used: @ref returnrad).

## References

- Dauser T., Wilms J., Reynolds C. S., Brenneman L. W., 2010, MNRAS 409, 1534
- Dauser T., García J., Wilms J., et al., 2013, MNRAS 430, 1694
- Dauser T., García J. A., Joyce A., et al., 2022, MNRAS 514, 3965
- García J. A., Dauser T., Ludlam R., et al., 2022, ApJ 926, 13
- García J., Dauser T., Reynolds C. S., et al., 2013, ApJ 768, 146
- García J., Dauser T., Lohfink A., et al., 2014, ApJ 782, 76
- Nekrasov A., et al., 2025, A&A
