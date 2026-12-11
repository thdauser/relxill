# 2nd order of the returning radiation: reflected-order1 vs. mirrored-order1 (mock table, 2026-10-30)

Test of the 2nd order of the returning thermal radiation of `relxillBB` for the mock table `xillverRTR_v0.3.fits`
(a = 0.998, \f$R_\mathrm{in}\f$ = ISCO, \f$R_\mathrm{out}\f$ = 1000 Rg, kTbb = 2 keV, logxi = 2, logN = 18). It decides
whether the final table needs a second xillver pass (the incident spectra of the reflected 2nd order depend on the
order-1 reflection, i.e., also on logxi and logN).

## What is calculated

\f$F_1\f$ is the returning flux of the primary incident on a zone (`rframe-bbodyRet`), \f$X(F_1)\f$ the angle-averaged
xillver reflection of the zone, and \f$R\f$ the transfer of the returning radiation. With
`RELXILL_RRAD_BBODY_SWITCH_ORDER2_INCIDENT`, the model is

- order 1: the xillver reflection of \f$F_1\f$ (N_xill of \f$F_1\f$), as without the test mode;
- plus the 2nd order: the 2nd-order flux incident on the zone, \f$F_2\f$ (`rframe-bbodyRet-order2`), **re-emitted as a
  mirror**, as the reflection of \f$F_2\f$ is not tabulated (upper limit, albedo 1).

| mode               | environment                                                  | 2nd-order incident flux \f$F_2\f$ |
|--------------------|--------------------------------------------------------------|-----------------------------------|
| order 1            | default                                                      | --                                |
| + mirrored-order1  | `RELXILL_RRAD_BBODY_SWITCH_ORDER2_INCIDENT=mirrored-order1`  | \f$R[F_1]\f$                      |
| + reflected-order1 | `RELXILL_RRAD_BBODY_SWITCH_ORDER2_INCIDENT=reflected-order1` | \f$R[X(F_1)]\f$                   |

The mirrored-order1 has the same \f$F_2\f$ as `RELXILL_RRAD_BBODY_ORDER=2`, but `RELXILL_RRAD_BBODY_ORDER=2` reflects
\f$F_1 + F_2\f$ with the order-1 table (only N_xill changes, the shape of \f$F_2\f$ is lost), whereas here \f$F_2\f$ is
re-emitted with its shape. Implementation: `calc_returned_order1_emission()` in `src/Relreturn_BlackBody.cpp`, see
`doc/environment_variables.md`. Approximations:

- The returning fractions assume an isotropic emitter (exact for the blackbody and the mirror). The reflected intensity
  depends on the emission angle; only its angle-averaged flux is returned.
- The 2nd order is mirrored: its reflection (Fe line, Compton hump, absorption of the soft band, albedo < 1) is missing.
  This needs xillver runs with the incident spectra \f$F_2\f$ (or \f$F_1 + F_2\f$).

Plots: `isis-script plot_order2_incident.sl` (about 30 s, writes `plots/relxillBB_order2_*.pdf` and prints
the numbers below). Unit tests: `bin/tests "[order2]"`.

## Incident flux of the zones (`plots/relxillBB_order2_nxill.pdf`)

N_xill (energy flux in 0.1-1000 keV) of \f$F_1 + F_2\f$ relative to \f$F_1\f$:

| zone | r [Rg] | + mirrored-order1 | + reflected-order1 |
|------|--------|-------------------|-----------------------|
| 0    | 1.26   | 1.080             | 1.037                 |
| 5    | 1.55   | 1.166             | 1.076                 |
| 10   | 1.95   | 1.280             | 1.131                 |
| 15   | 2.52   | 1.321             | 1.151                 |
| 20   | 3.39   | 1.294             | 1.139                 |
| 30   | 7.32   | 1.202             | 1.093                 |
| 40   | 26.1   | 1.142             | 1.063                 |
| 49   | 708    | 1.121             | 1.053                 |

The reflected-order1 is 0.44-0.47 of the mirrored-order1 for all zones, comparable to the energy albedo of the
angle-averaged reflection (0.36-0.46 relative to the returning flux in 0.1-1000 keV, see "Diagnostic output files" in
`doc/returnrad_disk_emission.md`).

## Incident spectra (`plots/relxillBB_order2_incident.pdf`)

\f$F_1 + F_2\f$ relative to \f$F_1\f$ at 10 and 20 kTbb:

| zone | 20 keV, incident | 20 keV, reflection | 40 keV, incident | 40 keV, reflection |
|------|------------------|--------------------|------------------|--------------------|
| 0    | 1.08           | 1.03               | 1.07           | 1.02               |
| 10   | 1.41           | 1.20               | 8.7            | 5.1                |
| 20   | 1.63           | 1.30               | 47             | 26                 |
| 35   | 1.39           | 1.18               | 23             | 12                 |
| 49   | 1.38           | 1.18               | 28             | 12                 |

- **Wien tail:** the reflected-order1 raises the tail about half as much as the mirrored-order1, but still by more
  than a factor 10 at 20 kTbb for the zones 20-49 (the hard reflection of the inner zones, including the Compton hump,
  returns to the whole disk).
- **Soft band:** below about 0.5 keV (zone 0: below 2 keV), the returned soft emission lines of the reflection dominate
  the incident spectrum (ratio up to > 100 at 0.1-0.3 keV), where \f$F_1\f$ is the Rayleigh-Jeans part of the
  blackbody. The mirrored-order1 does not have this component.
- Between about 1 keV and 10 kTbb, the shape hardly changes (ratio 1.0-1.1).

## Observed spectrum (`plots/relxillBB_order2_observed.pdf`)

Energy flux relative to order 1 (+ mirrored-order1 / + reflected-order1) for the boost parameter b = 1 (direct +
reflected, D+R) and b = -1 (reflected, R):

| incl | spectrum | 0.1-300 keV | 0.1-2 keV   | 2-5 keV     | 5-10 keV    | 10-30 keV   | 30-50 keV   |
|------|----------|-------------|-------------|-------------|-------------|-------------|-------------|
| 20   | D+R      | 1.007/1.003 | 1.000/1.001 | 1.002/1.000 | 1.021/1.005 | 1.60/1.28   | 107/48      |
| 20   | R        | 1.58/1.25   | 1.03/1.14   | 1.57/1.08   | 1.41/1.11   | 1.92/1.42   | 107/48      |
| 40   | D+R      | 1.008/1.004 | 1.000/1.002 | 1.002/1.000 | 1.011/1.003 | 1.23/1.11   | 59/28       |
| 40   | R        | 1.57/1.25   | 1.02/1.14   | 1.56/1.07   | 1.40/1.10   | 1.83/1.38   | 59/28       |
| 60   | D+R      | 1.010/1.004 | 1.000/1.003 | 1.002/1.000 | 1.006/1.001 | 1.07/1.03   | 22/11       |
| 60   | R        | 1.56/1.25   | 1.02/1.14   | 1.52/1.07   | 1.37/1.08   | 1.70/1.30   | 24/13       |
| 80   | D+R      | 1.013/1.006 | 1.001/1.008 | 1.002/1.000 | 1.005/1.001 | 1.03/1.01   | 2.7/1.9     |
| 80   | R        | 1.49/1.23   | 1.01/1.13   | 1.45/1.06   | 1.33/1.07   | 1.49/1.20   | 3.7/2.4     |

Above 50 keV, order 1 has almost no flux (the ratios are 30-10^5), i.e., the spectrum there is the 2nd order only.

- **Hard tail:** above about 20-30 keV, the 2nd order dominates the observed spectrum (as in
  `plots/relxillBB_NS_perzone_mirror_orders.pdf`): the order-1 spectrum (direct emission and reflection of the mock
  table) falls off steeply, whereas \f$F_2\f$ of the inner zones has a hard tail. The reflected-order1 adds 0.44-0.52
  of what the mirrored-order1 adds at 30-50 keV, and 0.24-0.33 above 50 keV.
- **Reflection below 10 keV:** the reflected-order1 adds 6-14% to the reflection (most below 2 keV, the returned soft
  lines), the mirrored-order1 1-57% (most at 2-5 keV, where the reflection of order 1 is low and the mirrored
  blackbody continuum fills it).
- **Total spectrum below 10 keV:** the direct emission dominates, the change is < 1% (reflected-order1) and < 2.1%
  (mirrored-order1).

## Conclusion

- The reflected-order1 is about half of the mirrored-order1: in the incident flux of the zones (0.46), and in the
  observed hard tail (0.2-0.5).
- The 2nd order dominates the observed spectrum above about 20-30 keV at a = 0.998, in both modes. The final model
  therefore needs the 2nd order, and the mirrored-order1 overestimates it by a factor of about 2.
- What is not known is the shape of the 2nd-order emission: here it is mirrored (albedo 1). Its reflection changes the
  hard tail (Compton downscattering and the albedo at > 20 keV) and adds an Fe line from the hard \f$F_2\f$. Next step
  for the decision: xillver runs for a few zones (e.g., 10, 20, 35) with the incident spectrum \f$F_2\f$ of the returned
  reflection (`rframe-bbodyRet-order2` with `RELXILL_RRAD_BBODY_SWITCH_ORDER2_INCIDENT=reflected-order1`), compared with the mirror of
  \f$F_2\f$.
