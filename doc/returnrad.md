# Returning Radiation {#returnrad}

Because of light bending, part of the radiation emitted by the disk returns to the disk. relxill calculates this
returning radiation as described in Dauser et al. (2022, MNRAS 514, 3965; D22). This page only summarizes how the code
calculates it; **for all further information, see D22.**

Here, \f$r_i\f$ is the radius where the photons hit the disk (\f$r_\mathrm{o}\f$ in D22), \f$r_e\f$ the radius where
they are emitted, and \f$g = E_i/E_e\f$.

## Two cases

- **Reflected corona radiation** (lamp-post and extended-corona models, parameter `switch_returnrad`): the
  reflected radiation of the disk returns and irradiates the disk a second time. This is added to the emissivity
  profile (`src/Relreturn_Corona.cpp`).
- **Thermal disk emission** (`relxillBB`, `relxillBB_NS`): the black-body radiation of the disk returns to the disk,
  where it is reflected (`src/Relreturn_BlackBody.cpp`; see @ref returnrad_disk_emission and
  @ref returnrad_normalizations).

Both use the same ray-tracing table (@ref returnrad_table).

## Returning flux and transfer function

The returning photon flux [photons / s / cm² / keV] at \f$r_i\f$ is (D22, Eq. 2)
\f[
  F_i(E_i, r_i) = \int_{r_\mathrm{in}}^{r_\mathrm{out}} \int_0^1
    \frac{T_f(r_i, r_e, g^*)}{r_e}\, F_e(E_i/g, r_e)\; \mathrm{d}g^*\, \mathrm{d}r_e \;,
\f]
with \f$g^* = (g - g_\mathrm{min})/(g_\mathrm{max} - g_\mathrm{min})\f$ and the discretized transfer function (D22, Eq. 7)
\f[
  T_f(r_i, r_e, g) = \frac{r_e^2}{g\, r_i} \cdot \frac{\Delta N(r_i, r_e, g^*)}{N_\mathrm{tot}(r_e)}
    \cdot \frac{1}{\Delta r_i\, \Delta g^*} \;,
\f]
where \f$\Delta N\f$ is the number of the \f$N_\mathrm{tot}\f$ photons emitted at \f$r_e\f$ that hit the disk in the
bins \f$\Delta r_i\f$ and \f$\Delta g^*\f$. With \f$\Delta N / N_\mathrm{tot} = f_\mathrm{ret}\, \mathrm{frac\_e}\,
\mathrm{frac\_g}\f$, it is calculated from the table by
\f[
  T_f(r_i, r_e, g_k) = \mathrm{tf\_r}[i][e]\; \frac{\mathrm{frac\_g}[i][e][k]}{g_k\, \Delta g^*}\; \frac{r_e}{\Delta r_e} \;,
\f]
and the returning flux is
\f[
  F_i(E) = \sum_e \mathrm{tf\_r}[i][e] \sum_k \mathrm{frac\_g}[i][e][k]\; \frac{F_e(E/g_k,\, r_e)}{g_k} \;.
\f]

## Implementation

- Corona (`calc_rrad_emis_corona`): for a power law, \f$F_e(E/g)/g = g^{\Gamma - 1} F_e(E)\f$, so the returning
  emissivity is \f$\varepsilon_r(r_i) = \sum_e \mathrm{tf\_r}[i][e]\, \varepsilon(r_e) \sum_k \mathrm{frac\_g}[i][e][k]\,
  g_k^{\Gamma - 1}\f$. Two correction factors account for the reflected instead of a power-law spectrum (D22, Sect. 3.2
  and Appendix B).
- Thermal disk emission (`calc_rr_bbspec_ring`): the spectrum of each zone \f$r_e\f$ is shifted by \f$g_k\f$ and
  weighted with \f$\mathrm{frac\_g}/g_k\f$ (`calc_rr_bbspec_gzone`), then with `tf_r`.

## Thermal disk emission (relxillBB)

- @subpage returnrad_disk_emission — direct thermal emission of the disk and its temperature profiles.
- @subpage returnrad_normalizations — flux normalizations of the reflected returning radiation
  (`calc_zone_xillver_reflected_intensity`).
- @subpage xillver_RTR — the xillverRTR table: how the model uses it and how its incident spectra are produced.
