# The Returning-Radiation Table {#returnrad_table}

The current table is `table_returnRad_v20220301.fits`, used since relxill v2.0 (see @ref tables). It is calculated as
in Dauser et al. (2022, MNRAS 514, 3965; D22); how the returning radiation is calculated from it is described in
@ref returnrad. Here, \f$r_i\f$ is the radius where the photons hit the disk, \f$r_e\f$ the radius where they are
emitted, and \f$g = E_i/E_e\f$. Arrays are indexed `[i][e]`.

## Content of the table

The table has one extension per spin. The disk is divided into radial zones from the ISCO to the outer radius; the same
zones are used for emission and incidence. From each zone, the same number of photons, \f$N_\mathrm{tot}(r_e)\f$, is
emitted isotropically in the fluid frame of the disk. All fractions are fractions of these photons:

- `rlo`, `rhi`: boundaries of the zones; \f$r = (r_\mathrm{lo} + r_\mathrm{hi})/2\f$ and
  \f$\Delta r = r_\mathrm{hi} - r_\mathrm{lo}\f$.
- `f_ret[e]`, `f_bh[e]`, `f_inf[e]`: fraction of the photons emitted at \f$r_e\f$ that return to the disk, fall into
  the black hole (cross the equatorial plane at \f$r < r_\mathrm{ISCO}\f$), or escape;
  \f$f_\mathrm{ret} + f_\mathrm{bh} + f_\mathrm{inf} = 1\f$.
- `frac_e[i][e]`: fraction of the *returning* photons from \f$r_e\f$ that hit zone \f$i\f$;
  \f$\sum_i \mathrm{frac\_e}[i][e] = 1\f$. Entries with fewer than 10 photons are set to zero, so the sum can be
  slightly below 1.
- `frac_g[i][e][k]`: fraction of the photons from \f$r_e\f$ hitting zone \f$i\f$ that are in the bin \f$k\f$ of
  \f$g^* = (g - g_\mathrm{min})/(g_\mathrm{max} - g_\mathrm{min})\f$; \f$\sum_k \mathrm{frac\_g}[i][e][k] = 1\f$. The
  \f$n_g\f$ bins are linear in \f$g^*\f$, \f$\Delta g^* = 1/n_g\f$, and the code uses the bin centres \f$g_k\f$.
- `gmin[i][e]`, `gmax[i][e]`: range of \f$g\f$ for the pair \f$(i, e)\f$.
- `tf_r[i][e]`: radial transfer function,
  \f[
    \mathrm{tf\_r}[i][e] = f_\mathrm{ret}(r_e)\; \mathrm{frac\_e}[i][e]\; \frac{r_e\, \Delta r_e}{r_i\, \Delta r_i} \;.
  \f]
