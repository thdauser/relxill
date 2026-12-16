# relxill — Developer Documentation

This site collects narrative documentation for the
[**relxill**](https://github.com/thdauser/relxill) model: notes on conventions,
physics derivations, normalization factors, and design decisions that go
beyond what fits in a single function header.

For build instructions, public usage, and citation policy see the
top-level `README.md` and `NAME_AND_CITATION_POLICY.md` in the repository.

## Topic Pages

- @subpage returnrad_normalizations — flux normalizations in the
  return-radiation reflection path (`calc_zone_xillver_reflected_intensity`).
- @subpage xillver_angular_dependence — angular dependence of the xillver
  spectra: intensity vs. flux, where the conversion is applied, and why every
  spectrum handed to the relativistic convolution must be an intensity (xillver reflection, mirrored returning
  radiation, direct disk emission).
- @subpage xillver_RTR — the xillverRTR table of `relxillBB`: how the model
  uses it, the radial zones, how its incident spectra are produced (`relxill-table`), and the changes needed for the
  final table.
- @subpage returnrad_disk_emission — direct thermal emission of the disk
  in `relxillBB`: temperature profiles, their definition, how the direct and
  the reflected radiation are calculated from the same emitted primary, and
  their precision.
- @subpage tables — the tables used by relxill: what they contain, where they come from, and since which
  version they are used.

## API Reference

The full API reference is available via the sidebar
("Files", "Classes", "Namespaces"). Only entities with a Doxygen comment
are documented — `EXTRACT_ALL` is intentionally `NO` so this site stays
narrative-first and is not flooded with auto-generated stubs.

## Adding a Topic Page

1. Create `doc/<topic>.md` starting with `# Title {#topic_anchor}`.
2. Add a `- @subpage topic_anchor` line above.
3. Reference the page from the relevant function/file with
   `@see @ref topic_anchor`.

Math is rendered with MathJax: use `\f$ ... \f$` inline and
`\f[ ... \f]` for display equations.
