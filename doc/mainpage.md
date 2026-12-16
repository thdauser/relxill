# relxill — Developer Documentation

This site collects narrative documentation for the
[**relxill**](https://github.com/thdauser/relxill) model: notes on conventions,
physics derivations, normalization factors, and design decisions that go
beyond what fits in a single function header.

For build instructions, public usage, and citation policy see the
top-level `README.md` and `NAME_AND_CITATION_POLICY.md` in the repository.

## Topic Pages

### Xillver reflection

- @subpage xillver — how the xillver tables are used for the reflected spectrum.
  - @ref xillver_angular_dependence — intensity vs. flux of the xillver spectra, and why every spectrum handed to
    the relativistic convolution must be an intensity.

### Returning radiation

- @subpage returnrad — how the returning radiation is calculated (corona and thermal disk emission), with the
  transfer function of Dauser et al. (2022). Subpages on the thermal disk emission (`relxillBB`):
  - @ref returnrad_disk_emission — direct thermal emission and temperature profiles.
  - @ref returnrad_normalizations — flux normalizations of the reflected returning radiation.
  - @ref xillver_RTR — the xillverRTR table of the reflected returning radiation.

### Tables and run-time setup

- @subpage tables — the tables used by relxill, their content, and since which version they are used.
  - @ref returnrad_table — content of the returning-radiation table.
- @subpage environment_variables — environment variables that control relxill at run time.

## API Reference

The full API reference is available via the sidebar
("Files", "Classes", "Namespaces"). Only entities with a Doxygen comment
are documented — `EXTRACT_ALL` is intentionally `NO` so this site stays
narrative-first and is not flooded with auto-generated stubs.

## Adding a Topic Page

1. Create `doc/<topic>.md` starting with `# Title {#topic_anchor}`.
2. Add a `- @subpage topic_anchor` line to its parent page: above for a new topic, or on the topic page it belongs
   to (and an indented `@ref` line above).
3. Reference the page from the relevant function/file with
   `@see @ref topic_anchor`.

Math is rendered with MathJax: use `\f$ ... \f$` inline and
`\f[ ... \f]` for display equations.
