# Release validation

Release: **1.0.1**, 4 December 2026. Runtime: **Python 3.12**,
**Streamlit 1.68.0**. Licensing is pending institutional review.

## Automated checks

The full suite passed from a fresh Git checkout: **204 tests passed,
14 optional tests skipped, 10 subtests passed**. Browser checks passed for
both app folders with the same three-table radial/export workflow.

The release is checked from a fresh Git checkout as well as the working
source. The suite covers input validation, annotation/class matching,
calculations, plotting, exports and release integrity. Private fixture tests
are optional and are not included in the public package. Source changes are
type-checked against the pinned runtime.

Release checksums normalize CRLF/LF differences in known text files and
retain byte-exact checks for binaries. Tests confirm that content edits,
including added whitespace, still change the checksum. Archive members are
also compared byte for byte with their packaged source files.

## Running-app checks

Both source entrypoints are checked with synthetic analysis tables, sample
metadata and a synthetic GenBank reference. The checks cover loading,
results navigation, radial rendering and export behavior:

- Three uploaded comparison tables produce three radial rings.
- Changing only the Higher/Lower colors updates bars and the original inner
  legend. The radial figure has no additional legend.
- The displayed PNG preview and downloaded PNG have identical bytes.
- Settings-download buttons and separate settings files are absent.
- Radial data ZIPs contain CSV tables; bulk exports contain figures and
  underlying CSV data.
- The sidebar identifies the loaded release as 1.0.1.

Browser errors and server logs are reviewed. Rendering checks use an
isolated browser, without desktop capture. Native widget labels and chart
image/iframe descriptions are retained; this is not WCAG certification.

## Package consistency

The two full source ZIPs are generated from the same clean release.
Experiments, uploads, private QA output, Python caches and virtual
environments are excluded. Both app folders share the same release files
and manifest. The development folder may additionally retain local QA
material, which is not packaged.

## Scope and limits

The pinned dependencies were previously installed in a clean Python 3.12
environment and passed pip check. The initial dependency audit verified
79 compatible Linux wheels. These checks do not substitute for native
Linux execution or the GitHub Actions results for the current commit.

The hosted entrypoint remains app.py with Python 3.12. Chromium/fonts,
cloud resources and outbound NCBI access depend on the deployment host.
The agent API is enabled only on private test servers, not in the shipped
configuration.

Software checks do not establish biological replication, validate provider
statistical models, or independently validate the built-in exploratory
BL21 gene-class memberships. Scientific limits and references remain in
the processing guide. No open-source license has been assigned.
