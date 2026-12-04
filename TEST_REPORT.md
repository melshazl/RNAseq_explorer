# Release validation

Release: **1.0.0**, 4 December 2026. Runtime: **Python 3.12**, **Streamlit 1.68.0**. Licensing is pending institutional review.

## Clean installation and tests

A new Python 3.12 environment was created independently of the development environment. The pinned runtime and test dependencies installed successfully, and `pip check` reported no broken requirements. Runtime pins include dependency extras; test-only tools are kept in requirements-dev.txt.

The full suite ran from a clean source copy outside the experimental project: **175 tests passed, 10 subtests passed, 14 optional tests skipped** in 73.71 seconds. Skipped tests depend on private/external fixtures that are intentionally absent from the release. They are enabled only by documented fixture environment variables. Type checking passed for the app, analysis modules and release builder.

All 79 pinned runtime packages were available as Python 3.12 Linux-compatible wheels. The downloaded wheel archives passed ZIP integrity checks. This verifies package availability and archive integrity; it is not a native Linux runtime test.

## Running-app checks

A separate localhost server ran the clean source copy using the new environment. The Streamlit agent API reported all four pages ready. Browser checks used only synthetic measurements and a synthetic GenBank reference and verified:

- Reference upload, accession/organism verification and the required sidebar upload order.
- Analysis-table and sample-list uploads, automatic navigation to results and a visible result heading.
- Plotted data CSV download and a valid PNG from the figure export editor.
- A custom functional mapping, radial rendering, bar inspection and the seven-column gene CSV.
- Slice-dialog opening/cancellation and the processing page's corrected mathematical text.

No browser errors or new server warnings/tracebacks were observed. Generated Start-page and image-export renders were visually inspected. These checks used an isolated app browser, not desktop capture.

## Source and content checks

The release builder copies an explicit list of source, tests, documentation and required assets. It excludes private QA material, environments, caches, credentials and experimental datasets. Two unused example files are excluded. All expression examples shipped with the app are synthetic. Optional fixture paths are configurable rather than tied to a personal project directory.

Python sources parse, text files decode as UTF-8, structured tables have consistent columns, JSON parses and example ZIPs pass CRC checks. Each release includes a SHA-256 manifest, and ZIP members are verified against it. Git ignore rules and a Linux/Windows CI workflow are included. The workflow has not yet run on GitHub.

The copy review corrected damaged arrows/multiplication notation, a grammar error and an outdated warning; shortened redundant guidance; and aligned missing-data instructions with the two supported upload routes. Classification provenance, references and scientific limits remain explicit. No claim of independent biological validation has been added.

Display/input names were checked. Every runtime chart, table, editor, image and iframe call has an accessible description where supported. Default body text/background contrast is 12.66:1; white labels on the primary button are 4.96:1. This is a practical accessibility review, not WCAG certification. Framework data-grid accessibility limitations remain.

## Deployment scope and limits

GitHub stores the code; a Streamlit host runs it. No repository was published and no Streamlit Community Cloud instance was deployed during this audit. Actual Linux execution, apt installation of Chromium/fonts, cloud resource limits, outbound NCBI access and the deployed host's access controls still need the host's deployment check. The included CI workflow is intended to exercise fresh Linux and Windows installs after upload.

The hosted entry point is app.py; choose Python 3.12. requirements.txt installs the pinned runtime set, and packages.txt declares Chromium/fonts for image export. Do not enable the agent API on a public host. No API credentials are required by the app. An uploaded GenBank record supports offline reference verification.

Built-in BL21 memberships are exploratory custom annotations. Passing software tests and matching IDs do not validate their biological assignments, experimental replication or provider model design. Review class memberships before scientific reporting. Licensing remains unassigned pending institutional review.
