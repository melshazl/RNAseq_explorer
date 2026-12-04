# RNA-seq explorer

Current release: **1.0.1**. The sidebar shows the loaded release number. See [RELEASE_NOTES.md](RELEASE_NOTES.md) for changes.

A Streamlit app for exploring differential gene expression and normalized RNA-seq measurements. It accepts Microsynth-style result tables and equivalent tables from other providers. No experimental measurements are bundled or loaded automatically.

## What it does

- Volcano, MA and top-gene plots from existing differential-expression results.
- PCA, correlations, distributions, heatmaps, gene-expression comparisons and time courses from per-library normalized values.
- Radial summaries of higher/lower expression within selected functional groups.
- Optional normalization and differential-expression fitting from raw counts and an explicit sample design.
- Editable titles, labels, colors, layout, axes and image-export settings.
- CSV exports containing plotted values, source values and figure settings.

The app starts from gene-level tables. Alignment of FASTQ reads and sequencing quality control remain upstream tasks.

## Run locally

Use **Python 3.12** for this release. The runtime dependencies are pinned in `requirements-lock.txt`.

```sh
python -m venv .venv
# Windows: .venv\Scripts\activate
# macOS/Linux: source .venv/bin/activate
python -m pip install -r requirements.txt
python -m streamlit run app.py --server.port 8507
```

Open <http://localhost:8507>. On Windows, `start_app.bat` creates a cached Python 3.12 environment and runs the same app. The first launch needs internet access to install dependencies. Copying the app to a local drive avoids network-drive latency.

PNG, SVG, JPEG and TIFF export require Chrome or Chromium on the machine running Streamlit. CSV and interactive HTML export do not. If no compatible browser is installed, run `plotly_get_chrome` in the app environment. See [Plotly image-export requirements](https://plotly.com/python/static-image-export/).

## Deploy from GitHub

GitHub stores the repository; Streamlit Community Cloud runs the Python app. GitHub Pages cannot run this app.

1. Upload the **contents of the clean release folder** to the repository root. Do not upload the experimental project folder, local virtual environment or `qa` directory.
2. In [Streamlit Community Cloud](https://share.streamlit.io/), create an app from that repository and select `app.py` as the entry point.
3. In the deployment's advanced settings, select **Python 3.12**.
4. Deploy. `requirements.txt` installs the pinned Python dependencies; `packages.txt` installs Chromium and fonts for image export.
5. Check the reference lookup, a synthetic example upload, and a PNG export in the deployed app. Cloud resources and outbound access must be verified on the actual host.

No secrets are required. The accession lookup needs outbound access to NCBI; an uploaded GenBank file provides an offline alternative. Do not enable Streamlit's agent API on a public deployment. The repository configuration leaves authentication, XSRF protection and CORS at their framework defaults. Add access controls appropriate to the data before accepting confidential uploads on a public service.

Deployment documentation: [dependencies](https://docs.streamlit.io/deploy/streamlit-community-cloud/deploy-your-app/app-dependencies), [Python version](https://docs.streamlit.io/deploy/streamlit-community-cloud/manage-your-app/upgrade-python).

## Inputs

| Intended plots | Required columns/files |
| --- | --- |
| Volcano and Top genes | Gene ID or name, `log2FoldChange`, `padj` |
| MA | The same fields, plus positive `baseMean` values |
| Radial | The tested result table and a matching functional catalogue |
| PCA and sample/expression plots | Per-library normalized values; a sample list for grouping or time-course labels |
| New normalization or statistical tests | Raw integer counts and a matching sample list |

Use the complete tested gene table for radial plots. A significant-only list changes its denominator. Existing log2FC and p-values are preserved when result tables are imported; choosing files does not calculate new comparisons.

A sample list needs headers. `sample_id` must match a count column or the filename stem of a headerless `.counts` file. `biological_sample_id` identifies one cultivation at one sampling time; `cultivation_id` links repeated times from that cultivation. Technical libraries from the same material share a biological sample ID. Any number of technical libraries, including one or unequal numbers, is supported. They do not increase the number of independent cultivations. New biological tests reject insufficient or confounded designs.

All expression examples under `examples/` are synthetic. Download matching templates beside the upload fields. Tables already containing gene names keep those names. Otherwise, the selected reference's GenBank annotation or an optional ID-to-name table can supply them. Original identifiers remain available.

## Functional classification

Built-in functional groups apply only to *E. coli* BL21(DE3), accession **AM946981.2**. Every other strain or organism needs its own `accession,gene_id,class,subclass` table. Exact, unique gene names are also accepted in a `gene` column. The sidebar upload replaces the built-in catalogue.

The catalogue contains custom, exploratory subsets rather than an independently validated pathway or enrichment database. Literature motivates the selected topics but does not establish every membership or a complete BL21 regulon. Review the gene memberships before scientific reporting. Development included AI-assisted coding and initial grouping; software checks and GenBank ID matches do not establish biological correctness.

The original Figure 17 groups are retained in `bl21_curated_classes.csv`; the expanded catalogue has 16 parent classes, 47 subclasses and 574 named reference loci. The source notebook is not a runtime dependency and is not included. Memberships, literature links, excluded candidates and reference metadata are included in the repository. See [LITERATURE_REVIEW.md](LITERATURE_REVIEW.md) and the in-app processing guide.

For each subclass/ring, the radial percentage is the number of unique measured genes passing both directional and evidence cutoffs, divided by all unique measured genes in that subclass. Missing measurements are unavailable, not zero change. Overlapping subclass percentages must not be added. These are descriptive fractions, not enrichment tests or measurements of pathway flux.

## Exports

Download the data beneath any plot, or open the figure export editor to adjust dimensions, text, colors, axes and resolution. Image previews use the same rendered file as their downloads. PDF is not offered.

Main plot CSVs use a `record_type` column:

| Record type | Contents |
| --- | --- |
| `plot_value` | Exact x/y coordinates, heatmap x/y/z cells, labels and point order |
| `source_value` | Underlying values in columns prefixed `source_` |
| `box_summary` | Distribution quartiles and whiskers |
| `gene_membership` | Radial gene-to-class matches and values |
| `figure_settings` / `series_settings` | Layout, axes, category order, styles and settings in JSON columns |

PCA exports include grouping and explained variance. Time-course exports contain the mean-line and individual-sample points actually drawn. Keep gene/sample identifiers as text when importing a CSV. Other software can use the readable x/y/z columns; fonts and rendering may differ.

Python users can restore the full figure without the original uploads:

```python
import pandas as pd
from rnaseq.plot_data import restore_figure
figure = restore_figure(pd.read_csv('selected_plot_data.csv', float_precision='round_trip'))
figure.show()
```

The radial bar inspector has a separate compact CSV containing exactly `gene_id`, `gene_name`, `parent_class`, `child_class`, `log2FC`, `FDR` and `bar`. FDR remains the original adjusted p-value even if selection uses raw p-values.

## Privacy and scientific scope

Uploads and computed views are held in the user's server session, without a shared private-data cache or automatic export to disk. A hosted deployment processes uploads on its server. The NCBI lookup sends only the accession. Browser refreshes, disconnections or server restarts can end a session; download results needed for records. Hosting providers may retain operational logs under their own policies.

PCA is exploratory. Check read quality, mapping, rRNA depletion, library depth and sample/batch identity before interpreting results. Technical repeats are not independent cultivations. Expression changes alone do not establish mutations, genetic drift, causality, protein activity or metabolic flux. The processing guide explains the calculations, assumptions, thresholds and references.

## Development and validation

```sh
python -m pip install -r requirements-dev.txt
python -m pytest tests -q
```

Tests use synthetic data. Optional external integration tests run only when their fixture paths are explicitly supplied through `RNA_SEQ_ANNOTATED_TEST_ROOT` or `RNA_SEQ_DELIVERY_TEST_ROOT`. Private fixtures are not part of this repository. GitHub Actions checks a fresh Python 3.12 installation on Linux and Windows. Check the repository's Actions tab for the results of the latest commit.

See [TEST_REPORT.md](TEST_REPORT.md) for the release checks and their limits. `scripts/build_release.py` builds a clean source folder and ZIP from an explicit file list and verifies their checksums.

Release checksums ignore CRLF/LF line-ending differences in text files; binary files are checked byte for byte. After intentionally editing files listed in `RELEASE_MANIFEST.json`, run `python scripts/refresh_manifest.py` in the repository folder and commit the updated manifest with your changes.

Text locations: `app.py` for navigation/sidebar labels; `rnaseq/pages.py` for Start here; `load_ui.py` and `workflow_guide.py` for uploads; `methods.py` for calculations/references; `explore.py`, `radial_ui.py` and `export_ui.py` for plot controls. Source files use UTF-8.

## Public access and licensing

The hosted RNA-seq Explorer is available for public use.

No open-source license is granted for this project's source code. Public availability does not place the code in the public domain or grant additional permission to modify or redistribute it beyond applicable law and GitHub's terms. See [LICENSING.md](LICENSING.md).

Third-party software and reference resources remain subject to their respective licenses and terms.
