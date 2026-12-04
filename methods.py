"""Complete user-facing methods and the sources actually recorded by this app."""
from io import BytesIO
import pandas as pd
import streamlit as st
from .class_mapping import bundled_bytes

METHOD_REFERENCES = {
    "Love et al. (2014): DESeq2 count model and normalization": "https://doi.org/10.1186/s13059-014-0550-8",
    "Muzellec et al. (2023): PyDESeq2 implementation": "https://doi.org/10.1093/bioinformatics/btad547",
    "DESeq2 guide: design, technical repeats, normalization and filtering": "https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html",
    "PyDESeq2 0.5.4 count model": "https://pydeseq2.readthedocs.io/en/v0.5.4/api/docstrings/pydeseq2.dds.DeseqDataSet.html",
    "PyDESeq2 0.5.4 test settings": "https://pydeseq2.readthedocs.io/en/v0.5.4/api/docstrings/pydeseq2.ds.DeseqStats.html",
    "Benjamini and Hochberg (1995): false discovery rate": "https://doi.org/10.1111/j.2517-6161.1995.tb02031.x",
    "Conesa et al. (2016): RNA-seq analysis and quality-control guidance": "https://doi.org/10.1186/s13059-016-0881-8",
    "NCBI nucleotide retrieval (E-utilities)": "https://www.ncbi.nlm.nih.gov/books/NBK25497/",
    "Biopython: reading sequence records and annotation fields": "https://biopython.org/docs/latest/Tutorial/chapter_seq_annot.html",
    "NumPy singular value decomposition used for PCA": "https://numpy.org/doc/stable/reference/generated/numpy.linalg.svd.html",
    "NCBI GEO: raw and normalized RNA-seq matrices": "https://www.ncbi.nlm.nih.gov/geo/info/rnaseqcounts.html",
    "BL21(DE3) reference AM946981.2": "https://www.ncbi.nlm.nih.gov/nuccore/AM946981.2",
}

WORKFLOW = """
The app turns **gene tables into plots**. It was built around Microsynth deliveries, but it accepts the same columns from other providers. Nothing is read from private folders automatically. Examples contain synthetic expression measurements.

### 1. What happens before this app?
Your sequencing provider checks the RNA reads, aligns or assigns them to a reference, and counts the reads belonging to each gene. This app starts from those gene tables; it does not process FASTQ/BAM files, align reads, remove ribosomal RNA, or repeat the provider's quality control. Check the provider report for read quality, mapping, remaining ribosomal RNA, sequencing depth and sample/batch consistency.

### 2. Choose the reference used by the provider
Enter the nucleotide accession, including its version, in the sidebar. The app retrieves the annotated GenBank record from NCBI and checks the accession and organism. Alternatively upload the exact .gbk/.gb file for an offline check. The green check confirms reference identity; it does not confirm that your samples were sequenced correctly. Changing the accession does not realign reads. Reload your tables after changing reference; plots from the old loaded reference are blocked.

The built-in **functional classification applies only to *E. coli* BL21(DE3), AM946981.2**. Every other strain or organism needs its own functional class table for radial plots. The gene-name lookup must also come from that organism's matching reference or an ID-to-name table. Ordinary gene/activity plots do not require a functional class table.

### 3. Choose the file contents, not a particular provider folder
- **Analysis tables:** one row per gene with gene_id (or ID), log2FoldChange and padj; pvalue and baseMean are optional for appropriate plots. Each file represents a comparison already tested by the provider. The app preserves its numerical results. Selecting files does not create tests for new sample pairs.
- **Raw counts:** nonnegative whole read counts, one column per sequencing library, plus a sample list. One combined count table or separate library files are allowed. Column names may be freely chosen, but must be unique and match sample_id in the sample list. Every table must use the same complete gene-ID list. Headerless two-column .counts files use their filename stem as library ID. Rows beginning with __ are mapping summaries and are removed.

Start here and Load & compare provide miniature previews and downloadable examples. No fixed delivery folder or filename is assumed. Sample plots need normalized library columns; time courses also need a combined expression table and matching time metadata. A quality-summary spreadsheet cannot replace gene-level values or sample metadata.

### What do the numerical columns mean?
For a provider comparison table with `GFP-Batch-1`, `GFP-Batch-2`, `GFP-Batch-3`, `batch`, `GFP-low-1`, `GFP-low-2`, `GFP-low-3`, `low`:

| Column | Meaning |
| --- | --- |
| Each numbered library column | The normalized count for this gene in one sequencing library. Fractional values are normal after scaling for sequencing depth. They are relative RNA-abundance measurements, not DNA copy numbers or absolute molecules per cell. |
| batch | The group summary. When this is an arithmetic mean, it equals the mean of the three preceding batch libraries. It is not a fourth replicate. |
| low | The corresponding mean for the low libraries. It is not an extra sample. |
| baseMean | The mean normalized count for this gene across all samples used by the provider analysis, rather than a mean across different genes. Some provider comparisons display only a subset of those samples. |
| log2FoldChange | The estimated size and direction of the group difference; see the calculation below. |
| lfcSE | Uncertainty in the estimated log2 fold change. Larger uncertainty generally means weaker evidence for a given effect. |
| pvalue | The result of one gene's statistical test, before correcting for the number of genes tested. |
| padj | The p-value adjusted for testing many genes; usually Benjamini-Hochberg adjustment for a DESeq2 table. Check the provider's method. |

**A synthetic example:** three batch values 100, 200, 300 have mean 200; three low values 10, 20, 30 have mean 20. Their combined six-library mean is 110. Averaging the two group means gives the same answer here because both groups contain three libraries. With unequal library numbers, use the individual values, not an unweighted mean of group means.

The app checks arithmetic agreement before recognizing additional numbered library blocks such as GFP-Batch-1 beside their group summaries. Here batch is the name of a comparison group; that column does not itself apply a sequencing-batch correction. The file-check panel lists recognized libraries separately from group means. Biological versus technical replication comes from the experiment and sample list, never from the suffix -1/-2/-3. Three technical libraries from one cultivation are still one independent cultivation.

### 4. Add gene names without changing the measurements
Gene IDs are stable keys; symbols such as dnaK are readable names. Your table can supply a gene column (also gene_name or gene_symbol), or place names directly under ID, as in a row labelled gltP. The app recognizes those ID-column names by exact matches to the selected reference or its BL21 catalogue. It keeps all supplied labels. A complete named table skips automatic ID-to-name assignment; this does not independently verify every supplied name. The accession check still verifies the reference separately.

For tables that need names, the app matches IDs exactly to GenBank locus_tag values and adds names where available. An optional ID-to-name upload can supply or complete this mapping. Existing labels are kept; disagreements encountered while applying a name mapping are reported. Original identifiers and numerical results remain unchanged.

An accession does not guarantee every gene has a symbol. Unmatched IDs and correctly matched but unnamed genes are reported separately for each loaded table, with a downloadable issue list. No fuzzy matching or row-order matching is used. Engineered/plasmid genes or provider-specific IDs may require an additional annotation/crosswalk from the provider. Never invent a symbol for an unnamed gene.

### 5. Explain samples and replicates
A biological sample is one cultivation collected at one time. A sequencing library is the prepared RNA-derived material measured by sequencing; several libraries can come from the same collected material. Each library has its own sample_id. Technical libraries from the same material share biological_sample_id; repeated times from the same culture have different biological_sample_id values but the same cultivation_id. One, two, three or unequal numbers of technical libraries are supported. Upload them separately as columns/files. Confirm the grouping before the app sums raw counts within each biological sample, before normalization. Already-normalized technical values are not silently summed or re-normalized.

Technical repeats do not create independent cultivations. Unknown grouping permits descriptive library exploration only. One cultivation per condition cannot separate the treatment effect from that cultivation's own effect. Imported provider p-values are not a guarantee of valid biological replication.

### 6. Normalize or fit a new comparison, only when requested
For raw counts, normalization estimates a size factor for each sample to account for sequencing depth/composition. The ratio method uses genes nonzero in all included samples; poscounts uses positive counts and can handle sparser matrices. This makes the same gene more comparable between samples; it does not make different genes directly comparable as absolute RNA abundance. Descriptive normalization creates no significance tests.

New differential-expression tests use PyDESeq2 0.5.4, implementing the DESeq2 negative-binomial count model. Select the comparison factor, group of interest, reference group and optional batch/cultivation adjustments. The app checks independent replication, repeated-culture grouping and whether the requested effects can be separated; confounded or saturated designs are rejected. Time/adjustment factors are categorical and additive. Interaction models and fold-change shrinkage are not fitted. Optional settings control low-count filtering, independent filtering and Cook's outlier filtering. Fitting occurs only after you click Fit differential expression, not during page navigation.

### 7. From reads to log2FC, pvalue and padj
**Reads -> gene counts -> combine technical libraries -> normalize -> fit the comparison -> log2FC -> p-value -> adjustment across genes -> padj and plots.**
**Step A: assign reads to genes.** After quality checks, the provider maps or assigns the sequenced RNA fragments to the chosen reference. A count table records the fragments assigned to each gene in each library. The raw-count route in this app requires nonnegative whole counts; it does not accept a BAM/FASTQ file or a table already transformed to TPM/FPKM.

**Step B: identify the independent samples.** Sum raw technical-library counts from the same collected material before normalization. Label repeated sampling times from one cultivation correctly. The number of independent cultivations determines biological replication; sequencing the same material several times does not increase it. A result TSV alone cannot reveal whether the provider used the correct statistical design. A headed sample list with biological_sample_id and cultivation_id permits checks of the recorded experimental units. Conflicting identities produce an error; fewer than two independent cultivations in a compared group produces a biological-inference error while the original provider measurements remain available for descriptive exploration. If a provider_test_unit column explicitly says technical libraries were independent test rows, the imported analysis is rejected and needs provider correction. Missing design information is shown as unverified, never silently accepted as proof of valid replication.

**Step C: normalize sequencing depth.** A size factor estimates a sample's sequencing-depth/composition difference. In the ratio method, a reference abundance is formed for each eligible gene using its geometric mean across samples; each sample's median ratio to those references gives its size factor. Normalized count = raw count / size factor. The poscounts option uses positive counts when zeros make the ordinary ratios unavailable. These values make the same gene more comparable between samples; they do not make different genes directly comparable as absolute expression. This app's PCA/log-expression display uses log2(normalized count + 1), which is a visualization transform and is not the statistical test.

**Step D: estimate a fold change and its uncertainty.** PyDESeq2 fits a negative-binomial count model: it allows counts to vary more than a simple Poisson process. It estimates gene-to-gene/within-group variability and uses the specified conditions, batches or other model terms. In an intuitive two-group summary, fold change is numerator abundance / denominator abundance, and log2FC is its base-2 logarithm. A value of +1 means about twice as much RNA in the numerator group; -1 means about half; +2 means about four times; 0 means no estimated change. The reported model estimate need not equal the logarithm of two simple group averages, especially when covariates or fold-change shrinkage are used. Confirm the provider's comparison direction. The app preserves imported log2FC values and does not recalculate them from group averages.

**Step E: calculate the gene's p-value.** For the default Wald test, the null hypothesis is that the true model coefficient for the chosen contrast is zero. The test statistic is approximately estimated log2FC / its standard error. The two-sided p-value asks: if the null model were true, how often would a test statistic at least this extreme occur? A small value is evidence against the null under the model assumptions. It is not the probability that the gene is unchanged, and 1 - pvalue is not the probability that it is changed. Invalid replication or a wrong model undermines that interpretation. Other provider tests may use a different statistic; consult their report.

**Step F: adjust for testing thousands of genes.** Testing many genes creates false positives even when no genes truly change. For Benjamini-Hochberg adjustment, sort the eligible p-values from smallest to largest. If m genes are tested, the initial rank-i adjustment is m * p(i) / i. Take the smallest such adjusted value at rank i or any later rank, and cap it at 1. This gives monotonic adjusted values in the original gene order. A synthetic three-gene example with p-values 0.001, 0.02, 0.5 gives padj 0.003, 0.03, 0.5. In a real analysis the correction covers the full eligible tested family, not just genes displayed in a plot or selected afterwards.

A rule such as **padj < 0.05** aims to control the expected proportion of false discoveries among the selected genes at 5%, under the procedure's assumptions. It does not assign a 5% probability of being false to every individual gene. Independent low-count filtering may determine which genes are included in adjustment. In DESeq2, an NA padj with an available p-value can arise from that filtering; zero-count genes, outliers or unavailable fits can also lead to missing test values. Missing values are retained as unavailable, not replaced by zero or 1. Imported adjusted values are retained with the provider's method; the app never adjusts them again when you move a plot cutoff.

**Why are volcano points near the bottom?** Its vertical axis is -log10 of the selected p-value or adjusted p-value. A value of 0.95 becomes about 0.022, 0.05 becomes about 1.30, and 0.001 becomes 3. Large p-values therefore belong near the bottom. Adjusting the displayed range does not strengthen their evidence.

**What if most padj values are above 0.05, or even above 0.95?** The analysis provides little evidence of a change for those genes after accounting for the many tests. A high padj is not proof of no effect or equivalence, and padj = 0.95 is not a 95% chance that a gene is unchanged. Large adjusted values, including many identical values, can occur with small effects, high between-sample variability, low counts, few independent cultivations or strong multiple-testing correction. They do not identify which cause applies on their own. Compare effect sizes/uncertainty, raw versus adjusted p-values, the count profiles, provider QC, replicate identities and model design. Do not increase the cutoff just to obtain significant genes. If every available padj exceeds 0.05, no genes meet that evidence threshold in this file; expression and effect-size plots can still be informative descriptively.

The app calls a higher/lower gene only when the chosen evidence is strictly below the selected threshold and the change reaches the requested size. Ordinary comparison plots include effects equal to the minimum magnitude; the Figure 17 radial calculation retains its original strict greater-than/lower-than boundary. An effect-size cutoff such as |log2FC| > 0.5 is separate from the p-value/FDR rule. Choosing unadjusted p-values can greatly increase false positives and does not fix a weak or invalid design.

### 8. Where do functional parent and child classes come from?
**Class membership is a separate annotation task. GenBank supplies identities and product descriptions; it does not supply the app's complete parent/child hierarchy.** Parent names are stored in class, child names in subclass, with one gene membership per row. The menu reads those names directly from the selected table.

The bundled BL21 catalogue is a custom exploratory classification. It combines legacy Figure 17 groups with literature-informed subsets; it is not a classification supplied or validated by Microsynth. Its development provenance is described in the repository README. The original 16 subclasses came from the supplied Figure 17 notebook. The expanded catalogue adds 31 manually assembled, literature-informed subsets: 16 parents, 47 children, 574 distinct named loci. Many papers motivate a topic; they do not establish every included gene assignment or validate BL21 regulation. Original groups cite the notebook and reference; replication/topology cites GenBank alone. Parent labels and hierarchy are custom choices.

IDs and explicit legacy aliases were matched to the annotated AM946981.2 record. Thirty-five candidate membership rows without a confident symbol match were excluded; this does not prove those genes are absent. The audit records proposed/resolved symbols, IDs, exclusions and source IDs. **Reference matching and passing software tests do not validate biological class membership. There has been no independent gene-by-gene biological review.** Treat these built-in sets as exploratory, potentially incomplete or incorrect, not exhaustive pathways/regulons or a standard enrichment database. Review memberships for scientific reporting.

### 9. Use your own functional class table
Upload it **below the optional reference annotation in the sidebar**, on any page. It replaces the built-in catalogue for all comparisons. Use either `accession, gene_id, class, subclass` (preferred) or `accession, gene, class, subclass`. Alternative parent_class/child_class headings are accepted. Replace example accessions/identifiers with your own reference's values. Both gene_id and gene may be present. Exact IDs take priority; if the result uses another ID system, unique exact gene names provide a fallback. Keep several rows if one gene belongs to several groups.

For gene symbols alone, the app resolves exact names using the matching verified reference, or the names in loaded tables if the reference is unavailable. A symbol matching multiple locus IDs is ambiguous: that membership is excluded and reported, together with unmatched symbols. Supply gene_id to remove ambiguity. No automatic transfer between strains or inferred aliases occurs. A wrong accession, blank required cell or malformed custom upload blocks radial plotting; the app never silently falls back to BL21 classes. These checks cover format/reference/identifier consistency, not biological evidence. Your source must establish the actual memberships. Both formats have sidebar examples.

### 10. How is each radial percentage calculated?
Classes are matched separately for each comparison. Exact catalogue IDs take priority. Where IDs differ, an exact, unique supplied gene name can match the catalogue name, including names under the ID heading. No spelling correction, case folding or guessed aliases are used. Ambiguous names are excluded and listed. If a gene appears once by locus ID and again by name, it is counted once. Name-based and ID-based files can therefore share one radial plot. The matching check lists ID/name counts per file. Genes outside the catalogue remain available in other plots; they are not assigned invented classes. Detailed CSVs retain source identifiers, catalogue identifiers and the matching method.

Each selected comparison is a ring; the first is outermost. Within each selected child class and ring, the denominator is the number of unique mapped gene IDs with a finite measured fold change in that comparison. The numerator is the number also passing the selected evidence cutoff and the directional fold-change cutoff. Higher and lower are counted separately: percentage = 100 * selected genes / measured mapped genes.

A measured gene without a p-value stays in the denominator but cannot qualify in either numerator. A class with no measurements is unavailable, not a zero response. Genes can belong to more than one class, so percentages must not be added together. Upload full tested tables rather than significant-only lists, which would bias the denominator. This is a descriptive fraction, not enrichment analysis, pathway activity or metabolic flux.

**Inspect the genes behind a bar.** Click a higher/lower bar (or its quiet track for a zero response) to open a compact corner panel. It shows the parent class, subclass, ring and a gene list with change-size bars, log2FC and the selected evidence measure. Search, filter or rank the list, expand the panel, and close it with the cross or Escape. Gene rows have no expandable details. The panel updates locally without rerunning the analysis or moving the page.

**Export the gene list.** Export filtered genes saves all matching rows in the chosen order, including rows beyond the current page. The CSV contains only gene_id, gene_name, parent_class, child_class, log2FC, FDR and bar. gene_id uses the reference/class-catalogue ID where available. log2FC follows the displayed comparison direction, including a flip. FDR always contains the original adjusted p-value (padj), even when the selection uses unadjusted p-values; missing values stay blank. bar identifies the comparison, ring label/description and the gene's higher/lower direction. For the all-gene views, genes below the cutoffs are marked Not selected and missing measurements are marked Not measured. Change-size mini-bars rank magnitude, not biological importance.

Up to 16 slices can be shown at once. Parent classes proceed clockwise after the top gap in activation order; subclasses retain catalogue order. The Choose slices window previews layout edits immediately without rebuilding the map. Apply to plot commits all slice/color changes together. It opens over the page and keeps your scroll position. Ring label is the short code (T1); Center description adds the longer explanation (post FB), displayed as T1: post FB. Labels, colors, order and custom export dimensions are adjustable.

### 11. What do the other pictures show?
Volcano plots compare change size with statistical evidence; MA plots add gene abundance; top-gene plots rank selected changes. PCA, correlations and expression distributions use log2(normalized count + 1). PCA centers genes, uses up to 2,000 variable genes and is exploratory, not a DESeq2 VST or a quality certificate. Separately calculated PCA panels have different axes and cannot be overlaid as one PCA; use one analysis table with normalized sample columns for all samples, or process their raw counts together for a joint analysis. Heatmaps can standardize each gene to show relative patterns. Time-course lines connect means in the chosen time order; they do not fit a time-effect test.

Use Axis limits: choose the displayed range below Choose a plot to set numeric X/Y ends. Empty fields use automatic limits; Apply axis limits saves the range, and Use automatic ranges resets it. Category axes (gene/sample names) have no numeric limits. These settings carry into the export editor. Top genes puts a gene name beside every bar, hides the redundant vertical axis and grows taller to fit more genes.

Choose files, labels, order and Columns to compare aligned panels. More columns make each panel smaller; the full figure fits the page. Separately normalized tables are not silently pooled. RNA changes do not demonstrate DNA mutations, genetic drift, causal mechanisms, protein activity or flux.

### 12. Downloads, privacy and repeatability
**Recreate a figure from its CSV.** Every main plot CSV includes readable x/y values (and z for heatmaps), the labels and series actually drawn, source values and figure settings. In a spreadsheet, filter record_type to plot_value to use the exact plotted coordinates. Heatmaps have one row per cell, with row_index and column_index. point_index preserves point/line order, including blank separators in radial polygons. Series and panel keys distinguish samples, groups and plots. Filter to source_value for the underlying table; these column names begin with source_. PCA includes grouping and the explained variance of PC1/PC2. Time courses include the actual mean-line points and individual sample dots. Distribution includes box_summary rows with the quartiles and whiskers actually used; all individual log-transformed gene values remain available too. Radial CSVs include summary percentages, drawing geometry and gene_membership rows.

figure_settings and series_settings rows store axis labels/ranges/scales, category order, legend/colors, labels, cutoff lines, radial tracks and layout in JSON columns. These are stored once, rather than repeated on every row. The library version is recorded. Keep identifiers as text when importing into other software. No RNA-seq recalculation is needed to plot the exported coordinates. PNG/SVG rendering and fonts can vary between programs even with the same data/settings. The compact radial gene-list CSV keeps its separate seven-column format explained above. Box summary calculations follow [Plotly's quartile interpolation](https://github.com/plotly/plotly.js/blob/master/src/lib/stats.js) and [box/whisker calculation](https://github.com/plotly/plotly.js/blob/master/src/traces/box/calc.js).

Downloads below the current plot contain the values used, with source IDs; settings/ZIP downloads record thresholds, direction, reference and source hashes. Radial exports also retain the class-table hash/source, resolved memberships, and ring labels/descriptions. HTML is interactive; PNG uses the chosen DPI; SVG stays sharp when resized. Open figure export editor below the plots for grid/individual/bulk selection, saved figure size in cm, text sizes like Word or PowerPoint, labels/colors, dots/lines, space around the plot, a color key, plot ranges and image detail (DPI). Update preview applies all changes together. PNG/SVG/JPEG preview the actual downloadable bytes; TIFF previews a lossless decoded image, and HTML previews the generated interactive document. Download this preview saves that rendered file. DPI changes pixel detail without changing the text-to-plot proportions. Selection ZIPs use the same formatting and preserve the previewed member exactly. Plot range offers Show all points, Zoom in on most points and Set limits myself. Zooming can leave extreme points outside the picture; a note counts them and the data download includes all genes. Very small or zero p-values can stretch the vertical scale of a volcano plot. Static export requires Chrome and Kaleido. A reusable renderer avoids opening a new Chrome instance for each preview; large selection exports still take longer.

Uploaded data and computed views stay in your server session; another user's session does not share them. Public packaged reference assets may be reused globally. NCBI receives only the accession. On a remotely hosted app, the host receives uploads; on a local installation, processing runs on the computer running Streamlit. There is no permanent storage/export unless you download files. Closing the session/server loses in-memory results. The app does not capture your screen.
"""

def literature_references(compact=False):
    refs=pd.read_csv(BytesIO(bundled_bytes("radial_literature_sources.csv")))
    if not compact:
        st.subheader("References for the BL21 functional catalogue")
        st.write("These are all 16 papers recorded in the catalogue, plus the reference and supplied notebook. Their source IDs link to the membership CSV. A source attached to a class is not a verified gene-by-gene evidence trail.")
    for source_id,title,url,scope in refs[["source_id","title","url","scope"]].itertuples(index=False,name=None):
        link='['+title+']('+url+')' if str(url).startswith('https://') else title+' (local Figure 17 notebook)'
        st.markdown('**'+source_id+'** - '+link+' - '+scope)
    st.download_button('Download sources and scope',bundled_bytes('radial_literature_sources.csv'),'radial_literature_sources.csv','text/csv',key='sources_compact' if compact else 'sources_methods',on_click='ignore')
    st.download_button('Download membership audit (including excluded symbols)',bundled_bytes('radial_catalogue_audit.csv'),'radial_catalogue_audit.csv','text/csv',key='audit_compact' if compact else 'audit_methods',on_click='ignore')


def processing_guide():
    st.title("How processing works")
    st.markdown(WORKFLOW)
    st.subheader("Methods and implementation references")
    for title,url in METHOD_REFERENCES.items(): st.markdown('['+title+']('+url+')')
    literature_references()
    st.caption("The legacy groups originated in the Figure 17 analysis notebook. Their memberships are included in the downloadable catalogue; the notebook is not required to run the app. Reference details and the catalogue date are recorded in radial_catalogue_metadata.json.")
