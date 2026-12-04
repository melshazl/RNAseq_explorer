# Functional groups for BL21(DE3) RNA-seq exploration

Reviewed 17 November 2026. Reference: AM946981.2, Escherichia coli BL21(DE3).

The expanded menu contains 16 parent classes, 47 subclasses and 574 distinct named reference loci. It retains the notebook topics and adds 31 subclasses chosen for recombinant-protein and fed-batch questions. The initial selection remains the notebook-sized core; additional groups are available in Choose slices. This is a targeted literature review and transparent manual curation, not a systematic review or a validated enrichment database.

## Why add these groups?

| Added parent | Examples of subclasses | Evidence and intended use |
|---|---|---|
| Central carbon | Glycolysis, pentose phosphate, gluconeogenesis, glyoxylate bypass, acetate production/uptake | Carbon/energy reprogramming during BL21(DE3) recombinant protein production supports inspecting these functions. [Transcriptome/proteome study](https://doi.org/10.1002/eng2.12393). BL21 dissolved-oxygen experiments support the oxygen/acetate link. [BL21 oxygen study](https://pubmed.ncbi.nlm.nih.gov/16099189/). |
| Oxygen and fermentation | Mixed-acid fermentation, alternative respiration, oxygen-response regulators | Useful when induction or feeding changes oxygen demand. The parent groups machinery and regulatory components; expression does not measure respiratory flux. [BL21 oxygen study](https://pubmed.ncbi.nlm.nih.gov/16099189/), [iron/oxygen study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9444934/). |
| Protein folding and export | Sec/Tat machinery, disulfide folding, periplasmic chaperones, degradation | Especially relevant to secreted antibody fragments. Fab RNA-seq reported a multifaceted response including stalling and envelope stress. [Fab production study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10768439/). Dsb interventions improved accumulation/stability of secreted recombinant proteins. [IGF-I study](https://pmc.ncbi.nlm.nih.gov/articles/PMC19644/), [DsbABCD study](https://pmc.ncbi.nlm.nih.gov/articles/PMC92245/). |
| Envelope stress | Cpx core components, sigma-E core components, phage-shock components | These are deliberately small component subsets, not complete target regulons. [Fab production study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10768439/), [psp operon study](https://pubmed.ncbi.nlm.nih.gov/1717346/). |
| Oxidative stress | Peroxide defense, superoxide defense, thiol/glutathione redox | Useful for examining stress during aerobic cultivation and folding. K-12 peroxide transcriptomics supports the relevance of these defenses; it does not establish the same regulatory response in BL21. [Peroxide transcriptome](https://pmc.ncbi.nlm.nih.gov/articles/PMC95351/). |
| Nutrient acquisition | Nitrogen assimilation, phosphate uptake/control, sulfur assimilation, iron uptake/storage | Helps investigate nutrient limitation and metal availability. [Sulfur/nitrogen study](https://pmc.ncbi.nlm.nih.gov/articles/PMC545709/), [PhoB study](https://pmc.ncbi.nlm.nih.gov/articles/PMC3465305/), [iron study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9444934/). |
| Growth and survival | Stringent-response core, ribosome rescue, cold/RNA adaptation, osmoprotection | Useful during induction, temperature changes and feed/osmolality shifts. [ppGpp/DksA study](https://pmc.ncbi.nlm.nih.gov/articles/PMC3078377/), [rescue-factor study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11721466/), [cold-shock transcriptome](https://pmc.ncbi.nlm.nih.gov/articles/PMC522181/), [osmotic-stress proteome](https://pmc.ncbi.nlm.nih.gov/articles/PMC1636219/). |
| Genome maintenance | SOS/repair subset, replication/topology | Includes repair markers and annotated core machinery. Changes do not prove DNA damage, mutation or genetic drift. [LexA-regulon study](https://doi.org/10.1046/j.1365-2958.2000.01826.x), [reference record](https://www.ncbi.nlm.nih.gov/nuccore/AM946981.2). |
| Cell growth and envelope | Division machinery, peptidoglycan synthesis, lipid-A/LPS transport | Annotation-defined machinery included for growth/envelope questions. The Fab paper motivates the context, not every gene membership. [Reference record](https://www.ncbi.nlm.nih.gov/nuccore/AM946981.2), [Fab study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10768439/). |

The original notebook groups also retain biosynthesis, fatty-acid degradation, transport, TCA/ATP/redox, heat/chaperones, translation and cellular-component subsets. Heat-shock engineering gives additional context for proteostasis during recombinant production. [Heat-shock intervention study](https://pmc.ncbi.nlm.nih.gov/articles/PMC4168666/).

## Membership and limits

Papers motivate which functions to inspect. Exact gene lists are author-curated functional subsets, with gene products and locus IDs checked against the provider's annotated AM946981.2 GenBank record. A paper cited for a parent is not a claim that it experimentally validated every listed BL21 target. Studies include other E. coli strains, different products and different stress conditions.

Only exact named-reference matches and explicit aliases were accepted. Verified legacy names include pckA/pck, ppsA/pps, dsbD/dipZ and skp/hlpA; rescue-factor aliases are documented in the cited literature. No prefix or fuzzy matching was used. The audit keeps requested symbols, resolved names, locus IDs and exclusions. Thirty-five candidate rows could not be linked confidently and were excluded; an excluded symbol does not establish gene absence. The exact reference hash and review date are in radial_catalogue_metadata.json.

Use the full tested gene table. Within each subclass/ring, the denominator is unique mapped loci with a measured fold change; both the chosen evidence cutoff and directional fold-change cutoff define the numerator. Missing p-values do not qualify as significant. Missing measurements are unavailable, not zero response. Subclasses can overlap and their percentages must not be added. RNA levels do not directly establish metabolic flux, protein activity or regulator activation. The core regulatory-component subsets do not represent exhaustive regulons.

For any other accession, supply a validated accession/gene_id/class/subclass table. The app does not transfer these BL21 memberships automatically.

## Reproducible files

- examples/bl21_literature_classes.csv: exact-locus membership, resolved gene symbols, product annotations and source IDs.
- examples/radial_literature_sources.csv: source titles, direct links and strain/scope notes.
- examples/radial_catalogue_audit.csv: all proposed memberships, including excluded symbols and explicit alias resolution.
- examples/radial_catalogue_metadata.json: accession, organism, reference hash and counts.

## Quality-control interpretation

Check provider read quality, mapping, ribosomal-RNA contamination, depth and batch/replicate information before interpreting any plot. PCA is exploratory and does not certify sample quality or test a biological effect. [RNA-seq best-practice guidance](https://doi.org/10.1186/s13059-016-0881-8).
