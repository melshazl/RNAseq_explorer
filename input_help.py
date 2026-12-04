from pathlib import Path
import pandas as pd
import streamlit as st
EXAMPLES=Path(__file__).resolve().parents[1]/"examples"

def replicate_file_help():
    st.info("Choose either ONE combined count table or SEVERAL count tables. Each sequencing library, including every technical repeat, gets its OWN column. Column names must be unique across all files. Alternatively upload one headerless .counts file per library: its filename without .counts becomes its library ID. Never average technical repeats yourself.")
    st.markdown("**Raw-count column names are your choice.** For example: `cultureA_t1_lib1`, `cultureA_t1_lib2`, `cultureB_t1_lib1`. The sample list's `sample_id` must match exactly. Every file needs the same gene IDs, with real zero counts instead of blanks; gene rows may be reordered. Do not repeat a library column across files. The app reports duplicates, missing genes/counts, missing sample rows and conflicting group labels.")
    st.code("gene_id,cultureA_t1_lib1,cultureA_t1_lib2,cultureB_t1_lib1\nB21_00001,10,12,20\nB21_00002,50,60,40",language="text")
    st.code("sample_id,biological_sample_id,cultivation_id,time,condition\ncultureA_t1_lib1,cultureA_time1,cultureA,time1,ramp\ncultureA_t1_lib2,cultureA_time1,cultureA,time1,ramp\ncultureB_t1_lib1,cultureB_time1,cultureB,time1,constant",language="text")
    st.caption("The first two libraries share biological_sample_id because they repeat one culture collected at one time. A later time needs a different biological_sample_id but the same cultivation_id. One or any unequal number of libraries is allowed; names/suffixes do not establish biological independence.")
    st.caption("For normalized/tested tables keep provider values. Recognized library columns use R2_S2_1-style names or sample_<your_library_ID>. Other names ending in a number, such as GFP-Batch-1, are recognized when their block agrees with the following group average. Group-average columns such as A_T1 and gene-level PC columns are not individual libraries.")

def input_preview(kind):
    selected=[("Whole read counts", "counts.csv")] if kind.startswith("Whole") else [("Tested comparison", "DiffGene_results_example.tsv")]
    st.markdown("**Example file contents for this choice**")
    st.caption("Expression numbers are synthetic. The comparison example follows the header and column order of the supplied Microsynth A_T1-versus-B_T1 table; no experimental values are offered as a preset.")
    for label,name in selected:
        with st.expander(label,expanded=len(selected)==1):
            p=EXAMPLES/name
            frame=pd.read_csv(p,sep="\t" if name.endswith('.tsv') else ',').head(3)
            st.dataframe(frame,hide_index=True,width="stretch",alt='Example columns and synthetic values for the selected input format.')
            st.code(" | ".join(frame.columns),language="text")
            st.download_button("Download this "+label.lower()+" example",p.read_bytes(),name,"text/plain",key="choice_example_"+name)
    if kind.startswith("An analysis"):st.write("Required: ID/gene_id, log2FoldChange and padj. Keep baseMean for MA plots, pvalue for unadjusted tests, and normalized library columns for expression plots. Gene names can be added from the checked reference.")
    elif kind.startswith("Whole"):st.write("Upload whole, unnormalized gene read counts. TPM, FPKM and already-normalized expression are not raw counts, even when some values are whole numbers.")
