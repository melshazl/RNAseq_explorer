"""Reference verification and annotation controls; no uploaded counts go to NCBI."""
import streamlit as st
from .uploads import sidebar_upload
from .data import ValidationError,validate_accession
from .reference import fetch_reference,parse_genbank,load_annotation,annotate_result

@st.cache_data(ttl=86400,max_entries=16,show_spinner=False)
def cached_reference(accession):
    return fetch_reference(accession)


def _retry_reference():
    st.session_state.pop("reference_attempt", None)
    clear = getattr(cached_reference, "clear", None)
    if clear: clear()


def reference_controls():
    from .session import file_hash
    raw=st.session_state.get("reference", "")
    uploaded=sidebar_upload("Optional reference annotation (.gbk or .gb)", type=["gbk","gb","genbank"], key="reference_genbank", help="Upload the exact annotated GenBank file used by your provider, or leave this empty to check the accession online.")
    previous=st.session_state.get("reference_info")
    st.session_state["reference_info"]=None
    try:
        accession=validate_accession(raw)
        if not accession:
            st.info("Enter the reference accession, including version if known.")
            return
        content=uploaded.getvalue() if uploaded else None
        signature=(accession, file_hash(content) if uploaded is not None else "NCBI")
        attempted=st.session_state.get("reference_attempt")
        if not attempted or attempted[0]!=signature:
            try:
                with st.spinner("Checking the reference and organism..."):
                    info=parse_genbank(content,accession,"uploaded GenBank file") if uploaded is not None else cached_reference(accession)
                attempted=(signature,info,None)
            except (ValidationError,ValueError,OSError) as error:
                attempted=(signature,None,str(error))
            st.session_state["reference_attempt"]=attempted
        if attempted[2]:
            st.warning("Reference not verified: "+attempted[2])
        else:
            info=attempted[1]
            if info is None:raise ValidationError("Reference lookup returned no annotation. Try again or upload its GenBank file.")
            st.session_state["reference_info"]=info
            st.success("\u2713 Verified at NCBI: "+info.accession if info.source=="NCBI nucleotide record" else "\u2713 Accession matches uploaded GenBank record: "+info.accession)
            st.markdown("**Organism:** *"+info.organism+"*")
            st.caption(info.description)
            named=info.mapping.gene.fillna("").ne("").sum()
            st.caption(f"Reference has {len(info.mapping):,} locus-tag mappings; {named:,} include a gene name. Unnamed genes will keep their IDs.")
            if previous and previous.accession!=info.accession and "result" in st.session_state:
                st.warning("Reference changed. Reload your tables for this reference before plotting. The accession does not change the genome used by the provider.")
    except (ValidationError,ValueError,OSError) as error:
        st.warning("Reference not verified: "+str(error))
    st.caption("Only the accession is sent to NCBI. Results are reused; change the accession or select Retry to check again.")
    st.button("Retry reference lookup",key="retry_reference",on_click=_retry_reference)


def mapping_status(info,gene_ids=None,override=None):
    if override is not None:
        mapping=override
        source="uploaded name table"
    elif info is not None:
        mapping=info.mapping;source="verified reference"
    else:return False,"Reference unavailable: upload a matching GenBank file or optional ID-to-name table to obtain names."
    if mapping.empty or "gene" not in mapping:return False,"No gene symbols available in "+source+". An additional curated name table is needed if you want names instead of IDs."
    named=mapping.gene.fillna("").astype(str).str.strip().ne("")
    if gene_ids is None:
        return bool(named.any()),("Gene names available from "+source+"; no extra name file is required before checking your uploaded IDs. Actual matching is checked after loading.") if named.any() else "The reference has no gene symbols. Supply a name table or retain IDs."
    ids=list(map(str,gene_ids));lookup=mapping.assign(_named=named).set_index("gene_id")
    matched=sum(g in lookup.index for g in ids)
    names=sum(bool(lookup.loc[g,"_named"]) for g in ids if g in lookup.index)
    complete=matched==len(ids) and names==len(ids)
    return complete,f"{matched}/{len(ids)} uploaded IDs match {source}; {names}/{len(ids)} have names. "+("No additional name file is needed." if complete else "For names on the remaining rows, provide a curated mapping where available. You may keep IDs for genuinely unnamed genes; no file is required to continue plotting IDs.")

def annotation_controls():
    st.subheader("Gene names: extra upload is optional")
    st.write("Names already supplied in your table are kept. This includes gene names in an ID column, such as dnaK or gltP, when the chosen reference or its catalogue recognizes them. Complete named tables skip automatic ID-to-name assignment. For tables that still need names, the checked reference or an optional matching name table can supply them. Original identifiers and numerical results stay unchanged.")
    upload=st.file_uploader("OPTIONAL: ID-to-name table (leave empty when the reference maps your IDs)",type=["csv","tsv","txt"],key="gene_mapping_upload")
    st.session_state["annotation_override"]=None
    invalid=False
    if upload:
        try:
            from .performance import session_value
            m=session_value("name_table", upload.getvalue(), lambda: load_annotation(upload,upload.name))
            from .session import file_hash
            st.session_state["annotation_override"]={"mapping":m,"source":upload.name,"sha256":file_hash(upload.getvalue()),"reference":st.session_state.get("reference","")}
        except ValidationError as e:st.error("\u2717 Name-table error: "+str(e));invalid=True
    result=st.session_state.get("result")
    ids=None  # Availability only here; each loaded table is audited below the uploads.
    override=st.session_state.get("annotation_override")
    loaded=st.session_state.get("comparisons") or ([result] if result is not None else [])
    supplied=loaded and all(getattr(r,"annotation_report",{}).get("automatic_name_assignment") is False for r in loaded)
    good,message=(True,"Loaded tables already supply gene names. Automatic ID-to-name assignment was skipped; no extra name table is needed.") if supplied and not override else mapping_status(st.session_state.get("reference_info"),ids,override["mapping"] if override else None)
    if not invalid:
        if good:st.success("\u2713 "+message)
        else:st.markdown(":red[\u2717 "+message+"]")
    if ids is None:st.caption("This checks annotation availability. After loading, choose any uploaded table under Check the files to see its actual matches and missing names.")
    with st.expander("Optional name-table format and example"):
        st.code("gene_id,gene,product\nB21_00001,thrL,thr operon leader peptide\nB21_00002,thrA,homoserine dehydrogenase / aspartate kinase",language="text")
        st.caption("Use gene_id, locus_tag or ID for the unique identifier column. gene contains the symbol; product and protein_id are optional. IDs must match the result table exactly. Gene names can repeat. Do not align rows by their order. If GenBank genuinely has no symbol, do not invent one or substitute a product description.")
        from pathlib import Path
        p=Path(__file__).resolve().parents[1]/"examples/annotation_example.tsv"
        st.download_button("Download optional gene-name table example",p.read_bytes(),"annotation_example.tsv","text/tab-separated-values",key="name_table_example")


def apply_annotation(result,explicit=None):
    from .session import file_hash
    override=st.session_state.get("annotation_override")
    info=st.session_state.get("reference_info")
    accession=st.session_state.get("reference","")
    provenance={}
    from .class_mapping import detect_supplied_names, effective_accession
    if explicit is None and not (override and override["reference"]==accession) and detect_supplied_names(result,effective_accession(accession,info),info):
        result.annotation_report={"source":"Names supplied in uploaded table","rows":len(result.data),"named_rows":len(result.data),"automatic_name_assignment":False,"identifier_kind":result.identifier_kind}
        result.warnings.append("Gene names were supplied in this table and were kept as provided. No automatic ID-to-name assignment was applied. Class membership is checked separately using exact matches.")
        return
    if explicit is not None:
        m=explicit;source="uploaded ID-to-name table"
    elif override and override["reference"]==accession:
        m=override["mapping"];source=override["source"];provenance={k:v for k,v in override.items() if k!="mapping"}
    elif info and (info.accession==accession or ("." not in accession and info.accession.split(".")[0]==accession)):
        m=info.mapping;source=info.source;provenance={"accession":info.accession,"organism":info.organism,"sha256":info.sha256}
    else:
        if "gene" not in result.data or result.data.gene.isna().any():result.warnings.append("Some genes have no name. Verify/upload the matching GenBank reference or provide a locus_tag-to-gene table. IDs remain available.")
        return
    report=annotate_result(result,m,source)
    result.annotation_report={**report,**provenance}
    result.annotation_mapping=m.copy()


def annotation_issues(result):
    """One explicit reason per unnamed/conflicting gene, without changing measurements."""
    import pandas as pd
    data=result.data;mapping=getattr(result,'annotation_mapping',None)
    lookup=mapping.set_index('gene_id') if mapping is not None else None
    rows=[]
    for row in data.to_dict('records'):
        gene_id=str(row['gene_id']);gene=row.get('gene');named=pd.notna(gene) and bool(str(gene).strip()) and (str(gene).strip()!=gene_id or getattr(result,'identifier_kind','gene_ids')=='gene_symbols' or getattr(result,'annotation_report',{}).get('automatic_name_assignment') is False or gene_id in getattr(result,'supplied_symbol_ids',set()))
        matched=lookup is not None and gene_id in lookup.index
        expected=lookup.loc[gene_id].get('gene') if matched else None
        reference_named=pd.notna(expected) and str(expected).strip()!=''
        conflict=named and reference_named and str(gene).strip()!=str(expected).strip()
        if named and not conflict:continue
        if conflict:reason='Uploaded gene name differs from the annotation; the uploaded name was kept'
        elif matched and not reference_named:reason='ID matched the annotation, but this gene has no name in that annotation'
        elif lookup is not None:reason='Gene ID was not found in the annotation'
        else:reason='No gene name in this table; no ID-to-name mapping was applied'
        product=row.get('product')
        if (pd.isna(product) or not str(product).strip()) and matched:product=lookup.loc[gene_id].get('product')
        rows.append({'gene_id':gene_id,'uploaded_gene':gene if named else '', 'annotation_gene':expected if reference_named else '', 'reason':reason,'product':product if pd.notna(product) else ''})
    return pd.DataFrame(rows,columns=pd.Index(['gene_id','uploaded_gene','annotation_gene','reason','product']))


def mapping_feedback(result,key='current'):
    from .performance import session_value
    issues=session_value("annotation_issues", (id(result),getattr(result,"annotation_report",{})), lambda: annotation_issues(result))
    n=len(result.data)
    names=result.data.get('gene')
    missing=0 if issues.empty else int(issues.uploaded_gene.eq('').sum())
    named=n-missing
    st.caption('Gene names describe gene rows, not individual sequencing libraries. Every sample column in this selected table uses the same gene labels.')
    if issues.empty and n:st.success(f"\u2713 All {n} gene rows have names. No extra name table is needed.")
    elif missing:
        noun="row is" if missing==1 else "rows are"
        st.markdown(f":red[\u2717 Gene names cover {named}/{n} rows in this table. The {missing} unnamed {noun} listed below. An ID can match correctly even when its annotation has no gene name; you can keep using that ID.]")
    else:st.warning('Some uploaded names disagree with the annotation. Check the differences listed below.')
    if not issues.empty:
        st.dataframe(issues,hide_index=True,width="stretch",alt='Genes with missing or conflicting names in the selected annotation.')
        st.download_button('Download genes needing a name check (CSV)',issues.to_csv(index=False).encode('utf-8-sig'),'gene_name_checks.csv','text/csv',key='annotation_issues_'+str(key))
