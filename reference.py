"""Verify nucleotide records and add names without changing source statistics."""
from dataclasses import dataclass
from io import StringIO
import hashlib
import pandas as pd
from .data import ValidationError,validate_accession,read_table

@dataclass
class Reference:
    accession: str
    organism: str
    description: str
    mapping: pd.DataFrame
    sha256: str
    source: str

def parse_genbank(content,requested,source="uploaded GenBank"):
    from Bio import SeqIO
    requested=validate_accession(requested)
    if not requested:raise ValidationError("Enter the reference accession first.")
    raw=content if isinstance(content,bytes) else content.encode()
    try: records=list(SeqIO.parse(StringIO(raw.decode("utf-8-sig")),"genbank"))
    except (ValueError,UnicodeError) as e:raise ValidationError("This is not a readable annotated GenBank file. Upload .gbk/.gb, not FASTA sequence alone.") from e
    matched=[r for r in records if r.id==requested or ("." not in requested and r.id.split(".")[0]==requested)]
    if len(matched)!=1:raise ValidationError("The GenBank record does not uniquely match accession/version "+requested+". Check the exact reference used by the provider.")
    record=matched[0];organism=record.annotations.get("organism","")
    if not organism:raise ValidationError("This record has no organism name, so its identity could not be verified.")
    rows={}
    for feature in record.features:
        q=feature.qualifiers
        tags=q.get("locus_tag",[])
        if not tags:continue
        for tag in tags:
            row=rows.setdefault(tag,{"gene_id":tag,"gene":set(),"protein_id":set(),"product":set()})
            for key in ["gene","protein_id","product"]:row[key].update(v.strip() for v in q.get(key,[]) if v.strip())
    mapping=pd.DataFrame([{k:"; ".join(sorted(v)) if isinstance(v,set) else v for k,v in row.items()} for row in rows.values()],columns=pd.Index(["gene_id","gene","protein_id","product"]))
    return Reference(record.id,organism,record.description,mapping,hashlib.sha256(raw).hexdigest(),source)

def fetch_reference(accession):
    import requests
    accession=validate_accession(accession)
    if not accession:raise ValidationError("Enter a nucleotide accession, including its version if known.")
    try:
        with requests.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",params={"db":"nuccore","id":accession,"rettype":"gbwithparts","retmode":"text","tool":"RNAseqExplorer"},timeout=(5,25),stream=True) as response:
            response.raise_for_status();parts=[];size=0
            for part in response.iter_content(65536):
                size+=len(part)
                if size>25*1024*1024:raise ValidationError("This reference is too large for automatic retrieval. Upload its annotation mapping instead.")
                parts.append(part)
        return parse_genbank(b"".join(parts),accession,"NCBI nucleotide record")
    except requests.RequestException as e:raise ValidationError("NCBI could not be reached or did not return this accession. Check the accession and connection, or upload the provider's .gbk file. No reference has been verified.") from e

def load_annotation(source,filename=None):
    df=read_table(source,filename)
    key=next((c for c in ["gene_id","locus_tag","ID","GeneID","Geneid"] if c in df),None)
    if key is None:raise ValidationError("The name table needs gene_id or locus_tag plus gene, with optional protein_id/product.")
    df=df.rename(columns={key:"gene_id"}) if key!="gene_id" else df
    df["gene_id"]=df.gene_id.astype("string").str.strip()
    if df.gene_id.isna().any() or df.gene_id.eq("").any():raise ValidationError("Name-table gene IDs cannot be blank.")
    if df.gene_id.duplicated().any():raise ValidationError("Name-table IDs must be unique. Gene names may repeat; IDs must not.")
    if not any(c in df for c in ["gene","product","protein_id"]):raise ValidationError("Add a gene, product or protein_id column to the ID mapping.")
    return df[["gene_id"]+[c for c in ["gene","protein_id","product"] if c in df]]

def annotate_result(result,mapping,source):
    if mapping.gene_id.duplicated().any():raise ValidationError("Annotation IDs must be unique.")
    data=result.data.copy();lookup=mapping.set_index("gene_id").replace(r"^\s*$",pd.NA,regex=True);matched=data.gene_id.isin(lookup.index)
    conflicts=0
    for col in ["gene","protein_id","product"]:
        if col not in lookup:continue
        added=data.gene_id.map(lookup[col]).replace(r"^\s*$",pd.NA,regex=True)
        if col in data:
            existing=data[col].replace(r"^\s*$",pd.NA,regex=True)
            conflicts+=int((existing.notna()&added.notna()&existing.ne(added)).sum())
            data[col]=existing.fillna(added)
        else:data[col]=added
    result.data=data
    named=data.get("gene",pd.Series(pd.NA,index=data.index)).notna()
    report={"source":source,"rows":len(data),"matched_ids":int(matched.sum()),"named_rows":int(named.sum()),"unmatched_ids":int((~matched).sum()),"existing_annotation_conflicts":conflicts}
    result.warnings.append(f"Gene names: {int(named.sum())} of {len(data)} rows named; {int((~matched).sum())} IDs absent from {source}. Original IDs and numerical results are unchanged.")
    if not matched.any() and len(data):result.warnings.append("No uploaded gene IDs match this annotation. Check the reference/version and ID system, or upload the provider's ID-to-name crosswalk. No names were guessed.")
    if conflicts:result.warnings.append(f"{conflicts} existing annotation values differ from the new mapping. Existing uploaded names/descriptions were retained; confirm the reference/version before interpretation.")
    return report
