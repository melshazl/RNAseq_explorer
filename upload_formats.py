"""Content-based adapters for provider tables without relying on directories."""
from io import StringIO
from pathlib import Path
import pandas as pd
from .data import read_table,load_metadata,load_counts,load_results,ValidationError

def load_sample_sheet(source,filename=None,headerless=False,value_column="group"):
    if headerless:
        raise ValidationError("Sample lists need a header row. Add sample_id and group (or condition/time), then upload again. The first sample must be a data row, not a column heading.")
    df=read_table(source,filename)
    if not any(c in df for c in ["sample_id","sample","Sample","SampleID","sampleNames"]):
        raise ValidationError("Sample list is missing its header row or sample_id column. Use sample_id,condition,time,biological_sample_id,cultivation_id as headings; see the example. Do not upload two unlabeled columns.")
    if {"sampleNames","sampleConditions"}.issubset(df):
        df=df.rename(columns={"sampleNames":"sample_id","sampleConditions":"group","sampleFiles":"count_file"})
    return load_metadata(StringIO(df.to_csv(index=False)),filename="samples.csv")

def align_sheet(metadata,samples,allow_extra=False):
    samples=list(samples);meta=metadata.copy()
    if not set(samples).issubset(meta.index):
        # Only formatting aliases, never biological grouping. Refuse collisions.
        normalize=lambda x:str(x).replace("-","_")
        candidates={}
        for key,row in meta.iterrows():
            aliases={normalize(key)}
            if "count_file" in meta and pd.notna(row.count_file):aliases.add(normalize(Path(str(row.count_file).replace(chr(92),"/").rsplit("/",1)[-1]).stem))
            for alias in aliases:
                if alias in candidates and candidates[alias]!=key:raise ValidationError("Library names become ambiguous after hyphen/underscore matching. Use exact, unique sample_id values.")
                candidates[alias]=key
        keys=[candidates.get(normalize(s)) for s in samples]
        if any(k is None for k in keys) or len(set(keys))!=len(keys):raise ValidationError("The sample list does not uniquely match every uploaded library column. Check sample_id (or sampleNames) and filename aliases.")
        selected=meta.loc[keys].copy();selected["original_sample_id"]=keys;selected.index=pd.Index(samples,name="sample_id")
        if not allow_extra and len(meta)!=len(samples):raise ValidationError("The count table and sample list have different numbers of libraries. Upload the complete count set or remove unused sample rows.")
        return selected
    if not allow_extra and set(samples)!=set(meta.index):raise ValidationError("Some sample-list libraries have no count column. Upload their counts or remove those sample rows.")
    return meta.reindex(samples)

def load_library_counts(source,filename):
    if Path(filename).suffix.lower()!=".counts":return load_counts(source,filename)
    raw=source.getvalue() if hasattr(source,"getvalue") else source if isinstance(source,bytes) else Path(source).read_bytes()
    try:df=pd.read_csv(StringIO(raw.decode("utf-8-sig")),sep="\t",header=None,dtype=str)
    except Exception as e:raise ValidationError("A .counts file must contain two tab-separated columns: gene ID then whole count.") from e
    if df.shape[1]!=2:raise ValidationError("A .counts file must have exactly two columns and no header.")
    df.columns=["gene_id",Path(filename).stem]
    return load_counts(StringIO(df.to_csv(index=False)),filename="counts.csv")

def load_normalized(source,filename):
    df=read_table(source,filename)
    if "log2FoldChange" in df or "padj" in df:raise ValidationError("This file contains a tested comparison. Choose the analysis-table route instead.")
    # Reuse sample/ID validation while preserving values: no second normalization.
    df["log2FoldChange"]=float("nan");df["padj"]=float("nan")
    r=load_results(StringIO(df.to_csv(index=False)),filename=filename)
    if r.normalized_counts.empty:raise ValidationError("No normalized sample columns recognised. Use Microsynth-style R2_S2_1 or sample_<library ID> headers; exclude group means and PC columns.")
    r.warnings.append("Already-normalized values were imported unchanged. No statistical test or second normalization was performed.")
    return r
