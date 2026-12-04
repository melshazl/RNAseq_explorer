"""Reference-specific functional memberships, independent of gene-name annotation."""
from functools import lru_cache
from pathlib import Path
import pandas as pd
from .data import ValidationError, read_table
from .radial import validate_mapping
BL21_ACCESSION = "AM946981.2"
EXAMPLES = Path(__file__).resolve().parents[1] / "examples"

@lru_cache(maxsize=12)
def bundled_bytes(name):
    """Only public, packaged reference assets are shared between sessions."""
    if Path(name).name != name: raise ValueError("Expected a packaged filename.")
    return (EXAMPLES / name).read_bytes()

def effective_accession(requested, reference=None):
    requested = str(requested).strip()
    if reference and reference.accession.split(".")[0] == requested: return reference.accession
    return requested

def read_class_table(content, filename, accession):
    """Accept stable IDs or exact symbols. Do not infer functional membership."""
    table = read_table(content, filename).rename(columns={"parent_class": "class", "child_class": "subclass"})
    required = {"accession", "class", "subclass"}
    if not required.issubset(table) or not ({"gene_id", "gene"} & set(table)):
        raise ValidationError("Class table needs accession, class, subclass, and either gene_id or gene. Download an example below.")
    if table.columns.duplicated().any(): raise ValidationError("Use either class/subclass or parent_class/child_class headings, without duplicate columns.")
    for column in required | ({"gene_id", "gene"} & set(table)): table[column] = table[column].astype("string").str.strip()
    identifier = "gene_id" if "gene_id" in table else "gene"
    for column in required | {identifier}:
        if table[column].isna().any() or table[column].eq("").any(): raise ValidationError("Fill every " + column + " value in the class table.")
    if table.empty: raise ValidationError("The class table contains no memberships.")
    if not table.accession.eq(accession).all():
        raise ValidationError("Class-table accession does not match " + accession + ". Supply a table for the exact reference/version; memberships are never transferred between strains.")
    return table.drop_duplicates([identifier, "class", "subclass"])

def resolve_class_table(table, accession, gene_names):
    """Resolve symbol-only memberships to unique loci; exclude ambiguous names."""
    if "gene_id" in table: return validate_mapping(table, accession), pd.DataFrame(columns=pd.Index(["gene", "reason"]))
    names = gene_names[["gene_id", "gene"]].dropna().copy()
    for column in names: names[column] = names[column].astype(str).str.strip()
    names = names[names.gene.ne("") & names.gene_id.ne("")].drop_duplicates()
    counts = names.groupby("gene").gene_id.nunique()
    ambiguous = set(counts[counts.gt(1)].index); known = set(names.gene)
    issues = [{"gene": symbol, "reason": "Gene symbol matches multiple locus IDs; supply gene_id" if symbol in ambiguous else "No exact gene symbol match; supply the matching ID/name annotation"} for symbol in table.gene.drop_duplicates() if symbol in ambiguous or symbol not in known]
    names = names[~names.gene.isin(ambiguous)]
    mapping = table.merge(names, on="gene", how="inner", validate="many_to_one")
    return validate_mapping(mapping, accession), pd.DataFrame(issues, columns=pd.Index(["gene", "reason"]))

def detect_supplied_names(result, accession, reference=None):
    """Recognize supplied labels without converting or replacing source identifiers."""
    data = result.data
    if "gene" in data and data.gene.fillna("").astype(str).str.strip().ne("").all():
        return True
    sources=[]
    if reference and effective_accession(accession, reference) == reference.accession:
        sources.append(reference.mapping)
    if accession == BL21_ACCESSION:
        from io import BytesIO
        sources.append(pd.read_csv(BytesIO(bundled_bytes("bl21_literature_classes.csv"))))
    if not sources: return False
    known=pd.concat(sources,ignore_index=True)
    symbols = set(known.gene.dropna().astype(str).str.strip()) - {""}
    ids = data.gene_id.astype(str)
    exact_names = ids.isin(symbols)
    locus_ids = ids.isin(known.gene_id.astype(str))
    if accession == BL21_ACCESSION:
        # Recognize the locus-ID format; never infer a gene or class from it.
        locus_ids |= ids.str.fullmatch(r"B21_\d+")
    if exact_names.any() and not locus_ids.any():
        # ID is the provider's label column. Keep every label as supplied; only
        # exact, unambiguous catalogue symbols are eligible for class matching.
        data = data.copy()
        if "gene" in data: data["gene"] = data.gene.fillna("").mask(data.gene.fillna("").eq(""), data.gene_id)
        else: data["gene"] = data.gene_id
        result.data = data
        result.identifier_kind = "gene_symbols"
        return True
    if exact_names.any():
        result.supplied_symbol_ids=set(ids[exact_names])
        # Mixed locus IDs and names: retain the known names before filling gaps.
        data = data.copy()
        if "gene" not in data: data["gene"] = pd.NA
        empty = data.gene.fillna("").astype(str).str.strip().eq("")
        data.loc[exact_names & empty, "gene"] = data.loc[exact_names & empty, "gene_id"]
        result.data = data
    return False


def resolve_for_results(table, accession, results, reference=None):
    # A verified reference supplies canonical identities for the class catalogue.
    # Without one, exact supplied symbols can resolve a symbol-only class table.
    if reference and effective_accession(accession, reference) == reference.accession:
        names = reference.mapping
        if "gene_id" not in table and "gene" in table:
            # A reference with incomplete name annotations must not disable
            # exact names already supplied in the results/class catalogue.
            present=set(names.gene.dropna().astype(str))
            provided=set().union(*(set(r.data.gene_id.astype(str)) | (set(r.data.gene.dropna().astype(str)) if "gene" in r.data else set()) for r in results))
            extra=table.loc[table.gene.isin(provided-present),["gene"]].drop_duplicates()
            names=pd.concat([names,extra.assign(gene_id=extra.gene)],ignore_index=True)
    else:
        frames = [r.data[["gene_id", "gene"]] for r in results if "gene" in r.data]
        if "gene" in table:
            symbols = set(table.gene.dropna().astype(str))
            frames += [r.data.loc[r.data.gene_id.isin(symbols), ["gene_id"]].assign(gene=lambda d:d.gene_id) for r in results]
        names = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=pd.Index(["gene_id", "gene"]))
    if "gene_id" not in table and not (reference and effective_accession(accession, reference) == reference.accession):
        # A symbol-only catalogue has no locus IDs of its own. Use its exact
        # symbols as keys; match each comparison separately, so different
        # provider IDs across files do not create false name ambiguities.
        observed=set(names.gene.dropna().astype(str)) if "gene" in names else set()
        keys=table.loc[table.gene.isin(observed),["gene"]].drop_duplicates()
        names=keys.assign(gene_id=keys.gene)
    mapping, issues = resolve_class_table(table, accession, names)
    if "gene" not in mapping and not names.empty:
        unique = names[["gene_id", "gene"]].dropna().drop_duplicates()
        unique = unique[~unique.gene_id.duplicated(keep=False)]
        mapping = mapping.merge(unique, on="gene_id", how="left", validate="many_to_one")
    return mapping, issues
