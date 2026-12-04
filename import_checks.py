"""Checks supported by supplied sample identities; never infer biology from suffixes."""
import numpy as np
import pandas as pd
from .data import ValidationError


def imported_design_check(result):
    meta=result.sample_metadata
    status={'status':'not_verified','errors':[],'note':"The result TSV does not record how the provider fitted its test. Sample names and p-values cannot prove biological independence. A sample list with biological_sample_id and cultivation_id lets the app check the recorded cultivations."}
    if meta.empty or 'biological_sample_id' not in meta:return status
    required=['biological_sample_id']+(['cultivation_id'] if 'cultivation_id' in meta else [])
    for c in required:
        if meta[c].isna().any() or meta[c].astype(str).str.strip().eq('').any():raise ValidationError('Fill '+c+' for every sample-list row. Do not leave replicate identity blank.')
    for name,g in meta.groupby('biological_sample_id',sort=False):
        for c in ['cultivation_id','time','condition','treatment','group']:
            if c in g and g[c].dropna().astype(str).nunique()>1:raise ValidationError('Sample list conflict: '+str(name)+' has different '+c+' values. Technical libraries from one collected sample must have the same culture, time and condition.')
    repeated=meta.biological_sample_id.duplicated(keep=False)
    if repeated.any() and 'provider_test_unit' in meta:
        units=meta.loc[repeated,'provider_test_unit'].fillna('').astype(str).str.lower().str.strip()
        if units.isin(['library','technical_library','technical replicate']).any():
            raise ValidationError('The sample list says technical libraries were independent rows in the provider test. Request a corrected analysis: combine technical raw counts per biological sample and use independent cultivations. The app cannot repair those imported p-values.')
    group=next((c for c in ['condition','treatment','group'] if c in meta),None)
    if not group or 'cultivation_id' not in meta:return status
    selected=list(result.comparison or ())
    if selected and not set(selected).issubset(set(meta[group].astype(str))):
        actual=list(meta[group].dropna().astype(str).unique())
        if len(actual)==2:selected=actual  # Names may have been changed for display; counts do not depend on direction.
        else:return {**status,'note':'The sample-list group names do not identify both groups in this file comparison. Use matching condition/group labels to check cultivation counts.'}
    relevant=meta[meta[group].astype(str).isin(selected)] if selected else meta
    numbers=relevant.groupby(group).cultivation_id.nunique().to_dict()
    status['cultivations_per_group']={str(k):int(v) for k,v in numbers.items()}
    if len(numbers)>=2 and any(n<2 for n in numbers.values()):
        status.update(status='insufficient_biological_replication',errors=['The sample list records fewer than two independent cultivations in at least one compared group. Technical repeats do not supply biological replication. Imported p-values cannot demonstrate a reproducible treatment effect; any plots of them are descriptive provider results. Obtain independent cultivations and a valid re-analysis for biological conclusions.'])
    else:status.update(status='cultivations_listed',note='At least two independent cultivations are listed per group. This checks the sample identities, not whether the provider modeled batches, pairing or repeated times correctly.')
    return status


def measurement_summary(result):
    d=result.data;available=d.padj.dropna()
    return {'rows':len(d),'available_padj':len(available),'missing_padj':int(d.padj.isna().sum()),'padj_below_005':int(available.lt(.05).sum()),'padj_above_095':int(available.gt(.95).sum())}


def measurement_help(result):
    import streamlit as st
    with st.expander('Understand the numbers in this table'):
        s=measurement_summary(result)
        st.write(f"{s['rows']:,} gene rows; {s['available_padj']:,} have an adjusted p-value; {s['missing_padj']:,} have no adjusted test result. {s['padj_below_005']:,} have padj below 0.05; {s['padj_above_095']:,} have padj above 0.95.")
        st.caption('These counts describe the provider table, before a fold-change cutoff. They do not verify biological replication.')
        st.write('pvalue is the evidence from one gene test. padj adjusts for testing many genes. A large padj means this test does not provide enough evidence of a change; padj = 0.95 does not mean a 95% chance that the gene is unchanged. NA means no adjusted test result, not zero change.')
        if s['available_padj'] and not s['padj_below_005']:st.info('No gene in this table meets padj < 0.05. You can explore expression and effect sizes, but this table supplies no significant genes at that cutoff. This does not prove that the conditions are equivalent.')
        libs=list(result.normalized_counts.columns);means=list(result.group_means.columns)
        st.write('Individual normalized library columns: '+(', '.join(libs) if libs else 'none recognized')+'. These values account for sequencing depth and can be fractional. They measure RNA abundance, not gene copy number or absolute molecules per cell.')
        if means:st.write('Group-average columns: '+', '.join(means)+'. These summaries are not extra samples or replicates.')
        checks=result.sample_metadata.attrs.get('group_mean_checks',{})
        if checks and all(checks.values()):st.success('The supplied group averages agree with the arithmetic means of their individual library columns (within rounding tolerance).')
        if 'baseMean' in result.data:
            same=False
            if libs:
                expected=result.normalized_counts.mean(axis=1)
                observed=result.data.set_index('gene_id').baseMean.reindex(expected.index)
                same=bool(np.allclose(expected,observed,rtol=1e-5,atol=1e-3,equal_nan=True))
            st.write('baseMean is the mean normalized count for this gene across the samples used by the provider analysis, rather than a mean across different genes.'+(' In this file it agrees with the mean across the displayed library columns.' if same else ' It can include samples not displayed in a particular comparison; consult the provider if it differs from the shown averages.'))
        st.page_link('app_pages/processing.py',label='Read the workflow and term definitions')
