"""Plain-language checks for plots before drawing them."""
import numpy as np
import pandas as pd

PLOTS={'Volcano':('Gene changes','Volcano'),'MA':('Gene changes','MA'),'Top genes':('Gene changes','Top genes'),'PCA':('Sample overview','PCA'),'Correlation':('Sample overview','Correlation'),'Distribution':('Sample overview','Distribution'),'Gene expression':('Gene expression','Expression'),'Heatmap':('Gene expression','Heatmap'),'Normalized comparison':('Gene expression','Normalized comparison'),'Time course':('Gene expression','Time course'),'Radial gene functions':('Radial gene functions','Radial gene functions'),'Results table':('Results table','Results table')}

def decimal_value(text,label,minimum=0.,maximum=None):
    value=str(text).strip()
    if ',' in value:raise ValueError(label+': use a dot for decimals, for example 0.5, not a comma.')
    try:number=float(value)
    except ValueError:raise ValueError(label+': enter a number, for example 0.5.')
    if not np.isfinite(number) or number<minimum or (maximum is not None and number>maximum):raise ValueError(label+': enter a finite number between '+str(minimum)+' and '+str(maximum) if maximum is not None else label+': enter a finite number at least '+str(minimum))
    return number

def missing_for_plot(result,plot,metric='padj'):
    group,choice=PLOTS[plot];df=result.data;matrix=result.normalized_counts
    if group in ['Gene changes','Radial gene functions']:
        lfc=pd.to_numeric(df.get('log2FoldChange',pd.Series(dtype=float)),errors='coerce')
        if not lfc.notna().any():return 'Upload a tested comparison table with log2FoldChange and padj (or calculate a comparison from raw counts). A normalized-count table alone has no gene-change test.'
        if metric not in df or not (lfc.notna() & pd.to_numeric(df.get(metric),errors='coerce').notna()).any():return 'This table has no usable '+metric+' values paired with fold changes. Upload the provider comparison table with those test results, or choose the evidence measure actually supplied.'
        if choice=='MA' and ('baseMean' not in df or not pd.to_numeric(df.baseMean,errors='coerce').gt(0).any()):return 'An MA plot needs positive baseMean values (average normalized gene counts). Include that column in the comparison table.'
    elif group in ['Sample overview','Gene expression']:
        if matrix.empty:return 'Upload an analysis table with normalized values for each sequencing library, or normalize raw counts on Load & compare. Group averages and p-values alone cannot draw this plot.'
        needed=3 if choice=='PCA' else 2 if choice in ['Correlation','Normalized comparison'] else 1
        if matrix.shape[1]<needed:return f'{choice} needs at least {needed} library/sample columns in one table; this table contains {matrix.shape[1]}. Use an analysis table with normalized sample columns for the required samples, or process their raw counts together.'
        if choice=='PCA' and (np.log2(matrix+1).var(axis=1,ddof=0)>1e-12).sum()<2:return 'PCA needs at least two genes that vary between samples. These samples have too little variation to calculate it.'
        if choice=='Correlation' and (matrix.std(axis=0)<=1e-12).any():return 'Correlation needs several genes with different activity values in every sample. At least one library here has identical values for all genes; check its counts and quality report.'
        if choice=='Time course' and result.sample_metadata.empty:return 'Upload a sample list linking each library to its sampling time on Load & compare. Counts alone do not tell us the time order.'
    return None
