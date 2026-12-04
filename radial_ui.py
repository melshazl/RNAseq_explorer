"""Reference-aware radial selection with an animated local slice component."""
from pathlib import Path
import hashlib
import pandas as pd
import streamlit as st
from streamlit.components.v1 import declare_component
from .data import read_table
from .session import file_hash
from .radial import validate_mapping,align_class_mapping,summarize,radial_figure,ordered_mapping,SECTION_COLORS

_picker=declare_component('radial_slices',path=str(Path(__file__).parent/'slice_picker'))

def slice_terms(mapping):
    fallback=['#A7D8DE','#F4B6C2','#B7C9E2','#BDE0A8','#F3CEA2']
    parents=list(dict.fromkeys(mapping['class']))
    return [{'id':hashlib.sha256((p+'\0'+c).encode()).hexdigest()[:16],'parent':p,'label':c,'color':SECTION_COLORS.get(p,fallback[parents.index(p)%len(fallback)])} for p,c in mapping[['class','subclass']].drop_duplicates().itertuples(index=False,name=None)]

MAX_RADIAL_SLICES=16


def normalize_picker_state(value,fallback,terms,limit=MAX_RADIAL_SLICES):
    """Accept transient None/legacy component values without losing a valid selection."""
    fallback=fallback if isinstance(fallback,dict) else {'selected':[],'parent_order':[]}
    if isinstance(value,list):value={'selected':value,'parent_order':fallback.get('parent_order',[])}
    if not isinstance(value,dict):value=fallback
    valid_ids={t['id'] for t in terms};parents=list(dict.fromkeys(t['parent'] for t in terms))
    selected=value.get('selected')
    if not isinstance(selected,list):selected=fallback.get('selected',[])
    if not isinstance(selected,list):selected=[]
    selected=list(dict.fromkeys(x for x in selected if isinstance(x,str) and x in valid_ids))[:min(MAX_RADIAL_SLICES,max(1,int(limit)))]
    order=value.get('parent_order')
    if not isinstance(order,list):order=fallback.get('parent_order',parents)
    if not isinstance(order,list):order=parents
    order=list(dict.fromkeys(x for x in order if isinstance(x,str) and x in parents))
    order += [t['parent'] for t in terms if t['id'] in selected and t['parent'] not in order]
    order=list(dict.fromkeys(order))
    revision=value.get('revision',0)
    if not isinstance(revision,int) or revision<0:revision=0
    return {'selected':selected,'parent_order':order,'revision':revision}


def radial_view(selected,alpha,lfc,metric,style,colors):
    import json
    from .explore import render_figure
    from .radial import MODULE_ORDER
    from io import BytesIO
    from .class_mapping import BL21_ACCESSION,bundled_bytes,effective_accession,resolve_for_results
    from .performance import session_value,fingerprint,result_token
    from .methods import literature_references
    accession=effective_accession(st.session_state.get('reference',''),st.session_state.get('reference_info'))
    info=st.session_state.get('reference_info');override=st.session_state.get('class_mapping_override')
    if st.session_state.get('class_mapping_error'):
        st.error('Correct or remove the class table in the sidebar: '+st.session_state.class_mapping_error);return
    if override and override['accession']!=accession:
        st.error('The uploaded class table belongs to another reference. Replace it in the sidebar.');return
    st.caption('One selected file is one ring, first file outermost. Upload the full tested table. Percentages describe measured genes in these groups; they are not enrichment tests or proof that a pathway is switched on.')
    source=None
    with st.expander('Functional catalogue and literature'):
        if accession==BL21_ACCESSION and override is None:
            source=st.selectbox('Built-in BL21 catalogue',['Expanded functional groups (literature)','Original Figure 17 groups'],key='radial_catalogue_choice')
            st.warning('Exploratory functional groups. Gene IDs match the reference, but the memberships have not undergone independent biological review. Built-in classes apply only to BL21(DE3), AM946981.2.')
        elif override:
            st.write('Using your sidebar class table: '+override['source'])
            st.caption('Your table replaces the built-in classes. The app checks format, reference and exact identifiers, not the scientific evidence behind each membership.')
        st.caption('All references, classification limits and the full calculation are explained on How processing works.')
        literature_references(compact=True)
    if override:
        table=override['table'];origin='Uploaded class table';catalogue_hash=override['sha256']
    elif source:
        filename='bl21_literature_classes.csv' if source.startswith('Expanded') else 'bl21_curated_classes.csv'
        content=bundled_bytes(filename);catalogue_hash=file_hash(content);origin=source
        table=session_value('builtin_class_table',filename,lambda:pd.read_csv(BytesIO(content)))
        st.download_button('Download built-in membership table',content,filename,'text/csv',on_click='ignore')
    else:
        st.info('Upload a gene-to-class table below the optional reference annotation in the sidebar. The built-in mapping is restricted to *E. coli* BL21(DE3), AM946981.2. Other plots remain available without classes.');return
    resolution_key=fingerprint((catalogue_hash,accession,result_token([i.result for i in selected]),getattr(info,'sha256',None)))
    mapping,issues=session_value('resolved_classes',resolution_key,lambda:resolve_for_results(table,accession,[i.result for i in selected],info))
    if not issues.empty:
        st.warning(str(len(issues))+' class-table gene names could not be resolved uniquely. Those memberships are excluded. Use exact gene IDs to remove ambiguity.')
        st.dataframe(issues,hide_index=True,alt='Exact gene matches and unresolved memberships in the functional catalogue.')
        st.download_button('Download unresolved class memberships',issues.to_csv(index=False).encode('utf-8-sig'),'unresolved_class_memberships.csv','text/csv',on_click='ignore')
    st.session_state['class_resolution_issues']=issues
    st.session_state['active_class_mapping']=mapping
    mapping=ordered_mapping(mapping)
    matches=session_value('radial_class_matches',resolution_key,lambda:[align_class_mapping(mapping,item.result.data) for item in selected])
    counts=[];match_issues=[]
    for item,(aligned,problems) in zip(selected,matches):
        unique=aligned.drop_duplicates('catalogue_gene_id')
        counts.append({'Uploaded table':item.result.name,'Matched by ID':int(unique.class_match.eq('Exact gene ID').sum()),'Matched by name':int(unique.class_match.eq('Exact gene name').sum()),'Catalogue genes absent from this table':int(unique.source_gene_id.isna().sum())})
        if not problems.empty:match_issues.append(problems.assign(table=item.result.name))
    st.session_state['radial_match_report']=counts
    total=sum(row['Matched by ID']+row['Matched by name'] for row in counts)
    if mapping.empty or not total:
        st.error('No exact gene IDs or gene names in these tables match the selected class catalogue. Check the chosen reference, or provide a class table containing the exact IDs/names in your files. Names outside the catalogue cannot be classified automatically.');return
    st.caption('Classes match exact gene IDs first, then exact gene names. Your uploaded IDs and names stay unchanged. Genes outside this catalogue remain available in the other plots.')
    with st.expander('How genes were matched to classes'):
        st.dataframe(pd.DataFrame(counts),hide_index=True,width='stretch',alt='Exact gene matches and unresolved memberships in the functional catalogue.')
        st.caption('Counts refer to unique catalogue genes, not class memberships. A gene can belong to several classes. Missing catalogue genes are not treated as zero change.')
        if match_issues:
            problems=pd.concat(match_issues,ignore_index=True)
            st.warning('Some names are ambiguous or refer to a gene also supplied by its locus ID. Check the rows below; each locus is counted at most once.')
            st.dataframe(problems,hide_index=True,width='stretch',alt='Exact gene matches and unresolved memberships in the functional catalogue.')
            st.download_button('Download class matching checks',problems.to_csv(index=False).encode('utf-8-sig'),'class_matching_checks.csv','text/csv',on_click='ignore')
    terms=slice_terms(mapping);parents=list(dict.fromkeys(t['parent'] for t in terms))
    previous_limit=st.session_state.get('radial_slice_limit',min(MAX_RADIAL_SLICES,len(terms)))
    limit=int(previous_limit) if isinstance(previous_limit,(int,float)) and 1<=previous_limit<=MAX_RADIAL_SLICES else min(MAX_RADIAL_SLICES,len(terms))
    st.session_state['radial_slice_limit']=limit
    default=[t['id'] for t in terms if t['label'] in MODULE_ORDER][:limit] or [t['id'] for t in terms[:limit]]
    initial={'selected':default,'parent_order':list(dict.fromkeys(t['parent'] for t in terms if t['id'] in default))}
    signature=hashlib.sha256(str([t['id'] for t in terms]).encode()).hexdigest()[:12]
    saved=st.session_state.setdefault('radial_slice_selections',{}).get(signature,initial)
    picked=normalize_picker_state(saved,initial,terms,limit)
    st.session_state['radial_slice_selections'][signature]=picked
    parent_colors={t['parent']:st.session_state.get('radial_parent_colors',{}).get(t['parent'],t['color']) for t in terms}
    percents=st.session_state.get('radial_percent',True)
    if st.button('Choose slices',key='radial_open_slices',icon=':material/donut_large:'):
        epoch=st.session_state.get('radial_edit_epoch',0)+1;st.session_state['radial_edit_epoch']=epoch
        st.session_state['radial_edit_selection']=picked
        st.session_state['radial_edit_colors']=dict(parent_colors)
        st.session_state['radial_edit_limit']=limit
        st.session_state['radial_edit_percent']=percents
        slice_dialog(terms,signature,epoch)
    st.caption('Slice selection opens in a window. Its preview updates immediately; Apply to plot updates the calculated figure once. Opening/closing the window keeps your place on the page.')
    ids=picked.get('selected',[]);parent_order=[p for p in picked.get('parent_order',parents) if p in parents]
    parent_order+= [p for p in parents if p not in parent_order]
    included={(t['parent'],t['label']) for t in terms if t['id'] in ids}
    if not included:st.info('Open Choose slices, select a class or subclass, then Apply to plot.');return
    if len(included)>limit:st.warning('Select fewer slices. This map supports at most 16 slices at once.');return
    chosen=mapping[[ (p,c) in included for p,c in zip(mapping['class'],mapping.subclass)]].copy()
    chosen['_rank']=chosen['class'].map({p:i for i,p in enumerate(parent_order)})
    chosen=chosen.sort_values('_rank',kind='stable').drop(columns='_rank')
    st.session_state['radial_selected_terms']=list(chosen[['class','subclass']].drop_duplicates().itertuples(index=False,name=None))
    frames=[];ring_labels={};descriptions={}
    for item in selected:
        df=item.result.data.copy()
        df["uploaded_log2FoldChange"]=df.log2FoldChange
        df["comparison_flipped"]=bool(item.reverse)
        if item.reverse:df.log2FoldChange=-df.log2FoldChange
        frames.append((item.title,df))
        ring_labels[item.title]=item.ring_label or 'T'+str(item.index+1)
        descriptions[item.title]=item.ring_description
    summary_key=fingerprint((resolution_key,chosen[['gene_id','class','subclass']].to_csv(index=False),[(i.title,i.reverse) for i in selected],alpha,lfc,metric))
    summary,details=session_value('radial_summary',summary_key,lambda:summarize(frames,chosen,alpha,lfc,metric))
    summary=summary.copy();details=details.copy()
    summary['ring_label']=summary.time.map(ring_labels)
    summary['ring_description']=summary.time.map(descriptions)
    details['ring_label']=details.time.map(ring_labels)
    details['ring_description']=details.time.map(descriptions)
    if summary.measured_loci.eq(0).any():st.warning('Some groups have no measured genes in a selected file. They are unavailable, not zero response; see the CSV.')
    st.session_state['radial_settings']={'rings_outer_to_inner':[i.title for i in selected],'ring_labels':ring_labels,'ring_descriptions':descriptions,'classes_and_subclasses':st.session_state.radial_selected_terms,'parent_order':parent_order,'parent_colors':parent_colors,'reference':accession,'class_table_sha256':catalogue_hash,'class_source':origin,'class_filename':override['source'] if override else filename,'identifier_type':'gene_id' if 'gene_id' in table else 'gene','unresolved_symbols':len(issues),'matching_method':'Exact gene ID first, then unique exact gene name; separately for each comparison','matching_by_table':counts,'membership_validation':'Format/reference/exact identifiers checked; biological memberships are source-defined, not independently validated'}
    layout=style.get('layout',{})
    size={'width':layout['width'],'height':layout['panel_height']} if layout.get('custom') else {}
    figure_key=fingerprint((summary_key,colors,style,percents,parent_colors,ring_labels,descriptions))
    fig=session_value('radial_figure',figure_key,lambda:radial_figure(summary,colors['Higher'],colors['Lower'],names=(style['names']['Higher'],style['names']['Lower']),title=style['title'] or 'Differential gene expression map',show_percent=percents,class_colors=parent_colors,ring_labels=ring_labels,descriptions=descriptions,**size))
    st.session_state['radial_figure_json']=session_value('radial_json',figure_key,fig.to_json)
    st.session_state['active_view_key']=figure_key
    st.caption('Ring direction follows the original comparison unless Flip is selected. Change higher/lower colors in Customize figure and parent-band colors in Choose slices.')
    from .radial_inspection import inspection_data
    inspection=session_value('radial_inspection_data',figure_key,lambda:inspection_data(summary,details,alpha,lfc,metric,(style['names']['Higher'],style['names']['Lower']),(colors['Higher'],colors['Lower'])))
    st.session_state['radial_inspection_data']=inspection
    render_figure(fig,'Gene-function radial overview',style,summary,details,inspection=inspection)


@st.dialog('Choose slices',width='large',on_dismiss='ignore')
def slice_dialog(terms,signature,epoch):
    st.caption('Edit the animated preview without rebuilding the result. Apply to plot commits all changes together. Closing this window discards unapplied changes.')
    st.info('Parent classes run clockwise after the top gap in activation order. Clear and click parents in your desired order. Subclasses keep catalogue order.')
    parents=list(dict.fromkeys(t['parent'] for t in terms))
    a,b,c,d=st.columns([1,1,1.8,.65],gap='small',vertical_alignment='bottom')
    limit=a.number_input('Maximum slices',1,MAX_RADIAL_SLICES,key='radial_edit_limit')
    percents=b.checkbox('Show percentages',key='radial_edit_percent')
    if st.session_state.get('radial_edit_class') not in parents:st.session_state['radial_edit_class']=parents[0]
    parent=c.selectbox('Class to recolor',parents,key='radial_edit_class')
    palette=st.session_state['radial_edit_colors']
    color_key='radial_edit_color_'+str(epoch)+'_'+hashlib.sha256(parent.encode()).hexdigest()[:8]
    palette[parent]=d.color_picker('Class color',value=palette[parent],key=color_key)
    shown=[{**t,'color':palette[t['parent']]} for t in terms]
    draft=normalize_picker_state(st.session_state.get('radial_edit_selection'),{},shown,int(limit))
    key='radial_slice_widget_'+signature+'_'+str(epoch)
    st.session_state['radial_picker_key']=key
    picked=_picker(terms=shown,limit=int(limit),selected=draft['selected'],parent_order=draft['parent_order'],revision=draft['revision'],default=draft,key=key)
    picked=normalize_picker_state(picked,draft,shown,int(limit))
    st.session_state['radial_edit_selection']=picked
    a,b=st.columns([1,1])
    if a.button('Apply to plot',type='primary',key='radial_apply_slices'):
        st.session_state['radial_slice_selections'][signature]=picked
        st.session_state['radial_parent_colors']=dict(palette)
        st.session_state['radial_slice_limit']=int(limit)
        st.session_state['radial_percent']=percents
        st.rerun()
    if b.button('Cancel',key='radial_cancel_slices'):st.rerun()
