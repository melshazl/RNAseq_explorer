import io,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from . import plots
from .data import classify_results,read_table
from .session import csv_bytes,file_hash
from .radial import validate_mapping,summarize,radial_figure

def plot_coordinates(fig):
    from .plot_data import figure_data
    frame=figure_data(fig)
    return frame.loc[frame.record_type.eq('plot_value')].copy()


def download_values(data):
    if "source_padj" in data and "padj" in data:
        data=data.copy();data["selected_evidence_value"]=data.padj;data["padj"]=data.source_padj
        data["selected_evidence_type"]=st.session_state.get("thresholds",{}).get("metric","padj")
    return data

def render_figure(fig,title,style,data,details=None,inspection=None):
    data=download_values(data)
    if title!="Gene-function radial overview":plots.style_figure(fig,title=style["title"] or title,x_label=style["x"] or None,y_label=style["y"] or None,font_size=style["font"],height=style["height"])
    if st.session_state.get("thresholds",{}).get("metric")=="pvalue":
        for t in fig.data:
            if t.hovertemplate:t.hovertemplate=t.hovertemplate.replace("Adjusted p", "Unadjusted p")
    renames=style["names"]
    for trace in fig.data:
        if trace.name in renames: trace.name=renames[trace.name]

    if inspection is not None:
        from .radial_inspection import inspection_html
        from .performance import session_value
        document=session_value("radial_inspection_html",st.session_state.get("active_view_key"),lambda:inspection_html(fig,inspection))
        st.iframe(document,height="content",width="stretch",alt="Radial gene map: click a bar to inspect, rank and export its genes")
    else:
        st.plotly_chart(fig,width="stretch",theme=None,config={"displaylogo":False,"modeBarButtonsToRemove":["toImage"]},key="radial_result_chart",alt='Expression differences for the selected samples; use labels and the data download to inspect individual values.')
    from .plot_data import figure_data,csv_bytes as plot_csv_bytes
    data_settings={"radial":st.session_state.get("radial_settings"),"thresholds":st.session_state.get("thresholds"),"appearance":style}
    def complete_data():
        return figure_data(fig,data,title=title,key="radial",kind="Radial gene functions",settings=data_settings,extra={"gene_membership":details} if details is not None else None)
    st.caption('The full plot CSV includes exact plotted values, source measurements and figure settings. Use plot_value rows to replot x/y or x/y/z; source_value rows retain the summary, and gene_membership rows retain the radial gene values.')
    st.download_button("Download the data behind this plot (CSV)",lambda:plot_csv_bytes(complete_data()),"plot_data.csv","text/csv",on_click="ignore")
    record={"reference":st.session_state.get("reference"),"sources":st.session_state.get("sources"),"gene_annotation":getattr(st.session_state.get("result"),"annotation_report",None),"comparison_annotations":st.session_state.get("extra_settings",{}).get("annotations"),"design_checks":st.session_state.get("extra_settings",{}).get("design_checks"),"thresholds":st.session_state.get("thresholds"),"comparison":st.session_state.get("display_contrast"),"plot":title,"appearance":style,"radial":st.session_state.get("radial_settings") if title=="Gene-function radial overview" else None,"note":"RNA activity differences do not establish DNA mutations or genetic drift."}
    def build_bundle():
        bundle=io.BytesIO()
        with zipfile.ZipFile(bundle,"w",zipfile.ZIP_DEFLATED) as z:
            z.writestr("plot_coordinates.csv",csv_bytes(plot_coordinates(fig)))
            z.writestr("plot_data.csv",plot_csv_bytes(complete_data()))
            z.writestr("settings.json",json.dumps(record,indent=2,default=str))
            if details is not None:z.writestr("gene_membership.csv",csv_bytes(details))
        return bundle.getvalue()
    st.download_button("Download plot data and settings (ZIP)",build_bundle,"plot_data.zip","application/zip",on_click="ignore")
    from .export_ui import export_editor_button
    export_editor_button([{'key':'radial','label':'Radial map','figure':fig,'data':data,'extra_data':{'gene_membership':details} if details is not None else None,'plot_settings':record}],st.session_state.get('active_view_key','radial'),record)


def style_settings():
    with st.expander("Customize figure"):
        with st.container(key="figure_customization"):
            a,b,c=st.columns(3)
            colors={"Higher":a.color_picker("Higher color","#2980B9",key="style_higher_color",persist_state="session"),"Lower":b.color_picker("Lower color","#C0392B",key="style_lower_color",persist_state="session"),"Not significant":c.color_picker("Other genes color","#ADB5BD",key="style_other_color",persist_state="session")}
            names={k:col.text_input("Legend label: "+k,k,key="legend_label_"+k,persist_state="session") for col,k in zip([a,b,c],colors)}
            a,b=st.columns(2)
            title=a.text_input("Overall figure title (optional)",persist_state="session",key="overall_title")
            font=b.number_input("Font size",10,28,14,persist_state="session",key="plot_font")
            a,b,c=st.columns(3)
            x=a.text_input("X-axis label (optional)",key="style_x_label",persist_state="session");y=b.text_input("Y-axis label (optional)",key="style_y_label",persist_state="session")
            scale=c.selectbox("Heatmap colors",["RdBu_r","Viridis","Cividis","Blues"],key="style_heatmap_colors",persist_state="session")
    return dict(title=title,x=x,y=y,font=font,height=1000,scale=scale,names=names),colors


def _standard_panel(item,group,choice,settings,alpha,lfc,metric,colors,style):
    from .grid import Panel,comparison_panel
    r=item.result;key='comparison:'+str(item.index)
    if group=='Gene changes':
        labels=[]
        if settings['label_lfc'] is not None:labels=r.data.loc[r.data.log2FoldChange.abs().gt(settings['label_lfc']),'gene_id'].tolist()
        labels+=settings['manual']
        p=comparison_panel(r,key,item.title,choice,alpha,lfc,metric,item.reverse,settings['n'],colors,labels)
    else:
        matrix=r.normalized_counts
        if matrix.empty:raise ValueError('This table has no normalized values for individual libraries. Include them in an analysis table, or process raw counts with a sample list.')
        samples=list(matrix.columns)
        matrix=matrix.loc[:,samples];meta=r.sample_metadata.reindex(samples)
        label_map={}
        renamed={c:label_map.get(c,c) for c in matrix}
        if len(set(renamed.values()))!=len(renamed):raise ValueError('Give each library a unique display label.')
        # Figures use display labels; downloaded data retain stable source IDs.
        shown=matrix.rename(columns=renamed);shown_meta=meta.rename(index=renamed)
        labels=dict(zip(r.data.gene_id,r.data.get('gene',r.data.gene_id).fillna(r.data.gene_id)))
        if group=='Sample overview':
            if choice=='PCA':
                color=settings['color'] if settings['color'] in meta else None
                coordinates,variance=plots.pca_coordinates(shown)
                fig=plots.pca_plot(shown,metadata=shown_meta,color_by=color,coordinates=(coordinates,variance));data=coordinates.join(meta,rsuffix='_metadata').rename_axis('sample_id').reset_index()
                data['PC1_explained_variance']=float(variance[0]);data['PC2_explained_variance']=float(variance[1])
                data['color_by']=color or '';data['color_group']=meta[color].fillna('Not specified').astype(str).to_numpy() if color else 'All samples'
            elif choice=='Correlation':fig=plots.correlation_heatmap(shown,colorscale=style['scale']);data=np.log2(matrix+1).corr().rename_axis('sample_id').reset_index()
            else:
                data=np.log2(matrix+1).rename_axis('gene_id').reset_index()
                fig=go.Figure([go.Box(y=np.log2(matrix[c]+1),name=renamed[c],boxpoints=False,quartilemethod='linear') for c in matrix]);fig.update_yaxes(title='log2(normalized count + 1)')
        else:
            genes=settings['genes'];log=settings['log']
            if not genes:raise ValueError('Choose at least one gene.')
            if choice=='Expression':fig=plots.gene_expression(shown,genes,gene_labels=labels,log_transform=log);data=(np.log2(matrix.loc[genes]+1) if log else matrix.loc[genes]).rename_axis('gene_id').reset_index()
            elif choice=='Heatmap':
                z=settings['zscore'];fig=plots.expression_heatmap(shown,genes=genes,labels=labels,zscore=z,colorscale=style['scale']);data=np.log2(matrix.loc[genes]+1)
                if z:data=data.sub(data.mean(axis=1),axis=0).div(data.std(axis=1,ddof=0).replace(0,1),axis=0)
                data=data.rename_axis('gene_id').reset_index()
            elif choice=='Normalized comparison':
                if settings.get('auto_groups'):xs=list(matrix.columns[:1]);ys=list(matrix.columns[-1:])
                else:xs=[c for c in settings['xs'] if c in matrix];ys=[c for c in settings['ys'] if c in matrix]
                settings={**settings,'x_samples':xs,'y_samples':ys}
                fig=plots.normalized_scatter(shown,[renamed[c] for c in xs],[renamed[c] for c in ys],gene_labels=labels,color=colors['Higher'])
                data=pd.DataFrame({'gene_id':matrix.index,'x_mean':matrix[xs].mean(axis=1).to_numpy(),'y_mean':matrix[ys].mean(axis=1).to_numpy()});data['x_plotted_log2']=np.log2(data.x_mean+1);data['y_plotted_log2']=np.log2(data.y_mean+1)
            else:
                if not settings['time'] or settings['time'] not in meta:raise ValueError('Upload a sample list with a time column on Load & compare to draw a time course.')
                times=meta[settings['time']].dropna().astype(str).str.strip()
                times=times[~times.str.casefold().isin(['','unknown','not provided','not specified','none','nan'])]
                if times.nunique()<2:raise ValueError('A time course needs at least two sampling times in one expression table and a sample list identifying those times. Upload an analysis table with normalized sample columns for all these times, or process raw counts with a sample list. Separate comparison files are not pooled automatically.')
                order=[v.strip() for v in settings['order'].split(',') if v.strip()] or None
                fig=plots.trajectories(shown,genes,shown_meta,time_column=settings['time'],group_column=settings['by'],gene_labels=labels,time_order=order,log_transform=log)
                data=(np.log2(matrix.loc[genes]+1) if log else matrix.loc[genes]).T.join(meta).rename_axis('sample_id').reset_index()
        if choice in ['Expression','Heatmap','Correlation','Distribution']:fig.update_xaxes(type='category')
        if choice in ['Heatmap','Correlation']:fig.update_yaxes(type='category')
        p=Panel(key,item.title,fig,data,{'source':r.name,'kind':choice,'library_labels':renamed,'gene_labels':labels,'plot_options':settings,'annotation':getattr(r,'annotation_report',None)})
    if style['x']:p.figure.update_xaxes(title=style['x'])
    if style['y']:p.figure.update_yaxes(title=style['y'])
    from .axes import apply_limits
    apply_limits(p.figure,style.get('axes',{}));p.settings['axis_limits']=style.get('axes',{});p.settings['design_check']=getattr(r,'analysis_design_check',{})
    return p


def explore_page():
    from .selection_ui import file_selection
    from .grid import Panel
    from .grid_ui import render_panels
    from .plot_requirements import PLOTS,decimal_value,missing_for_plot
    from .performance import fingerprint,session_value,result_token
    from .class_mapping import effective_accession
    st.title('Explore results')
    notice=st.session_state.pop('load_notice',None)
    if notice:st.success(notice)
    result=st.session_state.get('result')
    if result is None:
        st.info('Upload your tables first. Successful loading opens these results automatically.')
        st.page_link('app_pages/load.py',label='Load my files',icon=':material/upload_file:')
        return
    loaded_reference=st.session_state.get('dataset_reference')
    if loaded_reference and loaded_reference!=effective_accession(st.session_state.get('reference',''),st.session_state.get('reference_info')):
        st.error('The reference changed after these data were loaded. Return to Load & compare and load tables for the selected reference. Existing gene names and class memberships are not transferred automatically.')
        st.page_link('app_pages/load.py',label='Check and reload my tables')
        return
    results=st.session_state.get('comparisons') or [result]
    with st.container(border=True,key='cutoff_controls'):
        st.subheader('Cutoffs and comparison measures')
        st.caption('These settings apply to every selected file. Existing test results are used; choosing files or a layout does not fit a new biological comparison. Fit new tests from raw counts on Load & compare.')
        choices=['FDR (adjusted p-value; recommended)']
        if any('pvalue' in r.data for r in results):choices+=['p-value (unadjusted; more false positives)']
        metric=st.radio('How should we judge evidence?',choices,horizontal=True,key='evidence_metric',persist_state='session')
        metric='pvalue' if metric.startswith('p-value') else 'padj'
        a,b,_=st.columns([1,1,3],gap='small')
        alpha_text=a.text_input('Evidence below',value='0.05',persist_state="session",key='alpha_text',help='Use English decimal notation: a dot, for example 0.05.')
        lfc_text=b.text_input('Minimum |log2FC|',value='0.5',persist_state="session",key='lfc_text',help='0.5 is the default change-size cutoff. Use a dot for decimals.')
        try:alpha=decimal_value(alpha_text,'Evidence cutoff',.000001,.999999);lfc=decimal_value(lfc_text,'Minimum change',0.)
        except ValueError as e:st.error(str(e));return
        st.caption('log2FC = 1 means roughly twice the activity. FDR accounts for testing many genes. Sample-similarity and activity plots use normalized values without these cutoffs.')
    st.session_state['thresholds']={'metric':metric,'below':alpha,'absolute_log2FC':lfc}
    if st.session_state.get('technical'):st.warning('Technical libraries from one cultivation do not establish reproducibility between independent cultivations.')
    for r in results:
        for issue in getattr(r,'analysis_design_check',{}).get('errors',[]):st.error(r.name+': '+issue)
    style,colors=style_settings()
    options=list(PLOTS)
    if st.session_state.get('selected_plot') not in options:st.session_state['selected_plot']='Volcano' if any(r.data.log2FoldChange.notna().any() for r in results) else 'PCA'
    name=st.selectbox('Choose a plot',options,persist_state="session",key='selected_plot')
    group,choice=PLOTS[name]
    from .axes import axis_controls
    try:style['axes']=axis_controls(name)
    except ValueError as error:st.error(str(error));return
    if group in ['Gene changes','Sample overview','Radial gene functions']:
        st.info("Check your provider's sample quality report before interpreting these plots: read quality, mapping rate, remaining ribosomal RNA, library depth, and batch/replicate consistency. PCA is an exploratory picture, not a quality certificate or a statistical test; clusters do not prove a biological effect.")
    if choice=='PCA':st.caption('Each table gets its own PCA. Directions and positions in separate PCA panels are not directly equivalent. For one joint PCA, use an analysis table containing normalized sample columns for all samples, or process their raw counts together.')
    selected=file_selection(results)
    if not selected:return
    if len({i.title.strip() for i in selected})!=len(selected) or any(not i.title.strip() for i in selected):st.error('Give each selected file a unique, non-empty plot title.');return
    layout=st.session_state['plot_layout']
    problems={item.index:missing_for_plot(item.result,name,metric) for item in selected}
    for item in selected:
        if problems[item.index]:st.warning(item.title+' cannot show '+name+'. '+problems[item.index])
    if all(problems.values()):return
    if group=='Radial gene functions':selected=[item for item in selected if not problems[item.index]]
    first=selected[0].result
    # Retain the current display table for CSV/provenance consumers; no active-file selector is needed.
    df=first.data.copy();df['source_padj']=df.padj
    if metric in df:df.padj=df[metric]
    if selected[0].reverse:df.log2FoldChange=-df.log2FoldChange
    df=classify_results(df,alpha,lfc);st.session_state['display_data']=download_values(df)
    st.session_state['display_contrast']=[{'source':x.result.name,'title':x.title,'reversed':x.reverse} for x in selected]
    st.session_state['selected_file_indices']=[x.index for x in selected]
    if group=='Radial gene functions':
        from .radial_ui import radial_view
        try:radial_view(selected,alpha,lfc,metric,{**style,'layout':layout},colors)
        except (ValueError,KeyError,AttributeError) as e:st.error(str(e))
        return
    if group=='Results table':
        for item in selected:
            st.subheader(item.title);data=item.result.data.copy()
            if item.reverse:data.log2FoldChange=-data.log2FoldChange
            st.dataframe(data,hide_index=True,alt='Expression differences for the selected samples; use labels and the data download to inspect individual values.')
            st.download_button('Download '+item.title,data.to_csv(index=False).encode('utf-8-sig'),'genes_'+str(item.index+1)+'.csv','text/csv',key='table_'+str(item.index))
        return
    settings={'label_lfc':None,'manual':[],'n':20}
    if group=='Gene changes':
        a,b=st.columns([1,2]);show=a.checkbox('Write gene names beside points beyond a change threshold')
        if show:settings['label_lfc']=b.number_input('Label genes with absolute log2FC above',min_value=0.,value=2.)
        settings['manual']=[v.strip() for v in st.text_input('Additional gene names/IDs to label (comma separated)').split(',') if v.strip()]
        if choice=='Top genes':
            settings['n']=st.slider('Number of genes',5,60,20)
            st.caption('Each displayed bar has its own gene label. The plot grows taller when more genes are selected; only genes passing the current cutoffs are shown.')
    elif group=='Sample overview':
        cols=list(dict.fromkeys(c for item in selected for c in item.result.sample_metadata.columns))
        settings['color']=st.selectbox('Color by sample-list column',['None']+cols)
    else:
        ids=list(dict.fromkeys(g for item in selected for g in item.result.normalized_counts.index))
        labels=dict(zip(first.data.gene_id,first.data.get('gene',first.data.gene_id).fillna(first.data.gene_id)))
        settings['genes']=st.multiselect('Genes',ids,default=ids[:3],format_func=lambda g:str(labels.get(g,g))+' ('+g+')')
        settings['log']=st.checkbox('Use a log scale for gene activity')
        settings['zscore']=st.checkbox('Show relative pattern within each gene',value=True) if choice=='Heatmap' else False
        if choice=='Normalized comparison':
            cols=list(dict.fromkeys(c for item in selected for c in item.result.normalized_counts))
            settings['auto_groups']=st.checkbox('Compare the first and last library within each table',value=True)
            st.caption('Each file is evaluated separately; these normalized-value comparisons do not calculate a new significance test.')
            if not settings['auto_groups']:
                a,b=st.columns(2);settings['xs']=a.multiselect('First group: sample columns',cols,default=cols[:1]);settings['ys']=b.multiselect('Second group: sample columns',cols,default=cols[-1:])
        if choice=='Time course':
            cols=list(dict.fromkeys(c for item in selected for c in item.result.sample_metadata.columns))
            a,b,c=st.columns(3)
            settings['time']=a.selectbox('Time column in your sample list',cols,index=cols.index('time') if 'time' in cols else 0) if cols else None
            by=b.selectbox('Separate lines by',['None']+cols);settings['by']=None if by=='None' else by
            default=', '.join(dict.fromkeys(first.sample_metadata[settings['time']].astype(str))) if settings['time'] in first.sample_metadata else ''
            settings['order']=c.text_input('Time order, separated by commas',default)
    panel_key=fingerprint((result_token([i.result for i in selected]),[(i.index,i.title,i.reverse) for i in selected],group,choice,settings,alpha,lfc,metric,colors,style))
    st.session_state['active_view_key']=panel_key
    cached_panels=st.session_state.get('computed_views',{}).get('panels')
    if cached_panels and cached_panels[0]==panel_key:
        render_panels(cached_panels[1],layout,style,colors)
        return
    panels=[]
    for item in selected:
        try:
            if problems[item.index]:raise ValueError(problems[item.index])
            panels.append(_standard_panel(item,group,choice,settings,alpha,lfc,metric,colors,style))
        except (ValueError,KeyError,AttributeError) as e:
            st.warning(item.title+': '+str(e))
            fig=go.Figure();fig.add_annotation(text='No available plot at these settings',xref='paper',yref='paper',x=.5,y=.5,showarrow=False)
            panels.append(Panel('comparison:'+str(item.index),item.title,fig,item.result.data.iloc[:0],{'source':item.result.name,'error':str(e)}))
    session_value('panels',panel_key,lambda:panels)
    try:render_panels(panels,layout,style,colors)
    except (ValueError,KeyError) as e:st.error(str(e))
