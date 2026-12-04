"""Equal-sized scientific comparison panels and reproducible exports."""
from dataclasses import dataclass
from copy import deepcopy
import base64,io,json,math,re,textwrap,zipfile
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from . import plots
from .data import classify_results

@dataclass
class Panel:
    key:str
    label:str
    figure:go.Figure
    data:pd.DataFrame
    settings:dict

def dimensions(n,columns,width=1400,panel_height=450,canvas_height=None,fit_to_page=False):
    if n<1 or columns<1 or columns>n:raise ValueError("Choose at least one panel and no more columns than panels.")
    rows=math.ceil(n/columns)
    if not fit_to_page and width/columns<320:raise ValueError("Too many columns for this width: increase grid width or choose fewer columns. Each panel needs at least 320 pixels for readable axes.")
    if canvas_height is not None:
        panel_height=int((canvas_height-130)/rows)
        if panel_height<300:raise ValueError("Too many rows for this fixed canvas: increase total height, choose more columns, or select fewer panels. Each panel needs at least 300 pixels for readable labels.")
    return {"rows":rows,"columns":columns,"width":int(width),"height":int(canvas_height if canvas_height is not None else rows*panel_height+130),"panel_width":int(width/columns),"panel_height":int(panel_height),"sizing":"fixed canvas" if canvas_height is not None else "growing canvas"}

def comparison_panel(result,key,label,kind,alpha=.05,lfc=1.,metric="padj",reverse=False,n=20,colors=None,labels=None):
    df=result.data.copy()
    if metric not in df:raise ValueError(result.name+" has no "+metric+" column.")
    original=df.padj.copy()
    df.padj=df[metric]
    if reverse:df.log2FoldChange=-df.log2FoldChange
    df=classify_results(df,alpha,lfc)
    if kind=="Volcano":
        fig=plots.volcano(df,alpha,lfc,colors=colors,labels=labels);used=df[df.log2FoldChange.notna()&df.padj.notna()].copy()
        used["plotted_y"]= -np.log10(used.padj.clip(lower=1e-300));fig.update_yaxes(title="-log10("+metric+")")
    elif kind=="MA":
        fig=plots.ma_plot(df,alpha,lfc,colors=colors,labels=labels);used=df[df.baseMean.gt(0)&df.log2FoldChange.notna()].copy()
    elif kind=="Top genes":
        fig=plots.top_genes(df,alpha,lfc,n=n,colors=colors);fig.update_yaxes(type="category")
        order={str(g):i for i,g in enumerate(fig.data[0].y)}
        used=df[df.gene_id.astype(str).isin(order)].copy()
        used=used.assign(_plot_order=used.gene_id.astype(str).map(order)).sort_values('_plot_order').drop(columns='_plot_order')
    else:raise ValueError("Choose Volcano, MA or Top genes for tested comparisons.")
    used["selected_evidence_value"]=used.padj;used["selected_evidence_type"]=metric;used["padj"]=original.reindex(used.index)
    if metric=="pvalue":
        for trace in fig.data:
            if trace.hovertemplate:trace.hovertemplate=trace.hovertemplate.replace("Adjusted p","Unadjusted p")
    return Panel(key,label,fig,used,{"source":result.name,"metric":metric,"alpha":alpha,"min_abs_log2FC":lfc,"reversed":reverse,"kind":kind,"annotation":getattr(result,"annotation_report",None)})

def sample_panels(matrix,samples,labels,genes=None,kind="Selected gene activity",gene_labels=None,log=True,color="#247BA0"):
    if not samples:raise ValueError("Select at least one library/sample.")
    if set(samples)-set(matrix.columns):raise ValueError("A selected sample is absent from the normalized table.")
    if not np.isfinite(matrix[samples].to_numpy(dtype=float)).all():raise ValueError("Sample values include missing/nonfinite values. Correct the input before comparing profiles.")
    if (matrix[samples]<0).any().any():raise ValueError("Normalized expression cannot be negative.")
    if kind=="Selected gene activity":
        if not genes:raise ValueError("Choose at least one gene.")
        if set(genes)-set(matrix.index):raise ValueError("A selected gene is absent from this table.")
        values=np.log2(matrix.loc[genes,samples]+1) if log else matrix.loc[genes,samples]
    else:values=np.log2(matrix[samples]+1)
    bins=np.linspace(float(values.to_numpy().min()),float(values.to_numpy().max())+1e-8,31) if kind=="Distribution" else None
    panels=[]
    for sample in samples:
        title=labels.get(sample,sample)
        if kind=="Selected gene activity":
            data=pd.DataFrame({"gene_id":values.index,"gene":[(gene_labels or {}).get(g,g) for g in values.index],"normalized_count":matrix.loc[genes,sample].to_numpy(),"plotted_value":values[sample].to_numpy()})
            tick=[]
            for name in data.gene.fillna(data.gene_id):
                full=str(name);short=full if len(full)<=28 else full[:25]+"..."
                tick.append("<br>".join(textwrap.wrap(short,14)))
            hover=data[['gene_id','gene','normalized_count']].to_numpy()
            fig=go.Figure(go.Bar(x=data.gene_id,y=data.plotted_value,customdata=hover,marker_color=color,name=title,showlegend=False,hovertemplate="%{customdata[1]} (%{customdata[0]})<br>Normalized count: %{customdata[2]:.3g}<br>Plotted value: %{y:.3g}<extra></extra>"))
            fig.update_xaxes(title="Gene",type="category",tickvals=data.gene_id.tolist(),ticktext=tick,tickangle=0,automargin=True);fig.update_yaxes(title="log2(normalized count + 1)" if log else "Normalized count")
        elif kind=="Distribution":
            assert bins is not None
            hist,edges=np.histogram(values[sample],bins=bins)
            data=pd.DataFrame({"bin_left":edges[:-1],"bin_right":edges[1:],"gene_count":hist,"percent_of_genes":100*hist/len(values)})
            fig=go.Figure(go.Bar(x=(edges[:-1]+edges[1:])/2,y=data.percent_of_genes,width=np.diff(edges),marker_color=color,name=title,showlegend=False))
            fig.update_xaxes(title="log2(normalized count + 1)");fig.update_yaxes(title="Genes (%)")
        else:raise ValueError("Choose Selected gene activity or Distribution.")
        data["sample_id"]=sample;data["display_label"]=title
        panels.append(Panel("sample:"+sample,title,fig,data,{"sample_id":sample,"kind":kind,"log2_plus_1":log if kind=="Selected gene activity" else True}))
    return panels

def _numeric_range(panels,axis,log=False):
    values=[]
    for panel in panels:
        for trace in panel.figure.data:
            a=getattr(trace,axis,None)
            if a is None:continue
            # Plotly 6 deep copies can store numeric arrays as typed binary data.
            if isinstance(a,dict) and 'bdata' in a:
                a=np.frombuffer(base64.b64decode(a['bdata']),dtype=np.dtype(a['dtype']))
            for v in a:
                try:f=float(v)
                except (TypeError,ValueError):continue
                if np.isfinite(f) and (not log or f>0):values.append(f)
    if not values:return None
    lo,hi=min(values),max(values)
    if log:lo,hi=np.log10(lo),np.log10(hi)
    if not log and lo>=0:lo=0.
    gap=(hi-lo)*.08 or .5
    return [lo-gap,hi+gap]

def build_grid(panels,columns=2,width=1400,panel_height=450,shared=True,font=14,title="",legend_names=None,canvas_height=None,fit_to_page=False):
    top_counts=[len(p.data) for p in panels if p.settings.get('kind')=='Top genes']
    if top_counts:panel_height=max(panel_height,150+max(top_counts)*max(18,int(font*1.35)))
    dims=dimensions(len(panels),columns,width,panel_height,canvas_height,fit_to_page)
    panel_height=dims["panel_height"]
    figures=deepcopy(panels)
    renames=legend_names or {}
    scaled_font=max(9,int(font*min(1,dims["panel_width"]/600)))
    for panel in figures:
        plots.style_figure(panel.figure,title=panel.label,font_size=scaled_font,height=panel_height)
        panel.figure.update_layout(width=dims["panel_width"],margin=dict(l=80,r=35,t=100,b=90))
        if panel.settings.get('kind')=='Selected gene activity':
            chars=max(5,min(16,int((dims['panel_width']-130)/max(1,len(panel.data))/(scaled_font*.6))))
            tick=[]
            for value in panel.data.gene.fillna(panel.data.gene_id).astype(str):
                short=value if len(value)<=chars*2 else value[:chars*2-3]+'...'
                tick.append('<br>'.join(textwrap.wrap(short,width=chars,break_long_words=True,break_on_hyphens=False)))
            panel.figure.update_xaxes(ticktext=tick,tickfont=dict(size=scaled_font),automargin=True)
        for trace in panel.figure.data:
            if trace.name in renames:trace.name=renames[trace.name]
    if shared:
        for axis in ['x','y']:
            if any(any(v is not None for v in p.settings.get('axis_limits',{}).get(axis,[])) for p in figures):continue
            types={getattr(p.figure.layout,axis+'axis').type or 'linear' for p in figures}
            if len(types)!=1:continue
            if next(iter(types)) not in {'linear','log'}:continue
            # Categorical bars may omit explicit type; do not overwrite categories with numeric ranges.
            bounds=_numeric_range(figures,axis,next(iter(types))=='log')
            if bounds:
                for panel in figures:getattr(panel.figure,'update_'+axis+'axes')(range=bounds)
    title_chars=max(8,int((width/columns-35)/6))
    panel_titles=['<br>'.join(textwrap.wrap(p.label,title_chars)) if fit_to_page else p.label for p in figures]
    grid=make_subplots(rows=dims['rows'],cols=columns,subplot_titles=panel_titles,horizontal_spacing=min(.10,.20/columns),vertical_spacing=min(.12,.24/dims['rows']))
    seen=set()
    for i,panel in enumerate(figures):
        row,col=divmod(i,columns);row+=1;col+=1
        for trace in panel.figure.data:
            t=deepcopy(trace)
            if t.showlegend is not False:
                legend_id=(t.name,str(getattr(t.marker,"color",None)) if hasattr(t,"marker") else "")
                t.showlegend=legend_id not in seen;seen.add(legend_id)
            if t.type=='heatmap':
                domain_x=getattr(grid.layout,'xaxis'+(str(i+1) if i else '')).domain
                domain_y=getattr(grid.layout,'yaxis'+(str(i+1) if i else '')).domain
                t.colorbar.update(x=domain_x[1]+.008,y=sum(domain_y)/2,len=(domain_y[1]-domain_y[0])*.8,thickness=10,title_font_size=10)
            grid.add_trace(t,row=row,col=col)
        for axis in ['x','y']:
            settings=getattr(panel.figure.layout,axis+'axis').to_plotly_json()
            keep={k:v for k,v in settings.items() if k in {'title','type','range','categoryorder','categoryarray','autorange','automargin','tickvals','ticktext','tickfont','tickangle','tickformat','visible','showticklabels','showgrid','zeroline','showline'}}
            getattr(grid,'update_'+axis+'axes')(**keep,row=row,col=col)
        for shape in panel.figure.layout.shapes or []:grid.add_shape(shape.to_plotly_json(),row=row,col=col)
        for annotation in panel.figure.layout.annotations or []:
            a=annotation.to_plotly_json()
            if a.get('xref')=='paper':a['xref']='x domain'
            if a.get('yref')=='paper':a['yref']='y domain'
            grid.add_annotation(a,row=row,col=col)
    if figures and figures[0].figure.layout.meta:grid.update_layout(meta=figures[0].figure.layout.meta)
    grid.update_layout(template='plotly_white',separators='.,',width=width,height=dims['height'],font=dict(family='Arial',size=scaled_font),title=dict(text=title,y=.99),margin=dict(l=80,r=45,t=110,b=90),legend=dict(orientation='h',y=1.07,x=0))
    grid.update_annotations(font_size=scaled_font+1)
    if fit_to_page:
        compact=max(7,min(font,int(width/columns/28)))
        grid.update_layout(autosize=True,font_size=compact,margin=dict(l=50,r=25,t=95,b=60),legend=dict(y=1.06))
        grid.update_annotations(font_size=compact+1)
        for axis in ['x','y']:
            for i in range(1,len(figures)+1):
                obj=getattr(grid.layout,axis+'axis'+(str(i) if i>1 else ''))
                if obj.title.text:
                    obj.title.text='<br>'.join(textwrap.wrap(obj.title.text,max(12,title_chars)))
                    obj.title.font.size=compact
                    obj.title.standoff=5
                obj.tickfont.size=compact
                if obj.type not in ['category']:obj.nticks=4
    return figures,grid,dims

def figure_bytes(fig,fmt,dpi=150):
    fmt=fmt.lower()
    if fmt=='html':return fig.to_html(include_plotlyjs=True).encode()
    if fmt not in {'png','svg'}:raise ValueError("Choose HTML, PNG or SVG.")
    w=int(fig.layout.width or 1200);h=int(fig.layout.height or 600)
    if fmt=='png' and w*h*(dpi/96)**2>64_000_000:raise ValueError("This grid exceeds 64 million pixels at this DPI. Reduce DPI, use more columns, or select fewer panels. SVG/HTML remain available.")
    from .figure_export import image_bytes
    data=image_bytes(fig,fmt,w,h,dpi/96 if fmt=='png' else 1)
    if fmt=='png':
        from PIL import Image
        with Image.open(io.BytesIO(data)) as im:
            out=io.BytesIO();im.save(out,format='PNG',dpi=(dpi,dpi));data=out.getvalue()
    return data

def selection_bundle(panels,grid,dims,fmt='html',dpi=150,include_grid=True,include_individual=True,provenance=None):
    stream=io.BytesIO();manifest={"layout":dims,"format":fmt,"dpi":dpi,"panels":[],"provenance":provenance or {}}
    with zipfile.ZipFile(stream,'w',zipfile.ZIP_DEFLATED) as archive:
        if include_grid:archive.writestr('selection_grid.'+fmt,figure_bytes(grid,fmt,dpi))
        for i,panel in enumerate(panels,1):
            stem=f'{i:02d}_'+(re.sub(r'[^A-Za-z0-9_-]+','_',panel.label).strip('_')[:60] or 'panel')
            from .plot_data import panel_data,csv_bytes
            archive.writestr(stem+'_data.csv',csv_bytes(panel_data(panel)))
            archive.writestr(stem+'_figure.json',panel.figure.to_json())
            if include_individual:archive.writestr(stem+'.'+fmt,figure_bytes(panel.figure,fmt,dpi))
            manifest['panels'].append({"key":panel.key,"label":panel.label,"file_stem":stem,"settings":panel.settings,"width":panel.figure.layout.width,"height":panel.figure.layout.height})
        archive.writestr('selection_settings.json',json.dumps(manifest,indent=2,default=str))
    return stream.getvalue()
