"""Pure figure formatting and exact-artifact exports; source data stay unchanged."""
from dataclasses import dataclass,asdict
from functools import lru_cache
import base64,copy,io,math,re,threading,zipfile,textwrap,html
import numpy as np
import plotly.graph_objects as go

@dataclass(frozen=True)
class ExportStyle:
    width_cm:float=18
    height_cm:float=13
    dpi:int=150
    format:str='png'
    family:str='Arial'
    text_pt:float=9
    title_pt:float=12
    axis_pt:float=9
    tick_pt:float=8
    legend_pt:float=8
    annotation_pt:float=7
    radial_label_scale:float=100
    title:str=''
    x_title:str=''
    y_title:str=''
    axis_mode:str='all'
    focus_percent:float=99
    x_min:float|None=None
    x_max:float|None=None
    y_min:float|None=None
    y_max:float|None=None
    x_scale:str='keep'
    y_scale:str='keep'
    symmetric_x:bool=False
    grid:bool=True
    legend:bool=True
    legend_position:str='below'
    legend_orientation:str='auto'
    legend_title:str=''
    legend_x:float=1
    legend_y:float=1
    legend_xanchor:str='right'
    legend_yanchor:str='top'
    legend_text_color:str='#17202A'
    legend_background:str='#FFFFFF'
    legend_background_opacity:float=.9
    legend_border_color:str='#D7DEE6'
    legend_border_width:float=0
    point_pt:float=3
    opacity:float=.7
    line_pt:float=.6
    background:str='#FFFFFF'
    transparent:bool=False
    margin_left_mm:float=12
    margin_right_mm:float=8
    margin_top_mm:float=15
    margin_bottom_mm:float=15
    series:tuple=()

@dataclass(frozen=True)
class Artifact:
    content:bytes
    extension:str
    mime:str
    width:int
    height:int
    dpi:int
    notes:tuple


def numeric(values):
    if isinstance(values,dict) and 'bdata' in values:
        raw=base64.b64decode(values['bdata']);values=np.frombuffer(raw,dtype=np.dtype(values['dtype']))
    if values is None:return np.array([],dtype=float)
    try:return np.asarray(values,dtype=float).reshape(-1)
    except (ValueError,TypeError):return np.array([],dtype=float)


def radial_plot(spec):
    layout=spec.get('layout',{})
    metadata=layout.get('meta') or {}
    if isinstance(metadata,dict) and (metadata.get('radial_plot') or 'radial_inspection_regions' in metadata):return True
    if any(a.get('name')=='ring_legend_heading' or a.get('text')=='<b>Rings / time points</b>' for a in layout.get('annotations',[])):return True
    return layout.get('xaxis',{}).get('visible') is False and bool(layout.get('shapes'))


def _sync_radial_inner_key(spec):
    """Read final bar colors/labels directly so the inner key cannot diverge."""
    layout=spec['layout'];bars={}
    for i,trace in enumerate(spec.get('data',[])):
        metadata=trace.get('meta') or {}
        direction=metadata.get('radial_direction') if isinstance(metadata,dict) else None
        if direction not in ('higher','lower'):direction='higher' if i%2==0 else 'lower'
        bars.setdefault(direction,trace)
        trace['showlegend']=False
    layout['showlegend']=False
    swatches=[shape for shape in layout.get('shapes',[]) if shape.get('type')=='rect']
    for i,swatch in enumerate(swatches):
        trace=bars.get('higher' if i==0 else 'lower')
        if trace is None:continue
        swatch['fillcolor']=trace.get('fillcolor') or trace.get('line',{}).get('color') or swatch.get('fillcolor')
        for annotation in layout.get('annotations',[]):
            x,y=annotation.get('x'),annotation.get('y')
            adjacent=isinstance(x,(int,float)) and isinstance(y,(int,float)) and abs(x-(swatch['x1']+.13))<1e-6 and abs(y-(swatch['y0']+swatch['y1'])/2)<1e-6
            if annotation.get('name')=='radial_color_key_label_'+str(i) or adjacent:
                label=html.unescape(str(trace.get('name','')))
                annotation['text']='<br>'.join(html.escape(v) for v in textwrap.wrap(label,23))


def _bounds(spec,letter,style,volcano):
    arrays=[numeric(trace.get(letter)) for trace in spec.get('data',[])]
    arrays=[a[np.isfinite(a)] for a in arrays if len(a)]
    if not arrays:return None
    values=np.concatenate(arrays)
    if not len(values):return None
    if style.axis_mode=='custom':
        low,high=(style.x_min,style.x_max) if letter=='x' else (style.y_min,style.y_max)
        span=float(values.max()-values.min()) or max(abs(float(values.max()))*.1,1)
        if low is None:low=0 if volcano and letter=='y' else float(values.min())-span*.05
        if high is None:high=float(values.max())+span*.05
    elif style.axis_mode=='focus':
        # Zero p-values have only a display cap, not a measured -log10 value.
        if volcano and letter=='y' and np.any(values<300):values=values[values<300]
        tail=(100-style.focus_percent)/2
        low,high=np.percentile(values,[tail,100-tail])
        span=high-low or max(abs(high)*.1,1)
        low-=span*.05;high+=span*.05
        if volcano and letter=='y':low=0
    else:
        low,high=float(values.min()),float(values.max());span=high-low or max(abs(high)*.1,1)
        low-=span*.05;high+=span*.05
        if volcano and letter=='y':low=0
    if letter=='x' and style.symmetric_x:
        high=max(abs(low),abs(high));low=-high
    if not np.isfinite([low,high]).all() or low>=high:raise ValueError('The '+letter+' maximum must be greater than its minimum, using finite numbers.')
    return [float(low),float(high)]


def format_figure(source,style):
    if style.width_cm<=0 or style.height_cm<=0 or style.dpi<=0:raise ValueError('Figure dimensions and resolution must be positive.')
    spec=copy.deepcopy(source.to_plotly_json());layout=spec.setdefault('layout',{});notes=[]
    radial=radial_plot(spec)
    old_margin=layout.get('margin',{});old_drawable=max(1,min(float(layout.get('width',1300))-old_margin.get('l',80)-old_margin.get('r',80),float(layout.get('height',1150))-old_margin.get('t',100)-old_margin.get('b',60)))
    pt=96/72;mm=96/25.4
    width=round(style.width_cm/2.54*96);height=round(style.height_cm/2.54*96)
    layout.update(width=width,height=height,autosize=False,template='plotly_white',separators='.,',font=dict(family=style.family,size=style.text_pt*pt,color='#17202A'))
    background='rgba(0,0,0,0)' if style.transparent and style.format not in ['jpeg'] else style.background
    layout.update(paper_bgcolor=background,plot_bgcolor=background)
    title=layout.setdefault('title',{})
    if style.title:title['text']=style.title
    title.update(font=dict(size=style.title_pt*pt,family=style.family),x=.5,xanchor='center',y=.99,yanchor='top')
    layout['margin']=dict(l=round(style.margin_left_mm*mm),r=round(style.margin_right_mm*mm),t=round(style.margin_top_mm*mm),b=round(style.margin_bottom_mm*mm))
    layout['showlegend']=style.legend
    legend=layout.setdefault('legend',{})
    places={
        'below':dict(orientation='h',x=0,y=-.16,xanchor='left',yanchor='top'),
        'above':dict(orientation='h',x=0,y=1.05,xanchor='left',yanchor='bottom'),
        'right':dict(orientation='v',x=1.02,y=1,xanchor='left',yanchor='top'),
        'left':dict(orientation='v',x=-.02,y=1,xanchor='right',yanchor='top'),
        'inside':dict(orientation='v',x=.99,y=.99,xanchor='right',yanchor='top'),
        'top_left':dict(orientation='v',x=.01,y=.99,xanchor='left',yanchor='top'),
        'bottom_left':dict(orientation='v',x=.01,y=.01,xanchor='left',yanchor='bottom'),
        'bottom_right':dict(orientation='v',x=.99,y=.01,xanchor='right',yanchor='bottom'),
        'center':dict(orientation='v',x=.54,y=.60,xanchor='left',yanchor='top'),
        'custom':dict(orientation='v',x=style.legend_x,y=style.legend_y,xanchor=style.legend_xanchor,yanchor=style.legend_yanchor),
    }
    legend.update(places[style.legend_position])
    if style.legend_orientation!='auto':legend['orientation']=style.legend_orientation
    rgb=tuple(int(style.legend_background[i:i+2],16) for i in (1,3,5))
    legend.update(font=dict(size=style.legend_pt*pt,family=style.family,color=style.legend_text_color),
                  title=dict(text=html.escape(style.legend_title),font=dict(size=style.legend_pt*pt,family=style.family,color=style.legend_text_color)),
                  bgcolor=f'rgba({rgb[0]},{rgb[1]},{rgb[2]},{style.legend_background_opacity})',
                  bordercolor=style.legend_border_color,borderwidth=style.legend_border_width)
    if radial:
        # Keep the original inner key. Its swatches and text must use the same
        # series settings as the bars, including older unnamed cached figures.
        layout['showlegend']=False
        layout.setdefault('xaxis',{})['visible']=False
        layout.setdefault('yaxis',{})['visible']=False
        for trace in spec.get('data',[]):trace['showlegend']=False
    if not radial and style.legend and style.legend_position in ('right','left'):
        names=[str(t.get('name','')) for t in spec.get('data',[]) if t.get('showlegend',True)]
        space=math.ceil(min(width*.35,max([len(n) for n in names] or [5])*style.legend_pt*pt*.55+24))
        edge='r' if style.legend_position=='right' else 'l'
        layout['margin'][edge]=max(layout['margin'][edge],space)
    if not radial and style.legend and style.legend_position in ('below','above'):
        edge='b' if style.legend_position=='below' else 't'
        layout['margin'][edge]=max(layout['margin'][edge],math.ceil(style.legend_pt*pt+35))
    annotations=layout.setdefault('annotations',[])
    new_drawable=max(1,min(width-layout['margin']['l']-layout['margin']['r'],height-layout['margin']['t']-layout['margin']['b']))
    radial_scale=new_drawable/old_drawable*style.radial_label_scale/100
    sizes=[a.get('font',{}).get('size',11) for a in annotations]
    typical=float(np.median(sizes)) if sizes else 11
    for a in annotations:
        font=a.setdefault('font',{});old=float(font.get('size',typical))
        font.update(size=old*radial_scale if radial else style.annotation_pt*pt*min(1.5,max(.65,old/typical)),family=style.family)
    rename={row[0]:(row[1],row[2]) for row in style.series}
    for trace in spec.get('data',[]):
        name=trace.get('name','')
        color,label=rename.get(name,(None,None))
        if label:trace['name']=label
        kind=trace.get('type','scatter');mode=trace.get('mode','')
        if kind in ['scatter','scattergl']:
            if 'text' in mode:
                trace.setdefault('textfont',{}).update(size=style.annotation_pt*pt,family=style.family,**({'color':color} if color and mode=='text' else {}))
            if 'markers' in mode:
                marker=trace.setdefault('marker',{});marker.update(size=style.point_pt*pt,opacity=style.opacity)
                if color:marker['color']=color
            if 'lines' in mode:
                line=trace.setdefault('line',{});line['width']=style.line_pt*pt
                if color:line['color']=color
            if color and trace.get('fill') not in [None,'none']:trace['fillcolor']=color
        elif kind in ['bar','box']:
            if kind=='bar' and trace.get('text') is not None:trace.setdefault('textfont',{}).update(size=style.annotation_pt*pt,family=style.family)
            trace['opacity']=style.opacity
            if color:trace.setdefault('marker',{})['color']=color
    if radial:
        _sync_radial_inner_key(spec)
        return go.Figure(spec),notes
    axis_space=(style.tick_pt+style.axis_pt)*pt+10
    legend_space=style.legend_pt*pt+8 if style.legend else 0
    if style.legend and style.legend_position=='below':layout['margin']['b']=max(layout['margin']['b'],math.ceil(axis_space+legend_space+8))
    if style.legend and style.legend_position=='right':
        names=[str(t.get('name','')) for t in spec.get('data',[]) if t.get('showlegend',True)]
        layout['margin']['r']=max(layout['margin']['r'],math.ceil(min(width*.35,max([len(n) for n in names] or [5])*style.legend_pt*pt*.55+24)))
    volcano=any('-log10(' in str(v.get('title',{}).get('text','')) for k,v in layout.items() if k.startswith('yaxis') and isinstance(v,dict))
    bounds={letter:_bounds(spec,letter,style,volcano) for letter in ['x','y']}
    for key,axis in list(layout.items()):
        if not re.fullmatch('[xy]axis[0-9]*',key) or not isinstance(axis,dict):continue
        letter=key[0];axis.setdefault('title',{})['font']=dict(size=style.axis_pt*pt,family=style.family)
        axis['tickfont']=dict(size=style.tick_pt*pt,family=style.family)
        axis.update(showgrid=style.grid,zeroline=True,automargin=True)
        label=style.x_title if letter=='x' else style.y_title
        if label:axis['title']['text']=label
        categorical=axis.get('type')=='category'
        scale=style.x_scale if letter=='x' else style.y_scale
        if categorical:continue
        if scale!='keep':axis['type']=scale
        limits=bounds[letter]
        if limits:
            if axis.get('type')=='log':
                if limits[0]<=0:
                    if style.axis_mode=='custom':raise ValueError('Logarithmic '+letter+' limits must be greater than zero.')
                    vals=np.concatenate([numeric(t.get(letter)) for t in spec.get('data',[]) if len(numeric(t.get(letter)))])
                    vals=vals[np.isfinite(vals)&(vals>0)]
                    if not len(vals):raise ValueError('No positive values are available for the logarithmic '+letter+' axis.')
                    limits=[float(vals.min())*.9,float(vals.max())*1.1]
                bounds[letter]=limits
                limits=list(np.log10(limits))
            axis.update(range=limits,autorange=False)
    cropped=0
    for trace in spec.get('data',[]):
        if 'markers' not in trace.get('mode',''):continue
        x,y=numeric(trace.get('x')),numeric(trace.get('y'))
        if len(x)!=len(y):continue
        outside=np.zeros(len(x),dtype=bool)
        for letter,values in [('x',x),('y',y)]:
            if bounds[letter]:outside|=(values<bounds[letter][0])|(values>bounds[letter][1])
        cropped+=int(outside.sum())
    if cropped:
        note=f'{cropped} points outside the displayed range; all genes remain in the data download.';notes.append(note)
        available_width=max(50,width-layout['margin']['l']-layout['margin']['r'])
        lines=textwrap.wrap(note,max(15,int(available_width/(7*pt*.54))))
        footer_height=len(lines)*7*pt*1.3+5
        reserve=axis_space+(legend_space if style.legend_position=='below' else 0)+footer_height+10
        layout['margin']['b']=max(layout['margin']['b'],math.ceil(reserve))
        inner_height=height-layout['margin']['t']-layout['margin']['b']
        if inner_height<60:raise ValueError('Text and margins leave too little room for the plot. Increase the figure height or reduce text/margins.')
        y=-(axis_space+(legend_space if style.legend_position=='below' else 0)+5)/inner_height
        annotations.append(dict(xref='paper',yref='paper',x=0,y=y,xanchor='left',yanchor='top',text='<br>'.join(lines),showarrow=False,font=dict(size=7*pt,color='#555555',family=style.family),name='export_crop_note'))
    inner_height=height-layout['margin']['t']-layout['margin']['b']
    if inner_height<60 or width-layout['margin']['l']-layout['margin']['r']<60:raise ValueError('Text and margins leave too little room for the plot. Increase figure dimensions or reduce text/margins.')
    if style.legend_position=='below':legend['y']=-axis_space/inner_height
    elif style.legend_position=='above':legend['y']=1+6/inner_height
    if style.axis_mode=='focus':notes.append('The zoomed view uses the middle values to choose the range; genes with p-value 0 do not set its upper end. Choose Show all points to inspect the full range.')
    return go.Figure(spec),notes


@lru_cache(maxsize=1)
def _render_lock():
    import kaleido
    if hasattr(kaleido,'start_sync_server'):kaleido.start_sync_server(n=1,silence_warnings=True)
    return threading.Lock()


def image_bytes(fig,fmt,width,height,scale=1):
    import kaleido
    with _render_lock():
        if hasattr(kaleido,'start_sync_server'):
            return kaleido.calc_fig_sync(fig.to_plotly_json(),opts=dict(format=fmt,width=width,height=height,scale=scale))
        return fig.to_image(format=fmt,width=width,height=height,scale=scale)


def render_artifact(source,style):
    fig,notes=format_figure(source,style);fmt=style.format.lower();w=int(fig.layout.width);h=int(fig.layout.height)
    scale=style.dpi/96
    if fmt in ['png','jpeg','tiff'] and w*h*scale*scale>64_000_000:raise ValueError('This image exceeds 64 million pixels. Reduce dimensions or DPI, or choose SVG.')
    if fmt=='html':return Artifact(fig.to_html(include_plotlyjs=True,config={'displaylogo':False,'responsive':False}).encode(),'html','text/html',w,h,style.dpi,tuple(notes))
    if fmt not in ['png','svg','jpeg','tiff']:raise ValueError('Choose PNG, SVG, JPEG, TIFF or HTML.')
    content=image_bytes(fig,'svg' if fmt=='svg' else 'png',w,h,1 if fmt=='svg' else scale)
    if fmt=='svg':return Artifact(content,'svg','image/svg+xml',w,h,style.dpi,tuple(notes))
    from PIL import Image
    with Image.open(io.BytesIO(content)) as image:
        stream=io.BytesIO()
        if fmt=='jpeg':image=image.convert('RGB')
        image.save(stream,format={'png':'PNG','jpeg':'JPEG','tiff':'TIFF'}[fmt],dpi=(style.dpi,style.dpi),**({'quality':95} if fmt=='jpeg' else {'compression':'tiff_lzw'} if fmt=='tiff' else {}))
        return Artifact(stream.getvalue(),{'jpeg':'jpg'}.get(fmt,fmt),{'png':'image/png','jpeg':'image/jpeg','tiff':'image/tiff'}[fmt],image.width,image.height,style.dpi,tuple(notes))


def export_zip(sources,style,preview_key=None,preview=None,provenance=None):
    stream=io.BytesIO()
    with zipfile.ZipFile(stream,'w',zipfile.ZIP_DEFLATED) as z:
        for i,source in enumerate(sources,1):
            artifact=preview if source['key']==preview_key and preview is not None else render_artifact(source['figure'],style)
            stem=f'{i:02d}_'+(re.sub('[^A-Za-z0-9_-]+','_',source['label']).strip('_')[:65] or 'figure')
            z.writestr(stem+'.'+artifact.extension,artifact.content)
            data=source.get('data');data=data() if callable(data) else data
            if data is not None:
                from .plot_data import figure_data,csv_bytes
                styled,_=format_figure(source['figure'],style)
                exported=figure_data(styled,data,title=source['label'],key=source['key'],kind=source.get('plot_settings',{}).get('kind',''),settings={'appearance':asdict(style),'analysis':source.get('plot_settings',{}),'provenance':provenance or {}},extra=source.get('extra_data'))
                z.writestr(stem+'_data.csv',csv_bytes(exported))
    return stream.getvalue()
