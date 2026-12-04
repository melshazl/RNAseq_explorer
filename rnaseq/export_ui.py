"""A modal export editor whose preview and download use the same rendered bytes."""
from dataclasses import asdict,replace
from typing import cast
import base64,io,re
import pandas as pd
import streamlit as st
from .figure_export import ExportStyle,Artifact,render_artifact,export_zip,radial_plot
from .performance import fingerprint
from .version import EXPORT_REVISION


def export_editor_button(sources,context,provenance=None):
    st.subheader('Style and export')
    st.caption('Open the editor to adjust dimensions, text, legends, colors, axes and resolution. Preview the actual export before downloading a figure or the whole selection.')
    if st.button('Open figure export editor',key='open_export_editor',icon=':material/tune:'):
        figure_export_dialog(sources,context,provenance or {})


def _series_rows(sources):
    palette=['#636EFA','#EF553B','#00CC96','#AB63FA','#FFA15A','#19D3F3','#FF6692','#B6E880','#FF97FF','#FECB52']
    rows={}
    for source in sources:
        for trace in source['figure'].data:
            if not trace.name or trace.name in rows:continue
            color=getattr(trace,'fillcolor',None) or getattr(getattr(trace,'marker',None),'color',None)
            if not isinstance(color,str) or not re.fullmatch('#[0-9A-Fa-f]{6}',color):color='#17202A' if getattr(trace,'mode','')=='text' else palette[len(rows)%len(palette)]
            rows[trace.name]={'Series':trace.name,'Legend label':trace.name,'Color':color}
    return list(rows.values())


def _optional_number(text,label):
    if not str(text).strip():return None
    if ',' in text:raise ValueError(label+': use a dot for decimals.')
    try:return float(text)
    except ValueError:raise ValueError(label+': enter a number or leave blank.')


@st.dialog('Style and export figure',width='large',on_dismiss='ignore')
def figure_export_dialog(sources,context,provenance):
    labels={s['key']:s['label'] for s in sources}
    single=list(labels);individual=[s for s in sources if s['key']!='grid']
    options=single+(['all_individual','grid_and_individual'] if len(individual)>1 else [])
    labels.update(all_individual='All individual plots (ZIP)',grid_and_individual='Grid and all individual plots (ZIP)')
    scope=fingerprint(context)[:10]
    key=lambda name:'export_'+scope+'_'+name
    target=st.selectbox('What would you like to download?',options,format_func=lambda value:labels[value],key=key('target'))
    selected=sources if target=='grid_and_individual' else individual if target=='all_individual' else [s for s in sources if s['key']==target]
    if st.session_state.get(key('preview_member')) not in [s['key'] for s in selected]:st.session_state[key('preview_member')]=selected[0]['key']
    preview_key=st.selectbox('Which figure should the preview show?',[s['key'] for s in selected],format_func=lambda value:labels[value],key=key('preview_member')) if len(selected)>1 else selected[0]['key']
    source=next(s for s in selected if s['key']==preview_key)
    if st.session_state.get('export_editor_styles_context')!=context:
        st.session_state['export_editor_styles_context']=context;st.session_state['export_editor_styles']={}
    previous=st.session_state['export_editor_styles'].get(target)
    scope=fingerprint((context,target))[:10]
    key=lambda name:'export_'+scope+'_'+name
    is_radial=radial_plot(source['figure'].to_plotly_json())
    x_categories=source['figure'].layout.xaxis.type=='category';y_categories=source['figure'].layout.yaxis.type=='category'
    w=28. if source['key']=='grid' else 18.
    ratio=float(source['figure'].layout.height or 600)/float(source['figure'].layout.width or 900)
    initial=previous['style'] if previous else ExportStyle(width_cm=w,height_cm=round(max(4,min(200,w*ratio)),1))
    displayed_limits=(source['figure'].layout.meta or {}).get('axis_limits',{})
    if previous is None and displayed_limits:
        bounds={letter:displayed_limits.get(letter,[None,None]) for letter in ['x','y']}
        initial=replace(initial,axis_mode='custom',x_min=bounds['x'][0],x_max=bounds['x'][1],y_min=bounds['y'][0],y_max=bounds['y'][1])
    st.caption('Choose what to download, adjust its appearance, then click Update preview. When you are happy with the preview, download it below.')
    controls,preview=st.columns([1,1.35],gap='medium')
    with controls:
        with st.container(height=650):
            with st.form(key('form'),border=False):
                size,text,legend_tab,axes,appearance=st.tabs(['Size & file','Text','Legend','Plot range','Colors & spacing'])
                # Values for controls that do not apply to a circular plot stay unchanged.
                base_pt,title_pt,axis_pt,tick_pt,legend_pt,annotation_pt=initial.text_pt,initial.title_pt,initial.axis_pt,initial.tick_pt,initial.legend_pt,initial.annotation_pt
                radial_scale,legend,placement=initial.radial_label_scale,initial.legend,initial.legend_position
                modes=['Show all points','Zoom in on most points','Set limits myself']
                mode=modes[['all','focus','custom'].index(initial.axis_mode)];percentile=initial.focus_percent
                x_min,x_max,y_min,y_max=[str(v) if v is not None else '' for v in [initial.x_min,initial.x_max,initial.y_min,initial.y_max]]
                x_scale,y_scale,symmetric,grid=initial.x_scale,initial.y_scale,initial.symmetric_x,initial.grid
                x_title,y_title=initial.x_title,initial.y_title
                point,line,opacity=initial.point_pt,initial.line_pt,initial.opacity
                with size:
                    fmt=st.selectbox('File type',['PNG','SVG','JPEG','TIFF','HTML'],index=['png','svg','jpeg','tiff','html'].index(initial.format),key=key('format'),help='PNG: a good starting choice for slides and reports. SVG: stays sharp when resized and can be edited in a drawing program. JPEG: a smaller image file. TIFF: often requested by journals. HTML: opens as an interactive plot in a browser.')
                    a,b=st.columns(2)
                    width=a.number_input('Width (cm)',4.,100.,float(initial.width_cm),.5,key=key('width'))
                    height=b.number_input('Height (cm)',4.,200.,float(initial.height_cm),.5,key=key('height'))
                    dpi=st.selectbox('Image detail (DPI)',[96,150,300,600,1200],index=[96,150,300,600,1200].index(initial.dpi),key=key('dpi'),help='Higher values give more detail and larger files. 150 is usually enough for slides; 300 is a common starting point for printing. DPI applies to PNG, JPEG and TIFF. It does not change text size or SVG/HTML detail.')
                    name=st.text_input('Save as (file name)','figure',key=key('filename'),help='Enter a name such as T1_volcano. The app adds .png, .svg or the other chosen ending automatically.')
                    st.caption('Width and height set the saved figure size. The preview shrinks to fit this window. Increasing DPI adds detail without enlarging the text.')
                with text:
                    title=st.text_input('Plot title (optional)',initial.title,key=key('title'),help='Leave empty to keep the current title. For a grid, this changes the overall title; individual plot titles come from Choose files, titles and order.')
                    family=st.selectbox('Font',['Arial','Helvetica','Times New Roman','Courier New'],index=['Arial','Helvetica','Times New Roman','Courier New'].index(initial.family),key=key('family'))
                    st.caption('Text sizes use points (pt), just like Word or PowerPoint.')
                    title_pt=st.number_input('Plot title size (pt)',3.,40.,float(initial.title_pt),.5,key=key('title_font'))
                    if is_radial:
                        radial_scale=st.slider('Ring and center text size (%)',50.,180.,float(initial.radial_label_scale),5.,key=key('radial_scale'),help='100% keeps the current proportions. Increase this to make the ring labels, class names and center text larger together.')
                        st.caption('Ring labels and center text resize together so they stay in proportion. Edit their wording under Choose files, titles and order. The color key stays in the center and follows the bar colors.')
                    else:
                        a,b=st.columns(2)
                        axis_pt=a.number_input('Axis names (pt)',3.,30.,float(initial.axis_pt),.5,key=key('axis_font'),help='The names below and beside the plot, such as log2 fold change.')
                        tick_pt=b.number_input('Axis numbers (pt)',3.,30.,float(initial.tick_pt),.5,key=key('tick_font'),help='The numbers or sample names along the axes.')
                        annotation_pt=b.number_input('Gene labels (pt)',3.,30.,float(initial.annotation_pt),.5,key=key('annotation_font'),help='Gene names and other labels inside or above the plot.')
                        x_title=st.text_input('Horizontal axis name (X, optional)',initial.x_title,key=key('x_title'),help='Leave empty to keep the current axis name.')
                        y_title=st.text_input('Vertical axis name (Y, optional)',initial.y_title,key=key('y_title'),help='Leave empty to keep the current axis name.')
                        with st.expander('More text settings'):
                            base_pt=st.number_input('Other text (pt)',3.,30.,float(initial.text_pt),.5,key=key('font'),help='Default size for text not covered by the controls above.')
                with legend_tab:
                    orientation,legend_title=initial.legend_orientation,initial.legend_title
                    legend_text_color,legend_background=initial.legend_text_color,initial.legend_background
                    legend_border_color,legend_background_opacity=initial.legend_border_color,initial.legend_background_opacity
                    legend_border_width=initial.legend_border_width
                    legend_x,legend_y=initial.legend_x,initial.legend_y
                    legend_xanchor,legend_yanchor=initial.legend_xanchor,initial.legend_yanchor
                    if is_radial:
                        st.info('The radial plot keeps its original color key inside the circle. Change the bar colors and names in Colors & spacing; the inner key updates with them. Ring and center text sizes are controlled in Text.')
                    else:
                        legend=st.checkbox('Show legend (color key)',value=initial.legend,key=key('legend'))
                        st.caption('The legend explains the colors. Place it outside the plot to avoid covering points. These settings apply to every figure in a ZIP; use the preview selector to check each one.')
                        positions={'below':'Below the plot','above':'Above the plot','right':'Outside, right','left':'Outside, left','inside':'Inside, top right','top_left':'Inside, top left','bottom_left':'Inside, bottom left','bottom_right':'Inside, bottom right','center':'Inside, center','custom':'Choose exact position'}
                        placement=st.selectbox('Legend position',list(positions),format_func=lambda v:positions[v],index=list(positions).index(initial.legend_position),key=key('legend_position'))
                        orientation=st.selectbox('Arrange legend entries',['auto','h','v'],format_func=lambda v:{'auto':'Use position default','h':'In a row','v':'In a column'}[v],index=['auto','h','v'].index(initial.legend_orientation),key=key('legend_orientation'))
                        legend_title=st.text_input('Legend heading (optional)',initial.legend_title,key=key('legend_title'))
                        a,b=st.columns(2)
                        legend_pt=a.number_input('Legend text size (pt)',3.,30.,float(initial.legend_pt),.5,key=key('legend_font'))
                        legend_text_color=b.color_picker('Legend text color',initial.legend_text_color,key=key('legend_text_color'))
                        a,b=st.columns(2)
                        legend_background=a.color_picker('Legend background',initial.legend_background,key=key('legend_background'))
                        legend_border_color=b.color_picker('Legend border color',initial.legend_border_color,key=key('legend_border_color'))
                        legend_background_opacity=st.slider('Legend background visibility',0.,1.,float(initial.legend_background_opacity),.05,key=key('legend_background_opacity'),help='0 is transparent; 1 is solid. A solid background can make the key easier to read.')
                        legend_border_width=st.number_input('Legend border thickness',0.,5.,float(initial.legend_border_width),.5,key=key('legend_border_width'))
                        st.caption('Edit the entry names and colors in Colors & spacing. A plot with a continuous color scale keeps its separate scale bar; these controls change the legend for named groups.')
                        with st.expander('Exact legend position'):
                            st.caption('Used with Choose exact position. Left to right: 0 to 100%; bottom to top: 0 to 100%. Values outside that range place the legend outside the plotting area. Increase the figure margins if needed, then check the preview.')
                            a,b=st.columns(2)
                            legend_x=a.number_input('Horizontal position (%)',-200.,300.,float(initial.legend_x*100),1.,key=key('legend_x'))/100
                            legend_y=b.number_input('Vertical position (%)',-200.,300.,float(initial.legend_y*100),1.,key=key('legend_y'))/100
                            legend_xanchor=a.selectbox('Align horizontally by',['left','center','right'],index=['left','center','right'].index(initial.legend_xanchor),key=key('legend_xanchor'))
                            legend_yanchor=b.selectbox('Align vertically by',['top','middle','bottom'],index=['top','middle','bottom'].index(initial.legend_yanchor),key=key('legend_yanchor'))
                with axes:
                    if is_radial:
                        st.info('Circular plots do not have horizontal or vertical axes. Use Text for label sizes and Colors & spacing for colors and the space around the figure.')
                    else:
                        if x_categories or y_categories:st.caption('Only numeric axes have limits. Axes containing gene or sample names keep their labels and order.')
                        mode=st.selectbox('How much of the plot should be shown?',modes,index=modes.index(mode),key=key('axis_mode'),help='Show all points includes the full range. Zoom in on most points makes the main pattern easier to see when a few extreme values stretch the axes. Set limits myself uses your values below.')
                        st.caption('For Set limits myself, fill in the range below. Leave a field empty to let the app choose that end of the range.')
                        a,b=st.columns(2)
                        x_min=a.text_input('X minimum',x_min,key=key('x_min'),disabled=x_categories,help='Left end of the horizontal axis. Used only with Set limits myself.')
                        x_max=b.text_input('X maximum',x_max,key=key('x_max'),disabled=x_categories,help='Right end of the horizontal axis. Used only with Set limits myself.')
                        y_min=a.text_input('Y minimum',y_min,key=key('y_min'),disabled=y_categories,help='Bottom of the vertical axis. Used only with Set limits myself.')
                        y_max=b.text_input('Y maximum',y_max,key=key('y_max'),disabled=y_categories,help='Top of the vertical axis. Used only with Set limits myself.')
                        st.caption('Zooming can leave points outside the picture. The figure reports how many; the data download still includes them all. For volcano plots, very small p-values can stretch the vertical axis.')
                        grid=st.checkbox('Show background grid lines',value=initial.grid,key=key('grid'))
                        with st.expander('More range settings'):
                            percentile=st.slider('Percentage kept in the zoomed view',90.,100.,float(initial.focus_percent),.5,key=key('focus'),help='Used only with Zoom in on most points. 99% uses the middle 99% of values to choose each axis range, then adds a little space. This is separate from the significance cutoffs.')
                            a,b=st.columns(2)
                            scale_labels={'keep':'Keep current spacing','linear':'Equal steps (linear)','log':'Powers of ten (logarithmic)'}
                            x_scale=a.selectbox('Horizontal spacing (X)',['keep','linear','log'],format_func=lambda v:scale_labels[v],index=['keep','linear','log'].index(initial.x_scale),key=key('x_scale'),help='Linear: 1, 2, 3 are equally spaced. Logarithmic: 1, 10, 100 are equally spaced and values must be positive. Volcano axes are already transformed; usually keep their current spacing.')
                            y_scale=b.selectbox('Vertical spacing (Y)',['keep','linear','log'],format_func=lambda v:scale_labels[v],index=['keep','linear','log'].index(initial.y_scale),key=key('y_scale'),help='Usually keep the current spacing. Logarithmic spacing needs positive values and is useful for values spanning several orders of magnitude.')
                            symmetric=st.checkbox('Use the same range left and right of zero',value=initial.symmetric_x,key=key('symmetric'),help='Useful for fold changes. The larger distance from zero sets both ends, even if you entered different X limits.')
                with appearance:
                    st.caption("Choose each group's color and the name shown in the color key.")
                    rows=_series_rows(sources)
                    saved_series={name:(color,label) for name,color,label in initial.series}
                    edited=[]
                    for row in rows:
                        series_name=row['Series'];color_value,label_value=saved_series.get(series_name,(row['Color'],row['Legend label']))
                        a,b=st.columns([1,1.8],vertical_alignment='bottom')
                        series_key=fingerprint(series_name)[:8]
                        color_value=a.color_picker(series_name,value=color_value,key=key('series_color_'+series_key))
                        label_value=b.text_input('Label: '+series_name,value=label_value,key=key('series_label_'+series_key))
                        edited.append({'Series':series_name,'Color':color_value,'Legend label':label_value})
                    colors=pd.DataFrame(edited) if edited else None
                    if not is_radial:
                        a,b=st.columns(2)
                        point=a.number_input('Dot size (pt)',.2,15.,float(initial.point_pt),.2,key=key('point'))
                        line=b.number_input('Line thickness (pt)',0.,5.,float(initial.line_pt),.1,key=key('line'))
                        opacity=st.slider('Dot visibility',.05,1.,float(initial.opacity),.05,key=key('opacity'),help='1 means solid dots. Lower values make overlapping dots easier to distinguish. For bar and box plots, this changes the visibility of the bars or boxes.')
                    else:
                        st.caption('To change the outer class-band colors, close this editor and open Choose slices.')
                    background=st.color_picker('Background color',initial.background,key=key('background'))
                    transparent=st.checkbox('Transparent background',value=initial.transparent,key=key('transparent'),help='Removes the background so you can place the figure on another background. JPEG always uses a solid background.')
                    with st.expander('Space around the plot'):
                        st.caption('Extra space in millimeters for axis names and labels. The app may reserve more room to keep text readable.')
                        a,b=st.columns(2)
                        left=a.number_input('Left (mm)',0.,50.,float(initial.margin_left_mm),1.,key=key('left'))
                        right=b.number_input('Right (mm)',0.,50.,float(initial.margin_right_mm),1.,key=key('right'))
                        top=a.number_input('Top (mm)',0.,50.,float(initial.margin_top_mm),1.,key=key('top'))
                        bottom=b.number_input('Bottom (mm)',0.,50.,float(initial.margin_bottom_mm),1.,key=key('bottom'))
                submitted=st.form_submit_button('Update preview',type='primary',key=key('apply'),width='stretch')
        st.caption('Changes appear after you click Update preview. Until then, the download keeps the last preview you saw. For a ZIP, the same settings apply to all selected figures.')
    with preview:
        current=st.session_state.get('export_editor_preview')
        current=current if current and current['context']==context and current['member']==preview_key else None
        try:
            if submitted or previous is None:
                series=[]
                if colors is not None:
                    for row in colors.to_dict('records'):
                        if not re.fullmatch('#[0-9a-fA-F]{6}',str(row['Color'])):raise ValueError('Enter each series color as six-digit hex, such as #2980B9.')
                        series.append((str(row['Series']),str(row['Color']),str(row['Legend label'])))
                style=ExportStyle(width_cm=width,height_cm=height,dpi=int(dpi),format=fmt.lower(),family=family,text_pt=base_pt,title_pt=title_pt,axis_pt=axis_pt,tick_pt=tick_pt,legend_pt=legend_pt,annotation_pt=annotation_pt,radial_label_scale=radial_scale,title=title,x_title=x_title,y_title=y_title,axis_mode=['all','focus','custom'][modes.index(mode)],focus_percent=percentile,x_min=_optional_number(x_min,'X minimum'),x_max=_optional_number(x_max,'X maximum'),y_min=_optional_number(y_min,'Y minimum'),y_max=_optional_number(y_max,'Y maximum'),x_scale=x_scale,y_scale=y_scale,symmetric_x=symmetric,grid=grid,legend=legend,legend_position=placement,legend_orientation=orientation,legend_title=legend_title,legend_x=legend_x,legend_y=legend_y,legend_xanchor=legend_xanchor,legend_yanchor=legend_yanchor,legend_text_color=legend_text_color,legend_background=legend_background,legend_background_opacity=legend_background_opacity,legend_border_color=legend_border_color,legend_border_width=legend_border_width,point_pt=point,opacity=opacity,line_pt=line,background=background,transparent=transparent,margin_left_mm=left,margin_right_mm=right,margin_top_mm=top,margin_bottom_mm=bottom,series=tuple(series))
            else:style=previous['style']
            token=fingerprint((EXPORT_REVISION,context,preview_key,asdict(style)))
            if not current or current['token']!=token:
                with st.spinner('Rendering the exact download preview...'):artifact=render_artifact(source['figure'],style)
                current={'context':context,'token':token,'artifact':artifact,'member':preview_key,'style':style,'filename':re.sub('[^A-Za-z0-9_.-]+','_',name).strip('.') or 'figure'}
                st.session_state['export_editor_preview']=current
                st.session_state['export_editor_applied']={'context':context,'style':style}
                st.session_state['export_editor_styles'][target]={'context':context,'style':style}
            if submitted and current:current['filename']=re.sub('[^A-Za-z0-9_.-]+','_',name).strip('.') or 'figure'
        except Exception as error:
            st.error('Preview could not be updated: '+str(error)[:450])
            st.caption('Correct the settings and Update preview. Any download still matches the previous successful preview.')
        if current:
            artifact=cast(Artifact,current['artifact']);st.subheader('Download preview')
            st.caption(f'{artifact.width} x {artifact.height} pixels'+(f' at {artifact.dpi} DPI' if artifact.extension in ['png','jpg','tiff'] else ' (stays sharp when resized)' if artifact.extension=='svg' else ' (interactive HTML)'))
            with st.container(height=590):
                if artifact.extension=='html':st.iframe(artifact.content.decode('utf-8'),height=550,alt='Exact interactive HTML export preview')
                else:
                    image_content=artifact.content;mime=artifact.mime
                    if artifact.extension=='tiff':
                        from PIL import Image
                        with Image.open(io.BytesIO(image_content)) as image:
                            converted=io.BytesIO();image.save(converted,format='PNG');image_content=converted.getvalue();mime='image/png'
                    data='data:'+mime+';base64,'+base64.b64encode(image_content).decode()
                    st.image(data,width=min(650,max(150,round(530*artifact.width/artifact.height))),alt='Preview generated from the exact downloadable image')
            for note in artifact.notes:st.caption(note)
            st.download_button('Download this preview',artifact.content,str(current['filename'])+'.'+artifact.extension,artifact.mime,key=key('download'),on_click='ignore',type='primary')
            if len(selected)>1:
                zip_key=fingerprint(('figures-and-data-only-v1',current['token'],[s['key'] for s in selected]))
                if st.button('Create ZIP download',key=key('zip_prepare')):
                    with st.spinner('Rendering every selected figure with these settings...'):
                        content=export_zip(selected,current['style'],current['member'],artifact,provenance)
                    st.session_state['export_editor_zip']=(zip_key,content)
                saved=st.session_state.get('export_editor_zip')
                if saved and saved[0]==zip_key:st.download_button('Download all selected figures (ZIP)',saved[1],'selected_figures.zip','application/zip',key=key('zip_download'),on_click='ignore')
