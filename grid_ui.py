"""Rendering and downloads shared by every plot type."""
import hashlib
import streamlit as st
from .grid import build_grid,figure_bytes,selection_bundle

def render_panels(panels,layout,style,colors):
    from .performance import session_value,fingerprint
    columns=min(layout['columns'],len(panels));width=layout['width']
    signature=fingerprint((st.session_state.get('active_view_key'),layout,style))
    def assemble():
        individual,grid,dims=build_grid(panels,columns,width,layout['panel_height'],layout['shared'],style['font'],style['title'],style['names'],fit_to_page=True)
        screen=grid
        if width>1200:
            _,screen,_=build_grid(panels,columns,1200,layout['panel_height'],layout['shared'],style['font'],style['title'],style['names'],fit_to_page=True)
        return individual,grid,dims,screen,screen.to_json()
    panels,grid,dims,screen,screen_json=session_value('grid',signature,assemble)
    st.session_state['grid_layout']=dims
    st.session_state['grid_panel_keys']=[p.key for p in panels]
    st.session_state['visible_plot_titles']=[p.label for p in panels]
    st.session_state['visible_plot_json']=screen_json
    st.session_state['grid_signature']=signature
    st.caption(f"{len(panels)} selected plots; {dims['rows']} rows x {columns} columns; individual figures {dims['panel_width']} x {dims['panel_height']} pixels")
    st.plotly_chart(screen,width="stretch",theme=None,config={'displaylogo':False,'responsive':True,'modeBarButtonsToRemove':['toImage']},key='selected_plot_grid',alt='Selected comparisons in the chosen order; exact plotted values are available in the CSV download.')
    from .plot_data import selection_data,csv_bytes
    st.caption('CSV exports include exact plotted values, source measurements and figure settings. Filter record_type to plot_value to plot x/y (or x/y/z for a heatmap) in another program.')
    st.download_button('Download the data behind this selection (CSV)',lambda:csv_bytes(selection_data(panels,screen)),'selected_plot_data.csv','text/csv',on_click='ignore')
    export_panels(panels,grid,dims)

def export_panels(panels,grid,dims):
    from .export_ui import export_editor_button
    import pandas as pd
    sources=[{'key':'grid','label':'Whole grid','figure':grid,'data':lambda:pd.concat([p.data.assign(plot_title=p.label,source_key=p.key) for p in panels],ignore_index=True),'plot_settings':{'panels':[{'key':p.key,'title':p.label,**p.settings} for p in panels]}}]
    sources.extend({'key':p.key,'label':p.label,'figure':p.figure,'data':p.data,'plot_settings':p.settings} for p in panels)
    export_editor_button(sources,st.session_state['grid_signature'],{'reference':st.session_state.get('reference'),'sources':st.session_state.get('sources'),'processing':st.session_state.get('extra_settings',{}).get('analysis_settings'),'design_checks':st.session_state.get('extra_settings',{}).get('design_checks')})
    from .plot_data import panel_data,csv_bytes
    with st.expander('Data for individual plots'):
        for i,panel in enumerate(panels):
            st.download_button('Download '+panel.label+' data',lambda panel=panel:csv_bytes(panel_data(panel)),f'panel_{i+1}_data.csv','text/csv',key='grid_csv_'+panel.key,on_click='ignore')
