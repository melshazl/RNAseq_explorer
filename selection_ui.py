"""Ordered upload selection: filenames stay in controls, display titles go in figures."""
from dataclasses import dataclass
import hashlib
import streamlit as st

@dataclass
class SelectedFile:
    index:int
    result:object
    title:str
    reverse:bool=False
    ring_label:str=""
    ring_description:str=""

def _move(key,index,delta):
    order=list(st.session_state[key]);position=order.index(index);target=position+delta
    if 0<=target<len(order):order[position],order[target]=order[target],order[position]
    st.session_state[key]=order

def _all(indices,value):
    for i in indices:st.session_state['file_visible_'+str(i)]=value

def layout_controls(n):
    # This toolbar is part of file selection, not a separate plot type or expander.
    a,b,c,d,e=st.columns([1,1.1,1.05,1.15,1.6],gap='small',vertical_alignment='bottom')
    order=st.session_state['visual_file_order']
    a.button('Select all',on_click=_all,args=(order,True),key='files_all',width="stretch")
    b.button('Deselect all',on_click=_all,args=(order,False),key='files_none',width="stretch")
    if st.session_state.get('layout_columns',1)>n:st.session_state['layout_columns']=max(1,n)
    columns=c.number_input('Columns',1,max(1,n),min(2,max(1,n)),persist_state="session",key='layout_columns')
    custom=d.checkbox('Custom size',persist_state="session",key='layout_custom_size',help='Optionally set export width and panel height. The on-page figure always fits the available width.')
    shared=e.checkbox('Common axes',value=True,persist_state="session",key='layout_shared',help='Use the same numeric axis ranges across panels.')
    width=1200;height=max(280,min(500,int(width/columns*.75)))
    if custom:
        a,b,_=st.columns([1,1,3],gap='small')
        width=a.number_input('Export width (px)',600,6000,1200,100,persist_state="session",key='layout_figure_width')
        height=b.number_input('Panel height (px)',250,1400,500,50,persist_state="session",key='layout_panel_height')
    layout=dict(columns=int(columns),width=int(width),panel_height=int(height),shared=shared,fit_to_page=True,custom=custom)
    st.session_state['plot_layout']=layout
    return layout


def file_selection(results):
    import html
    signature=hashlib.sha256('|'.join(r.name+str(len(r.data)) for r in results).encode()).hexdigest()[:12]
    if st.session_state.get('visual_file_signature')!=signature:
        for key in list(st.session_state):
            if key.startswith(('file_visible_','file_title_','file_reverse_','file_ring_label_','file_ring_description_')):del st.session_state[key]
        st.session_state['visual_file_signature']=signature;st.session_state['visual_file_order']=list(range(len(results)));st.session_state['visual_file_settings']={}
    key='visual_file_order';order=st.session_state[key];saved=st.session_state.setdefault('visual_file_settings',{})
    st.subheader('Choose files, titles and order')
    st.caption('Edit titles and use the arrows to order panels or radial rings. Columns resize the figure to fit the page. Flip changes a comparison sign; it does not change its p-values.')
    st.markdown("""<style>
    .st-key-file_toolbar [data-testid="stHorizontalBlock"]{gap:.5rem;flex-wrap:wrap}
    .st-key-file_toolbar [data-testid="stColumn"]{min-width:100px}
    .st-key-file_toolbar button p{white-space:nowrap}
    .st-key-file_rows{max-width:820px}
    .st-key-file_toolbar{max-width:820px}
    .st-key-file_rows,.st-key-file_rows [data-testid="stVerticalBlock"]{gap:.16rem}
    .st-key-file_rows [data-testid="stHorizontalBlock"]{gap:.4rem}
    .st-key-file_rows [data-testid="stTextInput"]{max-width:280px}
    .st-key-file_rows button{min-height:32px;padding:2px 7px}
    .st-key-file_rows input{min-height:32px}
    .upload-row-name{overflow:hidden;text-overflow:ellipsis;white-space:nowrap;font-size:.82rem;line-height:32px}
    </style>""",unsafe_allow_html=True)
    with st.container(key='file_toolbar'):layout_controls(len(results))
    selected=[]
    radial=st.session_state.get('selected_plot')=='Radial gene functions'
    if radial:st.caption('Ring label is the short code on the ring (for example T1). Center description is the longer text: T1 + post FB appears as T1: post FB in the center.')
    weights=[.28,1.55,.55,1.25,.23,.23,.28] if radial else [.28,1.55,1.25,.23,.23,.28]
    with st.container(key='file_rows'):
        heads=st.columns(weights,gap='small')
        labels=['Show','Uploaded file','Ring label','Center description','','','Flip'] if radial else ['Show','Uploaded file','Plot title','','','Flip']
        for col,text in zip(heads,labels):col.caption(text)
        for position,i in enumerate(order):
            cells=st.columns(weights,gap='small',vertical_alignment='center')
            if radial:show,name,ring,title,up,down,flip=cells
            else:show,name,title,up,down,flip=cells
            settings=saved.get(i,{})
            visible=show.checkbox('Show',value=settings.get('visible',True),key='file_visible_'+str(i),label_visibility='collapsed')
            filename=html.escape(results[i].name)
            name.markdown('<div class="upload-row-name" title="'+filename+'">'+filename+'</div>',unsafe_allow_html=True)
            label=settings.get('title','Comparison '+str(i+1))
            short=settings.get('ring_label','T'+str(i+1))
            description=settings.get('ring_description',label if label!='Comparison '+str(i+1) else '')
            if radial:
                short=ring.text_input('Ring label',value=short,key='file_ring_label_'+str(i),max_chars=12,label_visibility='collapsed',help='Short ring code, such as T1. Up to 12 characters.')
                description=title.text_input('Center description',value=description,key='file_ring_description_'+str(i),max_chars=120,label_visibility='collapsed',help='Longer explanation, such as post FB. Shown in the center as T1: post FB.')
            else:label=title.text_input('Plot title',value=label,key='file_title_'+str(i),max_chars=100,label_visibility='collapsed')
            up.button('\u2191',key='file_up_'+str(i),help='Move earlier / toward the outer ring',disabled=position==0,on_click=_move,args=(key,i,-1))
            down.button('\u2193',key='file_down_'+str(i),help='Move later / toward the inner ring',disabled=position==len(order)-1,on_click=_move,args=(key,i,1))
            reverse=flip.checkbox('Flip direction',value=settings.get('reverse',False),key='file_reverse_'+str(i),label_visibility='collapsed',help='Reverse this comparison only if the provider used the opposite group direction.')
            saved[i]={'title':label,'visible':visible,'reverse':reverse,'ring_label':short,'ring_description':description}
            if visible:selected.append(SelectedFile(i,results[i],('Comparison '+str(i+1)) if radial else label.strip(),reverse,short.strip(),description.strip()))
    if radial and any(not x.ring_label for x in selected):st.error('Give each selected ring a short label, such as T1.');return []
    if any(not x.title for x in selected):st.error('Give each selected file a plot title.');return []
    if len({x.title for x in selected})!=len(selected):st.error('Give selected files different plot titles so legends and downloads can be identified.');return []
    if not selected:st.info('Select Show beside one or more files.')
    return selected
