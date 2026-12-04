"""Keep global upload bytes across programmatic page changes, without disk storage."""
from dataclasses import dataclass
import streamlit as st

@dataclass(frozen=True)
class SessionUpload:
    name: str
    content: bytes
    def getvalue(self): return self.content

def _capture_upload(widget_key, key):
    value=st.session_state.get(widget_key)
    st.session_state['retained_'+key]=None if value is None else SessionUpload(value.name,value.getvalue())

def _remove_upload(key):
    st.session_state['retained_'+key]=None
    st.session_state['upload_generation_'+key]=st.session_state.get('upload_generation_'+key,0)+1

def sidebar_upload(label, *, key, **options):
    generation=st.session_state.get('upload_generation_'+key,0)
    widget_key=key if not generation else key+'_r'+str(generation)
    value=st.file_uploader(label,key=widget_key,on_change=_capture_upload,args=(widget_key,key),**options)
    if value is not None:
        previous=st.session_state.get('retained_'+key)
        content=value.getvalue()
        if previous is None or previous.name!=value.name or previous.content!=content:
            st.session_state['retained_'+key]=SessionUpload(value.name,content)
    saved=st.session_state.get('retained_'+key)
    if saved is not None:
        if value is None: st.caption('Active file: '+saved.name)
        remove_label='Remove reference file' if key=='reference_genbank' else 'Remove class table'
        st.button(remove_label,key='remove_'+key,on_click=_remove_upload,args=(key,),type='tertiary')
    return saved
