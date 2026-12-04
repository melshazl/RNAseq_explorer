"""Numeric display limits; measurements and statistical thresholds are unchanged."""
import math
from .data import ValidationError


def parse_limits(values):
    out={}
    for letter,ends in values.items():
        numbers=[]
        for value in ends:
            if value is None or not str(value).strip():numbers.append(None);continue
            if ',' in str(value):raise ValidationError('Use a dot for decimals in axis limits, for example 0.5.')
            try:number=float(value)
            except (TypeError,ValueError):raise ValidationError('Axis limits must be numbers or empty fields.')
            if not math.isfinite(number):raise ValidationError('Axis limits must be finite numbers.')
            numbers.append(number)
        if numbers[0] is not None and numbers[1] is not None and numbers[0]>=numbers[1]:raise ValidationError(letter.upper()+' maximum must be greater than its minimum.')
        if any(n is not None for n in numbers):out[letter]=numbers
    return out


def apply_limits(figure,limits):
    import numpy as np
    for letter,ends in limits.items():
        axis=getattr(figure.layout,letter+'axis')
        if axis.type=='category':continue
        values=list(ends)
        if axis.type=='log':
            if any(v is not None and v<=0 for v in values):raise ValidationError('Limits on the logarithmic '+letter.upper()+' axis must be greater than zero. Enter the original count values, not their logarithms.')
            values=[float(np.log10(v)) if v is not None else None for v in values]
        if not any(v is not None for v in values):continue
        mode='min' if values[0] is None else 'max' if values[1] is None else False
        getattr(figure,'update_'+letter+'axes')(range=values,autorange=mode)
    if limits:
        meta=dict(figure.layout.meta or {});meta['axis_limits']=limits;figure.update_layout(meta=meta)
    return figure


def axis_controls(plot_name):
    import streamlit as st
    import hashlib
    numeric={'Volcano':['x','y'],'MA':['x','y'],'Top genes':['x'],'PCA':['x','y'],'Distribution':['y'],'Gene expression':['y'],'Normalized comparison':['x','y'],'Time course':['y']}.get(plot_name,[])
    if not numeric:return {}
    scope='axes_'+hashlib.sha256(plot_name.encode()).hexdigest()[:10]
    saved=st.session_state.setdefault('axis_limits_by_plot',{}).get(plot_name,{})
    def reset():
        st.session_state.setdefault('axis_limits_by_plot',{}).pop(plot_name,None)
        for letter in numeric:
            for i in [0,1]:st.session_state[scope+letter+str(i)]=''
    with st.expander('Axis limits: choose the displayed range',expanded=True):
        st.caption('X is horizontal; Y is vertical. Leave a field empty for an automatic limit. These limits change the picture, not the data or significance cutoffs. Double-clicking a plot resets a temporary mouse zoom; the fields below save your chosen range.')
        with st.form(scope,border=False):
            fields=st.columns(len(numeric)*2,gap='small');values={}
            for j,letter in enumerate(numeric):
                ends=saved.get(letter,[None,None]);values[letter]=[]
                for i,label in enumerate(['minimum','maximum']):
                    value=fields[j*2+i].text_input(letter.upper()+' '+label,value='' if ends[i] is None else str(ends[i]),key=scope+letter+str(i))
                    values[letter].append(value)
            if plot_name=='Volcano':st.caption('The vertical value is -log10(p/FDR). For example, try Y maximum = 10 to inspect the lower part of a stretched volcano plot.')
            if plot_name=='MA':st.caption('The horizontal axis uses logarithmic spacing. Enter positive mean-count values for its limits.')
            a,b=st.columns(2)
            applied=a.form_submit_button('Apply axis limits',key=scope+'_apply')
            b.form_submit_button('Use automatic ranges',key=scope+'_reset',on_click=reset)
        if applied:
            limits=parse_limits(values)
            if plot_name=='MA' and any(v is not None and v<=0 for v in limits.get('x',[])):raise ValidationError('MA horizontal limits must be positive mean counts.')
            st.session_state['axis_limits_by_plot'][plot_name]=limits
    return st.session_state['axis_limits_by_plot'].get(plot_name,{})
