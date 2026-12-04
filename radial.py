"""Reference-specific functional fractions; inspired by the supplied Figure 17 notebook."""
import numpy as np
import pandas as pd
import plotly.graph_objects as go

def validate_mapping(mapping,accession):
    required={"accession","gene_id","class","subclass"}
    if not required.issubset(mapping): raise ValueError("Class table needs accession, gene_id, class, subclass. Use gene IDs from the same reference as your results.")
    m=mapping.copy()
    for c in required:m[c]=m[c].astype("string").str.strip()
    if m[list(required)].isna().any().any() or m[list(required)].astype(str).apply(lambda c:c.str.strip().eq("")).any().any(): raise ValueError("Fill every accession, gene ID, class, and subclass.")
    if not m.accession.astype(str).eq(accession).all(): raise ValueError("Class-table accession does not match the chosen reference. Upload a mapping validated for that reference.")
    return m.drop_duplicates(["gene_id","class","subclass"])

def align_class_mapping(mapping,data):
    """Use exact IDs first, then unique exact supplied symbols, for one comparison.

    Return memberships keyed to the original input rows; retain canonical locus
    IDs separately. Never rewrite a result identifier or count one locus twice.
    """
    m=mapping.copy();canonical=m.gene_id.astype(str)
    observed=set(data.gene_id.astype(str));direct=set(canonical)&observed
    symbol_keys=set(m.loc[m.gene.astype(str).eq(canonical),'gene_id']) if 'gene' in m else set()
    chosen={gene:gene for gene in direct};methods={gene:('Exact gene name' if gene in symbol_keys else 'Exact gene ID') for gene in direct};issues=[]
    if 'gene' in m:
        names=m[['gene_id','gene']].dropna().astype(str)
        names['gene']=names.gene.str.strip();names=names[names.gene.ne('')].drop_duplicates()
        ambiguous=set(names.groupby('gene').gene_id.nunique().loc[lambda n:n.gt(1)].index)
        labels=data[['gene_id']].copy()
        labels['gene']=data.gene.fillna('').astype(str).str.strip() if 'gene' in data else ''
        labels['gene']=labels.gene.mask(labels.gene.eq(''),labels.gene_id)
        # A stable ID always wins, even if its supplied label is inconsistent.
        labels=labels[~labels.gene_id.isin(set(canonical))]
        duplicate_labels=set(labels.groupby('gene').gene_id.nunique().loc[lambda n:n.gt(1)].index)
        for symbol in set(labels.gene)&set(names.gene)&(ambiguous|duplicate_labels):
            issues.append({'gene':symbol,'reason':'Name matches multiple catalogue loci or uploaded rows. Use unique locus IDs for these genes.'})
        pairs=names[~names.gene.isin(ambiguous)].merge(labels[~labels.gene.isin(duplicate_labels)],on='gene',suffixes=('_catalogue','_source'))
        pairs=pairs.drop_duplicates(['gene_id_catalogue','gene_id_source'])
        duplicate_loci=set(pairs.groupby('gene_id_catalogue').gene_id_source.nunique().loc[lambda n:n.gt(1)].index)
        for row in pairs.itertuples(index=False):
            locus=str(row.gene_id_catalogue)
            if locus in direct:
                issues.append({'gene':row.gene,'reason':'The catalogue identifier is also present in this file. Only that row is counted, to avoid counting the same gene twice.'})
            elif locus in duplicate_loci:
                issues.append({'gene':row.gene,'reason':'Several uploaded names point to the same locus. Supply one unique locus-ID row for this gene.'})
            else:chosen[locus]=row.gene_id_source;methods[locus]='Exact gene name'
    m['catalogue_gene_id']=canonical;m['source_gene_id']=canonical.map(chosen)
    m['class_match']=canonical.map(methods).fillna('No matching uploaded row')
    m['gene_id']=m.source_gene_id.fillna(canonical)
    m=m.rename(columns={c:'catalogue_'+c for c in ['gene','product','protein_id'] if c in m})
    return m,pd.DataFrame(issues,columns=pd.Index(['gene','reason'])).drop_duplicates()


def summarize(results,mapping,alpha,lfc,metric="padj"):
    rows=[];details=[]
    for time,df in results:
        if df.gene_id.duplicated().any(): raise ValueError("Each comparison needs one row per gene ID.")
        if metric not in df: raise ValueError("This comparison has no "+metric+" column.")
        aligned,_=align_class_mapping(mapping,df)
        joined=aligned.merge(df,on="gene_id",how="left",validate="many_to_one")
        joined["time"]=time;details.append(joined)
        for (parent,child),g in joined.groupby(["class","subclass"],sort=False):
            measured=g[np.isfinite(g.log2FoldChange)].drop_duplicates("catalogue_gene_id")
            higher=measured[(measured[metric]<alpha)&(measured.log2FoldChange>lfc)]
            lower=measured[(measured[metric]<alpha)&(measured.log2FoldChange< -lfc)]
            n=len(measured)
            rows.append(dict(time=time,**{"class":parent,"subclass":child},mapped_loci=g.catalogue_gene_id.nunique(),measured_loci=n,higher_loci=len(higher),lower_loci=len(lower),higher_percent=100*len(higher)/n if n else np.nan,lower_percent=100*len(lower)/n if n else np.nan,mean_log2FC=measured.log2FoldChange.mean()))
    return pd.DataFrame(rows),pd.concat(details,ignore_index=True)

# Parent bands and module order follow the supplied Figure 17 notebook.
SECTION_COLORS={'Biosynthesis':'#F2C500','Degradation':'#E67E22','Transport / uptake':'#8D6E63','TCA, ATP & redox':'#12A8D8','Stress responses':'#B565A7','Motility':'#7C3AED','Cellular Component':'#98D83E'}
SECTION_COLORS.update({'Translation':'#7C3AED','Central carbon':'#0F9D8A','Oxygen and fermentation':'#3B82F6','Protein folding and export':'#9C6ADE','Envelope stress':'#E5A33B','Oxidative stress':'#DF5D68','Nutrient acquisition':'#4DAB89','Growth and survival':'#7B8794','Genome maintenance':'#8A6951','Cell growth and envelope':'#C88ACD'})
MODULE_ORDER=['AA biosynthesis','FA synthesis','Nucleotide biosyn.','FA degradation','Carb. uptake','Transporter activity','TCA cycle','ATP synthase','NADH dehydrogenase','Cytochrome oxidases','Heat shock','Chaperone activity','Protein production','Flagellar system','Respiratory membrane','Cell envelope']

def ordered_mapping(mapping):
    m=mapping.copy();parents=list(SECTION_COLORS)
    m['_parent']=m['class'].map(lambda v:parents.index(v) if v in parents else len(parents))
    m['_child']=m.subclass.map(lambda v:MODULE_ORDER.index(v) if v in MODULE_ORDER else len(MODULE_ORDER))
    return m.sort_values(['_parent','_child'],kind='stable').drop(columns=['_parent','_child'])

def sector_path(start,end,bottom,top,steps=20):
    a=np.linspace(start,end,max(3,steps,int(np.ceil(abs(end-start)/np.deg2rad(2)))+1));angles=np.concatenate([a,a[::-1]])
    radii=np.concatenate([np.full(len(a),top),np.full(len(a),bottom)])
    return np.sin(angles)*radii,np.cos(angles)*radii

def contrast_ink(color):
    """Choose readable band lettering for colors supplied by the color picker."""
    raw=str(color).lstrip('#')
    if len(raw)==3:raw=''.join(c*2 for c in raw)
    if len(raw)!=6:return '#17202A'
    rgb=[int(raw[i:i+2],16)/255 for i in [0,2,4]]
    linear=[v/12.92 if v<=.04045 else ((v+.055)/1.055)**2.4 for v in rgb]
    luminance=sum(v*w for v,w in zip(linear,[.2126,.7152,.0722]))
    return '#FFFFFF' if luminance<.179 else '#17202A'

def ring_text(time,index,ring_labels=None,descriptions=None):
    """Short ring code and independent center text, with readable legacy defaults."""
    time=str(time)
    if ring_labels is not None:code=str(ring_labels.get(time,'T'+str(index+1))).strip()
    else:code=time if len(time)<=10 else 'T'+str(index+1)
    if not code:raise ValueError('Give every ring a short label, such as T1.')
    description=str((descriptions or {}).get(time,time if time!=code else '')).strip()
    return code,description,(code+': '+description if description else code)


def radial_figure(summary,higher='#2980B9',lower='#C0392B',names=('Higher','Lower'),hole=6.1,title='Differential gene expression map',descriptions=None,show_percent=True,class_colors=None,ring_labels=None,width=1300,height=1150):
    import html,textwrap
    esc=lambda v:html.escape(str(v))
    terms=list(summary[['class','subclass']].drop_duplicates().itertuples(index=False,name=None))
    times=list(dict.fromkeys(summary.time));n=len(terms)
    canvas_width,canvas_height=int(width),int(height)
    if not n or not times:raise ValueError('Choose at least one subclass and one comparison.')
    gap=np.deg2rad(20);step=(2*np.pi-gap)/n;theta=gap/2+step/2+np.arange(n)*step
    labels={time:ring_text(time,i,ring_labels,descriptions) for i,time in enumerate(times)}
    legend_lines={time:textwrap.wrap(labels[time][2],24,break_long_words=True) or [labels[time][0]] for time in times}
    thickness=.66;stride=.78;inner=max(float(hole),3.5)
    drawable=max(120,min(canvas_width-180,canvas_height-160))
    outer_padding=(len(times)-1)*stride+thickness+.46+.54+.72+2.4
    minimum_legend_pixels=8*1.3*sum(len(v) for v in legend_lines.values())+12*max(0,len(times)-1)
    while inner<30:
        unit_pixels=drawable/(2*(inner+outer_padding))
        budget=inner*1.01*unit_pixels-max(.95*unit_pixels,18)
        if budget>=minimum_legend_pixels:break
        inner+=.5
    bottoms={t:inner+(len(times)-1-i)*stride for i,t in enumerate(times)}
    band_bottom=max(bottoms.values())+thickness+.46;band_top=band_bottom+.54
    label_r=band_top+.72;limit=label_r+2.4
    fig=go.Figure();shapes=[];annotations=[];inspection_regions=[]
    from .radial_inspection import inspection_key
    def add_shape(**kwargs):shapes.append(kwargs)
    def add_annotation(**kwargs):annotations.append(kwargs)
    palette={**SECTION_COLORS,**(class_colors or {})}
    def shape(a,b,r0,r1,color,line='white'):
        x,y=sector_path(a,b,r0,r1)
        path='M '+ ' L '.join(f'{px:.5f},{py:.5f}' for px,py in zip(x,y))+' Z'
        add_shape(type='path',path=path,fillcolor=color,line=dict(color=line,width=.6),layer='below')
    def annotate(x,y,text,size=12,color='#17202A',**kwargs):add_annotation(x=x,y=y,text=text,showarrow=False,font=dict(size=size,color=color,family='Arial'),**kwargs)
    # Quiet circular tracks and separators reproduce the notebook's annular layout.
    for time in times:
        bottom=bottoms[time]
        for i,angle in enumerate(theta):shape(angle-step*.41,angle+step*.41,bottom,bottom+thickness,'#EEF2F5')
        for radius in [bottom,bottom+thickness]:add_shape(type='circle',x0=-radius,y0=-radius,x1=radius,y1=radius,line=dict(color='#D7DEE6',width=.6),layer='below')
    for i in range(n+1):
        a=gap/2+i*step
        add_shape(type='line',x0=np.sin(a)*(inner-.05),y0=np.cos(a)*(inner-.05),x1=np.sin(a)*band_top,y1=np.cos(a)*band_top,line=dict(color='#EDF1F5',width=.6),layer='below')
    for ti,time in enumerate(times):
        sub=summary[summary.time.eq(time)].set_index(['class','subclass']).reindex(terms)
        for direction,col,color,name in [(-1,'higher_percent',higher,names[0]),(1,'lower_percent',lower,names[1])]:
            xs=[];ys=[];custom=[]
            for i,(parent,child) in enumerate(terms):
                row=sub.loc[(parent,child)];percent=row[col]
                angle=theta[i]+direction*step*.82*.21;bottom=bottoms[time]
                inspection_regions.append({'id':str(ti)+':'+str(i)+':'+col, 'group':inspection_key(time,parent,child), 'direction':'higher' if direction<0 else 'lower', 'start':float(angle-step*.82*.18), 'end':float(angle+step*.82*.18), 'inner':float(bottom), 'outer':float(bottom+thickness), 'corner':('top' if np.cos(angle)>=0 else 'bottom')+'-'+('left' if np.sin(angle)<0 else 'right')})
                if not np.isfinite(percent) or percent<=0:continue
                height=thickness*min(1.,percent/100)
                x,y=sector_path(angle-step*.82*.18,angle+step*.82*.18,bottom,bottom+height)
                xs.extend([*x,None]);ys.extend([*y,None]);custom.extend([[labels[time][2],parent,child,int(row.measured_loci),float(percent)]]*(len(x)+1))
                if show_percent:
                    r=bottom+height+.08
                    rotation=np.degrees(angle)%360
                    if 90<rotation<270:rotation-=180
                    annotate(np.sin(angle)*r,np.cos(angle)*r,f'<b>{percent:.0f}%</b>',size=max(8,11-len(times)*.2),textangle=rotation,bgcolor='rgba(255,255,255,.9)',borderpad=0)
            fig.add_trace(go.Scatter(x=xs,y=ys,mode='lines',fill='toself',fillcolor=color,line=dict(color='white',width=.3),name=esc(name),legendgroup=name,showlegend=False,customdata=custom,hoveron='fills+points',hovertemplate='%{customdata[0]}<br>%{customdata[1]} / %{customdata[2]}<br>Measured genes: %{customdata[3]}<br>Selected: %{customdata[4]:.1f}%<extra>'+esc(name)+'</extra>'))
        badge=labels[time][0]
        annotate(0,bottoms[time]+thickness/2,'<b>'+esc(badge)+'</b>',size=13,bgcolor='white',bordercolor='#AAB3BC',borderwidth=1,borderpad=2,name='ring_badge_'+str(ti))
    # Colored parent arcs, with upright text following each band.
    parents=list(dict.fromkeys(p for p,c in terms))
    fallback=['#A7D8DE','#F4B6C2','#B7C9E2','#BDE0A8','#F3CEA2']
    for pi,parent in enumerate(parents):
        indices=[i for i,(p,c) in enumerate(terms) if p==parent]
        # A parent may occur in several runs in a custom catalogue; never bridge other classes.
        runs=[]
        for i in indices:
            if not runs or i!=runs[-1][-1]+1:runs.append([i])
            else:runs[-1].append(i)
        for run in runs:
            center=(theta[run[0]]+theta[run[-1]])/2;width=len(run)*step*.96
            shape(center-width/2,center+width/2,band_bottom,band_top,palette.get(parent,fallback[pi%len(fallback)]))
            text=str(parent);lower_half=np.pi/2<center%(2*np.pi)<3*np.pi/2
            char_step=min(np.deg2rad(2.35),width*.72/max(1,len(text)-1))
            for j,char in enumerate(text):
                if char==' ':continue
                a=center+(j-(len(text)-1)/2)*char_step*(-1 if lower_half else 1)
                rot=np.degrees(a)+(180 if lower_half else 0)
                r=band_bottom+.24
                annotate(np.sin(a)*r,np.cos(a)*r,'<b>'+esc(char)+'</b>',size=11,textangle=rot%360,color=contrast_ink(palette.get(parent,fallback[pi%len(fallback)])))
    concise={'Chaperone activity':'Chaperones','NADH dehydrogenase':'NADH DH','Respiratory membrane':'Resp. membrane','Transporter activity':'Transporters'}
    for i,(parent,child) in enumerate(terms):
        a=theta[i];x,y=np.sin(a)*label_r,np.cos(a)*label_r
        add_shape(type='line',x0=np.sin(a)*(band_top+.08),y0=np.cos(a)*(band_top+.08),x1=x,y1=y,line=dict(color='#AAB3BC',width=.7))
        label='<br>'.join(esc(v) for v in textwrap.wrap(concise.get(child,child),24))
        annotate(x,y,'<b>'+label+'</b>',size=12,xanchor='left' if np.sin(a)>.16 else 'right' if np.sin(a)<-.16 else 'center',bgcolor='rgba(255,255,255,.94)')
    # Spacious central legend with user titles, never filenames.
    left=-inner*.70;right=inner*.08;top=inner*.43
    units_per_pixel=2*limit/drawable
    heading_font=max(7,min(13,(inner*.70/units_per_pixel)/10))
    annotate(left,top,'<b>Rings / time points</b>',size=heading_font,xanchor='left',yanchor='bottom',name='ring_legend_heading')
    body_top=top-max(.95,18*units_per_pixel)
    available_pixels=(body_top+inner*.58)/units_per_pixel
    gap_pixels=12
    total_lines=sum(len(v) for v in legend_lines.values())
    body_font=max(4,min(12,(available_pixels-gap_pixels*max(0,len(times)-1))/(1.3*max(1,total_lines))))
    cursor=body_top
    for i,time in enumerate(times):
        code=labels[time][0];lines=legend_lines[time]
        first=lines[0]
        first=('<b>'+esc(code)+'</b>'+esc(first[len(code):])) if first.startswith(code) else esc(first)
        line='<br>'.join([first]+[esc(v) for v in lines[1:]])
        annotate(left,cursor,line,size=body_font,xanchor='left',yanchor='top',name='ring_legend_'+str(i))
        cursor-=(len(lines)*body_font*1.3+gap_pixels)*units_per_pixel
    add_shape(type='line',x0=0,y0=-inner*.5,x1=0,y1=inner*.5,line=dict(color='#D7DEE6',width=1))
    annotate(right,top,'<b>Ring bars</b>',size=13,xanchor='left')
    for i,(color,name) in enumerate([(higher,names[0]),(lower,names[1])]):
        yy=top-.7-i*.6
        add_shape(type='rect',x0=right,y0=yy-.12,x1=right+.27,y1=yy+.12,fillcolor=color,line=dict(width=0))
        label='<br>'.join(esc(v) for v in textwrap.wrap(name,23))
        annotate(right+.4,yy,label,size=11,xanchor='left')
    annotate(right,top-2.3,'Bar height and label =<br>percentage of measured genes<br>in the selected direction.<br><br>Missing measurements are<br>unavailable, not zero response.',size=10,xanchor='left',yanchor='top')
    fig.update_layout(shapes=shapes,annotations=annotations,template='plotly_white',separators='.,',width=canvas_width,height=canvas_height,title=dict(text=esc(title),x=.5,xanchor='center',font=dict(size=23,color='#17202A')),margin=dict(l=90,r=90,t=100,b=60),showlegend=False,hovermode='closest',xaxis=dict(visible=False,range=[-limit,limit],constrain='domain'),yaxis=dict(visible=False,range=[-limit,limit],scaleanchor='x',scaleratio=1),plot_bgcolor='white',paper_bgcolor='white')
    fig.update_layout(meta={'radial_inspection_regions':inspection_regions})
    return fig
