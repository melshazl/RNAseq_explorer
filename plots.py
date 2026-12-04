"""Interactive views of differential-expression results and normalized gene x sample matrices.

Sample PCA and correlation use log2(normalized counts + 1). Imported PC columns
are never used. These exploratory transformations do not create DE p-values.
"""
from __future__ import annotations
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from .data import classify_results

DEFAULT_COLORS = {"Higher": "#B84C38", "Lower": "#247BA0", "Not significant": "#ADB5BD", "Not tested": "#DDD9D0"}


def style_figure(fig, *, title=None, x_label=None, y_label=None, font_size=14, height=550):
    """Apply shared readable styling and optional user labels."""
    fig.update_layout(template="plotly_white", separators=".,", font={"family": "Arial, sans-serif", "size": font_size},
                      height=height, margin={"l": 65, "r": 35, "t": 110, "b": 65},
                      title={"y": .98, "yanchor": "top", "xref": "paper", "x": 0, "xanchor": "left"},
                      legend={"title_text": "", "orientation": "h", "y": 1.02, "yanchor": "bottom", "x": 0}, hoverlabel={"font_size": 13})
    if title is not None:
        fig.update_layout(title={"text": title})
    if x_label is not None:
        fig.update_xaxes(title=x_label)
    if y_label is not None:
        fig.update_yaxes(title=y_label)
    return fig


def _results(df, alpha, min_lfc):
    required = {"log2FoldChange", "padj"}
    missing = required.difference(df.columns)
    if missing:
        raise ValueError("This plot needs these result columns: " + ", ".join(sorted(missing)))
    out = df.copy()
    for col in required | ({"baseMean"} & set(out.columns)):
        out[col] = pd.to_numeric(out[col], errors="coerce")
    if "gene_id" not in out:
        out["gene_id"] = out["ID"].astype(str) if "ID" in out else out.index.astype(str)
    out["gene_id"] = out["gene_id"].astype(str)
    if "gene" not in out:
        out["gene"] = out["gene_id"]
    out["gene"] = out["gene"].fillna(out["gene_id"]).astype(str)
    out["display_label"] = np.where(out["gene"].eq("") | out["gene"].eq(out["gene_id"]), out["gene_id"], out["gene"] + " (" + out["gene_id"] + ")")
    if "status" not in out:
        out = classify_results(out, alpha=alpha, min_abs_lfc=min_lfc)
    if "baseMean" not in out:
        out["baseMean"] = np.nan
    return out


def _palette(colors):
    return {**DEFAULT_COLORS, **(colors or {})}


def _hover_data(df):
    return np.column_stack([df.display_label, df.baseMean, df.log2FoldChange, df.padj])


def _label_mask(df, labels):
    if labels is None:
        return pd.Series(False, index=df.index)
    selected = {str(x) for x in labels}
    return df.gene_id.isin(selected) | df.gene.isin(selected)


def volcano(df, alpha=.05, min_lfc=1., *, colors=None, labels=None):
    """Effect size vs adjusted significance; exact zero q-values capped at 300."""
    data = _results(df, alpha, min_lfc)
    data = data[np.isfinite(data.log2FoldChange) & data.padj.notna()].copy()
    if data.empty:
        raise ValueError("There are no genes with both a fold change and an adjusted p-value to plot.")
    if ((data.padj < 0) | (data.padj > 1)).any():
        raise ValueError("Adjusted p-values must be between 0 and 1.")
    data["neglog10"] = -np.log10(data.padj.clip(lower=1e-300))
    palette, fig = _palette(colors), go.Figure()
    for status in dict.fromkeys([*DEFAULT_COLORS, *data.status.unique()]):
        part = data[data.status.eq(status)]
        if part.empty:
            continue
        fig.add_trace(go.Scatter(x=part.log2FoldChange, y=part.neglog10, mode="markers", name=status,
                      marker={"color": palette.get(status, "#ADB5BD"), "size": 6, "opacity": .7}, customdata=_hover_data(part),
                      hovertemplate="%{customdata[0]}<br>log2 fold change: %{customdata[2]:.3f}<br>Adjusted p: %{customdata[3]:.3g}<br>Mean normalized count: %{customdata[1]:.2f}<extra></extra>"))
    selected = data[_label_mask(data, labels)]
    if not selected.empty:
        fig.add_trace(go.Scatter(x=selected.log2FoldChange, y=selected.neglog10, mode="text", text=selected.gene, textposition="top center", name="Gene labels", showlegend=False, hoverinfo="skip"))
    fig.add_hline(y=-np.log10(alpha), line_dash="dot", line_color="#7C858B")
    for val in [-min_lfc, min_lfc]:
        fig.add_vline(x=val, line_dash="dot", line_color="#7C858B")
    return style_figure(fig, title="Which genes changed?", x_label="log2 fold change (chosen comparison)", y_label="-log10(adjusted p-value)")


def ma_plot(df, alpha=.05, min_lfc=1., *, colors=None, labels=None):
    """Mean normalized abundance vs fold change; zero means excluded on log x."""
    data = _results(df, alpha, min_lfc)
    data = data[np.isfinite(data.log2FoldChange) & np.isfinite(data.baseMean) & data.baseMean.gt(0)]
    if data.empty:
        raise ValueError("The MA plot needs positive mean normalized counts and finite fold changes.")
    palette, fig = _palette(colors), go.Figure()
    for status in dict.fromkeys([*DEFAULT_COLORS, *data.status.unique()]):
        part = data[data.status.eq(status)]
        if part.empty:
            continue
        fig.add_trace(go.Scatter(x=part.baseMean, y=part.log2FoldChange, mode="markers", name=status,
                      marker={"color": palette.get(status, "#ADB5BD"), "size": 6, "opacity": .7}, customdata=_hover_data(part),
                      hovertemplate="%{customdata[0]}<br>Mean normalized count: %{customdata[1]:.2f}<br>log2 fold change: %{customdata[2]:.3f}<br>Adjusted p: %{customdata[3]:.3g}<extra></extra>"))
    selected = data[_label_mask(data, labels)]
    if not selected.empty:
        fig.add_trace(go.Scatter(x=selected.baseMean, y=selected.log2FoldChange, mode="text", text=selected.gene, textposition="top center", showlegend=False, hoverinfo="skip"))
    fig.update_xaxes(type="log")
    fig.add_hline(y=0, line_color="#7C858B")
    return style_figure(fig, title="Change across expression levels", x_label="Mean normalized count (log scale)", y_label="log2 fold change (chosen comparison)")


def top_genes(df, alpha=.05, min_lfc=1., n=20, *, colors=None):
    """Largest absolute effects among genes passing the selected rules."""
    data = _results(df, alpha, min_lfc)
    data = data[data.status.isin(["Higher", "Lower"]) & np.isfinite(data.log2FoldChange)].copy()
    if data.empty:
        raise ValueError("No genes pass these significance and fold-change filters. Try another comparison or adjust the filters.")
    data = data.assign(_effect=data.log2FoldChange.abs()).nlargest(int(n), "_effect").sort_values("log2FoldChange")
    palette = _palette(colors)
    fig = go.Figure(go.Bar(x=data.log2FoldChange, y=data.gene_id, orientation="h", text=data.gene.mask(data.gene.str.strip().eq(""),data.gene_id), textposition="outside", cliponaxis=False, constraintext="none", showlegend=False, marker_color=[palette.get(s, "#ADB5BD") for s in data.status], customdata=_hover_data(data), hovertemplate="%{customdata[0]}<br>log2 fold change: %{customdata[2]:.3f}<br>Selected evidence: %{customdata[3]:.3g}<extra></extra>"))
    fig.add_vline(x=0, line_color="#7C858B")
    style_figure(fig, title="Genes with the largest significant changes", x_label="log2 fold change (chosen comparison)", height=max(450, len(data)*25+170))
    fig.update_yaxes(type="category",visible=False,showticklabels=False,title=None)
    fig.update_layout(uniformtext=dict(mode="show",minsize=0))
    return fig


def _matrix(matrix):
    if not isinstance(matrix, pd.DataFrame) or matrix.empty:
        raise ValueError("This plot needs a normalized-count table with genes in rows and samples in columns.")
    try:
        out = matrix.astype(float)
    except (TypeError, ValueError) as exc:
        raise ValueError("Normalized sample values must all be numbers.") from exc
    if not np.isfinite(out.to_numpy()).all() or (out.to_numpy() < 0).any():
        raise ValueError("Normalized sample values must be finite, nonnegative numbers. Remove genes with missing sample values or correct the input.")
    if out.index.has_duplicates or out.columns.has_duplicates:
        raise ValueError("Gene IDs and sample names must be unique for sample plots.")
    out.index, out.columns = out.index.astype(str), out.columns.astype(str)
    return out


def _gene_labels(ids, labels=None):
    if labels is None:
        return [str(i) for i in ids]
    if isinstance(labels, pd.Series):
        labels = labels.to_dict()
    return [str(labels.get(i, i)) for i in ids]


def expression_heatmap(matrix, *, genes=None, labels=None, top_n=40, zscore=True, colorscale="RdBu_r"):
    values = np.log2(_matrix(matrix)+1)
    if genes is not None:
        missing = set(map(str, genes)).difference(values.index)
        if missing:
            raise ValueError("These gene IDs are absent from the count table: " + ", ".join(sorted(missing)[:8]))
        values = values.loc[list(map(str, genes))]
    else:
        values = values.loc[values.var(axis=1).nlargest(min(int(top_n), len(values))).index]
    if values.empty:
        raise ValueError("Select at least one gene to show in the heatmap.")
    if zscore:
        std = values.std(axis=1, ddof=0).replace(0, np.nan)
        values = values.sub(values.mean(axis=1), axis=0).div(std, axis=0).fillna(0)
    fig = go.Figure(go.Heatmap(z=values.to_numpy(), x=values.columns.tolist(), y=_gene_labels(values.index, labels), colorscale=colorscale, zmid=0 if zscore else None, colorbar={"title": "Row z-score" if zscore else "log2(count + 1)"}, hovertemplate="Sample: %{x}<br>Gene: %{y}<br>Value: %{z:.2f}<extra></extra>"))
    fig.update_yaxes(autorange="reversed")
    return style_figure(fig, title="Expression patterns across samples", x_label="Sample", y_label="Gene", height=max(450,len(values)*18+170))


def _metadata(metadata, samples):
    if metadata is None:
        return pd.DataFrame(index=samples)
    out = metadata.copy()
    if "sample_id" in out:
        out = out.set_index("sample_id")
    out.index = out.index.astype(str)
    if out.index.has_duplicates:
        raise ValueError("Each sample must appear once in the sample information table.")
    missing = set(samples).difference(out.index)
    if missing:
        raise ValueError("Sample information is missing for: " + ", ".join(sorted(missing)[:8]))
    return out.loc[samples]


def pca_coordinates(matrix, *, top_n=2000):
    """Return sample PC1/PC2 coordinates and explained-variance fractions."""
    values = np.log2(_matrix(matrix)+1)
    if values.shape[1] < 3:
        raise ValueError("The PCA overview needs at least three sample columns. Use the normalized-count plot for two samples.")
    variance = values.var(axis=1, ddof=0)
    variable = variance[variance > 1e-12].nlargest(int(top_n)).index
    if len(variable) < 2:
        raise ValueError("PCA needs at least two genes whose expression differs across samples.")
    x = values.loc[variable].to_numpy().T
    x -= x.mean(axis=0)
    u, singular, _ = np.linalg.svd(x, full_matrices=False)
    denominator = np.square(singular).sum()
    if denominator <= 0:
        raise ValueError("All samples have identical expression, so PCA cannot separate them.")
    explained = np.square(singular[:2])/denominator
    coordinates = pd.DataFrame(u[:,:2]*singular[:2], index=values.columns, columns=pd.Index(["PC1","PC2"]))
    coordinates.index.name = "sample_id"
    return coordinates, explained


def pca_plot(matrix, *, metadata=None, color_by=None, top_n=2000, colors=None, labels=True, coordinates=None):
    coordinates, explained = pca_coordinates(matrix, top_n=top_n) if coordinates is None else coordinates
    meta = _metadata(metadata, coordinates.index.tolist())
    if color_by is not None and color_by not in meta:
        raise ValueError(f"Sample information has no '{color_by}' column. Choose another grouping column.")
    groups = meta[color_by].fillna("Not specified").astype(str) if color_by else pd.Series("All samples",index=coordinates.index)
    palette, fig = colors or {}, go.Figure()
    for group in groups.unique():
        part = coordinates.loc[groups.eq(group)]
        fig.add_trace(go.Scatter(x=part.PC1,y=part.PC2,mode="markers+text" if labels else "markers",text=part.index.tolist() if labels else None,textposition="top center",name=str(group),customdata=np.array(part.index.tolist(),dtype=object).reshape(-1,1),marker={"size":12,**({"color":palette[group]} if group in palette else {})},hovertemplate="%{customdata[0]}<br>PC1: %{x:.2f}<br>PC2: %{y:.2f}<extra>%{fullData.name}</extra>"))
    return style_figure(fig,title="Do samples show similar overall expression?",x_label=f"PC1 ({explained[0]:.1%} of variation)",y_label=f"PC2 ({explained[1]:.1%} of variation)")


def correlation_heatmap(matrix, *, colorscale="RdBu"):
    values = np.log2(_matrix(matrix)+1)
    if values.shape[1] < 2:
        raise ValueError("Sample correlation needs at least two sample columns.")
    if values.shape[0] < 2 or values.std(axis=0).le(1e-12).any():
        raise ValueError("Correlation is undefined for a sample whose values are identical across every gene.")
    corr = values.corr(method="pearson")
    fig = go.Figure(go.Heatmap(z=corr.to_numpy(),x=corr.columns.tolist(),y=corr.index.tolist(),zmin=-1,zmax=1,colorscale=colorscale,colorbar={"title":"Pearson r"},hovertemplate="%{x} / %{y}<br>Correlation: %{z:.3f}<extra></extra>"))
    return style_figure(fig,title="How closely do sample profiles agree?",x_label="Sample",y_label="Sample")


def _selected_genes(matrix, genes):
    values = _matrix(matrix)
    genes = list(dict.fromkeys(map(str,genes)))
    if not genes:
        raise ValueError("Choose at least one gene to plot.")
    missing = set(genes).difference(values.index)
    if missing:
        raise ValueError("These gene IDs are absent from the sample values: " + ", ".join(sorted(missing)[:8]))
    return values.loc[genes]


def gene_expression(matrix, genes, *, gene_labels=None, metadata=None, group_by=None, log_transform=False, colors=None):
    """Individual sample values; aggregate means are never converted into replicates."""
    values = _selected_genes(matrix,genes)
    if log_transform:
        values = np.log2(values+1)
    meta = _metadata(metadata,values.columns.tolist())
    if group_by is not None and group_by not in meta:
        raise ValueError(f"Sample information has no '{group_by}' column.")
    fig = go.Figure()
    for gene,name in zip(values.index,_gene_labels(values.index,gene_labels)):
        custom = [[sample,str(meta.loc[sample,group_by]) if group_by else ""] for sample in values.columns]
        fig.add_trace(go.Scatter(x=values.columns.tolist(),y=values.loc[gene].to_numpy(),mode="markers",name=name,marker={"size":10,**({"color": colors[gene]} if colors and gene in colors else {})},customdata=custom,hovertemplate="%{customdata[0]}<br>Value: %{y:.3f}<br>%{customdata[1]}<extra>%{fullData.name}</extra>"))
    return style_figure(fig,title="Expression of selected genes",x_label="Sample",y_label="log2(normalized count + 1)" if log_transform else "Normalized count")


def trajectories(matrix, genes, metadata, *, time_column, group_column=None, gene_labels=None, time_order=None, log_transform=False, colors=None):
    """Group/time means plus individual sample dots; time labels are categorical."""
    values = _selected_genes(matrix,genes)
    meta = _metadata(metadata,values.columns.tolist())
    needed = [time_column]+([group_column] if group_column else [])
    missing = set(needed).difference(meta.columns)
    if missing:
        raise ValueError("Sample information needs these columns for trajectories: " + ", ".join(sorted(missing)))
    if meta[needed].isna().any().any():
        raise ValueError("Every sample needs a time and group label before drawing trajectories.")
    times = meta[time_column].astype(str)
    order = list(map(str,time_order)) if time_order is not None else list(dict.fromkeys(times))
    if set(times).difference(order):
        raise ValueError("The chosen time order must include every time label in the sample table.")
    groups = meta[group_column].astype(str) if group_column else pd.Series("All samples",index=meta.index)
    if log_transform:
        values = np.log2(values+1)
    fig, i = go.Figure(), 0
    palette = ["#247BA0","#B84C38","#397B57","#8A5AA8","#BC8A26","#317F83","#9A5269"]
    for gene,label in zip(values.index,_gene_labels(values.index,gene_labels)):
        for group in groups.unique():
            samples = meta.index[groups.eq(group)]
            table = pd.DataFrame({"time":times.loc[samples],"value":values.loc[gene,samples]})
            means = table.groupby("time",sort=False).value.mean().reindex(order).dropna()
            name = f"{label} / {group}" if group_column else label
            color = (colors or {}).get(name, (colors or {}).get(gene, palette[i%len(palette)]))
            fig.add_trace(go.Scatter(x=means.index.tolist(),y=means.to_numpy(),mode="lines+markers",name=name,legendgroup=name,line={"color":color},hovertemplate="Time: %{x}<br>Group mean: %{y:.3f}<extra>%{fullData.name}</extra>"))
            fig.add_trace(go.Scatter(x=table.time.tolist(),y=table.value.tolist(),mode="markers",name=name+" samples",legendgroup=name,showlegend=False,marker={"color":color,"opacity":.45,"size":7},customdata=table.index.to_numpy().reshape(-1,1),hovertemplate="%{customdata[0]}<br>Time: %{x}<br>Sample value: %{y:.3f}<extra>%{fullData.name}</extra>"))
            i += 1
    fig.update_xaxes(type="category",categoryorder="array",categoryarray=order)
    return style_figure(fig,title="Expression over time",x_label=f"{time_column} (categorical order)",y_label="log2(normalized count + 1)" if log_transform else "Normalized count")


def normalized_scatter(matrix, x_samples, y_samples, *, gene_labels=None, color="#247BA0"):
    """Mean normalized expression across selected samples, without DE testing."""
    values = _matrix(matrix)
    x_samples,y_samples = list(x_samples),list(y_samples)
    if not x_samples or not y_samples:
        raise ValueError("Choose at least one sample for each side of the comparison.")
    missing = (set(x_samples)|set(y_samples)).difference(values.columns)
    if missing:
        raise ValueError("These samples are absent from the table: " + ", ".join(sorted(missing)[:8]))
    x,y = np.log2(values[x_samples].mean(axis=1)+1),np.log2(values[y_samples].mean(axis=1)+1)
    fig = go.Figure(go.Scatter(x=x,y=y,mode="markers",marker={"color":color,"size":5,"opacity":.5},customdata=np.array(_gene_labels(values.index,gene_labels),dtype=object).reshape(-1,1),hovertemplate="%{customdata[0]}<br>X: %{x:.3f}<br>Y: %{y:.3f}<extra></extra>"))
    upper = max(float(x.max()),float(y.max()))
    fig.add_shape(type="line",x0=0,y0=0,x1=upper,y1=upper,line={"color":"#7C858B","dash":"dot"})
    return style_figure(fig,title="Compare normalized expression",x_label="X samples: log2(mean normalized count + 1)",y_label="Y samples: log2(mean normalized count + 1)")
