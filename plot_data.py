"""Self-contained CSVs: readable plotted values, source rows and exact figure settings."""
import base64
import json
import numpy as np
import pandas as pd
import plotly
import plotly.graph_objects as go

ARRAY_FIELDS = ('x', 'y', 'z', 'theta', 'r', 'base', 'text', 'ids', 'customdata', 'hovertext')


def _plain(value):
    if isinstance(value, dict):
        if 'bdata' in value and 'dtype' in value:
            a = np.frombuffer(base64.b64decode(value['bdata']), dtype=np.dtype(value['dtype']))
            if value.get('shape'):
                a = a.reshape(tuple(int(v) for v in value['shape'].split(',')))
            return a.tolist()
        return {k: _plain(v) for k, v in value.items()}
    if isinstance(value, (tuple, list)):
        return [_plain(v) for v in value]
    return value


def _json(value):
    return json.dumps(value, ensure_ascii=False, separators=(',', ':'), default=str)


def _box_summary(trace):
    """Plotly's linear quartiles use rank n*p - 0.5, with clipped endpoints.

    Source: plotly.js src/lib/stats.js (interp) and traces/box/calc.js.
    App distribution traces contain one vertical box per sample library.
    """
    values=np.asarray(trace.get('y', []), dtype=float)
    values=np.sort(values[np.isfinite(values)])
    if not len(values): return None
    n=len(values)
    q1,median,q3=np.interp(np.array([.25,.5,.75])*n-.5,np.arange(n),values)
    lower=min(q1,values[min(int(np.searchsorted(values,q1-1.5*(q3-q1),side='left')),n-1)])
    upper=max(q3,values[max(int(np.searchsorted(values,q3+1.5*(q3-q1),side='right'))-1,0)])
    return {'sample_count':n,'q1':float(q1),'median':float(median),'q3':float(q3),
            'lower_whisker':float(lower),'upper_whisker':float(upper),
            'quartile_method':'Plotly linear: rank=n*p-0.5'}


def figure_data(figure, source=None, *, title='', key='', kind='', settings=None, extra=None, trace_panels=None):
    """One CSV contains points/cells, source values and one settings row per figure.

    plot_value rows are directly usable as x/y/z data. Settings records retain
    axes, cutoffs/annotations, styles and category order without repeating a
    large JSON document on every row. JSON point values preserve exact types.
    """
    spec = _plain(json.loads(figure.to_json()))
    common = {'plot_title': title, 'source_key': key, 'plot_kind': kind}
    records = [{**common, 'record_type': 'figure_settings',
                'figure_settings_json': _json(spec.get('layout', {})),
                'analysis_settings_json': _json(settings or {}), 'plotly_version':plotly.__version__, 'export_schema_version': 1}]
    for index, trace in enumerate(spec.get('data', [])):
        arrays = {k: v for k, v in trace.items() if k in ARRAY_FIELDS and isinstance(v, list)}
        style = {k: v for k, v in trace.items() if k not in arrays}
        cell_grid = trace.get('type') in {'heatmap', 'contour'} and 'z' in arrays
        xref=trace.get('xaxis','x');yref=trace.get('yaxis','y')
        xaxis=spec.get('layout',{}).get('xaxis'+xref[1:],{})
        yaxis=spec.get('layout',{}).get('yaxis'+yref[1:],{})
        trace_info = {**common, 'trace_index': index, 'series': trace.get('name', ''),
                      'trace_type': trace.get('type', 'scatter'),'x_axis':xref,'y_axis':yref,
                      'x_axis_label':xaxis.get('title',{}).get('text',''),'y_axis_label':yaxis.get('title',{}).get('text',''),
                      'x_scale':xaxis.get('type','linear'),'y_scale':yaxis.get('type','linear')}
        if trace_panels and index < len(trace_panels):
            trace_info.update(trace_panels[index])
        shape = [len(arrays['z']), len(arrays['z'][0]) if arrays['z'] else 0] if cell_grid else None
        records.append({**trace_info, 'record_type': 'series_settings', 'series_settings_json': _json(style),
                        'array_fields_json': _json(list(arrays)), 'cell_shape_json': _json(shape)})
        if trace.get('type')=='box' and 'y' in arrays and 'x' not in arrays:
            box=_box_summary(trace)
            if box is not None:records.append({**trace_info,'record_type':'box_summary',**box})
        if cell_grid:
            for row, values in enumerate(arrays['z']):
                for col, value in enumerate(values):
                    point = {'x': arrays.get('x', list(range(len(values))))[col],
                             'y': arrays.get('y', list(range(len(arrays['z']))))[row], 'z': value}
                    records.append({**trace_info, 'record_type': 'plot_value', 'point_index': row * len(values) + col,
                                    'row_index': row, 'column_index': col, 'point_label':str(point['y'])+' / '+str(point['x']), **point, 'point_values_json': _json(point)})
        else:
            for i in range(max((len(v) for v in arrays.values()), default=0)):
                point = {k: v[i] if i < len(v) else None for k, v in arrays.items()}
                readable = {k: _json(v) if isinstance(v, (list, dict)) else v for k, v in point.items()}
                if trace.get('type') == 'box' and 'x' not in readable:
                    readable['x'] = trace.get('name', '')
                label=point.get('text')
                custom=point.get('customdata')
                if label is None and isinstance(custom,list) and custom and isinstance(custom[0],str):label=custom[0]
                records.append({**trace_info, 'record_type': 'plot_value', 'point_index': i,'point_label':label,
                                **readable, 'point_values_json': _json(point)})
    for record_type, frame in [('source_value', source), *((extra or {}).items())]:
        if frame is None:
            continue
        for i, row in enumerate(frame.to_dict('records')):
            # Keep source columns distinct from the universal plotting columns.
            records.append({**common, 'record_type': record_type, 'source_row': i,
                            **{'source_' + str(k): v for k, v in row.items()}})
    return pd.DataFrame(records)


def selection_data(panels, figure):
    source = pd.concat([p.data.assign(plot_title=p.label, panel_key=p.key) for p in panels], ignore_index=True)
    trace_panels = [{'panel_title': p.label, 'panel_key': p.key} for p in panels for _ in p.figure.data]
    return figure_data(figure, source, title='Selected plots', key='selection', kind='Selection',
                       settings={'panels': [{'key': p.key, 'title': p.label, **p.settings} for p in panels]},
                       trace_panels=trace_panels)


def panel_data(panel):
    return figure_data(panel.figure, panel.data, title=panel.label, key=panel.key,
                       kind=panel.settings.get('kind', ''), settings=panel.settings)


def restore_spec(frame):
    """Recover the figure specification, without Plotly normalizing empty settings."""
    layout = json.loads(frame.loc[frame.record_type.eq('figure_settings'), 'figure_settings_json'].iloc[0])
    traces = []
    series=frame[frame.record_type.eq('series_settings')]
    if series.empty:return {'data':[],'layout':layout}
    for _, row in series.sort_values('trace_index').iterrows():
        trace = json.loads(row.series_settings_json)
        fields = json.loads(row.array_fields_json)
        shape = json.loads(row.cell_shape_json) if isinstance(row.cell_shape_json, str) else None
        points = frame[frame.record_type.eq('plot_value') & frame.trace_index.eq(row.trace_index)].sort_values('point_index')
        decoded = [json.loads(v) for v in points.point_values_json]
        if shape is not None:
            height, width = shape
            for field in fields:
                if field == 'z': trace[field] = [[decoded[r * width + c]['z'] for c in range(width)] for r in range(height)]
                elif field == 'x': trace[field] = [decoded[c]['x'] for c in range(width)] if height else []
                elif field == 'y': trace[field] = [decoded[r * width]['y'] for r in range(height)] if width else []
        else:
            for field in fields: trace[field] = [point[field] for point in decoded]
        traces.append(trace)
    return {"data":traces,"layout":layout}


def restore_figure(frame):
    """Reference reader for the self-contained CSV format."""
    return go.Figure(restore_spec(frame))


def csv_bytes(frame):
    # 17 significant digits retain round-trip float precision for external tools.
    return frame.to_csv(index=False, float_format='%.17g').encode('utf-8-sig')
