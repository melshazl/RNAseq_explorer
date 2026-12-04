"""Client-side inspection of the exact genes behind each radial fraction."""
from functools import lru_cache
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from plotly.offline import get_plotlyjs


def inspection_key(time, parent, child):
    return hashlib.sha256(json.dumps([str(time), str(parent), str(child)]).encode()).hexdigest()[:20]


def inspection_data(summary, details, alpha, lfc, metric, names, colors):
    """Use exactly the measured denominator and cutoffs from summarize.

    Keep only the values needed for a compact gene list and its CSV export.
    Count selection still uses the same denominator and cutoffs as summarize.
    """
    groups = {}
    for (time, parent, child), frame in details.groupby(['time', 'class', 'subclass'], sort=False):
        frame = frame.drop_duplicates('catalogue_gene_id').copy()
        measured = np.isfinite(frame.log2FoldChange)
        evidence = pd.to_numeric(frame[metric], errors='coerce')
        frame['measured'] = measured
        frame['higher_selected'] = measured & evidence.lt(alpha) & frame.log2FoldChange.gt(lfc)
        frame['lower_selected'] = measured & evidence.lt(alpha) & frame.log2FoldChange.lt(-lfc)
        label = frame.gene.fillna('').astype(str).str.strip() if 'gene' in frame else pd.Series('', index=frame.index)
        for column in ['catalogue_gene', 'source_gene_id', 'catalogue_gene_id']:
            if column in frame:
                label = label.mask(label.eq(''), frame[column].fillna('').astype(str))
        frame['display_gene'] = label
        row = summary[summary.time.eq(time) & summary['class'].eq(parent) & summary.subclass.eq(child)].iloc[0]
        n = int(measured.sum())
        if (n, int(frame.higher_selected.sum()), int(frame.lower_selected.sum())) != (int(row.measured_loci), int(row.higher_loci), int(row.lower_loci)):
            raise ValueError('Radial gene details do not agree with the displayed bar counts.')
        groups[inspection_key(time, parent, child)] = {
            'time': str(time), 'ring': str(row.get('ring_label', time)),
            'description': str(row.get('ring_description', '')),
            'parent': str(parent), 'child': str(child), 'measured': n,
            'higher': int(row.higher_loci), 'lower': int(row.lower_loci),
            'rows': json.loads(frame[[c for c in ['gene_id', 'source_gene_id', 'catalogue_gene_id', 'gene', 'catalogue_gene', 'display_gene', 'log2FoldChange', 'padj', 'pvalue', 'measured', 'higher_selected', 'lower_selected'] if c in frame]].to_json(orient='records', double_precision=15)),
        }
    return {'groups': groups, 'alpha': float(alpha), 'lfc': float(lfc), 'metric': metric,
            'names': {'higher': names[0], 'lower': names[1]},
            'colors': {'higher': colors[0], 'lower': colors[1]}}


def _script_json(value):
    # Uploaded identifiers remain inert JSON, never executable HTML or JS.
    return json.dumps(value, ensure_ascii=True, separators=(',', ':'), allow_nan=False).replace('<', '\\u003c').replace('>', '\\u003e').replace('&', '\\u0026')


@lru_cache(maxsize=1)
def _template():
    return Path(__file__).with_name('radial_inspector.html').read_text(encoding='utf-8').replace('__PLOTLY_LIBRARY__', get_plotlyjs())


def inspection_html(figure, payload):
    return _template().replace('__RADIAL_FIGURE__', _script_json(json.loads(figure.to_json()))).replace('__RADIAL_GENES__', _script_json(payload))
