"""Read the supplied Microsynth delivery without changing the source files.

The delivery's three library columns per cultivation/time are technical
replicates. Their shared biological and cultivation IDs are explicit here.
"""
from __future__ import annotations
import hashlib
import os
from pathlib import Path
import re
from typing import Iterable

import pandas as pd

from .data import ValidationError, load_counts

_DESIGNS = {
    'treatment': 'Bioinfo_Exp_design_Treatment.tsv',
    'time': 'Bioinfo_Exp_design_Time.tsv',
    'group': 'Bioinfo_Exp_design_Treatment_Time.tsv',
}
_RAW_RELATIVE = Path('Bioinfo_Processed_star_run1') / 'Processed_star_run1' / '2_RNAmapped' / 'DiffGene_Analysis' / '4598490_Spadiut_all_samples.tsv'


def _local_path(path: str | Path) -> Path:
    # Path.resolve() expands mapped drives to UNC paths. The real delivery
    # reaches Windows MAX_PATH, so use the native extended path form for I/O.
    value = Path(path).absolute()
    text = str(value)
    if os.name == 'nt' and not text.startswith('\\\\?\\'):
        if text.startswith('\\\\'):
            return Path('\\\\?\\UNC\\' + text[2:])
        return Path('\\\\?\\' + text)
    return value


def _source(path: Path) -> dict[str, str]:
    return {'name': path.name, 'sha256': hashlib.sha256(path.read_bytes()).hexdigest()}


def _design(path: Path) -> pd.Series:
    if not path.is_file():
        raise ValidationError(f'The provider folder is missing {path.name}. Choose the Microsynth Files folder containing all three design TSVs.')
    try:
        frame = pd.read_csv(path, sep='\t', header=None, dtype=str, keep_default_na=False)
    except (pd.errors.ParserError, UnicodeDecodeError) as exc:
        raise ValidationError(f'Could not read {path.name}. Expected two tab-separated columns: sample ID and group, with no header.') from exc
    if frame.shape[1] != 2 or frame.empty:
        raise ValidationError(f'{path.name} must contain two columns: sample ID and group, with no header.')
    frame = frame.apply(lambda column: column.str.strip())
    if frame.eq('').any().any() or frame.iloc[:, 0].duplicated().any():
        raise ValidationError(f'{path.name} has blank entries or duplicate sample IDs. Each library must have exactly one group.')
    return pd.Series(frame.iloc[:, 1].to_numpy(), index=frame.iloc[:, 0].to_numpy())


def _matching_key(sample: str) -> str:
    return re.sub(r'[-_.]', '_', str(sample))


def load_provider_metadata(provider_path: str | Path, sample_ids: Iterable[str] | None = None) -> pd.DataFrame:
    """Return known technical-library metadata, optionally matching uploaded IDs.

    Hyphen/underscore/dot changes are matched only against this explicit sample
    sheet. Unknown samples are rejected rather than assigned by column position.
    """
    base = _local_path(provider_path)
    designs = {column: _design(base / filename) for column, filename in _DESIGNS.items()}
    sample_set = set(designs['group'].index)
    if any(set(series.index) != sample_set for series in designs.values()):
        raise ValidationError('The three provider design tables list different sample IDs. Restore a matching delivery or upload a corrected sample sheet.')
    metadata = pd.DataFrame(designs).reindex(designs['group'].index)
    metadata.index.name = 'sample_id'
    # Here R2 and R3 each identify one cultivation, as confirmed by the user.
    metadata['cultivation_id'] = [str(sample).split('-')[0] for sample in metadata.index]
    metadata['biological_sample_id'] = [str(sample).rsplit('-', 1)[0] for sample in metadata.index]
    metadata['technical_replicate_id'] = [str(sample).rsplit('-', 1)[-1] for sample in metadata.index]
    metadata['replicate_type'] = 'technical'
    if sample_ids is not None:
        requested = [str(sample) for sample in sample_ids]
        if len(requested) != len(set(requested)):
            raise ValidationError('Requested sample names contain duplicates. Each uploaded sample column must be unique.')
        lookup = {_matching_key(sample): sample for sample in metadata.index}
        if len(lookup) != len(metadata):
            raise ValidationError('The provider sample IDs become ambiguous after punctuation is standardized. Supply an explicit sample sheet.')
        missing = [sample for sample in requested if _matching_key(sample) not in lookup]
        if missing:
            raise ValidationError('Provider metadata is unavailable for: ' + ', '.join(missing[:8]) + '. Upload a sample sheet for these libraries.')
        metadata = metadata.loc[[lookup[_matching_key(sample)] for sample in requested]].copy()
        metadata.index = pd.Index(requested, name='sample_id')
    metadata.attrs['sources'] = [_source(base / filename) for filename in _DESIGNS.values()]
    metadata.attrs['biological_replication'] = 'One cultivation per treatment; library replicates are technical.'
    return metadata


def load_provider_counts(provider_path: str | Path) -> tuple[pd.DataFrame, pd.DataFrame, list[dict[str, str]]]:
    """Return untouched integer counts, aligned technical metadata, and hashes.

    HTSeq __summary rows remain here so technical-library collapsing preserves
    original totals. normalize_counts and run_differential exclude them.
    """
    base = _local_path(provider_path)
    raw_path = base / _RAW_RELATIVE
    if not raw_path.is_file():
        raise ValidationError('The raw-count table 4598490_Spadiut_all_samples.tsv is missing from the processed provider delivery. Choose the Microsynth Files folder or upload an integer count matrix.')
    counts = load_counts(raw_path)
    metadata = load_provider_metadata(base, counts.columns)
    sources = [_source(raw_path), *metadata.attrs['sources']]
    return counts, metadata, sources
