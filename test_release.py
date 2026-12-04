"""Public release assets must be readable, complete and free of private paths."""
import ast,csv,io,json,zipfile
from pathlib import Path
import pytest
ROOT=Path(__file__).resolve().parents[1]


def test_runtime_source_and_text_assets_are_readable():
    for folder in ['rnaseq','app_pages','examples']:
        for path in (ROOT/folder).rglob('*'):
            if not path.is_file() or '__pycache__' in path.parts:continue
            if path.suffix=='.zip':
                with zipfile.ZipFile(path) as archive:assert archive.testzip() is None
                continue
            text=path.read_text(encoding='utf-8-sig')
            assert '\x00' not in text and '\ufffd' not in text,path
            if path.suffix=='.py':ast.parse(text,filename=str(path))
            if path.suffix=='.json':json.loads(text)
            if path.suffix in {'.csv','.tsv'}:
                rows=list(csv.reader(io.StringIO(text),delimiter='\t' if path.suffix=='.tsv' else ','))
                assert rows and all(len(row)==len(rows[0]) for row in rows),path


def test_public_runtime_has_no_personal_paths_or_corrupted_method_symbols():
    for p in [ROOT/'app.py',*list((ROOT/'rnaseq').glob('*.py'))]:
        text=p.read_text(encoding='utf-8')
        assert 'C:/Users/' not in text and 'X:\\' not in text,p
    methods=(ROOT/'rnaseq/methods.py').read_text(encoding='utf-8')
    assert 'Step A ?' not in methods and 'm ? p(i)' not in methods


def test_example_downloads_and_hosting_dependencies_exist():
    for name in ['DiffGene_results_example.tsv','counts.csv','metadata.csv','raw_libraries_example.zip',
                 'annotation_example.tsv','bl21_literature_classes.csv','bl21_curated_classes.csv',
                 'radial_literature_sources.csv','radial_catalogue_audit.csv','radial_catalogue_metadata.json']:
        assert (ROOT/'examples'/name).is_file(),name
    assert 'chromium' in (ROOT/'packages.txt').read_text()
    assert (ROOT/'.python-version').read_text().strip()=='3.12'
    assert '/qa/' in (ROOT/'.gitignore').read_text()
    assert 'Pending' in (ROOT/'LICENSING.md').read_text() or 'pending' in (ROOT/'LICENSING.md').read_text()


def test_release_manifest_matches_all_packaged_files_when_present():
    manifest=ROOT/'RELEASE_MANIFEST.json'
    if not manifest.exists():pytest.skip('Manifest is generated when the source release is built')
    import hashlib
    for name,digest in json.loads(manifest.read_text())['files'].items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
