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
    from rnaseq.release_integrity import CHECKSUM_FORMAT,release_digest
    record=json.loads(manifest.read_text(encoding='utf-8'))
    from rnaseq.version import VERSION
    assert record['release']==VERSION
    assert record['checksum_format']==CHECKSUM_FORMAT
    for name,digest in record['files'].items():
        assert release_digest((ROOT/name).read_bytes(),name)==digest,name


@pytest.mark.parametrize('name',['.gitattributes','.gitignore','.python-version','app.py','start_app.bat','examples/table.tsv','README.md'])
def test_text_checksums_accept_git_line_endings_but_reject_content_edits(name):
    from rnaseq.release_integrity import release_digest
    lf=b'first line\nsecond line\n'
    crlf=lf.replace(b'\n',b'\r\n')
    assert release_digest(lf,name)==release_digest(crlf,name)
    assert release_digest(lf,name)!=release_digest(lf.replace(b'second',b'changed'),name)
    assert release_digest(lf,name)!=release_digest(lf+b' ',name)


@pytest.mark.parametrize('name',['example.zip','image.png'])
def test_binary_checksums_remain_byte_exact(name):
    from rnaseq.release_integrity import release_digest
    assert release_digest(b'a\r\nb',name)!=release_digest(b'a\nb',name)



def test_release_update_discards_old_views_but_keeps_uploaded_data():
    from rnaseq.version import VERSION,VIEW_CACHE_KEYS,prepare_view_state
    uploaded=object()
    state={'_app_release':'1.0.0','result':uploaded,'comparisons':[uploaded],'reference':'AM946981.2'}
    state.update({key:'old view' for key in VIEW_CACHE_KEYS})
    prepare_view_state(state)
    assert state['result'] is uploaded and state['comparisons']==[uploaded]
    assert state['reference']=='AM946981.2'
    assert state['_app_release']==VERSION
    assert not any(key in state for key in VIEW_CACHE_KEYS)


def test_same_release_keeps_its_computed_views():
    from rnaseq.version import VERSION,prepare_view_state
    view=object();state={'_app_release':VERSION,'computed_views':view}
    prepare_view_state(state)
    assert state['computed_views'] is view
