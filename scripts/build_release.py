"""Build a clean source release; never copy private inputs, environments or QA output."""
import argparse
import ast
import hashlib
import json
import re
from pathlib import Path
import shutil
import zipfile
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from rnaseq.release_integrity import CHECKSUM_FORMAT,release_digest
from rnaseq.version import VERSION

ROOT=Path(__file__).resolve().parents[1]
FILES=['app.py','README.md','TEST_REPORT.md','LITERATURE_REVIEW.md','LICENSING.md','RELEASE_NOTES.md',
       'requirements.txt','requirements-lock.txt','requirements-dev.txt','packages.txt',
       '.python-version','.gitignore','.gitattributes','start_app.bat']
DIRECTORIES=['app_pages','rnaseq','examples','tests','scripts','.streamlit','.github']
IGNORED={'__pycache__','.pytest_cache','.venv','qa','.git'}
UNUSED_EXAMPLES={'library_example.counts','Normalized_counts_example.tsv'}


def release_files():
    paths=[ROOT/name for name in FILES]
    for directory in DIRECTORIES:
        paths.extend(p for p in (ROOT/directory).rglob('*') if p.is_file()
                     and not any(part in IGNORED for part in p.relative_to(ROOT).parts)
                     and p.suffix not in {'.pyc','.log'} and p.name!='secrets.toml'
                     and not (directory=='examples' and p.name in UNUSED_EXAMPLES))
    return sorted(set(paths))


def validate(paths):
    for path in paths:
        if not path.is_file() or path.is_symlink():raise ValueError('Missing or linked release file: '+str(path))
        content=path.read_bytes()
        if not content:raise ValueError('Empty release file: '+str(path))
        if path.suffix=='.zip':
            with zipfile.ZipFile(path) as archive:
                if archive.testzip() is not None:raise ValueError('Corrupt example ZIP: '+str(path))
                if any(Path(n).is_absolute() or '..' in Path(n).parts for n in archive.namelist()):raise ValueError('Unsafe ZIP path')
        else:
            text=content.decode('utf-8-sig')
            if '\x00' in text or '\ufffd' in text:raise ValueError('Invalid text encoding: '+str(path))
            if path.suffix=='.py':ast.parse(text,filename=str(path))
            if path.suffix=='.json':json.loads(text)
            if re.search(r'(?i)\b[a-z]:[\\/]+users[\\/]+[a-z0-9._ -]+[\\/]',text):raise ValueError('Personal path in release: '+str(path))


def build(output):
    paths=release_files();validate(paths)
    output=output.resolve()
    if output.exists() and any(output.iterdir()):raise ValueError('Choose an empty output folder; existing contents are never removed.')
    output.mkdir(parents=True,exist_ok=True)
    hashes={}
    for path in paths:
        name=path.relative_to(ROOT).as_posix();target=output/name
        target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(path,target)
        hashes[name]=release_digest(target.read_bytes(),name)
    manifest={'checksum_format':CHECKSUM_FORMAT,'release':VERSION,'python':'3.12','files':hashes,'licensing':'Pending institutional review'}
    (output/'RELEASE_MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n',encoding='utf-8')
    archive_path=output.with_suffix('.zip')
    with zipfile.ZipFile(archive_path,'w',zipfile.ZIP_DEFLATED) as archive:
        for path in sorted(output.rglob('*')):
            if path.is_file():archive.write(path,'rnaseq-explorer/'+path.relative_to(output).as_posix())
    with zipfile.ZipFile(archive_path) as archive:
        if archive.testzip() is not None:raise ValueError('Release archive integrity check failed')
        for name in hashes:
            if archive.read('rnaseq-explorer/'+name)!=(output/name).read_bytes():raise ValueError('Archive differs: '+name)
    print(json.dumps({'folder':str(output),'zip':str(archive_path),'files':len(hashes)+1,'sha256':hashlib.sha256(archive_path.read_bytes()).hexdigest()},indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True,help='New or empty destination directory')
    build(parser.parse_args().output)
