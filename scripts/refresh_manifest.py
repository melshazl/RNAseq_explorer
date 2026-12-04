"""Refresh release checksums after intentional edits; never scan uploaded data."""
import json
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from rnaseq.release_integrity import CHECKSUM_FORMAT,release_digest
from rnaseq.version import VERSION


def refresh(root):
    root=Path(root).resolve()
    target=root/'RELEASE_MANIFEST.json'
    manifest=json.loads(target.read_text(encoding='utf-8'))
    hashes={}
    for name in manifest['files']:
        path=(root/name).resolve()
        if not path.is_relative_to(root) or not path.is_file():
            raise ValueError('Missing or unsafe manifest file: '+name)
        hashes[name]=release_digest(path.read_bytes(),name)
    manifest['release']=VERSION
    manifest['checksum_format']=CHECKSUM_FORMAT
    manifest['files']=hashes
    target.write_text(json.dumps(manifest,indent=2)+'\n',encoding='utf-8')
    print('Updated checksums for',len(hashes),'release files.')


if __name__=='__main__':
    refresh(Path(__file__).resolve().parents[1])
