"""Portable release checksums: text uses LF; binary files retain exact bytes."""
import hashlib
from pathlib import Path

CHECKSUM_FORMAT='sha256-text-lf-v1'
TEXT_SUFFIXES={'.py','.md','.json','.toml','.txt','.csv','.tsv','.yml','.yaml',
               '.bat','.html','.js','.css','.counts'}
TEXT_NAMES={'.gitattributes','.gitignore','.python-version'}


def release_digest(content, name):
    """Ignore only CRLF/LF differences in known text files, not other edits."""
    path=Path(name)
    if path.suffix.lower() in TEXT_SUFFIXES or path.name in TEXT_NAMES:
        content.decode('utf-8-sig')  # Reject corrupt text rather than hiding it.
        content=content.replace(b'\r\n',b'\n')
    return hashlib.sha256(content).hexdigest()
