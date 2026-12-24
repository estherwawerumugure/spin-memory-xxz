"""Portable per-file integrity checks for the bundled results."""
from pathlib import Path
import hashlib
import sys
def index(folder):
    return ''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(folder).as_posix()}\n'
                   for p in sorted(folder.rglob('*')) if p.is_file() and p.name!='SHA256SUMS' and not p.name.startswith('.'))
if __name__=='__main__':
    folder=Path(sys.argv[1] if len(sys.argv)>1 else 'results')
    target=folder/'SHA256SUMS'
    if '--check' in sys.argv:
        if target.read_text()!=index(folder):
            raise SystemExit('One or more results have changed.')
        print('All archived results match the manifest.')
    else:
        target.write_text(index(folder))
