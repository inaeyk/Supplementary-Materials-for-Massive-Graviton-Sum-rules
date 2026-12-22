"""Check a downloaded distribution against its file list. No external dependencies."""
from pathlib import Path
from hashlib import sha256

root=Path(__file__).resolve().parent
if __name__=='__main__':
    errors=[]
    rows=(root/'SHA256SUMS').read_text('utf8').splitlines()
    for line in rows:
        digest,rel=line.split('  ',1)
        p=(root/rel).resolve()
        if root not in p.parents or not p.is_file() or sha256(p.read_bytes()).hexdigest()!=digest:
            errors.append(rel)
    if errors:raise SystemExit('Missing or changed files: '+', '.join(errors))
    print('PASS',len(rows),'file checksums')

