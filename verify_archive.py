"""Verify all packaged files against SHA-256; no third-party libraries needed."""
from pathlib import Path
import json,hashlib
root=Path(__file__).resolve().parent
manifest=json.loads((root/'package_manifest.json').read_text())
errors=[]
for rel,digest in manifest.items():
    p=root/rel
    if not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest()!=digest:errors.append(rel)
if errors:raise SystemExit('MISSING OR MODIFIED: '+', '.join(errors))
print(f'PASS: {len(manifest)} packaged files verified')
