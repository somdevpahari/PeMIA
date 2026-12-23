#!/usr/bin/env python3
"""Verify archived source identities, parse every historical command and exercise an actual peptide backbone."""
from pathlib import Path
from collections import Counter
import argparse,csv,hashlib,json,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('version',choices=['1.1.0','1.3.3','1.4.0'])
v=p.parse_args().version
package=(ROOT if v=='1.4.0' else ROOT/'production'/v)/'src'/'a1_analysis'
h=hashlib.sha256()
for item in sorted(package.rglob('*.py')):
    h.update(item.relative_to(package).as_posix().encode())
    h.update(item.read_bytes())
data=json.loads((ROOT/'docs/production.json').read_text())
subset={k:m for k,m in data.items() if m['version']==v}
expected = {'1.4.0':(0,0), '1.3.3':(14,861), '1.1.0':(1,70)}
with (ROOT/'docs/systems.csv').open() as f:
    records=list(csv.DictReader(f))
if len(records)!=15 or {r['system'] for r in records}!=set(data):
    raise SystemExit('Missing or duplicate systems')
selected=[r for r in records if r['version']==v]
if ((len(subset),sum(int(r['windows']) for r in selected)) != expected[v]
    or set(subset)!={r['system'] for r in selected}
    or any(r['package_sha256']!=h.hexdigest() for r in selected)
    or any(m['package']!=h.hexdigest() for m in subset.values())
    or h.hexdigest()!=json.loads((ROOT/'validation/source_ids.json').read_text())[v]):
    raise SystemExit('Unexpected release assignment or modified source tree')
sys.path.insert(0,str(package.parent))
from a1_analysis import __version__
from a1_analysis.cli import build_parser
from a1_analysis.geometry import dihedral
from a1_analysis.registry import resolve_analyses
if __version__!=v:
    raise SystemExit('Imported a different package')
cli=build_parser()
for name,row in subset.items():
    cli.parse_args(row['argv'])
    if list(resolve_analyses('everything'))!=row['analyses']:
        raise SystemExit(f'Analysis mismatch in {name}')
pdb=(ROOT/'examples/backbone_example.pdb').read_text().splitlines()
coords=np.array([[float(l[j:j+8]) for j in [30,38,46]] for l in pdb if l.startswith('ATOM')])
if coords.shape!=(27,3):
    raise SystemExit('Missing backbone atoms')
# Independent consecutive plane normals and atan2 in the directed bond frame.
for i in range(1,8):
    for start in [3*i-1,3*i]:
        pts=coords[start:start+4]
        a,b,c=np.diff(pts,axis=0)
        u,w=np.cross(a,b),np.cross(b,c)
        angle=np.degrees(np.arctan2(np.dot(np.cross(u,w),b/np.linalg.norm(b)),np.dot(u,w)))
        np.testing.assert_allclose(dihedral(*pts),angle,atol=1e-8)
print('PASS',v,h.hexdigest(),len(subset),'command lines, 14 signed dihedrals')
