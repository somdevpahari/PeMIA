#!/usr/bin/env python3
"""Check source identity, the bundled wheel, example arguments and signed backbone angles."""
import argparse
import hashlib
import json
import sys
import zipfile
from email.parser import BytesParser
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
p = argparse.ArgumentParser(description=__doc__)
p.add_argument('version', nargs='?', default='1.4.0', choices=['1.4.0'])
v = p.parse_args().version
package = ROOT / 'src' / 'pemia'
sys.path.insert(0, str(package.parent))
from pemia import __version__
from pemia.cli import build_parser
from pemia.geometry import dihedral

if __version__ != v:
    raise SystemExit('Unexpected release version')
h = hashlib.sha256()
wheel = ROOT / 'dist' / f'pemia-{v}-py3-none-any.whl'
record = json.loads((ROOT / 'validation/cpu-results.json').read_text())['wheel']
if (record['path'] != wheel.relative_to(ROOT).as_posix()
        or record['sha256'] != hashlib.sha256(wheel.read_bytes()).hexdigest()):
    raise SystemExit('Wheel path or SHA-256 differs from the validation record')
with zipfile.ZipFile(wheel) as archive:
    info = f'pemia-{v}.dist-info'
    meta = BytesParser().parsebytes(archive.read(f'{info}/METADATA'))
    if meta['Name'] != 'pemia' or meta['Version'] != v or meta['License-Expression'] != 'MIT':
        raise SystemExit('Unexpected wheel name, version or license')
    if meta.get_payload(decode=True) != (ROOT / 'README.md').read_bytes():
        raise SystemExit('Wheel description differs from README.md')
    if archive.read(f'{info}/licenses/LICENSE') != (ROOT / 'LICENSE').read_bytes():
        raise SystemExit('Wheel license differs from LICENSE')
    src = sorted(package.rglob('*.py'))
    if {n for n in archive.namelist() if n.endswith('.py')} != {
            f.relative_to(package.parent).as_posix() for f in src}:
        raise SystemExit('Wheel module inventory differs from src/pemia')
    for item in src:
        h.update(item.relative_to(package).as_posix().encode())
        h.update(item.read_bytes())
        if item.read_bytes() != archive.read(item.relative_to(package.parent).as_posix()):
            raise SystemExit(f'Wheel source mismatch in {item.name}')
    entry = archive.read(f'{info}/entry_points.txt').decode()
    if 'pemia = pemia.cli:main' not in entry.splitlines():
        raise SystemExit('Unexpected wheel entry point')
if json.loads((ROOT / 'validation/source_ids.json').read_text()) != {v: h.hexdigest()}:
    raise SystemExit('Unexpected release identity or modified source tree')
cli = build_parser()
examples = sorted((ROOT / 'examples').glob('*.args'))
expected = {'run_all', 'run_selected', 'run_diffusion', 'acf_diagnostics',
            'permeability', 'permeability_support_clamp'}
if {p.stem for p in examples} != expected:
    raise SystemExit('Unexpected argument template inventory')
for example in examples:
    cli.parse_args(['@' + str(example)])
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
print('PASS',v,h.hexdigest(),len(examples),'command lines, 14 signed dihedrals')
