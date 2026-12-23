#!/usr/bin/env python3
"""Optional small real-input fixtures for the PeMIA repository. Run on the cluster."""
import argparse,json,shutil,tempfile
from pathlib import Path
import numpy as np
import cluster as c

def xvg_excerpt(source,destination):
    n=0
    with source.open() as inp,destination.open('x') as out:
        out.write('# PeMIA excerpt: time (ps), native pull coordinate (nm)\n')
        for line in inp:
            if not line.strip() or line.lstrip().startswith(('#','@','&')):
                continue
            t,x=map(float,line.split()[:2])
            c.check(abs(t-0.002*n)<0.0002 and np.isfinite(x),f'Invalid pullx sample {n}')
            out.write(f'{t:.6f} {x:.12g}\n')
            n+=1
            if n==35001:
                break
    c.check(n==35001,'Incomplete XVG. Expected 0 to 70 ps at 2 fs.')

def create(r,a,reader):
    top,xtc=c.inputs(r,a)
    xvg=getattr(a,r['pull_mount'])/r['pullx']
    target=a.out/r['system']
    c.check(not target.exists(),f'{target} already exists. Choose a new --out.')
    c.preflight(r,top,xtc)
    c.check(xvg.is_file(),f'Missing {xvg}')
    with tempfile.TemporaryDirectory(dir=a.out) as d:
        d=Path(d)
        with reader(str(xtc)) as t:
            c.check(len(t)==c.N,'Expected the 40 ns input')
            idx=np.asarray(t.offsets,dtype=np.int64).copy()
            c.check(len(idx)==c.N,'Expected the 40 ns input')
        c.copy_records(xtc,np.append(idx,xtc.stat().st_size),range(8),d/'sample.xtc',reader)
        shutil.copyfile(top,d/'sample.tpr')
        xvg_excerpt(xvg,d/'pullx.xvg')
        (d/'trajectory.txt').write_text('sample.tpr sample.xtc w001\n')
        (d/'pullx.txt').write_text('pullx.xvg w001\n')
        meta=dict(system=r['system'],window='w001',role='I/O and smoke tests only',study_tag='study-reproducibility-v1',
                  n_atoms=int(r['natoms']),frames=8,nsamples=35001,
                  files={p.name:c.digest(p) for p in d.iterdir()})
        (d/'fixture.json').write_text(json.dumps(meta,indent=2)+'\n')
        d.rename(target)
    print('Created',target)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    c.add_roots(p)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--system',choices=['ltx315_pope_popg','bip8_popc_chol'])
    a=p.parse_args()
    for root in (a.home_1,a.home_2):
        c.check(not a.out.resolve().is_relative_to(root.resolve()),'Choose a separate fixture directory')
    _,reader=c.mda_import()
    a.out.mkdir(parents=True,exist_ok=True)
    for r in c.manifest():
        if r['window']=='w001' and r['system'] in ('ltx315_pope_popg','bip8_popc_chol') and (not a.system or a.system==r['system']):
            create(r,a,reader)
