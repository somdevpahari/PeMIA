#!/usr/bin/env python3
"""Select real PeMIA umbrella frames from the archived 40 ns tails. Python 3.10+."""
from __future__ import annotations
import argparse, csv, hashlib, json, os, shutil, struct, sys, tempfile, time
from collections import Counter
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp

for _threadvar in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[_threadvar]='1'
import numpy as np

HERE=Path(__file__).resolve().parent
TABLE=HERE/'windows.csv'
LOCAL=HERE/'local_roots.json'
ROOTS=json.loads(LOCAL.read_text()) if LOCAL.is_file() else {}
N=4001
DT=10.0
METRIC='27 backbone atoms, centered, optimal SO(2) around box z, equal weights, nm'
PEP='resname LYS ARG TRP DIPH BIF'
MEM='resname POPC POPE POPG PVCL2 PAICL2 CHL1'

def check(ok,msg):
    if not ok:
        raise ValueError(msg)

def digest(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for block in iter(lambda:f.read(1024**2),b''):
            h.update(block)
    return h.hexdigest()

def write_csv(path,rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def manifest():
    with TABLE.open(newline='') as f:
        rows=list(csv.DictReader(f))
    with (HERE/'systems.csv').open(newline='') as f:
        counts={r['system']:int(r['windows']) for r in csv.DictReader(f)}
    check(len(rows)==931 and len(counts)==15,'Wrong study size')
    check([(r['system'],r['window']) for r in rows]==[(s,f'w{i:03}') for s in sorted(counts) for i in range(counts[s])],'Window order or count error')
    check(len({(r['mount'],r['xtc']) for r in rows})==931,'Duplicate trajectory')
    for r in rows:
        for k in ['xtc','tpr','pullx']:
            check(not Path(r[k]).is_absolute() and '..' not in Path(r[k]).parts,'Bad relative path')
        check(Path(r['xtc']).parent==Path(r['tpr']).parent,'Mismatched pairing')
        check((r['window']=='w000')==(r['state']=='guard') and (r['window']=='w001')==(r['state']=='core'),'Guard/core mismatch')
    return rows

def add_roots(p):
    for j in (1,2):
        p.add_argument(f'--home{j}',dest=f'home_{j}',type=Path,
                       default=Path(os.environ.get(f'PEMIA_ROOT{j}',ROOTS.get(f'home_{j}',f'/home_{j}/PMF_DATA'))),
                       help=f'PMF_DATA directory on storage volume {j}')

def inputs(r,args):
    root=getattr(args,r['mount'])
    return root/r['tpr'],root/r['xtc']

def selection(a):
    rows=manifest()
    if a.system:
        rows=[r for r in rows if r['system']==a.system]
    if a.window:
        check(a.system,'Use --system with --window')
        rows=[r for r in rows if r['window']==a.window]
    if a.index is not None:
        check(not a.system and not a.window and 0<=a.index<len(rows),'Use --index 0..930 by itself')
        rows=[rows[a.index]]
    check(rows,'Unknown system or window. See systems.csv and windows.csv.')
    return rows

def validate_time(frame,time_ps):
    check(0<=frame<N and np.isfinite(time_ps) and abs(time_ps-frame*DT)<=0.02,
          f'Expected frame {frame} at {frame*DT:g} ps, got {time_ps} ps. Check for a missing, repeated or untrimmed frame.')

def preflight(r,top,xtc):
    for p in (top,xtc):
        check(p.is_file() and p.stat().st_size>0 and os.access(p,os.R_OK),f'Missing, empty or unreadable: {p}')
    with xtc.open('rb') as f:
        magic,n,_,t=struct.unpack('>iiif',f.read(16))
    check(magic==1995 and n==int(r['natoms']),f'Unexpected XTC header or atom count ({n}) in {xtc}')
    validate_time(0,t)
    return (xtc.stat().st_dev,xtc.stat().st_ino)

def sequence(s):
    mid=['LYS','LYS'] if s.startswith('ltx315_') else ['LYS','ARG']
    return mid+['TRP','TRP']+mid+['TRP','BIF' if s.startswith('bip8_') else 'DIPH','LYS']

def atom_order(pep,s):
    """Indices into the unwrapped peptide, never a protein-only selection."""
    seen=[str(r.resname) for r in pep.residues]
    check(seen==sequence(s),f'Peptide sequence mismatch: {seen}, expected {sequence(s)}')
    pos={int(at):i for i,at in enumerate(pep.indices)}
    order=[]
    for residue in pep.residues:
        for name in ('N','CA','C'):
            hits=[pos[int(a.index)] for a in residue.atoms if a.name==name]
            check(len(hits)==1,f'Expected one {name} in {residue}')
            order.extend(hits)
    return np.asarray(order,dtype=int)

def geometry(bb):
    check(np.isfinite(bb).all(),'Nonfinite backbone')
    bonds=np.linalg.norm(np.diff(bb,axis=0),axis=1)
    check(bonds.min()>0.075 and bonds.max()<0.22,
          f'Implausible covalent backbone distance ({bonds.min():.4f} to {bonds.max():.4f} nm). Check PBC or topology.')

def mda_import():
    try:
        import MDAnalysis as mda
        from MDAnalysis.lib.formats.libmdaxdr import XTCFile
    except ImportError as exc:
        raise RuntimeError('Activate the original mda Python environment (MDAnalysis 2.9.0).') from exc
    return mda,XTCFile

def read_features(r,top,xtc):
    """One sequential decode. Use the low-level reader to avoid source-side offset caches."""
    mda,reader=mda_import()
    n=int(r['natoms'])
    u=mda.Universe(str(top),np.zeros((1,n,3),dtype=np.float32),topology_format='TPR',format='MEMORY')
    check(u.atoms.n_atoms==n,'TPR atom count mismatch')
    pep=u.select_atoms(PEP)
    mem=u.select_atoms(MEM)
    check(len(pep)==int(r['peptide_atoms']) and len(pep.fragments)==1,'Peptide atom count or connectivity mismatch')
    check(sorted(set(mem.residues.resnames))==r['lipids'].split() and len(mem.residues)==256,
          'Unexpected membrane composition')
    order=atom_order(pep,r['system'])
    bb=np.empty((N,27,3),dtype=np.float64)
    xi=np.empty(N)
    masses=pep.masses.copy()
    with reader(str(xtc)) as stream:
        check(stream.n_atoms==n,'XTC atom count mismatch')
        check(len(stream)==N,f'Expected {N} frames in the rezeroed XTC, found {len(stream)}')
        offsets=np.asarray(stream.offsets,dtype=np.int64).copy()
        check(len(offsets)==N,f'XTC index found {len(offsets)} records, expected {N}')
        count=0
        for i,f in enumerate(stream):
            validate_time(i,float(f.time))
            b=np.asarray(f.box,dtype=float)
            sides=np.diag(b)
            check(np.isfinite(b).all() and (sides>0).all() and np.max(abs(b-np.diag(sides)))<1e-5,
                  f'Bad or nonorthorhombic cell at {i}')
            check(np.isfinite(f.x).all(),f'Nonfinite coordinates at {i}')
            # libmdaxdr supplies nm. Match the Angstrom-based production engine.
            u.trajectory.ts.dimensions=np.r_[10*sides,90.,90.,90.]
            u.atoms.positions=f.x*10.
            whole=pep.unwrap(compound='fragments',reference='com',inplace=False)
            xi[i]=(np.average(whole[:,2],weights=masses)-mem.center_of_mass()[2])/10
            check(np.isfinite(xi[i]) and abs(xi[i])<sides[2]/2-0.5,f'Peptide image or COM problem at {i}')
            bb[i]=whole[order]/10.
            geometry(bb[i])
            count+=1
            if i and i%1000==0:
                print(f"{r['system']}/{r['window']} read {count}/{N}",flush=True)
        check(count==N,f'Expected {N} frames, got {count}')
    check(len(offsets)==N and offsets[0]==0 and np.all(np.diff(offsets)>0),'Invalid XTC record index')
    reference=float(r['mean_xi_nm'])
    check(abs(xi.mean()-reference)<0.0001,
          f'Mean depth {xi.mean():.8f} differs from archived {reference:.8f} nm. Confirm input identity and PBC.')
    return bb,xi,np.append(offsets,xtc.stat().st_size)

def distance_matrix(bb):
    """Pairwise RMSD after translation and rotations about z only, in nm."""
    q=np.asarray(bb,dtype=np.float64)
    check(q.ndim==3 and q.shape[2]==3 and q.shape[1]>0 and len(q)>0 and np.isfinite(q).all(),'Invalid backbone array')
    q=q-q.mean(axis=1,keepdims=True)
    x,y,z=[np.ascontiguousarray(q[:,:,i]) for i in range(3)]
    norms=np.sum(q*q,axis=(1,2))
    result=np.empty((len(q),len(q)),dtype=np.float32)
    for a in range(0,len(q),128):
        sl=slice(a,a+128)
        dot=x[sl]@x.T+y[sl]@y.T
        cross=x[sl]@y.T-y[sl]@x.T
        v=norms[sl,None]+norms[None,:]-2*(np.hypot(dot,cross)+z[sl]@z.T)
        result[sl]=np.sqrt(np.maximum(v,0)/q.shape[1])
    np.fill_diagonal(result,0.)
    result[result<1.e-7]=0.
    return result

def medoids(d,k):
    """Deterministic global-medoid/farthest-first seeds, then alternate to a fixed point."""
    check(1<=k<=len(d),'Invalid k')
    centers=[int(np.argmin(d.sum(axis=1,dtype=float)))]
    while len(centers)<k:
        nearest=d[:,centers].min(axis=1)
        m=int(np.argmax(nearest))
        if nearest[m]==0:
            break
        centers.append(m)
    centers=np.asarray(centers)
    for it in range(1,201):
        labels=d[:,centers].argmin(axis=1)
        labels[centers]=np.arange(len(centers))
        new=centers.copy()
        for j,old in enumerate(centers):
            ids=np.flatnonzero(labels==j)
            costs=np.empty(len(ids))
            for a in range(0,len(ids),128):
                part=ids[a:a+128]
                costs[a:a+len(part)]=d[np.ix_(part,ids)].sum(axis=1,dtype=float)
            best=costs.argmin()
            if costs[best]<costs[np.searchsorted(ids,old)]:
                new[j]=ids[best]
        if np.array_equal(new,centers):
            pop=np.bincount(labels,minlength=len(centers))
            rank=np.lexsort((centers,-pop))
            return centers[rank],np.argsort(rank)[labels],it
        centers=new
    raise ValueError('Medoid iteration did not stabilize. Nothing exported.')

def copy_records(source,offsets,frames,dest,reader):
    """Concatenate original XTC records in chronological order and decode to verify."""
    frames=list(map(int,frames))
    check(frames==sorted(set(frames)) and frames and all(0<=i<len(offsets)-1 for i in frames),'Invalid frame selection')
    with source.open('rb') as src,dest.open('xb') as out:
        for i in frames:
            size=int(offsets[i+1]-offsets[i])
            check(0<size<100000000,'XTC record length out of range')
            src.seek(int(offsets[i]))
            buf=src.read(size)
            check(len(buf)==size,'Truncated XTC record')
            out.write(buf)
    with reader(str(source)) as src,reader(str(dest)) as out:
        src.set_offsets(np.array(offsets[:-1],dtype=np.int64,copy=True))
        check(src.n_atoms==out.n_atoms and len(out)==len(frames),'Output count mismatch')
        for i in frames:
            src.seek(i)
            f,g=src.read(),out.read()
            validate_time(i,float(g.time))
            check(f.time==g.time and f.step==g.step and np.array_equal(f.box,g.box)
                  and np.array_equal(f.x,g.x),f'Read-back mismatch at {i}')

def stamp(tpr,xtc):
    return {'tpr_sha256':digest(tpr),'xtc_bytes':xtc.stat().st_size,'xtc_mtime_ns':xtc.stat().st_mtime_ns}

def settings(r,a):
    return dict(row=r,k=a.k,copy_tpr=not a.no_tpr,script_sha256=digest(__file__))

def validate_output(dest,r,a,expected=None):
    report=json.loads((dest/'report.json').read_text())
    check(report['settings']==settings(r,a),'Settings or code changed. Use a fresh output directory.')
    if expected is not None:
        check(report['input']==expected,'Source has changed. Use a fresh output directory.')
    check(report['frames']==N and abs(report['mean_xi_nm']-float(r['mean_xi_nm']))<1e-4,'Wrong depth or frame count')
    clusters=report['clusters']
    check(1<=len(clusters)<=a.k and sum(c['population'] for c in clusters)==N,'Bad population total')
    names={'assignments.csv','representatives.xtc','medoids.csv'}
    if not a.no_tpr:
        names.add('system.tpr')
    check(names==set(report['checksums']),'Unexpected inventory')
    for name in names:
        check(digest(dest/name)==report['checksums'][name],f'Damaged {dest/name}')
    return report

def process_one(job):
    r,a=job
    label=r['system']+'/'+r['window']
    try:
        tpr,xtc=inputs(r,a)
        dest=a.out/label
        before=stamp(tpr,xtc)
        if dest.exists():
            validate_output(dest,r,a,before)
            return True,label+' verified existing output'
        dest.parent.mkdir(exist_ok=True,parents=True)
        print('Starting',label,flush=True)
        t0=time.monotonic()
        bb,xi,offsets=read_features(r,tpr,xtc)
        d=distance_matrix(bb)
        centers,labels,iterations=medoids(d,a.k)
        distances=d[np.arange(N),centers[labels]]
        chronological=sorted(map(int,centers))
        stats=[]
        mda,reader=mda_import()
        with tempfile.TemporaryDirectory(dir=dest.parent,prefix='.'+r['window']+'-') as tmp:
            work=Path(tmp)
            copy_records(xtc,offsets,chronological,work/'representatives.xtc',reader)
            for j,c in enumerate(centers):
                ids=labels==j
                stats.append(dict(system=r['system'],window=r['window'],state=r['state'],cluster=j+1,
                    population=int(ids.sum()),fraction=float(ids.mean()),source_frame=int(c),
                    output_frame=chronological.index(int(c)),time_ps=float(c*DT),xi_nm=float(xi[c]),
                    mean_distance_nm=float(np.mean(distances[ids],dtype=float)),
                    p95_distance_nm=float(np.percentile(distances[ids],95)),max_distance_nm=float(distances[ids].max())))
            write_csv(work/'medoids.csv',stats)
            with (work/'assignments.csv').open('w',newline='') as f:
                w=csv.writer(f,lineterminator='\n')
                w.writerow(['frame','time_ps','cluster','distance_nm','xi_nm'])
                for i in range(N):
                    w.writerow([i,f'{i*DT:.1f}',int(labels[i])+1,f'{distances[i]:.7f}',f'{xi[i]:.8f}'])
            if not a.no_tpr:
                shutil.copyfile(tpr,work/'system.tpr')
                check(digest(work/'system.tpr')==before['tpr_sha256'],'Topology copy changed')
            check(before==stamp(tpr,xtc),'Source changed while reading')
            report=dict(settings=settings(r,a),input=before,metric=METRIC,frames=N,mean_xi_nm=float(xi.mean()),
                iterations=iterations,clusters=stats,MDAnalysis=mda.__version__,numpy=np.__version__,
                python=sys.version.split()[0],elapsed_s=round(time.monotonic()-t0,2),
                checksums={p.name:digest(p) for p in sorted(work.iterdir())})
            (work/'report.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
            validate_output(work,r,a,before)
            check(not dest.exists(),'Output directory appeared during processing')
            work.rename(dest)
        return True,f"{label} OK  n={N}  mean xi={xi.mean():.6f} nm  populations={[s['population'] for s in stats]}  {report['elapsed_s']} s"
    except Exception as e:
        return False,f'{label} FAILED {type(e).__name__}: {e}'

def audit(rows,a):
    records=[];errors=[]
    for r in rows:
        path=a.out/r['system']/r['window']
        try:
            rep=validate_output(path,r,a)
            records.extend(rep['clusters'])
        except Exception as e:
            errors.append(str(path)+' '+str(e))
    for msg in errors[:10]:
        print(msg,file=sys.stderr)
    check(not errors,f'Audit incomplete: {len(errors)}/{len(rows)} missing or invalid windows')
    if len(rows)==931:
        with tempfile.TemporaryDirectory(dir=a.out) as tmp:
            p=Path(tmp)/'all_medoids.csv'
            write_csv(p,records)
            p.replace(a.out/p.name)
    print(f'AUDIT PASS  windows={len(rows)} frames={len(rows)*N} representatives={len(records)}')
    if len(rows)==1:
        for c in records:
            print(f"cluster {c['cluster']}: {c['population']} frames, t={c['time_ps']} ps, xi={c['xi_nm']:.5f} nm")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['list','check','run','audit'])
    add_roots(p)
    p.add_argument('--system',help='One system key in systems.csv')
    p.add_argument('--window',help='One PeMIA label, e.g. w001. Requires --system')
    p.add_argument('--index',type=int,help='One global zero-based index for a job array')
    p.add_argument('--out',type=Path,help='Separate output directory for run or audit')
    p.add_argument('--k',type=int,default=3,choices=range(1,11),help='Target medoids per window, default 3')
    p.add_argument('--workers',type=int,default=1,help='Independent CPU processes, default 1')
    p.add_argument('--no-tpr',action='store_true',help='Do not copy TPRs. Supply matching topologies separately.')
    a=p.parse_args()
    rows=selection(a)
    check(a.workers>=1,'Use a positive worker count')
    if a.action=='list':
        print('Manifest:',len(rows),'windows.',dict(Counter(r['system'] for r in rows)))
        if len(rows)==1:
            print(*inputs(rows[0],a),sep='\n')
        return
    if a.action in ('run','audit'):
        check(a.out is not None,'Give --out NEW_OR_RESUMABLE_DIRECTORY')
        a.out=a.out.expanduser().resolve()
        for root in (a.home_1,a.home_2):
            check(not a.out.is_relative_to(root.resolve()),'Use an output location outside both PMF_DATA trees.')
    if a.action=='audit':
        audit(rows,a)
        return
    seen=set();errors=[];total=0;tbytes=0
    for r in rows:
        top,xtc=inputs(r,a)
        try:
            identity=preflight(r,top,xtc)
            check(identity not in seen,'Duplicate trajectory file '+str(xtc))
            seen.add(identity)
            total+=xtc.stat().st_size
            tbytes+=top.stat().st_size
        except Exception as e:
            errors.append(f"{r['system']}/{r['window']}: {e}")
    if errors:
        print(*errors[:15],sep='\n',file=sys.stderr)
        raise ValueError(f'{len(errors)} of {len(rows)} windows failed the file check. No clustering started.')
    print(f"CHECK PASS  {len(rows)} pairs  XTC {total/1e9:.3f} GB  TPR {tbytes/1e9:.3f} GB. First headers only.",flush=True)
    if a.action=='check':
        return
    mda_import()
    jobs=[(r,a) for r in rows]
    failed=0
    def collect(results):
        for ok,msg in results:
            print(msg,flush=True)
            if not ok:
                yield msg
    if a.workers==1 or len(jobs)==1:
        failed=len(list(collect(map(process_one,jobs))))
    else:
        with ProcessPoolExecutor(max_workers=min(len(jobs),a.workers),mp_context=mp.get_context('spawn')) as pool:
            failed=len(list(collect(pool.map(process_one,jobs))))
    check(failed==0,f'{failed} windows failed. Review FAILED lines, fix inputs and rerun to resume.')
    print('RUN PASS',len(rows),'windows. Run audit to verify the complete selection.')

if __name__=='__main__':
    try:
        main()
    except (ValueError,RuntimeError,ImportError,OSError) as error:
        sys.exit('ERROR: '+str(error))
