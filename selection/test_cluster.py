"""Offline checks. No cluster access required. One extra binary roundtrip uses MDAnalysis when present."""
import argparse, tempfile, struct, unittest, json
from pathlib import Path
from unittest.mock import patch
from types import SimpleNamespace
import cluster as c
import make_fixtures as ff
import numpy as np

def original():
    lines=(c.HERE/'backbone_example.pdb').read_text().splitlines()
    return np.array([[float(l[i:i+8]) for i in [30,38,46]] for l in lines if l.startswith('ATOM')])/10

class TestExtraction(unittest.TestCase):
    def test_manifest(self):
        m=c.manifest()
        self.assertEqual(len(m),931)
        self.assertEqual(sum(q['state']=='pmf_min' for q in m),15)
        self.assertEqual(sum(q['mount']=='home_2' for q in m),178)
        self.assertEqual(sum('shard_rev3' in q['xtc'] for q in m),111)
        self.assertTrue(all(q['xtc'].replace('noPBC.xtc','pullx.xvg')==q['pullx'] for q in m))
        self.assertEqual(c.sequence('bip8_popc_chol')[7],'BIF')
        self.assertEqual(c.sequence('r2r6_popc')[7],'DIPH')
    def test_original(self):
        b=original()
        self.assertEqual(b.shape,(27,3))
        c.geometry(b)
        b[2,1]+=8
        with self.assertRaises(ValueError):
            c.geometry(b)
    def test_rigid_motion(self):
        x=original()
        zrot=x[:,[1,0,2]]*[-1,1,1]
        tilt=x[:,[0,2,1]]*[1,-1,1]
        d=c.distance_matrix([x,zrot+10,tilt,x*[1,1,-1]])
        self.assertLess(d[0,1],1e-6)
        self.assertGreater(d[0,2],.05)
        self.assertGreater(d[0,3],.05)
        np.testing.assert_allclose(d,d.T,atol=1e-6)
    def test_independent_svd(self):
        v=np.random.default_rng(32).normal(size=(12,27,3))
        d=c.distance_matrix(v)
        for u,w in [(0,7),(5,9),(6,10)]:
            a,b=v[[u,w]]-v[[u,w]].mean(axis=1,keepdims=True)
            left,_,right=np.linalg.svd(a[:,:2].T@b[:,:2])
            a[:,:2]=a[:,:2]@left@np.diag([1,np.linalg.det(left@right)])@right
            self.assertAlmostEqual(float(d[u,w]),np.sqrt(np.sum((a-b)**2)/27),places=5)
    def test_degenerate_and_ties(self):
        mid,lab,_=c.medoids(c.distance_matrix([original()]*6),3)
        self.assertEqual(list(mid),[0])
        self.assertEqual(sum(lab),0)
        d=np.abs(np.subtract.outer(np.array([0.,1.,2.,20.,21.]),np.array([0.,1.,2.,20.,21.])))
        mid,lab,_=c.medoids(d,2)
        self.assertEqual(list(lab),[0,0,0,1,1])
        self.assertEqual(mid[0],1)
    def test_times_and_header(self):
        for i,t in [(0,0.),(1,10.),(4000,40000.)]:
            c.validate_time(i,t)
        for i,t in [(0,160000.),(1,0.),(4001,40010.),(1,np.nan)]:
            with self.assertRaises(ValueError):
                c.validate_time(i,t)
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'sample.xtc'
            p.write_bytes(struct.pack('>iiif',1995,87386,0,0.))
            c.preflight({'natoms':87386},p,p)
            with self.assertRaises(ValueError):
                c.preflight({'natoms':87387},p,p)
    def test_full_window_mock_io(self):
        # Stress all 4,001 frames, including ties, periodic timestamps, publication and resume.
        rng=np.random.default_rng(44)
        bb=np.repeat(original()[None],c.N,axis=0)
        bb+=rng.normal(0,.002,bb.shape)
        bb[1000:2500,:,2]*=-1
        bb[2500:]=bb[2500:][:,:,[0,2,1]]
        r=c.manifest()[1]
        with tempfile.TemporaryDirectory() as tmp:
            t=Path(tmp)
            a=argparse.Namespace(home_1=t,home_2=t,out=t/'dst',k=3,no_tpr=False)
            top,xtc=c.inputs(r,a)
            top.parent.mkdir(parents=True)
            top.write_bytes(b'test')
            xtc.write_bytes(b'test')
            def mock(source,index,frames,out,reader):
                out.write_bytes(bytes([len(frames)]))
            with patch.object(c,'read_features',return_value=(bb,np.full(c.N,float(r['mean_xi_nm'])),None)),patch.object(c,'mda_import',return_value=(SimpleNamespace(__version__='mock'),None)),patch.object(c,'copy_records',mock):
                ok,msg=c.process_one((r,a))
                self.assertTrue(ok,msg)
                path=a.out/r['system']/r['window']
                met=c.validate_output(path,r,a)
                self.assertEqual([q['population'] for q in met['clusters']],[1501,1500,1000])
                self.assertTrue(c.process_one((r,a))[0])
                a.k=1
                self.assertFalse(c.process_one((r,a))[0])
                a.k=3
                (path/'representatives.xtc').write_bytes(b'bad')
                self.assertFalse(c.process_one((r,a))[0])
    def test_xvg(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/'raw'
            p.write_text('@ title "test"\n' + ''.join(f'{i*.002:.3f} -0.9\n' for i in range(35003)))
            ff.xvg_excerpt(p,Path(t)/'out')
            self.assertEqual(len((Path(t)/'out').read_text().splitlines()),35002)
    def test_binary_xtc(self):
        try:
            mda,reader=c.mda_import()
        except RuntimeError:
            self.skipTest('Needs MDAnalysis for XTC I/O')
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/'raw.xtc'
            with reader(str(p),'w') as h:
                for i in range(8):
                    h.write(np.ascontiguousarray(original()+i,dtype=np.float32),np.eye(3,dtype=np.float32)*12,i,i*10.,1000.)
            with reader(str(p)) as h:
                self.assertEqual(len(h),8)
                offsets=np.append(h.offsets.copy(),p.stat().st_size)
            c.copy_records(p,offsets,[1,4,7],Path(t)/'med.xtc',reader)
if __name__=='__main__':
    unittest.main(verbosity=2)
