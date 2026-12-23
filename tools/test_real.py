#!/usr/bin/env python3
"""Test the eight-frame fixture from make_fixtures.py using the archived release or 1.4.0."""
import argparse, hashlib, json, os, sys, tempfile, shutil
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1]

def require(ok,message):
    if not ok:
        raise RuntimeError(message)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('fixture',type=Path,help='Directory containing fixture.json')
    p.add_argument('--current', action='store_true', help='use 1.4.0 on a copy of the same source fixture')
    a=p.parse_args()
    folder=a.fixture.resolve()
    m=json.loads((folder/'fixture.json').read_text())
    require(m['window']=='w001' and m['version'] in ('1.1.0','1.3.3'),'Unexpected fixture')
    version='1.4.0' if a.current else m['version']
    src=ROOT/'src' if a.current else ROOT/'production'/version/'src'
    sys.path.insert(0,str(src))
    from a1_analysis import AnalysisConfig,WindowSpec,__version__
    from a1_analysis.engine import analyze_window
    from a1_analysis.registry import resolve_analyses
    from a1_analysis.timeseries import read_series
    from a1_analysis.timeseries.correlation import central_velocity,autocorrelation_direct,autocorrelation_fft_cpu
    require(version==__version__,'Wrong version loaded')
    with tempfile.TemporaryDirectory() as d:
        d=Path(d)
        for name in ['sample.tpr','sample.xtc','pullx.xvg','trajectory.txt','pullx.txt']:
            source=folder/name
            require(hashlib.sha256(source.read_bytes()).hexdigest()==m['files'][name],f'Checksum mismatch: {name}')
            shutil.copyfile(source,d/name)
        spec=WindowSpec(str(d/'sample.tpr'),str(d/'sample.xtc'),'w001')
        cfg=AnalysisConfig(peptide='resname LYS ARG TRP DIPH BIF',out=str(d/'out'),nblocks=2,
                           stride=1,begin_ns=0,end_ns=None,per_window=True)
        result=analyze_window(spec,cfg,resolve_analyses(('all',)))
        require(result.nframes==8 and np.isfinite(result.xi),'Bad frame count or depth')
        require(result.diagnostics['backbone_complete'],'Incomplete backbone')
        require(result.diagnostics['peptide']['residues']==9,'Unexpected peptide')
        for field in ['hb_water_total','hb_lipid_total','hb_phosphate_total','hb_carbonyl_total',
                      'desolv_nwat_shell','desolv_core_fixed','deform_thickPP','alpha_basin',
                      'uelec_1d_zref_eV','coord_total_LYS_mono','ion_interfacial_Na_near_density_nm2']:
            require(field in result.series,'Missing '+field)
            if field!='deform_thickPP':
                require(np.isfinite(result.series[field][0]),'Nonfinite '+field)
        require(0<=result.series['alpha_basin'][0]<=1,'Invalid occupancy')
        for family in ('water','lipid','phosphate','carbonyl'):
            def mean(key):
                return result.series['hb_'+family+'_'+key][0]
            np.testing.assert_allclose(mean('total'),mean('pepacc')+mean('pepdon'),atol=1e-10)
        require(any(k.startswith('demix_all_') for k in result.series),'Lipid analysis missing')
        for k in result.series:
            if k.startswith('coord_') and k.endswith('_none'):
                vals=[result.series[k[:-4]+s][0] for s in ['none','mono','bidentate'] if k[:-4]+s in result.series]
                np.testing.assert_allclose(sum(vals),1.,atol=1e-12)
        ts=read_series(d/'pullx.xvg',dt_fs=2.0)
        x=np.asarray(ts.values_nm,dtype=float)*10
        require(x.size==35001 and np.isfinite(x).all(),'Incorrect dense fixture')
        x-=x.mean()
        for data in [x,central_velocity(x,2.)]:
            fft=autocorrelation_fft_cpu(data,64)[0]
            direct=autocorrelation_direct(data,64)
            np.testing.assert_allclose(fft,direct,rtol=1e-8,atol=1e-12)
        print(f"PASS {m['system']} {__version__} 8 frames, {len(result.series)} series, 35001 XVG points")
        print('Smoke test only. Never estimate a production diffusion coefficient from this short trace.')
if __name__=='__main__':
    main()
