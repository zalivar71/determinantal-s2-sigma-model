"""Numerical replay from an explicit meridional map. No reference output read during evolution."""
from pathlib import Path
import argparse, json, math, runpy, tempfile
import numpy as np

base=Path(__file__).resolve().parent
engine=runpy.run_path(str(base/'evolve.py'))
L2=engine['L2']
octants=L2.get_octants('tplus')

def require(ok,where):
    if not ok:
        raise ValueError(where)

def load(name):
    return json.loads((base/name).read_text())

def solve(cfg,out,backend):
    xp,gpu=engine['get_mod'](backend)
    profile={k:np.array(v) for k,v in load('start.json').items()}
    require((float(profile['a']),float(profile['v']))==(cfg['a'],cfg['v_z']),'branch')
    field,vel,coords=engine['build_sr_ic_np'](cfg,profile)
    n,v=xp.asarray(field),xp.asarray(vel)
    del field,vel
    p,res=L2.vel_to_pi_logs2_newton(xp,n,v,1/cfg['h'],octants,n_iter=24)
    require(math.isfinite(float(res)) and float(res)<1e-8,'inversion')
    del v
    engine['free_mem'](xp,gpu)
    collar=dict(t_cut=12.,R_in=8.5,R_out=13.5) if cfg['mode']=='collar' else None
    return engine['evolve_passport_run'](cfg,n,p,coords,xp,gpu,out,collar_spec=collar)

def compare(key,record):
    # This function is called only after the computed trace has been written.
    ref=load('../profiles.json')['series'][key]
    require(record['cfg']==load('cases.json')[key],'input')
    require(record['first_fail_t']==ref['first_fail_t'],'first failed step')
    stop=ref['first_fail_t']
    rows=record['frames']
    require(len(rows)==len(ref['frames']),'length')
    count=0
    for a,b in zip(rows,ref['frames'],strict=True):
        require(a['t']==b['t'],'time')
        if stop is not None and a['t']>=stop:
            break
        require(a['admissible'] and b['admissible'],'admission')
        for k in ('W_tot','W8_cm','W10_cm','r_mean','sig_z','z_unwrapped','D_min_interframe','theta_max_interframe_deg'):
            if k not in b:continue
            tol={'theta_max_interframe_deg':.0011,'D_min_interframe':.000011,'z_unwrapped':.000011}.get(k,.00011)
            require(math.isclose(a[k],b[k],abs_tol=tol,rel_tol=2e-6),(a['t'],k,a[k],b[k]))
        for k in ('xC','xW_all','xW8','Px','Pz'):
            if k in b:require(math.isclose(a[k],b[k],rel_tol=2e-6,abs_tol=1.1e-6),(a['t'],k))
        for k in (('A_N','A_w') if 'modes' in b else ()):
            for mode,value in b['modes'][k].items():
                require(abs(a['modes'][k][mode]-value)<=1.1e-6,(a['t'],k,mode))
        count+=1
    require(count>0,'empty comparison')
    print('PASS',key,count,'admitted samples, measured quantities only')

def main():
    choices=load('cases.json')
    ap=argparse.ArgumentParser()
    ap.add_argument('case',choices=['smoke']+list(choices))
    ap.add_argument('--backend',choices=['numpy','cupy'],default='numpy')
    ap.add_argument('--out',type=Path)
    ap.add_argument('--compare',action='store_true')
    args=ap.parse_args()
    if args.case=='smoke':
        require(not args.compare,'smoke has no full-size reference')
        cfg=dict(choices['CORE96_CTRL_96'],name='smoke',Nx=40,Ny=40,Nz=40,h=.50,dt=.01,T=.02,sample_dt=.01,r_tap_in=7.,r_tap_out=9.5)
        with tempfile.TemporaryDirectory() as temp:
            row=solve(cfg,Path(temp),args.backend)
        require(row['first_fail_t'] is None and len(row['frames'])==3 and all(math.isfinite(f['W_tot']) for f in row['frames']),'smoke')
        print('PASS three finite diagnostic samples, coarse path only. First guard failure',row['first_fail_t'])
        return
    require(args.out is not None,'provide a fresh directory outside the edition')
    dest=args.out.resolve()
    require(not dest.is_relative_to(base.parents[1]),'keep outputs outside the mathematical edition')
    dest.mkdir(parents=True,exist_ok=False)
    trace=solve(choices[args.case],dest,args.backend)
    if args.compare:
        compare(args.case,trace)

if __name__=='__main__':
    main()
