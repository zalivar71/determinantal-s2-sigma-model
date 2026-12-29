"""Recompute the finite-window comparison and test a change of preparation."""
from pathlib import Path
import copy, json, math, runpy
base=Path(__file__).resolve().parent
admit=runpy.run_path(str(base.parent/'profile.py'))['admitted']
def require(ok,label):
    if not ok: raise ValueError(label)
def load(name):
    return json.loads((base/name).read_text())
def reduce(cases,records):
    out={}
    for key,c in cases.items():
        rec=records[key]
        require(c['name']==key and rec['series']=={'core':'cube','inertia':'kick','collar':'reset76'}[c['mode']],key)
        for k in ('a','v_z','h','dt','Nx','Ny','Nz','r_tap_in','r_tap_out','pert_amp','pert_kind','seed','dv_x','T','sample_dt'):
            require(c.get(k)==rec.get(k),(key,k))
        fs=admit(rec)
        tmax=round(c['T']/c['dt'])
        stride=round(c['sample_dt']/c['dt'])
        expect=[round(i*c['dt'],5) for i in range(tmax+1) if i%stride==0 or i==tmax]
        if c['mode']=='collar':expect=sorted(set(expect+[12.]))
        require([f['t'] for f in rec['frames']]==expect,'schedule')
        for f in fs:
            require(abs(f['dW_rel'])<=.005 and f['c_defect']<=2e-5,'defect')
        a,z=fs[0],fs[-1]
        stats=dict(last=z['t'],n=len(fs),stop=rec['first_fail_t'],Dmin=min(f['D_min_interframe']for f in fs),angle=max(f['theta_max_interframe_deg']for f in fs),axial_travel=z['z_unwrapped']-a['z_unwrapped'])
        for name in ('W8_cm','W10_cm','r_mean','sig_z'):
            if name not in a:continue
            stats[name]=round(100*(z[name]/a[name]-1),6)
        out[key]=stats
    return out
def main():
    c=load('cases.json')
    rec=load('../profiles.json')['series']
    require(set(c)=={key for key,v in rec.items() if v['series'] in ('cube','kick','reset76')},'coverage')
    profile=load('start.json')
    arr=profile['u_unpacked']
    require(len(arr)==73 and all(len(row)==49 and all(len(p)==2 and all(map(math.isfinite,p)) for p in row) for row in arr),'map')
    require(all(v['a']==profile['a'] and v['v_z']==profile['v'] for v in c.values()),'branch')
    got=reduce(c,rec)
    require(got==load('comparison.json'),'table')
    bad=copy.deepcopy(c)
    bad['CORE128_NOISE3D_015_128']['seed']+=1
    try: reduce(bad,rec)
    except ValueError: pass
    else: raise ValueError('changed seed')
    print('PASS',len(got),'free-flight records, rejected seed substitution')
    runpy.run_path(str(base/'controls.py'))['main']()
    runpy.run_path(str(base/'limits.py'))['main']()
    runpy.run_path(str(base/'episodes.py'))['main']()
    runpy.run_path(str(base/'passages.py'))['main']()
    runpy.run_path(str(base/'response.py'))['main']()
    runpy.run_path(str(base/'returns.py'))['main']()
    runpy.run_path(str(base/'geometry.py'))['main']()
    runpy.run_path(str(base/'inclination.py'))['main']()
    runpy.run_path(str(base/'later.py'))['main']()
if __name__=='__main__':main()
