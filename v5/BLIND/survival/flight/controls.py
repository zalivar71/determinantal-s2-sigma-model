"""Finite samples from the same spatial preparation. No fit crosses a numerical stop."""
from pathlib import Path
import math, json, statistics, runpy
base=Path(__file__).resolve().parent
admit=runpy.run_path(str(base.parent/'profile.py'))['admitted']
def require(value,t):
    if not value: raise ValueError(t)

def read():
    return json.loads((base.parent/'profiles.json').read_text())['series']

def bytime(s):
    return {f['t']:f for f in admit(s)}

def brackets(times,t):
    if t<min(times) or t>max(times):return []
    return sorted({max(v for v in times if v<=t),min(v for v in times if v>=t)})

def point(a):
    return {**{k:a[k] for k in ('W_tot','W8_cm','W10_cm','r_mean','r_pk_est','sig_z','z_unwrapped')},'annular_difference':a['W10_cm']-a['W8_cm']}

def locations(s):
    p,q=bytime(s['INERTIA128_PLUS_128']),bytime(s['INERTIA128_MINUS_128'])
    require(s['INERTIA128_PLUS_128']['dv_x']==.03 and s['INERTIA128_MINUS_128']['dv_x']==-.03,'kicks')
    common=sorted(set(p)&set(q))
    impulse=(p[0]['Px']-q[0]['Px'])/2
    Pz=(p[0]['Pz']+q[0]['Pz'])/2
    def fit(lo,hi,lt=False):
        t=[x for x in common if x>=lo and (x<hi if lt else x<=hi)]
        if len(t)<2:return {'times':t}
        def ols(y):
            slope,offset=statistics.linear_regression(t,y)
            return dict(slope=slope,intercept=offset,chord=(y[-1]-y[0])/(t[-1]-t[0]))
        axial=ols([.5*(p[v]['z_unwrapped']+q[v]['z_unwrapped']) for v in t])
        ref=Pz/axial['slope']
        entries={}
        loc={field:statistics.mean(.5*(p[v][field]-q[v][field]) for v in t)for field in ('Px8_cm','Px10_cm')}
        for k in ('xC','xW_all','xW8'):
            odd=ols([.5*(p[v][k]-q[v][k]) for v in t])
            val=impulse/odd['slope']
            entries[k]=dict(**odd,fit=val,local8=loc['Px8_cm']/odd['slope'],chord_ratio=impulse/odd['chord'],relative=val/ref)
        diff={k+'/'+j:v['fit']/entries[j]['fit']-1 for k,v in entries.items() for j in entries if k<j}
        return dict(times=t,local=loc,axial=axial,longitudinal=ref,centres=entries,pair_difference=diff)
    fits={str(i)+'-16':fit(i,16) for i in [0,2,5,6,7,8]}
    fits.update({'6-16.5':fit(6,16.5),'16.5-36':fit(16.5,36)})
    start=16
    while start<common[-1]:
        last=min(start+10,common[-1])
        fits[str(start)+'-'+str(last)]=fit(start,last,last<common[-1])
        start+=10
    return dict(odd_Px=impulse,Pz=Pz,nominal=Pz/.56,common=common,fits=fits)

def compute(s):
    v=bytime(s['CORE128_CTRL_128'])
    res={}
    keys=[key for key in s if key.startswith('LONG128_')]
    if keys:
        require(len(keys)==1,'box')
        u=bytime(s[keys[0]])
        ts=sorted(set(v)&set(u))
        diffs={}
        for name in ('W8_cm','W10_cm','r_mean','sig_z','r_pk_est','z_unwrapped'):
            diff=[u[t][name]-v[t][name] for t in ts]
            diffs[name]=dict(max_abs=max(map(abs,diff)),last=diff[-1],time=ts[max(range(len(ts)),key=lambda i:abs(diff[i]))])
        res['box']=dict(times=ts,differences=diffs)
    if 'COLLAR128_CLEAN_128' in s:
        row=s['COLLAR128_CLEAN_128']
        audit=row['collar_audit']
        cut=audit['t_cut']
        require((cut,audit['R_in'],audit['R_out'])==(12,8.5,13.5),'support')
        require(abs(audit['W_before_cut']-audit['W_after_cut']-audit['W_stripped'])<.0002,'budget')
        w=bytime(row)
        ts=sorted(t for t in set(v)&set(w) if t>=cut)
        ages=[0,6,11,16,26]
        table=[dict(t=t,age=t-cut,control=point(v[t]),reset=point(w[t]))for t in ts]
        res['exterior']=dict(budget=audit,common=table,at_cut=point(w[cut]) if cut in w else None,
                            target_brackets={str(i):brackets(ts,cut+i) if ts else [] for i in ages})
    if {'INERTIA128_PLUS_128','INERTIA128_MINUS_128'}<=set(s):
        res['response']=locations(s)
    for n in (96,128):
        control,disturbed=[bytime(s['CORE%d_%s_%d'%(n,t,n)])for t in ('CTRL','M2_05')]
        ts=sorted(set(control)&set(disturbed))
        def amplitude(a,t):return a[t]['modes']['A_N']['2']
        peak=max(ts,key=lambda t:amplitude(disturbed,t))
        def ratio(t):return amplitude(disturbed,t)/amplitude(disturbed,0)
        res[str(n)]=dict(end=ts[-1],final_ratio=ratio(ts[-1]),peak=peak,peak_ratio=ratio(peak),
                         max_control=max(amplitude(control,t) for t in ts),
                         control_drift=amplitude(control,ts[-1])-amplitude(control,0),
                         around16=[[t,ratio(t)]for t in brackets(ts,16)])
    return res

def match(a,b):
    if type(a)==type(b)==dict:return a.keys()==b.keys() and all(match(a[k],b[k])for k in a)
    if type(a)==type(b)==list:return len(a)==len(b) and all(match(x,y)for x,y in zip(a,b))
    if type(a)==type(b)==float:return math.isclose(a,b,abs_tol=1e-10,rel_tol=1e-10)
    return type(a)==type(b) and a==b
def main():
    x=compute(read())
    require(match(x,json.loads((base/'controls.json').read_text())),'finite window controls')
    print('PASS matched windows',sorted(x))
if __name__=='__main__':main()
