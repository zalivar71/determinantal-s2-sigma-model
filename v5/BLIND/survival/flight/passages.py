"""One moving line and the matched, independent two-release experiment."""
from pathlib import Path
import math, json, statistics, runpy
base=Path(__file__).resolve().parent
axial=runpy.run_path(str(base/'limits.py'))['axial']
def need(ok,key):
    if not ok: raise ValueError(key)
def duration(v):
    res=axial(v)
    s=v['series']
    t=s['t']
    need(res['last']==200 and len(t)==101 and res['stop'] is None,'axial window')
    z=[u*v['cfg']['v']+a[0][1] for u,a in zip(t,v['bands'],strict=True)]
    return dict(**res,position_change=z[-1]-z[0],slope=statistics.linear_regression(t,z).slope,
        end_radius=v['bands'][-1][0][0],wide_pct=100*s['W14'][-1]/s['W14'][0],
        velocity_indicator=max(s['hfv3']),Dmin=min(s['D']),work_drift=max(abs(w/s['W'][0]-1)for w in s['W']))
def prefix(v):
    s=v['series']
    need(all(len(a)==len(v['frames']) for a in s.values()),'alignment')
    n=0
    for i,t in enumerate(s['t']):
        need(abs(t-.4*i)<1e-8,'time')
        if s['D'][i]<.05 or s['cos'][i]<math.sqrt(.5) or abs(s['W'][i]-s['W'][0])>.005*max(1.,abs(s['W'][0])):break
        if not all(0<=s[k][i]<.01 for k in ('hf','hfv','hf3','hfv3')):break
        n+=1
    need(n and (v['code']==8 or (v['code']==0 and abs(s['t'][-1]-60)<1e-8)),'stop')
    if v['code']==8:
        t,d,c=map(float,v['stop'].split())
        need(s['t'][-1]<t<=s['t'][-1]+.4000001 and (d<.05 or c<math.sqrt(.5)),'stage limit')
    return n
def measure(data):
    rings={k:duration(v)for k,v in data['axial'].items()}
    cases=data['collisions']
    counts={k:prefix(v)for k,v in cases.items()}
    out={}
    for h in ('25','375'):
        for bg in ('fixed','relax'):
            for sign in ('same','opp'):
                tag=h+'-'+bg+'-'
                keys=[tag+s for s in (sign,'solo','blank')]
                p,l,b=[cases[k]for k in keys]
                last=min(counts[k]for k in keys)-1
                w=p['series']['W'][0]-b['series']['W'][0]
                rec=[]
                for i in [0,76,80,100,150]:
                    if i>last:continue
                    a,c,d=[v['frames'][i] for v in (p,l,b)]
                    s=a['w14']-d['w14']
                    solo=2*(c['w14']-d['w14'])
                    rec.append(dict(t=round(i*.4,2),pair=s,two_singles=solo,difference=s-solo,
                        pct_global=100*s/w,peak=p['series']['peak'][i],radii=[f[0]for f in a['lines']],
                        solo_radii=[f[0]for f in c['lines']]))
                out[tag+sign]=dict(last=round(last*.4,2),global_excess=w,samples=rec)
    return dict(duration=rings,pairs=out)
def main():
    v=json.loads((base/'passages.json').read_text())
    res=measure(v)
    need(res==v['results'],'recalculation')
    need(len(v['collisions'])==16 and len(res['duration'])==2,'coverage')
    for h in ('25','375'):
        a=res['pairs'][h+'-relax-same']
        need(a['last']==60 and len(a['samples'][1]['radii'])==2,'both lines')
        u=a['samples'][-1]
        need(not u['radii'] and u['peak']<.12 and len(u['solo_radii'])==1 and 0<u['pct_global']<.18,'outcome')
    need(sum(v['last']==60 for v in res['pairs'].values())==2,'coverage of outcome')
    print('PASS two 101-sample axial histories and sixteen collision inputs')
if __name__=='__main__':main()
