"""Chronological checks of axial measurements and simultaneous signs."""
from pathlib import Path
import math,json
root=Path(__file__).resolve().parent
def need(test,s):
    if not test:raise ValueError(s)
def axial(v):
    d=v['series']
    m=v['bands']
    valid=[]
    for i,t in enumerate(d['t']):
        need(t==2*i,'time')
        flags=dict(D=d['D'][i]>=.05,cos=d['cos'][i]>=math.sqrt(.5),
                   drift=abs(d['W'][i]/d['W'][0]-1)<=.005,patch=d['outside'][i]==0,
                   degree=abs(d['degree'][i]-1)<1e-8,edge=d['clear'][i]>1e-6 and d['jump'][i]<math.pi-1e-5)
        flags.update({k:0<=d[k][i]<.01 for k in ('hf','hfv','hf3','hfv3')})
        a=m[i]
        flags['line']=len(a)==1 and len(a[0])==5 and all(map(math.isfinite,a[0])) and a[0][0]>v['cfg']['h'] and a[0][2]>.9 and abs(a[0][3]-1)<1e-8 and a[0][4]<math.pi-1e-5
        if not all(flags.values()):break
        valid.append(t)
    need(valid,'empty record')
    n=len(valid)
    return dict(last=valid[-1],stop=d['t'][n] if n<len(d['t']) else None,failed=[k for k in flags if not flags[k]],
                work_pct=round(100*d['W8'][n-1]/d['W8'][0],5),radius_range=[op(z[0][0]for z in m[:n]) for op in (min,max)])
def signs(v):
    stop=v['summary']['first_fail_t']
    rows=v['frames']
    need(all(a['t']<b['t'] for a,b in zip(rows,rows[1:])),'clock')
    prefix=[f for f in rows if stop is None or f['t']<stop]
    need(prefix and all(f['D_seg']>=.05 and f['th_seg']<=45 for f in prefix),'guard')
    both=[f['t']for f in prefix if f['dom_env']>0 and f['dQ3_core_env']>0]
    hits=[f['t']for f in prefix if f['vort_polar']>0]
    return dict(last=prefix[-1]['t'],stop=stop,first_both_positive=both[0] if both else None,
                last_polar=max(hits,default=None),coincident=sorted(set(both)&set(hits)),
                initial_pair_negative=any(f['dom_env']<0 and f['dQ3_core_env']<0 and f['t'] in hits and f['t']<min(both,default=0) for f in prefix))
def compute(d):
    return {'axial':{n:axial(v)for n,v in d['axial'].items()},'signs':{n:signs(v)for n,v in d['signs'].items()}}
def main():
    q=json.loads((root/'limits.json').read_text())
    res=compute(q)
    need(res==q['results'],'recalculation')
    need(res['axial']['h25']['last']==100 and res['axial']['h20']['last']==152,'earliest stop')
    need(res['signs']['pocket48']['coincident']==[10.5] and res['signs']['pocket64']['coincident']==[10.725,11.2125],'synchronized')
    need(res['signs']['scale64']['coincident']==[],'separated')
    print('PASS axial cutoffs and simultaneous sign checks')
if __name__=='__main__':main()
