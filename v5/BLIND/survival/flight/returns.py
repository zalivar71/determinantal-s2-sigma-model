"""Chronological line tests from re-prepared fronts. Compare signs before either cutoff."""
from pathlib import Path
import math,json
base=Path(__file__).resolve().parent
def need(test,s):
    if not test:raise ValueError(s)
def trace(j):
    d=j['series']
    cfg=j['cfg']
    w=d['W'][0]
    need(all(len(a)==len(j['lines']) for a in d.values()),'samples')
    out=[]
    for i,ls in enumerate(j['lines']):
        t=round(i*.4,5)
        need(abs(d['t'][i]-t)<1e-8,'time')
        if d['D'][i]<.05 or d['cos'][i]<math.sqrt(.5) or abs(d['W'][i]-w)>.005*max(1.,abs(w)) or any(not 0<=d[n][i]<.01 for n in ('hf','hfv','hf3','hfv3')):break
        polar=''.join(('N'if a[2]>0 else'S')+('+' if a[3]>0 else '-')for a in ls)or '.'
        if d['outside'][i] or abs(d['degree'][i]-sum(a[3]for a in ls))>1e-7 or d['clear'][i]<1e-5 or d['jump'][i]>math.pi-1e-5 or any(len(a)!=5 or not all(map(math.isfinite,a)) or abs(a[2])<.9 or abs(abs(a[3])-1)>1e-8 or a[4]>=math.pi-1e-5 or a[0]<cfg['h']for a in ls):polar='?'
        if not out or polar!=out[-1][0]:out.append([polar,t,t])
        out[-1][-1]=t
    if j['code']==8:
        t,D,c=map(float,j['stop'].split())
        need(d['t'][-1]<t<=d['t'][-1]+.400001 and (D<.05 or c<math.sqrt(.5)),'stop')
    else:need(j['code']==0 and abs(d['t'][-1]-cfg['T'])<1e-8,'horizon')
    need(out,'support')
    return out
def measure(cases):
    out={k:trace(j)for k,j in cases.items()}
    for series in ('refocus','moment'):
        for h in ('25','375'):
            a,b,c=[cases[f'{series}/{h}-{k}']['initial']for k in ('split','flip','left')]
            for key in ('W','Q','P','H','peak'):
                need(abs(a[key]-b[key])<1e-8,'matched budget')
                if key in ('W','Q','H'):need(abs(a[key]-2*c[key])<1e-7,'one half')
            if series=='moment':
                need(max(abs(z[k])for z in (a,b,c)for k in ('Jx','Jy'))<1e-7,'transverse components')
            def at(k,t):
                return next(s for s,l,u in out[f'{series}/{h}-{k}']if l<=t<=u)
            t=15.6 if series=='refocus' else 16.
            need(at('split',t)=='N-N+' and at('flip',t)==at('left',t)=='.','different outcomes')
    return out
def main():
    data=json.loads((base/'returns.json').read_text())
    need(len(data['cases'])==20 and data['results']==measure(data['cases']),'returns')
    print('PASS 14 refocusing histories and six matched controls')
if __name__=='__main__':main()
