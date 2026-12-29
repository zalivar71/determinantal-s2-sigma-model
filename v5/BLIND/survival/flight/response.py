"""Finite differences, signed projection and two-grid tests from sixteen axial trajectories."""
import math,json,statistics
from pathlib import Path
base=Path(__file__).resolve().parent
def need(test,s):
    if not test:raise ValueError(s)
def norm(x):return math.sqrt(math.fsum(q*q for q in x))
def project(cases,h,key):
    vals=[]
    stops=[]
    for signs in ('pp','pm','mp','mm'):
        plus,minus=[cases[h+'-'+signs+'-'+s+'20'] for s in 'pm']
        for c,sg in ((plus,.02),(minus,-.02)):
            cfg=c['cfg']
            need(cfg['signs']==signs and cfg['amp']==sg and cfg['sample']==.2 and cfg['h']=={'32':.3125,'25':.25}[h],'preparation')
            s=c['series']
            ok=[d>=.05 and u>math.sqrt(.5) and n==0 and max(g,w)<.01 for d,u,n,g,w in zip(*(s[k]for k in ('D','cos','outside','hf','hfv')),strict=True)]
            good=ok.index(False) if False in ok else len(ok)
            stops.append((good-1)//10*10)
            need(all(abs(i*.2-t)<1e-8 for i,t in enumerate(s['t'])) and len(ok)==len(s['t'])==len(s[key]),'clock')
        vals.append([(u-v)/.04 for u,v in zip(plus['series'][key],minus['series'][key])])
    n=min(stops)+1
    need(n>0,'empty')
    return [[(w*a+x*b+y*c+z*d)*.25 for a,b,c,d in zip(*(v[:n] for v in vals),strict=True)]for w,x,y,z in [(1,1,-1,-1),(1,-1,1,-1),(1,1,1,1),(1,-1,-1,1)]]
def measure(cases):
    out={}
    for m in ['radius','shift','cubicR','cubicZ','core']+[f'{k}-{d}'for d in (18,24,30)for k in ('F','outer','ax')]:
        far='-' in m
        onset=(102+int(m.split('-')[1])if far else 94)/1.56
        start=90 if far else 70
        aa=[project(cases,h,m) for h in ('32','25')]
        out[m]={}
        for end in ([110,118,124] if far else [100,110,124]):
            if any(end*5>=len(q[3])for q in aa):continue
            w=slice(start*5,end*5+1)
            u,v=[q[3][w]for q in aa]
            frac=[norm(q[3][w])/norm([z for col in q for z in col[w]])for q in aa]
            above=all(max(map(abs,q[3][w]))>10*max(1e-12,max(abs(z)for i,z in enumerate(q[3])if i*.2<onset-1e-9)) for q in aa)
            err=norm([a-b for a,b in zip(u,v)])/norm(v)
            corr=statistics.correlation(u,v)
            out[m][str(end)]=dict(frac=[round(z,9)for z in frac],relative_error=round(err,9),correlation=round(corr,9),
                  consistent=above and err<1/3 and corr>.9)
    return out
def main():
    data=json.loads((base/'response.json').read_text())
    actual=measure(data['cases'])
    need(actual==data['results'],'mismatch')
    need(actual['core']['110']['consistent'] and not actual['F-24']['110']['consistent'] and actual['F-24']['118']['consistent'],'window')
    need(actual['F-30']['110']['consistent'] and not actual['F-30']['118']['consistent'],'reversed window')
    print('PASS sixteen three-ring releases with both time windows')
if __name__=='__main__':main()
