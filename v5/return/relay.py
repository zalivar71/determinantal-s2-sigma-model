"""Audit predictions against independent characteristic measurements."""
from pathlib import Path
import math,json,hashlib,runpy,itertools
base=Path(__file__).resolve().parent
def need(test,s):
    if not test:raise ValueError(s)
def residual(p,q):return [p[i]-q[i]-p[i+2]+q[i+2] for i in (0,1)]
def audit(replay=False):
    pred=(base/'predictions.json').read_bytes()
    target=json.loads(pred)
    obs=json.loads((base/'matched.json').read_text())
    need(hashlib.sha256(pred).hexdigest()==obs['code']['predicted316.json'],'forecast provenance')
    rows={}
    for j,n,v,*r in obs['rows']:
        need((j,n,v) not in rows and len(r)==17 and 0<=r[-1]<1e-8,'mesh')
        rows[j,n,v]=[r[i:i+4] for i in range(0,16,4)]
    need(set(rows)==set(itertools.product((0,1),(384,768,1536,2048),(0,1))),'roster')
    need([z['input']for z in target]==[[.32,.93,-.60,False],[.34,1.09,.87,True]],'test inputs')
    if replay:solver=runpy.run_path(str(base/'forecast.py'))['predict']
    for i,plan in enumerate(target):
        expected=residual(plan['full'],plan['matched'])
        if replay:
            for depth in (32,40,48):
                z=solver(*plan['input'],depth)
                need(math.dist(expected,residual(z['full'],z['matched']))<1e-3*math.hypot(*expected),'spectral prediction')
        def read(n,v):
            a,b,c,d=rows[i,n,v]
            return residual(c,d),math.dist(a,b)
        y=read(2048,1)[0]
        noise=max(math.dist(y,read(n,v)[0])for n in (1536,2048)for v in (0,1))
        err=max(math.dist(expected,x)/math.hypot(*x)for x,_ in [read(2048,v)for v in (0,1)])
        mismatch=max(e/math.hypot(*x)for x,e in [read(2048,v)for v in (0,1)])
        need(err<.01 and mismatch<.01 and math.hypot(*y)>10*noise,'matched contrast')
        print('PASS relay',i+1,expected,y,'relative',err,'input discrepancy',mismatch)
if __name__=='__main__':audit(True)
