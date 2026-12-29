"""One axial mesh, three different last usable times for the new inputs."""
import json,math,runpy
from pathlib import Path
base=Path(__file__).resolve().parent
trace=runpy.run_path(str(base/'returns.py'))['trace']
def need(ok,key):
    if not ok:raise ValueError(key)
def measure(cases):
    stages={n:trace(z)for n,z in cases.items()}
    a=cases['inpair']
    b=cases['inblank']
    need(stages['inpair']==[['.',0.,13.6],['N-N+',14.,80.]] and stages['inblank']==[['.',0.,80.]],'pair')
    need(stages['inleft'][-1][-1]==43.6 and a['series']['peak'][0]<.35,'controls')
    result={}
    for k in ('8','12','14'):
        work=[]; edge=[]
        for i,t in enumerate(a['series']['t']):
            if t<44-1e-8:continue
            u=a['moving'][i][k];v=b['moving'][i][k]
            work.append(u-v)
            radius,z,*_=max(a['lines'][i],key=lambda q:q[1])
            if math.hypot(radius,z-20-.56*(t-44))>int(k):edge.append(round(t,2))
        result[k]=dict(first=work[0],last=work[-1],low=min(work),high=max(work),exit=min(edge,default=None))
    return dict(stages=stages,work=result)
def main():
    j=json.loads((base/'later.json').read_text())
    res=measure(j['cases'])
    need(res==j['results']and res['work']['8']['exit']==76.4,'windows')
    print('PASS 166 axial pair readings after the new release')
if __name__=='__main__':main()
