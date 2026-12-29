"""Recompute signed contrasts from momentum readings. No external libraries."""
import math as m
import json
from pathlib import Path
from copy import deepcopy
root=Path(__file__).parent
def need(test,label):
    if not test:raise ValueError(label)
def read(name):return json.loads((root/(name+'.json')).read_text())
def simpson(y,h):
    return h*m.fsum(v*(1 if i in (0,len(y)-1) else 4 if i%2 else 2) for i,v in enumerate(y))/3
def linear(n):
    a,k,T=.4,.8,2.
    b=m.sqrt(1-a*a)
    start=(T+1/b)/2
    def integrand(t):
        z=b*(T-t)
        def strip(c):
            lo,hi=max(c-1,z-b*t),min(c+1,z+b*t)
            if hi<=lo:return 0.
            def kernel(u):
                r=1-(u-c)**2
                if r<=0:return 0.
                x=-.25*(a*a+(b*k)**2)*(t*t-((u-z)/b)**2)
                term=total=1.
                for j in range(1,16):
                    term*=x/(j*j)
                    total+=term
                return total*m.exp(1-1/r)
            h=(hi-lo)/n
            return simpson([kernel(lo+h*j) for j in range(n+1)],h)/(2*b)
        return strip(2)*strip(-2)
    dt=(T-start)/n
    return -2*b*k**4*simpson([integrand(start+j*dt) for j in range(n+1)],dt)
def strips(data,pred):
    results=[]
    for v in (.2,.35):
        block=data[str(v)]
        rows=block['y']
        need(block['code']==[[1,i,1,j] for i in [1,-1] for j in [1,-1]] and len(rows)==len(block['stats'])==4,'codes')
        for r,z in zip(rows,block['stats']):
            need(z[1]>.05 and z[2]<1.4 and z[3]<.785 and z[4]>-1e-10 and z[5]<.005 and z[6]<1e-12,'gate')
            need(len(r)==401 and all(abs(e[0]-.005*j)<1e-10 and all(map(m.isfinite,e)) for j,e in enumerate(r)),'sampling')
        def value(t,k):
            return m.fsum(p[t][k]*sign for p,sign in zip(rows,[1,-1,-1,1]))/(2*(v*.02)**2)
        direct=value(400,1)
        flux=simpson([value(j,2) for j in range(401)],.005)
        need(max(abs(value(j,1)) for j in range(201))<1e-7 and max(value(j,1) for j in [320,360,400])<0,'onset')
        need(abs(direct-flux)<2e-8 and abs(direct-pred)<4e-6 and abs(value(400,3))<1e-7,'strip limit')
        results.append(direct)
    return results
def contrast(data):
    tab={}
    ref=None
    for run in data:
        meta=deepcopy(run['start'])
        p,q=meta['carriers']
        x,y=meta.pop('vxA'),meta.pop('vxB')
        need(x==p.pop('v_x') and y==q.pop('v_x') and p['sigma']==1 and abs(x)==abs(y),'speeds')
        sign=q.pop('sigma')
        if ref is None:ref=meta
        need(ref==meta,'preparation')
        need((x,y,sign) not in tab and len(run['trace'])==17,'sampling')
        r=[]
        for i,u in enumerate(run['trace']):
            t,d,a,w,h,c,A,B,P,Q,s,z=u
            need(abs(t-.4*i)<1e-9 and (run['cut'] is None or t<run['cut']) and d>=.05 and a<=45 and w>=-1e-9 and h<=.005 and c<=2e-5,'admission')
            need(abs((B-A)/2-s)<1e-9 and abs((Q-P)/2-z)<1e-9,'momentum')
            r.append([m.copysign(1,x*y)*p['m']*q['m']*sign*(v-u)/8 for u,v in [(A,B),(P,Q)]])
        tab[x,y,sign]=r
    need(len(tab)==16,'size')
    def term(v,t,k):
        return m.fsum(tab[i*v,j*v,s][t][k] for i in [1,-1] for j in [1,-1] for s in [1,-1])
    ratios=[term(.35,i,0)/term(.2,i,0) for i in [10,12,16]]
    need(max(abs(x-y) for x,y in zip(ratios,[3.09830,4.63071,4.32066]))<1e-5,'varying ratio')
    need(term(.2,10,1)>0>term(.35,10,1) and term(.2,10,0)<0,'aperture')
    return ratios
def cut(data):
    for r in data.values():
        need(len(r)==17 and all(abs(z['t']-.4*i)<1e-8 and abs(z['all']-z['centre']-z['seam'])<1e-9 for i,z in enumerate(r)),'partition')
    x,y,z=[data[k][-1] for k in ('10','pad','8')]
    need(x['all']>0>y['all'] and abs(y['seam'])<1e-9 and abs(y['centre']-x['centre'])<1e-9 and z['centre']>.2 and max(abs(r['tube']) for r in (x,y,z))<2e-8,'seam')
def main():
    a,b,c=map(read,['contrast','seam','strips'])
    pred=linear(120)
    need(abs(pred-linear(80))<2e-9 and abs(pred+.004541539338)<1e-9,'linear limit')
    print('PASS half-volume ratios',contrast(a))
    cut(b)
    print('PASS smooth control',strips(c,pred),'linear',pred)
    for data,keys,fn in [(a,[0,'trace',10,6],contrast),(a,[1,'trace',4,1],contrast),(a,[5,'start','R0'],contrast),(b,['pad',16,'all'],cut),(c,['0.35','y',0,400,1],lambda t:strips(t,pred))]:
        copy=deepcopy(data)
        slot=copy
        for key in keys[:-1]:slot=slot[key]
        slot[keys[-1]]=0
        try:fn(copy)
        except ValueError:continue
        raise ValueError('mutation accepted')
    print('PASS sign, aperture and periodic seam | five rejected changes')
if __name__=='__main__':main()
