"""802. Geometry, coverings, exact finite sets. No PDE integration."""
import json
from pathlib import Path
import numpy as np
p=Path(__file__).resolve().parents[1]

def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

def sphere(u,v):
    s=u*u+v*v
    return np.array([2*v,2*u,s-1])/(1+s)

def centre(K,step):
    def N(x):
        return sphere(x[0],x[1]**2+x[2]**2-K*x[0]**2)
    n=N(np.zeros(3))
    D=np.eye(3)*step
    G=np.stack([(N(e)-N(-e))/(2*step) for e in D],axis=1)
    H=np.array([(N(e)+N(-e)-2*n)/step**2 for e in D])
    g=np.eye(3)+G.T @ G
    a=np.diag(np.linalg.inv(g)) @ H
    return float((a-n*(n @ a))[0]/2)

def fold(K):
    v=4-2*K/5
    return dict(K=K,v=v,est=[centre(K,h) for h in (.001,.0005)],
                leading=[1+.5*v*t**2 for t in (-2,0,2)])

def form(x,i,j):
    t,y,z=x
    u=.1+t*y+z*z
    v=.3+t*z+y*y+z
    U=np.array([y,t,2*z])
    V=np.array([z,2*y,1+t])
    N=sphere(u,v)
    return 4*N[2]*(U[i]*V[j]-U[j]*V[i])/(1+u*u+v*v)**2

def closed(h):
    rows=[]
    for x in ([.3,.1,-.4],[-.2,.3,.2],[.6,-.3,.4],[-.4,-.2,.7]):
        def diff(i,j,k):
            q=np.eye(3)[i]*h
            return float((form(x+q,j,k)-form(x-q,j,k))/(2*h))
        rows.append([diff(0,1,2),diff(1,0,2),diff(2,0,1)])
    return rows

def cover():
    rows=[]
    for j in range(5):
        for i in range(16):
            rows.append(([((i*k+2*j)%19-9)/20 for k in (3,7,5)],2.**(-j)))
    rows.extend(rows[-5:])
    rows.sort(key=lambda t:-t[1])
    keep=[]
    err=miss=0.
    for y,r in rows:
        if all(np.linalg.norm(np.subtract(y,z))>=(r+s)/8 for z,s in keep):
            keep.append((y,r))
    sep=min(np.linalg.norm(np.subtract(y,z))*8/(r+s) for i,(y,r) in enumerate(keep) for z,s in keep[:i])
    for y,r in rows:
        for x in (np.array(y),np.array(y)+[.11,-.03,.01]):
            rem=1.
            total=0.
            for z,s in keep:
                d=np.linalg.norm(x-z)/s
                t=np.clip(3-6*d,0.,1.)
                h=t*t*(3-2*t)
                total+=h*rem
                rem*=1-h
            err=max(err,abs(total+rem-1))
            if np.array_equal(x,y):
                miss=max(miss,rem)
    return dict(count=len(rows),kept=len(keep),sep=float(sep),err=float(err),miss=float(miss),
                volume=sum(r**3 for y,r in keep))

def observe(name,masks):
    size=256
    memory=[]
    saved=[]
    records=[]
    for j,mask in enumerate(masks):
        ids=[(13*x+j)%size for x in range(size)]
        seen={x for x in range(size) if (mask>>ids[x])&1}
        k=0
        while k<len(memory) and 8*(memory[k]&mask).bit_count()<size:
            k+=1
        eq=[sum(ids[x] in old for x in seen) for old in saved]
        l=next((i for i,n in enumerate(eq) if n*8>=size),len(eq))
        if k==len(memory):
            memory.append(mask)
            saved.append({ids[x] for x in seen})
        hits=(memory[k]&mask).bit_count()
        records.append([k,l,hits,len(saved[l].intersection(ids[x] for x in seen)),len(seen)])
    major=max(sum(u[2] for u in records if u[0]==i) for i in range(len(memory)))
    allbits=(1<<size)-1
    common=allbits
    for m in masks:
        common&=m
    return dict(name=name,records=records,stored=len(memory),major=major,common=common.bit_count())

def compute():
    full=(1<<256)-1
    a=(1<<128)-1
    bits=[sum(1<<j for j in range(256) if j&(1<<i)) for i in range(8)]
    def test(name,n,miss,separate):
        # distance from 0 to 1 means an entire outward crossing
        active=[i>=miss for i in range(n)]
        pos=[int(i>=n-separate) for i in range(n)]
        exits=sum(u!=v for u in pos for v in pos)
        fail=n-sum(active)
        pairs=sum(active[i] and active[j] and pos[i]==pos[j] for i in range(n) for j in range(n))
        return [name,n,fail,exits,pairs,n*n-2*n*fail-exits]
    return dict(fold=[fold(k) for k in (6,10,14,18)],closed=[closed(h) for h in (1e-4,5e-5)],
                cover=cover(),groups=[observe('repeat',[a]*8),observe('replace',[a,full^a]*4),
                observe('bits',bits),observe('same site',[sum(1<<((x+j)%256) for x in range(128)) for j in range(8)])],
                loss=[test('both',12,1,1),test('fade',12,7,0),test('split',12,4,6)])
