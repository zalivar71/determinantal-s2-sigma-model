from fractions import Fraction as F
from itertools import combinations
from math import gcd

class BadData(ValueError):
    pass

class BadView(ValueError):
    pass

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def cross(a,b):
    x,y,z=a
    u,v,w=b
    return y*w-z*v,z*u-x*w,x*v-y*u

def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))

def plus(a,b,t=1):
    return tuple(x+t*y for x,y in zip(a,b))

def squared(a):
    return dot(a,a)

def det(a,b,c):
    return dot(a,cross(b,c))

def segment(w,u):
    t=min(1,max(0,F(-dot(w,u),squared(u))))
    return squared(plus(w,u,t))

def distance(w,u,v):
    # min |w + t*u - r*v|^2
    best=min(segment(w,u),segment(sub(w,v),u),
             segment(tuple(-x for x in w),v),segment(tuple(-x for x in plus(w,u)),v))
    a,b,c=squared(u),dot(u,v),squared(v)
    d,e=dot(w,u),dot(w,v)
    D=a*c-b*b
    if D:
        t=F(b*e-c*d,D)
        r=F(a*e-b*d,D)
        if 0<t<1 and 0<r<1:
            best=min(best,squared(plus(plus(w,u,t),v,-r)))
    return best

def adjacent(i,j,n):
    return i[0]==j[0] and (i[1]-j[1])%n[i[0]] in (1,n[i[0]]-1)

def prepare(loops):
    if len(loops)!=3:
        raise BadData('arity')
    edges={}
    for i,loop in enumerate(loops):
        if len(loop)<3 or any(len(p)!=3 or any(not isinstance(v,(int,F)) for v in p) for p in loop):
            raise BadData('vertices')
        for j,p in enumerate(loop):
            u=sub(loop[(j+1)%len(loop)],p)
            if not squared(u):
                raise BadData('zero edge')
            edges[i,j]=p,u
    n=list(map(len,loops))
    gap=None
    between=None
    axis=None
    for i,j in combinations(edges,2):
        p,u=edges[i]
        q,v=edges[j]
        if adjacent(i,j,n):
            if not squared(cross(u,v)):
                raise BadData('collinear neighbours')
            l=plus(u,v)
            val=min(dot(l,u),dot(l,v))
            trial=F(max(val,0)**2,squared(l))
            axis=trial if axis is None else min(axis,trial)
            continue
        d=distance(sub(p,q),u,v)
        if not d:
            raise BadData('contact')
        gap=d if gap is None else min(gap,d)
        if i[0]!=j[0]:
            between=d if between is None else min(between,d)
    return edges,n,(gap,between,min(squared(u) for p,u in edges.values()),axis)

def planar(k):
    z=max(range(3),key=lambda j:abs(k[j]))
    x,y=(z+1)%3,(z+2)%3
    return lambda v:(v[x]*k[z]-v[z]*k[x],v[y]*k[z]-v[z]*k[y]),z

def det2(x,y):
    return x[0]*y[1]-x[1]*y[0]

def view(prepared,k,method=0):
    if len(k)!=3 or not all(isinstance(t,(int,F)) for t in k) or not squared(k):
        raise BadView('direction')
    edges,n,_=prepared
    pr,z=planar(k)
    if any(not squared(pr(u)) for p,u in edges.values()):
        raise BadView('edge along view')
    events=[[] for _ in n]
    for i,j in combinations(edges,2):
        p,u=edges[i]
        q,v=edges[j]
        w=sub(q,p)
        D=det(u,v,k) if method==0 else det2(pr(u),pr(v))
        if adjacent(i,j,n):
            if not D:
                raise BadView('flat corner')
            continue
        if not D:
            x,y,r=map(pr,(u,v,w))
            if not det2(x,r):
                l,h=sorted([dot(x,r),dot(x,plus(r,y))])
                if max(l,0)<=min(h,squared(x)):
                    raise BadView('overlap')
            continue
        if method==0:
            t=F(det(w,v,k),D)
            r=F(det(w,u,k),D)
            h=F(-det(w,u,v),D)
        else:
            t=F(det2(pr(w),pr(v)),D)
            r=F(det2(pr(w),pr(u)),D)
            h=F(t*u[z]-w[z]-r*v[z],k[z])
            D=F(D,k[z])
        if not (0<=t<=1 and 0<=r<=1):
            continue
        if not (0<t<1 and 0<r<1):
            raise BadView('vertex')
        if not h:
            raise BadData('contact')
        s=1 if h*D>0 else -1
        events[i[0]].append((i[1],t,j[0],h>0,s,(i,j)))
        events[j[0]].append((j[1],r,i[0],h<0,s,(i,j)))
    for row in events:
        row.sort()
        if any(x[:2]==y[:2] for x,y in zip(row,row[1:])):
            raise BadView('multiple')
    return events

def read(events):
    # Incoming versus outgoing sheets in the ordering A,B,C
    p=[[0]*3 for _ in range(3)]
    q=[[0]*3 for _ in range(3)]
    terms=[0,0,0]
    for i,row in enumerate(events):
        for _,_,j,over,s,key in row:
            if i==j:
                continue
            if (i,j,over)==(2,1,False):
                terms[0]+=p[2][0]*s
            if (i,j,over)==(0,2,True):
                terms[1]+=p[0][1]*s
            if (i,j,over)==(1,2,True):
                terms[2]-=p[1][0]*s
            (q if over else p)[i][j]+=s
    if not p==q==list(map(list,zip(*p))):
        raise AssertionError('pair disagreement')
    pairs=[p[0][1],p[1][2],p[2][0]]
    mod=gcd(*pairs)
    T=sum(terms)
    return dict(pairs=pairs,mod=mod,value=T%mod if mod else T,
                integer=None if mod else T,terms=terms)

def multiply(x,y):
    a,b,c=x
    d,e,f=y
    return a+d,b+e,c+f+a*e

def sheets(events):
    labels={}
    for i in range(2):
        z=0
        for edge,t,j,over,s,key in events[i]:
            if j==i:
                continue
            if j==2 and over:
                labels[key]=z
            elif j!=2 and not over:
                z+=s if i==0 else -s
    ans=(0,0,0)
    for edge,t,i,over,s,key in events[2]:
        if i!=2 and not over:
            ans=multiply(ans,(s if i==0 else 0,s if i==1 else 0,s*labels.pop(key)))
    if not (not labels): raise ValueError("numerical condition in study 774")
    return ans
