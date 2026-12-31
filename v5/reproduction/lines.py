"""Oriented preimages of real S2 samples and integer links on a periodic cube. CPU only.
Piecewise affine interpolation followed by normalization on a six-tetrahedron grid.
The loop test is independent of the stencil used for evolution.
"""
from itertools import permutations, product
import numpy as np
from scipy.ndimage import maximum_filter,minimum_filter

def need(q,msg):
    if not q:raise ValueError(msg)
def det(x,y):return x[...,0]*y[...,1]-x[...,1]*y[...,0]
def crossing(a,b,n):
    n=np.asarray(n,float);n/=np.linalg.norm(n)
    e=np.cross(n,[1.,0.,0.]);e/=np.linalg.norm(e)
    P=np.stack((e,np.cross(n,e),n),axis=-1)
    x=a @ P;y=b @ P
    d=(np.roll(x,-1,axis=0)-x)[:,None,:]
    f=(np.roll(y,-1,axis=0)-y)[None,:,:]
    ab=y[None,:,:]-x[:,None,:]
    D=det(d,f)
    keep=abs(D)>1e-14
    S=np.where(keep,D,1.)
    t=det(ab,f)/S;u=det(ab,d)/S
    at=keep&(t>=0)&(t<1)&(u>=0)&(u<1)
    w=(t*d[...,2]-u*f[...,2]-ab[...,2])[at]
    signs=np.sign(D[at]*w)
    if w.size:
        gap=min(np.min(np.minimum(t[at],1-t[at])),np.min(np.minimum(u[at],1-u[at])))
        need(min(gap,min(abs(w)))>1.e-9,'nongeneric projection')
    need(signs.sum()%2==0,'open link projection')
    return int(signs.sum()/2)
def lk(a,b):
    v=[crossing(a,b,t) for t in ((.312,.412,1.),(.74,-.235,.33),(-.231,.983,.5))]
    need(len(set(v))==1,'projection mismatch')
    return v[0]

def candidates(u,v):
    # Test all 8 corners of the forward cube, including at the boundary.
    mask=np.ones(u.shape,dtype=bool)
    for f in (u,v):
        mask&=minimum_filter(f,size=2,origin=-1,mode='wrap')<=0
        mask&=maximum_filter(f,size=2,origin=-1,mode='wrap')>=0
    return np.argwhere(mask)
def curves(F,tilt=(.014,-.023),flip=(0,0,0),box=None,scan=False,only=None):
    n=F.shape[1]
    u,v=F[0]-tilt[0]*F[2],F[1]-tilt[1]*F[2]
    base=candidates(u,v)
    if box is not None:
        low,high=np.asarray(box)+n//2
        need(np.all(low>=0) and np.all(high<n) and np.all(low<high),'box')
        base=base[((base>=low)&(base<high)).all(axis=1)]
        if not len(base):return [],1.
    need(len(base)>0,'no candidates')
    need(np.all((base>=0)&(base<n-1)),'period cut, unwrap before reading')
    graph={};pt={};pol={}
    margin=1.
    for perm in permutations(range(3)):
        bits=np.concatenate((np.zeros((1,3),int),np.eye(3,dtype=int)[list(perm)].cumsum(0)))
        bits=bits^np.array(flip)
        coords=base[:,None,:]+bits
        idx=tuple(coords.transpose(2,0,1))
        x,y,h=u[idx],v[idx],F[2][idx]
        # Cofactors give the oriented line of intersection of two planes.
        B=np.stack((x,y),axis=2)
        if scan:
            # A zero on an edge (or vertex) can be missed by strict face tests.
            for i in range(1,4):
                for j in range(i):
                    c=B[:,i];d=B[:,j]-c
                    t=np.clip(-np.sum(c*d,axis=1)/np.maximum(1e-30,np.sum(d*d,axis=1)),0,1)
                    need(np.min(np.sum((c+d*t[:,None])**2,axis=1))>1.e-20,'change the target')
        mat=np.linalg.inv((bits[1:]-bits[0]).astype(float))
        gu=(x[:,1:]-x[:,:1]) @ mat.T
        gv=(y[:,1:]-y[:,:1]) @ mat.T
        tangent=np.cross(gu,gv)
        records={}
        for omitted in range(4):
            i,j,k=[q for q in range(4) if q!=omitted]
            w=np.stack((det(B[:,j],B[:,k]),det(B[:,k],B[:,i]),det(B[:,i],B[:,j])),axis=1)
            active=np.where((w.min(axis=1)>0)|(w.max(axis=1)<0))[0]
            for a in active:
                tri=[i,j,k]
                b=w[a]/w[a].sum()
                point=b @ coords[a,tri]
                margin=min(margin,float(b.min()))
                f=tuple(sorted(map(int,np.ravel_multi_index(tuple(coords[a,tri].T),(n,n,n)))))
                s=int(np.sign(b @ h[a,tri]))
                need(s!=0,'zero field')
                if only is not None and s!=only:continue
                if f in pt:need(pol[f]==s and np.linalg.norm(pt[f]-point)<1.e-8,'jump')
                pt[f]=point;pol[f]=s
                records.setdefault(a,[]).append(f)
        for a,pair in records.items():
            need(len(pair)==2,'face tangent or degenerate')
            f,g=pair
            need(pol[f]==pol[g],'unresolved segment')
            d=(pt[g]-pt[f]) @ tangent[a]*pol[f]
            need(abs(d)>1.e-15,'orientation')
            if d<0:f,g=g,f
            need(f not in graph,'two successors')
            graph[f]=g
    need(pt.keys()==graph.keys()==set(graph.values()) and margin>1.e-10,'open paths')
    loops=[]
    while graph:
        a=next(iter(graph));r=a;p=[]
        while r in graph:
            p.append(pt[r]);r=graph.pop(r)
        need(r==a,'branch')
        loops.append((pol[a],np.array(p)-n/2))
    loops.sort(key=lambda t:(np.sign(t[1][:,2].mean()),t[0]))
    return loops,margin

def controls():
    t=np.linspace(0,2*np.pi,207,endpoint=False);z=t*0
    outer=np.stack((np.cos(t),np.sin(t),z),axis=1)
    inner=np.stack((1+.5*np.cos(t),z,.5*np.sin(t)),axis=1)
    need(lk(outer,inner)==-1 and lk(outer,inner[::-1])==1 and lk(outer,inner+3.)==0,'known links')

def closed(F,flip):
    """Intersections of closed tetrahedra. Count shared edges by vertex support.
    Keep the prescribed poles, including coincidences on mirror planes.
    """
    N=F.shape[1]
    base=candidates(F[0],F[1])
    need(len(base) and base.min()>=0 and base.max()<N-1,'missing or seam')
    points={}
    side={}
    arrows={}
    isolated=set()
    tol=2.e-11
    for perm in permutations(range(3)):
        bits=np.concatenate((np.zeros((1,3),int),np.eye(3,dtype=int)[list(perm)].cumsum(0)))
        bits^=np.array(flip)
        loc=base[:,None,:]+bits
        x,y,h=F[(slice(None),*tuple(loc.transpose(2,0,1)))]
        mat=np.linalg.inv((bits[1:]-bits[0]).astype(float)).T
        axis=np.cross((x[:,1:]-x[:,:1]) @ mat,(y[:,1:]-y[:,:1]) @ mat)
        records={}
        for i,j,k in ((1,2,3),(0,2,3),(0,1,3),(0,1,2)):
            def det(a,b):
                return x[:,a]*y[:,b]-x[:,b]*y[:,a]
            w=np.stack((det(j,k),det(k,i),det(i,j)),axis=-1)
            s=w.sum(1)
            w/=np.where(abs(s)>1.e-15,s,1.)[:,None]
            for a in np.flatnonzero((abs(s)>1.e-15)&(w.min(1)>=-tol)):
                ind=np.array([i,j,k])[w[a]>tol]
                b=w[a,w[a]>tol]
                b/=b.sum()
                v=b @ loc[a,ind]
                p=int(np.sign(b @ h[a,ind]))
                key=tuple(sorted(map(int,np.ravel_multi_index(tuple(loc[a,ind].T),(N,)*3))))
                need(p!=0 and max(abs(b @ x[a,ind]),abs(b @ y[a,ind]))<1.e-9,'residual')
                if key in points:
                    need(p==side[key] and np.linalg.norm(v-points[key])<1.e-8,'jump')
                points[key]=v
                side[key]=p
                records.setdefault(a,set()).add(key)
        for a,pair in records.items():
            if len(pair)==1:
                isolated.update(pair)
                continue
            need(len(pair)==2,'unresolved facet')
            i,j=sorted(pair)
            t=(points[j]-points[i]) @ axis[a]*side[i]
            need(side[i]==side[j] and abs(t)>1.e-15,'unresolved polar segment')
            if t<0:
                i,j=j,i
            need(i not in arrows or arrows[i]==j,'multiple exits')
            arrows[i]=j
    need(points.keys()==arrows.keys()==set(arrows.values()) and isolated<=set(arrows),'open or isolated')
    out=[]
    while arrows:
        i=a=next(iter(arrows))
        pts=[]
        while i in arrows:
            pts.append(points[i])
            i=arrows.pop(i)
        need(i==a,'branch')
        out.append((side[a],np.array(pts)-N/2))
    out.sort(key=lambda t:t[0])
    return out,dict(edges=sum(len(i)<3 for i in points),residual_bound=1.e-9)


