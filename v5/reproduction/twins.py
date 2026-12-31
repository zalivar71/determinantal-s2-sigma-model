"""Canonical preparations. Equalize work at fixed axial excess on both branches."""
import math, hashlib
import numpy as np
from lines import need
A,B,S,R,D,L=.6,.8,4.8,12.8,.25,48.
I=np.eye(3)
TWINS={'up':1,'down':-1}
def dot(x,y):
    return (x*y).sum(-1)


def tensor(x):
    return x[...,None]*x[...,None,:]


def sk(v,j):
    return np.cross(I[j],v)


def smooth(t):
    x=np.clip(t,0.,1.)
    n=np.exp(-1/np.maximum(x,.001))
    m=np.exp(-1/np.maximum(1.-x,.001))
    return n/(n+m)


def profile(r2,cut):
    return np.exp(1.-1./np.maximum(1.-r2/cut**2,.001))


def hopf(loc):
    x,y,v=loc.T
    i=v
    j=(x**2-y**2)/S+D*S
    k=2*x*y/S
    d=i*i+j*j+k*k
    u=S*profile(dot(loc,loc),R)
    m=d+u*u
    need(np.all(m>0.),'lift undefined')
    f=2*u/m
    p,q,r,s=f*i,f*j,f*k,(d-u*u)/m
    n=np.stack((s*s+r*r-p*p-q*q,2*(p*r+q*s),2*(q*r-p*s)),axis=-1)
    return n/np.linalg.norm(n,axis=-1,keepdims=True)


def both_gradients(x,h,N):
    g=[]
    central=[]
    angle=0.
    for e in h*I:
        lo,hi=hopf(x-e),hopf(x+e)
        central.append((hi-lo)/(2*h))
        for m,sign in ((hi,1.),(lo,-1.)):
            c=np.clip(dot(N,m),-1,1)
            u=np.arccos(c)
            angle=max(angle,float(u.max()))
            need(angle<math.pi-1.e-6,'opposite neighbours')
            g.append((m-c[:,None]*N)*(sign/h/np.sinc(u/np.pi))[:,None])
    return np.asarray(central),np.asarray(g),math.degrees(angle)


def tplus(g):
    matrix=[]
    det=[]
    for i in range(2):
        for j in range(2):
            x,y,z=g[i],g[2+j],g[4+(i^j)]
            X,Y,Z=dot(x,x),dot(y,y),dot(z,z)
            m=tensor(x)+tensor(y)+tensor(z)+I
            c=1+X+Y+Z+X*Y+Y*Z+X*Z-dot(x,y)**2-dot(y,z)**2-dot(z,x)**2
            need(abs(c-np.linalg.det(m)).max()<1.e-9,'Gram check')
            matrix.append(m)
            det.append(c)
    return np.stack(matrix),np.stack(det)


def digest(arr):
    return hashlib.sha256(np.ascontiguousarray(arr,dtype='<f8')).hexdigest()


def match(c,b,g,d,minimum):
    """Mean of sqrt(c+2*b*s+g*s*s) at s=x+d equals that at x-d.
    Divide by 4d before evaluating, including the continuous d=0 limit.
    """
    need(np.all(g>0.) and np.all(c*g>b*b),'strictly convex branch')
    x=-b.sum(0)/g.sum(0)
    for k in range(32):
        h=c+2.*x*b+g*(x*x+d*d)
        dx=2.*d*(b+g*x)
        weight=1./(np.sqrt(h+dx)+np.sqrt(h-dx))
        y=-(b*weight).sum(0)/(g*weight).sum(0)
        if k+1>=minimum and abs(y-x).max()<2.e-13:
            return y,k+1
        x=y
    raise ValueError('local equalization did not converge')


def prepare(n, branch=None, length=L):
    """Two passes over the compact support. Store no cube for a preparation test."""
    h=length/n
    side=int(np.ceil(R/h))+2
    need(n>2*side,'torus support')
    def blocks():
        axis=np.arange(-side,side+1)
        for i in range(0,len(axis),3):
            loc=np.stack(np.meshgrid(axis[i:i+3],axis,axis,indexing='ij'),axis=-1)
            loc=loc[np.linalg.norm(loc,axis=-1)<R/h+1.00001]
            if not len(loc):continue
            x=loc*h
            N=hopf(x)
            k=sk(N,2)
            r2=dot(x,x)
            kk=dot(k,k)
            need(np.all(kk[r2>64.]>1.e-6),'outer neutralizer')
            blend=smooth((np.sqrt(r2)-8.)/2.)
            ref=((1.+blend*(1./np.maximum(1.e-10,kk)-1.))*A/B)[:,None]*k
            yield tuple((loc+n//2).T),x,N,k,r2,ref,profile(r2,10.)[:,None]*k
    # Keep the original C ordering for the two global reductions.
    q0=[];mass=[]
    for _,x,N,k,r2,ref,basis in blocks():
        q0.append(dot(ref,k)-A/B)
        mass.append(dot(basis,k))
    initial=np.concatenate(q0).sum()*h**3
    fixed=np.concatenate(mass).sum()*h**3
    hashes={tag:hashlib.sha256() for tag in ('map','up','down')}
    stats={tag:dict(W=0.,Q=0.,rate=0.) for tag in TWINS}
    field=pi=None
    if branch:
        field=np.zeros((3,n,n,n));field[0]=1.
        pi=np.zeros_like(field);pi[1]=A/B
    angle=dw=dq=0.;dmin=1.;changed=0
    for loc,x,N,k,r2,ref,basis in blocks():
        hashes['map'].update(np.ascontiguousarray(N,dtype='<f8'))
        base=ref+(-40.-initial)*basis/fixed
        u=np.cross(N,k)
        s=np.linalg.norm(k,axis=1)
        dn=profile(r2,10.)*smooth(8.*s-1.)*N[:,2]
        d=.79*dn
        shoulder=smooth(16.*s-1.)*smooth(11.-np.sqrt(r2))
        need(np.all(shoulder[d!=0.]==1.),'half width support')
        sub=shoulder>0.
        changed+=int(np.count_nonzero(d))
        _,grad,theta=both_gradients(x,h,N)
        angle=max(angle,theta)
        M,C=tplus(grad)
        mid=np.zeros_like(d)
        if sub.any():
            m=M[:,sub]
            p,e=base[sub],u[sub]
            md=lambda y:np.einsum('iabd,ad->iab',m,y)
            v=md(p)
            # Preserve the recorded whole-support iteration count across slabs.
            mid[sub],_=match(C[:,sub]+dot(v,p),dot(v,e),dot(md(e),e),d[sub],{200:5,240:4}.get(n,1))
            mid*=shoulder
        for tag,sign in TWINS.items():
            pix=base+(mid+sign*d)[:,None]*u
            hashes[tag].update(np.ascontiguousarray(pix,dtype='<f8'))
            if branch==tag:
                field[(slice(None),)+loc]=N.T
                pi[(slice(None),)+loc]=pix.T
            U=np.einsum('abcd,bd->abc',M,pix)
            H=np.sqrt(C+dot(pix,U))
            dmin=min(dmin,float(np.min((C/H)**2)))
            work=H.mean(0)-A*dot(pix,k)-B
            charge=dot(pix,k)-A/B
            dd=dot((U/H[...,None]).mean(0)-A*k,u)*dn
            need((sign*dd).min()>-1.e-10,'branch direction')
            for key,arr in zip(('W','Q','rate'),(work,charge,dd)):
                stats[tag][key]+=float(arr.sum()*h**3)
            if tag=='up':w0,q1=work,charge
            else:
                dw=max(dw,float(abs(work-w0).max()))
                dq=max(dq,float(abs(charge-q1).max()))
    for tag in TWINS:
        stats[tag]['pi_sha']=hashes[tag].hexdigest()
        need(abs(stats[tag]['Q']+40.)<1.e-8 and stats[tag]['rate']*TWINS[tag]>0.,'global charge or rate')
    need(max(dw,dq)<1.e-9,'pointwise equality')
    return field,pi,dict(n=n,h=h,initial_map=hashes['map'].hexdigest(),inputs=stats,delta_w=dw,delta_q=dq,
        differing_cells=changed,angle=angle,D=dmin,admitted=bool(angle<=45 and dmin>=.05))
