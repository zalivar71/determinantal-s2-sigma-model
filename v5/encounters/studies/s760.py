from pathlib import Path
import numpy as np
from itertools import combinations, product
import json

root=Path(__file__).resolve().parents[1]
def encode(z):
    return json.dumps(z,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'
eta=np.diag([-1.,1.,1.,1.])
def coefficient(g,vectors):
    # Four distinct tags, z_j^2=0. Only minors up to size two enter.
    K=np.array([np.r_[1.,-N[j]]*sg for j,sg in zip(g,[1,-1,1,-1])])
    pairs=list(combinations(range(4),2))
    M={}
    for i,j in pairs:
        M[i,j]=eta @ (np.outer(K[i],K[j])+np.outer(K[j],K[i]))*(vectors[i] @ vectors[j])
    d4=sq=0.
    for ij,A in M.items():
        B=M[tuple(k for k in range(4) if k not in ij)]
        for i,j in pairs:
            d4+=A[i,i]*B[j,j]-A[i,j]*B[j,i]
        sq+=np.trace(A)*np.trace(B)
    return -.5*d4+.125*sq

N=np.array([[0.,0.,1.],[0.,0.,-1.]])
def vertex():
    out=[]
    for a in (0.,.31,np.pi/2,2.4):
        e=np.array([np.cos(a),np.sin(a)])
        out.append([coefficient((0,0,1,1),[np.eye(2)[0],np.eye(2)[0],e,h])
                    for h in (e,np.array([-e[1],e[0]]))])
    return out

gauss=np.polynomial.legendre.leggauss
def F(q):
    return np.exp(1-1/np.maximum(1-q,1.e-6))
def masks():
    M=np.array([6+2j,-2-6j,-4+4j])/np.sqrt(2.)
    rows={'all':M,'swap':np.repeat(M[2],3),'rotate':M*np.exp(.37j)*1.3**3}
    for i in range(3):
        m=M.copy()
        m[i]=0
        rows['drop'+str(i)]=m
    rows['axis']=M*0
    return rows

def cross(x,a,z,rule):
    t,w=rule
    r=x[:,None]
    h=np.cos(a)[:,None]
    along=r*r+(z+2*t)**2
    plus=r*r+(z+t)**2+t*t+2*r*t*h
    minus=plus-4*r*t*h
    def d(q):
        return 1/np.maximum(1.-q,1.e-6)**2
    sw=F(along)*F(plus)*F(minus)*w
    radial=-sw*(d(along)*(2*r)+d(plus)*(2*r+2*t*h)+d(minus)*(2*r-2*t*h))
    tangent=sw*(d(plus)-d(minus))*2*t*np.sin(a[:,None])
    return np.stack([q.sum(axis=1) for q in (sw,radial,tangent)])

def calibrate():
    t,w=gauss(96)
    u=2.5+.5*t
    left=np.exp(-1/(3-u))
    right=np.exp(-1/(u-2))
    G=left/(left+right)
    H=w @ (F(t*t)**2)
    s0=2+.5*w @ (u*G**2)
    s2=4+.5*w @ (u**3*G**2)
    return dict(s2=s2/s0,price=np.pi*H*s0,c=H/4)

def checkgrad(rule):
    x=np.array([.15,.42,.71])
    a=np.array([.25,.33,.2])
    z=.11
    v,w=rule
    val,grad,_=cross(x,a,z,rule)
    t=np.array([0.,0.,1.])
    n=np.array([1.,0.,0.])
    X=np.stack([x*np.cos(a),x*np.sin(a),0*x+z],axis=1)
    def base(d):
        return F(((X[:,None,:]+v[None,:,None]*d)**2).sum(axis=-1))
    alt=(base(2*t)*base(t+n)*base(t-n)) @ w
    h=1e-5
    fd=(cross(x+h,a,z,rule)[0]-cross(x-h,a,z,rule)[0])/(2*h)
    return [float(np.max(abs(val-alt))),float(np.max(abs(grad-fd)))]

def trial(n,cal):
    x,w=gauss(n)
    v,wv=gauss(3*n)
    a=np.pi*np.arange(2*n)/n
    intervals=[(0.,.05),(.05,.1),(.1,.15),(.15,1.)]
    rr=np.repeat(np.hstack([l+(x+1)/2*(r-l) for l,r in intervals]),len(a))
    aa=np.tile(a,len(intervals)*n)
    step=np.pi/n*np.repeat(np.hstack([w/2*(r-l) for l,r in intervals]),len(a))
    variants=masks()
    mat=np.array(list(variants.values()))
    acc=np.zeros((len(mat),len(rr),3))
    center=0.
    for z,b in zip((x+1)/np.sqrt(2),np.sqrt(2)*w):
        val=cross(rr,aa,z,(v,wv)).reshape(3,-1,len(a))
        shifts=np.stack([np.roll(val,j*len(a)//6,axis=-1).ravel() for j in range(3)])
        P,R,A=(mat @ shifts).reshape(len(mat),3,-1).transpose(1,0,2)
        acc[:,:,0]+=b*abs(P)**2/64
        acc[:,:,1]+=b*np.real(P.conj()*R)/32
        acc[:,:,2]+=b*np.real(P.conj()*A)/32
        center+=b*(wv @ (F((z+2*v)**2)*F((z+v)**2+v*v)**2))**2/64
    rows={}
    for name,(J,g,gt),m in zip(variants,acc.transpose(0,2,1),mat):
        mass=step @ (rr*J)
        zero=center*abs(m.sum())**2
        B=-step @ g
        M=-step @ (rr**2*g)
        coarse=-step @ (np.minimum(1.,(rr/.15)**2)*g)
        coarse_ref=step @ (rr*J*(rr<.15))/.15**2
        reg=-step @ (np.minimum(1.,(rr/.1)**2)*g)
        half=-step @ (np.minimum(1.,(rr/.05)**2)*g)
        compare=np.pi*(step @ (rr*J*(rr<.1)))/(.1**2*np.pi)
        wide=np.pi*step @ (rr*J*(rr<.05))/(.05**2*np.pi)
        net=abs(step @ (rr*np.exp(1j*aa)*(g+1j*gt)))
        rows[name]=dict(mass=mass,zero=zero,net=net,B=B,M=M,K=cal['s2']*B/M if M else None,
                        ref=np.pi*cal['s2']*zero/mass if mass else None,small=cal['s2']*reg/M if M else None,
                        half=cal['s2']*half/M if M else None,coarse=cal["s2"]*coarse/M if M else None,ref3=cal["s2"]*coarse_ref/mass if mass else None,ref1=cal['s2']*compare/mass if mass else None,
                        ref2=cal['s2']*wide/mass if mass else None)
    return dict(n=n,rows=rows,gradient=checkgrad((v,wv)))

def compute():
    cal=calibrate()
    return dict(cal=cal,vertex=vertex(),grid=[trial(n,cal) for n in (12,18,24,30)])
