"""Construct two initial currents on one meridional map.
Two geometric parameters enforce equality of the internal sums.
The neutral states have different local distributions. No dynamics is run.
"""
import json,sys
from scipy.special import expit
a,b,q0=.6,.8,.75
S4=((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.special import roots_legendre
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
def need(v,m):
    if not v:raise ValueError(m)
def step(x):
    v=np.clip(x,1.e-6,1-1.e-6)
    u=expit(1/(1-v)-1/v)
    return u,u*(1-u)*(1/v**2+1/(1-v)**2)
def power(f):
    return np.sqrt(1+1/(b*b*(1-f*f)))
def roots(t,grad,p,s,mask):
    c=np.cos(t)**2;B=1-a*a*c
    G=(1+np.sum(grad**2,axis=-1))*(1+p*p)[:,None]
    # Equal w for q=m+-s. Continuous extension at s=0 used for the integrated version only.
    def slope(m,u):
        hp=np.sqrt(G+((m+u)**2/c)[:,None])
        hm=np.sqrt(G+((m-u)**2/c)[:,None])
        return (2*m/c)*np.mean(1/(hp+hm),axis=1)
    if s is None:
        m=np.full_like(t,q0)
        hi=np.sqrt(np.maximum(0.,1/(b*b*c)-c*G.min(1)/B))
        hi[~mask]=0.
        lo=hi*0.
        for _ in range(45):
            u=.5*(lo+hi);inc=slope(m,u)>a
            lo=np.where(inc,u,lo);hi=np.where(inc,hi,u)
        s=np.where(slope(m,lo*0.)>a+1.e-14,(hi+lo)/2,0.)
    else:
        lo=a*c*np.sqrt(G.min(1)/B+s*s/c)
        hi=a*c*np.sqrt(G.max(1)/B+s*s/c)
        for _ in range(44):
            y=(hi+lo)/2;inc=slope(y,s)<a
            lo=np.where(inc,y,lo);hi=np.where(inc,hi,y)
        m=.5*(hi+lo)
        m[(c==1)&(G.max(1)==1)&(s==0)]=q0
    return m,s
F=.55;R0=9.;R1=10.6;R2=11.5;TRANS=.45;R3=8.36;R4=9.52
AMP=.0264;OMEGA=.65
SIGNS={'pp':(1,1),'pm':(1,-1),'mp':(-1,1),'mm':(-1,-1)}

def bump(r):
    y=(2*r-R3-R4)/(R4-R3)
    v=1/np.maximum(1-y*y,1.e-7)
    a=np.exp(1-v)
    return a,-4*y*a*v*v/(R4-R3)
def psi(r):
    return (.5*np.pi)*step((r-R0)/(R1-R0))[0]
@lru_cache(maxsize=1)
def profile():
    def eq(r,z):return [-power(np.exp(z[0]))*np.sin(psi(r))]
    o=solve_ivp(eq,(R0,R2),[np.log(F)],method='DOP853',rtol=2e-13,atol=5.e-14,max_step=.05,dense_output=True)
    need(o.success,'collar')
    return o.sol
def base(r):
    profile_r=np.exp(profile()(np.clip(r.ravel(),R0,R2))[0]).reshape(r.shape)
    x,y=step((r-R1)/(R2-R1))
    return (1-x)*profile_r, -profile_r*((1-x)*power(profile_r)*np.sin(psi(r))+y/(R2-R1))
def trans(r,mid):
    v=step(np.abs(r-mid)/TRANS)[0]*(np.pi/2)
    return F*power(F)*np.cos(v)/np.sqrt(1-F**2)*(abs(r-mid)<TRANS), F*power(F)*np.sin(v)/np.sqrt(1-a*a*(1-F**2))
def ring(r,y,phi,omega,amp):
    # y = cos(polar angle), phi = azimuth; only used at positive radii.
    f,df=base(r)
    h,hp=bump(r)
    u=1-y*y
    k=np.cos(2*phi);l=np.sin(2*phi)
    f=f+amp*h*u*k;df=df+amp*hp*u*k
    c=1-f*f
    az=-2*amp*h*u*l/np.sqrt(c)
    p=-omega*az
    # |grad f|^2, spherical chart with removable tangential factors.
    d2=df**2+4*(amp*h/r)**2*u*(y*y*k*k+l*l)
    arg=(f*power(f))**2-d2-(c+d2)*p*p
    need(np.min(np.where(r<R1,arg,0.))>=-2.e-12,'outside local shock-free roots')
    s=np.sqrt(np.maximum(0.,arg)/(1-a*a*c))*(r<R1)
    return c,d2,p,s,az,f

def nodes(n,lo,hi):
    y,w=roots_legendre(n)
    return (lo+hi)/2+(hi-lo)*y/2,w*(hi-lo)/2
def inn(r,delta):
    k,d=step((r-5.2)/1.25)
    return F-delta*(1-k),delta*d/1.25
def tan(f):
    return f/np.sqrt(1-f**2)

def continuum(n,omega=OMEGA,amp=AMP,match=True):
    y,wy=nodes(max(10,n//3),-1,1)
    phi=np.arange(n)*2*np.pi/n
    y,phi,wy=y[None,:,None],phi[None,None,:],wy[None,:,None]
    rr=[];ww=[]
    for lo,hi in zip((R3,R0,R4,R1),(R0,R4,R1,R2)):
        r,w=nodes(n,lo,hi);rr.extend(r);ww.extend(w*r*r)
    r=np.asarray(rr)[:,None,None]
    dv=(np.asarray(ww)[:,None,None]*wy)*(2*np.pi/n)+0*phi
    c,d2,p,s,az,f=ring(r,y,phi,omega,amp)
    charge=(dv*s).sum()
    def central(mid,delta):
        v=np.array([0,5.2,6.45,mid-TRANS,mid,mid+TRANS,R3])
        j,w=nodes(n,0.,1.)
        ri=v[:-1]+j[:,None]*np.diff(v)
        w=(4*np.pi*ri**2)*w[:,None]*np.diff(v)
        u,t=trans(ri,mid)
        fi,di=inn(ri,delta)
        C=1-fi*fi
        arg=(fi*power(fi))**2-di**2
        need(np.min(arg)>0,'gradient collar')
        t=np.where(ri<6.45,np.sqrt(arg/(1-a*a*C)),t)
        return ri,w,u,t,fi,di
    def orient(d):
        ri,w,u,t,fi,di=central(7.8,d)
        return float(np.sum((tan(fi)-tan(F))*w*t)-np.sum((tan(f)-tan(F))*s*dv))
    bracket=orient(0.),orient(.135)
    delta=brentq(orient,0.,.135,xtol=1.e-14) if match else 0.
    def goal(mid):
        ri,w,u,t,fi,di=central(mid,delta)
        return np.sum(w*t*np.sign(mid-ri))-charge
    mid=brentq(goal,7.6,R3-TRANS,xtol=4e-14)
    ri,w,u,t,fi,di=central(mid,delta)
    mask=np.broadcast_to((r>R3)&(r<R4),s.shape)
    out=dict(split=mid,delta=delta,bracket=bracket,min_s=float(s[mask].min()),n=n,omega=omega,amp=amp,signs={})
    need(out['min_s']>q0,'ambiguous sign')
    for key,(inner,outer) in SIGNS.items():
        qi=q0+t*np.where(ri<mid,inner,outer)
        q=q0+outer*s
        hi=np.sqrt((1+di**2/(1-fi**2))*(1+u*u)+qi**2/(1-fi**2))
        H=np.sqrt((1+p*p)*(1+d2/c)+q**2/c)
        w0=hi-a*qi-b;w1=H-a*q-b
        err=max(np.max(abs(w0-fi*fi/(b*(1-fi**2)))),np.max(abs((w1-f*f/(b*c))*(r<R1))))
        J=-az*p;I=.5*J*q/H
        def add(m,k):return float((m*w).sum()+(k*dv).sum())
        out['signs'][key]=dict(Q=add(qi-q0,q-q0),W=add(w0,w1),Jz=add(0.,J),mu=add(0.,I),
                A=add(0.,J-2*a*I),Q1=add(-qi*tan(fi),-q*tan(f)),Q2=add(-u,-p),err=float(err),
                sign_moment2=add(ri*ri*(qi-q0),r*r*(q-q0)),minH=float(min(hi.min(),H.min())),
                maxH=float(max(hi.max(),H.max())))
        need(err<4.e-13,'cost')
    return out

def grid(n,L):
    h=L/n
    x=(np.arange(n)-(n-1)/2)*h
    g=np.flatnonzero(abs(x)<R2+2*h)
    ij=np.array(np.meshgrid(g,g,g,indexing='ij')).reshape(3,-1)
    r2=np.sum(x[ij]**2,axis=0)
    ij=ij[:,r2<=(R2+h)**2]
    need(ij.min()>0 and ij.max()<n-1 and n%2==0,'bad sample')
    U=np.concatenate([ij.T]+[ij.T+t*v for v in np.eye(3,dtype=int) for t in (1,-1)])
    k=np.ravel_multi_index(U.T,(n,n,n))
    ix,idx=np.unique(k,return_inverse=True)
    loc=idx.reshape(7,-1)
    xyz=x[np.array(np.unravel_index(ix,(n,n,n))).T]
    r=np.sqrt((xyz*xyz).sum(1))
    # phi is measured about z; a pi/4 turn tests another orientation against the same lattice.
    return tuple(ij),h,loc,xyz,r

def setup(n,L,omega=OMEGA,amp=AMP,tilt=False):
    ij,h,loc,xyz,re=grid(n,L)
    here=loc[0]
    ri,rev=np.unique(re.round(13),return_inverse=True)
    f0=base(ri)[0][rev]
    x,y,z=xyz.T
    cr=(x*x-y*y)/(re*re);si=2*x*y/(re*re)
    if tilt:cr,si=si,-cr
    d=amp*bump(re)[0]
    f0+=d*cr
    r=re[here]
    spin=(2*omega*d*si/np.sqrt(1-f0**2))[here]
    ind=(r<6.45);out=r>R3
    # In the intermediate plateau only the momentum p changes with the split.
    # Elsewhere m=.75 and s never depends on it.
    def calc(delta,ids):
        f=f0+inn(re,delta)[0]-F
        t=np.arcsin(f)
        where=loc[:,ids]
        edge=((t[where[1:]]-t[where[0]])/h).T.reshape(-1,3,2)
        g=np.stack([np.stack([val*edge[:,i,int(val<0)] for i,val in enumerate(cor)],1)
                    for cor in S4],1)
        return t[where[0]],g,f[where[0]]
    def here_s(delta,ids,p):
        t,g,f=calc(delta,ids)
        return roots(t,g,p,None,r[ids]<R1)[1]
    so=here_s(0.,out,spin[out])
    target=(so*(tan(f0[here[out]])-tan(F))).sum()
    def goal(delta):
        s=here_s(delta,ind,spin[ind])
        return (np.sum(s*(tan(inn(r[ind],delta)[0])-tan(F)))-target)*h**3
    bracket=goal(0.),goal(.135)
    delta=brentq(goal,0.,.135,xtol=1.e-14)
    t,g,f=calc(delta,slice(None))
    active=(r>=7.)&(r<=R3)
    known=~active
    s0=np.zeros_like(spin)
    s0[known]=roots(t[known],g[known],spin[known],None,r[known]<R1)[1]
    fixed=(s0[r<7.].sum()-s0[r>R3].sum())
    def shoulder(mid):
        p=trans(r[active],mid)[0]
        return p,roots(t[active],g[active],p,None,r[active]<R1)[1]
    def match(mid):
        return (np.sum(shoulder(mid)[1]*np.sign(mid-r[active]))+fixed)*h**3
    mid=brentq(match,7.6,R3-TRANS,xtol=3e-13)
    p=spin.copy()
    p[active],s0[active]=shoulder(mid)
    # Agreement of the two branches only requires a zero whenever a root is absent.
    dvol=h**3
    rxyz=xyz[here]
    j=-p[:,None,None]*g
    ip=j.mean(1)
    g2=(g*g).sum(-1)
    cn=np.cos(t)
    h2=(1+p*p)[:,None]*(1+g2)
    fac=np.empty_like(g)
    for k,corner in enumerate(S4):
        dt=g[:,k]*np.asarray(corner)*h
        fac[:,k]=np.sinc(dt/np.pi)**(-1)*np.cos(t[:,None]+dt)/cn[:,None]
    def v(x):return (x.sum(0)*dvol).tolist()
    j1=v(np.cross(rxyz,ip))
    metrics=dict(n=n,L=L,omega=omega,amp=amp,tilt=tilt,h=h,bracket=bracket,split=mid,delta=delta,
        max_edge=float(np.max(abs(h*g))*180/np.pi), P=v(ip),J=j1,
        min_s=float(s0[(r>R3)&(r<R4)].min()),signs={})
    wref=None
    for name,(u,vv) in SIGNS.items():
        ss=np.where(r<mid,u,vv)*s0
        q=q0+ss
        H=np.sqrt(h2+(q/cn)[:,None]**2)
        w0=H.mean(1)-a*q-b
        if wref is None:wref=w0
        # Exact T+ links with log S2 on a meridian. Directed midpoint and site
        # have the same cross product with flow parallel to each edge.
        I=(j*fac*(q[:,None]/H)[:,:,None]).mean(1)
        m=.5*np.cross(rxyz,I)
        z=dict(W=v(w0),Q=v(ss),Q1=v(-q*np.tan(t)),Q2=v(-p),I=v(I),mu=v(m),
              sign_moment2=v(ss*r*r),err=float(np.max(abs(w0-wref))),
              minD=float(np.min(((1+g2)/H)**2)),
              sign_center=v(rxyz*ss[:,None]),work_center=(np.sum(rxyz*w0[:,None],0)/w0.sum()).tolist())
        need(z['err']<5.e-13,'discrete cost')
        if u!=vv:need(abs(z['Q'])<3.e-8,'charge')
        metrics['signs'][name]=z
    need(abs(metrics['signs']['pm']['Q1']-metrics['signs']['mp']['Q1'])<2.e-7,'full internal')
    return metrics,(ij,t,p,np.where(r<mid,s0,0.),np.where(r<mid,0.,s0))


def main():
    reference=json.loads(Path(__file__).with_name('observations.json').read_text())['comparisons']['belt']
    ids=[int(x) for x in sys.argv[1:]] or [64]
    need(all(x in [v[0]for v in reference]for x in ids),'choose 64, 80, 96, 128 or 160')
    for count in (24,48):
        sol=continuum(count)['signs']
        l,r=sol['pm'],sol['mp']
        need(l['mu']<0<r['mu'] and abs(l['Q'])<1e-7 and abs(r['Q'])<1e-7,'quadrature')
        need(max(abs(l[k]-r[k]) for k in ('Q1','Q2','Jz','W'))<1.e-7,'matching')
        print('quadrature',count,l['mu'],r['mu'])
    for n in ids:
        out,_=setup(n,48.)
        row=next(x for x in reference if x[0]==n)
        need(abs(out['J'][2]-row[1])<1e-7 and abs(out['max_edge']-row[2])<1e-7,'mechanics')
        for key,ref in zip(('pm','mp'),row[3:],strict=True):
            z=out['signs'][key]
            obs=[z['W'],z['Q1'],z['Q2'],z['Q'],z['mu'][2],z['err']]
            need(max(abs(x-y)for x,y in zip(obs,ref,strict=True))<2.e-7,key)
            print('PASS initial state',n,key,'W, Q1, Q2, Q3, mu_z, error',obs)
if __name__=='__main__':main()
