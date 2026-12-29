from pathlib import Path
import math
import json
import numpy as np


def encode(data):
    return json.dumps(data,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False)+'\n'


def jets():
    rng=np.random.default_rng(702)
    rows=[]
    for scale in (.02,.5,2.,5.):
        for _ in range(32):
            G=rng.normal(size=(2,3))*scale
            pi=rng.normal(size=2)*scale
            M=np.eye(2)+G @ G.T
            H=math.sqrt(np.linalg.det(M)+pi @ M @ pi)
            V=M @ pi/H
            C=M-np.outer(V,V)
            d=math.sqrt(np.linalg.det(C))
            La=d*np.linalg.inv(C)
            root=np.linalg.cholesky(La).T
            v,g=root @ V,root @ G
            e,k,r=H-1,v @ v,La.trace()-2
            S=-G.T @ pi
            T=G.T @ La @ G+(1-d)*np.eye(3)
            tr=T.trace()
            p=np.linalg.norm(S)
            z=tr+3*e-2*math.sqrt(3)*p
            area=V[0]*G[1]-V[1]*G[0]
            a=[max(0,area @ area/d-2*e*z),abs(k+d-H),abs(2*k-e-r-tr),max(0,d-np.linalg.eigvalsh(La)[1]-z),
               max(0,e-3*r-2*math.sqrt(max(0,r))-2*z-tr),
               max(0,2*tr+3*r+z-2*math.sqrt(max(0,3*k*z)))]
            frame=np.linalg.qr(rng.normal(size=(3,3)))[0]
            for rank in [1,2,3]:
                f=frame[:,:rank]
                weights=rng.uniform(size=rank)
                weights/=weights.sum()
                A=(f*weights)@f.T
                b=np.sqrt(weights)*(f.T @ S)
                omega=b/np.linalg.norm(b)
                residual=(g @ f)*np.sqrt(weights)+np.outer(v,omega)
                a.append(abs(np.sum(residual**2)-e-np.trace(A @ T)+2*np.linalg.norm(b)))
            rows.append(a)
    c=1/math.sqrt(2)
    nu=np.ones(3)/math.sqrt(3)
    h=c*nu
    q=.75*c
    return np.max(rows,axis=0).tolist(),[q-max(abs(h)),q-np.linalg.norm(h)]


def radial(dx,sign,amp,advance):
    r=np.arange(1,round(4/dx)+1,dtype=float)*dx
    vol=4*math.pi*r*r*dx
    dt=dx/4
    steps=round(.1/dt) if advance else 0
    def grad(y):
        a=np.zeros_like(y)
        a[2:-2]=(8*(y[3:-1]-y[1:-3])-(y[4:]-y[:-4]))/(12*dx)
        return a
    def field(U):
        g,pi=U
        H=np.sqrt((1+g*g)*(1+pi*pi))
        v=pi*(1+g*g)/H
        y=g*(1+pi*pi)/H
        return H,v,y
    def rhs(U):
        H,v,y=field(U)
        return np.stack((grad(v),grad(y)+2*y/r))
    g=np.zeros_like(r)
    mask=abs(r-2)<1
    g[mask]=amp*np.exp(1-1/(1-(r[mask]-2)**2))
    d=(1+np.sqrt(1+4*g*g/3))/2
    w=-sign*g*np.sqrt((2*d-1)/(3*d))
    U=np.stack((g,w/d))
    samples=[]
    for t in range(steps+1):
        gr,pi=U
        H,v,y=field(U)
        e=(gr**2+pi**2+(gr*pi)**2)/(1+H)
        # Reconstruct the map on its great circle and the original currents.
        theta=-dx*(np.cumsum(gr[::-1])[::-1]-.5*gr)
        tangent=np.stack((-np.sin(theta),np.cos(theta)))
        S=-np.sum((pi*tangent)*(gr*tangent),axis=0)
        tan=1-np.sqrt(1+np.sum((gr*tangent)**2-(v*tangent)**2,axis=0))
        tr=3*tan+gr*y
        E=e @ vol
        Q=sign*S @ vol
        J=(r*S)@vol
        L=np.abs(S)@vol
        if not t:
            du=rhs(U)
            slope=sign*(-du[0]*pi-gr*du[1])@vol
            predicted=(e*np.sqrt(3*d*(2*d-1))/(3*d-1))@vol
            init=[float(max(abs(tr))),abs(predicted-L)/E,abs(slope-2*sign*(tan/r)@vol)/E]
        samples.append([E,Q,J,L,tr @ vol,2*sign*(tan/r)@vol,max(e[r>3.5])])
        if t==steps:
            break
        k1=rhs(U)
        k2=rhs(U+.5*dt*k1)
        k3=rhs(U+.5*dt*k2)
        k4=rhs(U+dt*k3)
        U+=dt/6*(k1+2*k2+2*k3+k4)
    E,Q,J,L,tr,rate,edge=np.array(samples).T
    c=math.sqrt(3)/2
    gap=c-L[0]/E[0]
    row=dict(dx=dx,sign=sign,amp=amp,energy=E[0],initial=init,gap=gap,ratio=gap/E[0]**2)
    if advance:
        coeff=np.ones(steps+1)
        coeff[1:-1:2]=4
        coeff[2:-1:2]=2
        a=coeff*dt/3
        row.update(drift=max(abs(E-E[0]))/E[0],edge=max(edge),
                   start=L[0]/E[0],end=L[-1]/E[-1],mean=(a @ L)/(a @ E),
                   qdiff=(Q[-1]-Q[0])/E[0],qstress=(a @ rate)/E[0],
                   virial=(J[-1]-J[0])/E[0],trace=(a @ tr)/E[0],
                   B=4*(E[0]+E[-1]),Z=a@(tr+3*E-2*math.sqrt(3)*L))
    return row


def compute():
    errors,wall=jets()
    return dict(jets=errors,wall=wall,rows=[radial(dx,s,.5,True) for dx in (.01,.005) for s in (-1,1)],
                gaps=[radial(.005,1,.5**k,False) for k in range(1,5)])
