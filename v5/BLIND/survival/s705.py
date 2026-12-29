from pathlib import Path
import math
import json
import numpy as np


def encode(data):
    return json.dumps(data,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False)+'\n'


def polynomial(n):
    d=2*n+1
    q=2**(-3/d)*np.exp(-2j*math.pi*n/d)
    root=(1-q/2)/(1-q)
    return np.array([math.comb(d,j)*(-root)**(d-j) for j in range(d+1)])


def path(c,m):
    x=1/np.linspace(1.,2.,m+1)
    w=np.r_[0j,0j,0j,c]
    p=np.polynomial.polynomial
    B=p.polyval(x,w)
    D=-x**2*p.polyval(x,p.polyder(w))
    D2=x**4*p.polyval(x,p.polyder(w,2))-2*x*D
    rot=np.imag(np.conj(B)*D)
    speed=abs(D)**2/2
    rate=np.real(np.conj(D)*D2)
    diff=(speed[:-4]-8*speed[1:-3]+8*speed[3:-1]-speed[4:])*m/12
    return dict(gap=abs(B[-1]-B[0]),low=min(abs(B)),high=max(abs(B)),
                turns=np.sum(np.angle(B[1:]*np.conj(B[:-1])))/(2*math.pi),charge=min(rot),
                flux_error=max(abs(diff-rate[2:-2]))/max(abs(rate)))


def targets(n,m):
    c=polynomial(n)
    out=path(c,m)
    x=.75
    probe=np.polynomial.polynomial
    out['hit']=x**5*abs(probe.polyval(x,probe.polyder(c)))
    c[0]+=2*max(abs(probe.polyval(np.linspace(.5,1,501),c)))
    return dict(n=n,m=m,path=out,miss=path(c,m))


def bump(x):
    return np.exp(1-1/(1-x*x))


def shape(j,m):
    x=(np.arange(m)+.5)*2/m-1
    b=bump(x)
    if j<4:
        l=.02
        mid=.25+.1*j
        # Integral of bump from -1 to each midpoint by cubic quadrature.
        nodes,weights=np.polynomial.legendre.leggauss(6)
        cell=lambda a,h: h/2*(bump(a[:,None]+h/2*(1+nodes))@weights)
        left=x-1/m
        total=cell(left,2/m)
        th=2*math.pi*(np.cumsum(total)-total+cell(left,1/m))/sum(total)
        p=.01*(np.exp(1j*th)-1)
        v=.01*1j*np.exp(1j*th)*2*math.pi*b/(l*sum(total))
        return np.r_[mid+l*(x-1),mid+l*(x+1)],np.r_[p,-p[::-1]],np.r_[v,v[::-1]],np.full(2*m,2*l/m)
    l=1.e-6
    mid=j//4+(j%4-1.5)*10*l
    b1=-2*x*b/(1-x*x)**2
    return (np.r_[mid+l*(x-2),mid+l*(2*x+2)],l**(1/3)*np.r_[b,-.5*b],
            l**(-2/3)*np.r_[b1,-.25*b1],np.r_[np.full(m,2*l/m),np.full(m,4*l/m)])


def coeff(j,m):
    r,f,v,h=shape(j,m)
    u=abs(f)**2
    w=abs(v)**2
    c=[-8*f*np.real(f.conj()*v),8*f*(u-2*w),-32*u*v,96*u*f]
    power=np.array([(-r)**k for k in range(19)])
    vals=np.array([power@(h*q) for q in c])
    coeffs=np.array([sum(math.comb(k+2,i+2)*vals[i,k-i] for i in range(min(k,3)+1))
                     for k in range(19)],complex)
    exact=4*(h@(u*v))
    err=abs(coeffs[0]-exact)
    if j>=4:
        check=np.zeros(19)
        for k in range(1,19):
            check[k]=-16*math.comb(k+2,3)*(h@(f*w*power[k-1]))
            if k>=3:
                check[k]+=128/3*math.comb(k+2,5)*(h@(f**3*power[k-3]))
        err=max(err,max(abs(coeffs-check)/(1+abs(check))))
        coeffs[0]=0
    else:
        err=max(err,abs(exact+.01**3*16j*math.pi))
    return coeffs,4*math.pi*(h @ w),err,c,r,h


def realize(m,refine=False):
    data=[coeff(j,m) for j in range(16)]
    A=np.array([t[0] for t in data]).T
    E=sum(t[1] for t in data)
    ids=np.array([0,1,4,5,8,9,12,13])
    basis=np.tile(np.array([1,1j,-1,-1j]),4)
    def re(x):
        return np.concatenate([x.real,x.imag])
    def solve(goal,columns):
        x=np.zeros(8)
        for _ in range(10):
            directions=basis.copy()
            directions[ids]*=np.exp(1j*x)
            J=re(columns[:,ids]*(1j*directions[ids]))
            x-=np.linalg.solve(J,re(columns @ directions-goal))
        directions=basis.copy()
        directions[ids]*=np.exp(1j*x)
        return directions,np.linalg.cond(J),x
    rows=[]
    for T in (64.,128.):
        poly=polynomial(1)
        goal=poly*T**(np.arange(4)-3)
        columns=A[:4]
        if refine:
            x=np.array([.5,.625,.875,1.])
            V=x[:,None]**np.arange(19)
            remainder=V[:,4:]@(A[4:]*T**(-np.arange(4,19)[:,None]))
            columns=columns+np.linalg.solve(V[:,:4],remainder)*T**np.arange(4)[:,None]
        w,cond,angles=solve(goal,columns)
        c=(A @ w)*T**(3-np.arange(19))
        q=path(c,1024)
        if refine:
            q["fit"]=max(abs(V @ c-V[:,:4]@poly))
        control=goal.copy()
        control[0]+=2/T**3
        v,_,other=solve(control,columns)
        miss=path((A @ v)*T**(3-np.arange(19)),1024)
        err=0
        for sigma in [1.,1.5,2.]:
            raw=0j
            for z,t in zip(w,data):
                g,r,h=t[3:]
                raw+=z*sum(h@(u/(T*sigma+r)**(k+3)) for k,u in enumerate(g))
            val=np.polynomial.polynomial.polyval(1/sigma,c)/sigma**3
            err=max(err,abs(raw*T**6-val))
        rows.append(dict(T=T,path=q,miss=miss,shift=max(abs(angles-other)),
                         angles=angles.tolist(),cond=cond,direct=err,defect=max(abs(c[:4]-poly))))
    return dict(m=m,E=E,err=max(t[2] for t in data),rows=rows)


def compute():
    return dict(targets=[targets(n,m) for n in (1,2,3) for m in (512,1024)],
                realized=[realize(m) for m in (256,512)],refined=[realize(m,True) for m in (256,512)])
