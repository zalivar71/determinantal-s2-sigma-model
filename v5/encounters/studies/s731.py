import json
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre

p=Path(__file__).resolve().parents[1]
def encode(x):
    return json.dumps(x,sort_keys=True,allow_nan=False,indent=2,default=float)+'\n'

def bump(t):
    x=2*t-1
    d=np.maximum(1-x*x,1e-14)
    v=np.exp(1-1/d)
    a=-4*x/d**2
    return v,a*v,(a*a-8*(1+3*x*x)/d**3)*v

def source(t):
    f,g,h=bump(t-2)
    return (-f*f*h-4*f*g*g,6*f*f*g,-2*f**3)

def history(u,x,w):
    lo=np.maximum(-u,2.)
    v=lo[:,None]+(3-lo[:,None])*x
    r=(v-u[:,None])/2
    weights=(3-lo[:,None])*w*.25
    h=hp=hpp=0.
    for j,(s,y) in enumerate(zip(source(v),source(lo)),4):
        h=h+np.sum(weights*s*2*(r**(1-j)-v**(1-j))/(j-1),axis=1)
        hp=hp+np.sum(weights*s/r**j,axis=1)
        hpp=hpp+np.sum(weights*s*.5*j/r**(j+1),axis=1)+.25*(u<-2)*y/lo**j
    return (h,hp,hpp)

def wave(f,r,ingoing):
    a,b,c=f
    if ingoing:
        return (a/(2*r*r),b/r-a/(2*r*r),a/(2*r**3),
                b/(2*r*r)-a/(2*r**3),c/r-b/r**2+a/(2*r**3))
    return (b/r+a/(2*r*r),-a/(2*r*r),c/r+b/r**2+a/(2*r**3),
            -b/(2*r*r)-a/(2*r**3),a/(2*r**3))

def variation(phi,psi,r):
    a,b,c,d,e=phi
    l,m,n,o,q=psi
    return -r*(b*b*n+2*b*m*c+2*(l*b+a*m)*d+2*a*b*o+a*a*q+2*a*l*e)

def cut(b,stop,x,w):
    u=np.r_[-3+x,-2+(stop+2)*x]
    du=np.r_[w,(stop+2)*w]
    h,hp,hpp=history(u,x,w)
    r=(b+x-u[:,None])/2
    B,Bp,Bpp=bump(x)
    phi=wave((B,Bp,Bpp),r,True)
    psi=wave((h[:,None],hp[:,None],hpp[:,None]),r,False)
    def direct(a,m):
        return du @ (variation(tuple(m*k for k in phi),tuple(a*k for k in psi),r) @ w)
    q=history(np.array([stop]),x,w)[1][0]
    R=(b+x-stop)/2
    ell=w @ ((Bp/R-B/(2*R**2))**2)
    term=-ell*q
    rest=-.5*(du*h) @ ((Bp**2/r**4-2*B**2/r**6) @ w)
    return dict(stop=stop,edge=term,rest=rest,K=term+rest,
                direct=[direct(a,m) for a,m in [(1,1),(-1,1),(1,-1),(0,1),(1,0)]])

def late(b,K,x,w):
    u=np.r_[2+x,2.1]
    r=(b+2+x-u[:,None])/2
    A,G,H=bump(u[:,None]-2)
    phi=wave((-A,-G,-H),r,False)
    psi=wave((K,0.,0.),r,True)
    raw=variation(phi,psi,r) @ w
    rr=-.25*K*(((2*A*H+4*G**2)/r**4+12*A*G/r**5+6*A**2/r**6) @ w)
    moment=-.5*K*(w @ ((G**2/r**4-2*A**2/r**6) @ w)[:-1])
    return dict(test=raw[-1],formula=rr[-1],curvature=H[-1,0],
                response=w @ raw[:-1],integral=moment,
                miss=np.max(np.abs(raw-rr))/np.max(np.abs(rr)),
                added=np.max(np.abs(np.diff(-A[:,0]+K)-np.diff(-A[:,0]))))

def algebra(K):
    # Sparse polynomials in lambda and mu. Cartesian angle jets t,r,tt,tr,rr.
    def add(*vs):
        out={}
        for v in vs:
            for k,x in v.items():out[k]=out.get(k,0.)+x
        return out
    def times(*vs):
        out={(0,0):1.}
        for v in vs:
            tmp={}
            for (i,j),x in out.items():
                for (h,k),y in v.items():
                    if i+j+h+k<=7:
                        v0=(i+h,j+k)
                        tmp[v0]=tmp.get(v0,0.)+x*y
            out=tmp
        return out
    def sc(a,v):return {k:a*x for k,x in v.items()}
    def calc(y):
        a,b,c,d,e=y
        X=add(times(b,b),sc(-1,times(a,a)))
        Q=sc(-.75,add(times(a,a,c),sc(-2,times(a,b,d)),times(b,b,e)))
        return times(Q,add({(0,0):1.},sc(-1,X),times(X,X))).get((5,2),0.)
    out=[]
    for i in range(1,5):
        x=np.sin(np.arange(5)+i)/2
        y=[{(1,0):a} for a in x]
        for j in range(5):
            for m in range(4): y[j][3-m,m]=np.cos(j+m+i)/3
            y[j][3,2]=np.sin(j-i)/4
        low=calc(y)
        r=3.
        offset=[0,-K/r**2,0,0,2*K/r**3]
        for j in range(5):y[j][3,2]+=offset[j]
        a,b,c,d,e=x
        exact=-r/4*((-2*a*d+2*b*e)*offset[1]+b*b*offset[4])
        out.append([calc(y)-low,exact,low])
    nodes=np.arange(-3,5,dtype=float)
    inv=np.linalg.inv(np.vander(nodes,increasing=True))
    a,b=nodes[:,None],nodes
    interp=[]
    for eps in (.5,.25,.125):
        l,m=a*eps,b*eps
        val=l**5*m**2+.25*l**7*m**2+2*m**3+l**3*m**2
        # Degree nine cannot alias (5,2) on this tensor grid. Add degree eleven too.
        val+=.125*l**9
        val+=.5*l**8*m
        val+=.5*l**5*m**4+.001*l**9*m**2
        interp.append((inv[5] @ val @ inv[2])/eps**7)
    return dict(sources=out,interp=interp)

def compute():
    samples=[]
    for n in (64,112,176):
        x,w=roots_legendre(n)
        x,w=(x+1)/2,w/2
        f,g,_=bump(x)
        hp=history(np.array([2.]),x,w)[1][0]
        hp2=.25*w @ (-2*f*g*g/(x/2)**4+4*f**3/(3*(x/2)**6))
        rows=[]
        for b in (12,24,48):
            full=cut(b,2.,x,w)
            rows.append(dict(b=b,full=full,early=cut(b,1.9,x,w),
                             late=late(b,full['K'],x,w)))
        samples.append(dict(n=n,hp=hp,hp2=hp2,limit=-4*hp*(w @ (g*g)),rows=rows))
    return dict(samples=samples,algebra=algebra(samples[-1]['rows'][0]['full']['K']))
