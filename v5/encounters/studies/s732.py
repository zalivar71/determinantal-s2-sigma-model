import json
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre

p=Path(__file__).resolve().parents[1]
def encode(x):
    return json.dumps(x,sort_keys=True,allow_nan=False,indent=2,default=float)+'\n'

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

from numpy.polynomial import legendre as leg
from math import pi

def bump(t,skew=0,scale=1):
    x=2*t-1
    d=np.maximum(1-x*x,1e-14)
    v=scale*np.exp(1-1/d)
    a=-4*x/d**2
    z=1-skew*x
    return (v*z,v*(a*z-2*skew),v*((a*a-8*(1+3*x*x)/d**3)*z-4*skew*a))

def sources(args):
    f,g,h=args
    return (-f*f*h-4*f*g*g,6*f*f*g,-2*f**3)

def history(u,x,w,origin,shape):
    lo=np.maximum(-u,origin)
    length=origin+1-lo
    v=lo[:,None]+length[:,None]*x
    r=(v-u[:,None])/2
    weights=length[:,None]*w*.25
    h=hp=hpp=0.
    for j,(s,y) in enumerate(zip(sources(shape(v-origin)),sources(shape(lo-origin))),4):
        h=h+np.sum(weights*s*2*(r**(1-j)-v**(1-j))/(j-1),axis=1)
        hp=hp+np.sum(weights*s/r**j,axis=1)
        hpp=hpp+np.sum(weights*s*.5*j/r**(j+1),axis=1)+.25*(u<-origin)*y/lo**j
    return h,hp,hpp

def run(n,skew):
    nodes,weights=roots_legendre(n)
    x,w=(nodes+1)/2,weights/2
    pre=leg.legvander(nodes,n-1)
    def spectral(y):
        coeff=(np.arange(n)*2+1)*(pre.T @ (w*y))
        return leg.legval(nodes,leg.legint(coeff,lbnd=-1,scl=.5)),leg.legval(nodes,leg.legder(coeff,scl=2))
    E=w @ (bump(x)[1]**2)
    scale=np.sqrt(E/(w @ (bump(x,skew)[1]**2)))
    shape=lambda x:bump(x,skew,scale)
    f,g,m=shape(x)
    u=2+x
    def tail(R):
        return w @ (f*g*g/(3*R**3)-2*f**3/(15*R**5))
    J=tail((3-u)/2)
    ha,hp,_=(float(t[0]) for t in history(np.array([2.]),x,w,2,shape))
    def jdata(v):
        r=(v[None,:]-u[:,None])/2
        return J-w @ ((f*g*g)[:,None]/(3*r**3)-2*(f**3)[:,None]/(15*r**5)),w @ (.5*(f*g*g)[:,None]/r**4-(f**3)[:,None]/(3*r**6))
    v=3+x/(1-x)
    Jdirect=(w/(1-x)**2) @ jdata(v)[1]
    htest=tail(u)-tail((u-2)/2)
    early=np.r_[-3+x,-2+4*x]
    we=np.r_[w,4*w]
    h,h1,h2=history(early,x,w,2,shape)
    B,B1,B2=bump(x)
    def case(b):
        v=b+x
        r=(v-early[:,None])/2
        kp=we @ variation(wave((B,B1,B2),r,True),wave((h[:,None],h1[:,None],h2[:,None]),r,False),r)
        K=w @ kp
        k,kpp=spectral(kp)
        cost=4*pi*(w @ kp**2)
        r=(v-u[:,None])/2
        F=wave((-f[:,None],-g[:,None],-m[:,None]),r,False)
        G=wave((B,B1,B2),r,True)
        M21,M12=variation(F,G,r),variation(G,F,r)
        jp=jdata(v)[1]
        db=8*pi*((w*B1) @ (jp+w @ (M21+M12)))
        solo=history(u,x,w,b,bump)[1]
        da=-8*pi*((w*g) @ (solo+(M21+M12) @ w))
        lp=((g*g)[:,None]*(-r**(-3))+(f*f)[:,None]*r**(-5))
        pp=-2*(g*g)[:,None]/r**5+6*(f*f)[:,None]/r**7
        qpu=-B*B1**2/r**5+B**3/r**7
        byparts=-8*pi*((w*B1) @ jp+w @ ((-.5*lp*B1**2+.25*pp*B**2-f[:,None]*qpu) @ w))
        edge=-8*pi*((w*kp) @ jp)
        z=variation(F,wave((k,kp,kpp),r,True),r) @ w
        # Integrate the remaining constant K from b+1 to infinity.
        far=b+1+x/(1-x)
        R=(far-u[:,None])/2
        ff=wave((-f[:,None],-g[:,None],-m[:,None]),R,False)
        z+=variation(ff,wave((K,0.,0.),R,True),R) @ (w/(1-x)**2)
        response=-8*pi*((w*g) @ z)
        T=b+4
        v0=2*T-3
        vtail=v0+x/(1-x)
        weight=w/(1-x)**2
        js,js1=jdata(vtail)
        j0=float(jdata(np.array([v0]))[0][0])
        hB=history(np.array([2.,3.]),x,w,b,bump)[0]
        def late(h0,off):
            incoming=2*pi*h0*h0/(T-2)
            outgoing=4*pi*(weight @ (js1**2))+2*pi*(j0+off)**2/(T-3)
            raw=4*pi*(weight @ ((h0/(vtail-2))**2-(js1-(js+off)/(vtail-3))**2))
            # The leading edge u=2 starts at v0+1.
            raw-=4*pi*h0*h0*(1/(v0-2)-1/(v0-1))
            return [incoming,outgoing,incoming-outgoing,raw]
        joint=late(ha+hB[0],hB[1]+w @ ((M21+M12) @ w))
        alone=late(ha,0.)
        tailK=4*pi*K*(ha/(T-2)-j0/(T-3))
        add=4*pi*K*(j0/(T-3)-ha/(T-2))
        return dict(b=b,K=K,cost=cost,price=tailK,stored=add,path=edge,profile=response,
                    A=da,B=db,parts=byparts,joint=joint,alone=alone,
                    ratios=[da*b**3/(-32*pi*E*E),
                            edge*b**6/(256*pi*hp*E*(w @ (f*g*g))),
                            cost*b**4/(64*pi*hp**2*(w @ B1**4))])
    return dict(n=n,skew=skew,energy=4*pi*(w @ g**2),front=[ha,htest],back=[J,Jdirect],
                rows=[case(b) for b in (12,24,48)])

def split(n):
    x,w=roots_legendre(n)
    x,w=(x+1)/2,w/2
    eb=w @ (bump(x)[1]**2)
    shapes=[]
    states=[]
    for sign in [1,-1]:
        hp=hp2=total=ea=0.
        hs=[]
        for start,width,amp in [(2.,.25,.5),(2.25,.75,sign)]:
            v=start+width*x
            r=(v-2)/2
            f,g,h=[amp*t/width**i for i,t in enumerate(bump(x))]
            hp+=width*.25*(w @ sum(t/r**i for i,t in enumerate(sources((f,g,h)),4)))
            hp2+=width*.25*(w @ (-2*f*g*g/r**4+4*f**3/(3*r**6)))
            total+=width*(w @ (f*g*g))
            ea+=width*(w @ (g*g))
            t,l=.01*g/v,.01*(g/v-f/v**2)
            R=np.sqrt(1+l*l-t*t)
            hs.extend([(1+l*l)/R-1,-t*l/R,l*l/R+1-R,1-R])
        states.append(np.array(hs))
        shapes.append(dict(sign=sign,hp=hp,hp2=hp2,I=total,
                           direct=-32*pi*ea*eb,path=256*pi*hp*total*eb))
    return dict(n=n,shapes=shapes,error=np.max(np.abs(states[1]-states[0])))

def compute():
    ns=(64,112,176)
    return dict(samples=[run(n,k) for k in (0.,.8) for n in ns],split=[split(n) for n in ns])
