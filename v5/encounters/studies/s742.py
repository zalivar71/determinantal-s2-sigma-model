from pathlib import Path
import math as m
import json
import numpy as np
from scipy.special import roots_legendre,expit
from scipy.optimize import brentq

p=Path(__file__).resolve().parents[1]
def encode(x):
    return json.dumps(x,indent=2,sort_keys=True,allow_nan=False,default=float)+'\n'

beta=1.e-3
gamma=1.e-5
def step(x):
    z=np.clip(x,1e-14,1-1e-14)
    return expit(1/(1-z)-1/z)

def sample(n,nu):
    nodes,weights=roots_legendre(n)
    def quad(fn,l,r):
        return (r-l)/2*(weights @ fn((r+l)/2+(r-l)/2*nodes))
    def solve(fn,l,r): return brentq(fn,l,r,xtol=1.e-15)
    off=nu**2-quad(lambda u:2*u*step(u/nu),0,nu)
    p0=quad(lambda u:(2*u*step(u/nu))**2,0,nu)-4*nu**3/3
    def P(u): return p0+4*u**3/3
    def da(u):
        return 2*u*step(u/nu)*(1-step((u*u-off-1.2)/.1))
    cuts=[0,nu,m.sqrt(1.2+off),m.sqrt(1.3+off)]
    def total(scale,h):
        return 2*sum(quad(lambda u:(scale*h*da(u*scale))**2,l/scale,r/scale)
                     for l,r in zip(cuts,cuts[1:]))
    EA=total(1,1)
    fake=total(4,.5)
    def ramp(b):
        return quad(lambda u:step((u-.75)/nu),.75,b)
    def B(b):
        extra=0 if b<=.75 else (ramp(b) if b<.75+nu else b-.75-nu/2)
        return b*b-off+20*extra
    def slope(b): return 2*b+20*step((b-.75)/nu)
    def Q(b):
        if b<=.75: return P(b)
        end=min(.75+nu,b)
        return P(.75)+quad(lambda v:slope(v)**2,.75,end)+(
            4*(b**3-end**3)/3+40*(b*b-end*end)+400*(b-end))
    threshold=solve(lambda b:B(b)-1,.75,.78)
    def saddle(lam,first=False):
        b=solve(lambda b: 2*m.sqrt(max(0,1-B(b)+off))-lam*slope(b),.6,threshold)
        u=lam*slope(b)/2
        a=(0 if first else 6)+lam*u
        pa=(0 if first else EA)+P(u)/lam
        qb=Q(b)
        return a,b,u,pa,qb
    def mu(lam):
        a,b,u,pa,qb=saddle(lam)
        return qb-pa
    root=solve(mu,.01,.5)
    def measure(lam,first=False):
        a,b,u,pa,qb=saddle(lam,first)
        left=0 if first else 6
        M=qb-pa
        def tx(Y,E):
            k=(beta*m.exp(1-1/(1-Y**2)))**2
            # At Y != 0 the saddle level is different. Re-solve both slopes.
            ratio=beta/m.sqrt(k)
            end=solve(lambda x:B(x)-ratio,.75,.78)
            bb=solve(lambda x:2*m.sqrt(max(0,ratio-B(x)+off))-lam*slope(x),.6,end)
            aa=left+lam**2*slope(bb)/2
            r=aa+k*Q(bb)
            s=bb+k*(P((aa-left)/lam)/lam+E)
            return (s+r)/2,(s-r)/2
        before=0 if first else EA
        t,x=tx(0,before)
        bare=tx(0,0)
        tar=tx(0,0 if first else fake)
        dy=.002
        curv=2*((tx(dy,before)[0]-tx(dy,0)[0])-(t-bare[0]))/dy**2
        def direct(dx,Y=0.,dt=0.):
            L=beta*m.exp(1-1/(1-Y*Y))
            r=t+dt-x-dx
            s=t+dt+x+dx
            bb=s
            for _ in range(6):
                aa=r-L**2*Q(bb)
                z=(aa-left)/lam
                Pnow=before+P(z)/lam
                bb=s-L**2*Pnow
            w=(L*2*z/lam)**2
            v=(L*slope(bb))**2
            return L*(z*z-off+B(bb)),Q(bb)-Pnow,(w+v+2*w*v)/(1-w*v)
        angle,coord,e=direct(0)
        h=nu*.001
        xx=(direct(h)[0]+direct(-h)[0]-2*angle)/h**2
        yy=2*(direct(0,dy)[0]-angle)/dy**2
        Tjump=[direct(0,0,k*h)[0]-beta for k in (-1,1)]
        def inverse(target):
            b0=4*gamma*beta**2/e
            return solve(lambda d:direct(d)[1]-target,-b0,b0)
        lo,hi=inverse(M-gamma),inverse(M+gamma)
        val=quad(lambda points:np.array([direct(z)[2] for z in points]),lo,hi)
        work=beta**2*(direct(hi)[1]-direct(lo)[1])
        result=dict(a=a,b=b,u=u,t=t,x=x,P=pa,Q=qb,mu=M,read=coord,
                    angle=angle,xx=xx,yy=yy,temporal=Tjump,delay=[t-bare[0],x-bare[1]],
                    delay_curv=curv,fake=max(abs(t-tar[0]),abs(x-tar[1])),
                    rank_work=work,density_work=val,width=hi-lo)
        if not first:
            # Backward cone at t=2.9, with transmitted B and still separate C.
            smax=t+x
            rmax=t-x
            bmax=smax-beta**2*EA
            amax=(rmax-6)/lam
            result['cut']=[5.8-smax,B(bmax),amax*amax-off]
            # Read shift from a prescribed front point B=.25 in the cut.
            bc=solve(lambda xx:B(xx)-.25,.25,.7)
            xc=bc+beta**2*EA-2.9
            result['prediction']=[bare[j]+(2.9+xc-bc)/2 for j in (0,1)]
        return result
    first=measure(1,True)
    cases=[]
    for lam in (.01,root-1.e-4,root,root+1.e-4,.5):
        d=measure(lam)
        M=d['mu']
        def overlap(l,r,shift=0):
            return max(0.,min(r,gamma,M+gamma-shift)-max(l,-gamma,M-gamma-shift))/(2*gamma)
        bands=[(-EA-10,-EA),(-EA,0),(0,100)]
        d.update(lam=lam,common=[overlap(l,h) for l,h in bands],
            split=sum(overlap(-100,100,j*5*gamma) for j in (-1,1))/2,
            contact=[d['t']-first['t']-abs(d['x']-first['x']),d['t']-first['t']])
        cases.append(d)
    return dict(n=n,nu=nu,EA=EA,substitute=fake,first=first,cases=cases,root=root)

def compute():
    return [sample(n,nu) for nu in (.001,.0005) for n in (32,64,96)]
