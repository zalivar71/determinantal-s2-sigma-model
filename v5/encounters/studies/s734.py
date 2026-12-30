from pathlib import Path
import json
import numpy as np
from scipy.special import roots_legendre

p=Path(__file__).resolve().parents[1]
def encode(x):
    return json.dumps(x,indent=2,sort_keys=True,allow_nan=False,default=float)+'\n'

def sample(a,n):
    b=np.sqrt(1-a*a)
    r=1/128
    nodes,weights=roots_legendre(n)
    def pulse(x):
        return .1*x*np.exp(1-1/np.maximum(1-x*x,1e-8))
    def primitive(s,end=1.):
        x=(end+s)/2+(end-s)/2*nodes
        f=pulse(x)
        c=np.sqrt(1-(a+f)**2)
        return np.array([f,c-b,.5*(f*f+(c-b)**2)]) @ weights*((end-s)*r/2)
    full=primitive(-1.)
    full[0]=0.
    Q=full[2]/2
    delta=full[1]
    h=pulse(nodes)/2
    half=weights @ (h*h+(np.sqrt(1-(a+h)**2)-b)**2)*r/4
    def wave(x,minus):
        # choose centre s.t. the minus train has zero primitives in the middle gap
        cell=int(np.floor(x)) if minus else int(np.floor(x+.5))
        s=(x-cell-(.5 if minus else 0))/r
        if s<=-1: return a,cell*full
        if s>=1: return a,(cell+1)*full
        return a+pulse(s),cell*full+primitive(-1.,s)
    def fields(pp,pm):
        cp,cm=np.sqrt(1-pp*pp),np.sqrt(1-pm*pm)
        ys,yt=(cp+cm)/2,(cp-cm)/2
        ty=(pp-pm)/(2*ys)
        tt=(pp+pm)/2-yt*ty
        d=np.sqrt(1+ty*ty-tt*tt)
        w=(1+ty*ty-a*tt)/d-b
        j=-ty*(tt-a)/d
        return ys,tt,ty,d,w,j
    def state(s,t):
        pp,P=wave(s+t,False)
        pm,D=wave(s-t,True)
        y=b*s+(P[1]+D[1])/2
        theta=a*t+(P[0]-D[0])/2
        return y,(P[2]+D[2])/2,theta,fields(pp,pm)
    def read(y,t):
        s=y/b
        for _ in range(10):
            actual,rank,_,f=state(s,t)
            if abs(y-actual)<2e-15: break
            s+=(y-actual)/f[0]
        if abs(actual-y)>1e-12: raise ValueError('coordinate inversion')
        return rank
    # compare the central pulse at physical y, using the single-pulse Y as parameter
    err=0.
    for s in np.r_[np.linspace(-.37,.37,61),r*nodes]:
        pp,P=wave(s,False)
        y=b*s+P[1]/2
        fy=(pp-a)/(b+np.sqrt(1-pp*pp))
        for t in (0.,1.,2.):
            pos,rank,theta,(_,tt,ty,d,w,j)=state(s,t)
            theta2=a*t+P[0]/2
            q2=(a+b*fy)/(b-a*fy)
            err=max(err,abs(y-pos),abs(theta-theta2),abs(q2-tt/d),
                    abs(ty-fy),abs(j+b*w),abs(rank-P[2]/2)/Q)
    # overlap check: independent u,v versus the differential of M
    f=pulse(nodes)
    pp,pm=a+f[:,None],a+f[None,:]
    ys,tt,ty,d,w,j=fields(pp,pm)
    cp,cm=np.sqrt(1-pp**2),np.sqrt(1-pm**2)
    kp,km=1-a*pp-b*cp,1-a*pm-b*cm
    laws=max(np.max(abs(w*ys-(kp+km)/2)),np.max(abs(j*ys-(cp*km-cm*kp)/2)),
             np.max(abs(d-ys*(1+ty**2))))
    # time integral at y=0. One plus split at period boundary, minus at half period.
    # Integrate in pulse argument with the positive absolute Jacobian dt/ds.
    def flux(left):
        h=a+f
        ys,tt,ty,d,w,j=fields(h,a) if left else fields(a,h)
        return r*(weights @ (j*ys/b))
    left,right=flux(True),flux(False)
    R=3*b/8
    times=np.unique(np.r_[np.linspace(0,1,129),
         (np.arange(1,8)[:,None]+np.linspace(-.15,.15,19)[None,:]).ravel()/8])
    vals=np.array([[state(-.25-r,t)[1],state(.25+r,t)[1],read(-R,t),read(R,t)]
                   for t in times])/Q
    past=state(-1.,1.)[0]
    slope=f/(b+np.sqrt(1-(a+f)**2))
    w_single=slope**2/(b-a*slope)
    dt=(b+np.sqrt(1-(a+f)**2))/(2*b)
    single_direct=r*(weights @ (-b*w_single*dt))/Q
    # M for the single train gains one positive pulse in a period
    return dict(a=a,n=n,Q=Q,length=-b*delta/2,ratio=Q/half,
                narrow=R/b,wide=5/8,r=r,snapshot=err,defect=laws,
                min_d=d.min(),c_error=np.max(abs(cp-b))/b,
                left=left/Q,right=right/Q,through=(left+right)/Q,
                balance=(read(0,0)-read(0,1))/Q,
                single=-1.,single_direct=single_direct,
                lower=vals[:,0].max(),upper=vals[:,1].min(),
                stay=vals[:,3].min()-vals[:,2].max(),split_position=past/b)

def compute():
    return [sample(a,n) for a in (.6,.8) for n in (48,80,120)]
