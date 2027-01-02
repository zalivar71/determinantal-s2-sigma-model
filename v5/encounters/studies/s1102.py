from pathlib import Path
import math as m
import json
import numpy as np

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'
def layer(x0,width,target,sign,a,N):
    b=m.sqrt(1-a*a)
    x=np.linspace(0,width,N+1)
    def step(z):
        u=np.clip(z/.018,-.999,.999)
        return (1+np.tanh(2*u/(1-u*u)))/2
    def integ(f):
        return np.r_[0,np.cumsum(f[1:]+f[:-1])]*(width/(2*N))
    def profile(h):
        c=a*(1+h)/(2*b)
        plus,minus=c+m.sqrt(c*c+h),c-m.sqrt(c*c+h)
        mid=.018-.964*minus/(plus-minus)
        z=x/width
        f=plus*step(z-.018)+(minus-plus)*step(z-mid)-minus*step(z-.982)
        r=(b*f*f-a*f)/(b+a*f)
        return sign*f,r,integ(r)
    low,high=0.,2*target/width
    for _ in range(43):
        h=(low+high)/2
        f,r,R=profile(h)
        if R[-1]>target: high=h
        else: low=h
    err=max(abs(integ(f)[-1]),abs(R[-1]-target),
            abs(integ(f*f/(b+sign*a*f))[-1]-target*b))
    if sign>0: R=R[-1]-R
    return x+x0,f,r,R,err

a=.6
b=.8
tau=m.tau

def acc(z,f):
    return np.r_[0,np.cumsum((f[:-1]+f[1:])*np.diff(z)/2)]

def inverse(N):
    x,f,r,R,er=layer(0,5,1,1,a,N)
    z,g,l,L,el=layer(14,4,6,-1,a,N)
    A=acc(x,f)
    B=acc(z,g)
    C=acc(x,f*f/(b+a*f))
    E=acc(z,g*g/(b-a*g))
    Z=b*z+E-a*B
    def K(t):
        return np.interp(t,Z,E)
    i,j=np.meshgrid(np.linspace(0,N,41,dtype=int),np.linspace(0,N,33,dtype=int))
    y=z[j]+R[i]
    Ey=np.interp(y,z,E)
    By=np.interp(y,z,B)
    D=C[i]+E[j]-Ey
    phi=A[i]+B[j]-By
    Y=b*y+Ey-a*By
    def solve(D,Q,Y):
        return D-K(Y+D-Q)+K(Y)
    Q=C[-1]+a*phi
    nominal=solve(D,Q,Y)
    off=solve(D+.013,Q-.017,Y+.003)
    return [max(er,el),1-r.max()*l.max(),np.max(abs(nominal-C[i])),
            np.max(abs(off-nominal)),np.min(np.diff(E)/np.diff(Z)),
            np.max(np.diff(E)/np.diff(Z)),np.max(abs(nominal-D))]

def shifted():
    N=2048
    x,f,r,R,e=layer(-80,64,5,1,a,N)
    z,g,l,L,h=layer(300,4,8,-1,a,N)
    ed=g*g/(b-a*g)
    y=np.linspace(299,310,11*N+1)
    diff=np.interp(y-5,z,ed)-np.interp(y,z,ed)
    return [1-r.max()*l.max(),acc(y,np.maximum(diff,0))[-1],
            -acc(y,np.minimum(diff,0))[-1],abs(acc(y,diff)[-1])]

def hidden():
    m0=.25
    d=(tau*a-m0)/b
    P=2*m0/b
    N=4096
    z=np.linspace(-1,1,N+1)
    base=np.exp(-1/np.maximum(1-z*z,1e-4))
    bump=base/acc(z,base)[-1]
    def prepare(sign):
        low,high=40.,1000.
        for _ in range(50):
            w=(low+high)/2
            f=sign*tau*bump/w
            mass=acc(z*w,f*f/(b+a*f))[-1]
            if mass>m0: low=w
            else: high=w
        return w,abs(mass-m0),np.max((b*f*f-a*f)/(b+a*f)),acc(z*w,f)[-1]
    p1,p2=prepare(1),prepare(-1)
    k=5*(p1[0]+p2[0]+2)
    Y=8*k
    S=4*Y
    B2=S+Y+1
    B1=B2+d
    y=B1+P
    c=(y-2*Y)/2
    t2=(y+2*Y)/(2*b)
    t1=(S/2-k)/b
    left=layer(S,Y,2*Y,-1,a,N)
    right=layer(B2+d/4,d/2,m0/b,-1,a,N)
    err=[p1[1],p2[1],abs(p1[3]-tau),abs(p2[3]+tau),left[4],right[4]]
    # Around B1 only, subtract the constant 2bY from both cumulative records.
    z,g=right[:2]
    C=acc(z,g*g/(b-a*g))
    B=acc(z,g)
    zz=b*z+C-a*B
    recover=[]
    for alpha,beta,signal,angle in [(m0/b,B1,0.,0.),(0.,B2,m0,p1[3])]:
        l=2*Y+np.interp(beta,z,C+a*B)/b
        r=(2*m0-signal+a*angle)/b
        D=signal+np.interp(beta,z,C)-C[-1]
        arg=b*y+C[-1]+D-2*m0-a*angle
        recovered=D+C[-1]-np.interp(arg,zz,C)
        recover.append(recovered)
        err.extend([abs(c-b*t2-alpha+l),abs(y-beta-r),abs(D),
                    abs(m.sin(angle)),abs(recovered-signal)])
    return [max(err),1-max(p1[2],p2[2])*max(left[2].max(),right[2].max()),
            min(c-k,S/2-2*k-c-1,t2-t1),abs(recover[0]),recover[1]/(2*m0)]

def compute_data():
    results=dict(inverse=inverse(2048),shifted=shifted(),hidden=hidden())
    return {k:[round(float(y),9) for y in x] for k,x in results.items()}

replay_data = compute_data
