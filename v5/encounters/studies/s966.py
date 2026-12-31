from pathlib import Path
import math as m
import mpmath as mp
import json

p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def jet(sx):
    # Direct divergence of the axial current in T,X,Y. k=1 here.
    s=mp.mpf('1.5')
    delta=mp.mpf('1e-10')
    h=mp.mpf(2)/3
    dh=mp.matrix([2,-1,3])/5
    dj=mp.matrix([1,4,2])/7
    hh=mp.matrix([[0,2,1],[2,1,-1],[1,-1,0]])
    hh[2,2]=-h
    hh[0,0]=hh[1,1]+s*hh[2,2]-h
    def divergence(tt):
        jj=mp.matrix([[tt,3,2],[3,2,1],[2,1,-1]])
        def current(q,i):
            a=s+sx*q/2 if i!=2 else s
            f=delta*(h+q*dh[i])
            df=delta*(dh+q*hh[:,i])
            dt=mp.matrix([1,0,0])+delta**2*(dj+q*jj[:,i])
            w=mp.cos(f)**2
            g=mp.diag([-1-a,a,1])+df*df.T+w*dt*dt.T
            return mp.sqrt(-mp.det(g))*w*mp.lu_solve(g,dt)[i]
        return sum(mp.diff(lambda q:current(q,i),0) for i in range(3))
    zero=divergence(0)
    return float(zero/(zero-divergence(1)))

def rk(k,h,mde,n=384,initial=(0.,0.),width=1.):
    # Q=1+h*sin(pi*x)^4 on [0,1]. Endpoint coefficient equations
    # directly from (2) at the simple crossing, no integrating factor.
    def rhs(x,z,w):
        t=m.sin(m.pi*x)
        q=1+h*t**4
        qp=4*m.pi*h*t**3*m.cos(m.pi*x)
        c=qp*k*k/(4*q*(q+k*k))
        return c*(1+2*z),2*c*w-width*mde**2*q*z
    z,w=initial[0],initial[1]*2
    step=1/n
    for i in range(n):
        x=i*step
        a,b=rhs(x,z,w)
        e,f=rhs(x+step/2,z+a*step/2,w+b*step/2)
        g,j=rhs(x+step/2,z+e*step/2,w+f*step/2)
        u,v=rhs(x+step,z+g*step,w+j*step)
        z+=step*(a+2*e+2*g+u)/6
        w+=step*(b+2*f+2*j+v)/6
    return [z,w/2]

def norm(speed,eps,amp):
    # f(v)=v^3(1-v) on [0,1] as a finite-jet quadrature check.
    end=speed*eps
    def value(s):
        v=s/end
        return (end-s)*(amp*eps*v*v*(3-4*v)/end)**2
    n=512
    return end*m.fsum(value(i*end/n)*(2+2*(i%2)) for i in range(1,n))/(3*n)

def compute_data():
    with mp.workdps(48):
        d={'jets':[jet(t) for t in (0,-2,3)]}
    for i,k in enumerate((.5,1,2)):
        d['up'+str(i)]=rk(k,.75,2)
    d['down']=rk(1,-.5,2)
    d['mean']=rk(1,.75,0)
    d['flat']=rk(1,0,2)
    a=d['up1'][1]
    b=d['down'][1]
    d['two']=[rk(1,-.5,2,initial=d['up1'])[1],rk(1,.75,2,initial=d['down'])[1],
              -a/b,rk(1,-.5,2,initial=d['up1'],width=-a/b)[1]]
    d['clock']=[norm(t,e,z)/(z*e)**2 for t,e,z in [(1,.1,.125),(3,.04,.5)]]
    return d

replay_data = compute_data
