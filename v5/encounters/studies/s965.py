from pathlib import Path
import math as m
import json
import mpmath as mp
p=Path(__file__).resolve().parents[1]

def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def jet(s,st,f,b,c):
    # Direct EL in (T,X,Y). At fixed initial X the X currents vanish on the
    # whole initial patch. The volume includes sqrt(g_XX).
    s,st,f,b,c=map(mp.mpf,(s,st,f,b,c))
    def lag(t,y,v,w,ft,fy):
        h=s+st*t
        z=f+b*y+c*y*y/2
        cc=mp.cos(z)**2
        gtt=-1-h+ft*ft+cc*v*v
        gty=ft*fy+cc*v*w
        gyy=1+fy*fy+cc*w*w
        return mp.sqrt(h*(1+h))-mp.sqrt(h*(gty*gty-gtt*gyy))
    def term(a,j):
        def momentum(t,y,idx):
            args=[1+t*j,0,t*a,b+c*y]
            return mp.diff(lambda w:lag(t,y,*args[:idx],w,*args[idx+1:]),args[idx])
        sf=mp.diff(lambda z:mp.sqrt(s*(1+s))-mp.sqrt(s*(1+s-mp.cos(z)**2)*(1+b*b)),f)
        def div(i):
            return mp.diff(lambda t:momentum(t,0,i),0)+mp.diff(lambda y:momentum(0,y,i+1),0)
        return mp.matrix([div(2)-sf,div(0)])
    zero=term(0,0)
    mat=mp.matrix(2)
    mat[:,0]=term(1,0)-zero
    mat[:,1]=term(0,1)-zero
    acc=mp.lu_solve(mat,-zero)
    q=mp.diff(lambda v:lag(0,0,v,0,0,b),1)/mp.sqrt(s)
    h=1+(q*mp.sqrt(s)-lag(0,0,1,0,0,b))/mp.sqrt(s*(1+s))
    return list(map(float,[acc[0],acc[1],h,q,h-q/mp.sqrt(1+s)-mp.sqrt(s/(1+s))]))

def turn(k,d,rate):
    s=1.8/k**2
    pts=[d,d*3]
    checks=[jet(s,rate/k**2,f,0,sign*k*k*d) for f,sign in zip(pts,(1,-1))]
    a,b=[m.sin(f)**2 for f in pts]
    u,v=[(j[0]+m.sin(f)*m.cos(f))/(sign*d) for f,j,sign in zip(pts,checks,(1,-1))]
    k2=(v-u)/(b-a)
    return [k2,u-k2*a,checks[0][0],checks[0][1]-checks[1][1]]

def integral(fun,a,b,n=128):
    step=(b-a)/n
    return step*m.fsum((1 if j in (0,n) else 2+2*(j%2))*fun(a+step*j)
                       for j in range(n+1))/3

def arc(mid,r):
    # True profile P=mid-.25*cos(lambda), s=.8, k=1.5.
    lo,hi=mid-.25,mid+.25
    def rhs(v):
        c=(.8+m.sin(v)**2)*2.25*(mid-v)/(1+2.25*(v-lo)*(hi-v))
        return 2*c/(r+m.sin(v)**2)
    return integral(rhs,lo,hi,512)

def length(mid,r):
    lo,hi=mid-.25,mid+.25
    def rhs(v):
        c=(.8+m.sin(v)**2)*2.25*(mid-v)/(1+2.25*(v-lo)*(hi-v))
        return 2*c/(r+m.sin(v)**2)
    def dy(u):
        v=mid-.25*m.cos(u)
        I=integral(rhs,lo if u<=m.pi/2 else hi,v)
        return .25*m.sin(u)/m.sqrt(m.expm1(I))
    return m.pi/128*m.fsum(dy(m.pi*(j+.5)/128) for j in range(128))

def compute_data():
    d={}
    with mp.workdps(35):
        d['slope']=jet(.8,.3,.45,-.4,.7)
        for k in (1,2):
            d['turn'+str(k)]=turn(k,.15,.6)
        d['flat']=turn(2,.15,0)[3]
        for j in (1,2):
            d0=.03/j
            x,y=[turn(k,d0,.6) for k in (1,2)]
            d['split'+str(j)]=[(x[2]-y[2])/d0**3,(x[3]-y[3])/d0**2]
    d['residual']=[arc(.65,r) for r in (.4,.8,1.3)]
    d['mirror']=[arc(0,r) for r in (.4,.8,1.3)]
    d['length']=[length(.65,.8),length(0,.8),length(0,1.3)]
    return d

replay_data = compute_data
