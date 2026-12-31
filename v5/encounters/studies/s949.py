from pathlib import Path
import math as m
import json
import mpmath as mp
p=Path(__file__).resolve().parents[1]

def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def cross(x,y):
    return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))

def rot(axis,t,x):
    a,b=m.cos(t),m.sin(t)
    return tuple(a*v+b*w+(1-a)*dot(axis,x)*z for v,w,z in zip(x,cross(axis,x),axis))

ex,ey,c=(1.,0.,0.),(0.,1.,0.),(0.,0.,1.)
R=m.sqrt(.75)
axis=(R,0.,.5)
pad=m.pi*(1-R)
D=4*m.pi
W=2*D

def pieces(ch):
    # unit angular parameter on each piece, velocity in arc length 1/2
    seg=[(ey,pad),(ey,-pad),(axis,2*m.pi)] if ch=='A' else [(ey,2*m.pi)]
    return seg

def measure(word,nodes):
    U=[0.]*6
    P=[0.,0.]
    Q=[0.]*3
    frame=[ex,ey]
    y=c
    price=0.
    def add(f,w):
        for j in range(2):
            for i in range(3):
                U[3*j+i]+=w*f[j][i]
    for ch in word:
        add(frame,W)
        parts=pieces(ch.upper())
        if ch.islower():
            parts=[(a,-l) for a,l in parts[::-1]]
        for k,length in parts:
            b=dot(k,y)
            dt=2*abs(length)*m.sqrt(1-b*b)
            def point(r):
                t=length*r
                return rot(k,t,y),[rot(k,t,rot(y,-b*t,e)) for e in frame]
            for r,w in nodes:
                pos,f=point(r)
                vel=tuple(length*v for v in cross(k,pos))
                add(f,w*dt)
                for j in range(2):
                    P[j]+=w*dot(f[j],vel)
                for j,t in enumerate(cross(pos,vel)):
                    Q[j]+=w*t
                price+=w*dot(vel,vel)/dt
            y,frame=point(1)
        add(frame,W)
    T=len(word)*(D+2*W)
    a,b=U[:3],U[3:]
    small=m.sqrt(max(0,(dot(a,a)+dot(b,b)-m.hypot(dot(a,a)-dot(b,b),2*dot(a,b)))/2))/T
    return [dot(frame[0],ex),dot(frame[0],ey),*P,*Q,price,small]

def chord(z):
    # Theta = pi/2 + phi(z*x); (w phi')'=cos(phi).
    coeff=[mp.mpc(1)]
    for n in range(1,28):
        coeff.append(1j*sum(coeff[j-1].real*coeff[n-j]/j for j in range(1,n+1))/n)
    return abs(sum(q*z**n/(n+1) for n,q in enumerate(coeff)))**2

def jet(t):
    # N=c, tangent at angle t, N_a along ex with length 1/2
    e=(m.cos(t),m.sin(t),0.)
    h=cross(c,e)
    v=(.5,0.,0.)
    r=dot(v,h)
    q=dot(v,e)
    delta=.2
    kap=.8
    exv=tuple(-delta*i+kap*j for i,j in zip(c,h))
    ha=cross(v,e)
    eax=tuple(-kap*r*i-q*delta*j for i,j in zip(c,e))
    return dot(eax,h)+dot(exv,ha)

def compute_data():
    with mp.workdps(35):
        x,w=mp.gauss_quadrature(18,'legendre')
        nodes=[((1+float(a))/2,float(b)/2) for a,b in zip(x,w)]
        geom=[]
        for word in ('A','a','B','b','AaAaBb','ABAaab'):
            geom.extend(measure(word,nodes))
        scale=[]
        price=geom[-2]
        T=6*(D+2*W)
        for n in (3,15):
            for stretch in (1,n):
                width=n*stretch*T
                shift=n*price/stretch
                angle=1/n
                cost=angle**2/width
                # same b before/after, u spans the train
                scale.extend([shift,cost,(shift-width)/(shift+width)])
        return {'jet':[jet(t) for t in (0,m.pi/2,-m.pi/2)],'geometry':geom,'chord':[float(chord(mp.mpf(x))) for x in ('.02','.3','1')],
                'scale':scale}

replay_data = compute_data
