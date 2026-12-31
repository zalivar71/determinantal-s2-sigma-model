from pathlib import Path
import math as m
import json
import numpy as np

p=Path(__file__).resolve().parents[1]
pi=m.pi
e,f,c=np.eye(3)
norm=np.linalg.norm

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def multiply(q,r):
    a,x=q[0],q[1:]
    b,y=r[0],r[1:]
    return np.r_[a*b-x @ y,a*y+b*x+np.cross(x,y)]

def rotation(h,t):
    return np.r_[m.cos(t/2),m.sin(t/2)*h]

def apply(h,t,x):
    return m.cos(t)*x+m.sin(t)*np.cross(h,x)+(1-m.cos(t))*(x @ h)*h

def circle(h,k=1):
    q=np.zeros(3)
    length=0.
    for i in range(4):
        x=apply(h,i*pi/2,c)
        v=np.cross(h,x)
        q+=pi*k/2*np.cross(x,v)
        length+=pi*abs(k)/2*norm(v)
    u=multiply(rotation(h,2*pi*k),rotation(c,-2*pi*k*(h @ c)))
    return length,q,u

def join(*parts):
    length,q,u=0.,np.zeros(3),np.r_[1.,0.,0.,0.]
    for a,b,v in parts:
        length+=a
        q+=b
        u=multiply(v,u)
    return length,q,u

def summary(part):
    a,b,u=part
    return [float(a),*b.tolist(),float(u[0]),float(norm(u[1:]))]

def cap(d,t=e,k=1):
    return circle(c*(1-d)+m.sqrt(d*(2-d))*t,k)

def tangent(b,t=e):
    d=1-m.sqrt(1-b*b)
    return join(cap(d,t),cap(d,-t,-1))

def axial(d,k=1):
    return join(*(cap(z,t,l) for z,l in [(d,k),(d,k),(2*d,-k)] for t in (e,-e)))

def triangle(a):
    x=m.sin(a)*e+m.cos(a)*c
    y=m.sin(a)*f+m.cos(a)*c
    arcs=[]
    for i,j in [(c,x),(x,y),(y,c)]:
        h=np.cross(i,j)
        t=m.atan2(norm(h),i @ j)
        h/=norm(h)
        arcs.append((t,t*h,rotation(h,t)))
    return join(*arcs)

def compute_data():
    d={}
    for n in (2,3):
        part=circle(e*m.sqrt(1-1/n**2)+c/n,n)
        d['limit'+str(n)]=summary(part)
    d['odd']=summary(circle(e,3))
    d['even']=summary(join(circle(e,2),circle(.5*e+m.sqrt(.75)*f),circle(.5*e-m.sqrt(.75)*f)))
    d['tan']=summary(tangent(.06))
    d['axis']=summary(axial(.0002))
    l,q,u=triangle(.2)
    angle=2*m.atan2(u[3],u[0])
    d['polygon']=[l,*q.tolist(),angle,float(norm(u[1:3]))]
    block=join((l,q,u),cap(angle/(2*pi),e,-1))
    v=-block[1][:2] @ np.array([e,f])
    block=join(block,tangent((norm(v)/(4*pi))**(1/3),v/norm(v)))
    w=block[1][2]
    low,high=0.,.5
    for _ in range(54):
        z=(low+high)/2
        if 24*pi*z*z*(1-z)<abs(w):
            low=z
        else:
            high=z
    d['corrected']=summary(join(block,axial(high,-1 if w>0 else 1)))
    k=(2*e+3*f+6*c)/7
    n=3
    d['horizontal']=float(sum((k @ c+n*e @ apply(k,2*pi*i/5,c))**2 for i in range(5))/5)
    d['constants']=[4/3+pi**2/2*(1/m.sqrt(3)+.5)**2,1/(64*(3*(1+3*pi/2))**2)]
    # Opposite class at equal length, no claim of an actual collision
    part=join(circle(e),(pi,pi*f,rotation(f,pi)),(pi,-pi*f,rotation(f,-pi)))
    L=part[0]
    rho2=(L*L/4-pi*2*e @ part[1]+(2*pi)**2)/pi**2-1
    d['balance']=[float(rho2),float(-L*e @ (part[1]-L*e)/(2*pi*pi))]
    return d

replay_data = compute_data
