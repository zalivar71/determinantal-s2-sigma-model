from pathlib import Path
import math as m
import json
import numpy as np
import mpmath as mp
p=Path(__file__).resolve().parents[1]
pi=m.pi
e,f,c=np.eye(3)
a_word=((1,1),(-1,1),(1,-1),(-1,-1))
b_word=((1,1),(1,-1),(-1,1),(-1,-1))
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def product(q,r):
    a,x=q[0],q[1:]
    b,y=r[0],r[1:]
    return np.r_[a*b-x @ y,a*y+b*x+np.cross(x,y)]

def hol(d,t,word):
    q=np.r_[1.,0.,0.,0.]
    for side,sgn in word:
        v=-d*c-t*side*m.sqrt(1-d*d)*e
        x=np.linalg.norm(v)
        q=product(-np.r_[m.cos(pi*x),sgn*m.sin(pi*x)*v/x],q)
    return q

def develop(d,word):
    with mp.workdps(30):
        b=mp.sqrt(1-d*d)
        result=0
        frame=0
        for side,sgn in word:
            result+=-1j*side*b*mp.exp(-1j*frame)*mp.quad(lambda u:mp.exp(1j*d*u),[0,sgn*2*mp.pi])
            frame-=sgn*2*mp.pi*d
        return float(abs(result))

def price(d):
    with mp.workdps(28):
        t=mp.acos(d)
        cap=mp.quad(lambda z:2*mp.pi*mp.sin(z),[0,t])
        a=d/mp.sin(t)
        # primitive in the second coordinate of 4/(1+x*x+y*y)^2
        strip=mp.quad(lambda x:2*mp.pi/(1+x*x)**mp.mpf('1.5'),[-a,a])
        return list(map(float,(cap,strip,2*min(cap,strip))))

def mechanics():
    d,b=.8,.6
    cs,sn=.6,.8
    values=[]
    signed=[]
    for i,j in a_word:
        n=np.array([i*d*b*(1-cs),-i*b*j*sn,d*d+b*b*cs])
        v=.7*np.array([i*d*b*sn,-i*b*j*cs,-b*b*sn])
        u=-.4*np.array([i*(d*d-b*b)*(1-cs),-i*d*j*sn,-2*d*b*(1-cs)])
        G=np.stack([v,u],axis=1)
        C=np.eye(3)+G @ G.T
        values.append(np.r_[m.sqrt(np.linalg.det(C)+v @ C @ v)-1,-G.T @ v])
        signed.append(float(n @ np.cross(u,v)))
    return values[0].tolist()+[float(np.max(np.ptp(values,axis=0))),sum(signed),sum(map(abs,signed))]

def compute_data():
    data={}
    for name,d in [('cap',.8),('strip',.2)]:
        k=develop(d,a_word)
        L=8*pi*m.sqrt(1-d*d)
        lam=min(.5,2*k/L**2)
        q=hol(d,.5,a_word)
        data[name+'read']=[float(q[0]),k,develop(d,b_word),float(np.linalg.norm(hol(d,.5,b_word)-np.r_[1.,0.,0.,0.]))]
        data[name+'areas']=price(d)+[2*m.acos(q[0])/.75,(lam*k-lam**2*L**2/4)/(1-lam**2)]
    data['mechanics']=mechanics()
    u,v=e+.2*f,.3*e+f
    t=1.4
    a,b=.5*(1-t)*np.cross(c,u),.5*(1-t)*np.cross(c,v)
    data['curvature']=((1-t)*np.cross(u,v)-2*np.cross(a,b)).tolist()
    return data

replay_data = compute_data
