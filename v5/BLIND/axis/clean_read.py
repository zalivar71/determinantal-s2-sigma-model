import numpy as np
from scipy.interpolate import RectBivariateSpline
from pulse_read import need,zeros
def dot(X,Y):
    return (X*Y).sum(-1)

def velocity_chart(q):
    n=q[...,:3];v=q[...,3:]
    need(n[...,2].min()>-.998,'south chart')
    return v[...,:2]-n[...,:2]*v[...,2:3]/(1.+n[...,2:3])

def root2(r,z,q):
    # The constant third input is only a placeholder in the N-pole root routine.
    # No physical polarity is inferred from this dummy value.
    extra=np.ones(q.shape[:-1]+(1,))
    p=zeros(r,z,np.concatenate((q,extra),-1))
    for j in p:j.pop('m')
    return p

def diff(q,i,h):
    if i==0:
        q=np.pad(q,((2,2),(0,0),(0,0)),mode='reflect')
        return (8*(q[3:-1]-q[1:-3])-(q[4:]-q[:-4]))/(12*h)
    return ((np.roll(q,-1,1)-np.roll(q,1,1))*8-(np.roll(q,-2,1)-np.roll(q,2,1)))/(12*h)

def canon(q,h):
    n=q[...,:3];v=q[...,3:]
    x=diff(n,0,h);z=diff(n,1,h)
    g=1.+dot(x,x);l=1.+dot(z,z);f=dot(x,z)
    c=g*l-f*f;r=dot(v,x);s=dot(v,z)
    dx=(r*l-s*f)/c;dz=(s*g-r*f)/c
    A=1-dot(v,v)+dx*r+dz*s
    need(A.min()>0,'inverse')
    pi=(v-x*dx[...,None]-z*dz[...,None])*np.sqrt(c/A)[...,None]
    pi=pi-n*dot(n,pi)[...,None]
    return n,pi,np.cross(n,pi)

def samples(r,z,P,p):
    i,j=(int(np.searchsorted(a,p[k]))for a,k in [(r,'x'),(z,'z')])
    s,t=slice(max(0,i-9),i+9),slice(max(0,j-9),j+9)
    return np.array([RectBivariateSpline(r[s],z[t],d,kx=5,ky=5).ev(p['x'],p['z']).item()
                     for d in P[s,t].transpose(2,0,1)])

def moment_at_pole(r,z,q,p):
    n,pi,Q=canon(q,r[1])
    val=samples(r,z,Q,p)
    return dict(moment=float(np.linalg.norm(val)),angle=float(np.arctan2(val[1],val[0])),
                q3=float(val[2]))
