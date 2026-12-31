"""Independent quadrature of the trial state. See audit.py for the interval comparison."""
import json,math
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre
import audit
A=.25
B=math.sqrt(15.)/4.

def shape(r,z,height=.95,phase=1.):
    """Returns N and lab velocity. Holomorphic expression for testing derivatives."""
    g=np.exp(-.5*((r/6)**2+z*z))
    u=height*g
    w=phase*z*g
    v=B*z*u
    l=A-B*phase*(1.-z*z)*g
    c,s,p,q=np.cos(u),np.sin(u),np.cos(w),np.sin(w)
    return np.stack((c*p,c*q,s,-s*p*v-c*q*l,-s*q*v+c*p*l,c*v),axis=-1)

def direct(n):
    x,w=roots_legendre(n)
    r=30.*(1+x[:,None]);z=5.*(1+x)
    vol=600.*math.pi*r*w[:,None]*w
    t=shape(r,z);u=t[...,:3];v=t[...,3:]
    g=np.stack((v,shape(r+1.e-26j,z)[...,:3].imag*1.e26,shape(r,z+1.e-26j)[...,:3].imag*1.e26),axis=-2)
    metric=g @ np.swapaxes(g,-1,-2)+np.diag([-1.,1.,1.])
    d=np.sqrt(-np.linalg.det(metric))
    pi=-d[...,None]*(np.linalg.inv(metric) @ g)[...,0,:]
    q=np.cross(u,pi)[...,2]
    h=np.sum(v*pi,axis=-1)+d
    work=h-A*q-B
    p=-np.sum(pi*g[...,2,:],axis=-1)
    vals=[work,p,B*p-work,q-A/B,np.cross(u,g[...,2,:])[...,2]]
    return [float(np.sum(vol*m)) for m in vals]


def run(dest):
    ref=audit.read('enclosures.json')['trial']
    values=[direct(n) for n in (112,164)]
    for row in values:
        audit.need(all(l<=x<=h for (l,h),x in zip(ref['bounds'],row)),'trial integral')
    data=dict(values=values,inequality=audit.bounds())
    (dest/'result.json').write_text(json.dumps(data,indent=2)+'\n')
    print('PASS two numerical integrals inside archived intervals',data['inequality'])
