"""Interpolate the supplied profile and taper the two inner faces."""
import numpy as np
def eval_s(r,z,m):
    # Interpolate two real chart coordinates on the piecewise tensor-product grid.
    sc=float(m['scale']); g=float(m['gamma']);nr=int(m['nr']);nt=int(m['nt'])
    l=int(m['deg']);end=float(m['end'])
    u=np.hypot(r,z/g)/sc
    theta=np.arctan2(abs(z)/g,r)
    def terms(q,n):
        b=np.minimum(q.astype(int),n-1)
        nodes=np.linspace(0,1,l+1)
        return l*b,np.stack([np.prod([(q-b-t)/(p-t)for t in nodes if t!=p],axis=0)for p in nodes])
    i,f=terms(np.arctan(u)*nr/end,nr)
    j,h=terms(theta*nt/(np.pi/2),nt)
    d=np.zeros(r.shape+(2,))
    for a in range(l+1):
        for b in range(l+1):d+=m['u_unpacked'][i+a,j+b]*(f[a]*h[b])[...,None]
    p=(1.+u*u)**(-.5*float(m['power']))
    return np.stack((1.+d[...,0]*p*p,d[...,1]*p*np.where(z<0,-1.,1.)),axis=-1)
def tap(q,lo,hi):
    u=np.clip((hi-q)/(hi-lo),0.,1.)
    return (u*u*u)*(10.+u*(6*u-15))
def piece(c,r,z,toward,dist):
    axis=z-dist
    t=tap(np.hypot(r,axis),c['start'],c['cut'])*tap(toward-c['s']*dist,c['face'],c['end'])
    u=np.zeros((len(z),2));u[:,0]=1.
    live=t>0.
    u[live]+=t[live,None]*(eval_s(r[live],axis[live],c['map'])-[1.,0.])
    q=(u*u).sum(-1)
    n=np.column_stack((2*u,1.-q))/(1.+q[:,None])
    return n/np.linalg.norm(n,axis=-1,keepdims=True)
