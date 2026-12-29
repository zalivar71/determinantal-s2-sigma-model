import numpy as np
from scipy.interpolate import RectBivariateSpline
from scipy.integrate import solve_ivp
from scipy.optimize import root
def need(test,label):
    if not test:raise ArithmeticError(label)


def winding(u):
    step=np.angle(np.roll(u,-1,axis=-1)*u.conj())
    return np.rint(step.sum(axis=-1)/(2*np.pi)).astype(int)


def zeros(x,y,n):
    # No cut on |N3| and no preferred radius. Search the entire meridian, also (time,z).
    w=n[...,0]+1j*n[...,1]
    a=np.angle(w[1:,:]*w[:-1,:].conj())
    b=np.angle(w[:,1:]*w[:,:-1].conj())
    v=(a[:,:-1]+b[1:,:]-a[:,1:]-b[:-1,:])/(2*np.pi)
    need(np.max(abs(v-v.round()))<2.e-10 and np.max(abs(v.round()))<=1,'degree')
    points=[]
    for i,j in zip(*np.where(v.round())):
        sx,sy=slice(max(0,i-8),i+10),slice(max(0,j-8),j+10)
        values=[RectBivariateSpline(x[sx],y[sy],f,kx=5,ky=5) for f in n[sx,sy,:3].transpose(2,0,1)]
        def val(q):
            return np.array([s.ev(*q).item() for s in values[:2]])
        def jac(q):
            return np.array([[s.ev(*q,dx=1).item(),s.ev(*q,dy=1).item()] for s in values[:2]])
        q=root(val,[(x[i]+x[i+1])/2,(y[j]+y[j+1])/2],jac=jac,tol=5.e-13).x
        det=float(np.linalg.det(jac(q)))
        m=values[2].ev(*q).item()
        need(abs(val(q)).max()<1.e-9 and det*v[i,j]>0 and abs(m)>.995,'root')
        # Separate large discrete contour. Use original mesh samples, no interpolant.
        a0,a1=max(i-3,0),min(i+4,len(x)-1)
        b0,b1=max(j-3,0),min(j+4,len(y)-1)
        side=np.r_[w[a0:a1,b0],w[a1,b0:b1],w[a1:a0:-1,b1],w[a0,b1:b0:-1]]
        degree=int(winding(side))
        need(degree==round(v[i,j]) and x[a0]<q[0]<x[a1] and y[b0]<q[1]<y[b1],'contour')
        points.append(dict(x=float(q[0]),z=float(q[1]),det=det,m=m,degree=degree,edge=float(min(abs(side)))))
    return points
