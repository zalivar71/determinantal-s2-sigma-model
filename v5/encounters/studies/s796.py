"""Direct inversion of two families. Finite tests, not a time solver."""
from pathlib import Path
import numpy as np
import json

p=Path(__file__).resolve().parents[1]
pi=np.pi
R0=1/np.sqrt(2)
E=np.eye(3)
B=np.diag([1.,-1.,-1.])

def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

def map_value(Y):
    r=np.linalg.norm(Y,axis=1)
    d=Y/np.where(r>0,r,1)[:,None]
    t=r/R0
    f=pi*np.maximum(1-t,0.)
    pick=(t>.75)&(t<1)
    h=4*t[pick]-3
    # smooth positive taper
    f[pick]*=1/(1+np.exp(np.clip(-1/h+1/(1-h),-700,700)))
    c=np.cos(2*f)[:,None]
    return c*E[0]+np.sin(2*f)[:,None]*np.cross(d,E[0])+(1-c)*d*d[:,0,None]

def cross2(x,y):
    return x[...,0]*y[...,1]-x[...,1]*y[...,0]

def link(A,B,view):
    w=np.array(view,dtype=float)
    w/=np.linalg.norm(w)
    u=np.cross(w,E[0])
    u/=np.linalg.norm(u)
    axes=np.stack((u,np.cross(w,u),w))
    a=A @ axes.T
    b=B @ axes.T
    da=np.roll(a,-1,axis=0)-a
    db=np.roll(b,-1,axis=0)-b
    signs=[]
    gap=1.
    for j in range(0,len(a),48):
        h=a[j:j+48,None,:]
        d=da[j:j+48,None,:]
        # Check all overlapping projected edge boxes, endpoints included
        eps=1.e-12
        select=np.all((np.minimum(h,h+d)<=np.maximum(b,b+db)+eps)[...,:2]&
                      (np.minimum(b,b+db)<=np.maximum(h,h+d)+eps)[...,:2],axis=2)
        i,k=np.where(select)
        if not len(i):
            continue
        x=h[i,0]
        dx=d[i,0]
        r=b[k]-x
        dy=db[k]
        det=cross2(dx,dy)
        scale=np.linalg.norm(dx[:,:2],axis=1)*np.linalg.norm(dy[:,:2],axis=1)
        if np.any(abs(det)<=eps*scale):
            raise ValueError('parallel boxes')
        s=cross2(r,dy)/det
        t=cross2(r,dx)/det
        use=np.minimum.reduce([s,1-s,t,1-t])>=-eps
        if not np.any(use):
            continue
        dz=s*dx[:,2]-t*dy[:,2]-r[:,2]
        gap=min(gap,float(min(np.minimum.reduce([s,1-s,t,1-t,abs(dz),abs(det)/scale])[use])))
        if gap<=1.e-9:
            raise ValueError('projection')
        signs.extend(np.sign(det[use]*dz[use]).tolist())
    return sum(signs)/2,gap,len(signs)

d0=R0/(2*np.sqrt(2))
def quotient(X,n,mode,f):
    x,y,z=X.T
    t=(x+1j*y)**n
    if mode=='C':
        return np.column_stack((z,t.imag,t.real+f))
    return np.column_stack((t.real,z*t.imag,z*z-f*(x*x+y*y)))

def target(t,s):
    w=np.cos(t)/np.sqrt(2)
    d=np.column_stack((s*w,np.sin(t),w))
    angle=np.mod(np.arctan2(-s*np.sin(t),-w*w),2*pi)
    return d*(R0*(1-angle[:,None]/(2*pi)))

def inverse(Y,n,mode,f):
    u,v,w=Y.T
    if mode=='C':
        roots=[(w-f+1j*v,u)]
    else:
        lo=np.maximum(abs(u)**(2/n),-w/f)
        hi=np.full_like(lo,5.)
        for _ in range(64):
            p2=(lo+hi)/2
            mask=(p2**n-u*u)*(w+f*p2)<v*v
            lo=np.where(mask,p2,lo)
            hi=np.where(mask,hi,p2)
        p2=(lo+hi)/2
        q=np.sqrt(np.maximum(p2**n-u*u,0.))
        z=np.sqrt(np.maximum(w+f*p2,0.))
        # Recover smaller magnitude by the product equation.
        safe=z>=q
        r=v/np.where(safe,z,q)
        Z=np.where(safe,z,abs(r))
        B0=np.where(safe,r,np.copysign(q,v))
        roots=[(u+1j*sgn*B0,sgn*Z) for sgn in (1,-1)]
    out=[]
    for A,z in roots:
        for i in range(n):
            x=abs(A)**(1/n)*np.exp(1j*(np.angle(A)+2*pi*i)/n)
            out.append(np.column_stack((x.real,x.imag,z)))
    return np.array(out).transpose(1,0,2)

def orientation(X,s,n,mode,f):
    grad=[]
    for step in (1.e-5,5.e-6):
        def val(delta):
            return map_value(quotient(X[:1]+delta,n,mode,f))[0,:2]
        D=np.array([(val(step*e)-val(-step*e))/(2*step) for e in E])
        tangent=s*np.cross(D[:,0],D[:,1])
        edge=X[1]-X[-1]
        grad.append(float((tangent @ edge)/(np.linalg.norm(tangent)*np.linalg.norm(edge))))
    if not (grad[0] * grad[1] > 0 and min(map(abs, grad)) > 0.7): raise ValueError("numerical condition in study 796")
    return X if grad[0]>0 else X[::-1]

def curves(n,mode,f,s,m):
    t=(np.arange(m)+.31)*2*pi/m
    Y=target(t,s)
    X=inverse(Y,n,mode,f)
    Q=quotient(X.reshape(-1,3),n,mode,f)
    err=max(np.max(abs(Q.reshape(X.shape)-Y[:,None,:])),np.max(abs(map_value(Q)-s*E[2])))
    ds=np.linalg.norm(X[:,:,None,:]-np.roll(X,-1,axis=0)[:,None,:,:],axis=-1)
    ordered=np.sort(ds,axis=2)
    ratio=float(np.max(ordered[:,:,0]/ordered[:,:,1]))
    K=X.shape[1]
    near=np.argmin(ds,axis=2)
    if ratio>=.5 or np.any(np.sort(near,axis=1)!=np.arange(K)):
        raise ValueError(('unresolved roots',ratio,n,mode,f,s,m))
    labels=np.arange(K)
    walk=[]
    for i in range(m):
        walk.append(X[i,labels])
        labels=near[i,labels]
    walk=np.array(walk).transpose(1,0,2)
    cycles=[]
    rest=set(range(K))
    while rest:
        k=min(rest)
        row=[]
        while k in rest:
            rest.remove(k)
            row.append(k)
            k=labels[k]
        if not (k == row[0]): raise ValueError("numerical condition in study 796")
        cycles.append(row)
    lines=[orientation(np.concatenate(walk[row]),s,n,mode,f) for row in cycles]
    # The sign of z on the initial sheet changes exactly for a horizontal half turn.
    mark=int(np.sign(X[0,0,2]*X[0,labels[0],2])) if mode=='D' else int(labels[0])
    return lines,dict(perm=labels.tolist(),mark=mark,ratio=ratio,err=float(err),orders=list(map(len,cycles)))

def test(n,mode,scale,m):
    f=scale*(d0 if mode=='C' else d0**(1-2/n))
    U,up=curves(n,mode,f,1,m)
    V,down=curves(n,mode,f,-1,m)
    checks=[]
    for view in ([.371,-.826,1.],[1.,.497,.293]):
        vals=[[link(x,y,view) for y in V] for x in U]
        checks.append(dict(view=view,matrix=[[int(q[0]) for q in row] for row in vals],
                           gap=min(q[1] for row in vals for q in row)))
        if any(q[2]%2 for row in vals for q in row):
            raise ValueError('odd crossing count')
    return dict(n=n,mode=mode,scale=scale,m=m,f=float(f),up=up,down=down,checks=checks)

def sym(n,mode):
    k=n if mode=='C' else 2*n
    g=[]
    chi=[]
    for i in range(k):
        t=i*2*pi/k
        c,s=np.cos(t),np.sin(t)
        rot=np.array([[c,-s,0],[s,c,0],[0,0,1]])
        for j,T in enumerate((E,B)):
            g.append(rot @ T)
            chi.append((-1)**(j if mode=='C' else i))
    g=np.array(g)
    chi=np.array(chi)
    x=np.array([.32,.19,.27])
    f=d0 if mode=='C' else d0**(1-2/n)
    Y=quotient(g @ x,n,mode,f)
    N=map_value(Y)
    err=max(np.max(abs(Y-Y[0]*np.column_stack((chi,chi,np.ones_like(chi))))),
            np.max(abs(N-N[0]*np.column_stack((np.ones_like(chi),np.ones_like(chi),chi)))),
            np.max(abs(g.mean(axis=0))))
    mixed=(g*chi[:,None,None]).mean(axis=0)
    det=[]
    for s in (-1,1):
        if mode=='C':
            points=np.array([[0,0,s*d0]])
        else:
            ang=(np.arange(n)*2*pi+(pi if s==1 else 0))/n
            points=d0**(1/n)*np.column_stack((np.cos(ang),np.sin(ang),np.zeros(n)))
            t=np.array([pi-1.e-5,pi+1.e-5])
            _,v,w=target(t,s).T
            slope=np.diff(w)[0]/np.diff(v)[0]
            beta=(2/n-1)*slope
            # At fixed t=0 compare the analytic quadratic form against the actual image curve.
            def image(d):
                # Signed v using the parameter t on either side of pi.
                l,h=pi-.1,pi+.1
                for _ in range(54):
                    mid=(l+h)/2
                    pick=target(np.array([mid]),s)[0,1]>d
                    if pick:
                        l=mid
                    else:
                        h=mid
                return target(np.array([(l+h)/2]),s)[0,2]
            def res(z,b):
                F=image(z*b)
                return z*z-f*(F*F+b*b)**(1/n)-F
            def coefficients(step):
                r=res(0,0)
                return np.array([(res(step,0)-r)/step**2,(res(0,step)-r)/step**2,
                                (res(step,step)-res(step,-step))/(2*step**2)])
            num=(4*coefficients(.001)-coefficients(.002))/3
            err=max(err,np.max(abs(num-[1,-1/(n*d0),beta])))
            det.append(float(num[0]*num[1]-num[2]**2/4))
        err=max(err,np.max(abs(map_value(quotient(points,n,mode,f))-s*E[2])))
    return dict(n=n,mode=mode,err=float(err),mixed=mixed.tolist(),det=det)

def compute():
    return dict(groups=[sym(n,mode) for mode in ('C','D') for n in (2,3)],
                rows=[test(n,mode,scale,m) for mode in ('C','D') for n in (2,3)
                      for scale in (1.4,.65) for m in (128,256)])
