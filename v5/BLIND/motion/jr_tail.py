"""Independent first-jet quadrature in lab vector variables. Full space by parity."""
from pathlib import Path
import numpy as np
from scipy.interpolate import RectBivariateSpline
import math,sys,hashlib,json
HERE=Path(__file__).resolve().parent

def profile(label):
    files=list((HERE/'profiles').glob('*_P'+str(label)+'*.npz'))
    if len(files)!=1:raise FileNotFoundError(label)
    with np.load(files[0],allow_pickle=False) as u:
        return {k:u[k]for k in u.files}|dict(sha256=hashlib.sha256(files[0].read_bytes()).hexdigest())

def dot(x,y):return np.einsum('...i,...i->...',x,y)
def mul(t,x):return t[...,None]*x

def metrics(N,X,Y,a,v,w,r,z):
    # X=d_r N, Y=d_z N, w includes the azimuth and z reflection.
    b=math.sqrt(1-a*a);p0=a/b
    g=math.sqrt(1-(v/b)**2)
    I=lambda x:float(np.sum(w*x))
    k=np.stack([-N[...,1],N[...,0],np.zeros_like(z+N[...,1])],axis=-1)
    V=a*k-v*Y
    xr=dot(X,X);yz=dot(Y,Y);xy=dot(X,Y)
    C=(1+xr)*(1+yz)-xy*xy
    ir=((1+yz)*dot(V,X)-xy*dot(V,Y))/C
    iz=((1+xr)*dot(V,Y)-xy*dot(V,X))/C
    inv=V-mul(ir,X)-mul(iz,Y)
    D=C*(1-dot(V,inv))
    if D.min()<=0:raise ValueError(('D',D.min()))
    H=C/np.sqrt(D)
    pi=mul(H,inv)
    sr,sz=-dot(pi,X),-dot(pi,Y)
    q=dot(pi,k)
    gz=((1+xr)*dot(Y,k)-xy*dot(X,k)-sz*q)/H
    py=Y[...,1]
    pw=-(dot(pi-np.array([0,p0,0]),Y))
    qw=q-p0+v/(b**3)*py
    gw=gz-py/b
    ref=b+a*q
    dp=pi-p0*k
    gap=xr+yz+xr*yz-xy*xy+sr*sr+sz*sz+dot(dp,dp)+(p0*N[...,2])**2-a*a*(q-p0)**2
    work=np.where(ref>=0,gap/(H+np.maximum(0.,ref)),H-ref)
    trr=b+(sr*sr-1-yz)/H+p0*v*py
    tpp=b-C/H+p0*v*py
    tzz=b+(sz*sz-1-xr)/H+p0*v*py
    Q,P,W,G=map(I,(qw,pw,work,gw))
    E=W+a*Q
    F=I(pw+a*gw)
    A=b*(P-v*E)/(4*np.pi*a*g*g)
    Ag=-b*(G+v*Q)/(4*np.pi*g*g)
    # Fixed-N impulse susceptibility, not dP/dv on the relaxed family.
    launch=I(H*(yz*(1+xr)-xy*xy+sz*sz)/C)
    cross=I(H*(xr*(1+yz)-xy*xy+sr*sr)/C)/2
    res=dict(a=float(a),v=float(v),P=P,W=W,Q=Q,E=E,G=G,F=F,Av=A,Ag=Ag,surface=I(py),
             rawP=I(sz),rawE=I(H-1/b),tr=I(trr+tpp),tzz=I(tzz)-v*P,
             Dmin=float(D.min()),flow=F-v*W,
             launch=launch,cross=cross,cost=P/v if v else None,margin=b*abs(P)-W,
             polemax=float(N[...,2].max()),psi_min=float(N[...,0].min()),
             tangent=float(max(abs(dot(N,X)).max(),abs(dot(N,Y)).max())))
    return res,dict(w=work,p=pw,q=qw,gs=gw+v*qw,pr=sr+p0*X[...,1],e=work+a*qw)

def splines(data,degree=3):
    r,z,U=[data[k]for k in ('r','z','u')]
    large=np.concatenate((U[:,:0:-1]*[1,-1,1],U),axis=1)
    large=np.concatenate((large[:0:-1],large),axis=0)
    return [RectBivariateSpline(np.r_[-r[:0:-1],r],np.r_[-z[:0:-1],z],Y,kx=degree,ky=degree)
        for Y in large.transpose(2,0,1)]

def quad(x,n=4):
    t,w=np.polynomial.legendre.leggauss(n)
    step=np.diff(x)[:,None]/2
    return (x[:-1,None]+(1+t)*step).ravel(),(w*step).ravel()

def readold(label,degree=3):
    q=profile(label);ss=splines(q,degree)
    a,v=map(float,(q['a'],q['v']))
    b=np.sqrt(1-a*a);g=np.sqrt(1-(v/b)**2)
    rx,wx=quad(q['r']);zx,wz=quad(q['z'])
    w=4*np.pi*(rx*wx)[:,None]*wz
    fn=lambda i,j:np.stack([f(rx,zx,dx=i,dy=j)for f in ss],-1)
    raw=fn(0,0);norm=np.linalg.norm(raw,axis=-1)
    N=raw/norm[...,None]
    project=lambda x:(x-mul(dot(N,x),N))/norm[...,None]
    m,o=metrics(N,project(fn(1,0)),project(fn(0,1)),a,v,w,rx[:,None],zx[None,:])
    L=float(min(q['r'][-1],q['z'][-1]/g))
    t,wt=np.polynomial.legendre.leggauss(40);t=(1+t)/2;wt=wt/2
    def exterior(s):
        raw=np.stack([f.ev(s*np.sqrt(1-t*t),g*s*t)for f in ss],-1)
        y=raw[:,1]/np.linalg.norm(raw,axis=-1)
        return float(s),float(3*wt@(s*s*t*y))
    m.update(label=label,degree=degree,L=L,sha256=q['sha256'],wall=[exterior(s*L)for s in [.4,.5,.65,.8,.93,.99]])
    return m

def write(file,data):
    file=Path(file);tmp=file.with_name(file.name+'.partial')
    tmp.write_text(json.dumps(data,allow_nan=False,indent=2)+'\n');tmp.replace(file)
if __name__=='__main__':
    data=[readold(label,degree)for degree in (3,5)for label in (600,260,95,450,900)]
    write(sys.argv[1] if len(sys.argv)>1 else HERE/'jr-archive.json',data)
    for x in data[:5]:print(x['label'],np.round([x[k]for k in ('P','v','W','E','Av','Ag','flow','tr','tzz')]+[p[1]for p in x['wall']],3))
