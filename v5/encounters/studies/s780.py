from pathlib import Path
import math
import json
import numpy as np
from scipy.special import roots_legendre

p=Path(__file__).resolve().parents[1]
v=np.array([[1.,0.],[-1.,0.],[0.,1.],[0.,-1.]])
K=np.column_stack((np.ones(4),-v))
metric=np.array([-1.,1.,1.])
r=.125
eta=.1
e=np.array([1.,0.],complex)
f=np.array([0.,1.],complex)
j=np.array([0,1j])

def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def real(a):
    x=np.array(a)
    return np.stack((x.real,x.imag),axis=-1).tolist()

def M(x):
    t=1-4*x*x
    return np.where(t>0,np.exp(1-1/np.where(t>0,t,1)),0.)

def dM(x):
    return -8*x*M(x)/np.where(abs(x)<.5,1-4*x*x,1.)**2

def integrals(n):
    z,w=roots_legendre(n)
    z,w=z/2,w/2
    a=M(z)
    h=M(z-r)
    m=M(z[:,None]-z[None,:])
    g=M(z[:,None]+z[None,:])
    X=(m*g*a[None,:]**2) @ w
    XY=w @ (X*X)
    I=XY*(w @ (a*a*h*h))
    D=XY*(w @ (-dM(z)*a*h*h))
    J=w @ (((m*m) @ (w*a*a))**2)
    dJ=J*(w @ (-2*dM(z)*a*h*h))
    def Z(s):
        return w @ (M(z-s)*a*h*h)
    def odd(s):
        Y=(m*g) @ (w*z*a*M(z-s))
        return (w @ (X*Y))*Z(0.)
    fd=XY*(Z(1e-5)-Z(-1e-5))/2e-5
    return dict(n=n,I=float(I),D=float(D),D_fd=float(fd),J=float(dJ),
                odd=[float(odd(s)) for s in (-eta,0,eta)])

def coeff(b,c,d):
    C,D=c.conjugate(),d.conjugate()
    return -2*b*(C @ D)+4*C*(b @ D)+4*D*(b @ C)

def average(polar):
    # Directly from the determinant of I+Y' eta (Y')^T for the two real components
    x=np.indices((9,9,9)).reshape(3,-1)*math.tau/9
    waves=(1j*np.exp(1j*K @ x)[:,:,None]*polar[:,None,:]).real
    Y=waves.transpose(1,2,0) @ K
    G=(Y*metric) @ Y.transpose(0,2,1)
    return float((np.trace(G,axis1=1,axis2=2)**2/8-np.linalg.det(G)/2).mean())

def testreader(a,reader,nums):
    b,c,d=reader
    p=np.array([a,b,c,d])
    def split(t):
        plus=p.copy()
        plus[1]*=t
        minus=plus.copy()
        minus[0]*=-1
        L,R=average(plus),average(minus)
        return (L+R)/2,(L-R)/2
    base,u=split(1.)
    base2,w=split(1j)
    norm=(abs(p)**2).sum(axis=1)
    pairs=(1-v @ v.T)**2*np.outer(norm,norm)/8
    G=a @ coeff(b,c,d)
    H=float(nums['J']*(pairs[1,2]+pairs[1,3]))
    E=float(nums['I']*w)
    P=float(H+nums['D']*u)
    ans=8*((P-H)/nums['D']-1j*E/nums['I'])
    return ans,dict(G=real(G),direct=real(ans),E=E,P=P,H=H,
                    err=float(max(abs(pairs.sum()/2-base),abs(base2-base),abs(ans-G))))

def chi(a):
    return float(-2*(a[0].conjugate()*a[1]).imag/(abs(a)**2).sum())

def intrinsic(a):
    t=np.arange(29)*math.tau/29
    y=np.exp(1j*t)[:,None]*a[None,:]
    d=(1j*y).real
    w=(d*d).sum(axis=1).mean()
    q=(y.real[:,0]*d[:,1]-y.real[:,1]*d[:,0]).mean()
    return float(q/w)

def series(a,nums):
    mix=(np.array([.5-.25j,.3+.2j]),np.array([1.,.1j]),np.array([.7j,.5]))
    readers=[(e,e,e),(f,f,f),(e,f,f),(e,e,f),mix,(1j*e,e,e),(1j*f,f,f)]
    rs=[testreader(a,o,nums) for o in readers]
    data=np.array([r[0] for r in rs])
    mat=np.array([coeff(*o) for o in readers])
    old=np.linalg.solve(mat[:2],data[:2])
    other=np.linalg.solve(mat[2:4],data[2:4])
    energy=(data[5:7].imag+1j*data[:2].imag)/6
    pred=old @ mat[4]
    diff=max(np.max(abs(z-a)) for z in [old,other,energy])
    return dict(input=real(a),records=[r[1] for r in rs],errors=[float(diff),float(abs(pred-data[4]))],
                predicted=real(pred),chi=chi(a),field=intrinsic(a),read=chi(old),
                matrices=real(mat[:4]),rank=[int(np.linalg.matrix_rank(mat[i])) for i in ([0,1],[2,3],[0,2])])

def geometry():
    times=(0,16,32)
    tubes={'A':(np.array([0.,0.,0.]),np.array([1.,0.,0.]))}
    for h in times:
        for i,k in enumerate('BCD',1):
            V=np.append(v[i],0)
            tubes[k+str(h)]=(np.array([h,0.,0. if i==1 else r])-h*V,V)
    keys=list(tubes)
    for k in keys:
        b,u=tubes[k]
        tubes['back'+k]=(b-24*u,-u)
    def at(k,t):
        b,u=tubes[k]
        return b+t*u
    def dist(i,j,t):
        return float(np.linalg.norm(at(i,t)-at(j,t)))
    def closest(i,j,l,h):
        b=tubes[i][0]-tubes[j][0]
        u=tubes[i][1]-tubes[j][1]
        t=np.clip(-b @ u/(u @ u),l,h) if u @ u else l
        return dist(i,j,t)
    start=min(dist(k,j,-12) for k in keys for j in keys if k!=j)
    inside=[]
    tips=[]
    future=[]
    for h in times:
        group=['A']+[k+str(h) for k in 'BCD']
        for k in tubes:
            if k not in group:
                inside.append(closest(group[1],k,h-4,h+4))
            for i in group[:2]:
                if k!=i:
                    for t in (h-4,h+4):
                        tips.append(dist(i,k,t))
                if k in keys and k!='A' and int(k[1:])>h:
                    future.append(float(np.linalg.norm(at(i,h+4)-at(k,-12)))-(h+4+12)-3)
    return dict(start=start,window=min(inside),tips=min(tips),future_gap=min(future),
                back_contact=closest('backB0','B16',-12,36))

def compute():
    rows=[integrals(n) for n in (48,96,192)]
    a=np.array([.8+.3j,-.4+.9j])
    U=np.array([[.6,-.8],[.8,.6]])
    return dict(geometry=geometry(),rows=rows,
                samples=[series(z,rows[-1]) for z in (a,1j*a,U @ a,a.conjugate(),e+j,e-j,e,-e)])
