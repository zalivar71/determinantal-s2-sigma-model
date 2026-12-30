from pathlib import Path
import numpy as np
import json

root=Path(__file__).resolve().parents[1]
def encode(z):
    return json.dumps(z,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

M=np.array([6+2j,-2-6j,-4+4j])/np.sqrt(2.)
T=np.array([M[0],(M[1]-M[2])/np.sqrt(3)])
count=96
delta=2*np.pi/count
gauss=np.polynomial.legendre.leggauss

def F(q):
    return np.exp(1-1/np.maximum(1.-q,1.e-6))

def winding(q):
    return np.angle(np.roll(q,-1)*q.conj()).sum()/(2*np.pi)

def trial(n):
    axis=(np.arange(n)+.5)*2/n-1
    x,y=np.meshgrid(axis,axis)
    x,y=x.ravel(),y.ravel()
    dr=(2/n)**2
    z,wz=gauss(n//2)
    wz=wz*np.sqrt(2)
    z=(z+1)/np.sqrt(2)
    v,wv=gauss(3*n)
    D=[]
    freq=0.
    total=0.
    for u,w in zip(z,wz):
        a=(x*x+y*y)[:,None]+(u+v)**2+v*v
        base=F((x*x+y*y)[:,None]+(u+2*v)**2)*wv
        def weight(c):
            g=2*c[:,None]*v
            return (base*F(a+g)*F(a-g)).sum(axis=1)
        W=np.stack([weight(x),weight(.5*x+np.sqrt(.75)*y),weight(-.5*x+np.sqrt(.75)*y)])
        P=(M @ W).reshape(n,n)
        total+=w*dr*np.sum(abs(P)**2)/128
        freq+=w*np.pi**2*np.sum(abs(np.fft.fft2(P)*dr)**2)/(512*np.pi**2)
        D.append(W[0])
    D=np.array(D)*dr
    m=D @ (y*y-x*x)
    J=(m*m) @ wz
    # Subtract the constant before summation for the coherent case.
    s,ws=gauss(3)
    s=(3+s)/16
    ws=ws*s/16
    h,wh=gauss(3)
    mid=np.arange(count)*delta
    phi=(mid[:,None]+h*delta/2).ravel()
    kx=(s[:,None]*np.cos(phi)).ravel()
    ky=(s[:,None]*np.sin(phi)).ravel()
    A=-2*np.sin((kx[:,None]*x+ky[:,None]*y)/2)**2
    Dk=(D @ A.T).reshape(len(z),len(s),len(phi))
    terms=np.array([np.roll(Dk,i*len(phi)//6,axis=-1) for i in range(3)])
    pred=(3/8)*m[:,None,None]*s[None,:,None]**2*(T[0]*np.cos(2*phi)+T[1]*np.sin(2*phi))
    cw=wz[:,None,None,None]*ws[None,:,None,None]*(wh*delta/2)[None,None,None,:]/(512*np.pi**2)
    def integrate(U):
        return (cw*U.reshape(len(z),len(s),count,3)).sum(axis=(0,1,3))
    C=J*delta*(.25**6-.125**6)/6*(3/8)**2/(512*np.pi**2)
    rows=[]
    for i,vec in enumerate([M,np.repeat(M[2],3),np.array([0.,M[1],M[2]])]):
        U=np.einsum('i,ijkl->jkl',vec,terms)+vec.sum()*D.sum(axis=1)[:,None,None]
        q=integrate(U**2)
        E=integrate(abs(U)**2)
        noise=np.exp(1j*mid*29)*C
        rows.append(dict(index=winding(q),corrupt=winding(q+noise),minimum=min(abs(q))/C,
                         energy=E.sum(),trace=E.tolist(),fourth=abs(E @ np.exp(4j*mid))/E.sum(),peak=E.max(),low=E.min(),q=np.stack([q.real,q.imag],axis=1).tolist()))
        if not i:
            err=max(abs(q-integrate(pred**2)))/C
            diff=np.sqrt(integrate(abs(U-pred)**2).sum()/integrate(abs(pred)**2).sum())
            mask=m>m.max()*1.e-5
            point=np.max((abs(U-pred)/((3/8)*s[None,:,None]**2*np.sqrt(64/3)))[mask]/m[mask,None,None])
    return dict(n=n,J=J,C=C,rows=rows,err=err,diff=diff,point=point,full=total,transform=freq)

def compute():
    t,w=gauss(96)
    r=(t+1)/2
    return dict(price=7*np.pi*(w @ (r*r*F(r*r)**2)),grid=[trial(n) for n in (24,36,48)])
