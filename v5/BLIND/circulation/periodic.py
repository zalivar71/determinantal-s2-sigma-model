'''Separate spatially periodic branch. Regenerate before reading any stored results.'''
import numpy as np
from scipy.linalg import eigvals
import itertools,sys,json
from pathlib import Path
eta=np.diag([-1.,1.,1.,1.])
def need(c,k):
    if not c:raise ValueError(k)
def metric(X):
    g=eta+X.swapaxes(-2,-1)@X
    d=np.sqrt(-np.linalg.det(g))
    T=eta-d[...,None,None]*np.linalg.inv(g)
    return T,d
def charges(X,K):
    T,d=metric(X)
    # q and j in original coordinates use K=e3 x N
    current=np.einsum('...ij,...kj,...k->...i',T-eta,X,K)
    return T,current
from scipy.fft import fftn,ifftn
K=.6
zeta=np.exp(2j*np.pi/3.)
axes=(0,1,2)
def ft(x):return fftn(x,axes=axes,norm='forward')
def back(x):return ifftn(x,axes=axes,norm='forward')
def grid(n):
    v=np.rint(np.fft.fftfreq(n)*n)
    return np.stack(np.meshgrid(v,v,v,indexing='ij'),axis=-1)
def grad(x,k):
    return back(ft(x)[...,None]*k[...,None,:]*1j*K).real
def div(G,k):
    return back((ft(G)*k[...,None,:]*1j*K).sum(axis=-1)).real
def e3(n):return np.stack([-n[...,1],n[...,0],n[...,0]*0],-1)
def chart(psi):return np.stack([psi.real,psi.imag,np.sqrt(1.-abs(psi)**2)],-1)
def compute(N,G,o):
    rot=e3(N);V=o*rot
    A=np.eye(3)+G @ G.swapaxes(-1,-2)-V[...,None]*V[...,None,:]
    d=np.sqrt(np.linalg.det(A));L=np.linalg.inv(A)*d[...,None,None]
    Pi=(L @ V[...,None])[...,0]
    return d,L @ G,Pi
def lim(x):return float(np.max(np.abs(x)))
def residual(psi,k,o,report=False):
    N=chart(psi);G=grad(N,k)
    d,Y,Pi=compute(N,G,o)
    R=div(Y,k)-o*e3(Pi)
    C=R[...,0]+1j*R[...,1]-psi*R[...,2]/N[...,2]
    if not report:return C
    # Extra vector residual and comparison to inverse space-time metric.
    tang=R-N*(N*R).sum(axis=-1)[...,None]
    X=np.concatenate([(o*e3(N))[...,None],G],axis=-1)
    T,qj=charges(X,e3(N))
    U=G.swapaxes(-1,-2)@Y
    h=d+o*(Pi*e3(N)).sum(axis=-1)
    S=-(G*Pi[...,None]).sum(axis=-2)
    j=-(Y*e3(N)[...,None]).sum(axis=-2)
    b=float((d-U[...,0,0]).mean());a=np.sqrt(1.-b*b)
    w=h-b-a*qj[...,0]
    Tm=T[...,1:,1:]-(1.-b)*np.eye(3)
    J=S-a*j
    errors=max(lim(Tm-U+(d-b)[...,None,None]*np.eye(3)),lim(h-T[...,0,0]-1.),
               lim(S-T[...,0,1:]),lim(j-qj[...,1:]),lim(S-o*j))
    need(errors<4e-11 and d.min()>.9 and w.min()>0 and N[...,2].min()>.85,'metric')
    need(lim(Tm.mean(axis=axes))<1e-12 and max(lim(S.mean(axis=axes)),lim(j.mean(axis=axes)))<1e-12,'mean')
    face=Tm[0,...,0,0]
    need(max(lim(J[0,...,0]),lim(Tm[0,...,0,1:]))<1e-12,'mirror')
    return dict(residual=lim(C),extrinsic=lim(tang),real_metric_error=errors,
                stress=lim(Tm.mean(axis=axes)),pmean=lim(S.mean(axis=axes)),
                W=float(w.mean()*(2*np.pi/K)**3),q=float(qj[...,0].mean()*(2*np.pi/K)**3),
                minD=float(d.min()**2),minN3=float(N[...,2].min()),
                a=float(a),b=b,facelow=float(face.min()),facehigh=float(face.max()),facemean=float(face.mean()),
                flux=lim(J[0,...,0]),peak=float(np.linalg.norm(J,axis=-1).max()))
def solve(e,n,m):
    need(2*m<n-1,'dealias')
    k=grid(n);nu=(k*k).sum(axis=-1);low=(nu!=1)&(abs(k).max(axis=-1)<=m)
    x,y,z=np.meshgrid(*([2.*np.pi*np.arange(n)/n]*3),indexing='ij')
    F=np.cos(x)+zeta*np.cos(y)+zeta**2*np.cos(z)
    base=e*ft(F);base[nu!=1]=0.
    coef=base.copy();o=K
    for i in range(45):
        R=residual(back(coef),k,o)
        if i==0:raw=lim(R)
        c=ft(R);q=float(np.mean((R*np.conj(F)).real))/1.5
        den=(K*K*nu-o*o)
        step=np.zeros_like(coef);step[low]=c[low]/den[low]
        new=np.sqrt(o*o-q/e)
        if max(abs(o-new),lim(step)/e)<2e-14:break
        o=new;coef+=step
    need(i<44,'iteration')
    return coef,o,raw,i

c=sys.modules[__name__]
def background(k,e,n):
    c.K=k
    h,o,_,_=c.solve(e,n,min(8,(n-2)//2))
    psi=c.back(h);N=c.chart(psi)
    G=c.grad(N,c.grid(n));d,Y,Pi=c.compute(N,G,o)
    R=c.div(Y,c.grid(n))[...,2]
    return psi,o,N.reshape(-1,3),G.reshape(-1,3,3),R.ravel()
def base(n,order,odd):
    vr=2.*np.pi*np.arange(n)/n
    x=np.stack(np.meshgrid(vr,vr,vr,indexing='ij'),axis=-1).reshape(-1,3)
    if odd:
        need(order==1,'odd')
        val=np.sqrt(2)*np.concatenate((np.cos(x),np.sin(x)),axis=1)
        gr=np.concatenate((-np.sin(x)[...,None]*np.eye(3),np.cos(x)[...,None]*np.eye(3)),axis=1)*np.sqrt(2)
    else:
        mm=np.array([v for v in itertools.product(range(order+1),repeat=3)
                if sum(v)%2 and sum(v)<=order])
        phase=x[:,None,:]*mm[None,...]
        scale=np.sqrt(1.+(mm!=0))
        v=np.cos(phase)*scale
        val=v.prod(-1);gr=np.zeros((*val.shape,3))
        for i in c.axes:
            gr[:,:,i]=-scale[:,i]*mm[:,i]*np.sin(phase[:,:,i])*v[:,:,(i+1)%3]*v[:,:,(i+2)%3]
    need(lim(val.T @ val/len(x)-np.eye(val.shape[1]))<1e-12,'orthogonal')
    return val,gr
def full(a,bk,N,G,o,R,k,Q,period):
    # Derivative in chart components 1,2. Assemble local 10x10 constitutive map.
    num=len(N);Id=np.eye(2)
    X=np.concatenate([(o*c.e3(N))[...,None],G],axis=-1)
    sig=np.array([-1.,1.,1.,1.])
    B=np.eye(3)+(X*sig)@X.transpose(0,2,1)
    d=np.sqrt(np.linalg.det(B))
    L=d[:,None,None]*np.linalg.inv(B)
    Y=(L @ X)*sig
    Z=np.zeros((num,3,2)); Z[:,:2,:]=Id;Z[:,2,:]=-N[:,:2]/N[:,2,None]
    LZ=np.zeros((num,3,2,3))
    LZ[:,2]=-G[:,:2]/N[:,2,None,None]+N[:,:2,None]*G[:,2,None,:]/N[:,2,None,None]**2
    # local channel order u1,u2, (du1,du2) for x,y,z,t
    D=np.zeros((num,10,3,4))
    D[:,:2,:,0]=o*c.e3(Z.transpose(0,2,1));D[:,:2,:,1:]=LZ.transpose(0,2,1,3)
    for i in range(4):D[:,2+2*i:4+2*i,:,(i+1)%4]=Z.transpose(0,2,1)
    C=(D*sig)@X[:,None,:,:].swapaxes(-2,-1)
    dk=(D*Y[:,None,:,:]).sum(axis=(-1,-2))
    deriv=dk[...,None,None]*Y[:,None,:,:]/d[:,None,None,None]+(L[:,None,:,:]@D)*sig-(
              L[:,None,:,:]@(C+C.swapaxes(-1,-2))@Y[:,None,:,:])/d[:,None,None,None]
    raw=-deriv.reshape(num,10,12)@D.reshape(num,10,12).swapaxes(1,2)
    raw[:,:2,:2]-=(Z.swapaxes(1,2)@Z)*(R/N[:,2])[:,None,None]
    need(lim(raw-raw.swapaxes(1,2))<2e-11,'hessian')
    deg=a.shape[1]
    dtype=float if period else complex
    f=np.zeros((num,10,4*deg),dtype=dtype)
    for i in range(2):
        f[:,i,i:2*deg:2]=a;f[:,8+i,2*deg+i::2]=a
        for z in range(3):
            f[:,2+2*z+i,i:2*deg:2]=k*bk[...,z]+(0. if period else 1j*Q[z]*a)
    return f.reshape(-1,4*deg).conj().T@(raw @ f).reshape(-1,4*deg)
def hessian(data,k,e,n,order=1,odd=False,mod=(0.,0.,0.),spec=False):
    psi,o,N,G,R=data;a,bk=base(n,order,odd)
    Q=e**2*k*np.array(mod)
    period=lim(Q)==0;d=a.shape[1]*2
    t=sum(full(a[i:i+200],bk[i:i+200],N[i:i+200],G[i:i+200],o,R[i:i+200],k,Q,period)
          for i in range(0,n**3,200))/n**3
    need(lim(t-t.T.conj())<3e-11,'projection')
    A=t[:d,:d];B=t[:d,d:];C=t[d:,d:]
    gyro=B-B.T.conj()
    need(np.linalg.eigvalsh(C)[0]>.85,'time')
    # First order evolution for shape and time derivative.
    M=np.vstack((np.hstack((np.zeros((d,d)),np.eye(d))),np.linalg.solve(C,np.hstack((A,gyro)))))
    f=eigvals(M)
    slow=f[abs(f)<.13*k]
    need(len(slow)==(12 if odd else 6),'kernel')
    if spec:return slow/e**2
    chosen=slow[np.argmax(slow.real)]
    return dict(growth=float(max(slow.real)),rate=float(chosen.real/e**2),
                imag=float(abs(chosen.imag)/e**2),peak=float(max(f.real)/e**2))
def predict(k):
    z=k*k;disc=12*(2*z-1)*(4*z-1)
    return float(k*np.sqrt(max(0.,-disc))/8)
def newpair(k):
    B=2*k*k-1.
    if abs(B)<1.e-12:B=0.
    del2=abs(B*(1.-B))/(16*(1+abs(B))) if B!=0 else .25
    D=B-del2
    sign=np.array([[0.,1.],[1.,0.]])
    C=np.sqrt(3.)*B/2.*np.array([[0.,1.],[-1.,0.]])
    I=D*np.eye(2)
    H=np.block([[I-.5*sign,C],[-C,I-B*.5*sign]])
    M=H[[2,3,0,1]]*([1.,1.,-1.,-1.]*np.eye(4)).diagonal()[:,None]
    need(np.linalg.det(H)<0,'sign')
    return del2,float(np.max(eigvals(M).real)*k/2.)
def checkpair(k,e,n):
    b=background(k,e,n);d,want=newpair(k)
    F=hessian(b,k,e,n,1,True,(np.sqrt(d)/e,0.,0.),True)
    P=F[abs(F.imag)<.5*k*np.sqrt(d)/e]
    need(len(P)==8,'polarization')
    return float(max(P.real)),float(max(F.real))

def diagonal(k,e):
    n=14
    b=background(k,e,n)
    x=k*k;d=(max(x,2*x-1)+max(0.,min(x,2*x-1)))*.5
    def run(z):
        f=hessian(b,k,e,n,1,True,(z,z,0.),True)
        return float(max(f.real))
    return dict(k=k,e=e,false_want=float(.5*k*np.sqrt(-(x-d)*(2*x-1-d))),
                wrong_scale=run(np.sqrt(.5*d)),actual=run(np.sqrt(.5*d)/e),
                outside=run(np.sqrt(.5*(1+max(x,2*x-1)))/e))
def run():
    k=.6
    even=[]
    for e,n,m in [(.02,14,3),(.01,16,3),(.12,12,1),(.12,14,3),(.12,18,5),(.12,20,5),
                  (.12475260814509305,18,5)]:
        b=background(k,e,n)
        p=hessian(b,k,e,n,m)
        even.append(dict(k=k,e=e,n=n,m=m,want=predict(k),g=p['growth'],rate=p['rate']))
    need(abs(even[1]['rate']-predict(k))<1e-5 and abs(even[4]['g']-even[5]['g'])<1e-8,'same period')
    failed=[diagonal(k,e) for k in [.4,.6,.8,1.15]for e in [.012,.006]]
    # First absolute-gap check >.03 was incorrect at .4 (.04932-.03859).
    need(min(abs(s['actual']/s['false_want']-1.)for s in failed)>.2,'old failure')
    axial=[]
    for k in [.4,.6,float(np.sqrt(.5)),.8,1.15]:
        d,g=newpair(k)
        low,any1=checkpair(k,.006,12)
        high,any2=checkpair(k,.003,12)
        high2,any3=checkpair(k,.003,16)
        need(abs(high2-g)<3.e-6 and abs(high-g)<.32*abs(low-g) and abs(high2-high)<3e-9,'axial')
        axial.append(dict(k=k,d=d,want=g,e006=low,e003=high,e003fine=high2,allmax=[any1,any2,any3]))
    return dict(even=even,first=failed,axial=axial)

def verify(a,b):
    if isinstance(a,dict):
        need(a.keys()==b.keys(),'keys')
        for k in a:verify(a[k],b[k])
    elif isinstance(a,list):
        need(len(a)==len(b),'length')
        for x,y in zip(a,b):verify(x,y)
    else:need(abs(a-b)<2e-8+2e-6*abs(b),'rate')
if __name__=='__main__':
    results=run()
    K=.6
    h,o,_,_=solve(.02,16,7)
    part=residual(back(h),grid(16),o,True)
    need(part['extrinsic']<1e-8 and part['facelow']<0<part['facehigh'],'balance')
    verify(results,json.loads(Path(__file__).with_suffix('.json').read_text()))
    print('PASS periodic branch | spectral projection, rejected diagonal estimate and axial tests',part['stress'],results['even'][1]['rate'])
