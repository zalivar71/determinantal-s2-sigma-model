from copy import deepcopy
import numpy as np

W=.8


def need(x,key):
    if not x:
        raise ValueError(key)


def jets(s):
    x=s/W
    k=np.abs(x)<1.
    z=np.where(k,x,0.)
    c=1./(1.-z*z)
    g=np.where(k,np.exp(1.-c),0.)
    l=-2*z*c*c
    m=-2*c*c-8*z*z*c**3
    return z*g,g*(1+z*l)/W,g*(2*l+z*(l*l+m))/W**2


def integral(n,center,inner=4):
    a=((np.arange(n)+.5)*2/n-1)*W
    p=a[:,None]-inner
    q=a[None,:]+center
    r=(q-p)/2
    A,Ap,_=jets(p+inner)
    B,Bq,Bqq=[2*v for v in jets(q-center)]
    weight=(2*W/n)**2/4
    kernel=weight*np.sum(A*B**2*(1/r**6+.5/r**4))
    # Direct source in t,r from the Hessian of B(q)/r.
    ut=Ap/r
    ur=-ut-A/r**2
    v=B/r
    vt=Bq/r
    vr=vt-v/r
    vtt=Bqq/r
    vtr=vtt-vt/r
    vrr=vtt-2*vr/r
    xt=2*(-vt*vtt+vr*vtr)
    xr=2*(-vt*vtr+vr*vrr)
    direct=weight*np.sum(r*(xt*ut-xr*ur+2*v*(-ut*vt+ur*vr)))
    lead=8*(2*W/n)**2*np.sum((p+inner)*A)*np.sum(B*B)/(center+inner)**5
    return dict(n=n,center=center,inner=inner,K=float(kernel),direct=float(direct),
                asym=float(lead),ratio=float(kernel/lead))


def pad(x):
    y=np.empty((x.shape[0],x.shape[1]+6),complex)
    y[:,3:-3]=x
    y[:,:2]=-x[:,1::-1]
    y[:,2]=0
    y[:,-3:]=0
    return y


def first(x,n):
    return (n/60)*((x[:,6:]-x[:,:-6])-9*(x[:,5:-1]-x[:,1:-5])
                   +45*(x[:,4:-2]-x[:,2:-4]))


def second(x,n):
    return (n*n/180)*(2*(x[:,6:]+x[:,:-6])-27*(x[:,5:-1]+x[:,1:-5])
                      +270*(x[:,4:-2]+x[:,2:-4])-490*x[:,3:-3])


def dot(x,y):
    return x.real*y.real+x.imag*y.imag


def evolve(n,h,box=16,mode='plus'):
    r=np.arange(1,n*box+1,dtype=float)/n
    rr=r*r
    ir=1/r
    step=.5/n
    b={'plus':(1+1j)/np.sqrt(2.),'mirror':(1-1j)/np.sqrt(2.),
       'aligned':1.,'off':0.}[mode]
    V=2*h*(.3*jets(2-r)[1]+np.array([[1.],[-1.]])*jets(4-r)[1]
           +2*b*jets(r-6)[1])
    V=V.astype(complex)
    U=V*0.
    charge=4*np.pi*np.max(abs((r*V).sum(axis=1)))/n
    minD=1.
    minZ=1.
    drift=0.

    failure={}

    def rhs(u,v,observe=False):
        nonlocal minD,minZ
        x=u*ir
        p=v*ir
        upad=pad(u)
        xr=(first(upad,n)-x)*ir
        zz=1-dot(x,x)
        if not np.all(zz>0):
            if not failure:
                failure.update(tick=tick,radius=float(r[np.argmin(zz)%len(r)]))
            return (0.,0.)
        zx=dot(x,xr)
        zp=dot(x,p)
        f=dot(xr,xr)+zx*zx/zz
        j=dot(p,p)+zp*zp/zz
        k=dot(xr,p)+zx*zp/zz
        w=f+j+k*k
        H=np.sqrt(1+w)
        if observe:
            minD=min(minD,float(np.min((1+f)**2/(1+w))))
            minZ=min(minZ,float(zz.min()))
            return w/(H+1)
        correction=rr*(k*p-xr*(w/(H+1)))/H
        return (v+k*r*xr)/H,second(upad,n)+first(pad(correction),n)*ir+u*(f-j)/H

    def energy(y):
        return 4*np.pi*(rr*y).sum(axis=1)/n

    y=rhs(U,V,True)
    gap=np.max(abs(y[0]-y[1]))
    E=energy(y)
    record={}
    for tick in range(1,16*n+1):
        a,b1=rhs(U,V)
        c,d=rhs(U+a*(step/2),V+b1*(step/2))
        f,g=rhs(U+c*(step/2),V+d*(step/2))
        i,j=rhs(U+f*step,V+g*step)
        if failure:
            break
        U+=(step/6)*(a+2*c+2*f+i)
        V+=(step/6)*(b1+2*d+2*g+j)
        if tick%n==0:
            obs=rhs(U,V,True)
            if failure:
                break
            en=energy(obs)
            drift=max(drift,float(np.max(abs(en/E-1))))
        if tick in (10*n,14*n,16*n):
            t=tick//(2*n)
            R=9 if t==8 else 8
            ab=U[:,R*n-1].imag
            record[str(t)]=dict(R=R,Yplus=float(ab[0]),Yminus=float(ab[1]),
                                scaled=float((ab[0]-ab[1])/h**3))
    return dict(failure=failure,n=n,h=h,box=box,mode=mode,charge=float(charge),gap=float(gap),
                E=float(E[0]),minD=minD,minZ=minZ,drift=drift,read=record)


def suite(h):
    rows=[evolve(n,h) for n in (32,64,128)]
    rows+=[evolve(128,h/2),evolve(128,h,18)]
    rows+=[evolve(64,h,mode=m) for m in ('mirror','aligned','off')]
    return rows


def compute():
    quad=[integral(n,c) for c in (6,10) for n in (128,256,512)]
    quad+=[integral(512,c,2) for c in (6,10)]
    quad+=[integral(512,c) for c in (80,160)]
    return dict(quad=quad,initial=suite(.06),runs=suite(.003))


def audit(d):
    q=d['quad']
    y=d['runs']
    need(len(q)==10 and len(y)==8,'rows')
    for i in [0,3]:
        for row in q[i+1:i+3]:
            need(row['K']>0 and abs(row['direct']/row['K']-1)<2e-6,'jet')
        need(abs(q[i+1]['K']/q[i+2]['K']-1)<1e-8,'quad')
    need(abs(q[-1]['ratio']-1)<.01,'far')
    K=q[2]['K']
    c=K/q[6]['K']
    contrast=1-c*q[7]['K']/q[5]['K']
    need(abs(contrast)>.01,'second probe')
    need(len(d['initial'])==8 and all(r['failure'] for r in d['initial']),'failure retained')
    for r in y:
        need(not r['failure'],'complete')
        need(r['minD']>0 and r['minZ']>0 and r['gap']==0,'branch')
        if r['n']==128:
            need(r['drift']<.001 and r['charge']<1e-8,'sums')
    tests=[]
    for t in ('5','7','8'):
        a,b,g,f,h,m,l,o=[r['read'][t]['scaled']/K for r in y]
        tests.append(dict(t=int(t),coarse=a,medium=b,fine=g,half=f,
                          box=abs(h-g),grid=abs(g-b),mirror=abs(b+m)))
        need(abs(h-g)<.001 and abs(g-b)<.05,'grid/box')
        need(g>0 and abs(f-1)<.05,'coefficient')
        need(max(abs(b+m),abs(l),abs(o))<1e-6,'symmetry')
    return dict(K=K,c=c,contrast=contrast,tests=tests)


def mutations(d):
    for part in ('jet','read','box','control','charge'):
        bad=deepcopy(d)
        if part=='jet':
            bad['quad'][2]['direct']*=-1
        elif part=='charge':
            bad['runs'][2]['charge']=.5
        else:
            bad['runs'][dict(read=3,box=4,control=6)[part]]['read']['7']['scaled']=1.
        yield bad
