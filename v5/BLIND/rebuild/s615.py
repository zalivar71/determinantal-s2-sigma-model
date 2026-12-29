from copy import deepcopy
from math import pi, exp, sqrt, cos
import numpy as np


def need(v, name):
    if not v:
        raise ValueError(name)


def norm(x):
    return float(np.max(np.abs(x)))


def phase(n):
    return (2*pi/n)*np.arange(n)


def jets(u,v):
    d=np.sqrt(1-u*u)
    e=np.sqrt(1-v*v)
    J=(d+e)/2
    V=(e-d)/2
    Y=(v-u)/(2*J)
    U=(v+u)/2-V*Y
    D=1-U*U+Y*Y
    return J,V,Y,U,D


def stress(b):
    return np.array([1-b,1-(b+1/b)/2,(3-2*b-1/b)/3])


def coeff(b):
    return np.array([b*(1-b*b),-(1-b*b)**2/(4*b),2*(1-b*b)*(2*b*b-1)/(9*b)])


def compare(b):
    L=2*pi*b
    act=2*pi*pi*(1-b*b)
    def moved(h):
        Z=L*np.exp(np.array([1.,0.,1/3])*h)
        S=np.exp(np.array([0.,1.,2/3])*h)
        t=np.sqrt(Z*Z+2*act/S)
        return S*(t-Z),stress(Z/t).diagonal()
    h=1e-4
    E1,P1=moved(h)
    E2,P2=moved(-h)
    return norm((E2-E1)/(2*h*L)-stress(b)),norm((P2-P1)/(2*h)-coeff(b))


def cell(kind,n):
    t=phase(n)[:,None]
    x=phase(n)[None,:]
    if kind in (1,3):
        m=int(kind)
        u=.4*np.cos(x-t)
        v=.4*np.cos(m*(x+t))
        b=np.sqrt(1-.16*np.cos(phase(1024))**2).mean()
    else:
        b=kind
        lo,hi=0.,10.
        c=np.cos(phase(1024))
        for _ in range(60):
            mid=(lo+hi)/2
            if (1/np.cosh(mid*c)).mean()>b:
                lo=mid
            else:
                hi=mid
        u=np.tanh(mid*np.cos(x-t))
        v=np.tanh(mid*np.cos(x+t))
    J,V,Y,U,D=jets(u,v)
    R=np.sqrt(D)
    P=U/R
    H=P*U+R
    p=-P*Y
    z=1-R+Y*Y/R
    tr=1-R
    E=2*pi*np.mean(J*(H-1))
    A=4*pi*pi*np.mean(J*P*U)
    pz=np.mean(J*z)/b
    pt=np.mean(J*tr)/b
    h2=2*np.mean(J*J*(P*P-Y*Y)*np.cos(2*t))
    q=norm((J*P).mean(axis=1))
    mom=norm((J*p).mean(axis=1))
    err=max(norm([q,mom,E-2*pi*(1-b),A-2*pi*pi*(1-b*b),pz-stress(b)[0],pt-stress(b)[1]]),
            norm((J*(H-1)).mean(axis=1)*2*pi-E))
    de,dk=compare(b)
    return dict(kind=kind,n=n,b=float(b),E=float(E),action=float(A),Pz=float(pz),Pt=float(pt),
                Pvol=float((pz+2*pt)/3),Kvol=float(coeff(b)[2]),harm=float(h2),err=err,
                de=de,dk=dk,Dmin=float(D.min()))


def primitive(y,h):
    return h*np.r_[0.,np.cumsum((y[1:]+y[:-1])/2)]


def free(k,pts):
    s=np.linspace(-3,3,6*k*pts+1)
    c=np.cos(phase(256))
    def env(x):
        return .25+.55*np.exp(-x*x)
    def b(x):
        return np.sqrt(1-(env(x)*c)**2).mean()
    A=env(s)
    u=A*np.cos(s*k)
    d=np.sqrt(1-u*u)
    avg=np.zeros_like(A)
    for r in c:
        avg+=np.sqrt(1-(A*r)**2)/len(c)
    Z=primitive(d-avg,1/(k*pts))
    angle=primitive(u,1/(k*pts))
    x=.8
    ap=-1.1*x*np.exp(-x*x)
    acc=np.mean(-env(x)*ap*c*c/np.sqrt(1-(env(x)*c)**2))
    h=1.e-5
    def T(x):
        return 1-1/(1/b(x))
    alt=(T(x-h)-T(x+h))/(2*h)
    zerr=norm(Z-Z[len(s)//2])
    terr=float((angle.max()-angle.min())/2)
    d0=np.sqrt(1-(env(0.)*c)**2)
    initial=np.mean(d0*(1-d0))/d0.mean()
    return dict(k=k,pts=pts,z=zerr,theta=terr,acc=float(acc),gap=float(abs(alt-acc)),
                instant=float(initial),avg=float(stress(b(0))[1]))


def blind(q2):
    def pot(v):
        J,V,Y,U,D=jets(.71,v)
        g=np.array([[U*U-1,U*Y],[U*Y,1+Y*Y]])
        d=np.array([U,Y])
        return J*np.sqrt(D)*(q2-d @ np.linalg.solve(g,d))
    return dict(q2=q2,diff=float(pot(-.52)-pot(.52)),ref=-(2-q2)*.71*.52)


def evolve(k,m,eps,N):
    periods=25 if eps==.16 else 100
    nt=N*2
    dt=2*pi/nt
    t=phase(nt)[:,None]
    x=phase(N)[None,:]
    u=eps*np.cos(x-t)
    v=eps*np.cos(m*(x+t))
    J,V,Y,U,D=jets(u,v)
    # From the determinant in laboratory coordinates, then change variables.
    potential=(1+eps**2/4)*J*np.sqrt(D)+J*(U*U-Y*Y)/(k*k*np.sqrt(D))
    kick=dt/2*(potential-1)
    w=np.sqrt(1+np.fft.fftfreq(N,1/N)**2)
    C=np.cos(w*dt)
    S=np.sin(w*dt)
    y=np.ones(N)
    p=-y.copy()
    for _ in range(periods):
        for i in range(nt):
            p-=kick[i]*y
            z=np.fft.fft(y+1j*p)
            # separate transforms of the two real columns
            rev=np.conj(z[::-1])
            other=np.r_[rev[-1],rev[:-1]]
            a=(z+other)/2
            b=(z-other)/(2j)
            state=np.fft.ifft((C-1j*w*S)*a+(S/w+1j*C)*b)
            y=state.real.copy()
            p=state.imag-kick[(i+1)%nt]*y
    slow=2*pi*periods*eps**2
    cm=(1/(2*k*k)-.25) if m==1 else 0.
    goal=exp(cm*slow/4)
    minus=float((y-p).mean()/2)
    plus=float((y+p).mean()/2)
    side=float(np.sqrt(np.var(y)+np.var(p)))
    return dict(k=k,m=m,eps=eps,N=N,periods=periods,goal=goal,minus=minus,plus=plus,
                side=side,err=max(abs(minus-goal),abs(plus)))


def compute():
    return dict(cells=[cell(kind,n) for kind in (1,3,.4,.6,.8) for n in (96,192)],
                limits=[free(k,n) for k in (16,32,64) for n in (64,128)],
                blind=[blind(i) for i in (1,2,3)],
                waves=[evolve(k,m,e,n) for k,m in [(1.,1),(1.,3),(sqrt(2),1),(2.,1)]
                       for e in (.16,.08) for n in (32,64)])


def audit(d):
    cells,limits,tests,waves=[d[k] for k in ('cells','limits','blind','waves')]
    need([len(cells),len(limits),len(tests),len(waves)]==[10,6,3,16],'count')
    for i,r in enumerate(cells):
        b=r['b']
        need(r['Dmin']>0 and r['err']<2e-7 and max(r['de'],r['dk'])<2e-6,'stress')
        need(norm([r['action']-2*pi*pi*(1-b*b),r['E']-2*pi*(1-b),r['Pz']-1+b,
                   r['Pt']-stress(b)[1],r['Pvol']-stress(b)[2],r['Kvol']-coeff(b)[2]])<2e-7,'cost')
        if i%2:
            need(max(abs(r[f]-cells[i-1][f]) for f in ('E','action','Pz','Pt','harm'))<2e-7,'mesh cell')
    need(max(abs(cells[1][k]-cells[3][k]) for k in ('E','action','Pz','Pt','b'))<2e-7,'equal')
    need(abs(cells[1]['harm']-.08)<2e-7 and abs(cells[3]['harm'])<2e-7,'coherence')
    need(cells[5]['Pvol']<0<cells[7]['Pvol'] and cells[7]['Kvol']<0<cells[9]['Kvol'],'signs')
    for i,r in enumerate(limits):
        need(max(r['z'],r['theta'])<2/r['k'] and r['gap']<1e-7 and r['instant']>0>r['avg'],'limit')
        if i%2:
            need(max(abs(r[f]-limits[i-1][f]) for f in ('z','theta'))<.001/r['k'],'mesh free')
    for f in ('z','theta'):
        need(limits[-1][f]<.4*limits[1][f],'envelope')
    need(all(abs(r['diff']-r['ref'])<1e-11 for r in tests) and abs(tests[1]['diff'])<1e-11
         and tests[0]['diff']<-.1 and tests[2]['diff']>.1,'probe')
    for i,r in enumerate(waves):
        need(r['side']>1e-10 and r['err']==max(abs(r['minus']-r['goal']),abs(r['plus'])),'wave')
        if i%2:
            need(max(abs(r[f]-waves[i-1][f]) for f in ('minus','plus'))<.006,'mesh probe')
    first=max(r['err'] for r in waves[1::4])
    last=max(r['err'] for r in waves[3::4])
    need(last<min(.015,first/2) and waves[3]['minus']>1.05 and waves[-1]['minus']<.95,'response')
    return dict(early=first,late=last,price=max(r['err'] for r in cells),
                gain_mesh=max(abs(waves[i][f]-waves[i-1][f]) for i in range(1,len(waves),2)
                              for f in ('minus','plus')))


def mutations(d):
    for name,i,key,val in [('cells',1,'action',0.),('cells',2,'Pt',1.),
                           ('blind',1,'diff',1.),('waves',3,'minus',.7)]:
        b=deepcopy(d)
        b[name][i][key]=val
        yield b
