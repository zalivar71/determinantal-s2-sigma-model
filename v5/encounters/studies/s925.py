from pathlib import Path
import json
import sympy as s

p=Path(__file__).resolve().parents[1]

def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def zero(*args):
    out=[]
    for a in args:
        if s.factor(a)!=0:
            raise ValueError(s.factor(a))
        out.append(0)
    return out

def compute_data():
    t,r,l,q,K=s.symbols('t r l q K',real=True)
    data={}
    def test(name,T,R,d,Q,J,dt):
        data[name]=zero(1+R**2-T**2-d**2,T-Q*d,R+J*d,dt(Q)+s.diff(J,r)+2*J/r)
    test('still',q/s.sqrt(1+q*q),0,1/s.sqrt(1+q*q),q,0,lambda x:s.diff(x,t))
    M=(1+q*q)**s.Rational(2,3)
    J=l*M*r
    d=1/s.sqrt(1+q*q-J**2)
    theta=1/(l*M*d)
    dt=lambda x:-3*l*M*s.diff(x,q)
    test('uniform',dt(theta),s.diff(theta,r),d,q,J,dt)
    dt=lambda x:s.diff(x,t)
    Z=t*t-r*r
    P=1/s.sqrt(Z+K*K*Z**4)
    test('cone',dt(Z)*P/2,s.diff(Z,r)*P/2,K*Z**2*P,t/(K*Z**2),r/(K*Z**2),dt)
    theta=s.sqrt(t*t+r*r/2)
    test('annulus',dt(theta),s.diff(theta,r),s.sqrt(3)*r/(2*theta),
         2*t/(s.sqrt(3)*r),-1/s.sqrt(3),dt)
    # Central comparison at a common regular epoch, positive sign.
    Q=t/(K*Z**2)
    t0={K:s.Rational(1,8),t:2,r:0}
    H=l*M/q
    init={q:1,l:1/(2*2**s.Rational(2,3))}
    data['center']=[float(x.subs(init)) for x in (q,H,-3*l*M,(-3*l*M)*s.diff(-3*l*M,q))]+[
        float(x.subs(t0)) for x in (Q,1/t,dt(Q),dt(dt(Q)),s.diff(Q,r,2))]
    data['zeros']=[float(j.subs({q:0,l:1,r:s.Rational(1,2),K:8,t:0}))
                   for j in (q,J,Q,r/(K*Z**2),2*t/(s.sqrt(3)*r),-1/s.sqrt(3))]
    data['unit']=[float(x.subs({t:1,r:2})) for x in
                  (2*t/(s.sqrt(3)*r),-1/s.sqrt(3),s.sqrt(3)*r/(2*theta))]
    v,a,b,e,j,k=s.symbols('v a b e j k')
    F=1-v**2
    # a = vt, b=vr, e=div, j = D(vt), k = Dt(div) at fixed r.
    f=a/v
    Df=j/v-f*(a+v*b)/v
    data['commute']=zero(Df-k+f*e-(j-v*(k-2*a/r)-a*f)/v
                           -f*(e-b-2*v/r))
    m,Y,U,B,L,W,I=s.symbols('m y U B L W I')
    n=1-m
    # B=U_t, L=H, I=W_y, r^m=r/y.
    v=r*U/Y
    vr=m*U/Y+n*L
    vt=r*B/Y
    w=r**6/Y**2*W
    wr=r**5/Y**2*((2*m+4)*W+n*Y*I)
    lhs=((1-v*v)*wr/2-(vt-v*(vr+2*v/r))*w-vt-v*vr)*Y**2/r
    rhs=r**4*((m+2)*W+n*Y*I/2)+r**6/Y*(-n*U**2*I/2-(B-n*L*U)*W)-m*U**2-Y*(B+n*L*U)
    data['power']=zero(lhs-rhs)
    # Coefficients from the polynomial F^2 E/2, without expanding u.
    C,h,c,g=s.symbols('C h c g')
    for m in (2,3):
        n=1-m
        v=C*(r**m+h*r)
        vt=c*v+C*g*r
        vtt=2*c*c*v+C*(4*c*g-(20 if m==3 else 0))*r
        e=s.diff(v,r)+2*v/r
        et=s.diff(vt,r)+2*vt/r
        F=1-v*v
        N=e-v*vt
        DN=et-vt**2-v*vtt+v*s.diff(N,r)
        DF=-2*v*(vt+v*s.diff(v,r))
        poly=s.Poly(DN*F-N*DF-et*F**2+vt*(vt-e*v)*F,r)
        first=poly.nth(4*m-2)/C**4
        second=poly.nth(4*m-2+n)/C**4-2*h*first
        data['exception'+str(m)]=zero(first-(12-2*g**2 if m==2 else 0),
              second-(16*h+4*c/C if m==2 else -2*g**2-2*h+4*c/C))
    return data

replay_data = compute_data
