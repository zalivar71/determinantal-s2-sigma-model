from pathlib import Path
import math
import json
import numpy as np
from scipy.special import roots_legendre
import sympy as sp


def second_channel_check():
    k,b,S,C,u,D,E=sp.symbols('k b S C u D E')
    H=k**2*(1-b*b)*(1+C)+(1-k*k)*C

    def dt(f):
        return sp.diff(f,C)*(-S*u)+sp.diff(f,S)*C*u-sp.diff(f,u)*S*H

    def dx(f):
        return (sp.diff(f,C)*(k*b*S*S)-sp.diff(f,S)*C*k*b*S
                -sp.diff(f,u)*C*k*b*u+sp.diff(f,b)*k*(1-b*b))

    def red(f):
        z=sp.cancel(f).as_numer_denom()[0]
        for v,val in [(E,D*D-1),(u,k*k*(1-b*b)*(1+C)**2-(1-k*k)*(1-C*C)),(S,1-C*C)]:
            z=sp.rem(z,v**2-val,v)
        return int(sp.expand(z)==0)

    A=(D-k*b)*(u-S*E)
    B=C*D**2-k*b*(1+C)*D+S*u/(1+C)*E+1-H
    g1=(dt(A)+E*A+k*b*S*B)*C+(dx(B)+D*B+u*A)*S
    g2=(dx(A)+D*A-u*B)*C+(dt(B)+E*B-k*b*S*A)*S
    y=(1-b*b)*(1+C)
    h=-b*u/k
    L=b*u*(1+C)/k
    e1=-dx(u*y+dt(S*y))-k*b*(u*y+dt(S*y))
    e2=dt(dt(C*h))+(C+1-H)*h-dt(S*u/(1+C)*h)+dx(k*b*(1+C)*h)
    return [red(g1),red(g2),red(e1-L*2*k*k*(1-b*b)*(3*C*C-1)),
            red(e2-L*(k*k*(1-b*b)*(6*C*C-4)+6*(1-k*k)*C*C+(6*k*k-4)*C-2))]


pi=math.pi
a=.5
s2=1-a*a
edge=.6331492649076036


def encode(obj):
    return json.dumps(obj,sort_keys=True,ensure_ascii=False,indent=2,allow_nan=False)+'\n'


def coeff(k):
    w=math.sqrt(1-k*k)
    b,z=roots_legendre(120)
    u=k*k*(1-b*b)/w**2
    J=2/k*(z@((1-b*b)*(2+u)/(s2*(1+u)**1.5)+b*b/np.sqrt(1+u)))
    return math.sqrt(J*k**3/(4*w*w))


def transfer(nu,speed,coupling):
    # z=ell*sin(nu*tau)/nu, here normalized to unit sine
    x,w=roots_legendre(112)
    t=2*pi/nu
    u=(x+1)*t/2
    r=u*speed
    def one(xi):
        direct=-coupling*t/2*(w@(np.sin(nu*u)*np.exp(1j*speed*xi*(t-u))))
        spatial=-coupling/speed*(w@(np.sin(nu*(t-r/speed))*np.exp(1j*r*xi)))*speed*t/2
        return float(abs(direct-spatial)/(1+abs(direct)))
    return [one(.7),one(nu/speed),float(-coupling/speed*math.sin(1.5*pi))]


def grid(k,n,N,first):
    w=math.sqrt(1-k*k)
    f=n*w
    p=math.sqrt(f*f-1)
    D=1j*p
    E=-1j*f
    y=np.linspace(-24,24,N+1)
    d=1/np.cosh(y)
    b=np.tanh(y)
    wave=np.exp(D*y/k)
    long=np.exp(1j*f*y/k)
    vals=np.zeros(5,complex)
    for t in (np.arange(N//4)+.5)*(8*pi/N):
        g=k*d*math.sin(t)/w
        C=2/(1+g*g)-1
        S=g*(1+C)
        u=k*d*(1+C)*math.cos(t)
        Ye=d*d*(1+C)
        Yh=-b*u/k
        H=k*k*d*d*(1+C)+w*w*C
        A=(D-k*b)*(u-S*E)
        B=C*D*D-k*b*(1+C)*D+S*u*E/(1+C)+1-H
        raw=wave*(A*Ye/s2+B*Yh)
        P=k*k*(6*(1+1/s2)*C*C-4-2/s2)
        Q=6*w*w*C*C+(6*k*k-4)*C-2
        reduced=wave*b*u*(1+C)/k*(P*d*d+Q)
        ac=long*(C*Ye-S*Yh)/s2
        trace=long*S*S
        vals+=np.exp(-1j*n*t)*np.trapezoid(np.array([raw,reduced,ac,trace,long*(-S*Yh)]),y,axis=1)*4/(k*N)
    return [float(vals[0].imag),float(vals[1].imag),float(abs(vals[0].real)),
            float(abs(vals[2])),float(abs(vals[3]))]+([] if first else [float(vals[2].real),float(vals[2].imag),float(vals[4].real)])


def asym(k,n):
    L=k/math.sqrt(1-k*k)
    lam=math.sqrt(n*n-1-k*k*n*n)/k
    I=2*math.gamma(1/3)*math.cos(pi/6)/(3*((1+L*L)/6)**(1/3))
    return 2*k*(1+1/s2)*lam**3*n**(-1/3)*I


def mul(x,y):
    return [sum(x[j]*y[i-j] for j in range(i+1)) for i in range(4)]


def inv(x):
    out=[1/x[0]]
    for i in range(1,4):
        out.append(-sum(x[j]*out[i-j] for j in range(1,i+1))/x[0])
    return out


def residue(k,n,q):
    # Four terms at each pole. Midpoint phase grid avoids double poles.
    w=math.sqrt(1-k*k)
    lam=math.sqrt(n*n*w*w-1)/k
    N=2*((q*n+1)//2)
    t=(np.arange(N)+.5)*(2*pi/N)
    P0=-k*k*(4+2/s2)
    P2=6*k*k*(1+1/s2)
    Q0,Q1,Q2=-2.,6*k*k-4,6*w*w
    total=0.
    for sign in (-1,1):
        H=sign*np.arcsinh(k/w*np.sin(t))
        sh,ch=np.sinh(H),np.cosh(H)
        sh2,ch2=np.sinh(2*H),np.cosh(2*H)
        Z=[-sh*sh,-sh2,-ch2,-2*sh2/3]
        sinh=[1j*ch,1j*sh,1j*ch/2,1j*sh/6]
        R=inv([-sh2,-ch2,-2*sh2/3,-ch2/3])
        R2=mul(R,R)
        exp=[(1j*lam)**j/math.factorial(j) for j in range(4)]
        tail=mul(mul(sinh,exp),R2)

        def poly(c,v):
            return [z*v for z in Z] if c==0 else [c+Z[0]*v,*[z*v for z in Z[1:]]]

        A=poly(P0+P2,Q0-Q1+Q2)
        B=poly(-4*P2,2*Q1-4*Q2)
        C=poly(4*P2,4*Q2)
        L=mul(Z,R)
        coeff=mul(tail,A)[1]+mul(mul(tail,L),B)[2]+mul(mul(tail,mul(L,L)),C)[3]
        total+=np.mean(4*np.cos(t)*coeff*np.exp(1j*(lam*H-n*t)))
    return float(total.real*2*pi/(k*(1+math.exp(-pi*lam))))


def longitudinal(k,n):
    L=k/math.sqrt(1-k*k)
    lam=n/L
    x,w=roots_legendre(120)
    t=(x+1)*pi/4
    h=np.arcsinh(L*np.sin(t))
    coeff=4*pi*lam/(k*s2*math.sinh(pi*lam/2))
    integral=coeff/2*(w@(np.cos(n*t)*np.cos(lam*h))) if n%2==0 else 0.
    mid=math.cos(lam*math.asinh(L/math.sqrt(2)))
    alt=coeff/2*(w@(np.cos(n*t)*(np.cos(lam*h)-mid))) if n==2 else None
    return [float(integral),None if alt is None else float(alt)]


def window(nu,speed,coupling):
    x,w=roots_legendre(144)
    t=2*pi/nu
    u=(x+1)*t/2
    r=speed*(t-u)
    center=speed*t*.25
    width=speed*t*.12
    value=-coupling*t/2*(w@(np.sin(nu*u)*np.exp(-.5*((r-center)/width)**2)))
    xi=x*10/width
    fourier=-coupling*t/2*(np.exp(1j*xi[:,None]*(r-center))@(w*np.sin(nu*u)))
    integrated=10/math.sqrt(2*pi)*((w*np.exp(-.5*(xi*width)**2))@fourier)
    return [float(value),float(integrated.real),float(abs(value-integrated))]


def compute(first=False):
    rows=[]
    for k in (.6,edge,.8):
        nu=coeff(k)
        for n in (2,3,5,7):
            values=[grid(k,n,N,first) for N in (512,1024)]
            f=n*math.sqrt(1-k*k)
            sp=math.sqrt(1-1/f**2)
            rows.append(dict(k=k,nu=nu,n=n,grid=values,speed=sp,
                             read=transfer(nu,sp,values[1][0])))
            if not first:
                rows[-1].update(long=longitudinal(k,n),
                    height_window=window(nu,sp,values[1][0]),
                    long_window=window(nu,1.,s2*values[1][5]))
    residues=[]
    for n in (3,5,7,31,127,511):
        lam=math.sqrt(n*n*.64-1)/.6
        vals=[residue(.6,n,q) for q in (8,12)]
        residues.append(dict(n=n,scaled=vals,raw=vals[-1]*math.exp(-pi*lam/2),
                             ratio=vals[-1]/asym(.6,n),decades=-pi*lam/(2*math.log(10))))
        if not first:
            r=residues[-1]
            r["log10"]=r["decades"]+math.log10(abs(vals[-1]))
            if r["raw"]==0:
                r["raw"]=None
    return dict(a=a,exact=second_channel_check(),rows=rows,residues=residues)
