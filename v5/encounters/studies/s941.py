from pathlib import Path
import math as m
import cmath as cm
import json
from sympy.polys.rings import ring
from sympy import QQ
p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

R,u=ring('u',QQ)
P=1024*(1-2*u)*(u*(1-u))**5
def segment(A,K,q,length):
    W=(4-2*K)*q*P+K*q*q*P**2
    # exp(length * generator) truncated through rho^5
    total=A[:]
    for j in range(1,6):
        b=[R.zero]
        for i in range(1,6):
            rhs=-W*A[i-1]
            if i>=2:
                rhs+=4*K*A[i-2].diff(u)
            b.append(rhs-4*b[-1].diff(u))
        A=[f*length/j for f in b]
        total=[x+y for x,y in zip(total,A)]
    return total

def boundary(K,gap,last):
    A=[R.one]+[R.zero]*5
    for q,t in ((2,1),(-2,1),(0,gap),(last,1),(-last,1)):
        A=segment(A,K,QQ(q,4),t)
    return [float(-sum((v/QQ(i+1) for (i,),v in f.items()),QQ.zero)) for f in A[1:]]

def compute_data():
    d={}
    for K in (1,2):
        for last in (0,1):
            for gap in (1,3):
                d[f'edge{K}{last}{gap}']=boundary(K,gap,last)
    for i,lam in enumerate((5.,19.)):
        M2=3.
        w=m.sqrt(lam**2+M2)
        c=lam/w
        D=4/(1-c)
        eta=-.7
        freq=m.sqrt((lam+eta)**2+M2)
        shift=w+c*eta
        plus=(1+shift/freq)/2
        minus=(1-shift/freq)/2
        for sign in (-1,1):
            dt=sign*D+.3
            f=plus*cm.exp(1j*freq*dt)
            g=minus*cm.exp(-1j*freq*dt)
            z=(f+g)*cm.exp(-1j*shift*dt)
            dz=1j*freq*(f-g)*cm.exp(-1j*shift*dt)
            d[f'free{i}_{sign}']=[z.real,z.imag,dz.real,dz.imag]
        ip,iq=.25,.125
        T=D+(ip+iq)/3
        physical_z=c*D-2*(iq-ip)/3
        U=T-physical_z-iq+ip/3
        V=T+physical_z-ip+iq/3
        d[f'slice{i}']=[U,V,(U+V)/2-D,(V-U)/2-c*D]
        mu=(w+lam)/2
        nu=(w-lam)/2
        t=.4
        # standing real pair tested against both quadratures at the shifted s
        z=t*lam**(-6)
        ac=m.cos(w*z)
        at=-w*m.sin(w*z)
        d[f'clock{i}']=[mu*nu,4*w*m.sin(w*z)/z,4*w*(1-ac),-4*at]
    for i,u0 in enumerate((-.3,.2)):
        a=.6
        b=m.sqrt(1-a*a)
        theta_t=(a+u0)/(1+a*u0)
        theta_z=-b*u0/(1+a*u0)
        ds=m.sqrt(1-theta_t**2+theta_z**2)
        dv=2.3
        f,g,h=.4,-.6,.9
        # one wing d(u), chi=f, chi_v=g, chi_uv=h
        long=4*((dv*g+ds*h)/ds**2-dv*(ds*g)/ds**3)*ds
        mass=4*(.5*(a/b*(1+u0*u0)+2*u0/b))*(.5*a/b)
        d[f'wing{i}']=[ds,long,mass+1]
    L=2
    amp=-74
    X=12*L+amp+6
    d['powers']=[25*L+amp+6,X,1+3*L+2*X-amp,2*amp+2,amp-4]
    return d

replay_data = compute_data
