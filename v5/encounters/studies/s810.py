"""810. Isolated scalar checks. No grids or time integration."""
from pathlib import Path
import math, json, cmath
p=Path(__file__).resolve().parents[1]
a,b=.6,.8

def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

def jet(f,l,h):
    q=a/b
    H=math.sqrt(1+(q/math.cos(f))**2+l*l+h*h+(l*h)**2)
    wg=q*l*h/H
    wp=q/math.cos(f)**2/H-a
    return dict(w=H-a*q-b,J=-l*h+a*wg,wg=wg,wp=wp)

def split():
    F,L,G=.65,-.45,.14
    Fy,Ly,Gy=.7,.3,-.25
    HF,HL,HG=-.15,.22,.07
    e=.2
    Fs=b*L/e**2+HF
    Ls=-a*a*F/(b*e**2)+b*Gy/e+HL
    Gs=b*Ly/e+HG
    E=a*a*F*F/b+b*(L*L+G*G)
    Es=2*(a*a*F*Fs/b+b*(L*Ls+G*Gs))
    A,D=b**3/(2*a),-b/(2*a)
    src=A*E+D*e**2*(Fs*L+F*Ls)+D*b*(G*G-e*F*Gy)-D*e**2*(L*HF+F*HL)
    Ey=2*(a*a*F*Fy/b+b*(L*Ly+G*Gy))
    return dict(Es=Es,src=src,shift=b**3*(e*A*Ey/b**3)/e)

def lens(lam,tau):
    z=1+1j*lam
    m=1+1j*tau*z
    c=z/m
    return dict(width=abs(m)**2,real=c.real,imag=c.imag,
                density=abs(m**(-1.5)*cmath.exp(-c/2))**2)

def powers():
    e,k,time=16,-4,-1
    low=min(e,e+k-3,e+k-1,e-2,2*e+k,e+2*k+time)
    high=-k-2
    total=min(low+time,high)
    return dict(low=low,high=high,total=total,twice_L1=2*total+3*time,
                direct=k+time,feedback=e-2+time)

def compute():
    eps=1e-4
    z=jet(.65*eps,-.45*eps,.14*eps)
    return dict(p= z['wp']/eps**2,g=z['wg']/eps**2,split=split(),powers=powers(),
                plus=jet(.24,.31,.16),minus=jet(.24,-.31,.16),
                focus=lens(2,.4),away=lens(-2,.4),back=lens(2,.8))
