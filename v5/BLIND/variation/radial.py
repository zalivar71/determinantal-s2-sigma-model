"""Radial linear control only. Python with NumPy and SciPy."""
import math,json
from pathlib import Path
import numpy as np
from scipy.integrate import simpson
from scipy.special import expit
from scipy.fft import fft,ifft
HERE=Path(__file__).resolve().parent
RA=(6,9,12,24)
A=(.6,.30,.15,.05,0.)
TIMES=(0,4,8,12,16,20,24,28,32,40,48,64,80,96)
def require(cond,tag):
    if not cond: raise ValueError(tag)
def tap(x,r0=9.5,r1=14.):
    y=np.clip((x-r0)/(r1-r0),1e-12,1.-1.e-12)
    return expit(1/y-1/(1-y))
def bell(x):
    return np.exp(-.5*(x/3.5)**2)*tap(abs(x))
def run(a,n):
    b=math.sqrt(1-a*a)
    L=128;h=1/n
    require(L>max(TIMES)+14,'support')
    k=2*math.pi*np.fft.fftfreq(2*L*n,h)
    x=2*np.fft.fftfreq(len(k))*L
    stop=L*n+1
    r=np.arange(stop)*h
    g=bell(x); u=fft(x*g)
    M=4*math.pi*simpson(g[:stop]*r*r,dx=h)
    result={1:[],2:[]}
    for t in TIMES:
        values=[]
        for mass,den in [(a,b),(0.,b**3)]:
            om=np.hypot(mass,b*k)
            c=np.cos(t*om)
            hhat,vhat=(c*u,-om*np.sin(t*om)*u) if not values else (t*np.sinc(t*om/math.pi)*u,c*u)
            f=ifft(hhat).real[:stop]
            ft=ifft(vhat).real[:stop]
            fg=ifft(1j*k*hhat).real[:stop]
            phi=f.copy();phi[0]=fg[0];phi[1:]/=r[1:]
            e=(2*math.pi/den)*(ft**2+b*b*(fg-phi)**2+mass*mass*f**2)
            values.append((e,phi))
        for mode,amp,q in ((1,.45,0.),(2,.35,30.)):
            e=values[0][0]*amp**2+values[1][0]*(q*b**3/M)**2
            y=simpson(e,dx=h)
            row=[float(simpson(e[:R*n+1],dx=h))for R in RA]
            r2=math.sqrt(simpson(e*r*r,dx=h)/y)
            if t==0:
                result[mode].append(dict(W=float(y),R0=row))
            base=result[mode][0]
            require(abs(y/base['W']-1.)<2e-8,'energy')
            res=dict(t=t,Rrms=r2,lost=float(1-y/base['W']),
                     peak=float(np.max(abs(values[0][1][:9*n+1]))),
                     fractions=[v/v0 for v,v0 in zip(row,base['R0'])])
            result[mode].append(res)
    return result

if __name__=='__main__':
    samples=json.loads((HERE/'samples.json').read_text())['rows']
    for a in A:
        low,high=run(a,16),run(a,32)
        for z in (1,2):
            row,=[r for r in samples if r[:2]==[z,a]]
            require(row[2] and row[3] is None,'unusable sample')
            err=max(abs(y-v)for p,q in zip(high[z][1:],low[z][1:]) for y,v in zip(p['fractions'],q['fractions']))
            require(err<5e-7,'quadrature')
            f=high[z][1+TIMES.index(20)]['fractions']
            if z==1 and a==.05:
                require(abs(f[1]-.00068039349)<1e-8 and abs(f[3]-.85964313)<1e-7,'radii')
            print(z,a,'cube R9',row[-1],'linear R6/9/12/24',*[round(x,9) for x in f])
