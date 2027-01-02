from pathlib import Path
import math as m
import json
import numpy as np
p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

def bump(x):
    y=np.maximum(1-x*x,1e-4)
    return np.exp(2-2/y)

def trial(n,ny):
    r=.0004
    dx=8/n
    x=np.arange(n)*dx-4
    freq=2*np.pi*np.fft.fftfreq(n,dx)
    iw=1j*freq
    def integ(h):
        return float(np.sum(h)*dx)
    def norm(h):
        return m.sqrt(integ(abs(h)**2))
    def primitive(h):
        s=np.fft.fft(h)
        s[0]=0
        s[1:]/=iw[1:]
        t=np.fft.ifft(s).real
        return t-t[0]+(x+4)*np.mean(h)
    def lobe(c,a):
        t=bump((x-c)/a)
        return t/integ(t)
    g=primitive(lobe(-2.9,.8)-lobe(2.9,.8))
    w0,w1,w2=lobe(-1.25,.5),lobe(0.,.5),lobe(1.25,.25)
    y=-1+2*np.arange(ny)/ny
    f2=bump(y)**2
    f2/=sum(f2)
    fp=-8*y*f2/np.maximum(1-y*y,1e-4)**2
    K=np.zeros(n,dtype=complex)
    J=K.copy()
    for b,h,dp in zip(y,f2,fp):
        phase=np.exp(-2j*freq*r*b)
        K+=h*phase
        J+=dp*phase/(2*r)
    out={}
    def pair(a,b):
        return (a.conjugate()*b).imag
    energy=[]
    for key,w in [('same',w0-w1+w2),('opposite',w0+w1-w2),('zero',0*w0)]:
        A=g*np.exp(1j*primitive(w))
        f=np.fft.fft(A)
        d1,d2,d3=[np.fft.ifft(iw**i*f) for i in [1,2,3]]
        energy.append(abs(d1)**2)
        P=-np.fft.ifft(iw*K*f)/4
        Q=-np.fft.ifft(J*f)/4
        dP=-np.fft.ifft(iw**2*K*f)/4
        S=integ(pair(A,d1))
        C=integ(pair(d1,d2))
        B=integ(pair(P,dP))
        bound=2*r*(norm(d2)**2+norm(d1)*norm(d3))
        if key=='zero':
            out[key]=[S,C,B]
            continue
        out[key]=[S,integ(w),C,integ(w**3),B,bound,norm(P-Q)]
        M=.4-.7j
        def sensor(xcut,t,add):
            arg=t+xcut-120
            keep=abs(arg)<4
            i=np.rint((arg[keep]+4)/dx).astype(int)
            return integ(pair(P[i]+add,dP[i]))
        t=np.arange(int(140/dx))*dx
        t1=sensor(16.,t,M)
        t2=sensor(40.,t,M)
        u=np.arange(-12,12,dx)
        atA=sensor(u,np.full_like(u,120.),M)
        before=sensor(u,np.full_like(u,100.),M)
        after=sensor(u,np.full_like(u,140.),M)
        out[key+'_gate']=[t1,t2,atA,before,after,abs(integ(pair(M+P,dP))-B)]
    out['energy']=[float(max(abs(energy[0]-energy[1]))),integ(energy[0])]
    return out

def compute_data():
    small=trial(2048,128)
    d=trial(4096,256)
    d['refine']=[abs(d[key][j]-small[key][j]) for key in ('same','opposite') for j in (0,2,4)]
    return d

replay_data = compute_data
