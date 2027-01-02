from pathlib import Path
import math as m
import json
import numpy as np

p=Path(__file__).resolve().parents[1]
def encode(d):
    return json.dumps(d,sort_keys=True,allow_nan=False,indent=2)+'\n'

D=5.
width=.116
shift=.31
L=16.
def bump(x,a):
    r=np.maximum(1.-x*x,.0001)
    w=np.exp(a*(1.-1./r))
    z=-2*a*x/r**2
    return w,w*z,w*(z*z-2*a/r**2-8*a*x*x/r**3)

def coeff(k,dis,points,n,v=2*D,onA=True,onB=True):
    # Physical x centered at D+dis. Evolve b along v=const by its two signs of frequency.
    f=bump((np.arange(n)/n-.5)*L/width,5)[0]
    if not onB:
        f*=0
    c=np.fft.fft(np.fft.ifftshift(f))/n
    xi=2*m.pi*np.fft.fftfreq(n,L/n)
    mask=abs(c)>2e-15
    xi=xi[mask]
    om=np.hypot(xi,k)
    lo=xi**2/(om+k)
    w=np.concatenate((-om,om))
    chi=np.tile(xi,2)
    a=np.concatenate((c[mask]*(1-lo/(2*om)),c[mask]*lo/(2*om)))
    dx=1./points
    x=.5*(v-1)
    phase=a*np.exp(1j*(chi*(x-D-dis)+w*(v-x)))/k
    advance=np.exp(1j*dx*(chi-w))
    # Entries for B_t, B_x, B_y and the three derivatives of C=B_t+B_x.
    freq=1j*np.array([w,chi,np.full_like(w,k)])
    mat=np.vstack([freq,freq*(1j*(w+chi))])
    xs=x+dx*np.arange(points)
    _,ap,app=bump(v-2*xs,8)
    if not onA:
        ap*=0
        app*=0
    total=flux=out=0.
    for j in range(points):
        t,r,y,ct,cr,cy=mat @ phase
        G=.5*abs(t+r)**2
        F=abs(t)**2-abs(r)**2-.5*abs(y)**2
        cross=(t.conjugate()*ct-r.conjugate()*cr-y.conjugate()*cy).real
        source=-G*app[j]-cross*ap[j]
        total+=source
        flux+=F*ap[j]
        if abs(xs[j]-D)>.8:
            out+=abs(source)
        phase*=advance
    return [float(z*dx) for z in (total,flux,out)]

def limit(dis,v=2*D,n=1024):
    x=D+dis+width*(2*np.arange(n)/n-1)
    f=bump((x-D-dis)/width,5)[0]
    return float(-width*np.mean(f*f*bump(v-2*x,8)[2]))

def checks(dis):
    k=2048
    n=4096
    val,_,leak=coeff(k,dis,2048,n)
    fine=coeff(k,dis,4096,8192)[0]
    h=1e-5
    def flux(v):
        return coeff(k,dis,2048,n,v)[1]
    second=(flux(2*D-h)-flux(2*D+h))/(2*h)
    v=2*D+.015
    return [float(q) for q in (val,abs(fine-val),abs(second-val),leak,coeff(k,dis,2048,n,v)[0],limit(dis,v))]

def sums(dis,sign):
    # W, P_x, P_y, Q in the original measure, per transverse area.
    ep=.01
    k=2048
    u=2*np.arange(512)/512-1
    t=ep*sign*bump(u,8)[1]
    result=np.array([2*np.mean(t*t),2*np.mean(t*t),0.,2*np.mean(t)])
    for a in 2*m.pi*np.arange(24)/24:
        f,fp,_=bump(u,5)
        x=D+dis+width*u
        if not (np.all(abs(x-D)<.8) and np.all(abs(x)>1)):
            raise ValueError('support')
        t=ep*f*m.sin(a)
        r=ep*fp*m.cos(a)/(width*k)
        y=-t
        d=np.sqrt(1+r*r+y*y-t*t)
        result+=2*width/24*np.mean([(1+r*r+y*y)/d-1,-t*r/d,-t*y/d,t/d],axis=1)
    return result

def compute_data():
    d={}
    for key,dis in (('centre',0.),('slope',shift)):
        d[key]=checks(dis)
        val=limit(dis)
        d[key+'_series']=[val]+[coeff(k,dis,2048,4096)[0] for k in (128,512,2048)]
        d[key+'_series']+=[coeff(8192,dis,4096,4096)[0],coeff(8192,dis,8192,4096)[0]]
    ref=sums(0.,1)
    d['controls']=[float(ref[0]),float(max(abs(ref-sums(shift,1)))),float(max(abs(ref-sums(0.,-1)))),
                   coeff(128,0.,128,1024,onA=False)[0],coeff(128,0.,128,1024,onB=False)[0]]
    return d

replay_data = compute_data
