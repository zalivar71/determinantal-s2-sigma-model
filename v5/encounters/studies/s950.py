from pathlib import Path
import math as m
import json
import mpmath as mp
p=Path(__file__).resolve().parents[1]

def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

def jet(dn):
    eta=mp.diag([-1,1,1,1])
    j=mp.matrix(dn)
    g=eta+j.T*j
    d=mp.sqrt(-mp.det(g))
    T=eta-d*g**-1
    e,s=T[0,0],T[0,3]
    return [e,s,e+s,(e+s)*(e+2-s),e+2*s+T[3,3]]

def budget(maskder):
    a=mp.mpf('.4')
    p=a*mp.mpf('.6')
    g=p+maskder*mp.mpf('.7')
    h=mp.sqrt((1+p*p)*(1+g*g))
    return h-1-p*g

def crossing(t):
    # e(phi)=sin(pi*phi)^2, phi=z-t+1 in [0,1]
    return mp.quad(lambda s:2*mp.sin(mp.pi*(2-2*s))**2,[mp.mpf('.5'),max(mp.mpf('.5'),min(t,1))])

def moments(shift,b):
    # Leading coefficient per delta^2, compact polynomial probe kernel.
    xx,ww=mp.gauss_quadrature(13,'legendre')
    lam=mp.mpf('.5')
    k=lam**2/2
    data=[mp.mpf(0)]*5
    def K(z):
        return (1-(z-mp.mpf('.3'))**2)**4
    kernel=[]
    for x,w in zip(xx,ww):
        s=x+mp.mpf('.3')
        kernel.append((s,w,mp.diff(K,s)+k*mp.diff(K,s,3)))
    for x,w in zip(xx,ww):
        t=(x+1)/2
        u=t+shift
        f=16*(t*(1-t))**2
        ft=32*t*(1-t)*(1-2*t)
        q=b*f*ft
        data[0]+=w*q/2
        data[1]+=w*q*u/2
        for s,v,r in kernel:
            W=(s-k*u)/2
            for j in range(3):
                data[2+j]+=w*v*q*r*W**j/(2*lam)
    return data

def compute_data():
    with mp.workdps(35):
        d={'jets':[],'mask':[],'flux':[],'record':[],'aperture':[]}
        for jetdata in ([[.5,0,0,.5],[0,0,0,0]],
                        [[.5,0,0,-.5],[0,0,0,0]],
                        [[.3,.4,.1,.6],[-.2,.3,.2,-.4]]):
            d['jets'].extend(jet(jetdata))
        for a in ('0','.3','-.3'):
            d['mask'].append(budget(mp.mpf(a)))
        for t in ('.4','.75','1.2'):
            d['flux'].append(crossing(mp.mpf(t)))
        for shift,b in ((0,0),(0,-4*mp.pi),(5,-4*mp.pi),(0,4*mp.pi)):
            d['record'].extend(moments(shift,b))
        for U in (639,641):
            d['aperture'].extend([2+m.sqrt(6*U),(.5**2*U/4-3-1)/.5])
        return {key:[float(t) for t in items] for key,items in d.items()}

replay_data = compute_data
