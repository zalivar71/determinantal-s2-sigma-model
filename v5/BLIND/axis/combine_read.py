"""Independent time-axis, current and contour readouts on the *same* input."""
from pathlib import Path
import numpy as np
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import least_squares
from combine import HERE,a,b,seed,OLD
from combine_run import run,frames,build,need,zeros,winding
from clean_read import velocity_chart,canon,samples
import sys,json,hashlib
CASES=(('mid',.30,.08,36),('fine',.225,.08,36),('dt',.30,.08,36,10),
       ('free',.30,.08,36,5,False),('control',.30,.16,36),('wide',.30,.08,36,5,True,9))

def axis_events(t,z,chart):
    # Interpolate time from t>=0 only. Unconstrained Newton can leave the mesh
    # at early events, so solve on the independently winding enclosing contour.
    field=chart[...,0]+1j*chart[...,1]
    row=np.angle(field[1:]*np.conj(field[:-1]))
    col=np.angle(field[:,1:]*np.conj(field[:,:-1]))
    v=(row[:,:-1]-row[:,1:]+col[1:]-col[:-1])/(2*np.pi)
    need(abs(v-np.rint(v)).max()<1.e-10 and abs(v).max()<1.1,'velocity degree')
    count=int(winding(field[-1])-winding(field[0]))
    need(round(v.sum())==count,'velocity boundary')
    events=[]
    for i,j in zip(*np.where(np.rint(v))):
        I,J=max(0,i-5),j-4
        K,L=min(len(t)-1,i+5),j+4
        side=np.r_[field[I:K,J],field[K,J:L],field[K:I:-1,L],field[I,L:J:-1]]
        degree=int(winding(side))
        need(degree==round(v[i,j]),'velocity collar')
        s=slice(max(0,i-10),i+11);y=slice(j-8,j+10)
        fs=[RectBivariateSpline(t[s],z[y],chart[s,y,u],kx=5,ky=5)for u in range(2)]
        def val(p):return np.array([f.ev(*p).item() for f in fs])
        def der(p):return np.array([[f.ev(*p,dx=1).item(),f.ev(*p,dy=1).item()]for f in fs])
        p=least_squares(val,[t[i],z[j]],jac=der,bounds=([t[I],z[J]],[t[K],z[L]]),
                        ftol=1.e-14,xtol=1.e-14,gtol=1.e-14).x
        det=float(np.linalg.det(der(p)))
        need(abs(val(p)).max()<1.e-9 and det*degree>0,'velocity root')
        events.append(dict(t=float(p[0]),z=float(p[1]),det=det,degree=degree,edge=float(abs(side).min())))
    return events

def motion(r,z,y,p):
    x=p['x'],p['z']
    i,j=(np.searchsorted(a,b) for a,b in zip((r,z),x))
    sl=np.s_[i-8:i+9,j-8:j+9]
    ss=[RectBivariateSpline(r[sl[0]],z[sl[1]],y[sl+(l,)],kx=5,ky=5)for l in (0,1,3,4)]
    v=np.array([s.ev(*x).item() for s in ss[2:]])
    X=np.array([[s.ev(*x,dx=1).item(),s.ev(*x,dy=1).item()] for s in ss[:2]])
    line=-np.linalg.solve(X,v)
    F=np.eye(2)+X.T@X
    H=np.sqrt(np.linalg.det(F)/(1.-v @ np.linalg.solve(np.eye(2)+X @ X.T,v)))
    j=H*np.linalg.solve(F,X.T@X@line)
    return dict(u=line.tolist(),work=(j/(H-b)).tolist(),w=float(H-b))

def read(work,k,h,delta,T,div=5,project=True,pad=0.):
    with np.load(work/(k+'.grid.npz'),allow_pickle=False)as data:
        r,z,t,st=[data[a] for a in ('r','z','t','stride')]
    need(abs(h-r[1])<1.e-13 and abs(t[1]-h/div)<1.e-12 and abs(t[-1]-T)<1.e-12 and
         abs(r[-1]-54-pad)<1.e-9 and abs(z[0]+72+pad)<1.e-9,'box')
    lines=[];out=[]
    for j,time,row,line in frames(work/(k+'.bin'),r,z,t,st):
        lines.append(line)
        if row is None:continue
        obs,q=row
        N,pi,Q=canon(q,r[1])
        if not j:
            need(abs(seed(r,z,OLD,delta)-q).max()<1.e-13,'initial state')
            qp=float(np.min(Q[...,2]))
            speed=float(np.linalg.norm(q[...,3:],axis=-1).min())
        P=zeros(r,z,q)
        n=N[...,0]+1j*N[...,1]
        idx=int(winding(n[-1])-winding(n[0]))
        need(idx==sum(p['degree'] for p in P),'independent boundary sum')
        for p in P:
            val=samples(r,z,Q,p)
            p.update(moment=float(np.linalg.norm(val)),angle=float(np.arctan2(val[1],val[0])),
                     q3=float(val[2]),**motion(r,z,q,p))
        # Diagnostic only. Fraction of squared differences near Nyquist on
        # the periodically extended z and even rho axes. No division at the pole.
        peak=0.
        for arr in (N,N.transpose(1,0,2)):
            if arr is not N:arr=np.concatenate((arr,arr[:,-2:0:-1]),axis=1)
            freq=np.fft.rfft(arr,axis=1)
            e=(abs(freq)**2).sum((0,2))
            e*=np.sin(np.pi*np.fft.rfftfreq(arr.shape[1]))**2
            e[-1]*=.5
            peak=max(peak,float(e[5*(len(e)-1)//6:].sum()/e.sum()))
        out.append(dict(t=time,polar=P,index=idx,high=peak,**obs))
    ax=np.asarray(lines)
    return dict(h=h,dt=float(t[1]),delta=delta,project=project,box=[float(r[-1]),float(-2*z[0])],
                initial_q=qp,initial_speed=speed,timepolar=zeros(t,z,ax),
                timezero=axis_events(t,z,velocity_chart(ax)),history=out,
                last_sha256=hashlib.sha256(q.tobytes()).hexdigest())

def all_cases(work,solve=False):
    if solve:build(work/'run')
    d={}
    for case in CASES:
        if solve:run(work,*case)
        u=d[case[0]]=read(work,*case)
        print(case[0],u['timepolar'][0]['x'],u['timezero'],flush=True)
    return d

if __name__=='__main__':
    d=all_cases(Path(sys.argv[1]),'--solve'in sys.argv)
    Path(sys.argv[2]).write_text(json.dumps(d,separators=(',',':'),allow_nan=False)+'\n')
