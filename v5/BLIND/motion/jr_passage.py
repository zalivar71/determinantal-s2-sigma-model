"""Continuous readout through a change in the number of polar contours."""
from jr_live import (task,base,push,compile_solver,tempfile,Path,write,HERE,sys,
                     grid,read,shape,prepare,deriv,np,find_loops)
from scipy.optimize import brentq
from scipy.interpolate import CubicSpline
from math import ceil
import subprocess
def section(line,h,centre,allrows=None):
    j=np.where((line[:-1,1]<=0)&(line[1:,1]>0))[0]
    j=j[abs((j+.5-len(line)//2)*h-centre)<2.5]
    out=[]
    for k in j:
        z=np.arange(k-3,k+5)
        b=CubicSpline((z-len(line)//2)*h,line[z])
        x=brentq(lambda p:b(p)[1],(k-len(line)//2)*h,(k+1-len(line)//2)*h,xtol=1.e-13)
        c=b(x);dz=b(x,1)
        if c[2]<.85:continue
        row=[x-centre,float(c[0]),float(dz[1])]
        if allrows is not None:
            d2=(-30*allrows[0]+32*allrows[1]-2*allrows[2])/(24*h*h)
            dq=CubicSpline((z-len(line)//2)*h,d2[z])(x)
            dr=float(dq[0]-dz[0]*dq[1]/dz[1])
            row.extend([dr,-float(c[0])/dr])
        out.append(row)
    return out
def window(r,z,v,t,vol,W,P,dy,a):
    R=np.hypot(r,z-v*t)
    b=np.sqrt(1-a*a)
    p0=a/b
    data={}
    for L in (6,9,12):
        # C-infty transition from 0.9*L to 1.1*L
        from jr_cross import bell
        wt=vol*bell((R/L-.9)/.2)
        data[L]=[float(np.sum(wt*x))for x in (W,P,P+p0*dy)]
    return data
def scan(td,kind,v,h,T,taper,op,series,nmesh):
    g,y=shape(kind,v,*nmesh)
    dt=1./ceil(5./h-1.e-9)
    R,Z,vol=grid(h,taper-23.)
    name,e,kick,match=op
    q,c,_=prepare(g,y,h,R,Z,vol,e,kick,taper=taper)
    # First pass evolves once. Its regular records are read independently below.
    rec=read(td/'meridian',td,q,h,dt,T,1.,g.a,g.a,R,Z,vol,v,True,True)
    cross=[];last=None;dips=[];states=[];skip=round(1./dt);worst=1.
    with (td/'o.bin').open('rb') as f:
        for i in range(round(T/dt)+1):
            t=i*dt
            if i%skip==0 or i==round(T/dt):
                f.seek(9*8,1)
                a=np.fromfile(f,'<f8',q.size).reshape(q.shape)
                n=a[...,:3];V=a[...,3:];X,Y=deriv(n,h)
                from jr_live import moments
                totals,W,P,Q=moments(n,V,h,vol,g.a,(X,Y))
                reg=window(R,Z,v,t,vol,W,P,Y[...,1],g.a)
                sr=rec[len(states)]
                obs=section(n[0],h,v*t,n[:3])
                states.append(dict(t=t,axis=obs,loops=sr['loops'],balls=reg,W=sr['W'],P=sr['P'],Q=sr['Q'],
                                   cw=sr['cw'],c3=sr['c3'],r3=sr['r3'],theta=sr['theta'],D=sr['D']))
            line=np.fromfile(f,'<f8',q.shape[1]*6).reshape(-1,6)[:,:3]
            val=section(line,h,v*t)
            if len(val)==2:
                worst=min(worst,*[u[2]for u in val])
                if last is not None:
                    for m,(x,a)in enumerate(zip(last,val)):
                        if x[1]*a[1]<=0:
                            tc=t-dt*a[1]/(a[1]-x[1])
                            cross.append([float(tc),m,int(a[1]<0),float(t-dt),float(t)])
                last=val
            else:
                last=None
                dips.append([t,len(val)])
            if i%skip==0 and not np.allclose(n[0],line,rtol=0.,atol=1e-14):
                raise ValueError('inconsistent readout')
        if f.tell()!= (td/'o.bin').stat().st_size:raise ValueError('extra data')
    ans=dict(kind=kind,name=name,a=g.a,v=v,h=h,dt=dt,T=T,mesh=nmesh,taper=taper,kick=kick,
             events=cross,lost=dips,worst_slope=worst,states=states,c=c.tolist())
    print(v,h,name,'roots',[(round(u,3),j,k)for u,j,k,a,b in cross],
        'lost',len(dips),'W P',np.round([states[-1][w]-states[0][w]for w in ('W','P')],6),flush=True)
    series.append(ans)
def main(dest,late=False):
    with tempfile.TemporaryDirectory()as d:
        td=Path(d);compile_solver(td)
        rows=[]
        tests=[(.125,16.,29.,push),(.1,16.,29.,push),(.08,8.,24.,push[1:])]
        if late:tests=[(.08,16.,30.,push[1:2]),(.1,16.,41.,push[1:2])]
        for h,T,taper,ops in tests:
            for op in ops:
                scan(td,2,.72425,h,T,taper,op,rows,(24,16,3));write(dest,rows)
if __name__=='__main__':
    late='--late' in sys.argv
    path=[a for a in sys.argv[1:]if a!='--late']
    main(Path(path[0])if path else HERE/('jr-late.json' if late else 'jr-passage.json'),late)
