from pathlib import Path
import math
import mpmath as mp
import json
p=Path(__file__).resolve().parents[1]
def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def compute_data():
    d={}
    mp.mp.dps=45
    def write(name,row):
        d[name]=[float(v) for v in row]
    sin,cos,root=mp.sin,mp.cos,mp.sqrt
    def dot(v,w):
        return sum(x*y for x,y in zip(v,w))
    def add(v,w):
        return [x+y for x,y in zip(v,w)]
    def sub(v,w):
        return [x-y for x,y in zip(v,w)]
    def scale(u,v):
        return [u*x for x in v]
    def cross(v,w):
        return [v[i-2]*w[i-1]-v[i-1]*w[i-2] for i in range(3)]
    def grad(fun,y):
        return [mp.diff(lambda z:fun(y[:i]+[z]+y[i+1:]),y[i]) for i in range(len(y))]
    def J(v):
        return [v[1],-v[0],v[3],-v[2]]
    weights=[1,2,mp.mpf('1.5'),mp.mpf('1.5')]
    for index,(aa,data) in enumerate(((3,[3,2,-5,4]),(4,[-4,-3,6,2]),(3,[0,0,0,0]))):
        a=mp.mpf(aa)/5
        b=root(1-a*a)
        m=a/b
        y=scale(mp.mpf('.01'),data)
        def new(y):
            u,v,f,r=y
            n=[cos(f)*cos(u),cos(f)*sin(u),sin(f)]
            p0=add(scale((m+v)/cos(f),[-sin(u),cos(u),0]),
                   scale(r,[-sin(f)*cos(u),-sin(f)*sin(u),cos(f)]))
            l=root(dot(p0,p0))
            M=scale(1/l,cross(n,p0))
            # inverse of the minimal rotation, using its axial vector
            k=[-M[1],M[0],0]
            N=sub(n,cross(k,n))
            N=add(N,scale(1/(1+M[2]),cross(k,cross(k,n))))
            return [mp.atan2(N[1],N[0]),l-m]+scale(root(2*l/(1+M[2])),M[:2])
        def F(y):
            u,v,f,r=y
            l=root(((m+v)/cos(f))**2+r*r)
            z=mp.asin(r*sin(f)/(l+m+v))
            return (2*m+l)*z+(l-m-v)*u-3*f*r/2
        def H(y):
            u,v,f,r=y
            return root(1+((m+v)/cos(f))**2+r*r)-a*(m+v)-b
        z=new(y)
        Dz=[grad(lambda x:new(x)[i],y) for i in range(4)]
        V=add([c*t for c,t in zip(weights,y)],J(grad(F,y)))
        write('scale'+str(index),[dot(row,V) for row in Dz]+[dot(grad(H,y),V)-3*H(y)])
        write('form'+str(index),[(m+z[1])*Dz[0][j]+(z[3]*Dz[2][j]-z[2]*Dz[3][j])/2 for j in range(4)])
        if index==0:
            def failed(y):
                psi,s,_,_=new(y)
                return F(y)+s*psi-y[0]*y[1]
            bad=add([c*t for c,t in zip(weights,y)],J(grad(failed,y)))
            write('first_refusal',[dot(row,bad)-w*v for row,w,v in zip(Dz,weights,z)])
            gamma=mp.mpf('.15')
            angle=mp.mpf('.7')
            f=mp.asin(sin(gamma)*sin(angle))
            u=mp.atan2(cos(gamma)*sin(angle),cos(angle))-angle
            v=m*(cos(gamma)-1)
            r=m*sin(gamma)*cos(angle)/cos(f)
            z=new([u,v,f,r])
            write('tilted',[z[0],z[1],(z[2]**2+z[3]**2)/2,H([u,v,f,r])])
            g=[1,2,0]
            h=[-1,0,3]
            def energy(t,k):
                G=scale(t*mp.exp(2*k),g)
                B=scale(t*mp.exp(mp.mpf('2.5')*k),h)
                return mp.exp(-3*k)*(root(1+m*m+dot(B,B)+(1+m*m)*dot(G,G)+
                            dot(cross(G,B),cross(G,B)))-1/b)
            write('grad',[mp.diff(lambda t:mp.diff(lambda k:energy(t,k),0),0,2)/2])
            for i,freq in enumerate((0,2)):
                f,r,u,v=map(mp.mpf,('.4','-.7','.2','.3'))
                ft=b*r
                rt=-(a*m+b*freq**2)*f
                ut=b**3*v
                vt=-freq**2*u/b
                # -M0' per real quadrature, after integrating x derivatives
                stretch=2*(v*ut+u*vt)+mp.mpf('2.5')*(r*ft+f*rt)
                # evaluate dH/d(log scale) directly for the spatial mode
                def wave(k):
                    Y=[t*mp.exp(w*k) for t,w in zip((u,v,f,r),weights)]
                    U,P,L,R=Y
                    return mp.exp(-3*k)*(b**3*P**2+b*R**2+a*m*L**2+
                        freq**2*mp.exp(2*k)*(U**2/b+b*L**2))/2
                write('mode'+str(i),[mp.diff(wave,0),r*ft+f*rt,stretch])
            for i,R in enumerate((4,16,64)):
                w=root(a*a+(b/R)**2)
                write('wide'+str(i),[(w-a)*R**2,R*b*b/(R*w)])
            raw=[[2,-3,4,1],[-1,4,1,3],[3,2,-2,4],[-3,1,3,-4],[1,-1,2,-3]]
            def smooth(z):
                return [scale(mp.mpf('.25'),add(add(z[i-1],z[(i+1)%5]),scale(2,z[i]))) for i in range(5)]
            for j in range(3):
                eps=mp.mpf('.01')/(2**j)
                y0=[scale(eps,row) for row in raw]
                ly=smooth(y0)
                Q=[J(grad(F,row)) for row in y0]
                P=[grad(H,row) for row in y0]
                Q1=[J(grad(F,row)) for row in ly]
                def pair(a,b):
                    return sum(dot(x,y) for x,y in zip(a,b))
                def diff(z):
                    return [sub(z[i],z[i-1]) for i in range(5)]
                direct=pair(P,smooth(Q1))-pair(P,Q)
                first=-pair(diff(P),diff(Q1))/4
                second=pair(P,Q1)-pair(P,Q)
                write('smooth'+str(j),[direct,first,second,pair(diff(y0),diff(y0))/2])
            for j,n in enumerate((2,32)):
                raw_r=[mp.mpf('.02')*(-1)**i for i in range(2*n)]
                fine=[grad(F,[mp.mpf('.04'),0,0,r])[3] for r in raw_r]
                coarse=[(raw_r[i-1]+2*raw_r[i]+raw_r[(i+1)%(2*n)])/4 for i in range(2*n)]
                write('loss'+str(j),[n*abs(fine[0]-fine[1]),max(map(abs,coarse))])
            for j,R in enumerate((3,9)):
                D=mp.mpf('.8')
                W=mp.mpf('1.2')
                rate=(W+D**2/W)/R**2
                write('time'+str(j),[mp.diff(lambda t:mp.atan((D+t*rate)/W),0)])
    return d

replay_data = compute_data
