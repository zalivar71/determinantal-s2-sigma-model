from pathlib import Path
import math as m
import json

p=Path(__file__).resolve().parents[1]

def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def integral(f,a,b,n=256):
    step=(b-a)/n
    return step*m.fsum((1 if j in (0,n) else 2+2*(j%2))*f(a+j*step)
                       for j in range(n+1))/3

def cross(a,b):
    return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))

def dot(a,b):
    return m.fsum(u*v for u,v in zip(a,b))

def jet(u,v,c):
    a,b=m.sqrt(1-u*u)/2,m.sqrt(1-v*v)/2
    j=(u-v)/2
    grad=((a-b*c)/j,-b*m.sqrt(1-c*c)/j)
    pi=((a+b*c)/j,-grad[1])
    mom=-dot(pi,grad)
    h=m.sqrt(1+dot(grad,grad)+dot(pi,pi)+mom*mom)
    d=(1+dot(grad,grad))/h
    w=h+mom-1
    flux=mom+1+(mom*mom-1)/h
    return [h,mom,w*j,flux,(a*a+b*b-j*(d-j))/(2*a),
            h-2/(1+u),mom+(1-u)/(1+u),d]

def compute_data():
    d={}
    for i,params in enumerate([(0,-.8,1),(0,-.8,-1),(.6,-.8,.4),(-.6,-.8,.6),(.3,.1,-.4)]):
        d['jet'+str(i)]=jet(*params)
    # Differentiate the two vector currents at an inclined point of S².
    n=(.6,0,.8)
    x=(0,1,0)
    h=cross(n,x)
    y=tuple(.6*u+.8*v for u,v in zip(x,h))
    xy=tuple(-dot(x,y)*u for u in n)
    xx=tuple(-u+.4*v for u,v in zip(n,h))
    xxy=tuple(-dot(x,y)*u-dot(xx,y)*v for u,v in zip(x,n))
    d['frame']=[cross(x,y)[2]+cross(n,xy)[2],cross(y,x)[2]+cross(n,xy)[2],
                dot(xxy,h)+dot(xx,cross(y,x)),
                cross(n,y)[2]-.5*(1-cross(n,x)[2])]
    # r goes from 0 to 1, f'=r/2, V=-1, endpoint path e(f).
    def lab(r):
        j=(1+m.sqrt(1-r*r))/2
        return j*(r/2)/j
    d['ramp']=integral(lab,0,1)
    g=2**(-1/3)
    length=4*m.pi*g
    a=m.sqrt(1-g*g)
    def curve(sign,t):
        axis=(sign*a,0,g)
        point=(a*a+g*g*m.cos(t),g*m.sin(t),sign*a*g*(1-m.cos(t)))
        vel=cross(axis,point)
        return [m.sqrt(dot(vel,vel)),*cross(point,vel),*vel]
    for sign in (-1,1):
        d['circle'+str(sign)]=[integral(lambda t:curve(sign,t)[i],0,2*m.pi,64) for i in range(7)]
    f=length/2+m.pi
    def equator(y,sign):
        z=y if sign==1 else 2*f-y
        pt=(m.cos(z),m.sin(z),0)
        vel=(-sign*pt[1],sign*pt[0],0)
        return [m.sqrt(dot(vel,vel)),*cross(pt,vel),*vel]
    d['return']=[integral(lambda y:equator(y,1)[i],0,f,512)+
                 integral(lambda y:equator(y,-1)[i],f,length,512) for i in range(7)]
    def bump(t):
        return .25*m.exp(1-1/(4*t*(1-t))) if 0<t<1 else 0
    scale=length/integral(bump,0,1)
    beta=scale*integral(lambda t:(1-m.sqrt(1-4*bump(t)**2))/2,0,1)
    phi=d['circle1'][0]+d['circle-1'][0]
    q=d['circle1'][3]+d['circle-1'][3]
    d['strip']=[2*beta,phi-beta,d['return'][3]-beta,phi-q,d['return'][3]-q,
                d['jet1'][-1]-d['jet0'][-1]]
    k=a/g
    def terms(y,sg):
        th=k*min(y,length-y)
        tx=(m.cos(th)-1)/k
        if sg<0:
            tx=2*(m.cos(k*length/2)-1)/k-tx
        return [k*k/2,1-m.cos(th),m.sin(th)*tx,-(length-y)*sg*k*m.sin(th)]
    d['angle']=[integral(lambda t:terms(t,1)[i],0,length/2)+
                integral(lambda t:terms(t,-1)[i],length/2,length) for i in range(4)]
    return d

replay_data = compute_data
