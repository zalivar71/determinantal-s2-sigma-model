"""Independent reductions. No numerical target is used to generate a trajectory."""
from math import cos,sqrt,pi,fsum,isclose
from fractions import Fraction as F
import json
def cycle(n):
    k=1/sqrt(2)
    x=F(1,2)
    y=(1-x)/2
    h=x*x+5*y*y+6*x*y
    a,b,c=-.75,.5,1.25-float(h)
    u=-b/(2*a)
    r=sqrt(b*b-4*a*c)/(2*abs(a))
    def z(i):
        w=u+r*cos(pi*(i+.5)/n)
        return 2/sqrt(3*(float(h)-(5-22*w+21*w*w)/4))
    return dict(cross=2/k**2-1,roots=[u-r,u+r],level=str(h),period=pi/n*fsum(map(z,range(n))))
def direct(n):
    # Advance phase and fraction independently until the second reversal.
    def rhs(x,d):
        from math import sin
        return -6*x*(1-x)*sin(d),5-9*x+6*(2*x-1)*cos(d)
    x,d=.5,0.
    h=1/n
    turns=[]
    for i in range(8*n):
        a,b=rhs(x,d)
        c,e=rhs(x+h*a/2,d+h*b/2)
        f,g=rhs(x+h*c/2,d+h*e/2)
        j,k=rhs(x+h*f,d+h*g)
        x+=h*(a+2*c+2*f+j)/6
        last=d
        d+=h*(b+2*e+2*g+k)/6
        if d*last<0:
            turns.append([(i-last/(d-last))*h,x])
            if len(turns)==2:return turns
    raise ValueError('two reversals missing')
def check():
    p=cycle(256)
    t=direct(4096)
    if max(abs(x-y) for x,y in zip(p['roots'],[1/6,.5]))>1e-12 or abs(p['cross']-3)>1e-12:raise ValueError('roots')
    if max(abs(cycle(64)['period']-p['period']),abs(t[1][0]-p['period']),abs(p['period']-3.310357))>1.e-6:raise ValueError('period')
    if any(abs(q[1]-r)>1.e-6 for q,r in zip(t,p['roots'])):raise ValueError('reversals')
    for s in (1,2,3,7):
        for v in (1,2,4,8):
            # B has rows (s,0,2v),(0,v,s). Solve the two-by-two Gram system.
            u,w=F(3,5),F(-2,7)
            a,c,g=s*s+4*v*v,2*v*s,s*s+v*v
            det=a*g-c*c
            j,k=(c*w-g*u)/det,(c*u-a*w)/det
            x,y,z=s*j,v*k,2*v*j+s*k
            if (s*x+2*v*z,v*y+s*z)!=(-u,-w) or -2*v*v*x-s*s*y+s*v*z:raise ValueError('normal')
    # Reduced two-region fraction, comparison across a complete gap.
    from math import exp,sinh,cosh
    tests=0
    for delta in (.01,.1,.4,.8):
        q=delta**2
        for width in (0.,.5,1.,2.,4.):
            for h0 in (-4.,-1.,-.01,0.,.01,1.,4.):
                flux=[]
                for i in range(-32,33):
                    z=width*i/32
                    h=h0+delta*z
                    top=(1-q)*(delta*sinh(h)-q*sinh(z))
                    den=(cosh(h)+q*cosh(z))**2-(1-q)**2
                    alt=sinh(h)**2+2*q*(1+cosh(h)*cosh(z))+q*q*sinh(z)**2
                    if not isclose(den,alt,rel_tol=1.e-10):raise ValueError('denominator')
                    flux.append(top/den)
                cap=(1-q)/(2*(1+exp(width)))
                if max(min(flux),-max(flux))>cap+1.e-11:raise ValueError('transfer')
                if h0==0 and abs(flux[32])>1.e-13:raise ValueError('centre')
                tests+=1
    return {'cut_examples':tests,'quadrature':p,'independent_ode':t}
if __name__=='__main__':print(json.dumps(check(),indent=2))
