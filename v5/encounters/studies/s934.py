from pathlib import Path
import math as m
import json
import sympy as s
p=Path(__file__).resolve().parents[1]

def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def compute_data():
    x,t,r,u,l=s.symbols('x t r u l')
    def avg(f,y,a,b):
        return s.integrate(s.expand(f),(y,a,b))
    # k = 4 pi K, l=m^2
    k=sum(l*(-l*x/4)**j/(2*s.factorial(j)*s.factorial(j+1)) for j in range(6))
    res=4*x*k.diff(x,2)+8*k.diff(x)+l*k
    out={'front_ode':[int(s.expand(res).coeff(l,j)) for j in range(1,7)]+
                     [int(4*k.subs(x,0).coeff(l,1))]}
    vals=[]
    for q in (-2.,1.5):
        val=sum((-q/4)**j/(m.factorial(j)*m.factorial(j+1)) for j in range(18))
        total=0.
        for i in range(96):
            a=m.pi*(i+0.5)/96
            f=m.cos if q>0 else m.cosh
            total+=2/96*m.sin(a)**2*f(m.sqrt(abs(q))*m.cos(a))
        vals.extend([val,total])
    out['sphere']=vals
    # compact test polynomial with zero endpoint jets through order three
    g=630*(u-1)**4*(2-u)**4
    out['constant']=[float(2*avg((3+u)*g.diff(u),u,1,2)+gamma*avg(g,u,1,2))
                     for gamma in (0,2,4)]
    F,A,c=2,3,4
    for D,key in [(1,'along'),(-1,'opposite')]:
        data=[]
        src=s.diff((F+(A+D)*r-D*u)*g,r)+s.diff((F+(A+D)*r-D*u)*g,u)
        integral=avg(avg(src,r,0,(t+u)/2),u,1,2)
        launch=avg((F-D*u)*g,u,1,2)
        for gamma in (0,2,4):
            for lam in (s.Rational(5,2),s.Rational(7,2)):
                data.append(float((c*integral.subs(t,lam)+gamma*launch)/2))
        out[key]=data
    v=s.Rational(3,5)
    M=s.Matrix([[s.cos(x),-v*s.sin(x)],[-v*s.sin(x),-v**2*s.cos(x)]])
    out['pair']=[float(s.trigsimp(M.det()))]
    # Finite rank control with truncated kernel at T=3
    k2=sum(k.expand().coeff(l,j) for j in range(1,4)).subs(x,t*t-r*r)
    col=s.Matrix([k2,k2.diff(t)]).subs(t,3)
    def gram(a,b):
        return (col*col.T*r**2).applyfunc(lambda f:avg(f,r,a,b))
    G=gram(1,2)
    d=col.applyfunc(lambda f:avg(f*r*r,r,0,s.Rational(1,2)))
    C=(col.T*G.inv()*d)[0]
    out['band']=[float(G.det()),*[float(y) for y in d],
                 *[float(avg(y*C*r*r,r,1,2)) for y in col],float(avg(C*C*r*r,r,1,2))]
    # Series solution of triangular integral equation
    coeff=[(t-1)**3]
    for j in range(1,4):
        v=sum(k.expand().coeff(l,i).subs(x,t*t-r*r)*coeff[j-i].subs(t,r)
              for i in range(1,j+1))
        coeff.append(s.cancel(avg(r*r*v,r,1,t)/t))
    out['layer']=[float(y.subs(t,s.Rational(3,2))) for y in coeff]
    return out

replay_data = compute_data
