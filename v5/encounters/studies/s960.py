from pathlib import Path
import math as m
import itertools as it
import json
import sympy as s

p = Path(__file__).resolve().parents[1]

def encode(data):
    return json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n'

def require(cond):
    if not cond:
        raise ValueError('incompatible tensors')

def tensors(X):
    J = s.Matrix([[0,-1],[1,0]])
    G,Pi = X[:,1:],-J*X[:,0]
    A = s.eye(2)+X*X.T
    h = s.sqrt(A.det())
    V = (s.eye(2)+G*G.T)*Pi/h
    F = V.row_join(G)
    eta = s.diag(-1,1,1,1)
    g = eta+F.T*F
    d = s.sqrt(-g.det())
    T = (eta-d*g.inv()).applyfunc(s.simplify)
    lam = h*A.inv()
    B = X.T*lam*X
    require(lam.det()==1 and lam*V==Pi and h==T[0,0]+1)
    require(T[1:,0]==-G.T*Pi and T[1:,1:]==(1-h+B[0,0])*s.eye(3)+B[1:,1:])
    a = max(A.eigenvals())/h
    z = s.Symbol('z')
    require(s.simplify(B.charpoly(z).as_expr()-z**2*(z-h+1/a)*(z-h+a))==0)
    return T

def graph_rows():
    out = {}
    for k,(i,j) in enumerate(((0,1),(1,0),(1,2))):
        X = s.zeros(2,4)
        X[0,i] = s.sqrt(5)
        X[1,j] = s.sqrt(s.Rational(1,2))
        left = tensors(X)
        X[:,0] = -X[:,0]
        right = tensors(X)
        M = (left+right)/2
        require(M.is_diagonal())
        out['vertex'+str(k)] = list(map(float,M.diagonal()))
    T = tensors(s.Matrix([[1,2,-1,0],[-1,0,1,2]]))
    out['general'] = [float(T[0,0]),float(T[1:,1:].trace()),float(T[1:,0].dot(T[1:,0]))]
    return out

def support(c):
    # Max over actual assignments at h=3, then the limiting assignments.
    top = -m.inf
    for i,j in it.permutations(range(4),2):
        def val(a):
            b = [0.]*4
            b[i],b[j] = 3-1/a,3-a
            return sum(w*(b[0]+x-2) for w,x in zip(c,b[1:]))
        lo,hi = 1.,3.
        for _ in range(84):
            l,r = (2*lo+hi)/3,(lo+2*hi)/3
            if val(l)<val(r):
                lo=l
            else:
                hi=r
        top = max(top,val(1.),val(3.),val((lo+hi)/2))
    return max(top,max(sum(x*y for x,y in zip(c,row)) for row in it.permutations([0,-2,-2])))

def mix(first,b):
    if first>0:
        n = b/first-1
        w1,w2 = b/n,0.
    else:
        n = 12.
        f = n/(1+n)
        w1,w2 = (n*b-f*first)/(n*n-f*f),(f*b-n*first)/(n*n-f*f)
    extra = 2-n*(w1+w2)
    require(min(w1,w2,1-w1-w2,extra)>=0)
    f = n/(1+n)
    ans = [0.]*4
    for w,e,p1,p2 in ((w1,n+extra,f,-n),(w2,n+extra,-n,f),(1-w1-w2,extra,0.,0.)):
        for i,v in enumerate((e,p1,p2,-e)):
            ans[i] += w*v
    return ans

def patch():
    # Integrate theta' by the first integral. Check the original vector equation.
    a,k = 1.5,.75
    h = 1/512
    step = lambda t:m.sqrt(a*a*(1+k*k*m.sin(t)**2)-1)
    theta = [m.pi/2]
    for _ in range(130):
        t = theta[-1]
        A = step(t)
        B = step(t+h*A/2)
        C = step(t+h*B/2)
        D = step(t+h*C)
        theta.append(t+h*(A+2*B+2*C+D)/6)
    def N(i,j):
        t = theta[i] if i>=0 else m.pi-theta[-i]
        u = k*(.17+j*h)
        return (m.sin(t)*m.cos(u),m.sin(t)*m.sin(u),m.cos(t))
    def dot(u,v):
        return sum(x*y for x,y in zip(u,v))
    err=0.
    means = [0.]*4
    for i in range(-128,129):
        n = N(i,0)
        def diff(dx,dy,weights,scale):
            return [sum(c*N(i+dx*l,dy*l)[j] for l,c in zip(range(-2,3),weights))/scale
                    for j in range(3)]
        X,Y,XX,YY,XY = [],[],[],[],[]
        for dx,dy,v,w in ((1,0,X,XX),(0,1,Y,YY)):
            v.extend(diff(dx,dy,(1,-8,0,8,-1),12*h))
            w.extend(diff(dx,dy,(-1,16,-30,16,-1),12*h*h))
        XY = [(N(i+1,1)[q]-N(i+1,-1)[q]-N(i-1,1)[q]+N(i-1,-1)[q])/(4*h*h)
              for q in range(3)]
        A,B,C = 1+dot(X,X),dot(X,Y),1+dot(Y,Y)
        d = m.sqrt(A*C-B*B)
        v = [(C*x-2*B*y+A*z)/d**2 for x,y,z in zip(XX,XY,YY)]
        err = max(err,abs(B/d),*(abs(x-y*dot(n,v)) for x,y in zip(v,n)))
        for j,t in enumerate((d-1,1-C/d,1-A/d,1-d)):
            means[j] += (1 if abs(i)==128 else 4 if i%2 else 2)*t/(3*256)
    return means+[err]

def compute_data():
    data = graph_rows()
    data['support'] = [support(c) for c in ((1,1,1),(1,.5,-.25),(1,.4,-1),
                      (1,-.25,-.5),(.7,.2,-1),(-1,-1,-1),(0,0,-1))]
    data['concentration'] = [2/n*(1-1/(1+n)) for n in (3,15,63)]
    data['mixedA'] = mix(.2,.8)
    data['mixedB'] = mix(-.3,.8)
    data['stationary'] = patch()
    e = [1+.6*m.cos(m.tau*i/128) for i in range(128)]
    data['slice'] = [m.fsum(e)/128,m.fsum(t/(1+t) for t in e)/128]
    return data

replay_data = compute_data
