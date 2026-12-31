from pathlib import Path
import json
import mpmath as mp
p=Path(__file__).resolve().parents[1]

def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+'\n'

def jet(k):
    u,v,f,g,h,l=map(mp.mpf,(2,-1,3,1,-2,4))
    def dot(a,b):
        return sum(x*y for x,y in zip(a,b))
    def scaled(a,x):
        return [v*x for v in a]
    def sub(a,b):
        return [x-y for x,y in zip(a,b)]
    def raw(t):
        n=scaled([u*t,v*t,1],1/mp.sqrt(1+(u*u+v*v)*t*t))
        def proj(a):
            return sub(a,scaled(n,dot(a,n)))
        x=proj([k+t*f,t*g,0])
        y=proj([t*h,k+t*l,0])
        xx,yy,xy=dot(x,x),dot(y,y),dot(x,y)
        d=mp.sqrt((1+xx)*(1+yy)-xy*xy)
        p=scaled(sub(scaled(y,1+xx),scaled(x,xy)),-1/d)
        return [n[i-2]*p[i-1]-n[i-1]*p[i-2]-x[i] for i in range(3)]
    def variation(i):
        return mp.diff(lambda t:raw(t)[i],0)
    # Derivative of the projection of a constant tangent vector.
    def rotate(t):
        n=[mp.sin(k*t),0,mp.cos(k*t)]
        return sub([u,v,0],scaled(n,dot([u,v,0],n)))
    def rotate_y(t):
        n=[0,mp.sin(k*t),mp.cos(k*t)]
        return sub([u,v,0],scaled(n,dot([u,v,0],n)))
    return [variation(i) for i in range(3)]+[
        sum(mp.diff(lambda t:fn(t)[2],0)**2 for fn in (rotate,rotate_y))]

def pole(m,B):
    # t = log(r/s), s = exp(-B/m)
    def density(t):
        w=mp.exp(-m*t)
        return 2*mp.pi*4*m*m*w*w/(1+w*w)**2
    cut=mp.log(B)
    outer=mp.mpf(B)/m
    return [mp.quad(density,[-mp.inf,0]),mp.quad(density,[0,mp.log(2)]),
            mp.quad(density,[cut,mp.inf]),
            B*mp.quad(lambda t:2*mp.pi/(outer-cut)**2,[cut,outer])]

def matrix_test(q):
    D=mp.matrix([[1,2,-1],[0,q,q]])
    M=mp.diag([2,5])
    a=mp.matrix([2,-3])
    H=D.T*M**-1*D
    W,E=mp.eigsy(H)
    V=D.T*(D*D.T)**-1*a
    def read(v):
        return (a.T*M**-1*D*v)[0]
    weights=[read(E[:,i])*(E[:,i].T*V)[0] for i in (1,2)]
    def signal(t):
        return sum(weights[i-1]*mp.cos(mp.sqrt(W[i])*t) for i in (1,2))
    t=1/q
    return [W[0],W[1],W[2],sum(weights),signal(t),
            mp.quad(signal,[0,t])/t,(V.T*H*V)[0],mp.norm(V)]

def compute_data():
    with mp.workdps(36):
        result={'jet':sum([jet(mp.mpf(k)) for k in ('0','.5','3')],[]),
                'pole':[],'capacity':[],'pair':[]}
        for B in (24,96):
            for m in (1,2,3):
                values=pole(m,B)
                result['pole'].extend(values[:3])
                result['capacity'].append(values[3])
        for q in (mp.mpf('1'),mp.mpf('.1')):
            result['pair'].extend(matrix_test(q))
        return {key:[float(t) for t in items] for key,items in result.items()}

replay_data = compute_data
