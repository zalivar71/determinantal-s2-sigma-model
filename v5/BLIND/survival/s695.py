from pathlib import Path
import math
import json
import numpy as np

p = Path(__file__).resolve().parents[1]
pi = math.pi
n = 9
modes = np.arange(1,2*n-2,2)
eye = np.eye(len(modes))


def encode(d):
    return json.dumps(d, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False)+'\n'


def norm(a):
    t = (a+1)/n
    return 4*pi/n*math.gamma(t)*math.gamma(2-t)


def curvature(m):
    t = (m+1)/n
    j = pi/(6*n)*math.gamma(t)*math.gamma(4-t)
    if m<n:
        return 24*j*(1-t)/(3-t)
    if m>3*n-2:
        return 24*j*(t-3)/(t-1)
    return 0.


def predicted(a,b):
    # Minus R(a,b) in normalized coordinates, path coordinates unnormalized.
    return np.array([[(float(b+c==a+d)*curvature(b+c) -
                       float(a+c==b+d)*curvature(a+c))/math.sqrt(norm(c)*norm(d))
                      for c in modes] for d in modes])


class Plane:
    def __init__(self,level):
        na = [48,72][level]
        x,w = np.polynomial.legendre.leggauss([8,10][level])
        y = (np.arange(-39,40,2)[:,None]+x).ravel()
        r = np.exp(y/n)
        self.w = np.repeat(np.tile(w,40)*r*r*(2*pi/(n*na)),na)
        z = (r[:,None]*np.exp(2j*pi*np.arange(na)/na)).ravel()
        self.ref = z**n
        self.basis = z[:,None]**modes
        self.root = np.sqrt([norm(i) for i in modes])
        self.frames = self.basis/self.root
        self.steps = [2,4][level]

    def gamma(self, w, dw):
        den = 1+abs(w)**2
        q = self.frames
        weight = 4*self.w/den**2
        gram = (q.conj().T@(weight[:,None]*q)).real
        conn = (q.conj().T@((-2*weight*w.conj()*dw/den)[:,None]*q)).real
        return -np.linalg.solve(gram,conn)

    def travel(self,a,b,h):
        m = eye.copy()
        w = self.ref.copy()
        u,v = [self.basis[:,j//2]*(h/self.steps) for j in (a,b)]
        for dw in (u,v,-u,-v):
            for _ in range(self.steps):
                left = self.gamma(w,dw)
                mid = self.gamma(w+dw/2,dw)
                right = self.gamma(w+dw,dw)
                k1 = left @ m
                k2 = mid@(m+k1/2)
                k3 = mid@(m+k2/2)
                k4 = right@(m+k3)
                m += (k1+2*k2+2*k3+k4)/6
                w = w+dw
        return m


def matrices(level):
    ring = Plane(level)
    out = []
    for h in (.06,.03,.015):
        x,y,back = [ring.travel(a,b,h) for a,b in [(1,5),(3,5),(5,1)]]
        a,b = (x-eye)/h**2,(y-eye)/h**2
        comm = b @ a-a @ b
        out.append(dict(h=h,level=level,x=a.tolist(),y=b.tolist(),order=comm.tolist(),
                        reverse=float(np.linalg.norm(back @ x-eye)),
                        norm=float(max(np.linalg.norm(z.T @ z-eye) for z in (x,y,back))),
                        scale=float(max(np.linalg.norm(z[:,n//2]) for z in (a,b))),
                        read=float(x[0,2])))
    return out


def stresses():
    rng = np.random.default_rng(695)
    result = []
    for group in ('general','positive','negative','quiet'):
        e6,e9,defect,top,lower = [],[],[],[],[]
        for _ in range(64):
            g = rng.normal(size=(2,3))*10**rng.uniform(-1,1)
            mom = rng.normal(size=2)*10**rng.uniform(-1,1)
            if group!='general':
                g[:,:2] = np.eye(2)*rng.uniform(.1,5)
                if group=='quiet':
                    g[:,2] = 0.
                mom = g[:,2]*(1 if group=='positive' else -1)
            c = np.eye(2)+g @ g.T
            h = math.sqrt(np.linalg.det(c)+mom @ c @ mom)
            vel = c @ mom/h
            cf = c-np.outer(vel,vel)
            d = math.sqrt(np.linalg.det(cf))
            lam = d*np.linalg.inv(cf)
            T = g.T @ lam @ g+(1-d)*np.eye(3)
            a = np.linalg.norm(np.cross(g[0],g[1]))
            w = h-1
            q = 3*w-4*a-2*(w-a)**2/h
            miss = np.trace(lam)-2+2*(np.linalg.det(c)-(1+a)**2)/h
            e6.append(abs(q-np.trace(T)-miss)/h)
            B = math.sqrt(np.linalg.det(c-np.outer(g[:,2],g[:,2])))
            s = -mom @ g[:,2]
            e9.append(abs(h*T[2,2]-h+B*B-s*s)/h**2)
            defect.append((q-np.trace(T))/h)
            top.append((w-2*abs(np.linalg.det(g[:,:2]))-T[2,2])/h)
            lower.append((T[2,2]+w)/h)
        result.append(dict(group=group,trace=float(max(e6)),axis=float(max(e9)),
                           min_trace=float(min(defect)),min_top=float(min(top)),
                           max_top=float(max(top)),min_lower=float(min(lower))))
    return result


def compute():
    a,b = predicted(1,5),predicted(3,5)
    return dict(theory=dict(x=a.tolist(),y=b.tolist(),order=(b @ a-a @ b).tolist()),
                tests=matrices(0)+matrices(1), stresses=stresses())
