"""Local data and component accounting. No integration of the field equation."""
import json
from itertools import product
from pathlib import Path
import numpy as np

p=Path(__file__).resolve().parents[1]

def encode(obj):
    return json.dumps(obj,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'

def cycles(A,B):
    unseen=set(product(range(2),repeat=2))
    ans=[]
    while unseen:
        i,j=min(unseen)
        path=[]
        while (i,j) in unseen:
            unseen.remove((i,j))
            path.append(10*(i+1)+j+1)
            new=B if i==j else A
            if new:
                i=1-i
            else:
                j=1-j
        ans.append(path)
    return ans

def accounting():
    # Finite check only. Bits = membership before, in the middle, after.
    # Redistribution at fixed middle membership keeps its two totals.
    def history(types):
        cube=np.zeros((3,2,3),dtype=int)
        for k,t in enumerate(types):
            i,j=divmod(k,2)
            for a,b,c in product(range(2),repeat=3):
                w=10+4*a+2*b+c + (t*(1-2*c)*(1+a+b))
                cube[(i+1)*a,b,(j+1)*c]+=w
        return cube
    choices=[]
    for a,b,c,d in product(range(2),repeat=4):
        if a+b==c+d==a+c==b+d==1:
            choices.append([a,b,c,d])
    diff=history(choices[1])-history(choices[0])
    single=history([1,0,0,0])-history([0]*4)
    return dict(cycles=[cycles(0,0),cycles(1,0),cycles(1,1)],choices=choices,
                left=diff.sum(axis=2).tolist(),right=diff.sum(axis=0).tolist(),
                joint=diff[:,1,:].tolist(),single=single.sum(axis=0).tolist(),
                same=int(abs(history([0]*4)-history([0]*4)).sum()))

def walls(n):
    l,w=np.polynomial.legendre.leggauss(n)
    gamma=6/5
    nu=2/3
    a=nu*np.exp(-1/(1-l*l))
    angle=np.arange(16)*2*np.pi/16
    normal=np.stack([np.cos(angle),np.sin(angle)],axis=1)
    out=[]
    for radius in (1/8,1/16,1/32,1/64):
        f=gamma*radius*normal
        # Derivative of (f1,f2,1-|f|^2/4)/(1+|f|^2/4) in ambient R^3.
        q=(f*f).sum(axis=1)/4
        N=np.column_stack([f,1-q])/(1+q[:,None])
        D=np.zeros((len(f),3,2))
        D[:,:2]=np.eye(2)
        D[:,2]=-f/2
        D=(D-N[:,:,None]*f[:,None,:]/2)/(1+q[:,None,None])
        G=gamma*D
        base=np.eye(3)+G @ G.swapaxes(1,2)
        radial=[]
        loss=[]
        energies=[]
        for direction in (f,np.column_stack([-f[:,1],f[:,0]]),-f,0*f):
            v=-a[:,None,None]*np.einsum('ijk,ik->ij',D,direction)
            M=base[None]-v[...,None]*v[...,None,:]
            d=np.sqrt(np.linalg.det(M))
            pi=d[...,None]*np.linalg.solve(M,v[...,None])[...,0]
            energies.append(d+(pi*v).sum(axis=2)-1)
            S=-np.einsum('ijk,nij->nik',G,pi)
            wall=(S*normal).sum(axis=2)
            radial.append(float(2*np.pi/radius*(w @ wall.mean(axis=1))))
            loss.append(float(2*np.pi/radius*(w @ abs(wall).mean(axis=1))))
        k=gamma/(1+gamma**2*radius**2/4)
        analytic=2*np.pi*(w @ (k*k*a/np.sqrt(1-(k*radius*a)**2/(1+k*k))))
        limit=2*np.pi*gamma**2*(w @ a)
        out.append(dict(n=n,r=radius,flux=radial,loss=loss,wall=analytic,axis=limit,
                        gap=float(np.max(abs(energies[0]-energies[1]))),
                        emin=float(np.min(energies))))
    return out

def compute():
    return dict(count=accounting(),rows=[r for n in (48,96,144) for r in walls(n)])
