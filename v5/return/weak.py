"""Direct symmetric characteristic mesh, fixed point. No early probe error."""
from pathlib import Path
import math
import json
import hashlib
import mpmath as mp

def circle(r,n,k):
    # Positive circle and its rotated reverse. The second half is a half-turn.
    sn,cs=mp.sin(r),mp.cos(r)
    pts=[]
    for i in range(n+1):
        angle=2*mp.pi*i/n
        pts.append(tuple(int(mp.nint(a*k)) for a in
                         (cs**2+sn**2*mp.cos(angle),sn*mp.sin(angle),sn*cs*(1-mp.cos(angle)))))
    path=pts+[(x,-z,y) for x,y,z in pts[-2::-1]]
    return path+[(x,-y,-z) for x,y,z in path[1:]]

def diamond(row):
    # At (i,j) and (j,i) the map is identical. Keep only the upper triangle.
    end=[row[-1]]
    for i in range(1,len(row)):
        a,b,c=row[i-1]
        u,v,w=row[i]
        for j in range(i,len(row)):
            x,y,z=row[j]
            X,Y,Z=x+u,y+v,z+w
            d=X*X+Y*Y+Z*Z
            t=2*(a*X+b*Y+c*Z)
            u,v,w=(t*X+d//2)//d-a,(t*Y+d//2)//d-b,(t*Z+d//2)//d-c
            row[j]=(u,v,w)
            a,b,c=x,y,z
        end.append(row[-1])
    return end

def calc(r,n,bits):
    mp.mp.dps=55
    k=1<<bits
    r=mp.mpf(r)/100
    raw=circle(r,n,k)
    def dev(pts):
        x=y=0
        p=mp.matrix([1,0,0]);u=mp.matrix([0,1,0])
        for a in pts[1:]:
            q=mp.matrix(a);q=q/mp.norm(q)
            t=q-p*mp.fdot(p,q)
            l=mp.norm(t)
            v=mp.matrix([p[1]*u[2]-p[2]*u[1],p[2]*u[0]-p[0]*u[2],p[0]*u[1]-p[1]*u[0]])
            d=mp.asin(l)/l
            x+=d*mp.fdot(t,u)
            y+=d*mp.fdot(t,v)
            u=u-(p+q)*(mp.fdot(u,q)/(1+mp.fdot(p,q)))
            p=q
        l=mp.sqrt(p[1]**2+p[2]**2)
        return x,y,p[1]*mp.asin(l)/l if l else 0,p[2]*mp.asin(l)/l if l else 0
    a,b,_,_=dev(raw)
    x,y,g,h=dev(diamond(raw))
    return list(map(float,(x,y,g,h,mp.sqrt(a*a+b*b))))

if __name__=='__main__':
    rows=[]
    for r in (10,12,14):
        for n,b in ((64,103),(128,103),(256,103),(256,133)):
            rows.append([r,n,b]+calc(r,n,b))
    print(json.dumps(dict(code=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),rows=rows),allow_nan=False))
