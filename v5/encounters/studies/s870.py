from pathlib import Path
from decimal import Decimal as D, localcontext
import json
p=Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n'


def compute_data():
    with localcontext() as ctx:
        ctx.prec=55
        a,b=D('.6'),D('.8')
        m=a/b
        mu,eps=D('.25'),D('.001')
        G=D('.85')
        volume=1/(mu*eps)
        test=eps
        def density(g,q):
            root=(1+q*q).sqrt()
            l=(1+g*g).sqrt()
            return (root*l-b-a*q,-q*g,-g*root/l)
        qmin=a/(b*b+test*test).sqrt()
        local=[density(test,qmin)[0],qmin*(1+test*test).sqrt()/(1+qmin*qmin).sqrt(),
               a-qmin/((1+test*test)*(1+qmin*qmin)).sqrt()]

        # Half of the cell has slope +1, split equally between the two signs.
        cells=[(D('.25'),1,1),(D('.25'),1,-1),(D('.5'),-1,0)]
        def block(main,orientation,active):
            w=S=j=Q=Dg=D(0)
            for weight,grad,h in cells:
                g=orientation*eps*grad
                r=mu*eps*(-grad if main else (h if active else 0))
                dw,ds,dj=density(g,m+r)
                vol=volume*weight
                w+=vol*dw
                S+=vol*ds
                j+=vol*dj
                Q+=vol*r
                Dg+=vol*(dw-density(g,qmin)[0])
            return w,S,j,Q,Dg
        k=eps*volume/(1+eps*eps).sqrt()*sum(
            wt*((1+(m+mu*eps*h)**2).sqrt()-(1+m*m).sqrt()-a*mu*eps*h)
            for wt,grad,h in cells)
        arm=G/(2*k)
        r0=1/(2*eps)
        def totals(sign):
            central=volume*density(D(0),m+mu*eps)[0]
            W=dg=central
            J=B=P=I=D(0)
            Q=D(1)
            for r,cell in [(r0,block(True,1,False)),(arm,block(False,1,sign==1)),
                           (arm,block(False,-1,sign==-1))]:
                w,s,j,q,z=cell
                for flip in [-1,1]:
                    P+=flip*s
                    I+=flip*j
                    W+=w
                    Q+=q
                    J+=(flip*r)*(flip*s)
                    B+=(flip*r)*(flip*j)
                    dg+=z
            return [W,P,I,Q,J,B,J-a*B,dg]
        def floats(row):
            return list(map(float,row))
        # Powers in mu when eps=mu^p.
        pwr=8
        L=-(1+pwr)//3
        W=2*pwr+3*L
        extra=W+2
        kpow=3*L+3*pwr+2
        rpow=-kpow
        powers=[L,W,extra,rpow,extra+rpow+pwr,2+L,3*L-pwr+3*pwr,-4+pwr]
        return dict(local=floats(local),arms=floats([r0,arm,k]),
                    plus=floats(totals(1)),minus=floats(totals(-1)),
                    remove=floats(totals(0)),powers=powers)

replay_data = compute_data
