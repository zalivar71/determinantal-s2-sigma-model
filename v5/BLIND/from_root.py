"""Reconstruct the unit-weight coefficient from a retarded root, without data files."""
import math as m

def jet(a,s,x,z,dx,dz):
    # Taylor coefficients in the displacement t*(dx,dz).
    # D(t) solves D^2 = (z+s*D)^2 + x^2 at the displaced position.
    lam=1-s*s
    r=[x*x+z*z,2*(x*dx+z*dz),dx*dx+dz*dz,0.]
    p=[s*z,s*dz,0.,0.]
    D=[(p[0]+m.sqrt(p[0]**2+lam*r[0]))/lam]
    for n in (1,2,3):
        q=sum(D[i]*D[n-i] for i in range(1,n))
        D.append((r[n]+2*p[1]*D[n-1]-lam*q)/(2*(lam*D[0]-p[0])))
    # Retarded Jacobian times distance, followed by reciprocal series.
    J=[lam*d-h for d,h in zip(D,p)]
    G=[1/(4*m.pi*J[0])]
    for n in (1,2,3):
        G.append(-sum(J[i]*G[n-i] for i in range(1,n+1))/J[0])
    # At zero spatial derivatives and f_t=0 in the graph frame,
    # -det(g)=1-u_t^2+sin(f)^2 (u_t+a)^2 / (1-a^2).
    # The cross coefficient of the negative square root is minus half
    # the coefficient of f^2 u_t because no term is linear.
    def mixed(u):
        return (u+a)**2/(1-a*a)
    coupling=(mixed(1.)-mixed(-1.))/4
    return -coupling**2*s*s*6*G[3]

def force(a,s,t,r=1.):
    x,z=m.sin(t),m.cos(t)
    def third(i,j):
        return jet(a,s,r*x,r*z,i,j)
    # Polarization of the symmetric third derivative gives d_x d_z^2.
    X=(third(1,1)-third(-1,1)-2*third(1,0))/6
    Z=third(0,1)
    return x*X+z*Z,z*X-x*Z

def derive(a,s):
    if not 0<a<1 or not 0<s<1:
        raise ValueError('positive subunit rates required')
    axial=force(a,s,0)[0]
    side=force(a,s,m.pi/2)[0]
    if not axial>0>side:
        raise ValueError('not bracketed')
    lo,hi=0,m.pi/2
    for _ in range(55):
        t=(lo+hi)/2
        if force(a,s,t)[0]>0:lo=t
        else:hi=t
    K=-axial/side
    return K,m.degrees(t),K*m.tan(t)**3,force(a,s,t)[1]/axial,force(a,s,0,2)[0]/axial

def main():
    for a in (.3,.6,.87):
        for s in (.1,.5,.8):
            print(a,s,*derive(a,s))
if __name__=='__main__':
    main()
