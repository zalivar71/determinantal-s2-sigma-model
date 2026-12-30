"""Exact rational substitutions for the two coordinate systems in section 2.5."""
from fractions import Fraction as F


def check():
    count = 0
    for a,c in [(F(3,5),F(4,5)),(F(5,13),F(12,13)),(F(12,13),F(5,13))]:
        for p in (F(-1),F(-1,4),F(0),F(2,7),F(3)):
            # Use derivatives of phi = at + c F(U), ct-z = U+aF(U).
            J = 1+a*p
            t,z = a+c*c*p/J, -c*p/J
            root = c/J
            q,H = t/root,(1+z*z)/root
            if (J<=0 or 1-t*t+z*z != root**2 or (1-a*t)/c != root
                    or q != (a+p)/c or (H-a*q-c)*J != c*p*p
                    or -q*z*J != p*p+a*p or (q-a/c)*J != (p+a*p*p)/c
                    or (H-1/c)*J != (p*p+a*p)/c):
                raise ValueError((a,c,p))
            count += 1
    print("PASS",count,"rational tests of the Jacobian, determinant and densities")


if __name__ == "__main__":
    check()
