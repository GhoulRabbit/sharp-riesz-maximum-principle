"""Independent checks of selected identities. Run with Python 3.10 or later."""
from fractions import Fraction as Q
from itertools import permutations, product
from math import acos, atan, cos, exp, fsum, gamma, isclose, log, log1p, pi, sin, sqrt, tan


def require(test, name):
    if not test:
        raise ArithmeticError(name)


def approx(x, y, tol=2e-11):
    require(isclose(x, y, rel_tol=tol, abs_tol=tol), (x, y))


def simpson(f, n=8192):
    return fsum((1 if j in (0, n) else 2 if j % 2 == 0 else 4) * f(j/n)
                for j in range(n + 1)) / (3*n)


def omega(d):
    return 2*pi**(d/2)/gamma(d/2)


def beta(a, b):
    return gamma(a)*gamma(b)/gamma(a+b)


def rho(m, delta):
    return gamma(delta/2)*gamma((m+1)/2)/(gamma(m/2)*gamma((1+delta)/2))


def constants():
    for k in range(1, 32):
        mean = gamma(k/2)/(sqrt(pi)*gamma((k+1)/2))
        leading = 2*omega(k)/omega(k+1)
        approx(leading*mean, 2/pi)
        approx(mean*rho(k, 1), 1)
        approx(1e-8*rho(k, 1e-8), leading, 1e-8)
    approx(2*omega(2)/omega(3), 1)
    print("PASS  Surface areas, mean absolute coordinate and gamma factors for 1 <= k <= 31")


def scalar():
    for delta in (1e-6, 0.01, 0.2, 0.8, 1.0):
        c = 1/beta(0.5, (1+delta)/2)
        e_z = 2*c/delta
        for q in (0, 0.01, 0.3, 1, 2, 7, 20):
            angle = atan(q)
            derivative = 2*c*angle*simpson(lambda t:cos(t*angle)**delta)
            phi = q*derivative + e_z*(1+q*q)**(-delta/2)
            upper = e_z*sqrt(1+q*q)
            require(phi <= (1+1e-11)*upper, (delta, q, phi, upper))
            if delta == 1 or q == 0:
                approx(phi, upper)
            else:
                require(phi < upper, (delta, q))
    print("PASS  35 scalar marginal comparisons including both equality cases")


def kx(x, y):
    diff = [a-b for a,b in zip(x,y)]
    return diff[0]/sum(t*t for t in diff)


def triangles():
    pts = [Q(i, 7) for i in range(-15, 16)]
    for t,u in permutations(pts, 2):
        x, y, z = (Q(0), Q(1)), (t, Q(0)), (u, Q(0))
        projected = sum(kx(a,b)*kx(a,c) for a,b,c in ((x,y,z),(y,x,z),(z,x,y)))
        require(projected == 1/((1+t*t)*(1+u*u)), (t,u))
    print("PASS  930 projected order-one triangle identities in rational arithmetic")


def entropy():
    same = 2*simpson(lambda t: 0 if t == 0 else 4 if t == 1
                     else -16*t**3*log(t)/(1-t**4))
    opposite = simpson(lambda t: 0 if t == 0 else
                       4*t**3*(log1p(t**4)/t**4 - 4*log(t)/(1+t**4)))
    approx(same, pi*pi/3)
    approx(opposite, pi*pi/6)
    approx(4*(same+opposite), 2*pi*pi)
    print("PASS  Same and opposite rays sum to 2 pi^2 after both multiplicities")


def boundary():
    # Test the integration by parts for A(t) = sum_{r_i<t} a_i,
    # w(t) = (1-t/R)_+, b(t) = c*t^2, and V(t) = integral w dA.
    R = Q(6)
    radii = [Q(1,2), Q(2), Q(9,4), Q(5)]
    for weights in product((-2, 0, 3), repeat=len(radii)):
        for c, T in [(Q(5,7),Q(-3,4)), (Q(-2,9),Q(2))]:
            w = lambda t: 1-t/R
            V = sum(w(t)*a for t,a in zip(radii, weights))
            lhs = sum(a/R*(c*(R**3-t**3)/3-T*(R-t)) for t,a in zip(radii,weights))
            inside = sum(2*c*a/R*(t*(R**2-t**2)/2-(R**3-t**3)/3)
                         for t,a in zip(radii,weights))
            require(lhs == V*(c*R*R-T)+inside, (weights,c,T))
    print("PASS  162 radial integration-by-parts identities in rational arithmetic")


def truncation():
    for delta in (1e-6, 0.005, 0.08, 0.24):
        s = 1-delta
        x = pi*delta/2
        c = 1/(pi*tan(x))
        approx(c*beta(s/2, 1/2), rho(1, delta))
        for q,t in product((0, 0.1, 0.83, 0.999, 1), (0, 0.05, 0.6, 1)):
            a,b = acos(t),acos(q*t)
            def f(v):
                if v == 0 or a == b:
                    return 0.
                return 4*v**3*(b-a)/sin(a+(b-a)*v**4)**delta
            integral = simpson(f)
            require(integral >= b-a-1e-10, (delta,q,t,integral))
            approx(2*delta*c*(b-a), (4/pi**2)*(x/tan(x))*(b-a))
            if delta == 1e-6:
                approx(2*delta*c*integral, (4/pi**2)*(b-a), 1e-6)
    delta = 0.1
    x = pi*delta/2
    require((x/tan(x))*exp(1/delta)/(1-delta) > 20000, "thin annulus")
    print("PASS  80 annular integrals, line normalization and thin-annulus obstruction")


if __name__ == "__main__":
    constants()
    scalar()
    triangles()
    entropy()
    boundary()
    truncation()
