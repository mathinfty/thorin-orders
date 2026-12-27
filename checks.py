"""Independent spot checks for thorin.tex. Run with Python 3 and mpmath.

The differential-equation checks and the finite difference use fractions.
Quadratures and contour coefficients are numerical diagnostics. They do
not establish a sign on a continuum or in all derivative orders.
"""

from fractions import Fraction as F
from math import comb

import mpmath as mp


def check(condition, where):
    if not condition:
        raise AssertionError(where)


def near(x, y, tol="1e-26"):
    error = abs(x - y) / max(1, abs(x), abs(y))
    check(error <= mp.mpf(tol), (x, y, error))
    return error


def gauss_ode():
    """Substitute J = w*Y(z) and eliminate Y'' with the Gauss equation."""
    count = 0
    for a in (F(1, 5), F(4, 3), F(7, 2)):
        for b in (F(1, 4), F(1, 2), F(1), F(3, 2), F(7, 3)):
            m = 2*a + b
            check(m/2 - 2*a*(a+b)/m == b*b/(2*m), ("u=2", a, b))
            for u in (F(13, 12), F(7, 4), F(199, 100), F(201, 100), F(5)):
                z, dz = u*(2-u), 2*(1-u)
                g = (m-1)/u + 1/(2*(u-1))  # w'/w
                dg = -(m-1)/u**2 - 1/(2*(u-1)**2)
                P = 2/u + 2*m/(u*(u-2))
                Q = 1/(4*(u-1)**2) - b*b/(u*(u-2))
                factor = dz**2/(z*(1-z))
                c0 = dg + g*g + P*g + Q + factor*a*(a+b)
                c1 = (2*g+P)*dz - 2 + factor*((m+1)*z-m)
                check(c0 == c1 == 0, ("Gauss", a, b, u, c0, c1))
                count += 1
    print(f"Gauss equation at {count} rational points and 15 slopes at u=2 passed.")


def boundary():
    """Use q=(1-r^2)^2 and a scaled Bessel function in the product integral."""
    def scaled_k(b, z):
        if z < 10000:
            return mp.exp(z)*mp.besselk(b, z)
        # Large positive arguments only. Avoid huge cancelling exponentials.
        term = total = mp.mpf(1)
        for k in range(1, 15):
            term *= (4*b*b - (2*k-1)**2)/(8*k*z)
            total += term
        return mp.sqrt(mp.pi/(2*z))*total

    def integrand(r, a, b, t):
        y = (1-r)*(1+r)
        z = 2*t*y/(r*r*(1+y))
        return (8*y**(2*a+b-1)*mp.exp(-2*t*y/(1+y))
                * scaled_k(b, z)/(r*(1+y)))

    errors = []
    for row in (("0.75", "0.25", "0.9"), ("1", "0.5", "2"),
                ("1.25", "1.5", "0.6"), ("1.7", "2.5", "1.4")):
        a, b, t = map(mp.mpf, row)
        val = mp.quad(lambda r: integrand(r, a, b, t), [0, 0.5, 1])
        cut = mp.hyperu(a, 1-b, mp.mpc(-t, 0))
        errors.append(near(val, mp.gamma(a)*mp.gamma(a+b)*abs(cut)**2/t**b))
    print("Four boundary products passed. Maximum error", mp.nstr(max(errors), 5))


def phases():
    """For 0<p<=1 the upper boundary phase of U is -pi*p*F.

    This follows by integrating the Stieltjes formula for the logarithmic
    derivative from zero, then taking the boundary limit of the imaginary
    part. For p=b=1/2 and for p=1, b=1/2 use elementary erfi forms.
    """
    pi = mp.pi
    points = [0, 0.5, 1, 2, 4, 8, 12]

    def measure(s):
        # f_{1/2,1/2}(s^2) * 2s
        return 4*mp.exp(s*s)/(pi**mp.mpf("1.5")*(1+mp.erfi(s)**2))

    def delta(s):
        w = mp.erfi(s)
        phase = mp.arg(1-mp.sqrt(pi)*s*mp.exp(-s*s)*(w+1j))
        return (2*mp.atan(w)+phase)/pi

    errors = [near(mp.quad(measure, points), 1)]
    errors.append(near(mp.quad(lambda s: 2*delta(s)/s, points), mp.log(pi/2)))
    for x in (mp.mpf("0.75"), mp.mpf(3)):
        h = mp.hyperu(0.5, 0.5, x)
        errors.append(near(mp.quad(lambda s: measure(s)/(x+s*s), points),
                           mp.hyperu(1.5, 1.5, x)/h))
        log_ratio = mp.log((pi/2)*mp.hyperu(1, 0.5, x)/h**2)
        errors.append(near(mp.quad(lambda s: 2*x*delta(s)/(s*(x+s*s)), points),
                           log_ratio))
    print("Mass, Stieltjes transform and Poisson exponent passed. Maximum error",
          mp.nstr(max(errors), 5))


def signs(xs):
    out = []
    for x in xs:
        s = int(mp.sign(x))
        if s and (not out or s != out[-1]):
            out.append(s)
    return out


def orders():
    """Compare the density ratio to 1 and recover both CDFs from phases."""
    a, A = mp.mpf("0.25"), mp.mpf("0.75")
    grid = [mp.mpf(10)**(mp.mpf(j)/5) for j in range(-35, 8)]
    for b in map(mp.mpf, ("0.2", "0.5", "0.55", "0.9", "1", "1.15", "2", "3")):
        ratio, cdf = [], []
        normal = mp.gamma(a+1)*mp.gamma(a+b)/(mp.gamma(A+1)*mp.gamma(A+b))
        for t in grid:
            h, H = (mp.hyperu(p, 1-b, mp.mpc(-t, 0)) for p in (a, A))
            ratio.append(normal*abs(h/H)**2)
            cdf.append((mp.arg(h)/a-mp.arg(H)/A)/mp.pi)
        shape = signs(y-x for x, y in zip(ratio, ratio[1:]))
        check(shape == ([1] if b <= 0.5 else [-1, 1]), ("shape", b, shape))
        check(signs(x-1 for x in ratio) == ([-1, 1] if b <= 1 else [1, -1, 1]),
              ("density", b))
        check(signs(cdf) == ([-1] if b <= 1 else [1, -1]), ("CDF", b))
    print("Eight density and CDF patterns passed on a 43-point grid.")


def cylinder():
    """Expand after u=2*sqrt(q)/(1+sqrt(q)) and integrate by the beta formula."""
    errors = []
    prev = None
    for p in map(mp.mpf, ("-0.99", "-0.4", "0", "0.6", "2.5")):
        start = mp.sqrt(mp.pi)*mp.gamma(1+p/2)/mp.gamma((1+p)/2)
        coeff = [p*mp.beta(k+p, 0.5)*mp.hyp2f1(p, k+p, k+p+0.5, 0.5)
                 / (2**p*mp.factorial(k)) for k in range(1, 66)]
        vals = []
        for t in (mp.mpf("0.125"), mp.mpf(1), mp.mpf(3)):
            series = start + mp.fsum(c*(-t)**k for k, c in enumerate(coeff, 1))
            val = mp.exp(-t)*mp.gamma(1+p)*abs(mp.pcfd(-p, 1j*mp.sqrt(2*t)))**2
            errors.append(near(series, val))
            vals.append(val)
        if prev:
            r = [x/y for x, y in zip(prev, vals)]
            check(r[0] < r[1] < r[2], ("cylinder", p, r))
        prev = vals
    print("Fifteen cylinder products passed. Maximum error", mp.nstr(max(errors), 5))


def contour(a, A, c, alpha, x, order):
    """Approximate signed ordinary and log derivatives via Cauchy coefficients.

    Extract [z^k] of the normalized function and its logarithm at x*(1-z).
    Compare a full circle to its even nodes. For real data the lower half
    is obtained by reflection.
    """
    n, radius = 64, mp.mpf(1)/8
    base = [mp.hyperu(p, c, x**alpha) for p in (a, A)]
    logs = []
    for j in range(n//2 + 1):
        z = radius*mp.expjpi(mp.mpf(2*j)/n)
        w = (x*(1-z))**alpha
        u, v = (mp.hyperu(p, c, w)/v0 for p, v0 in zip((a, A), base))
        check(min(u.real, v.real) > 0, ("log branch", j, a, A, c))
        logs.append(A/a*mp.log(u)-mp.log(v))
    logs.extend(mp.conj(v) for v in logs[-2:0:-1])
    values = [mp.exp(L) for L in logs]

    def coeff(v, k):
        def sample(step):
            return step*mp.fsum((v[j]*mp.expjpi(-mp.mpf(2*j*k)/n)).real
                                for j in range(0, n, step))/(n*radius**k)
        fine = sample(1)
        near(fine, sample(2), "1e-17")
        return fine

    return tuple([coeff(v, k) for k in range(1, order+1)] for v in (values, logs))


def quotients():
    one = mp.mpf(1)
    rows = [
        # a, A, c, check logarithmic as well as ordinary signs
        ("0.8", "1.3", "0", True), ("0.8", "1.3", "0.45", True),
        ("0.9", "1.4", "1", True), ("1.6", "2.8", "2.6", True),
        ("0.7", "2.9", "3.7", True), ("1.2", "2.1", "3.1", True),
        ("0.8", "1.5", "3.5", False), ("2.4", "7.2", "9.2", False),
    ]
    for sa, sA, sc, logarithmic in rows:
        a, A, c = map(mp.mpf, (sa, sA, sc))
        d, L = contour(a, A, c, one, one, 10)
        check(min(d) > 0 and (not logarithmic or min(L) > 0), (a, A, c))
    print("Eight power quotients passed through derivative order 10.")

    a, A = mp.mpf("0.7"), mp.mpf("1.1")
    for b in map(mp.mpf, ("1.2", "1.5", "2", "2.6")):
        limit = one/min(b, 2)
        d, L = contour(a, A, 1-b, limit, one, 10)
        check(min(d+L) > 0, ("endpoint", b))
        d, _ = contour(a, A, 1-b, limit+one/5, mp.mpf("1e-7"), 2)
        check(d[1] < 0, ("above endpoint", b))
    print("Four power substitutions passed at and above the proposed endpoint.")


def exact_obstruction():
    """A rational witness that the c=6 doubling quotient can fail to be CM.

    Write H_p(x)=E[(1+T_p/x)^(5-p)], T_p~Gamma(p,1). For 0<p<=1,
    replacing the exponent by 5 gives the upper bound below. For the lower
    bound use (1+y)^(5-p) >= 1+y^(5-p) and E[T_p^(5-p)]=24/Gamma(p).
    Log-convexity gives Gamma(1+p)<=1. Also x^p>=1+p*log(x)>=1-p/x.
    All lower bounds used here are positive.
    """
    def bounds(p, x):
        check(0 < p < x and p <= 1, (p, x))
        lower = 1 + 24*p*(1-p/x)/x**5
        product = upper = F(1)
        for k in range(1, 6):
            product *= (p+k-1)/x
            upper += comb(5, k)*product
        return lower, upper

    eps = F(1, 10**14)
    a = eps**5/24
    cap = F(0)
    for j in range(15):
        x = eps*(2 + F(j-7, 14))
        lo, hi = bounds(a, x)
        lo2, hi2 = bounds(2*a, x)
        # Upper bound on the forward difference of order 14 of H_a^2/H_{2a}.
        cap += comb(14, j)*(-lo**2/hi2 if j % 2 else hi**2/lo2)
    check(cap < F(-6, 10**10), "forward difference")
    print("Exact upper bound on the order-14 forward difference is below -6e-10.")


if __name__ == "__main__":
    mp.mp.dps = 50
    print(f"mpmath {mp.__version__} with {mp.mp.dps} decimal digits")
    gauss_ode()
    exact_obstruction()
    boundary()
    phases()
    orders()
    cylinder()
    quotients()
    print("All finite checks passed.")
