"""Negate and refute real algebra lemmas, then enclose constants with Fractions.

A non-unsat answer fails the build. This checks specific obligations, not every
line of the paper. See docs/verification.md for the trust boundary.
"""

from fractions import Fraction as F
from math import comb
from z3 import And, If, Ints, Not, Or, Reals, SolverFor, unsat


def refute(name, given, goal, logic="QF_NRA"):
    s = SolverFor(logic)
    s.set(timeout=15000)
    s.add(*given, Not(goal))
    answer = s.check()
    if answer != unsat:
        reason = s.reason_unknown() if str(answer) == 'unknown' else str(s.model())
        raise ArithmeticError(f"{name} failed with {answer} {reason}")
    print("UNSAT", name)


def algebra():
    a, b, t, z, r, g, h, x, y, u, v, w, p = Reals('a b t z r g h x y u v w p')
    dist = lambda x, y: If(x >= y, x-y, y-x)
    mid, rad = (a+b)/2, (b-a)/2
    refute("01 two-point obstruction", [a <= b], Or(dist(t,a) >= rad, dist(t,b) >= rad))
    refute("02 minimax achiever", [a <= z, z <= b], dist(mid,z) <= rad)
    refute("03 unique optimal center", [a <= b, dist(t,a) <= rad, dist(t,b) <= rad], t == mid)
    refute("04 energy bound update", [x >= 0, y >= 0, z <= x*x],
           z+y*y <= (x+y)**2)
    refute("05 geometric partial sum invariant", [(1-g)*x == 1-y],
           (1-g)*(x+y) == 1-g*y)
    refute("06 contraction margin", [0 < g, g <= h, h < 1, x >= 0,
                                      (1-g)*x == 1-h], x <= 1)
    refute("07 gain uniqueness from a nonzero tap", [x != 0, x*g == x*h], g == h)
    refute("08 first-repeat two-point separation", [x > 0, a < b, r >= 0,
           r*2 < (b-a)*x, dist(a*x,y) <= r], dist(b*x,y) > r)

    # Complete the square in the unknown, nuisance pulse sample p.
    refute("09 residual split", [],
           (1+g*g)*((x-p)**2+(y-g*p)**2) ==
           (y-g*x)**2+((1+g*g)*p-x-g*y)**2)
    refute("10 attaining the projection bound", [(1+g*g)*p == x+g*y],
           (1+g*g)*((x-p)**2+(y-g*p)**2) == (y-g*x)**2)
    # u, v, w, t are head energy, full second-block energy, window energy and dot product.
    refute("11 quadratic inversion", [],
           ((v-w-r)*(1+g*g)+w-2*t*g+u*g*g <= 0) ==
           ((u+v-w-r)*g*g-2*t*g+v-r <= 0))
    refute("12 residual derivative numerator", [],
           ((-2*t+2*g*u)*(1+g*g)-2*g*(w-2*g*t+g*g*u)) ==
           2*(t*g*g+(u-w)*g-t))
    # Compare stationary value with value at ANY competing h. Denominators positive.
    diff = (w-2*h*t+h*h*u)*(1+g*g) - (w-2*g*t+g*g*u)*(1+h*h)
    stationarity = t*g*g+(u-w)*g-t
    refute("13 stationary comparison identity", [],
           g*diff == t*(h-g)**2*(1+g*g)+(h*h-g*g)*stationarity)
    refute("14 positive-correlation minimum", [t>0, g>0, stationarity==0], diff >= 0)
    refute("15 negative-correlation maximum", [t<0, g>0, stationarity==0], diff <= 0)
    refute("16 fixed-pair orthogonal transform", [],
           (g*x-y)**2 + (x+g*y)**2 == (1+g*g)*(x*x+y*y))

    m,d,k,l,j,n,D = Ints("m d k l j n D")
    refute("17 disjoint pulse supports", [m>0,d>=m,k>=0,l>k,j>=0,j<m],
           k*d+j < l*d, "QF_NIA")
    refute("18 no second repeat in scanned window", [m>0, d>=D, D>0,
           n < 2*D], n < 2*d, "QF_LIA")
    refute("19 unique first arrival", [j>=0, d+j == D+j], d == D, "QF_LIA")
    # r is the positive variance ratio, v the off-window energy, z the budget.
    refute("20 weighted completion of squares", [],
           (r+g*g)*(r*(x-p)**2+(y-g*p)**2)
           == r*(y-g*x)**2+((r+g*g)*p-r*x-g*y)**2)
    refute("21 weighted budget polynomial", [],
           v*(r+g*g)+r*(w-2*g*t+g*g*u)-z*r*(r+g*g)
           == ((u-z)*r+v)*g*g-2*r*t*g+(v+w-r*z)*r)
    refute("22 variance normalization", [r>0],
           (r*x-g*y)**2+(g*x+r*y)**2 == (r*r+g*g)*(x*x+y*y))


def calibration_bounds():
    """Exact rational checks of the three quantiles used in calibration.csv."""
    from calibration import f_upper
    for nu in (8,32,128):
        a, b = 16, nu//2
        n = a+b-1
        def survival(t):
            z = 32*t/(32*t+nu)
            return sum(comb(n,k)*z**k*(1-z)**(n-k) for k in range(a))
        estimate = F(f_upper(32,nu))
        eps = F(1,10**10)
        if not survival(estimate-eps) > F(1,20) > survival(estimate+eps):
            raise ArithmeticError("F quantile check failed")
        print(f"ENCLOSED F(32,{nu}) upper 5% threshold within 1e-10 of",float(estimate))


def ln_bounds(x, terms=140):
    """Rational lower and upper bounds for log(x), x >= 1."""
    if not isinstance(x, F) or x < 1:
        raise ValueError("Supply a rational >= 1")
    z = (x-1)/(x+1)
    lo = 2*sum(z**(2*k+1)/(2*k+1) for k in range(terms))
    hi = lo + 2*z**(2*terms+1)/((2*terms+1)*(1-z*z))
    return lo, hi


def seconds(g):
    a, b = ln_bounds(F(10))
    c, d = ln_bounds(1/g)
    return F(18,100)*a/d, F(18,100)*b/c


def constants():
    l, L = seconds(F(1,4))
    h, H = seconds(F(4,5))
    boxes = [
        ("lower endpoint", l, L, "0.29897352853986"),
        ("upper endpoint", h, H, "1.85739320853291"),
        ("center", (l+h)/2, (L+H)/2, "1.07818336853638"),
        ("radius", (h-L)/2, (H-l)/2, "0.77920983999652"),
    ]
    for name, lo, hi, floor in boxes:
        if not F(floor) <= lo <= hi < F(floor) + F(1, 10**14):
            raise ArithmeticError(name)
        print("ENCLOSED", name, floor, "+ [0, 1e-14) seconds")


if __name__ == "__main__":
    algebra()
    constants()
    calibration_bounds()
