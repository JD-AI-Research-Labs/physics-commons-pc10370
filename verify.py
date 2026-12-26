"""Rational bounds for the Poisson sandpile interval. Only displays use floats."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import factorial


def require(condition):
    if not condition:
        raise ArithmeticError("failed bound")


def arctan_interval(d):
    # Alternating series at 1/d. End indices 31 and 32.
    low = sum(F((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(32))
    return low, low + F(1, 65*d**65)


a0, a1 = arctan_interval(5)
b0, b1 = arctan_interval(239)
pi0, pi1 = 16*a0-4*b1, 16*a1-4*b0
scale = 10**24
pi = F(int(scale*pi0), scale)
require(3 < pi <= pi0 < pi1 < pi + F(2, scale))


def exp_bounds(x, n=48):
    """Bounds for exp(x), x >= 0. Sum with a common denominator."""
    require(0 <= x < n+2)
    num, den = x.numerator, x.denominator
    numer = 1
    denom = 1
    power = 1
    for i in range(1, n+1):
        power *= num
        numer = numer*den*i + power
        denom *= den*i
    partial = F(numer, denom)
    first = F(power*num, denom*den*(n+1))
    return partial, partial + first/(1-x/(n+2))


def log_bounds(x, n=36):
    """Bounds for log(x) via the series for twice the inverse hyperbolic tangent."""
    require(x > 0)
    if x < 1:
        lower, upper = log_bounds(1/x, n)
        return -upper, -lower
    r = (x-1)/(x+1)
    val = sum(2*r**(2*j+1)/(2*j+1) for j in range(n))
    return val, val + 2*r**(2*n+1)/((2*n+1)*(1-r*r))


def tree_and_theta():
    lower = sum(F((-1)**j, (2*j+1)**2) for j in range(256))
    upper = lower + F(1, 513**2)
    lo, hi = F("3.209"), F("3.210")
    require(log_bounds(lo)[1] < 4*lower/pi1)
    require(4*upper/pi0 < log_bounds(hi)[0])
    # Gaussian lattice sum and shifted copies.
    z = 1/exp_bounds(A/hi**2)[0]
    pressure = log_bounds((1+2*W)*(1+2*z/(1-z**3)))[1]
    require(pressure < F("0.00711"))
    print("tree constant between 3.209 and 3.210")
    print("Fourier log bound per vertex <", f"{float(pressure)+1e-10:.10f}")


A, W, H = F("63.4"), F("0.00143"), F("0.311")


def gaussian():
    # Up through 1/4 the fourth-degree cosine bound suffices.
    rho2 = F("4.10")
    require(rho2*(2*pi**2-2*pi1**4/48) > A)
    # From 1/4 to 1/2 bound the left side at the left endpoint
    # and each Gaussian separately at its smaller endpoint value.
    grid = 8000
    worst = F(0)
    for i in range(grid//4, grid//2):
        u, v = F(i, grid), F(i+1, grid)
        x = 2*pi*u
        cos_up = sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(11))
        beta = F(int(10**14*rho2*(1-cos_up)), 10**14)
        lhs = 1/exp_bounds(beta)[0]
        base = 1/exp_bounds(A*v*v)[1]
        copies = sum(1/exp_bounds(A*max((u-h)**2, (v-h)**2))[1]
                     for h in (H, 1-H))
        worst = max(worst, (lhs-base)/copies)
    require(worst < F("0.001416") < W)
    print("required weight per shifted Gaussian <", f"{float(worst)+1e-9:.9f}")


# The transfer current is evaluated with a rational approximation
# to 1/pi. A separate determinant error is added below.
inv_pi = F(int(scale/pi), scale)
require(inv_pi-F(2, scale) < 1/pi1 < 1/pi0 < inv_pi+F(2, scale))


def resistance(i, j):
    return ordered_resistance(max(abs(i), abs(j)), min(abs(i), abs(j)))


@lru_cache(None)
def ordered_resistance(n, m):
    if n == m:
        return 2*inv_pi*sum(F(1, 2*j+1) for j in range(n))
    if (n, m) == (1, 0):
        return F(1, 2)
    if n == m+1:
        return 2*resistance(m, m)-resistance(m-1, m)
    return (4*resistance(n-1, m)-resistance(n-2, m)
            -resistance(n-1, m+1)-resistance(n-1, m-1))


def r(x, y):
    return resistance(x[0]-y[0], x[1]-y[1])


@lru_cache(None)
def kernel(e, f):
    (u, v), (x, y) = e, f
    return (r(u, y)+r(v, x)-r(u, x)-r(v, y))/2


def paths(i, j):
    """Higher-priority-index paths in a three by three patch."""
    origin = (i, j)
    target = (i+1, j)

    def visit(pt, seen, chosen):
        if pt == target:
            yield chosen
            return
        x, y = pt
        for other in ((x-1, y), (x+1, y), (x, y-1), (x, y+1)):
            if other in seen or min(other) < 0 or max(other) > 3:
                continue
            e = tuple(sorted((pt, other)))
            if other[1] == y and (y == 0 or (y, e[0][0]) <= (j, i)):
                continue
            yield from visit(other, seen | {other}, chosen | {e})

    return list(visit(origin, {origin}, frozenset()))


def acyclic(edges):
    parent = {}

    def root(x):
        while x in parent:
            x = parent[x]
        return x

    for a, b in edges:
        x, y = root(a), root(b)
        if x == y:
            return False
        parent[x] = y
    return True


def determinant(edges):
    # Fraction-free elimination. All approximate principal pivots
    # on the included forests are checked positive.
    es = sorted(edges)
    n = len(es)
    if not n:
        return F(1)
    denominator = 120*scale
    mat = [[int(denominator*kernel(e, f)) for e in es] for f in es]
    old = 1
    for i in range(n-1):
        a = mat[i][i]
        require(a > 0)
        for j in range(i+1, n):
            for l in range(i+1, n):
                val = a*mat[j][l]-mat[j][i]*mat[i][l]
                mat[j][l], rem = divmod(val, old)
                require(not rem)
        old = a
    return F(mat[-1][-1], denominator**n)


def activities():
    z = F("0.58")
    coeff = {frozenset(): F(1)}
    for j in range(3):
        for i in range(3):
            new = defaultdict(F)
            opts = paths(i, j)
            for edges, val in coeff.items():
                new[edges] += val
                for path in opts:
                    together = edges | path
                    if acyclic(together):
                        new[together] += (z-1)*val
            coeff = new
    mgf = sum(v*determinant(es) for es, v in coeff.items())
    # The diagonal formula starts within 8 / scale. Each step
    # at larger n amplifies errors by at most 7 and n <= 3.
    # All resistances here are within 10^-17, so entries after
    # truncation are within 10^-16. The true matrix is a contraction.
    err = F(1, 10**16)
    det_error = 15**2 * err * (1+15*err)**14
    upper = mgf + det_error*sum(map(abs, coeff.values()))
    require(upper < F("0.717991"))
    rho = F("0.05004")
    rate = (9*rho*log_bounds(z)[0]-log_bounds(upper, 8)[1])/12
    require(rate > F("0.00714"))
    print("forest supports", len(coeff))
    print("block generating function <", f"{float(upper)+1e-9:.9f}")
    print("lower-tail rate >", f"{float(rate)-1e-9:.9f}")


WIDTH = 6


@lru_cache(None)
def transitions(state, j):
    previous = state[j]
    neighbors = [previous, 0 if j == 0 else state[j-1]]
    if j == WIDTH-1:
        neighbors.append(0)
    out = defaultdict(int)
    for mask in range(1 << len(neighbors)):
        touched = {v for k, v in enumerate(neighbors) if (mask >> k) & 1}
        if previous != 0 and state.count(previous) == 1 and previous not in touched:
            continue
        label = min(touched) if touched else WIDTH+1
        updated = [label if i == j or v in touched else v
                   for i, v in enumerate(state)]
        rename = {0: 0}
        new = tuple(rename.setdefault(v, len(rename)) for v in updated)
        out[new] += (125, 75, 45, 27)[bin(mask).count("1")]
    return out


def row(vector):
    for j in range(WIDTH):
        new = defaultdict(int)
        for state, weight in vector.items():
            for z, count in transitions(state, j).items():
                new[z] += weight*count
        vector = new
    return vector


def upper_tail():
    y = F(8, 5)
    vec = {(0,)*WIDTH: 1}
    for _ in range(22):
        vec = row(vec)
    nxt = row(vec)
    require(set(nxt) == set(vec))
    ratio = max(F(nxt[s], vec[s]) for s in vec)/75**WIDTH
    # Round up the row growth and normalize its logarithm.
    ratio = F(1+int(ratio*10**10), 10**10)
    power = ratio.numerator.bit_length()-ratio.denominator.bit_length()
    log_ratio = log_bounds(ratio/2**power)[1]+power*log_bounds(F(2))[1]
    pressure = log_ratio/WIDTH + (2-F(1, WIDTH))*log_bounds(y)[1]
    rate = (F("2.1995")*log_bounds(y)[0]+log_bounds(F("3.209"))[0]-pressure)
    require(rate > F("0.00715"))
    print("strip states", len(vec))
    print("upper-tail rate >", f"{float(rate)-1e-9:.9f}")


if __name__ == "__main__":
    tree_and_theta()
    gaussian()
    activities()
    upper_tail()
