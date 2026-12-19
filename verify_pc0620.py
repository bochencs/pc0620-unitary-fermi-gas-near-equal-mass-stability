"""Exact finite checks for the contact-form proof. No external packages.

Uses the full exterior algebras of three orbitals per species, including
spectator vacua. The estimates over the continuum are proved in the text.
"""
from fractions import Fraction as Q
from itertools import product
from math import prod


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def add(x, y, k=1):
    return tuple(a+k*b for a, b in zip(x, y))


def scale(k, x):
    return tuple(k*a for a in x)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def act(species, coeff, vec, create=False):
    # Commuting species, antisymmetric within each block.
    out = [0]*64
    shift = 3*species
    for state, value in enumerate(vec):
        if not value:
            continue
        mask = (state >> shift) & 7
        for i, weight in enumerate(coeff):
            if bool(mask & (1 << i)) == create:
                continue
            sign = (-1)**bin(mask & ((1 << i)-1)).count("1")
            out[state ^ (1 << (shift+i))] += sign*weight*value
    return tuple(out)


def vacancy(species, g, vec):
    part = act(species, g, act(species, g, vec), True)
    return add(vec, part, -Q(1, dot(g, g)))


def fock_tests():
    zero = (0,)*64
    gx = [(1, 1, 1), (1, -2, 1)]
    gy = [(a, b, -c) for a, b, c in gx]
    require(dot(*gx) == dot(*gy) == 0, "orthogonal tests")
    for j in range(2):
        g, h = gx[j], gy[j]
        fx = tuple(a*b for a, b in zip(g, (8, 18, 2)))
        fy = tuple(a*b for a, b in zip(h, (8, 18, 2)))
        overlap = dot(g, fy)
        require(overlap == dot(h, fx) > 0, "positive overlap")
        for bit in range(64):
            vec = tuple(int(bit == i) for i in range(64))
            for species in [0, 1]:
                a = act(species, g, vec)
                b = act(species, g, vec, True)
                require(dot(a, a)+dot(b, b) == dot(g, g), "square completion")
                require(vacancy(species, g, b) == zero, "vacancy kills creator")
                first = act(species, gx[1-j], act(species, g, vec, True))
                second = act(species, g, act(species, gx[1-j], vec), True)
                require(add(first, second) == zero, "orthogonal passage")
                lhs = act(species, fy, b)
                rhs = act(species, g, act(species, fy, vec), True)
                require(add(lhs, rhs) == scale(overlap, vec), "mixed contraction")
            require(act(0, fx, act(1, fy, vec)) == act(1, fy, act(0, fx, vec)),
                    "commuting species")
        for seed in range(1, 9):
            psi, x, y = [tuple((i*i + i*seed + a*i + a*a) % 17 - 8
                              for i in range(64)) for a in [1, 2, 3]]
            ea = add(act(0, fx, psi), act(1, g, x, True), -1)
            eb = add(act(1, fy, psi), act(0, h, y, True), -1)
            r = add(act(0, fx, eb), act(1, fy, ea), -1)
            u = act(1, g, act(1, fy, x), True)
            w = act(0, h, act(0, fx, y), True)
            require(scale(overlap, add(x, y, -1)) == add(add(u, w, -1), r),
                    "two-position identity")
            projected = vacancy(1, g, vacancy(0, h, add(u, w, -1)))
            require(projected == zero, "joint vacancy")


def charge(pair, a, b):
    # Vandermonde factors enforce the two spectator antisymmetries.
    def alt(row):
        return prod(x-y for i, x in enumerate(row) for y in row[i+1:])
    return alt(a)*alt(b)*(3+pair*pair+sum(a)-2*sum(b))


def exchange_tests():
    for n, m in product(range(1, 4), repeat=2):
        gram = tagged = expanded = Q(0)
        for state in product((-1, 0, 1), repeat=n+m):
            a, b = state[:n], state[n:]
            def term(i, j):
                return charge(a[i]+b[j], a[:i]+a[i+1:], b[:j]+b[j+1:])
            total = sum((-1)**(i+j)*term(i, j) for i in range(n) for j in range(m))
            inv = Q(1, 7+3*dot(a, a)+5*dot(b, b))
            first = term(0, 0)
            reduced = first
            if n > 1:
                reduced -= (n-1)*term(1, 0)
            if m > 1:
                reduced -= (m-1)*term(0, 1)
            if n > 1 and m > 1:
                reduced += (n-1)*(m-1)*term(1, 1)
            gram += inv*total**2/(n*m)
            tagged += inv*first*total
            expanded += inv*first*reduced
        require(gram == tagged == expanded, "exchange multiplicity or sign")


def kernels():
    for p, k in product(range(1, 12), repeat=2):
        x, y = Q(p*p), Q(k*k)
        # Integrate the exponential profiles by the inverse decay rate.
        rate = 1/x+1/y
        first, second = (1/y)/rate, (1/x)/rate
        require(first+second == 1 and first-second == (x-y)/(x+y),
                "symmetric and antisymmetric kernels")
        require(2/(2/x) == x and 2/(4*x*x*(2/x)) == 1/(4*x), "diagonal kernels")
        for m in [Q(1, 3), Q(99, 100), Q(1), Q(100, 99), Q(3)]:
            a, b = 2*m/(1+m), 2/(1+m)
            for sign in [-1, 1]:
                total = p+sign*k
                q = p-b*total/2
                require(a*x+b*y == 2*q*q+a*b*total**2/2, "kinetic symbol")
                require(a**3/8 == (m/(1+m))**3, "squared diagonal coefficient")
    for c in range(1, 101):
        lo = Q(2*c-1, 2*c+1)
        for m in [lo, Q(1), 1/lo]:
            require(c*abs((m-1)/(m+1)) <= Q(1, 2), "reciprocal interval")


if __name__ == "__main__":
    fock_tests()
    exchange_tests()
    kernels()
    print("PASS  Fock algebra, two-position identity, exchange signs, mass factors")
