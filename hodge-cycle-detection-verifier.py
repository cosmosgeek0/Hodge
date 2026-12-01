#!/usr/bin/env python3
"""Exact arithmetic companion to hodge-cycle-detection.tex.

Python standard library only. No network, installs, writes, or floating point.
The program checks algebra, not geometric hypotheses or publication novelty.
Run: python3 hodge-cycle-detection-verifier.py
"""

from fractions import Fraction as Q
from itertools import product
from math import comb
import json


def matmul(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in cols]
            for row in a]


def mv(a, v):
    return [sum(x*y for x, y in zip(row, v)) for row in a]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def sub(a, b):
    return [x-y for x, y in zip(a, b)]


def scale(a, c):
    return [c*x for x in a]


def rank(a):
    a = [[Q(x) for x in row] for row in a]
    nr, nc = len(a), len(a[0])
    k = 0
    for j in range(nc):
        pivot = next((i for i in range(k, nr) if a[i][j]), None)
        if pivot is None:
            continue
        a[k], a[pivot] = a[pivot], a[k]
        c = a[k][j]
        a[k] = [x/c for x in a[k]]
        for i in range(nr):
            if i != k and a[i][j]:
                c = a[i][j]
                a[i] = [x-c*y for x, y in zip(a[i], a[k])]
        k += 1
        if k == nr:
            break
    return k


# Small exact univariate polynomials, coefficients in increasing order.
def trim(a):
    a = list(a)
    while len(a) > 1 and not a[-1]:
        a.pop()
    return tuple(a)


def padd(a, b):
    return trim([(a[i] if i < len(a) else 0)
                 + (b[i] if i < len(b) else 0)
                 for i in range(max(len(a), len(b)))])


def pscale(a, c):
    return trim([x*c for x in a])


def pmul(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return trim(c)


def ppow(a, k):
    b = (1,)
    for _ in range(k):
        b = pmul(b, a)
    return b


def peval(a, x):
    return sum(c*x**i for i, c in enumerate(a))


def cubic_disc(a, b, c, d):
    return b*b*c*c - 4*a*c*c*c - 4*b*b*b*d - 27*a*a*d*d + 18*a*b*c*d


def main():
    checks = []

    def check(label, statement):
        if not statement:
            raise AssertionError(label)
        checks.append(label)

    labels = list(product(range(3), repeat=3))
    n = len(labels)
    M = [[{0: 3, 1: -1, 2: 1, 3: 0}[
          sum(x != y for x, y in zip(a, b))]
          for b in labels] for a in labels]
    E = []
    for a in labels:
        row = []
        for b in labels:
            x = Q(1)
            for i, j in zip(a, b):
                x *= Q(i == j)-Q(1, 3)
            row.append(x)
        E.append(row)
    check("Gram tensor identity", all(
        M[i][j] == 9*(Q(1, 27)+E[i][j])
        for i in range(n) for j in range(n)))
    check("E idempotent", matmul(E, E) == E)
    check("E rank eight", rank(E) == 8)
    check("M rank nine", rank(M) == 9)
    check("EME equals 9E", matmul(matmul(E, M), E)
          == [[9*x for x in row] for row in E])
    B = [[x/9 for x in row] for row in E]
    check("Chow coefficient idempotence BMB=B", matmul(matmul(B, M), B) == B)
    check("M row sums", mv(M, [1]*n) == [9]*n)
    h = [Q(1, 9)]*n
    p, pp = [Q(0)]*n, [Q(0)]*n
    p[labels.index((0, 0, 0))] = 1
    pp[labels.index((1, 0, 0))] = 1
    quadric = sub(h, p)
    primitive_plane = sub(p, scale(h, Q(1, 3)))
    alpha = [p[i]+2*pp[i]-h[i] for i in range(n)]
    pairing = lambda x, y: dot(x, mv(M, y))
    check("P,Q actual Gram degrees", [[pairing(x, y) for y in (p, quadric)]
          for x in (p, quadric)] == [[3, -2], [-2, 4]])
    check("primitive pencil norm", pairing(primitive_plane, primitive_plane) == Q(8, 3))
    check("alpha primitive and missed", all(pairing(alpha, z) == 0
                                            for z in (h, p, quadric)))
    check("alpha norm and recovered pairing", pairing(alpha, alpha) == 8
          and pairing(alpha, pp) == 4)
    # Coefficient relations from actual marginal linear sections.
    # Each difference of two marginal sums represents zero in CH^2.
    marginals = []
    for axis in range(3):
        other = [i for i in range(3) if i != axis]
        for values in product(range(3), repeat=2):
            vec = [Q(all(a[j] == v for j, v in zip(other, values)))
                   for a in labels]
            marginals.append(vec)
    relations = [sub(v, marginals[0]) for v in marginals[1:]]
    check("marginal relation rank is 18", rank(relations) == 18)
    check("marginal relations lie in Gram kernel",
          all(mv(M, v) == [0]*n for v in relations))
    error = sub(mv(B, mv(M, alpha)), alpha)
    check("alpha Chow recovery modulo geometric relations",
          rank(relations+[error]) == 18)

    v = [int(a == b)+int(c == 0)-3*int(a == b)*int(c == 0)
         for a, b, c in labels]
    check("R incidence counts", [v.count(x) for x in (-1, 0, 1)] == [3, 12, 12])
    check("R incidence first and second moments", sum(v) == 9 and dot(v, v) == 15)
    check("R vector E identity", mv(E, v) == [Q(x)-Q(1, 3) for x in v])
    check("R vector M identity", mv(M, v) == scale(v, 9))
    extended = [row+[v[i]] for i, row in enumerate(M)] + [v+[3]]
    beta = [-Q(2, 9)+int(a == b and c == 0) for a, b, c in labels]+[Q(3)]
    betacol = mv(extended, beta)
    check("beta orthogonal to all 27 planes", betacol[:n] == [0]*n)
    check("beta primitive", dot(beta, mv(extended, h+[Q(0)])) == 0)
    check("beta square twelve", dot(beta, betacol) == 12)
    check("beta meets R in four", betacol[-1] == 4)
    # This directly certifies K_*beta=0 by the diagonal-sum formula.
    check("beta killed by Chow action", all(x == 0 for x in betacol[:n])
          and dot(beta, mv(extended, h+[Q(0)])) == 0)

    # g_t(r)=3r^3-3tr^2+(1+3t^2)r-t^3.
    a, b, c, d = (3,), (0, -3), (1, 0, 3), (0, 0, 0, -1)
    terms = [pmul(ppow(b, 2), ppow(c, 2)),
             pscale(pmul(a, ppow(c, 3)), -4),
             pscale(pmul(ppow(b, 3), d), -4),
             pscale(pmul(ppow(a, 2), ppow(d, 2)), -27),
             pscale(pmul(pmul(a, b), pmul(c, d)), 18)]
    discg = (0,)
    for term in terms:
        discg = padd(discg, term)
    check("pencil cubic discriminant", discg == (-12, 0, -99, 0, -108, 0, -108))
    Du = (4, 33, 36, 36)
    check("D has distinct roots", cubic_disc(36, 36, 33, 4) == -1990656)
    check("exceptional parameter separation", peval(Du, 0) == 4 and peval(Du, Q(-1, 2)) == -8)
    check("fibres t=1 and t=2 avoid singular parameters",
          all(peval(Du, t*t) != 0 and 1+2*t*t != 0 for t in (1, 2)))

    # Verify the excess coefficient and tensor expression symbolically in c.
    for degree in range(3, 10):
        for blocks in range(2, 8):
            for agree in range(blocks+1):
                excess = 0 if agree == 0 else sum(
                    comb(agree, j)*(-degree)**(agree-1-j)
                    for j in range(agree))
                closed = Q(1-(1-degree)**agree, degree)
                tensor = Q(1, degree)+Q((-1)**(blocks-1), degree)*(
                    degree-1)**agree*(-1)**(blocks-agree)
                if excess != closed or tensor != closed:
                    raise AssertionError((degree, blocks, agree))
    checks.append("general excess and tensor formula for d=3..9,r=2..7,all agreement counts")

    # Spectral algebra: in the algebra H^2=D*I, the two projectors have
    # coefficient vectors (1/2, +/-1/(2*tau)), tau^2=D. Products in the
    # basis (I,H) use (a,b)(c,d)=(ac+bd*D,ad+bc).
    for tau in (Q(1), Q(2), Q(3, 2), Q(7, 5)):
        D = tau*tau
        mul = lambda x, y: (x[0]*y[0]+x[1]*y[1]*D,
                            x[0]*y[1]+x[1]*y[0])
        plus, minus = (Q(1, 2), 1/(2*tau)), (Q(1, 2), -1/(2*tau))
        check("spectral complementary idempotents at rational tau="+str(tau),
              mul(plus, plus) == plus and mul(minus, minus) == minus
              and mul(plus, minus) == (0, 0)
              and tuple(x+y for x, y in zip(plus, minus)) == (1, 0))
    # Polynomial universal identity (1+q)^2-2(1+q)=q^2-1:
    check("universal spectral idempotence numerator",
          padd(padd(ppow((1, 1), 2), pscale((1, 1), -2)), (1, 0, -1)) == (0,))
    for eps in (Q(1, 10), Q(1, 3), Q(1, 4)):
        z0 = -(1+eps*eps)/(2*eps)
        check("spectral discriminant fibre at epsilon="+str(eps),
              1-z0*z0 == -(1-eps*eps)**2/(4*eps*eps)
              and z0 < -1 and 2*eps != 0)

    report = {
        "status": "PASS",
        "arithmetic": "Python standard library; exact integers and fractions",
        "assertion_groups": len(checks),
        "checks": checks,
        "results": {
            "pencil_component_Gram": [[3, -2], [-2, 4]],
            "pencil_primitive_rank": 1,
            "alpha_square": 8,
            "root_plane_Gram_rank": 9,
            "root_plane_primitive_projector_rank": 8,
            "marginal_relation_rank": 18,
            "beta_square": 12,
            "beta_pairing_with_R": 4,
            "beta_all_27_plane_pairings": 0,
            "pencil_discriminant_coefficients_ascending_t": list(discg),
            "D_discriminant": -1990656,
        },
        "scope": "Checks exact identities, not flatness, irreducibility, Chow geometry, general HC, or novelty. Those proofs are in the manuscript."
    }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
