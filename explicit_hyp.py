"""Explicit curves for <3(e1+e2)>, <e1+3e2> (hyperbolic) and <5e1+e2>: a real curve without real
singular points times a factor without real points, plus a small constant."""
from fractions import Fraction
import certify_other as C

def poly_mul(p, q):
    r = {}
    for (i, j), u in p.items():
        for (k, l), v in q.items():
            r[(i + k, j + l)] = r.get((i + k, j + l), 0) + u * v
    return r

def to_a(p, scale, eps):
    a = [[0] * 4 for _ in range(6)]
    for (i, j), v in p.items():
        a[i][j] += v * scale
    a[0][0] += eps
    return a


rots = [(1, 0, 1), (3, 4, 5), (-7, 24, 25)]
P = {(0, 0): 1}
for c, s, d in rots:
    P = poly_mul(P, {(1, 1): s, (0, 1): c, (1, 0): -c, (0, 0): s})
P = poly_mul(P, {(2, 0): 1, (0, 0): 4})
three = to_a(P, 10 ** 6, 1)

Q = {(1, 0): 1, (1, 2): -3, (0, 1): -3, (0, 3): 1}
Q = poly_mul(Q, {(4, 0): 1, (2, 0): 5, (0, 0): 4})
one = to_a(Q, 10 ** 6, 1)

R = {(0, 1): 1, (2, 1): -10, (4, 1): 5, (1, 0): -5, (3, 0): 10, (5, 0): -1}
R = poly_mul(R, {(0, 2): 1, (0, 0): 1})
five = to_a(R, 10 ** 6, 1)
for name, a in ():
    for e in (1, -1):
        b = [row[:] for row in a]; b[0][0] += e - 1
        try:
            print(name, e, C.certify(b), C.certify(C.mirror(b))["label"])
        except Exception as ex:
            print(name, e, "ERR", type(ex).__name__, ex)


def moebius(a, Mx=((3, 7), (-5, 11)), My=((2, 1), (-1, 3))):
    from math import comb
    def lin_pow(al, be, ga, de, i, n):

        p = [1]
        for _ in range(i):
            p = [ (p[k] if k < len(p) else 0) * be + (p[k-1] if k >= 1 else 0) * al for k in range(len(p) + 1)]
        for _ in range(n - i):
            p = [ (p[k] if k < len(p) else 0) * de + (p[k-1] if k >= 1 else 0) * ga for k in range(len(p) + 1)]
        return p
    (al, be), (ga, de) = Mx
    (al2, be2), (ga2, de2) = My
    out = [[0] * 4 for _ in range(6)]
    for i in range(6):
        px = lin_pow(al, be, ga, de, i, 5)
        for j in range(4):
            if not a[i][j]:
                continue
            py = lin_pow(al2, be2, ga2, de2, j, 3)
            for k, u in enumerate(px):
                for l, v in enumerate(py):
                    out[k][l] += a[i][j] * u * v
    return out

if __name__ == "__main__":
    rots = [(3, 4, 5), (-7, 24, 25), (5, 12, 13)]
    P = {(0, 0): 1}
    for c, s, d in rots:
        P = poly_mul(P, {(1, 1): s, (0, 1): c, (1, 0): -c, (0, 0): s})
    P = poly_mul(P, {(2, 0): 1, (0, 0): 4})
    for name, base in (("three", P), ("one", Q), ("five", R)):
        for k in (6, 9):
            import random
            rng = random.Random(k)
            a = moebius(to_a(base, 10 ** k, 0))
            for i in range(6):
                for j in range(4):
                    a[i][j] += rng.randint(-3, 3)
            try:
                r = C.certify(a); print(name, k, r, C.certify(C.mirror(a))["label"])
            except Exception as ex:
                print(name, k, "ERR", type(ex).__name__, ex)
