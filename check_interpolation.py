"""
Direct check of the five-oval interpolation lemma on the certified representatives:
for every five ovals the curve G = r(F) of bidegree class 2f+g through the interior points
 (i)  is the graph of a rational function of degree 2 without real critical points,
 (ii) meets the curve in 11 real points (two on each oval, one on L),
 (iii) makes its extra turn in a colour-change gap (the wrap gap of the chain if the five
      ovals have one colour), and this gap is the one predicted by X.
"""
import json, itertools, sys
from fractions import Fraction as Fr
import sympy as sp
import bidegree53_invariants as B
from verify_representatives import coeffs

x = sp.symbols("x")


def interpolant(pts):

    M = sp.Matrix([[Y, Y * X, Y * X * X, -1, -X, -X * X] for X, Y in pts])
    ns = M.nullspace()
    assert len(ns) == 1
    v = ns[0]
    den = v[0] + v[1] * x + v[2] * x ** 2
    num = v[3] + v[4] * x + v[5] * x ** 2
    return sp.Poly(num, x), sp.Poly(den, x)


def main():
    recs = json.load(open(sys.argv[1] if len(sys.argv) > 1 else "representatives.json"))
    total = 0
    for rec in recs:
        if rec["m"] < 5:
            continue
        a = coeffs(rec)
        inv = B.run(a)
        P = [(sp.Rational(p[0].numerator, p[0].denominator), sp.Rational(p[1].numerator, p[1].denominator)) for p in inv["P"]]
        col, ch, I = inv["col"], inv["chains"], inv["I"]
        f = sum(a[i][j] * x ** i * sp.Symbol("y") ** j for i in range(6) for j in range(4))
        for S in itertools.combinations(range(inv["m"]), 5):
            num, den = interpolant([P[i] for i in S])

            w = sp.Poly(num.diff(x) * den - num * den.diff(x), x)
            assert sp.gcd(num, den).degree() == 0 and max(num.degree(), den.degree()) == 2
            assert w.count_roots() == 0 and w.degree() == 2, "real critical point"

            assert w.eval(0) > 0 or (w.eval(0) == 0 and w.eval(1) > 0), "orientation reversing"

            g = sp.Poly(sum(a[i][j] * x ** i * num.as_expr() ** j * den.as_expr() ** (3 - j)
                            for i in range(6) for j in range(4)), x)
            assert g.degree() == 11 and g.count_roots() == 11, "not 11 real intersections"





            gaps = []
            for k in range(5):
                i, j = S[k], S[(k + 1) % 5]

                q = sp.Poly(num - P[i][1] * den, x)
                rts = [r for r in sp.roots(q, x) if r != P[i][0]] if q.degree() == 2 else [sp.oo]
                assert len(rts) == 1
                t = rts[0]
                lo, hi = P[i][0], P[j][0]
                inside = (lo < t < hi) if lo < hi else (t > lo or t < hi)
                gaps.append(1 if inside else 0)
            assert sum(gaps) == 1, gaps
            k = gaps.index(1)
            i, j = S[k], S[(k + 1) % 5]
            cs = {col[s] for s in S}
            if len(cs) == 1:

                assert I[i][j] == -2
            else:
                assert col[i] != col[j] and I[i][j] == -1

                for cc in (0, 1):
                    if sum(1 for s in S if col[s] == cc) >= 3:
                        pred = "AB" if col[i] == cc else "BA"
                        assert inv["X"][cc] == pred, (inv["X"], cc, pred)
            total += 1
        print(rec["name"], "ok")
    print("five-oval subsets checked:", total)


if __name__ == "__main__":
    main()
