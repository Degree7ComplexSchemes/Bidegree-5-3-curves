"""
Certified real topology and elementary invariants of a real curve of
bidegree (5,3) on RP1 x RP1 with integer coefficients a[i][j] (monomial x^i y^j,
0 <= i <= 5, 0 <= j <= 3).  The projection F is x (three points in a fibre), G is y.

For a curve whose real part is one essential circle L of class (1,+-3) and m ovals
the module computes, with proof-level certainty:
  * the ovals and a rational interior point of each oval disc,
  * the sign of the G-degree of L,
  * the integers I_ij (axis intersection numbers), the two colour classes and their
    intrinsic chain orders,
  * the invariant X of every colour class with at least three ovals whose
    complementary class is non-empty ('AB' = the pole gap follows the chain,
    'BA' = it precedes the chain),
  * if all twenty critical values of F are real: the type (I or II) and the complex
    orientations of the ovals.

All decisions are made with exact rational arithmetic or with Arb balls
(python-flint); an undecidable comparison raises Undecided and run() retries at
higher precision.  Non-generic position raises NonGeneric; a real curve of another
shape raises WrongType.
"""
from fractions import Fraction
from flint import fmpz, fmpq, fmpz_poly, fmpq_poly, arb, acb, ctx
import itertools, functools


class Undecided(Exception):
    pass


class NonGeneric(Exception):
    pass


class WrongType(Exception):
    pass


def sgn(a):
    """certified sign of an arb / rational."""
    if isinstance(a, arb):
        if a > 0:
            return 1
        if a < 0:
            return -1
        raise Undecided
    return (a > 0) - (a < 0)


def lt(a, b):
    """certified a < b for arb/rational values."""
    if isinstance(a, arb) or isinstance(b, arb):
        return sgn(to_arb(a) - to_arb(b)) < 0
    return a < b


def to_arb(q):
    if isinstance(q, arb):
        return q
    q = Fraction(q)
    return arb(fmpq(q.numerator, q.denominator))


def zpoly(cs):
    """integer polynomial from a list of Fractions (cleared denominators); returns fmpz_poly."""
    cs = [Fraction(c) for c in cs]
    den = 1
    for c in cs:
        den = den * c.denominator // _gcd(den, c.denominator)
    return fmpz_poly([int(c * den) for c in cs])


def _gcd(a, b):
    while b:
        a, b = b, a % b
    return abs(a)


def real_roots(p):
    """
    Sorted certified real roots (Arb balls) of a squarefree fmpz_poly.
    Arb's root isolation returns disjoint enclosures of all complex roots, the real roots having
    an exactly zero imaginary part; we re-check that every other enclosure is off the real axis,
    that the count of roots equals the degree, and that the real enclosures are pairwise disjoint.
    """
    if p.degree() < 1:
        return []
    g = p.gcd(p.derivative())
    if g.degree() > 0:
        raise NonGeneric("polynomial not squarefree")
    allr = p.complex_roots()
    if sum(m for _, m in allr) != p.degree() or any(m != 1 for _, m in allr):
        raise Undecided
    rts = []
    for c, m in allr:
        if c.imag == 0:
            rts.append(c.real)
        elif c.imag.contains(0):
            raise Undecided
    if (p.degree() - len(rts)) % 2:
        raise Undecided
    rts.sort(key=functools.cmp_to_key(_cmp))
    return rts


def evalp(p, x):
    """evaluate fmpz_poly at arb or Fraction."""
    if isinstance(x, arb):
        r = arb(0)
        for k in range(p.degree(), -1, -1):
            r = r * x + arb(p[k])
        return r
    r = Fraction(0)
    for k in range(p.degree(), -1, -1):
        r = r * x + int(p[k])
    return r


def _exact(x):
    """exact Fraction value of an arb with zero radius."""
    m, e = x.man_exp()
    m, e = int(m), int(e)
    if e >= 0:
        return Fraction(m * 2 ** e, 1)
    return Fraction(m, 2 ** (-e))


def _upper(x):
    return _exact(x.mid()) + _exact(x.rad())


def _lower(x):
    return _exact(x.mid()) - _exact(x.rad())


def rat_between(lo, hi):
    """a simple rational strictly between two certified-distinct arbs lo < hi."""
    fa, fb = _upper(lo), _lower(hi)
    if not fa < fb:
        raise Undecided
    return _simplest(fa, fb)


def _simplest(a, b):
    """a dyadic rational with small denominator in the open interval (a,b), away from the ends."""
    import math
    w = b - a
    lo, hi = a + w / 4, b - w / 4
    d = 1
    while True:
        n = math.ceil(lo * d)
        if Fraction(n, d) <= hi:
            return Fraction(n, d)
        d *= 2


class Curve:
    def __init__(self, a):
        self.a = [[int(v) for v in row] for row in a]
        assert len(self.a) == 6 and all(len(r) == 4 for r in self.a)
        self.c = [fmpz_poly([self.a[i][j] for i in range(6)]) for j in range(4)]
        self.r = [fmpz_poly([self.a[i][j] for j in range(4)]) for i in range(6)]

    def flipped_y(self):
        return Curve([[(-1) ** j * self.a[i][j] for j in range(4)] for i in range(6)])

    def reflect(self):
        """image under R: (x,y) -> (-x,-y)."""
        return Curve([[(-1) ** (i + j) * self.a[i][j] for j in range(4)] for i in range(6)])

    def disc(self):
        c0, c1, c2, c3 = self.c
        return 18 * c3 * c2 * c1 * c0 - 4 * c2 * c2 * c2 * c0 + c2 * c2 * c1 * c1 - 4 * c3 * c1 * c1 * c1 - 27 * c3 * c3 * c0 * c0

    def ycubic(self, x):
        """cubic in y at rational x, as fmpz_poly."""
        return zpoly([evalp(self.c[j], Fraction(x)) for j in range(4)])

    def xquintic(self, y):
        return zpoly([evalp(self.r[i], Fraction(y)) for i in range(6)])

    def f(self, x, y):
        return sum(Fraction(self.a[i][j]) * Fraction(x) ** i * Fraction(y) ** j for i in range(6) for j in range(4))


    def shift_dir(self, xr):
        s = sgn(evalp(self.c[2], xr) * evalp(self.c[3].derivative(), xr))
        return s

    def single_rank(self, xc):
        """at a critical value xc (arb): rank (0 or 2) of the simple root among the three real roots nearby."""
        c0, c1, c2, c3 = [evalp(p, xc) for p in self.c]
        den = 2 * (c2 * c2 - 3 * c1 * c3)
        if not (den > 0 or den < 0):
            raise Undecided
        delta = (9 * c0 * c3 - c1 * c2) / den
        if not (c3 > 0 or c3 < 0):
            raise Undecided
        rho = -c2 / c3 - 2 * delta
        return 2 if sgn(rho - delta) > 0 else 0

    def topology(self):
        """
        Certified decomposition of the real curve by vertical lines.  The real curve must have
        x=infinity generic.  Returns a Topology object.  Raises WrongType if hyperbolic.
        The real curve then consists of the ovals found (one for every 3-root interval whose
        two critical points are joined by the same pair of branches) and of one further component L,
        which meets every vertical line once or three times (folds) and has x-degree one.
        """
        D = self.disc()
        if D.degree() != 20:
            raise NonGeneric("x=infinity is a critical value")
        crit = real_roots(D)
        if self.c[3].degree() != 5:
            raise NonGeneric("c3 degree")
        if self.c[3].gcd(D).degree() > 0:
            raise NonGeneric("c3 root is critical")
        if self.c[3].gcd(self.c[2]).degree() > 0:
            raise NonGeneric("c3,c2 common root")
        c3r = real_roots(self.c[3])
        n = len(crit)
        if n == 0:
            raise WrongType("no critical values")
        import math
        samp = [None] * (n + 1)
        samp[0] = Fraction(math.floor(_lower(crit[0])) - 1)
        samp[n] = Fraction(math.ceil(_upper(crit[-1])) + 1)
        for k in range(1, n):
            samp[k] = rat_between(crit[k - 1], crit[k])
        nr = [len(real_roots(self.ycubic(s_))) for s_ in samp]
        for k in range(n):
            if abs(nr[k] - nr[k + 1]) != 2:
                raise NonGeneric("root count")
        if nr[0] != nr[n]:
            raise NonGeneric("infinity")
        if all(v == 3 for v in nr):
            raise WrongType("hyperbolic")
        return Topology(self, crit, c3r, samp, nr)

    def _oval(self, xm, s):
        rts = real_roots(self.ycubic(xm))
        assert len(rts) == 3
        single = rts[s]
        p = rts[(s + 1) % 3]
        q = rts[(s + 2) % 3]

        if (s + 1) % 3 < (s + 2) % 3:
            ym = rat_between(p, q)
        else:

            import math
            ym = Fraction(math.ceil(_upper(p)) + 1)
        return {"x": Fraction(xm), "y": Fraction(ym), "ylong": single, "p": p, "q": q}


def _cmp(x, y):
    """certified comparison of two real numbers (arb/Fraction): -1 or 1."""
    if lt(x, y):
        return -1
    if lt(y, x):
        return 1
    raise Undecided


class Topology:
    def __init__(self, cv, crit, c3r, samp, nr):
        self.cv, self.crit, self.c3r, self.samp, self.nr = cv, crit, c3r, samp, nr
        n = self.n = len(crit)
        self.dirs = [cv.shift_dir(xr) for xr in c3r]

        self.info = {}
        self.ovals = []
        for k in list(range(1, n)) + [0]:
            if nr[k] != 3:
                continue
            if k == 0:
                sL = cv.single_rank(crit[-1]); sR = cv.single_rank(crit[0])
            else:
                sL = cv.single_rank(crit[k - 1]); sR = cv.single_rank(crit[k])
            R = self.rot_total(k)
            sRL = (sR - R) % 3
            if sRL == sL:
                xm = samp[k] if k else samp[n]
                s = (sL + self.rot_to(k, xm)) % 3
                o = cv._oval(xm, s)
                o["k"] = k
                self.info[k] = ("oval", sL, None, len(self.ovals))
                self.ovals.append(o)
            else:
                back = 3 - sL - sRL
                self.info[k] = ("fold", sL, back, None)

    def interval_of(self, X):
        """index of the interval containing X (0 for the wrap interval)."""
        n = self.n
        k = 0
        while k < n and _cmp(self.crit[k], X) < 0:
            k += 1
        return 0 if k == n else k

    def _c3_between(self, lo, hi):
        s = 0
        for xr, d in zip(self.c3r, self.dirs):
            if (lo is None or _cmp(lo, xr) < 0) and (hi is None or _cmp(xr, hi) < 0):
                s += d
        return s

    def rot_total(self, k):
        if k == 0:
            return self._c3_between(self.crit[-1], None) + self._c3_between(None, self.crit[0])
        return self._c3_between(self.crit[k - 1], self.crit[k])

    def rot_to(self, k, X):
        """rotation of sorted ranks from the left end of interval k to the point X in it."""
        if k:
            return self._c3_between(self.crit[k - 1], X)
        if _cmp(self.crit[-1], X) < 0:
            return self._c3_between(self.crit[-1], X)
        return self._c3_between(self.crit[-1], None) + self._c3_between(None, X)

    def sheets(self):
        """
        Only when all 20 critical values of the x-projection are real.  Then the preimage of the
        upper half-plane {Im x > 0} consists of three discs (sheets).  We follow the three sheets
        along the real axis: over a 1-root interval the slots are r0 (real root), c+ and c- (the
        non-real roots with Im y > 0, < 0), over a 3-root interval r0, r1, r2 (sorted real roots).
        At a fold (y-d)^2 = k (x-c): the root with Im y > 0 continues, through Im x > 0, to the
        upper real branch if the real branches are on the right (k>0) and to the lower real branch
        if they are on the left (k<0).
        Returns (typeI, eps) where eps[i] = +1 if the complex orientation of oval i (for the half
        inducing the direction of increasing x on L) is the boundary orientation of its disc for
        dx^dy, -1 otherwise; eps is None for type II.
        """
        n = self.n
        if n != 20:
            return None
        cv, crit, nr = self.cv, self.crit, self.nr

        def cross(j, assign):

            left = j
            right = (j + 1) % n
            sr = cv.single_rank(crit[j])
            lower, upper = ((1, 2) if sr == 0 else (0, 1))
            new = {}
            if nr[left] == 1 and nr[right] == 3:
                new[("r", sr)] = assign[("r", 0)]
                new[("r", upper)] = assign[("c", 1)]
                new[("r", lower)] = assign[("c", -1)]
            elif nr[left] == 3 and nr[right] == 1:
                new[("r", 0)] = assign[("r", sr)]
                new[("c", 1)] = assign[("r", lower)]
                new[("c", -1)] = assign[("r", upper)]
            else:
                raise NonGeneric("root count")
            return new

        def transport(k, assign):
            if nr[k] == 1:
                return dict(assign)
            R = self.rot_total(k)
            return {("r", (r + R) % 3): sh for (_, r), sh in assign.items()}

        if nr[1] == 3:
            start = {("r", 0): 0, ("r", 1): 1, ("r", 2): 2}
        else:
            start = {("r", 0): 0, ("c", 1): 1, ("c", -1): 2}
        left_assign = {1: start}
        cur = start
        k = 1
        for step in range(n):
            cur = transport(k, cur)
            cur = cross(k % n, cur)
            k = (k + 1) % n
            if k == 1:
                break
            left_assign[k] = cur
        if cur != start:
            raise RuntimeError("sheet monodromy is not trivial")
        self.left_assign = left_assign

        par = list(range(6))

        def find(u):
            while par[u] != u:
                par[u] = par[par[u]]
                u = par[u]
            return u

        def union(u, v):
            par[find(u)] = find(v)
        for k in range(n):
            if nr[k] == 1:
                a_, b_ = left_assign[k][("c", 1)], left_assign[k][("c", -1)]
                union(a_, 3 + b_)
                union(b_, 3 + a_)
        typeI = find(0) != find(3)
        if not typeI:
            return (False, None)
        eps = []
        for o in self.ovals:
            k = o["k"]
            kind, sL, _, idx = self.info[k]
            aL = left_assign[k][("r", sL)]
            ap = left_assign[k][("r", (sL + 1) % 3)]
            aq = left_assign[k][("r", (sL + 2) % 3)]
            if find(ap) == find(aq):
                raise RuntimeError("oval orientation inconsistent")
            eps.append(1 if find(ap) == find(aL) else -1)
        return (True, eps)

    def classify(self, X, y):
        """(X,y) a real point of the curve, X arb (or Fraction), y Fraction.
           returns ('L', +1/-1) (forward/backward branch w.r.t. increasing x) or ('oval', index)."""
        k = self.interval_of(X)
        if self.nr[k] == 1:
            return ("L", 1)
        cv = self.cv
        Xa = to_arb(X)
        c0, c1, c2, c3 = [evalp(p, Xa) for p in cv.c]
        ya = to_arb(y)

        A, B, C = c3, c2 + c3 * ya, c1 + c2 * ya + c3 * ya * ya
        disc = B * B - 4 * A * C
        if sgn(disc) <= 0:
            raise Undecided
        sq = disc.sqrt()
        r1 = (-B - sq) / (2 * A)
        r2 = (-B + sq) / (2 * A)
        rank = (1 if lt(r1, ya) else 0) + (1 if lt(r2, ya) else 0)

        _cmp(r1, ya); _cmp(r2, ya)
        rl = (rank - self.rot_to(k, Xa)) % 3
        kind, sL, back, idx = self.info[k]
        if kind == "oval":
            return ("L", 1) if rl == sL else ("oval", idx)
        return ("L", -1 if rl == back else 1)


def cyc_pos_lt(a, b, base):
    """is a before b on the positive arc starting from base (all distinct points of RP1 = R u inf)?
       values: Fraction or arb."""
    def key(v):

        return (0 if lt(base, v) else 1)
    ka, kb = key(a), key(b)
    if ka != kb:
        return ka < kb
    return lt(a, b)


def in_arc(v, start, end):
    """v in the open positive arc from start to end."""
    return cyc_pos_lt(v, end, start)


def cross_ratio(a, b, c, d):
    return Fraction((a - c) * (b - d), (a - d) * (b - c))


def invariants(cv):
    """
    cv: Curve.  Requires the real curve to be L + m ovals with L of class (1,+-3).
    Returns dict: sg (sign of the y-degree of L), m, interior points P (cyclic x-order, in the
    coordinates (x, sg*y) where L has class (1,3)), the matrix I, colours, chains, X invariants.
    """
    top = cv.topology()
    ov = top.ovals
    m = len(ov)
    if m == 0:

        for y0 in (Fraction(0), Fraction(1), Fraction(-1), Fraction(1, 2), Fraction(2), Fraction(-2), Fraction(3)):
            quint = cv.xquintic(y0)
            if quint.degree() != 5 or quint.gcd(quint.derivative()).degree() > 0:
                continue
            d = 0
            Y = to_arb(y0)
            for X in real_roots(quint):
                kind, v = top.classify(X, y0)
                fx = arb(0); fy = arb(0)
                for i in range(6):
                    for j in range(4):
                        if cv.a[i][j]:
                            if i:
                                fx += cv.a[i][j] * i * X ** (i - 1) * Y ** j
                            if j:
                                fy += cv.a[i][j] * j * X ** i * Y ** (j - 1)
                d += -sgn(fx) * sgn(fy) * v
            if abs(d) != 3:
                raise WrongType("long component has y-degree %d" % d)
            sh = top.sheets()
            return {"sg": 1 if d > 0 else -1, "m": 0, "P": [], "I": [], "col": [], "chains": [[], []], "X": {},
                    "ncrit": top.n, "nfold": sum(1 for v_ in top.info.values() if v_[0] == "fold"),
                    "type": None if sh is None else ("I" if sh[0] else "II"), "eps": None}
        raise NonGeneric("no generic horizontal line")

    def long_points(o, want_sign=False):
        quint = cv.xquintic(o["y"])
        if quint.degree() != 5:
            raise NonGeneric("horizontal line through infinity")
        xr = real_roots(quint)
        if len(xr) != 5:
            raise WrongType("horizontal line meets the curve in %d real points" % len(xr))
        pts = []
        Y = to_arb(o["y"])
        for X in xr:
            kind, v = top.classify(X, o["y"])
            if kind == "oval":
                if top.ovals[v] is not o:
                    raise WrongType("horizontal line meets two ovals")
                continue
            fx = arb(0); fy = arb(0)
            for i in range(6):
                for j in range(4):
                    if cv.a[i][j]:
                        if i:
                            fx += cv.a[i][j] * i * X ** (i - 1) * Y ** j
                        if j:
                            fy += cv.a[i][j] * j * X ** i * Y ** (j - 1)
            pts.append((X, -sgn(fx) * sgn(fy) * v))
        if len(pts) != 3:
            raise WrongType("long points %d" % len(pts))
        return pts

    lps = [long_points(o) for o in ov]
    sgs = set(sg for lp in lps for (_, sg) in lp)
    if len(sgs) != 1:
        raise WrongType("long component has y-degree +-1")
    sg = sgs.pop()
    if sg < 0:
        inv = invariants(cv.flipped_y())
        inv["sg"] = -1
        return inv
    order = sorted(range(m), key=lambda i: ov[i]["x"])
    ov = [ov[i] for i in order]
    lps = [lps[i] for i in order]
    P = [(o["x"], o["y"]) for o in ov]
    I = [[None] * m for _ in range(m)]
    for i in range(m):
        for j in range(m):
            if i == j:
                continue
            h = sum(1 for (t, _) in lps[i] if in_arc(t, P[i][0], P[j][0]))
            v = 1 if in_arc(ov[j]["ylong"], P[i][1], P[j][1]) else 0
            I[i][j] = v - h
    out = {"sg": 1, "m": m, "P": P, "I": I, "nfold": sum(1 for v in top.info.values() if v[0] == "fold"),
           "ncrit": top.n}
    out.update(structure(P, I))
    sh = top.sheets()
    if sh is None:
        out["type"] = None
        out["eps"] = None
    else:
        out["type"] = "I" if sh[0] else "II"
        out["eps"] = [sh[1][i] for i in order] if sh[0] else None
    return out


def structure(P, I):
    m = len(P)
    for i in range(m):
        for j in range(m):
            if i != j:
                if I[i][j] + I[j][i] != -2:
                    raise WrongType("I matrix %r" % (I,))
                if m >= 3 and I[i][j] not in (0, -1, -2):
                    raise WrongType("I matrix %r" % (I,))
    if m == 2:

        pair = tuple(sorted((I[0][1], I[1][0])))
        if pair == (-2, 0):
            ch = [[0, 1], []] if I[0][1] == 0 else [[1, 0], []]
        else:
            ch = [[0], [1]]
        return {"col": [0, I[0][1] % 2], "chains": ch, "X": {}, "pair": pair}
    col = [0] * m
    for j in range(1, m):
        col[j] = I[0][j] % 2
    for i in range(m):
        for j in range(m):
            if i != j and (I[i][j] % 2) != (col[i] ^ col[j]):
                raise WrongType("colour cocycle")
    chains = []
    for cc in (0, 1):
        mem = [i for i in range(m) if col[i] == cc]
        mem.sort(key=functools.cmp_to_key(lambda i, j: -1 if I[i][j] == 0 else 1))
        for u in range(len(mem)):
            for v in range(u + 1, len(mem)):
                if I[mem[u]][mem[v]] != 0:
                    raise WrongType("chain")
        chains.append(mem)

    X = {}
    for cc in (0, 1):
        A, B = chains[cc], chains[1 - cc]
        if len(A) >= 3 and len(B) >= 1:
            vals = set()
            for (a1, a2, a3) in itertools.combinations(A, 3):
                for b in B:
                    T = (a1, a2, a3, b)

                    xs = [P[t][0] for t in T]
                    ys = [P[t][1] for t in T]
                    if not (cyc_ok(xs) and cyc_ok(ys)):
                        raise WrongType("cyclic order")
                    d = cross_ratio(*xs) - cross_ratio(*ys)
                    if d == 0:
                        raise WrongType("coplanar")
                    vals.add("AB" if d > 0 else "BA")
            if len(vals) != 1:
                raise WrongType("X not consistent: %r" % vals)
            X[cc] = vals.pop()
    return {"col": col, "chains": chains, "X": X}


def cyc_ok(v):
    """v[0],v[1],v[2],v[3] in positive cyclic order on RP1 (rationals)."""
    a, b, c, d = v
    k = sum([a < b, b < c, c < d, d < a])
    return k == 3


def run(a, prec=128, maxprec=4096):
    """invariants with automatic precision increase."""
    while True:
        ctx.prec = prec
        try:
            return invariants(Curve(a))
        except Undecided:
            prec *= 2
            if prec > maxprec:
                raise
