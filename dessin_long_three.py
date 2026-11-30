"""Exact checks for reflection-symmetric proper trigonal models."""

from fractions import Fraction
import json

import sympy as sp


def boundary(events):
    """Join ordered real roots across the ordinary folds and the three nodes.

    Each event is (position, double-root sign, kind). The order is cyclic,
    starting in the standard affine chart. Multiplicity at a node is two
    and at a fold is one. A sign on an edge records travel along the base.
    """
    events = sorted(events)
    n = len(events)
    assert sum(kind == "fold" for _, _, kind in events) % 2 == 0
    possible = []
    for count in (1, 3):
        sizes = []
        for _, _, kind in events:
            sizes.append(count)
            if kind == "fold":
                count = 4 - count
        if all(kind == "fold" or sizes[i] == (1 if kind == "solitary" else 3)
               for i, (_, _, kind) in enumerate(events)):
            possible.append(sizes)
    assert len(possible) == 1
    sizes, = possible
    adjacency = {}

    def join(left, right, advance=0):
        adjacency.setdefault(left, []).append((right, advance))
        adjacency.setdefault(right, []).append((left, -advance))

    for i, size in enumerate(sizes):
        for rank in range(size):
            join((i, "left", rank), (i, "right", rank), 1)

    spectators = {}
    for i, (_, sign, kind) in enumerate(events):
        j = (i + 1) % n
        outer = 0 if sign == 1 else 2
        paired = sorted(set(range(3)) - {outer})
        left = lambda r: (i, "right", r)
        right = lambda r: (j, "left", r)
        if kind == "fold":
            if sizes[i] == 1:
                join(left(0), right(outer))
                join(*(right(r) for r in paired))
            else:
                join(left(outer), right(0))
                join(*(left(r) for r in paired))
        else:
            spectator = left(0 if sizes[i] == 1 else outer)
            spectators[i] = spectator
            join(spectator, right(spectator[2]))
            if kind == "crossing":
                lo, hi = paired
                join(left(lo), right(hi))
                join(left(hi), right(lo))

    remaining = set(adjacency)
    circles = []
    while remaining:
        start = min(remaining)
        point = start
        previous = None
        outgoing = {}
        winding = 0
        while point not in outgoing:
            assert len(adjacency[point]) == 2
            nxt, step = next(edge for edge in adjacency[point] if edge[0] != previous)
            outgoing[point] = (nxt, step)
            winding += step
            previous, point = point, nxt
        assert point == start and winding % n == 0
        remaining.difference_update(outgoing)
        circles.append((winding//n, outgoing))

    assert sorted(abs(k) for k, _ in circles) == [0]*(len(circles)-1)+[1]
    winding, long = next((k, row) for k, row in circles if k)
    if not all(q in long for q in spectators.values()):
        return None
    node_positions = sorted(spectators)
    bits = []
    eta = []
    for k, i in enumerate(node_positions):
        direction = winding * (1 if long[spectators[i]][1] == 0 else -1)
        bits.append(direction * events[i][1])
        eta.append(-((-1)**k) * bits[-1])
    if abs(sum(bits)) == 3:
        return None
    marked_spectator = next(k for k in range(3) if bits.count(bits[k]) == 1)

    oval_degrees = []
    for k, oval in circles:
        if k:
            continue


        j, _, rank = next(key for key in sorted(oval) if key[1] == "left")
        possible_values = []
        for rank_long in range(sizes[j]):
            key = (j, "left", rank_long)
            if key in long:
                possible_values.append((rank_long, winding * (1 if long[key][1] == 1 else -1)))
        assert len(possible_values) == 1
        rank_long, direction = possible_values[0]
        if j == 0:
            signs = [1] * 3
        else:
            signs = [1 if i < j else -1 for i in node_positions]


        sign_a = signs[0] * signs[1] * signs[2]
        degree = abs(sign_a * sum(h*s for h, s in zip(eta, signs))
                     + direction * (1 if rank > rank_long else -1))
        oval_degrees.append(degree)
    return dict(ovals=len(circles)-1, arc_signs=bits,
                distinguished_spectator=marked_spectator, oval_degrees=sorted(oval_degrees))


z = sp.Symbol("z")


def check(a, coefficients, denominator=(1,)):
    g = sp.Poly(sum(sp.Rational(c)*z**i for i, c in enumerate(coefficients)), z)
    q = sp.Poly(sum(sp.Rational(c)*z**i for i, c in enumerate(denominator)), z)
    assert q.degree() <= 2 and q.eval(0) > 0 and q.count_roots(0, 1) == 0
    v = sp.Poly((z-sp.Rational(a))**2*g.as_expr(), z)-q**3
    assert v.degree() == 6 and v.gcd(q).degree() == 0
    assert v.eval(0) == q.eval(0)**3 and abs(v.eval(1)) != q.eval(1)**3
    node_slope = (v-q**3).diff().eval(0)
    assert node_slope != 0 and g.eval(a) != 0
    marked = [(-a, -1, "solitary" if g.eval(a) < 0 else "crossing"),
              (0, 1, "solitary" if node_slope > 0 else "crossing"),
              (a, -1, "solitary" if g.eval(a) < 0 else "crossing")]
    folds = []
    for value in (-1, 1):
        p = v-value*q**3
        assert p.degree() == 6
        expected_gcd = sp.Poly(z-a, z) if value == -1 else sp.Poly(1, z)
        assert p.gcd(p.diff()).monic().as_expr() == expected_gcd.as_expr()
        divisor = sp.Poly((z-a)**2 if value == -1 else z, z)
        for (left, right), multiplicity in p.exquo(divisor).intervals(inf=0, sup=1, eps=sp.Rational(1, 10**7)):
            assert multiplicity == 1 and 0 < left <= right < 1
            assert not left <= a <= right
            folds.append((left, right, value))
    folds.sort()
    assert all(first[1] < second[0] for first, second in zip(folds, folds[1:]))
    topology = boundary(marked + [(q, value, "fold") for lo, hi, value in folds
                                 for q in ((lo+hi)/2, -(lo+hi)/2)])
    assert topology is not None
    return dict(a=str(a), coefficients=list(map(str, coefficients)), q=list(map(str, denominator)),
                real_simple_folds=2*len(folds), **topology)


EXAMPLES = [
    (Fraction(1, 2), [8, 40, -140, 0, -1]),
    (Fraction(2, 5), [Fraction(25, 2), "62.4", "518.07877", "-1833.65105", "1293.94987"]),
    (Fraction(3, 4), [Fraction(32, 9), "12884.57994", "-45907.09724", "53623.49152", "-20573.32976"]),
    (Fraction(3, 4), [Fraction(32, 9), "1284.26531", "-9214.64663", "16102.54319", "-8144.51742"]),
    (Fraction(3, 4), [Fraction(32, 9), "1216.48297", "-10560.63793", "29827.28812", "-27015.11778"]),
    (Fraction(4, 5), [Fraction(25, 8), "7.7125", "488.76673", "-1138.50605", "640.15182"]),
    (Fraction(3, 4), [Fraction(32, 9), "437.30644", "-1750.96733", "2265.70165", "-956.23632"]),
    (Fraction(4, 5), ["1331/320000000", "-25289/640000000",
                      "158389/1152000000", "-1331/6400000", "1331/11520000"],
     ["11/1000", "-1/5", 1]),
    (Fraction(9, 10), ["384240583/50625000000", "-845334277727579/8505212625000000",
                        "41839572842287/94502362500000", "-384240583/500306625",
                        "768481166/1701042525"], ["727/5000", "-19/25", 1]),
]


if __name__ == "__main__":
    rows = [check(*example) for example in EXAMPLES]
    assert [row["oval_degrees"] for row in rows] == [
        [], [0], [2], [4], [0, 0], [0, 2], [2, 2], [2, 2, 2], [0, 0, 2]
    ]
    print(json.dumps(rows, indent=2))
