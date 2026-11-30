"""Exact isolation for the two nodal trigonal covers used in the high rows."""

import json
import sympy as sp

from dessin_long_three import boundary


z = sp.Symbol("z")
a = sp.Rational(9, 2)
epsilon = sp.Rational(1, 10**8)


def check(row):
    p = sp.Poly(z*(z-1), z)
    if row == 3:
        t = sp.Poly((z-a)**2 * sp.prod(z-r for r in (2, 3, 4, 5, 6, 25))/48000, z)
        m = sp.Poly((z-a)*(1-3*z/5), z)
        targets = (2, 3, 4, 5, 6, 25)
    else:
        assert row == 2
        t = sp.Poly((z-a)**2*(z*z+4)*sp.prod(z-r for r in (2, 3, 4, 5))/1280, z)
        m = sp.Poly((z-a)*(1-z/2), z)
        targets = (2, 3, 4, 5)
    s = (t-sp.Rational(3, 8)*m**2).exquo(p)
    assert s.rem(sp.Poly((z-a)**2, z)).is_zero
    assert [m.eval(k) < 0 for k in (0, 1)] == [True, True]
    p_small = p**2 + epsilon*m
    v_small = -p**3 - sp.Rational(3, 2)*epsilon*p*m + epsilon**2*s
    delta = v_small**2-p_small**3
    assert delta == -2*epsilon**2*p**2*t + epsilon**3*(-3*p*m*s-m**3) + epsilon**4*s**2
    assert delta.degree() == 12
    assert delta.gcd(delta.diff()).monic().as_expr() == z-a
    assert delta.exquo(sp.Poly((z-a)**2, z)).eval(a) > 0
    assert v_small.eval(a) < 0 and p_small.eval(a) > 0
    assert p_small.gcd(v_small).degree() == 0

    bounds = [(-sp.Rational(1, 100), 0), (0, sp.Rational(1, 100)),
              (sp.Rational(99, 100), 1), (1, sp.Rational(101, 100))]
    bounds.extend((r-sp.Rational(1, 100), r+sp.Rational(1, 100)) for r in targets)
    signs = [1, -1, -1, 1]+[-1]*len(targets)
    real = [interval for interval, multiplicity in delta.intervals(eps=sp.Rational(1, 10**12))
            if multiplicity == 1]
    assert len(real) == len(bounds)
    for (left, right), (lo, hi), sign in zip(real, bounds, signs):
        assert lo < left <= right < hi
        assert v_small.eval((left+right)/2)*sign > 0
        assert v_small.count_roots(left, right) == 0
        assert p_small.eval((left+right)/2) > 0
        assert p_small.count_roots(left, right) == 0

    choices = [(sp.Rational(5, 2), 1, 4)]
    if row == 3:
        choices = [(sp.Rational(5, 2), 1, 6), (sp.Rational(7, 2), -1, 5),
                   (sp.Rational(3, 2), -1, 7)]
        assert real[3][1] < sp.Rational(3, 2) < real[4][0]



    left = [(sum(real[i])/2, signs[i], "fold") for i in (2, 1, 0)]
    right = [(sum(real[i])/2, signs[i], "fold")
             for i in range(4, len(real))]
    right.append((a, -1, "solitary"))
    pulled_back = []
    for beta, expected_sign, expected_m in choices:
        assert real[3][1] < beta < a
        assert sp.sign(delta.eval(beta)) == expected_sign
        assert not any(lo <= beta <= hi for lo, hi in real)
        remaining = sorted((event for event in right if event[0] > beta), reverse=True)
        half = left+remaining
        events = [(0, 1, "solitary")]
        for index, (_, sign, kind) in enumerate(half, 1):
            events.extend(((index, sign, kind), (-index, sign, kind)))
        topology = boundary(events)
        assert topology["ovals"] == expected_m
        assert topology["oval_degrees"] == [2]*expected_m
        assert topology["arc_signs"] == [-1, 1, -1]
        pulled_back.append(dict(beta=str(beta), discriminant_sign=expected_sign,
                                half_events=[(sign, kind) for _, sign, kind in half],
                                **topology))
    return dict(normalization_ovals=row, solitary_node=str(a), chosen_positive_fold=3,
                real_simple_fold_signs=signs, pulled_back=pulled_back,
                fold_intervals=[[str(lo), str(hi)] for lo, hi in real])


if __name__ == "__main__":
    print(json.dumps([check(row) for row in (2, 3)], indent=2))
