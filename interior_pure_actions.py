"""Replay the positive pure reversals and the two II3 marked excursions."""

from fractions import Fraction
import json
from pathlib import Path

import dividing_oval_atlas_probe as dividing
import five_oval_atlas_probe as five
import lower_oval_independent as lower
import probe_one_real_six_atlas as nondividing
from check_six_one_real_orientation import ambient_action, graph_matrix
from fold_models import determinant


HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE / name).read_text(encoding="utf-8"))


def pure_reversal(type_, m, action_file, chamber_files, expected):
    if type_ == "II":
        model, phi, _ = five.model(m)
        factor = nondividing.factor
    else:
        model, phi, _ = dividing.model(m, m)
        factor = dividing.factor
    factors = [factor(model, phi, sign) for sign in (1, -1)]
    chambers = [read(name) for name in chamber_files]
    assert all(chamber["complete_future_cone"] for chamber in chambers)
    assert [chamber["gram"] for chamber in chambers] == [x[1] for x in factors]
    indices = chambers[0]["sphere_checks"]["candidates"][0]["sphere_facets"]
    assert sorted(indices) == sorted(map(int, expected))
    action = next(
        a for a in read(action_file)["integral_actions"]
        if a["odd"] and a["spheres"] == expected
    )
    bases = [x[0] for x in factors]
    maps = [graph_matrix(chamber, action[key])
            for chamber, key in zip(chambers, ("plus", "minus"))]
    for chamber, matrix in zip(chambers, maps):
        assert lower.gram(chamber["gram"], matrix) == chamber["gram"]
    invariant_images = model.Scols[:3] + [model.Scols[4], model.Scols[3]]
    images = invariant_images[:]
    for basis, matrix in zip(bases, maps):
        images.extend(lower.tr(lower.mm(lower.tr(basis), matrix)))
    full = ambient_action(model.Scols + bases[0] + bases[1], images)
    assert all(x.denominator == 1 for row in full for x in row)
    full = [list(map(int, row)) for row in full]
    assert abs(determinant(full)) == 1
    assert lower.gram(model.GL, full) == model.GL
    for involution in (model.tau, phi):
        assert lower.mm(involution, full) == lower.mm(full, involution)
    for index in indices:
        before = chambers[0]["roots"][index]["vector"]
        after = chambers[0]["roots"][expected[str(index)]]["vector"]
        assert lower.mv(maps[0], before) == after
    print(json.dumps({"type": type_, "ovals": m, "odd_pure_action": expected}), flush=True)


def three_nondividing():
    rows = [read(f"lower_oval_m3_parent_{index}_fast.json") for index in (14, 3)]
    reports, effects, _ = lower.audit_arrows(3, rows)
    assert {(r["parent"], r["factor"], r["facet"], r["target_n"]) for r in reports} == {
        (14, 1, 16, 1), (14, -1, 30, 2), (3, 1, 22, 2), (3, -1, 21, 3),
    }
    desired = (
        (14, 1, 0, 1), (14, 2, 0, 1),
        (3, 2, 1, 1), (3, 3, 0, 0),
    )
    for parent, n, bit, to_sphere in desired:
        assert any(effect["flip"] == bit and effect["spheres"][0] == to_sphere
                   for arrow in effects[parent] if arrow["target_n"] == n
                   for effect in arrow["effects"])
    chambers = read("lower_oval_m3_n3_centralizer_fast_atlas.json")
    action = read("lower_oval_m3_n3_actions.json")["actions"]
    model, phi, _ = lower.one_real(3, 3)
    arrow = next(a for a in read("lower_oval_m3_parent_3_attachments.json")
                 if a["target_n"] == 3)
    rec = arrow["source_record"]
    source = lower.Model((rec[0], rec[1], tuple(rec[2]), rec[3], rec[4]))
    sample = []
    for factor, chamber in enumerate(chambers):
        old_coordinates = lower.coords(
            source.GL, arrow["source_factor_bases"][factor],
            list(map(Fraction, arrow["signed_period_samples"][factor])),
        )
        normal_coordinates = lower.mv(
            arrow["normalized_factor_transporters"][factor][0], old_coordinates,
        )
        sample.append(lower.mv(lower.tr(chamber["basis"]), normal_coordinates))
    pure_effects, _ = lower.audit_actions(model, phi, chambers, action, True, sample)
    assert (1, ((0, 2), (1, 1), (2, 0))) in pure_effects
    print(json.dumps({"type": "II", "ovals": 3, "checked_facets": 4,
                      "positive_transport": [1, 1, 0],
                      "odd_pure_action": {"0": 2, "1": 1, "2": 0}}), flush=True)


if __name__ == "__main__":
    three_nondividing()
    pure_reversal("II", 5, "five_oval_atlas_n5_orientation_actions.json",
                  ["five_oval_atlas_n5_plus.json", "five_oval_atlas_n5_minus.json"],
                  {"1": 3, "3": 1, "7": 10, "8": 8, "10": 7})
    pure_reversal("I", 5, "five_oval_dividing_atlas_n5_orientation_actions.json",
                  ["dividing_oval_atlas_m5_n5_plus.json", "five_oval_dividing_atlas_n5_minus.json"],
                  {"1": 17, "3": 3, "7": 8, "8": 7, "17": 1})
    pure_reversal("I", 7, "dividing_seven_one_real_n7_orientation_actions.json",
                  ["dividing_oval_atlas_m7_n7_plus.json", "five_oval_dividing_m7_atlas_n7_minus.json"],
                  {"1": 2, "2": 1, "6": 13, "8": 12, "9": 9, "12": 8, "13": 6})
