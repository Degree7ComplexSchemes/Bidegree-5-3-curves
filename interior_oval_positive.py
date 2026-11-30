"""Replay the positive lattice actions needed for the interior wall upper bounds.

This entry point recomputes the endpoint exchanges of the nine canonical-oval
parents used in the upper proof and the two signed dividing-three witnesses.
It does not claim to realize the actions by source paths. The period-to-source
and fold arguments in the proof supply that step.
"""

import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
GLUING = HERE.parent / "bidegree53_marked_gluing_20261020"
CONNECTIVITY = HERE.parent / "bidegree53_marked_connectivity_20261019"
sys.path.insert(0, str(GLUING))

import enumerate_orientation_stabilizers as long
import enumerate_oval_orientation as oval


def read(directory, name):
    return json.loads((directory / name).read_text(encoding="utf-8"))


def oval_witnesses():
    source = read(CONNECTIVITY, "oval_incidence_census.json")["records"]
    tail = read(GLUING, "diagonal_tail_orientation_checks.json")["cases"][1]
    assert tail["black_root_system"] == "E8"
    assert tail["all_value_one_classes_covered"]
    assert tail["central_discriminant_action"] == "identity"
    for idx in (1, 2, 4, 5, 7, 11, 14, 21, 28):
        record = source[idx - 1]
        r, a, h, type_, v = record["record"]
        assert not record["excluded_hyperbolic_model"] and h == [0, 6]
        companion_type = "Ib" if type_ == "Ib" else ("Ia" if v ^ 7 else "0")
        companion_v = -1 if type_ == "Ib" else v ^ 7
        row = dict(
            first=record["record"],
            second=[17 - r, a + 1, [0, 1, 6, 7], companion_type, companion_v],
            type=record["source_type"],
            ovals=record["canonical_oval_count"],
            spectator=1,
            matching_factor="BOTH",
        )
        oval.set_delta(row)
        witness = oval.case(idx, row)["endpoint_exchange_witness"]
        assert witness is not None, idx
        if idx != 28:
            assert r == a and a == 9 - row["ovals"]
        print(json.dumps({
            "canonical_oval_case": idx,
            "type": row["type"],
            "ovals": row["ovals"],
            "exchanges_endpoints": witness,
        }), flush=True)


def dividing_three_witnesses():
    source = read(GLUING, "degree_three_gluing_inventory.json")["cases"]
    for idx in (7, 26):
        record = source[idx - 1]
        assert record["type"] == "I" and record["ovals"] == 3
        witness = long.case(idx, record)["endpoint_exchange_witness"]
        assert witness is not None, idx
        print(json.dumps({
            "degree_three_case": idx,
            "signed_interior_degree": -2 if idx == 7 else 2,
            "exchanges_endpoints": witness,
        }), flush=True)


if __name__ == "__main__":
    oval_witnesses()
    dividing_three_witnesses()
