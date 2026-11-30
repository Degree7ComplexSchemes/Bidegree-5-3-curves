"""Recompute the positive long-marked wall witnesses needed for the upper bound.

The period-to-source argument is in the manuscript. This replay tests the
finite record filter and actual reflected-chamber action, for upper bounds
only. It neither uses nor asserts a negative normalizer computation.
"""
import json
from pathlib import Path
import subprocess
import sys

from enumerate_orientation_stabilizers import case


HERE = Path(__file__).resolve().parent
EXPECTED = (2, 3, 4, 7, 8, 12, 18, 19, 25, 26, 27, 28, 29, 30)


def is_degree_three(model):
    a = model["first"]["record"]
    h = set(a[2])
    hp = {x for x in range(8) if all((x & y).bit_count() % 2 == 0 for y in h)}
    return any(g in ({0, 1}, {0, 2}, {0, 4}) for g in (h, hp))


def record_key(record):
    return record[0], record[1], tuple(record[2]), record[3], record[4]


def verify():
    models = json.loads(
        (HERE.parent / "bidegree53_lower_bound_audit_20261019" / "closed_sources_screen.json").read_text()
    )["all_models"]
    rows = json.loads((HERE / "degree_three_gluing_inventory.json").read_text())["cases"]
    assert len(models) == 128
    filtered = {record_key(model["first"]["record"]) for model in models if is_degree_three(model)}
    records = {record_key(row["first"]) for row in rows}
    assert len(rows) == 30 and records == filtered
    lower_rows = [row for row in rows if row["ovals"] <= 6]
    assert len(lower_rows) == 28
    for index in EXPECTED:
        row = rows[index - 1]
        assert row["ovals"] <= 6
        result = case(index, row)
        assert result["orientation_components"] == 1
        assert result["endpoint_exchange_witness"] is not None
        print(index, result["first"], result["endpoint_exchange_witness"], flush=True)
    for script in ("check_diagonal_tail_orientation.py", "check_root_free_orientation.py"):
        subprocess.run([sys.executable, str(HERE / script)], check=True, capture_output=True)
    print("28 parents with at most six ovals, and 14 integral orientation reversals.")


if __name__ == "__main__":
    verify()
