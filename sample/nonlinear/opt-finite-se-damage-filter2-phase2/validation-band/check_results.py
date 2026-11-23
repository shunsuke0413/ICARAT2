"""Validate saved reaction-band runs without asserting optimization feasibility."""
import csv
import math
from pathlib import Path

root = Path(__file__).resolve().parent


def rows(case, name):
    with (root / case / name).open() as stream:
        return list(csv.DictReader(stream))


for case in ("fdm2d", "fdm3d"):
    data = rows(case, "reaction_sensitivity_comparison.csv")
    for kind in ("upper", "lower"):
        selected = [row for row in data if row["constraint_type"] == kind]
        assert selected
        assert all(row["branch_status"] == "smooth-branches" for row in selected)
        error = max(float(row["relative_error"]) for row in selected)
        assert math.isfinite(error) and error < 2.e-3
        print(case, kind, "maximum relative error:", error)
    # The same reaction enters the lower constraint with opposite sign and normalization.
    upper = {(row["element"], row["h"], row["load_step"]): row for row in data
             if row["constraint_type"] == "upper"}
    for row in data:
        if row["constraint_type"] == "lower":
            before = upper[(row["element"], row["h"], row["load_step"])]
            assert math.isclose(float(row["adjoint"]),
                                -80.0 / 75.0 * float(before["adjoint"]), rel_tol=1.e-12)

data = rows("production-first", "reaction_constraints.csv")
assert len(data) == 20
assert [int(row["load_step"]) for row in data if row["constrained"] == "1"] == list(range(1, 13))
assert [int(row["load_step"]) for row in data if row["lower_constrained"] == "1"] == list(range(4, 13))
assert float(data[3]["compression"]) == 2.0
assert float(data[11]["compression"]) == 6.0
assert float(data[-1]["compression"]) == 10.0
for row in data:
    force = float(row["reaction"])
    assert math.isclose(float(row["g_reaction"]), force / 80.0 - 1.0, abs_tol=1.e-14)
    assert math.isclose(float(row["g_lower_reaction"]), 1.0 - force / 75.0, abs_tol=1.e-14)
log = (root / "production-first/run.log").read_text()
assert "lower constraints=9" in log and "upper constraints=12" in log
assert "Sensitivity analysis completed." in log

for name in ("objective.csv", "function.csv"):
    assert (root / "upper-only-before" / name).read_bytes() == (root / "upper-only" / name).read_bytes()
for vtk in (root / "upper-only-before/optimization").glob("*.vtk"):
    assert vtk.read_bytes() == (root / "upper-only/optimization" / vtk.name).read_bytes()
assert len(rows("mma2d", "energy_comparison.csv")) == 20
print("PASS: lower/upper derivatives, inclusive windows, sign, cap-only regression, multi-constraint MMA execution.")
print("The small-model optimization is not a certificate that the reaction band is feasible.")
