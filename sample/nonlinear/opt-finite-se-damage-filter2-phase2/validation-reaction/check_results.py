"""Check the saved small-model and production-initial-design results."""
import csv
import math
from pathlib import Path

root = Path(__file__).resolve().parent


def rows(case, name):
    with (root / case / name).open() as stream:
        return list(csv.DictReader(stream))


for case in ("fdm2d", "fdm3d"):
    for name in ("sensitivity_comparison.csv", "reaction_sensitivity_comparison.csv"):
        data = rows(case, name)
        assert data
        assert all(row["branch_status"] == "smooth-branches" for row in data)
        error = max(float(row["relative_error"]) for row in data)
        assert math.isfinite(error) and error < 2.e-3
        print(case, name, "maximum relative error:", error)

initial, *_, final = rows("binding2d", "energy_comparison.csv")
assert float(initial["max_constrained_reaction"]) > 80.0
assert float(final["max_constrained_reaction"]) <= 80.0 * (1.0 + 1.e-6)
data = rows("binding2d", "reaction_constraints.csv")
last = [row for row in data if row["iteration"] == final["iteration"]]
assert len(last) == 20
assert [int(row["load_step"]) for row in last if row["constrained"] == "1"] == list(range(1, 13))
assert float(last[-1]["compression"]) == 10.0
assert last[-1]["constrained"] == "0" and float(last[-1]["reaction"]) > 80.0
assert all(float(row["reaction"]) <= 80.0 * (1.0 + 1.e-6) for row in last[:12])
print("Active constraint:", initial["max_constrained_reaction"], "->", final["max_constrained_reaction"])

data = rows("production-first", "reaction_constraints.csv")
assert len(data) == 20
assert [int(row["load_step"]) for row in data if row["constrained"] == "1"] == list(range(1, 13))
assert float(data[11]["compression"]) == 6.0
assert float(data[-1]["compression"]) == 10.0
assert "Sensitivity analysis completed." in (root / "production-first/run.log").read_text()

for name in ("objective.csv", "function.csv"):
    assert (root / "baseline" / name).read_bytes() == (root / "disabled2d" / name).read_bytes()
for vtk in (root / "baseline/optimization").glob("*.vtk"):
    assert vtk.read_bytes() == (root / "disabled2d/optimization" / vtk.name).read_bytes()
print("PASS: window, sign, active cap, unchanged objective/gradient/VTK with cap disabled.")
