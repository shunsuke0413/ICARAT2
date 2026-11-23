"""Check reaction-increment derivatives, windows and disabled-mode regression."""
import csv
import math
from pathlib import Path

root = Path(__file__).resolve().parent


def rows(case, filename):
    with (root / case / filename).open() as stream:
        return list(csv.DictReader(stream))


for case in ("fdm2d", "fdm3d"):
    data = rows(case, "reaction_sensitivity_comparison.csv")
    for kind in ("upper", "lower", "increment_lower", "increment_upper"):
        selected = [r for r in data if r["constraint_type"] == kind]
        assert selected
        assert all(r["branch_status"] == "smooth-branches" for r in selected)
        error = max(float(r["relative_error"]) for r in selected)
        assert math.isfinite(error) and error < 2.e-3
        print(case, kind, "maximum relative error:", error)
    upper = {(r["element"], r["h"], int(r["load_step"])): float(r["adjoint"])
             for r in data if r["constraint_type"] == "upper"}
    for r in data:
        if r["constraint_type"].startswith("increment_"):
            e, h, n = r["element"], r["h"], int(r["load_step"])
            delta = upper[e, h, n] - (upper[e, h, n - 1] if n > 1 else 0.0)
            expected = delta if r["constraint_type"] == "increment_upper" else -delta
            assert math.isclose(float(r["adjoint"]), expected, rel_tol=1.e-12, abs_tol=1.e-14)

data = rows("production-first", "reaction_constraints.csv")
assert len(data) == 20
assert [int(r["load_step"]) for r in data if r["increment_constrained"] == "1"] == list(range(4, 13))
previous = 0.0
for r in data:
    force = float(r["reaction"])
    delta = force - previous
    assert math.isclose(float(r["reaction_increment"]), delta, abs_tol=1.e-12)
    assert math.isclose(float(r["g_increment_lower"]), -delta / 80.0, abs_tol=1.e-14)
    assert math.isclose(float(r["g_increment_upper"]), (delta - 1.0) / 80.0, abs_tol=1.e-14)
    previous = force
assert float(data[3]["compression"]) == 2.0
assert float(data[11]["compression"]) == 6.0
assert float(data[-1]["compression"]) == 10.0
log = (root / "production-first/run.log").read_text()
assert "increment pairs=9" in log and "Sensitivity analysis completed." in log

for name in ("function.csv", "objective.csv"):
    assert (root / "disabled-before" / name).read_bytes() == (root / "disabled" / name).read_bytes()
for vtk in (root / "disabled-before/optimization").glob("*.vtk"):
    before = vtk.read_text().split()
    after = (root / "disabled/optimization" / vtk.name).read_text().split()
    assert len(before) == len(after)
    for a, b in zip(before, after):
        if a != b:
            # Symmetric displacement components near zero can differ by roundoff.
            assert math.isclose(float(a), float(b), rel_tol=1.e-12, abs_tol=1.e-12)
assert len(rows("mma2d", "energy_comparison.csv")) == 3
print("PASS: derivatives, increments, inclusive window, disabled-mode regression and MMA execution.")
print("Constraint feasibility of a fully optimized design has not been certified.")
