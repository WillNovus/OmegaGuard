"""
Deliberately provoke the omega-bound refinement rule and check it recovers.

1. Tune formaldehyde normally to get a reference omega.
2. Tune again in a window that stops 0.1 bohr^-1 below that reference.
   Expected: omega_at_bound WARN -> search widened -> PASS, and the
   recovered omega matches the reference.

Formaldehyde is small, so this runs in a few minutes.
Run:  python test_refinement.py
"""

import ot_rsh_gaps as m

atoms = m.geometry_from_smiles("C=O")
thr = m.Thresholds()

ref_log = m.AuditLog()
w_ref, _, _ = m.tune_omega(atoms, "def2-svp", ref_log, "formaldehyde", thr)
print(f"\nreference omega = {w_ref:.4f} bohr^-1\n")

log = m.AuditLog()
w, _, _ = m.tune_omega(atoms, "def2-svp", log, "formaldehyde", thr,
                       bounds=(0.05, w_ref - 0.10))
checks = [(r["status"], r.get("action")) for r in log.records
          if r["check"] == "omega_at_bound"]
print("\nomega_at_bound records:", checks)
print(f"recovered omega = {w:.4f} bohr^-1")

assert checks[0][0] == "WARN" and checks[0][1], "edge was not detected"
assert checks[-1][0] == "PASS", "widened search did not recover"
assert abs(w - w_ref) < 0.01, "recovered omega does not match the reference"
print("PASS: bound detection and widening work")
