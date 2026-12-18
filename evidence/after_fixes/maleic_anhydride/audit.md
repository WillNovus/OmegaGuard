Checks that did not pass cleanly, and refinement actions taken.

| Molecule | Stage | Check | Status | Value | Action / detail |
|---|---|---|---|---|---|
| maleic_anhydride | pbe:cation | scf_convergence | WARN |  | diis did not converge; escalating |
| maleic_anhydride | pbe:cation | scf_convergence | WARN |  | diis_fresh_guess did not converge; escalating |
| maleic_anhydride | pbe:cation | scf_convergence | PASS |  | converged with level_shift_damping |
| maleic_anhydride | ot_final:cation | stability_internal | WARN |  | re-converging; checking this state at every omega from now on |
| maleic_anhydride | ot_final | tuned_on_stable_states | WARN |  | re-tuning omega from stabilised orbitals; unstable during tuning: cation; discarded optimum: omega=0.4326, J=0.222 eV (J=0.319 eV once re-stabilised), eigen gap=10.70 eV, dSCF gap=10.64 eV |
| maleic_anhydride | tuning:cation | stability_internal | WARN |  | re-converging from stabilised orbitals |
| maleic_anhydride | ot_retuned | tuned_on_stable_states | PASS | 0.3852 | omega 0.4326 -> 0.3852 |
