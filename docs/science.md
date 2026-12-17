# The science: why DFT eigenvalue gaps fail, and how optimal tuning fixes them

This page explains the physics behind OmegaGuard: what the "gap problem" is,
why range-separated hybrids help, and what the optimal-tuning condition
actually enforces. It also states plainly what the calculation demonstrates
and what it does not.

---

## 1. Two kinds of gap

For a molecule with *N* electrons, the **fundamental gap** is defined by total
energies of three charge states at the same (vertical) geometry:

```math
I(N) = E(N-1) - E(N), \qquad
A(N) = E(N) - E(N+1) = I(N+1)
```

```math
E_g = I - A = E(N+1) + E(N-1) - 2E(N)
```

OmegaGuard calls this the **ΔSCF gap**, because each energy comes from a
separate self-consistent-field (SCF) calculation. In the code:
`ip = E(cation) − E(neutral)` and `ea = E(neutral) − E(anion)`
([`ThreeStates`](../ot_rsh_gaps.py)).

The **eigenvalue gap** is what a single calculation on the neutral molecule
gives you for free:

```math
E_g^{\text{eig}} = \varepsilon_{\text{LUMO}}(N) - \varepsilon_{\text{HOMO}}(N)
```

The eigenvalue gap is the number people actually use: HOMO/LUMO energies
drive screening of organic semiconductors, donor/acceptor level alignment,
band diagrams, and much of the "orbital energy" intuition in chemistry. It is
cheap (one SCF) where the ΔSCF gap needs three, and it has no ΔSCF analogue
for extended systems.

## 2. Why semilocal eigenvalue gaps are too small

Two separate effects make the semilocal (LDA/GGA, e.g. PBE) eigenvalue gap
much smaller than the fundamental gap.

**The derivative discontinuity.** Even the *exact* Kohn–Sham potential gives
an eigenvalue gap that differs from the fundamental gap:

```math
E_g = E_g^{\text{KS}} + \Delta_{xc}
```

where Δ<sub>xc</sub> is the jump in the exchange–correlation potential as
the electron number crosses an integer. Semilocal functionals have no such
jump, so this part of the gap is missing by construction.

**Delocalization (many-electron self-interaction) error.** The exact energy
is piecewise linear in fractional electron number between integers (Perdew,
Parr, Levy & Balduz 1982), and by Janak's theorem the HOMO eigenvalue is the
slope of that line, so the exact functional satisfies the
**ionization-potential (IP) theorem**:

```math
\varepsilon_{\text{HOMO}}(N) = -I(N)
```

Semilocal functionals give a convex *E*(*N*) curve instead. Their HOMO is
too shallow, typically by several eV, and their LUMO too deep (Mori-Sánchez,
Cohen & Yang 2008).

**What this looks like in OmegaGuard's own data** (def2-SVP):

| Molecule | PBE eigenvalue gap | PBE ΔSCF gap | Ratio |
|---|---|---|---|
| Maleic anhydride | 2.74 eV | 9.42 eV | 0.29 |
| Formaldehyde | 3.49 eV | 12.54 eV | 0.28 |

The PBE eigenvalue gap recovers under a third of PBE's own total-energy gap.
B3LYP (20 % exact exchange) recovers about half (4.90 / 9.89 and
5.95 / 12.58).

## 3. Generalized Kohn–Sham and range-separated hybrids

Hybrid functionals include a fraction of non-local (Fock) exchange. That
puts them in the **generalized Kohn–Sham** (GKS) framework, where the
non-local potential absorbs part of the derivative discontinuity, so GKS
eigenvalue gaps can approach the fundamental gap.

A **range-separated hybrid** (RSH) splits the electron–electron interaction
into short- and long-range parts with a range-separation parameter ω:

```math
\frac{1}{r} = \underbrace{\frac{\operatorname{erfc}(\omega r)}{r}}_{\text{short range}}
            + \underbrace{\frac{\operatorname{erf}(\omega r)}{r}}_{\text{long range}}
```

OmegaGuard uses **LRC-ωPBE** (Rohrdanz, Martins & Herbert 2009, building on
Vydrov & Scuseria 2006): short-range exchange from the semilocal ωPBE
functional, long-range exchange 100 % exact, PBE correlation. Full exact
exchange at long range gives the correct −1/*r* asymptotic potential, which a
semilocal potential lacks.

ω has units of inverse length (bohr⁻¹), and 1/ω is roughly the distance at
which exchange switches from semilocal to exact. The stock LRC-ωPBE value in
libxc, as used by PySCF, is ω = 0.3 bohr⁻¹. The tuned values found here are
ω = 0.385 bohr⁻¹ (1/ω ≈ 1.37 Å) for maleic anhydride and
ω = 0.463 bohr⁻¹ (1/ω ≈ 1.14 Å) for formaldehyde.

**The catch:** the best ω depends on the system. It shrinks as electrons
become more delocalized: larger molecules, longer conjugation. One fixed ω
cannot serve all molecules, and fitting ω to experiment makes the method
empirical.

## 4. Optimal tuning

Optimal tuning picks ω **per molecule, from first principles**, by requiring
the functional to obey a condition the exact functional obeys: the IP
theorem. Following Stein, Eisenberg, Kronik & Baer (2010), OmegaGuard
enforces it for both the neutral and the anion:

```math
J^2(\omega) = \bigl[\varepsilon^{\omega}_{\text{HOMO}}(N) + I^{\omega}(N)\bigr]^2
            + \bigl[\varepsilon^{\omega}_{\text{HOMO}}(N+1) + I^{\omega}(N+1)\bigr]^2
```

with *I*(*N*+1) = *A*(*N*). Every quantity is computed with the same
functional at the same ω. No experimental data enters, so the method is
**non-empirical**: ω becomes a computed property of the molecule.

In the code ([`ThreeStates.j2`](../ot_rsh_gaps.py)) this is

```python
(neutral.homo + ip) ** 2 + (anion.homo + ea) ** 2
```

and [`tune_omega`](../ot_rsh_gaps.py) minimizes it with a bounded scalar
search over ω ∈ [0.05, 0.6] bohr⁻¹ (widened to [0.01, 1.2] if the optimum
lands on an edge).

### Why the eigenvalue-gap agreement is a real test

J² constrains two **HOMO** energies: ε<sub>HOMO</sub>(*N*) and
ε<sub>HOMO</sub>(*N*+1). The eigenvalue gap uses the **LUMO** of the neutral,
ε<sub>LUMO</sub>(*N*), which tuning never touches directly.

If the tuned functional really is close to piecewise linear between *N* and
*N*+1, then ε<sub>LUMO</sub>(*N*) ≈ ε<sub>HOMO</sub>(*N*+1) ≈ −*A*, and the
eigenvalue gap of the neutral reproduces *I* − *A*. So when OmegaGuard reports

| | OT eigenvalue gap | OT ΔSCF gap | Difference |
|---|---|---|---|
| Maleic anhydride | 10.28 eV | 10.24 eV | 0.04 eV |
| Formaldehyde | 12.52 eV | 12.49 eV | 0.03 eV |

the agreement is evidence that tuning has removed most of the delocalization
error. It is not a restatement of the tuning condition.

### Why ω must be tuned carefully

The two gaps respond to ω very differently. For maleic anhydride:

| ω (bohr⁻¹) | Eigenvalue gap | ΔSCF gap |
|---|---|---|
| 0.433 | 10.70 eV | 10.25 eV |
| 0.385 (tuned) | 10.28 eV | 10.24 eV |

Total-energy differences barely move. The eigenvalue gap moves by 0.4 eV. An
error in ω therefore passes almost directly into every eigenvalue-derived
property, which is why OmegaGuard verifies ω so carefully (see
[verification.md](verification.md) and [case-study.md](case-study.md)).

## 5. What this demonstration does and does not show

**It shows** internal consistency: after tuning, the cheap eigenvalue gap
agrees with the expensive total-energy gap of the same functional, where
PBE's agreement is off by a factor of ~3.5.

**It does not (yet) show** accuracy against experiment. That would need:

- **Better geometries.** Structures here are RDKit ETKDG + MMFF94 force-field
  geometries, not DFT-optimized. All IPs and EAs are vertical at that
  geometry.
- **Larger basis sets.** Anions need diffuse functions. def2-SVP has none;
  def2-SVPD has some but is still far from the basis-set limit. The
  formaldehyde gap moves 0.22 eV from def2-SVP to def2-SVPD.
- **Bound anions.** If the real anion is unbound, its finite-basis
  "electron affinity" mostly reflects the basis set, not the molecule.
  OmegaGuard flags this (anion HOMO > 0) rather than hiding it.
- **The right gap.** These are *fundamental* (quasiparticle) gaps. Optical
  gaps are smaller by the exciton binding energy and need TDDFT or
  Bethe–Salpeter methods.

**Solids** need a screened variant. In a crystal, long-range exchange is
screened by the dielectric constant. The Wannier-localization-based tuned
screened RSH (WOT-SRSH) of Wing et al. (2021) extends the IP-theorem idea to
periodic systems and reports band gaps with a mean absolute error of about
0.1 eV.

## 6. Units and constants

| Quantity | Unit in code | Conversion |
|---|---|---|
| Energies | Hartree (internally), eV (all reports) | 1 Hartree = 27.211386245988 eV |
| ω | bohr⁻¹ (a₀⁻¹), as in PySCF's `mf.omega` | 1 bohr = 0.529177 Å |
| J | eV | √(J²) × 27.2114 |
| ⟨S²⟩ deviation | dimensionless | doublet exact value: 0.75 |

## References

1. L. Kronik, T. Stein, S. Refaely-Abramson, R. Baer, "Excitation gaps of
   finite-sized systems from optimally tuned range-separated hybrid
   functionals," *J. Chem. Theory Comput.* **8**, 1515–1531 (2012).
2. T. Stein, H. Eisenberg, L. Kronik, R. Baer, "Fundamental gaps in finite
   systems from eigenvalues of a generalized Kohn–Sham method,"
   *Phys. Rev. Lett.* **105**, 266802 (2010). doi:10.1103/PhysRevLett.105.266802
3. J. P. Perdew, R. G. Parr, M. Levy, J. L. Balduz, "Density-functional
   theory for fractional particle number: derivative discontinuities of the
   energy," *Phys. Rev. Lett.* **49**, 1691 (1982).
4. J. F. Janak, "Proof that ∂E/∂n<sub>i</sub> = ε<sub>i</sub> in
   density-functional theory," *Phys. Rev. B* **18**, 7165 (1978).
5. P. Mori-Sánchez, A. J. Cohen, W. Yang, "Localization and delocalization
   errors in density functional theory and implications for band-gap
   prediction," *Phys. Rev. Lett.* **100**, 146401 (2008).
6. O. A. Vydrov, G. E. Scuseria, "Assessment of a long-range corrected
   hybrid functional," *J. Chem. Phys.* **125**, 234109 (2006).
7. M. A. Rohrdanz, K. M. Martins, J. M. Herbert, "A long-range-corrected
   density functional that performs well for both ground-state properties
   and time-dependent density functional theory excitation energies,
   including charge-transfer excited states," *J. Chem. Phys.* **130**,
   054112 (2009).
8. R. Baer, E. Livshits, U. Salzner, "Tuned range-separated hybrids in
   density functional theory," *Annu. Rev. Phys. Chem.* **61**, 85 (2010).
9. D. Wing, G. Ohad, J. B. Haber, M. R. Filip, S. E. Gant, J. B. Neaton,
   L. Kronik, "Band gaps of crystalline solids from Wannier-localization-based
   optimal tuning of a screened range-separated hybrid functional,"
   *PNAS* **118**, e2104556118 (2021). doi:10.1073/pnas.2104556118
10. Q. Sun et al., "Recent developments in the PySCF program package,"
    *J. Chem. Phys.* **153**, 024109 (2020).
