# Pre-registration — plan v5 §2, the GFN2-xTB electronic bet

**Written 2026-12-23, before any model was fitted on these descriptors.** Descriptor computation
had begun when this was written; no fit had, and no AUROC involving them existed.

Plan v5 §2 calls this *"a declared bet with its own threshold"*. The threshold is here.

## The bet

Electronic structure is a different information class from geometry or topology. The project has
already measured what geometry alone buys and it was little: `[VERIFIED]` the 12-term 3D geometry
block reached **0.597** on the backbone-matched primary fold task against **0.6653** for the 207 2D
descriptors and **0.6744** for ECFP4. If shape and planarity were the mechanism, that block should
have done better than it did. The bet is that the quantities actually governing π-stacking are
electronic rather than geometric — polarizability first, then frontier-orbital energies, dipole and
quadrupole — and that they are not already implicit in the 2D descriptor block.

## The terms, 14, intensive where a per-atom form exists

One GFN2-xTB single point per compound on one ETKDG v3 / MMFF94s conformer at seed `0xC0FFEE` —
the same seed and procedure as Phase 2's `geom3d` block, so the conformer is the same object that
block saw and the comparison is of the method, not of the geometry.

| group | terms |
|---|---|
| frontier orbitals | `homo_eV`, `lumo_eV`, `gap_eV` |
| conceptual DFT | `hardness_eV`, `electronegativity_eV`, `electrophilicity_eV` |
| polarity | `dipole_D`, `dipole_per_heavy` |
| **polarizability** | `alpha_au`, **`alpha_per_heavy`** |
| quadrupole | `quad_norm`, `quad_norm_per_heavy`, `quad_zz_abs` |
| energy | `etot_per_heavy_Eh` |

Per-heavy-atom forms are carried for every extensive quantity. Phase 4's 45-term block failed
because its terms were extensive, and heavy-atom count reproduced a docking AUROC to four decimal
places, so an extensive electronic term is a size proxy until proven otherwise.

## Thresholds, both fixed now

Evaluated exactly as §1's spine is — `GroupKFold(5)` on Murcko scaffold, paired across ≥ 10 random
scaffold partitions, `early_stopping=False`, on `F-RNA-vs-silent` (n = 19,035) and
`F-RNA-primary` (n = 438).

1. **The weak bar, which it must clear to be reported at all.** The electronic block alone must
   beat the `geom3d` block on the same cell. If electronic structure cannot beat one conformer's
   shape, the bet is lost outright.
2. **The bet proper.** `desc207 + intensive + electronic` must beat `desc207 + intensive` by more
   than the standard deviation of that paired difference across partitions. This is the question
   that matters: not whether the terms carry signal, but whether they carry signal the descriptor
   block does not already have.

**Failure branch, declared:** the block is reported as a measured negative — *electronic structure
computed at the GFN2 level adds nothing to 2D descriptors on this task* — and no later phase
re-opens it with a larger basis, because the limit is the label, not the Hamiltonian. That is the
same reasoning plan v5 §6 applies to search depth.

## The size control, which decides whether a win is real

If the electronic block wins, `alpha_au` is the first suspect, because molecular polarizability
scales almost linearly with electron count and therefore with heavy-atom count. Pre-specified
check: refit the winning block with every **extensive** electronic term dropped, keeping only
`gap_eV`, `hardness_eV`, `electronegativity_eV`, `electrophilicity_eV`, `alpha_per_heavy`,
`dipole_per_heavy`, `quad_norm_per_heavy` and `etot_per_heavy_Eh`. A win that survives that is
electronic; a win that does not is heavy-atom count in a new coat, and is reported as such.
