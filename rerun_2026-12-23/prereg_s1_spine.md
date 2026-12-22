# Pre-registration — plan v5 §1, the spine

## Disclosure, first, because it is a departure from this run's own rule

**This file was written at 04:16 on 2026-12-23, after the spine's 110 main cells had already been
fitted.** The run's standing rule is that a pre-registration is dated and committed before any number
exists, and for §1's block comparison that rule was broken: `s1_spine.py` was written and launched
without one. Retrofitting a prereg and presenting it as prior would be worse than the original
omission, so instead:

- **Numbers that already existed when this was written, and are therefore NOT pre-registered:** the
  five feature blocks' AUROCs on both cells over 10 scaffold partitions, their paired differences,
  the size-only control, and the permutation null. They are reported as what they are —
  **exploratory measurements with a declared analysis path but no prior registration.** The analysis
  path itself was fixed in code before the fits (one script, one pass, no block added after seeing a
  result), which is weaker than registration and is not nothing.
- **Numbers that did NOT exist when this was written, and ARE pre-registered below:** the receptor
  one-hot control (§3 here) and the retention-percentage reading of all four controls (§4 here). The
  leave-one-target-out arm was mid-run and is treated as exploratory with the rest.

Everything in §§3–4 below was written before `s1_receptor_onehot.py` was run.

---

## 1. What §1 asked for

Plan v5 §1: refit the 207-descriptor block as an explainable boosting machine, one curve per named
term; add intensive shape and planarity terms with heavy-atom count as the floor; fit on the
19,035-row declared variant, check on the 438-row backbone-matched primary; report four controls as
retention percentages.

## 2. What was fitted, as built

`ExplainableBoostingClassifier(interactions=0, outer_bags=8)` — additive, one curve per term, no
pairwise terms, so every term is readable. `GroupKFold(5)`-equivalent on Bemis–Murcko scaffold,
10 random partitions, paired. ECFP is fitted with `HistGradientBoostingClassifier` because an EBM on
2048 sparse bits is neither interpretable nor cheap.

**That last choice is a confound and is named here rather than buried:** the ECFP-versus-descriptor
comparison inside the spine varies *both* the block and the model. It cannot settle the licence
claim. The clean, model-matched version of that comparison is item E1 — `HistGradientBoosting` on
both blocks across 50 partitions — and **E1 is the number that carries the claim**, not the spine's.

## 3. The receptor one-hot control, pre-registered before it ran

The other three controls fit the pooled fold label directly. This one cannot: the pooled label is one
bit per compound, so there is no receptor to one-hot. It is therefore defined on the **long form** of
the fold axis — one row per (compound, RNA G4 target), 6 targets, label = that compound hit that
target — where it asks the question it exists to ask: *how much of the apparent performance is the
model learning which targets have high hit rates rather than which compounds bind quadruplexes?*

Three blocks, same folds, same model, grouped on scaffold so a compound's six rows never straddle the
train/test boundary:

| block | content |
|---|---|
| `ligand_only` | the 224 descriptor + intensive terms, receptor identity withheld |
| `receptor_only` | a 6-column one-hot of the target, no ligand information at all |
| `ligand+receptor` | both |

**Pre-registered reading, fixed now:**

- `receptor_only` is **expected to score above 0.5**, because the six targets genuinely differ in hit
  rate, and that is not a defect — it is the base-rate structure the control exists to quantify.
- **The result that matters is `ligand+receptor` versus `receptor_only`.** If adding 224 ligand terms
  to a 6-column one-hot does not beat the one-hot by more than the partition sd, then on the long
  form **the model's performance is target base rates and not chemistry**, and §1's spine does not
  support a per-target claim. That would not touch the pooled fold-axis result, which has no
  receptor column, and the write-up must keep the two separate.
- If `ligand_only` alone beats `receptor_only`, chemistry carries more than base rate, which is the
  outcome §1 assumes without having tested.

## 4. Retention percentages, the reading §1 asked for

Retention % = (AUROC_control − 0.5) / (AUROC_full − 0.5) × 100, with `desc+intensive` as full.

**Fixed now:** a retention percentage is reported for every control on both cells, including where it
comes out **negative**. A negative retention is not an error to be suppressed — on the
backbone-matched primary cell a size-only control scoring below chance is exactly what successful
backbone matching should produce, and reporting it as "0" or omitting it would hide the strongest
evidence that the matching worked.

**The permutation null is the floor that validates the scale.** If it does not land near 0 %
retention (AUROC near 0.5), the whole retention framing is void and no other percentage in the table
means anything.

## 5. What this section does not claim

- No pairwise interaction term is fitted, so no interaction is claimed and none can be read off the
  curves.
- Per-term curves are read as **what the model used**, never as mechanism. A monotone curve on a
  descriptor is a statement about this fit, not about binding.
- The spine does not enter the within-fold axis. §0 closed the ΔZ arm and §1 stays on the fold axis.
