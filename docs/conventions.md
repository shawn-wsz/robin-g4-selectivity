# Conventions — read before writing to any results file

These rules govern what may be written in a `results.md`, a table, a panel caption, or an
abstract in this repository. They are the project's standing rules, not suggestions.

## 1. Provenance tags

**Every number in every results file carries one of three tags.** No exceptions, including
numbers in tables and figure captions.

| tag | meaning |
|---|---|
| `[VERIFIED]` | computed in this repository from the raw ROBIN data, by a committed script, and reproducible by re-running it |
| `[INHERITED]` | taken from a publication, from the ROBIN authors' own files, or from a derived file on the owner's machine that this repository cannot rebuild |
| `[INFERRED]` | reasoned to, not computed — an estimate, an assumption, or a figure carried over without re-checking |

An untagged number is a bug. If a results file states a number whose tag you cannot establish,
remove the number rather than guess the tag.

A `[VERIFIED]` number must be verified *here*: if a figure came from an earlier session, a chat
message, or a derived file that this repository does not contain, it is `[INHERITED]` or
`[INFERRED]`, however confident its source was.

## 2. Pre-registration before running

Each phase's `prereg.md` states the expected outcomes and the pass/fail threshold, and is
committed **before** the first run of that phase. A threshold invented or moved after seeing a
result is not a threshold. Both outcomes of a gate are reported whichever way they fall — a
failed gate is a result, and gets the same write-up as a passed one.

## 3. Language

- Never "proves", never "first". The work shows, finds, or is consistent with.
- No causal claim from an attribution or a correlation.
- No essays, no glossaries, no restating the background. Results files say what was run, what
  came out, and what it bounds.
- A prediction is labelled a prediction. Nothing computational here is a validated compound.

## 4. Scope lock

A phase does what its `prereg.md` says and stops. Work that occurs to you mid-phase goes in
the next phase's README as a question, not into the current run.

## 5. Gates

A phase marked as a gate decides whether later phases run at all. If a gate fails, the
dependent phases are rescoped in writing before any of their code is written.

## 6. Reproducibility

Scripts read the raw ROBIN repository through a path argument and never a hard-coded absolute
path. Seeds are fixed in the script (`numpy.random.default_rng(0)`) and permutation counts are
stated in the results file. Nothing in `data/` is committed.
