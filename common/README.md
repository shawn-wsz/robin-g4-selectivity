# common/ — shared code

Empty on purpose for now. Phase 1 and 1b scripts are self-contained: each one re-derives the
target list from the raw sequence table, which is the behaviour the pre-registration assumes.

Move a helper here only when a second phase needs the same code, and when moving it does not
change any number already committed. If a helper lands here after a phase has been written up,
say so in that phase's `results.md` and re-run the phase to confirm the numbers are unchanged.
