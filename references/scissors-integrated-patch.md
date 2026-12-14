# SCISSORS integrated-mode boundary

The audited public `ReclusterCells()` implementation is not patched inside this
skill. Its `is.integrated = TRUE` branch is blocked by the adapter.

If a future user supplies a corrected implementation, it must be handled as a
separate custom adapter with all of the following artifacts:

- the original upstream source and audited commit;
- a unified diff and SHA-256 for the patch;
- a clear label such as `patched_nonofficial`;
- proof that `SplitObject()` receives only the candidate-cell subset;
- exact cell-ID comparison between the requested target, integrated output, and
  original object;
- a smoke test that fails if any unrequested barcode appears.

A patched implementation must never be reported as the unmodified official
SCISSORS implementation. The default v5.2 path remains the conservative block.
