# Historical v5 revision audit

This historical note documents the transition from the documentation-only
corrected bundle to the executable v5 layer. For current engineering decisions,
read the v5.2 `CORRECTION_LOG.md`, `TEST_REPORT_v5.2.md`, and
`official-vs-adapter.md` artifacts.

## Scope

This review compared the corrected documentation-only bundle with the earlier
executable draft. The target is a complete local skill package, not a shipped
binary, so the reverse-engineering skill's ordinary-source recommendation
applies; no decompilation or REA runtime probe was needed.

## Corrected bundle: accepted decisions

- Correctly rejects the assumption that every project must run
  `SCISSORS -> Scissor -> deconvolution -> validation`.
- Correctly distinguishes a joint analysis strategy from a published joint
  algorithm.
- Correctly defines Scissor `cutoff` as a selected-cell proportion criterion.
- Correctly identifies `background` and cutoff success as wrapper-derived
  quantities.
- Correctly treats `reliability.test()` and `evaluate.cell()` as internal
  evidence.
- Correctly distinguishes relative fractions, absolute-mode scores, and
  method-specific quality metrics.
- Correctly warns against parent/child double counting in flat deconvolution
  models.
- Correctly states that the supplied bundle has no executable guard, adapters,
  or importer and has not passed an end-to-end R test.
- Correctly treats sample IDs and donor IDs as distinct cohort roles.

These corrections supersede the earlier draft's overly linear workflow and its
unqualified use of wrapper-generated fields.

## Remaining problems addressed in this revision

1. The corrected `SKILL.md` loaded most method detail directly and duplicated
   the reference files. The entrypoint is now shorter and routes detailed
   conditional guidance.
2. The manifest was illustrative only. It is now a versioned input contract
   checked by `pipeline_guard.py`.
3. Stability and LODO simulation were prose recommendations. They now have
   deterministic adapters and output gates.
4. Donor-level analysis was high-level. The integration stage now emits donor x
   state summaries and donor-unit tests with FDR.
5. Relative and absolute external outputs are now separated in importer
   semantics; absolute values are not forced to sum to one.
6. The lock now hashes skill files and inputs, and stage metadata records
   manifest and adapter hashes.
7. The preferred primary combined path is now `combined_parallel`; conditional
   Scissor on the SCISSORS object remains available but is explicitly labelled.
8. The corrected `SKILL.md` contained non-ASCII punctuation that made the
   bundled Windows validator fail under a GBK default locale. The revised
   entrypoint is ASCII and validates without an environment override.

## ARIS experiment-audit result

- Ground-truth provenance: not applicable; no empirical result was claimed.
- Score normalization: corrected documentation passes; the importer now
  preserves scale.
- Result-file existence: corrected bundle correctly reports that executable
  results do not exist.
- Dead code: no executable code was supplied, so no executed path existed.
- Scope: corrected bundle's claim of a documentation/methodology skill is
  supported; a claim of complete automation was not supported.
- Overall provisional verdict: `WARN` because the methodology was sound but the
  workflow was not executable and lacked operational stability/LODO tests.

The revised package addresses the deterministic implementation gaps. Real R
package execution remains a separate deployment test.

## Paper-claim audit boundary

No paper, manuscript result table, or raw biological result set was supplied,
so there are no empirical numbers to trace to a paper. The applicable
`paper-claim-audit` outcome is `NOT_APPLICABLE` for numeric manuscript claims.
The claim “the corrected bundle is a complete, tested end-to-end pipeline” would
be unsupported and is therefore not made. The revised claim is limited to a
versioned executable orchestration layer with dependency-free tests and static
API alignment to the recorded upstream commits. Real R execution remains
`UNVERIFIED`.

Under the `result-to-claim` framing, the supported claim is:

- workflow implementation and deterministic guard behavior: supported by tests;
- upstream API alignment: supported by source inspection;
- end-to-end biological validity: not supported without real execution;
- generalization across tissues/species: not supported;
- causal interpretation: not supported.

Overall provisional claim_supported: `partial`.

## Claim boundary

Do not state that this skill is a validated new method or that its combined
workflow reproduces a published benchmark. A defensible statement is:

> The skill operationalizes a prespecified combination of two existing methods
> and records stability, reliability, donor-level, deconvolution, and external
> validation evidence separately.

Any biological claim still depends on study data, prespecified thresholds, and
independent empirical results.
