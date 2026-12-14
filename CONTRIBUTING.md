# Contributing

## Before opening a pull request

1. Run the Python and structural tests:

   ```powershell
   python -m unittest discover -s tests -v
   python scripts/pipeline_guard.py self-test
   python scripts/smoke_test.py
   ```

2. Validate `SKILL.md`, JSON files, and any changed manifest schema.
3. If you change an R adapter, run the relevant smoke test in a pinned R
   environment or state clearly that it remains pending.
4. Update `CHANGELOG.md` and any affected reference documentation.

## Data and privacy

Do not submit real participant data, private sample identifiers, credentials,
absolute local paths, clinical records, or generated analysis directories.
Use small synthetic fixtures only.

## Scope

Keep upstream implementation, compatibility adapters, audit wrappers, and
custom methods explicitly labelled. Do not describe an internal robustness or
same-cohort association result as independent validation.
