# Review Guidelines

Focus reviews on scientific correctness, blinding integrity, and ASTRA provenance invariants.

## Always Important

- **Blinding leaks:** reading, printing, or committing any `*.blind.json` or `blind/**` content; mixing blinds between catalogs and covariances; or introducing unblinded cosmological parameters.
- **B-mode null-test misinterpretation:** misquoting PTEs or scale-cut verdicts against `index.md` or materialized outputs; conflating full-range vs adopted scale cuts; claiming a single passing estimator suffices across pure E/B, COSEBIs, and $C_\ell^{BB}$; or mutating `baseline`, `published`, or `preprint_v2` universes instead of creating a new universe.
- **Check-script and provenance failures:** any failure in `./scripts/check.sh` (`check_decisions.py`, `check_links.py`, `check_reachable.py`, `check_recipe_flags.py`, `check_report_links.py`, `tools/test_*.py`), `astra validate`, or `check_report_build.py`; code declared as spec inputs; decisions with multiple options that do not reach code; or `baseline` no longer sorting first under `universes/`.
- **Prose and spec discipline:** version/tooling talk in decision rationales, numbers/results inside rationales instead of option labels or findings, or weakening `index.md`'s scientific hedges.

## Review Bar

- Cite `file:line` and concrete evidence (failing command output, mismatched spec id, or bound output value) for every finding.
- Cap minor style or wording nits at 5 per review; skip speculative refactors.
