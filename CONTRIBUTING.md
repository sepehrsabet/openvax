# Contributing

Corrections matter more than new features here. If you find a wrong number, an unsupported claim, or a result you cannot reproduce, please open an issue.

Rules for pull requests:

1. Every number in code, docs, or output must come from computation on real data or a cited source. No hardcoded fallback values that stand in for missing data. If data is missing, raise an error.
2. Label results as measured, predicted, or needing validation.
3. Run `pytest` before opening a PR. The count of silent fallbacks in the notebook may only go down.
4. Do not add clinical claims.
