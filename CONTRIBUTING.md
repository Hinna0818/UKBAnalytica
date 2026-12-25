# Contributing to UKBAnalytica

Search [existing issues](https://github.com/Hinna0818/UKBAnalytica/issues) first.
Use **synthetic examples only**. Never post participant records, identifiers,
restricted RAP files, screenshots of real data, or credentials.

## Propose or correct a phenotype

[Open a phenotype proposal](https://github.com/Hinna0818/UKBAnalytica/issues/new?template=phenotype_request.yml).
No R code or data file is required. Describe one phenotype per issue:

- Name the condition and subtype. For corrections, identify the existing key,
  definition source and package version.
- Explain what should change and why. Where relevant, distinguish baseline
  history from incident events, exact codes from prefixes, and exclusions
  from inclusion criteria.
- Cite a public source such as a UK Biobank field, codebook or paper. Point
  to the relevant section, table or supplement. Flag conflicting definitions.

Maintainers check the evidence, compare overlapping definitions and test
proposed changes on synthetic cases, including non-cases and boundary dates.
Accepted changes are documented in the issue or linked pull request and
summarized in `NEWS.md` for the relevant release.

We plan to maintain phenotype data separately in
[phenoUKB](https://github.com/Hinna0818/phenoUKB). The file format is not yet
fixed. For now, submit proposals here in plain language.

## Report a bug or suggest a feature

[Choose an issue template](https://github.com/Hinna0818/UKBAnalytica/issues/new/choose).
For bugs, include a minimal synthetic example, package and R versions, and
expected versus observed behavior. For features, describe the use case.

## Submit a pull request

1. Fork the repository and create a branch from the default branch.
2. Make one focused change. Update affected documentation and include a
   synthetic example for behavior changes. Do not edit generated data files.
3. For code changes, run `R CMD build .` and `R CMD check --as-cran` on the
   resulting tarball. Report any checks you could not run.
4. Open a pull request against the default branch, link the issue and
   describe any changes to case classification or existing analyses.
