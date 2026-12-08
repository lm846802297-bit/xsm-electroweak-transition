# Task brief: retire duplicate xSM CI while preserving fallbacks

- **Task ID:** 20261208-xsm-ci-retirement
- **Prepared:** 2026-12-08
- **Baseline:** `lm846802297-bit/xsm-electroweak-transition` main at `11083aef480e92668dd684db7b848c150e379994`, clean checkout.
- **Related PR:** https://github.com/lm846802297-bit/xsm-electroweak-transition/pull/7

## 1. Question and scope

Can central CI replace duplicate local tests and standards checks while retaining local validation for forks, source heads predating the manifest, and PR merge trees that differ from their tested heads? This is a workflow change; it makes no new claim about xSM physics or numerical results.

## 2. Sources and inputs

The inputs are the workflows and tests at the baseline commit, the project's `AGENTS.md` and `CONTRIBUTING.md`, and the central standards locked by `research/standards-lock.yaml`. The central PR-head and main runs for PR #7 are recorded at https://github.com/lm846802297-bit/high-energy-theory-research/actions/runs/48071971148 and https://github.com/lm846802297-bit/high-energy-theory-research/actions/runs/48072321579. No external physics source or dataset is required.

## 3. Baseline and standards

- Central standards commit: `14155487afc075d301fa7f6cf452c7bff137e869`.
- Lock file: `research/standards-lock.yaml`; exact SHA-256 is recorded in the companion task-provenance JSON.
- Profiles applied: `task-handoff`, `research-quality-gate`, and `git-review-and-merge`.
- Project extension: `CONTRIBUTING.md` requires independent regression checks and separates CI from scientific computation.
- Machine-readable provenance: `research/standards-provenance/tasks/20261208-xsm-ci-retirement.json`; it binds this finalized brief by SHA-256.

## 4. Conventions

A pull request's source head is its exact `head.sha`, not the synthetic merge commit. Compare their Git tree identities to retain merge-result checks whenever their contents differ. Forks are identified by the event's head repository. A missing manifest means no file at that source head. Physics units, bases, and conventions are N/A because the change does not touch scientific content.

## 5. Assumptions and limitations

GitHub delivers documented `pull_request` and `push` events. Central CI is available for same-repository heads with a valid manifest. Fork PRs receive no repository secrets and retain local validation. Local tests simulate routing cases and do not by themselves prove that an external fork event was delivered by GitHub.

## 6. Known evidence

On the PR #7 head and subsequent main merge, central CI ran 19 tests and the standards validator, and returned `Central CI: success` to the exact source commits. This evidence covers those commits only.

## 7. Independent derivation

N/A: no physical derivation or numerical claim is being made. Review the workflow triggers, checkout identities, routing and secret boundaries independently of the implementation pass.

## 8. Predeclared acceptance checks

1. Same-repository PR heads with a manifest and an identical merge tree, and research pushes with a manifest, use central CI without repeating the full local validation.
2. Fork PRs, pre-manifest heads, and PRs with a differing merge tree keep the applicable local tests and standards checks; manual standards validation remains available.
3. A pre-manifest research push must not claim central validation or dispatch a known-unrunnable manifest; unexpected network errors must fail visibly.
4. Relevant routing regressions, project tests, YAML parsing and standards-provenance validation pass locally. Actual hosted PR-head and post-merge main runs report the exact source SHA and successful central status.
5. Physical calculations, archived inputs and outputs, central CI routes for other projects, and secret values remain unchanged. External-fork hosted execution is reported separately if unavailable.

## 9. Expected outputs

Updated source workflows, targeted regression tests, this brief and the companion provenance JSON, plus a focused PR with the exact validation evidence. Numerical run manifests, figures, and physical cross-checks are N/A.

## 10. Open questions

Hosted fork-event delivery requires a suitable independent fork; local event simulations alone do not establish it. Record whether such an end-to-end check was actually possible. Reproduction commands and the reviewed commit belong in the PR evidence rather than this pre-execution brief.
