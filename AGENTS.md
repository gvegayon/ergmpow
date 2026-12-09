# AGENTS.md

Instructions for AI agents (and humans) working on `ergmpow`.

## Testing policy

**Write integration tests, not unit tests.** Unit tests of internal machinery
tend to become a hurdle: they lock in implementation details and have to be
rewritten every time the internals move, without telling us whether the package
actually works.

Concretely:

- Test the package **end-to-end**, through the functions a user can call.
- If a hidden function `foo()` is called by a user-accessible function `bar()`,
  **do not write tests for `foo()`** -- write them for `bar()`. `foo()` is
  covered by construction whenever `bar()` is exercised.
- Do not reach into the namespace with `ergmpow:::` in tests. If something can
  only be tested that way, it does not need its own test.
- Prefer a small number of tests that run a realistic workflow (prior ->
  specification -> simulation -> power estimate) over many tests of isolated
  pieces.
- Assert on the things a user would care about: returned values, classes,
  dimensions, error messages they can act on.

Tests live in `inst/tinytest/` and use the
[tinytest](https://cran.r-project.org/package=tinytest) framework. Run them
with:

```sh
make test
```

## Development container

`.devcontainer/` defines a Linux environment (rocker `r-ver` 4.5 with quarto)
for running checks away from the host's R library. Run it with
[podman](https://podman.io) through the devcontainer CLI:

```sh
devcontainer up   --workspace-folder . --docker-path podman
devcontainer exec --workspace-folder . --docker-path podman bash -lc 'make test'
```

The repository is mounted at `/workspaces/ergmpow`, so edits on the host show
up in the container. The image carries the package's dependencies; when one is
added to `DESCRIPTION`, add it to `.devcontainer/Containerfile` too.
`devcontainer up` rebuilds the image when the Containerfile changes.

## Other conventions

- Exported function names are prefixed with `pow_`.
- Documentation is roxygen2; regenerate `man/` and `NAMESPACE` with `make docs`
  rather than editing them by hand.
- `make check` runs `R CMD check`; it should be clean before opening a PR.
- Every `man/*.Rd` topic must appear in `_pkgdown.yml`'s `reference` index, or
  be marked `@keywords internal` to opt out. `pkgdown::build_site()` hard-fails
  (not just warns) on a missing topic, so a new roxygen block -- even a
  documentation-only one like `pow_distributions` -- needs a matching
  `_pkgdown.yml` entry in the same commit. Verify with a local
  `pkgdown::build_site()` before opening a PR.

## Versioning

The `please-bump` workflow (configured in `.github/please-bump.yaml`) fails a
PR that changes the package (`R/`, `inst/`, `man/`, `tests/`, `DESCRIPTION`,
`NAMESPACE`) while `DESCRIPTION` is at an already released version. Once a
version has a GitHub release, the next such PR bumps `Version:` in
`DESCRIPTION` and adds a matching `# ergmpow x.y.z` heading at the top of
`NEWS.md`; the two must agree. Later PRs keep that version until it is released.
A docs-only change can be waived with the `no-version-bump` label or
`[please-bump skip]` in the PR description.

## Attribution

Work done by an AI agent must say so.

- **Git commits.** End every commit message with a co-author trailer naming the
  model, e.g.

  ```
  Co-Authored-By: Claude Opus 5 <noreply@anthropic.com>
  ```

- **GitHub comments.** Any PR or issue comment an agent writes -- review
  replies included -- gets a footer naming the model, since the comment posts
  from the repository owner's account:

  ```
  ---
  🤖 Written by Claude Opus 5 via [Claude Code](https://claude.com/claude-code)
  ```

- **Source files.** Files whose content was produced by an AI carry the header
  comment `# Generated using AI (Claude). Not yet reviewed by a human.` Keep it
  until a human has reviewed the file.
