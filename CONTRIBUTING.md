# Contributing

GeometricIntegrators is an open source project and we are very happy to accept contributions from the community. Please feel free to open issues or submit patches (preferably as merge requests) any time. For planned larger contributions, it is often beneficial to get in contact with one of the principal developers first (see [AUTHORS.md](AUTHORS.md)).

GeometricIntegrators and its contributions are licensed under the MIT license (see [LICENSE.md](LICENSE.md)). As a contributor, you certify that all your contributions are in conformance with the *Developer Certificate of Origin (Version 1.1)*, which is reproduced below.

## Developer Certificate of Origin (Version 1.1)

The following text was taken from [https://developercertificate.org](https://developercertificate.org):

    Developer Certificate of Origin
    Version 1.1

    Copyright (C) 2004, 2006 The Linux Foundation and its contributors.
    1 Letterman Drive
    Suite D4700
    San Francisco, CA, 94129

    Everyone is permitted to copy and distribute verbatim copies of this
    license document, but changing it is not allowed.


    Developer's Certificate of Origin 1.1

    By making a contribution to this project, I certify that:

    (a) The contribution was created in whole or in part by me and I
        have the right to submit it under the open source license
        indicated in the file; or

    (b) The contribution is based upon previous work that, to the best
        of my knowledge, is covered under an appropriate open source
        license and I have the right under that license to submit that
        work with modifications, whether created in whole or in part
        by me, under the same open source license (unless I am
        permitted to submit under a different license), as indicated
        in the file; or

    (c) The contribution was provided directly to me by some other
        person who certified (a), (b) or (c) and I have not modified
        it.

    (d) I understand and agree that this project and the contribution
        are public and that a record of the contribution (including all
        personal information I submit with it, including my sign-off) is
        maintained indefinitely and may be redistributed consistent with
        this project or the open source license(s) involved.


## Git hooks

`.githooks` holds two hooks, `pre-commit` and `pre-push`. Each is a shell launcher that runs its
Julia program, `pre-commit.jl` or `pre-push.jl`; `test-layout.jl` and `check.jl` hold the
test-layout and staged-diff checks of `pre-commit`.

The hooks are **not active in a fresh clone**, because `core.hooksPath` is local configuration and
does not travel with a push. Enable them once per clone:

```sh
git config core.hooksPath .githooks
```

**`pre-commit`** runs when a commit stages a `.jl` file (including a `.jl` deletion) or changes
anything under `test/`. Any other commit passes without starting Julia. It refuses a staged `.jl`
file that also has unstaged changes, because the stages read files on disk. It runs these stages:

- **Test layout** (stage 0), on a commit that touches `test/` (any file type): **blocks** when the
  tests do not follow the shared test-layout convention (`.githooks/test-layout.jl`).
- **Tense lint** (stage 0.5), via `.githooks/check.jl` on the staged diff: **advisory** — warns
  when added lines in comments or docstrings of `.jl` files under `src/` or `ext/`, or in Markdown
  prose of `README.md`, `KNOWN_ISSUES.md`, `.md` files under `docs/src/`, or any `CLAUDE.md` or
  `AGENTS.md`, date their text or narrate history. The `Static checks` CI job runs
  `.githooks/check.jl range` on pull requests and blocks on `changelog`, `tense`, and `format`.
- **JuliaFormatter** (stage 1), on staged `.jl` files, with this repository's `.JuliaFormatter.toml`:
  **blocks** a file that is not formatted or fails to parse. Requires JuliaFormatter 2.14 or newer,
  loaded from `RESEARCH_HARNESS_JULIA` (default `~/.local/share/research-harness/julia`) or Julia's
  load path.
- **`fatou lint`** (stage 2), on staged `.jl` files, when `fatou` is on `PATH` (60 s limit):
  **advisory**, because some findings are false positives.
- **Unicode NFC** (stage 2.5), on staged `.jl` files: **blocks** a file that is not NFC-normalised
  (`s == Unicode.normalize(s, :NFC)`). Characters without a precomposed code point (`q̇`, `v̄`, `f̄`)
  remain two code points in NFC. The helper
  [`githooks/nfc.jl`](https://github.com/michakraus/ResearchHarness/blob/main/githooks/nfc.jl) is
  not bundled in this repository; clone
  [michakraus/ResearchHarness](https://github.com/michakraus/ResearchHarness) (or download the
  script) and run `julia --startup-file=no <path/to/nfc.jl> --apply <files>`.
- **ast-grep** (stage 2.7), on staged `.jl` files, when `ast-grep` is on `PATH` and a trusted
  `sgconfig.yml` lies in a parent directory strictly above the checkout (or at the absolute file path
  in `RESEARCH_HARNESS_AST_GREP_CONFIG` outside the checkout; configurations inside the checkout are
  refused; 60 s limit): **blocks** on `error`-severity hits on lines added by the commit, and is
  **advisory** on existing lines and on `warning` or `hint` hits. Skipped when `ast-grep` or a
  trusted configuration is absent.
- **Package load** (stage 3), when a `.jl` file is staged or deleted (600 s limit): **blocks** when
  `using GeometricIntegrators` fails in a fresh Julia process (such as on a syntax error or broken `include`).

**`pre-push`** runs the full test suite (`Pkg.test` with `--check-bounds=auto`) **only when the
push updates `main` or `master`**. A push to another branch skips the suite and leaves testing to
CI. The suite can run for 10–30 minutes in large packages and prints little while running; that is
not a network hang. It runs in its own process group: interrupting the hook forwards `SIGINT` to
the group (followed by `SIGKILL` after 30 s) and reports the group ID only if processes remain.

Either hook can be bypassed for a single command with `--no-verify`, for a change you know it does
not apply to:

```sh
git commit --no-verify
git push --no-verify
```

The hooks are generated from the shared hook set in
[michakraus/ResearchHarness](https://github.com/michakraus/ResearchHarness) (`githooks/` and
`scripts/test-layout.jl`) and are byte-identical across the related repositories. Edit them there
rather than here: the next install overwrites local edits.
