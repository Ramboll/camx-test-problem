# Contributing: CAMx model source in this project

This repo vendors the model source under `camx/build/` so the exact code used
for this project is self-contained and buildable. Project-specific edits to the
model live here, in this repo.

To keep "what did this project change vs. the official release" answerable at
any time, we keep **two directories** side by side:

- `camx/build/src.<version>-release` — the **pristine** release source, never
  edited. This is the baseline.
- `camx/build/src.<version>` — the **working copy**, seeded from the pristine
  dir. All project edits happen here.

Change-tracking is a plain `diff -r` between the two. No `upstream` remote, no
fetch, no tags, no git-archive — the baseline travels *inside* the repo, so
anyone who clones it can diff immediately with zero setup.

- **Upstream model repo:** `https://github.com/Ramboll/camx-model`
- **Current baseline:** see [`CAMx_BASELINE`](./CAMx_BASELINE) in the repo root
  (e.g. `CAMx_BASELINE=v7.40`)

---

## One-time setup: seeding the source


This step download the release tarball from GitHub, makes a working copy of the source
code, and git adds the 2 source code directories

```bash
./00-setup-camx-src.sh

```

---

## Seeing what this project changed vs. the release

The core question — a plain recursive diff between pristine and working copies:

```bash
# clean list of which files differ (the "name-status" equivalent)
diff -rq src.v7.40-release src.v7.40

# full unified patch of your edits (-N handles added/removed files)
diff -ruN src.v7.40-release src.v7.40
```

Right after seeding, `diff -rq` should print nothing — that confirms a clean
vendor. It populates as edits land in the working copy.

### Freeze the delta as a reviewable, buildable artifact

```bash
diff -ruN src.v7.40-release src.v7.40 > model-changes.patch
git add model-changes.patch && git commit -m "Snapshot project source delta"
```

This patch is a reproducible record of the project's deviations and can be
applied on top of a fresh release extraction inside the packages/build image
(see below). Regenerate and re-commit it whenever the delta changes.

---

## How this ties into the container build

The recompile step consumes the **working copy** (`./src.<version>`),
built on top of the `camx-pkgs` image from GAR (all build deps, model not
compiled). The `CAMx_BASELINE` version is what should flow into the build so
two rebuilds of the same commit always produce the same source.

---

## Rules of thumb

- Edit model code **only** in the working copy (`src.<version>`), never in the
  `-release` dir. Keep the pristine dir read-only.
- Commit **both** directories so the baseline travels with the repo.
- Track changes with `diff -rq` (summary) or `diff -ruN` (patch) between the two.
- Never edit the pristine dir to "fix" a diff — that corrupts the baseline. Fix
  it in the working copy.
