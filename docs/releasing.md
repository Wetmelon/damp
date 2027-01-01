# Releasing Damp

Everything that has to be updated for a release, in order. `make release-status` shows the version at each place and fails when one is behind.

## Before the tag

1. **The version**, in `CMakeLists.txt`, `Doxyfile`, `README.md` (the line under the title), `library.json`, and `docs/getting_started.md` (CMake's `URL` and PlatformIO's `lib_deps`). The site, `llms.txt`, and the download links take it from the README.
2. **The CHANGELOG**: rename `[Unreleased]` to the version and the date, and start a new `[Unreleased]`. One line per entry.
3. **The migration notes**, when the API breaks: a new `docs/migrating_X.Y.md`, and its links in `README.md`, `docs/getting_started.md`, and `DOCS` in `tools/gen_site.py`. Keep the newest three: remove the oldest, redirect its page to the CHANGELOG in `REDIRECTS`, and point the CHANGELOG's links to it at the last tag that has it.
4. **What users read first**, when the way to call Damp changes: the README's sample, `docs/getting_started.md`, `docs/find_a_tool.md`, and the rules and the sample in `docs/site/llms.md`, with its copy in `checks/llms_sample.cpp`.
5. **The generated files**: `make refs` and `make option-table`.
6. **The checks**: `make release-check`. It fails on a check that would be skipped, and on a file that shows another version.
7. **One commit**, `Release X.Y.Z.`, with the issues it closes.

## Publishing

1. **The tag**: `git tag -a vX.Y.Z -m "X.Y.Z"`, then `git push origin main vX.Y.Z`. It goes first, because the packages are made from it. Don't move a tag once it is pushed.
2. **The GitHub release**: notes of about 15 lines (AGENTS.md has the rules), and five files attached. `make release-library` makes `damp-library.zip` and `damp-library.tar.gz` in `build/release/`: `inc/`, the license, and what CMake and PlatformIO read. `make site` makes `damp-docs.zip`, `damp-docs.tar.gz`, and `damp-docs.html` in `docs/site/build/`. The site and users' CMake files link to `damp-library`, so its name stays the same, without a version, and its files aren't replaced.
3. **The site**: `make site-publish`, from a clean `main`. It goes after the release, because its download links and its CMake lines are the release's files.
4. **PlatformIO**: `git -c core.autocrlf=false archive vX.Y.Z` into an empty folder (without the option, git on Windows packs CRLF headers), then `pio pkg pack` there, a look at what it packed, and `pio pkg publish <file>.tar.gz --owner wetmelon --type library`. The registry takes a few minutes. A published version can't be changed.
5. **The check**: `make release-status`.
6. **The news**: a post under Announcements in the GitHub Discussions, and the milestone closed.

## When what Damp is changes

These say what Damp does, and no check covers them:

- the description and the topics of the GitHub repository;
- `description` and `keywords` in `library.json`, which PlatformIO shows from the next release on;
- the front page: `FRONT_INTRO`, `FRONT_POINTS`, and `SITE_SUMMARY` in `tools/gen_site.py`, and `docs/site/card.png`, the preview of a shared link;
- the first lines of `README.md` and `docs/site/llms.md`.

## The site alone

Push `main`, then run `make site-publish`. The site describes `main` and shows the last release's version, so don't publish pages for an API that isn't released yet.
