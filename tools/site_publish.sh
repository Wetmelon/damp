#!/bin/sh
# Publish docs/site/build/ (make site) to the gh-pages branch, which GitHub Pages serves at
# https://wetmelon.github.io/damp/. By hand, from main after a merge: make site-publish.
set -e

root=$(git rev-parse --show-toplevel)
build="$root/docs/site/build"
[ -f "$build/index.html" ] || { echo "site-publish: no site in docs/site/build: run make site" >&2; exit 1; }
[ "$(git rev-parse --abbrev-ref HEAD)" = main ] || { echo "site-publish: publish from main" >&2; exit 1; }
[ -z "$(git status --porcelain)" ] || { echo "site-publish: the tree has changes: the site would not be main's" >&2; exit 1; }

pages=$(mktemp -d) # a worktree outside the repo: tup reads a nested one as a variant
git worktree add -q --detach "$pages"
if git ls-remote --exit-code origin gh-pages >/dev/null 2>&1; then
    git -C "$pages" fetch -q origin gh-pages
    git -C "$pages" checkout -q -B gh-pages FETCH_HEAD
else
    git -C "$pages" checkout -q --orphan gh-pages
fi
git -C "$pages" rm -rqf --ignore-unmatch .
cp -r "$build"/. "$pages"/
rm -f "$pages/mrdocs.log"
touch "$pages/.nojekyll" # serve the files as they are
git -C "$pages" add -A
git -C "$pages" commit -q -m "Site from main at $(git rev-parse --short HEAD)" || echo "site-publish: nothing changed"
git -C "$pages" push -q origin gh-pages
git worktree remove --force "$pages"

# Pages on, from gh-pages, the first time.
gh api repos/{owner}/{repo}/pages >/dev/null 2>&1 || gh api -X POST repos/{owner}/{repo}/pages -f "source[branch]=gh-pages" -f "source[path]=/" >/dev/null
echo "site-publish: https://wetmelon.github.io/damp/"
