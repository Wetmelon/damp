#!/bin/sh
# Publish docs/site/build/ (make site) to the gh-pages branch, which GitHub Pages serves at
# https://wetmelon.github.io/damp/. By hand, from main after a merge: make site-publish.
#
# gh-pages holds the current site only: each publish is one commit with no parent, force-pushed
# with a lease on the commit it replaces, so the branch does not grow by the site (damp-docs.zip
# included) at every publish.
set -e

root=$(git rev-parse --show-toplevel)
build="$root/docs/site/build"
[ -f "$build/index.html" ] || { echo "site-publish: no site in docs/site/build: run make site" >&2; exit 1; }
[ "$(git rev-parse --abbrev-ref HEAD)" = main ] || { echo "site-publish: publish from main" >&2; exit 1; }
[ -z "$(git status --porcelain)" ] || { echo "site-publish: the tree has changes: the site would not be main's" >&2; exit 1; }

for f in $(grep -o 'gallery/[a-z0-9_]*\.html' "$build/gallery.html" | sort -u); do
    [ -f "$build/$f" ] || { echo "site-publish: $f is not built: run make, then make site" >&2; exit 1; }
done

old=$(git ls-remote origin refs/heads/gh-pages | cut -f1) # empty the first time

pages=$(mktemp -d) # a worktree outside the repo: tup reads a nested one as a variant
git worktree add -q --detach "$pages"
trap 'git -C "$root" worktree remove --force "$pages" 2>/dev/null || { rm -rf "$pages"; git -C "$root" worktree prune; }' EXIT
git -C "$pages" rm -rqf --ignore-unmatch .
cp -r "$build"/. "$pages"/
rm -f "$pages/mrdocs.log"
touch "$pages/.nojekyll" # serve the files as they are
git -C "$pages" add -A
tree=$(git -C "$pages" write-tree)

if [ -n "$old" ]; then
    git -C "$pages" fetch -q origin refs/heads/gh-pages
    if [ "$(git -C "$pages" rev-parse "FETCH_HEAD^{tree}")" = "$tree" ]; then
        echo "site-publish: nothing changed"
        exit 0
    fi
fi
commit=$(git -C "$pages" commit-tree "$tree" -m "Site from main at $(git rev-parse --short HEAD)")
git -C "$pages" push -q --force-with-lease="refs/heads/gh-pages:$old" origin "$commit:refs/heads/gh-pages"

# Pages on, from gh-pages, the first time. GitHub may turn it on by itself when gh-pages first
# arrives (the POST then answers 409): what counts is that Pages is on afterwards.
gh api repos/{owner}/{repo}/pages >/dev/null 2>&1     || gh api -X POST repos/{owner}/{repo}/pages -f "source[branch]=gh-pages" -f "source[path]=/" >/dev/null 2>&1     || gh api repos/{owner}/{repo}/pages >/dev/null
echo "site-publish: https://wetmelon.github.io/damp/"
