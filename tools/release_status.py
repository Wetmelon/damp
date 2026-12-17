#!/usr/bin/env python3
"""Every place a release of Damp has to reach, and the version each one shows: a line per place, exit 1 when one is behind.

docs/releasing.md has the steps. The version is CMakeLists.txt's. A new place that shows it goes in FILES or in online().

Usage (from repo root):
  python3 tools/release_status.py            # the files: make release-check runs this before the tag
  python3 tools/release_status.py --online   # and what is published: make release-status, after the release
"""
import json
import re
import subprocess
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPO, SITE = "Wetmelon/damp", "https://wetmelon.github.io/damp/"

# The files that spell the version, each with a pattern whose group is it. Every match has to be the release.
FILES = {
    "CMakeLists.txt": r"^\s*VERSION (\d+\.\d+\.\d+)",
    "Doxyfile": r'^PROJECT_NUMBER\s*=\s*"(\d+\.\d+\.\d+)"',
    "README.md": r"^v(\d+\.\d+\.\d+)",
    "library.json": r'^  "version": "(\d+\.\d+\.\d+)"',
    "docs/getting_started.md": r"(?:releases/download/v|wetmelon/damp@)(\d+\.\d+\.\d+)",
}


def get(url: str) -> str:
    with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "damp-release-status"}), timeout=30) as r:
        return r.read().decode("utf-8")


def files(version: str) -> list[tuple[str, str, bool]]:
    """(place, what it shows, whether it is the release) for each file."""
    out = []
    for name, pattern in FILES.items():
        found = re.findall(pattern, (ROOT / name).read_text(encoding="utf-8"), re.M)
        out.append((name, ", ".join(dict.fromkeys(found)) or "no version", bool(found) and set(found) == {version}))
    top = re.search(r"^## \[(\d+\.\d+\.\d+)\]", (ROOT / "CHANGELOG.md").read_text(encoding="utf-8"), re.M)
    out.append(("CHANGELOG.md", top.group(1) if top else "no release", bool(top) and top.group(1) == version))
    return out


def online(version: str) -> list[tuple[str, str, bool]]:
    """The same for each place the release is published."""
    def tag() -> tuple[str, bool]:
        there = bool(subprocess.run(["git", "ls-remote", "--tags", "origin", f"v{version}"], cwd=ROOT, capture_output=True, text=True, check=True).stdout)
        return f"v{version}" if there else "not pushed", there

    def release() -> tuple[str, bool]:
        r = json.loads(get(f"https://api.github.com/repos/{REPO}/releases/latest"))
        missing = {"damp-library.zip", "damp-library.tar.gz", "damp-docs.zip", "damp-docs.tar.gz", "damp-docs.html"} - {a["name"] for a in r["assets"]}
        return r["tag_name"] + (f", without {' and '.join(sorted(missing))}" if missing else ""), r["tag_name"] == f"v{version}" and not missing

    def platformio() -> tuple[str, bool]:
        shown = json.loads(get("https://api.registry.platformio.org/v3/packages/wetmelon/library/damp"))["version"]["name"]
        return shown, shown == version

    def page(file: str, pattern: str) -> tuple[str, bool]:
        m = re.search(pattern, get(SITE + file))
        return m.group(1) if m else "no version", bool(m) and m.group(1) == version

    out = []
    for place, check in {
        "git tag": tag, "GitHub release, with its files": release, "PlatformIO": platformio,
        "the site": lambda: page("", r'class="ver">v(\d+\.\d+\.\d+)'), "llms.txt": lambda: page("llms.txt", r"Version (\d+\.\d+\.\d+)"),
    }.items():
        try:
            out.append((place, *check()))
        except (OSError, KeyError, ValueError, subprocess.CalledProcessError) as e:
            out.append((place, f"not reached: {e}", False))
    return out


def main() -> int:
    version = re.search(FILES["CMakeLists.txt"], (ROOT / "CMakeLists.txt").read_text(encoding="utf-8"), re.M).group(1)
    rows = files(version) + (online(version) if "--online" in sys.argv[1:] else [])
    print(f"release {version}")
    for place, shown, ok in rows:
        print(f"  {'ok    ' if ok else 'BEHIND'} {place}: {shown}")
    return 0 if all(ok for _, _, ok in rows) else 1


if __name__ == "__main__":
    sys.exit(main())
