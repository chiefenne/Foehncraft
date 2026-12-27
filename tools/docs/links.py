"""Checks the Markdown pages of the repository: links and code blocks.

    python -m tools.docs.links     exit 1 when a page has a fault

It finds, in every Markdown file that git knows:

- a link or an image whose file is not in the repository;
- a link to an anchor (``page.md#anchor``) that the page does not have;
- a code block that is not closed, and one that holds an entry of the
  gallery or the recipes (an ``<a id="..."></a>`` line or a numbered
  heading), because its closing line is missing. Such an entry is shown as
  code, without its picture, and links to it lead nowhere.

Links to other hosts are not opened. Links inside code are left alone. A
changelog fragment (changelog.d/) is read as part of CHANGELOG.md, so its
links start at the root of the repository.
"""

from __future__ import annotations

import posixpath
import re
import subprocess
import sys
import urllib.parse
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

FENCE = re.compile(r"^\s*(`{3,}|~{3,})\s*([^`]*)$")
ENTRY = re.compile(r'<a id="[^"]+"></a>|## \d+[a-z]?\. ')
CODE = re.compile(r"(`+)(?!`).*?(?<!`)\1(?!`)")
LINKS = [
    re.compile(r'\]\(\s*<?([^)\s>]+)>?(?:\s+"[^"]*")?\s*\)'),
    re.compile(r'(?:src|href|srcset)="([^"\s]+)"'),
    re.compile(r"^\[[^\]]+\]:\s*(\S+)"),
]
HEADING = re.compile(r"^ {0,3}#{1,6}\s+(.*?)\s*#*$")
# a page that shows the layout of an entry inside a code block on purpose
SHOWS_AN_ENTRY = {"docs/requirements/step25-industrial-applications.md"}


def prose(text: str, page: str) -> tuple[list[tuple[int, str]], list[str]]:
    """The (number, line) of every line outside code blocks, and the faults
    of the code blocks."""
    lines, faults = [], []
    fence, start = "", 0
    for i, line in enumerate(text.splitlines(), 1):
        m = FENCE.match(line)
        if not fence:
            if m:
                fence, start = m[1], i
            else:
                lines.append((i, line))
        elif m and m[1][0] == fence[0] and len(m[1]) >= len(fence) and not m[2].strip():
            fence = ""
        elif ENTRY.match(line) and page not in SHOWS_AN_ENTRY:
            faults.append(f"{page}:{start}: the code block is not closed before the entry in line {i}")
            # go on as if it were closed, so that one fault is one message
            fence = ""
            lines.append((i, line))
    if fence:
        faults.append(f"{page}:{start}: the code block is never closed")
    return lines, faults


def slug(heading: str) -> str:
    """The anchor GitHub gives a heading."""
    text = re.sub(r"!?\[([^\]]*)\]\([^)]*\)", r"\1", heading)
    text = re.sub(r"<[^>]+>", "", text).strip().lower()
    return re.sub(r"[^\w\- ]", "", text).replace(" ", "-")


def anchors(lines: list[tuple[int, str]]) -> set[str]:
    found: set[str] = set()
    count: dict[str, int] = {}
    for _, line in lines:
        found.update(re.findall(r'(?:id|name)="([^"]+)"', line))
        if m := HEADING.match(line):
            s = slug(m[1])
            n = count.get(s, 0)
            count[s] = n + 1
            found.add(f"{s}-{n}" if n else s)
    return found


def check(pages: dict[str, str], files: set[str]) -> list[str]:
    """The faults of ``pages`` (path to text) in a repository of ``files``."""
    folders = {str(p) for f in files for p in Path(f).parents}
    read = {page: prose(text, page) for page, text in pages.items()}
    known = {page: anchors(lines) for page, (lines, _) in read.items()}
    faults = []
    for page, (lines, of_blocks) in read.items():
        faults += of_blocks
        folder = posixpath.dirname(page)
        if folder == "changelog.d" and page != "changelog.d/README.md":
            folder = ""
        for number, line in lines:
            line = CODE.sub("", line)
            for url in (m[1] for pattern in LINKS for m in pattern.finditer(line)):
                if re.match(r"[a-z][a-z+.-]*:|//", url):
                    continue
                path, _, anchor = url.partition("#")
                path = urllib.parse.unquote(path.partition("?")[0])
                target = posixpath.normpath(posixpath.join(folder, path)) if path else page
                if target not in files and target not in folders:
                    faults.append(f"{page}:{number}: {url}: no such file in the repository")
                elif anchor and target in known and urllib.parse.unquote(anchor) not in known[target]:
                    faults.append(f"{page}:{number}: {url}: {target} has no such anchor")
    return faults


def main() -> int:
    listed = subprocess.run(
        ["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard"],
        cwd=ROOT, check=True, capture_output=True, encoding="utf-8",
    ).stdout.split("\0")
    files = {f for f in listed if f and (ROOT / f).is_file()}
    pages = {f: (ROOT / f).read_text(encoding="utf-8") for f in sorted(files) if f.endswith(".md")}
    faults = check(pages, files)
    for fault in faults:
        print(fault, file=sys.stderr)
    print(f"{len(pages)} pages, {len(faults)} faults")
    return 1 if faults else 0


if __name__ == "__main__":
    sys.exit(main())
