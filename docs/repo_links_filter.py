# SPDX-License-Identifier: MIT
"""Doxygen input filter for FVQual's Markdown pages.

The Markdown files are written for GitHub, where ``[CMakeLists.txt](CMakeLists.txt)`` opens
the file in the repository. The documentation site hosts only the pages Doxygen builds, so
this filter rewrites relative links to other repository files and folders into links to them
on GitHub, on the branch the manual is built from. Manual links are translated to their declared Doxygen page IDs so readers land on chapter
content. Images, anchors, and absolute URLs are left for Doxygen. Lines are rewritten in place, so warning line numbers still
match.

It follows MeshKit's ``docs/repo_links_filter.py``. Doxygen runs it as
``python3 repo_links_filter.py <file>`` (FILTER_PATTERNS in the Doxyfile) and reads the
filtered text from standard output.
"""
import os
import re
import sys

REPOSITORY = "https://github.com/HydroCouple/FVQual"
#: Engine revision qualified in this edition of the manuals.
SCIENTIFIC_BASELINE = "43bf92d836dd1a741adb94361038b960725dcc45"
#: The documentation branch for files outside the scientific baseline.
BRANCH = os.environ.get("GITHUB_HEAD_REF") or os.environ.get("GITHUB_REF_NAME") or "HEAD"
#: The Markdown files and folders the Doxyfile's INPUT publishes, from the repository root.
PUBLISHED = ("README.md", "include", "src", "docs/manuals")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LINK = re.compile(r"\]\(([^)\s]+)\)")
LEFT_TO_DOXYGEN = re.compile(r"^(?:[a-z][a-z0-9+.-]*:|#)", re.IGNORECASE)


def is_image(line: str, close: int) -> bool:
    """Whether the ``]`` at ``close`` ends the alt text of an image, ``![...]``."""
    depth = 0
    for i in range(close, -1, -1):
        if line[i] == "]":
            depth += 1
        elif line[i] == "[":
            depth -= 1
            if depth == 0:
                return i > 0 and line[i - 1] == "!"
    return False


def published(relative: str) -> bool:
    return relative.endswith(".md") and any(
        relative == p or relative.startswith(p + "/") for p in PUBLISHED)


def rewrite(target: str, folder: str) -> str:
    if LEFT_TO_DOXYGEN.search(target):
        return target
    path, _, anchor = target.partition("#")
    absolute = os.path.normpath(os.path.join(folder, path))
    relative = os.path.relpath(absolute, ROOT).replace(os.sep, "/")
    if relative.startswith("docs/manuals/") and relative.endswith(".md") and not anchor and os.path.isfile(absolute):
        with open(absolute, encoding="utf-8") as chapter:
            heading = chapter.readline()
        page = re.search(r"(?:@page +|\{#)(fvq_\w+)", heading)
        if page:
            return "@ref " + page[1]
    if relative.startswith("..") or not os.path.exists(absolute) or published(relative):
        return target
    kind = "tree" if os.path.isdir(absolute) else "blob"
    ref = BRANCH
    # Readers must be able to retrieve the implementation used by this manual edition.
    manuals = os.path.join(ROOT, "docs", "manuals")
    from_manual = os.path.commonpath([folder, manuals]) == manuals
    if from_manual and (relative.split("/")[0] in {"src", "include", "tests", "verification", "examples"}
                        or relative == "THIRD_PARTY_LICENSES.md"):
        ref = SCIENTIFIC_BASELINE
    url = f"{REPOSITORY}/{kind}/{ref}/{relative}"
    return url + ("#" + anchor if anchor else "")


def main() -> None:
    source = os.path.abspath(sys.argv[1])
    folder = os.path.dirname(source)
    fenced = False
    with open(source, encoding="utf-8") as stream:
        for line in stream:
            if line.lstrip().startswith(("```", "~~~")):
                fenced = not fenced
            if not fenced:
                line = LINK.sub(lambda m: m.group(0) if is_image(line, m.start())
                                else "](" + rewrite(m.group(1), folder) + ")", line)
            sys.stdout.write(line)


if __name__ == "__main__":
    main()
