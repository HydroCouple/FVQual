# SPDX-License-Identifier: MIT
"""Export standalone readers from the Doxygen site. See README in this directory."""
import argparse
import base64
import html
import re
import subprocess
import tempfile
from pathlib import Path
from urllib.parse import urlsplit

from bs4 import BeautifulSoup

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SOURCE = ROOT / "docs/manuals"
STYLE = """
*{box-sizing:border-box}html{scroll-behavior:smooth}body{max-width:60rem;margin:auto;padding:1.4rem clamp(1rem,4vw,3rem);
font:16px/1.55 -apple-system,BlinkMacSystemFont,Arial,sans-serif;color:#19323e;background:white}
h1,h2,h3{line-height:1.2;color:#133d50}article{border-top:1px solid #b6c9cd;margin:2rem 0;padding-top:.8rem}
a{color:#086174}table{border-collapse:collapse;width:100%;font-size:.93em}th,td{border:1px solid #beccd0;padding:.48rem;text-align:left;vertical-align:top;overflow-wrap:anywhere}
th{background:#e8f0f2}pre{white-space:pre-wrap;overflow-wrap:anywhere;background:#f1f5f6;padding:.8rem;border-left:3px solid #387887}
code{overflow-wrap:anywhere}.image{text-align:center;margin:1rem auto}.image img{width:100%;max-width:760px}.caption{font-size:.9em;color:#3b535d}
nav{padding:.8rem 0}nav a{display:inline-block;margin-right:1rem}p{margin:.7em 0}
"""
MATHJAX = ("<script>window.MathJax={tex:{packages:{'[+]':['ams']}}};</script>"
           "<script defer src='https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-chtml.js'></script>")
PAGE_ID = re.compile(r'(?:@page\s+|\{#)(fvq_\w+)')
CHILD = re.compile(r'@subpage\s+(fvq_\w+)')


def hierarchy():
    tree = {}
    for source in SOURCE.rglob("*.md"):
        content = source.read_text()
        match = PAGE_ID.search(content.splitlines()[0])
        if match:
            tree[match[1]] = CHILD.findall(content)
    return tree


def chapters(tree, root, depth=0):
    yield root, depth
    for child in tree[root]:
        yield from chapters(tree, child, depth + 1)


def convert_page(path, name, depth, site, included, printing):
    page = BeautifulSoup(path.read_text(), "html.parser")
    title = page.select_one(".headertitle .title").get_text(strip=True)
    body = page.select_one(".textblock")
    for el in body.select("div.fragment"):
        pre = page.new_tag("pre")
        pre.string = "\n".join(line.get_text() for line in el.select("div.line"))
        el.replace_with(pre)
    for inline in body.select(".tt"):
        inline.name = "code"
    for obj in body.select("object[data]"):
        svg = (path.parent / obj["data"]).resolve()
        img = page.new_tag("img")
        caption = obj.parent.select_one(".caption")
        img["alt"] = caption.get_text(" ", strip=True) if caption else svg.stem
        img["src"] = "data:image/svg+xml;base64," + base64.b64encode(svg.read_bytes()).decode()
        obj.replace_with(img)
    for anchor in body.select("a[href]"):
        uri = urlsplit(anchor["href"])
        if uri.scheme or uri.netloc:
            continue
        target = (path.parent / uri.path).resolve() if uri.path else path
        if target.stem in included:
            anchor["href"] = "#" + (uri.fragment or target.stem)
        elif target.stem.startswith("fvq_") and printing:
            anchor["href"] = "FVQual-manuals.pdf"
        else:
            anchor["href"] = ("https://hydrocouple.github.io/FVQual/" +
                              str(target.relative_to(site)) + ("#" + uri.fragment if uri.fragment else ""))
    for anchor in body.select("a.anchor[id]"):
        if anchor.parent.name in ("h1", "h2", "h3", "h4"):
            anchor.parent["id"] = anchor["id"]
            anchor.decompose()
    for tag in body.find_all(re.compile(r"^h[1-6]$")):
        tag.name = "h" + str(min(6, int(tag.name[1]) + depth))
    for el in body.select("[title]"):
        if el["title"].startswith(("/", "\\")):
            del el["title"]
    level = min(6, 1 + depth)
    return f'<article><h{level} id="{name}">{html.escape(title)}</h{level}>{body}</article>'


def reader(site, tree, files, root, printing):
    pages = list(chapters(tree, root))
    included = {page for page, _ in pages}
    title = BeautifulSoup(files[root].read_text(), "html.parser").select_one(".headertitle .title").get_text(strip=True)
    parts = [convert_page(files[k], k, d, site, included, printing) for k, d in pages]
    # The site renders formulas with MathJax 3, so the page text carries them as \(...\) and
    # \[...\]. The HTML reader loads MathJax too (without a connection the TeX source shows).
    return "<!doctype html><html lang='en'><head><meta charset='utf-8'><meta name='viewport' content='width=device-width,initial-scale=1'><title>" + html.escape(title) + "</title><style>" + STYLE + "</style>" + MATHJAX + "</head><body>" + "".join(parts) + "</body></html>", title


def print_pdf(document, title, filename, tmp):
    soup = BeautifulSoup(document, "html.parser")
    for i, img in enumerate(soup.find_all("img")):
        svg = tmp / f"figure-{i}.svg"
        svg.write_bytes(base64.b64decode(img["src"].split(",", 1)[1]))
        pdf = svg.with_suffix(".pdf")
        subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(pdf), str(svg)], check=True)
        img.attrs = {"src": pdf.name, "width": "480", "alt": ""}
    # A long identifier in an argument table can have no natural TeX line break.
    # Preserve the spelling in the HTML and allow discretionary breaks in the PDF.
    content = str(soup)
    # tex_math_single_backslash makes pandoc read the \(...\) and \[...\] formulas as math.
    subprocess.run(["pandoc", "-f", "html+tex_math_single_backslash", "-t", "latex", "--top-level-division=section",
                    "--lua-filter", str(HERE / "print.lua"), "--pdf-engine=xelatex",
                    "--toc", "--toc-depth=3", "-V", "geometry:margin=0.8in",
                    "-V", "mainfont=STIX Two Text", "-V", "monofont=Menlo",
                    "-V", "colorlinks=true", "-V", "urlcolor=teal", "-V", "linkcolor=teal",
                    "-M", "title=" + title, "-H", str(HERE / "print.tex"),
                    "-o", str(filename)], input=content, text=True, cwd=tmp, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site", type=Path, default=ROOT / "docs/doxygen/html")
    parser.add_argument("--output", type=Path, default=HERE)
    args = parser.parse_args()
    site, output = args.site.resolve(), args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    files = {p.stem: p for p in site.rglob("fvq_*.html")}
    tree = hierarchy()
    order = [name for name, _ in chapters(tree, "fvq_manuals")]
    if len(order) != len(set(order)) or set(order) != set(tree):
        raise ValueError("Every manual page must occur once in the Doxygen hierarchy")
    document, _ = reader(site, tree, files, "fvq_manuals", False)
    (output / "FVQual-manuals.html").write_text("\n".join(line.rstrip() for line in document.splitlines()) + "\n")
    for page, basename in (("fvq_engine_manual", "user-manual"), ("fvq_application_manual", "application-manual"),
                           ("fvq_technical", "technical-manual"), ("fvq_manuals", "manuals")):
        document, title = reader(site, tree, files, page, True)
        with tempfile.TemporaryDirectory() as tmp:
            print_pdf(document, title, output / f"FVQual-{basename}.pdf", Path(tmp))


if __name__ == "__main__":
    main()
