"""Write index.md and summary.md from research/proxymoron/index.html.

index.md is the whole report; summary.md is short enough to paste into a chat.
Run this after editing the report, so that both stay in step:

    pip install beautifulsoup4
    python3 tools/report_to_markdown.py
"""

import re
from pathlib import Path

from bs4 import BeautifulSoup, NavigableString

PAGE = Path(__file__).resolve().parent.parent / "research" / "proxymoron" / "index.html"
URL = "https://seungwonyang.com/research/proxymoron/"

# Where each drawn chart's values are tabulated
CHART_TABLES = {
    "fig-2": ["Error, bias and coverage by similarity to the training set"],
    "fig-4": ["Gap and over-selection rate by K", "Rank agreement by slice of the ranking"],
    "fig-5": ["Goodhart gap by epoch, in z-units", "Over-selection rate by epoch", "Rank agreement by epoch"],
    "fig-7": ["Recall of dual-potent hits by budget", "Recall of drug-like hits by budget"],
    "fig-8": [],  # the untitled table just before the figure
    "fig-9": ["Recall minus flat greedy, by budget"],
    "fig-10": ["Recall by T2 scenario and budget"],
    "fig-11": ["Recall minus flat greedy as T1 degrades"],
}


def squash(text):
    text = text.replace("\u00a0", " ").replace("\u2212", "-")
    return re.sub(r"\s+", " ", text)


def wrap(mark, text):
    """Put emphasis marks inside any surrounding spaces."""
    core = text.strip()
    if not core:
        return text
    return text[: len(text) - len(text.lstrip())] + mark + core + mark + text[len(text.rstrip()) :]


def inline(node):
    if isinstance(node, NavigableString):
        return str(node)
    classes = node.get("class", [])
    if node.name in ("br", "wbr", "i", "button", "svg") or {"anchor", "back"} & set(classes):
        return ""
    if node.name == "sup" and "cite" in classes:
        return " " + node.get_text()
    if node.name == "code":
        return f"`{node.get_text()}`"
    text = "".join(inline(child) for child in node.children)
    if "ev" in classes and ("side" in classes or node.find(class_="vh")):
        return f"[{text.strip()}]"
    if node.name in ("strong", "b"):
        return wrap("**", text)
    if node.name == "em":
        return wrap("*", text)
    if node.name == "a" and node.get("href", "").startswith("http"):
        return f"[{text}]({node['href']})"
    return text


def line(node):
    text = squash(inline(node)).strip()
    return "\\" + text if text.startswith("* ") else text  # a footnote, not a bullet


def table(node):
    def cells(row):
        for cell in row.find_all(["th", "td"]):
            text = line(cell).replace("|", "\\|")
            yield text.upper() if "up" in cell.get("class", []) else text

    head, *body = [list(cells(row)) for row in node.find_all("tr")]
    assert all(len(row) == len(head) for row in body), head
    rows = [head, ["---"] * len(head), *body]
    return "\n".join("| " + " | ".join(row) + " |" for row in rows)


def heading(node):
    number, module = node.find(class_="hn"), node.find(class_="mod")
    label = node.find(class_="ev")
    tail = (f" ({line(module)})" if module else "") + (f" {line(label)}" if label else "")
    for part in (module, label):
        if part:
            part.extract()
    if number:
        number.string = number.get_text() + " "
    return "#" * int(node.name[1]) + " " + line(node) + tail


def figure(node):
    out = [line(node.figcaption)]
    image = node.find("img")
    if image:
        out.append(f"![{node.figcaption.b.get_text().rstrip('.')}]({URL}{image['src']})")
    else:
        where = ", ".join(f"“{name}”" for name in CHART_TABLES[node["id"]])
        out.append(f"(Chart values: {where}, in the appendix.)" if where else "(Chart values: the table above.)")
    return out


def folded(node, appendix):
    """Move a table that is collapsed on the page to the appendix."""
    title = line(node.summary)
    section = node.find_previous("h3").find(class_="hn").get_text().strip()
    rest = [child for child in node.find_all(recursive=False) if child.name != "summary"]
    appendix[title] = [f"### {title} (section {section})"] + [b for child in rest for b in blocks(child, appendix)]
    before = node.find_previous_sibling()
    if before.name == "figure" and title in CHART_TABLES.get(before["id"], []):
        return []
    return [f"(Table: “{title}”, in the appendix.)"]


def blocks(node, appendix):
    classes = node.get("class", [])
    if node.name in ("h2", "h3", "h4"):
        return [heading(node)]
    if node.name == "p":
        if "lead" in classes:
            label, number = node.find(class_="ev").extract(), node.find(class_="hn").extract()
            return [f"**{number.get_text()}. {line(node)}** {line(label)}"]
        return [line(node)]
    if node.name == "dl":
        rows = node.find_all("div", recursive=False)
        return ["\n".join(f"{'  ' if 'sub' in row.get('class', []) else ''}- **{line(row.dt)}**: {line(row.dd)}" for row in rows)]
    if node.name == "table":
        return [table(node)]
    if node.name == "figure":
        return figure(node)
    if node.name == "details":
        return folded(node, appendix)
    if node.name == "ol":
        return ["\n".join(f"{i}. {line(item)}" for i, item in enumerate(node.find_all("li"), 1))]
    if "meta" in classes:
        pairs = zip(node.find_all("dt"), node.find_all("dd"))
        return ["\n".join(f"- {line(dt)}: {line(dd)}" for dt, dd in pairs if line(dt) != "Markdown")]
    if "bib" in classes:
        return [f"```bibtex\n{node.code.get_text().strip()}\n```"]
    if node.name == "div":
        return [b for child in node.find_all(recursive=False) for b in blocks(child, appendix)]
    raise ValueError(f"No Markdown rule for <{node.name} class={classes}>")


def summary(soup):
    """A few pages: what the report is, its ten findings, and its caveats."""
    article = soup.find("article")

    def until_next_heading(start):
        for node in start.find_next_siblings():
            if node.name in ("h2", "h3", "h4"):
                return
            yield node

    findings = []
    for lead in article.select("p.lead"):
        label, number = lead.find(class_="ev").extract(), lead.find(class_="hn").extract()
        findings.append(f"**{number.get_text()}. {line(lead)}** {line(label)}\n\n{line(lead.find_next_sibling('p'))}")
    labels = [f"- **{line(row.dt)}**: {line(row.dd)}" for row in article.select("dl.labels:not(.defs) > div")]
    caveats = [f"- {line(p)}" for p in until_next_heading(article.find(id="s6-2")) if p.name == "p"]
    assert len(findings) == 10 and len(labels) == 4 and len(caveats) == 13, (len(findings), len(labels), len(caveats))
    return "\n\n".join([
        f"# {line(soup.h1)}",
        line(soup.find(class_="subtitle")),
        f"By Seungwon Yang, December 2026. Full report: {URL} "
        f"(and as Markdown, {URL}index.md). This is a summary of that report: "
        "its ten findings and all of its caveats, in the author's own words. "
        "It leaves out the data tables, the figures and the method sections, which the full report has.",
        "## How to read the evidence",
        "Each result carries one of four labels, because they do not carry the same weight. "
        "Keep the label when quoting a result.",
        *labels,
        "## The ten findings",
        *findings,
        "## What was not run",
        "Section 6.1 of the full report lists every substitution forced by the hardware (four shared CPU cores, no GPU). "
        "The affinity model for one generator campaign was not run at all, and no stand-in score is reported in its place.",
        "## Caveats, in full (section 6.2 of the report)",
        *caveats,
    ]) + "\n"


def main():
    soup = BeautifulSoup(PAGE.read_text(encoding="utf-8"), "html.parser")
    article = soup.find("article")
    assert not article.select("br:not(.rag)")
    appendix = {}
    body = [b for child in article.find_all(recursive=False) for b in blocks(child, appendix)]
    missing = {name for names in CHART_TABLES.values() for name in names} - set(appendix)
    assert not missing, missing
    body += ["## Appendix: tables that are collapsed on the web page", *(b for table_ in appendix.values() for b in table_)]
    contents = [b[3:] for b in body if b.startswith("## ")]
    head = [
        f"# {line(soup.h1)}",
        line(soup.find(class_="subtitle")),
        f"By Seungwon Yang. Web page: {URL}",
        "This is the Markdown version of that page, with the same text and tables. "
        "Section 4.2 is at `#s4-2` on the web page, and chapter 4 at `#ch4`. "
        "A label in square brackets, such as [Measured], says what kind of evidence backs a result (section 1.1). "
        "A number in square brackets is a reference.",
        "Contents: " + "; ".join(contents) + ".",
    ]
    text = "\n\n".join(head + [b for b in body if b]) + "\n"
    PAGE.with_name("index.md").write_text(text, encoding="utf-8")
    short = summary(BeautifulSoup(PAGE.read_text(encoding="utf-8"), "html.parser"))
    PAGE.with_name("summary.md").write_text(short, encoding="utf-8")
    for name, written in (("index.md", text), ("summary.md", short)):
        print(f"{PAGE.with_name(name)}: {len(written):,} characters, {len(written.split()):,} words")


if __name__ == "__main__":
    main()
