from __future__ import annotations

import argparse
import base64
import csv
import hashlib
import json
import re
import subprocess
from collections import defaultdict
from pathlib import Path

from lxml import etree, html

TOPICS = ("survic-introduction", "survic-nonparametric",
          "survic-regression", "survic-imputation")
FUNCTIONS = {
    "as.data.frame()": (3, "the-survic-imputation-framework"),
    "AIC()": (2, "comparing-fitted-models"),
    "BIC()": (2, "comparing-fitted-models"),
    "bcSynthetic": (0, "example-datasets"),
    "bcSyntheticTruth": (3, "comparing-imputation-methods"),
    "coef()": (2, "interpretation-of-coefficients-and-inference"),
    "confint()": (2, "interpretation-of-coefficients-and-inference"),
    "logLik()": (2, "comparing-fitted-models"),
    "nobs()": (2, "comparing-fitted-models"),
    "plot()": (1, "identification-limits-and-curve-representations"),
    "predict()": (2, "predicting-survival-distributions"),
    "print()": (0, "available-methods-by-fitted-object"),
    "quantile()": (1, "survival-probabilities-and-quantiles"),
    "rmst()": (1, "restricted-mean-survival-time"),
    "summary()": (0, "available-methods-by-fitted-object"),
    "surv_at()": (1, "survival-probabilities-and-quantiles"),
    "survic_impute()": (3, "the-survic-imputation-framework"),
    "survic_pairwise()": (1, "multiple-pairwise-comparisons"),
    "survic_parametric()": (2, "parametric-survival-regression"),
    "survic_ph()": (2, "semiparametric-proportional-hazards-regression"),
    "survic_test()": (1, "comparing-survival-distributions"),
    "turnbull()": (1, "marginal-survival-estimation"),
    "turnbull_by()": (1, "group-specific-survival-estimation"),
    "turnbull_cond()": (1, "conditional-survival-estimation"),
    "vcov()": (2, "interpretation-of-coefficients-and-inference"),
}
# Short labels for the previously uncaptioned tables, in each source's order.
TABLE_NAMES = (
    ("Event-time observation types", "Available statistical methods",
     "Methods by fitted object", "Baseline covariates in the synthetic cohort",
     "Censoring patterns in the synthetic cohort", "Pointwise survival limits",
     "Restricted mean survival time", "Observed endpoints and midpoint results"),
    ("Survival limits in the constructed example", "Survival limits by treatment",
     "", "", "", "", "", "Available global test statistics", "",
     "Coarsening observation intervals at a horizon", "", "Pairwise tests with Holm adjustment",
     "Nonparametric analysis by objective"),
    ("", "PH inference with one visit", "Parametric families compared", "",
     "Survival predictions at selected horizons", "", "Fit criteria by family",
     "", "", "Choosing a regression approach"),
    ("", "Midpoint results by observation type", "A comparison of Turnbull conventions",
     "Conditional Turnbull for two matched windows", "Conditional AFT summaries and draws",
     "", "", "Imputation decisions by analysis objective"),
)
BRIDGES = (
    "Begin with the recorded observation window. The guide uses the same endpoints "
    "to fit distributions, compare groups, add covariates and prepare imputations.",
    "The first chapter introduced a single fitted distribution. This chapter develops "
    "group-specific and local estimation, separates identification from allocation "
    "conventions, and then compares groups using the inspection data directly.",
    "The Turnbull examples describe a distribution with few modelling assumptions. "
    "Regression adds a structured relationship with baseline predictors. This chapter "
    "returns to Turnbull curves when comparing fitted regression predictions.",
    "The estimation and regression chapters fit the observation windows directly. "
    "The final chapter shows how those fitted distributions can also supply "
    "plausible times for workflows that require one time per event.",
)
CHAPTER_PROSE = {
    "This guide": "This chapter",
    "a later guide": "the imputation chapter",
    "the regression vignette": "the regression chapter",
    "The specialist guides": "The subsequent chapters",
    "the installed guides": "the standalone package vignettes",
    "Relevant vignette": "Relevant chapter",
}
CHAPTER_PROSE_PATTERN = re.compile("|".join(
    r"\b" + r"\s+".join(map(re.escape, phrase.split())) + r"\b"
    for phrase in CHAPTER_PROSE
))


def use_chapter_terms(node):
    """Adapt print-only prose while preserving code and cross-reference anchors."""
    def replace(text):
        return CHAPTER_PROSE_PATTERN.sub(
            lambda match: CHAPTER_PROSE[" ".join(match[0].split())], text)
    if node.text:
        node.text = replace(node.text)
    for child in node:
        if child.tag not in ("code", "pre", "a"):
            use_chapter_terms(child)
        if child.tail:
            child.tail = replace(child.tail)


def element(tag, value="", **attrs):
    result = etree.Element(tag, attrib=attrs)
    result.text = value
    return result


def normalized_label(node):
    return " ".join("".join(node.itertext()).split())


def chapter_ids(i):
    return f"ch{i + 1}"


def tail_append(parent, text):
    if len(parent):
        parent[-1].tail = (parent[-1].tail or "") + text
    else:
        parent.text = (parent.text or "") + text


def link_text(node, regex, formatter):
    """Replace matching prose text with linked phrases, preserving neighbouring markup."""
    for child in list(node):
        if child.tag not in ("pre", "code", "a", "img"):
            link_text(child, regex, formatter)
    for idx, child in reversed(list(enumerate(node))):
        txt = child.tail or ""
        if regex.search(txt):
            child.tail = ""
            insert = idx + 1
            prev = child
            start = 0
            for match in regex.finditer(txt):
                prev.tail = (prev.tail or "") + txt[start:match.start()]
                item = formatter(match)
                node.insert(insert, item)
                prev, insert, start = item, insert + 1, match.end()
            prev.tail = (prev.tail or "") + txt[start:]
    txt = node.text or ""
    if regex.search(txt):
        node.text = ""
        previous = None
        start = 0
        for insert, match in enumerate(regex.finditer(txt)):
            literal = txt[start:match.start()]
            if previous is None:
                node.text = literal
            else:
                previous.tail = literal
            previous = formatter(match)
            node.insert(insert, previous)
            start = match.end()
        previous.tail = txt[start:]


def add_widths(table, landscape):
    rows = table.xpath(".//tr")
    cells = [[normalized_label(cell) for cell in row.xpath("./th|./td")] for row in rows]
    if not cells or max(map(len, cells)) <= 1:
        return
    ncols = max(map(len, cells))
    if not all(len(row) == ncols for row in cells):
        return
    minimums, preferences = [], []
    for col in zip(*cells):
        prim = [re.sub(r"\s+", " ", label) for label in col]
        longest = max(map(len, prim))
        # Reserve column widths for a complete word or identifier before
        # giving the longer descriptive fields more space.
        word = max((len(w) for label in prim for w in re.split(r"[\s/–—-]+", label)), default=1)
        minimums.append(max(20, 4.75 * word + 4))
        preferences.append(min(35, (longest ** 0.60) * 2.4))
    if landscape:
        available = 710 - 8 * (ncols - 1)
    else:
        available = 470 - 12 * (ncols - 1)
    reserve = sum(minimums)
    extra = max(0, available - reserve)
    relative = sum(preferences)
    widths = [need + extra * preference / relative
              for need, preference in zip(minimums, preferences)]
    colgroup = element("colgroup")
    total = sum(widths)
    for width in widths:
        colgroup.append(element("col", style=f"width: {100 * width / total:.4f}%"))
    # Pandoc reads column widths from colgroups. The caption comes first in HTML.
    table.insert(1 if len(table) and table[0].tag == "caption" else 0, colgroup)


def compile_guide(args):
    build = args.work.resolve()
    build.mkdir(parents=True, exist_ok=True)
    (build / "figures").mkdir(exist_ok=True)
    front = html.fragment_fromstring(args.front.read_text(encoding="utf-8"), create_parent="div")
    body = element("div")
    for table in front.xpath(".//table"):
        add_widths(table, landscape=False)
    for item in list(front):
        body.append(item)
    bibliography = {}
    manifest = []
    figures = []
    tables = []
    chapters = {}
    sections = {}

    for i, topic in enumerate(TOPICS):
        prefix = chapter_ids(i)
        document = html.fromstring((args.rendered / f"{topic}.html").read_text(encoding="utf-8"))
        chapter_title = document.xpath('//h1[contains(concat(" ",normalize-space(@class)," ")," title ")]')[0]
        title = normalized_label(chapter_title)
        chapters[topic] = title
        manifest.append({"chapter": i + 1, "type": "chapter", "id": prefix, "title": title})
        body.append(element("h1", title, id=prefix))
        bridge = element("div", **{"class": "chapter-opening"})
        bridge.append(element("p", BRIDGES[i]))
        body.append(bridge)
        nodes = document.xpath('//div[contains(concat(" ",normalize-space(@class)," ")," section ")'
                               ' and contains(concat(" ",normalize-space(@class)," ")," level2 ")]')
        if not nodes or nodes[-1].get("id") != "references":
            raise ValueError(f"{topic}: missing final References section")
        ref_section = nodes.pop()
        for li in ref_section.xpath("./ul/li"):
            label = normalized_label(li)
            match = re.match(r"^(.+?)\s*\((\d{4})\)\.", label)
            if not match:
                raise ValueError(f"Unrecognized reference in {topic}: {label}")
            target = li.xpath(".//a/@href")
            key = target[-1] if target else label.casefold()
            if key in bibliography:
                if normalized_label(bibliography[key]) != label:
                    raise ValueError(f"Conflicting duplicate reference: {label}")
            else:
                bibliography[key] = li

        # Transfer section IDs to headings so Pandoc emits real numbered destinations.
        for section in nodes:
            for div in [section] + section.xpath('.//div[contains(concat(" ",normalize-space(@class)," ")," section ")]'):
                heading = next((child for child in div if child.tag in ("h2", "h3", "h4")), None)
                if heading is None:
                    raise ValueError(f"Missing heading for {div.get('id')}")
                slug = div.attrib.pop("id")
                dest = f"{prefix}-{slug}"
                heading.set("id", dest)
                sections[(i, slug)] = (dest, normalized_label(heading))
                if i == 0 and slug == "overview-of-available-statistical-methods":
                    heading.addprevious(element("div", **{"class": "overview-page-start"}))
                manifest.append({"chapter": i + 1, "type": "section", "id": dest,
                                 "title": normalized_label(heading)})
            for attr_node in section.xpath(".//*[@id]"):
                ident = attr_node.get("id")
                if not ident.startswith(f"{prefix}-"):
                    attr_node.set("id", f"{prefix}-{ident}")
            for prose in section.xpath(".//p[not(ancestor::pre)]|.//th"):
                use_chapter_terms(prose)
            for link in section.xpath(".//a[@href]"):
                href = link.get("href")
                cross = re.fullmatch(r"(survic-[a-z]+)\.html(?:#(.+))?", href)
                if cross:
                    target = chapter_ids(TOPICS.index(cross[1]))
                    link.set("href", f"#{target}-{cross[2]}" if cross[2] else f"#{target}")
                elif href.startswith("#"):
                    link.set("href", f"#{prefix}-{href[1:]}")
            body.append(section)

        figure_by_number = {}
        for section in nodes:
            for block in section.xpath('.//div[contains(concat(" ",normalize-space(@class)," ")," figure ")]'):
                images = block.xpath("./img|./p/img")
                captions = block.xpath('./p[contains(concat(" ",normalize-space(@class)," ")," caption ")]')
                if len(images) != 1 or len(captions) != 1:
                    raise ValueError(f"Unexpected figure structure in {topic}")
                image, caption = images[0], captions[0]
                original = normalized_label(caption)
                match = re.fullmatch(r"Figure (\d+)\.\s*(.+)", original)
                if not match:
                    raise ValueError(f"Missing numbered figure in {topic}: {original}")
                number, label = int(match[1]), match[2]
                if number in figure_by_number:
                    raise ValueError(f"Repeated figure number in {topic}")
                dest = f"{prefix}-figure-{number}"
                figure_by_number[number] = dest
                raw = image.get("src")
                marker = "data:image/png;base64,"
                if not raw.startswith(marker):
                    raise ValueError(f"Expected embedded PNG in {topic}")
                png = base64.b64decode(raw[len(marker):], validate=True)
                location = f"figures/{dest}.png"
                (build / location).write_bytes(png)
                figure = element("figure", id=dest)
                figure.append(element("img", src=location, alt=image.get("alt", "")))
                figure.append(element("figcaption", label))
                figure.tail = block.tail
                block.getparent().replace(block, figure)
                figures.append({"chapter": i + 1, "type": "figure", "id": dest,
                                "title": label, "sha256": hashlib.sha256(png).hexdigest(),
                                "file": location})
        if sorted(figure_by_number) != list(range(1, len(figure_by_number) + 1)):
            raise ValueError(f"Nonconsecutive figure labels in {topic}")
        for section in nodes:
            for node in section.xpath(".//p[not(ancestor::table) and not(ancestor::figure)]"):
                def fig_link(match):
                    num = int(match[1])
                    return element("a", f"Figure {i + 1}.{num}", href=f"#{figure_by_number[num]}")
                link_text(node, re.compile(r"\bFigure (\d+)\b"), fig_link)

        chapter_tables = [table for section in nodes for table in section.xpath(".//table")]
        if len(chapter_tables) != len(TABLE_NAMES[i]):
            raise ValueError(f"{topic}: got {len(chapter_tables)} tables. Update caption inventory to match.")
        for n, (table, default_title) in enumerate(zip(chapter_tables, TABLE_NAMES[i]), 1):
            dest = f"{prefix}-table-{n}"
            table.set("id", dest)
            cap = table.find("caption")
            if cap is None:
                if not default_title:
                    raise ValueError(f"{topic}, table {n}: missing source caption")
                cap = element("caption", default_title)
                table.insert(0, cap)
            else:
                cap.text = cap.text or ""
                if i == 1 and n == 3:
                    cap.text = re.sub(r"^Table 3\.\s*", "", cap.text)
            landscape = i == 0 and n == 3
            add_widths(table, landscape)
            if landscape:
                # Keep the section heading and matrix conventions on the landscape page.
                overflow = table.getparent()
                heading = overflow.getprevious()
                notes = overflow.getnext()
                if heading.get("id") != "ch1-available-methods-by-fitted-object":
                    raise ValueError("Unexpected heading for the landscape matrix")
                if notes is None or not normalized_label(notes).startswith("✓ indicates"):
                    raise ValueError("Missing explanation of the matrix symbols")
                wrapper = element("div", **{"class": "landscape-matrix"})
                overflow.addprevious(wrapper)
                wrapper.extend((heading, table, notes))
                overflow.getparent().remove(overflow)
            tables.append({"chapter": i + 1, "type": "table", "id": dest,
                           "title": normalized_label(cap), "landscape": landscape})
        if i == 1:
            for section in nodes:
                for node in section.xpath(".//p[not(ancestor::table)]"):
                    link_text(node, re.compile(r"\bTable 3\b"), lambda _: element(
                        "a", "Table 2.3", href="#ch2-table-3"))

    body.append(element("h1", "References", id="references", **{"class": "unnumbered"}))
    refs = element("ul")
    for li in sorted(bibliography.values(), key=lambda item: normalized_label(item).casefold()):
        refs.append(li)
    body.append(refs)
    body.append(element("h1", "Function index", id="function-index", **{"class": "unnumbered"}))
    index_block = element("div", **{"class": "function-index-table"})
    index_block.append(element("p", "The index maps each function or topic to the chapter and section where it is discussed."))
    index = element("table")
    columns = element("colgroup")
    columns.append(element("col", style="width: 29%"))
    columns.append(element("col", style="width: 71%"))
    index.append(columns)
    headers = element("thead")
    header = element("tr")
    for title in ("Function or topic", "Chapter and section"):
        header.append(element("th", title))
    headers.append(header)
    index.append(headers)
    rows = element("tbody")
    index_rows = []
    for name in sorted(FUNCTIONS, key=str.casefold):
        i, slug = FUNCTIONS[name]
        dest, label = sections[(i, slug)]
        row = element("tr")
        first = element("td")
        first.append(element("code", name))
        second = element("td")
        second.append(element("a", f"Chapter {i+1}, {label}", href=f"#{dest}"))
        row.extend((first, second))
        rows.append(row)
        index_rows.append({"entry": name, "chapter": i + 1, "section": label, "target": dest})
    index.append(rows)
    index_block.append(index)
    body.append(index_block)

    ids = body.xpath(".//*[@id]/@id")
    if len(set(ids)) != len(ids):
        raise ValueError("Duplicate integrated document IDs")
    links = body.xpath(".//a[@href]/@href")
    missed = sorted(set(dest for dest in links if dest.startswith("#") and dest[1:] not in ids))
    if missed:
        raise ValueError(f"Unresolved integrated links: {missed}")
    if any(re.match(r"^survic-.*\.html", dest) for dest in links):
        raise ValueError("Vignette HTML links remain")
    html_path = build / "integrated-guide.html"
    html_path.write_text('<!doctype html><meta charset="utf-8">\n' +
                         html.tostring(body, encoding="unicode"), encoding="utf-8")
    (build / "references.txt").write_text(
        "\n\n".join(normalized_label(li) for li in refs) + "\n", encoding="utf-8")
    for name, rows in (("inventories", manifest + figures + tables),
                       ("function-index", index_rows)):
        (build / f"{name}.json").write_text(json.dumps(rows, ensure_ascii=False, indent=2) + "\n",
                                            encoding="utf-8")
    with (build / "links.csv").open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(("target", "kind"))
        writer.writerows((link, "internal" if link.startswith("#") else "external")
                         for link in sorted(set(links)))

    (build / "guide-style.tex").write_bytes(args.template.with_name("guide-style.tex").read_bytes())
    pandoc = args.pandoc
    output = subprocess.run([pandoc, "-f", "html", "-t", "json", str(html_path)],
                            check=True, stdout=subprocess.PIPE)
    parsed = json.loads(output.stdout)
    def transform(item):
        if isinstance(item, list):
            return [transform(x) for x in item]
        if not isinstance(item, dict):
            return item
        tag = item.get("t")
        content = item.get("c")
        if tag == "Div" and "insert-contents" in content[0][1]:
            return {"t": "RawBlock", "c": ["latex", "\\setcounter{tocdepth}{2}\\tableofcontents"]}
        if tag == "Div" and "overview-page-start" in content[0][1]:
            return {"t": "RawBlock", "c": ["latex", "\\clearpage"]}
        if tag == "Div" and "function-index-table" in content[0][1]:
            return {"t": "Div", "c": [content[0], [
                {"t": "RawBlock", "c": ["latex", "\\begingroup\\renewcommand{\\arraystretch}{1.34}"]},
                *transform(content[1]),
                {"t": "RawBlock", "c": ["latex", "\\endgroup"]},
            ]]}
        if tag == "Div" and "start-chapters" in content[0][1]:
            return {"t": "RawBlock", "c": ["latex", "\\mainmatter"]}
        if tag == "Header" and content[1][0].endswith("-practical-recommendations"):
            lines = 14 if content[1][0] == "ch3-practical-recommendations" else 7
            spacing = f"\\SurvKeepHeading{{{lines}}}"
            if content[1][0] == "ch4-practical-recommendations":
                # Leave room for the closing bibliographic citation before the
                # forced page break for the integrated References section.
                spacing += "\\enlargethispage{\\baselineskip}"
            return {"t": "Div", "c": [["", [], []], [
                {"t": "RawBlock", "c": ["latex", spacing]},
                item,
            ]]}
        if tag == "Table" and content[0][0] == "ch4-table-7":
            return {"t": "Div", "c": [["", [], []], [
                {"t": "RawBlock", "c": ["latex", "\\SurvKeepHeading{11}"]},
                item,
            ]]}
        if tag == "Table" and content[0][0] == "ch4-table-8":
            return {"t": "Div", "c": [["", [], []], [
                {"t": "RawBlock", "c": ["latex", "\\begingroup\\renewcommand{\\arraystretch}{1}"
                                         "\\setlength{\\LTpre}{3pt}\\setlength{\\LTpost}{4pt}"]},
                item,
                {"t": "RawBlock", "c": ["latex", "\\endgroup"]},
            ]]}
        if tag == "Div" and "landscape-matrix" in content[0][1]:
            return {"t": "Div", "c": [content[0], [
                {"t": "RawBlock", "c": ["latex", "\\begin{landscape}\n\\thispagestyle{empty}\n\\small\n\\setlength{\\tabcolsep}{4pt}"]},
                *transform(content[1]),
                {"t": "RawBlock", "c": ["latex", "\\vfill\\hfill{\\small\\color{SurvSlate}\\thepage}\\par\n\\end{landscape}\n\\normalsize"]},
            ]]}
        if tag == "CodeBlock":
            blocktext = content[1].rstrip("\n")
            command = {"r", "sh", "bash"} & set(content[0][1])
            environment = "RCode" if command else "ROutput"
            ending = "\\end{" + environment + "}"
            if ending in blocktext:
                raise ValueError(f"Literal block contains {ending!r}")
            framed = "\\begin{" + environment + "}\n" + blocktext + "\n" + ending
            return {"t": "RawBlock", "c": ["latex", framed]}
        return {key: transform(value) for key, value in item.items()}
    encoded = build / "integrated-guide.json"
    encoded.write_text(json.dumps(transform(parsed), ensure_ascii=False), encoding="utf-8")
    subprocess.run([pandoc, "-f", "json", "-t", "latex", "--standalone",
                    "--number-sections", "--top-level-division=chapter", "--toc",
                    "--toc-depth=2", "--pdf-engine=xelatex", "--no-highlight",
                    f"--template={args.template.resolve()}",
                    f"--metadata-file={args.metadata.resolve()}",
                    "-o", str(build / f"{args.stem}.tex"), str(encoded)],
                   cwd=build, check=True)
    # Typeset the vignette's literal integral notation as one math expression.
    tex_path = build / f"{args.stem}.tex"
    latex = tex_path.read_text(encoding="utf-8")
    latex = latex.replace(r"∫\textsubscript{0}\textsuperscript{τ} S(t) dt",
                          r"\(\int_0^\tau S(t)\,dt\)")
    latex = latex.replace(r"\pandocbounded{\includegraphics[keepaspectratio]",
                          r"\pandocbounded{\includegraphics[width=\linewidth,height=.53\textheight,keepaspectratio]")
    # Keep a figure and its caption together at the point where it is discussed.
    # This avoids floated figures intersecting a following longtable.
    latex = latex.replace(
        "\\begin{figure}\n\\centering\n",
        "\\begin{center}\n\\begin{minipage}{\\linewidth}\n"
        "\\centering\\captionsetup{type=figure}\n",
    ).replace("\\end{figure}", "\\end{minipage}\n\\end{center}")
    tex_path.write_text(latex, encoding="utf-8")
    print(f"{len(chapters)} chapters, {len(figures)} figures, {len(tables)} tables, "
          f"{len(bibliography)} unique references, {len(index_rows)} index entries, "
          f"{len(links)} resolved internal and listed external links.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rendered", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--front", type=Path, required=True)
    parser.add_argument("--template", type=Path, required=True)
    parser.add_argument("--metadata", type=Path, required=True)
    parser.add_argument("--pandoc", required=True)
    parser.add_argument("--stem", required=True)
    compile_guide(parser.parse_args())
