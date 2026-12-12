#!/usr/bin/env python3
"""Convert guide/nof1_borrowing_guide.tex into the pkgdown article
vignettes/articles/nof1-borrowing-guide.Rmd (same text, numbered equations,
sections, figures and tables, SVG figures)."""
import re, subprocess, sys

src, dst = sys.argv[1], sys.argv[2]
t = open(src, encoding="utf-8").read()
body = t[t.index("\\begin{document}") + len("\\begin{document}"):t.index("\\end{document}")]
# bold math symbols: \\boldsymbol works in KaTeX (the website's renderer) and MathJax; \\bm only in KaTeX
body = re.sub(r"\\bm\{", r"\\boldsymbol{", body)
body = re.sub(r"\\bm\\", r"\\boldsymbol\\", body)
preamble_macros = r"""\newcommand{\pkg}[1]{\texttt{#1}}
\newcommand{\T}{^{\top}}
\newcommand{\N}{\mathcal{N}}
\newcommand{\HC}{\mathrm{HC}}
"""

def pandoc_inline(latex):
    """Convert a LaTeX fragment to pandoc markdown (no wrapping)."""
    out = subprocess.run(["pandoc", "-f", "latex", "-t", "markdown-raw_tex-raw_attribute", "--wrap=none"],
                         input=preamble_macros + latex, capture_output=True, text=True, check=True).stdout
    return out.strip()

# ---------------- numbering: sections, equations, figures, tables ----------------
secnum, sub = 0, 0
labels = {}
def number_heading(m):
    global secnum, sub
    kind, star, title = m.group(1), m.group(2), m.group(3)
    if star:
        return m.group(0)
    if kind == "section":
        secnum += 1; sub = 0; num = f"{secnum}"
    else:
        sub += 1; num = f"{secnum}.{sub}"
    rest = body_iter_tail[m.end():m.end() + 60]
    lm = re.match(r"\s*\\label\{([^}]*)\}", rest)
    if lm:
        labels[lm.group(1)] = num
    return f"\\{kind}{{{num} {title}}}"
body_iter_tail = body
body = re.sub(r"\\(section|subsection)(\*?)\{((?:[^{}]|\{[^{}]*\}|\{(?:[^{}]|\{[^{}]*\})*\})*)\}", number_heading, body)

eqn = 0
def tag_equations(block):
    global eqn
    def rep(m):
        global eqn
        eqn += 1; labels[m.group(1)] = str(eqn); return f"\\tag{{{eqn}}}"
    return re.sub(r"\\label\{(eq:[^}]*)\}", rep, block)
# equation environments and align (split into separate displays, one per tagged row)
def conv_equation(m):
    inner = tag_equations(m.group(1)).strip()
    return "\n\\[\n" + inner + "\n\\]\n"
def conv_align(m):
    rows = [r for r in re.split(r"\\\\\s*\n", m.group(1)) if r.strip()]
    out = []
    for r in rows:
        r = tag_equations(r).replace("&=", "=")
        out.append("\n\\[\n" + r.strip() + "\n\\]\n")
    return "".join(out)
# do equations in document order
pos = 0; pieces = []
for m in re.finditer(r"\\begin\{(equation|align)\}(.*?)\\end\{\1\}", body, flags=re.S):
    pieces.append(body[pos:m.start()])
    pieces.append(conv_equation(re.match(r"(?s)(.*)", m.group(2))) if m.group(1) == "equation" else conv_align(re.match(r"(?s)(.*)", m.group(2))))
    pos = m.end()
pieces.append(body[pos:]); body = "".join(pieces)

fign = 0; figs = {}
def conv_figure(m):
    global fign
    fign += 1
    blk = m.group(1)
    fname = re.search(r"\\includegraphics\[[^\]]*\]\{([^}]*)\}", blk).group(1).replace(".pdf", ".svg")
    cap = re.search(r"\\caption\{(.*)\}\s*\\label", blk, flags=re.S).group(1)
    lab = re.search(r"\\label\{([^}]*)\}", blk).group(1)
    labels[lab] = str(fign)
    figs[fign] = (fname, cap, lab)
    return f"\n\nFIGTOKEN{fign}\n\n"
body = re.sub(r"\\begin\{figure\}\[[^\]]*\](.*?)\\end\{figure\}", conv_figure, body, flags=re.S)

tabn = 0; tabs = {}
def conv_table(m):
    global tabn
    tabn += 1
    blk = m.group(1)
    cap = re.search(r"\\caption\{(.*?)\}\s*\\label", blk, flags=re.S).group(1)
    lab = re.search(r"\\label\{([^}]*)\}", blk).group(1)
    labels[lab] = str(tabn)
    tabs[tabn] = (blk, cap, lab)
    return f"\n\nTABTOKEN{tabn}\n\n"
body = re.sub(r"\\begin\{table\}\[[^\]]*\](.*?)\\end\{table\}", conv_table, body, flags=re.S)

# proposition
def conv_prop(m):
    labels["prop:partition"] = "1"
    return "\n\n\\textbf{Proposition 1 (" + m.group(1) + ").} " + m.group(2).strip() + "\n\n"
body = re.sub(r"\\begin\{proposition\}\[([^\]]*)\]\s*\\label\{prop:partition\}(.*?)\\end\{proposition\}", conv_prop, body, flags=re.S)

# references to labels
def ref(m):
    lab = m.group(2)
    num = labels[lab]
    if m.group(1) == "eqref":
        return f"({num})"
    if lab.startswith(("sec:", "fig:", "tab:")):
        return f"\\hyperref[{lab}]{{{num}}}"
    return num
body = re.sub(r"\\(ref|eqref)\{([^}]*)\}", ref, body)

# ---------------- blocks handled by hand ----------------
codes = {}
def conv_code(m):
    k = len(codes) + 1; codes[k] = m.group(1).strip("\n"); return f"\n\nCODETOKEN{k}\n\n"
body = re.sub(r"\\begin\{lstlisting\}(.*?)\\end\{lstlisting\}", conv_code, body, flags=re.S)
body = body.replace("\\noindent\\begin{minipage}{\\linewidth}", "").replace("\\end{minipage}", "")

key = re.search(r"\\begin\{keybox\}\[The story in brief\](.*?)\\end\{keybox\}", body, flags=re.S)
keymd = pandoc_inline(key.group(1))
body = body.replace(key.group(0), "\n\nKEYTOKEN\n\n")

# title block, TOC and page commands
body = re.sub(r"\\thispagestyle\{empty\}", "", body)
body = re.sub(r"\\begin\{center\}\s*\{\\color\{ink\}.*?\\end\{center\}", "", body, count=1, flags=re.S)
for cmd in ("\\tableofcontents", "\\newpage", "\\medskip", "\\vspace{2pt}"):
    body = body.replace(cmd, "")
body = re.sub(r"\\addcontentsline\{toc\}\{section\}\{[^}]*\}", "", body)
# headings carry no math on the website: the sidebar outline copies the heading text
# before the math is rendered, so "$p_c$" would appear there as raw TeX
body = body.replace("\\texorpdfstring{$p_c$}{p\\_c}", "the clustering probability")
body = body.replace("\\hfill$\\square$", "$\\square$")

# appendix table: keep as a token
app = re.search(r"\\begin\{center\}\\small\s*\\renewcommand\{\\arraystretch\}\{1.15\}\s*\\begin\{tabularx\}(.*?)\\end\{tabularx\}\s*\\end\{center\}", body, flags=re.S)
body = body.replace(app.group(0), "\n\nAPPTOKEN\n\n")

# references list
refs = re.search(r"\{\\small\\raggedright\s*\\setlength\{\\parindent\}\{0pt\}\s*\\newcommand\{\\bibitemx\}\[1\]\{[^\n]*\}\n(.*?)\n\}\s*$", body, flags=re.S)
items = re.findall(r"\\bibitemx\{(.*)\}\s*$", refs.group(1), flags=re.M)
body = body[:refs.start()] + "\n\\begin{itemize}\n" + "\n".join("\\item " + it for it in items) + "\n\\end{itemize}\n"


# ---------------- pandoc ----------------
md = subprocess.run(["pandoc", "-f", "latex", "-t", "markdown-raw_tex-raw_attribute-simple_tables-multiline_tables-grid_tables", "--wrap=none"],
                    input=preamble_macros + body, capture_output=True, text=True, check=True).stdout

# ---------------- put the blocks back ----------------
def md_table(rows, header):
    w = len(header)
    line = lambda cells: "| " + " | ".join(cells) + " |"
    return "\n".join([line(header), "|" + "|".join(["---"] * w) + "|"] + [line(r) for r in rows])
def latex_rows(tab):
    tab = tab.split("\\midrule", 1)[1].split("\\bottomrule")[0]
    rows = []
    for r in [r.strip() for r in tab.split("\\\\") if r.strip()]:
        cells = [pandoc_inline(c.strip()) if c.strip() else "" for c in r.split("&")]
        rows.append(cells)
    return rows
def latex_header(tab):
    h = tab.split("\\toprule", 1)[1].split("\\midrule")[0].replace("\\\\", "")
    return [pandoc_inline(c.strip()) for c in h.split("&")]

for k, (blk, cap, lab) in tabs.items():
    tabular = re.search(r"\\begin\{tabularx?\}(.*?)\\end\{tabularx?\}", blk, flags=re.S).group(1)
    tabular = re.sub(r"\\(ref|eqref)\{([^}]*)\}", ref, tabular)
    cap = re.sub(r"\\(ref|eqref)\{([^}]*)\}", ref, cap)
    tmd = f"[]{{#{lab}}}\n\n**Table {k}:** {pandoc_inline(cap)}\n\n" + md_table(latex_rows(tabular), latex_header(tabular))
    md = md.replace(f"TABTOKEN{k}", tmd)
for k, (fname, cap, lab) in figs.items():
    cap = re.sub(r"\\(ref|eqref)\{([^}]*)\}", ref, cap)
    md = md.replace(f"FIGTOKEN{k}", f"![Figure {k}: {pandoc_inline(cap)}](figures/{fname}){{#{lab} width=\"100%\"}}")
for k, code in codes.items():
    md = md.replace(f"CODETOKEN{k}", "```r\n" + code + "\n```")
md = md.replace("KEYTOKEN", "> **The story in brief**\n>\n" + "\n".join("> " + l if l else ">" for l in keymd.splitlines()))
apptab = app.group(1)
md = md.replace("APPTOKEN", md_table(latex_rows(apptab), latex_header(apptab)))

header = """---
title: "Borrowing Strength Across a Series of N-of-1 Trials"
subtitle: "Global and local borrowing of patient-specific treatment effects: the hierarchical model, the home--host clustering model and its alternatives, with the BayesClustNof1 package"
---

A PDF version of this guide is in the package's GitHub repository:
[nof1_borrowing_guide.pdf](https://github.com/abdullah-al-mamun-stat/BayesClustNof1/blob/main/guide/nof1_borrowing_guide.pdf).

"""
md = header + md.strip() + "\n"
# anchors without colons (sec:intro -> sec-intro): a colon in a heading id is an invalid
# CSS selector for Bootstrap's scrollspy, and the error stops pkgdown's page script
# (no site search, no copy buttons on the page)
md = re.sub(r"([{(]#)(sec|fig|tab):", r"\1\2-", md)
# row breaks without extra space (\\[2pt] -> \\): pkgdown's KaTeX set-up first runs KaTeX
# auto-render over the page, which reads the "\[" in "\\[2pt]" as a display-math delimiter
# and splits the equation
md = re.sub(r"\\\\\[[0-9.]+(?:pt|em|ex|mm)\]", r"\\\\", md)
display = re.findall(r"\$\$(.*?)\$\$", md, flags=re.S)
inline = re.findall(r"(?<![\\$])\$(?![\s$])([^$]+?)(?<![\s\\])\$(?!\d)", re.sub(r"\$\$.*?\$\$", "", md, flags=re.S))
bad_math = [m for m in display + inline if any(d in m for d in ("\\[", "\\(", "\\begin{equation", "\\begin{align}",
                                                                   "\\begin{alignat", "\\begin{gather}", "\\begin{CD}"))]
if bad_math:
    sys.exit(f"math containing KaTeX auto-render delimiters: {bad_math}")
leftover = re.findall(r"(TOKEN\d*|\\cite|\\ref\{|\\eqref|\\label|\\bm|\\pkg|reference-type)", md)
if leftover:
    [print(m.group(0)) for m in re.finditer(r".{0,100}(reference-type|TOKEN).{0,40}", md)]; sys.exit(f"unconverted pieces: {sorted(set(leftover))}")
bad_ids = re.findall(r"[{(]#[^\s)}]*:", md)
math_headings = re.findall(r"(?m)^#+ .*\$.*$", md)
if bad_ids or math_headings:
    sys.exit(f"anchors with a colon: {bad_ids}; headings with math: {math_headings}")
open(dst, "w", encoding="utf-8").write(md)
print("sections", secnum, "equations", eqn, "figures", fign, "tables", tabn, "code blocks", len(codes), "references", len(items))
