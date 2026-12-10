"""Make the Springer Nature template version of the BMC draft from the LuaLaTeX draft.

Usage: /usr/bin/python3 -I make_sn_version.py <manuscript_BMC folder>
Reads CRT_BMC_manuscript.tex and writes CRT_BMC_manuscript_sn.tex beside it. The body, from the
Background heading to the end, is copied word for word; only the preamble, the title block, and the
abstract wrapper are rewritten, and the plainnat style line is dropped (the class sets
sn-vancouver-num). Stops if any expected anchor is missing or appears more than once.
"""
import re
import sys
from pathlib import Path

folder = Path(sys.argv[1])
src = (folder / "CRT_BMC_manuscript.tex").read_text(encoding="utf-8")


def one(pattern, text, flags=re.S):
    m = list(re.finditer(pattern, text, flags))
    if len(m) != 1:
        sys.exit(f"expected one match for {pattern!r}, found {len(m)}")
    return m[0]


title = one(r"\\title\{(.*?)\}\n", src).group(1)
orcid = one(r"https://orcid\.org/(\d{4}-\d{4}-\d{4}-\d{3}[\dX])", src).group(1)
abstract_block = one(r"\\section\*\{Abstract\}\n(.*?)\n\\medskip\n", src).group(1).strip()
keywords = one(r"\\textbf\{Keywords:\} (.*?)\\par\}", src).group(1).strip()
body_start = one(r"% -+\n\\section\*\{Background\}", src).start()
body = src[body_start:]

# The abstract keeps its four headed paragraphs; \noindent is dropped (the class sets the abstract font and indents).
# \unboldmath is added in front: the class's author font sets \boldmath, which otherwise reaches the abstract's math.
paras = [p.strip() for p in abstract_block.split("\n\n") if p.strip()]
heads = [one(r"^\\noindent\\textbf\{(\w+)\.\}", p, 0).group(1) for p in paras]
if heads != ["Background", "Methods", "Results", "Conclusions"]:
    sys.exit(f"unexpected abstract headings: {heads}")
abstract = "\n\n".join(p.replace("\\noindent", "", 1) for p in paras)

n_style = body.count("\\bibliographystyle{plainnat}\n")
if n_style != 1:
    sys.exit(f"expected one plainnat line, found {n_style}")
body = body.replace("\\bibliographystyle{plainnat}\n", "")
# The bibliography: CRT_BMC_references.bib, written by make_bmc_bib.py, also in this folder, from the verified BMC bibliography.
bib_line = one(r"\\bibliography\{[^}]*\}\n", body).group(0)
body = body.replace(bib_line, "\\bibliography{CRT_BMC_references}\n")

head = rf"""% ============ BMC Medical Research Methodology version (draft), Springer Nature template ============
% Made by make_sn_version.py (this folder) from CRT_BMC_manuscript.tex, the LuaLaTeX
% author-year draft. Everything from the Background heading on is that file's text, unchanged, except that the
% plainnat line is dropped and the bibliography is CRT_BMC_references.bib (written by make_bmc_bib.py, also in this folder, from the
% verified BMC bibliography, with four entries retyped for the Vancouver style). Edit the LuaLaTeX draft and rerun the
% two scripts rather than editing this file.
% Class sn-jnl.cls and style sn-vancouver-num.bst, unchanged, from the Springer Nature LaTeX template package,
% December 2024 version (zip SHA-256 812e76dcaa9c28dc1bff1fb6065d51729b67d4ea140552a05088317414a3ecae).
% Options: pdflatex; referee (double spacing); lineno (line numbers in the margin); sn-vancouver-num (numbered
% Vancouver references). Built by build_sn.zsh, which also builds a copy without line numbers for the word counts.
\ifdefined\SNCOUNT
\documentclass[pdflatex,referee,sn-vancouver-num]{{sn-jnl}}
\else
\documentclass[pdflatex,referee,lineno,sn-vancouver-num]{{sn-jnl}}
\fi
\usepackage[T1]{{fontenc}}
\usepackage{{microtype}}
\usepackage{{amsmath}}
\usepackage{{amssymb}}
\usepackage{{booktabs}}
\usepackage{{array}}
\usepackage[nohyphen]{{underscore}}
\raggedbottom

\begin{{document}}

\title[Contamination control in spatial cluster randomized trials]{{{title}}}

\author*[1]{{\fnm{{Patrick}} \sur{{Iben}}}}\email{{patrickiben@gmail.com}}

\affil*[1]{{\orgname{{Independent Researcher}}, \orgaddress{{\city{{Saint Petersburg}}, \state{{FL}}, \country{{USA}}}}\\ORCID: \href{{https://orcid.org/{orcid}}}{{{orcid}}}}}

\abstract{{\unboldmath{abstract}}}

\keywords{{{keywords}}}

\maketitle

"""
out =folder / "CRT_BMC_manuscript_sn.tex"
out.write_text(head + body, encoding="utf-8")
print(f"wrote {out.name}: {len((head + body).splitlines())} lines; body {len(body)} characters, "
      f"abstract paragraphs {len(paras)}, keywords {len(keywords.split(','))}")
