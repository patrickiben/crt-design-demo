#!/bin/zsh
# Builds the Springer Nature template version (CRT_BMC_manuscript_sn.tex) under pdfLaTeX, with the checks of build.zsh:
# stops on a LaTeX error, an overfull line, or an undefined citation or reference. Two builds: the submission layout
# (double spacing, line numbers) and a copy without line numbers ("count"), whose pdftotext words are counted by
# section, tables and captions included, the way build.zsh counts the LuaLaTeX draft.
set -e
cd "${0:A:h}"
python3 -I make_bmc_bib.py ..
python3 -I make_sn_version.py .
# Omit optional clock dates and TeX's time-dependent trailer ID.
build() { local job=$1 pre=$2
  local input="\\pdfinfoomitdate=1\\relax\\pdftrailerid{}${pre}\\input{CRT_BMC_manuscript_sn}"
  pdflatex -interaction=nonstopmode -halt-on-error -jobname=$job "$input" > /dev/null
  bibtex $job > /dev/null || { echo "bibtex failed for $job"; tail -20 $job.blg; exit 1 }
  pdflatex -interaction=nonstopmode -halt-on-error -jobname=$job "$input" > /dev/null
  pdflatex -interaction=nonstopmode -halt-on-error -jobname=$job "$input" > /dev/null
  if grep -q -e 'Overfull \\hbox' $job.log; then echo "OVERFULL lines in $job:"; grep -A1 'Overfull \\hbox' $job.log | head -20; exit 1; fi
  if grep -q -e 'undefined' $job.log; then echo "UNDEFINED in $job:"; grep 'undefined' $job.log | head -20; exit 1; fi
  if grep -q 'Warning--' $job.blg; then echo "bibtex warnings in $job:"; grep 'Warning--' $job.blg | head; fi
  echo "$job: $(pdfinfo $job.pdf | awk '/^Pages/{print $2}') pages" }
build CRT_BMC_manuscript_sn ""
build CRT_BMC_manuscript_sn_count "\\def\\SNCOUNT{}"
pdftotext CRT_BMC_manuscript_sn_count.pdf - | /usr/bin/python3 -I -c '
import sys, re
t = sys.stdin.read().split("\n")
heads = ["Abstract", "Background", "Methods", "Results", "Discussion", "Conclusions", "Abbreviations", "Declarations", "References"]
idx = [(i, l.strip()) for i, l in enumerate(t) if l.strip() in heads]
seen = []; words = {}
for k, (i, h) in enumerate(idx):
    if h in seen: continue
    seen.append(h); j = idx[k + 1][0] if k + 1 < len(idx) else len(t)
    words[h] = sum(len(re.findall(r"\S+", l)) for l in t[i + 1:j])
for h in seen: print(f"{h:13s} {words[h]:6d} words")
print(f"Background to Conclusions: {sum(words.get(h, 0) for h in heads[1:6])} words")
'
