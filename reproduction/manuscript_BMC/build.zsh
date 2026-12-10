#!/bin/zsh
# Builds the BMC draft in two layouts and reports pages and words by section. Stops on an overfull line, an undefined
# citation or reference, or a LaTeX error. Layouts: the submitted version's (default) and BMC's double spacing with
# line numbers ("double"). Word counts are pdftotext words between section headings, tables and captions included,
# the way the plan counted the submitted version.
set -e
cd "${0:A:h}"
python3 -I make_verified_bib.py ..
build() { local job=$1 pre=$2
  lualatex -interaction=nonstopmode -halt-on-error -jobname=$job "${pre}\\input{CRT_BMC_manuscript}" > /dev/null
  bibtex $job > /dev/null || { echo "bibtex failed for $job"; cat $job.blg | tail -20; exit 1 }
  lualatex -interaction=nonstopmode -halt-on-error -jobname=$job "${pre}\\input{CRT_BMC_manuscript}" > /dev/null
  lualatex -interaction=nonstopmode -halt-on-error -jobname=$job "${pre}\\input{CRT_BMC_manuscript}" > /dev/null
  if grep -q -e 'Overfull \\hbox' $job.log; then echo "OVERFULL lines in $job:"; grep -A1 'Overfull \\hbox' $job.log | head -20; exit 1; fi
  if grep -q -e 'undefined' $job.log; then echo "UNDEFINED in $job:"; grep 'undefined' $job.log | head -20; exit 1; fi
  if grep -q 'Warning--' $job.blg; then echo "bibtex warnings in $job:"; grep 'Warning--' $job.blg | head; fi
  echo "$job: $(pdfinfo $job.pdf | awk '/^Pages/{print $2}') pages" }
build CRT_BMC_manuscript ""
build CRT_BMC_manuscript_double "\\def\\BMCLAYOUT{}"
pdftotext CRT_BMC_manuscript.pdf - | /usr/bin/python3 -I -c '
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
