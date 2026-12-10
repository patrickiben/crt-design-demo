#!/bin/zsh
# Builds one additional file (default AF1_methods_detail) with the checks of ../build.zsh: stops on a LaTeX error, an
# overfull line, or an undefined citation or reference; reports pages and pdftotext words (tables and captions included).
set -e
cd "${0:A:h}"
python3 -I ../make_verified_bib.py ../..
job=${1:-AF1_methods_detail}
# LuaTeX bits 32, 64 and 512 omit creation date, modification date and trailer ID.
input="\\pdfvariable suppressoptionalinfo=608\\relax\\input{${job}.tex}"
lualatex -interaction=nonstopmode -halt-on-error -jobname="$job" "$input" > /dev/null
bibtex $job > /dev/null || { echo "bibtex failed for $job"; tail -20 $job.blg; exit 1 }
lualatex -interaction=nonstopmode -halt-on-error -jobname="$job" "$input" > /dev/null
lualatex -interaction=nonstopmode -halt-on-error -jobname="$job" "$input" > /dev/null
if grep -q -e 'Overfull \\hbox' $job.log; then echo "OVERFULL lines in $job:"; grep -A1 'Overfull \\hbox' $job.log | head -20; exit 1; fi
if grep -q -e 'undefined' $job.log; then echo "UNDEFINED in $job:"; grep 'undefined' $job.log | head -20; exit 1; fi
if grep -q 'Warning--' $job.blg; then echo "bibtex warnings in $job:"; grep 'Warning--' $job.blg | head; fi
echo "$job: $(pdfinfo $job.pdf | awk '/^Pages/{print $2}') pages, $(pdftotext $job.pdf - | wc -w | tr -d ' ') words"
