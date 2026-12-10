"""Write the bibliography of the Springer Nature version: the entries cited by the BMC draft, copied from the common verified BMC
publication bibliography, with four entries retyped so that sn-vancouver-num.bst prints their year and
identifiers. The package-root .bib files are not changed.

Usage: /usr/bin/python3 -I make_bmc_bib.py <package root>
Reads manuscript_BMC/CRT_BMC_manuscript.tex for the cited keys and writes manuscript_BMC/CRT_BMC_references.bib.
Stops if a key is missing, found twice with different text, or a correction does not apply exactly once.
"""
import re
import sys
import subprocess
from pathlib import Path

root = Path(sys.argv[1])
folder = root / "manuscript_BMC"
# Regenerate the shared bibliography before the Springer Nature typesetting projection.
subprocess.run([sys.executable, str(folder / "make_verified_bib.py"), str(root)], check=True)



def entries(text):
    for m in re.finditer(r"@(\w+)\s*\{\s*([^,\s]+)\s*,", text):
        i, depth = m.end(), 1
        while depth:
            depth += {"{": 1, "}": -1}.get(text[i], 0)
            i += 1
        yield m.group(2), text[m.start():i]


def field(entry, name):
    """Return (start, end, value) of a braced field, braces matched."""
    m = re.search(r"\n(\s*)" + name + r"\s*=\s*\{", entry)
    if not m:
        sys.exit(f"field {name} not found")
    i, depth = m.end(), 1
    while depth:
        depth += {"{": 1, "}": -1}.get(entry[i], 0)
        i += 1
    end = i + 1 if entry[i:i + 1] == "," else i
    return m.start(), end, entry[m.end():i - 1]


def once(entry, old, new):
    if entry.count(old) != 1:
        sys.exit(f"expected one {old!r}")
    return entry.replace(old, new)


tex = (root / "manuscript_BMC" / "CRT_BMC_manuscript.tex").read_text(encoding="utf-8")
cited = []
for group in re.findall(r"\\cite[tp]?\*?(?:\[[^\]]*\])*\{([^}]*)\}", tex):
    for k in group.split(","):
        k = k.strip()
        if k and k not in cited:
            cited.append(k)

found = {key: ("BMC_verified_references", entry)
         for key, entry in entries((folder / "BMC_verified_references.bib").read_text(encoding="utf-8"))
         if key in cited}
missing = [k for k in cited if k not in found]
if missing:
    sys.exit(f"missing keys: {missing}")

notes = {}
# 1. The R package: misc and manual entries print no year in sn-vancouver-num; webpage prints author, title, [type],
#    year, URL, and note, and needs a type field. No comment written to the .bib may contain an at sign: bibtex reads it as an entry.
k = "maechler2022cluster"
e = once(found[k][1], "@manual{maechler2022cluster,", "@webpage{maechler2022cluster,\n  type      = {software},")
found[k] = (found[k][0], e)
notes[k] = "retyped from manual to webpage, with type software, so that the year prints"
# 2. The HDX data: retyped to @webpage; webpage ignores howpublished, so its text goes in front of the note;
#    urldate (2026-08-08) is given as the style's lastchecked, printed as "cited".
k = "hdx_yemen_cholera"
e = once(found[k][1], "@misc{hdx_yemen_cholera,", "@webpage{hdx_yemen_cholera,\n  type         = {dataset},")
s, t, how = field(e, "howpublished")
e = e[:s] + e[t:]
s, t, note = field(e, "note")
e = e[:s] + "\n  note         = {" + how.rstrip().rstrip(".") + ". " + note + "}," + e[t:]
e = once(e, "  urldate      = {2026-08-08}", "  urldate      = {2026-08-08},\n  lastchecked  = {2026 Aug 8}")
found[k] = (found[k][0], e)
notes[k] = "retyped from misc to webpage, with type dataset, so that the year prints; howpublished moved to the front of note; lastchecked added from urldate"
# 3. The deposit: retyped to @webpage; howpublished becomes publisher; the DOI, which webpage does not print, is added to the note.
k = "iben2026crtdeposit"
e = once(found[k][1], "@booklet{iben2026crtdeposit,", "@webpage{iben2026crtdeposit,\n  type      = {code and data},")
e = once(e, "  howpublished = {Open Science Framework},", "  publisher = {Open Science Framework},")
e = once(e, "  note      = {Historical code and data release, version 1.2.0}",
         "  note      = {Historical code and data release, version 1.2.0. DOI 10.17605/OSF.IO/XPA4S}")
found[k] = (found[k][0], e)
notes[k] = "retyped from booklet to webpage, with type code and data, so that the year prints; howpublished became publisher; DOI added to note"
# 4. The arXiv preprint: as @article, its arXiv number was the journal name, whose periods the style removes
#    (2607.06506 printed as 260706506). Retyped to @unpublished with the arXiv number in the note.
k = "watson2026embracing"
e = once(found[k][1], "@article{watson2026embracing,", "@unpublished{watson2026embracing,")
e = once(e, "  journal = {arXiv preprint arXiv:2607.06506},", "  note    = {Preprint, arXiv:2607.06506},")
found[k] = (found[k][0], e)
notes[k] = "retyped from article to unpublished; the arXiv number moved from journal to note"

# The Springer Nature book and unpublished functions print notes, but suppress their DOI fields.
for key in ("hayes2017cluster", "kaufman1990finding", "watson2026embracing"):
    original, entry = found[key]
    identifiers = ["DOI " + field(entry, "doi")[2]]
    if key == "hayes2017cluster":
        identifiers.append("ISBN " + field(entry, "isbn")[2])
    addition = ". ".join(identifiers)
    if re.search(r"\n\s*note\s*=\s*\{", entry):
        begin, end, old_note = field(entry, "note")
        entry = entry[:begin] + entry[begin:end].replace("{" + old_note + "}", "{" + old_note.rstrip(".") + ". " + addition + "}") + entry[end:]
    else:
        entry = entry.rstrip()[:-1].rstrip().rstrip(",") + ",\n  note = {" + addition + "}\n}"
    found[key] = (original, entry)
    notes[key] = (notes.get(key, "") + " retained DOI in the style's printed note").strip()

out = [f"% Bibliography of the Springer Nature version of the BMC draft (CRT_BMC_manuscript_sn.tex). Written by\n"
       f"% make_bmc_bib.py (this folder): the {len(cited)} entries cited by CRT_BMC_manuscript.tex, in order of\n"
       f"% first citation, taken from the verified BMC bibliography. Four entries were\n"
       f"% retyped for sn-vancouver-num.bst; each says how in the comment above it. Rerun the script rather than editing.\n"]
for k in cited:
    b, e = found[k]
    assert "@" not in notes.get(k, ""), k
    out.append(f"\n% from {b}.bib" + (f"; {notes[k]}" if k in notes else ", unchanged") + "\n" + e + "\n")
dest = root / "manuscript_BMC" / "CRT_BMC_references.bib"
dest.write_text("".join(out), encoding="utf-8")
print(f"wrote {dest.name}: {len(cited)} entries, four entry types adapted, {len(notes)} formatting notes")
