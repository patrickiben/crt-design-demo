"""Apply cited-source corrections to the BMC projection of the archived records."""
import json
import re
from pathlib import Path

CORRECTIONS = json.loads(Path(__file__).with_suffix(".json").read_text())


def apply_corrections(key, entry, corrections=CORRECTIONS):
    """Each change authenticates its old field value before changing one record."""
    for name, (old, new) in corrections.get(key, {}).items():
        matches = list(re.finditer(r"(?:,\s*)" + re.escape(name) + r"\s*=\s*\{", entry, re.I))
        if old is None:
            if matches:
                raise ValueError(f"{key}/{name} already exists")
            body = entry.rstrip()[:-1].rstrip().rstrip(",")
            entry = body + ",\n  " + name + " = {" + new + "}\n}"
            continue
        if len(matches) != 1:
            raise ValueError(f"{key}/{name} has {len(matches)} matches")
        m = matches[0]
        i, depth = m.end(), 1
        while depth:
            depth += (entry[i]=="{") - (entry[i]=="}")
            i += 1
        if entry[m.end():i-1] != old:
            raise ValueError(f"{key}/{name} differs from the verified former field")
        if new is None:
            entry = entry[:m.start()] + entry[i:]
        else:
            entry = entry[:m.end()] + new + entry[i-1:]
    return entry
