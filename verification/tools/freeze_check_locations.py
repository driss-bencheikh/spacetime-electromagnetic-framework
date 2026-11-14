#!/usr/bin/env python3
"""Freeze where every check identifier is cited in the manuscript (version 1.0.2, step V1 of the verification cleanup).

    python3 verification/tools/freeze_check_locations.py

Run once on the text as it stood before the identifiers were moved out of the running prose. For every occurrence of an identifier
(pattern [a-z]{1,3}NN-NN[a]) in manuscript/chapters/*.tex (comment lines excluded) it writes one row of
verification/CHECK_LOCATIONS.tsv: identifier, file, line, the numbered statement whose span contains it (theorem-like environment
from its \\begin to the next numbered environment or sectioning command; label, or 'unlabelled' with its line, or 'none'), the
section, the location ('statement' or 'prose'), the nearest preceding \\label within 4000 characters (the attribution rule of
make_manifest.py up to version 1.0.1), and for prose the first words of the sentence. Identifiers that are not in
verification/MANIFEST.tsv are marked. After the move, the tools read the attribution of identifiers that no longer occur in the text
from this file.
"""
import csv
import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parents[2]
CODE = r"(?:rb|[a-z]{1,3})\d{1,2}-\d{1,2}[a-z]?"
CODE_RE = re.compile(r"(?<![\w\-/.])" + CODE + r"(?![\w])")
ENVS = ("theorem", "proposition", "lemma", "corollary", "conjecture", "example", "remark", "definition", "assumption")
BEGIN = re.compile(r"\\begin\{(" + "|".join(ENVS) + r")\}")
SECT = re.compile(r"\\(chapter|section|subsection|subsubsection)\*?\{")


def blank_comments(s):
    return "\n".join(l if not l.lstrip().startswith("%") else " " * len(l) for l in s.split("\n"))


def aux_numbers():
    nums = {}
    for f in (ROOT / "build").glob("**/*.aux"):
        for m in re.finditer(r"\\newlabel\{([^}@]+)\}\{\{([^}]*)\}", f.read_text(errors="replace")):
            nums[m.group(1)] = m.group(2)
    return nums


def main():
    manifest = {r.split("\t")[0] for r in (ROOT / "verification" / "MANIFEST.tsv").read_text().splitlines()[1:] if r.strip()}
    nums = aux_numbers()
    rows = []
    for f in sorted((ROOT / "manuscript" / "chapters").glob("*.tex")):
        text = blank_comments(f.read_text())
        cuts = sorted([m.start() for m in BEGIN.finditer(text)] + [m.start() for m in SECT.finditer(text)] + [len(text)])
        spans = []
        for m in BEGIN.finditer(text):
            end = next(c for c in cuts if c > m.start())
            body = text[m.start():end]
            stmt = body[: body.find("\\end{" + m.group(1) + "}")]
            lab = re.search(r"\\label\{([^}]*)\}", stmt)
            spans.append((m.start(), end, m.group(1), lab.group(1) if lab else f"unlabelled:{f.stem}:{text.count(chr(10), 0, m.start()) + 1}"))
        sects = [(m.start(), m.group(1)) for m in SECT.finditer(text)]
        for m in CODE_RE.finditer(text):
            p = m.start()
            host = next(((env, lab) for a, b, env, lab in spans if a <= p < b), ("", "none"))
            sec_pos = [s for s in sects if s[0] < p]
            section = ""
            if sec_pos:
                after = text[sec_pos[-1][0]:sec_pos[-1][0] + 600]
                sl = re.search(r"\\label\{([^}]*)\}", after)
                title = re.match(r"\\\w+\*?\{([^\n]*)", after).group(1)[:60]
                section = (nums.get(sl.group(1), "") if sl else "") + " " + title
            near = list(re.finditer(r"\\label\{([^}]*)\}", text[max(0, p - 4000):p]))
            loc = "statement" if host[1] != "none" else "prose"
            sent = ""
            if loc == "prose":
                st = max(text.rfind(". ", 0, p), text.rfind("\n\n", 0, p), text.rfind("\\\\", 0, p))
                sent = " ".join(text[st + 1:p + 40].split())[:120]
            rows.append([m.group(0), f.stem, text.count("\n", 0, p) + 1, host[1], host[0], section.strip(), loc,
                         near[-1].group(1) if near else "", sent, "yes" if m.group(0) in manifest else "no"])
    out = ROOT / "verification" / "CHECK_LOCATIONS.tsv"
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["check", "file", "line", "statement", "environment", "section", "location", "nearest_label_v101", "sentence", "in_manifest"])
        w.writerows(rows)
    print(f"{len(rows)} occurrences, {len({r[0] for r in rows})} distinct identifiers, "
          f"{sum(r[6] == 'statement' for r in rows)} in statements, {sum(r[6] == 'prose' for r in rows)} in prose, "
          f"{sum(r[9] == 'no' for r in rows)} not in the manifest")


if __name__ == "__main__":
    main()
