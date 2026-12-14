#!/usr/bin/env python3
"""latex_lemma_graph.py - shared LaTeX lemma and section dependency parser.

Reads a LaTeX source file and extracts:
  * sections and subsections (numbering, titles, labels),
  * theorem-like environments (theorem, proposition, lemma, ...), with
    their computed display numbers (shared counter, reset per section),
    labels, optional titles, line ranges, and enclosing section,
  * every \\label and its owner (an item, a section, or the preamble),
  * references (\\ref, \\eqref, \\autoref, \\cref, ...) between items,
  * citations (\\cite...) and whether bibliography keys are cited,
  * item-level and section-level dependency edges,
  * undefined references and duplicate labels.

Only the Python standard library is used.  The parser is deliberately
conservative: it reads what is written in the source and never guesses
mathematical meaning.

Usage:
  python latex_lemma_graph.py paper.tex
  python latex_lemma_graph.py paper.tex --json graph.json --mermaid graph.mmd --summary
  python latex_lemma_graph.py --selftest
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from dataclasses import dataclass, field, asdict
from typing import Dict, List, Optional, Tuple

ENV_TYPES = {
    "theorem": "Theorem",
    "proposition": "Proposition",
    "lemma": "Lemma",
    "corollary": "Corollary",
    "definition": "Definition",
    "conjecture": "Conjecture",
    "claim": "Claim",
    "remark": "Remark",
    "example": "Example",
    "problem": "Problem",
    "question": "Question",
    "assumption": "Assumption",
    "notation": "Notation",
    "slogan": "Slogan",
}

REF_RE = re.compile(r"\\(?:ref|eqref|pageref|autoref|cref|Cref|vref)\*?\{([^{}]*)\}")
CITE_RE = re.compile(r"\\cite[a-zA-Z]*\*?(?:\s*\[[^\]]*\])*\s*\{([^{}]*)\}")
LABEL_RE = re.compile(r"\\label\{([^{}]*)\}")
BIBITEM_RE = re.compile(r"\\bibitem(?:\[[^\]]*\])?\{([^{}]*)\}")


def strip_comments(text: str) -> str:
    """Remove LaTeX comments (unescaped %) but keep newlines and offsets."""
    out_lines = []
    for line in text.split("\n"):
        i = 0
        cut = len(line)
        while i < len(line):
            if line[i] == "%" and (i == 0 or line[i - 1] != "\\"):
                # count preceding backslashes (an odd number escapes the %)
                bs = 0
                j = i - 1
                while j >= 0 and line[j] == "\\":
                    bs += 1
                    j -= 1
                if bs % 2 == 0:
                    cut = i
                    break
            i += 1
        out_lines.append(line[:cut])
    return "\n".join(out_lines)


def find_group(text: str, start: int, open_ch: str = "{", close_ch: str = "}") -> Optional[Tuple[str, int]]:
    """Return (content, end_index) of a balanced group starting at or after start."""
    n = len(text)
    i = start
    while i < n and text[i] in " \t\r\n":
        i += 1
    if i >= n or text[i] != open_ch:
        return None
    depth = 0
    j = i
    while j < n:
        c = text[j]
        if c == "\\":
            j += 2
            continue
        if c == open_ch:
            depth += 1
        elif c == close_ch:
            depth -= 1
            if depth == 0:
                return text[i + 1:j], j + 1
        j += 1
    return None


def find_optional(text: str, start: int) -> Tuple[Optional[str], int]:
    """Return optional [..] argument at start (skipping whitespace), else (None, start)."""
    i = start
    n = len(text)
    while i < n and text[i] in " \t\r\n":
        i += 1
    if i < n and text[i] == "[":
        depth = 0
        j = i
        while j < n:
            if text[j] == "\\":
                j += 2
                continue
            if text[j] == "[":
                depth += 1
            elif text[j] == "]":
                depth -= 1
                if depth == 0:
                    return text[i + 1:j], j + 1
            j += 1
    return None, start


def find_env_end(text: str, env: str, start: int) -> Optional[Tuple[int, int]]:
    """Find the matching \\end{env} after start. Returns (content_end, after_end)."""
    pat_begin = re.compile(r"\\begin\{" + re.escape(env) + r"\}")
    pat_end = re.compile(r"\\end\{" + re.escape(env) + r"\}")
    depth = 1
    pos = start
    while True:
        mb = pat_begin.search(text, pos)
        me = pat_end.search(text, pos)
        if me is None:
            return None
        if mb is not None and mb.start() < me.start():
            depth += 1
            pos = mb.end()
        else:
            depth -= 1
            if depth == 0:
                return me.start(), me.end()
            pos = me.end()


def line_of(text: str, pos: int) -> int:
    return text.count("\n", 0, pos) + 1


@dataclass
class Section:
    key: str
    number: str
    title: str
    label: str
    level: int
    line: int
    parent: str = ""


@dataclass
class Item:
    key: str
    label: str
    kind: str
    number: str
    title: str
    section: str
    line_start: int
    line_end: int
    statement_refs: List[str] = field(default_factory=list)
    proof_refs: List[str] = field(default_factory=list)
    refs: List[str] = field(default_factory=list)
    cites: List[str] = field(default_factory=list)
    proved_in_lines: List[int] = field(default_factory=list)


def parse(text: str) -> Dict:
    clean = strip_comments(text)
    n = len(clean)
    lines = clean.split("\n")

    # ---- sections -----------------------------------------------------
    sec_re = re.compile(r"\\section\*?(?![a-zA-Z])")
    subsec_re = re.compile(r"\\subsection\*?(?![a-zA-Z])")
    appendix_pos = clean.find("\\appendix")
    has_appendix = appendix_pos >= 0

    raw_sections = []
    for m in sec_re.finditer(clean):
        # skip \section inside \newcommand etc. is not expected; require '{' after command
        rest = clean[m.end():m.end() + 80]
        opt, after_opt = find_optional(clean, m.end())
        grp = find_group(clean, after_opt, "{", "}")
        if grp is None:
            continue
        title = grp[0]
        end = grp[1]
        lab = ""
        lm = re.match(r"\s*\\label\{([^{}]*)\}", clean[end:end + 200])
        if lm:
            lab = lm.group(1)
        raw_sections.append({"pos": m.start(), "title": title, "label": lab, "starred": bool(re.match(r"\\section\*", clean[m.start():]))})

    sections: List[Section] = []
    sec_counter = 0
    app_counter = 0
    sec_by_pos: List[Tuple[int, Section]] = []
    for rs in raw_sections:
        is_star = rs["starred"]
        if is_star:
            num = ""
            key = rs["label"] or f"sec:starred:{len(sections) + 1}"
        elif has_appendix and rs["pos"] > appendix_pos:
            app_counter += 1
            num = chr(ord("A") + app_counter - 1)
            key = rs["label"] or f"sec:{num}"
        else:
            sec_counter += 1
            num = str(sec_counter)
            key = rs["label"] or f"sec:{num}"
        s = Section(key=key, number=num, title=rs["title"].strip(), label=rs["label"], level=1, line=line_of(clean, rs["pos"]))
        sections.append(s)
        sec_by_pos.append((rs["pos"], s))
    sec_by_pos.sort(key=lambda t: t[0])

    def section_at(pos: int) -> Optional[Section]:
        cur = None
        for p, s in sec_by_pos:
            if p <= pos:
                cur = s
            else:
                break
        return cur

    # ---- theorem-like environments -------------------------------------
    begin_re = re.compile(r"\\begin\{(" + "|".join(map(re.escape, ENV_TYPES)) + r")\}")
    raw_items = []
    for m in begin_re.finditer(clean):
        env = m.group(1)
        end_info = find_env_end(clean, env, m.end())
        if end_info is None:
            continue
        body_end, after_end = end_info
        title_opt, title_after = find_optional(clean, m.end())
        # label: first \label inside the body
        lm = LABEL_RE.search(clean, m.end(), body_end)
        label = lm.group(1) if lm else ""
        raw_items.append({
            "pos": m.start(), "env": env, "body_start": title_after if title_opt is not None else m.end(),
            "body_end": body_end, "end": after_end, "title": (title_opt or "").strip(), "label": label,
        })
    raw_items.sort(key=lambda r: r["pos"])

    # assign numbers: shared counter reset at each \section start
    items: List[Item] = []
    counters: Dict[str, int] = {}
    used_keys = set()
    for ri in raw_items:
        sec = section_at(ri["pos"])
        seckey = sec.key if sec else ""
        secnum = sec.number if sec else "0"
        counters[seckey] = counters.get(seckey, 0) + 1
        kind = ENV_TYPES[ri["env"]]
        number = f"{secnum}.{counters[seckey]}" if secnum else str(counters[seckey])
        key = ri["label"] or f"anon:{kind}:{len(items) + 1}"
        if key in used_keys:
            key = key + f"@L{line_of(clean, ri['pos'])}"
        used_keys.add(key)
        body = clean[ri["body_start"]:ri["body_end"]]
        refs = []
        for rm in REF_RE.finditer(body):
            for lab in rm.group(1).split(","):
                lab = lab.strip()
                if lab and lab not in refs:
                    refs.append(lab)
        cites = []
        for cm in CITE_RE.finditer(body):
            for ck in cm.group(1).split(","):
                ck = ck.strip()
                if ck and ck not in cites:
                    cites.append(ck)
        items.append(Item(
            key=key, label=ri["label"], kind=kind, number=number, title=ri["title"],
            section=seckey, line_start=line_of(clean, ri["pos"]), line_end=line_of(clean, ri["body_end"]),
            statement_refs=list(refs), refs=list(refs), cites=list(cites),
        ))

    # ---- labels and owners ---------------------------------------------
    label_owner: Dict[str, str] = {}
    duplicate_labels: List[str] = []
    all_labels = [(lm.group(1), lm.start()) for lm in LABEL_RE.finditer(clean)]

    # map raw item start position -> Item
    item_for_raw = {ri["pos"]: it for ri, it in zip(raw_items, items)}

    # section for any position incl. subsections (subsections share their parent section)
    for lab, pos in all_labels:
        owner_item = None
        for ri in raw_items:
            if ri["pos"] <= pos < ri["end"]:
                owner_item = item_for_raw[ri["pos"]]
                break
        owner_sec = section_at(pos)
        if owner_item is not None:
            owner = owner_item.key
            kind = "item"
        elif owner_sec is not None:
            owner = owner_sec.key
            kind = "section"
        else:
            owner = "preamble"
            kind = "preamble"
        if lab in label_owner and label_owner[lab] != owner:
            duplicate_labels.append(lab)
        elif lab in label_owner:
            duplicate_labels.append(lab)
        label_owner[lab] = owner

    # ---- proofs: attach proof references to the proved item(s) ---------
    item_by_key = {it.key: it for it in items}
    for pm in re.finditer(r"\\begin\{proof\}", clean):
        end_info = find_env_end(clean, "proof", pm.end())
        if end_info is None:
            continue
        body_end, after_end = end_info
        opt, opt_end = find_optional(clean, pm.end())
        body_start = opt_end if opt is not None else pm.end()
        targets: List[Item] = []
        if opt:
            for rm in REF_RE.finditer(opt):
                for lab in rm.group(1).split(","):
                    own = label_owner.get(lab.strip())
                    if own in item_by_key and item_by_key[own] not in targets:
                        targets.append(item_by_key[own])
        if not targets:
            # nearest preceding item in the same section
            before = [ri for ri in raw_items if ri["end"] <= pm.start()]
            if before:
                tgt_item = item_for_raw[before[-1]["pos"]]
                if not targets or tgt_item not in targets:
                    targets = [tgt_item]
        body = clean[body_start:body_end]
        prefs, pcites = [], []
        for rm in REF_RE.finditer(body):
            for lab in rm.group(1).split(","):
                lab = lab.strip()
                if lab and lab not in prefs:
                    prefs.append(lab)
        for cm in CITE_RE.finditer(body):
            for ck in cm.group(1).split(","):
                ck = ck.strip()
                if ck and ck not in pcites:
                    pcites.append(ck)
        for tgt_item in targets:
            for lab in prefs:
                if lab not in tgt_item.proof_refs:
                    tgt_item.proof_refs.append(lab)
                if lab not in tgt_item.refs:
                    tgt_item.refs.append(lab)
            for ck in pcites:
                if ck not in tgt_item.cites:
                    tgt_item.cites.append(ck)
            ln = line_of(clean, pm.start())
            if ln not in tgt_item.proved_in_lines:
                tgt_item.proved_in_lines.append(ln)

    # ---- edges -----------------------------------------------------------
    section_by_key = {s.key: s for s in sections}
    owner_kind = {}
    for it in items:
        owner_kind[it.key] = "item"
    for s in sections:
        owner_kind[s.key] = "section"
    # references written outside any item belong to the enclosing section
    item_spans = [(ri["pos"], ri["end"]) for ri in raw_items]

    def in_item(pos: int) -> bool:
        for a, b in item_spans:
            if a <= pos < b:
                return True
        return False

    sec_refs_extra: Dict[str, List[str]] = {s.key: [] for s in sections}
    sec_cites_extra: Dict[str, List[str]] = {s.key: [] for s in sections}
    for rm in REF_RE.finditer(clean):
        if in_item(rm.start()):
            continue
        sec = section_at(rm.start())
        if sec is None:
            continue
        for lab in rm.group(1).split(","):
            lab = lab.strip()
            if lab and lab not in sec_refs_extra[sec.key]:
                sec_refs_extra[sec.key].append(lab)
    for cm in CITE_RE.finditer(clean):
        if in_item(cm.start()):
            continue
        sec = section_at(cm.start())
        if sec is None:
            continue
        for ck in cm.group(1).split(","):
            ck = ck.strip()
            if ck and ck not in sec_cites_extra[sec.key]:
                sec_cites_extra[sec.key].append(ck)

    edges = []
    undefined = []
    for it in items:
        for lab in it.refs:
            tgt = label_owner.get(lab)
            if tgt is None:
                undefined.append({"from": it.key, "ref": lab})
                continue
            if tgt != it.key:
                edges.append({"from": it.key, "to": tgt, "via": lab})
    for sec in sections:
        for lab in sec_refs_extra[sec.key]:
            tgt = label_owner.get(lab)
            if tgt is None:
                undefined.append({"from": sec.key, "ref": lab})
                continue
            if tgt != sec.key:
                edges.append({"from": sec.key, "to": tgt, "via": lab})

    # section-level graph: project item edges to sections
    sec_edges = set()
    for e in edges:
        a = item_by_key[e["from"]].section if e["from"] in item_by_key else e["from"]
        if e["to"] in item_by_key:
            b = item_by_key[e["to"]].section
        elif e["to"] in section_by_key:
            b = e["to"]
        else:
            continue
        if a and b and a != b:
            sec_edges.add((a, b))

    # ---- bibliography ----------------------------------------------------
    bib_keys = BIBITEM_RE.findall(clean) if "\\bibitem" in clean else []
    bib_keys += re.findall(r"\\bibentry\{([^{}]*)\}", clean)
    cited = []
    for it in items:
        for c in it.cites:
            if c not in cited:
                cited.append(c)
    for sec in sections:
        for c in sec_cites_extra[sec.key]:
            if c not in cited:
                cited.append(c)
    uncited = [k for k in bib_keys if k not in cited]
    missing_bib = [k for k in cited if bib_keys and k not in bib_keys]

    # reverse dependencies
    dependents: Dict[str, List[str]] = {}
    for e in edges:
        dependents.setdefault(e["to"], [])
        if e["from"] not in dependents[e["to"]]:
            dependents[e["to"]].append(e["from"])

    out = {
        "metadata": {
            "lines": len(lines), "characters": len(text),
            "sections": len(sections), "items": len(items),
            "references": len(REF_RE.findall(clean)), "citations": len(CITE_RE.findall(clean)),
            "has_appendix": has_appendix,
        },
        "sections": [asdict(s) for s in sections],
        "items": [asdict(it) for it in items],
        "label_owner": label_owner,
        "item_edges": edges,
        "section_edges": [{"from": a, "to": b} for a, b in sorted(sec_edges)],
        "dependents": {k: v for k, v in dependents.items() if k in item_by_key or k in section_by_key},
        "undefined_refs": undefined,
        "duplicate_labels": sorted(set(duplicate_labels)),
        "bibliography_keys": bib_keys,
        "uncited_bibliography_keys": uncited,
        "cited_keys_without_bibitem": missing_bib,
    }
    return out


def summary_lines(g: Dict) -> List[str]:
    sec_by_key = {s["key"]: s for s in g["sections"]}
    item_by_key = {it["key"]: it for it in g["items"]}
    out = []
    out.append(f"Sections: {g['metadata']['sections']}  Items: {g['metadata']['items']}  "
               f"Refs: {g['metadata']['references']}  Citations: {g['metadata']['citations']}")
    out.append("")
    out.append("SECTION ITEMS (number | label | section | outgoing item refs)")
    for it in g["items"]:
        outs = []
        for e in g["item_edges"]:
            if e["from"] == it["key"]:
                tgt = item_by_key.get(e["to"])
                outs.append(f"{tgt['number']} ({e['via']})" if tgt else f"{e['to']} ({e['via']})")
        out.append(f"{it['kind']} {it['number']} | {it['label'] or '-'} | {it['section']} | {'; '.join(outs) or '-'}")
    out.append("")
    out.append("SECTION EDGES")
    for e in g["section_edges"]:
        a = sec_by_key.get(e["from"], {}).get("number", e["from"])
        b = sec_by_key.get(e["to"], {}).get("number", e["to"])
        out.append(f"  {a} -> {b}")
    if g["undefined_refs"]:
        out.append("")
        out.append(f"UNDEFINED REFS: {len(g['undefined_refs'])}")
        for u in g["undefined_refs"][:20]:
            out.append(f"  {u['from']} -> {u['ref']}")
    if g["duplicate_labels"]:
        out.append(f"DUPLICATE LABELS: {g['duplicate_labels']}")
    out.append("")
    out.append(f"Bibliography keys: {len(g['bibliography_keys'])}; cited: {len(g['bibliography_keys']) - len(g['uncited_bibliography_keys'])}")
    if g["uncited_bibliography_keys"]:
        out.append("Uncited bibliography keys: " + ", ".join(g["uncited_bibliography_keys"]))
    if g["cited_keys_without_bibitem"]:
        out.append("Cited keys missing from bibliography: " + ", ".join(g["cited_keys_without_bibitem"]))
    return out


def mermaid_text(g: Dict) -> str:
    item_by_key = {it["key"]: it for it in g["items"]}
    lines = ["flowchart TD"]
    ids = {}
    for i, it in enumerate(g["items"]):
        nid = f"N{i}"
        ids[it["key"]] = nid
        label = f"{it['kind']} {it['number']}"
        if it["label"]:
            label += f"<br/>{it['label']}"
        lines.append(f'  {nid}["{label}"]')
    for e in g["item_edges"]:
        if e["from"] in ids and e["to"] in ids:
            lines.append(f"  {ids[e['from']]} --> {ids[e['to']]}")
    return "\n".join(lines) + "\n"


SELFTEST_TEX = r"""
\section{Alpha}\label{sec:a}
\noindent Text citing \cite{k1}. See Lemma~\ref{lem:one}.
\begin{lemma}[First]\label{lem:one}
Hypothesis. \label{eq:one}
\end{lemma}
\begin{proof} Uses \eqref{eq:one} and \ref{prop:two}. \end{proof}
\section{Beta}\label{sec:b}
\begin{proposition}\label{prop:two}
By Lemma~\ref{lem:one} and Section~\ref{sec:a}.
\end{proposition}
\appendix
\section{Extra}\label{app:x}
\begin{theorem}\label{thm:x} Uses \ref{prop:two}. \end{theorem}
\begin{thebibliography}{9}
\bibitem{k1} A. Author, 2020.
\bibitem{k2} B. Author, 2021.
\end{thebibliography}
"""


def selftest() -> int:
    g = parse(SELFTEST_TEX)
    items = {it["label"]: it for it in g["items"]}
    assert len(g["sections"]) == 3, g["sections"]
    assert items["lem:one"]["number"] == "1.1", items["lem:one"]
    assert items["prop:two"]["number"] == "2.1", items["prop:two"]
    assert items["thm:x"]["number"] == "A.1", items["thm:x"]
    assert items["lem:one"]["statement_refs"] == []
    assert "prop:two" in items["lem:one"]["proof_refs"]
    assert set(items["prop:two"]["refs"]) == {"lem:one", "sec:a"}
    assert g["label_owner"]["eq:one"] == "lem:one"
    assert g["label_owner"]["sec:a"] == "sec:a"
    assert g["uncited_bibliography_keys"] == ["k2"]
    assert g["bibliography_keys"] == ["k1", "k2"]
    assert any(e["from"] == "prop:two" and e["to"] == "lem:one" for e in g["item_edges"])
    print("selftest: PASS (3 sections, A.1 numbering, item refs, equation owner, citations)")
    return 0


def main(argv: List[str]) -> int:
    ap = argparse.ArgumentParser(description="LaTeX lemma and section dependency parser")
    ap.add_argument("tex", nargs="?", help="LaTeX source file")
    ap.add_argument("--json", help="write full graph as JSON")
    ap.add_argument("--mermaid", help="write Mermaid flowchart of item dependencies")
    ap.add_argument("--summary", action="store_true", help="print a text summary")
    ap.add_argument("--selftest", action="store_true", help="run built-in self test")
    args = ap.parse_args(argv)
    if args.selftest:
        return selftest()
    if not args.tex:
        ap.error("provide a .tex file or --selftest")
    with open(args.tex, "r", encoding="utf-8") as fh:
        text = fh.read()
    g = parse(text)
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump(g, fh, indent=2, ensure_ascii=False)
    if args.mermaid:
        with open(args.mermaid, "w", encoding="utf-8") as fh:
            fh.write(mermaid_text(g))
    if args.summary or not (args.json or args.mermaid):
        print("\n".join(summary_lines(g)))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
