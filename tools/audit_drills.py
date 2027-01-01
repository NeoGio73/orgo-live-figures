"""Audit of the practice-problem banks on every section page (the "Practice" drills that tools/learn_tools.js makes).

For each reaction chooser (S.rx) the page draws a case, asks "<q> <drill or label>, <cond>." and offers the case's
product name against other cases' product names (and the case's `alt` list). This rebuilds every such question from
structures.json and flags:
  answer-in-question   the right answer's name appears in the question
  reagent-repeated     no `drill` text, and a reagent named in the label is named again in the conditions
  empty-conditions     the conditions are blank and the question names no reagent
  partial-answer       the case has products drawn as molecules and products given only as words; the words are
                       dropped from the answer, so a partial answer is marked right
  reactant-unnamed     no reactant's name appears in the question
  same-question        two cases ask the identical question but have different answers (one is offered as a
                       distractor to the other)
  label-detail-dropped a comma part of the label that the question drops is not in the conditions either
  vague-answer         the right answer's name is generic ("the product", "a mixture"...)
  alt-is-answer        an `alt` distractor is the right answer itself
For S.bank questions ([q, options, answer index, why]):
  bank-index, bank-duplicate-option, bank-answer-in-question
Run: python3 tools/audit_drills.py [chNN ...]     (prints one line per flag; exit status 1 if any)
"""
import glob, json, os, re, sys
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TAG = re.compile(r"<[^>]+>")
def norm(s): return re.sub(r"\s+", " ", TAG.sub("", str(s))).strip().lower()
# words beside drawn products that are only a separator or a small by-product: dropping them leaves a complete answer
BYPRODUCT = re.compile(r"^(\+|\(two\)|\([^()]*\d+%\)|(\+\s*)?(\d\s*)?(H₂O|HBr|HCl|HI|Br⁻|I−|Cl⁻|NaCl|NaI|NaBr|NH₃|NH₄⁺|NH₄Cl|CO₂|SO₂|N₂|EtOH|CHI₃ \(iodoform\)|HS–CoA|S-adenosylhomocysteine|ethylene)(\s*\+\s*(\d\s*)?(H₂O|HCl|EtOH|H₂O))*)$")
VAGUE = re.compile(r"^(a|an|the)\b|\bproduct\b|\bmixture\b|\bcompound\b")


def nm(c):   # mirrors nm() in tools/learn_tools.js: an `answer` text, else the drawn products' names, else the words; percentages dropped
    if c.get("answer"): s = c["answer"]
    else:
        m = [p for p in c["prods"] if not isinstance(p, str)]
        s = " + ".join(p["name"] for p in m) if m else " ".join(c["prods"])
    return re.sub(r"\s*\([^()]*\d\s*%[^()]*\)", "", s)


def drill_stem(label, cond):   # mirrors drillStem() in tools/learn_tools.js
    cn = norm(cond)
    def said(x):
        w = re.sub(r"^(then|with|by)\s+", "", norm(x)).strip(); return not w or w in cn
    segs, depth, cur, l = [], 0, "", str(label).split("→")[0].strip(); k = 0
    while k < len(l):
        ch = l[k]; depth += 1 if ch == "(" else -1 if ch == ")" else 0
        if not depth and l[k:k + 2] == ", ": segs.append(cur); cur = ""; k += 2; continue
        cur += ch; k += 1
    segs.append(cur)
    segs = [x for i, x in enumerate(segs) if i == 0 or not said(x)]
    out = []
    for si, seg in enumerate(segs):
        parts = [re.sub(r"\s*\(([^()]*)\)\s*$", lambda m: "" if said(m.group(1)) else m.group(0), p) for p in seg.split(" + ")]
        out.append(" + ".join(p for i, p in enumerate(parts) if (si == 0 and i == 0) or not said(p)))
    return ", ".join(x for x in out if x.strip())


def audit(path):
    S = json.load(open(path)); page = os.path.relpath(os.path.dirname(os.path.dirname(path)), R); out = []
    for rid, d in (S.get("rx") or {}).items():
        qs = {}
        for i, c in enumerate(d["cases"]):
            where = f"{page} rx:{rid} case {i} ({TAG.sub('', c.get('label', ''))[:60]})"
            cond = c.get("cond", ""); stem = c.get("drill") or drill_stem(c.get("label", ""), cond)
            q = norm(f"{stem}, {cond}"); right = norm(nm(c))
            if right and re.search(r"(?<![\w-])" + re.escape(right) + r"(?![\w-])", q): out.append(("answer-in-question", where, right))
            if not norm(cond).strip(" ,.;") and " + " not in stem and not c.get("drill"): out.append(("empty-conditions", where, "no reagent named"))
            if norm(cond) and any(norm(x) and norm(x) in norm(cond) for x in stem.split(" + ")[1:]):
                out.append(("reagent-repeated", where, stem))
            words = [p for p in c["prods"] if isinstance(p, str)]
            if words and any(not isinstance(p, str) for p in c["prods"]):
                left = [w for w in words if not BYPRODUCT.match(TAG.sub("", w).strip())] if not c.get("answer") else []
                if left: out.append(("partial-answer", where, "words dropped: " + "; ".join(left)[:80]))
            names = [re.sub(r"^(the|a|an) ", "", norm(r["name"]).split(",")[0].split(" (")[0]) for r in c.get("react", []) if not isinstance(r, str)]
            if names and not any(n in q for n in names): out.append(("reactant-unnamed", where, "reactants: " + "; ".join(names)[:80]))
            if VAGUE.search(right) and not c.get("class_answer"): out.append(("vague-answer", where, right))   # class_answer: the lesson is the class (imine or enamine)
            if any(norm(a) == right for a in c.get("alt", [])): out.append(("alt-is-answer", where, right))
            qs.setdefault(q, set()).add(right)
        for q, rights in qs.items():
            if len(rights) > 1: out.append(("same-question", f"{page} rx:{rid}", f"'{q[:70]}' → " + " | ".join(sorted(rights))[:120]))
    for kind, items in (S.get("bank") or {}).items():
        for j, x in enumerate(items):
            where = f"{page} bank:{kind} #{j}"
            q, opts, a = x[0], x[1], x[2]
            if not (0 <= a < len(opts)): out.append(("bank-index", where, f"answer {a} of {len(opts)}")); continue
            no = [norm(o) for o in opts]
            if len(set(no)) < len(no): out.append(("bank-duplicate-option", where, " | ".join(no)[:100]))
            listed = sum(1 for o in no if len(o) > 2 and o in norm(q))   # a "which of these" stem lists its options
            if len(no[a]) > 3 and no[a] in norm(q) and listed < 2: out.append(("bank-answer-in-question", where, no[a][:80]))
    return out


if __name__ == "__main__":
    chs = sys.argv[1:] or ["ch*"]
    flags = []
    for ch in chs:
        for p in sorted(glob.glob(os.path.join(R, ch, "learn-*", "source", "structures.json"))): flags += audit(p)
    for f in flags: print(f"{f[0]:24s} {f[1]}  {f[2]}")
    from collections import Counter
    print("\n", dict(Counter(f[0] for f in flags)), len(flags), "flags", file=sys.stderr)
    sys.exit(1 if flags else 0)
