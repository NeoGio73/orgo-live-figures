"""Replace the Claisen and cis-3,4-dimethylcyclobutene IRC paths in PERI30_OUT with the complete reruns made on the Z8
(ORCA 6.1.1, B3LYP-D3(BJ)/6-31G*, MaxIter 500, both directions converged; orca/ch30_irc_z8). Each rerun also optimized both
path ends (Opt + Freq, no imaginary frequency); their energies are stored as irc_ends.
Run: PERI30_OUT=dir python3 irc_z8_import.py
"""
import gzip, json, os, re
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.environ.get("PERI30_OUT", os.path.join(HERE, "peri30_data"))
Z8 = os.path.join(HERE, "orca", "ch30_irc_z8")
def frames(p):
    L = open(p).read().splitlines(); fr = []; i = 0
    while i < len(L):
        if not L[i].strip(): i += 1; continue
        n = int(L[i]); e = float(re.search(r"E\s+(-?\d+\.\d+)", L[i + 1]).group(1))
        fr.append((e, [[round(float(v), 4) for v in l.split()[1:4]] for l in L[i + 2:i + 2 + n]])); i += 2 + n
    return fr
for k in ("claisen", "dmcb_conrot"):
    t = gzip.open(os.path.join(Z8, k + "_irc.out.gz"), "rt", errors="ignore").read()
    assert t.count("THE IRC HAS CONVERGED") == 2 and "ORCA TERMINATED NORMALLY" in t, k
    jobs = re.split(r"\${10,}\s+JOB NUMBER\s+\d+\s+\${10,}", t)[1:]
    ends = []
    for j in jobs[1:]:
        assert "***imaginary mode***" not in j, k
        ends.append(float(re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", j)[-1]))
    fr = frames(os.path.join(Z8, k + "_irc_IRC_Full_trj.xyz"))
    p = os.path.join(OUT, k + ".json"); d = json.load(open(p))
    d["irc"] = {"e": [e for e, _ in fr], "xyz": [x for _, x in fr], "source": "Z8 rerun, both directions converged"}
    d["irc_ends_opt"] = {"forward": ends[0], "backward": ends[1]}
    json.dump(d, open(p, "w")); print(k, len(fr), "points; optimized ends", ends)
