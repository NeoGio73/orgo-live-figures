"""Computed values for the Chapter 12 mass spectrometry page.

Isotope data: masses from AME/IUPAC; abundances as used in the textbook where it gives them
(13C 1.10 %, 2H 0.015 %, 79Br 50.7 %, 81Br 49.3 %) and IUPAC representative values otherwise.
Writes isotopes.json for the page's calculator and prints the values quoted in the text.
"""
import json, re, math
ISO = {  # element: [(mass number offset from the lightest, exact mass, abundance fraction), ...]
 "H":  [(0, 1.007825, 0.99985), (1, 2.014102, 0.00015)],
 "C":  [(0, 12.000000, 0.9890), (1, 13.003355, 0.0110)],
 "N":  [(0, 14.003074, 0.99632), (1, 15.000109, 0.00368)],
 "O":  [(0, 15.994915, 0.99757), (1, 16.999132, 0.00038), (2, 17.999160, 0.00205)],
 "F":  [(0, 18.998403, 1.0)],
 "Si": [(0, 27.976927, 0.92223), (1, 28.976495, 0.04685), (2, 29.973770, 0.03092)],
 "P":  [(0, 30.973762, 1.0)],
 "S":  [(0, 31.972071, 0.9499), (1, 32.971459, 0.0075), (2, 33.967867, 0.0425)],
 "Cl": [(0, 34.968853, 0.7576), (2, 36.965903, 0.2424)],
 "Br": [(0, 78.918338, 0.507), (2, 80.916291, 0.493)],
 "I":  [(0, 126.904473, 1.0)],
}
NOMINAL = {"H": 1, "C": 12, "N": 14, "O": 16, "F": 19, "Si": 28, "P": 31, "S": 32, "Cl": 35, "Br": 79, "I": 127}
def parse(f):
    c = {}
    for e, n in re.findall(r"([A-Z][a-z]?)(\d*)", f): c[e] = c.get(e, 0) + (int(n) if n else 1)
    return c
def pattern(f, upto=6):
    dist = [1.0]
    for e, n in parse(f).items():
        for _ in range(n):
            new = [0.0] * (len(dist) + 2)
            for i, p in enumerate(dist):
                for off, _, ab in ISO[e]: new[i + off] += p * ab
            dist = new
    dist = dist[:upto]; top = dist[0]
    return [round(x / top * 100, 1) for x in dist]
def exact(f): return sum(ISO[e][0][1] * n for e, n in parse(f).items())
def nominal(f): return sum(NOMINAL[e] * n for e, n in parse(f).items())
for f in ["C5H12", "C4H8O", "C3H8", "C6H14", "C6H12", "C6H10", "C2H5Cl", "C6H13Br", "C8H14", "C7H10O", "C6H6O2", "C6H10N2", "C19H28O2", "C6H15N", "C10H12O", "C6H14O", "C7H14", "CH2Cl2", "CH2Br2"]:
    print(f"{f:9s} nominal {nominal(f):4d}  exact {exact(f):.4f}  pattern M..M+4 {pattern(f,5)}")
# magnetic sector: B = sqrt(2 m V / q) / r
V, R, u, e = 3000.0, 0.30, 1.66054e-27, 1.602177e-19
for m in [15, 29, 44, 57, 86, 105, 148, 166]:
    print(f"m/z {m:4d}: B = {math.sqrt(2*m*u*V/e)/R:.4f} T")
json.dump({"iso": ISO, "nominal": NOMINAL, "V": V, "R": R, "u": u, "e": e}, open("isotopes.json", "w"))
