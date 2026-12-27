"""Helpers for the export.py scripts of figures built on tools/figure_generic.template.html.

A figure's data is window.FIG_DATA = {title, where, caption, credit, how, views: [...]}.
Each view: {id, tab, sub, title, text, kind: "3d" or "plot", aliases?: {alias: mol key},
  table?: {caption, head: [html], rows: [[html]]},
  3d:   mols: [keys], scale: {neg, pos, note}, colors: {key: [offset_au, range_au]}
  plot: variants: [{label, svg, text?, table?}] (one or more; tabs appear when more than one)}
3D views' molecules go to data/<view id>.js as window.FIG_MOLS[view id] = {key: {...}}.
"""
import base64, json, os
import numpy as np

HART = 2625.4996


def unpack(s, dt): return np.frombuffer(base64.b64decode(s), dtype=dt)
def b64(a): return base64.b64encode(np.ascontiguousarray(a).tobytes()).decode()


def load_dir(d):
    M = {}
    for f in sorted(os.listdir(d)):
        if not f.endswith(".json"): continue
        x = json.load(open(os.path.join(d, f)))
        if "key" not in x: continue   # side files such as a check's summary
        if "verts" in x:
            x["_v"] = unpack(x["verts"], "<f4").reshape(-1, 3); x["_f"] = unpack(x["faces"], "<u4").reshape(-1, 3); x["_e"] = unpack(x["esp"], "<f4")
        M[x["key"]] = x
    return M


def surf(d):
    R = max(8.0, float(np.ceil(np.abs(d["_v"]).max() + 0.01)))   # long molecules store their surface over a larger range
    p = np.clip(np.round(d["_v"] * 32767 / R), -32767, 32767).astype("<i2")
    w = 2 if len(d["_v"]) < 65536 else 4
    e = np.clip(np.round(d["_e"] * 40000), -32767, 32767).astype("<i2")
    out = {"p": b64(p), "i": b64(d["_f"].astype("<u2" if w == 2 else "<u4")), "w": w, "esp": b64(e)}
    if R > 8: out["r"] = R
    return out


def r0(x): return int(np.sign(x) * np.floor(abs(x) + 0.5))
def kj(x):
    n = r0(x)
    return f"{'−' if n < 0 else '+' if n > 0 else ''}{abs(n)} kJ/mol"
def sgn(x, nd=2):
    return f"{x:+.{nd}f}".replace("-", "−")


def share_note(keys):
    return "" if len(keys) < 2 else "Both molecules in this view share this color scale." if len(keys) == 2 else f"All {len(keys)} molecules in this view share this color scale."


def shared_scale(M, keys):
    allv = np.concatenate([M[k]["_e"] for k in keys])
    R = float(max(-np.percentile(allv, 2), np.percentile(allv, 98)))
    return {k: [0.0, round(R, 4)] for k in keys}, {"neg": f"−{r0(R * HART)} kJ/mol, electron-rich", "pos": f"electron-poor, +{r0(R * HART)} kJ/mol",
            "note": share_note(keys)}


def range_scale(allv, rich="more electron-rich", poor="less electron-rich"):
    """A color scale for ions, whose surfaces are one sign all over: white is the middle of the surfaces' range and the
    two ends are its 2nd and 98th percentiles, so both labeled ends are potentials the surfaces reach. Returns
    ([offset, range] in au for the viewer, {"neg", "pos"} labels, (lo, hi) in kJ/mol)."""
    lo, hi = float(np.percentile(allv, 2)), float(np.percentile(allv, 98))
    c, R = (lo + hi) / 2, (hi - lo) / 2
    return [round(c, 5), round(R, 4)], {"neg": f"{kj(lo * HART)}, {rich}", "pos": f"{poor}, {kj(hi * HART)}"}, (lo * HART, hi * HART)


def own_relative(M, key):
    e = M[key]["_e"]; med = float(np.median(e)); R = float(np.percentile(np.abs(e - med), 98))
    return [round(med, 5), round(R, 4)]


def mol_entry(d, name):
    return {"name": name, "charge": d["charge"], "atoms": d["atoms"], "bonds": [[i, j] for i, j, r in d["bonds"]],
            "esp_min_au": d.get("esp_min_au"), "esp_max_au": d.get("esp_max_au"), "surface": surf(d)}


def bond(d, i, j):
    for a, b, r in d["bonds"]:
        if {a, b} == {i, j}: return r
    X = np.array([x["xyz"] for x in d["atoms"]]); return float(np.linalg.norm(X[i] - X[j]))


def angle(d, i, j, k):
    X = np.array([x["xyz"] for x in d["atoms"]]); a, b = X[i] - X[j], X[k] - X[j]
    return float(np.degrees(np.arccos(a @ b / np.linalg.norm(a) / np.linalg.norm(b))))


def write(out_dir, index, mols_by_view):
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "index.js"), "w") as f:
        f.write("window.FIG_DATA=" + json.dumps(index, ensure_ascii=False, separators=(",", ":")) + ";\n")
    for vid, mols in mols_by_view.items():
        p = os.path.join(out_dir, vid + ".js")
        with open(p, "w") as f:
            f.write("(window.FIG_MOLS=window.FIG_MOLS||{})[" + json.dumps(vid) + "]=" + json.dumps(mols, ensure_ascii=False, separators=(",", ":")) + ";\n")
        print("wrote", vid, round(os.path.getsize(p) / 1024), "KB")


def records(M, d):
    os.makedirs(d, exist_ok=True)
    for k, x in M.items():
        json.dump({a: v for a, v in x.items() if not a.startswith("_") and a not in ("verts", "faces", "esp")}, open(os.path.join(d, k + ".json"), "w"), indent=0)


# ---------------- SVG plots (built here, so the page only shows them) ----------------
def tk(v): return f"{v:g}".replace("-", "−")      # tick label with a true minus
def esc(s): return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def scatter(points, xlab, ylab, xr, yr, line=None, legend=None, W=640, H=470, xstep=1, ystep=None, note=None, signed=True):
    """points: [{x, y, label, color, open?, dx, dy, anchor}]; line: [[x0, y0], [x1, y1], label]. signed=False: plain y tick labels (no + sign), e.g. for wavenumbers."""
    L, R, T, B = 74, 620, 26, 410
    X = lambda x: L + (x - xr[0]) / (xr[1] - xr[0]) * (R - L)
    Y = lambda y: B - (y - yr[0]) / (yr[1] - yr[0]) * (B - T)
    ystep = ystep or 20
    s = [f'<rect x="{L}" y="{T}" width="{R - L}" height="{B - T}" fill="none" stroke="currentColor" opacity=".25"/>']
    y = np.ceil(yr[0] / ystep) * ystep
    while y <= yr[1] + 1e-9:
        lab = (("−" if y < 0 else "+" if y > 0 else "") + f"{abs(y):g}") if signed else ("0" if y == 0 else f"{y:g}".replace("-", "−"))
        s.append(f'<line x1="{L}" x2="{R}" y1="{Y(y):.1f}" y2="{Y(y):.1f}" stroke="currentColor" opacity="{0.35 if y == 0 else 0.08}"/><text x="{L - 6}" y="{Y(y) + 4:.1f}" text-anchor="end" class="muted">{lab}</text>')
        y += ystep
    x = np.ceil(xr[0] / xstep) * xstep
    while x <= xr[1] + 1e-9:
        s.append(f'<line x1="{X(x):.1f}" x2="{X(x):.1f}" y1="{B}" y2="{B + 5}" stroke="currentColor" opacity=".4"/><text x="{X(x):.1f}" y="{B + 19}" text-anchor="middle" class="muted">{tk(x + 0.0)}</text>')
        x += xstep
    s.append(f'<text x="{(L + R) / 2}" y="{B + 42}" text-anchor="middle">{xlab}</text>')
    s.append(f'<text transform="translate(16 {(T + B) / 2}) rotate(-90)" text-anchor="middle">{ylab}</text>')
    if line:
        (x0, y0), (x1, y1), lab = line
        s.append(f'<line x1="{X(x0):.1f}" y1="{Y(y0):.1f}" x2="{X(x1):.1f}" y2="{Y(y1):.1f}" stroke="currentColor" stroke-dasharray="5 4" opacity=".45"/>')
        if lab: s.append(f'<text x="{R - 6}" y="{T + 14}" text-anchor="end" class="muted">{lab}</text>')
    if legend:
        for i, (lab, col, opn) in enumerate(legend):
            cy = T + 16 + i * 18
            s.append(f'<circle cx="{L + 15}" cy="{cy - 4}" r="5" fill="{"var(--panel)" if opn else col}" stroke="{col}" stroke-width="2"/><text x="{L + 25}" y="{cy}" class="muted">{lab}</text>')
    for p in points:
        cx, cy = X(p["x"]), Y(p["y"])
        s.append(f'<g><title>{esc(p.get("title", p["label"]))}</title><circle cx="{cx:.1f}" cy="{cy:.1f}" r="7" fill="{"var(--panel)" if p.get("open") else p["color"]}" stroke="{p["color"]}" stroke-width="2"/>'
                 f'<text x="{cx + p.get("dx", 9):.1f}" y="{cy + p.get("dy", -9):.1f}" text-anchor="{p.get("anchor", "start")}">{p["label"]}</text></g>')
    return f'<svg viewBox="0 0 {W} {H}" role="img" style="color:var(--ink)">' + "".join(s) + "</svg>"


def curves(series, xlab, ylab, xr, yr, xstep=60, ystep=5, notes=None, W=640, H=470):
    """Energy-profile style plot. series: [{xs, ys, color, dash?, label, dots?: [[x, y], ...]}]; notes: [[x, y, text, anchor]]
    (text placed at the data point x, y, offset upward). Plain (unsigned) tick labels."""
    L, R, T, B = 74, 620, 26, 410
    X = lambda x: L + (x - xr[0]) / (xr[1] - xr[0]) * (R - L)
    Y = lambda y: B - (y - yr[0]) / (yr[1] - yr[0]) * (B - T)
    s = [f'<rect x="{L}" y="{T}" width="{R - L}" height="{B - T}" fill="none" stroke="currentColor" opacity=".25"/>']
    y = np.ceil(yr[0] / ystep) * ystep
    while y <= yr[1] + 1e-9:
        s.append(f'<line x1="{L}" x2="{R}" y1="{Y(y):.1f}" y2="{Y(y):.1f}" stroke="currentColor" opacity="{0.35 if y == 0 else 0.08}"/><text x="{L - 6}" y="{Y(y) + 4:.1f}" text-anchor="end" class="muted">{tk(y)}</text>')
        y += ystep
    x = np.ceil(xr[0] / xstep) * xstep
    while x <= xr[1] + 1e-9:
        s.append(f'<line x1="{X(x):.1f}" x2="{X(x):.1f}" y1="{B}" y2="{B + 5}" stroke="currentColor" opacity=".4"/><text x="{X(x):.1f}" y="{B + 19}" text-anchor="middle" class="muted">{tk(x + 0.0)}</text>')
        x += xstep
    s.append(f'<text x="{(L + R) / 2}" y="{B + 42}" text-anchor="middle">{xlab}</text>')
    s.append(f'<text transform="translate(16 {(T + B) / 2}) rotate(-90)" text-anchor="middle">{ylab}</text>')
    for i, c in enumerate(series):
        pts = " ".join(f"{X(a):.1f},{Y(b):.1f}" for a, b in zip(c["xs"], c["ys"]))
        dash = f' stroke-dasharray="{c["dash"]}"' if c.get("dash") else ""
        s.append(f'<polyline points="{pts}" fill="none" stroke="{c["color"]}" stroke-width="2.5"{dash}/>')
        for a, b in c.get("dots", []):
            s.append(f'<circle cx="{X(a):.1f}" cy="{Y(b):.1f}" r="4" fill="{c["color"]}"><title>{a:g}°: {b:.1f} kJ/mol</title></circle>')
        cy = T + 16 + i * 18
        s.append(f'<line x1="{L + 10}" x2="{L + 32}" y1="{cy - 4}" y2="{cy - 4}" stroke="{c["color"]}" stroke-width="2.5"{dash}/><text x="{L + 38}" y="{cy}" class="muted">{c["label"]}</text>')
    for x0, y0, t, anc in (notes or []):
        s.append(f'<text x="{X(x0):.1f}" y="{Y(y0) - 10:.1f}" text-anchor="{anc}">{t}</text>')
    return f'<svg viewBox="0 0 {W} {H}" role="img" style="color:var(--ink)">' + "".join(s) + "</svg>"


def hbars(rows, xlab, xr, W=640, rowh=40, note=None, L=210, xstep=None, signed=True):
    """rows: [(label, value, color, value_text)] drawn as horizontal bars from 0."""
    R, T = 600, 16
    H = T + rowh * len(rows) + 46
    X = lambda x: L + (x - xr[0]) / (xr[1] - xr[0]) * (R - L)
    s = []
    xstep = xstep or 20
    x = np.ceil(xr[0] / xstep) * xstep
    while x <= xr[1] + 1e-9:
        lab = (("−" if x < 0 else "+" if x > 0 else "") + f"{abs(x):g}") if signed else tk(x)
        s.append(f'<line x1="{X(x):.1f}" x2="{X(x):.1f}" y1="{T - 6}" y2="{T + rowh * len(rows)}" stroke="currentColor" opacity="{0.45 if x == 0 else 0.08}"/><text x="{X(x):.1f}" y="{T + rowh * len(rows) + 16}" text-anchor="middle" class="muted">{lab}</text>')
        x += xstep
    for i, (lab, v, col, vt) in enumerate(rows):
        y = T + i * rowh
        x0, x1 = X(0), X(v)
        s.append(f'<text x="{L - 10}" y="{y + rowh / 2 + 4}" text-anchor="end">{lab}</text>')
        s.append(f'<rect x="{min(x0, x1):.1f}" y="{y + 8}" width="{max(1, abs(x1 - x0)):.1f}" height="{rowh - 16}" rx="3" fill="{col}" opacity=".85"/>')
        tx = max(x0, x1) + 6   # always to the right of the bar's right end, clear of the names on the left
        s.append(f'<text x="{tx:.1f}" y="{y + rowh / 2 + 4}" text-anchor="start">{vt}</text>')
    s.append(f'<text x="{(L + R) / 2}" y="{H - 6}" text-anchor="middle">{xlab}</text>')
    return f'<svg viewBox="0 0 {W} {H}" role="img" style="color:var(--ink)">' + "".join(s) + "</svg>"
