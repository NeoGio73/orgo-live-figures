"""Newman projections as small SVGs for the section-page tools (the step and drill tools take {"name", "svg"} like a molecule).

newman(front, back, rot, name): front and back are three labels each ("H", "CH3", "Cl" ...), drawn at 90, 210 and 330 degrees
(front) and at those angles + rot (back). rot = 60 gives staggered, rot = 0 eclipsed (drawn 12 degrees apart so both sets show).
Digits in labels become subscripts. Colors: highlight labels listed in hl.
"""
import math

def _lab(t):
    out, i = "", 0
    for ch in t:
        out += f'<tspan baseline-shift="sub" font-size="10">{ch}</tspan>' if ch.isdigit() else ch
    return out

def newman(front, back, rot, name="", hl=(), size=170):
    c, R, L, T = size / 2, 30, 62, 76
    off = 16 if rot % 360 == 0 else 0
    p = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {size} {size}" width="{size}" height="{size}" font-family="sans-serif" font-size="14">']
    def pt(r, a): return c + r * math.cos(math.radians(a)), c - r * math.sin(math.radians(a))
    def label(t, a):
        x, y = pt(T, a); col = "#c0611a" if t in hl else "#222"
        anc = "middle" if abs(math.cos(math.radians(a))) < 0.3 else ("start" if math.cos(math.radians(a)) > 0 else "end")
        return f'<text x="{x:.1f}" y="{y + 5:.1f}" text-anchor="{anc}" fill="{col}">{_lab(t)}</text>'
    for t, a in zip(back, (90 + rot + off, 210 + rot + off, 330 + rot + off)):   # back bonds start at the circle
        x0, y0 = pt(R, a); x1, y1 = pt(L, a)
        p.append(f'<line x1="{x0:.1f}" y1="{y0:.1f}" x2="{x1:.1f}" y2="{y1:.1f}" stroke="#222" stroke-width="2"/>'); p.append(label(t, a))
    p.append(f'<circle cx="{c}" cy="{c}" r="{R}" fill="white" stroke="#222" stroke-width="2"/>')
    for t, a in zip(front, (90, 210, 330)):   # front bonds meet at the center
        x1, y1 = pt(L, a)
        p.append(f'<line x1="{c}" y1="{c}" x2="{x1:.1f}" y2="{y1:.1f}" stroke="#222" stroke-width="2"/>'); p.append(label(t, a))
    p.append("</svg>")
    return {"name": name, "svg": "".join(p)}
