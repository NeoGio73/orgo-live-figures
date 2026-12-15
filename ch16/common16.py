"""Shared helpers for the Chapter 16 pages' structures.py scripts (RDKit).

draw(smiles, name): an SVG skeletal structure with currentColor ink.
Charged groups that would need formal charges are written as condensed labels
instead, so no drawing shows an uncircled charge: in a SMILES string,
  [Nh]  -> "NO2" label (nitro), [Sh] -> "SO3H" label, [Th] -> "CO2H" label is not
  needed (carboxylic acids are drawn in full).
The placeholder atoms are dummy atoms whose atomLabel is set before drawing.
formula(smiles) gives the molecular formula with the placeholders expanded.
"""
import re
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D

LABELS = {"[Nh]": ("NO<sub>2</sub>", "[N+]([O-])(=O)"), "[Sh]": ("SO<sub>3</sub>H", "S(=O)(=O)(O)"),
          "[Fl]": ("F-TEDA", None)}


def _labelled(smiles):
    s, marks = smiles, []
    for tag, (lab, _real) in LABELS.items():
        while tag in s:
            s = s.replace(tag, f"[{len(marks) + 1}*]", 1)
            marks.append(lab)
    m = Chem.MolFromSmiles(s)
    assert m is not None, smiles
    for a in m.GetAtoms():
        if a.GetAtomicNum() == 0 and a.GetIsotope():
            a.SetProp("atomLabel", marks[a.GetIsotope() - 1]); a.SetIsotope(0)
    return m


def real(smiles):
    s = smiles
    for tag, (_lab, r) in LABELS.items():
        if r: s = s.replace(tag, r)
    m = Chem.MolFromSmiles(s)
    assert m is not None, smiles
    return m


def formula(smiles):
    return rdMolDescriptors.CalcMolFormula(real(smiles))


def draw(smiles, name, scale=30):
    m = _labelled(smiles)
    d = rdMolDraw2D.MolDraw2DSVG(-1, -1)
    o = d.drawOptions()
    o.fixedBondLength = scale; o.padding = 0.12; o.bondLineWidth = 2; o.minFontSize = 14
    o.useBWAtomPalette(); o.clearBackground = False
    d.DrawMolecule(m); d.FinishDrawing()
    svg = re.sub(r"<\?xml[^>]*\?>\s*", "", d.GetDrawingText()).replace("#000000", "currentColor")
    assert "+" not in re.sub(r"<[^>]+>", "", svg), name   # no uncircled charge text
    return svg.replace("<svg ", f'<svg role="img" aria-label="{name}" ', 1)


def entry(smiles, name, **kw):
    e = {"name": name, "smiles": smiles, "formula": formula(smiles), "svg": draw(smiles, name)}
    e.update(kw)
    return e
