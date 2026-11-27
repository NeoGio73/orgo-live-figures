# Organic Chemistry Live Figures

Interactive 3D figures for organic chemistry, built with three.js. Each one is a
companion to a specific figure in John McMurry, *Organic Chemistry: A Tenth
Edition* (OpenStax), which is free at
<https://openstax.org/details/books/organic-chemistry>.

The figures are computed, not drawn. Atom positions, orbital shapes, and other
surfaces come from quantum-chemical calculations, and the scripts that produced
them are kept beside each figure.

Maintained by John Picione, Daytona State College.

## Figures

| Chapter | Figure | Replaces | Open |
|---|---|---|---|
| 10 Organohalides | The carbon–halogen bond: CH₃F, CH₃Cl, CH₃Br, and CH₃I with charge maps, bond lengths to scale, and dipoles | The C–X polarity figure and Table 10.1 (Section 10.1) | [ch10/halomethanes](ch10/halomethanes/) |
| 10 Organohalides | The allyl radical: resonance forms, p orbitals, π orbitals, spin density | Figures 10.4 and 10.5 (Section 10.4) | [ch10/allyl-radical](ch10/allyl-radical/) |
| 10 Organohalides | From electrophile to nucleophile: CH₃I beside CH₃MgI on one charge-map scale | The methylmagnesium iodide charge map (Section 10.6) | [ch10/grignard-polarity](ch10/grignard-polarity/) |

Once GitHub Pages is turned on for this repository, each figure has its own
address, for example:

```
https://neogio73.github.io/orgo-live-figures/ch10/allyl-radical/
```

## Using a figure in a course

Each figure's `index.html` is a single self-contained page. To place one in D2L, Canvas,
LibreTexts, or any web page, embed its address in an iframe:

```html
<iframe src="https://neogio73.github.io/orgo-live-figures/ch10/allyl-radical/"
        width="100%" height="760" style="border:0"
        title="Live figure: the allyl radical"></iframe>
```

The figures need a browser with WebGL. They load three.js from public CDNs
(cdnjs and jsDelivr) and fonts from Google Fonts.

## How a figure is organized

```
shared/
  base.css                    styles used by every figure
  viewer.js                   three.js helpers used by the charge-map figures
  embed.js                    reports a figure's height to a page that embeds it
tools/
  build.py                    builds every figure's index.html
  esp_surface.py              shared charge-map calculation (PySCF)
ch10/<figure>/
  index.html                  the figure (this is what you embed)
  source/
    figure.template.html      the page without its shared parts and data
    *_data.json               computed surfaces and values used by the page
    compute.py or opt.py + surf.py   the calculation that produced the data
```

To rebuild every figure after editing a template or a shared file:

```
python3 tools/build.py
```

To rerun a calculation from scratch (needs `pyscf`, `geometric`,
`scikit-image`, and `numpy`), then rebuild:

```
python3 ch10/halomethanes/source/compute.py
python3 ch10/grignard-polarity/source/compute.py
(cd ch10/allyl-radical/source && python3 opt.py && python3 surf.py)
python3 tools/build.py
```

## Method summary

| Figure | Level of theory | Software |
|---|---|---|
| Halomethanes | B3LYP/def2-TZVP, def2 effective core potential on iodine | PySCF |
| Allyl radical | Unrestricted B3LYP/def2-TZVP | PySCF |
| Grignard polarity | B3LYP/def2-TZVP, def2 effective core potential on iodine, isolated molecules | PySCF |

Details for each figure, including the surface values used, are in the
"How this was computed" note on the figure itself.

## Relationship to the textbook

These are original figures. They do not copy artwork or text from the book.
This project is not affiliated with or endorsed by OpenStax.

## License

Copyright 2026 John Picione.

- **Code** (the JavaScript, HTML, and CSS of each figure, and the Python
  scripts) is released under the [MIT License](LICENSE).
- **Content** (the figures as shown, their text and captions, the computed
  data files, and this README) is released under the
  [Creative Commons Attribution 4.0 International License](LICENSE-CC-BY-4.0).

To reuse a figure, credit it like this:

> "The allyl radical, computed" by John Picione, from Organic Chemistry Live
> Figures (https://github.com/NeoGio73/orgo-live-figures), CC BY 4.0.

three.js, which the figures load from a CDN and which is not included in this
repository, is separately licensed under the MIT License by its authors.
