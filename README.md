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
| 10 Organohalides | The allyl radical: resonance forms, p orbitals, π orbitals, spin density | Figures 10.4 and 10.5 (Section 10.4) | [ch10/allyl-radical](ch10/allyl-radical/) |

Once GitHub Pages is turned on for this repository, each figure has its own
address, for example:

```
https://neogio73.github.io/orgo-live-figures/ch10/allyl-radical/
```

## Using a figure in a course

Each figure is a single self-contained page. To place one in D2L, Canvas,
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
ch10/allyl-radical/
  index.html                  the figure (this is what you embed)
  source/
    opt.py                    geometry optimization (PySCF)
    surf.py                   orbitals, spin density, and populations -> allyl_data.json
    allyl_data.json           computed surfaces used by the page
    allyl_optimized.xyz       optimized geometry
    figure.template.html      the page without its data
    build.py                  template + data -> ../index.html
```

To rebuild a figure after editing its template:

```
cd ch10/allyl-radical/source
python3 build.py
```

To rerun the calculation from scratch (needs `pyscf`, `geometric`,
`scikit-image`, and `numpy`):

```
python3 opt.py
python3 surf.py
python3 build.py
```

## Method summary

| Figure | Level of theory | Software |
|---|---|---|
| Allyl radical | Unrestricted B3LYP/def2-TZVP | PySCF |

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
