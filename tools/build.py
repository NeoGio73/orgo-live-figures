"""Build every figure's index.html from its template.

Each figure keeps a template at <chapter>/<figure>/source/figure.template.html.
The build inlines three things so that every published figure is one
self-contained file:
  /*SHARED_CSS*/        -> shared/base.css
  /*SHARED_JS*/         -> shared/viewer.js
  /*SHARED_EMBED*/      -> shared/embed.js
  /*DATA:<file>.json*/  -> the named data file from the figure's source folder

Run from anywhere:  python3 tools/build.py
"""
import re
from pathlib import Path

root = Path(__file__).resolve().parents[1]
css = (root / 'shared' / 'base.css').read_text()
js_path = root / 'shared' / 'viewer.js'
js = js_path.read_text() if js_path.exists() else ''

for tpl in sorted(root.glob('ch*/*/source/figure.template.html')):
    src = tpl.parent
    html = tpl.read_text()
    html = html.replace('/*SHARED_CSS*/', css).replace('/*SHARED_JS*/', js)
    html = html.replace('/*SHARED_EMBED*/', (root / 'shared' / 'embed.js').read_text())

    def data(m):
        text = (src / m.group(1)).read_text()
        assert '</script' not in text
        return text

    try:
        html = re.sub(r'/\*DATA:([\w.\-]+)\*/', data, html)
    except FileNotFoundError as err:      # data not computed yet: leave this figure as it is
        print('skipped', src.parent.relative_to(root), '(missing', Path(err.filename).name + ')')
        continue
    out = src.parent / 'index.html'
    out.write_text(html)
    print('built', out.relative_to(root), f'({len(html) / 1024:.0f} KB)')
