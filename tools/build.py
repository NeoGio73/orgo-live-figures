"""Build every figure's index.html from its template.

Each figure keeps a template at <chapter>/<figure>/source/figure.template.html.
The build inlines three things so that every published figure is one
self-contained file:
  /*SHARED_CSS*/        -> shared/base.css
  /*SHARED_JS*/         -> shared/viewer.js
  /*SHARED_EMBED*/      -> shared/embed.js
  /*DATA:<file>.json*/  -> the named data file from the figure's source folder
It also adds the book shell (shared/book.js, with the contents in shared/book.json)
before </body> of every page, and writes the Contents page, index.html, at the top.

Run from anywhere:  python3 tools/build.py
"""
import re
from pathlib import Path

root = Path(__file__).resolve().parents[1]
css = (root / 'shared' / 'base.css').read_text()
js_path = root / 'shared' / 'viewer.js'
js = js_path.read_text() if js_path.exists() else ''

import json, html as htmlmod
book_json = (root / 'shared' / 'book.json').read_text()
book = json.loads(book_json)
book_js = (root / 'shared' / 'book.js').read_text()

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
    here = src.parent.relative_to(root).as_posix()
    shell = '<script>\nvar BOOK = ' + json.dumps(book, ensure_ascii=False) + ';\nvar HERE = ' + json.dumps(here) + ';\n' + book_js + '</script>\n'
    assert html.count('</body>') == 1
    html = html.replace('</body>', shell + '</body>')
    out = src.parent / 'index.html'
    out.write_text(html)
    print('built', out.relative_to(root), f'({len(html) / 1024:.0f} KB)')

# the Contents page
contents = (root / 'tools' / 'contents.template.html').read_text()
e = htmlmod.escape
rows = []
for c in book['chapters']:
    rows.append(f'<section class="ch" aria-labelledby="ch{c["n"]}"><h2 id="ch{c["n"]}"><span class="num">Chapter {c["n"]}</span> {e(c["title"])}</h2>')
    rows.append('<h3>Study it your way: adapted sections</h3><ul class="pages">')
    for pg in c['pages']:
        rows.append(f'<li data-path="{pg["path"]}"><a href="{pg["path"]}/"><span class="sec">{e(pg["sections"])}</span> {e(pg["title"])}</a></li>')
    rows.append('</ul><h3>Live figures</h3><ul class="figs">')
    for f in c['figures']:
        rows.append(f'<li data-path="{f["path"]}"><a href="{f["path"]}/">{e(f["title"])}</a></li>')
    rows.append('</ul></section>')
(root / 'index.html').write_text(contents.replace('<!--CHAPTERS-->', '\n'.join(rows)))
print('built index.html (Contents)')
