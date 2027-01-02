"""Build every figure's index.html from its template.

Each figure keeps a template at <chapter>/<figure>/source/figure.template.html.
The build inlines these into each page (figures may still load data files kept
beside the page, and adapted pages load recordings from audio/):
  /*SHARED_CSS*/        -> shared/base.css
  /*SHARED_JS*/         -> shared/viewer.js
  /*SHARED_EMBED*/      -> shared/embed.js
  /*DATA:<file>.json*/  -> the named data file from the figure's source folder
An adapted page's recorded narration, <page>/audio/*.mp3 (made by
tools/narrate.py), is listed in the page's "audio-ok" script, so the page plays
those clips and uses the browser's voice for any line without one.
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
    tag = '<script id="audio-ok" type="application/json">{}</script>'
    clips = sorted(a.stem for a in (src.parent / 'audio').glob('*.mp3'))
    if clips:
        assert tag in html, f'{src.parent}: audio but no audio-ok script'
        html = html.replace(tag, tag.replace('{}', json.dumps({c: 1 for c in clips})))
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
rows, jump, titles = [], [], {}
for c in book['chapters']:
    n = c['n']
    jump.append(f'<li><a href="#ch{n}"><b>{n}</b><span>{e(c.get("short", c["title"]))}</span></a></li>')
    rows.append(f'<section class="ch" id="ch{n}" aria-labelledby="h{n}"><div class="n" aria-hidden="true">{n}</div><div>')
    rows.append(f'<h2 id="h{n}"><span class="visually-hidden">Chapter {n}: </span>{e(c["title"])}</h2>')
    if c['figures']:
        rows.append('<h3>Live figures</h3><ul class="figs">')
        for f in c['figures']:
            thumb = 'shared/thumbs/' + f['path'].replace('/', '-') + '.jpg'
            img = f'<img src="{thumb}" alt="" loading="lazy" width="480" height="320">' if (root / thumb).exists() else ''
            rows.append(f'<li data-path="{f["path"]}"><a href="{f["path"]}/">{img}<span class="t">{e(f["title"])}</span></a></li>')
            titles[f['path']] = f'Chapter {n}: {f["title"]}'
        rows.append('</ul>')
    if c['pages']:
        rows.append('<h3>Study pages, adapted from the textbook</h3><ul class="pages">')
        for pg in c['pages']:
            rows.append(f'<li data-path="{pg["path"]}"><a href="{pg["path"]}/"><span class="sec">{e(pg["sections"])}</span><span class="t">{e(pg["title"])}</span></a></li>')
            titles[pg['path']] = f'Section {pg["sections"]}: {pg["title"]}'
        rows.append('</ul>')
    rows.append('</div></section>')
ns = [c['n'] for c in book['chapters']]
out = (contents.replace('<!--CHAPTERS-->', '\n'.join(rows)).replace('<!--JUMP-->', '\n'.join(jump))
       .replace('<!--TITLES-->', json.dumps(titles, ensure_ascii=False)).replace('<!--FIRST-->', str(ns[0]))
       .replace('<!--RANGE-->', f'{ns[0]}–{ns[-1]}'))
(root / 'index.html').write_text(out)
print('built index.html (Contents)')
