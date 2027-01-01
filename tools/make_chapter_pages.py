"""Build the section pages of one chapter that use tools/learn_tools.js.

For each page folder <chapter>/learn-*/ with source/content.json and source/page.json:
tools.js = tools/learn_tools.js + source/page.extra.js (if any), then
make_learn_page.py writes the page template. Run tools/build.py afterwards.
Usage: python3 tools/make_chapter_pages.py ch18
"""
import glob, os, subprocess, sys
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
shared = open(os.path.join(R, "tools", "learn_tools.js")).read()
for d in sorted(glob.glob(os.path.join(R, sys.argv[1], "learn-*"))):
    src = os.path.join(d, "source")
    if not os.path.exists(os.path.join(src, "page.json")): continue   # a page with its own sources (the 10.4 pilot)
    t = os.path.join(src, "tools.js")
    if os.path.exists(os.path.join(src, "tools.page.js")) or (os.path.exists(t) and "var TOOLS = { steps: stepsTool, rx: rxTool" not in open(t).read()):
        print("skipped (own tools):", os.path.relpath(d, R)); continue   # Chapters 14-17 carry hand-written tools.js; leave them alone
    extra = os.path.join(src, "page.extra.js")
    js = shared + ("\n" + open(extra).read() if os.path.exists(extra) else "")
    open(os.path.join(src, "tools.js"), "w").write(js)
    subprocess.run([sys.executable, os.path.join(R, "tools", "make_learn_page.py"), os.path.relpath(d, R), os.path.relpath(os.path.join(src, "tools.js"), R),
                    os.path.relpath(os.path.join(src, "page.json"), R)], cwd=R, check=True)
