# Review notes

Outside reviews of the figures and section pages, and what became of each point.
The reviewer asked not to be named.

## Second review (December 19, 2026)

### Confirmed bugs: all fixed (December 19)

| What the review found | What changed |
|---|---|
| UV spectra figure (ch14/uv-spectra): in the "Section 14.8 longer conjugation" view, the transitions table stayed on 1,3-butadiene's rows | With several molecules in view, the table now lists each molecule's strongest computed band (butadiene, hexatriene, octatetraene). With one molecule, its title names the molecule. |
| UV spectra figure: the subtitle, credit and "How this was computed" promise Figure 14.14 (β-carotene), but there is no β-carotene view | Figure 14.14 and the β-carotene method are left out until the β-carotene calculation exists. `export.py` puts them back by itself once `carotene.json` is there. |
| UV spectra figure on a phone: the table title is clipped ("…for this m") | Fixed for every figure. `shared/embed.js` moves each table's title out of the sideways-scrolling area, so the title wraps and only the table scrolls. The table is still labelled by its title for screen readers. |
| Section 15.3–15.5 page (ch15/learn-15-aromaticity), Part 3: the pyridine button opens pyridine on ψ₃, not on the N lone pair it promises | The button now opens the figure on pyridine's in-plane N lone pair. |
| Section 16.4–16.5 page (ch16/learn-16-effects), Part 3: a large blank gap under the 3D view of the embedded arenium-ion figure | The frame already resized to the figure; the gap was the short 3D view beside a long explanation. A figure embedded in a section page (under about 920 px wide) now stacks: a wide 3D view on top, the controls and explanation under it. Fixed for every embedded figure. |

### Suggested improvements

| Suggestion | Status |
|---|---|
| Hide inactive study tabs (Slides, Listen, Mind map, Quiz) from screen readers and find-in-page | **Done** (December 19): inactive tabs carry the `hidden` attribute on every section page. |
| ☰ Contents as a slide-over drawer, with the ✓ marks and a search box for terms ("aldol", "arenium", "McLafferty") | **Open.** Worth doing once more chapters are in, since search gets more useful the bigger the book. About half a day. |
| Keep the URL in step: update `?view=` and `?tab=` as students click (`history.replaceState`), so a refresh keeps their place and instructors can copy a link to any view | **Done** (December 20). Every figure writes its view into the address (`?view=`, plus `mo`, `mode`, `path` or `set` where a figure has them) once the student picks something; opening a figure never changes its address. Section pages write `?tab=` for Slides, Listen, Mind map and Quiz. |
| Recorded (Fish Audio) conversations for every page, not just Chapters 12 and 13, plus a speed control (1× / 1.25× / 1.5×) and click-a-line-to-jump | **Open, John's call.** The speed control and click-to-jump are easy and help the browser voice too. Recording every page costs Fish Audio credits and time, and the recordings stay outside the CC BY-NC-SA license (see the README). |
| Chapter 11 (SN1, SN2, E1, E2), the one gap in Chapters 10–23 | **Open, planned.** Part of the whole-book goal (January 17, 2027). A computed SN2 backside-attack path (Walden inversion, methyl → tertiary barriers) and the anti-periplanar E2 geometry fit the "computed, not drawn" approach. |

### Also fixed while checking these

- A scatter-plot axis label read "−0" on the Chapter 20 acids figure; it now reads "0" (`tools/figexport.py`).

## First review (December 14, 2026)

Fixed in commit a31e090: the book shell (Contents page, Previous/Next links), one shared "Make it yours" setting, "Check my blanks" announced for screen readers, early button clicks no longer lost before a figure loads, path choosers hidden when a figure has one path, and the Frost circle label overlap. Any points left over from that review were not written down; this second review supersedes them.
