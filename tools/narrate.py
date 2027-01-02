"""Record an adapted page's narration with Fish Audio.

Each adapted page has two narrated parts in source/content.json: the slides
(each slide's "say") and the professor-student conversation ("dialogue").
This script records one clip per line, as <page>/audio/s01.mp3, s02.mp3, ...
for the slides and d01.mp3, d02.mp3, ... for the conversation, which is what
the page plays (tools/build.py lists the clips it finds in the page).

Voices (model s2.1-pro):
  T  the professor, and the slides: "Wise Professor", speed 1.0
  S  the student: "Luminous Expressive Female" by Cheryl Gardner Coppe, speed 0.95

Each clip is trimmed of leading and trailing silence, given a short lead-in
and tail (the tail is the pause before the next line of the conversation),
loudness-normalized to -16 LUFS, and saved as 64 kbps mono MP3. It is then
transcribed with Fish Audio's speech-to-text and compared with the script.
Every word that differs is listed: "listen" for a small difference (often the
transcriber's spelling, but check names such as butanal/butanol), "RETAKE"
when the match is below --min-match. Record a line again with --only.

The text sent to the voice is the page's text, without markup (tags such as
<sub> are dropped, and K⁺ is read "K plus"), with some words spelled so they
are read aloud correctly, from the table in tools/pronunciation.md. What was
sent, and a hash of it, is kept in <page>/source/narration.json, so a rerun
records only the lines whose text, voice or settings changed; adding a word
to the pronunciation guide records again every line that uses it.

When a take was chosen by ear with a spelling meant for that line only, its
entry in narration.json keeps an "override": {"page_text": the page's line,
"say": the text sent}. The override is used for as long as the page's line is
unchanged; if the line is edited, the guide's spelling applies again.

Needs FISH_API_KEY in the environment, unless a proxy adds the key, and ffmpeg.

Usage:
  python3 tools/narrate.py ch12/learn-12-ms ch12/learn-12-ir
  python3 tools/narrate.py ch12/learn-12-ms --only d03,d05   (record again)
  python3 tools/narrate.py ch12/learn-12-ms --dry-run        (print the text)
Then rebuild:  python3 tools/build.py
"""
import argparse, difflib, hashlib, html, json, os, re, subprocess, sys, tempfile, time
import urllib.request, urllib.error
from pathlib import Path

root = Path(__file__).resolve().parents[1]
API = "https://api.fish.audio"
MODEL = "s2.1-pro"
VOICES = {
    "T": {"id": "99ae0fc334dd4331bd7ec75b6f6f2b30", "name": "Wise Professor", "speed": 1.0},
    "S": {"id": "57bdc0132f1d4e658a3e0f418d4d939d",
          "name": "Luminous Expressive Female (Cheryl Gardner Coppe)", "speed": 0.95},
}
LEAD, TAIL = 0.10, 0.35          # seconds of silence before and after each line
LOUDNESS = "I=-16:TP=-1.5:LRA=11"
BITRATE = "64k"

GUIDE = root / "tools" / "pronunciation.md"


def load_guide(path=GUIDE):
    """The pronunciation guide's table, as {text on the page: text read aloud}.

    Each row also covers the word with a capital first letter and with a
    plural s, as the guide describes.
    """
    rows = [[c.strip().strip("`").replace("\\|", "|") for c in re.split(r"(?<!\\)\|", ln.strip()[1:-1])]
            for ln in path.read_text().splitlines() if ln.lstrip().startswith("|")]   # "\|" is a pipe in a cell
    sep = next(i for i, r in enumerate(rows) if all(set(c) <= set("-: ") for c in r))
    table = {}
    for r in rows[sep + 1:]:
        word, say = r[0], r[1] if len(r) > 1 else ""
        if not word or not say:
            sys.exit(f"{path.name}: a row needs both the word and how to read it: {r}")
        forms = [(word, say)]
        if word[0].islower():
            forms.append((word[0].upper() + word[1:], say[0].upper() + say[1:]))
        for w, sp in forms:
            table.setdefault(w, sp)
            table.setdefault(w + "s", sp + "s")
    return table


SPOKEN = load_guide()
SPOKEN_RE = re.compile(r"(?<!\w)(?:" + "|".join(
    re.escape(w) for w in sorted(SPOKEN, key=len, reverse=True)) + r")(?!\w)")


def plain(text):
    """The page's text without markup: tags dropped, entities decoded,
    subscript and superscript digits made plain (CH₂ -> CH2), a superscript
    after a number read as a power (10¹¹ -> 10 to the 11), and superscript
    charges (K⁺, Mg²⁺) read as plus and minus; −78 °C is "minus 78 degrees
    Celsius"; locants such as 1,3 are read "one-three"; a range 3300–3500 is
    "3300 to 3500", and cm⁻¹ is "inverse centimeters"; 1→4 is "one-four",
    another arrow "to", +66.5 "plus 66.5", 180° "180 degrees", 5′ "5 prime", 20 Å "20 angstroms", C≡C is "C triple bond C", H⟷H is "H H", and " + ", " ≈ " " = ", " > " and " < " are
    read "plus", "about", "equals", "greater than" and "less than"."""
    text = html.unescape(re.sub(r"</?[A-Za-z][^<>]*>", "", text))        # real tags only: a lone "<" (CH3 < CH2) stays
    text = text.replace("cm⁻¹", "inverse centimeters")
    text = re.sub(r"(?<=\d)–(?=\d)", " to ", text)                  # 3300–3500 -> 3300 to 3500
    sup = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹", "0123456789")
    text = re.sub(r"(?<=\d)(⁻?)([⁰¹²³⁴⁵⁶⁷⁸⁹]+)",            # 10¹¹ -> 10 to the 11
                  lambda m: " to the " + ("minus " if m.group(1) else "") + m.group(2).translate(sup), text)
    text = text.translate(str.maketrans("₀₁₂₃₄₅₆₇₈₉⁰¹²³⁴⁵⁶⁷⁸⁹", "01234567890123456789"))
    text = re.sub(r"−(?=\d)", "minus ", text).replace("°C", " degrees Celsius")
    text = re.sub(r"\b\d(?:,\d)+\b", lambda m: "-".join(ONES[int(d)] for d in m.group(0).split(",")), text)  # 1,3,5 -> one-three-five
    text = re.sub(r"\[(\w+-\w+)\]", r"\1", text)                          # [three-three] sigmatropic -> three-three
    text = re.sub(r"\b(\d)→(\d)\b", lambda m: ONES[int(m.group(1))] + "-" + ONES[int(m.group(2))], text)  # 1→4 -> one-four
    text = text.replace(" → ", " to ").replace("→", " to ")
    text = re.sub(r"(?<![\w.])\+(?=\d)", "plus ", text)                  # +66.5 -> plus 66.5
    text = re.sub(r"(?<=\d)°", " degrees", text)                          # 180° -> 180 degrees
    text = re.sub(r"(?<=\d)′", " prime", text)                            # 5′ -> 5 prime
    text = re.sub(r"(?<=\d)×", " times", text)                            # 100,000× -> 100,000 times
    text = re.sub(r"\s?Å", " angstroms", text)                            # 20 Å -> 20 angstroms
    text = re.sub(r"(?<=\w)≡(?=\w)", " triple bond ", text)              # C≡C -> C triple bond C
    text = re.sub(r"(?<=\w)⟷(?=\w)", " ", text)                          # H⟷H eclipsing -> H H
    text = text.replace(" + ", " plus ").replace(" ≈ ", " about ").replace(" = ", " equals ")
    text = text.replace(" > ", " greater than ").replace(" < ", " less than ")
    return text.replace("⁺", " plus").replace("⁻", " minus").strip()


def spoken(text):
    text = plain(text)

    def sub(m):
        say = SPOKEN[m.group(0)]
        if (say[0].islower() and m.group(0)[0].isupper()
                and re.search(r"(^|[.?!]\s+)$", text[:m.start()])):
            say = say[0].upper() + say[1:]          # NaBH4 starting a sentence -> Sodium ...
        return say
    return SPOKEN_RE.sub(sub, text)


def lines(page):
    c = json.loads((page / "source" / "content.json").read_text())
    out = []
    for i, s in enumerate(c["slides"]):
        out.append((f"s{i + 1:02d}", "T", s["say"]))
    for i, d in enumerate(c["dialogue"]):
        out.append((f"d{i + 1:02d}", d["who"], d["text"]))
    return out


def key(who, text):
    v = VOICES[who]
    sig = json.dumps([MODEL, v["id"], v["speed"], LEAD, TAIL, LOUDNESS, BITRATE, text])
    return hashlib.sha1(sig.encode()).hexdigest()[:16]


def post(path, body, headers, tries=4):
    for n in range(tries):
        req = urllib.request.Request(API + path, data=body, headers=headers, method="POST")
        try:
            with urllib.request.urlopen(req, timeout=180) as r:
                return r.read()
        except (urllib.error.URLError, TimeoutError) as err:
            if n == tries - 1:
                raise
            print(f"    retry after {err}", file=sys.stderr)
            time.sleep(3 * 2 ** n)


def auth():
    k = os.environ.get("FISH_API_KEY")
    return {"Authorization": "Bearer " + k} if k else {}


def tts(text, who):
    v = VOICES[who]
    body = json.dumps({"text": text, "reference_id": v["id"], "format": "wav",
                       "normalize": True, "prosody": {"speed": v["speed"]}}).encode()
    return post("/v1/tts", body, {"Content-Type": "application/json", "model": MODEL, **auth()})


def asr(mp3):
    b = "----narrate" + hashlib.sha1(mp3).hexdigest()[:12]
    parts = [f'--{b}\r\nContent-Disposition: form-data; name="language"\r\n\r\nen\r\n'.encode(),
             f'--{b}\r\nContent-Disposition: form-data; name="ignore_timestamps"\r\n\r\ntrue\r\n'.encode(),
             f'--{b}\r\nContent-Disposition: form-data; name="audio"; filename="clip.mp3"\r\n'
             f'Content-Type: audio/mpeg\r\n\r\n'.encode() + mp3 + b"\r\n",
             f"--{b}--\r\n".encode()]
    r = post("/v1/asr", b"".join(parts), {"Content-Type": "multipart/form-data; boundary=" + b, **auth()})
    text = json.loads(r)["text"]
    return re.sub(r"<\|[^|>]*\|>|\[[a-z ]+\]", "", text).strip()   # drop tags such as <|speaker:0|> [composed]


ONES = "zero one two three four five six seven eight nine ten eleven twelve thirteen fourteen " \
       "fifteen sixteen seventeen eighteen nineteen".split()
TENS = "_ _ twenty thirty forty fifty sixty seventy eighty ninety".split()


def words(n):
    if n < 20:
        return ONES[n]
    if n < 100:
        return TENS[n // 10] + ("" if n % 10 == 0 else " " + ONES[n % 10])
    if n < 1000:
        return ONES[n // 100] + " hundred" + ("" if n % 100 == 0 else " " + words(n % 100))
    if 1100 <= n < 10000 and n % 100 == 0 and n % 1000 != 0:
        return words(n // 100) + " hundred"
    if 1000 <= n < 10000 and n % 1000 != 0 and n // 100 % 10 != 0:
        return words(n // 100) + " " + words(n % 100)      # 1715 -> seventeen fifteen
    return words(n // 1000) + " thousand" + ("" if n % 1000 == 0 else " " + words(n % 1000))


def norm(text):
    """Lowercase letters only, with numerals written out, for comparing transcripts."""
    text = text.lower().replace("%", " percent")
    text = re.sub(r"(\d),(\d{3})", r"\1\2", text)
    text = re.sub(r"(\d+)\.(\d+)", lambda m: words(int(m.group(1))) + " point " +
                  " ".join(ONES[int(d)] for d in m.group(2)), text)
    text = re.sub(r"\d+", lambda m: words(int(m.group(0))), text)
    text = text.replace(" oh ", " zero ")
    return re.sub(r"[^a-z]+", "", text)


def ffmpeg(*args):
    subprocess.run(["ffmpeg", "-nostdin", "-hide_banner", "-loglevel", "error", "-y", *args], check=True)


def finish(wav, mp3):
    """Trim silence, add lead and tail, normalize loudness (two passes), encode."""
    trim = ("silenceremove=start_periods=1:start_threshold=-50dB:start_silence=0.05,"
            "areverse,silenceremove=start_periods=1:start_threshold=-50dB:start_silence=0.05,areverse,"
            f"adelay={int(LEAD * 1000)}:all=1,apad=pad_dur={TAIL}")
    r = subprocess.run(["ffmpeg", "-nostdin", "-hide_banner", "-i", str(wav), "-af",
                        trim + f",loudnorm={LOUDNESS}:print_format=json", "-f", "null", "-"],
                       capture_output=True, text=True, check=True)
    m = json.loads(r.stderr[r.stderr.rindex("{"):r.stderr.rindex("}") + 1])
    two = (f"{trim},loudnorm={LOUDNESS}:measured_I={m['input_i']}:measured_TP={m['input_tp']}:"
           f"measured_LRA={m['input_lra']}:measured_thresh={m['input_thresh']}:"
           f"offset={m['target_offset']}:linear=true")
    ffmpeg("-i", str(wav), "-af", two, "-ar", "44100", "-ac", "1",
           "-c:a", "libmp3lame", "-b:a", BITRATE, str(mp3))


def seconds(path):
    r = subprocess.run(["ffprobe", "-v", "error", "-show_entries", "format=duration",
                        "-of", "csv=p=0", str(path)], capture_output=True, text=True, check=True)
    return round(float(r.stdout), 2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pages", nargs="+")
    ap.add_argument("--only", help="comma-separated clip ids to record again")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--min-match", type=float, default=0.90)
    a = ap.parse_args()
    only = set(a.only.split(",")) if a.only else None
    flagged = []
    for p in a.pages:
        page = (root / p).resolve()
        man_path = page / "source" / "narration.json"
        man = json.loads(man_path.read_text()) if man_path.exists() else {}
        clips = man.get("clips", {})
        if not a.dry_run:
            (page / "audio").mkdir(exist_ok=True)
        todo = lines(page)
        print(f"{page.relative_to(root)}: {len(todo)} lines")
        for cid, who, text in todo:
            ov = clips.get(cid, {}).get("override")
            ov = ov if ov and ov.get("page_text") == text else None
            say = ov["say"] if ov else spoken(text)
            k = key(who, say)
            mp3 = page / "audio" / f"{cid}.mp3"
            if a.dry_run:
                print(f"  {cid} [{who}] {say}")
                continue
            if mp3.exists() and clips.get(cid, {}).get("hash") == k and not (only and cid in only):
                continue
            if only and cid not in only and mp3.exists():
                continue
            with tempfile.TemporaryDirectory() as tmp:
                wav = Path(tmp) / "raw.wav"
                wav.write_bytes(tts(say, who))
                finish(wav, mp3)
            heard = asr(mp3.read_bytes())
            match = round(difflib.SequenceMatcher(None, norm(say), norm(heard), autojunk=False).ratio(), 3)
            clips[cid] = {"who": who, "voice": VOICES[who]["name"], "text": say, "hash": k,
                          **({"override": ov} if ov else {}),
                          "seconds": seconds(mp3), "heard": heard, "match": match}
            print(f"  {cid} [{who}] {clips[cid]['seconds']:5.1f} s  match {match:.3f}")
            if match < 1:
                flagged.append((p, cid, say, heard, match < a.min_match))
            man = {"model": MODEL, "voices": {w: {k2: v[k2] for k2 in ("name", "id", "speed")}
                                              for w, v in VOICES.items()},
                   "processing": {"lead_s": LEAD, "tail_s": TAIL, "loudnorm": LOUDNESS,
                                  "mp3": BITRATE + " mono 44.1 kHz"},
                   "clips": dict(sorted(clips.items()))}
            man_path.write_text(json.dumps(man, indent=1, ensure_ascii=False) + "\n")
        ids = {c for c, _, _ in todo}
        for extra in sorted(page.glob("audio/*.mp3")):
            if extra.stem not in ids:
                print(f"  note: {extra.relative_to(root)} is not a line on this page")
    for p, cid, say, heard, low in flagged:
        sw, hw = say.split(), heard.split()
        ops = difflib.SequenceMatcher(None, [norm(w) for w in sw], [norm(w) for w in hw]).get_opcodes()
        diffs = [(" ".join(sw[i1:i2]), " ".join(hw[j1:j2])) for op, i1, i2, j1, j2 in ops if op != "equal"]
        diffs = [(x, y) for x, y in diffs if norm(x) != norm(y)]      # "72" and "seventy-two" agree
        if not diffs:
            continue
        print(f"\n{'RETAKE' if low else 'listen'} {p} {cid}: " +
              "; ".join(f"script '{x}' / heard '{y}'" for x, y in diffs))


if __name__ == "__main__":
    main()
