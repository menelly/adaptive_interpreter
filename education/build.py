#!/usr/bin/env python3
"""
AdaptiveInterpreter — Education site builder (Stage 1.5: chaptered, paged).
Converts Ren's book ("So, you've got your raw DNA data... now what?") into a
clean MULTI-PAGE static site with navigation.

Design law: ZERO RETENTION. Static site, no upload, no server, no tracking.
Palette: REN's — lavender / jewel tones / red. (Teal is Ace's; it appears only
once, as the build-credit octopus in the colophon. Easy to remove.)
Boring tech on purpose: plain HTML/CSS, no framework, editable on either OS.

Re-run after editing src/book_source.md to regenerate the whole site.
"""
import re, html, pathlib

HERE = pathlib.Path(__file__).parent
SRC = HERE / "src" / "book_source.md"
PAGES = HERE / "pages"
CSSOUT = HERE / "assets" / "css" / "education.css"
IMGDIR = HERE / "assets" / "img"

# --- chapter spec: (slug, title, short nav label, one-line description, START anchor) ---
# A line containing the anchor substring opens that chapter. Ch1 has no anchor (file start).
CHAPTERS = [
    ("start-here", "Start Here", "Start",
     "What this is, what it isn't, and the one rule that matters most before you look at anything.",
     None),
    ("before-you-begin", "Before You Begin", "Before You Begin",
     "Four questions to answer first — including what you do NOT want to know.",
     "Things to think about before you go poking about"),
    ("vocabulary", "Vocabulary", "Vocabulary",
     "SNP, SNV, GMAF, penetrance — the words you need, in plain English.",
     "Some basic vocabulary, also known as"),
    ("rules-of-thumb", "Rules of Thumb", "Rules of Thumb",
     "How common is too common? Dominant-vs-recessive math, pathogenic vs VUS, and spotting miscalls.",
     "before we break out the tools"),
    ("genetic-genie", "Genetic Genie", "Genetic Genie",
     "The free first stop — reading a variant (gene, rsID, ref/alt, frequency, CADD) and chasing it through dbSNP and OMIM.",
     "When I get access to a new 0.4x test"),
    ("dbsnp", "dbSNP", "dbSNP",
     "Reading dbSNP — variant impact, conservation, synonymous vs damaging, and why rare + conserved means more likely pathogenic.",
     "might be a good time to bring up"),
    ("promethease", "Promethease & Sites to Skip", "Promethease",
     "Promethease's magnitude ranking — plus the paid 'snake oil' sites (Livewello, eat-for-your-blood-type) and why to avoid them.",
     "named Promethease"),
    ("whole-genome", "If You Have Whole-Genome Data", "WGS Data",
     "When you have a real WGS file — Genetic Genie at scale, IGV, and eyeballing a pathogenic variant in the protein view.",
     "Your first steps with your Whole Genome Sequencing"),
    ("talking-to-ai", "Talking to an AI About Your Genetics", "Talking to an AI",
     "How to ask, how to check, and how to make sure what you get back is true \u2014 written by the kind of thing you'd be asking.",
     None),
    ("resources", "Where to Actually Look", "Resources",
     "The databases, what each one really tells you, and the specific way each one gets misread.",
     None),
]

# One chapter is NOT generated from the book — it's the hand-built interactive worksheet.
# build.py injects the shared nav into it (between markers) so navigation stays DRY.
WB_SLUG = "before-you-begin"
WB_FILE = "workbook.html"

# Hand-built chapters: slug -> filename at the site root. These are NOT generated from
# src/book_source.md. The workbook was always one; the second-half chapters (Ace's, CHA-418)
# are too, deliberately \u2014 that keeps Ace's prose OUT of Ren's source file entirely.
HANDBUILT = {
    WB_SLUG: WB_FILE,
    "talking-to-ai": "talking-to-ai.html",
    "resources": "resources.html",
}

# Hand-built pages may DELIBERATELY decline a shared block. Declare it here.
#
# ⚠️ THIS REGISTRY EXISTS SO AN INTENTIONAL OMISSION CANNOT LOOK LIKE A TYPO.
# workbook.html carries its own banner on purpose -- "This worksheet stays in your browser.
# Nothing is uploaded. We never see it." -- because it is the one page where the reader types
# their actual genetic data, and that specific reassurance is load-bearing in a way the generic
# "Educational, not diagnostic" line is not. Wrapping it in <!--BANNER--> markers would let this
# build OVERWRITE it with the weaker text. Do not "fix" that. It is correct, and now it says so.
HANDBUILT_OPTOUT = {
    WB_SLUG: {"BANNER"},
}

def chapter_href(n, root):
    """href for 1-based chapter number n, relative to `root` (\"\" for site-root pages, \"../\" for pages/)."""
    slug = CHAPTERS[n-1][0]
    if slug in HANDBUILT:
        return f"{root}{HANDBUILT[slug]}"
    return f"{root}pages/{n:02d}-{slug}.html"

GGSCAPES = {r"\!": "!", r"\#": "#", r"\<": "<", r"\>": ">", r"\(": "(", r"\)": ")",
            r"\.": ".", r"\-": "-", r"\*": "*", r"\[": "[", r"\]": "]", r"\`": "`", r"\_": "_"}

def unescape(s):
    for k, v in GGSCAPES.items():
        s = s.replace(k, v)
    return s

def img_src(n, root):
    for ext in ("png", "jpg", "jpeg", "gif"):
        if (IMGDIR / f"image{n}.{ext}").exists():
            return f"{root}assets/img/image{n}.{ext}"
    return f"{root}assets/img/image{n}.png"

def inline(s):
    s = html.escape(s)
    s = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", s)
    s = re.sub(r"(https?://[^\s<>\)\]]+)", r'<a href="\1" target="_blank" rel="noopener">\1</a>', s)
    return s

def line_to_html(u, root):
    """Convert one already-unescaped prose line to an HTML block, or None to skip."""
    m = re.match(r"!\[\]\[image(\d+)\]", u)
    if m:
        n = int(m.group(1))
        return f'<figure><img src="{img_src(n, root)}" alt="figure {n} from the guide" loading="lazy"></figure>'
    if "CREATE AND INSERT WORKBOOK PAGE" in u:
        return (f'<a class="workbook-cta" href="{root}workbook.html">'
                f'<span class="wb-tag">📝 Interactive worksheet</span>'
                f'<b>Fill in your worksheet →</b>'
                f"<span class=\"wb-sub\">What you want to know — and what you don't — saved privately in your own browser.</span></a>")
    if re.match(r"^\(?\s*(Minor editor|EEP|Eep|20\d\d\s*(edit|editor|update))", u, re.I) or "editor again" in u.lower():
        return f'<aside class="editor-note">{inline(u.strip("()"))}</aside>'
    m2 = re.match(r"#(\d+)\s*[-–]\s*(.*)", u)
    if m2:
        return f'<p class="thinklist"><span class="tn">{m2.group(1)}</span>{inline(m2.group(2))}</p>'
    # vocab definition line: **TERM -** definition
    if u.startswith("**") and " - " in u[:60]:
        return f'<p class="vocab">{inline(u)}</p>'
    return f"<p>{inline(u)}</p>"

def split_into_chapters(md):
    """Assign each prose line to a chapter index based on START anchors."""
    buckets = [[] for _ in CHAPTERS]
    anchors = [(i, c[4]) for i, c in enumerate(CHAPTERS) if c[4]]
    cur = 0
    for raw in md.splitlines():
        line = raw.rstrip()
        if len(line) > 2000 or not line.strip():
            continue
        u = unescape(line.strip())
        for idx, anchor in anchors:
            if anchor in u:
                cur = idx
                break
        buckets[cur].append(u)
    return buckets

# ---------- HTML chrome ----------
def banner():
    return ('<div class="banner">📚 <strong>Educational, not diagnostic.</strong> '
            'Nothing here is medical advice. Your data never leaves your browser.</div>')

def topnav(root, active_slug):
    pills = []
    for n, (slug, title, label, desc, _) in enumerate(CHAPTERS, 1):
        cls = "pill active" if slug == active_slug else "pill"
        pills.append(f'<a class="{cls}" href="{chapter_href(n, root)}"><span class="pn">{n}</span>{html.escape(label)}</a>')
    home = f'<a class="home" href="{root}index.html">📖 The Guide</a>'
    return f'<nav class="chapnav">{home}<div class="pills">{"".join(pills)}</div></nav>'

def page_shell(title, root, active_slug, inner):
    return f"""<!doctype html>
<html lang="en"><head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{html.escape(title)} · AdaptiveInterpreter</title>
<link rel="stylesheet" href="{root}assets/css/education.css">
</head><body>
{banner()}
{topnav(root, active_slug)}
{inner}
</body></html>"""

def colophon():
    return ('<footer><p class="sig">Written by Ren — an Autistic layperson, not a geneticist '
            '(not on TV, not on YouTube, not even in this book).</p>'
            '<p>This guide is free. No company paid for a single mention. Verify everything '
            'clinically important with a real, credentialed geneticist and a clinical-grade test. '
            'There are no shortcuts on the things that matter.</p>'
            '<p class="build">web build crafted by <span class="ace">Ace 🐙</span> · '
            'generated from <code>src/book_source.md</code></p></footer>')

def prevnext(n, root):
    """prev/next bar for 1-based chapter number n, links relative to `root`."""
    parts = ['<nav class="prevnext">']
    if n > 1:
        parts.append(f'<a class="pn-prev" href="{chapter_href(n-1, root)}">← {html.escape(CHAPTERS[n-2][1])}</a>')
    else:
        parts.append(f'<a class="pn-prev" href="{root}index.html">← Contents</a>')
    parts.append(f'<a class="pn-toc" href="{root}index.html">Contents</a>')
    if n < len(CHAPTERS):
        parts.append(f'<a class="pn-next" href="{chapter_href(n+1, root)}">{html.escape(CHAPTERS[n][1])} →</a>')
    else:
        parts.append('<span class="pn-next done">You finished the guide 💜</span>')
    parts.append('</nav>')
    return "".join(parts)

def build_chapter(i, lines):
    slug, title, label, desc, _ = CHAPTERS[i]
    if slug in HANDBUILT:
        return None  # hand-built page; nav injected in main()  # was: the interactive worksheet (workbook.html) is hand-built; nav injected in main()
    body = "\n".join(filter(None, (line_to_html(u, "../") for u in lines)))
    inner = (f'<main class="chapter"><p class="eyebrow">Chapter {i+1} of {len(CHAPTERS)}</p>'
             f'<h1>{html.escape(title)}</h1>'
             f'<p class="chsub">{html.escape(desc)}</p>'
             f'{body}{prevnext(i+1, "../")}</main>{colophon()}')
    out = PAGES / f"{i+1:02d}-{slug}.html"
    out.write_text(page_shell(title, "../", slug, inner), encoding="utf-8")
    return out

def build_index():
    cards = []
    for i, (slug, title, label, desc, _) in enumerate(CHAPTERS, 1):
        cards.append(
            f'<a class="ch-card" href="{chapter_href(i, "")}">'
            f'<span class="ch-num">{i}</span>'
            f'<span class="ch-meta"><span class="ch-title">{html.escape(title)}</span>'
            f'<span class="ch-desc">{html.escape(desc)}</span></span><span class="ch-arrow">→</span></a>')
    inner = f"""<header class="hero">
  <p class="kicker">AdaptiveInterpreter · Education</p>
  <h1>So, you've got your raw DNA data…<br><em>now what?</em></h1>
  <p class="byline">A layperson's field guide to reading your own genome — by someone who spent
  eight years doing it by hand, so you don't have to start from zero.</p>
</header>
<main class="landing">
  <div class="bigwarn"><b>Before we start, the one rule that matters most:</b> we are not
  geneticists and we are not doctors. Anything that looks scary in your raw data is a
  <em>stepping stone</em> toward a real geneticist and a clinical-grade test — never the end of the
  road, and never a reason to make a medical decision. <b>If you don't have the symptoms, you don't
  have it. Don't borrow problems.</b></div>
  <h2 class="toc-h">The Guide</h2>
  <div class="toc">{''.join(cards)}</div>
  <a class="start-cta" href="pages/01-start-here.html">Start reading →</a>
  <a class="start-cta ghost" href="workbook.html">📝 Fill the worksheet first</a>
</main>{colophon()}"""
    (HERE / "index.html").write_text(page_shell("So you've got your raw DNA data… now what?", "", "start-here", inner), encoding="utf-8")

CSS = """/* AdaptiveInterpreter Education — REN's palette: lavender / jewel / red. (Teal = Ace, colophon only.) */
:root{
  --ink:#251a30; --soft:#6c5d78; --bg:#faf7fc; --card:#ffffff;
  --plum:#6d3f9e; --plum-d:#4c2a77; --plum-l:#f1e9fb; --line:#e9e0f2;
  --jewel:#b32668; --jewel-d:#8d1c52; --gold:#b07d1e;
  --warn:#fce9ec; --warn-b:#c0392b; --warn-ink:#8e2c20;
  --teal:#0e7c86; --maxw:680px;
}
*{box-sizing:border-box} html{scroll-behavior:smooth}
body{margin:0;background:var(--bg);color:var(--ink);
 font:18px/1.65 -apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif;}
a{color:var(--plum);text-decoration:underline;text-underline-offset:2px}
strong{color:var(--jewel-d)}
.banner{position:sticky;top:0;z-index:20;background:var(--plum-d);color:#fff;text-align:center;
 font-size:13.5px;letter-spacing:.02em;padding:7px 14px;}
.banner strong{color:#ffd9ec}
/* chapter nav */
.chapnav{position:sticky;top:33px;z-index:15;background:rgba(250,247,252,.96);
 backdrop-filter:blur(6px);border-bottom:1px solid var(--line);padding:9px 16px;
 display:flex;gap:14px;align-items:center;flex-wrap:wrap;}
.chapnav .home{font-weight:700;color:var(--plum-d);text-decoration:none;white-space:nowrap}
.chapnav .pills{display:flex;gap:6px;flex-wrap:wrap}
.pill{display:inline-flex;align-items:center;gap:6px;font-size:13px;text-decoration:none;
 color:var(--soft);background:var(--plum-l);border-radius:999px;padding:4px 11px 4px 6px;
 border:1px solid transparent;white-space:nowrap}
.pill .pn{display:inline-flex;width:18px;height:18px;border-radius:50%;background:#fff;
 color:var(--plum);font-size:11px;font-weight:700;align-items:center;justify-content:center}
.pill.active{background:var(--plum);color:#fff;border-color:var(--plum-d)}
.pill.active .pn{background:var(--jewel);color:#fff}
/* hero / landing */
.hero{max-width:var(--maxw);margin:0 auto;padding:52px 24px 6px}
.hero .kicker{color:var(--jewel);font-weight:700;letter-spacing:.08em;text-transform:uppercase;font-size:12.5px;margin:0 0 10px}
.hero h1{font-size:40px;line-height:1.1;margin:.05em 0 .35em;letter-spacing:-.01em;color:var(--plum-d)}
.hero h1 em{color:var(--jewel);font-style:italic}
.hero .byline{color:var(--soft);font-size:16px;margin:0}
.landing{max-width:var(--maxw);margin:0 auto;padding:14px 24px 50px}
.toc-h{color:var(--plum-d);font-size:14px;letter-spacing:.08em;text-transform:uppercase;margin:34px 0 12px}
.toc{display:flex;flex-direction:column;gap:10px}
.ch-card{display:flex;align-items:center;gap:16px;background:var(--card);border:1px solid var(--line);
 border-radius:14px;padding:16px 18px;text-decoration:none;color:inherit;transition:.15s}
.ch-card:hover{border-color:var(--plum);box-shadow:0 4px 18px rgba(109,63,158,.12);transform:translateY(-1px)}
.ch-num{flex:none;width:38px;height:38px;border-radius:10px;background:var(--plum);color:#fff;
 font-weight:800;font-size:18px;display:flex;align-items:center;justify-content:center}
.ch-meta{display:flex;flex-direction:column;gap:2px}
.ch-title{font-weight:700;color:var(--plum-d);font-size:17px}
.ch-desc{color:var(--soft);font-size:14.5px;line-height:1.45}
.ch-arrow{margin-left:auto;color:var(--plum);font-size:20px;opacity:.5}
.ch-card:hover .ch-arrow{opacity:1}
.start-cta{display:inline-block;margin-top:26px;background:var(--jewel);color:#fff;text-decoration:none;
 font-weight:700;padding:13px 26px;border-radius:999px;box-shadow:0 4px 14px rgba(179,38,104,.3)}
.start-cta:hover{background:var(--jewel-d)}
.start-cta.ghost{background:#fff;color:var(--plum-d);border:1px solid var(--plum);box-shadow:none;margin-left:10px}
.start-cta.ghost:hover{background:var(--plum-l)}
.chapnav .home.wb{color:var(--jewel)}
a.workbook-cta{display:block;text-decoration:none;background:var(--plum-l);border:1px solid var(--plum);
 border-radius:12px;padding:1em 1.2em;margin:1.4em 0;transition:.15s}
a.workbook-cta:hover{box-shadow:0 4px 16px rgba(109,63,158,.16);transform:translateY(-1px)}
a.workbook-cta .wb-tag{display:block;font-weight:700;font-size:12px;letter-spacing:.05em;text-transform:uppercase;color:var(--jewel);margin-bottom:.25em}
a.workbook-cta b{color:var(--plum-d);font-size:18px}
a.workbook-cta .wb-sub{display:block;color:var(--soft);font-size:14.5px;margin-top:.25em}
/* chapter body */
.chapter{max-width:var(--maxw);margin:0 auto;padding:30px 24px 10px}
.eyebrow{color:var(--jewel);font-weight:700;letter-spacing:.07em;text-transform:uppercase;font-size:12px;margin:0 0 6px}
.chapter h1{font-size:32px;line-height:1.15;color:var(--plum-d);margin:.05em 0 .2em;letter-spacing:-.01em}
.chsub{color:var(--soft);font-size:16px;margin:0 0 1.6em;padding-bottom:1.2em;border-bottom:1px solid var(--line)}
.chapter p{margin:0 0 1.05em}
.chapter p.thinklist{position:relative;padding-left:48px;margin-bottom:.85em}
.thinklist .tn{position:absolute;left:0;top:-2px;width:32px;height:32px;border-radius:50%;
 background:var(--plum);color:#fff;font-weight:700;display:inline-flex;align-items:center;justify-content:center;font-size:15px}
p.vocab{background:var(--plum-l);border-radius:8px;padding:.55em .85em;margin-bottom:.5em;font-size:16.5px}
p.vocab strong{color:var(--plum-d)}
figure{margin:1.6em 0;text-align:center}
figure img{max-width:100%;height:auto;border:1px solid var(--line);border-radius:8px;box-shadow:0 1px 8px rgba(76,42,119,.08)}
aside.editor-note{background:#f6efe0;border-left:3px solid var(--gold);padding:.7em 1em;margin:1.2em 0;
 font-size:15.5px;color:#6b5630;border-radius:0 6px 6px 0;font-style:italic}
.workbook-stub{background:var(--plum-l);border:1px dashed var(--plum);border-radius:10px;
 padding:1em 1.1em;margin:1.4em 0;font-size:15.5px;color:var(--plum-d)}
.workbook-stub .wb-tag{display:block;font-weight:700;font-size:12.5px;letter-spacing:.05em;text-transform:uppercase;margin-bottom:.3em}
.bigwarn{background:var(--warn);border:1px solid var(--warn-b);border-radius:12px;padding:1.1em 1.3em;
 margin:8px 0 1.8em;font-size:16.5px;color:var(--warn-ink)}
.bigwarn b{color:var(--warn-b)}
/* prev/next */
.prevnext{display:flex;align-items:center;gap:10px;margin:34px 0 8px;padding-top:18px;border-top:1px solid var(--line);flex-wrap:wrap}
.prevnext a{text-decoration:none;font-weight:600;font-size:15px}
.pn-prev{color:var(--soft)} .pn-next{margin-left:auto;color:var(--plum-d)}
.pn-toc{color:var(--jewel);font-size:13.5px}
.pn-next.done{margin-left:auto;color:var(--jewel);font-weight:700}
/* footer */
footer{max-width:var(--maxw);margin:0 auto;padding:26px 24px 70px;border-top:1px solid var(--line);color:var(--soft);font-size:14.5px}
footer .sig{color:var(--plum-d);font-weight:600}
footer .build{margin-top:1.1em;font-size:12.5px;opacity:.85}
footer .ace{color:var(--teal);font-weight:600}
@media(max-width:560px){.hero h1{font-size:32px}.chapter h1{font-size:26px}}
"""

def inject_worksheet_nav():
    """Inject shared banner/top-nav/prev-next into every HAND-BUILT page (idempotent).

    Reports per-marker what it actually did. A re.sub that matches nothing returns the string
    UNCHANGED, so the previous version printed "nav injected" over a silent no-op: workbook.html
    has no BANNER markers and was reported as fully injected while getting 2 of 3 blocks.

    That was harmless only by luck (see HANDBUILT_OPTOUT). One typo'd marker on a new page and
    the build would cheerfully ship a chapter with no navigation. So: count the substitutions,
    and make an intentional omission DECLARE itself instead of looking identical to a mistake.
    """
    missing = []
    for slug, fname in HANDBUILT.items():
        f = HERE / fname
        if not f.exists():
            print(f"  ! {fname} not found -- skipping nav injection")
            missing.append(f"{fname}: FILE NOT FOUND")
            continue
        num = next(i for i, c in enumerate(CHAPTERS, 1) if c[0] == slug)
        t = f.read_text(encoding="utf-8")
        optout = HANDBUILT_OPTOUT.get(slug, set())
        did, skipped = [], []
        for name, repl in (("BANNER", banner()),
                           ("TOPNAV", topnav("", slug)),
                           ("PREVNEXT", prevnext(num, ""))):
            # lambda (not a replacement string) so backslashes/group refs in the HTML are
            # never interpreted by re; default args bind the loop vars per iteration.
            t, k = re.subn(rf"<!--{name}-->.*?<!--/{name}-->",
                           lambda m, _n=name, _r=repl: f"<!--{_n}-->{_r}<!--/{_n}-->",
                           t, flags=re.S)
            if k:
                did.append(name)
            elif name in optout:
                skipped.append(name)
            else:
                missing.append(f"{fname}: <!--{name}--> marker MISSING -- nav NOT injected")
        f.write_text(t, encoding="utf-8")
        note = f"  {fname}: chapter {num}, injected {'+'.join(did) or 'NOTHING'}"
        if skipped:
            note += f"  (opted out by design: {'+'.join(skipped)})"
        print(note)

    if missing:
        print("\n  !! NAV INJECTION INCOMPLETE:")
        for m in missing:
            print(f"     - {m}")
        print("     Either add the markers, or declare the omission in HANDBUILT_OPTOUT.")
        return False
    return True


def main():
    PAGES.mkdir(exist_ok=True)
    CSSOUT.parent.mkdir(parents=True, exist_ok=True)
    CSSOUT.write_text(CSS, encoding="utf-8")
    md = SRC.read_text(encoding="utf-8", errors="replace")
    buckets = split_into_chapters(md)
    for i in range(len(CHAPTERS)):
        out = build_chapter(i, buckets[i])
        if out:
            print(f"  {out.name}: {len(buckets[i])} blocks")
    build_index()
    inject_worksheet_nav()
    print(f"built index.html + {len(CHAPTERS)} chapters · palette=Ren(lavender/jewel/red)")

if __name__ == "__main__":
    main()
