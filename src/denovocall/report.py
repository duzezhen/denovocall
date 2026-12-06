"""Write 06-results/report.html: one offline page with everything in 06-results, read from its tables.

    denovocall-report OUT [LOG]    (re)write OUT/06-results/report.html; LOG, the run's log, adds names and command
"""
import argparse
from collections import Counter, namedtuple
import gzip
from html import escape
from itertools import groupby
import math
from pathlib import Path
import re
import shlex
import sys
import time

from .tsv import read_table

TABLES = ("calls.tsv", "steps.tsv", "transmission.tsv", "truth.tsv")  # shown when present
TRANSMISSION = ("transmitted", "not_transmitted", "uncertain")  # statuses of transmission.tsv, in sorting order
MARKS = {"transmitted": ("●", "good"), "not_transmitted": ("○", "none"), "uncertain": ("?", "warn"),
         "called": ("●", "good"), "filtered": ("○", "crit"), "not in calls.tsv": ("×", "crit")}  # symbol, tone
ORIGINS = ("father", "mother", "unknown")
SAME_EVENT = "same_event_as_"
WHO = ("child", "parents", "father", "mother")  # whose data a reason is about
CUT = 10  # longer alleles and child changes are shown cut
PLACED = {"chrom", "pos", "id", "ref", "alt", "type", "filter", "origin", "child", "father", "mother", "panel",
          "child_site", "child_change"}  # calls.tsv columns with a place on the page; any other comes last

Column = namedtuple("Column", "label tip cell group")  # cell: row -> <td> HTML; group: header over its columns

STYLE = """
:root{--page:#f9f9f7;--surface:#fcfcfb;--ink:#0b0b0b;--ink2:#52514e;--muted:#898781;--grid:#e8e7e1;--axis:#c3c2b7;
--border:rgba(11,11,11,.10);--father:#2a78d6;--mother:#eb6834;--unknown:#c3c2b7;--good:#0ca30c;--warn:#fab219;
--crit:#d03b3b;--gutter:clamp(24px,3vw,64px);--hover:rgba(11,11,11,.03);--mark:rgba(42,120,214,.16);color-scheme:light}
@media (prefers-color-scheme:dark){:root{--page:#0d0d0d;--surface:#1a1a19;--ink:#f0efec;--ink2:#c3c2b7;
--grid:#2c2c2a;--axis:#383835;--border:rgba(255,255,255,.10);--father:#3987e5;--mother:#d95926;--unknown:#5d5c58;
--hover:rgba(255,255,255,.04);--mark:rgba(57,135,229,.26);color-scheme:dark}}
@media (prefers-reduced-motion:no-preference){html{scroll-behavior:smooth}}
*{box-sizing:border-box}
body{margin:0;background:var(--page);color:var(--ink);font:14px/1.55 system-ui,-apple-system,"Segoe UI",Roboto,
sans-serif;font-variant-numeric:tabular-nums}
a{color:inherit;text-decoration:underline;text-decoration-color:var(--axis);text-underline-offset:3px}
a:hover{text-decoration-color:currentColor}
.mono,pre{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;font-size:12px}
nav{position:sticky;top:0;z-index:3;display:flex;gap:4px;align-items:center;padding:8px var(--gutter);
background:color-mix(in srgb,var(--page) 86%,transparent);backdrop-filter:blur(10px);
border-bottom:1px solid var(--border)}
nav a.top{font-weight:600;color:var(--ink);margin-right:12px}nav a.top:hover{background:none}
nav a{color:var(--ink2);text-decoration:none;padding:4px 10px;border-radius:6px;transition:background .15s,color .15s}
nav a:hover{color:var(--ink);background:var(--hover)}nav a.on{color:var(--ink);background:var(--grid)}
.search{margin-left:auto;position:relative}
.search input{width:min(340px,36vw);padding:6px 34px 6px 12px;border:1px solid var(--border);border-radius:8px;
background:var(--surface);color:var(--ink);font:inherit;transition:border-color .15s,box-shadow .15s}
.search input:focus{outline:none;border-color:var(--father);box-shadow:0 0 0 3px var(--mark)}
.search kbd{position:absolute;right:8px;top:6px;font:11px/18px ui-monospace,monospace;color:var(--muted);
border:1px solid var(--border);border-radius:4px;padding:0 5px}
main{padding:0 var(--gutter) 96px}
header{padding:48px 0 0}
.eyebrow{color:var(--muted);font-size:13px;letter-spacing:.02em}
h1{font-size:32px;line-height:1.2;font-weight:600;letter-spacing:-.02em;margin:6px 0 8px}
.facts{display:flex;flex-wrap:wrap;gap:20px 56px;margin:28px 0 0;padding:20px 0;border-block:1px solid var(--grid)}
.fact .v{font-size:26px;font-weight:600;line-height:1.2}
.fact .v small{font-size:15px;font-weight:400;color:var(--muted)}.fact .l{color:var(--ink2);font-size:13px}
.split{display:flex;gap:2px;width:220px;height:8px;margin:11px 0 10px}.split i{border-radius:4px}
.dot{display:inline-block;width:8px;height:8px;border-radius:50%;margin:0 5px 1px 0}
.father{--c:var(--father)}.mother{--c:var(--mother)}.unknown{--c:var(--unknown)}.dot,.split i{background:var(--c)}
.meta{color:var(--muted);font-size:13px;margin:14px 0 0}.meta a{color:var(--ink2)}
details.cmd{margin-top:6px;font-size:13px}details.cmd summary{color:var(--ink2)}
details.cmd summary::after{content:" \\203A"}details.cmd[open] summary::after{content:" \\2039"}
details.cmd pre{white-space:pre-wrap;word-break:break-all;background:var(--surface);border:1px solid var(--border);
border-radius:8px;padding:12px 14px;color:var(--ink2);margin:10px 0 0}
section{margin-top:64px;scroll-margin-top:64px}
h2{display:flex;gap:10px;align-items:baseline;font-size:20px;font-weight:600;letter-spacing:-.01em;margin:0}
h2 .n{color:var(--muted);font-size:14px;font-weight:400}
.lead{color:var(--ink2);margin:4px 0 0}
.key{display:flex;flex-wrap:wrap;align-items:baseline;gap:4px 18px;color:var(--ink2);font-size:13px;margin:10px 0 14px}
.key b{color:var(--ink);font-weight:500}
.card{width:100%;background:var(--surface);border:1px solid var(--border);border-radius:10px;
overflow:hidden}
.lead+.card{margin-top:14px}
.scroll{overflow:auto;max-height:calc(100vh - 140px);scrollbar-color:var(--axis) transparent}
table{border-collapse:collapse;font-size:13px;width:100%}col.gap{border-left:1px solid var(--grid)}
th{position:sticky;top:0;z-index:1;background:var(--surface);text-align:center;font-weight:500;padding:0;
border-bottom:1px solid var(--axis);white-space:nowrap}
tr.groups th{height:38px;padding:2px 6px;font-size:10.5px;line-height:1.25;letter-spacing:.04em;white-space:normal;
text-transform:uppercase;color:var(--muted);border-bottom:1px solid var(--grid)}
tr.groups+tr th{top:38px}
th button{all:unset;display:block;box-sizing:border-box;width:100%;padding:8px 6px;color:var(--ink2);cursor:pointer}
th button:hover,th button:focus-visible{color:var(--ink);background:var(--hover)}
th[aria-sort] button::after{font-size:9px;margin-left:4px}
th[aria-sort=ascending] button::after{content:"\\25B2"}th[aria-sort=descending] button::after{content:"\\25BC"}
td{padding:6px;border-bottom:1px solid var(--grid);white-space:nowrap;text-align:center}
td.pos{white-space:normal;max-width:16ch}td.num{min-width:4.5em}td.good,td.none,td.warn,td.crit{min-width:6em}
tbody tr:last-child td{border-bottom:0}tbody tr{transition:background .12s}tbody tr:hover{background:var(--hover)}
tr[id]{scroll-margin:120px 0}tr:target{animation:flash 1.6s ease-out}@keyframes flash{from{background:var(--mark)}}
.den,.quiet,.dim{color:var(--muted)}
.mark{display:inline-block;width:1.2em}.good .mark{color:var(--good)}.warn .mark{color:var(--warn)}
.crit .mark{color:var(--crit)}.none .mark{color:var(--muted)}td .h{color:var(--muted);margin-left:6px}
.cut{display:inline-block;max-width:9ch;overflow:hidden;text-overflow:ellipsis;vertical-align:bottom}
.empty{color:var(--muted);margin:14px 0 0}
details.group{background:var(--surface);border:1px solid var(--border);border-radius:10px;margin:10px 0 0;
overflow:hidden;transition:opacity .15s}
details.group.miss{opacity:.4}
details.group .card{border:0;border-radius:0}
details summary{list-style:none;cursor:pointer}details summary::-webkit-details-marker{display:none}
details.group summary{display:flex;flex-wrap:wrap;gap:6px 12px;align-items:baseline;padding:12px 16px;
transition:background .12s}
details.group summary:hover{background:var(--hover)}
details.group summary::before,details.notes summary::before{content:"\\203A";color:var(--muted);display:inline-block;
width:10px;transition:transform .15s}
details[open].group summary::before,details[open].notes summary::before{transform:rotate(90deg)}
details.group[open] summary{border-bottom:1px solid var(--grid)}
summary .n{font-weight:600}summary .why{color:var(--ink2);font-size:13px}
.chip{font:12px ui-monospace,SFMono-Regular,Menlo,monospace;background:var(--page);border:1px solid var(--border);
border-radius:6px;padding:1px 7px}
.notes-list{margin-top:14px}
.card.steps{width:100%;padding:4px 0}
.step>summary,.step>.row{display:grid;grid-template-columns:130px minmax(260px,1.1fr) minmax(320px,2fr) 96px 88px;
gap:0 16px;align-items:center;padding:10px 22px}
.step+.step{border-top:1px solid var(--grid)}.step>summary:hover{background:var(--hover)}
.step .name{font-weight:500}.step .why{color:var(--ink2)}
.step>summary .name::after{content:" \\203A";color:var(--muted);display:inline-block;margin-left:4px;
transition:transform .15s}
.step[open]>summary .name::after{transform:rotate(90deg)}
.step .bar{align-self:stretch;display:flex;align-items:center;
background:linear-gradient(to right,var(--grid) 1px,transparent 1px) 0 0/calc(100% / var(--d)) 100% repeat-x}
.axis .bar{background:none;position:relative;height:18px;font-size:11px;color:var(--muted)}
.axis .bar b{position:absolute;font-weight:400;transform:translateX(-50%)}
.axis .bar b:last-child{transform:none;right:0}
.axis{color:var(--muted);font-size:11px;letter-spacing:.04em;text-transform:uppercase}
.step .bar i{display:block;height:10px;border-radius:5px;background:var(--axis);width:var(--w);
animation:grow .8s cubic-bezier(.2,.7,.2,1) both}
.step:last-child .bar i{background:var(--ink)}.step:last-child .left{font-weight:600}
.step .left,.step .gone{text-align:right}.step .left{font-weight:500}.step .gone{color:var(--muted)}
.step ul{list-style:none;margin:0;padding:0 22px 10px}
.step li{display:grid;grid-template-columns:130px minmax(260px,1.1fr) minmax(320px,2fr) 96px 88px;gap:0 16px;
padding:4px 0;font-size:13px;color:var(--ink2)}
.step li.first{border-top:1px solid var(--grid);margin-top:4px;padding-top:8px}
.step li .who{color:var(--muted);font-size:11px;letter-spacing:.04em;text-transform:uppercase;padding-top:2px}
.step li .rule{grid-column:3 / 5;color:var(--muted);font-size:12px}.step li .gone{grid-column:5}
@media (prefers-reduced-motion:reduce){.steps .bar i{animation:none}}@keyframes grow{from{width:0}}
details.notes{border-top:1px solid var(--grid)}details.notes:last-child{border-bottom:1px solid var(--grid)}
details.notes summary{padding:12px 0;font-weight:500}
dl{display:grid;grid-template-columns:max-content 1fr;gap:6px 28px;margin:0 0 16px 18px}
dt{font:12px/1.7 ui-monospace,SFMono-Regular,Menlo,monospace}dd{margin:0;color:var(--ink2)}
#tip{white-space:pre-line;position:fixed;z-index:4;max-width:380px;padding:8px 11px;border-radius:8px;background:var(--surface);
color:var(--ink);border:1px solid var(--border);font-size:12px;line-height:1.5;pointer-events:none;
word-break:break-word;box-shadow:0 6px 24px rgba(0,0,0,.12);opacity:0;transition:opacity .12s}
#tip.on{opacity:1}
@media print{nav,#tip{display:none}.scroll{max-height:none;overflow:visible}th{position:static}
td[data-h]::after{content:" " attr(data-h);color:var(--muted)}.cut{max-width:none}}
"""

SCRIPT = """
const q = document.getElementById('q'), tip = document.getElementById('tip');
const order = new Intl.Collator(undefined, {numeric: true});
const WHOLE = /^(chr[0-9a-z]+|transmitted|uncertain|called|filtered)$/i;
for (const b of document.querySelectorAll('tbody')) [...b.rows].forEach((r, i) => {
  r.dataset.i = i;
  r.words = r.dataset.s.toLowerCase().split('\\t');
});
function filter() {  // rows with every term: a chromosome or status matches a whole value, others any part
  const terms = q.value.trim().toLowerCase().split(/\\s+/).filter(Boolean), on = terms.length > 0;
  const hit = r => terms.every(t => r.words.some(w => WHOLE.test(t) ? w === t : w.includes(t)));
  const count = (n, k) => n.textContent = on ? `${k.toLocaleString()} of ${n.dataset.total}` : n.dataset.total;
  const shown = new Map();
  for (const b of document.querySelectorAll('tbody')) {
    let k = 0;
    for (const r of b.rows) { r.hidden = on && !hit(r); k += !r.hidden; }
    const group = b.closest('details'), section = b.closest('section');
    if (group) {  // groups with hits open while searching, and close again as they were
      count(group.querySelector('.n'), k);
      group.classList.toggle('miss', on && !k);
      if (on && group.dataset.was === undefined) group.dataset.was = group.open ? 1 : '';
      group.open = on ? k > 0 : !!group.dataset.was;
      if (!on) delete group.dataset.was;
    }
    shown.set(section, (shown.get(section) || 0) + k);
  }
  for (const [section, k] of shown) count(section.querySelector('h2 .n'), k);
}
q.addEventListener('input', filter);
addEventListener('keydown', e => {
  if (e.key === '/' && e.target !== q) { e.preventDefault(); q.focus(); }
  else if (e.key === 'Escape' && e.target === q) { q.value = ''; filter(); q.blur(); }
});
function sort(th) {  // up, down, then as in the file
  const body = th.closest('table').tBodies[0], i = th.cellIndex;
  const next = {ascending: 'descending', descending: 'none'}[th.getAttribute('aria-sort')] || 'ascending';
  for (const h of th.parentNode.cells) h.removeAttribute('aria-sort');
  if (next !== 'none') th.setAttribute('aria-sort', next);
  const key = r => r.cells[i].dataset.k ?? r.cells[i].textContent, d = next === 'descending' ? -1 : 1;
  body.append(...[...body.rows].sort((a, b) => next === 'none' ? a.dataset.i - b.dataset.i
                                                                : d * order.compare(key(a), key(b))));
}
function reveal() {  // show the row of #ID, opening its group and clearing a search that hides it
  let r;
  try { r = document.getElementById(decodeURIComponent(location.hash.slice(1))); } catch { return; }
  if (!r || r.tagName !== 'TR') return;
  if (r.hidden) { q.value = ''; filter(); }
  const group = r.closest('details');
  if (group) group.open = true;
  r.scrollIntoView({block: 'center'});
}
document.addEventListener('click', e => {
  const b = e.target.closest('th button'), a = e.target.closest('a[href^="#"]');
  if (b) sort(b.parentNode);
  if (a && a.hash === location.hash) reveal();
});
addEventListener('hashchange', reveal);
const links = new Map([...document.querySelectorAll('nav a:not(.top)')].map(a => [a.hash.slice(1), a]));
const seen = new IntersectionObserver(es => es.forEach(e => e.isIntersecting &&
  links.forEach((a, id) => a.classList.toggle('on', id === e.target.id))), {rootMargin: '-35% 0px -60% 0px'});
document.querySelectorAll('section').forEach(s => seen.observe(s));
let tipped = null;
function show(e) {  // the tooltip of the [data-tip] under the pointer (next to it) or focused (under it)
  const t = e.target.closest?.('[data-tip]');
  if (t !== tipped) { tipped = t; if (t) tip.textContent = t.dataset.tip; }
  tip.classList.toggle('on', !!t);
  if (!t) return;
  const r = t.getBoundingClientRect(), w = tip.offsetWidth, h = tip.offsetHeight;
  const x = e.type === 'focusin' ? r.left : e.clientX + 14, y = e.type === 'focusin' ? r.bottom + 6 : e.clientY + 18;
  tip.style.left = `${Math.max(8, Math.min(x, innerWidth - w - 8))}px`;
  tip.style.top = `${y + h + 8 > innerHeight ? (e.type === 'focusin' ? r.top : e.clientY) - h - 10 : y}px`;
}
document.addEventListener('mousemove', show);
document.addEventListener('focusin', show);
addEventListener('scroll', () => { tipped = null; tip.classList.remove('on'); }, true);
addEventListener('beforeprint', () => document.querySelectorAll('details').forEach(d => d.open = true));
reveal();
"""


def read_command(log):
    """Return the command of the run whose log is LOG (its last Command: line)."""
    commands = re.findall(r"\] Command: (.*)", Path(log).read_text())
    if not commands:
        raise ValueError(f"{log}: no Command: line; is it a denovocall log?")
    return commands[-1]


def read_names(command):
    """Return {role: name} from the --child/--father/--mother options of COMMAND, and the FASTA of --reference."""
    words = shlex.split(command)
    return {w[2:]: words[i + 1] for i, w in enumerate(words[:-1]) if w in ("--child", "--father", "--mother", "--reference")}


def count_records(vcf):
    """Return the number of records in the gzipped VCF."""
    with gzip.open(vcf, "rt") as f:
        return sum(1 for line in f if not line.startswith("#"))


def count(n, word):
    """Return "1 call" or "2 calls"."""
    return f"{n:,} {word}{'' if n == 1 else 's'}"


def describe_columns(notes, fields):
    """Return the note of each column, from the notes whose words are all columns ("child father mother")."""
    return {f: text for words, text in notes.items() if set(words.split()) <= set(fields) for f in words.split()}


def format_locus(row):
    """Return the chrom:pos cell; a long contig name (e.g. chr14_GL000194v1_random) may break after the colon."""
    if row["chrom"] == ".":
        return "<td>.</td>"
    wrap = "<wbr>" if len(row["chrom"]) > CUT else ""
    return f'<td class="pos">{escape(row["chrom"])}:{wrap}{escape(row["pos"])}</td>'


def locate(row):
    return f"{row['chrom']}:{row['pos']}" if row["chrom"] != "." else "."


def list_words(row, *more):
    """Return what search matches in ROW: its values, chrom:pos and MORE."""
    return [*row.values(), locate(row), *more]


def attribute(name, value):
    return f' {name}="{escape(value)}"' if value else ""


def format_text(value, tone=""):
    """Return a cell of VALUE; a long one is shown cut, whole in the tooltip, search, copy and print."""
    if len(value) <= CUT:
        return f"<td{attribute('class', tone)}>{escape(value)}</td>"
    return (f'<td{attribute("class", tone)} data-tip="{escape(value)}" tabindex="0"><span class="cut">{escape(value)}</span></td>')


def format_reads(value, tone=""):
    """Return a right-aligned count cell, "11/22" with the denominator muted."""
    a, slash, b = value.partition("/")
    return f'<td class="num {tone}">{escape(a)}<span class="den">{slash}{escape(b)}</span></td>'


def format_alleles(row):
    ref, alt = row["ref"], row["alt"]
    shown = lambda x: f'<span class="cut">{escape(x)}</span>' if len(x) > CUT else escape(x)
    tip = f' data-tip="{escape(ref)} → {escape(alt)}" tabindex="0"' if max(len(ref), len(alt)) > CUT else ""
    return f'<td class="mono"{attribute("data-k", f"{ref} {alt}")}{tip}>{shown(ref)} → {shown(alt)}</td>'


def format_link(value):
    """Return a cell linking to the row of the calls.tsv id VALUE."""
    return f'<td class="mono"><a href="#{escape(value)}">{escape(value)}</a></td>' if value != "." else "<td>.</td>"


def format_mark(word, text, tip="", more=""):
    """Return a cell with the symbol of WORD (a status) and TEXT (HTML)."""
    mark, tone = MARKS[word]
    return f'<td class="{tone}"{attribute("data-tip", tip)}{more}><span class="mark">{mark}</span>{text}</td>'


def format_offspring(row):
    """Return the cell for one offspring: status and reads; the haplotypes too where the reads tell
    nothing (none, or no informative read) or the status is uncertain."""
    if row is None:
        return '<td class="dim">.</td>'
    status, reads, haplotypes = row["status"], row.get("reads", "."), row.get("haplotypes", ".")
    weak = reads == "." or reads.endswith("/0") or status == "uncertain"
    text = escape(reads) if reads != "." or haplotypes == "." else ""
    if weak and haplotypes != ".":
        text += f'<span class="h">{escape(haplotypes)}</span>'
    allele = {"1": "candidate allele", "0": "other allele", ".": "unclear"}
    assembly = " · ".join(f"H{i} {allele[h]}" for i, h in enumerate(haplotypes.split("|"), 1))
    lines = ["Assembly: " + (assembly if "|" in haplotypes else "not assessed")]
    if reads != ".":
        label = "Unique reads" if "diploid_reads" in row else "Reads"
        lines.append(f"{label}: {reads} support the candidate")
    for target, label in (("diploid", "Diploid BAM"), ("reference", "Reference BAM")):
        if target + "_reads" in row:
            value = row[target + "_reads"]
            evidence = f"{value} ({row[target + '_status']})" if value != "." else "not assessed"
            lines.append(f"{label}: {evidence}")
    more = attribute("data-k", f"{TRANSMISSION.index(status)} {reads}")
    more += "" if weak else attribute("data-h", haplotypes)
    return format_mark(status, text, "\n".join(lines), more)


def list_call_columns(fields, tips):
    """Return the variant and trio evidence columns shared by both candidate tables."""
    tip = lambda *f: " · ".join(dict.fromkeys(tips[x] for x in f if x in tips))
    variant = "Variant (reference)"
    columns = [Column("chrom:pos", tip("chrom", "pos"), format_locus, variant),
               Column("ref → alt", tip("ref", "alt"), format_alleles, variant),
               Column("type", tip("type"), lambda r: f"<td>{escape(r['type'])}</td>", variant),
               Column("id", tip("id"), lambda r: f'<td class="mono dim">{escape(r["id"])}</td>', variant)]
    columns.append(Column("origin", tip("origin"), lambda r: f'<td><i class="dot {escape(r["origin"])}"></i>{escape(r["origin"])}</td>', "Haplotype of origin"))
    columns += [Column(f, tip(f), lambda r, f=f: format_reads(r[f], "" if f == "child" else "quiet"), "Reads, new allele / informative") for f in ("child", "father", "mother")]
    if "panel" in fields:
        columns.append(Column("panel", tip("panel"), lambda r: format_reads(r["panel"], "quiet"), "Panel haplotypes"))
    return columns


def list_site_columns(fields, tips):
    """Return the child-haplotype columns and any calls.tsv column without a place."""
    columns = [Column("child_site", tips.get("child_site", ""),
                      lambda r: f'<td class="mono dim">{escape(r["child_site"])}</td>', "On the child haplotype"),
               Column("child_change", tips.get("child_change", ""),
                      lambda r: format_text(r["child_change"], "mono dim"), "On the child haplotype")]
    return columns + [Column(escape(f), tips.get(f, ""), lambda r, f=f: format_text(r[f]), "Other") for f in fields if f not in PLACED]


def list_offspring_columns(calls, transmission):
    """Return a column per offspring of TRANSMISSION (rows of transmission.tsv) and one counting them, the
    offspring names, the transmission rows of each call ({id: {name: row}}) and the calls transmitted to any."""
    names, by_call = list(dict.fromkeys(r["offspring"] for r in transmission)), {}
    for r in transmission:
        by_call.setdefault(r["id"], {})[r["offspring"]] = r
    passed = {c["id"]: sum(t["status"] == "transmitted" for t in by_call.get(c["id"], {}).values()) for c in calls}
    group, columns = "Offspring, status · reads", []
    for o in names:
        k = sum(by_call.get(c["id"], {}).get(o, {}).get("status") == "transmitted" for c in calls)
        columns.append(Column(escape(o), f"{o}: {k} of {count(len(calls), 'candidate')} with the allele in this offspring", lambda r, o=o: format_offspring(by_call.get(r["id"], {}).get(o)), group))
    columns.append(Column("total", "offspring the call is transmitted to", lambda r: format_reads(f"{passed[r['id']]}/{len(names)}"), group))
    return columns, names, by_call, sum(1 for v in passed.values() if v)


def format_table(columns, rows, words, anchored=False):
    """Return a table of ROWS under COLUMNS, with a header row of their groups if they have any.
    WORDS(row) are the values search matches; ANCHORED rows get their id as anchor."""
    if not rows:
        return '<p class="empty">None.</p>'
    groups = [(g, len(list(cs))) for g, cs in groupby(columns, key=lambda c: c.group)]
    cols = "".join(f'<col span="{n}"{" class=gap" if i else ""}>' for i, (_, n) in enumerate(groups))
    head = ('<tr class="groups">' + "".join(f'<th colspan="{n}">{escape(g)}</th>' for g, n in groups) + "</tr>" if any(c.group for c in columns) else "")
    head += "<tr>" + "".join(f'<th{attribute("data-tip", c.tip)}><button type="button">{c.label}</button></th>' for c in columns) + "</tr>"
    body = "".join(f'<tr{attribute("id", r["id"] if anchored else "")}{attribute("data-s", chr(9).join(words(r)))}>' + "".join(c.cell(r) for c in columns) + "</tr>" for r in rows)
    return f'<div class="card"><div class="scroll"><table><colgroup>{cols}</colgroup><thead>{head}</thead><tbody>{body}</tbody></table></div></div>'


def format_section(anchor, title, total, lead, content):
    """Return a section; TOTAL (None for none) is the row count shown by the title."""
    n = f'<span class="n" data-total="{total:,}">{total:,}</span>' if total is not None else ""
    return f'<section id="{anchor}"><h2>{title}{n}</h2><p class="lead">{lead}</p>{content}</section>'


def format_groups(rows, columns, reasons, words=list_words):
    """Return the rows that are not PASS, one closed group per filter value (same_event_as_ID as one)."""
    groups = {}
    for row in rows:
        key = tuple(SAME_EVENT + "ID" if x.startswith(SAME_EVENT) else x for x in row["filter"].split(";"))
        groups.setdefault(key, []).append(row)
    sections = []
    for key, group in sorted(groups.items(), key=lambda item: -len(item[1])):
        group_columns = columns
        if SAME_EVENT + "ID" in key:
            def kept_call(row):
                reason = next(x for x in row["filter"].split(";") if x.startswith(SAME_EVENT))
                return format_link(reason[len(SAME_EVENT):])
            group_columns = [*columns, Column("same event as", "Kept call", kept_call, "On the reference")]
        chips = "".join(f'<span class="chip">{escape(x)}</span>' for x in key)
        why = escape("; ".join(reasons.get(x, "") for x in key))
        sections.append(f'<details class="group"><summary>{chips}<span class="n" data-total="{len(group):,}">'
                        f'{len(group):,}</span><span class="why">{why}</span></summary>'
                        + format_table(group_columns, group, words, True) + "</details>")
    return "".join(sections) or '<p class="empty">None.</p>'


def format_fact(value, label):
    return f'<div class="fact"><div class="v">{value}</div><div class="l">{label}</div></div>'


def format_origins(calls):
    """Return the fact of the haplotype of origin of CALLS: a split bar with its counts."""
    n = Counter(r["origin"] for r in calls)
    bar = "".join(f'<i class="{o}" style="flex:{n[o]}"></i>' for o in ORIGINS if n[o])
    legend = " &nbsp;".join(f'<i class="dot {o}"></i>{o} {n[o]:,}' for o in ORIGINS if n[o])
    return f'<div class="fact"><div class="split">{bar}</div><div class="l">haplotype of origin: {legend}</div></div>'


def format_steps(notes, steps):
    """Return the filters section: one row per step of steps.tsv, with the candidates left (a bar on a log scale
    and the number) and removed; a step with several reasons opens to the count of each."""
    decades, stages = max(1, math.ceil(math.log10(max(1, int(steps[0]["left"]))))), {}  # the axis: 1 to 10^decades
    for r in steps:
        stages.setdefault(r["stage"], []).append(r)
    ticks = "".join(f'<b style="left:{100 * k / decades:.2f}%">{format_power(k)}</b>' for k in range(1, decades + 1))
    rows = [f'<div class="step axis"><div class="row"><span></span><span>removed because</span>'
            f'<span class="bar">{ticks}</span><span class="left">left</span><span class="gone">removed</span>'
            "</div></div>"]
    for stage, rs in stages.items():
        left, gone = int(rs[-1]["left"]), sum(int(r["removed"]) for r in rs)
        width = max(.4, 100 * math.log10(left) / decades) if left else 0
        name = "Candidates" if stage == "input" else stage.capitalize()
        row = (f'<span class="name">{escape(name)}</span>'
               f'<span class="why">{escape(notes.get(f"stage {stage}", ""))}</span>'
               f'<span class="bar"><i style="--w:{width:.1f}%"></i></span><span class="left">{left:,}</span>'
               f'<span class="gone">{f"−{gone:,}" if gone else ""}</span>')
        if len(rs) == 1:
            rows.append(f'<div class="step"><div class="row">{row}</div></div>')
            continue
        described = [(*describe_reason(notes, r["reason"]), r) for r in rs]
        reasons = "".join(format_reasons(who, list(g)) for who, g in groupby(described, key=lambda x: x[0]))
        rows.append(f'<details class="step"><summary>{row}</summary><ul>{reasons}</ul></details>')
    lead = "Candidates left after each step."
    return format_section("filters", "Filters", None, lead, f'<div class="card steps" style="--d:{decades}">{"".join(rows)}</div>')


def format_power(k):
    """Return 10^K as 10, 100, 1k, 10k, ..., 1M."""
    return f"{10 ** k:,}" if k < 3 else f"{10 ** (k % 3)}{'kMG'[k // 3 - 1]}"


def format_reasons(who, described):
    """Return the lines of consecutive reasons about WHO: (who, why, thresholds, steps.tsv row) each; WHO is named
    on the first."""
    return "".join(f'<li{attribute("class", "first" if i == 0 else "")}{attribute("data-tip", r["reason"])}>'
                   f'<span class="who">{escape(who) if i == 0 else ""}</span><span>{escape(why)}</span>'
                   f'<span class="rule">{format_rule(rule)}</span>'
                   f'<span class="gone">−{int(r["removed"]):,}</span></li>'
                   for i, (_, why, rule, r) in enumerate(described))


def format_rule(rule):
    """Return the thresholds of a reason; one line per part when each part has its own label (SNV: ...; indel: ...)."""
    parts = rule.split("; ")
    labelled = len(parts) > 1 and all(re.match(r"\w+: ", x) for x in parts)
    return "<br>".join(map(escape, parts)) if labelled else escape(rule)


def describe_reason(notes, reason):
    """Return (whose data, why, thresholds) of a steps.tsv reason from its note "WHO: why (thresholds)"; ROLE_
    reasons are named for the parent."""
    role = re.match("(father|mother)_", reason)
    text = typeset(notes.get(f"reason {re.sub('^(father|mother)_', 'ROLE_', reason)}", ""))
    text = text.replace("ROLE", role[1]) if role else text
    who, _, rest = text.partition(": ")
    who, text = (who, rest) if who in WHO else ("", text)
    why, _, rule = text.partition(" (") if text.endswith(")") else (text, "", "")
    return who, why, rule.removesuffix(")")


def typeset(text):
    """Return TEXT with >=, <= and 100x written as ≥, ≤ and 100×."""
    return re.sub(r"(\d)x\b", "\\1×", text.replace(">=", "≥").replace("<=", "≤"))


def format_truth_cell(field, value):
    if field == "id":
        return format_link(value)
    return format_text(value, "mono") if field in ("ref", "alt") else f"<td>{escape(value)}</td>"


def format_truth(notes, fields, truth):
    """Return the truth section, each allele called (its calls.tsv row is PASS), filtered (its row is not) or
    not in calls.tsv, and the number called."""
    word = lambda r: "called" if r["filter"] == "PASS" else "filtered" if r["id"] != "." else "not in calls.tsv"
    tips = describe_columns(notes, fields)
    columns = [Column("result", "called if its calls.tsv row is PASS", lambda r: format_mark(word(r), word(r)), "")]
    columns += [Column(escape(f), tips.get(f, ""), lambda r, f=f: format_truth_cell(f, r[f]), "") for f in fields]
    found = sum(r["filter"] == "PASS" for r in truth)
    lead = f"{found:,} of {count(len(truth), 'truth allele')} called."
    return format_section("truth", "Truth", len(truth), lead, format_table(columns, truth, lambda r: list_words(r, word(r)))), found


def format_notes(tables):
    """Return the Columns section: the ## notes of each table, one closed block each."""
    blocks = "".join(f'<details class="notes"><summary>{name}</summary><dl>'
                     + "".join(f"<dt>{escape(w)}</dt><dd>{escape(typeset(text))}</dd>" for w, text in t[0].items())
                     + "</dl></details>" for name, t in tables.items())
    return (f'<section id="columns"><h2>Columns</h2><p class="lead">The ## lines at the top of each table.</p><div class="notes-list">{blocks}</div></section>')


def write_report(results, names=None, command=None):
    """Write RESULTS/report.html from the tables in RESULTS. NAMES ({role: name}, and "reference": its FASTA) and
    COMMAND are the run's."""
    tables = {f: read_table(results / f) for f in TABLES if (results / f).exists()}
    notes, fields, rows = tables["calls.tsv"]
    if "filter" not in fields:
        raise ValueError(f"{results / 'calls.tsv'}: no filter column; rerun denovocall to rewrite the tables")
    calls = [r for r in rows if r["filter"] == "PASS"]
    records = count_records(results / "calls.vcf.gz")
    if records != len(calls):
        raise ValueError(f"{results}: calls.vcf.gz has {records} records but calls.tsv {len(calls)} PASS rows")
    tips, types = describe_columns(notes, fields), Counter(r["type"] for r in calls)
    reasons = {words.split()[1]: text for words, text in notes.items() if words.startswith("filter ")}
    facts = [format_fact(f"{len(calls):,}", " · ".join(["call" if len(calls) == 1 else "calls",
                                                        *(f"{types[t]:,} {t}" for t in ("SNV", "indel") if types[t])])),
             *([format_origins(calls)] if calls else [])]
    columns, words, offspring = list_call_columns(fields, tips), list_words, []
    filtered = [r for r in rows if r["filter"] != "PASS"]
    others = list_call_columns(fields, tips)
    key = []
    if "transmission.tsv" in tables:
        t_notes, _, transmission = tables["transmission.tsv"]
        more, offspring, by_call, k = list_offspring_columns(calls, transmission)
        columns += more
        if any(r["id"] in by_call for r in filtered):
            others += list_offspring_columns(filtered, transmission)[0]
        words = lambda r: list_words(r, *(v for t in by_call.get(r["id"], {}).values() for v in t.values()),
                                     *(t["status"].replace("_", " ") for t in by_call.get(r["id"], {}).values()))
        if calls and offspring:
            facts.append(format_fact(f"{k:,}<small> / {len(calls):,}</small>", f"transmitted to ≥ 1 of {len(offspring)} offspring"))
        if calls:
            key += ["<b>offspring</b>", *(f'<span class="{MARKS[s][1]}"><span class="mark">{MARKS[s][0]}</span>{s.replace("_", " ")}</span>' for s in TRANSMISSION)]
            key += ["H1|H2 haplotypes in grey where reads tell nothing"] if "haplotypes" in t_notes else []
    columns += list_site_columns(fields, tips)
    others += list_site_columns(fields, tips)
    sections = [format_steps(tables["steps.tsv"][0], tables["steps.tsv"][2])] if "steps.tsv" in tables else []
    sections += [format_section("calls", "Calls", len(calls), "The records of calls.vcf.gz; all have filter PASS.",
                               (f'<div class="key">{"".join(f"<span>{k}</span>" for k in key)}</div>' if key else "")
                               + format_table(columns, calls, words, True)),
                format_section("other", "Other candidates", len(rows) - len(calls),
                               "Rows of calls.tsv that are not calls, by filter.",
                               format_groups(filtered, others, reasons, words))]
    if "truth.tsv" in tables:
        section, found = format_truth(*tables["truth.tsv"])
        total = len(tables["truth.tsv"][2])
        sections.append(section)
        facts.append(format_fact(f"{found:,}<small> / {total:,}</small>", "truth alleles called"))
    sections.append(format_notes(tables))
    return write_page(results, names or {}, command, tables, facts, sections)


def write_page(results, names, command, tables, facts, sections):
    """Write the page around FACTS and SECTIONS, with the run's names, files and command."""
    child = names.get("child")
    title = escape(child or results.parent.name)
    parents = f" · father {escape(names['father'])} · mother {escape(names['mother'])}" if child else ""
    if "reference" in names:
        parents += f" · on {escape(re.sub(r'[.](fa|fasta|fna)([.]gz)?$', '', Path(names['reference']).name))}"
    files = ["calls.vcf.gz", *tables]
    written = time.strftime("%Y-%m-%d %H:%M", time.localtime(max((results / f).stat().st_mtime for f in files)))
    meta = [f"Results of {written}", *(f'<a href="{f}">{f}</a>' for f in files)]
    command = (f'<details class="cmd"><summary>Command</summary><pre>{escape(command)}</pre></details>' if command else "")
    links = [("filters", "Filters", "steps.tsv"), ("calls", "Calls", ""), ("other", "Other candidates", ""), ("truth", "Truth", "truth.tsv"), ("columns", "Columns", "")]
    links = "".join(f'<a href="#{a}">{t}</a>' for a, t, needs in links if not needs or needs in tables)
    page = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{title} de novo calls</title><style>{STYLE}</style></head><body>
<nav><a class="top" href="#" title="Back to top">{title}</a>{links}<label class="search"><input id="q" type="search"
placeholder="Filter rows: position, allele, id" aria-label="Filter rows" autocomplete="off"><kbd>/</kbd></label></nav>
<main><header><div class="eyebrow">De novo calls{parents}</div><h1>{title}</h1>
<div class="facts">{"".join(facts)}</div><p class="meta">{" · ".join(meta)}</p>{command}</header>
{"".join(sections)}
</main><div id="tip" role="tooltip"></div><script>{SCRIPT}</script></body></html>
"""
    tmp = results / "report.html.tmp"
    tmp.write_text(page)
    tmp.replace(results / "report.html")
    return results / "report.html"


def main():
    """The denovocall-report command."""
    p = argparse.ArgumentParser(prog="denovocall-report", description="Rewrite OUT/06-results/report.html from the tables.")
    p.add_argument("out", metavar="OUT", type=Path, help="output directory of the run")
    p.add_argument("log", metavar="LOG", nargs="?", help="log of the run, for the names and the command")
    a = p.parse_args()
    try:
        command = a.log and read_command(a.log)
        print(write_report(a.out / "06-results", command and read_names(command), command))
    except (ValueError, OSError) as e:
        sys.exit(f"Error: {e}")
