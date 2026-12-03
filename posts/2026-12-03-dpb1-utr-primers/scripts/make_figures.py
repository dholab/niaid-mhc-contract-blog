#!/usr/bin/env python3
"""Primer-binding figures for the DPB1 UTR primer post.

Pure Python 3 (standard library only). Run from the post folder:

    python3 scripts/make_figures.py

Reads   data/dpb1_genomic.fasta, data/primers.tsv
Writes  figures/*.svg and data/primer_mismatches.tsv
"""
from __future__ import annotations

import csv
import re
from html import escape
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
DATA, FIGS = HERE / "data", HERE / "figures"

IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "S": "CG",
         "W": "AT", "K": "GT", "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT",
         "V": "ACG", "N": "ACGT"}
COMP = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def read_fasta(path: Path) -> dict[str, str]:
    seqs, name = {}, None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split("|")[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line.strip().upper())
    return {k: "".join(v) for k, v in seqs.items()}


def read_primers(path: Path) -> dict[str, dict]:
    with path.open() as f:
        return {r["name"]: r for r in csv.DictReader(f, delimiter="\t")}


# Display labels: haplotype / genome, then allele or locus
LABELS = {
    "MCM_M1": ("MCM M1", "Mafa-DPB1*19:03"),
    "MCM_M2": ("MCM M2", "Mafa-DPB1*20:01"),
    "MCM_M3": ("MCM M3", "Mafa-DPB1*09:02"),
    "MCM_M4": ("MCM M4", "Mafa-DPB1*03:03"),
    "MCM_M5": ("MCM M5", "Mafa-DPB1*04:01:01:01"),
    "MCM_M6": ("MCM M6", "Mafa-DPB1*04:01:01:02"),
    "MCM_M7": ("MCM M7", "Mafa-DPB1*03:03:01:02"),
    "T2T-MFA8": ("Cyno ref.", "T2T-MFA8"),
    "T2T-MMU8": ("Rhesus ref.", "T2T-MMU8"),
    "Mmul_10": ("Rhesus ref.", "Mmul_10"),
}
MACAQUE = list(LABELS)
REF = "MCM_M4"  # display reference for the alignments

# ---------------------------------------------------------------- matching

def site_mismatches(window: str, site: str) -> list[int]:
    """Indices where plus-strand `window` does not match plus-strand `site` (IUPAC aware)."""
    return [i for i, (w, s) in enumerate(zip(window, site)) if w not in IUPAC[s]]


def best_hit(seq: str, site: str) -> tuple[int, list[int]]:
    """Best ungapped hit of a plus-strand binding site; returns (0-based start, mismatch idx)."""
    best = (-1, list(range(len(site))))
    for i in range(len(seq) - len(site) + 1):
        mm = site_mismatches(seq[i:i + len(site)], site)
        if len(mm) < len(best[1]):
            best = (i, mm)
            if not mm:
                break
    return best


def three_prime_distance(idx: list[int], length: int, strand: str) -> list[int]:
    """Convert site indices to distance from the primer's 3' end (0 = terminal base)."""
    return sorted((length - 1 - i) if strand == "+" else i for i in idx)


# ------------------------------------------------------- star alignment

def semiglobal(ref: str, qry: str, match=2, mis=-3, gap=-5):
    """Align all of `ref` to a substring of `qry` (free end gaps in qry)."""
    n, m = len(ref), len(qry)
    S = [[0] * (m + 1) for _ in range(n + 1)]
    B = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        S[i][0], B[i][0] = S[i - 1][0] + gap, 1
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            d = S[i - 1][j - 1] + (match if ref[i - 1] == qry[j - 1] else mis)
            u = S[i - 1][j] + gap
            l = S[i][j - 1] + gap
            S[i][j], B[i][j] = max((d, 0), (u, 1), (l, 2))
    j = max(range(m + 1), key=lambda k: S[n][k])
    i, a, b = n, [], []
    while i > 0:
        if j > 0 and B[i][j] == 0:
            a.append(ref[i - 1]); b.append(qry[j - 1]); i -= 1; j -= 1
        elif j == 0 or B[i][j] == 1:
            a.append(ref[i - 1]); b.append("-"); i -= 1
        else:
            a.append("-"); b.append(qry[j - 1]); j -= 1
    return "".join(reversed(a)), "".join(reversed(b))


def star_alignment(seqs: dict[str, str], anchors: dict[str, int], left: int, right: int):
    """Multiple alignment of a window around each sequence's anchor, built on REF."""
    ref_win = seqs[REF][anchors[REF] - left: anchors[REF] + right]
    pairs = {}
    for k in MACAQUE:
        a0 = anchors[k]
        qry = seqs[k][a0 - left - 12: a0 + right + 12]
        pairs[k] = semiglobal(ref_win, qry)
    # longest insertion after each reference position (index -1 = before first)
    ins = {}
    for ra, qa in pairs.values():
        pos, run = -1, 0
        for c in ra:
            if c == "-":
                run += 1
            else:
                if run:
                    ins[pos] = max(ins.get(pos, 0), run)
                pos, run = pos + 1, 0
        if run:
            ins[pos] = max(ins.get(pos, 0), run)
    rows, refcol = {}, []
    for k, (ra, qa) in pairs.items():
        out, pos, buf = [], -1, []
        for rc, qc in zip(ra, qa):
            if rc == "-":
                buf.append(qc)
                continue
            out.extend(buf + ["-"] * (ins.get(pos, 0) - len(buf)))
            buf = []
            out.append(qc)
            pos += 1
        out.extend(buf + ["-"] * (ins.get(pos, 0) - len(buf)))
        rows[k] = out
    # map reference index -> column
    col, pos = 0, -1
    col += ins.get(-1, 0)
    for _ in ref_win:
        pos += 1
        refcol.append(col)
        col += 1 + ins.get(pos, 0)
    return rows, refcol, ref_win


# ------------------------------------------------------------- SVG kit
FONT = "ui-monospace, SFMono-Regular, Menlo, Consolas, monospace"
SANS = "system-ui, -apple-system, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif"
INK, MUTED, FAINT, RULE = "#1f2328", "#59636e", "#8c959f", "#d0d7de"
OLD, NEW, FWD = "#b35806", "#2166ac", "#1b7837"
BAD, BADBG = "#ffffff", "#c62828"
EXON, INTRON = "#4b5563", "#9ca3af"


def svg(w, h, body, title):
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" '
            f'height="{h}" role="img" aria-label="{escape(title)}" font-family="{SANS}">\n'
            f'<title>{escape(title)}</title>\n<style>.m{{font-family:{FONT}}}</style>\n<rect width="{w}" height="{h}" fill="#ffffff"/>\n'
            + "\n".join(body) + "\n</svg>\n")


def text(x, y, s, size=12, fill=INK, anchor="start", weight="normal", family=None, extra=""):
    fam = ' class="m"' if family == FONT else ""
    return (f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{fill}" '
            f'text-anchor="{anchor}" font-weight="{weight}"{fam} {extra}>{escape(s)}</text>')


# ------------------------------------------------------ alignment figure

def alignment_figure(seqs, primers, anchors, left, right, sites, title, out, region_marks=()):
    rows, refcol, ref_win = star_alignment(seqs, anchors, left, right)
    ncol = len(next(iter(rows.values())))
    cw, rh, lab_w, top = 11, 17, 206, 78
    # primer tracks
    tracks = []
    for name, color, label in sites:
        p = primers[name]
        site = p["sequence_5to3"] if p["strand"] == "+" else revcomp(p["sequence_5to3"])
        ref_start = best_hit(ref_win, site)[0]
        cols = [refcol[ref_start + i] for i in range(len(site))]
        tracks.append((name, color, label, site, cols, p["strand"]))
    y0 = top + rh * (len(tracks) + 1) + 6
    h = y0 + rh * len(MACAQUE) + 62
    w = lab_w + ncol * cw + 20
    b = []
    # region annotation (e.g. intron / exon boundary)
    for ref_idx, lab_left, lab_right in region_marks:
        x = lab_w + refcol[ref_idx] * cw
        b.append(f'<line x1="{x}" y1="{top - 30}" x2="{x}" y2="{h - 50}" stroke="{FAINT}" '
                 f'stroke-dasharray="3 3"/>')
        b.append(text(x - 6, top - 32, lab_left, 11, MUTED, "end"))
        b.append(text(x + 6, top - 32, lab_right, 11, MUTED, "start"))
    # column shading for each primer site
    for name, color, label, site, cols, strand in tracks:
        x1, x2 = lab_w + cols[0] * cw, lab_w + (cols[-1] + 1) * cw
        b.append(f'<rect x="{x1}" y="{top - 4}" width="{x2 - x1}" height="{h - 54 - top + 4}" '
                 f'fill="{color}" fill-opacity="0.07"/>')
    # primer tracks
    for t, (name, color, label, site, cols, strand) in enumerate(tracks):
        y = top + t * rh
        x1, x2 = lab_w + cols[0] * cw, lab_w + (cols[-1] + 1) * cw
        b.append(text(lab_w - 10, y + 12, label, 12, color, "end", "600"))
        b.append(f'<rect x="{x1}" y="{y}" width="{x2 - x1}" height="{rh - 3}" rx="3" '
                 f'fill="{color}" fill-opacity="0.16" stroke="{color}"/>')
        for i, c in enumerate(cols):
            b.append(text(lab_w + c * cw + cw / 2, y + 11.5, site[i], 11, color, "middle",
                          "600", FONT))
        # 3' end marker
        if strand == "+":
            b.append(text(x2 + 3, y + 11.5, "3′▶", 10, color))
        else:
            b.append(text(x1 - 3, y + 11.5, "◀3′", 10, color, "end"))
    # sequence rows
    ref_row = rows[REF]
    for r, k in enumerate(MACAQUE):
        y = y0 + r * rh
        hap, allele = LABELS[k]
        b.append(text(10, y + 12, hap, 12, INK, weight="600"))
        b.append(text(82, y + 12, allele, 11, MUTED))
        if r % 2 == 0:
            b.append(f'<rect x="{lab_w}" y="{y - 1}" width="{ncol * cw}" height="{rh}" '
                     f'fill="#f6f8fa"/>')
        for c, base in enumerate(rows[k]):
            x = lab_w + c * cw
            bad = False
            for name, color, label, site, cols, strand in tracks:
                if c in cols:
                    sb = site[cols.index(c)]
                    if base == "-" or base not in IUPAC[sb]:
                        bad = True
                elif cols[0] < c < cols[-1] and base != "-":
                    bad = True  # extra base inserted inside the primer site
            show = base if (k == REF or base != ref_row[c]) else "·"
            if bad:
                b.append(f'<rect x="{x + 0.5}" y="{y}" width="{cw - 1}" height="{rh - 2}" '
                         f'rx="2" fill="{BADBG}"/>')
            fill = BAD if bad else (INK if show not in "·" else FAINT)
            b.append(text(x + cw / 2, y + 12, show, 11, fill, "middle",
                          "600" if bad else "normal", FONT))
    # legend
    ly = h - 30
    b.append(f'<rect x="{lab_w}" y="{ly - 10}" width="10" height="13" rx="2" fill="{BADBG}"/>')
    b.append(text(lab_w + 16, ly, "mismatch or gap under a primer", 11, MUTED))
    b.append(text(lab_w + 230, ly, "·  same base as MCM M4", 11, MUTED))
    b.append(text(lab_w + 400, ly, "-  alignment gap", 11, MUTED))
    b.append(text(lab_w, ly + 18, "Primer sequences are shown as the genomic (sense-strand) "
                  "binding site; reverse primers anneal to the opposite strand.", 11, MUTED))
    (FIGS / out).write_text(svg(w, h, b, title))


# ------------------------------------------------------- transcript map

def transcript_map(seqs, primers, hits, acceptor, out):
    s = seqs[REF]
    # MCM M4 coordinates (0-based, end-exclusive). Coding exons from the Geneious annotation;
    # exon 1 transcription start and exon 5 end follow the RefSeq HLA-DPB1 model (52 nt
    # 5'UTR, 24 nt exon 5); the 3'UTR exon is drawn truncated.
    cds1 = s.find("ATG", hits["DPB-F-26"][0])  # first ATG downstream of the forward primer
    exons = [(cds1 - 52, cds1 + 100), (9197, 9461), (13507, 13789), (14320, 14431),
             (14761, 14785), (acceptor, acceptor + 420)]
    g0, g1 = exons[0][0] - 150, exons[-1][1]
    W, lab = 960, 30
    gx = lambda p: lab + (p - g0) / (g1 - g0) * (W - 2 * lab)
    b = []
    # genomic panel
    y = 78
    b.append(text(lab, y - 34, "Genomic DNA (MCM M4, to scale)", 12, MUTED, weight="600"))
    b.append(f'<line x1="{gx(g0)}" y1="{y}" x2="{gx(g1)}" y2="{y}" stroke="{INTRON}" '
             f'stroke-width="2"/>')
    for i, (a, e) in enumerate(exons, 1):
        x1, x2 = gx(a), max(gx(e), gx(a) + 3)
        b.append(f'<rect x="{x1}" y="{y - 11}" width="{x2 - x1}" height="22" fill="{EXON}"/>')
        b.append(text((x1 + x2) / 2, y + 28, f"{i}", 11, MUTED, "middle"))
    b.append(text(gx(g1) + 4, y + 4, "…", 14, MUTED))
    b.append(text(lab, y + 46, "The primers sit ~10 kb apart in genomic DNA but ~0.9 kb "
                  "apart once introns are spliced out.", 11, FAINT))
    # spliced panel
    seg = []
    for a, e in exons:
        seg.append((a, e))
    total = sum(e - a for a, e in seg)
    ty = 210
    tx = lambda p: lab + p / total * (W - 2 * lab)
    b.append(text(lab, ty - 40, "Spliced mRNA → cDNA (to scale)", 12, MUTED, weight="600"))
    # untranslated parts of each exon: (nt at 5' end, nt at 3' end)
    utr = {1: (52, 0), 5: (0, 4), 6: (420, 0)}
    off, coords = 0, []
    for i, (a, e) in enumerate(seg, 1):
        x1, x2 = tx(off), tx(off + e - a)
        u5, u3 = utr.get(i, (0, 0))
        b.append(f'<rect x="{x1}" y="{ty - 11}" width="{x2 - x1 - 1}" height="22" '
                 f'fill="{EXON}"/>')
        if u5:
            b.append(f'<rect x="{x1}" y="{ty - 7}" width="{tx(off + u5) - x1 - 1}" '
                     f'height="14" fill="#ffffff" fill-opacity="0.55"/>')
        if u3:
            b.append(f'<rect x="{tx(off + e - a - u3)}" y="{ty - 7}" '
                     f'width="{x2 - tx(off + e - a - u3) - 1}" height="14" fill="#ffffff" '
                     f'fill-opacity="0.55"/>')
        b.append(text((x1 + x2) / 2, ty + 28, f"exon {i}" if e - a > 60 else f"{i}", 11,
                      MUTED, "middle"))
        coords.append((a, e, off))
        off += e - a
    b.append(text(tx(total) + 4, ty + 4, "…", 14, MUTED))

    def mrna_pos(p):
        for a, e, o in coords:
            if a <= p < e:
                return o + p - a
        return None

    marks = [("DPB-F-26", FWD, "DPB-F-26", "+"), ("DPB-R-old", OLD, "old reverse", "-"),
             ("DPB-R-26", NEW, "DPB-R-26 (new)", "-")]
    for k, (name, color, label, strand) in enumerate(marks):
        start = hits[name][0]
        L = len(primers[name]["sequence_5to3"])
        gxs, gxe = gx(start), gx(start + L)
        m = mrna_pos(start)
        txs, txe = tx(m), tx(m + L)
        yy = ty - 18 - (k if strand == "-" else 0) * 0
        # arrow on transcript
        ay = ty - 22 - (14 if name == "DPB-R-old" else 0)
        if strand == "+":
            b.append(f'<path d="M{txs - 8},{ay} L{txe + 8},{ay} l-6,-4 M{txe + 8},{ay} l-6,4" '
                     f'stroke="{color}" stroke-width="2.5" fill="none"/>')
            b.append(text(txs - 8, ay - 7, label, 11, color, "start", "600"))
        else:
            b.append(f'<path d="M{txe + 8},{ay} L{txs - 8},{ay} l6,-4 M{txs - 8},{ay} l6,4" '
                     f'stroke="{color}" stroke-width="2.5" fill="none"/>')
            b.append(text(txe + 10, ay + 4, label, 11, color, "start", "600"))
        # tick on genome
        b.append(f'<line x1="{gxs}" y1="{y - 22}" x2="{gxs}" y2="{y - 13}" stroke="{color}" '
                 f'stroke-width="3"/>')
    # amplicon bracket
    f0 = mrna_pos(hits["DPB-F-26"][0])
    r_new = mrna_pos(hits["DPB-R-26"][0]) + len(primers["DPB-R-26"]["sequence_5to3"])
    r_old = mrna_pos(hits["DPB-R-old"][0]) + len(primers["DPB-R-old"]["sequence_5to3"])
    by = ty + 52
    b.append(f'<path d="M{tx(f0)},{by - 6} V{by} H{tx(r_new)} V{by - 6}" stroke="{NEW}" '
             f'fill="none" stroke-width="1.5"/>')
    b.append(text((tx(f0) + tx(r_new)) / 2, by + 16,
                  f"full-length DPB1 cDNA amplicon with DPB-F-26 + DPB-R-26 ≈ {r_new - f0} bp "
                  f"(previous reverse primer ≈ {r_old - f0} bp)", 12, NEW, "middle", "600"))
    b.append(text(lab, by + 40, "Pale band = untranslated region (UTR). Exon 1 start and exon 5 length follow the "
                  "RefSeq HLA-DPB1 transcript; the 3′UTR exon continues beyond the region shown.", 11, FAINT))
    (FIGS / out).write_text(svg(W, by + 52, b, "DPB1 primer positions"))
    return r_new - f0, r_old - f0


# ------------------------------------------------------------ mismatch grid

def mismatch_grid(results, out):
    cols = [("DPB-F-26", "DPB-F-26", FWD), ("DPB-R-old", "Old reverse", OLD),
            ("DPB-R-26", "DPB-R-26 (new)", NEW)]
    cw, rh, lab_w, top = 150, 28, 230, 70
    W, H = lab_w + cw * len(cols) + 20, top + rh * len(MACAQUE) + 60
    b = []
    for j, (k, lab, color) in enumerate(cols):
        b.append(text(lab_w + j * cw + cw / 2, top - 14, lab, 12, color, "middle", "600"))
    shade = {0: "#e8f5e9", 1: "#fff8e1", 2: "#ffe0b2", 3: "#ffccbc"}
    for i, s in enumerate(MACAQUE):
        y = top + i * rh
        hap, allele = LABELS[s]
        b.append(text(10, y + 18, hap, 12, INK, weight="600"))
        b.append(text(92, y + 18, allele, 11, MUTED))
        for j, (k, lab, color) in enumerate(cols):
            n, d3 = results[(s, k)]
            fill = shade.get(n, "#ef9a9a")
            x = lab_w + j * cw
            b.append(f'<rect x="{x + 3}" y="{y + 2}" width="{cw - 6}" height="{rh - 4}" '
                     f'rx="4" fill="{fill}"/>')
            near = [d for d in d3 if d < 5]
            label = "perfect match" if n == 0 else f"{n} mismatch{'es' if n > 1 else ''}"
            if n >= 7:
                # an ungapped count is meaningless here: the site carries a 6-nt insertion
                # (see the reverse-primer alignment), so report it as disrupted instead
                label, near = "site disrupted (6-nt insertion)", []
            b.append(text(x + cw / 2, y + 18, label, 12, INK, "middle",
                          "600" if n == 0 else "normal"))
            if near:
                b.append(f'<circle cx="{x + cw - 14}" cy="{y + rh / 2}" r="4" fill="{BADBG}"/>')
    ly = top + rh * len(MACAQUE) + 26
    b.append(f'<circle cx="{lab_w + 4}" cy="{ly - 4}" r="4" fill="{BADBG}"/>')
    b.append(text(lab_w + 14, ly, "mismatch within 5 nt of the primer’s 3′ end", 11, MUTED))
    b.append(text(10, ly + 20, "Degenerate base Y in DPB-R-26 counts as a match for C or T.",
                  11, MUTED))
    (FIGS / out).write_text(svg(W, ly + 32, b, "Primer mismatch summary"))


# --------------------------------------------------------------------- main

def main():
    FIGS.mkdir(exist_ok=True)
    seqs = read_fasta(DATA / "dpb1_genomic.fasta")
    primers = read_primers(DATA / "primers.tsv")
    sites = {k: (p["sequence_5to3"] if p["strand"] == "+" else revcomp(p["sequence_5to3"]))
             for k, p in primers.items()}

    hits, results, rows = {}, {}, []
    for s in MACAQUE + ["GRCh38", "T2T-CHM13"]:
        for k, site in sites.items():
            start, mm = best_hit(seqs[s], site)
            d3 = three_prime_distance(mm, len(site), primers[k]["strand"])
            results[(s, k)] = (len(mm), d3)
            rows.append([s, k, start + 1, len(mm), ",".join(map(str, d3))])
            if s == REF:
                hits[k] = (start, mm)
    with (DATA / "primer_mismatches.tsv").open("w") as f:
        f.write("sequence\tprimer\tbest_site_start_1based\tmismatches\t"
                "mismatch_distance_from_3prime_end\n")
        for r in rows:
            f.write("\t".join(map(str, r)) + "\n")

    # 3'UTR exon splice acceptor: last "CACAG" before the new reverse site in each sequence
    anchors_r = {}
    for s in MACAQUE:
        start = best_hit(seqs[s], sites["DPB-R-26"])[0]
        anchors_r[s] = start
    acc = seqs[REF].rfind("CACAG", 0, anchors_r[REF]) + 5

    alignment_figure(
        seqs, primers, anchors_r, left=(anchors_r[REF] - acc) + 16, right=64,
        sites=[("DPB-R-old", OLD, "old reverse"), ("DPB-R-26", NEW, "DPB-R-26 (new)")],
        title="Reverse primer sites at the start of the DPB1 3′UTR exon",
        out="reverse_primer_alignment.svg",
        region_marks=[(16, "intron", "3′UTR exon →")])

    anchors_f = {s: best_hit(seqs[s], sites["DPB-F-26"])[0] for s in MACAQUE}
    alignment_figure(
        seqs, primers, anchors_f, left=14, right=24 + 40,
        sites=[("DPB-F-26", FWD, "DPB-F-26")],
        title="Forward primer site in the DPB1 5′UTR (exon 1)",
        out="forward_primer_alignment.svg",
        region_marks=[(14 + 36, "5′UTR", "start codon (ATG) →")])

    new_len, old_len = transcript_map(seqs, primers, hits, acc, "transcript_map.svg")
    mismatch_grid(results, "mismatch_summary.svg")

    for s in MACAQUE + ["GRCh38", "T2T-CHM13"]:
        print(f"{s:10s}", "  ".join(f"{k}={results[(s, k)][0]}mm{results[(s, k)][1]}"
                                    for k in primers))
    print(f"amplicon: new {new_len} bp, old {old_len} bp")


if __name__ == "__main__":
    main()
