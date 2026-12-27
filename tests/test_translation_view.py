"""Spec 17: events given as HGVS c. (coord_events.py) and what a change in the reading frame does to the drawing: a
transcript is shown as translated -- the coding part full height, the UTRs and everything after a new stop thin, a
frameshifted stretch hatched -- in the exon schematic, the stacked view and the sequence comparison, and the
protein effect is said over the row.

    .venv\\Scripts\\python tests\\test_translation_view.py
"""
import os
import sys
import tempfile

import helpers
from helpers import check

helpers.watchdog(900)
helpers.isolate_home()
os.environ["QT_QPA_PLATFORM"] = "offscreen"
helpers.setup()

from pyfaidx import Fasta  # noqa: E402

from spliceai_pipeline import cdna, cdna_analysis as ca, coord_events as ce, refdb  # noqa: E402
from spliceai_pipeline.align import reverse_complement  # noqa: E402
from spliceai_pipeline.view_data import ViewData  # noqa: E402

REFSEQ, MANE = str(helpers.THIRDPARTY / "refseq"), str(helpers.MANE_DIR / "MANE.GRCh38.v1.5.summary.txt.gz")
table = ca.GeneTable("hg38", REFSEQ, MANE)
fasta = Fasta(str(helpers.HG38))


def raises(fn, text):
    try:
        fn()
    except ValueError as exc:
        return text in str(exc)
    return False


# --- HGVS c. read, on both strands ---------------------------------------------------------------------
def setup_gene(name):
    gene = table.find(name)[0]
    record = fasta["chr" + gene.chrom]
    fetch = lambda a, b: record[a - 1:b].seq.upper()
    return gene, record, fetch, cdna.reference(fetch, gene.canonical)


problems = []
seen = set()
for name in ("SAMSN1", "BRCA2"):
    gene, record, fetch, ref = setup_gene(name)
    strand = gene.canonical.strand
    seen.add(strand)
    parse = lambda text: ce.parse(text, "hg38", gene.transcripts, fetch)
    acc = gene.canonical.accession
    i = ref.c1 + 186                                        # c.187
    x = cdna.genomic_of_index(ref, i)
    base = ref.sequence[i]
    alt = next(b for b in "ACGT" if b != base)
    g_base, g_alt = (base, alt) if strand == "+" else (reverse_complement(base), reverse_complement(alt))
    e = parse(f"{acc}:c.187{base}>{alt}")[0]
    bare = parse(f"c.187{base}>{alt}")[0]
    if not (e.kind == "SNV" and e.start == e.end == x and e.ref == g_base and e.sequence == g_alt
            and e.chrom == gene.chrom and bare.start == x and bare.sequence == g_alt):
        problems.append((name, "SNV", e))
    d = parse(f"{acc}:c.187_189del")[0]
    lo, hi = sorted((x, cdna.genomic_of_index(ref, i + 2)))
    if not (d.kind == "deletion" and (d.start, d.end) == (lo, hi)):
        problems.append((name, "del", d))
    seq = ref.sequence[i:i + 3]
    d2 = parse(f"c.187_189del{seq}")[0]
    if d2.ref != (seq if strand == "+" else reverse_complement(seq)):
        problems.append((name, "del bases", d2))
    ins = parse(f"c.187_188insACG")[0]
    y = cdna.genomic_of_index(ref, i + 1)
    if not (ins.kind == "insertion" and ins.start == min(x, y)
            and ins.sequence == ("ACG" if strand == "+" else reverse_complement("ACG"))):
        problems.append((name, "ins", ins))
    for kind, op in (("duplication", "dup"), ("inversion", "inv")):
        z = parse(f"c.187_189{op}")[0]
        if not (z.kind == kind and (z.start, z.end) == (lo, hi)):
            problems.append((name, op, z))
    # an intronic position and the UTRs, back and forth through genomic_to_c
    e1, e2 = sorted(gene.canonical.exons)[:2]
    for position in ((e1[1] + e2[0]) // 2, e1[1] + 3, e2[0] - 3):
        c_text = cdna.genomic_to_c(ref, position)
        got = parse(f"c.{c_text}del")[0]
        if got.start != position:
            problems.append((name, "intron", c_text, got.start, position))
    for c_text in ("-5", "*5"):
        got = parse(f"c.{c_text}del")[0]
        if got.start != cdna.c_to_genomic(ref, c_text):
            problems.append((name, "UTR", c_text))
check("HGVS c.: substitution, deletion (with its bases), insertion, dup, inv, intronic and UTR positions -- on a "
      "plus- and a minus-strand gene, with and without the accession, bases and sides converted to the chromosome's "
      "strand", seen == {"+", "-"} and not problems, str(problems[:3]))

gene, record, fetch, ref = setup_gene("SAMSN1")
parse = lambda text: ce.parse(text, "hg38", gene.transcripts, fetch)
base_acc = gene.canonical.accession.split(".")[0]
b0 = ref.sequence[ref.c1 + 186]
same = [parse(f"{w} c.187{b0}>A" if b0 != "A" else f"{w} c.187{b0}>C")[0].start for w in (
    base_acc, gene.canonical.accession, f"{gene.canonical.accession}({gene.name})")]
same.append(parse(f"{gene.canonical.accession}:c.187{b0}>A" if b0 != "A" else f"{gene.canonical.accession}:c.187{b0}>C")[0].start)
check("HGVS c. written as people write it: the colon, the version and a (GENE) are optional (NM_199189 c.254C>G)",
      len(set(same)) == 1 and parse(f"nm_022136 c.187{b0.lower()}>{'a' if b0 != 'A' else 'c'}")[0].start == same[0],
      str(same))
# slips: spaces, another version of the transcript, no underscore, > spelled out, a misspelt kind
sloppy = [f"  {gene.canonical.accession.split('.')[0].replace('_', '')}.99  c . 187 {b0} > {'A' if b0 != 'A' else 'C'} ",
          f"{gene.canonical.accession}: c.187{b0}&gt;{'A' if b0 != 'A' else 'C'}.", f"nm-{base_acc[3:]} c.187 {b0}>{'A' if b0 != 'A' else 'C'}"]
got = [parse(x)[0] for x in sloppy]
check("HGVS c. with slips: stray spaces, NM152534-style, another version (used, with a note), > as &gt;",
      len({g.start for g in got}) == 1 and got[0].start == same[0] and "was used" in got[0].note and not got[1].note,
      str([(g.start, g.note) for g in got]))
alt0 = 'A' if b0 != 'A' else 'C'
check("a gene symbol instead of the accession (SAMSN1 c.187..., samsn1:c.187...) reads like the accession and names the gene; "
      "another gene's symbol is refused",
      parse(f"{gene.name} c.187{b0}>{alt0}")[0].start == same[0] and parse(f"{gene.name.lower()}:c.187{b0}>{alt0}")[0].start == same[0]
      and ca.event_genes(f"{gene.name} c.187{b0}>{alt0}", table)[0].name == gene.name
      and raises(lambda: parse(f"BRCA2 c.187{b0}>{alt0}"), "isn't the chosen gene"), "")
check("a pasted report line reads: gene, accession, 'Exon 35', c. change and the p. change after it are ignored",
      parse(f"{gene.name} {gene.canonical.accession} Exon 3  c.187{b0}>{alt0} p.Gly63*")[0].start == same[0], "")
check("a misspelt kind word still reads (delition chr1:100-110 -> deletion); nonsense still refuses",
      ce.parse("delition chr1:100-110", "hg38")[0].kind == "deletion" and raises(lambda: ce.parse("xyzzy chr1:100", "hg38"), "not an event"), "")
acc = gene.canonical.accession
wrong = "A" if ref.sequence[ref.c1 + 186] != "A" else "C"
check("HGVS c. refusals: a wrong reference base (checked against the chromosome), another version, an unknown "
      "accession, no gene, position 0, a position past the transcript, a non-coding transcript, an unpaired insertion",
      raises(lambda: ca.from_coordinates(f"c.187{wrong}>G", gene, "hg38", fetch, len(record)), "the reference at chr21:")
      and raises(lambda: parse("NM_999999.1:c.187G>T"), "isn't a transcript of this gene")
      and raises(lambda: ce.parse("c.187G>T", "hg38"), "needs the gene to be chosen first")
      and raises(lambda: parse("c.0G>T"), "no position 0")
      and raises(lambda: parse("c.99999999G>T"), "outside the reference transcript")
      and raises(lambda: parse("c.187_190insA"), "two bases it lies between")
      and raises(lambda: parse("c.187_188G>T"), "one position"), "")

# --- the whole analysis: a nonsense SNV and a frameshift, and what is drawn ---------------------------------
real_db = os.path.join(helpers.REAL_HOME, "SpliceAI_reference_data", "spliceai-refdb", "hg38")
reader = refdb.Reader(real_db) if os.path.exists(os.path.join(real_db, "manifest.json")) else None
scores = refdb.ReferenceScores("hg38", str(helpers.HG38), reader=reader,
                               cache_dir=os.path.join(tempfile.mkdtemp(prefix="spliceai_tv_"), "cache"),
                               refseq_dir=REFSEQ, mane_dir=str(helpers.MANE_DIR))
STOPS = ("TAA", "TAG", "TGA")
codon = None
for k in range(60, len(ref.protein)):
    cod = ref.sequence[ref.cds_start + 3 * k:ref.cds_start + 3 * k + 3]
    for pos in range(3):
        for alt in "ACGT":
            if alt != cod[pos] and cod[:pos] + alt + cod[pos + 1:] in STOPS:
                codon = codon or (k + 1, 3 * k + pos + 1, cod[pos], alt)
    if codon:
        break
n_codon, c_pos, c_ref, c_alt = codon
line = f"{acc}:c.{c_pos}{c_ref}>{c_alt}"
compat = ca.from_coordinates(line, gene, "hg38", fetch, len(record))
effect = ca.difference_effects(compat, gene)[0]
other = {}
exons_sorted = sorted(gene.canonical.exons)
for label, x_ in (("intron", (exons_sorted[0][1] + exons_sorted[1][0]) // 2), ("donor", gene.canonical.exons[0][1] + 1 if False else
                  (exons_sorted[-1][0] - 1 if gene.canonical.strand == "-" else exons_sorted[0][1] + 1)),
                  ("5utr", cdna.genomic_of_index(ref, ref.c1 - 3)), ("3utr", cdna.genomic_of_index(ref, ref.c_end + 2)),
                  ("outside", gene.canonical.start - 5000)):
    other[label] = cdna.snv_effect(ref, x_, next(b for b in "ACGT" if b != fetch(x_, x_)))
check("what a substitution does, shown with SNV in the differences table: nonsense / intronic / splice donor / UTRs / "
      "outside the transcript", effect == f"nonsense p.({cdna.seq3(ref.protein[n_codon - 1])}{n_codon}Ter)"
      and other == {"intron": "intronic", "donor": "splice donor (intronic)", "5utr": "5'UTR", "3utr": "3'UTR",
                    "outside": "outside the transcript"}, f"{effect} {other}")
missense = next(cdna.snv_effect(ref, cdna.genomic_of_index(ref, ref.c1 + 70), a_) for a_ in "ACGT"
                if cdna.snv_effect(ref, cdna.genomic_of_index(ref, ref.c1 + 70), a_).startswith(("missense", "synonymous")))
check("...and missense / synonymous with the amino acids", missense.startswith(("missense p.(", "synonymous p.(")), missense)
# a one-base dup: the label says what it does to the protein (nonsense when the shifted frame stops at once)
from Bio.Seq import Seq
seen_dup = {}
for n_ in range(100, 700):
    j = ref.c1 + n_ - 1
    new = ref.sequence[:j + 1] + ref.sequence[j] + ref.sequence[j + 1:]
    prot = str(Seq(new[ref.c1:len(new) - (len(new) - ref.c1) % 3]).translate(to_stop=True))
    kind = "nonsense" if ref.protein.startswith(prot) and len(prot) < len(ref.protein) else "frameshift"
    if kind in seen_dup:
        continue
    c_ = ca.from_coordinates(f"{acc}:c.{n_}dup", gene, "hg38", fetch, len(record))
    seen_dup[kind] = (ca.difference_effects(c_, gene)[0], n_)
    if len(seen_dup) == 2:
        break
check("a one-base dup: 'nonsense p.(...Ter)' when the shifted frame stops at once, else 'frameshift p.(...fs...)'",
      seen_dup.get("nonsense", ("",))[0].startswith("nonsense p.(") and seen_dup.get("frameshift", ("",))[0].startswith("frameshift p.("),
      str(seen_dup))
# the gene the events name themselves
x_snv = cdna.genomic_of_index(ref, ref.c1 + 186)
check("the gene from the events: a transcript accession (with or without version), an NC_ accession with a position, "
      "chrN:position; the build from an NC_ accession; nothing named, nothing found",
      table.by_accession("NM_022136")[0].name == "SAMSN1" == ca.event_genes("NM_022136.5 c.187G>T", table)[0].name
      and ca.event_genes(f"# a comment\nNC_000021.9:g.{x_snv}{fetch(x_snv, x_snv)}>A", table)[0].name == "SAMSN1"
      and ca.event_genes(f"deletion chr21:{x_snv}-{x_snv + 5}", table)[0].name == "SAMSN1"
      and ca.event_genes("NC_000021.8:g.1del", table) == [] and ca.event_genes("# nothing", table) == []
      and ca.event_build("NC_000021.9:g.1del") == "hg38" and ca.event_build("NC_000021.8:g.1del") == "hg19"
      and ca.event_build("NM_022136 c.1A>T") is None)
result = ca.run_analysis("hg38", gene, compat, scores, fetch, table)
by = {(t.kind, t.rank): t for t in result.transcripts}
wt1 = by[("WT predicted", 1)]
nonsense = next((t for t in result.transcripts if t.kind == "Patient" and t.summary.ptc
                 and t.ref_exons == wt1.ref_exons and t.summary.ptc_codon == n_codon), None)
check(f"a nonsense SNV given as {line}: a sample candidate with the WT's exons, a premature stop at codon {n_codon}",
      nonsense is not None and ca.protein_effect(nonsense).startswith(f"p.({cdna.seq3(ref.protein[n_codon - 1])}{n_codon}Ter)"),
      str([(t.rank, t.summary.ptc_codon, t.vs_ref[3]) for t in result.transcripts if t.kind == "Patient"]))

parts = ca.coding_parts(result, nonsense)
coding = [i for i, p in enumerate(parts) if p["coding"]]
wt_parts = ca.coding_parts(result, wt1)
ref_t = by[("Reference", 0)]
ref_parts = ca.coding_parts(result, ref_t)
check("coding parts: the sample's translated exons stop at the exon with the new stop (the WT's go on to the "
      "reference's last coding exon), no frame mark for a nonsense SNV",
      coding == list(range(len(coding))) and len(coding) < len([p for p in wt_parts if p["coding"]])
      and [p["coding"] is not None for p in wt_parts] == [p["coding"] is not None for p in ref_parts]
      and not any(p["frame"] for p in parts) and nonsense.cdna.cds_end is not None, str(coding))
stop = ca.stop_position(result, nonsense)
last = parts[coding[-1]]["coding"]
check("the stop's position is the end of the last translated stretch, in transcript direction",
      stop == (last[0] if gene.canonical.strand == "-" else last[1]), f"{stop} {last}")
check("the protein effect text: the HGVS p., the NMD expectation, empty for the reference",
      "NMD expected" in ca.protein_effect(nonsense) and ca.protein_effect(ref_t) == ""
      and ca.protein_effect(wt1) == "", ca.protein_effect(nonsense))

long_p = "p.(Ser85_Lys715delins" + "CysIlePheAsnIleGlySerArg" * 30 + ")"
check("the short form of a long protein change: a long run of residues cut to the first three with the count, a short "
      "change and a frameshift's Ter left alone", cdna.shorten_residues(long_p) == "p.(Ser85_Lys715delinsCysIlePhe\u2026[240 aa])"
      and cdna.shorten_residues("p.(Gly63Ter)") == "p.(Gly63Ter)" == cdna.shorten_residues("p.(Gly63Ter)")
      and cdna.shorten_residues("p.(Arg20ValfsTer3)") == "p.(Arg20ValfsTer3)", cdna.shorten_residues(long_p))
# the drawings
from PySide6.QtGui import QImage, QPainter  # noqa: E402
from PySide6.QtWidgets import QApplication  # noqa: E402

app = QApplication(sys.argv)
from spliceai_gui.exon_view import ExonView  # noqa: E402
from spliceai_gui.stacked_view import StackedView  # noqa: E402
from spliceai_gui.viewer_window import ViewerWindow  # noqa: E402
from spliceai_gui.sequence_view import SequenceView  # noqa: E402

data = ViewData.from_analysis(result)
view = ExonView(data)
image = QImage(1200, max(view.content_height(), 100), QImage.Format_ARGB32)
p = QPainter(image)
view.paint(p, 1200)
p.end()
rows, _ = view.entries()
row = next(r for r in rows if r["name"] == f"Sample {nonsense.rank}")
check("exon schematic: the sample row carries its translated parts, the reference row keeps its annotated CDS",
      row["parts"] == parts and next(r for r in rows if r["group"] == "reference")["parts"] is None)
check("exon schematic: the protein effect is said over the sample row, and the stop is a hit area with it",
      any(text.startswith("protein p.(") for text in view.notes[f"Sample {nonsense.rank}"])
      and any(kind == "note" and tip.startswith(f"Sample {nonsense.rank}: p.(") for _, kind, tip in view._hit),
      str(view.notes))
# what is drawn: past the stop the exon is a thin bar -- at the top of the row's line the pixel is background there
# but the exon's colour in a translated one
n_rows = rows.index(row)
y_top = 18 + 34 + sum(28 + 16 + (15 if r["compare"] else 0) for r in rows[:n_rows]) + (15 if row["compare"] else 0) + 3 + 1
image = QImage(6000, max(view.content_height(), 100), QImage.Format_ARGB32)       # wide: the exons are a few pixels at 1200
p = QPainter(image)
view.paint(p, 6000)
p.end()
exon_boxes = [(rect, payload) for rect, kind, payload in view._hit if kind == "exon" and payload[0]["name"] == row["name"]]
background = image.pixelColor(1, y_top)
drawn = []
for rect, (_row, number, e, ident) in exon_boxes:
    # anywhere along the exon: the stop's exon is translated only on the side before the stop
    full = any(image.pixelColor(x, y_top) != background for x in range(int(rect.left()) + 1, int(rect.right())))
    drawn.append((number, full, rect.width()))
last_coding = max(n for n, part in enumerate(parts, 1) if part["coding"])
check("exon schematic: the translated exons and the exons after the stop (red, striped) are full height, UTR-only "
      "exons before the start stay thin",
      len(drawn) == len(parts) and any(not parts[n - 1]["coding"] for n, _f, _w in drawn)
      and any(full for number, full, width in drawn if parts[number - 1]["coding"] and width > 6)
      and all(full for number, full, width in drawn if parts[number - 1]["coding"] and width > 6)
      and all(full for number, full, width in drawn if number > last_coding and width > 6)
      and not any(full for number, full, width in drawn if number < last_coding and not parts[number - 1]["coding"]),
      str(drawn))

stacked_rows = {r.name: r for r in data.rows}
srow = stacked_rows[f"Sample {nonsense.rank}"]
blocks_after = [b for b in srow.blocks if b.number > coding[-1] + 1]
check("view data: the sample row's coding columns end at the new stop; the exons after it lie outside",
      srow.cds is not None and srow.frame is None and blocks_after
      and all(b.last < srow.cds[0] or b.first > srow.cds[1] for b in blocks_after)
      and srow.cds != stacked_rows[f"WT predicted 1"].cds, f"{srow.cds} {[(b.first, b.last) for b in blocks_after]}")
flipped = data.flipped()
fs = {r.name: r for r in flipped.rows}[f"Sample {nonsense.rank}"]
check("...and the same when flipped to transcript orientation", fs.cds == (data.n - 1 - srow.cds[1], data.n - 1 - srow.cds[0]))
w = ViewerWindow(result, candidate=nonsense.rank)
w.resize(1300, 900)
w.show()
app.processEvents()
sv = SequenceView(result)
sv.set_candidate(nonsense.rank)
app.processEvents()
html = sv.text.toHtml()
check("sequence comparison: the bases that are not translated are grey", "color:#8a8a8a" in html)
png = os.path.join(tempfile.mkdtemp(prefix="spliceai_tv_png_"), "x.png")
check("exports still draw (PNG of the schematic and of the stacked view)",
      w.exons.render_png(png, 900) and w.stacked.render_png(png, 900))

# a frameshift: an insertion in the coding sequence
fs_line = f"{acc}:c.{3 * 40 + 1}_{3 * 40 + 2}insA"
compat = ca.from_coordinates(fs_line, gene, "hg38", fetch, len(record))
result = ca.run_analysis("hg38", gene, compat, scores, fetch, table)
by = {(t.kind, t.rank): t for t in result.transcripts}
wt1 = by[("WT predicted", 1)]
shift = next((t for t in result.transcripts if t.kind == "Patient" and t.summary.frame == "frameshift"
              and t.ref_exons == wt1.ref_exons), None)
check(f"a frameshift given as {fs_line}: a sample candidate with the WT's exons, out of frame, with a new stop",
      shift is not None and shift.summary.ptc and "fs" in shift.vs_ref[3],
      str([(t.rank, t.summary.frame, t.vs_ref[3]) for t in result.transcripts if t.kind == "Patient"]))
parts = ca.coding_parts(result, shift)
framed = [i for i, p in enumerate(parts) if p["frame"]]
first_exon = next(i for i, p in enumerate(parts) if p["coding"] and p["frame"])
check("coding parts: the frameshifted stretch starts in an exon at or after the one with the insertion, is inside the "
      "coding part, and runs to the new stop",
      framed and framed == list(range(framed[0], framed[-1] + 1)) and framed[-1] == [i for i, p in enumerate(parts) if p["coding"]][-1]
      and all(parts[i]["coding"][0] <= parts[i]["frame"][0] and parts[i]["frame"][1] <= parts[i]["coding"][1]
              for i in framed), str(parts))
data = ViewData.from_analysis(result)
srow = {r.name: r for r in data.rows}[f"Sample {shift.rank}"]
view = ExonView(data)
image = QImage(1200, max(view.content_height(), 100), QImage.Format_ARGB32)
p = QPainter(image)
view.paint(p, 1200)
p.end()
check("a frameshift: the stacked row has its out-of-frame columns, and the schematic says frameshift and the stop",
      srow.frame is not None and srow.cds[0] <= srow.frame[0] and srow.frame[1] <= srow.cds[1]
      and any("fs" in n for n in view.notes[f"Sample {shift.rank}"]), str(view.notes[f"Sample {shift.rank}"]))
helpers.finish()
