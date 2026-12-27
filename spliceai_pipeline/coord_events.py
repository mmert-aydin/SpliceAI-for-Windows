"""Events given as coordinates (spec 14 C6): the "From coordinates" input of
the Sequence-to-cDNA tab. Each line is one event, 1-based and inclusive as in
VCF files and genome browsers:

    deletion chr17:17228330-17228462            (optionally followed by the deleted bases)
    tandem duplication chr17:17228330-17228462  (a copy right after the stretch)
    inverted tandem duplication chr17:17228330-17228462
    inversion chr17:17228330-17228462
    insertion chr17:17228330 ACGTACGT           (inserted after the position, as in VCF)

or HGVS g. on the chromosome's RefSeq accession, which fixes the build:

    NC_000017.11:g.17228330_17228462del         (also ...delACGT, dup, inv)
    NC_000017.11:g.17228330_17228331insACGT
    NC_000017.11:g.17228330_17228335delinsACG
    NC_000017.11:g.17228330A>G

or HGVS c. on a transcript of the gene (the accession is optional: without it
the gene's reference transcript is meant), in the transcript's own orientation
and numbering, intronic offsets and UTR positions included:

    NEK10 c.3246dup                             (a gene symbol instead of the accession: its reference transcript)
    NM_000425.3:c.625C>A                        (the colon, the version and a (GENE) after the accession are optional;
                                                 also c.625_627del, dup, inv, delins, c.624_625insACG)
    c.1234+5G>A    c.-12C>T    c.*20del

Lines starting with # and empty lines are skipped. The events are known
exactly, so they become the differences table directly, with no alignment;
the reference is still checked: every position on the chromosome and in the
region analysed for the gene, no N, and any reference bases given (deleted
bases, a substitution's reference) equal to the FASTA's.
"""
import difflib
import re
from dataclasses import dataclass

from .align import Event, reverse_complement
from .texts import tx

# The chromosomes' RefSeq accessions, from UCSC's chromAlias tables
# (hgdownload.soe.ucsc.edu/goldenPath/<build>/bigZips/<build>.chromAlias.txt,
# 2026-10-28). hg19's chrM is NC_001807.4, not the rCRS of hg38.
_GRCH37 = {"1": 10, "2": 11, "3": 11, "4": 11, "5": 9, "6": 11, "7": 13, "8": 10, "9": 11, "10": 10, "11": 9,
           "12": 11, "13": 10, "14": 8, "15": 9, "16": 9, "17": 10, "18": 9, "19": 9, "20": 10, "21": 8, "22": 10,
           "X": 10, "Y": 9}
_GRCH38 = {"1": 11, "2": 12, "3": 12, "4": 12, "5": 10, "6": 12, "7": 14, "8": 11, "9": 12, "10": 11, "11": 10,
           "12": 12, "13": 11, "14": 9, "15": 10, "16": 10, "17": 11, "18": 10, "19": 10, "20": 11, "21": 9, "22": 11,
           "X": 11, "Y": 10}


def _accession(chrom, version):
    number = {"X": 23, "Y": 24}.get(chrom) or int(chrom)
    return f"NC_{number:06d}.{version}"


ACCESSIONS = {acc: (build, chrom) for build, table in (("hg19", _GRCH37), ("hg38", _GRCH38))
              for chrom, version in table.items() for acc in [_accession(chrom, version)]}
ACCESSIONS["NC_001807.4"] = ("hg19", "M")
ACCESSIONS["NC_012920.1"] = ("hg38", "M")

KINDS = {"deletion": "deletion", "del": "deletion", "tandem duplication": "duplication", "duplication": "duplication",
         "dup": "duplication", "inverted tandem duplication": "inverted duplication",
         "inverted duplication": "inverted duplication", "inversion": "inversion", "inv": "inversion",
         "insertion": "insertion", "ins": "insertion"}
_PLAIN = re.compile(r"(?P<kind>[a-z ]+?)\s+(?:chr)?(?P<chrom>[0-9]{1,2}|X|Y|M|MT)\s*:\s*(?P<a>[\d,]+)"
                    r"(?:\s*-\s*(?P<b>[\d,]+))?(?:\s+(?P<seq>[ACGTN]+))?(?P<inv>\s+inverted)?", re.IGNORECASE)
_HGVS = re.compile(r"(?P<acc>NC_\d+\.\d+)\s*:\s*g\.(?P<a>\d+)(?:_(?P<b>\d+))?"
                   r"(?:(?P<op>delins|del|dup|inv|ins)(?P<seq>[ACGTN]*)|(?P<sub_ref>[ACGT])>(?P<sub_alt>[ACGT]))",
                   re.IGNORECASE)


_HGVS_C = re.compile(r"(?:(?P<gene>[A-Za-z][A-Za-z0-9-]*)\s*:?\s*)?(?:(?P<acc>N[MR]_\d+(?:\.\d+)?)(?:\([^)]*\))?\s*:?\s*)?c\.(?P<a>[-*]?\d+(?:[+-]\d+)?)"
                     r"(?:_(?P<b>[-*]?\d+(?:[+-]\d+)?))?"
                     r"(?:(?P<op>delins|del|dup|inv|ins)(?P<seq>[ACGTN]*)|(?P<sub_ref>[ACGT])>(?P<sub_alt>[ACGT]))",
                     re.IGNORECASE)


_OPS = r"(?:delins|del|dup|inv|ins)"


def normalize(line):
    """A line with the usual slips undone, so the patterns below can stay strict: stray spaces (also non-breaking
    and zero-width), other dashes, > spelled as → or &gt;, NM152534.5 / nm 152534 / NM-152534 as NM_152534.5,
    "c .625 C > A", "c.625_627 del", "c.3246 dup", a space before the version dot, a trailing dot or comma."""
    line = line.replace("&gt;", ">").replace("→", ">").replace("＞", ">")
    line = re.sub(r"[\u200b\u200c\u200d\ufeff]", "", line).replace("\u00a0", " ")
    line = re.sub(r"[\u2010-\u2015\u2212]", "-", line)
    line = re.sub(r"\s+", " ", line).strip().rstrip(".,;")
    line = re.sub(r"\b(N[MRC])[\s_-]*(\d+)\s*\.\s*(\d+)", r"\1_\2.\3", line, flags=re.I)
    line = re.sub(r"\b(N[MRC])[\s_-]*(\d{4,})", r"\1_\2", line, flags=re.I)
    line = re.sub(r"\b([cg])\s*\.\s*(?=[-*]?\d)", lambda m: m.group(1).lower() + ".", line, flags=re.I)
    line = re.sub(r"\bexon\s*\d+\b[\s,;:]*", "", line, flags=re.I)             # "Exon 35" in a pasted report line
    line = re.sub(r"[\s(,;]+\(?p\.\S*$", "", line)                              # a trailing protein change: p.Lys1083*
    if re.search(r"\b[cg]\.", line):
        line = re.sub(r"\s*>\s*", ">", line)
        line = re.sub(r"(\d)\s*([_+-])\s*(?=[-*]?\d)", r"\1\2", line)
        line = re.sub(r"(\d|[ACGT])\s+(?=" + _OPS + r"\b|[ACGT]>)", r"\1", line, flags=re.I)
        line = re.sub(r"\b(" + _OPS + r")\s+(?=[ACGTN]+\b)", r"\1", line, flags=re.I)
    return line


@dataclass
class CoordEvent:
    line: int
    text: str
    kind: str           # deletion, duplication, inverted duplication, inversion, insertion, delins, SNV
    chrom: str          # "17"
    start: int          # the reference stretch (an insertion: the base it follows, start == end)
    end: int
    sequence: str = ""  # inserted bases (insertion, delins, SNV's alternative)
    ref: str = ""       # reference bases given, to check
    transcript: str = ""    # accession of the transcript a c. line was read on
    note: str = ""      # what was adapted (another version of the transcript), shown in the differences table


def parse(text, build, transcript=None, fetch=None):
    """[CoordEvent] of the "From coordinates" box. Raises ValueError naming the
    line for anything it can't read, or an HGVS accession of the other build.
    HGVS c. lines need the gene's transcripts (a list of transcripts.Transcript,
    the reference transcript first) and fetch(a, b) for the chromosome."""
    out = []
    for n, raw in enumerate(text.splitlines(), 1):
        line = normalize(raw)
        if not line or line.startswith("#"):
            continue
        m = _HGVS.fullmatch(line)
        if m:
            out.append(_hgvs(n, line, m, build))
            continue
        m = _HGVS_C.fullmatch(line)
        if m:
            out.append(_hgvs_c(n, line, m, transcript, fetch))
            continue
        m = _PLAIN.fullmatch(line)
        word = m.group("kind").strip().lower() if m else ""
        if m and word not in KINDS:          # a slip in the word ("delition", "duplcation") -> the closest one
            word = next(iter(difflib.get_close_matches(word, KINDS, 1, 0.75)), word)
        if not m or word not in KINDS:
            raise ValueError(tx("Line {n} ({line}): not an event like \"deletion chr17:17228330-17228462\", "
                                "\"insertion chr17:17228330 ACGT\" or NC_000017.11:g.17228330_17228462del.", n=n,
                                line=repr(line)))
        kind = KINDS[word]
        if m.group("inv") and kind == "duplication":
            kind = "inverted duplication"
        a = int(m.group("a").replace(",", ""))
        b = int(m.group("b").replace(",", "")) if m.group("b") else None
        seq = (m.group("seq") or "").upper()
        chrom = "M" if m.group("chrom").upper() == "MT" else m.group("chrom").upper()
        if kind == "insertion":
            if b is not None or not seq:
                raise ValueError(tx("Line {n}: an insertion is a position and the inserted bases, e.g. "
                                    "\"insertion chr17:17228330 ACGT\" (inserted after that position).", n=n))
            out.append(CoordEvent(n, line, kind, chrom, a, a, sequence=seq))
            continue
        if b is None:
            b = a
        if kind != "deletion" and seq:
            raise ValueError(tx("Line {n}: only a deletion takes bases after its coordinates (the deleted ones).", n=n))
        out.append(CoordEvent(n, line, kind, chrom, a, b, ref=seq))
    for e in out:
        if e.start < 1 or e.end < e.start:
            raise ValueError(tx("Line {n}: the start has to be at least 1 and not after the end.", n=e.line))
    return out


def _hgvs(n, line, m, build):
    acc = m.group("acc").upper()
    if acc not in ACCESSIONS:
        raise ValueError(tx("Line {n}: {acc} isn't a GRCh37 or GRCh38 chromosome accession.", n=n, acc=acc))
    acc_build, chrom = ACCESSIONS[acc]
    if acc_build != build:
        raise ValueError(tx("Line {n}: {acc} is a {assembly} chromosome, but {build} is chosen.", n=n, acc=acc,
                            assembly="GRCh38 (hg38)" if acc_build == "hg38" else "GRCh37 (hg19)", build=build))
    a = int(m.group("a"))
    b = int(m.group("b")) if m.group("b") else a
    if m.group("sub_ref"):
        if m.group("b"):
            raise ValueError(tx("Line {n}: a substitution is at one position.", n=n))
        return CoordEvent(n, line, "SNV", chrom, a, a, sequence=m.group("sub_alt").upper(),
                          ref=m.group("sub_ref").upper())
    op, seq = m.group("op").lower(), m.group("seq").upper()
    if op == "ins":
        if b != a + 1 or not seq:
            raise ValueError(tx("Line {n}: an HGVS insertion names the two bases it lies between (g.100_101insACGT) "
                                "and the inserted bases.", n=n))
        return CoordEvent(n, line, "insertion", chrom, a, a, sequence=seq)
    if op == "delins":
        if not seq:
            raise ValueError(tx("Line {n}: delins needs the inserted bases.", n=n))
        return CoordEvent(n, line, "delins", chrom, a, b, sequence=seq)
    kind = {"del": "deletion", "dup": "duplication", "inv": "inversion"}[op]
    if seq and len(seq) != b - a + 1:
        raise ValueError(tx("Line {n}: {bases} bases given for {positions:,} positions.", n=n, bases=len(seq),
                            positions=b - a + 1))
    return CoordEvent(n, line, kind, chrom, a, b, ref=seq)


def _hgvs_c(n, line, m, transcripts, fetch):
    """An HGVS c. line as a CoordEvent on the chromosome: positions through the transcript's own numbering,
    bases complemented (and an insertion's anchor moved) for a minus-strand gene."""
    from . import cdna

    if not transcripts:
        raise ValueError(tx("Line {n}: an HGVS c. position needs the gene to be chosen first.", n=n))
    acc, note = (m.group("acc") or "").upper(), ""
    gene = m.group("gene")
    if gene and not any(gene.upper() in (t.symbol.upper(), getattr(t, "gene", "").upper()) for t in transcripts):
        raise ValueError(tx("Line {n}: {gene} isn't the chosen gene ({known}).", n=n, gene=gene,
                            known=transcripts[0].symbol))
    if acc:
        base = acc.split(".")[0]
        hits = [t for t in transcripts if t.base_accession == base]
        if not hits:
            raise ValueError(tx("Line {n}: {acc} isn't a transcript of this gene in the table ({known}).", n=n,
                                acc=acc, known=", ".join(t.accession for t in transcripts[:6])))
        transcript = hits[0]
        if "." in acc and transcript.accession != acc:
            note = tx("{acc} isn't in the table; {have} was used (check that its c. numbering is the same).",
                      acc=acc, have=transcript.accession)
    else:
        transcript = transcripts[0]
        note = tx("c. positions read on {acc}, the gene's reference transcript; for another transcript write its "
                  "accession (NM_...).", acc=transcript.accession)
    if transcript.cds is None:
        raise ValueError(tx("Line {n}: {acc} is non-coding, so it has no c. numbering.", n=n, acc=transcript.accession))
    ref = cdna.reference(fetch, transcript)
    try:
        x = cdna.c_to_genomic(ref, m.group("a"))
        y = cdna.c_to_genomic(ref, m.group("b")) if m.group("b") else x
    except ValueError as exc:
        raise ValueError(tx("Line {n}: {why}", n=n, why=str(exc)))
    minus = transcript.strand == "-"
    flip = (lambda s: reverse_complement(s.upper())) if minus else (lambda s: s.upper())
    a, b = min(x, y), max(x, y)
    chrom = transcript.chrom[3:]
    if m.group("sub_ref"):
        if m.group("b"):
            raise ValueError(tx("Line {n}: a substitution is at one position.", n=n))
        return CoordEvent(n, line, "SNV", chrom, a, a, sequence=flip(m.group("sub_alt")), ref=flip(m.group("sub_ref")), note=note, transcript=transcript.accession)
    op, seq = m.group("op").lower(), m.group("seq").upper()
    if op == "ins":
        if b - a != 1 or not seq:
            raise ValueError(tx("Line {n}: a c. insertion names the two bases it lies between (c.100_101insACGT; in "
                                "an intron, both positions next to each other) and the inserted bases.", n=n))
        return CoordEvent(n, line, "insertion", chrom, a, a, sequence=flip(seq), note=note, transcript=transcript.accession)
    if op == "delins":
        if not seq:
            raise ValueError(tx("Line {n}: delins needs the inserted bases.", n=n))
        return CoordEvent(n, line, "delins", chrom, a, b, sequence=flip(seq), note=note, transcript=transcript.accession)
    kind = {"del": "deletion", "dup": "duplication", "inv": "inversion"}[op]
    if seq and len(seq) != b - a + 1:
        raise ValueError(tx("Line {n}: {bases} bases given for {positions:,} positions.", n=n, bases=len(seq),
                            positions=b - a + 1))
    return CoordEvent(n, line, kind, chrom, a, b, ref=flip(seq) if seq else "", note=note, transcript=transcript.accession)


def to_events(parsed, chrom, region, fetch, chrom_length):
    """align.Event objects (apply=True) of parsed events on `chrom` (the
    gene's), checked against the reference: fetch(a, b) reads the
    chromosome; region (start, end): the region analysed for the gene, which
    every event has to lie in. Raises ValueError (naming the line) when a
    check fails."""
    events = []
    for e in parsed:
        n = e.line
        if e.chrom != chrom:
            raise ValueError(tx("Line {n}: chr{chrom}, but the gene is on chr{gene_chrom}.", n=n, chrom=e.chrom,
                                gene_chrom=chrom))
        last = e.end + (1 if e.kind == "insertion" else 0)
        if e.end > chrom_length:
            raise ValueError(tx("Line {n}: {end:,} is past the chromosome's end ({length:,}).", n=n, end=e.end,
                                length=chrom_length))
        if e.start < region[0] or last > region[1]:
            raise ValueError(tx("Line {n}: {start:,}..{end:,} is outside the region analysed for this gene "
                                "({r0:,}..{r1:,}).", n=n, start=e.start, end=e.end, r0=region[0], r1=region[1]))
        ref = fetch(e.start, e.end).upper()
        if "N" in ref:
            raise ValueError(tx("Line {n}: the reference has N (unknown bases) in {start:,}..{end:,}.", n=n,
                                start=e.start, end=e.end))
        if e.ref and e.ref != ref:
            cut = lambda s: s[:30] + ("..." if len(s) > 30 else "")
            raise ValueError(tx("Line {n}: the reference at {where} is {ref}, not {given}.", n=n,
                                where=f"chr{chrom}:{e.start:,}" + (f"-{e.end:,}" if e.end != e.start else ""),
                                ref=cut(ref), given=cut(e.ref)))
        size = e.end - e.start + 1
        note = "given as coordinates"
        if e.kind == "deletion":
            anchor = fetch(e.start - 1, e.start - 1).upper()
            ev = Event("deletion", e.start - 1, anchor + ref, anchor, e.start, e.end, "", size)
        elif e.kind in ("duplication", "inverted duplication"):
            copy = ref if e.kind == "duplication" else reverse_complement(ref)
            ev = Event("duplication", e.end, ref[-1], ref[-1] + copy, e.end + 1, e.end, copy, size)
            note = (f"tandem duplication of {e.start:,}..{e.end:,}" if e.kind == "duplication" else
                    f"inverted tandem duplication of {e.start:,}..{e.end:,} (its reverse complement right after "
                    "it)") + ", given as coordinates"
        elif e.kind == "inversion":
            ev = Event("inversion", e.start, ref, reverse_complement(ref), e.start, e.end, reverse_complement(ref),
                       size)
        elif e.kind == "insertion":
            ev = Event("insertion", e.start, ref, ref + e.sequence, e.start + 1, e.start, e.sequence,
                       len(e.sequence))
        elif e.kind == "delins":
            ev = Event("complex", e.start, ref, e.sequence, e.start, e.end, e.sequence, max(size, len(e.sequence)))
        else:
            ev = Event("SNV", e.start, ref, e.sequence, e.start, e.start, e.sequence, 1)
        ev.transcript = e.transcript
        ev.apply, ev.note = True, note + ("; " + e.note if e.note else "")
        events.append(ev)
    events.sort(key=lambda x: (x.start, x.end))
    for a, b in zip(events, events[1:]):
        if b.start <= a.end or (a.start == b.start and a.end < a.start and b.end < b.start):
            raise ValueError(tx("The {kind_a} at {a:,} and the {kind_b} at {b:,} overlap.", kind_a=a.kind, a=a.start,
                                kind_b=b.kind, b=b.start))
    return events
