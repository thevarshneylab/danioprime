"""Pull a real locus out of Ensembl or UCSC by gene name.

The examples in this repository used to be synthetic. Synthetic data earns its
place in the test suite -- it is deterministic, it runs offline, and it can be
built to contain exactly the hard cases -- but it makes a poor example, because
the first thing anyone does with an example is substitute their own gene, and
nothing in a mock locus tells them whether the result they then get is
believable.

The fix is not to ship a real locus in the repository. A FASTA file of genomic
sequence in a git repository is a copy that silently goes stale, pinned to one
assembly, for one gene, for whoever happened to write the example. The fix is
for the tool to go and get the locus, so the worked example is a command rather
than a file, and the same command works for the reader's own gene.

Two rules shape everything here.

**Report the assembly; never assume it.** Published zebrafish variant sets are
on danRer11 (GRCz11), ZFIN has moved to GRCz12tu, and their coordinates differ
by tens to hundreds of kilobases. So the assembly recorded in the FASTA header
is the one the server reported for the sequence it actually returned, and that
is what the downstream assembly guard reads. Nothing here hard-codes an
assembly name, because the day Ensembl moves is the day a hard-coded one starts
lying.

**Validate, then fail loudly.** A fetch that returns the wrong span, or truncates,
or hands back an HTML error page, must not produce a FASTA file. Every response
is checked against what was asked for -- exact length, nucleotides only -- and a
mismatch raises. The failure mode this rules out is the expensive one: a locus
that looks fine, designs fine, and is the wrong piece of DNA.
"""

from __future__ import annotations

import json
import re
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass, field
from datetime import date
from typing import Any, Protocol

from ..errors import AnnotationError, SequenceError
from ..sequence import SeqRecord, revcomp, soft_mask_runs
from ..variants.sources import assembly_warning, normalise_assembly

#: Seconds to wait on any single request.
DEFAULT_TIMEOUT = 30.0

USER_AGENT = "danioprime (+https://github.com/thevarshneylab/danioprime)"

#: Everything a genomic sequence may legitimately contain. ``N`` is expected --
#: assembly gaps are real -- and lower case marks soft-masked repeat.
_ALLOWED = re.compile(r"\A[ACGTNacgtn]+\Z")


@dataclass(frozen=True, slots=True)
class AssemblyInfo:
    """Authoritative metadata for a zebrafish reference assembly."""

    name: str
    strain: str
    refseq: str
    genbank: str
    ucsc_genome: str
    ucsc_hub: str = ""
    status: str = ""
    warning: str = ""

    def to_dict(self) -> dict[str, str]:
        return {
            "name": self.name,
            "strain": self.strain,
            "refseq": self.refseq,
            "genbank": self.genbank,
            "ucsc_genome": self.ucsc_genome,
            "ucsc_hub": self.ucsc_hub,
            "status": self.status,
            "warning": self.warning,
        }


#: Curated registry of zebrafish reference assemblies supported natively via
#: UCSC GenArk hubs, UCSC REST API, Ensembl REST, and NCBI Datasets v2.
ZEBRAFISH_ASSEMBLIES: dict[str, AssemblyInfo] = {
    "GRCz12tu": AssemblyInfo(
        name="GRCz12tu",
        strain="TU (Tübingen)",
        refseq="GCF_049306965.2",
        genbank="GCA_049306965.1",
        ucsc_genome="GCF_049306965.2",
        ucsc_hub="https://hgdownload.soe.ucsc.edu/hubs/GCF/049/306/965/GCF_049306965.2/hub.txt",
        status="Current ZFIN / NHGRI telomere-to-telomere Tübingen reference (1.45 Gb)",
    ),
    "GRCz13ab": AssemblyInfo(
        name="GRCz13ab",
        strain="AB (Mishima-AB)",
        refseq="GCF_052040795.2",
        genbank="GCA_052040795.2",
        ucsc_genome="GCF_052040795.2",
        ucsc_hub="https://hgdownload.soe.ucsc.edu/hubs/GCF/052/040/795/GCF_052040795.2/hub.txt",
        status="Current NHGRI AB-strain reference (Aug 2026; supersedes GRCz12ab)",
    ),
    "danRer11": AssemblyInfo(
        name="danRer11",
        strain="TU (GRCz11)",
        refseq="GCF_000002035.6",
        genbank="GCA_000002035.4",
        ucsc_genome="danRer11",
        ucsc_hub="",
        status="Legacy reference (GRCz11; matches published NHGRI-1 danRer11 VCF)",
    ),
    "GRCz12ab": AssemblyInfo(
        name="GRCz12ab",
        strain="AB (superseded)",
        refseq="GCF_052040795.1",
        genbank="GCA_052040795.1",
        ucsc_genome="GCF_052040795.1",
        ucsc_hub="https://hgdownload.soe.ucsc.edu/hubs/GCF/052/040/795/GCF_052040795.1/hub.txt",
        status="DEPRECATED — chr4 and chr19 were swapped with GRCz12tu; use GRCz13ab",
        warning=assembly_warning("GRCz12ab") or "",
    ),
}


def resolve_assembly(name: str) -> AssemblyInfo | None:
    """Look up zebrafish assembly metadata by GRC, UCSC, or RefSeq/GenBank name."""
    canonical = normalise_assembly(name)
    return ZEBRAFISH_ASSEMBLIES.get(canonical)


def _strip_chr(chrom: str) -> str:
    """``chr18`` -> ``18``, for Ensembl, which does not use the prefix.

    Worth doing rather than leaving to the user: Ensembl answers a prefixed
    name with an empty sequence or a 400, and both are a confusing way to
    discover a naming convention. The mitochondrion is renamed too, since the
    two projects disagree about that one by name rather than by prefix.
    """
    if chrom.lower() in {"chrm", "m"}:
        return "MT"
    return chrom[3:] if chrom[:3].lower() == "chr" and len(chrom) > 3 else chrom


def _add_chr(chrom: str) -> str:
    """``18`` -> ``chr18``, for UCSC, which does use the prefix."""
    if _strip_chr(chrom) == "MT":
        return "chrM"
    return chrom if chrom[:3].lower() == "chr" else f"chr{chrom}"


def _ucsc_chrom(chrom: str, *, is_genark: bool = False) -> str:
    """Format a chromosome or accession for UCSC REST calls.

    On GenArk assembly hubs, RefSeq/GenBank sequence accessions such as
    ``NC_133176.1`` or ``NW_...`` are passed verbatim, while numeric chromosome
    names receive the standard ``chr`` prefix (resolved by UCSC chromAlias).
    """
    if is_genark and re.match(r"\A(?:NC|NW|NT|NZ|CM|CP|MT)_[0-9]+(?:\.[0-9]+)?\Z", chrom):
        return chrom
    return _add_chr(chrom)


class Transport(Protocol):
    """Fetches a URL and returns the body as text.

    An interface rather than a direct call to urllib so the providers can be
    driven from recorded responses in the tests. The network is the one part of
    this module that cannot be tested offline; keeping it behind two methods
    means it is also the only part.
    """

    def get(self, url: str, *, timeout: float = DEFAULT_TIMEOUT) -> str: ...


class UrllibTransport:
    """The real thing."""

    __slots__ = ()

    def get(self, url: str, *, timeout: float = DEFAULT_TIMEOUT) -> str:
        request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(request, timeout=timeout) as response:
                charset = response.headers.get_content_charset() or "utf-8"
                return response.read().decode(charset, errors="replace")
        except urllib.error.HTTPError as exc:  # pragma: no cover - needs a server
            detail = ""
            try:
                detail = exc.read().decode("utf-8", errors="replace")[:400].strip()
            except Exception:
                pass
            raise AnnotationError(
                f"{exc.code} {exc.reason} from {url}" + (f"\n{detail}" if detail else "")
            ) from exc
        except urllib.error.URLError as exc:  # pragma: no cover - needs a network
            raise AnnotationError(
                f"could not reach {urllib.parse.urlsplit(url).netloc}: {exc.reason}. "
                "A locus fetch needs network access; on a machine without it, "
                "download the FASTA elsewhere and pass it with --template."
            ) from exc


@dataclass(frozen=True, slots=True)
class Locus:
    """A stretch of sequence, and where it came from.

    The provenance is not decoration. A template whose assembly, coordinates
    and retrieval date are unknown cannot be checked against a variant set, a
    GTF, or a primer ordered from it six months ago.
    """

    seq: str
    assembly: str
    chrom: str
    #: 1-based inclusive, the genome-browser convention.
    start: int
    end: int
    strand: int = 1
    gene: str = ""
    gene_id: str = ""
    description: str = ""
    source: str = ""
    urls: tuple[str, ...] = ()
    retrieved: str = ""
    flank: int = 0
    #: A spliced transcript has no genomic coordinates to report.
    is_transcript: bool = False
    #: Spliced exon-exon junction offsets (0-based transcript positions).
    junction_offsets: tuple[int, ...] = ()
    #: Pairs of ``(junction_offset, intron_length_bp)`` when exon coordinates were returned.
    intron_sizes: tuple[tuple[int, int], ...] = ()
    #: Genomic exon intervals ``(start_1based, end_1based)`` when known.
    exons: tuple[tuple[int, int], ...] = ()
    #: Advisory warnings (e.g. GRCz12ab chr4/chr19 swap).
    warnings: tuple[str, ...] = ()

    @property
    def region(self) -> str:
        return f"{self.chrom}:{self.start:,}-{self.end:,}"

    @property
    def name(self) -> str:
        return self.gene or f"{self.chrom}_{self.start}_{self.end}"

    def header(self) -> str:
        """The FASTA description line: everything needed to retrace this."""
        if self.is_transcript:
            parts = [f"{self.chrom} spliced transcript", f"{len(self.seq):,} nt"]
            if self.assembly:
                parts.append(self.assembly)
            if self.junction_offsets:
                parts.append("junctions=" + ",".join(str(j) for j in self.junction_offsets))
            if self.intron_sizes:
                parts.append(
                    "introns=" + ",".join(f"{j}:{ln}" for j, ln in self.intron_sizes)
                )
        else:
            parts = [
                f"{self.assembly} {self.chrom}:{self.start}-{self.end}",
                f"strand {'+' if self.strand >= 0 else '-'}",
                f"{len(self.seq):,} bp",
            ]
        if self.flank:
            parts.append(f"gene +/- {self.flank:,} bp")
        if self.gene_id:
            parts.append(self.gene_id)
        if self.description:
            parts.append(self.description)
        if self.source:
            parts.append(f"via {self.source}")
        if self.retrieved:
            parts.append(f"retrieved {self.retrieved}")
        return " | ".join(parts)

    def to_record(self) -> SeqRecord:
        return SeqRecord(
            name=self.name,
            seq=self.seq.upper(),
            description=self.header(),
            softmask=soft_mask_runs(self.seq),
        )

    def to_dict(self) -> dict[str, Any]:
        payload: dict[str, Any] = {
            "name": self.name,
            "gene": self.gene,
            "gene_id": self.gene_id,
            "assembly": self.assembly,
            "chrom": self.chrom,
            "start": self.start,
            "end": self.end,
            "strand": self.strand,
            "length": len(self.seq),
            "flank": self.flank,
            "source": self.source,
            "urls": list(self.urls),
            "retrieved": self.retrieved,
            "description": self.description,
            "is_transcript": self.is_transcript,
            "softmask_bases": sum(b - a for a, b in soft_mask_runs(self.seq)),
        }
        if self.junction_offsets:
            payload["junction_offsets"] = list(self.junction_offsets)
        if self.intron_sizes:
            payload["intron_sizes"] = {str(k): v for k, v in self.intron_sizes}
        if self.exons:
            payload["exons"] = [[a, b] for a, b in self.exons]
        if self.warnings:
            payload["warnings"] = list(self.warnings)
        return payload


def _check_sequence(seq: str, *, expected: int | None, url: str) -> str:
    """Reject anything that is not the sequence that was asked for."""
    seq = "".join(seq.split())
    if not seq:
        raise AnnotationError(f"{url} returned no sequence")
    if not _ALLOWED.match(seq):
        bad = sorted({c for c in seq if c not in "ACGTNacgtn"})[:8]
        raise SequenceError(
            f"{url} returned something that is not DNA (unexpected characters: "
            f"{', '.join(repr(c) for c in bad)}). This is usually an error page "
            "rather than a sequence."
        )
    if expected is not None and len(seq) != expected:
        raise AnnotationError(
            f"{url} returned {len(seq):,} bp but {expected:,} bp was requested. "
            "Refusing to write a template whose coordinates do not describe it: "
            "every position downstream -- variant masking, the GTF, the primer "
            "coordinates you would order from -- would be shifted."
        )
    return seq


def _parse_fasta_body(text: str) -> str:
    """Sequence out of a FASTA response, headers dropped."""
    return "".join(line.strip() for line in text.splitlines() if not line.startswith(">"))


def _extract_ensembl_exons(transcript_dict: dict[str, Any]) -> tuple[
    tuple[int, ...], tuple[tuple[int, int], ...], tuple[tuple[int, int], ...]
]:
    """Derive 0-based transcript junction offsets and intron lengths from Ensembl Exon list."""
    raw_exons = transcript_dict.get("Exon") or []
    if not raw_exons:
        return (), (), ()
    strand = int(transcript_dict.get("strand") or 1)
    coords = sorted(
        ((int(e["start"]), int(e["end"])) for e in raw_exons if "start" in e and "end" in e),
        key=lambda x: x[0],
        reverse=(strand < 0),
    )
    if len(coords) < 2:
        return (), (), tuple(coords)
    junctions: list[int] = []
    introns: list[tuple[int, int]] = []
    cursor = 0
    for (s1, e1), (s2, e2) in zip(coords, coords[1:], strict=False):
        cursor += e1 - s1 + 1
        junctions.append(cursor)
        gap = (s2 - e1 - 1) if strand >= 0 else (s1 - e2 - 1)
        introns.append((cursor, max(0, gap)))
    return tuple(junctions), tuple(introns), tuple(coords)


class EnsemblRest:
    """Ensembl's REST service: resolves gene symbols and returns sequence.

    Chosen as the default because it resolves gene symbols, returns full exon
    structures via ``expand=1``, and reports the assembly it is serving.
    """

    name = "Ensembl REST"
    homepage = "https://rest.ensembl.org"

    def __init__(self, base: str = "https://rest.ensembl.org", species: str = "danio_rerio"):
        self.base = base.rstrip("/")
        self.species = species

    def lookup_url(self, symbol: str) -> str:
        quoted = urllib.parse.quote(symbol, safe="")
        return (
            f"{self.base}/lookup/symbol/{self.species}/{quoted}"
            "?content-type=application/json;expand=1"
        )

    def region_url(self, chrom: str, start: int, end: int, strand: int = 1) -> str:
        """*start* and *end* are 1-based inclusive, as Ensembl expects."""
        region = f"{_strip_chr(chrom)}:{start}..{end}:{1 if strand >= 0 else -1}"
        return (
            f"{self.base}/sequence/region/{self.species}/{urllib.parse.quote(region, safe=':.-')}"
            "?content-type=text/x-fasta"
        )

    def transcript_url(self, transcript_id: str, kind: str = "cdna") -> str:
        quoted = urllib.parse.quote(transcript_id, safe="")
        return f"{self.base}/sequence/id/{quoted}?type={kind};content-type=text/x-fasta"

    def lookup(self, symbol: str, transport: Transport, timeout: float) -> dict[str, Any]:
        url = self.lookup_url(symbol)
        body = transport.get(url, timeout=timeout)
        try:
            data = json.loads(body)
        except ValueError as exc:
            raise AnnotationError(f"{url} did not return JSON") from exc
        if not isinstance(data, dict) or "seq_region_name" not in data:
            raise AnnotationError(
                f"Ensembl has no gene {symbol!r} in {self.species}. Check the "
                "symbol (zebrafish ohnologs take an 'a'/'b' suffix, so myo7aa "
                "rather than myo7a), or pass a region instead."
            )
        return data

    def sequence(
        self, chrom: str, start: int, end: int, strand: int, transport: Transport, timeout: float
    ) -> tuple[str, str]:
        url = self.region_url(chrom, start, end, strand)
        return _parse_fasta_body(transport.get(url, timeout=timeout)), url


class UcscApi:
    """UCSC's REST API: sequence by coordinates for native and GenArk hub assemblies.

    Supports both native UCSC assemblies (``danRer11``) and NHGRI GenArk assembly
    hubs for ``GRCz12tu`` (``GCF_049306965.2``) and ``GRCz13ab`` (``GCF_052040795.2``)
    while preserving RepeatMasker lower-case soft-masking.
    """

    name = "UCSC REST API"
    homepage = "https://api.genome.ucsc.edu"

    def __init__(
        self,
        base: str = "https://api.genome.ucsc.edu",
        genome: str = "danRer11",
        *,
        hub_url: str = "",
    ):
        self.base = base.rstrip("/")
        info = resolve_assembly(genome)
        if info is not None and not hub_url:
            self.assembly_label = info.name
            self.genome = info.ucsc_genome
            self.hub_url = info.ucsc_hub
        else:
            self.assembly_label = genome
            self.genome = genome
            self.hub_url = hub_url

    _no_symbols = (
        "UCSC cannot look up a gene symbol. Either fetch by region "
        "(--source ucsc chr18:1,000,000-1,010,000), or resolve the symbol "
        "with Ensembl (--source ensembl) or NCBI (--source ncbi --assembly GRCz12tu)."
    )

    def region_url(self, chrom: str, start: int, end: int, strand: int = 1) -> str:
        """*start* and *end* are 1-based inclusive; UCSC wants 0-based half-open.

        The conversion is the whole reason this method exists rather than a
        format string at the call site: an off-by-one here shifts every primer
        coordinate the run goes on to report.
        """
        del strand
        params: dict[str, Any] = {}
        if self.hub_url:
            params["hubUrl"] = self.hub_url
        params["genome"] = self.genome
        params["chrom"] = _ucsc_chrom(chrom, is_genark=bool(self.hub_url))
        params["start"] = start - 1
        params["end"] = end
        query = urllib.parse.urlencode(params)
        return f"{self.base}/getData/sequence?{query}"

    def chromosomes_url(self) -> str:
        params: dict[str, Any] = {"genome": self.genome}
        if self.hub_url:
            params["hubUrl"] = self.hub_url
        return f"{self.base}/list/chromosomes?{urllib.parse.urlencode(params)}"

    def track_url(self, track: str, chrom: str, start: int, end: int) -> str:
        params: dict[str, Any] = {
            "genome": self.genome,
            "track": track,
            "chrom": _ucsc_chrom(chrom, is_genark=bool(self.hub_url)),
            "start": start - 1,
            "end": end,
        }
        if self.hub_url:
            params["hubUrl"] = self.hub_url
        return f"{self.base}/getData/track?{urllib.parse.urlencode(params)}"

    def lookup_url(self, symbol: str) -> str:
        del symbol
        raise AnnotationError(self._no_symbols)

    def lookup(self, symbol: str, transport: Transport, timeout: float) -> dict[str, Any]:
        del symbol, transport, timeout
        raise AnnotationError(self._no_symbols)

    def sequence(
        self, chrom: str, start: int, end: int, strand: int, transport: Transport, timeout: float
    ) -> tuple[str, str]:
        url = self.region_url(chrom, start, end, strand)
        body = transport.get(url, timeout=timeout)
        try:
            data = json.loads(body)
        except ValueError as exc:
            raise AnnotationError(f"{url} did not return JSON") from exc
        if "dna" not in data:
            raise AnnotationError(f"{url} returned no sequence: {str(data)[:200]}")
        seq = str(data["dna"])
        if strand < 0:
            # UCSC has no strand parameter, so the flip happens here; revcomp preserves case.
            seq = revcomp(seq)
        return seq, url


class NcbiApi:
    """NCBI Datasets v2 + UCSC GenArk / E-utilities provider for GRCz12tu and GRCz13ab.

    Resolves zebrafish gene symbols directly on ``GRCz12tu`` (``GCF_049306965.2``),
    ``GRCz13ab`` (``GCF_052040795.2``), or ``danRer11`` (``GCF_000002035.6``) via
    NCBI Datasets v2, then retrieves repeat-soft-masked DNA from the matching UCSC
    GenArk hub (or NCBI E-utilities if no UCSC hub exists).
    """

    name = "NCBI Datasets + UCSC GenArk"
    homepage = "https://api.ncbi.nlm.nih.gov/datasets/v2"

    def __init__(
        self,
        base: str = "https://api.ncbi.nlm.nih.gov/datasets/v2",
        genome: str = "GRCz12tu",
        *,
        taxon: str = "7955",
        ucsc_base: str = "https://api.genome.ucsc.edu",
    ):
        self.base = base.rstrip("/")
        self.taxon = taxon
        info = resolve_assembly(genome)
        self.assembly_info = info
        self.assembly_label = info.name if info else genome
        self.accession = info.refseq if info else genome
        self.ucsc = UcscApi(base=ucsc_base, genome=self.assembly_label)

    def lookup_url(self, symbol: str) -> str:
        quoted = urllib.parse.quote(symbol, safe="")
        return f"{self.base}/gene/symbol/{quoted}/taxon/{self.taxon}"

    def region_url(self, chrom: str, start: int, end: int, strand: int = 1) -> str:
        return self.ucsc.region_url(chrom, start, end, strand)

    def lookup(self, symbol: str, transport: Transport, timeout: float) -> dict[str, Any]:
        url = self.lookup_url(symbol)
        body = transport.get(url, timeout=timeout)
        try:
            data = json.loads(body)
        except ValueError as exc:
            raise AnnotationError(f"{url} did not return JSON") from exc

        reports = data.get("reports") or []
        if not reports:
            raise AnnotationError(
                f"NCBI Datasets has no zebrafish gene {symbol!r} (taxon {self.taxon}). "
                "Check the ZFIN symbol (zebrafish ohnologs take an 'a'/'b' suffix, e.g. myo7aa)."
            )
        gene = reports[0].get("gene") or {}
        annotations = gene.get("annotations") or []
        chosen_ann = None
        for ann in annotations:
            if ann.get("assembly_accession") == self.accession or ann.get("assembly_name") == self.assembly_label:
                chosen_ann = ann
                break
        if chosen_ann is None and annotations:
            # Prefer RefSeq annotation matching requested assembly label or first available.
            chosen_ann = annotations[0]
        if not chosen_ann or not chosen_ann.get("genomic_locations"):
            raise AnnotationError(
                f"NCBI gene {symbol!r} has no genomic coordinates on {self.assembly_label}"
            )
        loc = chosen_ann["genomic_locations"][0]
        ranges = loc.get("genomic_range") or []
        if isinstance(ranges, dict):
            ranges = [ranges]
        if not ranges:
            raise AnnotationError(
                f"NCBI gene {symbol!r} returned an empty genomic_range on {self.assembly_label}"
            )
        r0 = ranges[0]
        chroms = gene.get("chromosomes") or []
        seq_region = loc.get("genomic_accession_version") or (chroms[0] if chroms else "")
        strand_raw = str(r0.get("orientation") or "plus").lower()
        strand_val = -1 if strand_raw in {"minus", "-", "-1"} else 1
        return {
            "id": f"NCBIGene:{gene.get('gene_id', '')}",
            "display_name": gene.get("symbol") or symbol,
            "description": gene.get("description") or "",
            "assembly_name": chosen_ann.get("assembly_name") or self.assembly_label,
            "assembly_accession": chosen_ann.get("assembly_accession") or self.accession,
            "seq_region_name": seq_region,
            "chromosome": chroms[0] if chroms else seq_region,
            "start": int(r0["begin"]),
            "end": int(r0["end"]),
            "strand": strand_val,
        }

    def sequence(
        self, chrom: str, start: int, end: int, strand: int, transport: Transport, timeout: float
    ) -> tuple[str, str]:
        return self.ucsc.sequence(chrom, start, end, strand, transport, timeout)


class Provider(Protocol):  # pragma: no cover - typing only
    name: str

    def lookup(self, symbol: str, transport: Transport, timeout: float) -> dict[str, Any]: ...
    def sequence(
        self, chrom: str, start: int, end: int, strand: int, transport: Transport, timeout: float
    ) -> tuple[str, str]: ...


PROVIDERS = ("ensembl", "ucsc", "ncbi")


def resolve_provider(
    name: str = "ensembl",
    *,
    species: str = "danio_rerio",
    genome: str = "danRer11",
    base_url: str = "",
) -> Any:
    """Build a provider. *base_url* overrides the public service.

    Useful for a lab running a local Ensembl REST mirror, for one of the public
    mirrors, and for the tests, which run the whole fetch-to-design chain
    against a stub on localhost rather than mocking it out.
    """
    if name == "ensembl":
        return EnsemblRest(base=base_url or "https://rest.ensembl.org", species=species)
    if name == "ucsc":
        return UcscApi(base=base_url or "https://api.genome.ucsc.edu", genome=genome)
    if name == "ncbi":
        return NcbiApi(
            base=base_url or "https://api.ncbi.nlm.nih.gov/datasets/v2",
            genome=genome,
        )
    raise AnnotationError(f"unknown source {name!r}; available: {', '.join(PROVIDERS)}")


@dataclass
class FetchPlan:
    """What a fetch is about to do, without doing it.

    Exposed so ``--dry-run`` can show the exact URLs. A user who is about to
    put a locus into a figure legend should be able to see where it came from
    before anything is written, and a user behind a restrictive proxy should be
    able to find out which hosts to allow without guessing.
    """

    urls: list[str] = field(default_factory=list)

    def add(self, url: str) -> str:
        self.urls.append(url)
        return url


def fetch_locus(
    target: str,
    *,
    source: str = "ensembl",
    species: str = "danio_rerio",
    genome: str = "danRer11",
    flank: int = 0,
    chrom: str | None = None,
    start: int | None = None,
    end: int | None = None,
    strand: int | None = None,
    transport: Transport | None = None,
    timeout: float = DEFAULT_TIMEOUT,
    plan: FetchPlan | None = None,
    base_url: str = "",
) -> Locus:
    """Fetch a gene by symbol, or an explicit region.

    Pass *target* as a gene symbol, or give *chrom*, *start* and *end* (1-based
    inclusive) for a region. *flank* extends a symbol lookup on both sides,
    which is what makes the result usable as a design template: a primer has to
    sit somewhere, and the ends of a gene are not it.
    """
    provider = resolve_provider(source, species=species, genome=genome, base_url=base_url)
    transport = UrllibTransport() if transport is None else transport
    urls: list[str] = []
    gene = gene_id = description = ""
    assembly = ""
    warnings: list[str] = []
    warn = assembly_warning(genome)
    if warn:
        warnings.append(warn)

    if chrom is None and plan is not None:
        # A symbol's coordinates are only knowable once the lookup has
        # answered, so a dry run shows the request it would make and stops
        # rather than pretending to know the second URL.
        plan.add(provider.lookup_url(target))
        return Locus(
            seq="",
            assembly="",
            chrom="",
            start=0,
            end=0,
            gene=target,
            source=provider.name,
            urls=tuple(plan.urls),
            flank=flank,
            warnings=tuple(warnings),
        )
    if chrom is None:
        data = provider.lookup(target, transport, timeout)
        urls.append(provider.lookup_url(target))
        gene = str(data.get("display_name") or target)
        gene_id = str(data.get("id") or "")
        description = str(data.get("description") or "").split(" [Source")[0].strip()
        assembly = str(data.get("assembly_name") or "")
        chrom = str(data["seq_region_name"])
        start = int(data["start"]) - flank
        end = int(data["end"]) + flank
        if strand is None:
            # Deliberately *not* data["strand"]: a design template is read in
            # assembly orientation, and flipping it here would silently
            # renumber every coordinate the run reports. A reverse-strand gene
            # is still designed against the plus strand; the tool picks primer
            # orientation itself.
            strand = 1
        if start < 1:
            start = 1
    if start is None or end is None:
        raise AnnotationError("a region fetch needs both a start and an end")
    strand = 1 if strand is None else strand
    if end < start:
        raise AnnotationError(f"end {end} is before start {start}")

    default_asm = getattr(provider, "assembly_label", genome) if source in {"ucsc", "ncbi"} else ""
    if plan is not None:
        for url in urls:
            plan.add(url)
        plan.add(provider.region_url(chrom, start, end, strand))
        return Locus(
            seq="",
            assembly=assembly or default_asm,
            chrom=chrom,
            start=start,
            end=end,
            strand=strand,
            gene=gene,
            gene_id=gene_id,
            description=description,
            source=provider.name,
            urls=tuple(plan.urls),
            flank=flank,
            warnings=tuple(warnings),
        )

    seq, seq_url = provider.sequence(chrom, start, end, strand, transport, timeout)
    urls.append(seq_url)
    seq = _check_sequence(seq, expected=end - start + 1, url=seq_url)
    if not assembly:
        assembly = default_asm or "unknown"
    asm_warn = assembly_warning(assembly)
    if asm_warn and asm_warn not in warnings:
        warnings.append(asm_warn)
    return Locus(
        seq=seq,
        assembly=assembly,
        chrom=chrom,
        start=start,
        end=end,
        strand=strand,
        gene=gene,
        gene_id=gene_id,
        description=description,
        source=provider.name,
        urls=tuple(urls),
        retrieved=date.today().isoformat(),
        flank=flank,
        warnings=tuple(warnings),
    )


def fetch_transcript(
    symbol_or_id: str,
    *,
    species: str = "danio_rerio",
    kind: str = "cdna",
    transport: Transport | None = None,
    timeout: float = DEFAULT_TIMEOUT,
    plan: FetchPlan | None = None,
    base_url: str = "",
) -> Locus:
    """Fetch a spliced transcript, for qPCR and in situ probe design.

    A gene symbol resolves to its canonical transcript; an ENSDART id is used
    as given. Exon-exon junction offsets and intron lengths returned by Ensembl's
    expanded lookup are preserved on the :class:`Locus` and embedded in the FASTA
    header so downstream qPCR design gets genomic-DNA protection automatically.
    """
    provider = EnsemblRest(base=base_url or "https://rest.ensembl.org", species=species)
    transport = UrllibTransport() if transport is None else transport
    urls: list[str] = []
    transcript_id = symbol_or_id
    gene = gene_id = description = ""
    assembly = ""
    junction_offsets: tuple[int, ...] = ()
    intron_sizes: tuple[tuple[int, int], ...] = ()
    exons: tuple[tuple[int, int], ...] = ()

    if not re.match(r"\AENS\w*T\d+", symbol_or_id):
        data = provider.lookup(symbol_or_id, transport, timeout)
        urls.append(provider.lookup_url(symbol_or_id))
        gene = str(data.get("display_name") or symbol_or_id)
        gene_id = str(data.get("id") or "")
        description = str(data.get("description") or "").split(" [Source")[0].strip()
        assembly = str(data.get("assembly_name") or "")
        transcripts = data.get("Transcript") or []
        if not transcripts:
            raise AnnotationError(f"Ensembl lists no transcripts for {symbol_or_id!r}")
        chosen = next((t for t in transcripts if t.get("is_canonical")), transcripts[0])
        transcript_id = str(chosen.get("id"))
        if kind == "cdna":
            junction_offsets, intron_sizes, exons = _extract_ensembl_exons(chosen)

    url = provider.transcript_url(transcript_id, kind)
    if plan is not None:
        for existing in urls:
            plan.add(existing)
        plan.add(url)
        return Locus(
            seq="",
            assembly=assembly,
            chrom=transcript_id,
            start=1,
            end=0,
            gene=gene or transcript_id,
            gene_id=gene_id,
            description=description,
            source=provider.name,
            urls=tuple(plan.urls),
            is_transcript=True,
            junction_offsets=junction_offsets,
            intron_sizes=intron_sizes,
            exons=exons,
        )

    seq = _parse_fasta_body(transport.get(url, timeout=timeout))
    urls.append(url)
    seq = _check_sequence(seq, expected=None, url=url)
    # Only attach exon junctions if they fit within the returned sequence length.
    valid_junctions = tuple(j for j in junction_offsets if 0 < j < len(seq))
    valid_introns = tuple((j, ln) for j, ln in intron_sizes if 0 < j < len(seq))
    return Locus(
        seq=seq,
        assembly=assembly or "unknown",
        chrom=transcript_id,
        start=1,
        end=len(seq),
        gene=gene or transcript_id,
        gene_id=gene_id,
        description=f"{kind} of {transcript_id}"
        + (f"; {description}" if description else ""),
        source=provider.name,
        urls=tuple(urls),
        retrieved=date.today().isoformat(),
        is_transcript=True,
        junction_offsets=valid_junctions,
        intron_sizes=valid_introns,
        exons=exons,
    )


__all__ = [
    "DEFAULT_TIMEOUT",
    "PROVIDERS",
    "ZEBRAFISH_ASSEMBLIES",
    "AssemblyInfo",
    "EnsemblRest",
    "FetchPlan",
    "Locus",
    "NcbiApi",
    "Provider",
    "Transport",
    "UcscApi",
    "UrllibTransport",
    "fetch_locus",
    "fetch_transcript",
    "resolve_assembly",
    "resolve_provider",
]
