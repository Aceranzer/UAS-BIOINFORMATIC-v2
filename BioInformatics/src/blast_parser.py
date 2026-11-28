"""Modul untuk membaca dan mengekstrak hasil pencarian homolog dari file BLAST XML."""

from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional
import xml.etree.ElementTree as ET


@dataclass
class BlastHit:
    """Representasi satu homolog terbaik (HSP teratas) dari satu Hit BLAST."""

    num: int
    hit_id: str
    accession: str
    description: str
    hit_len: int
    bit_score: float
    score: int
    evalue: float
    identity: int
    positive: int
    gaps: int
    align_len: int
    query_from: int
    query_to: int
    hit_from: int
    hit_to: int

    @property
    def identity_percent(self) -> float:
        """Persentase identitas residu pada alignment HSP."""
        if self.align_len == 0:
            return 0.0
        return (self.identity / self.align_len) * 100.0

    @property
    def positive_percent(self) -> float:
        """Persentase residu positif (identik + substitusi konservatif)."""
        if self.align_len == 0:
            return 0.0
        return (self.positive / self.align_len) * 100.0


@dataclass
class BlastSummary:
    """Ringkasan metadata dan daftar hit dari file BLAST XML."""

    program: str
    version: str
    database: str
    query_id: str
    query_def: str
    query_len: int
    hits: List[BlastHit]


def _get_text(element: Optional[ET.Element], tag: str, default: str = "") -> str:
    if element is None:
        return default
    child = element.find(tag)
    if child is None or child.text is None:
        return default
    return child.text.strip()


def parse_blast_xml(filepath: str | Path, max_hits: Optional[int] = None) -> BlastSummary:
    """Membaca file BLAST XML standar NCBI dan mengembalikan BlastSummary.

    Args:
        filepath: Lokasi file BLAST XML (.xml).
        max_hits: Batas maksimum jumlah hit yang diambil (opsional).

    Returns:
        Objek BlastSummary berisi informasi query dan daftar BlastHit.

    Raises:
        FileNotFoundError: Jika file XML tidak ditemukan.
        ValueError: Jika struktur XML bukan BlastOutput yang valid.
    """
    path = Path(filepath)
    if not path.exists():
        raise FileNotFoundError(f"File BLAST XML tidak ditemukan: {path}")

    tree = ET.parse(path)
    root = tree.getroot()
    if root.tag != "BlastOutput":
        raise ValueError(f"Root XML bukan 'BlastOutput', ditemukan: '{root.tag}'")

    program = _get_text(root, "BlastOutput_program", "blastp")
    version = _get_text(root, "BlastOutput_version", "-")
    database = _get_text(root, "BlastOutput_db", "-")
    query_id = _get_text(root, "BlastOutput_query-ID", "-")
    query_def = _get_text(root, "BlastOutput_query-def", "-")
    query_len = int(_get_text(root, "BlastOutput_query-len", "0"))

    hits: List[BlastHit] = []
    iteration = root.find("BlastOutput_iterations/Iteration")
    if iteration is not None:
        for hit_elem in iteration.findall("Iteration_hits/Hit"):
            hsp_elem = hit_elem.find("Hit_hsps/Hsp")
            if hsp_elem is None:
                continue

            hit = BlastHit(
                num=int(_get_text(hit_elem, "Hit_num", str(len(hits) + 1))),
                hit_id=_get_text(hit_elem, "Hit_id", "-"),
                accession=_get_text(hit_elem, "Hit_accession", "-"),
                description=_get_text(hit_elem, "Hit_def", "-"),
                hit_len=int(_get_text(hit_elem, "Hit_len", "0")),
                bit_score=float(_get_text(hsp_elem, "Hsp_bit-score", "0.0")),
                score=int(_get_text(hsp_elem, "Hsp_score", "0")),
                evalue=float(_get_text(hsp_elem, "Hsp_evalue", "1.0")),
                identity=int(_get_text(hsp_elem, "Hsp_identity", "0")),
                positive=int(_get_text(hsp_elem, "Hsp_positive", "0")),
                gaps=int(_get_text(hsp_elem, "Hsp_gaps", "0")),
                align_len=int(_get_text(hsp_elem, "Hsp_align-len", "0")),
                query_from=int(_get_text(hsp_elem, "Hsp_query-from", "0")),
                query_to=int(_get_text(hsp_elem, "Hsp_query-to", "0")),
                hit_from=int(_get_text(hsp_elem, "Hsp_hit-from", "0")),
                hit_to=int(_get_text(hsp_elem, "Hsp_hit-to", "0")),
            )
            hits.append(hit)
            if max_hits is not None and len(hits) >= max_hits:
                break

    return BlastSummary(
        program=program,
        version=version,
        database=database,
        query_id=query_id,
        query_def=query_def,
        query_len=query_len,
        hits=hits,
    )
