"""Modul untuk menghitung skor konservasi residu dan mengidentifikasi daerah konservatif."""

from collections import Counter
from dataclasses import dataclass
import math
from typing import Dict, List, Optional

from .config import (
    DEFAULT_CONSERVATION_THRESHOLD,
    DEFAULT_MIN_REGION_LENGTH,
    ProteinDomain,
    TP53_HUMAN_DOMAINS,
)
from .msa_processor import MsaAlignment

# 20 asam amino standar sebagai basis normalisasi entropi Shannon
MAX_SHANNON_ENTROPY = math.log2(20)


@dataclass
class ResidueConservation:
    """Skor konservasi pada satu posisi kolom MSA."""

    aln_pos: int  # 1-based alignment column
    ref_pos: Optional[int]  # 1-based position on reference sequence (or None if gap)
    consensus_residue: str
    identity_score: float  # 0.0 - 1.0
    shannon_entropy: float  # >= 0.0 (semakin kecil semakin konservatif)
    gap_fraction: float  # 0.0 - 1.0
    is_fully_conserved: bool


@dataclass
class ConservedRegion:
    """Segmen kontigu yang memiliki tingkat konservasi tinggi."""

    aln_start: int
    aln_end: int
    ref_start: Optional[int]
    ref_end: Optional[int]
    length: int
    mean_identity: float
    consensus_seq: str


@dataclass
class DomainConservationSummary:
    """Ringkasan tingkat konservasi untuk setiap domain fungsional TP53."""

    domain: ProteinDomain
    num_positions: int
    mean_identity_pct: float
    fully_conserved_count: int
    mean_entropy: float


@dataclass
class ConservationAnalysis:
    """Hasil lengkap analisis konservasi dari sebuah MSA."""

    per_position: List[ResidueConservation]
    conserved_regions: List[ConservedRegion]
    domain_summaries: List[DomainConservationSummary]
    overall_mean_identity_pct: float
    fully_conserved_positions: int
    total_alignment_length: int
    consensus_sequence: str


def _shannon_entropy(residues: List[str]) -> float:
    """Menghitung entropi Shannon (bit) dari daftar residu non-gap."""
    non_gap = [r for r in residues if r not in "-."]
    if not non_gap:
        return MAX_SHANNON_ENTROPY
    total = len(non_gap)
    counts = Counter(non_gap)
    entropy = 0.0
    for count in counts.values():
        prob = count / total
        if prob > 0:
            entropy -= prob * math.log2(prob)
    return entropy


def analyze_conservation(
    msa: MsaAlignment,
    ref_index: int = 0,
    threshold: float = DEFAULT_CONSERVATION_THRESHOLD,
    min_region_length: int = DEFAULT_MIN_REGION_LENGTH,
    domains: Optional[List[ProteinDomain]] = None,
) -> ConservationAnalysis:
    """Menghitung konservasi residu per posisi, daerah konservatif, dan ringkasan domain."""
    if domains is None:
        domains = TP53_HUMAN_DOMAINS

    ref_map = msa.map_alignment_to_reference(ref_index=ref_index)
    n_seqs = msa.num_sequences
    per_pos: List[ResidueConservation] = []

    for col_idx in range(msa.alignment_length):
        col = msa.get_column(col_idx)
        non_gap = [r for r in col if r not in "-."]
        gap_count = n_seqs - len(non_gap)
        gap_fraction = gap_count / n_seqs

        if non_gap:
            most_common_res, most_common_count = Counter(non_gap).most_common(1)[0]
            identity_score = most_common_count / n_seqs
            is_full = most_common_count == n_seqs
        else:
            most_common_res = "-"
            identity_score = 0.0
            is_full = False

        entropy = _shannon_entropy(col)
        per_pos.append(
            ResidueConservation(
                aln_pos=col_idx + 1,
                ref_pos=ref_map[col_idx],
                consensus_residue=most_common_res,
                identity_score=identity_score,
                shannon_entropy=entropy,
                gap_fraction=gap_fraction,
                is_fully_conserved=is_full,
            )
        )

    conserved_regions = _find_conserved_regions(
        per_pos, threshold=threshold, min_length=min_region_length
    )
    domain_summaries = _summarize_domains(per_pos, domains)

    overall_mean = (
        sum(p.identity_score for p in per_pos) / len(per_pos) * 100.0 if per_pos else 0.0
    )
    fully_conserved = sum(1 for p in per_pos if p.is_fully_conserved)
    consensus_seq = "".join(p.consensus_residue for p in per_pos)

    return ConservationAnalysis(
        per_position=per_pos,
        conserved_regions=conserved_regions,
        domain_summaries=domain_summaries,
        overall_mean_identity_pct=round(overall_mean, 2),
        fully_conserved_positions=fully_conserved,
        total_alignment_length=msa.alignment_length,
        consensus_sequence=consensus_seq,
    )


def _find_conserved_regions(
    positions: List[ResidueConservation],
    threshold: float,
    min_length: int,
) -> List[ConservedRegion]:
    regions: List[ConservedRegion] = []
    bucket: List[ResidueConservation] = []

    def flush_bucket() -> None:
        if len(bucket) >= min_length:
            ref_positions = [p.ref_pos for p in bucket if p.ref_pos is not None]
            regions.append(
                ConservedRegion(
                    aln_start=bucket[0].aln_pos,
                    aln_end=bucket[-1].aln_pos,
                    ref_start=ref_positions[0] if ref_positions else None,
                    ref_end=ref_positions[-1] if ref_positions else None,
                    length=len(bucket),
                    mean_identity=round(
                        sum(p.identity_score for p in bucket) / len(bucket) * 100.0, 2
                    ),
                    consensus_seq="".join(p.consensus_residue for p in bucket),
                )
            )

    for pos in positions:
        if pos.identity_score >= threshold and pos.consensus_residue != "-":
            bucket.append(pos)
        else:
            flush_bucket()
            bucket = []
    flush_bucket()

    return regions


def _summarize_domains(
    positions: List[ResidueConservation],
    domains: List[ProteinDomain],
) -> List[DomainConservationSummary]:
    ref_lookup: Dict[int, ResidueConservation] = {
        p.ref_pos: p for p in positions if p.ref_pos is not None
    }
    summaries: List[DomainConservationSummary] = []

    for dom in domains:
        dom_positions = [
            ref_lookup[idx] for idx in range(dom.start, dom.end + 1) if idx in ref_lookup
        ]
        if not dom_positions:
            continue
        mean_id = sum(p.identity_score for p in dom_positions) / len(dom_positions) * 100.0
        full_count = sum(1 for p in dom_positions if p.is_fully_conserved)
        mean_ent = sum(p.shannon_entropy for p in dom_positions) / len(dom_positions)
        summaries.append(
            DomainConservationSummary(
                domain=dom,
                num_positions=len(dom_positions),
                mean_identity_pct=round(mean_id, 2),
                fully_conserved_count=full_count,
                mean_entropy=round(mean_ent, 4),
            )
        )

    return summaries
