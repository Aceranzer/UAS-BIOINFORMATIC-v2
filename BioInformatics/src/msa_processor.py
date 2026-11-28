"""Modul untuk mengolah hasil Multiple Sequence Alignment (MSA) berformat FASTA."""

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List

from .fasta_parser import FastaRecord, parse_fasta


@dataclass
class MsaAlignment:
    """Representasi matriks Multiple Sequence Alignment yang sudah tervalidasi."""

    records: List[FastaRecord]
    alignment_length: int

    @property
    def num_sequences(self) -> int:
        return len(self.records)

    def get_column(self, col_idx: int) -> List[str]:
        """Mengambil daftar residu pada posisi kolom tertentu (0-based)."""
        return [rec.sequence[col_idx] for rec in self.records]

    def pairwise_identity_matrix(self) -> Dict[str, Dict[str, float]]:
        """Menghitung matriks persentase identitas berpasangan antar spesies."""
        labels = [
            rec.organism if rec.organism != "Unknown" else rec.record_id
            for rec in self.records
        ]
        matrix: Dict[str, Dict[str, float]] = {label: {} for label in labels}

        for i, rec_a in enumerate(self.records):
            for j, rec_b in enumerate(self.records):
                matches = 0
                valid_cols = 0
                for a_res, b_res in zip(rec_a.sequence, rec_b.sequence):
                    if a_res in "-." and b_res in "-.":
                        continue
                    valid_cols += 1
                    if a_res == b_res:
                        matches += 1
                pct = (matches / valid_cols * 100.0) if valid_cols > 0 else 0.0
                matrix[labels[i]][labels[j]] = round(pct, 2)

        return matrix

    def map_alignment_to_reference(self, ref_index: int = 0) -> List[int | None]:
        """Memetakan indeks kolom MSA (0-based) ke posisi residu referensi (1-based).

        Mengembalikan None pada kolom di mana sekuens referensi memiliki gap.
        """
        ref_seq = self.records[ref_index].sequence
        mapping: List[int | None] = []
        pos = 0
        for ch in ref_seq:
            if ch in "-.":
                mapping.append(None)
            else:
                pos += 1
                mapping.append(pos)
        return mapping


def load_msa(filepath: str | Path) -> MsaAlignment:
    """Memuat dan memvalidasi file MSA berformat FASTA.

    Memastikan seluruh sekuens memiliki panjang alignment yang sama.
    """
    records = parse_fasta(filepath)
    lengths = {rec.length for rec in records}
    if len(lengths) != 1:
        raise ValueError(
            f"Panjang sekuens pada MSA tidak seragam ({sorted(lengths)}). "
            "Pastikan file sudah melalui proses Multiple Sequence Alignment."
        )
    alignment_length = records[0].length
    return MsaAlignment(records=records, alignment_length=alignment_length)
