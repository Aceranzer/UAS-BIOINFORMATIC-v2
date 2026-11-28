"""Modul untuk membaca dan memvalidasi file sekuens protein berformat FASTA."""

from dataclasses import dataclass
from pathlib import Path
import re
from typing import List


@dataclass
class FastaRecord:
    """Representasi satu entri sekuens dari file FASTA."""

    record_id: str
    header: str
    organism: str
    sequence: str

    @property
    def length(self) -> int:
        """Panjang sekuens termasuk karakter gap jika ada."""
        return len(self.sequence)

    @property
    def ungapped_length(self) -> int:
        """Panjang sekuens tanpa karakter gap ('-' atau '.')."""
        return len(self.sequence.replace("-", "").replace(".", ""))


def extract_organism_from_header(header: str) -> str:
    """Ekstrak nama organisme dari header FASTA UniProt (OS=...) atau NCBI ([...])."""
    os_match = re.search(r"OS=([A-Za-z]+\s+[A-Za-z]+)", header)
    if os_match:
        return os_match.group(1)

    bracket_match = re.search(r"\[([A-Za-z]+\s+[A-Za-z]+)\]", header)
    if bracket_match:
        return bracket_match.group(1)

    return "Unknown"


def parse_fasta(filepath: str | Path) -> List[FastaRecord]:
    """Membaca file FASTA dan mengembalikan daftar FastaRecord.

    Args:
        filepath: Lokasi file FASTA (.fasta, .fa, .faa).

    Returns:
        Daftar objek FastaRecord.

    Raises:
        FileNotFoundError: Jika file tidak ditemukan.
        ValueError: Jika file kosong atau tidak memiliki header '>'.
    """
    path = Path(filepath)
    if not path.exists():
        raise FileNotFoundError(f"File FASTA tidak ditemukan: {path}")

    records: List[FastaRecord] = []
    current_header: str | None = None
    seq_chunks: List[str] = []

    with path.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_header is not None:
                    records.append(_build_record(current_header, "".join(seq_chunks)))
                current_header = line[1:].strip()
                seq_chunks = []
            else:
                if current_header is None:
                    raise ValueError(f"Format FASTA tidak valid pada {path}: sekuens muncul sebelum header '>'")
                seq_chunks.append(line.upper())

    if current_header is not None:
        records.append(_build_record(current_header, "".join(seq_chunks)))

    if not records:
        raise ValueError(f"Tidak ada entri sekuens ditemukan di {path}")

    return records


def _build_record(header: str, sequence: str) -> FastaRecord:
    record_id = header.split()[0] if header else "unknown"
    organism = extract_organism_from_header(header)
    return FastaRecord(
        record_id=record_id,
        header=header,
        organism=organism,
        sequence=sequence,
    )
