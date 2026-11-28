"""Konfigurasi standar dan anotasi domain fungsional protein TP53 manusia (UniProt P04637)."""

from dataclasses import dataclass
from typing import List


@dataclass(frozen=True)
class ProteinDomain:
    """Representasi domain fungsional pada sekuens referensi TP53 manusia."""

    name: str
    start: int  # 1-based inclusive pada sekuens Homo sapiens TP53 (393 aa)
    end: int
    function: str


# Anotasi domain TP53 Homo sapiens (UniProt P04637, panjang 393 residu)
TP53_HUMAN_DOMAINS: List[ProteinDomain] = [
    ProteinDomain(
        name="TAD1 (Transactivation Domain 1)",
        start=1,
        end=40,
        function="Aktivasi transkripsi dan interaksi dengan MDM2 (degradasi p53).",
    ),
    ProteinDomain(
        name="TAD2 (Transactivation Domain 2)",
        start=41,
        end=61,
        function="Aktivasi transkripsi sekunder dan interaksi dengan ko-aktivator.",
    ),
    ProteinDomain(
        name="PRD (Proline-Rich Domain)",
        start=64,
        end=92,
        function="Regulasi apoptosis dan stabilitas struktur protein.",
    ),
    ProteinDomain(
        name="DBD (DNA-Binding Domain)",
        start=102,
        end=292,
        function="Pengikatan spesifik sekuens DNA target (hotspot mutasi kanker).",
    ),
    ProteinDomain(
        name="NLS (Nuclear Localization Signal)",
        start=305,
        end=322,
        function="Transpor protein p53 ke dalam nukleus sel.",
    ),
    ProteinDomain(
        name="OD (Oligomerization / Tetramerization Domain)",
        start=325,
        end=356,
        function="Pembentukan tetramer aktif p53 untuk pengikatan DNA optimal.",
    ),
    ProteinDomain(
        name="CTD (C-Terminal Regulatory Domain)",
        start=364,
        end=393,
        function="Regulasi alosterik, modifikasi pasca-translasi, dan pengikatan DNA non-spesifik.",
    ),
]

TARGET_SPECIES = [
    "Homo sapiens",
    "Pan troglodytes",
    "Mus musculus",
    "Rattus norvegicus",
    "Bos taurus",
]

DEFAULT_CONSERVATION_THRESHOLD = 0.80  # 80% identitas residu
DEFAULT_MIN_REGION_LENGTH = 5
