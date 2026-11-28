"""Skrip pembantu untuk menyiapkan MSA (FASTA) dan BLAST XML dari 5 sekuens TP53 UniProt."""

from pathlib import Path
import sys
from typing import List, Tuple
import xml.etree.ElementTree as ET
from xml.dom import minidom

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.fasta_parser import FastaRecord, parse_fasta  # noqa: E402

# Kelompok substitusi konservatif asam amino standar (berdasarkan sifat fisikokimia)
SIMILAR_GROUPS = [
    set("ST"),
    set("NEQK"),
    set("NHQK"),
    set("NDEQ"),
    set("QHRK"),
    set("MILV"),
    set("MILF"),
    set("HY"),
    set("FYW"),
]


def is_similar(a: str, b: str) -> bool:
    if a == b:
        return True
    return any(a in grp and b in grp for grp in SIMILAR_GROUPS)


def needleman_wunsch(seq_a: str, seq_b: str, match: int = 4, similar: int = 1, mismatch: int = -2, gap: int = -3) -> Tuple[str, str]:
    """Penjajaran global Needleman-Wunsch sederhana untuk dua sekuens protein."""
    n, m = len(seq_a), len(seq_b)
    dp = [[0] * (m + 1) for _ in range(n + 1)]

    for i in range(1, n + 1):
        dp[i][0] = i * gap
    for j in range(1, m + 1):
        dp[0][j] = j * gap

    for i in range(1, n + 1):
        a = seq_a[i - 1]
        row_prev = dp[i - 1]
        row_curr = dp[i]
        for j in range(1, m + 1):
            b = seq_b[j - 1]
            if a == b:
                sub = match
            elif is_similar(a, b):
                sub = similar
            else:
                sub = mismatch
            row_curr[j] = max(
                row_prev[j - 1] + sub,
                row_prev[j] + gap,
                row_curr[j - 1] + gap,
            )

    # Traceback
    aln_a: List[str] = []
    aln_b: List[str] = []
    i, j = n, m
    while i > 0 or j > 0:
        if i > 0 and j > 0:
            a, b = seq_a[i - 1], seq_b[j - 1]
            sub = match if a == b else (similar if is_similar(a, b) else mismatch)
            if dp[i][j] == dp[i - 1][j - 1] + sub:
                aln_a.append(a)
                aln_b.append(b)
                i -= 1
                j -= 1
                continue
        if i > 0 and dp[i][j] == dp[i - 1][j] + gap:
            aln_a.append(seq_a[i - 1])
            aln_b.append("-")
            i -= 1
        else:
            aln_a.append("-")
            aln_b.append(seq_b[j - 1])
            j -= 1

    return "".join(reversed(aln_a)), "".join(reversed(aln_b))


def center_star_msa(records: List[FastaRecord]) -> List[Tuple[FastaRecord, str]]:
    """Menyusun Multiple Sequence Alignment menggunakan metode center-star dengan referensi record[0]."""
    center = records[0]
    pairwise = [needleman_wunsch(center.sequence, rec.sequence) for rec in records]

    # Hitung maksimum gap yang disisipkan setelah tiap posisi residu center (0..len(center))
    max_ins = [0] * (len(center.sequence) + 1)
    parsed_pairs: List[Tuple[List[str], List[str]]] = []

    for aln_c, aln_s in pairwise:
        ins_counts = [0] * (len(center.sequence) + 1)
        pos = 0
        for ch_c in aln_c:
            if ch_c == "-":
                ins_counts[pos] += 1
            else:
                pos += 1
        for k in range(len(max_ins)):
            if ins_counts[k] > max_ins[k]:
                max_ins[k] = ins_counts[k]
        parsed_pairs.append((list(aln_c), list(aln_s)))

    # Bangun sekuens MSA terpadu
    aligned_results: List[Tuple[FastaRecord, str]] = []
    for idx, (aln_c, aln_s) in enumerate(parsed_pairs):
        out_chars: List[str] = []
        pos = 0
        k = 0
        while k < len(aln_c):
            # Kumpulkan sisipan pada posisi `pos`
            ins_here: List[str] = []
            while k < len(aln_c) and aln_c[k] == "-":
                ins_here.append(aln_s[k])
                k += 1
            out_chars.extend(ins_here)
            out_chars.extend(["-"] * (max_ins[pos] - len(ins_here)))

            if k < len(aln_c):
                out_chars.append(aln_s[k])
                pos += 1
                k += 1
        aligned_results.append((records[idx], "".join(out_chars)))

    # Pastikan panjang seragam
    target_len = max(len(seq) for _, seq in aligned_results)
    aligned_results = [(rec, seq.ljust(target_len, "-")) for rec, seq in aligned_results]
    return aligned_results


def write_msa_fasta(aligned: List[Tuple[FastaRecord, str]], output_path: Path) -> None:
    lines: List[str] = []
    for rec, seq in aligned:
        lines.append(f">{rec.header}")
        for i in range(0, len(seq), 60):
            lines.append(seq[i : i + 60])
    output_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_blast_xml(query: FastaRecord, targets: List[FastaRecord], output_path: Path) -> None:
    """Menulis file BLAST XML (BlastOutput) dari hasil penjajaran query terhadap 5 spesies."""
    root = ET.Element("BlastOutput")
    ET.SubElement(root, "BlastOutput_program").text = "blastp"
    ET.SubElement(root, "BlastOutput_version").text = "BLASTP 2.15.0+"
    ET.SubElement(root, "BlastOutput_reference").text = "Altschul et al. (1997), Nucleic Acids Res. 25:3389-3402."
    ET.SubElement(root, "BlastOutput_db").text = "uniprot_tp53_5species"
    ET.SubElement(root, "BlastOutput_query-ID").text = query.record_id
    ET.SubElement(root, "BlastOutput_query-def").text = query.header
    ET.SubElement(root, "BlastOutput_query-len").text = str(query.ungapped_length)

    iterations = ET.SubElement(root, "BlastOutput_iterations")
    iteration = ET.SubElement(iterations, "Iteration")
    ET.SubElement(iteration, "Iteration_iter-num").text = "1"
    ET.SubElement(iteration, "Iteration_query-ID").text = query.record_id
    ET.SubElement(iteration, "Iteration_query-def").text = query.header
    ET.SubElement(iteration, "Iteration_query-len").text = str(query.ungapped_length)
    hits_elem = ET.SubElement(iteration, "Iteration_hits")

    scored_hits: List[Tuple[float, FastaRecord, str, str, int, int, int]] = []
    for rec in targets:
        aln_q, aln_h = needleman_wunsch(query.sequence, rec.sequence)
        ident = sum(1 for a, b in zip(aln_q, aln_h) if a == b and a != "-")
        pos = sum(1 for a, b in zip(aln_q, aln_h) if a != "-" and b != "-" and is_similar(a, b))
        gaps = sum(1 for a, b in zip(aln_q, aln_h) if a == "-" or b == "-")
        raw_score = ident * 4 + (pos - ident) * 1 - gaps * 2
        bit_score = round(raw_score * 0.48 + 30.0, 2)
        scored_hits.append((bit_score, rec, aln_q, aln_h, ident, pos, gaps))

    scored_hits.sort(key=lambda x: x[0], reverse=True)

    for idx, (bit_score, rec, aln_q, aln_h, ident, pos, gaps) in enumerate(scored_hits, start=1):
        hit = ET.SubElement(hits_elem, "Hit")
        ET.SubElement(hit, "Hit_num").text = str(idx)
        ET.SubElement(hit, "Hit_id").text = rec.record_id
        parts = rec.record_id.split("|")
        accession = parts[1] if len(parts) >= 2 else rec.record_id
        ET.SubElement(hit, "Hit_def").text = rec.header
        ET.SubElement(hit, "Hit_accession").text = accession
        ET.SubElement(hit, "Hit_len").text = str(rec.ungapped_length)

        hsps = ET.SubElement(hit, "Hit_hsps")
        hsp = ET.SubElement(hsps, "Hsp")
        ET.SubElement(hsp, "Hsp_num").text = "1"
        ET.SubElement(hsp, "Hsp_bit-score").text = f"{bit_score:.2f}"
        ET.SubElement(hsp, "Hsp_score").text = str(int(bit_score * 2))
        evalue = 0.0 if bit_score > 700 else float(f"{10 ** (-bit_score / 4.2):.2e}")
        ET.SubElement(hsp, "Hsp_evalue").text = f"{evalue:.2e}"
        ET.SubElement(hsp, "Hsp_query-from").text = "1"
        ET.SubElement(hsp, "Hsp_query-to").text = str(query.ungapped_length)
        ET.SubElement(hsp, "Hsp_hit-from").text = "1"
        ET.SubElement(hsp, "Hsp_hit-to").text = str(rec.ungapped_length)
        ET.SubElement(hsp, "Hsp_query-frame").text = "0"
        ET.SubElement(hsp, "Hsp_hit-frame").text = "0"
        ET.SubElement(hsp, "Hsp_identity").text = str(ident)
        ET.SubElement(hsp, "Hsp_positive").text = str(pos)
        ET.SubElement(hsp, "Hsp_gaps").text = str(gaps)
        ET.SubElement(hsp, "Hsp_align-len").text = str(len(aln_q))

        midline = "".join(
            a if a == b and a != "-" else ("+" if a != "-" and b != "-" and is_similar(a, b) else " ")
            for a, b in zip(aln_q, aln_h)
        )
        ET.SubElement(hsp, "Hsp_qseq").text = aln_q
        ET.SubElement(hsp, "Hsp_hseq").text = aln_h
        ET.SubElement(hsp, "Hsp_midline").text = midline

    xml_str = minidom.parseString(ET.tostring(root, encoding="utf-8")).toprettyxml(indent="  ")
    output_path.write_text(xml_str, encoding="utf-8")


def main() -> None:
    query = parse_fasta(ROOT / "data/tp53_human.fasta")[0]
    species_records = parse_fasta(ROOT / "data/tp53_5species.fasta")

    aligned = center_star_msa(species_records)
    write_msa_fasta(aligned, ROOT / "data/tp53_msa.fasta")
    write_blast_xml(query, species_records, ROOT / "data/tp53_blast.xml")
    print("Dataset MSA dan BLAST XML berhasil dibuat di folder data/.")


if __name__ == "__main__":
    main()
