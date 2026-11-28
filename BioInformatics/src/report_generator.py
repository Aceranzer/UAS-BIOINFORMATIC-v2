"""Modul untuk menyusun laporan hasil analisis bioinformatika dalam format Markdown."""

from datetime import datetime
from pathlib import Path
from typing import Dict, List

from .blast_parser import BlastSummary
from .conservation import ConservationAnalysis
from .fasta_parser import FastaRecord


def generate_markdown_report(
    query_records: List[FastaRecord],
    blast_summary: BlastSummary,
    msa_records: List[FastaRecord],
    identity_matrix: Dict[str, Dict[str, float]],
    conservation: ConservationAnalysis,
    figure_paths: Dict[str, Path],
    output_path: str | Path,
) -> Path:
    """Menyusun laporan lengkap analisis TP53 dalam format Markdown."""
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    query_rec = query_records[0]

    lines: List[str] = [
        "# Laporan Analisis Bioinformatika: Konservasi Protein TP53 pada Lima Spesies",
        "",
        f"**Tanggal Pembuatan:** {timestamp}  ",
        f"**Sekuens Referensi (Query):** `{query_rec.record_id}` ({query_rec.organism}, {query_rec.ungapped_length} residu asam amino)  ",
        f"**Jumlah Spesies Dianalisis:** {len(msa_records)} organisme",
        "",
        "---",
        "",
        "## 1. Ringkasan Dataset Sekuens (FASTA)",
        "",
        "| No | ID Sekuens | Organisme | Panjang (aa) |",
        "|---:|---|---|---:|",
    ]

    for idx, rec in enumerate(msa_records, start=1):
        lines.append(f"| {idx} | `{rec.record_id}` | *{rec.organism}* | {rec.ungapped_length} |")

    lines.extend([
        "",
        "## 2. Hasil Pencarian Homolog (BLAST XML)",
        "",
        f"- **Program:** `{blast_summary.program}` ({blast_summary.version})",
        f"- **Database:** `{blast_summary.database}`",
        f"- **Query:** `{blast_summary.query_def}` (panjang {blast_summary.query_len} aa)",
        "",
        "| Rank | Accession | Deskripsi | Panjang (aa) | Bit Score | E-value | Identitas (%) | Positif (%) |",
        "|---:|---|---|---:|---:|---:|---:|---:|",
    ])

    for hit in blast_summary.hits:
        desc_short = hit.description[:60] + ("..." if len(hit.description) > 60 else "")
        lines.append(
            f"| {hit.num} | `{hit.accession}` | {desc_short} | {hit.hit_len} | "
            f"{hit.bit_score:.1f} | {hit.evalue:.2e} | {hit.identity_percent:.2f}% | {hit.positive_percent:.2f}% |"
        )

    if "blast" in figure_paths:
        lines.extend(["", f"![Ringkasan BLAST]({figure_paths['blast'].name})"])

    lines.extend([
        "",
        "## 3. Matriks Identitas Multiple Sequence Alignment (MSA)",
        "",
    ])

    labels = list(identity_matrix.keys())
    header_row = "| Spesies | " + " | ".join(f"*{lbl}*" for lbl in labels) + " |"
    sep_row = "|---|" + "|".join("---:" for _ in labels) + "|"
    lines.extend([header_row, sep_row])
    for row_lbl in labels:
        vals = " | ".join(f"{identity_matrix[row_lbl][col_lbl]:.1f}%" for col_lbl in labels)
        lines.append(f"| *{row_lbl}* | {vals} |")

    if "heatmap" in figure_paths:
        lines.extend(["", f"![Heatmap Identitas]({figure_paths['heatmap'].name})"])

    lines.extend([
        "",
        "## 4. Analisis Konservasi Residu & Daerah Konservatif",
        "",
        f"- **Panjang Total Alignment:** {conservation.total_alignment_length} kolom",
        f"- **Rata-rata Identitas Keseluruhan:** {conservation.overall_mean_identity_pct:.2f}%",
        f"- **Posisi Sepenuhnya Konservatif (100% identik di 5 spesies):** "
        f"{conservation.fully_conserved_positions} dari {conservation.total_alignment_length} posisi "
        f"({conservation.fully_conserved_positions / conservation.total_alignment_length * 100:.1f}%)",
        f"- **Jumlah Daerah Konservatif (>=80% identitas, panjang >=5 aa):** {len(conservation.conserved_regions)} segmen",
        "",
        "### 4.1 Daftar Daerah Konservatif Terdeteksi",
        "",
        "| No | Posisi MSA | Posisi Referensi (Human) | Panjang (aa) | Rata-rata Identitas | Sekuens Konsensus |",
        "|---:|---:|---:|---:|---:|---|",
    ])

    for idx, reg in enumerate(conservation.conserved_regions, start=1):
        ref_range = f"{reg.ref_start}–{reg.ref_end}" if reg.ref_start and reg.ref_end else "-"
        seq_preview = reg.consensus_seq if len(reg.consensus_seq) <= 35 else reg.consensus_seq[:32] + "..."
        lines.append(
            f"| {idx} | {reg.aln_start}–{reg.aln_end} | {ref_range} | {reg.length} | "
            f"{reg.mean_identity:.1f}% | `{seq_preview}` |"
        )

    if "profile" in figure_paths:
        lines.extend(["", f"![Profil Konservasi]({figure_paths['profile'].name})"])

    lines.extend([
        "",
        "### 4.2 Konservasi Berdasarkan Domain Fungsional TP53",
        "",
        "| Domain | Rentang (Human) | Jumlah Residu | Rata-rata Identitas | Posisi 100% Konservatif | Rata-rata Entropi (bit) | Fungsi Biologis |",
        "|---|---|---:|---:|---:|---:|---|",
    ])

    for dsum in conservation.domain_summaries:
        dom = dsum.domain
        lines.append(
            f"| **{dom.name}** | {dom.start}–{dom.end} | {dsum.num_positions} | "
            f"{dsum.mean_identity_pct:.2f}% | {dsum.fully_conserved_count} | "
            f"{dsum.mean_entropy:.4f} | {dom.function} |"
        )

    if "domains" in figure_paths:
        lines.extend(["", f"![Konservasi Domain]({figure_paths['domains'].name})"])

    # Jawaban eksplisit atas permasalahan penelitian
    sorted_domains = sorted(
        conservation.domain_summaries, key=lambda d: d.mean_identity_pct, reverse=True
    )
    top_domain = sorted_domains[0] if sorted_domains else None
    low_domain = sorted_domains[-1] if sorted_domains else None

    lines.extend([
        "",
        "## 5. Pembahasan & Jawaban Permasalahan Penelitian",
        "",
        "> **Permasalahan Penelitian:** *Apakah terdapat bagian protein TP53 yang konservatif pada kelima spesies tersebut, dan bagaimana hasil analisis tersebut dapat digunakan untuk memahami fungsi biologis protein?*",
        "",
        "1. **Keberadaan Bagian Konservatif:**  ",
        f"   Ya, terdapat bagian protein TP53 yang sangat konservatif pada kelima spesies mamalia (*Homo sapiens*, *Pan troglodytes*, *Mus musculus*, *Rattus norvegicus*, dan *Bos taurus*). Sebanyak **{conservation.fully_conserved_positions} posisi residu** identik 100% di seluruh spesies dengan rata-rata identitas alignment sebesar **{conservation.overall_mean_identity_pct:.2f}%**.",
    ])

    if top_domain and low_domain:
        lines.extend([
            f"   Secara spesifik, domain dengan tingkat konservasi tertinggi adalah **{top_domain.domain.name}** "
            f"(rata-rata identitas **{top_domain.mean_identity_pct:.2f}%**, entropi {top_domain.mean_entropy:.4f} bit), "
            f"sedangkan wilayah dengan variabilitas lebih tinggi berada pada **{low_domain.domain.name}** "
            f"(rata-rata identitas **{low_domain.mean_identity_pct:.2f}%**).",
        ])

    lines.extend([
        "",
        "2. **Keterkaitan dengan Fungsi Biologis & Penyakit:**  ",
        "   - **Tekanan Seleksi Evolusioner:** Wilayah yang sangat lestari (*conserved*) seperti **DNA-Binding Domain (DBD)** dan **Oligomerization Domain (OD)** menunjukkan bahwa mutasi pada residu-residu tersebut berisiko merusak struktur tiga dimensi maupun kemampuan p53 dalam mengenali DNA target dan membentuk tetramer aktif.",
        "   - **Implikasi Klinis (Tumor Suppressor):** Karena TP53 berperan sebagai *guardian of the genome* yang mengatur penghentian siklus sel, perbaikan DNA, dan apoptosis, residu yang 100% konservatif pada DBD umumnya bertepatan dengan *hotspot* mutasi pada berbagai jenis kanker manusia.",
        "   - **Prioritas Penelitian Lanjutan:** Informasi konservasi ini membantu peneliti membedakan varian genetik yang berpotensi patogenik (mutasi pada residu konservatif tinggi) dari polimorfisme netral (variasi pada wilayah kurang konservatif seperti bagian N-terminal/PRD tertentu).",
        "",
        "---",
        "*Laporan ini dihasilkan secara otomatis oleh aplikasi analisis protein TP53 modular.*",
    ])

    out.write_text("\n".join(lines), encoding="utf-8")
    return out
