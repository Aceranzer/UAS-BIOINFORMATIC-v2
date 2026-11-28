"""Entry point CLI untuk aplikasi analisis protein TP53 modular."""

import argparse
from pathlib import Path
from typing import Dict

from src.blast_parser import parse_blast_xml
from src.config import DEFAULT_CONSERVATION_THRESHOLD, DEFAULT_MIN_REGION_LENGTH
from src.conservation import analyze_conservation
from src.fasta_parser import parse_fasta
from src.msa_processor import load_msa
from src.report_generator import generate_markdown_report
from src.visualizer import (
    plot_blast_summary,
    plot_conservation_profile,
    plot_domain_conservation,
    plot_pairwise_identity_heatmap,
)


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Aplikasi modular untuk analisis BLAST XML, MSA, konservasi residu, visualisasi, dan laporan protein TP53."
    )
    parser.add_argument(
        "--fasta",
        type=Path,
        default=Path("data/tp53_human.fasta"),
        help="Path ke file sekuens query protein (FASTA).",
    )
    parser.add_argument(
        "--blast-xml",
        type=Path,
        default=Path("data/tp53_blast.xml"),
        help="Path ke file hasil pencarian homolog BLAST (XML).",
    )
    parser.add_argument(
        "--msa",
        type=Path,
        default=Path("data/tp53_msa.fasta"),
        help="Path ke file hasil Multiple Sequence Alignment (FASTA).",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("output"),
        help="Direktori untuk menyimpan grafik PNG dan laporan Markdown.",
    )
    parser.add_argument(
        "--threshold",
        type=float,
        default=DEFAULT_CONSERVATION_THRESHOLD,
        help="Ambang batas skor identitas (0.0 - 1.0) untuk deteksi daerah konservatif (default: 0.80).",
    )
    parser.add_argument(
        "--min-length",
        type=int,
        default=DEFAULT_MIN_REGION_LENGTH,
        help="Panjang minimum segmen daerah konservatif (default: 5).",
    )
    return parser


def run_pipeline(
    fasta_path: Path,
    blast_xml_path: Path,
    msa_path: Path,
    output_dir: Path,
    threshold: float = DEFAULT_CONSERVATION_THRESHOLD,
    min_length: int = DEFAULT_MIN_REGION_LENGTH,
) -> Path:
    """Menjalankan seluruh alur analisis dari pembacaan data hingga pembuatan laporan."""
    output_dir.mkdir(parents=True, exist_ok=True)

    print(f"[1/6] Membaca sekuens query FASTA: {fasta_path}")
    query_records = parse_fasta(fasta_path)

    print(f"[2/6] Membaca hasil BLAST XML: {blast_xml_path}")
    blast_summary = parse_blast_xml(blast_xml_path)

    print(f"[3/6] Mengolah Multiple Sequence Alignment: {msa_path}")
    msa = load_msa(msa_path)
    identity_matrix = msa.pairwise_identity_matrix()

    print("[4/6] Menghitung konservasi residu dan domain fungsional...")
    conservation = analyze_conservation(
        msa=msa,
        ref_index=0,
        threshold=threshold,
        min_region_length=min_length,
    )

    print("[5/6] Membuat visualisasi grafik (PNG)...")
    figure_paths: Dict[str, Path] = {
        "profile": plot_conservation_profile(conservation, output_dir / "conservation_profile.png"),
        "domains": plot_domain_conservation(conservation, output_dir / "domain_conservation.png"),
        "heatmap": plot_pairwise_identity_heatmap(identity_matrix, output_dir / "pairwise_identity_heatmap.png"),
        "blast": plot_blast_summary(blast_summary, output_dir / "blast_hits_summary.png"),
    }

    print("[6/6] Menyusun laporan hasil analisis (Markdown)...")
    report_path = generate_markdown_report(
        query_records=query_records,
        blast_summary=blast_summary,
        msa_records=msa.records,
        identity_matrix=identity_matrix,
        conservation=conservation,
        figure_paths=figure_paths,
        output_path=output_dir / "laporan_tp53.md",
    )

    print(f"\nSelesai! Laporan tersimpan di: {report_path}")
    return report_path


def main() -> None:
    parser = build_arg_parser()
    args = parser.parse_args()
    run_pipeline(
        fasta_path=args.fasta,
        blast_xml_path=args.blast_xml,
        msa_path=args.msa,
        output_dir=args.output_dir,
        threshold=args.threshold,
        min_length=args.min_length,
    )


if __name__ == "__main__":
    main()
