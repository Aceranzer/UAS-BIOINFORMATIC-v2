"""Antarmuka Web UI berbasis Flask untuk aplikasi analisis protein TP53 modular."""

from pathlib import Path
from time import time
from typing import Any, Dict, Optional

from flask import Flask, render_template, request, send_from_directory
from werkzeug.utils import secure_filename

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

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"
OUTPUT_DIR = BASE_DIR / "output"
UPLOAD_DIR = OUTPUT_DIR / "uploads"

app = Flask(__name__)
app.config["MAX_CONTENT_LENGTH"] = 16 * 1024 * 1024  # 16 MB


def _run_web_analysis(
    fasta_path: Path,
    blast_xml_path: Path,
    msa_path: Path,
    threshold: float,
    min_length: int,
) -> Dict[str, Any]:
    """Menjalankan pipeline analisis modular dan mengembalikan data untuk template HTML."""
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    query_records = parse_fasta(fasta_path)
    blast_summary = parse_blast_xml(blast_xml_path)
    msa = load_msa(msa_path)
    identity_matrix = msa.pairwise_identity_matrix()
    conservation = analyze_conservation(
        msa=msa,
        ref_index=0,
        threshold=threshold,
        min_region_length=min_length,
    )

    figure_paths = {
        "profile": plot_conservation_profile(conservation, OUTPUT_DIR / "conservation_profile.png"),
        "domains": plot_domain_conservation(conservation, OUTPUT_DIR / "domain_conservation.png"),
        "heatmap": plot_pairwise_identity_heatmap(identity_matrix, OUTPUT_DIR / "pairwise_identity_heatmap.png"),
        "blast": plot_blast_summary(blast_summary, OUTPUT_DIR / "blast_hits_summary.png"),
    }

    report_path = generate_markdown_report(
        query_records=query_records,
        blast_summary=blast_summary,
        msa_records=msa.records,
        identity_matrix=identity_matrix,
        conservation=conservation,
        figure_paths=figure_paths,
        output_path=OUTPUT_DIR / "laporan_tp53.md",
    )

    sorted_domains = sorted(
        conservation.domain_summaries, key=lambda d: d.mean_identity_pct, reverse=True
    )

    return {
        "query": query_records[0],
        "msa_records": msa.records,
        "blast": blast_summary,
        "identity_matrix": identity_matrix,
        "conservation": conservation,
        "top_domain": sorted_domains[0] if sorted_domains else None,
        "low_domain": sorted_domains[-1] if sorted_domains else None,
        "report_filename": report_path.name,
        "threshold": threshold,
        "min_length": min_length,
        "cache_bust": int(time() * 1000),
    }


def _save_optional_upload(field_name: str, default_path: Path) -> Path:
    uploaded = request.files.get(field_name)
    if uploaded and uploaded.filename:
        UPLOAD_DIR.mkdir(parents=True, exist_ok=True)
        safe_name = secure_filename(uploaded.filename)
        dest = UPLOAD_DIR / safe_name
        uploaded.save(dest)
        return dest
    return default_path


@app.route("/", methods=["GET"])
def index() -> str:
    """Halaman utama: langsung tampilkan hasil analisis dataset bawaan TP53."""
    error: Optional[str] = None
    results: Optional[Dict[str, Any]] = None
    try:
        results = _run_web_analysis(
            fasta_path=DATA_DIR / "tp53_human.fasta",
            blast_xml_path=DATA_DIR / "tp53_blast.xml",
            msa_path=DATA_DIR / "tp53_msa.fasta",
            threshold=DEFAULT_CONSERVATION_THRESHOLD,
            min_length=DEFAULT_MIN_REGION_LENGTH,
        )
    except Exception as exc:
        error = str(exc)

    return render_template("index.html", results=results, error=error)


@app.route("/analyze", methods=["POST"])
def analyze() -> str:
    """Menjalankan ulang analisis dengan file upload atau parameter kustom."""
    error: Optional[str] = None
    results: Optional[Dict[str, Any]] = None

    try:
        threshold = float(request.form.get("threshold", DEFAULT_CONSERVATION_THRESHOLD))
        min_length = int(request.form.get("min_length", DEFAULT_MIN_REGION_LENGTH))
        if not (0.0 <= threshold <= 1.0):
            raise ValueError("Threshold harus berada di antara 0.0 dan 1.0.")
        if min_length < 1:
            raise ValueError("Panjang minimum segmen harus >= 1.")

        fasta_path = _save_optional_upload("fasta_file", DATA_DIR / "tp53_human.fasta")
        blast_path = _save_optional_upload("blast_file", DATA_DIR / "tp53_blast.xml")
        msa_path = _save_optional_upload("msa_file", DATA_DIR / "tp53_msa.fasta")

        results = _run_web_analysis(
            fasta_path=fasta_path,
            blast_xml_path=blast_path,
            msa_path=msa_path,
            threshold=threshold,
            min_length=min_length,
        )
    except Exception as exc:
        error = str(exc)

    return render_template("index.html", results=results, error=error)


@app.route("/output/<path:filename>")
def serve_output(filename: str):
    """Menyajikan file grafik PNG atau laporan Markdown dari folder output."""
    as_attachment = filename.endswith(".md")
    return send_from_directory(OUTPUT_DIR, filename, as_attachment=as_attachment)


if __name__ == "__main__":
    print("Membuka Web UI di http://127.0.0.1:5000")
    app.run(host="127.0.0.1", port=5000, debug=False)
