"""Modul visualisasi hasil analisis BLAST, MSA, dan konservasi residu menggunakan Matplotlib."""

from pathlib import Path
from typing import Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .blast_parser import BlastSummary
from .conservation import ConservationAnalysis


def _moving_average(values: np.ndarray, window: int = 9) -> np.ndarray:
    if len(values) < window:
        return values
    kernel = np.ones(window) / window
    return np.convolve(values, kernel, mode="same")


def plot_conservation_profile(
    analysis: ConservationAnalysis,
    output_path: str | Path,
) -> Path:
    """Membuat grafik profil konservasi residu sepanjang alignment TP53 beserta anotasi domain."""
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    positions = np.array([p.aln_pos for p in analysis.per_position])
    identity_pct = np.array([p.identity_score * 100.0 for p in analysis.per_position])
    smoothed = _moving_average(identity_pct, window=9)
    entropy = np.array([p.shannon_entropy for p in analysis.per_position])

    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(13, 7.5), sharex=True, gridspec_kw={"height_ratios": [2.2, 1.2]}
    )

    # Panel 1: Profil Identitas Residu + Anotasi Domain
    ax1.fill_between(positions, identity_pct, color="#93c5fd", alpha=0.45, label="Identitas per posisi (%)")
    ax1.plot(positions, smoothed, color="#1d4ed8", linewidth=1.8, label="Rata-rata bergerak (window=9)")
    ax1.axhline(80, color="#dc2626", linestyle="--", linewidth=1.0, alpha=0.8, label="Ambang konservasi (80%)")

    # Sorot domain kunci TP53 berdasarkan posisi referensi
    ref_to_aln = {p.ref_pos: p.aln_pos for p in analysis.per_position if p.ref_pos is not None}
    domain_colors = ["#fde68a", "#fed7aa", "#e9d5ff", "#bbf7d0", "#fecdd3", "#bae6fd", "#e5e7eb"]
    for idx, dom_sum in enumerate(analysis.domain_summaries):
        dom = dom_sum.domain
        aln_start = ref_to_aln.get(dom.start)
        aln_end = ref_to_aln.get(dom.end)
        if aln_start and aln_end:
            color = domain_colors[idx % len(domain_colors)]
            ax1.axvspan(aln_start, aln_end, color=color, alpha=0.25)
            short_name = dom.name.split(" (")[0]
            ax1.text(
                (aln_start + aln_end) / 2,
                104,
                short_name,
                ha="center",
                va="bottom",
                fontsize=8,
                fontweight="bold",
                color="#1f2937",
            )

    ax1.set_ylim(0, 114)
    ax1.set_ylabel("Identitas Residu (%)", fontsize=10, fontweight="bold")
    ax1.set_title("Profil Konservasi Residu Protein TP53 (5 Spesies)", fontsize=13, fontweight="bold", pad=14)
    ax1.legend(loc="lower left", fontsize=8.5, framealpha=0.9)
    ax1.grid(axis="y", linestyle=":", alpha=0.5)

    # Panel 2: Shannon Entropy
    ax2.plot(positions, entropy, color="#0f766e", linewidth=1.2, label="Entropi Shannon (bit)")
    ax2.fill_between(positions, entropy, color="#5eead4", alpha=0.35)
    ax2.set_xlabel("Posisi Kolom Alignment (residu)", fontsize=10, fontweight="bold")
    ax2.set_ylabel("Entropi (bit)", fontsize=10, fontweight="bold")
    ax2.set_title("Variabilitas Residu (Entropi Rendah = Konservasi Tinggi)", fontsize=10.5, pad=6)
    ax2.grid(axis="both", linestyle=":", alpha=0.5)
    ax2.legend(loc="upper right", fontsize=8.5)

    plt.tight_layout()
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def plot_domain_conservation(
    analysis: ConservationAnalysis,
    output_path: str | Path,
) -> Path:
    """Membuat diagram batang perbandingan konservasi antar domain fungsional TP53."""
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    names = [d.domain.name.split(" (")[0] + f"\n({d.domain.start}-{d.domain.end})" for d in analysis.domain_summaries]
    scores = [d.mean_identity_pct for d in analysis.domain_summaries]

    fig, ax = plt.subplots(figsize=(10, 5.2))
    colors = ["#16a34a" if s >= 80 else "#2563eb" if s >= 65 else "#f59e0b" for s in scores]
    bars = ax.bar(names, scores, color=colors, edgecolor="#1e293b", linewidth=0.7)

    for bar, score in zip(bars, scores):
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            bar.get_height() + 1.5,
            f"{score:.1f}%",
            ha="center",
            va="bottom",
            fontsize=9.5,
            fontweight="bold",
        )

    ax.axhline(80, color="#dc2626", linestyle="--", linewidth=1.0, label="Ambang Konservasi Tinggi (80%)")
    ax.set_ylim(0, 110)
    ax.set_ylabel("Rata-rata Identitas Residu (%)", fontsize=10, fontweight="bold")
    ax.set_title("Tingkat Konservasi per Domain Fungsional Protein TP53", fontsize=12.5, fontweight="bold")
    ax.legend(loc="lower right", fontsize=9)
    ax.grid(axis="y", linestyle=":", alpha=0.5)

    plt.tight_layout()
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def plot_pairwise_identity_heatmap(
    identity_matrix: Dict[str, Dict[str, float]],
    output_path: str | Path,
) -> Path:
    """Membuat heatmap matriks persentase identitas berpasangan antar 5 spesies."""
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    labels = list(identity_matrix.keys())
    matrix = np.array([[identity_matrix[r][c] for c in labels] for r in labels])

    fig, ax = plt.subplots(figsize=(7.5, 6.2))
    im = ax.imshow(matrix, cmap="YlGnBu", vmin=60, vmax=100)

    ax.set_xticks(np.arange(len(labels)))
    ax.set_yticks(np.arange(len(labels)))
    ax.set_xticklabels(labels, rotation=25, ha="right", fontsize=9.5)
    ax.set_yticklabels(labels, fontsize=9.5)

    for i in range(len(labels)):
        for j in range(len(labels)):
            val = matrix[i, j]
            text_color = "white" if val >= 85 else "black"
            ax.text(j, i, f"{val:.1f}%", ha="center", va="center", color=text_color, fontsize=9, fontweight="bold")

    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("Persentase Identitas (%)", fontsize=9.5)
    ax.set_title("Matriks Identitas Sekuens TP53 Antar Spesies", fontsize=12, fontweight="bold", pad=12)

    plt.tight_layout()
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def plot_blast_summary(
    blast: BlastSummary,
    output_path: str | Path,
) -> Path:
    """Membuat grafik perbandingan Bit Score dan Persentase Identitas dari hasil BLAST XML."""
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    hits: List[str] = [f"{h.accession}\n({h.identity_percent:.1f}% id)" for h in blast.hits]
    bit_scores = [h.bit_score for h in blast.hits]

    fig, ax = plt.subplots(figsize=(9.5, 4.8))
    y_pos = np.arange(len(hits))
    bars = ax.barh(y_pos, bit_scores, color="#3b82f6", edgecolor="#1e3a8a", linewidth=0.7)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(hits, fontsize=9)
    ax.invert_yaxis()
    ax.set_xlabel("Bit Score", fontsize=10, fontweight="bold")
    ax.set_title(f"Ringkasan Homolog BLAST ({blast.program.upper()} vs {blast.database})", fontsize=12, fontweight="bold")
    ax.grid(axis="x", linestyle=":", alpha=0.5)

    for bar, hit in zip(bars, blast.hits):
        ax.text(
            bar.get_width() + max(bit_scores) * 0.015,
            bar.get_y() + bar.get_height() / 2,
            f"{hit.bit_score:.1f} (E={hit.evalue:.1e})",
            va="center",
            fontsize=8.5,
        )

    ax.set_xlim(0, max(bit_scores) * 1.28 if bit_scores else 100)
    plt.tight_layout()
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out
