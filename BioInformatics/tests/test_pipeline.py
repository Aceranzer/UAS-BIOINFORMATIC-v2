"""Unit test untuk memverifikasi seluruh modul analisis TP53."""

from pathlib import Path
import tempfile
import unittest

from app import app
from main import run_pipeline
from src.blast_parser import parse_blast_xml
from src.conservation import analyze_conservation
from src.fasta_parser import parse_fasta
from src.msa_processor import load_msa

ROOT = Path(__file__).resolve().parent.parent


class TestTp53Pipeline(unittest.TestCase):
    def test_parse_fasta_human_and_5species(self) -> None:
        human = parse_fasta(ROOT / "data/tp53_human.fasta")
        self.assertEqual(len(human), 1)
        self.assertEqual(human[0].organism, "Homo sapiens")
        self.assertEqual(human[0].ungapped_length, 393)

        species = parse_fasta(ROOT / "data/tp53_5species.fasta")
        self.assertEqual(len(species), 5)

    def test_parse_blast_xml(self) -> None:
        summary = parse_blast_xml(ROOT / "data/tp53_blast.xml")
        self.assertEqual(summary.program, "blastp")
        self.assertEqual(len(summary.hits), 5)
        self.assertAlmostEqual(summary.hits[0].identity_percent, 100.0, places=1)

    def test_msa_and_conservation(self) -> None:
        msa = load_msa(ROOT / "data/tp53_msa.fasta")
        self.assertEqual(msa.num_sequences, 5)
        analysis = analyze_conservation(msa)
        self.assertGreater(analysis.overall_mean_identity_pct, 75.0)
        self.assertGreater(len(analysis.conserved_regions), 0)
        self.assertEqual(len(analysis.domain_summaries), 7)

    def test_end_to_end_pipeline(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            out_dir = Path(tmpdir)
            report = run_pipeline(
                fasta_path=ROOT / "data/tp53_human.fasta",
                blast_xml_path=ROOT / "data/tp53_blast.xml",
                msa_path=ROOT / "data/tp53_msa.fasta",
                output_dir=out_dir,
            )
            self.assertTrue(report.exists())
            self.assertTrue((out_dir / "conservation_profile.png").exists())
            self.assertTrue((out_dir / "domain_conservation.png").exists())
            self.assertTrue((out_dir / "pairwise_identity_heatmap.png").exists())
            self.assertTrue((out_dir / "blast_hits_summary.png").exists())

    def test_flask_web_ui(self) -> None:
        client = app.test_client()
        resp = client.get("/")
        self.assertEqual(resp.status_code, 200)
        self.assertIn(b"TP53", resp.data)

        post_resp = client.post("/analyze", data={"threshold": "0.80", "min_length": "5"})
        self.assertEqual(post_resp.status_code, 200)
        self.assertIn(b"DNA-Binding Domain", post_resp.data)


if __name__ == "__main__":
    unittest.main()
