# Analisis Bioinformatika Protein TP53 (5 Spesies)

Aplikasi Python modular untuk mengotomatisasi analisis identifikasi homolog (BLAST XML), *Multiple Sequence Alignment* (MSA FASTA), perhitungan konservasi residu, visualisasi grafik, dan pembuatan laporan hasil pada protein **TP53** (*Homo sapiens*, *Pan troglodytes*, *Mus musculus*, *Rattus norvegicus*, dan *Bos taurus*).

## Struktur Proyek

```text
BioInformatics/
├── data/
│   ├── tp53_human.fasta          # Sekuens referensi TP53 manusia (UniProt P04637)
│   ├── tp53_5species.fasta       # Sekuens TP53 dari 5 spesies target
│   ├── tp53_msa.fasta            # Hasil Multiple Sequence Alignment (FASTA)
│   └── tp53_blast.xml            # Hasil pencarian homolog BLASTP (XML)
├── scripts/
│   └── prepare_dataset.py        # Skrip pembantu penyusun MSA & BLAST XML
├── src/
│   ├── config.py                 # Konfigurasi & anotasi domain fungsional TP53
│   ├── fasta_parser.py           # Pembaca & validator file FASTA
│   ├── blast_parser.py           # Pembaca hasil BLAST XML (xml.etree.ElementTree)
│   ├── msa_processor.py          # Pengolah MSA & matriks identitas berpasangan
│   ├── conservation.py           # Perhitungan identitas residu, entropi Shannon & daerah konservatif
│   ├── visualizer.py             # Pembuat grafik PNG dengan Matplotlib
│   └── report_generator.py       # Generator laporan Markdown otomatis
├── output/                       # Hasil grafik PNG & laporan_tp53.md
├── tests/
│   └── test_pipeline.py          # Unit test seluruh modul
├── main.py                       # Entry point CLI aplikasi
└── requirements.txt
```

## Cara Menjalankan

1. Pastikan dependensi terpasang:
   ```bash
   pip install -r requirements.txt
   ```
2. **Mode Web UI (Browser):**
   ```bash
   python app.py
   ```
   Lalu buka `http://127.0.0.1:5000` di browser untuk melihat grafik, tabel, upload file sendiri, dan mengunduh laporan.
3. **Mode CLI dengan dataset bawaan:**
   ```bash
   python main.py
   ```
3. Atau gunakan file data Anda sendiri:
   ```bash
   python main.py --fasta path/ke/query.fasta --blast-xml path/ke/blast.xml --msa path/ke/msa.fasta --output-dir output
   ```
4. Jalankan unit test:
   ```bash
   python -m unittest discover -s tests -v
   ```
