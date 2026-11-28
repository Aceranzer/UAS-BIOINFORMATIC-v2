# Laporan Analisis Bioinformatika: Konservasi Protein TP53 pada Lima Spesies

**Tanggal Pembuatan:** 2026-11-28 13:32:36  
**Sekuens Referensi (Query):** `sp|P04637|P53_HUMAN` (Homo sapiens, 393 residu asam amino)  
**Jumlah Spesies Dianalisis:** 5 organisme

---

## 1. Ringkasan Dataset Sekuens (FASTA)

| No | ID Sekuens | Organisme | Panjang (aa) |
|---:|---|---|---:|
| 1 | `sp|P04637|P53_HUMAN` | *Homo sapiens* | 393 |
| 2 | `tr|H2QC53|H2QC53_PANTR` | *Pan troglodytes* | 393 |
| 3 | `sp|P02340|P53_MOUSE` | *Mus musculus* | 390 |
| 4 | `sp|P10361|P53_RAT` | *Rattus norvegicus* | 391 |
| 5 | `sp|P67939|P53_BOVIN` | *Bos taurus* | 386 |

## 2. Hasil Pencarian Homolog (BLAST XML)

- **Program:** `blastp` (BLASTP 2.15.0+)
- **Database:** `uniprot_tp53_5species`
- **Query:** `sp|P04637|P53_HUMAN Cellular tumor antigen p53 OS=Homo sapiens OX=9606 GN=TP53 PE=1 SV=4` (panjang 393 aa)

| Rank | Accession | Deskripsi | Panjang (aa) | Bit Score | E-value | Identitas (%) | Positif (%) |
|---:|---|---|---:|---:|---:|---:|---:|
| 1 | `P04637` | sp|P04637|P53_HUMAN Cellular tumor antigen p53 OS=Homo sapie... | 393 | 784.6 | 0.00e+00 | 100.00% | 100.00% |
| 2 | `H2QC53` | tr|H2QC53|H2QC53_PANTR Cellular tumor antigen p53 OS=Pan tro... | 393 | 784.6 | 0.00e+00 | 100.00% | 100.00% |
| 3 | `P67939` | sp|P67939|P53_BOVIN Cellular tumor antigen p53 OS=Bos taurus... | 386 | 640.1 | 3.98e-153 | 80.60% | 85.89% |
| 4 | `P10361` | sp|P10361|P53_RAT Cellular tumor antigen p53 OS=Rattus norve... | 391 | 626.2 | 8.21e-150 | 77.81% | 85.29% |
| 5 | `P02340` | sp|P02340|P53_MOUSE Cellular tumor antigen p53 OS=Mus muscul... | 390 | 620.4 | 1.93e-148 | 77.36% | 84.33% |

![Ringkasan BLAST](blast_hits_summary.png)

## 3. Matriks Identitas Multiple Sequence Alignment (MSA)

| Spesies | *Homo sapiens* | *Pan troglodytes* | *Mus musculus* | *Rattus norvegicus* | *Bos taurus* |
|---|---:|---:|---:|---:|---:|
| *Homo sapiens* | 100.0% | 100.0% | 77.4% | 77.8% | 80.6% |
| *Pan troglodytes* | 100.0% | 100.0% | 77.4% | 77.8% | 80.6% |
| *Mus musculus* | 77.4% | 77.4% | 100.0% | 82.4% | 71.0% |
| *Rattus norvegicus* | 77.8% | 77.8% | 82.4% | 100.0% | 72.0% |
| *Bos taurus* | 80.6% | 80.6% | 71.0% | 72.0% | 100.0% |

![Heatmap Identitas](pairwise_identity_heatmap.png)

## 4. Analisis Konservasi Residu & Daerah Konservatif

- **Panjang Total Alignment:** 412 kolom
- **Rata-rata Identitas Keseluruhan:** 85.29%
- **Posisi Sepenuhnya Konservatif (100% identik di 5 spesies):** 267 dari 412 posisi (64.8%)
- **Jumlah Daerah Konservatif (>=80% identitas, panjang >=5 aa):** 23 segmen

### 4.1 Daftar Daerah Konservatif Terdeteksi

| No | Posisi MSA | Posisi Referensi (Human) | Panjang (aa) | Rata-rata Identitas | Sekuens Konsensus |
|---:|---:|---:|---:|---:|---|
| 1 | 16–23 | 13–20 | 8 | 100.0% | `PLSQETFS` |
| 2 | 25–30 | 22–27 | 6 | 96.7% | `LWKLLP` |
| 3 | 97–101 | 84–88 | 5 | 92.0% | `APAPA` |
| 4 | 105–109 | 91–95 | 5 | 100.0% | `WPLSS` |
| 5 | 111–119 | 97–105 | 9 | 97.8% | `VPSQKTYQG` |
| 6 | 130–136 | 116–122 | 7 | 100.0% | `SGTAKSV` |
| 7 | 138–142 | 124–128 | 5 | 96.0% | `CTYSP` |
| 8 | 148–161 | 134–147 | 14 | 100.0% | `FCQLAKTCPVQLWV` |
| 9 | 165–179 | 150–164 | 15 | 96.0% | `TPPPGTRVRAMAIYK` |
| 10 | 181–199 | 166–184 | 19 | 96.8% | `SQHMTEVVRRCPHHERCSD` |
| 11 | 202–217 | 186–201 | 16 | 98.8% | `DGLAPPQHLIRVEGNL` |
| 12 | 220–225 | 204–209 | 6 | 96.7% | `EYLDDR` |
| 13 | 227–240 | 211–224 | 14 | 98.6% | `TFRHSVVVPYEPPE` |
| 14 | 246–250 | 230–234 | 5 | 100.0% | `TTIHY` |
| 15 | 252–283 | 236–267 | 32 | 98.8% | `YMCNSSCMGGMNRRPILTIITLEDSSGNLLGR` |
| 16 | 285–304 | 269–288 | 20 | 100.0% | `SFEVRVCACPGRDRRTEEEN` |
| 17 | 316–321 | 298–303 | 6 | 93.3% | `ELPPGS` |
| 18 | 323–327 | 305–309 | 5 | 100.0% | `KRALP` |
| 19 | 338–349 | 319–330 | 12 | 100.0% | `KKKPLDGEYFTL` |
| 20 | 356–372 | 337–353 | 17 | 97.7% | `RFEMFRELNEALELKDA` |
| 21 | 381–386 | 362–367 | 6 | 100.0% | `SRAHSS` |
| 22 | 391–401 | 372–382 | 11 | 92.7% | `KKGQSTSRHKK` |
| 23 | 408–412 | 389–393 | 5 | 100.0% | `GPDSD` |

![Profil Konservasi](conservation_profile.png)

### 4.2 Konservasi Berdasarkan Domain Fungsional TP53

| Domain | Rentang (Human) | Jumlah Residu | Rata-rata Identitas | Posisi 100% Konservatif | Rata-rata Entropi (bit) | Fungsi Biologis |
|---|---|---:|---:|---:|---:|---|
| **TAD1 (Transactivation Domain 1)** | 1–40 | 40 | 80.00% | 18 | 0.5752 | Aktivasi transkripsi dan interaksi dengan MDM2 (degradasi p53). |
| **TAD2 (Transactivation Domain 2)** | 41–61 | 21 | 67.62% | 6 | 0.6414 | Aktivasi transkripsi sekunder dan interaksi dengan ko-aktivator. |
| **PRD (Proline-Rich Domain)** | 64–92 | 29 | 73.79% | 7 | 0.5776 | Regulasi apoptosis dan stabilitas struktur protein. |
| **DBD (DNA-Binding Domain)** | 102–292 | 191 | 94.55% | 159 | 0.1514 | Pengikatan spesifik sekuens DNA target (hotspot mutasi kanker). |
| **NLS (Nuclear Localization Signal)** | 305–322 | 18 | 92.22% | 14 | 0.2153 | Transpor protein p53 ke dalam nukleus sel. |
| **OD (Oligomerization / Tetramerization Domain)** | 325–356 | 32 | 91.88% | 24 | 0.2538 | Pembentukan tetramer aktif p53 untuk pengikatan DNA optimal. |
| **CTD (C-Terminal Regulatory Domain)** | 364–393 | 30 | 86.67% | 19 | 0.3829 | Regulasi alosterik, modifikasi pasca-translasi, dan pengikatan DNA non-spesifik. |

![Konservasi Domain](domain_conservation.png)

## 5. Pembahasan & Jawaban Permasalahan Penelitian

> **Permasalahan Penelitian:** *Apakah terdapat bagian protein TP53 yang konservatif pada kelima spesies tersebut, dan bagaimana hasil analisis tersebut dapat digunakan untuk memahami fungsi biologis protein?*

1. **Keberadaan Bagian Konservatif:**  
   Ya, terdapat bagian protein TP53 yang sangat konservatif pada kelima spesies mamalia (*Homo sapiens*, *Pan troglodytes*, *Mus musculus*, *Rattus norvegicus*, dan *Bos taurus*). Sebanyak **267 posisi residu** identik 100% di seluruh spesies dengan rata-rata identitas alignment sebesar **85.29%**.
   Secara spesifik, domain dengan tingkat konservasi tertinggi adalah **DBD (DNA-Binding Domain)** (rata-rata identitas **94.55%**, entropi 0.1514 bit), sedangkan wilayah dengan variabilitas lebih tinggi berada pada **TAD2 (Transactivation Domain 2)** (rata-rata identitas **67.62%**).

2. **Keterkaitan dengan Fungsi Biologis & Penyakit:**  
   - **Tekanan Seleksi Evolusioner:** Wilayah yang sangat lestari (*conserved*) seperti **DNA-Binding Domain (DBD)** dan **Oligomerization Domain (OD)** menunjukkan bahwa mutasi pada residu-residu tersebut berisiko merusak struktur tiga dimensi maupun kemampuan p53 dalam mengenali DNA target dan membentuk tetramer aktif.
   - **Implikasi Klinis (Tumor Suppressor):** Karena TP53 berperan sebagai *guardian of the genome* yang mengatur penghentian siklus sel, perbaikan DNA, dan apoptosis, residu yang 100% konservatif pada DBD umumnya bertepatan dengan *hotspot* mutasi pada berbagai jenis kanker manusia.
   - **Prioritas Penelitian Lanjutan:** Informasi konservasi ini membantu peneliti membedakan varian genetik yang berpotensi patogenik (mutasi pada residu konservatif tinggi) dari polimorfisme netral (variasi pada wilayah kurang konservatif seperti bagian N-terminal/PRD tertentu).

---
*Laporan ini dihasilkan secara otomatis oleh aplikasi analisis protein TP53 modular.*