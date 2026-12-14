# PhasedDeconv

**Zero-IVT post-Dorado statistical calibration, read-level crosstalk deconvolution, and single-molecule *cis* co-modification engine for ONT `SQK-RNA004` direct RNA sequencing.**

[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-blue.svg)](https://www.python.org/downloads/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25181921.svg)](https://doi.org/10.5281/zenodo.25181921)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

`PhasedDeconv` is a pure-Python (`numpy`-only) drop-in post-processor for coordinate-sorted ONT Dorado BAMs carrying `MM`/`ML` modification probability tags across all 8 RNA004 modification channels (`m6A`, `Inosine`, `2'-O-MeA`, `m5C`, `2'-O-MeC`, `2'-O-MeG`, `pseU`, `2'-O-MeU`). Without requiring matched in-vitro transcribed (IVT) negative controls, `PhasedDeconv` turns raw Dorado modification pileups into FDR-controlled site calls, unbiased stoichiometry estimates, out-of-distribution (OOD) modification warnings, and single-molecule *cis* co-modification maps.

---

## Dual-Module Orthogonal Architecture

Dorado `SQK-RNA004` modification calls suffer from two distinct error regimes: (1) heavy-tailed unimodal sequence-context drift (even on completely unmodified RNA) and (2) k-mer pore-window crosstalk between adjacent modifications (`|d| <= 2 nt` 5-mer window, such as `DRACH+1` `m6A -> m5C` bleed in `@v1` models or densely clustered rRNA modifications). `PhasedDeconv` addresses both through a mathematically coupled **Berger Intersection–Union Test (IUT)** with **exact 1-stage discrete Benjamini–Hochberg step-down (`DBH-SD`) FDR control** (Döhler, Durand & Roquain, 2018):

1. **Module 1 — Zero-IVT Bimodal Tail-Sharpness & Overdispersed Null Calibration (`--prior-free` or `--priors`)**:
   - Exploits the biophysical separation between true binary single-molecule modifications (sharp bimodal `ML >= 0.98` peak relative to the `0.50–0.98` shoulder) and unimodal k-mer drift / unmodeled OOD modifications.
   - Fits a non-truncated two-component Beta-Binomial EM null (`mu0`, `rho0`) directly per chromosome/channel using weighted Kleinman (1973) moment updates (`rho_max = 0.20` on whole chromosomes; clean-subset `rho_max = 0.04` on short dense contigs `< 250` sites).
   - Evaluates exact discrete Beta-Binomial upper-tail p-values and exact 2-df boundary-mixture `chi_bar^2` (`0.25*I(0) + 0.50*chi1^2 + 0.25*chi2^2`) likelihood-ratio tests for unimodal vs. bimodal tail sharpness.
2. **Module 2 — Read-Level Crosstalk Phasing & Single-Molecule *Cis* Co-Modification Engine**:
   - Conditions target-site evidence on strictly neighbor-only high-confidence sharp neighbors (`|d| <= 2 nt`, neighbor `c_nb >= 15`, `r_nb_80 >= 0.10`, `q_nb >= 0.25`, `p_shape_nb <= 0.05`) to eliminate reverse-bleed collider bias while testing whether excess target modification survives on reads where neighbors are unmodified (`n0` stratum) or exceeds the physical crosstalk envelope (`b_max_n0_zero = 0.50`) when `n0 = 0` in dense rRNA clusters.
   - Outputs exact two-sided Fisher exact tests + BH-FDR (`q_fisher`) on shared single molecules for *cis* modification pairs (`--cis-out`), plus CIGAR alignment-error flags (`ood_warning`) for unmodeled bulky modifications (e.g., `16S m1A947`).

---

## Installation

### Option 1: Zero-Crate Single-Binary Rust CLI (`phaseddeconv-rs`, Recommended for Production — 12–15× Faster)

`rust/` contains a standalone, **100% safe (`#![forbid(unsafe_code)]`), zero-crate, zero-C-library** pure-Rust implementation (built-in RFC 1951/1952 DEFLATE/GZIP + pure-Rust Lanczos `lgamma` & Cody `erfc`, `600 KB` stripped release binary; zero `.dll`/`.so` dependencies beyond standard OS runtime) verified to produce **0 site-call differences** (`max |Δq| = 0.000e+00`, `max |Δpi| = 0.000000`, identical `cis` pairs) against Python `v1.0.0` across `--prior-free`, `--priors .npz`, and `.fa.gz` inputs.

**Prebuilt binaries (Linux x86_64, macOS ARM64, macOS Intel, and Windows `.exe`):**
Download the latest archive directly from the **GitHub Releases** page (built automatically via `.github/workflows/release.yml` on `v*` tag push):
```bash
# Verify checksum and run directly (zero compilation, zero Python needed)
sha256sum -c SHA256SUMS.txt
./phaseddeconv-rs pileup \
    input.sorted.bam -r hg38.fa -o output.bed --cis-out output.cis.tsv --prior-free -t 4
```

**Or build from source (zero crates.io downloads, ~5s):**
```bash
cd rust
cargo test && cargo build --release
./target/release/phaseddeconv-rs pileup \
    input.sorted.bam -r hg38.fa -o output.bed --cis-out output.cis.tsv --prior-free -t 4
```

### Option 2: Pure-Python Package (`Python >= 3.9`, `NumPy >= 1.22` Only)

No `pysam`, `scipy`, or GPU required:

```bash
git clone <repository-url>
cd phaseddeconv
pip install -r requirements.txt
pip install -e .
```

### Docker (Zero-Setup Reproducible Container)

```bash
docker build -t phaseddeconv:1.0.0 .
docker run --rm -v "$PWD:/data" phaseddeconv:1.0.0 \
    pileup /data/input.sorted.bam \
    -r /data/hg38.fa \
    -o /data/output.phaseddeconv.bed \
    --cis-out /data/output.cis_pairs.tsv \
    --prior-free -t 4
```

### Verify Installation (0.04s Smoke Demo + 12 Statistical Unit Tests)

```bash
python3 tests/test_core.py
python3 examples/run_demo.py
```

The smoke demo simulates 500 overdispersed drift sites, 10 isolated true modifications, 10 neighbor-crosstalk ghost sites, and 5 true 100%-stoichiometry dimers, verifies non-truncated EM null recovery and exact 23-column bedMethyl emission, and completes in `< 0.1 s`.

---

## Quick Start (CLI)

```bash
phaseddeconv pileup \
    input.sorted.bam \
    -r hg38.fa \
    -o output.phaseddeconv.bed \
    --cis-out output.cis_pairs.tsv \
    --prior-free \
    -t 4
```

### Key CLI Flags

| Flag | Default | Description |
| :--- | :--- | :--- |
| `bam` | *(required)* | Coordinate-sorted Dorado BAM with `MM`/`ML` tags |
| `-r, --ref` | *(required)* | Reference FASTA (`.fa` or `.fa.gz`) |
| `-o, --out` | *(required)* | Output 23-column extended bedMethyl TSV |
| `--cis-out` | `None` | Optional TSV of single-molecule *cis* co-modification pairs (`c00..c11`, `odds_ratio`, `fisher_p`, `q_fisher`) |
| `--prior-free` | `False` | Self-calibrating zero-prior mode (recommended across any Dorado basecaller/model version) |
| `--priors` | `v6_sup_priors.npz` | Optional synthetic-oligo prior bundle (for Dorado `v6.0.0 sup`) |
| `--chrom` | `None` | Restrict analysis to a single chromosome/contig |
| `-t, --threads` | `1` | Parallel chromosome worker processes (bounded-memory, deterministic chromosome order) |
| `--peak-threshold` | `0.98` | High-confidence bimodal peak `ML` threshold (`0.98` or `0.95`) |
| `--fdr` | `0.05` | 1-stage DDR (2018) `DBH-SD` FDR target on Berger IUT p-values |
| `--min-stoich` | `0.05` | Minimum excess peak stoichiometry to call |
| `--min-cov` | `20` | Minimum aligned read coverage |
| `--min-mapq` | `10` | Minimum alignment MAPQ |
| `--called-only` | `False` | Emit only FDR-called sites |

---

## Output Format (23-Column Extended bedMethyl TSV)

Columns `1–10` follow the standard `modkit` bedMethyl specification; columns `11–23` append `PhasedDeconv` calibration, stoichiometry, and QC metrics:

| Col | Name | Description |
| :---: | :--- | :--- |
| 1–9 | `chrom..color` | Standard BED9 genomic coordinates (`mod_code`: `a`, `17596`, `69426`, `m`, `19228`, `19229`, `17802`, `19227`) |
| 10 | `N_valid_cov` | Aligned read coverage at site |
| 11 | `pct_mod_called` | Called stoichiometry (`0.00` if not called; equals `pct_mod_unshrunk` when called) |
| 12 | `pct_mod_unshrunk` | Unshrunk stoichiometry estimate (`%`, `0–100`) |
| 13–14 | `raw_r80`, `raw_r98` | Raw fraction of reads with `ML >= 0.80` / `ML >= 0.98` |
| 15–17 | `p_phased`, `p_shape`, `p_iut` | Module-2 phased p-value, Module-1 sharpness p-value, and Berger IUT `max(p_phased, p_shape)` |
| 18 | `q_iut_dbh` | Exact 1-stage DDR (2018) `DBH-SD` FDR q-value |
| 19 | `rank_score` | Continuous ranking score for AUPRC/ROC curves |
| 20 | `has_active_nb` | `1` if a sharp neighbor exists within `|d| <= 2 nt` (strictly neighbor-only criterion) |
| 21–22 | `cigar_err`, `ood_warning` | Local mismatch+deletion rate `(mm+del)/(cov+del)` and OOD warning flag (`1` if `cigar_err >= 0.45`) |
| 23 | `called` | Binary call indicator (`1` = passes `q_iut_dbh <= fdr` and `min_stoich`) |

---

## Frozen Benchmark Summary (`v1.0.0`, Post-Freeze Engine)

All primary benchmarks below were executed with the single frozen `v1.0.0` engine (`tests/test_core.py`: 12/12 PASS; `--prior-free` unless noted):

### 1. Human Transcriptome 6-Chromosome Scale (`chr9, chr16, chr19, chr20, chr21, chr22`)
Evaluated against orthogonal chemical ground truth (`GLORI m6A`, `UBS-seq m5C`, `BID-seq pseU`) on **HG002** (`580,427` reads, `1,676` cis pairs) and **UHRR** (`534,497` reads, `1,963` cis pairs):

| Dataset / Truth | Metric | `modkit@0.80` | `modkit@0.98` | `modkit@0.98 + gIVT` | `Shape-only` | **`PhasedDeconv (PF)`** |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **HG002 `GLORI m6A`** *(16,835)* | Prec / Rec / **F1** | 57.4% / 75.1% / 0.651 | 67.3% / 84.6% / 0.749 | 69.4% / 84.1% / 0.760 | 70.0% / 83.8% / **0.763** | **70.0% / 83.7% / 0.762** |
| **HG002 `GLORI m6A` Quant** *(n=12,865)* | Pearson `r` / **MAE** | 0.9512 / 0.0742 | — | — | — | **0.9513 / 0.0726** |
| **HG002 `UBS-seq m5C`** *(600)* | Prec / **F1** / AUPRC | 0.3% / 0.006 / 0.0017 | 1.9% / 0.033 / 0.0129 | 2.4% / 0.039 / 0.0130 | 28.3% / 0.099 / 0.0179 | **57.4% / 0.106 / 0.0288** |
| **HG002 `DRACH+1` ghosts** *(8,497)* | Spurious `m5C` calls | 3,143 | 852 | 783 | 53 | **2 (0.024%)** |
| **HG002 `BID-seq pseU`** *(311)* | Prec / **F1** / AUPRC | 0.4% / 0.007 / 0.0033 | 6.3% / 0.087 / 0.0336 | 8.3% / 0.105 / 0.0341 | 22.3% / **0.166** / **0.0377** | **22.3% / 0.166 / 0.0377** |
| **UHRR `GLORI m6A`** *(18,513)* | Prec / Rec / **F1** | 58.0% / 77.9% / 0.665 | 66.2% / 86.5% / 0.750 | 68.5% / 86.1% / 0.763 | 69.2% / 86.0% / **0.767** | **69.2% / 85.7% / 0.766** |
| **UHRR `GLORI m6A` Quant** *(n=14,773)* | Pearson `r` / **MAE** | 0.9514 / 0.0691 | — | — | — | **0.9514 / 0.0687** |
| **UHRR `UBS-seq m5C`** *(574)* | Prec / **F1** / AUPRC | 0.4% / 0.009 / 0.0040 | 2.8% / 0.048 / 0.0297 | 3.5% / 0.058 / 0.0299 | 34.8% / 0.167 / 0.0392 | **56.9% / 0.182 / 0.0630** |
| **UHRR `DRACH+1` ghosts** *(9,633)* | Spurious `m5C` calls | 3,627 | 870 | 812 | 66 | **4 (0.042%)** |
| **UHRR `BID-seq pseU`** *(291)* | Prec / **F1** / `r` | 0.5% / 0.010 / 0.5603 | 5.4% / 0.085 / — | 7.0% / 0.103 / — | 13.6% / **0.158** / — | **13.4% / 0.156 / 0.5710** |

*Module-2 precision gain (`PhasedDeconv` vs `Shape-only`) on `UBS-seq m5C`: Fisher exact $p = 1.93 \times 10^{-4}$ (OR `3.36`) on HG002 and $p = 3.62 \times 10^{-4}$ (OR `2.46`) on UHRR.*

### 2. Zero-Modification IVT Negative Control, Dense rRNA, & Causal METTL3 Inhibition (`STM2457`)

| Benchmark | Key Result (`PhasedDeconv v1.0.0`) |
| :--- | :--- |
| **Unmodified `HEK293T IVT` (8 chroms, `63,100` sites, all 8 mods)** | **`4` FPs (`0.00634%` FPR)** vs `3,486` (`modkit adapt`), `765` (`modkit@0.80`), `94` (`modkit@0.98`, **23.5× reduction**) |
| **Dense Cytosolic `18S+28S rRNA` (232 MS-truth sites)** | **Highest Precision: `93.2%` (`SYN`) / `92.6%` (`PF`)**, `150 TP / 11–12 FP`, bleed FPs `3` vs `91` (`mk80`) / `7` (`mk98`) |
| **Mitochondrial `12S+16S rRNA` (5 modeled + 5 OOD sites)** | **`F1 = 0.533`, `AUPRC = 0.7247`, `OOD FP = 0/5`** (beats `modkit@0.98` `0.500 / 0.7151`); flags `16S m1A947` (`cigar_err = 51.9%`) |
| **Causal `HD10.6` `DMSO` vs `STM2457` (8-chrom frozen; 24-chrom archival)** | On `@v1`: `DRACH+1` `m5C` ghosts vanish **`7/7` (`100%`, `-86.1%`, $p=0.018$)** in 8-chr frozen (`25/27 = 92.6%`, $p=8.29 \times 10^{-6}$ in 24-chr archival); `PhasedDeconv` preemptively rejects **100%** in DMSO. On `@v2`: delivers `+6.4 pp` (`8-chr`) / `+8.3 pp` (`24-chr`) `GLORI m6A` F1 over `modkit@0.98` and cuts `2'-O-Me` calls by **96.2–98.1%** (`zero-IVT`). |

### 3. Single-Molecule *Cis* Coupling & Biophysical Controls (`chr19 + chr22`, `65,509` `GLORI`-Validated Pairs up to `d = 2,000 nt`)
- **Short-range nanopore reader-head masking (`d = 4–8 nt`)**: At `d = 4 nt` (overlapping DRACH 5-mers inside the reader constriction), `89.7%` of clonal `HG002` pairs show apparent negative coupling even at `ML >= 0.80` (`median log2 OR = -1.23`, `CMH-Q = -0.93`). On high-stoichiometry pairs such as `IER2` (`d = 6 nt`, `100%` single-exon isoform, `MAPQ >= 60`, GLORI `98.1% / 63.8%`, chemical Fréchet lower bound `p11 >= 61.85%`), observed ONT co-modification drops to `p11_ont = 43.75%` (`-18.1 pp` deficit, `OR = 0.23`, `CMH-Q OR = 0.28`, Fisher $p = 1.09 \times 10^{-3}$), demonstrating pore-head signal masking of double-modified molecules rather than biological mutual exclusion.
- **Exon-scale positive coupling vs. transcript-wide baseline (`d = 21–2000 nt`)**: After stratifying by read Q-score quartiles (`CMH`), clonal `HG002` exhibits a non-zero transcript-wide baseline at `d = 501–2000 nt` (`median log2 OR_CMH = +0.234`; `10-line UHRR = +0.279`), with significant excess coupling at `d = 21–100 nt` (`+0.309`, `CMH-Q` MWU $p = 4.05 \times 10^{-5}$ vs `501–2000 nt`) and `d = 101–250 nt` (`+0.329`).
- **Forensic single-isoform survival**: Flagship clonal `HG002` loci (`APOBEC3C` `d = 26/66/92 nt`, `TOMM22` `d = 98 nt`) retain strong positive coupling when restricted to `MAPQ >= 60`, a single exact 3-intron splice isoform, and `CMH` Q-score stratification (`OR_CMH = 5.45 / 5.08 / 4.20` on `APOBEC3C`; `2.92` on `TOMM22`; all replicated in `UHRR`).

---

## Runtime & Memory Profile (`Python v1.0.0` vs. 100% Safe Pure-Rust `phaseddeconv-rs v1.0.0`)

| Workload | Reads | Sites Evaluated | Python `v1.0.0` (`-t 1`) | Rust `phaseddeconv-rs` (`-t 4`) | Speedup / Parity |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Synthetic Smoke Demo (`examples/run_demo.py`) | 525 sites | 525 | `0.02 s` | — | `< 60 MB` |
| `HD10.6` 8-Chrom (`@v2`, `--prior-free`) | 7,711 | 78,711 | `34.1 s` (`20.5 s` at `-t 4`) | **`2.55 s`** | **13.4×** (`0 / 78,711` call diffs) |
| `HD10.6` 8-Chrom (`@v1`, `--priors .npz`) | 7,719 | 78,711 | `36.6 s` | **`2.98 s`** | **12.3×** (`0 / 78,711` call diffs) |
| `HEK293T IVT` 8-Chrom (all 8 channels) | 8,474 | 63,100 | `33.4 s` (`27.6 s` pileup) | **`2.26 s`** (FASTA + pileup) | **14.8×** (`4 / 63,100` exact FPs) |
| `HG002` / `UHRR` 6-Chrom (`chr9,16,19–22`) | ~550,000 | ~2.5M | `~5–6 min` (parallel) | `~20–25 s` *(est.)* | `~1.0–1.8 GB` |

*Both `phaseddeconv` (Python) and `phaseddeconv-rs` (100% safe pure Rust, `600 KB`, Linux/macOS/Windows) support deterministic bounded-memory chromosome parallelism via `-t / --threads`.*

---

## Citation & License

Released under the [MIT License](LICENSE). If you use `PhasedDeconv` in your work, please cite the accompanying preprint (2026).
