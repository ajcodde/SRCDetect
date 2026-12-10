# SRCDetect: Spatially-Resolved Cross-Well Contamination Detection

**SRCDetect** (pronounced: source detect) is an R-based quality-control pipeline that detects well-to-well cross-contamination ("splash") in multi-well plate sequencing assays (96- or 384-well plates) at single-well and single-taxon resolution—without requiring negative control wells.

By combining **Global Moran’s *I*** spatial autocorrelation (under Queen's contiguity) with an **exponential Euclidean distance-decay model** radiating outward from high-abundance source epicenters, `SRCDetect` pinpoints both contaminated recipient wells and their causal contaminant taxa.

---

## Repository Structure

```text
SRCDetect/
├── SRCDetect_script_benchmarking.Rmd   # Main pipeline, visualization, and benchmarking analysis
├── run_scrub_benchmark.R               # Standalone Rscript runner for SCRuB comparator
├── scrub_outputs.RData                 # Cached SCRuB outputs for reproducible knitting
├── Data/
│   ├── D1.xlsx                         # Example 96-well plate dataset (sample IDs, well coordinates, and taxa read counts)
│   └── ...                             # Minich et al. (2019) WTW robot benchmarking dataset
└── README.md
```

---

## Requirements & Installation

### R Packages
`SRCDetect` runs in **R (>= 4.2)** and requires the following CRAN packages:

```r
install.packages(c(
  "tidyverse",   # dplyr, tidyr, purrr, ggplot2
  "readxl",      # reading Data/D1.xlsx
  "scales",      # plot formatting
  "patchwork",   # multi-panel figure assembly
  "knitr"        # summary tables
))
```

*(Optional — only needed if re-running the `SCRuB` comparator benchmark from scratch via command-line `Rscript`):*
```r
install.packages(c("devtools", "torch"))
torch::install_torch()
devtools::install_github("Shenhav-and-Korem-labs/SCRuB")
```

---

## Input Data Format (`Data/D1.xlsx`)

The pipeline expects a sample-by-taxon count table containing physical well coordinates alongside raw read counts:

| Column | Type | Description |
| :--- | :--- | :--- |
| `sampleID` | Character | Unique identifier for each sequenced well/sample. |
| `wellID` | Character | Standard 2D plate coordinate (`A1`–`H12` for 96-well plates; `A1`–`P24` for 384-well plates). |
| `<taxon_1> ... <taxon_m>` | Numeric | Raw sequencing read counts per taxon in each well (empty wells with `0` total reads are handled automatically). |

* **`Data/D1.xlsx`** provides an example single-plate dataset formatted with sample identifiers, physical well coordinates, and per-taxon read counts used to demonstrate spatial heatmap visualization and radial distance-decay fitting.

---

## Core Functions
## Core Functions

1. **`detect_plate_splash(plate_input, cfg)`**
   * **What it does:** Runs the end-to-end spatial splash detection workflow on a single plate.
   * **Steps:**
     1. Filters low-prevalence (`prevalence >= 3` wells) and low-depth (`total reads >= 50`) taxa.
     2. Computes per-well relative abundance (RA<sub><i>ij</i></sub>) and applies a log transformation: <i>x<sub>ij</sub></i> = log<sub>10</sub>(RA<sub><i>ij</i></sub> + 10<sup>&minus;6</sup>).
     3. Builds a row-standardized **Queen's contiguity** spatial weight matrix (<i>W<sub>ij</sub></i>) and computes **Global Moran's *I*** per taxon with 999 Monte Carlo permutations and Benjamini–Hochberg FDR correction (FDR &lt; 0.05).
     4. Identifies source epicenter wells (top 5% abundance within 0.75 &times; SD of the plate maximum) and fits an exponential distance-decay curve (<i>y</i> = <i>b</i><sub>0</sub> + <i>b</i><sub>1</sub><i>e</i><sup>&minus;<i>d</i>/&lambda;</sup>) across candidate length scales (&lambda; &isin; [0.5, 6.0]).
   * **Returns:** A list containing processed counts (`counts`), log-abundances (`X_trans`), plate metadata (`meta`), taxon-level statistics (`taxon_results`), and well-level splash calls (`well_calls`).

2. **`call_splash_wells(taxon_results, meta, X_trans, zone_cutoff = 0.01)`**
   * **What it does:** Evaluates individual non-source wells for every candidate taxon passing Moran's *I* (<i>I</i> &gt; 0, <i>p</i><sub>adj</sub> &lt; 0.05) and decay fit (<i>R</i><sup>2</sup> &ge; 0.05) thresholds.
   * **Calling Rule:** Flags a well as `splash_like` if its predicted decay intensity satisfies <i>e</i><sup>&minus;<i>d</i>/&lambda;</sup> &ge; `zone_cutoff` and its log-abundance exceeds the plate noise floor (<i>x<sub>i</sub></i> &gt; min(<i>x</i>) + 0.1).

3. **`baseline_splashome(counts_mat, thresh_frac = 0.20)`**
   * **What it does:** Implements the prevalence-based splashome baseline (adapted from `SINCERE-DATA`), flagging taxa present above a specified plate-wide well prevalence threshold (`thresh_frac`) for benchmarking comparisons.
---

## Quick Start & Reproducing Benchmark Results

### 1. Run the Main Pipeline & Generate Figures
Open `SRCDetect_script_benchmarking.Rmd` in RStudio and knit the document (or run all chunks sequentially). This will:
* Run `SRCDetect` on `Data/D1.xlsx` (or the robot plates) to generate spatial plate heatmaps and radial distance-decay plots (**Fig. 2**).
* Run `SRCDetect` and the `SINCERE-DATA` baseline across all four Minich et al. (2019) liquid-handling robot plates (`robot1_PCRA`, `robot1_PCRB`, `robot2_PCRA`, `robot2_PCRB`) to generate the multi-plate recall benchmark (**Fig. 3**), threshold precision-recall curves (**Fig. S2**), and top contaminated wells summary (**Table S1**).

### 2. Re-Running the `SCRuB` Comparator (Optional)
Pre-computed `SCRuB` outputs are cached in `scrub_outputs.RData` so the `.Rmd` knits cleanly without loading `torch` inside RStudio. To regenerate `scrub_outputs.RData` from scratch via command-line `Rscript`:

```bash
Rscript run_scrub_benchmark.R
```

---
