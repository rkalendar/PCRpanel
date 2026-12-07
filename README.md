# PCRpanel — Custom Amplicon Panel Designer

[![Java](https://img.shields.io/badge/Java-25%2B-orange?logo=openjdk)](https://www.oracle.com/java/technologies/downloads/)
[![Platform](https://img.shields.io/badge/Platform-Windows%20%7C%20macOS%20%7C%20Linux-blue)]()
[![License](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE.txt)
[![Docs](https://img.shields.io/badge/Docs-Online-informational)](https://primerdigital.com/webtools/panel.html)
[![DOI](https://img.shields.io/badge/DOI-10.1186%2Fs12859--026--06648--0-blue)](https://doi.org/10.1186/s12859-026-06648-0)

> 📄 **Publication:** The PCRpanel paper has been accepted for publication in *BMC Bioinformatics* (in press):
>
> Kalendar, R., Daniyarov, A., Serikzhan, A., Kairov, U., Basharova, D., Toleuzhanova, A., Bekbayeva, A., Romanova, A., & Zholdybayeva, E. 2026. PCRpanel: automated design of ultra-multiplex PCR panels for targeted amplicon sequencing. *BMC Bioinformatics*, 27:310. <https://doi.org/10.1186/s12859-026-06648-0>

**PCRpanel** designs custom amplicon panels for **next-generation sequencing (NGS)** and **Oxford Nanopore (ONT)** platforms. It supports **ultra-high multiplex tiling PCR** and standard singleplex workflows. Give it a GenBank or FASTA file, and it returns optimised primer sets ready for wet-lab validation.

🌐 **Online version:** <https://primerdigital.com/webtools/panel.html>
👤 **Author:** Ruslan Kalendar
📧 **Contact:** ruslan.kalendar@helsinki.fi

---

## Table of Contents

- [Key Capabilities](#key-capabilities)
- [How It Works](#how-it-works)
- [Requirements](#requirements)
- [Installation](#installation)
- [Quick Start](#quick-start)
- [Getting Help](#getting-help)
- [Quick Reference](#quick-reference)
- [Memory Configuration](#memory-configuration)
- [Configuration Reference](#configuration-reference)
- [Adapter & Tail Sequences](#adapter--tail-sequences)
- [Input Formats](#input-formats)
- [Target Region Detection](#target-region-detection)
- [Promoter & Upstream-Region Targeting](#promoter--upstream-region-targeting)
- [Primer Design Algorithm](#primer-design-algorithm)
- [Output Files](#output-files)
- [Use Cases](#use-cases)
- [Best Practices](#best-practices)
- [Comparison with Other Tools](#comparison-with-other-tools)
- [Related Tools](#related-tools)
- [Troubleshooting](#troubleshooting)
- [FAQ](#faq)
- [Citation](#citation)
- [License](#license)

---

## Key Capabilities

| Feature | Description |
|---|---|
| **Multiplex tiling PCR** | Designs two overlapping pools of amplicons for complete, gap-free target coverage |
| **No drop-outs** | Regions with the fewest primer options are placed first, and amplicons that conflict with both pools go to extra tubes instead of being dropped |
| **Panel map & BED tracks** | An SVG map of each panel, BED tracks for genome browsers and primer-trimming tools, and a FASTA file of the regions left uncovered |
| **Separate PCR** | Primer pairs for the regions the panel leaves uncovered, each to be amplified on its own |
| **Single-plex mode** | Non-multiplexed primer design for simpler workflows |
| **Any-scale input** | Works with sequences of any length and any number of targets |
| **Flexible targeting** | Target exons, introns, promoters, UTRs, or arbitrary coordinate ranges |
| **Promoter targeting** | Designs primers for a configurable upstream region 5′ of each transcript's transcription start site (TSS) |
| **Homology mode** | Designs common (consensus) primers from shared regions across multiple input files |
| **Supplementing a panel** | Keeps the primer pairs you already have and designs only the amplicons for what they do not cover |
| **Repeat filtering** | Avoids off-target amplification by masking repeated sequences |
| **Genome reference** | Optional, a reference genome to identify gene duplications and unknown repeats |
| **Adapter support** | Attach 5′/3′ tails — adapters, UMIs, barcodes, indexing sequences — to any primer |

---

## How It Works

```
┌──────────────────────────────────────────────────────────────────────────┐
│                          PCRpanel Workflow                               │
├──────────────────────────────────────────────────────────────────────────┤
│                                                                          │
│   1. INPUT                    2. TARGET DETECTION                        │
│   ┌───────────────┐           ┌───────────────────────────┐              │
│   │ GenBank (.gb) │─────────▶ │ Parse exon, intron, CDS,  │              │
│   │ FASTA   (.fa) │           │ or full-sequence targets  │              │
│   │ Primer list   │           └─────────────┬─────────────┘              │
│   └───────────────┘                         │                            │
│                                             ▼                            │
│   3. PRIMER DESIGN                                                       │
│   ┌──────────────────────────────────────────────────────────┐           │
│   │  For each target region:                                 │           │
│   │  • Generate candidate forward & reverse primers          │           │
│   │  • Filter by Tm, length, linguistic complexity           │           │
│   │  • Enforce 3′/5′ end constraints                         │           │
│   │  • De novo detection and masking of repetitive sequences │           │
│   │  • Screen against repeated sequences (optional)          │           │
│   │  • Check specificity vs. reference genome (optional)     │           │
│   │  • Place regions with the fewest primer pairs first      │           │
│   │  • Arrange amplicons into multiplex-compatible pools     │           │
│   │  • Extra tubes for amplicons conflicting with both pools │           │
│   └───────────────────────────┬──────────────────────────────┘           │
│                               │                                          │
│   4. OUTPUT                   ▼                                          │
│   ┌──────────────────────────────────────────────────────────┐           │
│   │  Primer report · Pool assignments · Tailed sequences     │           │
│   │  Coverage summary · Amplicon coordinates                 │           │
│   │  Panel map (SVG) · BED tracks                            │           │
│   └──────────────────────────────────────────────────────────┘           │
│                                                                          │
└──────────────────────────────────────────────────────────────────────────┘
```

1. **Parse** — Reads GenBank or FASTA input and any existing primer list; identifies target coordinates from feature annotations.
2. **Detect** — Extracts target regions (exons by default) using a priority-based recognition hierarchy.
3. **Design** — Generates candidate primers, applies thermodynamic and specificity filters, and arranges amplicons into multiplex-compatible pools, placing the regions with the fewest primer options first. Amplicons that cannot join either pool without a conflict go to extra tubes rather than being dropped.
4. **Report** — Outputs primer sequences, amplicon coordinates, pool assignments, adapter-tailed sequences, and coverage statistics, together with a panel map (SVG) and BED tracks.

---

## Requirements

| Requirement | Details |
|---|---|
| **Java** | Version **25** or higher ([download](https://www.oracle.com/java/technologies/downloads/)) |
| **OS** | Windows, macOS, or Linux — platform-independent |
| **RAM** | Default heap is sufficient for most genes; large genomes may need 16–128 GB (see [Memory Configuration](#memory-configuration)) |

PCRpanel is compiled with **JDK 25** (an LTS release), not JDK 26, because Java 26 is still problematic on Linux. The pre-built JAR therefore runs on Java 25 and any later version.

> **Verify your Java version:**
> ```bash
> java -version
> ```
> If you see a version below 25, update Java or use Conda (see below).

---

## Installation

### Option A — Direct Download

```bash
# 1. Clone the repository
git clone https://github.com/rkalendar/PCRpanel.git
cd PCRpanel

# 2. Confirm Java 25+ is on your PATH
java -version

# 3. Run (no build step required — the JAR is pre-built)
java -jar dist/PCRpanel.jar test/config.file
```

### Option B — Install Java 25 via Conda

If you don't have Java 25 installed system-wide:

```bash
# Create a dedicated environment
conda config --add channels conda-forge
conda config --set channel_priority strict
conda create -n java25 openjdk=25
conda activate java25

# Verify
java -version
```

### Option C — Build from source

Compile with JDK 25, or with a newer JDK targeting Java 25, so that the JAR keeps running on Java 25:

```bash
javac -encoding UTF-8 --release 25 -d build/classes src/*.java
jar --create --file dist/PCRpanel.jar --main-class apanel -C build/classes .
```

The NetBeans project (`nbproject/`) is set up the same way: source and target level 25, JDK 25 platform.

---

## Quick Start

### 1. Prepare a configuration file

Create a plain-text file (e.g., `my_panel.conf`) specifying your targets and primer parameters:

```ini
# --- Input ---
target_path=/data/genes/NG_013019.gb
target_path=/data/genes/NG_011731.gb

# --- Panel mode ---
multiplex=true
homology=false

# --- Amplicon size ---
minPCR=250
maxPCR=500

# --- Primer constraints ---
minLen=18
maxLen=24
minTm=60
maxTm=62

# --- End constraints ---
3end=w
5end=

# --- Adapters (Illumina) ---
forwardtail=ACACTCTTTCCCTACACGACGCTCTTCCGATCT
reversetail=GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT
```

### 2. Run PCRpanel

```bash
java -jar dist/PCRpanel.jar my_panel.conf
```

### 3. Inspect results

Primer reports and pool assignments are written alongside your input files (or to `folder_out` if specified). See [Output Files](#output-files) for details.

---

## Getting Help

PCRpanel ships with a **built-in help screen** that lists every control command available in the configuration file, together with its default value and accepted range. No configuration file is required to display it.

```bash
# Any of these prints the full command reference and exits:
java -jar PCRpanel.jar -help
java -jar PCRpanel.jar /?
java -jar PCRpanel.jar --help
java -jar PCRpanel.jar -h
```

Running PCRpanel **with no arguments** prints the same help screen.

The output is grouped by category — input/output paths, file masks, panel mode, amplicon size, primer constraints, and adapter tails — and ends with a minimal, copy-paste-ready configuration example. Use it as a quick reminder of command names and defaults without opening this document.

---

## Quick Reference

A cheat-sheet of common commands:

```bash
# Show the built-in command reference (no config file needed)
java -jar PCRpanel.jar -help        # or:  /?   --help   -h

# Single gene, default parameters
java -jar PCRpanel.jar config.file

# Batch processing — all files in a folder
java -jar PCRpanel.jar batch_config.file
# (set folder_path=/data/genes/ in the config)

# With reference genome specificity check
java -Xms32g -Xmx64g -jar PCRpanel.jar config.file
# (set genome_path=/data/hg38/ in the config)

# Viral tiling panel (longer amplicons, no exon annotations)
# (set minPCR=400, maxPCR=500 in the config)
java -jar PCRpanel.jar viral_config.file

# Consensus primers across multiple strains
# (set homology=true, multiplex=false in the config)
java -jar PCRpanel.jar homology_config.file
```

---

## Memory Configuration

When using a **reference genome** via `genome_path`, allocate additional heap memory with JVM flags. The table below provides recommended settings:

| Genome Size | Recommended RAM | JVM Flags |
|---|---|---|
| < 100 MB | Default | None needed |
| 100–500 MB | 16–32 GB | `-Xms8g -Xmx16g` |
| 500 MB – 2 GB | 64 GB | `-Xms32g -Xmx64g` |
| > 2 GB | 128+ GB | `-Xms64g -Xmx128g` |

**Example — human genome:**

```bash
java -Xms16g -Xmx64g -jar PCRpanel.jar config.file
```

**What the flags mean:**

- **`-Xms`** — Initial heap size. Pre-allocating avoids costly resizing during execution.
- **`-Xmx`** — Maximum heap size. Prevents `OutOfMemoryError` for large genomes.

> **Tip:** Set `-Xms` to roughly one-quarter of `-Xmx` for a good balance between startup speed and memory efficiency.

---

## Configuration Reference

All parameters are specified in a plain-text configuration file. Lines beginning with `#` are comments.

### Primer & Amplicon Parameters

| Parameter | Description | Default |
|---|---|---|
| `minPCR` | Minimum amplicon size (bp) | `250` |
| `maxPCR` | Maximum amplicon size (bp) | `500` |
| `separatePCR` | Maximum amplicon size (bp) of the [separate PCRs](#separate-pcr-for-uncovered-regions) | 1.5 × `maxPCR` |
| `minLen` | Minimum primer length (nt) | `18` |
| `maxLen` | Maximum primer length (nt) | `24` |
| `minTm` | Minimum melting temperature (°C) | `60` |
| `maxTm` | Maximum melting temperature (°C) | `62` |
| `3end` | 3′ end constraint (see [End Constraints](#end-constraints)) | `w` |
| `5end` | 5′ end constraint (see [End Constraints](#end-constraints)) | *(none)* |
| `forwardtail` | 5′ adapter tail appended to forward primers | Illumina P5 |
| `reversetail` | 5′ adapter tail appended to reverse primers | Illumina P7 |

### End Constraints

The `3end` and `5end` parameters control which nucleotides are permitted at the primer termini. This is specified using IUPAC ambiguity codes:

| Code | Bases Allowed | Description |
|---|---|---|
| `w` | A, T | Weak bases — the default for `3end`; avoids strong 3′ clamping that can promote mispriming |
| `s` | G, C | Strong bases — enforces a GC clamp at the specified end |
| `n` | A, T, G, C | Any base — no constraint |
| *(empty)* | — | No filtering on that end (default for `5end`) |

Other standard IUPAC codes (`r`, `y`, `m`, `k`, `b`, `d`, `h`, `v`) are also accepted.

### Panel Mode

| Parameter | Description | Default |
|---|---|---|
| `multiplex` | Generate two overlapping, multiplex-compatible amplicon pools (Panel1, Panel2). Amplicons that conflict with both go to extra tubes (Panel3, Panel4, …), opened only when needed — see [Stage 4](#stage-4--amplicon-assembly--pooling) | `true` |
| `homology` | Design consensus primers from shared sequences across input files | `false` |

### Target Region

| Parameter | Description | Default |
|---|---|---|
| `promoter` | Length (bp) of the upstream promoter region added as a target, measured from each transcript's TSS. `0` or omitted disables it. See [Promoter & Upstream-Region Targeting](#promoter--upstream-region-targeting). | `0` *(off)* |

### Input / Output Paths

| Parameter | Description | Repeatable? |
|---|---|---|
| `target_path` | Path to an individual GenBank or FASTA target file | Yes |
| `target_primers` | Path to the list of primers the panel already has; the design only supplements them (see [Primer List](#primer-list-target_primers)) | No |
| `folder_path` | Directory of target files (subdirectories included) | No |
| `folder_out` | Output directory for results | No |
| `genome_path` | Directory of reference genome FASTA files (subdirectories included) | No |
| `target_mask` *(alias: `folder_mask`)* | File-extension mask applied to `folder_path` (e.g. `*.fna`). See [File Masks](#file-masks). | No |
| `genome_mask` | File-extension mask applied to `genome_path`. See [File Masks](#file-masks). | No |
| `file_mask` | Shortcut — applies the same mask to **both** `folder_path` and `genome_path`. | No |

> **Note:** When both `target_path` and `folder_path` are provided, PCRpanel processes the **union** of all listed files plus all files discovered in the folder.

### File Masks

When `folder_path` or `genome_path` points to a directory that contains a mix of file types (e.g., `*.fna`, `*.gb`, `*.txt`, index files, READMEs), use a **file mask** to restrict which files are picked up. Without a mask, PCRpanel reads every file (`*.*`) and relies on per-file format detection — which is fine for clean folders but wasteful for mixed ones.

| Mask syntax | Expands to | Meaning |
|---|---|---|
| `*.fna` | `*.fna` | Glob pattern — used as-is |
| `fna` | `*.fna` | Bare extension — `*.` is prepended automatically |
| `fna,fasta` | `*.fna`, `*.fasta` | Multiple masks — comma-separated |
| `*.fna;*.gb` | `*.fna`, `*.gb` | Multiple masks — semicolon or `\|` also accepted |
| *(omitted)* | `*.*` | Default — all files |

**Examples:**

```ini
# Only pick up *.fna files from the target folder
folder_path=/data/refs/
target_mask=*.fna
```

```ini
# Short form — bare extension
folder_path=/data/refs/
target_mask=fna
```

```ini
# Multiple extensions
folder_path=/data/refs/
target_mask=fna,fasta,gb
```

```ini
# Same mask for targets and reference genome
folder_path=/data/refs/
genome_path=/data/genomes/
file_mask=*.fna
```

> **Tip:** The mask parameter can appear **anywhere** in the configuration file — before or after the matching `folder_path` / `genome_path` line. Masks are applied after the full config is parsed.

### Full Configuration Examples

<details>
<summary><strong>Windows example</strong></summary>

```ini
# Target sequences
target_path=C:\PCRpanel\test\NG_013019.gb
target_path=C:\PCRpanel\test\NG_011731.gb
target_path=C:\PCRpanel\test\NG_008847.gb
target_path=C:\PCRpanel\test\NC_000002.gb

# Existing primers to incorporate
target_primers=C:\PCRpanel\test\primers.txt

# Panel mode
homology=false
multiplex=true

# Amplicon size
minPCR=250
maxPCR=500

# Primer parameters
minLen=18
maxLen=24
minTm=60
maxTm=62

# End constraints
3end=w
5end=

# Illumina adapters
forwardtail=ACACTCTTTCCCTACACGACGCTCTTCCGATCT
reversetail=GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT
```

</details>

<details>
<summary><strong>Linux / macOS example (batch processing)</strong></summary>

```ini
# Process all files in a directory
folder_path=/data/genes/
folder_out=/data/report/

# Only pick up GenBank files from the folder (skip indexes, READMEs, etc.)
target_mask=gb,gbff

# Reference genome for specificity checks
genome_path=/data/t2t/
genome_mask=*.fna

# Existing primers
target_primers=/data/primers/primers.txt

# Panel mode
homology=false
multiplex=true

# Amplicon size
minPCR=250
maxPCR=500

# Primer parameters
minLen=18
maxLen=24
minTm=60
maxTm=62

# End constraints
3end=w
5end=

# Illumina adapters
forwardtail=ACACTCTTTCCCTACACGACGCTCTTCCGATCT
reversetail=GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT
```

</details>

<details>
<summary><strong>Oxford Nanopore (ONT) example</strong></summary>

```ini
# Target — viral genome for tiling
target_path=/data/NC_045512.2.gb

# Panel mode
multiplex=true
homology=false

# ONT-optimised amplicon size (longer reads)
minPCR=800
maxPCR=1500

# Primer parameters
minLen=20
maxLen=28
minTm=60
maxTm=65

# End constraints
3end=s
5end=

# No adapter tails (ONT ligation prep)
forwardtail=
reversetail=
```

</details>

### Output Behaviour

| Configuration | Output Location |
|---|---|
| `folder_out` exists | The contents of the output directory are `deleted` and `replaced` |
| `folder_out` does not exist | An output directory is created automatically |

> **Warning:** If `folder_out` points to an existing directory, its contents will be **deleted** before PCRpanel writes new results. Use a dedicated output path to avoid data loss.

PCRpanel checks the whole configuration file before it designs or deletes anything. A path that does not exist or cannot be read — `target_path`, `folder_path`, `genome_path`, `reference_path`, `target_primers`, or a `folder_out` that is a file — a folder with no file matching its mask, or no target file at all, stops the run with a list of the errors and exit code 1, and leaves the output folder as it is. A panel designed without the genome reference or without some of its targets would otherwise look complete. To turn a line off, start it with `#`.

---

## Adapter & Tail Sequences

PCRpanel can prepend adapter tails to primers via `forwardtail` and `reversetail`. Below are common adapter sequences for popular sequencing platforms:

### Illumina (Nextera / TruSeq)

```ini
# Illumina — Read 1 adapter (P5 end)
forwardtail=ACACTCTTTCCCTACACGACGCTCTTCCGATCT

# Illumina — Read 2 adapter (P7 end)
reversetail=GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT
```

### Oxford Nanopore (ONT)

For **ONT native barcoding** or **rapid barcoding** kits, adapter tails are typically not required — library prep handles ligation. Set both tails to empty:

```ini
forwardtail=
reversetail=
```

For **ONT PCR barcoding** kits (e.g., SQK-PBK114), consult the kit documentation for the correct tail sequences.

### Ion Torrent

```ini
# Ion Torrent — Adapter A
forwardtail=CCATCTCATCCCTGCGTGTCTCCGACTCAG

# Ion Torrent — trP1 adapter
reversetail=CCTCTCTATGGGCAGTCGGTGAT
```

### Custom Tails (UMIs, Barcodes)

You can prepend any arbitrary sequence — for example, a UMI (unique molecular identifier):

```ini
# 8 nt UMI + Illumina adapter
forwardtail=NNNNNNNNACACTCTTTCCCTACACGACGCTCTTCCGATCT
```

> **Tip:** Verify that your tail sequences match the library preparation kit you are using. Incorrect adapters will cause read loss during demultiplexing.

---

## Input Formats

### GenBank (recommended)

**Extensions:** `*.gb`, `*.gbff`

PCRpanel parses RefSeqGene / RefSeq records (typically downloaded with `rettype=gbwithparts`). Each file should contain:

- A **FEATURES** table with gene annotations (exons, CDS, mRNA, etc.)
- An **ORIGIN** section with the nucleotide sequence

> **Fallback:** If a GenBank file lacks an ORIGIN section, PCRpanel automatically falls back to FASTA parsing.

### FASTA

Standard FASTA format with one or more records per file. Each record is treated as a **separate, full-length target region** — exon-level targeting requires GenBank annotations.

### Primer List (`target_primers`)

A plain-text file with the primers a panel already has. PCRpanel keeps them as they are and designs only what they do not cover — see [Supplementing an Existing Panel](#supplementing-an-existing-panel).

```
# name, sequence, tube (optional)
NG_013019.2:F_7-26	acactctttccctacacgacgctcttccgatctccagcgtgagtacaatggac	1
NG_013019.2:R_229-211	gtgactggagttcagacgtgtgctcttccgatctgctcctccgaaaggagtca	1
```

| Rule | Detail |
|---|---|
| **Columns** | A name and a sequence separated by a tab or a space, or a sequence alone; a third column may give the tube (1, 2, …) the primer is amplified in. Lines starting with `#` are ignored |
| **Pairs** | Two primers on consecutive lines, in either order, that face each other on a target sequence are an existing pair. This is the layout of `*_panelprimers.txt` |
| **Where a primer binds** | Found by its sequence, on any of the target files, so the names need not carry coordinates. A primer may include its adapter tail: a `forwardtail` or `reversetail` of the configuration is taken off, and otherwise the 3′ part of the primer, at least 15 bases, has to match |
| **Other primers** | A primer that is in no pair on the targets — a probe, or a primer of another assay — is only avoided: no new primer may form a primer-dimer with it |

---

## Target Region Detection

PCRpanel designs primers **only within identified target coordinates**. Targets are derived automatically from GenBank annotations or, in the absence of annotations, from the full sequence.

### Exon Recognition Priority

Many RefSeq/GenBank records lack explicit `exon` features. PCRpanel applies a tiered recognition hierarchy:

| Priority | Feature Type | Status | Notes |
|---|---|---|---|
| 1 | `exon` | ✅ Active | Used directly when present |
| 2 | `mRNA`, `ncRNA`, `rRNA`, `tRNA` | ✅ Active | `join(…)` blocks would be extracted as exon coordinates |
| 3 | `CDS` | ⏸ Suspended | `join(…)` blocks used when transcript features are absent |
| 4 | *Full-sequence fallback* | ✅ Active | Entire sequence treated as one contiguous target |

> **Current behaviour:** Only priority 1 (explicit `exon`) and priority 4 (full-sequence fallback) are active. Priorities 2 and 3 are reserved for future activation. When promoter targeting is enabled (see [Promoter & Upstream-Region Targeting](#promoter--upstream-region-targeting)), transcript features (`mRNA` / `ncRNA`) are additionally parsed to locate each transcript's TSS.

### GenBank Coordinate Conventions

Coordinates are **1-based, inclusive** — for example, `5049..5095` spans 47 bp and includes both endpoints.

**Supported location qualifiers:**

| Qualifier | Behaviour |
|---|---|
| `join(…)` | Multi-exon features — each interval is extracted as a separate target |
| `order(…)` | Treated identically to `join` |
| `complement(…)` | Reverse strand; coordinates are extracted normally |
| `<` / `>` (partial) | Partial-bound symbols are stripped; numeric positions are used as-is |

**Examples from a FEATURES table:**

```
# Multi-exon mRNA
mRNA    join(5049..5095,26596..26643,30691..30834,46554..46688)

# Reverse-strand CDS
CDS     complement(join(330..403,1050..1120))
```

### Internal Coordinate Conversion

GenBank 1-based inclusive intervals are converted to 0-based half-open coordinates for internal processing:

```
GenBank:  a..b        (1-based, inclusive)
Internal: [a−1, b)    (0-based, exclusive end)

Example:  5049..5095  →  [5048, 5095)    length = 47 bp
```

---

## Promoter & Upstream-Region Targeting

Beyond exons and other transcribed features, PCRpanel can design primers for **promoter / upstream regulatory regions** that lie immediately 5′ of a transcript's **transcription start site (TSS)**. This is useful for amplifying core promoters, proximal regulatory elements, CpG islands, and 5′ non-coding variants that fall *outside* the transcribed sequence and are therefore missed by exon-only targeting.

### Enabling promoter targeting

Set the `promoter` parameter to the desired upstream length, in base pairs. A value of `0` (or omitting the parameter) disables it:

```ini
# Add a 1000 bp promoter target upstream of each transcript's TSS
promoter=1000
```

| Parameter | Description | Default |
|---|---|---|
| `promoter` | Length (bp) of the upstream promoter region added as a target, measured from each transcript's TSS. `0` or omitted disables promoter targeting. | `0` *(off)* |

### How the promoter region is derived

The TSS is taken from the first exon of each transcript (`mRNA` / `ncRNA` `join(…)` feature) and the promoter window is placed in a **strand-aware** manner:

| Strand | TSS position | Promoter window (1-based, inclusive) |
|---|---|---|
| Forward (`+`) | start of the first exon | `[TSS − promoter, TSS − 1]` |
| Reverse (`−`) | end of the last exon (highest coordinate) | `[TSS + 1, TSS + promoter]` |

- **Clamped to sequence bounds** — a transcript whose TSS sits at the very edge of the record yields a shorter promoter, or none at all when there is no upstream room.
- **Requires transcript annotation** — the TSS is located from `mRNA` / `ncRNA` features. Records supplied as bare sequence (FASTA fallback) have no annotated TSS and are skipped for promoter design.
- **Variant merging** — when several transcript variants of the same gene have overlapping promoter windows, the windows are merged into a single non-redundant target so the region is not amplified twice.

> **Note:** `promoter` works *alongside* exon targeting — promoter and exon amplicons are designed in the same run. Combine it with `multiplex=true` to pool the promoter amplicons together with the rest of the panel.

### Example — exon panel plus promoter coverage

```ini
target_path=/data/genes/COL4A5.gb

# Standard exon panel
multiplex=true
minPCR=250
maxPCR=500

# Also tile a 1 kb promoter region upstream of the TSS
promoter=1000
```

---

## Primer Design Algorithm

PCRpanel uses a multi-stage filtering pipeline to select optimal primers for each target region:

### Stage 1 — Candidate Generation

For every target region, PCRpanel generates all possible forward and reverse primers within the allowed length range (`minLen`–`maxLen`). Candidates are drawn from the flanking sequence upstream and downstream of each target, up to `minPCR` bp (at most 500 bp) beyond its ends. Targets less than `minPCR` apart, or that fit together within `maxPCR`, are merged into one design region.

When the primers found in these flanks cannot cover a region — no primer pair at all, or a region edge out of reach — the search is repeated with the flanks widened as far as `maxPCR` allows. If that is not enough either, primers are also searched inside the region, and overlapping amplicons read it in parts. This closes a target shorter than `minPCR`, or neighbouring exons merged into one region, that no single amplicon can span. The primer report marks such regions `search flanks widened to N bp`.

### Stage 2 — Thermodynamic Filtering

Each candidate is evaluated against thermodynamic criteria:

| Filter | Parameter | What It Checks |
|---|---|---|
| **Melting temperature** | `minTm`–`maxTm` | Nearest-neighbour Tm must fall within the specified range |
| **Linguistic complexity** | `minLC` | Rejects low-complexity sequences (e.g., poly-A, dinucleotide repeats) |
| **End constraints** | `3end`, `5end` | Only candidates with permitted terminal nucleotides pass |

### Stage 3 — Specificity Screening

- **Repeat filtering** — Candidates that bind to repeated sequences in the target are penalised or rejected.
- **Genome alignment** *(optional, requires `genome_path`)* — Candidates are aligned against the reference genome to detect off-target binding sites, gene duplications, and paralogous regions.

### Stage 4 — Amplicon Assembly & Pooling

Passing primers are paired into amplicons that tile across the target region. Each forward primer is paired with the nearest reverse primer that gives an amplicon of `minPCR`–`maxPCR` bp overlapping the target (spanning it, for targets shorter than `minPCR`, unless overlapping amplicons have to read such a target in parts); every other valid forward/reverse combination is kept as an alternative for closing gaps. A primer inside a target hides a variant under it from its own amplicon; the amplicon overlapping it in another tube reads that base.

The amplicons are then assembled so that **no target region is dropped while a primer pair for it exists**:

1. **Hardest regions first.** Regions are placed in order of increasing number of candidate primer pairs: the regions with the fewest alternatives seed the pools, and the regions with many alternatives are fitted around them. In multiplex mode, several input files are assembled together into one panel, and this order runs across all of them.
2. **Two tiled pools.** When `multiplex=true`, each region is tiled into **Panel1** (non-overlapping amplicons) and **Panel2** (amplicons bridging them), so that no two overlapping amplicons share a pool. An amplicon joins a pool only if none of its primers forms a primer-dimer with any primer already in that tube — across all regions and all input files — and it overlaps no amplicon of the same sequence there.
3. **Coverage guarantee.** Every target region still not covered in full is filled from the unused pairs and alternatives: first where an amplicon fits a pool as it is, then by moving the amplicon in its way to the other pool.
4. **Extra tubes.** An amplicon that conflicts with both Panel1 and Panel2 goes to an extra tube — **Panel3**, then **Panel4**, and so on: into the first one where it fits, or into a new tube. No tube of a multiplex panel carries a known conflict. Extra tubes are opened only when needed; how many depends on the size of the panel and the length of the adapter tails.

Each tube is a separate multiplex reaction. In single-plex mode (`multiplex=false`) every amplicon is amplified on its own, so amplicons may overlap and tile the whole target; an amplicon whose primers dimerise with another amplicon's primers is still included, and flagged `FORCED` in the report.

### Stage 5 — Tail Attachment

If `forwardtail` or `reversetail` is specified, the adapter sequences are prepended to the selected primers. The final output includes both bare and tailed primer sequences.

---

## Output Files

PCRpanel generates the following output for each target:

| File | Contents |
|---|---|
| **Primer report** (`*_primers.txt`) | Forward and reverse primer sequences, Tm, GC%, length, linguistic complexity, and amplicon coordinates |
| **Pool assignments** (`*_panels.txt`) | The panel tube by tube — Panel1, Panel2, and any extra tubes (Panel3, Panel4, …) — with the primer pairs and amplicons of each, ensuring no overlapping amplicons share a tube |
| **Tailed primers** (`*_panelprimers.txt`) | Full primer sequences including 5′ adapter tails, ready for ordering |
| **Coverage summary** (end of `*_panels.txt`) | Target region coverage statistics and any gaps in amplicon tiling, preceded by the [panel assembly notes](#interpreting-the-panel-assembly-notes) |
| **Panel map** (`*_panel.svg`) | The target regions, coloured by coverage, the stretches where no primer can bind and why, the candidate primers, and the amplicons of each tube with their primers, on a map with collapsed introns — see [Panel Map and BED Tracks](#panel-map-and-bed-tracks) |
| **Primer BED** (`*_panelprimers.bed`) | Panel primers in the primalscheme BED layout, for primer-trimming tools such as `ivar trim` and `samtools ampliconclip` |
| **Amplicon BED** (`*_amplicons.bed`) | Amplicons coloured by tube, for a genome browser such as IGV |
| **Target BED** (`*_targets.bed`) | Target regions coloured by coverage, for a genome browser |
| **Uncovered regions** (`*_uncovered.fasta`) | The parts of the targets left uncovered, with their flanking sequence, for designing their primers by other means — see [Regions Left Uncovered](#regions-left-uncovered); written only when some target is not covered in full |
| **Separate PCR** (`*_separate_pcr.txt`) | Primer pairs for those parts, designed without regard to the panel, each to be amplified in a tube of its own — see [Separate PCR for Uncovered Regions](#separate-pcr-for-uncovered-regions); written only when some target is not covered in full |

### Region Names

The reports and the panel map name each target region by its gene and its exon number in the annotation, followed by its region number:

| Name | Region |
|---|---|
| `COL4A5 exon 5 (region 11)` | One exon |
| `COL4A5 promoter (region 4)` | A promoter |
| `COL4A5 exons 5-6 (region 11)` | A design region: exons 5 and 6, merged |
| `COL4A6 promoter, exons 1-3; COL4A5 promoter, exon 1 (region 1)` | A design region holding targets of two genes |
| `region 3` | A region of a FASTA input, which has no annotation |

- **Region number** — the targets of a sequence are numbered 1, 2, 3, … along it, promoters and the exons of neighbouring genes included. This is the number used in the coverage report and in the `*_targets.bed` names. It differs from the exon number whenever other targets come first: in NG_011977.2, three COL4A6 exons and three promoters precede COL4A5 exon 1, so COL4A5 exon 5 is region 11.
- **Design regions** — targets merged into one design region (see [Stage 1](#stage-1--candidate-generation)) are named together, gene by gene, with runs of exon numbers joined, under the number of the first of them. The primer report and the panel listing name design regions; the coverage report, the panel assembly notes and the target BED name each target on its own.

### Interpreting the Primer Report

Each primer entry in the report includes:

| Field | Description |
|---|---|
| **Primer ID** | `<record>:F_<5′>-<3′>` or `<record>:R_<5′>-<3′>`, e.g. `NG_011977.2:F_3864-3886`, `NG_011977.2:R_4226-4205`. `<record>` is the GenBank `VERSION` (or `ACCESSION`), or the first word of the FASTA header; `F`/`R` is the direction; the numbers are the 1-based positions of the primer's binding site on the target sequence, from its 5′ to its 3′ end (descending for reverse primers; the adapter tail is not included) |
| **Sequence** | Bare primer sequence (5′→3′) |
| **Length** | Primer length in nucleotides |
| **Tm** | Predicted melting temperature (°C), calculated using the nearest-neighbour method |
| **GC%** | GC content as a percentage |
| **LC%** | Linguistic complexity (0–100%) |
| **Amplicon start–end** | Genomic coordinates of the resulting amplicon |
| **Amplicon size** | Amplicon length in base pairs |
| **Pool** | Tube the pair is listed under in `*_panels.txt`: Panel1 or Panel2, or an extra tube (Panel3, Panel4, …) |

The targets are listed in order, each under a heading with its [name](#region-names), its 1-based position on the target sequence and its length, followed by the primers found for it:

```
COL4A5 exon 4 (region 10): 128959-129003 45bp
COL4A5 exons 5-6 (region 11): 133706-133898 193bp search flanks widened to 381 bp
COL4A5 exon 6 (region 12): 133836-133898 (63bp) join with region 11
```

The heading of a design region spans all the targets merged into it. A heading may end in one of two marks:

| Mark | Meaning |
|---|---|
| `join with region N` | The target was merged into design region N, whose primers cover it; no primers are listed under it |
| `search flanks widened to N bp` | The default flanks could not cover the region, so its primers were searched up to N bp from it, and inside it if needed |

### Interpreting the Panel Listing

`*_panels.txt` lists the panel tube by tube. Each amplicon is given by its two primers, with their adapter tails, and a line naming its region:

```
Panel1:
Name	Sequence	Length	Tm(°C)	GC(%)	Linguistic_Complexity(%)
…
NG_011977.2:F_104661-104685	acactctttccctacacgacgctcttccgatcttcctgagaggtaactgttatttgca	25	62.7	40.0	95
NG_011977.2:R_104907-104883	gtgactggagttcagacgtgtgctcttccgatctttcaaatgccaatctaagacctcac	25	62.2	40.0	90
COL4A5 exon 2 (region 8) PCR amplicon=247 bp Tm=77.3 CG%=36.8
```

| Field | Meaning |
|---|---|
| **Region** | The [design region](#region-names) the primer pair was designed for; an amplicon can also cover parts of neighbouring regions |
| **PCR amplicon** | Amplicon length on the target sequence, primers included, adapter tails excluded |
| **Tm**, **CG%** | Melting temperature and GC content of the whole amplicon, adapter tails excluded |
| `FORCED (…)` | *Single-plex only:* the amplicon was placed despite the conflict named in brackets; see the panel assembly notes below |

### Interpreting the Panel Assembly Notes

When assembling the panel took more than tiling the two pools, `*_panels.txt` contains a **Panel assembly** section just before the coverage report, also echoed to the console. For COL4A3 (NG_011591) in multiplex with `minPCR=200`, `maxPCR=400`, `minTm=62`, `maxTm=63` and `3end=h`:

```
Panel assembly
Amplicons that conflict with both Panel1 and Panel2 are amplified in extra tubes, each free of conflicts, so that their regions are not dropped: Panel3 (19), Panel4 (4), Panel5 (1)
The panel as a whole needs 5 tubes.
Regions without any candidate primer pair at the current settings:
COL4A3 exon 1 (region 1): no forward or reverse primer passes the filters
COL4A3 exon 28 (region 38): no reverse primer passes the filters (2 forward)
```

| Line | Meaning |
|---|---|
| **Extra tubes** | How many of this target's amplicons are in each extra tube. Each tube is a separate multiplex reaction — amplify every tube listed |
| **The panel as a whole needs N tubes** | Total number of tubes, counting those opened for the other input files of the run, which share the tubes |
| **Regions without any candidate primer pair** | One line per target that no primer pair can read at the current settings, even with widened search flanks and primers inside the target: its [name](#region-names) with its number in the coverage report — and, for a target merged into another design region, that region — then why its design region got no pair (below) |
| **Amplicons placed despite a conflict** *(single-plex only)* | Amplicons included although their primers dimerise with another amplicon's primers, one per line: the design region, the tube, the two primers and the conflicting primers. They are also marked `FORCED (…)` in the [panel listing](#interpreting-the-panel-listing) |

The reason applies the pairing rules of the design to the candidate primers of the region — those that passed every filter, shown in the Candidates row of the [panel map](#panel-map-and-bed-tracks) — and names the first rule that fails:

| Reason | What to change |
|---|---|
| `no forward primer passes the filters`, `no reverse primer…`, `no forward or reverse primer…` | Primers on that side are missing. If the Masked row of the panel map shows the flank largely masked, relax the masking settings; otherwise widen `minTm`/`maxTm` or `minLen`/`maxLen`, or loosen `3end` |
| `the shortest pair gives N bp, longer than maxPCR` | Primers exist on both sides, but too far apart: raise `maxPCR` to at least N |
| `the longest pair gives N bp, shorter than minPCR` | The pairs are too short: lower `minPCR` to N or less |
| `all N pairs of minPCR-maxPCR bp form a primer-dimer` | Pairs of the right size exist, but each forms a primer-dimer: change `3end` or the primer length to get other candidates |
| `its design region has primer pairs, but none reaches this target` | A target merged into a larger design region lies outside the reach of that region's pairs |

See also [Closing Coverage Gaps](#closing-coverage-gaps).

### Interpreting the Coverage Report

Every panel report ends with a target-coverage summary, written to `*_panels.txt` and echoed to the
console. Amplicon count is not a measure of coverage — amplicons overlap, and a region that no primer pair
can reach is left uncovered — so the report measures coverage base by base against the annotated
target. **Covered means read:** only the bases between the primers of an amplicon count, because a read
starts with the primer's own sequence rather than the sample's, and primer-trimming tools remove it. A base
under a primer of one amplicon counts only if another amplicon reads it. For COL4A3 with the settings above:

```
Target coverage report
Annotated target: 66 region(s), 11552 bp
Covered means read: the bases between the primers of an amplicon, not those under them.

Pool    Amplicons  Target bp covered  Coverage  Regions full  Partial  Uncovered
Panel1  56         6704               58.0%     37            13       16
Panel2  44         5358               46.4%     23            15       28
Panel3  19         2960               25.6%     6             10       50
Panel4  4          870                7.5%      0             3        63
Panel5  1          292                2.5%      1             1        64
All pools combined 124  10953         94.8%     62            2        2

Regions not covered in full: 4 of 66, leaving 599 bp of the target unread.
Region  Target          Position       Coverage
1       COL4A3 exon 1   1-249          0.0%
14      COL4A3 exon 9   83879-83956    83.3%
38      COL4A3 exon 28  112885-112989  0.0%
66      COL4A3 exon 52  147222-150228  92.3%
```

| Column | Meaning |
|---|---|
| **Pool** | Each tube separately — Panel1, Panel2, and any extra tubes — then all tubes together |
| **Amplicons** | Primer pairs carried by that pool |
| **Target bp covered** | Bases of the annotated target read by that pool's amplicons, counted once |
| **Coverage** | The same figure as a percentage of the whole target |
| **Regions full / Partial / Uncovered** | Annotated regions covered completely, in part, and not at all |

The per-region table lists every target that is not covered in full: its region number, its gene and exon
(see [Region Names](#region-names)), its 1-based position on the target sequence and the fraction covered,
so gaps can be located without reconstructing them from amplicon coordinates. The same targets are drawn
red or amber on the [panel map](#panel-map-and-bed-tracks).

### Closing Coverage Gaps

A region is left uncovered when no primer pair satisfying the current constraints can be placed around it —
most often because the flanking sequence is repetitive or of low complexity and has been masked. Primer
conflicts alone never leave a region uncovered: before giving up on a region, PCRpanel widens its primer
search flanks as far as `maxPCR` allows, then searches inside the region and reads it with overlapping
amplicons, and places any amplicon that conflicts with the rest of the panel in an extra tube. Regions for which no primer pair exists at all are listed in the
[Panel assembly](#interpreting-the-panel-assembly-notes) section.

The [panel map](#panel-map-and-bed-tracks) shows which of the causes applies: an uncovered target is drawn
with the stretch its primers would have to lie in, the Masked row under it marks the repeats and
low-complexity sequence there, and the Candidates row the primers that passed the filters. The reason a
region got no primer pair is given both when hovering over the target and in the
[Panel assembly](#interpreting-the-panel-assembly-notes) section. When much of that stretch is masked, relax the masking
settings below (`minLC`, `maskedBases`, `repeatKmer`, `repeatMinCount`). When little of it is masked but
there are no candidates, the primers were rejected by the Tm, length or 3′-end constraints: widen those.
When there are candidates on both sides but too far apart, raise `maxPCR`. To force a design over such
regions, relax the constraints and re-run:

| Setting | Effect | Try |
|---|---|---|
| `minPCR` / `maxPCR` | Amplicon size window | Widen before anything else; this recovers the most regions |
| `minTm` / `maxTm` | Melting-temperature window | Widen by 2–4 °C |
| `minLen` / `maxLen` | Primer length | Widen to 18–27 nt |
| `minLC` | Minimum linguistic complexity | Lower from the 75 % default |
| `maskedBases` | Repeat-masked positions tolerated inside a primer | Raise from 0 |
| `repeatKmer` / `repeatMinCount` | Sensitivity of de novo repeat detection | Raise to mask less |

Widen in that order, re-running after each change and watching the coverage report. Widening past an
optimum is counter-productive: very permissive windows fragment the tiling and can lower coverage. Primers
recovered under relaxed settings pass fewer filters and are more prone to off-target amplification, so
check them against the reference before ordering, and keep them in a separate pool where practical.

### Regions Left Uncovered

When some targets are not covered in full, `*_uncovered.fasta` holds the sequence of their uncovered parts, each with `maxPCR` bp on both sides: the stretch in which the primers of any amplicon of up to `maxPCR` bp covering it must lie. Use it to design primers for these regions with other settings or another tool, or to see why they failed. The file is not written when every target is covered in full.

```
>NG_011977.2_region10_COL4A5_exon_4 COL4A5 exon 4 (region 10) loc=NG_011977.2:128409-129553 target=128959-129003 uncovered=128959-129003 coverage=0.0% strand=+
…
catttttcagGGTGATGATGGAATTCCAGGGCCACCAGGACCAAAAGGAATCAGAgtaag
…
```

In the sequence, upper case marks the target bases that no amplicon reads, and lower case the flanks and the parts of the target already read. Coordinates in the header are 1-based and inclusive, as in GenBank:

| Header field | Meaning |
|---|---|
| ID | Record ID, region number and [name](#region-names), without spaces. A target whose uncovered stretches lie more than twice `maxPCR` apart, such as a whole genome with several gaps, gets one record per group of stretches: `_part1`, `_part2`, … |
| Name | The region as named in the reports, with its number in the coverage report |
| `loc` | Record and coordinates of the fragment |
| `target` | Coordinates of the whole target region |
| `uncovered` | Its stretches that no amplicon reads, comma-separated |
| `coverage` | Covered fraction of the target |
| `strand` | Strand of the gene, when annotated. The fragment itself is always given on the strand of the record |

### Separate PCR for Uncovered Regions

When some targets are not covered in full, `*_separate_pcr.txt` proposes primer pairs for their uncovered parts, designed without regard to the panel. Amplify each amplicon in a tube of its own, at the annealing temperature of its pair, and do not add it to a panel tube: it has not been checked against the primers there. The file is not written when every target is covered in full. It opens with a table of the regions, with why the panel has no pair for each and the amplicons that take it over, followed by the amplicons:

```
Target	Uncovered	Panel coverage	Why the panel has no pair	Amplicons
COL4A3 exon 1 (region 1)	1-249	0.0%	no forward or reverse primer passes the filters	1, in part
COL4A3 exon 9 (region 14)	83879-83891	83.3%	its amplicons do not read this part	2
COL4A3 exon 28 (region 38)	112885-112989	0.0%	no reverse primer passes the filters (2 forward)	3
COL4A3 exon 52 (region 66)	149997-150228	92.3%	its amplicons do not read this part	4, 5, 6, in part
…
Amplicon 3: covers 112885-112989
Filters relaxed: Tm 59-66 °C

Best pair: 112829-113046, 218 bp, Tm difference 0.4 °C
Name	Sequence	Binding_sequence	Length	Tm(°C)	GC(%)	Linguistic_Complexity(%)	Masked_bases
NG_011591.1:F_112829-112852	acactctttccctacacgacgctcttccgatctaataagatgaaggaaagttgctga	aataagatgaaggaaagttgctga	24	59.1	33.3	85	0
NG_011591.1:R_113046-113020	gtgactggagttcagacgtgtgctcttccgatcttgaacatcttctaaatatccacaacaa	tgaacatcttctaaatatccacaacaa	27	59.5	29.6	81	0
Amplicon, the uncovered bases in upper case:
aataagatgaaggaaagttgctgatgtggagatgcatatgtgtatttgtttctaagGTAT
…
```

Each amplicon gives its best pair and up to two alternatives with other primers. `Sequence` carries the adapter tails of the panel, so that the amplicon can join the same library; `Binding_sequence`, present when tails are set, is the primer without them, for Sanger sequencing for example.

A pair in its own tube has to get along with nothing but itself: its Tm need only match its partner's, and no other primer is checked. So the search starts from the filters of the panel and relaxes them step by step, each step keeping what the ones before it relaxed. `Filters relaxed` says how far an amplicon had to go:

| Step | Filters | Tm difference within a pair |
|---|---|---|
| 1 | Those of the panel | Up to the width of the Tm window |
| 2 | Tm window 3 °C wider on both sides | Up to 3 °C |
| 3 | Primer length from `minLen` − 2 (at least 15) to `maxLen` + 4, any 3′ and 5′ end | Up to 3 °C |
| 4 | Amplicons from `minPCR` (at most 100 bp) to `separatePCR` | Up to 3 °C |
| 5 | Tm window 5 °C wider on both sides, `minLC` − 10, up to 5 masked bases, primers 10 bp from the region | Up to 4 °C |

- **Fewer PCRs first.** One amplicon for a whole stretch, or for neighbouring stretches together, is preferred to several, because a wider Tm window costs a pair in its own tube nothing. Only a stretch that no pair of steps 1–4 can take whole is tiled by several amplicons. Step 5, whose primers are the most likely to bind elsewhere, comes last.
- **Primers outside the region.** A primer lies at least 30 bp from what it has to amplify, so that those bases are read well clear of the primers' own sequence.
- **Specificity.** Masked repeats are avoided as in the panel, and the last 8 bases of a primer are never masked. The 3′-terminal 15 bases of a primer must occur only once in the target sequence, on either strand. A primer can still bind elsewhere in the genome: without `genome_path` common repeats such as Alu are not recognised at all, so run with a genome reference, and check the pairs by alignment before ordering.

In [homology mode](#panel-mode) these pairs are designed for the file they belong to, and are not consensus primers. A stretch for which no step gives a pair is listed at the end of the file; it is typically masked as a whole, or lies too close to the end of the sequence for a primer to fit beyond it.

### Supplementing an Existing Panel

With a [primer list](#primer-list-target_primers) in `target_primers`, PCRpanel does not design the panel anew. The pairs of the list that lie on the targets are existing amplicons: what they read between their primers counts as covered, and the panel holds only the new amplicons needed for the rest.

- **Regions the existing pairs read in part** get no regular tiling. Their gaps are closed one at a time, with the amplicon that reads most of what is still unread, and a new amplicon that ends up reading nothing of its own is taken out again.
- **Regions they do not touch**, and target files without any existing pair, are designed as usual.
- **Tubes.** When the list gives the tube of a pair, the pair stays in that tube — Panel1 for tube 1, and so on — and a new amplicon joins it only if it overlaps no amplicon there and forms no primer-dimer with its primers; otherwise it goes to another tube or to a new one. Without tubes in the list, the new amplicons are assembled into tubes of their own, and are not checked against the existing primers: amplify them apart from the existing tubes, or give the tubes in the list.
- **What stays unread** by both goes, as always, to [`*_separate_pcr.txt`](#separate-pcr-for-uncovered-regions) and `*_uncovered.fasta`.

The panel report starts with the existing pairs found on the sequence, and the coverage report counts them as a pool of their own; `All pools combined` is the old and the new together:

```
Existing primer pairs: 20 pair(s) of the target_primers list lie on this sequence.
They are kept as they are. The panel below holds only the amplicons needed for the bases they do not read.
Forward	Reverse	Amplicon	Size (bp)	Tube
NG_013019.2:F_7-26	NG_013019.2:R_229-211	7-229	223	Panel1
…
Pool            Amplicons  Target bp covered  Coverage  Regions full  Partial  Uncovered
Existing pairs  20         2390               79.9%     4             4        2
Panel1          3          459                15.4%     2             1        7
Panel2          1          338                11.3%     0             1        9
Panel3          2          410                13.7%     0             3        7
Panel4          1          162                5.4%      0             1        9
All pools combined 27  2964                   99.1%     9             1        0
```

Here the `Panel` rows count the new amplicons only. `*_panelprimers.txt` lists the new primers alone, ready for ordering. The panel map draws the existing pairs on a row of their own, and the BED tracks hold them too, so that primer trimming removes the old and the new primers alike: their amplicons are named `ID_N_existing`, and their tube is the one the list gives, or 0.

The console says how many pairs were found. A pair that is not found — a primer that does not match the target, or a forward and a reverse primer that are not on consecutive lines — is not counted as covering anything, so check that number against the list.

### Panel Map and BED Tracks

Each target also gets a panel map, `*_panel.svg`, which opens in any web browser:

- The **Targets** row shows the target regions: grey when covered in full, amber when partly covered (the percentage is written below), red when no amplicon reads them. Coverage counts the bases between the primers, as in the [coverage report](#interpreting-the-coverage-report). Promoters are drawn outlined. Exons are numbered within their gene in transcription order, and the gene is named where its regions begin.
- The **Masked** row, under the targets, shows where no primer can bind, one thin bar per reason:

  | Bar | Reason |
  |---|---|
  | **repeat** | An 18-mer (`repeatKmer`) that occurs more than once in the target sequence, the reference sequences (`reference_path`) or the other targets of a multiplex run |
  | **genome repeat** | An 18-mer that occurs more than once in the genome reference (`genome_path`); shown only when a genome is given |
  | **low complexity** | No primer of `minLen` that includes the base reaches `minLC`, or every one holds a simple sequence repeat such as `aaaa` or `cacaca`. Checked within `maxPCR` of the targets only |

  Primers may still overlap up to `maskedBases` masked bases. Hovering over a bar shows its reason and coordinates.
- The **Candidates** row shows the primers that passed every filter — Tm, length, 3′ and 5′ ends, complexity, masking, self-dimers — whether or not they ended up in a pair: forward primers as arrows pointing right on the upper line, reverse primers pointing left below. Where neither line has an arrow, no primer could be designed; where forward and reverse arrows lie further apart than `maxPCR`, they cannot form a pair. Of candidates that overlap, the design keeps the one of higher complexity, and so does the map. Hovering over an arrow shows the primer's name, position, length, Tm and the region it was designed for.
- One row per tube — Panel1, Panel2 and any extra tubes — shows its amplicons, pale, with the primers in full colour at the ends. Amplicons that would overlap on screen are drawn on separate lines.
- With a `target_primers` list, the **Existing** row above the tubes shows the pairs the panel already had, as hollow amplicons with dark primers; hovering over one shows its primers and, when the list gives it, its tube.
- Introns are collapsed: each stretch of sequence carrying a target or an amplicon is drawn to scale, and the sequence between two stretches is replaced by a gap labelled with its length. A target not covered in full is drawn with `maxPCR` bp on each side — the stretch its primers would have to lie in — so the Masked row shows what stood in their way.
- Hovering over a region shows its [name](#region-names) with its number in the coverage report, its coordinates, strand and coverage and, where it applies, the widened search flanks. For a target not covered in full it also shows how much of that stretch is masked, by reason, and why its design region got no primer pair. Hovering over an amplicon shows its tube, the design region it was designed for, as named in the panel listing, its coordinates, size and primers:

```
COL4A3 exon 28 (region 38)
112885-112989, 105 bp, + strand
Covered: 0.0% (no primer pair reaches it)
Masked where its primers can lie (112485-113389): repeat 48.0%, low complexity 14.1%
No primer pair: no reverse primer passes the filters (2 forward)
```

  The last line gives the same reason as the [Panel assembly](#interpreting-the-panel-assembly-notes) section of the report, where the reasons are explained.

```
Panel1, COL4A5 exon 2 (region 8)
104661-104907, 247 bp
NG_011977.2:F_104661-104685 (25 nt)
NG_011977.2:R_104907-104883 (25 nt)
```

The BED tracks use 0-based coordinates and name the sequence by the record ID used in the primer names — the GenBank `VERSION`, or the FASTA ID — so the reference loaded next to them must carry the same name:

| File | Columns | Use |
|---|---|---|
| `*_panelprimers.bed` | chrom, start, end, `ID_N_LEFT` / `ID_N_RIGHT`, tube (pool), strand, primer sequence without the adapter tail | Primer trimming of the sequencing reads (`ivar trim`, `samtools ampliconclip`); amplicons are numbered along the sequence |
| `*_amplicons.bed` | BED9: amplicon `ID_N`, tube as the score, insert between the primers as the thick part, colour of the tube | Genome browser |
| `*_targets.bed` | BED9: `regionN_<gene>_exon_<k>`, covered fraction in thousandths as the score, colour by coverage | Genome browser |

```
NG_011977.2	2995	3016	NG_011977.2_1_LEFT	1	+	aagggtcgtgagaagagactc
NG_011977.2	3170	3191	NG_011977.2_1_RIGHT	1	-	tggtacttctgtcactgcaga
```

---

## Use Cases

### 1. Gene Panel Design

Design primers targeting specific exons across multiple genes — ideal for hereditary disease screening, cancer hotspot panels, and pharmacogenomics assays.

```ini
target_path=/data/BRCA1/NG_005905.gb
target_path=/data/BRCA2/NG_012772.gb
target_path=/data/TP53/NG_017013.gb

multiplex=true
minPCR=250
maxPCR=500
```

All genes of a run share the same tubes: PCRpanel designs primers for each gene, then assembles all genes into one panel, placing the hardest regions of any gene first and checking primer-dimers across genes. The report of each gene lists its own amplicons in each tube.

### 2. Whole-Genome Tiling (Viral Sequencing)

For complete genome coverage — for example, SARS-CoV-2 surveillance — the entire genome becomes the target. PCRpanel tiles amplicons across the full sequence without requiring exon annotations.

```ini
target_path=/data/NC_045512.2.gb
multiplex=true
minPCR=400
maxPCR=500
```

### 3. ONT Long-Amplicon Tiling

Oxford Nanopore's long reads allow larger amplicons. Design a tiling panel with 800–1500 bp amplicons for efficient ONT sequencing:

```ini
target_path=/data/NC_045512.2.gb
multiplex=true
minPCR=800
maxPCR=1500
minLen=20
maxLen=28
minTm=60
maxTm=65
3end=s
forwardtail=
reversetail=
```

### 4. Consensus Primer Design (Homology Mode)

When you have multiple related sequences (e.g., alleles, strains, or gene family members), enable homology mode to design primers from conserved regions:

```ini
target_path=/data/strain_A.fa
target_path=/data/strain_B.fa
target_path=/data/strain_C.fa

homology=true
multiplex=false
```

### 5. Building on Existing Primers

Start from a validated primer set and let PCRpanel add only the amplicons its gaps need — see [Supplementing an Existing Panel](#supplementing-an-existing-panel):

```ini
target_path=/data/target_gene.gb
target_primers=/data/validated_primers.txt

multiplex=true
minPCR=250
maxPCR=500
```

### 6. Promoter / Regulatory-Region Panels

Amplify the regulatory landscape upstream of a gene — core promoters, CpG islands, and 5′ variants — by adding a promoter window to your targets. Promoter and exon amplicons are designed together in one panel:

```ini
target_path=/data/genes/COL4A5.gb

multiplex=true
minPCR=250
maxPCR=500

# 1 kb promoter upstream of each transcript's TSS
promoter=1000
```

See [Promoter & Upstream-Region Targeting](#promoter--upstream-region-targeting) for strand handling and clamping details.

---

## Best Practices

### Choosing Amplicon Size

| Application | Recommended `minPCR`–`maxPCR` | Rationale |
|---|---|---|
| Illumina short-read panels | 200–500 bp | Matches typical read lengths (2×150 or 2×250) |
| ONT tiling panels | 800–1500 bp | Exploits long-read capability; fewer amplicons needed |
| FFPE / degraded DNA | 150–250 bp | Shorter amplicons improve success rate on fragmented templates |
| Liquid biopsy (cfDNA) | 100–200 bp | cfDNA fragments are ~167 bp; keep amplicons short |

### Optimising Primer Parameters

- **Narrow Tm range** (e.g., 60–62 °C) ensures uniform annealing across all primers in a multiplex pool. Widen to 60–64 °C only if no primers are found.
- **Enforce `3end=w`** (default) for standard panels. Use `3end=s` (GC clamp) for GC-rich targets where strong 3′ binding is needed.
- **Start with default `minLC=80`**. This option is not necessary for control; the software automatically chooses the best primers from the possible ones according to this criterion.

### Reference Genome Checks

Using `genome_path` adds a specificity screen that catches off-target amplification from gene families, pseudogenes, and segmental duplications. This is optional, but recommended for clinical panels, but can be skipped for rapid prototyping or when no reference is available.

### Handling Large Gene Panels

When designing panels with dozens of genes, use `folder_path` for batch processing and `folder_out` to collect all outputs in one directory. If the input folder contains files of mixed types, add a `target_mask` to restrict the search to the format you want:

```ini
folder_path=/data/panel_genes/
folder_out=/data/panel_output/
genome_path=/data/hg38/
target_mask=gb,gbff      # only GenBank files; ignore *.txt, *.idx, etc.
genome_mask=*.fna
multiplex=true
```

Large panels, and panels with long adapter tails, are more likely to need extra tubes (Panel3, Panel4, …): every primer in a tube is checked against every other, and the more primers a tube holds, the more likely a new one dimerises with one of them. The [Panel assembly](#interpreting-the-panel-assembly-notes) section reports how many tubes the panel needs; the extra tubes are usually much smaller than Panel1 and Panel2.

---

## Comparison with Other Tools

Comparison of primer design tools for targeted sequencing, with the use cases supported by PCRpanel indicated. This is Table 2 of the [PCRpanel paper](https://doi.org/10.1186/s12859-026-06648-0), with one correction.

| Scope | Typical output | Representative tools & resources | PCRpanel |
|---|---|---|---|
| **Single plex & qPCR assays** | 1–2 primer pairs (± hydrolysis probe) | Primer3 / Primer3Plus; Primer BLAST; PrimerQuest & OligoAnalyzer (IDT); PrimerXL (LGC); Thermo Fisher TaqMan Assay Design; Roche UPL; Qiagen WebBench | Yes, single or few primer pairs; hydrolysis probes are not designed |
| **Medium plex PCR (≤100 amplicons)** | Disease panels, gene fusion screens | MPprimer; MultiPLX; PrimerSuite; Primer Miner; Hi plex; AmpliPrime; ddPCR Design Studio | Yes |
| **Ultra-high plex tiling (≥100 amplicons)** | Whole genome viral panels, exon tiling | [PrimerPooler](https://github.com/ssb22/PrimerPooler); PrimalScheme; ARTIC Panel Designer; ATLAS Seq; hyPR PCR; EASY Primer; CRISPResso pools | Yes, the primary use case; odd/even partitioning into complementary pools gives contiguous tiling wherever unique primer sites exist |
| **Commercial turnkey platforms** | Locked reagent + software bundles | Ion AmpliSeq Designer; Illumina TruSight & DesignStudio; Agilent SureDesign; Roche NimbleDesign; Qiagen QIAseq; Thermo Fisher Oncomine | Not applicable, open-source, not tied to a reagent bundle |
| **Capture / CRISPR assisted enrichment** | Guide RNA sets or hybridisation baits | CATCH; COSMID; Cas Oligo; Mosaicatcher; Agilent SureSelect Custom | No, does not generate guide RNA sets or hybridisation baits; amplicons can be designed around user-supplied target sites |
| **Variant aware / population scale tools** | Degenerate or adaptive tiling | KinderMiner; ampliconScribe; EasyPrimer; TilingAmpliconDesigner | Partial, a homology mode designs consensus primers from a multiple alignment of related sequences, but population allele frequencies are not used and primers are not made variant-tolerant at population scale |

> **Correction to the published Table 2:** in the article, PrimerPooler is listed under "Medium plex PCR (≤100 amplicons)". It belongs under "Ultra-high plex tiling (≥100 amplicons)", as shown above: PrimerPooler supports ultra-high multiplexing and was evaluated by its authors on 2,324 primer sequences from 56 genes. PrimerPooler does not design primers; it distributes existing primer pairs among pools and checks their interactions. We thank Silas S. Brown for pointing out the error.
>
> Brown, S.S., Chen, Y.-W., Wang, M., Clipson, A., Ochoa, E., & Du, M.-Q. 2017. PrimerPooler: automated primer pooling to prepare library for targeted sequencing. *Biology Methods and Protocols*, 2(1), bpx006. <https://doi.org/10.1093/biomethods/bpx006>

---

## Related Tools

| Tool | Description |
|---|---|
| **[NCBI RefSeq GenBank Downloader](https://github.com/rkalendar/genbanktools)** | Batch-download GenBank records by gene abbreviation or accession number — useful for assembling large target lists |

---

## Troubleshooting

### No exons or targets detected

- **Check annotations:** Verify the GenBank record contains a **FEATURES** table with `exon` entries and an **ORIGIN** section.
- **Check join syntax:** Multi-exon genes must use `join(…)` syntax in their feature locations.
- **Check encoding:** Ensure the file is saved as **UTF-8**.
- **Try FASTA:** As a fallback, convert to FASTA — the full sequence will be used as a single target.

### FASTA fallback

When FASTA input is provided, each record is treated as one full-length target region. For exon-level targeting, supply GenBank-formatted input with gene annotations.

### PCRpanel reads unrelated files in my input folder

If `folder_path` or `genome_path` points to a directory that also contains indexes, READMEs, or files in formats you do not want processed, add a `target_mask` / `genome_mask` to restrict the search:

```ini
folder_path=/data/refs/
target_mask=fna,fasta     # only FASTA files; ignore *.gb, *.txt, *.idx
```

See [File Masks](#file-masks) for the full mask syntax.

### Java version errors

```bash
# Check version
java -version

# If multiple versions are installed, set JAVA_HOME explicitly
export JAVA_HOME=/path/to/jdk-25
export PATH="$JAVA_HOME/bin:$PATH"
```

### `OutOfMemoryError` with large genomes

Increase heap allocation:

```bash
java -Xms16g -Xmx64g -jar PCRpanel.jar config.file
```

See [Memory Configuration](#memory-configuration) for genome-size-specific recommendations.

### Primers not found for some targets

The [Panel assembly](#interpreting-the-panel-assembly-notes) section lists the regions for which no primer pair exists at the current settings, each with the reason and what to change, `*_separate_pcr.txt` offers primer pairs to amplify them on their own (see [Separate PCR for Uncovered Regions](#separate-pcr-for-uncovered-regions)), and `*_uncovered.fasta` holds their sequence with flanks, ready for another design tool (see [Regions Left Uncovered](#regions-left-uncovered)). To recover them in the panel:

- **Widen Tm range:** Try `minTm=58` and `maxTm=64`.
- **Increase primer length range:** Try `minLen=17` and `maxLen=28`.
- **Increase amplicon size range:** Allow larger amplicons with a higher `maxPCR`.
- **Lower complexity threshold:** Reduce `minLC` (e.g., to `70`) for AT-rich or repetitive regions.

### The panel needs more than two tubes

Amplicons that would form a primer-dimer with, or overlap, amplicons in both Panel1 and Panel2 are placed in extra tubes (Panel3, Panel4, …) instead of being dropped, and no tube carries a known conflict. Amplify every tube as a separate multiplex reaction. Extra tubes are more common in large panels and with long adapter tails; see [Handling Large Gene Panels](#handling-large-gene-panels).

### Output directory was overwritten

If `folder_out` points to an existing directory, PCRpanel **deletes its contents** before writing results. Always use a dedicated output path, or back up existing results before re-running.

---

## FAQ

**Q: Can PCRpanel design primers for non-human genomes?**
Yes. PCRpanel is organism-agnostic. Any GenBank or FASTA sequence can be used as input — viral, bacterial, plant, or animal.

**Q: Can PCRpanel design primers for promoter / upstream regions?**
Yes. Set `promoter=<bp>` (e.g., `promoter=1000`) to add a target window upstream of each transcript's TSS. The window is strand-aware and clamped to the sequence bounds; transcript annotation (`mRNA` / `ncRNA`) is required so the TSS can be located. Promoter and exon amplicons are designed together in the same run. See [Promoter & Upstream-Region Targeting](#promoter--upstream-region-targeting).

**Q: What is linguistic complexity, and why filter on it?**
Linguistic complexity measures sequence diversity on a 0–100% scale. Low-complexity regions (e.g., `AAAAAAA` or `ATATATATAT`) make poor primer binding sites because they can hybridise to many genomic locations. The default threshold of 80% filters out these regions. This criterion indirectly indicates the effectiveness of the PCR primer and its uniqueness.

**Q: Can I use custom adapters instead of Illumina?**
Yes. Set `forwardtail` and `reversetail` to any nucleotide sequence. Leave them blank for no tails. See [Adapter & Tail Sequences](#adapter--tail-sequences) for platform-specific examples.

**Q: How does multiplex pooling work?**
When `multiplex=true` (default), PCRpanel splits primer pairs into **two pools** (Panel1 and Panel2) such that amplicons within each pool do not overlap and no primers in a pool form primer-dimers. This enables two-reaction multiplex PCR with complete target coverage. Amplicons that conflict with both pools go to extra tubes (Panel3, Panel4, …), opened only when needed. See [Stage 4](#stage-4--amplicon-assembly--pooling).

**Q: Can a region drop out of the panel because its primers conflict with other primers?**
No. Regions with the fewest primer options are placed first, so the others are fitted around them, and an amplicon that conflicts with both pools is placed in an extra tube. Only a region for which no primer pair exists at the current settings remains uncovered; such regions are listed in the [Panel assembly](#interpreting-the-panel-assembly-notes) section of the report.

**Q: Can I run PCRpanel without a reference genome?**
Yes. The `genome_path` parameter is optional. Without it, PCRpanel skips the genome-wide specificity check — useful for rapid panel prototyping or when working with organisms that lack a reference assembly. Repeating sequences will be identified de novo in target sequences automatically, without using a reference library. 

**Q: What does the `3end=w` constraint do?**
It restricts the 3′-terminal nucleotide of each primer to a weak base (A or T). This is a common design heuristic to reduce the risk of mispriming from overly strong 3′ binding. See [End Constraints](#end-constraints) for all options.

**Q: Can I design primers for long-read (ONT / PacBio) sequencing?**
Yes. Increase `maxPCR` to allow longer amplicons (e.g., 800–1500 bp for ONT) and widen the primer length and Tm ranges accordingly. See [Use Case 3](#3-ont-long-amplicon-tiling) for a complete example.

**Q: How do I download GenBank files for my target genes?**
Use the companion tool **[NCBI RefSeq GenBank Downloader](https://github.com/rkalendar/genbanktools)** to batch-download records by gene symbol or accession number.

**Q: What happens if I specify both `target_path` and `folder_path`?**
PCRpanel processes the **union** of all individually listed `target_path` files and all files discovered inside `folder_path` (including subdirectories).

**Q: My input folder contains FASTA, GenBank, and unrelated files. How do I tell PCRpanel which ones to read?**
Use `target_mask` for the targets folder and/or `genome_mask` for the reference genome folder. Accepted forms include `*.fna`, a bare extension like `fna`, or a comma-separated list `fna,fasta,gb`. See [File Masks](#file-masks).

**Q: Is PCRpanel suitable for clinical / diagnostic panel design?**
PCRpanel generates primer candidates optimised for multiplex compatibility and specificity. For clinical use, primers should still undergo wet-lab validation (e.g., gel electrophoresis, coverage uniformity assessment, and analytical sensitivity testing) before deployment in a diagnostic workflow.

---

## Citation

If you use PCRpanel in your research, please cite:

> Kalendar, R., Daniyarov, A., Serikzhan, A., Kairov, U., Basharova, D., Toleuzhanova, A., Bekbayeva, A., Romanova, A., & Zholdybayeva, E. 2026. PCRpanel: automated design of ultra-multiplex PCR panels for targeted amplicon sequencing. *BMC Bioinformatics*, 27:310. <https://doi.org/10.1186/s12859-026-06648-0>

---

## License

This project is distributed under the terms of the [GNU GENERAL PUBLIC LICENSE](LICENSE.txt).

---

<p align="center">
  <em>PCRpanel — Designed for researchers, by researchers.</em>
</p>
