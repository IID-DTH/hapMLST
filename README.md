![hapMLST Logo](./hapMLST_logo.png) 
# hapMLST: Haplotype-based MLST Profiling Tool

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Version](https://img.shields.io/badge/version-1.0.0-blue.svg)]()
<!-- [![install with bioconda](https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg)](http://bioconda.github.io) -->
*(Note: Bioconda badge will be activated upon official release)*

**hapMLST** is a highly accurate, haplotype-based Multi-Locus Sequence Typing (MLST) profiling pipeline designed for next-generation sequencing (NGS) data. It automates the construction of species-specific MLST databases and performs rapid variant-calling, allele typing, and ST (Sequence Type) assignment directly from raw FastQ reads.

---

## 📖 Table of Contents
- [Dependencies](#-dependencies)
- [Installation](#-installation)
- [Quick Start](#-quick-start)
- [Usage Details](#-usage-details)
  - [1. Database Building (`build`)](#1-database-building-build)
  - [2. Profiling (`run`)](#2-profiling-run)
- [Directory Structure](#-directory-structure)
- [Test Data](#-test-data)
- [Citation](#-citation)

---

## 🛠 Dependencies

hapMLST is built using **Bash** and **Perl**, requiring no compilation. It depends on several standard bioinformatics tools:
- `perl` (>= 5.26.0)
- `bwa` (>= 0.7.17)
- `samtools` (>= 1.10)
- `bedtools` (>= 2.30.0)
- `bcftools` (>= 1.10)
- `seqkit` (>= 2.0.0)
- `mafft` (>= 7.505)
- `snp-sites` (>= 2.5.1)

---

## 🚀 Installation

### Option 1: Bioconda (Recommended)
*Coming soon! Once published, you can install hapMLST with a single command:*

```bash
conda install -c bioconda hapmlst  
```

### Option 2: Clone from GitHub (Local Conda Environment)
For developers or early access, you can clone the repository and build the exact environment using the provided environment.yaml.

```bash
# 1. Clone the repository
git clone https://github.com/IID-DTH/hapMLST.git
cd hapMLST

# 2. Create the conda environment
conda env create -f envs/environment.yaml

# 3. Activate the environment
conda activate hapMLST_env

# 4. Make the scripts executable
chmod +x bin/hapMLST scripts/*.sh lib/*.pl lib/*.sh

# 5. Add hapMLST to your system PATH (Optional but recommended)
export PATH="$PWD/bin:$PATH"
```

Check if the installation was successful:

```bash
hapMLST --help
```

## ⚡ Quick Start
```bash
# Step 1: Build the database for a specific species
hapMLST build -r genome.fna -g genes.list -m mlst.tsv -s K_pneumoniae -d ./my_database

# Step 2: Run the MLST profiling on sample reads
hapMLST run -n Sample_01 -1 read1.fq.gz -2 read2.fq.gz -s K_pneumoniae -d ./my_database
```

## 💻 Usage Details
hapMLST operates through a single main wrapper script with two primary commands: build and run.

### 1. Database Building (build)
Before analyzing any samples, you must build a reference database for your target species. This step aligns all known alleles, identifies SNPs, and generates the final profiling matrices. This only needs to be run once per species.

```bash
hapMLST build [options]

Required Arguments:
  -r FILE    Reference genome FASTA file
  -g FILE    Gene list file (one gene name per line)
  -m FILE    MLST matrix TSV file
  -s STR     Species name (e.g., Ecoli, K_pneumoniae)

Optional Arguments:
  -f DIR     Directory containing the gene `.tfa` files (Default: current directory)
  -d DIR     Output database directory (Default: ./hapMLST_DB)
  -h         Show help message
```

### 2. Profiling (run)
Once the database is built, you can run the profiling on your paired-end sequencing data.

```bash
hapMLST run [options]

Required Arguments:
  -n STR     Sample name / Prefix for output files
  -1 FILE    Read 1 FASTQ file
  -2 FILE    Read 2 FASTQ file
  -s STR     Species name (must exactly match the name used during 'build')

Optional Arguments:
  -d DIR     Database directory (Default: ./hapMLST_DB)
  -t INT     Number of threads to use (Default: 8)
  -k         Keep temporary intermediate files (for debugging)
  -h         Show help message
```  
Output: Results will be saved in a new directory named <Sample_name>_hapMLST_out/. The main output is the .final.result file containing the predicted MLST profiles.

## 📁 Directory Structure
A standard hapMLST installation looks like this:

```text
hapMLST/
├── bin/
│   └── hapMLST                 # Main executable wrapper
├── scripts/
│   ├── hapMLST_build.sh        # Build pipeline
│   └── hapMLST_run.sh          # Run pipeline
├── lib/
│   
├── envs/
│   └── environment.yaml        # Conda dependencies
├── test_data/                  # Minimal dataset for testing
├── docs/                       # Additional documentation
├── LICENSE
└── README.md
```

## 🧪 Test Data
We provide a minimal test dataset in the test_data/ directory to verify your installation.

```bash
# Build test DB
hapMLST build -r test_data/ref.fna -g test_data/genes.list -m test_data/mlst.tsv -s TestBug -f test_data/ -d ./DB

# Run test sample
hapMLST run -n test_sample -1 test_data/R1.fq -2 test_data/R2.fq -s TestBug -d ./DB
```

## 📝 Citation
If you use hapMLST in your research, please cite:


## ✉️ Contact & Issues
For bugs, questions, or feature requests, please open an issue on the GitHub Issues page.
