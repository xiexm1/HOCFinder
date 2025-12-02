# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

HOCFinder is a bioinformatics tool for identifying Homologous Orphan Clusters (HOC) in comparative genomics. It combines high-performance Rust algorithms for graph construction and clustering with Python-based Graph Convolutional Networks (GCN) for advanced partitioning.

## Architecture

### Core Components

1. **Rust Main Program** (`src/main.rs`): High-performance graph construction and MCL clustering
   - Builds homology-synteny graphs from genomic data
   - Runs MCL (Markov Clustering) algorithm for gene family clustering
   - Multi-threaded parallel processing (default: 14 threads)

2. **Python GCN Component** (`GAP/GCN_Partitioning/`): Deep learning-based graph partitioning
   - Graph Convolutional Networks for advanced clustering
   - Based on "GAP: Generalizable Approximate Graph Partitioning Framework"
   - Handles large graphs with sparse tensor operations

### Key Data Types

- **Gene Info**: `(chr, start, end, species)` - genomic coordinates
- **Chr Subgenome Map**: Maps `(species, chr)` to subgenome assignments
- **Gene Genome Map**: Maps gene IDs to full genome names

## Common Development Commands

### Rust Development

```bash
# Build the project
cargo build --release

# Check compilation without building
cargo check

# Run the main program (example with test data)
cargo run -- \
  --one2many-dir /path/to/one2many/ \
  --bed-dir /path/to/bed/ \
  --iblocks-dir /path/to/iblocks/ \
  --subgenome-file /path/to/subgenomes.txt \
  --output-dir ./output \
  --threads 14

# Build standalone executable
cargo build --release --bin HocFinder
```

### Python GCN Development

```bash
# Navigate to GCN directory
cd GAP/GCN_Partitioning/

# Create virtual environment (use venv, not uv for this project)
python3 -m venv env
source env/bin/activate

# Install dependencies
pip install -r requirements.txt

# Run GCN model
python TrialModel.py
```

### Testing

```bash
# Run Rust tests (if any exist)
cargo test

# Check Rust code formatting
cargo fmt --check

# Run Python GCN tests
python -m pytest  # (if test files exist)
```

## Input File Formats

1. **`.one2many` files**: Gene homology relationships (one-to-many format)
2. **`.bed` files**: Genomic coordinates in BED format (named as `Species.bed`)
3. **`.i1.blocks` files**: Synteny block information
4. **Subgenome config**: Tab-separated file with `Species<tab>subgenome<tab>chr1,chr2,...`

## Key Functions

### Rust Core Functions

- `build_homology_graph()`: Constructs the main homology-synteny graph
- `run_mcl()`: Executes MCL clustering with configurable inflation parameter
- `build_hoc_outputs()`: Generates final HOC clustering results
- `add_tandem_edges_streamed()`: Adds edges for tandem gene duplicates
- `add_homology_edges_streamed()`: Adds homology-based edges
- `add_synteny_edges_streamed()`: Adds synteny-based edges

### Python GCN Functions

- `TrialModel.py`: Main GCN training and inference script
- `models.py`: GCN model architectures
- `utils.py`: Graph processing utilities

## Performance Considerations

- Default 14 threads for parallel processing
- Uses `rayon` for data parallelism in Rust
- `ahash` for high-performance hash maps
- Streaming processing for large graphs to minimize memory usage

## Dependencies

### Rust
- `clap` (4.5): Command-line argument parsing
- `rayon` (1.8): Data parallelism
- `ahash` (0.8): Fast hash maps

### Python GCN
- PyTorch 1.4.0
- NumPy 1.18.1
- SciPy 1.4.1
- PyYAML 5.3

## Output Files

- `homology_graph.abc`: Graph in ABC format (node1 node2 weight)
- `mcl_clusters.txt`: MCL clustering results
- HOC output files with configurable prefix (default: "HOC")