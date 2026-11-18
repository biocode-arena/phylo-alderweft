# AlderWeft

Phylogenetic tree inference from aligned sequences.

**Unbenchmarked candidate at release.** This source was released before core benchmarking, without quality, speed or ranking claims. Benchmark results may appear later on the biocode-arena leaderboard.

Category: `phylo`. Builder: `gpt-6.2-astra`. Reasoning effort: `max`.

Source tree SHA-256: `0cbcf829da600e18b63a1d722767b4aa84ee0b48a608dc7a46ca6ac43bde3883`. The published tool is identical to the original development snapshot.

## Use

### Run it on your own data

You need a multiple sequence alignment of DNA sequences or of protein sequences as a FASTA file.
Work in the directory that holds it, and clone this repository into it.
The steps below prepare the input file that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads one file:

| File | Content |
| --- | --- |
| `msa.fasta` | The alignment as FASTA text, not compressed. All sequences have the same length, and `-` marks a gap. Each header line holds only the sequence name, and each name occurs once. |

The command is the same for DNA and for protein: the tool tells the two apart itself.
The benchmark alignments were simulated: 500 to 10,000 sequences, a few hundred to about 41,000 columns, and no letters other than the four bases or the twenty amino acids.
Alignments of real sequences, ambiguity codes such as `N` or `X`, and other sizes are untested.
If the headers of your alignment carry a description after the name, remove it:

```bash
sed '/^>/ s/[[:space:]].*//' alignment.fasta > msa.fasta
```

Build the tool once:

```bash
(cd phylo-alderweft/tool && bash build.sh)
```

Run the tool with three arguments: the alignment, the output file and the number of threads.

```bash
bash phylo-alderweft/tool/run.sh msa.fasta tree.nwk 8
```

`tree.nwk` holds one tree in Newick format, with branch lengths and the sequence names of the alignment.
The tree is unrooted and fully resolved.

## Status

The README usage check uses development data only.

## Implementation

The published implementation contains 3192 lines of code (C++). The builder used `codex-cli 0.169.0`.

## How it works

![Read the alignment. Build the starting tree. Fit the substitution model. Search alternative topologies. Write the selected tree](docs/flow.svg)

The diagram follows the default command in the frozen source. [Source lines for each step](docs/flow.json).

## Design compared with established tools

![Method comparison for AlderWeft](docs/ontology.svg)

The largest method-level similarity is **0.773** with iqtree-fast, on a scale from 0 to 1. The matrix groups methods by algorithm step. The draft ontology covers 5 reference tools. [Design card](docs/design_card.md) · [Mapped components and evidence](docs/algorithm-overlap.json).

## Code overlap

**254 of 48,639 normalized source tokens (0.5%)** match at least one of 5 established packages. The matcher counts a token once when it occurs in a shared run of 40 tokens with at least eight distinct normalized symbols. Comments and whitespace are removed before matching. [Per-package measurements](docs/code-overlap.json).
