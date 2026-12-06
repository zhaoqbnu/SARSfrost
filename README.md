# SARSfrost

Superbubble decomposition over a colored compacted de Bruijn graph, for enumerating
within-lineage sequence variation without alignment.

SARSfrost extends [Bifrost](https://github.com/pmelsted/bifrost) (Holley & Melsted,
*Genome Biology* 2020). Bifrost builds and colors the graph; SARSfrost decomposes it into
superbubbles and reports, for each bubble, the alternative paths and which input samples
carry them — turning a graph into a table of candidate within-lineage variants.

It is the enumeration half of the method in the accompanying paper. The analysis code that
drives it lives separately at
[zhaoqbnu/lineage-fitness](https://github.com/zhaoqbnu/lineage-fitness).

## Requirements

- C++11 compiler and CMake ≥ 2.8.12
- pthreads
- Python 3 and `patch` (used by the build to modify a staged copy of Bifrost)
- [Bifrost](https://github.com/pmelsted/bifrost) — included as a git submodule, patched at
  build time and built automatically; not redistributed here

SARSfrost is built against **Bifrost v1.0.6.1 with three small modifications**. The submodule
is pinned to the upstream tag `v1.0.6.1` (commit `0b3bfd0d59ed467c3b18f9a1ebca81fa16ee5c56`).
(Bifrost prints its version as `1.0.6` for the whole v1.0.6.x series, so check the tag, not
the printed version.) The build copies that source into the build tree and applies, in order,
the files in `patches/`; the checkout itself is not modified:

1. `move_color_names_public.py` — `color_names` in `DataStorage.hpp` moved from `private` to
   `public`, so color names can be read back.
2. `fix_sz_link_typo.py` — corrects a one-line typo in the copy constructor of
   `DataStorage.tcc` (`o.sz_link[i]` → `o.unitig_cs_link[i]`) present in v1.0.6 and v1.0.6.1.
3. `bifrost-sarsfrost-compat.patch` — `UnitigMapHash` forward-declared and made a `friend` in
   `UnitigMap.hpp`, so unitig mappings can be hashed; and sanity checks when reading color
   files (a color ID outside the declared range is skipped with a warning; a color file with
   an inconsistent header or a zero block size is rejected instead of being read).

Applying the three files to a clean `v1.0.6.1` checkout reproduces, byte for byte, the Bifrost
source in the build that produced the paper's results (checked 2026-10-10 over all source
files). **A failing patch step stops the build**; it never falls back to unpatched sources.

> The graphs in the paper were built with the `Bifrost` executable from the same build tree as
> the SARSfrost binary (`Bifrost build -k 23 …`), so graph construction and graph analysis use
> one Bifrost source version.

## Installation

```bash
git clone --recursive https://github.com/zhaoqbnu/SARSfrost
cd SARSfrost
git -C bifrost describe --tags        # expect: v1.0.6.1
mkdir build && cd build
cmake .. && make
```

If you cloned without `--recursive`:

```bash
git submodule update --init --recursive
```

The binary lands in `build/SARSfrost`; the patched Bifrost is built alongside it in
`build/bifrost-src/`.

> `MAX_KMER_SIZE` is set to 1024 in `CMakeLists.txt`. **If you build Bifrost with a
> different maximum k-mer size, change it here to match**, or the two will disagree at run
> time.

## Usage

```bash
SARSfrost -g <graph.gfa> -f <graph.bfg_colors> -r <reference.fasta> -b --decompose -o <prefix>
```

### Mandatory

| Flag | Meaning |
|---|---|
| `-g`, `--graphfile` | GFA graph produced by `Bifrost build` |

### Optional, with an argument

| Flag | Meaning |
|---|---|
| `-f`, `--colorfile` | the matching `.bfg_colors` color file |
| `-o`, `--outprefix` | prefix for result files (default `output`) |
| `-r`, `--referencegenome` | reference genome FASTA, used as a coordinate scaffold (matched to graph colors by exact path, then basename, then sample ID; if omitted or for `NonRef` bubbles, `--decompose` falls back to a major-allele backbone with `local:` coordinates) |
| `-t`, `--threads` | number of worker threads for graph loading and parallel `--decompose` (default `1`; canonical unitig sorting and deterministic `bubble_id` batching ensure `-t 1` and `-t N` produce byte-identical outputs) |
| `-u`, `--uid` | unitig detail |
| `-d`, `--u_seq_detail` | find unitig by sequence detail |
| `--max-paths` | cap on per-node DFS path enumeration in `--decompose` (default `1000`, step cap `200 × N`, `0` = unlimited; online color-consistency pruning already eliminates chimeric 0-sample paths, and `--max-paths` acts as a built-in safety guard on extremely tangled pangenomes) |

### Optional, no argument

| Flag | Meaning |
|---|---|
| `-b`, `--bubble` | find bubbles |
| `--decompose` | decompose superbubbles into simple bubbles |
| `-s`, `--bubble_seqs_detail` | also emit sequence detail inside each superbubble |
| `-l`, `--bubble_by_len` | find bubbles by length |
| `-m`, `--matrix` | output the color-similarity matrix |
| `-i`, `--info` | write a file describing the Bifrost graph |
| `-v`, `--verbose` | progress messages |

Only `-g` is strictly required, but the analysis in the paper passes `-f`, `-r`, `-b`,
`--decompose` and `-o` — see the example below.

### Output

Per input batch: `*_super_bubble.txt`, `*_bubble_graph.tsv`, `*_unitig_sample_mapping.tsv`,
`*_Unitig_Id.tsv`, `*_colors.txt`, `*_variations_sample.txt`, and `*_variations_seq.txt`
(created as an empty file because its writer is commented out in `src/CCDBG.cpp`).
`*_path2empty_records.txt` is only created if a zero-sample chimeric path occurs (normally
absent under online color-consistency DFS pruning). `--decompose` performs pairwise bubble
arm alignment in-process using prefix/suffix trimming and Gotoh affine-gap DP (falling back
to `muscle` only for rare >2,000 × 2,000 bp cores). When `-r` is omitted or a bubble's
endpoints are not on the reference (`NonRef`), `--decompose` automatically selects the
highest-support major-allele path as the local backbone and emits variants prefixed with
`local:` (e.g., `local:A42G`) so they remain distinct from reference-anchored coordinates.

## Example

The full invocation used for the published results — graph construction first, then
decomposition:

```bash
Bifrost build -k 23 -r <batch.fasta> -r <reference.fasta> -c -d -o cdbg/<base>_out23
SARSfrost -g cdbg/<base>_out23.gfa -f cdbg/<base>_out23.bfg_colors \
          -r <reference.fasta> -b --decompose -o bubblerlt/<base>_out23
```

For larger or highly recombining bacterial pangenomes (e.g., ~2 Mb chromosomes with tangled repeat bubbles), online color-consistency pruning, in-process affine-gap alignment, and the default `--max-paths 1000` safeguard run automatically with `--decompose` (adjust with e.g. `--max-paths 500`, or pass `--max-paths 0` to disable the cap).

`-r` is passed to Bifrost **twice** — once for the batch, once for the reference genome. The
reference therefore enters as one graph color and a coordinate scaffold, which is why the
method is **alignment-free but not reference-free**. The paper is explicit about this
distinction.

To try it without any real data, the analysis repository ships a synthetic cohort and a
smoke test that exercises this stage end to end:
[`testdata/`](https://github.com/zhaoqbnu/lineage-fitness/tree/main/testdata).

## Provenance of this snapshot

The published results were produced by a binary built from `src/` — CMake compiles
`src/*.cpp`, and the build and `src/CCDBG.cpp` carry matching timestamps. Development
snapshots that sat beside it in the working tree, named `CCDBG<date>.cpp` and including one
newer than the build, are **not** compiled and are **not** included here, so that what this
repository builds is what the paper used.

## Scope

Research code, not a maintained tool. The paper documents where the enumerator is and is
not reliable: substitution recall between 54% and 93% depending on cohort size, deletion
calls low-confidence throughout, and a structural blind spot for deletions above 1/3
within-lineage frequency. Read that before reusing it.

## License

BSD 2-Clause — see [`LICENSE`](LICENSE). SARSfrost derives from Bifrost, so Bifrost's
original copyright notice is retained alongside a copyright line for the modifications made
here. Bifrost is not redistributed by this repository.

## Citation

Please cite the paper, this repository with the commit hash of the version you used
(`git rev-parse HEAD`; the paper states the commit it was run from), and Bifrost:

> [PAPER CITATION]

> Zhao Q. SARSfrost. https://github.com/zhaoqbnu/SARSfrost, commit `<hash>`.

> Holley G, Melsted P. Bifrost: highly parallel construction and indexing of colored and
> compacted de Bruijn graphs. *Genome Biology* 2020;21:249. doi:10.1186/s13059-020-02135-8
