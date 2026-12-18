# pdb-mmcif-bench v0.1

Benchmarking harness comparing Biopython's `PDBParser`, `MMCIFParser`, and `SeqIO` by wall-clock parse time, peak memory, chain IDs, sequence lengths, and `molecule_type`.

## Setup

```powershell
python -m venv .venv
.venv\Scripts\Activate.ps1
python -m pip install biopython
```

## Usage

1. List structure IDs in `data/pdb_ids.txt`.
2. Fetch structures with `python scripts/fetch_structures.py`.
3. Run the benchmark with `python benchmarks/run_bench.py`.

## Layout

- `data/structures/`: downloaded structures; gitignored.
- `results/*.csv` and `results/*.json`: benchmark outputs; gitignored.

**Status:** v0.1 scaffolding and baseline runner are in place; larger ID sets and edge-case diffs are next.
