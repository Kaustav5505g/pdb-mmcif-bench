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
- The latest run writes `results/bench_summary.csv` and `results/bench_summary.json`; SeqIO uses the `pdb-atom` format for PDB and `cif-atom` for mmCIF.
- For 1AOI, SeqIO returns protein chains A-H but omits DNA chains I-J, so `mol_type_match` does not verify full chain coverage.

**Status:** v0.1 baseline and edge-case structures have been run.
