import csv
import json
import platform
import time
import tracemalloc
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable, TypeVar

import Bio
from Bio import SeqIO
from Bio.PDB import MMCIFParser, PDBParser

ROOT = Path(__file__).resolve().parents[1]
IDS_FILE = ROOT / "data" / "pdb_ids.txt"
STRUCTURES_DIR = ROOT / "data" / "structures"
RESULTS_DIR = ROOT / "results"
FORMATS = {
    "pdb": (".pdb", "pdb-atom"),
    "mmcif": (".cif", "cif-atom"),
}
T = TypeVar("T")


def measure(operation: Callable[[], T]) -> tuple[T, float, int]:
    tracemalloc.start()
    started = time.perf_counter()
    try:
        result = operation()
        wall_clock_seconds = time.perf_counter() - started
        _, peak_memory_bytes = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    return result, wall_clock_seconds, peak_memory_bytes


def parse_structure(pdb_id: str, path: Path, parser_type: type) -> dict:
    structure, wall_clock_seconds, peak_memory_bytes = measure(
        lambda: parser_type(QUIET=True).get_structure(pdb_id, str(path))
    )
    return {
        "wall_clock_seconds": wall_clock_seconds,
        "peak_memory_bytes": peak_memory_bytes,
        "atom_count": sum(1 for _ in structure.get_atoms()),
        "residue_count": sum(1 for _ in structure.get_residues()),
        "chain_ids": [str(chain.id) for chain in structure.get_chains()],
    }


def parse_sequences(path: Path, seqio_format: str) -> dict:
    records, wall_clock_seconds, peak_memory_bytes = measure(
        lambda: list(SeqIO.parse(str(path), seqio_format))
    )
    return {
        "wall_clock_seconds": wall_clock_seconds,
        "peak_memory_bytes": peak_memory_bytes,
        "records": [
            {
                "record_id": record.id,
                "chain_id": record.annotations.get("chain"),
                "sequence_length": len(record.seq),
                "molecule_type": record.annotations.get("molecule_type"),
            }
            for record in records
        ],
    }


def benchmark_structure(pdb_id: str) -> dict:
    paths = {
        format_name: STRUCTURES_DIR / f"{pdb_id}{extension}"
        for format_name, (extension, _) in FORMATS.items()
    }
    for path in paths.values():
        if not path.is_file():
            raise FileNotFoundError(f"Missing structure file: {path}")

    pdb_metrics = parse_structure(pdb_id, paths["pdb"], PDBParser)
    mmcif_metrics = parse_structure(pdb_id, paths["mmcif"], MMCIFParser)
    seqio_metrics = {
        format_name: parse_sequences(paths[format_name], seqio_format)
        for format_name, (_, seqio_format) in FORMATS.items()
    }
    return {
        "pdb_id": pdb_id,
        "pdb_parser": pdb_metrics,
        "mmcif_parser": mmcif_metrics,
        "seqio": seqio_metrics,
        "atom_counts_match": pdb_metrics["atom_count"]
        == mmcif_metrics["atom_count"],
        "residue_counts_match": pdb_metrics["residue_count"]
        == mmcif_metrics["residue_count"],
        "chain_ids_match": sorted(pdb_metrics["chain_ids"])
        == sorted(mmcif_metrics["chain_ids"]),
    }


def csv_row(result: dict) -> dict:
    row = {"pdb_id": result["pdb_id"]}
    for parser_name in ("pdb_parser", "mmcif_parser"):
        metrics = result[parser_name]
        for key, value in metrics.items():
            row[f"{parser_name}_{key}"] = (
                json.dumps(value) if isinstance(value, list) else value
            )
    for format_name, metrics in result["seqio"].items():
        row[f"seqio_{format_name}_wall_clock_seconds"] = metrics[
            "wall_clock_seconds"
        ]
        row[f"seqio_{format_name}_peak_memory_bytes"] = metrics[
            "peak_memory_bytes"
        ]
        row[f"seqio_{format_name}_records"] = json.dumps(metrics["records"])
    row.update(
        {
            key: result[key]
            for key in (
                "atom_counts_match",
                "residue_counts_match",
                "chain_ids_match",
            )
        }
    )
    return row


def main() -> None:
    pdb_ids = [
        line.strip().upper()
        for line in IDS_FILE.read_text(encoding="utf-8-sig").splitlines()
        if line.strip() and not line.strip().startswith("#")
    ]
    results = [benchmark_structure(pdb_id) for pdb_id in pdb_ids]

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    csv_path = RESULTS_DIR / "bench_summary.csv"
    csv_rows = [csv_row(result) for result in results]
    with csv_path.open("w", newline="", encoding="utf-8") as csv_file:
        writer = csv.DictWriter(csv_file, fieldnames=list(csv_rows[0]))
        writer.writeheader()
        writer.writerows(csv_rows)

    summary = {
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "python_version": platform.python_version(),
        "biopython_version": Bio.__version__,
        "structure_count": len(results),
        "all_counts_match": all(
            result["atom_counts_match"]
            and result["residue_counts_match"]
            and result["chain_ids_match"]
            for result in results
        ),
        "structures": results,
    }
    json_path = RESULTS_DIR / "bench_summary.json"
    json_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {csv_path} and {json_path}")
    print(
        f"Parsed {len(results)} structures; "
        f"atom/residue counts and chain IDs match: {summary['all_counts_match']}"
    )


if __name__ == "__main__":
    main()
