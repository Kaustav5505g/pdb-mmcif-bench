import csv
import gc
import json
import platform
import time
import tracemalloc
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, TypeVar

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


def measure(operation: Callable[[], T]) -> tuple[T | None, float, int, str | None]:
    gc.collect()
    tracemalloc.start()
    started = time.perf_counter()
    try:
        result = operation()
        wall_clock_seconds = time.perf_counter() - started
        _, peak_memory_bytes = tracemalloc.get_traced_memory()
        return result, wall_clock_seconds, peak_memory_bytes, None
    except Exception as exc:
        wall_clock_seconds = time.perf_counter() - started
        _, peak_memory_bytes = tracemalloc.get_traced_memory()
        return None, wall_clock_seconds, peak_memory_bytes, f"{type(exc).__name__}: {exc}"
    finally:
        tracemalloc.stop()


def _extract_model_zero_stats(structure: Any) -> dict[str, Any]:
    model_ids = [str(model.id) for model in structure]
    if 0 not in structure:
        return {
            "has_model_0": False,
            "model_ids": model_ids,
            "atom_count": 0,
            "residue_count": 0,
            "chain_ids": [],
        }
    model0 = structure[0]
    chains = list(model0.get_chains())
    residues = [res for chain in chains for res in chain.get_residues()]
    atoms = sum(1 for res in residues for _ in res.get_unpacked_list())
    return {
        "has_model_0": True,
        "model_ids": model_ids,
        "atom_count": atoms,
        "residue_count": len(residues),
        "chain_ids": [str(chain.id) for chain in chains],
    }


def parse_structure(pdb_id: str, path: Path, parser_type: type) -> dict[str, Any]:
    structure, wall_clock_seconds, peak_memory_bytes, error = measure(
        lambda: parser_type(QUIET=True).get_structure(pdb_id, str(path))
    )
    if error is not None or structure is None:
        return {
            "ok": False,
            "error": error or "Unknown parse failure",
            "wall_clock_seconds": wall_clock_seconds,
            "peak_memory_bytes": peak_memory_bytes,
            "has_model_0": False,
            "model_ids": [],
            "atom_count": None,
            "residue_count": None,
            "chain_ids": [],
        }
    stats = _extract_model_zero_stats(structure)
    del structure
    return {
        "ok": True,
        "error": None,
        "wall_clock_seconds": wall_clock_seconds,
        "peak_memory_bytes": peak_memory_bytes,
        **stats,
    }


def _normalize_mol_type(value: Any) -> str:
    if value is None:
        return ""
    return str(value).strip().lower()


def parse_sequences(path: Path, seqio_format: str) -> dict[str, Any]:
    records, wall_clock_seconds, peak_memory_bytes, error = measure(
        lambda: list(SeqIO.parse(str(path), seqio_format))
    )
    if error is not None or records is None:
        return {
            "ok": False,
            "error": error or "Unknown SeqIO failure",
            "wall_clock_seconds": wall_clock_seconds,
            "peak_memory_bytes": peak_memory_bytes,
            "records": [],
        }
    serialized = [
        {
            "record_id": record.id,
            "chain_id": str(record.annotations.get("chain", "")),
            "sequence_length": len(record.seq),
            "molecule_type": record.annotations.get("molecule_type"),
        }
        for record in records
    ]
    del records
    return {
        "ok": True,
        "error": None,
        "wall_clock_seconds": wall_clock_seconds,
        "peak_memory_bytes": peak_memory_bytes,
        "records": serialized,
    }


def _mol_type_by_chain(seq_metrics: dict[str, Any]) -> dict[str, set[str]]:
    by_chain: dict[str, set[str]] = {}
    for rec in seq_metrics.get("records", []):
        chain = rec.get("chain_id") or rec.get("record_id") or ""
        mol = _normalize_mol_type(rec.get("molecule_type"))
        by_chain.setdefault(chain, set()).add(mol)
    return by_chain


def benchmark_structure(pdb_id: str) -> dict[str, Any]:
    paths = {
        format_name: STRUCTURES_DIR / f"{pdb_id}{extension}"
        for format_name, (extension, _) in FORMATS.items()
    }
    missing = [str(p) for p in paths.values() if not p.is_file()]
    if missing:
        return {
            "pdb_id": pdb_id,
            "missing_files": missing,
            "pdb_parser": {"ok": False, "error": f"Missing files: {', '.join(missing)}"},
            "mmcif_parser": {"ok": False, "error": f"Missing files: {', '.join(missing)}"},
            "seqio": {
                k: {"ok": False, "error": f"Missing files: {', '.join(missing)}", "records": []}
                for k in FORMATS
            },
            "atom_counts_match": False,
            "residue_counts_match": False,
            "chain_ids_match": False,
            "mol_type_match": False,
        }

    pdb_metrics = parse_structure(pdb_id, paths["pdb"], PDBParser)
    mmcif_metrics = parse_structure(pdb_id, paths["mmcif"], MMCIFParser)
    seqio_metrics = {
        format_name: parse_sequences(paths[format_name], seqio_format)
        for format_name, (_, seqio_format) in FORMATS.items()
    }

    parsers_ok = pdb_metrics["ok"] and mmcif_metrics["ok"]
    pdb_mol = _mol_type_by_chain(seqio_metrics["pdb"])
    cif_mol = _mol_type_by_chain(seqio_metrics["mmcif"])

    return {
        "pdb_id": pdb_id,
        "missing_files": [],
        "pdb_parser": pdb_metrics,
        "mmcif_parser": mmcif_metrics,
        "seqio": seqio_metrics,
        "atom_counts_match": parsers_ok
        and (pdb_metrics["atom_count"] == mmcif_metrics["atom_count"]),
        "residue_counts_match": parsers_ok
        and (pdb_metrics["residue_count"] == mmcif_metrics["residue_count"]),
        "chain_ids_match": parsers_ok
        and (sorted(pdb_metrics["chain_ids"]) == sorted(mmcif_metrics["chain_ids"])),
        "mol_type_match": seqio_metrics["pdb"]["ok"]
        and seqio_metrics["mmcif"]["ok"]
        and (pdb_mol == cif_mol),
    }


def csv_row(result: dict[str, Any]) -> dict[str, Any]:
    row: dict[str, Any] = {"pdb_id": result["pdb_id"]}
    for parser_name in ("pdb_parser", "mmcif_parser"):
        metrics = result[parser_name]
        for key, value in metrics.items():
            row[f"{parser_name}_{key}"] = (
                json.dumps(value) if isinstance(value, (list, dict)) else value
            )
    for format_name, metrics in result["seqio"].items():
        for key in ("ok", "error", "wall_clock_seconds", "peak_memory_bytes"):
            row[f"seqio_{format_name}_{key}"] = metrics.get(key)
        row[f"seqio_{format_name}_records"] = json.dumps(metrics.get("records", []))
    row.update(
        {
            key: result[key]
            for key in (
                "atom_counts_match",
                "residue_counts_match",
                "chain_ids_match",
                "mol_type_match",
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
    fieldnames = list(csv_rows[0].keys()) if csv_rows else ["pdb_id"]
    with csv_path.open("w", newline="", encoding="utf-8") as csv_file:
        writer = csv.DictWriter(csv_file, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(csv_rows)

    summary = {
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "python_version": platform.python_version(),
        "biopython_version": Bio.__version__,
        "structure_count": len(results),
        "all_counts_match": all(
            r["atom_counts_match"]
            and r["residue_counts_match"]
            and r["chain_ids_match"]
            and r["mol_type_match"]
            for r in results
        ),
        "structures": results,
    }
    json_path = RESULTS_DIR / "bench_summary.json"
    json_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {csv_path} and {json_path}")
    print(
        f"Parsed {len(results)} structures; "
        f"all parity checks match: {summary['all_counts_match']}"
    )


if __name__ == "__main__":
    main()