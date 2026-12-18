from pathlib import Path
import time
import urllib.error
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
IDS_FILE = ROOT / "data" / "pdb_ids.txt"
OUT_DIR = ROOT / "data" / "structures"

URLS = {
    "pdb": "https://files.rcsb.org/download/{pdb_id}.pdb",
    "cif": "https://files.rcsb.org/download/{pdb_id}.cif",
}


def download(pdb_id: str, ext: str) -> str:
    dest = OUT_DIR / f"{pdb_id}.{ext}"
    if dest.exists() and dest.stat().st_size > 0:
        return "cached"

    url = URLS[ext].format(pdb_id=pdb_id)
    req = urllib.request.Request(url, headers={"User-Agent": "pdb-mmcif-bench/0.1"})
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            dest.write_bytes(resp.read())
        return "downloaded"
    except urllib.error.HTTPError as exc:
        return f"http_{exc.code}"
    except Exception as exc:
        return f"err_{type(exc).__name__}"


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    pdb_ids = [
        line.strip().upper()
        for line in IDS_FILE.read_text(encoding="utf-8-sig").splitlines()
        if line.strip() and not line.strip().startswith("#")
    ]

    for pdb_id in pdb_ids:
        pdb_status = download(pdb_id, "pdb")
        cif_status = download(pdb_id, "cif")
        print(f"{pdb_id}: pdb={pdb_status}, cif={cif_status}")
        time.sleep(0.2)


if __name__ == "__main__":
    main()