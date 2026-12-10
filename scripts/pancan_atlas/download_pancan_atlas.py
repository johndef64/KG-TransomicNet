"""
download_pancan_atlas.py
========================
Download the TCGA PanCanAtlas omic matrices that form the *PanCanAtlas view*
(view P) of the quantitative layer, next to the per-study GDC view built by
scripts/download_omics.py.

View P is an addition: it does not touch any GDC file or collection. Its raw
inputs are the four Xena matrices of the PanCanAtlas release (2018):

  expression  EB++ batch-adjusted RNA-seq (IlluminaHiSeq RNASeqV2), gene-level
  mirna       EB-adjusted miRNA-seq, mature miRNAs
  cnv         GISTIC2 gene-level copy number (all_data_by_genes)
  clinical    iCluster k=28 tumour-sample assignments (subtype labels)

Files are stored in data/omics/PANCAN-ATLAS/ as <key>.tsv.gz, together with
a manifest (manifest.json) that records URL, size and SHA-256 of each file.

Every file is checked against the SHA-256 of the exact file the view was built
from, so a silently changed upstream dataset is caught here. The script exits
with status 1 if a file cannot be obtained or does not match. Files come from
the stable Xena hub hostnames (pancanatlas.xenahubs.net, tcga.xenahubs.net);
the direct S3 bucket URLs used up to v1.1.2 are no longer public (HTTP 403).

Usage
-----
    # Download all four files
    python scripts/pancan_atlas/download_pancan_atlas.py

    # Only some of them
    python scripts/pancan_atlas/download_pancan_atlas.py --keys expression,clinical

    # Reuse a copy already on disk (same file names), then write the manifest
    python scripts/pancan_atlas/download_pancan_atlas.py --from-dir D:/path/to/tcga_pancan
"""

import argparse
import hashlib
import json
import shutil
import sys
from datetime import datetime, timezone
from pathlib import Path

import requests

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parents[1]
DEFAULT_OUT = PROJECT_ROOT / "data" / "omics" / "PANCAN-ATLAS"

PANCAN_ATLAS_HUB = "https://pancanatlas.xenahubs.net/download/"
TCGA_XENA_HUB = "https://tcga.xenahubs.net/download/"

SOURCE_RELEASE = "PanCanAtlas 2018"

# key -> (hub, Xena file name). The key is also the local file stem.
PANCAN_ATLAS_FILES = {
    "expression": (PANCAN_ATLAS_HUB, "EB%2B%2BAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz"),
    "mirna":      (PANCAN_ATLAS_HUB, "pancanMiRs_EBadjOnProtocolPlatformWithoutRepsWithUnCorrectMiRs_08_04_16.xena.gz"),
    "cnv":        (TCGA_XENA_HUB,    "TCGA.PANCAN.sampleMap%2FGistic2_CopyNumber_Gistic2_all_data_by_genes.gz"),
    "clinical":   (PANCAN_ATLAS_HUB, "TCGA_PanCan33_iCluster_k28_tumor.gz"),
}

# key -> (SHA-256, size in bytes) of the files the view was built from
# (verified identical to the hubs on 2026-12-10).
EXPECTED = {
    "expression": ("a00532ec86af8c07630c618f10f6277f09c484d0a9c17db5901edf95c7714b38", 331000731),
    "mirna":      ("9708a1d64be61267373077df5bfcb350757e4cd4291fafe04b97a2b4e8fc45c6", 10944889),
    "cnv":        ("9f98810361c9d0e262c79da256ab5b663b0530f890348200b9ce0ed40dd9b1b6", 468113188),
    "clinical":   ("b7cf2f31f23ca786623f58ab4bbacdd2c490f6de65e1dea07f209519a22553a8", 31993),
}


def _sha256(path: Path, chunk: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def _download(url: str, dest: Path) -> None:
    tmp = dest.with_suffix(dest.suffix + ".part")
    with requests.get(url, stream=True, timeout=60) as r:
        r.raise_for_status()
        with open(tmp, "wb") as fh:
            for block in r.iter_content(chunk_size=1 << 20):
                fh.write(block)
    tmp.replace(dest)


def fetch(out_dir: Path, keys=None, from_dir: Path = None) -> list:
    """Fetch the files, verify them and write the manifest. Returns the failed keys."""
    out_dir.mkdir(parents=True, exist_ok=True)
    manifest = {"source_release": SOURCE_RELEASE, "files": {}}
    failed = []
    for key, (hub, fname) in PANCAN_ATLAS_FILES.items():
        if keys and key not in keys:
            continue
        url = hub + fname
        dest = out_dir / f"{key}.tsv.gz"
        if dest.exists():
            print(f"[{key}] already present: {dest}")
        elif from_dir is not None and (from_dir / dest.name).exists():
            print(f"[{key}] copying from {from_dir / dest.name}")
            shutil.copy2(from_dir / dest.name, dest)
        else:
            print(f"[{key}] downloading {url}")
            try:
                _download(url, dest)
            except requests.exceptions.RequestException as e:
                print(f"[{key}] FAILED: {e}")
                failed.append(key)
                continue
        digest = _sha256(dest)
        manifest["files"][key] = {
            "url": url,
            "local_file": dest.name,
            "size_bytes": dest.stat().st_size,
            "sha256": digest,
        }
        expected_sha, expected_size = EXPECTED[key]
        if digest == expected_sha:
            print(f"[{key}] {dest.stat().st_size:,} bytes, SHA-256 verified")
        else:
            print(f"[{key}] MISMATCH: {dest.stat().st_size:,} bytes (expected {expected_size:,}), "
                  f"SHA-256 {digest} differs from the expected {expected_sha}")
            failed.append(key)
    manifest["written_at"] = datetime.now(timezone.utc).isoformat(timespec="seconds")

    manifest_path = out_dir / "manifest.json"
    if manifest_path.exists():
        old = json.loads(manifest_path.read_text(encoding="utf-8"))
        old.get("files", {}).update(manifest["files"])
        manifest["files"] = old["files"]
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"Manifest -> {manifest_path}")
    return failed


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", type=Path, default=DEFAULT_OUT, help="Output directory")
    p.add_argument("--keys", default=None,
                   help=f"Comma-separated subset of {','.join(PANCAN_ATLAS_FILES)}")
    p.add_argument("--from-dir", type=Path, default=None,
                   help="Directory holding <key>.tsv.gz copies to reuse instead of downloading")
    return p.parse_args()


def main():
    args = parse_args()
    keys = args.keys.split(",") if args.keys else None
    failed = fetch(args.out, keys, args.from_dir)
    if failed:
        print(f"[FAIL] missing or not matching: {', '.join(failed)}")
        sys.exit(1)
    print("[OK] all requested files present and verified")


if __name__ == "__main__":
    main()
