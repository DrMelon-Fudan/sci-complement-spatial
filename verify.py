"""Compare the outputs of run_analysis.sh with the archived R12 results."""
from pathlib import Path
from hashlib import sha256
import argparse
import csv
import sys

def rows(path):
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))

def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--code", type=Path, default=Path("code"))
    cli.add_argument("--dataset", type=Path, default=Path("dataset"))
    args = cli.parse_args()
    code, dataset = args.code, args.dataset
    failures = []
    tables = rows(dataset / "Inventory.tsv")
    paths = rows(dataset / "Source_paths.tsv")
    sources = rows(dataset / "Tables/S12_Figure_sources.tsv")
    if (len(tables), len(paths), len(sources)) != (243, 240, 56):
        sys.exit("Unexpected inventory sizes. Use the v1.2.0 archives together.")
    for row in tables:
        path = dataset / "Tables" / row["file"]
        if not path.is_file() or len(path.read_bytes().splitlines()) - 1 != int(row["rows_excluding_header"]):
            failures.append(f"Inventory mismatch at {path}")
    for row in paths:
        path = code / row["path_in_code_workflow"]
        expected = dataset / row["table"]
        if not path.is_file() or sha256(path.read_bytes()).digest() != sha256(expected.read_bytes()).digest():
            failures.append(f"Byte mismatch or missing file at {path}")
    for row in sources:
        src = code / row["source_from_project_root"]
        if not src.is_file() or sha256(src.read_bytes()).hexdigest() != row["sha256"] or len(src.read_bytes().splitlines()) - 1 != int(row["rows"]):
            failures.append(f"Unexpected figure source at {src}")
    ids = [str(i) for i in range(1, 7)] + [f"S{i}" for i in range(1, 9)]
    if {r["figure"] for r in sources} != set(ids):
        failures.append("Figure source coverage differs from the expected 14 figures")
    for key in ids:
        path = code / "paper" / ("Supplement" if key.startswith("S") else "Main") / f"Figure_{key}.pdf"
        if not path.is_file() or not path.read_bytes().startswith(b"%PDF-"):
            failures.append(f"Missing PDF or invalid header at {path}")
    legacy = rows(dataset / "Archive_figure_sources.tsv")
    assert len(legacy) == 197 and len(rows(dataset / "Figure_crosswalk.tsv")) == 54
    for row in legacy:
        src = code / row["source_from_project_root"]
        if not src.is_file() or len(src.read_bytes().splitlines()) - 1 != int(row["rows"]):
            failures.append(f"Unexpected archive figure source at {src}")
        if not (code / "figures" / ("Figure_" + row["figure"] + ".pdf")).is_file():
            failures.append("Missing archive diagnostic " + row["figure"])
    if failures:
        sys.exit("\n".join(failures))
    print("Verified 243 inventory entries, 240 byte-identical mapped tables, 56 source rows and 14 PDF headers.")

if __name__ == "__main__":
    main()
