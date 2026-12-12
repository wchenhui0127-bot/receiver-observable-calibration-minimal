"""Recompute the published table rows and check the two empirical identities."""
import argparse
import csv
import hashlib
from pathlib import Path
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent


def verify(all_files=False):
    with (ROOT / "CHECKSUMS.csv").open(encoding="utf-8", newline="") as stream:
        records = list(csv.DictReader(stream))
    if not records or len({row["path"] for row in records}) != len(records):
        raise ValueError("Empty file inventory or duplicate path")
    count = 0
    for row in records:
        rel = row["path"]
        if not all_files and not rel.startswith(("data/", "expected/", "calculation/")):
            continue
        path = (ROOT / rel).resolve()
        if not path.is_relative_to(ROOT) or not path.is_file():
            raise ValueError(f"Missing or invalid file: {rel}")
        data = path.read_bytes().replace(b"\r\n", b"\n")
        if hashlib.sha256(data).hexdigest() != row["lf_sha256"]:
            raise ValueError(f"Content differs from release: {rel}")
        count += 1
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "outputs",
                        help="New directory for results (default: outputs next to the script)")
    parser.add_argument("--verify-only", action="store_true",
                        help="Check the entire release inventory using the standard library")
    args = parser.parse_args()
    if args.verify_only:
        print(f"Verified {verify(True)} release files. CHECKSUMS.csv excludes itself.")
        return
    print(f"Verified {verify()} calculation and reference files.")
    import pandas as pd
    from calculation.identities import p2, p3
    from calculation.tables import compare_csv, render_main, tables

    data = ROOT / "data"
    expected = ROOT / "expected"
    destination = args.out.resolve()
    if destination.exists():
        parser.error("Output directory already exists. Select a new path with --out.")
    if any(destination.is_relative_to(ROOT / name) for name in ("data", "expected", "calculation")):
        parser.error("Use an output path outside the reference files.")
    one, two, verification, details = [], [], [], {}
    for rot, n_sites in (("A", 4), ("B", 6)):
        cells = pd.read_csv(data / rot / "frontier_cells.csv")
        keys = ["intersection", "seed", "profile", "policy"]
        if (len(cells) != n_sites * 5 * 6 * 3 or cells.duplicated(keys).any()
                or cells.intersection.nunique() != n_sites or set(cells.seed) != set(range(41, 46))
                or not cells.scale.eq(1).all()):
            raise ValueError(f"Incomplete matched-budget panel in rotation {rot}")
        first, second = tables(rot, data)
        one.extend(first)
        two.extend(second)
        radius = p2(pd.read_csv(data / rot / "p2_masses.csv"))
        coverage = p3(cells)
        if len(radius) != 60 or coverage.policy.nunique() != 2:
            raise ValueError(f"Unexpected identity count in rotation {rot}")
        for ident, result, cases, unit, err in [
            ("P2", radius, len(radius), "m", radius.error_m.max()),
            ("P3", coverage, coverage.policy.nunique(), "coverage fraction", coverage.error.max()),
        ]:
            verification.append(dict(rotation=rot, identity=ident, cases=cases, unit=unit,
                                     max_abs_residual=float(err)))
            details[f"{rot}_{ident}.csv"] = result
    one, two = pd.DataFrame(one), pd.DataFrame(two)
    rendered = render_main(one, two)
    summary = []
    for label, frame, key, n, body in zip(("I", "II"), (one, two), ("policy", "contrast"),
                                          (6, 4), rendered):
        error = compare_csv(frame, expected / f"Table_{label}.csv", ["rotation", key])
        if len(frame) != n or body != (expected / f"Table_{label}.tex").read_text(
                encoding="utf-8-sig").rstrip("\n"):
            raise ValueError(f"Printed Table {label} differs")
        summary.append(dict(table=label, rows=n, max_abs_difference=error, printed_rows_match=True))
    destination.mkdir(parents=True)
    for label, frame, body in zip(("I", "II"), (one, two), rendered):
        frame.to_csv(destination / f"Table_{label}.csv", index=False)
        (destination / f"Table_{label}.tex").write_text(body + "\n", encoding="utf-8", newline="\n")
    for name, frame in details.items():
        frame.to_csv(destination / name, index=False)
    pd.DataFrame(verification).to_csv(destination / "identity_checks.csv", index=False)
    pd.DataFrame(summary).to_csv(destination / "table_checks.csv", index=False)
    print("Worst replay coverage (%)")
    display = one.assign(percent=(one.worst_coverage * 100).round(1))
    print(display.pivot(index="rotation", columns="policy", values="percent").reindex(
        columns=["Pooled", "Count only", "Count and age"]).to_string())
    print(pd.DataFrame(verification).to_string(index=False))
    print(f"PASS: 6 Table I rows, 4 Table II rows, 120 P2 identities, 4 P3 identities.\n{destination}")


if __name__ == "__main__":
    main()
