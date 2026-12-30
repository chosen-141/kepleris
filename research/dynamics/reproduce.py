"""Rebuild into a separate directory under DYNAMICS. Does not modify the archived analysis."""

import argparse
import csv
import hashlib
import os
import subprocess
import sys

from obtain import ROOT, D, retrieve

GROUPS = {
    "pairing": "free_search sampling differential transfer replications candidate1739 quarter_controls compress_clock aberration geometry",
    "gravity": "sample waveform population experiments",
    "light": "sample waveform individual calibration diagnostics quality phase_search mutual additional extra_vet beat",
}


def receipts(files):
    for fname in files:
        with (ROOT / fname).open() as f:
            for x in csv.DictReader(f):
                if x["sha256"]:
                    yield x


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--fetch",
        action="store_true",
        help="Retrieve missing inputs from the published manifests",
    )
    p.add_argument("--group", choices=[*GROUPS, "all"], default="all")
    p.add_argument(
        "--strict",
        action="store_true",
        help="Require byte-identical source files, including VizieR service headers",
    )
    args = p.parse_args()
    work = D.resolve() / "rebuilt"
    work.mkdir(exist_ok=True, parents=True)
    files = ["sources.csv", "products.csv", "clock_sources.csv", "literature.csv"]
    refs = list(receipts(files))
    if args.fetch:
        retrieve({r["file"]: r["url"] for r in refs})
    missing = [r["file"] for r in refs if not (D / r["file"]).is_file()]
    if missing:
        raise FileNotFoundError(
            f"Missing {len(missing)} inputs including {missing[0]}. Use --fetch to obtain public files."
        )
    with (work / "hashes.csv").open("w", newline="") as f:
        out = csv.writer(f)
        out.writerow(["file", "retrieved_hash", "recorded_hash"])
        for r in refs:
            name = r["file"]
            sig = hashlib.sha256((D / name).read_bytes()).hexdigest()
            out.writerow([name, sig, r["sha256"]])
            if sig != r["sha256"]:
                if args.strict:
                    raise ValueError("Changed input: " + name)
                print("Input differs from archived bytes:", name, flush=True)
    (work / "products.csv").write_bytes((ROOT / "products.csv").read_bytes())
    names = [args.group] if args.group != "all" else list(GROUPS)
    scripts = ["clock_basis"] if "pairing" in names else []
    scripts.extend(dict.fromkeys(s for group in names for s in GROUPS[group].split()))
    if args.group == "all":
        scripts.append("figures")
    env = os.environ.copy()
    env.update(
        DYNAMICS=str(D.resolve()),
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        MPLBACKEND="Agg",
    )
    for name in scripts:
        print("Rebuilding", name, flush=True)
        with (work / (name + ".log")).open("w") as log:
            subprocess.run(
                [sys.executable, str(ROOT / (name + ".py"))],
                cwd=work,
                env=env,
                check=True,
                stdout=log,
            )
    print("Derived products:", work)


if __name__ == "__main__":
    main()
