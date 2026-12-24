"""Run from research/stamps with an empty, dedicated cache or resume a previous download."""

import argparse, os, subprocess, sys, hashlib
import pandas as pd
from pathlib import Path
from download import root, stamp


def call(script, *args):
    print(f">>> {script}", *args, flush=True)
    subprocess.run([sys.executable, script, *map(str, args)], check=True)


def acquire():
    root.mkdir(exist_ok=True)
    T = pd.read_csv("tiles.csv")
    for q, sub in T.groupby("q"):
        call("download.py", q, *sub.tile)
        found = set(root.glob("kplr*-" + stamp[q] + "*.gz"))
        for r in sub.itertuples():
            p = root / f"kplr{r.tile}-{stamp[q]}_lpd-targ.fits.gz"
            with p.open("rb") as f:
                if hashlib.file_digest(f, "sha256").hexdigest() != r.sha256:
                    raise ValueError(f"Changed archive product {p}")
            found.remove(p)
        if found:
            raise ValueError("Use a dedicated cache without extra tiles")
        call("extract.py", q)
    call("surveys.py", "gaia", "B/vsx/vsx")
    for name in ["6791gaia", "6819gaia", "6791vsx", "6819vsx"]:
        if not (root / name).exists():
            raise ValueError("Retry missing survey " + name)
    import context

    context.fetch_aux(initial=True)


def recover():
    for script in [
        "localize",
        "preselect",
        "dips",
        "literature",
        "astrometry",
        "addgaia",
        "iris",
        "timing",
        "ephemeris",
        "validation",
        "direct",
        "injection",
    ]:
        call(script + ".py")
    call("literature6819/crossmatch.py")
    call("priority/audit.py", root / "priority", "--fetch")
    call("priority/hst.py", root / "priority")


def imaging():
    for script in [
        "imaging",
        "sdss",
        "forced",
        "stacks",
        "psphot",
        "independent",
        "placebo",
    ]:
        call(script + ".py")


def publish():
    for script in ["context", "inventory", "figures"]:
        call(script + ".py")


if __name__ == "__main__":
    os.chdir(Path(__file__).resolve().parent)
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "stage", choices=["acquire", "recover", "imaging", "boxes", "export", "all"]
    )
    args = parser.parse_args()
    if args.stage in ["acquire", "all"]:
        acquire()
    if args.stage in ["recover", "all"]:
        recover()
    if args.stage in ["imaging", "all"]:
        imaging()
    if args.stage in ["boxes", "all"]:
        for step in ("residuals", "dipfit", "binary_check", "modulation"):
            call(step + ".py")
        work = root / "transit_pixel"
        work.mkdir(exist_ok=True)
        for step in ("locate", "joint", "profile", "figure"):
            call("transit_pixel/" + step + ".py", work)
        call("transit_pixel/check.py")
        call("seasons.py")
        call("transit_lit/audit.py", root / "transit_lit", "--fetch")
    if args.stage in ["export", "all"]:
        publish()
