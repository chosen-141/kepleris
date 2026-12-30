"""Collect publication IDs for a conservative prior-occurrence cross-check."""

import re
import subprocess

import pandas as pd

from acquire import ROOT, digest, fetch, targets

sources = ["1901.01974", "1607.08237", "2608.23425", "2604.09254"]


def run():
    rows = []
    hits = []
    for code in sources:
        u = "https://arxiv.org/pdf/" + code
        f = ROOT / (code + ".pdf")
        if fetch((f, u)) and f.read_bytes().startswith(b"%PDF"):
            txt = subprocess.check_output(["pdftotext", "-layout", str(f), "-"]).decode(
                errors="replace"
            )
            (ROOT / (code + ".txt")).write_text(txt)
            print(code, txt[:95])
            ids = set(
                int(s) for s in re.findall(r"(?<![0-9.])(?:[0-9]{7,8})(?![0-9])", txt)
            )
            rows.append([code, u, digest(f), len(ids)])
            hosts = targets()
            for k in sorted(ids.intersection(hosts.kepid)):
                hits.append([k, code])
    pd.DataFrame(rows, columns=["reference", "url", "sha256", "strings"]).to_csv(
        "papers.csv", index=False
    )
    pd.DataFrame(hits, columns=["kic", "reference"]).to_csv("mentions.csv", index=False)


if __name__ == "__main__":
    run()
