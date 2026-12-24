"""Cross-match the actual tables of Sanjayan et al. 2023, not just a variable-star index."""

import re, subprocess, requests
from localize import *


def paper():
    if not (root / "lit6791.pdf").exists():
        r = requests.get("https://arxiv.org/pdf/2303.07422v1", timeout=65)
        r.raise_for_status()
        (root / "lit6791.pdf").write_bytes(r.content)
    subprocess.run(
        ["pdftotext", "-layout", root / "lit6791.pdf", root / "paper1"], check=True
    )
    table = 0
    stars = []
    for line in (root / "paper1").read_text().splitlines():
        if m := re.search(r"^\s*Table (\d):", line):
            table = int(m[1])
        if m := re.search(
            r"^\s*(205\d{16})\s+(\d{7}|–)\s+(?:[0-9LSX,]+\s+)?(\d+\.\d+)", line
        ):
            stars.append(
                [table, m[1], m[2], np.nan if table in (2, 6) else float(m[3])]
            )
    return pd.DataFrame(stars, columns=["table", "source_id", "kic", "period"])


def xmatch():
    A = paper()
    g = gaia("6791")
    V = A.merge(g, on="source_id")
    print(len(A), len(V))
    S = pd.read_csv(root / "6791freeze.csv", dtype={"source_id": str})
    rows = []
    for p in S.itertuples():
        d = np.linalg.norm(
            coords(V.ra, V.dec, "6791") - coords(p.ra, p.dec, "6791"), axis=1
        )
        k = np.argmin(d)
        row = V.iloc[k]
        n = p.f * row.period
        rows.append(
            dict(
                label=p.label,
                gaia_nearest=p.source_id,
                G=p.phot_g_mean_mag,
                closest=p.g_arcsec,
                paper_gaia=row.source_id,
                kic=row.kic,
                G_paper=row.phot_g_mean_mag,
                table=row["table"],
                sky_distance=d[k],
                P_paper=row.period,
                cycles_per_P=n,
            )
        )
    return pd.DataFrame(rows)


if __name__ == "__main__":
    T = xmatch()
    T.to_csv("literature6791.csv", float_format="%.6f", index=False)
    print(
        T[
            (T.gaia_nearest != T.paper_gaia)
            | (T.sky_distance > 3)
            | ((T.cycles_per_P - T.cycles_per_P.round()).abs() > 0.08)
        ]
        .round(3)
        .to_string(index=False)
    )
