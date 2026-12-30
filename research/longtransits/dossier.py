"""Candidate summaries. The physical interpretation is expressly conditional."""

import json

import pandas as pd


def main():
    z = pd.read_csv("kernel.csv")
    c = pd.read_csv("cohort.csv")
    event = pd.read_csv("singles.csv")
    ids = {
        6521045: (
            "Kepler-100",
            159654016,
            "2101733244046205568",
            "unresolved isolated dip",
            "Check Q4 short-cadence data, difference pixels and detector behavior.",
        ),
        8874090: (
            "Kepler-834",
            158392088,
            "2106246984096567552",
            "disfavored",
            "Inspect the Q2 pointing disturbance and high amplitude surrounding variations.",
        ),
    }
    rows = []
    for k, (name, tic, gaia, status, test) in ids.items():
        r = c[c.kepid == k].iloc[0]
        s = event[
            (event.kic == k) & (event.sign == 1) & event.box & (event.clean == True)
        ].iloc[0]
        q = z[(z.kic == k) & (z.bk == s.bk)]
        g = q[q.kernel == "M32"].iloc[0]
        rows.append(
            dict(
                kic=k,
                name=name,
                tic=tic,
                gaia_dr3=gaia,
                ra_deg=r.ra,
                dec_deg=r.dec,
                quarter=int(s.q),
                status=status,
                search_bkjd=s.bk,
                search_width_hours=s.width * 0.02043365 * 24,
                search_score=s.z,
                M32_center_bkjd=g.t0,
                M32_hours=g.hours,
                M32_depth_ppm=g.loss,
                M32_fixed_se_ppm=g.se,
                M32_local_score=g.box_z,
                M32_box_vs_jump=g.delta_chi2,
                next_test=test,
            )
        )
    pd.DataFrame(rows).to_csv("leads.csv", index=False)
    with open("leads.json", "w") as f:
        json.dump(
            dict(
                scope="Kepler Q0–Q17 single events. Local model scores omit selection effects. No validated planet or established novelty.",
                events=rows,
            ),
            f,
            indent=2,
            allow_nan=False,
        )
        f.write("\n")


if __name__ == "__main__":
    main()
