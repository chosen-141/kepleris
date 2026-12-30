"""Did the untagged Rowe candidates predict the same waveform on common Holczer events?"""

import numpy as np
import pandas as pd

from transfer import design, for_each


def main():
    candidates = pd.read_csv("free_rowe.csv")
    keep = (
        (~candidates.tag)
        & (candidates.early_z >= 4)
        & (candidates.late_z >= 3)
        & (candidates.phase_cos >= 0.8)
        & (candidates.gain > 0)
        & (candidates.leverage < 0.25)
    )
    out = candidates.loc[
        keep, ["kic", "koi", "planet", "ttv_period", "early_z", "late_z"]
    ].copy()
    out["shared"] = 0
    for k, _row, d in for_each():
        j = out.koi == k
        if not j.any():
            continue
        t = d["t"]
        p = out.loc[j, "ttv_period"].iloc[0]
        mask = t < 1080
        phase = ((t - 850) / p) % 1.0
        out.loc[j, "shared"] = len(t)

        def fit(x, y, epoch=t, e=d["e"], phi=phase):
            return design(epoch[x], e[x], phi[x], y[x])

        A, b = fit(mask, d["R"])
        beta = np.linalg.lstsq(A, b, rcond=1.0e-8)[0]
        out.loc[j, "early_common_amp_min"] = np.linalg.norm(beta)
        for key in ["R", "H", "dif"]:
            A, b = fit(~mask, d[key])
            v = A @ beta
            w = np.linalg.lstsq(A, b, rcond=1.0e-8)[0]
            out.loc[j, key + "_late_amp_min"] = np.linalg.norm(w)
            out.loc[j, key + "_late_gain"] = 1 - ((b - v) @ (b - v)) / (b @ b)
            out.loc[j, key + "_late_cosine"] = (beta @ w) / (
                np.linalg.norm(beta) * np.linalg.norm(w)
            )
    out.to_csv("replications.csv", index=False, float_format="%.7g")
    print(
        out[
            [
                "koi",
                "shared",
                "early_common_amp_min",
                "R_late_amp_min",
                "H_late_amp_min",
                "R_late_gain",
                "H_late_gain",
            ]
        ]
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
