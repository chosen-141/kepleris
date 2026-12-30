"""Scale the measured light travel correction and test predictions in later epochs."""

import numpy as np
import pandas as pd

from clock_basis import coords
from obtain import D
from sampling import project
from transfer import for_each


def run():
    B = np.load(D / "clock.npy")
    models = pd.read_csv("models.csv").set_index("koi")
    out = []
    scale = np.linspace(-1, 3, 81)
    for k, r, d in for_each():
        if k not in models.index:
            continue
        t = d["t"]
        s = models.loc[k]
        u = coords(s.ra, s.dec)
        delta = B[:, 2:] @ u
        phase = np.column_stack(
            [np.interp(t, B[:, 1] + g * delta, B[:, 0]) for g in scale]
        )
        ans = project(d["n"], d["dif"], d["e"], (phase % 1) * (2 * np.pi), t < 1080)
        j = np.argmax(ans["gain"])
        zero, unit = [np.argmin(abs(scale - q)) for q in [0, 1]]
        out.append(
            {
                "koi": k,
                "screen": s.screen,
                "best": scale[j],
                "gain_max": ans["gain"][j],
                "gain_uniform": ans["gain"][zero],
                "gain_true": ans["gain"][unit],
            }
        )
        np.save(D / f"gain{k}.npy", ans["gain"])
    x = pd.DataFrame(out)
    X = np.vstack([np.load(D / f"gain{k}.npy") for k in x[x.screen].koi])
    y = pd.DataFrame(
        {"scale": scale, "mean": X.mean(axis=0), "median": np.median(X, axis=0)}
    )
    for k in x.koi:
        y["K" + str(k)] = np.load(D / f"gain{k}.npy")
    x.to_csv("barycentric.csv", index=False, float_format="%.7g")
    y.to_csv("bary_grid.csv", index=False, float_format="%.7g")
    print(x.round(3).to_string(index=False))
    print(y.iloc[[20, 40, np.argmax(y["mean"])], :3])


if __name__ == "__main__":
    run()
