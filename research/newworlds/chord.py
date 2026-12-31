"""Test an illustrative prior linear impact-parameter law against the two width slopes."""

from trends import *


def run():
    data = pd.read_csv("edges.csv")
    obs = pd.read_csv("edge_rates.csv")
    base = pd.read_csv("exact.csv")
    out = []
    for row in obs.query('control=="observed" and name=="width"').itertuples():
        sel = (
            (data.control == "observed")
            & (data.flux == row.flux)
            & (data.mission == row.mission)
            & (data.coarse == row.coarse)
        )
        g = data[sel].copy()
        W = base[(base.mission == row.mission) & (base.flux == row.flux)].width.median()
        b = 0.19 - 0.011 * (g.t - 3875) / 365.25
        chord = np.sqrt(1 - b * b)
        g["width"] = W * chord / chord.median()
        z = trend(g, "width", row.mission == "K")
        out.append(
            dict(
                mission=row.mission,
                coarse=row.coarse,
                flux=row.flux,
                b_mid=np.median(b),
                width_mid=W,
                observed=row.slope,
                err=row.err,
                projected=z["slope"],
                residual=row.slope - z["slope"],
            )
        )
    a = pd.DataFrame(out)
    print(a.round(4))
    a.to_csv("chord.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    run()
