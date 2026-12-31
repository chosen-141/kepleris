"""Integrate the entire curved profile over each exposure for a sensitivity test."""

import measure as m
from measure import np, pd, fitshape, events


def exact(x, d, p):
    h, w, a, b, c = p
    R = (w + a) / 2
    L = (w - a) / 2
    u = 4 * c / w**2

    def area(z):
        t = np.minimum(abs(z), R)
        l = np.maximum(t - L, 0)
        return np.sign(z) * (
            t * (1 - u * t * t / 3)
            - l * l * (0.5 - u * (l * l / 4 + 2 * l * L / 3 + L * L / 2)) / a
        )

    return (b / d) * (area(x - h + d / 2) - area(x - h - d / 2))


def main():
    rows = []
    m.shape = exact
    for mission in "KT":
        E = events(13.01, mission)
        for flux in [1, 0]:
            for seg in sorted(set(e[0] for e in E)):
                sub = [e for e in E if e[0] == seg]
                if len(sub) < 2:
                    continue
                r = fitshape(sub, 13.01, flux)
                rows.append(
                    dict(
                        mission=mission,
                        flux=["SAP", "PDC"][flux],
                        eclipse=0,
                        variant="exact",
                        **r,
                    )
                )
            print(mission, flux, len(rows), flush=True)
    y = pd.DataFrame(rows)
    y.to_csv("exact.csv", index=False, float_format="%.10g")
    from trends import run

    x = run(y)
    x.to_csv("exact_rates.csv", index=False, float_format="%.10g")
    print(x[(x.value == "width")].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
