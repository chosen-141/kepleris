"""Can one decline duration account for all three episodes after arbitrary amplitude scaling?"""

from event import *
from scipy.optimize import least_squares


def run():
    t, m, e, *_ = event_data("I")
    j = abs(t - 10381.59) < 2.5
    t = t[j] - 10381.59
    y = 1 - 10 ** (-0.4 * m[j])
    err = np.hypot(0.921034 * e[j] * (1 - y), 0.002)
    z = pd.read_csv("kernelseries.csv")
    rows = []
    for kind in ["raw", "loss", "aperture"]:
        for span in [3, 4, 5, 6]:
            data = []
            for s in [2, 39]:
                g = z[(z.sector == s) & (z.dt >= -span) & (z.dt < 1)]
                data.append((g.dt.values, g[kind].values))

            def loss(p, full=False):
                # no common period or phase enforced. Shared piecewise linear ingress length only.
                h1, h2, h3, c, flat, out, depth = p
                a = (profile(t, 0, c, flat, h3, out, depth) - y) / err
                parts = [a]
                for (x, v), h, mid in zip(data, [h1, h2], mids):
                    A = np.column_stack(
                        (np.ones(len(x)), x, np.clip(0.5 + (x - mid) / h, 0, 1))
                    )
                    b = np.linalg.lstsq(A, v, rcond=None)[0]
                    parts.append((A @ b - v) / 2.5)
                return parts if full else np.hstack(parts)

            def objective(p, shared, full=False):
                nonlocal mids
                mids = p[-2:]
                return loss([p[0]] * 3 + list(p[3:7]) if shared else p[:7], full)

            mids = [-1, -1]
            for shared in [False, True]:
                # For shared model the second and third lengths are placeholders
                best = None
                for init in [0.3, 0.7, 1]:
                    q = least_squares(
                        lambda a: objective(a, shared),
                        [init, init, init, 0, 0.9, 0.22, 0.075, -1, -1],
                        bounds=(
                            [0.06, 0.06, 0.06, -0.5, 0.2, 0.03, 0.025, -1.6, -1.6],
                            [1.6, 1.6, 1.6, 0.5, 1.25, 1.2, 0.13, -0.45, -0.45],
                        ),
                        max_nfev=300,
                    )
                    if best is None or q.cost < best.cost:
                        best = q
                p = best.x
                vals = objective(p, shared, True)
                rows.append(
                    [
                        kind,
                        span,
                        shared,
                        2 * best.cost,
                        *(np.mean(a * a) ** 0.5 for a in vals),
                        *(p[:3] if not shared else [p[0]] * 3),
                    ]
                )
    d = pd.DataFrame(
        rows,
        columns="reduction span shared loss rmsOGLE rms2 rms39 duration2 duration39 durationOGLE".split(),
    )
    d.to_csv("sharedshape.csv", index=False, float_format="%.8g")
    print(d[d.span == 5].round(3).to_string(index=False))


if __name__ == "__main__":
    run()
