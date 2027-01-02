"""Phenomenological shape tests on the March OGLE measurements, in relative flux.
Uniform, opaque circles, linear sky motion, optional constant dilution.
"""

from event import *
from scipy.optimize import differential_evolution


def area(z, k):
    # intersection of a unit disc and a circle of radius k, in units of pi
    z = np.maximum(z, 1e-9)
    a = np.arccos(np.clip((z * z + 1 - k * k) / (2 * z), -1, 1))
    b = np.arccos(np.clip((z * z + k * k - 1) / (2 * k * z), -1, 1))
    r = np.sqrt(np.maximum(0, ((1 + k) ** 2 - z * z) * (z * z - (1 - k) ** 2)))
    return np.where(
        z >= 1 + k,
        0,
        np.where(
            z <= abs(1 - k), np.minimum(1, k * k), (a + k * k * b - 0.5 * r) / np.pi
        ),
    )


def transit(t, p, u=0):
    k, frac, dur, c, f = p
    b = (1 + k) * frac
    speed = 2 * np.sqrt((1 + k) ** 2 - b * b) / dur
    z = np.hypot(b, speed * (t - c))
    v = area(z, k)
    if u:
        # linear limb-darkening intensity as stacked uniform discs
        mu = (np.arange(40) + 0.5) / 40
        q = np.sqrt(1 - mu * mu)
        limb = (q**2 * area(z[:, None] / q, k / q)).mean(1)
        v = ((1 - u) * v + u * limb) / (1 - u + u * np.mean(q * q))
    return f * v


def run():
    t, z, e, *_ = event_data("I")
    use = abs(t - 10381.59) < 2.5
    t = t[use] - 10381.59
    y = 1 - 10 ** (-0.4 * z[use])
    er = e[use] * 0.921034 * (1 - y)
    err = np.sqrt(er**2 + 0.002**2)
    rows = []
    trial = []
    for mode, bounds, u in [
        ("dark", [(0.12, 1), (0, 0.98), (1.8, 3.8), (-0.3, 0.3), (1, 1)], 0),
        ("diluted", [(0.12, 1), (0, 0.98), (1.8, 3.8), (-0.3, 0.3), (0.03, 1)], 0),
        ("limb", [(0.12, 1), (0, 0.98), (1.8, 3.8), (-0.3, 0.3), (0.03, 1)], 0.5),
        ("larger", [(1, 30), (0, 0.97), (1.8, 3.8), (-0.3, 0.3), (0.03, 1)], 0),
        (
            "trapezoid",
            [(0.1, 1.3), (0.02, 1), (0.02, 1), (-0.3, 0.3), (0.045, 0.13)],
            0,
        ),
    ]:
        if mode == "trapezoid":

            def model(p):
                return profile(t, 0, p[3], p[0], p[1], p[2], p[4])
        else:

            def model(p):
                return transit(t, p, u)

        def cost(p):
            return np.sum(((model(p) - y) / err) ** 2)

        for seed in [41, 190]:
            q = differential_evolution(
                cost, bounds, tol=1e-6, popsize=9, maxiter=240, seed=seed, polish=True
            )
            p = q.x
            trial.append([mode, seed, q.fun, *p])
        sol = min(trial[-2:], key=lambda x: x[2])
        p = sol[3:]
        pred = model(p)
        rows.append(
            [
                mode,
                len(y),
                sol[2],
                np.sqrt(np.mean((pred - y) ** 2)),
                np.max(abs(pred - y)),
                *p,
            ]
        )
    cols = "mode n chiSq rms maxResidual ratioOrFlat bFracOrIn durationOrOut centerOffset fractionOrDepth"
    out = pd.DataFrame(rows, columns=cols.split())
    print(out.round(5).to_string(index=False))
    out.to_csv("shapes.csv", index=False, float_format="%.9g")
    pd.DataFrame(trial, columns="mode seed chiSq k b T c f".split()).to_csv(
        "shape_trials.csv", index=False, float_format="%.9g"
    )
    # Model-independent secant slopes in ingress and recovery
    rows = []
    for center in [-1, 1]:
        j = abs(t - center) < 0.22
        fit = np.polyfit(t[j], y[j], 1)
        rows.append([center, j.sum(), np.ptp(t[j]), fit[0], fit[0] / max(y)])
    pd.DataFrame(rows, columns="day n span slope fractionalSlope".split()).to_csv(
        "secants.csv", index=False
    )


if __name__ == "__main__":
    run()
