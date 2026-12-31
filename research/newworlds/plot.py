from measure import *
import matplotlib.pyplot as plt

plt.rcParams.update(
    {
        "svg.fonttype": "none",
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#8095a1",
        "axes.titlelocation": "left",
        "text.color": "#17324a",
        "axes.labelcolor": "#17324a",
    }
)
fig, axes = plt.subplots(2, 2, figsize=(10.4, 6.8))
x = pd.read_csv("edges.csv")
for ax, m, title, col, rate in zip(
    axes[0], "KT", ["Kepler", "TESS"], ["#016c82", "#bf6229"], [0.553, 0.379]
):
    z = x[
        (x.control == "observed") & (x.mission == m) & (x.flux == "PDC") & (~x.coarse)
    ]
    t = 2009 + z.t / 365.25
    from matplotlib.ticker import MultipleLocator

    ax.xaxis.set_major_locator(MultipleLocator(1))
    ax.errorbar(t, z.width, yerr=z.ewidth, fmt="o", color=col, capsize=0, ms=4)
    xx = np.linspace(t.min(), t.max(), 70)
    ax.plot(xx, rate * (xx - t.mean()) + np.mean(z.width), color=col)
    ax.set(
        title=f"Kepler-13 Ab  /  {title}",
        xlabel="Year (approx.)",
        ylabel="Relative width (min)",
    )
    ax.grid(axis="y", alpha=0.2)
k = 319.01
r = targets.loc[k]
D = r.koi_duration * 60
pr = pd.read_csv("profiles.csv")
pr = pr[(pr.koi == k) & (pr.flux == "PDC")].iloc[0]
E = events(k, "T", window=2.6, custom=r.koi_time0bk + np.arange(500) * r.koi_period)
for e, ax in zip(E, axes[1]):
    s, t, x, y, dt, noise = e
    q = pd.read_csv("epoch.csv")
    q = q[(q.sector == s) & (q.koi == k) & (q.flux == "PDC")].iloc[0]
    p = [q["shift"] / D, q.width / D, pr.ramp / D, q.depth, pr.curve]
    z = y[:, 1]
    u = z - shape(x, dt, p)
    z -= np.polyval(np.polyfit(x, u, 2), x)
    v = x * D / 60
    ii = np.floor(v / 0.5)
    g = pd.DataFrame(dict(t=v, y=-z / 1000)).groupby(ii)
    ax.errorbar(
        g.t.mean(),
        g.y.mean(),
        yerr=g.y.sem(),
        fmt=".",
        ms=5,
        capsize=0,
        color="#205f79",
        alpha=0.8,
    )
    xx = np.linspace(-8, 8, 250)
    ax.plot(xx, -shape(xx * 60 / D, dt, p) / 1000, lw=2, color="#bf6229")
    ax.set(
        xlim=(-8, 8),
        ylim=(-4.5, 2.7),
        xlabel="Hours from predicted transit",
        ylabel="Relative flux (ppt)",
        title=f"Kepler-2004 b  /  TESS sector {s}",
    )
    ax.grid(axis="y", alpha=0.2)
fig.tight_layout(pad=1.7, h_pad=2)
plt.rcParams["svg.hashsalt"] = "Kepler-TESS"
fig.savefig("widths.svg", metadata={"Date": None})
