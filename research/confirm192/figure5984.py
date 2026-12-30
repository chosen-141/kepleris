"""Show the 37.998-day lead together with the selected-peak noise experiment."""

from figure import *
from data import C


def main():
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 8.6))
    fig.subplots_adjust(
        left=0.086, right=0.96, bottom=0.135, top=0.785, hspace=0.65, wspace=0.32
    )
    fig.text(
        0.035,
        0.937,
        "KIC 9145984  /  A repeatable fold can still be a chance peak",
        weight="bold",
        size=20,
    )
    fig.text(
        0.035,
        0.89,
        "A 37.998-day dip appears in both apertures and both halves of the mission. The full search often finds comparable peaks in controls.",
        color=gray,
        size=11,
    )
    for ax, title in zip(
        axes.flat,
        [
            "A    Fold around the predicted center",
            "B    Individual 4.90-hour windows",
            "C    Tests on the same predictions",
            "D    Full search after quarter sign reversals",
        ],
    ):
        ax.set_title(title, loc="left", fontweight="bold", size=13, pad=14, color=dark)
        ax.yaxis.grid(True, color="#e6ebef")
    ax = axes[0, 0]
    v = table("fold5984").query("abs(hours)<=8")
    ax.axhline(0, c=gray, lw=1)
    ax.axvspan(-2.452, 2.452, color="#e3f1f5")
    ax.errorbar(
        v.hours,
        v.loss,
        yerr=v.se,
        color=blue,
        capsize=1.8,
        lw=1.15,
        marker="o",
        ms=4,
        label="Corrected",
    )
    ax.plot(
        v.hours, v.sap, c=orange, marker=".", ms=5, lw=1, alpha=0.9, label="Aperture"
    )
    ax.set(
        xlabel="Hours from center",
        ylabel="Loss (ppm)",
        xticks=np.arange(-8, 9, 2),
        ylim=(-330, 510),
    )
    ax.legend(fontsize=9, frameon=False, ncol=2, loc="upper left")
    ax = axes[0, 1]
    a = table("artifact_events").query("kic==9145984")
    ax.axhline(0, c=gray, lw=1)
    ax.axhline(182.58, c=blue, lw=1, ls="--")
    ax.errorbar(a.n, a.depth, yerr=a.se, color=blue, fmt="o", ms=4, capsize=1.7, lw=1)
    ax.set(
        xlabel="Predicted orbit number", ylabel="Loss (ppm)", xticks=np.arange(0, 41, 5)
    )
    ax = axes[1, 0]
    z = table("artifact_scores").query("label=='9145984'").set_index("selection")
    names = ["early", "late", "odd", "even", "complete_core", "no_desat_12h"]
    short = ["Q1–8", "Q9–17", "Odd", "Even", "Complete", "Quiet¹"]
    x = np.arange(6)
    ax.axhline(182.58, c=blue, lw=1, ls="--")
    for val, clr, dx, label in [
        ("depth", blue, -0.12, "Linear"),
        ("curved", orange, 0.12, "Cubic"),
    ]:
        obs = z.loc[names]
        ax.errorbar(
            x + dx,
            obs[val],
            yerr=obs[val + "_se"],
            fmt="o",
            ms=5,
            lw=1.6,
            capsize=3,
            color=clr,
            label=label,
        )
    ax.set_xticks(x, short, fontsize=9)
    ax.set(ylabel="Loss (ppm)", xlabel="Subset and local baseline", ylim=(0, 345))
    ax.legend(fontsize=9, frameon=False, ncol=2, loc="upper right")
    ax = axes[1, 1]
    null = table("null5984")
    scores = null.query(
        "sign==1 and tag.str.startswith('flip')", engine="python"
    ).normalized
    obs = null.query("sign==1 and tag=='original'").iloc[0].normalized
    ax.hist(
        scores,
        bins=np.arange(
            np.floor(scores.min() * 4) / 4, np.ceil(scores.max() * 4) / 4 + 0.26, 0.25
        ),
        color=blue,
        edgecolor="white",
        alpha=0.9,
    )
    ax.axvline(obs, c=orange, lw=2.1)
    ax.set(xlabel="Phase-normalized score of the winning dip", ylabel="Repetitions")
    ax.text(
        0.96,
        0.9,
        "17 / 64 reach the\nobserved score",
        ha="right",
        va="top",
        transform=ax.transAxes,
        color=orange,
        weight="bold",
    )
    fig.text(
        0.035,
        0.048,
        "Bars show scatter of the bin mean in A, model uncertainty in B and scatter of the event mean in C.  ¹ No wheel desaturation within 12 hours.",
        size=10,
        color=gray,
    )
    fig.savefig(D / "evidence5984.svg", metadata={"Date": None})
    fig.savefig(C / "evidence5984.png", dpi=80)


if __name__ == "__main__":
    main()
