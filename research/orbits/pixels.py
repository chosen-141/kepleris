from collect import BASE, ROOT, K, acquire, pd, record


def products():
    u = {}
    for r in pd.read_csv(ROOT.parent / "dynamics" / "products.csv").itertuples():
        if r.kic != K or "llc" not in r.file:
            continue
        f = r.file.replace("llc.fits", "lpd-targ.fits.gz")
        u[f] = BASE + "target_pixel_files/0110/011013201/" + f
    return u


if __name__ == "__main__":
    u = products()
    acquire(u)
    record(u, "pixel_sources.csv")
