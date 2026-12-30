from get import *

if __name__ == "__main__":
    for b in ["https://archive.stsci.edu/missions/kepler/fpc/prf/", BASE + "fpc/prf/"]:
        u = b + "kplr18.1_2011265_prf.fits"
        if one(("prf.fits", u)):
            pd.DataFrame(
                [["prf.fits", u, digest(CACHE / "prf.fits")]],
                columns=["file", "url", "sha256"],
            ).to_csv("prf.csv", index=False)
            break
