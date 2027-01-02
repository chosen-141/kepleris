from assess import *

sys.path.insert(0, "../depth")
from prior import scan

if __name__ == "__main__":
    d = read()
    x = d[d.clean & ~d.known]
    l = [
        "OGLE-LMC-ECL-08817",
        "79.4779.32",
        "LMC_SC11_331582",
        "LMC110.8.33",
        "OGLE-LMC-ECL-05594",
        "OGLE-LMC-ECL-01166",
        "OGLE-LMC-ECL-32192",
        "OGLE-LMC-ECL-32605",
        "OGLE-LMC-ECL-38075",
    ]
    scan(list(dict.fromkeys(l + list(x.name) + list(x.old.dropna()))))
