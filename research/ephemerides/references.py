import subprocess, sys
from targets import *


def run():
    rows = []
    for i in sys.argv[1:]:
        url = "https://arxiv.org/pdf/" + i
        p = W / (i + ".pdf")
        if not p.exists():
            try:
                x = requests.get(url, timeout=28)
                x.raise_for_status()
                p.write_bytes(x.content)
            except Exception as e:
                print(e, flush=True)
                continue
        subprocess.run(["pdftotext", "-layout", p, W / (i + ".txt")])
        rows.append(
            [i, url, len(p.read_bytes()), hashlib.sha256(p.read_bytes()).hexdigest()]
        )
        print(i, flush=True)
    pd.DataFrame(rows, columns="id url bytes sha256".split()).to_csv(
        "references.csv", index=False
    )


if __name__ == "__main__":
    run()
