from collect import acquire, record, urlencode

if __name__ == "__main__":
    u = {
        "tic.pdf": "https://arxiv.org/pdf/2604.18281",
        "lafarga": "https://api.openalex.org/works/https://doi.org/10.1093/mnras/stag512",
        "searchADS": "https://api.crossref.org/works?"
        + urlencode(
            {"query.author": "Lafarga", "query.bibliographic": "TOI-4588", "rows": 5}
        ),
        "searchTOI": "https://api.openalex.org/works?"
        + urlencode({"search": '"TOI-4588 b"', "select": "doi,title,ids"}),
    }
    acquire(u)
    record(u, "context.csv")
