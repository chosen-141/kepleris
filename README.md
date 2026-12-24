# KEPLERIS

[Explore the interactive atlas](https://chosen-141.github.io/kepleris/) · [Read the findings](FINDINGS.md) · [Open the continuation notebook](https://colab.research.google.com/github/chosen-141/kepleris/blob/main/notebooks/continue.ipynb)

**The brightening at BTJD 1341.90 in TIC 231090784 is a published stellar flare.** A new analysis of the same aperture found three nearly equally spaced bursts in a later sector, followed by four missed predictions. The evidence does not establish a periodic source.

This CPU-based study screened 200,038 Kepler catalogue targets, analysed 994 distinct Kepler and TESS light curves, and ran 1,024 transit injections. It recovered the known Kepler-1517 b signal after subtracting oscillations. No new planet or new astronomical phenomenon was independently established.

![Three flare-like peaks and their predicted neighbours](candidates/triplet.svg)

## Inspect the evidence

- [Original three TESS targets](research/focus/README.md) and the [Sector 97 timing test](candidates/TIC231090784.md)
- [An isolated brightening](candidates/TIC271891181.md), [known transit control](candidates/KIC7515679.md) and [shallow false positive](candidates/KIC8916492.md)
- [Kepler anomaly screen](research/catalog.md) and [four stars with recurring brightenings](research/bright.md)
- [Review records in CSV](candidates/catalogue.csv) or [JSON](candidates/catalogue.json), [all peak fits](results/searches.csv) and [failed product checks](research/catalog_lc_metrics.json)
- [Methods and references](METHODOLOGY.md), [limitations](LIMITATIONS.md), [contributions](CONTRIBUTIONS.md) and [unsent review notes](research/drafts.md)

## Run locally

```bash
python -m pip install -r requirements.txt
python -m pip install -e .
python -m pytest -q
python -m http.server 3000 --directory docs --bind 127.0.0.1
```

Open http://127.0.0.1:3000/. See [reproduction and continuation](REPRODUCIBILITY.md) for data retrieval, checkpointing, the search commands and new samples. These results describe a selected sample. The earlier 102-star roster was unavailable.

## Independent study

Start with the [student workbook](research/workbook.md) before looking at event tables. It includes three blinded samples and a held-back prediction exercise. Save your predictions, then open the [separate explanations](research/answers.md).

The initial computational work and writing were AI-generated. Please credit the original observations, software and catalogue authors when reusing results.
