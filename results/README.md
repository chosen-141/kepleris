# Evidence index

- [Summary](summary.json) gives stage counts before final review. A "pair" requires two passing quarter fits in the same stage. Both rows are retained.
- [Products](products.csv) identifies 947 survey light curves. [Focus inputs](../research/focus/inputs.csv) list 47 more plus nine pixel and validation files. [Catalogue sources](archives.json) give the crosswalk, the inventory and the disposition-table digests.
- [Searches](searches.csv) stores the leading box fit per stage, including rejected fits. Missing numbers indicate undefined, suppressed or unavailable checks. The residual stage is skipped if masking would remove more than half the points.
- [TESS diagnostics](tess_checks.csv) gives each brightest and dimmest sliding-window time and the difference of median flux from local shoulders in ppm. Sky and centroid entries are scaled differences. [Pulse matches](pulses.csv) use the stricter joint two-reduction test.
- [Injections](injections.csv) lists artificial parameters and the three recovered periods. Only these are injected transits. [Null trials](nulls.csv) report grid-maximum comparisons, and [harmonic checks](harmonics.csv) compare residual periods with other modes.
- [Control measurements](control_events.csv) give per-event timing, depth and duration on the known planetary signal. The [search](control_search.csv) and [bootstrap](control_bootstrap.csv) files keep the recovery and parameter estimation separate.
- [Triplet](triplet.json) and [predictions](predictions.csv) concern TIC 231090784. [Comparison stars](comparisons.csv) and [local baselines](brightening.json) concern TIC 271891181.
- [Execution records](run.jsonl) are summaries of actual checkpoints, with partial elapsed times where available. Runs overlapped. Timings should not be added.
