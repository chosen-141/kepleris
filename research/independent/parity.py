"""Post-hoc paired sector comparison, no correction for prior test selection."""
import itertools
import json
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
events = pd.read_csv(root/'events.csv').query('secondary==0')
groups = events.groupby(events.cycle % 2).depth_ppm
by_sector = events.groupby(['sector',events.cycle%2]).depth_ppm.mean().unstack()
diff = (by_sector[0] - by_sector[1]).dropna()
signs = np.array(list(itertools.product([-1, 1],repeat=len(diff))))
null = np.abs(signs @ diff.to_numpy())
reduced = diff.drop(diff.abs().nlargest(2).index)
result = dict(even_odd=groups.agg(['mean','sem','size']).to_dict('index'),
              differences=diff.to_dict(), mean=diff.mean(), sem=diff.sem(),
              count=int((null>=abs(diff.sum())-1e-8).sum()), draws=len(null),
              omit_two_largest_absolute_mean=reduced.mean())
(root/'parity.json').write_text(json.dumps(result,indent=2)+'\n')
