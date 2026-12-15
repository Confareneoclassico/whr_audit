"""Descriptive companion (protocol, Section 5.1, Analyses): for each edition
from 2020 to 2026 and each factor, the country that sets the anchor
(Dystopia, the zero of its bar) and its distance from the next country.

The distance is read from the published bars, in ladder points, and is
converted into the factor's units with the coefficient printed in the
edition's Table 2.1 when a table of those coefficients is given
(columns edition, factor, beta)."""
import numpy as np
import pandas as pd

from . import whr


def anchors_by_edition(panel=None, coefficients=None):
    p = whr.panel() if panel is None else panel
    have = p.dropna(subset=whr.E_COLS)
    rows = []
    for y in sorted(have.year.unique()):
        s = have[have.year == y]
        for f in whr.FACTORS:
            e = s.sort_values(["e_" + f, "rank"])
            rows.append({"edition": int(y) + 1, "factor": f, "anchor": e.country.iloc[0],
                         "anchor_bar": e["e_" + f].iloc[0], "next": e.country.iloc[1],
                         "gap_ladder": e["e_" + f].iloc[1] - e["e_" + f].iloc[0],
                         "countries": len(e)})
    out = pd.DataFrame(rows)
    if coefficients is not None:
        b = coefficients.set_index(["edition", "factor"]).beta
        out["beta"] = [b.get((e, f), np.nan) for e, f in zip(out.edition, out.factor)]
        out["gap_factor_units"] = out.gap_ladder / out.beta.abs()
    return out
