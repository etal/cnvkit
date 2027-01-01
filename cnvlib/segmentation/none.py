"""Trivial segmentation: one segment per chromosome arm.

`do_segmentation` divides the bins into chromosome arms and passes one arm at a
time. The arms are not divided here, because CNA.by_arm() would split a single arm
again at its largest gap.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import pandas as pd

from ..segmetrics import segment_mean

if TYPE_CHECKING:
    from ..cnary import CopyNumArray


def segment_none(cnarr: CopyNumArray) -> CopyNumArray:
    """Return one trivial segment per chromosome in the given array."""
    colnames = ["chromosome", "start", "end", "log2", "gene", "probes"]
    rows = [
        (
            arm.chromosome.iat[0],
            arm.start.iat[0],
            arm.end.iat[-1],
            segment_mean(arm),
            "-",
            len(arm),
        )
        for _chrom, arm in cnarr.by_chromosome()
    ]
    table = pd.DataFrame.from_records(rows, columns=colnames)
    segarr = cnarr.as_dataframe(table)
    segarr.sort_columns()
    return segarr
