"""Reference assembly metadata: pseudoautosomal regions and centromeres.

The ``GenomeBuild`` value object collects the build-specific data CNVkit needs
to interpret a sample's chromosomes correctly: the pseudoautosomal-region (PAR)
coordinates on chrX and chrY, and the centromere positions. Adding a new
supported assembly is a single ``GenomeBuild(...)`` instance in this module.

For callers that already pass a genome name as a string (e.g.
``diploid_parx_genome="grch38"``), :func:`get_genome_build` performs the
lookup, by canonical name or alias, and produces a clear ``KeyError`` for
unknown names.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from types import MappingProxyType
from typing import TYPE_CHECKING

from .chromnames import strip_chr_prefix

if TYPE_CHECKING:
    from collections.abc import Mapping


@dataclass(frozen=True)
class GenomeBuild:
    """Immutable description of a reference assembly's PARs and centromeres.

    ``par_regions`` is keyed by ``"PAR1X"``, ``"PAR2X"``, ``"PAR1Y"``,
    ``"PAR2Y"`` and gives the half-open coordinate range as a tuple.

    ``centromeres`` is keyed by chromosome name without the "chr" prefix and
    gives one position within the centromere, which separates the two arms. In
    GRCh37, it is the midpoint of the centromere gap in the UCSC table ``gap``;
    in GRCh38, which has modeled sequence instead of this gap, it is the midpoint
    of the full extent of the models in the UCSC table ``centromeres``.

    The backing mappings are wrapped in ``MappingProxyType`` on construction so
    that the module-level singletons (``GRCH37``, ``GRCH38``) cannot be mutated
    in place by callers.

    ``aliases`` lists further names :func:`get_genome_build` accepts for this
    build: other names for the assembly whose coordinates on chromosomes 1-22, X
    and Y are identical, so the same coordinates apply. UCSC hg19 and hg38 are
    aliases of GRCh37 and GRCh38 in this sense. Aliases must be lowercase,
    since lookup lowercases its argument.
    """

    name: str
    par_regions: Mapping[str, tuple[int, int]]
    aliases: tuple[str, ...] = ()
    centromeres: Mapping[str, int] = field(default_factory=dict)

    def __post_init__(self) -> None:
        # Defend the singleton against in-place mutation of the backing dicts.
        object.__setattr__(
            self, "par_regions", MappingProxyType(dict(self.par_regions))
        )
        object.__setattr__(
            self, "centromeres", MappingProxyType(dict(self.centromeres))
        )

    def centromere(self, chromosome: str) -> int | None:
        """Position that separates the arms of a chromosome, or None if unknown.

        The chromosome name may have the prefix "chr".
        """
        return self.centromeres.get(strip_chr_prefix(chromosome))


GRCH37 = GenomeBuild(
    name="grch37",
    par_regions={
        "PAR1X": (60000, 2699520),
        "PAR2X": (154931043, 155260560),
        "PAR1Y": (10000, 2649520),
        "PAR2Y": (59034049, 59363566),
    },
    aliases=("hg19",),
    centromeres={
        "1": 123035434,
        "2": 93826171,
        "3": 92004854,
        "4": 51160117,
        "5": 47905641,
        "6": 60330166,
        "7": 59554331,
        "8": 45338887,
        "9": 48867679,
        "10": 40754935,
        "11": 53144205,
        "12": 36356694,
        "13": 17500000,
        "14": 17500000,
        "15": 18500000,
        "16": 36835801,
        "17": 23763006,
        "18": 16960898,
        "19": 26181782,
        "20": 27869569,
        "21": 12788129,
        "22": 14500000,
        "X": 60132012,
        "Y": 11604553,
    },
)

GRCH38 = GenomeBuild(
    name="grch38",
    par_regions={
        "PAR1X": (10000, 2781479),
        "PAR2X": (155701382, 156030895),
        "PAR1Y": (10000, 2781479),
        "PAR2Y": (56887902, 57217415),
    },
    aliases=("hg38",),
    centromeres={
        "1": 123479591,
        "2": 93139351,
        "3": 92214016,
        "4": 50728006,
        "5": 48272853,
        "6": 59191911,
        "7": 59848836,
        "8": 44955504,
        "9": 44454096,
        "10": 40640101,
        "11": 52751711,
        "12": 35977329,
        "13": 17025624,
        "14": 17086761,
        "15": 18404463,
        "16": 37288413,
        "17": 24714921,
        "18": 18161052,
        "19": 25844927,
        "20": 28237290,
        "21": 11890184,
        "22": 14004553,
        "X": 60509060,
        "Y": 10430491,
    },
)


REGISTERED_BUILDS: dict[str, GenomeBuild] = {b.name: b for b in (GRCH37, GRCH38)}

# Every name lookup accepts: canonical names plus aliases. REGISTERED_BUILDS
# keeps one entry per assembly, because cnvlib.params re-exports its keys as
# the historical PSEUDO_AUTSOMAL_REGIONS table.
BUILDS_BY_NAME: dict[str, GenomeBuild] = {
    name: build
    for build in REGISTERED_BUILDS.values()
    for name in (build.name, *build.aliases)
}


def get_genome_build(name: str) -> GenomeBuild:
    """Look up a registered genome build by name (case-insensitive).

    Raises ``KeyError`` with a list of supported names if *name* is unknown.
    """
    key = name.lower()
    try:
        return BUILDS_BY_NAME[key]
    except KeyError:
        raise KeyError(
            f"Unknown genome build {name!r}; supported: {sorted(BUILDS_BY_NAME)}"
        ) from None


def is_supported_build(name: str) -> bool:
    """Return True if *name* is a registered genome build or alias."""
    return name.lower() in BUILDS_BY_NAME
