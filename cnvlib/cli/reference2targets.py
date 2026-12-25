#!/usr/bin/env python
"""Extract target and antitarget BED files from a CNVkit reference file.

This script is useful to recover the target and antitarget BED files that match
the reference if those BED files are missing or you're not sure which ones are
correct. Every bin of the reference is written.
"""

import argparse
import logging

from skgenome import tabio

from .. import read, reference


def argument_parsing():
    AP = argparse.ArgumentParser(description=__doc__)
    AP.add_argument("reference", help="Reference file.")
    AP.add_argument(
        "-o", "--output", help="Output base name (extensions added automatically)."
    )
    return AP.parse_args()


def reference2targets(args) -> None:
    ref = read(args.reference)
    targets, antitargets = reference.reference2regions(ref)
    name = args.output or ref.sample_id
    tabio.write(targets, name + ".target.bed", "bed4")
    tabio.write(antitargets, name + ".antitarget.bed", "bed4")


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    arguments = argument_parsing()
    reference2targets(arguments)


if __name__ == "__main__":
    main()
