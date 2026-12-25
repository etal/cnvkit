CNVkit: Genome-wide copy number from high-throughput sequencing
===============================================================

:Source code: `GitHub <https://github.com/etal/cnvkit>`_
:License: `Apache License 2.0 <https://www.apache.org/licenses/LICENSE-2.0>`_
:Packages: `PyPI <https://pypi.org/project/CNVkit/>`_ | `Debian <https://packages.debian.org/search?keywords=cnvkit>`_ | `Docker <https://hub.docker.com/r/etal/cnvkit/>`_ | `Galaxy <https://usegalaxy.eu/?tool_id=cnvkit_batch>`_
:Article: `PLOS Computational Biology <https://doi.org/10.1371/journal.pcbi.1004873>`_
:Q&A: `Biostars <https://www.biostars.org/t/CNVkit/>`_
:Consulting: Contact `Eric Talevich <https://etal.bio/>`_


CNVkit is a Python library and command-line software toolkit to infer and
visualize copy number from high-throughput DNA sequencing data. It is designed
for use with hybrid capture, including both whole-exome and custom target
panels, and short-read sequencing platforms such as Illumina and Ion Torrent.

**Requirements:** Python 3.11 or later. The R statistical environment with the
DNAcopy package is also required for the default CBS segmentation algorithm.

.. toctree::

    quickstart
    docker
    whoelse

.. gallery?


Citation
--------

If you use this software in a publication, please cite our paper describing CNVkit:

    Talevich, E., Shain, A.H., Botton, T., & Bastian, B.C. (2016).
    `CNVkit: Genome-wide copy number detection and visualization from targeted DNA sequencing.
    <https://doi.org/10.1371/journal.pcbi.1004873>`_
    *PLOS Computational Biology* 12(4):e1004873

Also please cite the supporting paper for the segmentation method you use:

DNAcopy (``cbs``, the default):
    - Olshen, A.B., Venkatraman, E.S., Lucito, R., & Wigler, M. (2004).
      `Circular binary segmentation for the analysis of array-based DNA copy number data.
      <https://doi.org/10.1093/biostatistics/kxh008>`_
      *Biostatistics* 5(4):557–72.
    - Venkatraman, E.S., & Olshen, A.B. (2007).
      `A faster circular binary segmentation algorithm for the analysis of array CGH data.
      <https://doi.org/10.1093/bioinformatics/btl646>`_
      *Bioinformatics* 23(6):657–63
HaarSeg (``haar``):
    Ben-Yaacov, E., & Eldar, Y.C. (2008).
    `A fast and flexible method for the segmentation of aCGH data.
    <https://doi.org/10.1093/bioinformatics/btn272>`_
    *Bioinformatics* 24(16):i139-45.

If you use the allele-specific copy numbers of the :ref:`call` command, please also cite
the method that they follow:

    Olshen, A.B., Bengtsson, H., Neuvial, P., Spellman, P.T., Olshen, R.A., & Seshan, V.E. (2011).
    `Parent-specific copy number in paired tumor-normal studies using circular binary segmentation.
    <https://doi.org/10.1093/bioinformatics/btr329>`_
    *Bioinformatics* 27(15):2038–46.

Command line usage
------------------

.. toctree::
    :maxdepth: 2

    pipeline
    plots
    reports
    importexport
    rna
    scripts
    cli-reference


FAQ
---

.. toctree::
    :maxdepth: 2

    fileformats
    baf
    bias
    estimators
    sex


How To
------

.. toctree::
    :maxdepth: 2

    calling
    tumor
    heterogeneity
    germline
    nonhybrid


Python API
----------

.. toctree::
    :maxdepth: 2

    cnvlib
    skgenome


Development
-----------

.. toctree::
    :maxdepth: 2

    development


Indices and tables
------------------

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
