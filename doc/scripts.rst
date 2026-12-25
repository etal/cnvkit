Additional scripts
==================

``cnv_annotate.py``
    Update gene names (the 'gene' column) in CNVkit .cnn/.cnr files,
    using gene annotations from a UCSC refGene or refFlat table (e.g.
    refGene.txt), a BED file, or a GFF file. This may be useful if you notice
    at the end of an analysis that vendor-annotated targets are not the
    desired gene names, and want to change the labeling without repeating the
    analysis with an updated target BED file.

``cnv_expression_correlate.py``
    Create a table of correlation coefficients between gene copy number and mRNA
    expression. See: :doc:`rna`

``cnv_gene_info.py``
    Build a gene-info table for the RNA pipeline from an Ensembl BioMart export,
    so that :ref:`import-rna` can be run on a reference genome other than hg38,
    for which the source repository includes a table. See: :doc:`rna`

``cnv_updater.py``
    Update coverage files (.cnn) written by versions of CNVkit before 0.8.0,
    which have no "depth" column. The
    script reads each input file, calculates absolute-scale depth from the
    file's existing "log2" column value in each row, changes the label of off-target
    bins from "Background" to "Antitarget", and creates a corresponding
    output file with a modified name -- the input files are not modified
    in-place. Files written by later versions do not need this script.

``genome_instability_index.py``
    Report each sample's aneuploid genome fraction and altered-segment count,
    on the autosomes only,
    from CNVkit ``.cnr``, ``.cns``, or ``.call.cns`` files (``.call.cns`` is
    preferred; if absolute copy number has not been called, it is inferred
    automatically using the same thresholds as the :ref:`call` command). These
    two values together have been described as the Genome Instability Index
    (G2I), with segmentation at the level of chromosome arms; see
    https://doi.org/10.1186/1755-8794-5-54.

``guess_baits.py``
    Use the read depths in one or more given BAM files to infer which regions
    were targeted in a hybrid capture or targeted amplicon capture sequencing
    protocol.
    This script can be used in case the original BED file of targeted intervals
    is unavailable. (However, CNVkit will give much better results if the true
    targeted intervals can be provided.)
    It works in 2 modes, guided and unguided:

    - **Guided:** Given candidate targets, such as all known exons in the reference
      genome, test the mean coverage depth in each candidate target and drop
      those that did not receive sufficient coverage, presumed to be those exons
      or genes that were not targeted by the sequencing library. ::

        guess_baits.py Sample1.bam Sample2.bam -t ucsc-exons.bed -o baits.bed

    - **Unguided:** Scan every base of the accessible regions given with ``-a``,
      inferring likely boundaries for enriched regions. (This is usually much slower
      than the guided approach.) ::

        guess_baits.py -a data/access-5k-mappable.hg38.bed Sample1.bam Sample2.bam -o baits.bed

    In either mode, the input region coordinates can be provided in any of the
    formats handled by skgenome.tabio, but it's best to first run them through
    either the command :ref:`target` or the script ``skg_convert.py --merge``
    (see below) to ensure the input regions do not overlap. Prefer those to
    ``skg_convert.py --flatten``, which also removes overlaps but does so by
    splitting each region at every boundary, shattering partly overlapping
    bait tiles into slivers a few bases wide.

``reference2targets.py``
    Extract target and antitarget BED files from a CNVkit reference file.
    While the :ref:`batch` command does this step automatically when an existing
    reference is provided, you may find this standalone script useful to recover
    the target and antitarget BED files that match the reference if those BED
    files are missing or you're not sure which ones are correct.

``skg_convert.py``
    Convert between any of the tabular data :doc:`formats <fileformats>`
    supported by skgenome.tabio, including BED and the UCSC gene tables
    refGene and refFlat (e.g. refGene.txt from `UCSC Genome Bioinformatics
    <http://hgdownload.soe.ucsc.edu/downloads.html>`_). For a UCSC gene
    table, ``--refflat-type`` selects whole transcripts, coding regions or
    individual exons.

``snpfilter.py``
    Genotype a sample, and optionally its matched normal, at a list of known
    SNP sites, producing a VCF of germline SNPs for :doc:`BAF analysis <baf>`.
    Useful when the available VCF has only somatic variants, as from GATK
    Mutect2 run without germline output. See :ref:`baf-snpfilter`. ::

        snpfilter.py Sample.bam common_snps.vcf.gz -f hg38.fa -n Normal.bam -o Sample.snps.vcf
