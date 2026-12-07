## _________________________________________________
##
## PacBio rename single-cell reads
####
## Author: Guillermo Rocamora Pérez
## Project: ENDome generation - S01a-PacBio_Rename_SC_Reads
##
## _________________________________________________
##
## Notes:
##    - Input: BAM written by `isoseq groupdedup`
##    - The im/is tags are removed. Otherwise `isoseq collapse` reports the 
##      original reads instead of the molecules.
##    - Developed with the assistance of Claude Code (Opus 5.5).
## _________________________________________________

import pysam

bam_in = snakemake.input.bam
bam_out = snakemake.output.bam
sample = snakemake.wildcards.sample

with pysam.AlignmentFile(bam_in, check_sq=False) as reads, \
     pysam.AlignmentFile(bam_out, "wb", template=reads, threads=snakemake.threads) as out:
    for read in reads:
        if not read.has_tag("CB"):
            raise ValueError(f"{read.query_name} has no CB tag: {bam_in} must be the output of isoseq groupdedup")

        read.query_name = f"{sample}|{read.get_tag('CB')}|{read.query_name}"
        read.set_tag("im", None)
        read.set_tag("is", None)
        out.write(read)
