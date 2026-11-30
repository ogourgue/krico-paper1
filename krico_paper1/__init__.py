"""
Shared helpers of the krico-paper1 scripts written for dataset v3.0.0.

    season     the spawning-date axis
    curves     recruitment potential by spawning date from a table of counts
    subareas   CCAMLR subareas: names, order and the 0.05 degree raster rule
    cohorts    the cohort files of one set of the dataset, read and checked

The scripts only count particles. Every rule is evaluated by the
krico_recruitment package of krico-post-production, which cohorts.py
imports from $KRICO_POST/recruitment.
"""
