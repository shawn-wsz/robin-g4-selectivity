"""The tool's name, in one place.

Plan v7 T2 asks for a name used in every file, figure caption and sentence from here on.
Everything user-facing — the CLI banner, the web page, figure titles, output headers — reads
these constants, so changing the name is changing this file (and, if the import path should
match, one `git mv` of the package directory).

The name was put to the project owner as a choice; QUADRANT is the default pending that answer.
"""

NAME = "QUADRANT"
EXPANSION = "QUADRuplex selectivity by Additive Named Terms"
ONE_LINE = (
    "an interpretable model of quadruplex-versus-other-fold selectivity, "
    "trained on an unbiased screen"
)
VERSION = "0.1.0"

# What the model was fitted on, stated wherever a score is shown.
FIT_CELL = "ROBIN F-RNA-vs-silent, n = 19,032, 604 positives (base rate 0.0317)"
