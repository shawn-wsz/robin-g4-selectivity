"""QUADRANT — QUADRuplex selectivity by Additive Named Terms.

An interpretable model of quadruplex-versus-other-fold selectivity, trained on an unbiased
screen. `quadrant.report.Tool` is the one entry point worth importing; the command line and the
interface both go through it.
"""
from .branding import EXPANSION, NAME, ONE_LINE, VERSION  # noqa: F401

__all__ = ["NAME", "EXPANSION", "ONE_LINE", "VERSION"]
