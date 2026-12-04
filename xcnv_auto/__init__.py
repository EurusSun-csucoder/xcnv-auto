"""xcnv-auto — sex-aware, batch-stratified, family-level consensus CNV analysis.

``xcnv-auto`` harmonizes copy-number variant (CNV) calls produced by multiple
callers (GATK gCNV, CNVkit, ExomeDepth, DECoN, or a generic TSV), applies
sex-aware absolute copy-number interpretation on the X chromosome, and merges
evidence across sequencing batches and family members to produce a joint
consensus call set with explicit hemizygous / heterozygous state labels.

This is a *consensus / harmonization engine*, not a read-depth caller: it
consumes caller output, not BAM files.
"""

from .version import __version__

__all__ = ["__version__"]
