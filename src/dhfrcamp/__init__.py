"""Retrospective virtual screening against human DHFR, and the decoys it is scored on.

The repository is organised so that the *denominator* of any enrichment claim is
constructed in this codebase and can be inspected: decoys are generated here, matched
here, and reported here. Screening results are meaningless without them.

The screen that runs is ligand-based: maximum Tanimoto similarity to the known actives,
leave-one-out. The structure-based arm (Boltz-2 co-folding) was designed and never run,
for want of a GPU, so this package reports no structure-based numbers and its docstring
does not claim any. See ``dhfrcamp.screen``.
"""

__version__ = "0.1.0"

#: Crystallographic additives that are not ligands. The earlier DHFR work counted a DMSO
#: cryoprotectant as a binding-site residue; this list exists so that cannot recur, and
#: the test suite asserts it is applied before any site definition.
CRYSTALLOGRAPHIC_ADDITIVES = frozenset(
    {
        "HOH",  # water
        "DMS",  # dimethyl sulfoxide
        "GOL",  # glycerol
        "EDO",  # ethylene glycol
        "PEG",
        "SO4",
        "PO4",
        "CL",
        "NA",
        "K",
        "MG",
        "ZN",
        "ACT",  # acetate
        "MPD",  # 2-methyl-2,4-pentanediol
        "TRS",  # tris buffer
    }
)

__all__ = ["CRYSTALLOGRAPHIC_ADDITIVES", "__version__"]
