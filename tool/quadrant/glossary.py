"""Plain-language readings for the model's 224 named terms.

A model is only interpretable if the person reading it can say what a term means, so every term
the tool shows gets a sentence a chemist recognises and a non-chemist can follow. Explicit
entries cover the terms that carry the most of the fit; the family rules cover the rest, because
RDKit's descriptor names are systematic (`PEOE_VSA7` is the seventh partial-charge bin of a
surface-area decomposition, and knowing that is most of what the name means).

Nothing here affects a score. These strings are labels on a figure and in a table.
"""
from __future__ import annotations

import re

#: term -> (short readable name, one sentence)
EXPLICIT: dict[str, tuple[str, str]] = {
    # --- the intensive shape and planarity block -------------------------------------
    "pbf": ("flatness", "the average distance of an atom from the molecule's best-fit plane, "
                        "in angstroms — 0 is perfectly flat"),
    "pbf_per_heavy": ("flatness per atom",
                      "the same best-fit-plane deviation divided by heavy-atom count"),
    "npr1": ("shape, first ratio", "normalised principal moment ratio I1/I3 — low for a rod"),
    "npr2": ("shape, second ratio",
             "normalised principal moment ratio I2/I3 — near 1 for a disc, low for a rod"),
    "spherocity": ("spherocity", "how close the mass distribution is to a sphere"),
    "asphericity": ("asphericity", "how far the mass distribution departs from a sphere"),
    "eccentricity": ("eccentricity", "how elongated the mass distribution is"),
    "aromatic_frac": ("aromatic fraction", "aromatic heavy atoms as a fraction of all of them"),
    "ring_frac": ("ring fraction", "heavy atoms that sit in a ring, as a fraction"),
    "largest_fused_frac": ("largest fused system",
                           "atoms in the biggest fused ring system, as a fraction of the whole"),
    "rotb_per_heavy": ("rotatable bonds per atom",
                       "rotatable bonds divided by heavy-atom count — a flexibility measure"),
    "hbd_per_heavy": ("donors per atom", "hydrogen-bond donors per heavy atom"),
    "hba_per_heavy": ("acceptors per atom", "hydrogen-bond acceptors per heavy atom"),
    "sp3_frac": ("sp3 fraction", "carbons that are sp3 hybridised, as a fraction — "
                                 "high means three-dimensional, low means flat and conjugated"),
    "aromatic_sasa_frac": ("exposed aromatic surface",
                           "the share of solvent-accessible surface carried by aromatic atoms"),
    "radius_gyr_per_heavy": ("radius of gyration per atom",
                             "how spread out the atoms are, per heavy atom"),
    "tpsa_per_heavy": ("polar surface per atom",
                       "topological polar surface area divided by heavy-atom count"),
    "heavy_atoms": ("size", "heavy-atom count — reported as the floor these terms clear, "
                            "and never scored"),
    # --- electrotopological state -----------------------------------------------------
    "MaxEStateIndex": ("most electron-rich atom", "the largest electrotopological state index"),
    "MinEStateIndex": ("most electron-poor atom", "the smallest electrotopological state index"),
    "MaxAbsEStateIndex": ("most polarised atom",
                          "the largest absolute electrotopological state index"),
    "MinAbsEStateIndex": ("least polarised atom",
                          "the smallest absolute electrotopological state index — high when "
                          "every atom in the molecule carries some charge character"),
    # --- global physicochemistry ------------------------------------------------------
    "MolWt": ("molecular weight", "average molecular weight"),
    "HeavyAtomMolWt": ("heavy-atom weight", "molecular weight excluding hydrogens"),
    "ExactMolWt": ("exact mass", "monoisotopic molecular weight"),
    "MolLogP": ("lipophilicity", "Crippen logP — the predicted octanol/water partition"),
    "MolMR": ("polarisability", "Crippen molar refractivity"),
    "TPSA": ("polar surface area", "topological polar surface area, in square angstroms"),
    "LabuteASA": ("total surface area", "Labute's approximate solvent-accessible surface area"),
    "NumValenceElectrons": ("valence electrons", "total count of valence electrons"),
    "NumRadicalElectrons": ("radical electrons", "count of unpaired electrons"),
    "FractionCSP3": ("sp3 fraction (2D)", "carbons that are sp3 hybridised, as a fraction"),
    "HallKierAlpha": ("Hall-Kier alpha",
                      "a correction for atom type and hybridisation used by the shape indices"),
    "Kappa1": ("shape index 1", "Kier first-order shape index — effectively a size term"),
    "Kappa2": ("shape index 2",
               "Kier second-order shape index — high for a long thin skeleton, low for a "
               "compact branched one"),
    "Kappa3": ("shape index 3", "Kier third-order shape index — branching at the centre"),
    "Phi": ("flexibility", "Kier flexibility index, built from the shape indices and size"),
    "BalabanJ": ("Balaban J", "a connectivity index that distinguishes branching patterns"),
    "BertzCT": ("complexity", "Bertz complexity index of the molecular graph"),
    "Ipc": ("information content", "information content of the molecule's adjacency matrix"),
    # --- counts -----------------------------------------------------------------------
    "NHOHCount": ("N-H and O-H groups", "count of N-H and O-H groups, the hydrogen-bond donors"),
    "NOCount": ("N and O atoms", "count of nitrogen and oxygen atoms"),
    "NumHAcceptors": ("acceptors", "hydrogen-bond acceptors, Lipinski definition"),
    "NumHDonors": ("donors", "hydrogen-bond donors, Lipinski definition"),
    "NumHeteroatoms": ("heteroatoms", "atoms that are neither carbon nor hydrogen"),
    "NumRotatableBonds": ("rotatable bonds", "single bonds about which the molecule can turn"),
    "NumAromaticRings": ("aromatic rings", "count of aromatic rings"),
    "NumAliphaticRings": ("aliphatic rings", "count of non-aromatic rings"),
    "NumSaturatedRings": ("saturated rings", "count of fully saturated rings"),
    "RingCount": ("rings", "total ring count"),
    "HeavyAtomCount": ("heavy atoms", "count of non-hydrogen atoms"),
    "qed": ("drug-likeness", "the QED quantitative estimate of drug-likeness, 0 to 1"),
    "FpDensityMorgan1": ("local-chemistry variety",
                         "distinct Morgan radius-1 environments per heavy atom — high when the "
                         "molecule is chemically varied rather than repetitive"),
    "FpDensityMorgan2": ("local-chemistry variety (r2)",
                         "distinct Morgan radius-2 environments per heavy atom"),
    "FpDensityMorgan3": ("local-chemistry variety (r3)",
                         "distinct Morgan radius-3 environments per heavy atom"),
}

_VSA_FAMILIES = {
    "PEOE_VSA": ("partial charge", "atoms whose partial charge falls in bin {n}"),
    "SMR_VSA": ("polarisability", "atoms whose molar refractivity falls in bin {n}"),
    "SlogP_VSA": ("lipophilicity", "atoms whose logP contribution falls in bin {n}"),
    "EState_VSA": ("electronic state", "atoms whose electrotopological state falls in bin {n}"),
}

_CHI = re.compile(r"^Chi(\d)([nv]?)$")
_BCUT = re.compile(r"^BCUT2D_(\w+?)(HI|LOW)$")
_VSA = re.compile(r"^(PEOE_VSA|SMR_VSA|SlogP_VSA|EState_VSA)(\d+)$")
_VSA_ESTATE = re.compile(r"^VSA_EState(\d+)$")
_FR = re.compile(r"^fr_(.+)$")
_NUM = re.compile(r"^Num(\w+)$")

_BCUT_PROP = {"MW": "atomic mass", "CHG": "partial charge",
              "LOGP": "lipophilicity", "MR": "polarisability"}

_FR_READABLE = {
    "NH2": "primary amine", "NH1": "secondary amine", "NH0": "tertiary amine",
    "ArN": "nitrogen attached to an aromatic ring", "Ar_N": "aromatic nitrogen",
    "Ar_NH": "aromatic N-H", "Ar_OH": "phenol", "Ar_COO": "aromatic carboxylate",
    "Ar_sulfide": "aromatic sulfide", "aniline": "aniline", "amide": "amide",
    "benzene": "benzene ring", "bicyclic": "bicyclic system", "ketone": "ketone",
    "ketone_Topliss": "ketone (Topliss)", "ether": "ether", "ester": "ester",
    "halogen": "halogen", "imidazole": "imidazole", "pyridine": "pyridine",
    "nitro": "nitro", "nitro_arom": "aromatic nitro", "sulfonamd": "sulfonamide",
    "quatN": "quaternary nitrogen", "guanido": "guanidine", "imine": "imine",
    "alkyl_halide": "alkyl halide", "allylic_oxid": "allylic oxidation site",
    "C_O": "carbonyl", "C_O_noCOO": "carbonyl other than a carboxylate",
    "COO": "carboxylate", "COO2": "carboxylate (alternate pattern)",
    "aryl_methyl": "aryl methyl", "unbrch_alkane": "unbranched alkane chain",
    "para_hydroxylation": "para-hydroxylation site", "methoxy": "methoxy",
    "phenol": "phenol", "phenol_noOrthoHbond": "phenol without an ortho hydrogen bond",
    "Al_OH": "aliphatic hydroxyl", "Al_OH_noTert": "aliphatic hydroxyl, not tertiary",
    "Al_COO": "aliphatic carboxylate", "piperzine": "piperazine", "piperdine": "piperidine",
    "morpholine": "morpholine", "furan": "furan", "thiophene": "thiophene",
    "oxazole": "oxazole", "thiazole": "thiazole", "pyrrole": "pyrrole",
    "tetrazole": "tetrazole", "triazole": "triazole", "azo": "azo",
    "hdrzine": "hydrazine", "hdrzone": "hydrazone", "nitrile": "nitrile",
    "urea": "urea", "epoxide": "epoxide", "lactone": "lactone", "lactam": "lactam",
    "sulfide": "sulfide", "sulfone": "sulfone", "aldehyde": "aldehyde",
    "priamide": "primary amide", "term_acetylene": "terminal alkyne",
    "dihydropyridine": "dihydropyridine", "benzodiazepine": "benzodiazepine",
    "phos_acid": "phosphoric acid", "phos_ester": "phosphate ester",
    "nitroso": "nitroso", "N_O": "N-oxide", "imide": "imide", "oxime": "oxime",
    "thiocyan": "thiocyanate", "isocyan": "isocyanate", "isothiocyan": "isothiocyanate",
    "diazo": "diazo", "azide": "azide", "barbitur": "barbiturate", "amidine": "amidine",
    "Nhpyrrole": "pyrrole N-H", "SH": "thiol", "halogen_arom": "aromatic halogen",
    "aryl_halide": "aryl halide", "HOCCN": "beta-amino alcohol",
    "Imine": "imine", "ketone_topliss": "ketone (Topliss)",
}


def readable(term: str) -> tuple[str, str]:
    """A short name and a sentence for any term the model carries."""
    if term in EXPLICIT:
        return EXPLICIT[term]

    m = _VSA.match(term)
    if m:
        fam, n = m.group(1), m.group(2)
        label, body = _VSA_FAMILIES[fam]
        return (f"surface in {label} bin {n}",
                f"the solvent-accessible surface area carried by {body.format(n=n)}")

    m = _VSA_ESTATE.match(term)
    if m:
        n = m.group(1)
        return (f"electronic state in surface bin {n}",
                "the summed electrotopological state of atoms whose surface-area contribution "
                f"falls in bin {n} — a joint read on charge character and exposure")

    m = _BCUT.match(term)
    if m:
        prop, end = _BCUT_PROP.get(m.group(1), m.group(1)), m.group(2)
        side = "highest" if end == "HI" else "lowest"
        return (f"{side} {prop} eigenvalue",
                f"a Burden matrix eigenvalue weighted by {prop} — the {side} one, which picks "
                "out the most extreme such atom in the connected structure")

    m = _CHI.match(term)
    if m:
        order, kind = m.group(1), m.group(2)
        extra = {"n": ", simple", "v": ", valence-weighted", "": ""}[kind]
        return (f"connectivity index {order}{kind}",
                f"a chi connectivity index of order {order}{extra} — branching and skeleton shape")

    if term.startswith("Chi"):
        return ("connectivity index", "a chi connectivity index — branching and skeleton shape")

    m = _FR.match(term)
    if m:
        what = _FR_READABLE.get(m.group(1), m.group(1).replace("_", " "))
        return (f"{what} groups", f"a count of {what} groups in the molecule")

    m = _NUM.match(term)
    if m:
        what = re.sub(r"(?<!^)(?=[A-Z])", " ", m.group(1)).lower()
        return (what, f"a count of {what}")

    return (term, "an RDKit molecular descriptor")


def short(term: str) -> str:
    return readable(term)[0]


def sentence(term: str) -> str:
    return readable(term)[1]


def label(term: str) -> str:
    """Readable name with the code name after it, as a figure axis wants (rule 5.6)."""
    name = short(term)
    return name if name == term else f"{name} ({term})"
