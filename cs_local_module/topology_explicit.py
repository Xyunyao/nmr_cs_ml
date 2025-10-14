# step 2. build topology file for differnt bone types
# topology_explicit.py
# Canonical amino-acid topology dictionary (explicit hydrogens, PDB naming)
# Bond types: "single", "double", "aromatic"
#
# Keys: residue names (three-letter uppercase or variant names)
# Values: list of tuples (atom_name_1, atom_name_2, bond_type)

TOPOLOGY = {
    # -------------------------
    # Alanine
    # -------------------------
    "ALA": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("N", "H", "single"),
        ("CA", "HA", "single"),
        ("CB", "HB1", "single"),
        ("CB", "HB2", "single"),
        ("CB", "HB3", "single"),
    ],

    # -------------------------
    # Arginine (protonated)
    # -------------------------
    "ARG": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("CB", "CG", "single"),
        ("CG", "CD", "single"),
        ("CD", "NE", "single"),
        ("NE", "CZ", "double"),
        ("CZ", "NH1", "single"),
        ("CZ", "NH2", "single"),
        # hydrogens
        ("N", "H", "single"),
        ("CA", "HA", "single"),
        ("CB", "HB2", "single"),
        ("CB", "HB3", "single"),
        ("CG", "HG2", "single"),
        ("CG", "HG3", "single"),
        ("CD", "HD2", "single"),
        ("CD", "HD3", "single"),
        ("NE", "HE", "single"),
        ("NH1", "HH11", "single"),
        ("NH1", "HH12", "single"),
        ("NH2", "HH21", "single"),
        ("NH2", "HH22", "single"),
    ],

    # -------------------------
    # Arginine neutral variant (rare)
    # -------------------------
    "ARN": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("CB", "CG", "single"),
        ("CG", "CD", "single"),
        ("CD", "NE", "single"),
        # hydrogens
        ("N", "H", "single"),
        ("CA", "HA", "single"),
        ("CB", "HB2", "single"),
        ("CB", "HB3", "single"),
        ("CG", "HG2", "single"),
        ("CG", "HG3", "single"),
        ("CD", "HD2", "single"),
        ("CD", "HD3", "single"),
    ],

    # -------------------------
    # Asparagine
    # -------------------------
    "ASN": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("CB", "CG", "single"),
        ("CG", "OD1", "double"),
        ("CG", "ND2", "single"),
        # hydrogens
        ("N", "H", "single"),
        ("CA", "HA", "single"),
        ("CB", "HB2", "single"),
        ("CB", "HB3", "single"),
        ("ND2", "HD21", "single"),
        ("ND2", "HD22", "single"),
    ],

    # -------------------------
    # Aspartate (deprotonated)
    # -------------------------
    "ASP": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("CB", "CG", "single"),
        ("CG", "OD1", "double"),
        ("CG", "OD2", "single"),
        # hydrogens on backbone and CB
        ("N", "H", "single"),
        ("CA", "HA", "single"),
        ("CB", "HB2", "single"),
        ("CB", "HB3", "single"),
    ],

    # -------------------------
    # Aspartic acid protonated (ASH)
    # -------------------------
    "ASH": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("CB", "CG", "single"),
        ("CG", "OD1", "double"),
        ("CG", "OD2", "single"),
        # proton on OD2 making COOH
        ("OD2", "HD2", "single"),
        # hydrogens on backbone and CB
        ("N", "H", "single"),
        ("CA", "HA", "single"),
        ("CB", "HB2", "single"),
        ("CB", "HB3", "single"),
    ],

    # -------------------------
    # Cysteine (thiol)
    # -------------------------
    "CYS": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("CB", "SG", "single"),
        # hydrogens
        ("N", "H", "single"),
        ("CA", "HA", "single"),
        ("CB", "HB2", "single"),
        ("CB", "HB3", "single"),
        ("SG", "HG", "single"),
    ],

    # -------------------------
    # Cysteine deprotonated thiolate (CYM)
    # -------------------------
    "CYM": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("CB", "SG", "single"),
        # hydrogens only backbone / CB
        ("N", "H", "single"),
        ("CA", "HA", "single"),
        ("CB", "HB2", "single"),
        ("CB", "HB3", "single"),
        # no SG-H bond
    ],

    # -------------------------
    # Glutamine
    # -------------------------
    "GLN": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("CB", "CG", "single"),
        ("CG", "CD", "single"),
        ("CD", "OE1", "double"),
        ("CD", "NE2", "single"),
        # hydrogens
        ("N", "H", "single"),
        ("CA", "HA", "single"),
        ("CB", "HB2", "single"),
        ("CB", "HB3", "single"),
        ("CG", "HG2", "single"),
        ("CG", "HG3", "single"),
        ("NE2", "HE21", "single"),
        ("NE2", "HE22", "single"),
    ],

    # -------------------------
    # Glutamate (deprotonated)
    # -------------------------
    "GLU": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("CB", "CG", "single"),
        ("CG", "CD", "single"),
        ("CD", "OE1", "double"),
        ("CD", "OE2", "single"),
        # hydrogens
        ("N", "H", "single"),
        ("CA", "HA", "single"),
        ("CB", "HB2", "single"),
        ("CB", "HB3", "single"),
        ("CG", "HG2", "single"),
        ("CG", "HG3", "single"),
    ],

    # -------------------------
    # Glutamic acid protonated (GLH)
    # -------------------------
    "GLH": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("CB", "CG", "single"),
        ("CG", "CD", "single"),
        ("CD", "OE1", "double"),
        ("CD", "OE2", "single"),
        # proton on OE2
        ("OE2", "HE2", "single"),
        # hydrogens
        ("N", "H", "single"),
        ("CA", "HA", "single"),
        ("CB", "HB2", "single"),
        ("CB", "HB3", "single"),
        ("CG", "HG2", "single"),
        ("CG", "HG3", "single"),
    ],

    # -------------------------
    # Glycine
    # -------------------------
    "GLY": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        # glycine has two HA atoms
        ("N", "H", "single"),
        ("CA", "HA2", "single"),
        ("CA", "HA3", "single"),
    ],

    # -------------------------
    # Histidine generic (no ring protons)
    # -------------------------
    "HIS": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("CB", "CG", "single"),
        # imidazole ring connectivity
        ("CG", "ND1", "single"),
        ("ND1", "CE1", "single"),
        ("CE1", "NE2", "single"),
        ("NE2", "CD2", "single"),
        ("CD2", "CG", "single"),
        # hydrogens
        ("N", "H", "single"),
        ("CA", "HA", "single"),
        ("CB", "HB2", "single"),
        ("CB", "HB3", "single"),
        ("CE1", "HE1", "single"),
    ],

    # -------------------------
    # Histidine delta-protonated (HID) - proton on ND1 (HD1)
    # -------------------------
    "HID": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("CB", "CG", "single"),
        ("CG", "ND1", "single"),
        ("ND1", "HD1", "single"),
        ("ND1", "CE1", "single"),
        ("CE1", "NE2", "single"),
        ("NE2", "CD2", "single"),
        ("CD2", "CG", "single"),
        # hydrogens
        ("N", "H", "single"),
        ("CA", "HA", "single"),
        ("CB", "HB2", "single"),
        ("CB", "HB3", "single"),
        ("CE1", "HE1", "single"),
    ],

    # -------------------------
    # Histidine epsilon-protonated (HIE) - proton on NE2 (HE2)
    # -------------------------
    "HIE": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("CB", "CG", "single"),
        ("CG", "ND1", "single"),
        ("ND1", "CE1", "single"),
        ("CE1", "NE2", "single"),
        ("NE2", "HE2", "single"),
        ("NE2", "CD2", "single"),
        ("CD2", "CG", "single"),
        # hydrogens
        ("N", "H", "single"),
        ("CA", "HA", "single"),
        ("CB", "HB2", "single"),
        ("CB", "HB3", "single"),
        ("CE1", "HE1", "single"),
    ],

    # -------------------------
    # Histidine doubly protonated (HIP)
    # -------------------------
    "HIP": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("CB", "CG", "single"),
        ("CG", "ND1", "single"),
        ("ND1", "HD1", "single"),
        ("ND1", "CE1", "single"),
        ("CE1", "NE2", "single"),
        ("NE2", "HE2", "single"),
        ("NE2", "CD2", "single"),
        ("CD2", "CG", "single"),
        # hydrogens
        ("N", "H", "single"),
        ("CA", "HA", "single"),
        ("CB", "HB2", "single"),
        ("CB", "HB3", "single"),
        ("CE1", "HE1", "single"),
    ],

    # -------------------------
    # Isoleucine
    # -------------------------
    "ILE": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("CB", "CG1", "single"),
        ("CB", "CG2", "single"),
        ("CG1", "CD1", "single"),
        # hydrogens
        ("N", "H", "single"),
        ("CA", "HA", "single"),
        ("CB", "HB", "single"),
        ("CG1", "HG12", "single"),
        ("CG1", "HG13", "single"),
        ("CG2", "HG2", "single"),
        ("CD1", "HD11", "single"),
        ("CD1", "HD12", "single"),
        ("CD1", "HD13", "single"),
    ],

    # -------------------------
    # Leucine
    # -------------------------
    "LEU": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("CB", "CG", "single"),
        ("CG", "CD1", "single"),
        ("CG", "CD2", "single"),
        # hydrogens
        ("N", "H", "single"),
        ("CA", "HA", "single"),
        ("CB", "HB2", "single"),
        ("CB", "HB3", "single"),
        ("CG", "HG", "single"),
        ("CD1", "HD11", "single"),
        ("CD1", "HD12", "single"),
        ("CD1", "HD13", "single"),
        ("CD2", "HD21", "single"),
        ("CD2", "HD22", "single"),
        ("CD2", "HD23", "single"),
    ],

    # -------------------------
    # Lysine protonated (LYS)
    # -------------------------
    "LYS": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("CB", "CG", "single"),
        ("CG", "CD", "single"),
        ("CD", "CE", "single"),
        ("CE", "NZ", "single"),
        # hydrogens
        ("N", "H", "single"),
        ("CA", "HA", "single"),
        ("CB", "HB2", "single"),
        ("CB", "HB3", "single"),
        ("CG", "HG2", "single"),
        ("CG", "HG3", "single"),
        ("CD", "HD2", "single"),
        ("CD", "HD3", "single"),
        ("CE", "HE2", "single"),
        ("CE", "HE3", "single"),
        ("NZ", "HZ1", "single"),
        ("NZ", "HZ2", "single"),
        ("NZ", "HZ3", "single"),
    ],

    # -------------------------
    # Lysine deprotonated (neutral-ish) (LYD)
    # -------------------------
    "LYD": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("CB", "CG", "single"),
        ("CG", "CD", "single"),
        ("CD", "CE", "single"),
        ("CE", "NZ", "single"),
        # hydrogens (no NZ hydrogens)
        ("N", "H", "single"),
        ("CA", "HA", "single"),
        ("CB", "HB2", "single"),
        ("CB", "HB3", "single"),
        ("CG", "HG2", "single"),
        ("CG", "HG3", "single"),
        ("CD", "HD2", "single"),
        ("CD", "HD3", "single"),
        ("CE", "HE2", "single"),
        ("CE", "HE3", "single"),
    ],

    # -------------------------
    # Methionine
    # -------------------------
    "MET": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("CB", "CG", "single"),
        ("CG", "SD", "single"),
        ("SD", "CE", "single"),
        # hydrogens
        ("N", "H", "single"),
        ("CA", "HA", "single"),
        ("CB", "HB2", "single"),
        ("CB", "HB3", "single"),
        ("CG", "HG2", "single"),
        ("CG", "HG3", "single"),
        ("CE", "HE1", "single"),
        ("CE", "HE2", "single"),
        ("CE", "HE3", "single"),
    ],

    # -------------------------
    # Phenylalanine
    # -------------------------
    "PHE": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("CB", "CG", "single"),
        # aromatic ring (use "aromatic")
        ("CG", "CD1", "aromatic"),
        ("CD1", "CE1", "aromatic"),
        ("CE1", "CZ", "aromatic"),
        ("CZ", "CE2", "aromatic"),
        ("CE2", "CD2", "aromatic"),
        ("CD2", "CG", "aromatic"),
        # hydrogens
        ("N", "H", "single"),
        ("CA", "HA", "single"),
        ("CB", "HB2", "single"),
        ("CB", "HB3", "single"),
        ("CD1", "HD1", "single"),
        ("CD2", "HD2", "single"),
        ("CE1", "HE1", "single"),
        ("CE2", "HE2", "single"),
        ("CZ", "HZ", "single"),
    ],

    # -------------------------
    # Proline
    # -------------------------
    "PRO": [
        # Proline: N is bonded to CD (part of ring)
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("CB", "CG", "single"),
        ("CG", "CD", "single"),
        ("CD", "N", "single"),
        # hydrogens (note N has no H in proline's peptide internal forms)
        ("CA", "HA", "single"),
        ("CB", "HB2", "single"),
        ("CB", "HB3", "single"),
        ("CG", "HG2", "single"),
        ("CG", "HG3", "single"),
        ("CD", "HD2", "single"),
        ("CD", "HD3", "single"),
    ],

    # -------------------------
    # Serine
    # -------------------------
    "SER": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("CB", "OG", "single"),
        # hydrogens
        ("N", "H", "single"),
        ("CA", "HA", "single"),
        ("CB", "HB2", "single"),
        ("CB", "HB3", "single"),
        ("OG", "HG", "single"),
    ],

    # -------------------------
    # Threonine
    # -------------------------
    "THR": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("CB", "OG1", "single"),
        ("CB", "CG2", "single"),
        # hydrogens
        ("N", "H", "single"),
        ("CA", "HA", "single"),
        ("CB", "HB", "single"),
        ("OG1", "HG1", "single"),
        ("CG2", "HG21", "single"),
        ("CG2", "HG22", "single"),
        ("CG2", "HG23", "single"),
    ],

    # -------------------------
    # Tryptophan (indole, part aromatic)
    # -------------------------
    "TRP": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("CB", "CG", "single"),
        # indole ring partial aromatic listing
        ("CG", "CD1", "aromatic"),
        ("CD1", "NE1", "aromatic"),
        ("NE1", "CE2", "aromatic"),
        ("CE2", "CD2", "aromatic"),
        ("CD2", "CG", "aromatic"),
        ("CE3", "CZ3", "aromatic"),
        ("CZ3", "CH2", "aromatic"),
        ("CH2", "CZ2", "aromatic"),
        ("CZ2", "CE3", "aromatic"),
        # hydrogens & other bonds
        ("N", "H", "single"),
        ("CA", "HA", "single"),
        ("CB", "HB2", "single"),
        ("CB", "HB3", "single"),
        ("CD1", "HD1", "single"),
        ("NE1", "HE1", "single"),
        ("CH2", "HH", "single"),
    ],

    # -------------------------
    # Tyrosine
    # -------------------------
    "TYR": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("CB", "CG", "single"),
        # aromatic ring similar to PHE
        ("CG", "CD1", "aromatic"),
        ("CD1", "CE1", "aromatic"),
        ("CE1", "CZ", "aromatic"),
        ("CZ", "CE2", "aromatic"),
        ("CE2", "CD2", "aromatic"),
        ("CD2", "CG", "aromatic"),
        # hydroxyl on CZ
        ("CZ", "OH", "single"),
        ("OH", "HH", "single"),
        # hydrogens
        ("N", "H", "single"),
        ("CA", "HA", "single"),
        ("CB", "HB2", "single"),
        ("CB", "HB3", "single"),
        ("CD1", "HD1", "single"),
        ("CD2", "HD2", "single"),
        ("CE1", "HE1", "single"),
        ("CE2", "HE2", "single"),
    ],

    # -------------------------
    # Valine
    # -------------------------
    "VAL": [
        ("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        ("CA", "CB", "single"),
        ("CB", "CG1", "single"),
        ("CB", "CG2", "single"),
        # hydrogens
        ("N", "H", "single"),
        ("CA", "HA", "single"),
        ("CB", "HB", "single"),
        ("CG1", "HG11", "single"),
        ("CG1", "HG12", "single"),
        ("CG1", "HG13", "single"),
        ("CG2", "HG21", "single"),
        ("CG2", "HG22", "single"),
        ("CG2", "HG23", "single"),
    ],

    # -------------------------
    # Phenylalanine (duplicated above for completeness)
    # -------------------------
    # (already included as PHE)

    # -------------------------
    # Additional canonical residues (explicit)
    # -------------------------
    # Leu, Ile, Met, etc already included above; PHE/TRP/TYR included.
    # GLU/GLH/GLN already added.

    # -------------------------
    # UNK and MASK placeholders: () minimal backbone)
    # -------------------------
    "UNK": [("N", "CA", "single"),
        ("CA", "C", "single"),
        ("C", "O", "double"),
        # hydrogens
        ("N", "H", "single"),
        ("CA", "HA", "single")],
    "MASK": [],
}

# For convenience, expose function to get bonds for a residue (returns empty list if not found)
def get_topology(resname: str):
    return TOPOLOGY.get(resname, [])

# Optionally expose the set of unique bond types:
def unique_bond_types():
    s = set()
    for bonds in TOPOLOGY.values():
        for _, _, b in bonds:
            s.add(b)
    return sorted(list(s))

