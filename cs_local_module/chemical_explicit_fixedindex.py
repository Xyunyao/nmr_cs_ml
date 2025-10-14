"""
Explicit per-atom names for all amino acids with fixed atom index positions.
Supports protonation states and padding by global atom name index.
"""

from typing import Dict, List, Optional
import torch
import math

# ---------------------------------------------------------------------
# 1) Define raw atom lists per residue (as before)
# ---------------------------------------------------------------------
_raw: Dict[str, List[str]] = {
    "ALA":  ["N","H","CA","HA","CB","HB1","HB2","HB3","C","O"],
    "ASN":  ["N","H","CA","HA","CB","HB2","HB3","CG","OD1","ND2","HD21","HD22","C","O"],
    "GLN":  ["N","H","CA","HA","CB","HB2","HB3","CG","HG2","HG3","CD","OE1","NE2","HE21","HE22","C","O"],
    "GLY":  ["N","H","CA","HA2","HA3","C","O"],
    "ILE":  ["N","H","CA","HA","CB","HB","CG1","HG12","HG13","CG2","HG21","HG22","HG23","CD1","HD11","HD12","HD13","C","O"],
    "LEU":  ["N","H","CA","HA","CB","HB2","HB3","CG","HG","CD1","HD11","HD12","HD13","CD2","HD21","HD22","HD23","C","O"],
    "MET":  ["N","H","CA","HA","CB","HB2","HB3","CG","HG2","HG3","SD","CE","HE1","HE2","HE3","C","O"],
    "PHE":  ["N","H","CA","HA","CB","HB2","HB3","CG","CD1","HD1","CD2","HD2","CE1","HE1","CE2","HE2","CZ","HZ","C","O"],
    "PRO":  ["N",None,"CA","HA","CB","HB2","HB3","CG","HG2","HG3","CD","HD2","HD3","C","O"],
    "SER":  ["N","H","CA","HA","CB","HB2","HB3","OG","HG","C","O"],
    "THR":  ["N","H","CA","HA","CB","HB","OG1","HG1","CG2","HG21","HG22","HG23","C","O"],
    "TRP":  ["N","H","CA","HA","CB","HB2","HB3","CG","CD1","HD1","CD2","NE1","HE1","CE2","CE3","CZ2","CZ3","CH2","C","O"],
    "TYR":  ["N","H","CA","HA","CB","HB2","HB3","CG","CD1","HD1","CD2","HD2","CE1","HE1","CE2","HE2","CZ","OH","HH","C","O"],
    "VAL":  ["N","H","CA","HA","CB","HB","CG1","HG11","HG12","HG13","CG2","HG21","HG22","HG23","C","O"],

    # Ionizable residues
    "ASP": ["N","H","CA","HA","CB","HB2","HB3","CG","OD1","OD2","C","O"],
    "ASH": ["N","H","CA","HA","CB","HB2","HB3","CG","OD1","OD2","HD2","C","O"],
    "GLU": ["N","H","CA","HA","CB","HB2","HB3","CG","HG2","HG3","CD","OE1","OE2","C","O"],
    "GLH": ["N","H","CA","HA","CB","HB2","HB3","CG","HG2","HG3","CD","OE1","OE2","HE2","C","O"],
    "CYS": ["N","H","CA","HA","CB","HB2","HB3","SG","HG","C","O"],
    "CYM": ["N","H","CA","HA","CB","HB2","HB3","SG","C","O"],
    "LYS": ["N","H","CA","HA","CB","HB2","HB3","CG","HG2","HG3","CD","HD2","HD3","CE","HE2","HE3","NZ","HZ1","HZ2","HZ3","C","O"],
    "LYD": ["N","H","CA","HA","CB","HB2","HB3","CG","HG2","HG3","CD","HD2","HD3","CE","HE2","HE3","NZ","C","O"],
    "ARG": ["N","H","CA","HA","CB","HB2","HB3","CG","HG2","HG3","CD","HD2","HD3","NE","HE","CZ","NH1","HH11","HH12","NH2","HH21","HH22","C","O"],
    "ARN": ["N","H","CA","HA","CB","HB2","HB3","CG","HG2","HG3","CD","HD2","HD3","NE","C","O"],
    "HIS": ["N","H","CA","HA","CB","HB2","HB3","CG","ND1","CD2","CE1","NE2","C","O"],
    "HID": ["N","H","CA","HA","CB","HB2","HB3","CG","ND1","HD1","CD2","CE1","NE2","C","O"],
    "HIE": ["N","H","CA","HA","CB","HB2","HB3","CG","ND1","CD2","CE1","NE2","HE2","C","O"],
    "HIP": ["N","H","CA","HA","CB","HB2","HB3","CG","ND1","HD1","CD2","CE1","NE2","HE2","C","O"],

    # Special placeholders
    "UNK": ["N","H","CA","HA","C","O"],
    "MASK": ["N","H","CA","HA","C","O"],
}

# ---------------------------------------------------------------------
# 2) Build global atom index (union of all atom names)
# ---------------------------------------------------------------------
global_atoms = sorted({a for atoms in _raw.values() for a in atoms if a is not None})
ATOM_INDEX = {a: i for i, a in enumerate(global_atoms)}
N_GLOBAL_ATOMS = len(global_atoms)

# ---------------------------------------------------------------------
# 3) Build fixed-length representation for each residue
# ---------------------------------------------------------------------
RES_ATOM_MAP: Dict[str, List[Optional[str]]] = {}
for res, atoms in _raw.items():
    arr = [None] * N_GLOBAL_ATOMS
    for a in atoms:
        if a is not None and a in ATOM_INDEX:
            arr[ATOM_INDEX[a]] = a
    RES_ATOM_MAP[res] = arr

# ---------------------------------------------------------------------
# 4) Helper utilities
# ---------------------------------------------------------------------
def get_residue_atom_mask(res: str) -> torch.Tensor:
    arr = RES_ATOM_MAP.get(res, RES_ATOM_MAP["UNK"])
    return torch.tensor([1.0 if a else 0.0 for a in arr])

def get_residue_atom_names(res: str) -> List[Optional[str]]:
    return RES_ATOM_MAP.get(res, RES_ATOM_MAP["UNK"])

def build_batch_masks(resnames: List[str]) -> torch.Tensor:
    return torch.stack([get_residue_atom_mask(r) for r in resnames])

# ---------------------------------------------------------------------
# 5) Atom-type (elemental) encoding
# ---------------------------------------------------------------------
def atom_to_element(atom: Optional[str]) -> str:
    if atom is None: return "None"
    if atom.startswith("H"): return "H"
    if atom.startswith("C"): return "C"
    if atom.startswith("N"): return "N"
    if atom.startswith("O"): return "O"
    if atom.startswith("S"): return "S"
    return "X"

ELEMENTS = ["C","N","O","S","H","X","None"]
ELEMENT_TO_IDX = {e: i for i, e in enumerate(ELEMENTS)}

def build_element_onehot_table() -> torch.Tensor:
    """[N_global_atoms, n_elements] one-hot encoding by element type"""
    table = torch.zeros(N_GLOBAL_ATOMS, len(ELEMENTS))
    for atom, idx in ATOM_INDEX.items():
        el = atom_to_element(atom)
        table[idx, ELEMENT_TO_IDX[el]] = 1.0
    return table


# ---------------------------------------------------------------------
# 6) Coordinate alignment utilities
# ---------------------------------------------------------------------
def align_coords(resname: str, atom_coords: Dict[str, List[float]], missing_value: float = math.nan) -> torch.Tensor:
    """
    Align atom coordinates to the fixed atom index layout.

    Args:
        resname: residue name (e.g., 'HIS', 'ASH', 'LYS')
        atom_coords: dict {atom_name: [x, y, z]} (e.g., from PDB)
        missing_value: value to fill for missing atoms (default nan)

    Returns:
        torch.Tensor of shape [N_global_atoms, 3]
    """
    arr = torch.full((N_GLOBAL_ATOMS, 3), missing_value, dtype=torch.float32)
    atoms = RES_ATOM_MAP.get(resname, RES_ATOM_MAP["UNK"])
    for a in atoms:
        if a is not None and a in atom_coords:
            arr[ATOM_INDEX[a]] = torch.tensor(atom_coords[a], dtype=torch.float32)
    return arr

def align_batch_coords(resnames: List[str], atom_coord_list: List[Dict[str, List[float]]],
                       missing_value: float = math.nan) -> torch.Tensor:
    """
    Batch version of align_coords.

    Args:
        resnames: list of residue names
        atom_coord_list: list of dicts, each {atom_name: [x,y,z]}
        missing_value: value for missing atoms

    Returns:
        torch.Tensor [N_res, N_global_atoms, 3]
    """
    assert len(resnames) == len(atom_coord_list)
    tensors = [align_coords(r, c, missing_value) for r, c in zip(resnames, atom_coord_list)]
    return torch.stack(tensors, dim=0)

