import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

def get_charges(rdkit_mol, method):
    """
    Считает заряды через RDKit (Gasteiger) или OpenFF (AM1-BCC).
    Возвращает numpy array.
    """
    if method == "gasteiger":
        # Копируем, чтобы не портить оригинал
        mol = Chem.Mol(rdkit_mol)
        AllChem.ComputeGasteigerCharges(mol)
        charges = [float(atom.GetProp("_GasteigerCharge")) for atom in mol.GetAtoms()]
        return np.array(charges)
    
    elif method in ["am1-bcc", "am1bcc"]:
        # Используем OpenFF для AM1-BCC
        from openff.toolkit.topology import Molecule
        off_mol = Molecule.from_rdkit(rdkit_mol, allow_undefined_stereo=True)
        
        # Умная замена: AmberTools понимает только "am1bcc" (без дефиса)
        method_name = "am1bcc" if method == "am1-bcc" else method
        off_mol.assign_partial_charges(method_name)
        
        return off_mol.partial_charges.magnitude
    else:
        raise ValueError(f"Unknown charge method: {method}")

def compare_charges(charges_a, charges_b):
    """
    Возвращает метрики расхождения: max_abs_diff, rmsd.
    """
    if len(charges_a) != len(charges_b):
        return None, None
    
    diff = np.abs(charges_a - charges_b)
    max_diff = np.max(diff)
    rmsd = np.sqrt(np.mean(diff**2))
    return max_diff, rmsd
