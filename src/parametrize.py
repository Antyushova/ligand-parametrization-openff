import parmed
from pathlib import Path
from openff.toolkit.topology import Molecule

def clean_name(name, i):
    if not name:
        return f"ligand_{i}"
    return "".join(c if c.isalnum() else "_" for c in name)

def parametrize_molecule(rdkit_mol, out_dir, ff, charge_method="gasteiger"):
    """
    Берет RDKit молекулу, создает папку, генерирует pdb, top, gro.
    Возвращает True (успех) или строку с ошибкой.
    """
    try:
        # RDKit -> OpenFF
        off_mol = Molecule.from_rdkit(rdkit_mol, allow_undefined_stereo=True)
        
        # Заряды
        off_mol.assign_partial_charges(charge_method)
        
        # Сохраняем PDB
        off_mol.to_file(str(out_dir / "ligand.pdb"), file_format="PDB")
        
        # Создаем OpenMM систему
        topology = off_mol.to_topology()
        system = ff.create_openmm_system(
            topology, 
            charge_from_molecules=[off_mol]
        )
        
        # Конвертируем в ParmEd Structure
        structure = parmed.openmm.load_topology(
            topology.to_openmm(),
            system,
            xyz=off_mol.conformers[0].to("nanometer").magnitude  # Явно в нм для Gromacs!
        )
        
        # Сохраняем Gromacs файлы
        structure.save(str(out_dir / "topol.top"), overwrite=True)
        structure.save(str(out_dir / "conf.gro"), overwrite=True)
        
        return True
    except Exception as e:
        return str(e)
