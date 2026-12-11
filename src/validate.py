from pathlib import Path
import openmm
from openmm import unit
import parmed as pmd


def get_openmm_energy(system: openmm.System, positions) -> float:
    """Считает потенциальную энергию (кДж/моль) для объекта OpenMM System."""
    integrator = openmm.VerletIntegrator(0.001 * unit.picoseconds)
    platform = openmm.Platform.getPlatformByName("Reference")
    context = openmm.Context(system, integrator, platform)
    context.setPositions(positions)
    state = context.getState(getEnergy=True)
    energy = state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
    del context, integrator
    return float(energy)


def check_gromacs_energy(top_path: Path, gro_path: Path, ref_energy_kj: float) -> float:
    """
    Загружает topol.top и conf.gro через ParmEd, считает энергию в OpenMM
    и возвращает абсолютную разницу |E_openmm - E_gromacs| в кДж/моль.
    """
    gmx_top = pmd.load_file(str(top_path), xyz=str(gro_path))
    gmx_system = gmx_top.createSystem(nonbondedMethod=openmm.app.NoCutoff)
    gmx_energy = get_openmm_energy(gmx_system, gmx_top.positions)
    return abs(ref_energy_kj - gmx_energy)
