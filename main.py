import argparse
import json
import logging
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import Draw

from src.parametrize import parametrize_molecule
from src.charges import compare_charges
from src.validate import get_openmm_energy, check_gromacs_energy
from src.report import generate_html_report


def setup_logging(log_path: Path) -> None:
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
        handlers=[
            logging.FileHandler(log_path, mode="w", encoding="utf-8"),
            logging.StreamHandler()
        ]
    )


def main():
    parser = argparse.ArgumentParser(description="Автоматическая параметризация лигандов OpenFF -> Gromacs")
    parser.add_argument("--input", type=Path, default=Path("example.sdf"), help="Входной SDF файл")
    parser.add_argument("--output", type=Path, default=Path("output_test"), help="Папка для результатов")
    parser.add_argument("--charges", choices=["am1bcc", "gasteiger"], default="am1bcc", help="Метод зарядов для топологии")
    parser.add_argument("--validate-first", type=int, default=0, help="Сколько первых молекул проверять по энергии OpenMM vs Gromacs")
    args = parser.parse_args()

    args.output.mkdir(parents=True, exist_ok=True)
    images_dir = args.output / "images"
    images_dir.mkdir(exist_ok=True)

    setup_logging(Path("pipeline.log"))
    logging.info(f"Запуск обработки файла: {args.input}")

    supplier = Chem.SDMolSupplier(str(args.input), removeHs=False)
    results = []

    for idx, mol in enumerate(supplier, start=1):
        if mol is None:
            logging.warning(f"Запись #{idx}: не удалось прочитать молекулу из SDF")
            continue

        raw_name = mol.GetProp("_Name") if mol.HasProp("_Name") and mol.GetProp("_Name").strip() else f"mol_{idx}"
        folder_name = f"{idx:02d}_{raw_name}"
        mol_dir = args.output / folder_name
        mol_dir.mkdir(parents=True, exist_ok=True)

        # Сохранение 2D-структуры
        img_rel_path = f"images/{folder_name}.png"
        mol_2d = Chem.RemoveHs(Chem.Mol(mol))
        Chem.rdDepictor.Compute2DCoords(mol_2d)
        Draw.MolToFile(mol_2d, str(args.output / img_rel_path), size=(240, 180))

        try:
            system, positions = parametrize_molecule(mol, mol_dir, charge_method=args.charges)
            charge_stats = compare_charges(mol)

            energy_diff = None
            if args.validate_first == 0 or idx <= args.validate_first:
                ref_energy = get_openmm_energy(system, positions)
                energy_diff = check_gromacs_energy(mol_dir / "topol.top", mol_dir / "conf.gro", ref_energy)
                logging.info(f"[{folder_name}] Проверка энергии OpenMM vs GMX: ΔE = {energy_diff:.2e} кДж/моль")

            results.append({
                "name": raw_name,
                "folder": folder_name,
                "status": "OK",
                "max_diff": charge_stats["max_diff"],
                "rmsd": charge_stats["rmsd"],
                "energy_diff": energy_diff,
                "image": img_rel_path
            })
            logging.info(f"[{folder_name}] Успешно: Max|Δq|={charge_stats['max_diff']:.4f}, RMSD={charge_stats['rmsd']:.4f}")

        except Exception as e:
            logging.error(f"[{folder_name}] Ошибка параметризации: {e}", exc_info=True)
            results.append({
                "name": raw_name,
                "folder": folder_name,
                "status": f"ERROR: {e}",
                "max_diff": None,
                "rmsd": None,
                "energy_diff": None,
                "image": img_rel_path
            })

    json_path = args.output / "results.json"
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)

    report_path = args.output / "report.html"
    generate_html_report(results, report_path)
    logging.info(f"Готово! Отчёт сохранён в {report_path}, данные в {json_path}")


if __name__ == "__main__":
    main()
