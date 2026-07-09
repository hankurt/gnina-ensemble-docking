# GNINA ensemble docking

Dock a ligand into an **ensemble of receptor conformations** (homology models or
MD snapshots) with [GNINA](https://github.com/gnina/gnina), using the
**binding-site residues** to place the search box, then score poses by RMSD to a
reference. A parallel ensemble runner, a single-receptor redocking script, and a
config wrapper are included.

> **Scope.** The GNINA half of a larger docking project; the HADDOCK and
> AutoDock/Vina workflows are in separate repositories.

---

## Requirements

- **[GNINA](https://github.com/gnina/gnina)** (default binary name `gnina.1.3.2`; override with `-g`)
- **VMD** for the RMSD step (`calc_RMSD_lig-complex.tcl`)

No paths are hard-coded; everything is passed as options or set in the wrapper.

---

## Scripts

| Script | Purpose |
|---|---|
| [`gnina_ensemble_parallel_BS.sh`](gnina_ensemble_parallel_BS.sh) | Dock the ligand into every receptor in an ensemble, box defined by binding-site residues; fully option-driven (`-h` for help) |
| [`gnina_ensemble_parallel_BS_redock.sh`](gnina_ensemble_parallel_BS_redock.sh) | Redock into a single receptor structure |
| [`run_gnina.sh`](run_gnina.sh) | Config wrapper: set the variables at the top, then `bash run_gnina.sh` calls the ensemble script |
| [`calc_RMSD_lig-complex.tcl`](calc_RMSD_lig-complex.tcl) | VMD: ligand / complex RMSD of the docked poses vs a reference |

---

## Usage

Easiest — edit and run the wrapper:

```bash
# edit RECEPTOR_DIR, LIGAND, BS_RESIDUES, REFERENCE, ranges, ... at the top
bash run_gnina.sh
```

Or call the ensemble script directly:

```bash
bash gnina_ensemble_parallel_BS.sh \
    -r selected_best_structures \
    -l ligand.pdbqt \
    -b "10 11 12 31 57 88 123" \
    -R ref.pdb \
    -t calc_RMSD_lig-complex.tcl \
    -e 32 -n 10 -p 4 --start 0 --end 129 --cpu 8
```

Key options (`-h` for the full list): `-r` receptor dir, `-l` ligand,
`-b` binding-site residues, `-o` output dir, `-R` reference, `-e`
exhaustiveness, `-n` poses per receptor, `-p` autobox padding (Å), `-s` seed,
`--start/--end` model index range, `--minimize`, `-g` GNINA binary.

Receptor files in the ensemble directory are expected to be numbered
(`0.pdb`, `1.pdb`, …).

---

## License

MIT - see [LICENSE](LICENSE).
