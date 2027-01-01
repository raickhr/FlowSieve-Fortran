"""Small, offline checks for HPC archives and numerical reports."""
import json
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from zipfile import ZipFile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common" / "python_scripts"))
import results as r

CSV = ("case,grid,diameter_km,transition_km,south_deg,north_deg,scored_cells,reference_rms,"
       "components_rms,components_max,components_percent,helmholtz_rms,helmholtz_max,helmholtz_percent,operator\n"
       "{},{}" + ",1500,5,-65,65,100,2,0.1,0.4,5,0.2,0.6,10,{}\n")
SOLVE = ("Linear solve converged due to CONVERGED_RTOL iterations 14\n"
         "PROFILE mg relative normal residual: 1.2E-12\n")
END = " Ending program\n"


class ResultsTest(unittest.TestCase):
    def test_invalid_metrics(self):
        row = CSV.format("era5", "A", "div")
        for bad in ("nan", "-1", "0.01", "inf"):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                r.filter_row(row.replace(",0.1,", f",{bad},"), "era5", "A")
        with self.assertRaises(ValueError):
            r.filter_row(row, "era5", "C")
        with self.assertRaises(ValueError):
            r.filter_row(row, "era5", "A", "curl")

    def test_missing_and_diverged(self):
        for log in ("", END * 2, "DIVERGED_ITS\n" + END, "MPI_ABORT\n" + END):
            with self.assertRaises(ValueError):
                r.check_log(log, 1)
        with self.assertRaises(ValueError):
            r.solve_rows(END, "", ["era5"], "AtoA")

    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.addCleanup(os.chdir, Path.cwd())
        os.chdir(temp.name)
        self.run_dir = Path("stellar-123.abc")
        self.run_dir.mkdir()
        (self.run_dir / "start").touch()
        (self.run_dir / "suite.out").write_text("test suite\n")

    def test_shared_logs_omit_personal_paths(self):
        transcript = self.run_dir / "suite.out"
        original = b"/Users/example/bin/tool\n/home/example/build\nexample@example.invalid\n"
        transcript.write_bytes(original)
        base = Path("tests/ERA5_test/AtoA")
        (base / "OUTPUT").mkdir(parents=True)
        (base / "flowsieve.in").write_text("InputPath='/ncrc/home2/example/data'\n")
        (base / "OUTPUT/run.out").write_text("srun -n 64 /scratch/gpfs/example/filter\n")
        data = r.collect(self.run_dir, 0, 1, 64, "srun")
        self.assertEqual(data["suite.out"], b"$HOME/bin/tool\n$HOME/build\n[redacted]\n")
        self.assertEqual(data["era5/AtoA/flowsieve.in"], b"InputPath='$HOME/data'\n")
        self.assertEqual(data["era5/AtoA/run.out"], b"srun -n 64 $SCRATCH/filter\n")
        self.assertEqual(transcript.read_bytes(), original)

    def test_failed_pack_excludes_stale_outputs(self):
        out = Path("tests/ERA5_test/AtoA/OUTPUT")
        out.mkdir(parents=True)
        stale = out / "run.out"
        stale.write_text(END)
        os.utime(stale, (1, 1))
        (out / "data.nc").touch()
        with self.assertRaises(ValueError):
            r.pack(self.run_dir, 1, 4, 384)
        with ZipFile("stellar-123.abc.zip") as z:
            self.assertIn(b"FAIL", z.read("checks.out"))
            self.assertNotIn("era5/AtoA/run.out", z.namelist())
            self.assertFalse(any(name.endswith(".nc") for name in z.namelist()))

    def test_stellar_round_trip(self):
        self.check_round_trip(4, 384, "4 allocated nodes · 384 MPI ranks")

    def test_stellar_default_allocation(self):
        self.check_round_trip(1, 64, "1 allocated node · 64 MPI ranks")

    def test_gaea_round_trip(self):
        self.run_dir = self.run_dir.rename("gaea-123.abc")
        self.check_round_trip(2, 128, "2 allocated nodes · 128 MPI ranks")

    def check_round_trip(self, nodes, ranks, layout):
        image = r.Image.new("RGB", (4, 4))
        for folder, fields, mode in r.modes():
            out = Path("tests") / folder / mode / "OUTPUT"
            plots = out / "plots"
            plots.mkdir(parents=True)
            (out / "run.out").write_text(SOLVE * len(fields) + END)
            scheme = "finite volume" if mode.endswith("C") else "conservative FD"
            rows = ["u - reconstructed u", "v - reconstructed v",
                    f"divFree_div ({scheme})", f"curlFree_curl ({scheme})"]
            table = "".join(f"{label} | 1e-9 | 2e-9 | -3e-9 | 3e-9 |\n" for label in rows)
            (out / "diangnostic.txt").write_text(table * len(fields))
            for field in fields:
                stem = {"roms": "barotropic_", "roms_sigma": "sigma_"}.get(field, "")
                for name in r.MAPS:
                    image.save(plots / f"{stem}{name}.jpg")
                if mode in ("AtoA", "CtoC"):
                    for name in ("filtering", "curl"):
                        key = f"{name}_{field}_1500km"
                        (out / f"{key}.csv").write_text(CSV.format(field, mode[0], "div" if name == "filtering" else "curl"))
                        image.save(plots / f"{key}.png")
            if mode in ("AtoA", "CtoC"):
                count = (3 if mode == "AtoA" else 9) if folder == "ROMS_test" else (2 if mode == "AtoA" else 5)
                (out / "run_filt_only_test.out").write_text((f"/bin/srun -n {ranks} solver < input\n" + END) * count)
        r.pack(self.run_dir, 0, nodes, ranks)
        archive = Path(f"{self.run_dir}.zip")
        r.review(archive, Path("reports"))
        dest = Path("reports") / self.run_dir
        self.assertEqual(len(list((dest / "figures").iterdir())), 81)
        for name, n in (("filtering", 12), ("curl", 12), ("helmholtz", 19)):
            self.assertEqual(len((dest / f"{name}.csv").read_text().splitlines()), n+1)
        with ZipFile(archive) as z:
            self.assertIn(b"PASS", z.read("checks.out"))
            data = {key: z.read(key) for key in z.namelist()}
        readme = (dest / "README.md").read_text()
        self.assertIn(layout, readme)
        self.assertTrue(readme.startswith("# FlowSieve-Fortran · "))
        self.assertIn("modified Fortran implementation", readme)
        self.assertIn("https://github.com/husseinaluie/FlowSieve", readme)
        self.assertEqual(data["README.md"].decode(), readme)
        if self.run_dir.name.startswith("stellar-"):
            # Archived Stellar runs did not record the launcher.
            meta = json.loads(data["run.json"])
            del meta["launcher"]
            data["run.json"] = json.dumps(meta).encode()
            r.report(data)
        else:
            self.assertIn("Gaea C6", (dest / "README.md").read_text())
        wrong = data.copy()
        log = "era5/AtoA/run_filt_only_test.out"
        wrong[log] = wrong[log].replace(f"-n {ranks}".encode(), b"-n 96")
        with self.assertRaisesRegex(ValueError, f"{ranks}-rank"):
            r.report(wrong)
        missing = data.copy()
        del missing["glorys/CtoC/curl_glorys_1500km.csv"]
        with self.assertRaises(ValueError):
            r.report(missing)
        self.assertIn("Curl commutation", (dest / "README.md").read_text())
        data["figures/analytical_AtoA_velocity_reconstruction.jpg"] = b"broken"
        with self.assertRaises(ValueError):
            r.report(data)


if __name__ == "__main__":
    unittest.main()
