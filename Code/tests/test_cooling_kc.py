"""Build and exercise KC integration without touching existing cooling outputs.

Run from Code with: python3 tests/test_cooling_kc.py
Uses the current default master and its inputs in an isolated temporary copy.
"""
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]


class CoolingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory(prefix="nscool-kc-cooling-")
        cls.addClassCleanup(cls.tmp.cleanup)
        cls.work = Path(cls.tmp.name)
        shutil.copytree(ROOT, cls.work / "Code", ignore=shutil.ignore_patterns(
            ".baseline_backups", "Results", "._*", "*.o", "*.out",
            "*.mod", "__pycache__"))
        for name in ("EOS", "I_Files"):
            shutil.copytree(ROOT.parent / name, cls.work / name,
                            ignore=shutil.ignore_patterns("._*"))
        cls.master = (ROOT.parent / "Model_1/Cool_Y+K.in").read_text()
        cls.outputs = re.findall(r"'([^']+)'",
                                cls.master.split("OUTPUT FILES:")[1])[1:]
        for name in re.findall(r"'([^']+)'", cls.master):
            src = ROOT.parent / name
            if name not in cls.outputs and src.is_file():
                dest = cls.work / name
                dest.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(src, dest)
        args = ["make", "-j2"]
        if os.environ.get("FC"):
            args.append("COMPILER=" + os.environ["FC"])
        built = subprocess.run(args, cwd=cls.work / "Code", text=True,
                               stdout=subprocess.PIPE,
                               stderr=subprocess.STDOUT, timeout=180)
        if built.returncode:
            raise RuntimeError(built.stdout)

    def run_model(self, label, controls):
        config = self.work / "Code/Data_Files/KC_PARAM.dat"
        if controls is None:
            if config.exists():
                config.unlink()
        else:
            config.write_text(controls + "\n")
        master = self.master
        outputs = []
        for old in self.outputs:
            new = "Model_1/" + label + "/" + Path(old).name
            master = master.replace(old, new)
            outputs.append(self.work / new)
        outputs[0].parent.mkdir(parents=True)
        name = "Cool_" + label + ".in"
        (self.work / "Model_1" / name).write_text(master)
        result = subprocess.run(["./NSCool.out"], cwd=self.work,
                                input=name + "\n", text=True,
                                stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, timeout=180)
        return result, outputs

    def numeric_rows(self, path):
        rows = []
        for line in path.read_text().splitlines():
            if re.match(r"^\s*\d+\s", line):
                values = [float(x.replace("D", "E")) for x in line.split()]
                self.assertTrue(all(math.isfinite(x) for x in values), line)
                rows.append(values)
        self.assertTrue(rows, str(path))
        return rows

    def check_completed(self, result, outputs, mode):
        self.assertEqual(result.returncode, 0, result.stdout[-3000:])
        self.assertIn("Done !", result.stdout)
        teff, temp, star = outputs
        for path in outputs:
            self.assertTrue(path.is_file() and path.stat().st_size > 0)
        self.assertRegex(teff.read_text(),
                         r"KC mode, mass convention:\s+" + str(mode) + r"\s+1")
        self.assertIn("L_KUNL", teff.read_text())
        self.assertIn("e_KUNL", temp.read_text())
        self.assertIn("nLKU", star.read_text())
        rows = self.numeric_rows(teff)
        profiles = self.numeric_rows(temp)
        self.assertTrue(all(len(row) == 21 for row in rows))
        self.assertTrue(all(len(row) == 22 for row in profiles))
        self.assertTrue(all(b[1] > a[1] for a, b in zip(rows, rows[1:])))
        for row in rows:
            # Printed channels are a subset of total neutrino luminosity;
            # allow the rounding of L_nu (four significant digits).
            self.assertTrue(all(x >= 0 for x in row[6:]))
            self.assertLessEqual(sum(row[6:]), row[4] * 1.002)
        if mode == 0:
            self.assertTrue(all(row[-1] == 0 for row in rows + profiles))
        else:
            self.assertGreater(max(row[-1] for row in rows), 0)
            self.assertGreater(max(row[-1] for row in profiles), 0)
        return rows

    def test_all_three_modes(self):
        runs = {}
        for mode in (0, 1, 2):
            with self.subTest(mode=mode):
                result, outputs = self.run_model("mode" + str(mode),
                                                 str(mode) + " 1")
                runs[mode] = self.check_completed(result, outputs, mode)
        self.assertNotEqual(runs[1][0][-1], runs[2][0][-1])

    def test_missing_controls_select_legacy(self):
        result, outputs = self.run_model("missing", None)
        self.check_completed(result, outputs, 0)

    def test_invalid_controls_fail(self):
        for label, value, message in (
                ("badmode", "3 1", "INU_KC must be"),
                ("badkind", "1 3", "IKC_MASS must be"),
                ("malformed", "invalid", "Cannot read KC_PARAM.dat")):
            with self.subTest(label=label):
                result, _ = self.run_model(label, value)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(message, result.stdout)
                self.assertNotIn("Done !", result.stdout)

    def test_incompatible_landau_input_fails(self):
        result, _ = self.run_model("invalid_landau", "1 2")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Invalid KC masses: zone, error", result.stdout)
        self.assertNotIn("Done !", result.stdout)


if __name__ == "__main__":
    unittest.main(verbosity=2)
