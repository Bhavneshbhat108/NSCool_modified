"""Numerical checks of the actual Fortran KC kernel (standard library only).

Use gfortran on PATH, or set F2C and F2C_INCLUDE for a Netlib f2c build.
The f2c route compiles the translated kernel with CC; it is not a full
NSCool build or a substitute for a native Fortran cooling regression.
"""
import ctypes as C
import math
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
HC = 197.3269804
MB = (939.57, 938.27, 1115.683, 1321.71)  # n, p, Lambda, Xi
D, I = C.c_double, C.c_int


class EmissivityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory(prefix="nscool-kc-")
        cls.addClassCleanup(cls.tmp.cleanup)
        tmp = Path(cls.tmp.name)
        lib = tmp / "kernel.so"
        fc = os.environ.get("FC") or shutil.which("gfortran")
        if fc:
            subprocess.run(shlex.split(fc) + ["-shared", "-fPIC", "-O0",
                           "-fcheck=all", str(ROOT / "neutrino_kc.f"),
                           "-o", str(lib)], check=True)
            suffix = "_"
        else:
            f2c = os.environ.get("F2C") or shutil.which("f2c")
            if not f2c:
                raise RuntimeError("Install gfortran or set F2C and F2C_INCLUDE")
            subprocess.run([f2c, "-A", "-a", str(ROOT / "neutrino_kc.f")],
                           cwd=tmp, check=True)
            cc = shlex.split(os.environ.get("CC", "cc"))
            flags = ["-shared", "-fPIC", "-O0"]
            sdk = Path("/Library/Developer/CommandLineTools/SDKs/MacOSX.sdk")
            if sys.platform == "darwin" and sdk.exists():
                flags += ["-isysroot", str(sdk)]
            inc = os.environ.get("F2C_INCLUDE")
            if inc:
                flags += ["-I" + inc]
            subprocess.run(cc + flags + [str(tmp / "neutrino_kc.c"),
                           "-lm", "-o", str(lib)], check=True)
            suffix = "__"
        cls.lib = C.CDLL(str(lib))
        cls.emit = getattr(cls.lib, "kc_emissivities" + suffix)
        cls.mass = getattr(cls.lib, "kc_masses" + suffix)
        cls.allowed = getattr(cls.lib, "kc_allowed" + suffix)
        cls.flag = getattr(cls.lib, "kc_urca_flag" + suffix)

    def rates(self, mode=1, kind=1, t=1e9, theta=.5,
              kf=(2., 1.6, 1.7, 1.5), ratio=(.6, .6, .7, .8),
              ke=1.1, km=.7):
        q, err = (D * 7)(), I()
        self.emit(C.byref(I(mode)), C.byref(I(kind)), C.byref(D(t)),
                  C.byref(D(theta)), (D * 4)(*kf), (D * 4)(*ratio),
                  C.byref(D(ke)), C.byref(D(km)), q, C.byref(err))
        return list(q), err.value

    def close(self, a, b, tol=2e-12):
        self.assertTrue(math.isclose(a, b, rel_tol=tol, abs_tol=1e-100),
                        f"{a} != {b}")

    def test_mass_definitions_and_inverse(self):
        for kind, supplied in [(1, 400.), (2, 500.)]:
            md, ml, err = D(), D(), I()
            self.mass(C.byref(I(kind)), C.byref(D(300.)),
                      C.byref(D(supplied)), C.byref(md), C.byref(ml),
                      C.byref(err))
            self.assertEqual(err.value, 0)
            self.close(md.value, 400.)
            self.close(ml.value, 500.)

    def test_mass_conventions_produce_identical_rates(self):
        kf, ratios = (2., 1.6, 1.7, 1.5), (.6, .6, .7, .8)
        landau = [math.hypot(HC*k, m*r)/m
                  for k, m, r in zip(kf, MB, ratios)]
        for mode in (1, 2):
            a, ea = self.rates(mode=mode)
            b, eb = self.rates(mode=mode, kind=2, ratio=landau)
            self.assertEqual((ea, eb), (0, 0))
            for x, y in zip(a, b):
                self.close(x, y)

    def test_invalid_landau_mass_is_rejected(self):
        q, err = self.rates(kind=2, ratio=(.01, .6, .7, .8))
        self.assertEqual(err, 11)  # neutron
        self.assertEqual(q, [0.]*7)

    def test_invalid_controls_are_rejected(self):
        self.assertEqual(self.rates(mode=3)[1], 1)
        self.assertEqual(self.rates(kind=3)[1], 2)

    def test_temperature_sixth_power(self):
        for mode in (1, 2):
            a, _ = self.rates(mode=mode)
            b, _ = self.rates(mode=mode, t=2e9)
            for x, y in zip(a, b):
                self.close(y, 64*x)
        self.assertEqual(self.rates(t=0)[0], [0.]*7)

    def test_condensate_zero_and_exact_angles(self):
        zero, _ = self.rates(theta=0.)
        self.assertGreater(zero[0], 0.)
        self.assertGreater(zero[1], 0.)
        self.assertEqual(zero[2:], [0.]*5)
        a, _ = self.rates(theta=.5)
        b, _ = self.rates(theta=1.)
        factors = [(math.cos(.5)/math.cos(.25))**2,
                   (math.cos(.5)/math.cos(.25))**4]
        factors += [(math.sin(1.)/math.sin(.5))**2]*4
        factors += [(math.sin(.5)/math.sin(.25))**2]
        for x, y, factor in zip(a, b, factors):
            self.close(y, x*factor)

    def test_strict_triangle_boundaries(self):
        for momenta, expected in [((3., 2., 1.), 0), ((3., 2., 5.), 0),
                                  ((3., 2., 1.001), 1),
                                  ((3., 2., 4.999), 1),
                                  ((0., 2., 2.), 0), ((2., 2., 0.), 0)]:
            self.assertEqual(self.allowed(*[C.byref(D(x)) for x in momenta]),
                             expected)

    def test_leptons_add_and_absent_species_give_zero(self):
        both, _ = self.rates()
        electron, _ = self.rates(km=0.)
        muon, _ = self.rates(ke=0.)
        for a, b, c in zip(both, electron, muon):
            self.close(a, b+c)
        self.assertEqual(self.rates(ke=0., km=0.)[0], [0.]*7)
        absent, _ = self.rates(kf=(2., 1.6, 0., 0.))
        for index in (1, 4, 5, 6):
            self.assertEqual(absent[index], 0.)

    def test_muon_only_kinematics(self):
        # Electron momentum exceeds the triangle's upper boundary.
        q, _ = self.rates(kf=(.3, .3, .3, .3), ke=1., km=.2)
        mu, _ = self.rates(kf=(.3, .3, .3, .3), ke=0., km=.2)
        self.assertEqual(q, mu)
        self.assertTrue(all(x > 0 for x in q))
        self.assertEqual(self.flag(*[C.byref(D(x))
                                    for x in (.3, .3, 1., .2)]), 3)

    def test_nr_normalizations_from_pdf(self):
        # Rounded coefficients in Eqs.7,12,21,18,24,27,31; e branch only.
        q, err = self.rates(mode=2, ratio=(1.,)*4, theta=.8,
                            ke=140./HC, km=0.)
        coefficients = (1.67e27, .73381e26, .0579e26, .259e26,
                        .114e26, .5137e26, 1.316e27)
        angles = [math.cos(.4)**2, math.cos(.4)**4]
        angles += [math.sin(.8)**2]*4 + [math.sin(.4)**2]
        self.assertEqual(err, 0)
        for actual, coeff, angle in zip(q, coefficients, angles):
            self.close(actual, coeff*angle, tol=.002)

    def test_bb_relativistic_closed_form(self):
        q, _ = self.rates(km=0.)
        # Eq.16/19/22/25 have no mixed-baryon momentum-difference terms.
        for out, b, cv, ca, pref in [(2, 0, .5, .185, 3.104e26),
                                   (3, 1, 1., .44, 3.0957e26),
                                   (4, 2, 0., .405, 4.377e26),
                                   (5, 3, 1., .44, 6.143e26)]:
            md = MB[b]*(.6, .6, .7, .8)[b]
            ml = math.hypot(HC*(2., 1.6, 1.7, 1.5)[b], md)
            pl = 1.1*HC
            mu = math.hypot(pl, .51099895)
            bracket = (2*(cv*cv+ca*ca)*ml*ml*mu
                       + (ca*ca-cv*cv)*md*md*mu + 2*cv*ca*ml*pl*pl)
            expected = pref*.23**2*math.sin(.5)**2*bracket/(MB[b]**2*140)
            self.close(q[out], expected)

    def test_mixed_channel_reference_values(self):
        # Eqs.6,11,30 independently evaluated with 50-digit arithmetic,
        # grouping the p2^2-p1^2 and lepton p^2 coefficients separately.
        q, err = self.rates(km=0.)
        self.assertEqual(err, 0)
        for index, expected in [(0, 1.1505326037377478e27),
                                (1, 6.180413657982241e25),
                                (6, 7.321380422033380e25)]:
            self.close(q[index], expected)

    def test_relativistic_limit_at_small_momenta(self):
        args = dict(kf=(.00001,)*4, ke=.000005, km=0., ratio=(1.,)*4)
        rel, _ = self.rates(**args)
        nr, _ = self.rates(mode=2, **args)
        for x, y in zip(rel, nr):
            self.close(x, y, tol=1e-6)

    def test_current_eos_core_rows(self):
        for eos in ("Y+K_EOS-300-L65_Cat.dat",
                    "Y+K_EOS-400-L65_Cat.dat"):
            lines = (ROOT.parent / "EOS" / eos).read_text().splitlines()
            ntext, _, ncore = map(int, lines[0].split()[:3])
            for line in lines[ntext+1:ntext+1+ncore]:
                a = list(map(float, line.split()))
                def k(j):
                    return (3*math.pi**2*a[2]*abs(a[j]))**(1/3)
                for mode in (1, 2):
                    with self.subTest(eos=eos, density=a[2], mode=mode):
                        q, err = self.rates(mode=mode, theta=a[21],
                                            kf=[k(j) for j in (5, 6, 7, 11)],
                                            ratio=[a[j] for j in (14, 13, 15, 19)],
                                            ke=k(3), km=k(4))
                        self.assertEqual(err, 0)
                        self.assertTrue(all(math.isfinite(x) and x >= 0
                                            for x in q), str(q))


if __name__ == "__main__":
    unittest.main(verbosity=2)
