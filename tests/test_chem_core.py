"""Unit tests for the Chem tool core (src/chem/chem_core.c), built with the host C compiler."""
import json, os, re, shutil, subprocess, tempfile, unittest

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..", "src")
CC = shutil.which("cc") or shutil.which("gcc") or shutil.which("clang")
ELEMENTS_MASS = {"H": 1.008, "C": 12.011, "N": 14.007, "O": 15.999, "Na": 22.990, "Cl": 35.45,
                 "S": 32.06, "Fe": 55.845, "Ag": 107.868, "Og": 294.0}


@unittest.skipUnless(CC, "no host C compiler")
class ChemCore(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.exe = os.path.join(cls.tmp, "harness")
        subprocess.run([CC, "-O1", "-Wall", "-Wextra", "-Werror", "-Wno-unused-function",
                        "-o", cls.exe, os.path.join(HERE, "chem_harness.c"),
                        os.path.join(SRC, "chem", "chem_core.c")], check=True)
        with open(os.path.join(HERE, "chem_cases.json")) as f:
            cls.cases = json.load(f)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def run_all(self, queries, tool=None):
        p = subprocess.run([self.exe] + ([tool] if tool else []), input="\n".join(queries) + "\n", capture_output=True,
                           text=True, check=True)
        outs = p.stdout.split("\n--\n")
        self.assertEqual(len(outs) - 1, len(queries))
        return outs[:-1]

    def first(self, out):
        return out.split("\n")[0]

    def test_formula_to_name(self):
        outs = self.run_all([f for f, _ in self.cases["f2n"]])
        for (f, name), out in zip(self.cases["f2n"], outs):
            with self.subTest(f=f):
                self.assertTrue(self.first(out).endswith("  =  " + name), out)

    def test_name_to_formula(self):
        outs = self.run_all([n for n, _ in self.cases["n2f"]])
        for (n, f), out in zip(self.cases["n2f"], outs):
            with self.subTest(n=n):
                self.assertTrue(self.first(out).startswith(f + "  =  "), out)

    def test_refused_inputs_never_name(self):
        for q, out in zip(self.cases["refused"], self.run_all(self.cases["refused"])):
            with self.subTest(q=q):
                self.assertNotIn("  =  ", self.first(out))

    def test_molar_mass(self):
        for sym, m in ELEMENTS_MASS.items():
            out = self.run_all([sym])[0]
            self.assertIn("molar mass %.3f" % m, out, sym)
        self.assertIn("molar mass 98.072", self.run_all(["H2SO4"])[0])
        self.assertIn("molar mass 249.677", self.run_all(["CuSO4.5H2O"])[0])
        self.assertIn("molar mass 342.132", self.run_all(["Al2(SO4)3"])[0])

    def test_moles_and_particles(self):
        out = self.run_all(["h2so4 49"])[0]
        self.assertIn("0.4996 mol", out)
        self.assertIn("3.009e23 particles", out)
        out = self.run_all(["CaCl2 5e32"])[0]
        self.assertIn("8.303e8 mol", out)
        self.assertIn("9.214e10 g", out)

    def test_lowercase_is_repaired(self):
        for typed, formula in [("co2", "CO2"), ("nacl", "NaCl"), ("nh3", "NH3"),
                               ("mg3(po4)2", "Mg3(PO4)2"), ("cuso4.5h2o", "CuSO4.5H2O")]:
            with self.subTest(typed=typed):
                self.assertTrue(self.run_all([typed])[0].startswith(formula + "  =  "))

    def test_all_118_elements_resolve(self):
        data = open(os.path.join(SRC, "chem", "chem_data.h")).read()
        flat = re.search(r'ZSYMS\[\]="(.*?)";', data).group(1)
        syms = [flat[i:i + 2].strip() for i in range(0, len(flat), 2)]
        self.assertEqual(len(syms), 119)
        outs = self.run_all(syms[1:])
        for sym, out in zip(syms[1:], outs):
            with self.subTest(sym=sym):
                self.assertTrue(out.startswith(sym + "  =  "), out)
        self.assertIn("Oganesson", outs[-1])

    def test_roman_numeral_required_for_variable_charge(self):
        out = self.run_all(["iron oxide"])[0]
        self.assertIn("roman numeral", out)

    def test_ionic_charge_mismatch_refused(self):
        out = self.run_all(["iron(II) oxide"])[0]
        self.assertTrue(out.startswith("FeO  =  iron(II) oxide"), out)
        out = self.run_all(["iron(IV) oxide"])[0]
        self.assertTrue(out.startswith("FeO2  =  iron(IV) oxide"), out)

    def test_huge_numbers_are_rejected_not_hung(self):
        outs = self.run_all(["h2so4 " + "9" * 40, "h2so4 5e999", "h2so4 1e38"])
        for o in outs:
            self.assertIn("number too large", o)

    def test_nomenclature_details(self):
        out = self.run_all(["h2o2", "nacl", "c6h12o6", "cuso4.5h2o", "co2"], "nomen")
        h2o2, nacl, glu, hyd, co2 = out
        self.assertIn("empirical HO  molecular H2O2", h2o2)
        self.assertIn("mass %: H 5.93 O 94.07", h2o2)
        self.assertIn("EN (Pauling): H 2.20 O 3.44", h2o2)
        self.assertIn("max dEN 1.24 -> polar covalent", h2o2)
        self.assertIn("max dEN 2.23 -> ionic bond", nacl)
        self.assertIn("formula unit NaCl  empirical NaCl", nacl)
        self.assertIn("no naming rule", glu)
        self.assertIn("empirical CH2O  molecular C6H12O6", glu)
        self.assertIn("atoms (21): Cu S O9 H10", hyd)
        self.assertNotIn("empirical", hyd)
        self.assertIn("max dEN 0.89 -> polar covalent", co2)

    def test_nomenclature_mass_percent_sums_to_100(self):
        for q in ["h2so4", "fe2o3", "(nh4)2co3", "al2(so4)3", "c2h6"]:
            out = self.run_all([q], "nomen")[0]
            line = out.split("mass %:")[1].split("EN (")[0]
            vals = [float(x) for x in re.findall(r"[A-Z][a-z]? ([\d.]+)", line)]
            self.assertAlmostEqual(sum(vals), 100.0, delta=0.05, msg=q)

    def test_identifier_classifies_input(self):
        cases = [("fe", "> element"), ("Fe", "> element"), ("iron", "> element"), ("26", "> element"),
                 ("c", "> element"), ("co", "> element"), ("CO", "> formula -> name"),
                 ("NO", "> formula -> name"), ("h2so4", "> formula -> name"),
                 ("sulfuric acid", "> name -> formula"), ("iron(III) oxide", "> name -> formula"),
                 ("c6h12o6", "> formula")]
        outs = self.run_all([q for q, _ in cases], "nomen")
        for (q, tag), out in zip(cases, outs):
            with self.subTest(q=q):
                self.assertEqual(out.split("\n")[0], tag, out)

    def test_identifier_case_rules(self):
        co, upper = self.run_all(["co", "CO"], "nomen")
        self.assertIn("Cobalt", co)
        self.assertIn("carbon monoxide", upper)

    def card(self, queries):
        return [o.split("\n", 1)[1] if o.startswith("> element") else o
                for o in self.run_all(queries, "nomen")]

    def test_element_card(self):
        fe, z26, og, gd = self.card(["fe", "26", "oganesson", "gd"])
        self.assertEqual(fe, z26)
        self.assertIn("Fe  =  Iron   Z=26", fe)
        self.assertIn("Fe  =  Iron   Z=26", self.run_all(["fe"], "nomen")[0])
        self.assertIn("config [Ar] 3d6 4s2", fe)
        self.assertIn("EN (Pauling) 1.83", fe)
        self.assertIn("transition metal", fe)
        self.assertIn("config [Rn] 5f14 6d10 7s2 7p6", og)
        self.assertIn("noble gas", og)
        self.assertIn("lanthanide", gd)
        self.assertIn("f-block", gd)

    def test_element_card_all_118(self):
        data = open(os.path.join(SRC, "chem", "chem_data.h")).read()
        flat = re.search(r'ZSYMS\[\]="(.*?)";', data).group(1)
        syms = [flat[i:i + 2].strip() for i in range(0, len(flat), 2)][1:]
        outs = self.card([str(z) for z in range(1, 119)])
        for z, (sym, out) in enumerate(zip(syms, outs), 1):
            with self.subTest(z=z):
                self.assertTrue(out.startswith(sym + "  =  "), out)
                self.assertIn("Z=%d" % z, out)
                self.assertIn("config ", out)

    def test_period_and_block_are_derived_correctly(self):
        want = {"h": (1, "s"), "he": (1, "s"), "li": (2, "s"), "c": (2, "p"), "fe": (4, "d"), "cs": (6, "s"),
                "ba": (6, "s"), "xe": (5, "p"), "u": (7, None), "og": (7, "p"), "rn": (6, "p"), "zn": (4, "d")}
        for q, (per, blk) in want.items():
            out = self.card([q])[0]
            with self.subTest(q=q):
                self.assertIn("period %d" % per, out)
                if blk:
                    self.assertIn("block " + blk, out)
        self.assertIn("f-block", self.card(["u"])[0])

    def test_element_bad_input(self):
        for q in ["zz", "119", "0", ""]:
            self.assertNotIn("Z=", self.card([q])[0])

    def test_empty_and_long_input_do_not_crash(self):
        outs = self.run_all(["", "   ", "x" * 150, "(" * 60, "h2so4 " + "9" * 40])
        self.assertIn("type a name", outs[0])
        self.assertEqual(len(outs), 5)


if __name__ == "__main__":
    unittest.main()
