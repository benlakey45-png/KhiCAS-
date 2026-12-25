"""Static checks that the Chem tool is wired into the KhiCAS F-key menus."""
import os, re, unittest

SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src")


class ChemMenuWiring(unittest.TestCase):
    def setUp(self):
        self.console = open(os.path.join(SRC, "console.cc"), encoding="latin-1").read()

    def cfgs(self):
        return re.findall(r'^\s*constexpr const char conf_standard\[\] = "(.*?)";', self.console, re.M)

    def test_chem_menu_in_every_config_variant(self):
        cfgs = self.cfgs()
        self.assertEqual(len(cfgs), 4)
        for c in cfgs:
            self.assertIn(r"F?   chem\nnomenclature\nelement\nmoles", c)

    def test_regular_menus_untouched(self):
        for c in re.findall(r'^\s*constexpr const char conf_standard\[\] = "(.*?)";', self.console, re.M):
            for item in ("simplify(", "factor(", "periodic_table", "makelist(", "python("):
                self.assertIn(item, c)

    def test_handler_present(self):
        for item in ("nomenclature", "element", "moles"):
            self.assertIn('strcmp("%s",ret)' % item, self.console)
        self.assertIn("chem_screen(", self.console)

    def test_ui_file_uses_core(self):
        ui = open(os.path.join(SRC, "chem_ui.cc")).read()
        self.assertIn("chem_nomen(", ui)
        self.assertIn("chem_element(", ui)
        self.assertIn("chem_run(", ui)
        self.assertTrue(os.path.exists(os.path.join(SRC, "chem", "chem_core.c")))


if __name__ == "__main__":
    unittest.main()
