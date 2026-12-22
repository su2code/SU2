#!/usr/bin/env python3

## \file test_config_options.py
#  \brief Unit tests of config_options.py, the check of the configuration options.
#  \version 8.6.0 "Harrier"
#
# SU2 Project Website: https://su2code.github.io
#
# The SU2 Project is maintained by the SU2 Foundation
# (http://su2foundation.org)
#
# Copyright 2012-2026, SU2 Contributors (cf. AUTHORS.md)
#
# SU2 is free software; you can redistribute it and/or
# modify it under the terms of the GNU Lesser General Public
# License as published by the Free Software Foundation; either
# version 2.1 of the License, or (at your option) any later version.
#
# SU2 is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
# Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public
# License along with SU2. If not, see <http://www.gnu.org/licenses/>.

import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import config_options as co

MACH = """
  /*!\\brief MACH_NUMBER \\n DESCRIPTION: Mach number (non-dimensional, based on the free-stream values). \\n DEFAULT: 0.0 */
  addDoubleOption("MACH_NUMBER", Mach, 0.0);
"""
CFL = """
  /*!\\brief CFL_NUMBER \\n DESCRIPTION: CFL number \\n DEFAULT: 1.25 */
  addDoubleOption("CFL_NUMBER", CFLFineGrid, 1.25);
"""
OLD = """
  /* Old option with no description */
  addBoolOption("OLD_FLAG", old_flag, false);
"""
PARSER = """
void CConfig::SetConfig_Parsing(istream& config_buffer){
  if (!option_name.compare("{name}"))
    newString.append("{name} is gone.\\n");
}
"""
PARSER_PREFIX = """
void CConfig::SetConfig_Parsing(istream& config_buffer){
  if (option_name.rfind("OLD_", 0) == 0)
    newString.append("OLD_ options were removed.\\n");
}
"""
TEMPLATE = "% Mach number\nMACH_NUMBER= 0.8\n"


def errors(base, head, template=TEMPLATE):
    return co.check(base, head, template)[0]


class ReadOptions(unittest.TestCase):
    def test_reads_name_comment_and_default(self):
        opts = co.read_options(MACH + CFL)
        self.assertEqual([o["name"] for o in opts], ["MACH_NUMBER", "CFL_NUMBER"])
        self.assertEqual(
            co.description(opts[0]),
            "Mach number (non-dimensional, based on the free-stream values).",
        )
        self.assertEqual(opts[1]["args"][2], "1.25")

    def test_plain_comment_is_not_a_description(self):
        self.assertEqual(co.description(co.read_options(OLD)[0]), "")

    def test_reads_the_real_cconfig(self):
        root = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
        opts = co.read_options(co.read(root, co.CCONFIG))
        self.assertGreater(len(opts), 500)
        names, prefixes = co.parser_messages(co.read(root, co.CCONFIG))
        self.assertIn("DYN_TIMESTEP", names)
        self.assertIn("HEAT_SOURCE", prefixes)


class NewOrChangedOptions(unittest.TestCase):
    def test_new_option_with_description_passes(self):
        self.assertEqual(errors(MACH, MACH + CFL), [])

    def test_new_option_without_description_fails(self):
        new = '\n  addDoubleOption("NEW_VALUE", new_value, 1.0);\n'
        found = errors(MACH, MACH + new)
        self.assertEqual(len(found), 1)
        self.assertIn("NEW_VALUE is new", found[0][2])

    def test_unchanged_option_without_description_passes(self):
        self.assertEqual(errors(MACH + OLD, MACH + OLD), [])

    def test_changed_default_without_description_fails(self):
        changed = OLD.replace("false", "true")
        found = errors(MACH + OLD, MACH + changed)
        self.assertEqual(len(found), 1)
        self.assertIn("OLD_FLAG is changed", found[0][2])

    def test_new_option_that_takes_the_comment_of_another_fails(self):
        new = MACH.replace(
            '  addDoubleOption("MACH_NUMBER"',
            '  addDoubleOption("NEW_VALUE", new_value, 1.0);\n  addDoubleOption("MACH_NUMBER"',
        )
        messages = " ".join(m for _, _, m in errors(MACH, new))
        self.assertIn("comment above option NEW_VALUE is for MACH_NUMBER", messages)
        self.assertIn("MACH_NUMBER is changed but has no description", messages)

    def test_removed_description_fails(self):
        no_desc = '\n  addDoubleOption("CFL_NUMBER", CFLFineGrid, 1.25);\n'
        self.assertEqual(len(errors(MACH + CFL, MACH + no_desc)), 1)


class RemovedOptions(unittest.TestCase):
    def test_removed_without_message_fails(self):
        found = errors(MACH + CFL + OLD, MACH + CFL)
        self.assertEqual(len(found), 1)
        self.assertIn("OLD_FLAG was removed", found[0][2])

    def test_removed_with_message_passes(self):
        head = MACH + CFL + PARSER.replace("{name}", "OLD_FLAG")
        self.assertEqual(errors(MACH + CFL + OLD, head), [])

    def test_removed_with_prefix_message_passes(self):
        self.assertEqual(errors(MACH + CFL + OLD, MACH + CFL + PARSER_PREFIX), [])

    def test_message_for_another_name_fails(self):
        head = MACH + CFL + PARSER.replace("{name}", "OTHER_FLAG")
        self.assertEqual(len(errors(MACH + CFL + OLD, head)), 1)


class Template(unittest.TestCase):
    def test_unknown_option_in_template_fails(self):
        found = errors(MACH, MACH, TEMPLATE + "% OLD_FLAG= YES\n")
        self.assertEqual([(f, line) for f, line, _ in found], [(co.TEMPLATE, 3)])
        self.assertIn("OLD_FLAG is not an option", found[0][2])

    def test_old_unknown_option_in_template_passes(self):
        old = TEMPLATE + "% OLD_FLAG= YES\n"
        self.assertEqual(co.check(MACH, MACH, old, old)[0], [])

    def test_removed_option_still_in_template_fails(self):
        head = MACH + PARSER.replace("{name}", "OLD_FLAG")
        old = TEMPLATE + "% OLD_FLAG= YES\n"
        found = co.check(MACH + OLD, head, old, old)[0]
        self.assertEqual([(f, line) for f, line, _ in found], [(co.TEMPLATE, 3)])


class Website(unittest.TestCase):
    def test_lists_pages_that_use_removed_options(self):
        with tempfile.TemporaryDirectory() as site:
            os.makedirs(os.path.join(site, "_docs_v7"))
            with open(os.path.join(site, "_docs_v7", "Guide.md"), "w") as f:
                f.write("Text\n```\nOLD_FLAG= YES\nNOT_OLD_FLAG= NO\n```\n")
            self.assertEqual(
                co.website_uses(site, ["OLD_FLAG"]),
                [(os.path.join("_docs_v7", "Guide.md"), 3, "OLD_FLAG")],
            )


if __name__ == "__main__":
    unittest.main()
