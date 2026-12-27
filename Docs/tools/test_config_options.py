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
        self.assertEqual(opts[1]["call"], '"CFL_NUMBER",CFLFineGrid,1.25')

    def test_reads_an_option_with_only_a_name(self):
        opts = co.read_options('  addPythonOption("GRADIENT_METHOD");\n' + CFL)
        self.assertEqual([o["name"] for o in opts], ["GRADIENT_METHOD", "CFL_NUMBER"])

    def test_parenthesis_in_a_string_does_not_end_the_call(self):
        text = '  addStringOption("SOLUTION_FILENAME", name, string("a)b"));\n' + CFL
        opts = co.read_options(text)
        self.assertEqual(opts[0]["call"], '"SOLUTION_FILENAME",name,string("a)b")')
        self.assertEqual(co.description(opts[1]), "CFL number")

    def test_comment_start_in_a_string_is_not_a_comment(self):
        text = '  Error("bad /*");\n  addBoolOption("NEW_FLAG", f, false);\n' + CFL
        names = [o["name"] for o in co.read_options(text)]
        self.assertEqual(names, ["NEW_FLAG", "CFL_NUMBER"])

    def test_quote_in_a_char_is_not_a_string(self):
        text = '  char q = \'"\';\n  addBoolOption("NEW_FLAG", f, false);\n' + CFL
        names = [o["name"] for o in co.read_options(text)]
        self.assertEqual(names, ["NEW_FLAG", "CFL_NUMBER"])

    def test_category_comment_is_not_a_description(self):
        # A comment left with no option, then a new category: the next option has no description.
        text = (
            "  /*!\\brief GONE \\n DESCRIPTION: orphan comment */\n"
            "  /*!\\par CONFIG_CATEGORY: Flow \\ingroup Config*/\n"
            '  addBoolOption("OLD_FLAG", f, false);\n'
        )
        self.assertEqual(co.description(co.read_options(text)[0]), "")

    def test_option_commented_out_with_slashes_is_not_read(self):
        opts = co.read_options(
            MACH + '  // addDoubleOption("CFL_NUMBER", CFLFineGrid, 1.25);\n'
        )
        self.assertEqual([o["name"] for o in opts], ["MACH_NUMBER"])

    def test_plain_comment_is_not_a_description(self):
        self.assertEqual(co.description(co.read_options(OLD)[0]), "")

    def test_reads_the_real_cconfig(self):
        root = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
        opts = co.read_options(co.read(root, co.CCONFIG))
        self.assertGreater(len(opts), 500)
        names, _ = co.parser_messages(co.read(root, co.CCONFIG))
        self.assertGreater(len(names), 5)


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

    def test_new_line_or_spaces_in_the_call_is_not_a_change(self):
        wrapped = OLD.replace("old_flag, false", "old_flag,\n      false")
        self.assertEqual(
            errors(MACH + OLD, MACH + wrapped.replace(", old", ",old")), []
        )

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

    def test_description_that_starts_with_an_acronym_passes(self):
        new = '\n  /*!\\brief CFL limit of the new scheme. \\ingroup Config*/\n  addDoubleOption("NEW_CFL_LIMIT", v, 1.0);\n'
        self.assertEqual(errors(MACH + CFL, MACH + CFL + new), [])

    def test_old_comment_of_another_option_passes_when_changed(self):
        wrong = '\n  /*!\\brief CFL_NUMBER \\n DESCRIPTION: Mach number */\n  addDoubleOption("MACH_NUMBER", Mach, 0.0);\n'
        self.assertEqual(errors(wrong + CFL, wrong.replace("0.0", "0.5") + CFL), [])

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

    def test_commented_out_option_is_removed(self):
        head = MACH + CFL + '  // addBoolOption("OLD_FLAG", old_flag, false);\n'
        found = errors(MACH + CFL + OLD, head)
        self.assertEqual(len(found), 1)
        self.assertIn("OLD_FLAG was removed", found[0][2])

    def test_compare_without_message_does_not_count(self):
        head = (
            MACH
            + CFL
            + """
void CConfig::SetConfig_Parsing(istream& config_buffer){
  if (!option_name.compare("OLD_FLAG")) {
    option_value = "NONE";
  }
}
"""
        )
        found = errors(MACH + CFL + OLD, head)
        self.assertEqual(len(found), 1)
        # The error points to the line of CConfig::SetConfig_Parsing and shows an example.
        self.assertEqual(found[0][1], 8)
        self.assertIn('option_name.compare("OLD_FLAG")', found[0][2])

    def test_comment_start_in_a_message_string_is_not_a_comment(self):
        head = (
            MACH
            + CFL
            + """
  if (!option_name.compare("OTHER")) newString.append("x /* y");
  if (!option_name.compare("OLD_FLAG")) newString.append("z");
  /* c */
"""
        )
        self.assertEqual(errors(MACH + CFL + OLD, head), [])

    def test_message_in_braces_with_a_comment_passes(self):
        head = (
            MACH
            + CFL
            + """
  else if (!option_name.compare("OLD_FLAG")) {
    // renamed
    newString.append("OLD_FLAG is gone.\\n");
  }
"""
        )
        self.assertEqual(errors(MACH + CFL + OLD, head), [])

    def test_commented_out_message_fails(self):
        head = (
            MACH
            + CFL
            + '  // if (!option_name.compare("OLD_FLAG")) newString.append("x");\n'
        )
        self.assertEqual(len(errors(MACH + CFL + OLD, head)), 1)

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
