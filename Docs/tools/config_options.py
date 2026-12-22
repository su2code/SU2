#!/usr/bin/env python3

## \file config_options.py
#  \brief Read the configuration options from Common/src/CConfig.cpp and check that
#         a change of the options keeps the option documentation complete.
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

"""Check the configuration options changed between two commits.

The check fails (exit code 1) when:
  1. a new or changed option has no description in its comment in CConfig.cpp,
  2. an option was removed and SU2 prints no message for its old name,
  3. config_template.cfg uses an option that SU2 does not know.
Only problems that the change adds count; older ones do not make it fail.
With --website, it also lists the website pages that still use a removed option,
as a warning only, because those pages are fixed in the website repository.

Usage (from the root of SU2):
  python3 Docs/tools/config_options.py --base origin/develop [--website path/to/su2code.github.io]
"""

import argparse
import glob
import os
import re
import subprocess
import sys

CCONFIG = "Common/src/CConfig.cpp"
TEMPLATE = "config_template.cfg"

# Upper case words followed by "=" in config_template.cfg that are not options.
NOT_OPTIONS = {"ITERATION", "SMOOTH_FUNCTION", "VALUE", "OPTION"}

CPP_TEXT = r'"(?:\\.|[^"\\])*"' + r"|'(?:\\.|[^'\\])*'" + r"|//[^\n]*|/\*.*?\*/"
CPP_TOKENS = re.compile(CPP_TEXT + r"|[()[\]{},]", re.S)


def split_args(text):
    """Split C++ call arguments outside literals, comments and (), [] or {} groups."""
    args, depth, start = [], 0, 0
    for m in CPP_TOKENS.finditer(text):
        token = m[0]
        if token in ("(", "[", "{"):
            depth += 1
        elif token in (")", "]", "}"):
            depth -= 1
        elif token == "," and depth == 0:
            args.append(text[start : m.start()].strip())
            start = m.end()
    args.append(text[start:].strip())
    return args


def call_body(text, open_paren):
    """Return a C++ call body, ignoring parentheses in literals and comments."""
    depth = 0
    for m in CPP_TOKENS.finditer(text, open_paren):
        if m[0] == "(":
            depth += 1
        elif m[0] == ")":
            depth -= 1
            if depth == 0:
                return text[open_paren + 1 : m.start()], m.start()
    return text[open_paren + 1 :], len(text)


def clean_comment(raw):
    """Turn a /*! ... */ comment of CConfig.cpp into (description, allowed values text, default text)."""
    text = raw.replace("\\ingroup Config", "")
    text = re.sub(r"\\brief\s+[A-Z0-9_]+\s*", "", text)
    text = text.replace("\\brief", "")
    text = re.sub(r"\\link\s+(\w+)\s*\\endlink", r"\1", text)
    text = re.sub(r"\s*\*\s*", " ", text) if "\n" in text else text
    parts = {"DESCRIPTION": "", "OPTIONS": "", "DEFAULT": ""}
    key = "DESCRIPTION"
    for chunk in re.split(r"\\n", text):
        chunk = chunk.strip()
        m = re.match(
            r"(DESCRIPTION|Options|OPTIONS|DEFAULT|Default)\s*:\s*(.*)", chunk, re.S
        )
        if m:
            key = m.group(1).upper()
            chunk = m.group(2)
        if chunk:
            parts[key] = (parts[key] + " " + chunk).strip()
    return parts["DESCRIPTION"], parts["OPTIONS"], parts["DEFAULT"]


def read_options(text):
    """Every option registered in the text of CConfig.cpp, in order, with its category and comment."""
    # Option comments start with "/*!" or "/*"; only the ones with a description or a \brief are kept,
    # so that plain code comments such as "/*--- ... ---*/" do not become descriptions.
    token = re.compile(r"/\*!?(.*?)\*/|\badd(\w*)Option\s*\(", re.S)
    options, category, comment = [], "General", None
    pos = 0
    while True:
        m = token.search(text, pos)
        if not m:
            break
        if m.group(1) is not None:
            body = m.group(1)
            cat = re.search(
                r"\\par\s+CONFIG_CATEGORY\s*:\s*(.*?)\s*\\ingroup", body, re.S
            )
            if cat:
                category, comment = " ".join(cat.group(1).split()), None
            elif "DESCRIPTION" in body or "\\brief" in body:
                comment = body
            pos = m.end()
            continue
        args_text, end = call_body(text, m.end() - 1)
        pos = end + 1
        args = split_args(args_text)
        name = re.fullmatch(r'"([A-Z0-9_]+)"', args[0])
        if not name:
            continue
        options.append(
            {
                "name": name.group(1),
                "kind": m.group(2),
                "args": args,
                "category": category,
                "comment": comment,
                "line": text.count("\n", 0, m.start()) + 1,
            }
        )
        comment = None
    return options


def description(option):
    return clean_comment(option["comment"])[0] if option["comment"] else ""


def comment_name(option):
    """The option name written after \\brief in the comment of an option, if any."""
    m = re.search(r"\\brief\s+([A-Z][A-Z0-9_]+)\b", option["comment"] or "")
    if m and m.group(1) not in ("DESCRIPTION", "OPTIONS", "DEFAULT"):
        return m.group(1)
    return None


def parser_messages(text):
    """Names and name prefixes that CConfig::SetConfig_Parsing gives a message for
    when a config file uses an option that does not exist (renamed or removed options)."""
    start = text.find("CConfig::SetConfig_Parsing(istream")
    if start < 0:
        start = text.find("CConfig::SetConfig_Parsing(")
    end = re.compile(r"^\S.*\bCConfig::\w+\s*\(", re.M).search(text, start + 1)
    body = text[start : end.start() if end else len(text)] if start >= 0 else ""
    names = set(re.findall(r'option_name\.compare\(\s*"(\w+)"\s*\)', body))
    prefixes = set(
        re.findall(r'option_name\.rfind\(\s*"(\w+)"\s*,\s*0\s*\)\s*==\s*0', body)
    )
    return names, prefixes


def template_names(text):
    """(line, name) of the options written in config_template.cfg, active or commented out."""
    found = []
    for num, line in enumerate(text.splitlines(), 1):
        m = re.match(r"^\s*%?\s*([A-Z][A-Z0-9_]{2,})\s*=", line)
        if m and m.group(1) not in NOT_OPTIONS:
            found.append((num, m.group(1)))
    return found


def website_uses(site, names):
    """(page, line, name) of the website pages that set one of the given options."""
    if not names:
        return []
    pattern = re.compile(r"(?<![A-Z0-9_])(" + "|".join(sorted(names)) + r")\s*=")
    files = sorted(
        glob.glob(os.path.join(site, "_docs_v7", "*.md"))
        + glob.glob(os.path.join(site, "_tutorials", "**", "*.md"), recursive=True)
        + glob.glob(os.path.join(site, "_vandv", "*.md"))
    )
    found = []
    for path in files:
        with open(path, encoding="utf-8", errors="replace") as f:
            for num, line in enumerate(f, 1):
                for name in pattern.findall(line):
                    found.append((os.path.relpath(path, site), num, name))
    return found


def check(base_cconfig, head_cconfig, head_template, base_template=""):
    """Return (errors, removed option names). Each error is (file, line, message).
    Only problems that the change adds are errors; older ones are left to other PRs."""
    base = {o["name"]: o for o in read_options(base_cconfig)}
    head = {o["name"]: o for o in read_options(head_cconfig)}
    errors = []

    for name, opt in head.items():
        old = base.get(name)
        if old and (old["kind"], old["args"], old["comment"]) == (
            opt["kind"],
            opt["args"],
            opt["comment"],
        ):
            continue
        if not description(opt):
            errors.append(
                (
                    CCONFIG,
                    opt["line"],
                    "Option {} is {} but has no description. Add a comment above it, "
                    'such as "/*!\\brief {} \\n DESCRIPTION: what it does \\n DEFAULT: ... */".'.format(
                        name, "changed" if old else "new", name
                    ),
                )
            )
        other = comment_name(opt)
        if other and other != name:
            errors.append(
                (
                    CCONFIG,
                    opt["line"],
                    "The comment above option {} is for {}. Write a comment for {}, "
                    "or move it next to the right option.".format(name, other, name),
                )
            )

    removed = sorted(set(base) - set(head))
    names, prefixes = parser_messages(head_cconfig)
    parsing = head_cconfig.find("CConfig::SetConfig_Parsing(istream")
    parsing_line = head_cconfig.count("\n", 0, parsing) + 1 if parsing >= 0 else 1
    for name in removed:
        if name not in names and not any(name.startswith(p) for p in prefixes):
            errors.append(
                (
                    CCONFIG,
                    parsing_line,
                    "Option {} was removed, but SU2 prints no message for it. In "
                    "CConfig::SetConfig_Parsing, add a message that says what to use instead.".format(
                        name
                    ),
                )
            )

    old_unknown = {n for _, n in template_names(base_template) if n not in base}
    for num, name in template_names(head_template):
        if name not in head and name not in old_unknown:
            errors.append(
                (
                    TEMPLATE,
                    num,
                    "{} is not an option of SU2. Rename or remove it.".format(name),
                )
            )
    return errors, removed


def git_show(su2, rev, path):
    return subprocess.run(
        ["git", "-C", su2, "show", "{}:{}".format(rev, path)],
        check=True,
        capture_output=True,
        text=True,
    ).stdout


def read(su2, path):
    with open(os.path.join(su2, path), encoding="utf-8", errors="replace") as f:
        return f.read()


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--base",
        required=True,
        help="git revision to compare with, e.g. origin/develop",
    )
    parser.add_argument(
        "--su2", default=".", help="root of the SU2 source tree (default: .)"
    )
    parser.add_argument(
        "--website",
        help="checkout of su2code.github.io, to list pages that use removed options",
    )
    args = parser.parse_args()

    head_cconfig = read(args.su2, CCONFIG)
    if len(read_options(head_cconfig)) < 100:
        sys.exit("Could not read the options of " + CCONFIG)
    errors, removed = check(
        git_show(args.su2, args.base, CCONFIG),
        head_cconfig,
        read(args.su2, TEMPLATE),
        git_show(args.su2, args.base, TEMPLATE),
    )
    uses = website_uses(args.website, removed) if args.website else []

    on_github = os.environ.get("GITHUB_ACTIONS") == "true"
    for path, line, message in errors:
        if on_github:
            print("::error file={},line={}::{}".format(path, line, message))
        else:
            print("{}:{}: error: {}".format(path, line, message))
    for page, line, name in uses:
        message = "{}:{}: the website still uses the removed option {}".format(
            page, line, name
        )
        print("::warning::" + message if on_github else "warning: " + message)

    summary = os.environ.get("GITHUB_STEP_SUMMARY")
    if summary:
        with open(summary, "a", encoding="utf-8") as f:
            f.write("## Config options\n\n")
            if not errors and not uses:
                f.write("No problems found.\n")
            for path, line, message in errors:
                f.write("- :x: `{}:{}` {}\n".format(path, line, message))
            if uses:
                f.write(
                    "\nThese website pages use removed options. After this PR is merged, "
                    "please open a PR on su2code/su2code.github.io (branch `develop`) to update them:\n\n"
                )
                for page, line, name in uses:
                    f.write("- `{}` line {}: `{}`\n".format(page, line, name))

    if errors:
        print("{} problem(s) with the config options.".format(len(errors)))
        return 1
    print(
        "Config options: OK ({} removed, {} website page lines to update).".format(
            len(removed), len(uses)
        )
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
