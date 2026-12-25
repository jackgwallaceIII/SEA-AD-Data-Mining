"""
test_requirements.py — keep requirements.txt honest.

No network, no data: it reads the two requirements files and parses the
scripts with `ast`, importing nothing.

    python -m unittest discover -s tests -t tests -v

Why these tests: requirements.txt promises that five packages are enough
to run every `index.py` command. That promise is only true until someone
adds an import. Two ways it can rot, both silent:

  - a new third-party import lands in an S3-tool module, and anyone who
    installed the minimal set gets ModuleNotFoundError on a command that
    used to work;
  - the two requirements files drift to different versions of the same
    package, so "the minimal install" and "the full install" stop being
    the same software.

Neither shows up in any other test, because the test suite runs in an
environment where everything is installed. These two tests are the only
thing that notices.
"""

import ast
import pathlib
import re
import sys
import unittest

ROOT = pathlib.Path(__file__).resolve().parent.parent

# The modules behind `python scripts/index.py <command>`. The RNA-seq
# pipeline (seaad.py, step*.py) is deliberately NOT here: it needs more,
# and requirements-lock.txt is what installs it.
S3_TOOL = ["index", "browse", "plan", "download", "sources", "inspect_data",
           "report", "start", "external", "peek", "descriptors", "images",
           "stores", "xlsx", "issues", "regions", "pathrules"]

# Import name -> name on PyPI, where they differ. Add a line when you add
# a package whose import name is not its distribution name.
IMPORT_TO_DIST = {"PIL": "pillow", "yaml": "PyYAML", "dateutil": "python-dateutil"}


def requirement_versions(path):
    """{distribution (lowercased): version} from a pinned requirements file."""
    out = {}
    for line in path.read_text().splitlines():
        line = line.split("#", 1)[0].strip()
        m = re.match(r"^([A-Za-z0-9._-]+)==([^\s;]+)", line)
        if m:
            out[m.group(1).lower()] = m.group(2)
    return out


def third_party_imports(modules):
    """{import name: [modules that import it]} for non-stdlib, non-local imports."""
    local = {p.stem for p in (ROOT / "scripts").glob("*.py")}
    found = {}
    for m in modules:
        tree = ast.parse((ROOT / "scripts" / f"{m}.py").read_text())
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                names = [a.name for a in node.names]
            elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
                names = [node.module]
            else:
                continue
            for name in names:
                top = name.split(".")[0]
                if top not in sys.stdlib_module_names and top not in local:
                    found.setdefault(top, []).append(m)
    return found


class TestMinimalSetCoversTheTool(unittest.TestCase):

    def test_every_import_of_the_s3_tool_is_in_requirements_txt(self):
        """requirements.txt must list exactly what index.py's modules import.

        Too few and the minimal install is broken for users; too many and
        we are asking people to install what the tool does not use.
        """
        imports = third_party_imports(S3_TOOL)
        needed = {IMPORT_TO_DIST.get(k, k).lower() for k in imports}
        listed = set(requirement_versions(ROOT / "requirements.txt"))
        missing = sorted(needed - listed)
        extra = sorted(listed - needed)
        self.assertEqual(
            missing, [],
            "requirements.txt does not list "
            + ", ".join(f"{d} (imported by {', '.join(sorted(set(imports[i])))})"
                        for d in missing
                        for i in imports if IMPORT_TO_DIST.get(i, i).lower() == d)
            + ". Add it there, or keep the import out of the S3 tool.")
        self.assertEqual(
            extra, [],
            f"requirements.txt lists {', '.join(extra)}, which no index.py module "
            "imports. Remove it, or move the import into the tool.")


class TestTheTwoFilesAgree(unittest.TestCase):

    def test_same_versions_in_both_files(self):
        """A package in both files must be pinned to the same version."""
        minimal = requirement_versions(ROOT / "requirements.txt")
        full = requirement_versions(ROOT / "requirements-lock.txt")
        self.assertTrue(minimal, "requirements.txt pins nothing")
        drifted = {d: (v, full[d]) for d, v in minimal.items()
                   if d in full and full[d] != v}
        self.assertEqual(
            drifted, {},
            "requirements.txt and requirements-lock.txt disagree: "
            + "; ".join(f"{d} is {a} in requirements.txt but {b} in the lock file"
                        for d, (a, b) in sorted(drifted.items())))

    def test_everything_minimal_is_also_in_the_lock_file(self):
        """The full install must be a superset: it has to run the tool too."""
        minimal = set(requirement_versions(ROOT / "requirements.txt"))
        full = set(requirement_versions(ROOT / "requirements-lock.txt"))
        self.assertEqual(
            sorted(minimal - full), [],
            "requirements-lock.txt is missing "
            f"{', '.join(sorted(minimal - full))}, so the full install cannot "
            "run index.py.")


if __name__ == "__main__":
    unittest.main(verbosity=2)
