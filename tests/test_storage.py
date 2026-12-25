"""Where downloaded data goes: the resolver, the marker and the refusals.

No real drives are needed. An unplugged external drive is simulated the
way macOS actually leaves one -- the mount point stays, the marker file
goes -- because that is the case the marker exists for and the case a
folder-exists check gets wrong.
"""

import json
import pathlib
import re
import sys
import tempfile
import unittest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "scripts"))

import storage  # noqa: E402


class StorageCase(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.base = pathlib.Path(self.tmp.name)
        self.root = self.base / "repo"              # stands in for the repository
        (self.root / "scripts").mkdir(parents=True)
        self.drive = self.base / "Volumes" / "BrainData"
        self.lines = []

    def tearDown(self):
        self.tmp.cleanup()

    def out(self, *a):
        self.lines.append(" ".join(str(x) for x in a))

    def text(self):
        return "\n".join(self.lines)

    def plug_in(self):
        """Mount the drive: the folder and its marker are both there."""
        self.drive.mkdir(parents=True, exist_ok=True)
        storage.marker_file(self.drive).write_text("marker\n")

    def unplug(self):
        """Pull the drive: macOS leaves the mount point, the marker goes."""
        storage.marker_file(self.drive).unlink()
        self.assertTrue(self.drive.is_dir(), "the mount point must survive")

    def configure(self, path):
        cfg = storage.config_file(self.root)
        cfg.parent.mkdir(parents=True, exist_ok=True)
        cfg.write_text(json.dumps({"data_dir": str(path)}))

    def location(self, **env):
        return storage.location(self.root, env)


class TestTheDefault(StorageCase):

    def test_a_plain_clone_needs_no_configuration(self):
        path, source, problem = self.location()
        self.assertEqual(path, self.root / "data_cache")
        self.assertEqual(source, "default")
        self.assertIsNone(problem)

    def test_the_default_needs_no_marker(self):
        """The whole point: nothing changes for someone who never configures."""
        self.assertFalse(storage.marker_file(self.root / "data_cache").exists())
        self.assertIsNone(self.location()[2])

    def test_the_default_is_not_created_just_by_asking(self):
        self.location()
        self.assertFalse((self.root / "data_cache").exists(),
                         "resolving a location must not create anything")

    def test_require_returns_the_default(self):
        self.assertEqual(storage.require(self.root, {}), self.root / "data_cache")


class TestTheUnpluggedDrive(StorageCase):
    """The case a folder-exists check gets wrong."""

    def test_a_mounted_drive_is_usable(self):
        self.plug_in()
        self.configure(self.drive)
        path, source, problem = self.location()
        self.assertEqual((path, source), (self.drive, "config"))
        self.assertIsNone(problem)

    def test_an_unplugged_drive_is_caught_even_though_the_folder_exists(self):
        self.plug_in()
        self.configure(self.drive)
        self.unplug()
        path, _, problem = self.location()
        self.assertEqual(path, self.drive)
        self.assertIsNotNone(problem, "an existing mount point passed as a live drive")
        self.assertIn("NOT AVAILABLE", problem)
        self.assertIn(str(self.drive), problem)
        self.assertIn("though the folder is", problem)

    def test_require_refuses_rather_than_returning_a_path(self):
        self.plug_in()
        self.configure(self.drive)
        self.unplug()
        with self.assertRaises(SystemExit) as cm:
            storage.require(self.root, {})
        self.assertIn("NOT AVAILABLE", str(cm.exception))

    def test_it_never_falls_back_to_data_cache(self):
        """Falling back would put data in the repository: the thing avoided."""
        self.plug_in()
        self.configure(self.drive)
        self.unplug()
        path, _, problem = self.location()
        self.assertIsNotNone(problem)
        self.assertNotEqual(path, self.root / "data_cache")
        with self.assertRaises(SystemExit):
            storage.require(self.root, {})

    def test_remounting_needs_nothing_but_the_drive(self):
        self.plug_in()
        self.configure(self.drive)
        self.unplug()
        self.assertIsNotNone(self.location()[2])
        self.plug_in()                                    # plugged back in
        self.assertIsNone(self.location()[2], "no command should be needed to recover")

    def test_a_missing_folder_is_reported_differently_from_a_missing_marker(self):
        self.configure(self.base / "never-existed")
        problem = self.location()[2]
        self.assertIn("neither is the folder", problem)


class TestTheMarkerIsNeverWrittenByAccident(StorageCase):

    def test_resolving_does_not_create_a_marker(self):
        self.configure(self.drive)
        self.drive.mkdir(parents=True)
        self.location()
        self.assertFalse(storage.marker_file(self.drive).exists(),
                         "a resolver that repairs the marker would hide the accident "
                         "the marker exists to catch")

    def test_require_does_not_create_a_marker(self):
        self.configure(self.drive)
        self.drive.mkdir(parents=True)
        with self.assertRaises(SystemExit):
            storage.require(self.root, {})
        self.assertFalse(storage.marker_file(self.drive).exists())

    def test_only_set_dir_writes_one(self):
        storage.set_dir(self.drive, self.root, out=self.out)
        self.assertTrue(storage.marker_file(self.drive).is_file())


class TestOnlyExistenceIsChecked(StorageCase):
    """A saved path would reject the shared-drive case this is for."""

    def test_the_markers_contents_are_not_read(self):
        self.drive.mkdir(parents=True)
        storage.marker_file(self.drive).write_text("")          # empty
        self.configure(self.drive)
        self.assertIsNone(self.location()[2])

    def test_the_same_drive_at_a_different_mount_path_still_works(self):
        """/Volumes/BrainData here, /Volumes/BrainData-1 on the next machine."""
        storage.set_dir(self.drive, self.root, out=self.out)
        moved = self.base / "Volumes" / "BrainData-1"
        self.drive.rename(moved)                               # remounted elsewhere
        self.configure(moved)
        path, _, problem = self.location()
        self.assertEqual(path, moved)
        self.assertIsNone(problem, "comparing a saved path would break shared drives")


class TestRefusals(StorageCase):

    def test_a_folder_inside_the_repository_is_refused(self):
        with self.assertRaises(SystemExit) as cm:
            storage.set_dir(self.root / "my_data", self.root, out=self.out)
        text = str(cm.exception)
        self.assertIn("REFUSED", text)
        self.assertIn("inside the repository", text)
        self.assertIn(".svs", text)            # says why, not just that
        self.assertFalse((self.root / "my_data").exists(), "it must not create it first")

    def test_a_folder_nested_deep_inside_the_repository_is_also_refused(self):
        with self.assertRaises(SystemExit):
            storage.set_dir(self.root / "a" / "b" / "c", self.root, out=self.out)

    def test_the_default_itself_is_not_configurable(self):
        with self.assertRaises(SystemExit) as cm:
            storage.set_dir(self.root / "data_cache", self.root, out=self.out)
        self.assertIn("is the default", str(cm.exception))
        self.assertFalse(storage.config_file(self.root).exists())

    def test_a_file_is_not_a_folder(self):
        f = self.base / "a-file"
        f.write_text("x")
        with self.assertRaises(SystemExit) as cm:
            storage.set_dir(f, self.root, out=self.out)
        self.assertIn("Not a folder", str(cm.exception))


class TestSetAndUnset(StorageCase):

    def test_set_creates_the_folder_marker_and_config(self):
        storage.set_dir(self.drive, self.root, out=self.out)
        self.assertTrue(self.drive.is_dir())
        self.assertTrue(storage.marker_file(self.drive).is_file())
        self.assertEqual(storage.read_config(self.root), self.drive)
        self.assertEqual(self.location()[0], self.drive)

    def test_unset_returns_to_the_default_and_touches_no_data(self):
        storage.set_dir(self.drive, self.root, out=self.out)
        (self.drive / "a-download.csv").write_text("x")
        storage.unset(self.root, out=self.out)
        self.assertEqual(self.location()[0], self.root / "data_cache")
        self.assertTrue((self.drive / "a-download.csv").is_file(), "data was removed")
        self.assertTrue(storage.marker_file(self.drive).is_file(), "marker was removed")

    def test_unset_when_nothing_was_set_is_not_an_error(self):
        self.assertEqual(storage.unset(self.root, out=self.out), 0)
        self.assertIn("already the default", self.text())

    def test_a_damaged_config_falls_back_to_the_default_rather_than_crashing(self):
        cfg = storage.config_file(self.root)
        cfg.parent.mkdir(parents=True)
        cfg.write_text("{not json")
        path, source, problem = self.location()
        self.assertEqual((path, source, problem), (self.root / "data_cache", "default", None))


class TestAdoption(StorageCase):
    """Someone who moved an existing data_cache must not re-download it."""

    def make_cache(self, path):
        path.mkdir(parents=True)
        (path / "_ledger.csv").write_text("time,bucket,key\n")
        d = path / "sea-ad-single-cell-profiling" / "LEC"
        d.mkdir(parents=True)
        (d / "meta.csv").write_text("x")

    def test_an_existing_cache_is_adopted_not_replaced(self):
        moved = self.base / "moved_cache"
        self.make_cache(moved)
        storage.set_dir(moved, self.root, out=self.out)
        self.assertIn("Adopted", self.text())
        self.assertTrue((moved / "_ledger.csv").is_file())
        self.assertTrue((moved / "sea-ad-single-cell-profiling" / "LEC" / "meta.csv").is_file())

    def test_the_adopted_file_count_excludes_the_marker_it_just_wrote(self):
        moved = self.base / "moved_cache"
        self.make_cache(moved)                       # 2 files
        storage.set_dir(moved, self.root, out=self.out)
        self.assertIn("(2 file(s))", self.text())

    def test_an_empty_folder_is_not_described_as_adopted(self):
        storage.set_dir(self.drive, self.root, out=self.out)
        self.assertNotIn("Adopted", self.text())

    def test_a_folder_is_recognised_by_its_ledger_or_its_buckets(self):
        a, b = self.base / "by-ledger", self.base / "by-bucket"
        a.mkdir()
        (a / "_ledger.csv").write_text("x")
        (b / "sea-ad-spatial-transcriptomics").mkdir(parents=True)
        self.assertTrue(storage.looks_like_cache(a))
        self.assertTrue(storage.looks_like_cache(b))
        self.assertFalse(storage.looks_like_cache(self.base / "nothing-here"))


class TestTheEnvironmentVariable(StorageCase):

    def test_it_overrides_the_config(self):
        self.plug_in()
        self.configure(self.drive)
        other = self.base / "scratch"
        other.mkdir()
        storage.marker_file(other).write_text("m")
        path, source, problem = self.location(SEAAD_DATA_DIR=str(other))
        self.assertEqual((path, source), (other, "environment"))
        self.assertIsNone(problem)

    def test_it_still_needs_a_marker(self):
        """Purged scratch must fail the same way an unplugged drive does."""
        other = self.base / "scratch"
        other.mkdir()
        path, source, problem = self.location(SEAAD_DATA_DIR=str(other))
        self.assertEqual(source, "environment")
        self.assertIsNotNone(problem)
        self.assertIn("SEAAD_DATA_DIR", problem, "the message must say where the path came from")

    def test_an_empty_value_is_ignored(self):
        self.assertEqual(self.location(SEAAD_DATA_DIR="")[1], "default")


class TestTheModulesAgree(unittest.TestCase):
    """One definition of data_cache/, not four."""

    def test_plan_and_inspect_data_use_the_resolvers_default(self):
        import inspect_data
        import plan
        self.assertEqual(plan.DATA_DIR, storage.default_dir(plan.ROOT))
        self.assertEqual(inspect_data.DATA_DIR, storage.default_dir(inspect_data.ROOT))
        self.assertEqual(plan.DATA_DIR, inspect_data.DATA_DIR)

    def test_no_module_builds_the_data_cache_path_itself_any_more(self):
        """There were four definitions; there must be one.

        This looks for path CONSTRUCTION -- `something / "data_cache"` --
        not every mention of the word. download.py legitimately searches
        for a 'data_cache' component when repairing old ledger rows that
        hold absolute paths; that refers to the path as it was written
        then, not to where the cache is now, and it keeps working when the
        cache has been moved or renamed.
        """
        scripts = pathlib.Path(__file__).resolve().parent.parent / "scripts"
        builds = re.compile(r"""/\s*["']data_cache["']""")
        bad = []
        for f in sorted(scripts.glob("*.py")):
            if f.name == "storage.py":
                continue
            for n, line in enumerate(f.read_text().splitlines(), 1):
                if builds.search(line):
                    bad.append(f"{f.name}:{n}: {line.strip()}")
        self.assertEqual(bad, [], "the default is storage.default_dir(); these build "
                                  "the path themselves: " + "; ".join(bad))


class TestTheGitignoreCoversTheConfig(unittest.TestCase):

    def test_the_config_folder_is_ignored(self):
        root = pathlib.Path(__file__).resolve().parent.parent
        self.assertIn(".seaad/", (root / ".gitignore").read_text(),
                      "the config names a machine-specific path and must not be committed")

    def test_the_gitignore_gap_the_refusal_cites_is_real(self):
        """The refusal says .csv/.xlsx/.svs are not covered. Check that."""
        root = pathlib.Path(__file__).resolve().parent.parent
        patterns = {ln.strip() for ln in (root / ".gitignore").read_text().splitlines()
                    if ln.strip() and not ln.startswith("#")}
        for ext in ("*.csv", "*.xlsx", "*.svs"):
            self.assertNotIn(ext, patterns,
                             f"{ext} is now gitignored repository-wide, so the refusal "
                             f"message in storage.set_dir() is out of date")
        self.assertIn("*.h5ad", patterns, "the message claims *.h5ad IS covered")


if __name__ == "__main__":
    unittest.main()
