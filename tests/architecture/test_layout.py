"""Repository-state checks: read-only and fast."""
import re
import subprocess

from scenarios import TESTS, Skip

ROOT = TESTS.parent


def test_every_source_is_built(exe):
    makefile = (ROOT / "Makefile").read_text()
    block = re.search(r"^MODULES\s*:=(.*?)\nOBJS", makefile, re.S | re.M).group(1)
    built = set(block.replace("\\", " ").split()) | {"main"}
    sources = {p.stem for p in (ROOT / "src").glob("*.f90")}
    assert sources == built, f"not built: {sources - built}; missing: {built - sources}"
    return f"{len(sources)} sources, all in the Makefile"


def test_no_versioned_copies(exe):
    pattern = re.compile(r"(_old|_new|_mine|_tmp|_bak|-bac|_v\d+|\d)\.f90$")
    bad = [p.name for p in (ROOT / "src").glob("*") if pattern.search(p.name)]
    assert not bad, f"versioned copies in src/: {bad}"


def test_no_build_artifacts_tracked(exe):
    proc = subprocess.run(["git", "ls-files"], cwd=ROOT, capture_output=True, text=True)
    if proc.returncode != 0:
        raise Skip("not a Git checkout")
    bad = [f for f in proc.stdout.split() if re.search(r"(\.o|\.mod|^build/.*|TPHONON)$", f)]
    assert not bad, f"build artifacts tracked: {bad}"


def test_library_layout_declared(exe):
    assert "Layout: library" in (ROOT / "AGENTS.md").read_text()
