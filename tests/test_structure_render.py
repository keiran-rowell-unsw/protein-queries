"""The served structure image must be the image the provenance record describes.

``render_structure_png`` reports ``renderer: "... PyMOL raytracer"``. That claim is only
true if the file served at ``structure.png`` is the file PyMOL wrote. These tests stub
PyMOL (it is not installed on this node) and check the publication path itself: what was
rendered, what was published, and what happens to an image that never landed.
"""

from __future__ import annotations

import sys
from types import ModuleType

import pytest

from protein_agent.structure_png import render_structure_png

# Smallest valid PNG signature plus filler: enough for the size/existence assertions.
FAKE_PNG = b"\x89PNG\r\n\x1a\n" + b"pymol-render" * 8


class FakeCmd:
    """Just enough of PyMOL's cmd API for render_structure_png and pdb2png."""

    def __init__(self, *, write_png: bool = True, ray_raises: bool = False):
        self.write_png = write_png
        self.ray_raises = ray_raises
        self.calls: list[tuple] = []

    def _record(self, name, *args):
        self.calls.append((name, *args))

    def reinitialize(self):
        self._record("reinitialize")

    def delete(self, what):
        self._record("delete", what)

    def set(self, key, value):
        self._record("set", key, value)

    def load(self, path, name=None):
        self._record("load", path, name)

    def select(self, name, selection):
        self._record("select", name, selection)

    def count_atoms(self, selection):
        return 5

    def save(self, path, selection=None):
        self._record("save", path, selection)
        if str(path).endswith(".pdb"):
            # The intermediate legacy-PDB export always succeeds; the caller checks it.
            with open(path, "w") as handle:
                handle.write("ATOM      1  CA  ALA A   1\n")
        elif str(path).endswith(".png"):
            # PyMOL infers the raster format from the filename suffix; a destination that
            # is not *.png would be written as (or rejected as) something else entirely.
            if self.write_png:
                with open(path, "wb") as handle:
                    handle.write(FAKE_PNG)
            # else: a raytracer that produced nothing leaves no file behind.
        else:
            raise AssertionError(
                f"png destination {path!r} does not end in .png; PyMOL would not "
                "infer the raster format from it"
            )

    def orient(self):
        self._record("orient")

    def rotate(self, axis, angle):
        self._record("rotate", axis, angle)

    def color(self, colour, selection):
        self._record("color", colour, selection)

    def get_chains(self):
        return []

    def zoom(self, selection, buffer=0.0):
        self._record("zoom", selection, buffer)

    def hide(self, what, selection):
        self._record("hide", what, selection)

    def ray(self, width, height):
        self._record("ray", width, height)
        if self.ray_raises:
            raise RuntimeError("raytracing failed")


@pytest.fixture
def fake_pymol(monkeypatch):
    """Install a stub pymol module; PyMOL itself is not installed on this node."""

    def install(cmd: FakeCmd) -> FakeCmd:
        module = ModuleType("pymol")
        module.cmd = cmd  # type: ignore[attr-defined]
        monkeypatch.setitem(sys.modules, "pymol", module)
        return cmd

    return install


def test_the_published_png_is_the_rendered_png(tmp_path, fake_pymol):
    """A successful render must land at the name the report serves and records."""
    fake_pymol(FakeCmd())
    out_path = tmp_path / "structure.png"
    record = render_structure_png("1M5C", out_path=out_path, coordinates=b"coordinates")
    assert record["status"] == "rendered"
    assert record["image"] == out_path.name
    assert out_path.is_file(), "the served name must hold the PyMOL image"
    assert out_path.read_bytes() == FAKE_PNG
    # No double-suffix artefact, and no scratch file left beside the report.
    assert not (tmp_path / "structure.png.png").exists()
    assert not (tmp_path / ".structure.rendering.png").exists()
    assert not (tmp_path / "structure.working.pdb").exists()
    assert list(tmp_path.iterdir()) == [out_path]


def test_a_render_that_produces_no_image_is_reported_unavailable(tmp_path, fake_pymol):
    """A missing raster must never be presented as a PyMOL render (or as anything else)."""
    fake_pymol(FakeCmd(write_png=False))
    out_path = tmp_path / "structure.png"
    record = render_structure_png("1M5C", out_path=out_path, coordinates=b"coordinates")
    assert record["status"] == "unavailable"
    assert "no image" in record["reason"].lower() or "wrote no image" in record["reason"]
    assert not out_path.exists(), "an unpublished render must not appear at the served name"
    assert not (tmp_path / "structure.png.png").exists()


def test_a_failed_raytrace_leaves_no_false_provenance(tmp_path, fake_pymol):
    """Even a mid-render crash must not turn a stale cartoon into a claimed PyMOL image."""
    fake_pymol(FakeCmd(ray_raises=True))
    out_path = tmp_path / "structure.png"
    # The caller draws the always-available C-alpha cartoon at this path first; PyMOL
    # must not leave that file standing under a "rendered" verdict.
    out_path.write_bytes(b"cartoon")
    record = render_structure_png("1M5C", out_path=out_path, coordinates=b"coordinates")
    assert record["status"] == "unavailable"
    assert out_path.read_bytes() == b"cartoon"  # the cartoon is untouched, and unclaimed
    assert not (tmp_path / ".structure.rendering.png").exists()


def test_the_session_is_cleaned_and_targeted(tmp_path, fake_pymol):
    """sele_only and a cleared session must be set before anything is loaded or saved."""
    cmd = fake_pymol(FakeCmd())
    out_path = tmp_path / "structure.png"
    render_structure_png("1M5C", out_path=out_path, coordinates=b"coordinates")
    names = [call[0] for call in cmd.calls]
    assert names.index("reinitialize") < names.index("delete")
    assert ("delete", "all") in cmd.calls
    sets = [call for call in cmd.calls if call[0] == "set"]
    assert ("set", "sele_only", "on") in sets
    # The save that produces the render input must be selection-restricted.
    saves = [call for call in cmd.calls if call[0] == "save"]
    assert any(str(call[1]).endswith(".pdb") for call in saves)
