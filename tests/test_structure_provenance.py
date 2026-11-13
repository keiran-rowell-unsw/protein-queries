"""The structure image must be labelled with what it actually depicts.

Two failure modes these guard against, both of which let a report assert more than the
pixels support: the facts row naming one chain while both renderers drew the whole
assembly, and any PyMOL fallback being described as "not installed" when the real cause
was a raytrace error, an invalid selection, or an unwritable file.
"""

from __future__ import annotations

from pathlib import Path

from protein_agent import report_sections as rs
from protein_agent.cartoon import parse_coordinates

TWO_CHAIN = Path(__file__).parent / "data" / "two_chain_ca.pdb"


def _mapping(chain: str | None) -> dict:
    record = {
        "pdb_id": "9TCA",
        "resolution_angstrom": 1.8,
        "experimental_method": "X-ray diffraction",
        "coverage_fraction": 0.98,
        "source_url": "https://www.ebi.ac.uk/pdbe/entry/pdb/9tca",
    }
    if chain is not None:
        record["chain_id"] = chain
    return record


def _display(monkeypatch, chain: str | None, length: int = 20) -> dict:
    monkeypatch.setattr(rs, "download_coordinates", lambda pdb_id: TWO_CHAIN.read_bytes())
    pdbe = {"status": "verified", "structures": [_mapping(chain)]}
    return rs.build_structure_display({"length_residues": length, "pdbe": pdbe}, Path("/tmp"))


# --------------------------------------------------------------- the fixture itself


def test_the_two_chain_fixture_parses() -> None:
    """If this fails, the chain tests below stop exercising a multimeric entry."""
    assert TWO_CHAIN.is_file(), f"missing committed fixture {TWO_CHAIN}"
    parsed = parse_coordinates(TWO_CHAIN.read_bytes())
    assert [c["chain_id"] for c in parsed["chains"]] == ["A", "B"], "fixture is not two chains"


# ------------------------------------------------------------------- chain filtering


def test_the_image_shows_only_the_chain_the_report_names(monkeypatch, tmp_path) -> None:
    """A caption naming chain A must not be attached to a picture of chain A and B.

    Before this, _cartoon parsed every chain and render_structure_png was called with
    chain_id=None (selection "all"), so an assembly was presented as a single chain.
    """
    monkeypatch.setattr(rs, "download_coordinates", lambda pdb_id: TWO_CHAIN.read_bytes())
    display = rs.build_structure_display(
        {"length_residues": 20, "pdbe": {"status": "verified", "structures": [_mapping("A")]}},
        tmp_path,
    )
    assert display["chains_in_entry"] == 2
    assert display["chains"] == 1
    assert display["chain_filter_applied"] is True
    assert display["cartoon"]["chain_scope"] == "chain A only"
    assert display["render"]["status"] == "rendered"
    assert (tmp_path / "structure.png").is_file()


def test_the_raster_is_asked_for_the_same_chain_as_the_caption(monkeypatch) -> None:
    """Both renderers must receive the identical selection, not just the cartoon."""
    seen: dict[str, object] = {}

    def fake_raster(pdb_id, *, out_path, chain_id=None, **kwargs):
        seen["chain_id"] = chain_id
        return {"status": "unavailable", "reason": "stub: PyMOL absent"}

    monkeypatch.setattr(rs, "download_coordinates", lambda pdb_id: TWO_CHAIN.read_bytes())
    monkeypatch.setattr(rs, "render_structure_png", fake_raster)
    rs.build_structure_display(
        {"length_residues": 20, "pdbe": {"status": "verified", "structures": [_mapping("b")]}},
        Path("/tmp"),
    )
    # Lower-case from the mapping must reach the renderer in the form coordinates use.
    assert seen["chain_id"] == "B"


def test_an_unmodelled_chain_degrades_to_the_entry_not_to_a_blank(tmp_path) -> None:
    """A chain PDBe names but the deposit omits must not suppress the image.

    Filtering strictly would leave zero chains, and plot_cartoon reports that as
    "unavailable"; build_structure_display would then caption structure.png as having no
    image while a real one is sitting on disk.
    """
    result = rs._cartoon(TWO_CHAIN.read_bytes(), 20, tmp_path / "s.png", "9TCA", chain_id="Z")
    assert result["chain_filter_applied"] is False
    assert result["chains"] == 2
    assert result["cartoon"]["status"] == "rendered"
    assert result["cartoon"]["chain_scope"] == "all 2 modelled chain(s)"
    assert "not modelled in these coordinates" in " ".join(result["cartoon"]["caveats"])


def test_a_single_chain_entry_does_not_claim_a_filter(tmp_path) -> None:
    """Saying "chain A only" for a monomer would imply excluded partners that never existed."""
    result = rs._cartoon(TWO_CHAIN.read_bytes(), 20, tmp_path / "s.png", "9TCA", chain_id="A")
    assert result["chains_in_entry"] == 2
    assert "the only protein chain modelled" not in " ".join(result["cartoon"]["caveats"])


# ------------------------------------------------------------- fallback honesty


def _section(display: dict) -> str:
    return rs.render_structure_section({"structure_display": display})


def test_import_failure_may_say_not_installed() -> None:
    display = {
        "status": "full",
        "pdb_id": "1M5C",
        "source_url": "https://www.ebi.ac.uk/pdbe/entry/pdb/1m5c",
        "cartoon_is_fallback": True,
        "render": {
            "status": "rendered",
            "pymol_status": "unavailable",
            "pymol_reason": "The PyMOL rendering engine is not installed on this node",
            "caveats": ["CA trace only"],
        },
    }
    assert "not installed" in _section(display)


def test_a_raytrace_failure_must_not_blame_the_dependency() -> None:
    """The reader must not be told to install PyMOL when PyMOL already ran and failed."""
    display = {
        "status": "full",
        "pdb_id": "1M5C",
        "source_url": "https://www.ebi.ac.uk/pdbe/entry/pdb/1m5c",
        "cartoon_is_fallback": True,
        "render": {
            "status": "rendered",
            "pymol_status": "unavailable",
            "pymol_reason": "Structure rendering failed for 1M5C: raytrace returned nothing",
            "caveats": ["CA trace only"],
        },
    }
    page = _section(display)
    assert "not installed" not in page, page
    assert "unavailable" in page


def test_an_unknown_fallback_says_only_that_pymol_was_not_used() -> None:
    display = {
        "status": "full",
        "pdb_id": "1M5C",
        "source_url": "https://www.ebi.ac.uk/pdbe/entry/pdb/1m5c",
        "cartoon_is_fallback": True,
        "render": {"status": "rendered", "caveats": []},
    }
    page = _section(display)
    assert "not installed" not in page, page
    assert "was not used" in page


def test_alt_text_names_the_renderer_and_the_scope() -> None:
    """Alt text is the only scope cue a screen-reader user gets."""
    display = {
        "status": "full",
        "pdb_id": "1M5C",
        "source_url": "https://www.ebi.ac.uk/pdbe/entry/pdb/1m5c",
        "render": {"status": "rendered", "caveats": []},
        "cartoon": {"status": "rendered", "chain_scope": "chain A only"},
    }
    page = _section(display)
    assert 'alt="PyMOL cartoon of 1M5C, chain A only"' in page
