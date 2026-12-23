"""The figures use Arial, or its replacement shipped with chromattice."""

from matplotlib import font_manager

from chromattice.figures import find_font


def test_font_is_found():
    font = find_font()
    assert font in ("Arial", "Liberation Sans")
    font_manager.findfont(font, fallback_to_default=False)  # or it raises


def test_replacement_without_arial(monkeypatch):
    monkeypatch.setattr(font_manager, "get_font_names", lambda: [])
    assert find_font() == "Liberation Sans"
