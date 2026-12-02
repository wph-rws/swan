"""Check diffraction workspace allocation before its dimensions are read."""

from __future__ import annotations

from pathlib import Path

from test_speed_routes import SD, _run


def test_diffraction_allocates_workspace_before_asking_its_size(tmp_path: Path):
    deck = SD.stationary(extra="DIFFRACTION")
    height = _run(tmp_path / "diffraction", deck)
    # A build with runtime checks stops in DIFPAR when it asks the size of
    # a workspace that is not allocated yet.
    assert max(height) > 1.0
