"""Unit tests never log in to SlideRule; live tests (tests/test_integration.py) do."""

import pytest


@pytest.fixture(autouse=True)
def _no_sliderule_login(monkeypatch):
    monkeypatch.setattr("HydroEO.satellites.icesat2._init_sliderule", lambda: None)
