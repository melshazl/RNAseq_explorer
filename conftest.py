"""Application tests never depend on external NCBI availability."""
import pytest

@pytest.fixture(autouse=True)
def offline_reference_lookup(monkeypatch):
    from rnaseq.data import ValidationError
    def offline(accession):raise ValidationError("Network lookup mocked offline for this test; an uploaded GenBank can still verify the reference.")
    monkeypatch.setattr("rnaseq.reference_ui.cached_reference",offline)
