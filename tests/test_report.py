"""QC report rendering tests."""
from __future__ import annotations

from homerun.report import _AXIS_SCALE_NOTE, _build_qc_html


def test_nucleotide_frequency_plot_has_axis_scaling_note(tmp_path):
    (tmp_path / "nucleotide_frequency.png").write_bytes(b"png")
    (tmp_path / "read_length_distribution.png").write_bytes(b"png")

    html = _build_qc_html("homo_sapiens", "K562", tmp_path, "2026-11-30")

    assert html.count(_AXIS_SCALE_NOTE) == 1
    note_position = html.index(_AXIS_SCALE_NOTE)
    nucleotide_position = html.index("nucleotide_frequency.png")
    assert nucleotide_position < note_position
    assert _AXIS_SCALE_NOTE not in html[:nucleotide_position]


def test_each_nucleotide_frequency_plot_gets_its_own_note(tmp_path):
    stems = (
        "nucleotide_frequency",
        "nucleotide_frequency_per_replicate",
        "tss_nucleotide_frequency",
        "Aplot",
    )
    for stem in stems:
        (tmp_path / f"{stem}.png").write_bytes(b"png")

    html = _build_qc_html("homo_sapiens", "K562", tmp_path, "2026-11-30")

    assert html.count(_AXIS_SCALE_NOTE) == len(stems)
