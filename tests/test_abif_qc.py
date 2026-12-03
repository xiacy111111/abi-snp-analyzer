# -*- coding: utf-8 -*-
"""ABIF structural QC and peak-classification regression tests (v1.1.3).

Builds minimal but valid ABIF binaries so each QC branch can be exercised
without shipping large fixtures:

* a missing or invalid ``FWO_`` channel order is rejected (never assumed GATC);
* ``PLOC.2`` must match ``PBAS.2`` length, be strictly increasing and stay
  inside the trace;
* a missing or short ``PCON.2`` quality track is rejected (never padded);
* exactly one peak-calling rule exists, and a zero-intensity channel is never
  a valid peak (including ``signal_ratio == 0``).
"""

import os
import struct
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from chromatogram import AbifParser, Trace  # noqa: E402

BASES = "GATC"          # DATA.9..12 order used by the fixtures


def _build_abif(path, *, channel_order="GATC", ploc=(10, 20, 30, 35),
                basecalls="GATC", pcon="IIII", trace_len=40,
                channels=None):
    """Write a minimal ABIF file with DATA.9..12 int16 arrays."""
    channels = channels or {
        "A": [0] * trace_len,
        "C": [0] * trace_len,
        "G": [0] * trace_len,
        "T": [0] * trace_len,
    }
    entries = []          # (name, number, element_type, payload_bytes)
    entries.append(("PBAS", 2, 2, basecalls.encode("ascii")))
    entries.append(("FWO_", 1, 2, channel_order.encode("ascii")))
    if ploc is not None:
        payload = b"".join(struct.pack(">h", int(p)) for p in ploc)
        entries.append(("PLOC", 2, 4, payload))
    if pcon is not None:
        entries.append(("PCON", 2, 1, bytes(ord(c) for c in pcon)))
    for offset, base in enumerate(BASES, start=9):
        payload = b"".join(struct.pack(">h", int(v)) for v in channels[base])
        entries.append(("DATA", offset, 4, payload))

    header_size = 128
    entry_size = 28
    directory_offset = header_size
    data_offset = directory_offset + entry_size * len(entries)

    body = bytearray(header_size)
    body[0:4] = b"ABIF"
    struct.pack_into(">h", body, 4, 101)
    body[6:10] = b"tdir"
    struct.pack_into(">h", body, 16, entry_size)
    struct.pack_into(">i", body, 18, len(entries))
    struct.pack_into(">i", body, 26, directory_offset)

    directory = bytearray()
    blob = bytearray()
    for name, number, element_type, payload in entries:
        entry = bytearray(entry_size)
        entry[0:4] = name.encode("ascii")
        struct.pack_into(">i", entry, 4, number)
        struct.pack_into(">h", entry, 8, element_type)
        struct.pack_into(">i", entry, 16, len(payload))
        if len(payload) <= 4:
            entry[20:20 + len(payload)] = payload
            offset = 0
        else:
            offset = data_offset + len(blob)
            struct.pack_into(">i", entry, 20, offset)
            blob.extend(payload)
        directory.extend(entry)

    with open(path, "wb") as handle:
        handle.write(bytes(body) + bytes(directory) + bytes(blob))


def _parser():
    return AbifParser()


# ---------------------------------------------------------------------------
# structural QC
# ---------------------------------------------------------------------------

def test_valid_minimal_file_parses(tmp_path):
    path = str(tmp_path / "ok.ab1")
    _build_abif(path)
    parser = _parser()
    trace = parser.read_abi(path)
    assert trace is not None, parser.last_qc
    assert trace.basecalls1 == "GATC"
    assert trace.channel_order == "GATC"
    assert len(trace.qual) == 4
    assert parser.last_qc["status"] == "ok"


@pytest.mark.parametrize("order", ["", "ACG", "ACGTN", "AAAA"])
def test_missing_or_invalid_fwo_is_rejected(tmp_path, order):
    path = str(tmp_path / "fwo.ab1")
    _build_abif(path, channel_order=order)
    parser = _parser()
    assert parser.read_abi(path) is None
    assert "FWO_" in parser.last_qc["reason"]
    assert parser.last_qc["fwo"] == order


def test_ploc_must_be_strictly_increasing(tmp_path):
    for ploc in [(10, 10, 30, 35), (30, 20, 10, 35)]:
        path = str(tmp_path / "ploc.ab1")
        _build_abif(path, ploc=ploc)
        parser = _parser()
        assert parser.read_abi(path) is None
        assert "PLOC" in parser.last_qc["reason"]


def test_ploc_out_of_range_is_rejected(tmp_path):
    path = str(tmp_path / "range.ab1")
    _build_abif(path, ploc=(10, 20, 30, 99), trace_len=40)
    parser = _parser()
    assert parser.read_abi(path) is None
    assert "PLOC" in parser.last_qc["reason"]


def test_ploc_length_must_match_pbas(tmp_path):
    path = str(tmp_path / "len.ab1")
    _build_abif(path, ploc=(10, 20), basecalls="GATC")
    parser = _parser()
    assert parser.read_abi(path) is None
    assert "length" in parser.last_qc["reason"]


def test_missing_ploc_is_rejected(tmp_path):
    path = str(tmp_path / "noploc.ab1")
    _build_abif(path, ploc=None)
    parser = _parser()
    assert parser.read_abi(path) is None
    assert "PLOC" in parser.last_qc["reason"]


def test_missing_pcon_is_rejected(tmp_path):
    path = str(tmp_path / "nopcon.ab1")
    _build_abif(path, pcon=None)
    parser = _parser()
    assert parser.read_abi(path) is None
    assert "PCON" in parser.last_qc["reason"]


def test_short_pcon_is_rejected_not_padded(tmp_path):
    path = str(tmp_path / "shortpcon.ab1")
    _build_abif(path, pcon="II")          # 2 quality values for 4 bases
    parser = _parser()
    assert parser.read_abi(path) is None
    assert "PCON" in parser.last_qc["reason"]
    assert parser.last_qc["quality_count"] == 2


# ---------------------------------------------------------------------------
# peak classification (single authoritative rule)
# ---------------------------------------------------------------------------

def _trace_with_intensities(heights, pos=10, quality=40, length=40):
    trace = Trace()
    trace.basecallpos = [pos]
    trace.basecalls1 = "A"
    trace.qual = [quality]
    for base, height in zip("ACGT", heights):
        signal = np.zeros(length, dtype=np.int16)
        signal[pos] = height
        trace.traceACGT[base] = signal
    return trace


def _status(heights, signal_ratio=0.3):
    parser = _parser()
    trace = _trace_with_intensities(heights)
    starts, ends = parser._base_intervals(trace.basecallpos)
    state = parser._peak_call_state(trace, 0, starts[0], ends[0], signal_ratio)
    return state["status"], state["valid_peaks"]


def test_single_peak_is_homozygous_at_any_ratio():
    status, valid = _status([100, 0, 0, 0], signal_ratio=0.0)
    assert status == "homozygous"
    assert [b for b, _ in valid] == ["A"]


def test_zero_signal_is_not_a_peak_at_ratio_zero():
    status, valid = _status([0, 0, 0, 0], signal_ratio=0.0)
    assert status == "no_signal"
    assert valid == []


def test_two_peaks_are_heterozygous():
    status, valid = _status([100, 50, 0, 0], signal_ratio=0.3)
    assert status == "heterozygous"
    assert [b for b, _ in valid] == ["A", "C"]


def test_three_peaks_are_ambiguous():
    status, _ = _status([100, 50, 40, 0], signal_ratio=0.3)
    assert status == "ambiguous_3plus_peaks"


def test_four_peaks_are_ambiguous():
    status, _ = _status([100, 50, 40, 30], signal_ratio=0.3)
    assert status == "ambiguous_3plus_peaks"


def test_low_quality_overrides_peaks():
    trace = _trace_with_intensities([100, 50, 0, 0], quality=1)
    parser = _parser()
    starts, ends = parser._base_intervals([10])
    state = parser._peak_call_state(trace, 0, starts[0], ends[0], 0.3, 5)
    assert state["status"] == "low_quality"
    assert state["valid_peaks"] == []


def test_main_and_chromatogram_share_one_implementation():
    """Parity: the GUI class must be the very same object as this module's."""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from _app_loader import load_app

    app = load_app()
    assert app.AbifParser is AbifParser
    assert app.Trace is Trace
