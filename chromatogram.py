# -*- coding: utf-8 -*-
"""Chromatogram processing — the single authoritative ABIF/peak-call module.

Classes
-------
Trace      : raw ABIF trace container
BaseCalls  : processed base-call container
AbifParser : ABIF reader, peak classifier and IUPAC sequence builder

IUPAC utilities
---------------
``_iupac_code``, ``_IUPAC_TO_BASES``, ``_is_reliable_diploid_iupac``,
``_compute_allele_freqs_from_iupac``, ``convert_iupac_to_diploid``.

v1.1.3 note
-----------
This module is the *only* implementation of the peak-calling rule.  The main
application imports ``AbifParser``/``Trace``/``BaseCalls`` from here instead of
carrying a second copy, so the GUI and any head-less test can never drift
apart.  The rule is the one the published 88-sample analysis used: a position
is heterozygous when exactly two intensity-sorted peaks have
``secondary/primary >= signal_ratio``; there is **no** extra absolute-intensity
override (an earlier duplicate copy in this file clamped dominant peaks below
150 counts to homozygous, which would silently change calls).
"""

import struct
from typing import Dict, List, Optional, Tuple
from collections import Counter

import numpy as np

#: The four trace channels, in ABIF DATA.9..DATA.12 order.
CHANNEL_BASES = "ACGT"

#: Peak-call states that are not reliable diploid genotypes.  These must be
#: emitted as missing (``N`` in the IUPAC consensus, ``--`` in the genotype
#: matrix) on *both* the ``basecall()`` path and the ``generate_iupac_sequence()``
#: path, so that a rejected QC position can never leak the instrument base into
#: the final genotype matrix or downstream population statistics.
REJECTED_QC_STATUSES = frozenset(
    {"low_quality", "no_signal", "false_peak", "ambiguous_3plus_peaks"}
)


class Trace:
    """Raw trace data recovered from one ABIF file."""

    def __init__(self):
        self.leadingGaps = 0
        self.trailingGaps = 0
        self.basecalls1 = ""
        self.basecalls2 = ""
        self.qual = []
        self.basecallpos = []
        self.channel_order = ""
        self.traceACGT = {
            'A': np.array([]),
            'C': np.array([]),
            'G': np.array([]),
            'T': np.array([]),
        }

    @property
    def base_calls(self):
        """Alias kept for older callers/tests (PBAS.2 sequence)."""
        return self.basecalls1


class BaseCalls:
    def __init__(self):
        self.consensus = ""
        self.primary = ""
        self.secondary = ""
        self.secDecompose = ""
        self.bcPos = []
        self.estQual = []
        self.heterozygote_info = []


class AbifQcError(ValueError):
    """Raised internally when an ABIF file fails a structural QC check."""


class AbifParser:
    """ABIF binary reader and peak detector."""

    def __init__(self):
        #: Structured QC record for the most recent ``read_abi`` call.  This
        #: is what the GUI/manifest should persist when a file is rejected.
        self.last_qc: Dict[str, object] = {}

    # -- low level helpers -------------------------------------------------
    @staticmethod
    def _read_bin_str(buffer: bytes, pos: int, length: int) -> str:
        return buffer[pos:pos+length].decode('ascii', errors='ignore').strip('\x00')

    @staticmethod
    def _read_bin_i16(buffer: bytes, pos: int) -> int:
        return struct.unpack('>h', buffer[pos:pos+2])[0]

    @staticmethod
    def _read_bin_i32(buffer: bytes, pos: int) -> int:
        return struct.unpack('>i', buffer[pos:pos+4])[0]

    @staticmethod
    def _read_bin_ui8(buffer: bytes, pos: int) -> int:
        return buffer[pos]

    @staticmethod
    def _replace_non_dna(sequence: str) -> str:
        sequence = sequence.upper()
        return "".join(base if base in "ACGT" else "N" for base in sequence)

    def _fail(self, filename: str, reason: str, **extra) -> None:
        """Record a structured QC failure and print it once."""
        self.last_qc.update({
            "file": filename,
            "status": "rejected",
            "reason": reason,
        })
        self.last_qc.update(extra)
        print(f"ABIF QC failure [{reason}]: {filename}")

    # -- reader ------------------------------------------------------------
    def read_abi(self, filename: str) -> Optional[Trace]:
        """Read an ABIF file with bounds checks and structural QC.

        Rejected files return ``None`` and leave a structured record in
        ``self.last_qc`` describing exactly which check failed.  In particular
        a missing/invalid ``FWO_`` channel order is never silently replaced by
        ``GATC``, and a missing/short ``PCON`` quality track is never padded
        with zeros and treated as normal.
        """
        self.last_qc = {"file": filename, "status": "pending", "reason": ""}
        try:
            with open(filename, "rb") as file_handle:
                buffer = file_handle.read()

            if len(buffer) < 30:
                self._fail(filename, "header too short")
                return None
            if self._read_bin_str(buffer, 0, 4) != "ABIF":
                self._fail(filename, "not an ABIF file")
                return None

            entry_size = self._read_bin_i16(buffer, 16)
            entry_count = self._read_bin_i32(buffer, 18)
            directory_offset = self._read_bin_i32(buffer, 26)
            if entry_size < 28 or entry_count < 0 or directory_offset < 0:
                self._fail(filename, "invalid directory metadata")
                return None
            if entry_count > 1_000_000:
                self._fail(filename, "unreasonable directory-entry count",
                           entry_count=entry_count)
                return None
            directory_end = directory_offset + entry_count * entry_size
            if directory_offset > len(buffer) or directory_end > len(buffer):
                self._fail(filename, "directory extends beyond end of file")
                return None

            trace = Trace()
            channel_order = ""
            raw_traces = {9: [], 10: [], 11: [], 12: []}
            have_ploc = False
            have_pcon = False

            for entry_index in range(entry_count):
                entry_offset = directory_offset + entry_index * entry_size
                if entry_offset < 0 or entry_offset + 28 > len(buffer):
                    self._fail(filename,
                               f"truncated directory entry {entry_index}")
                    return None

                name = self._read_bin_str(buffer, entry_offset, 4)
                number = self._read_bin_i32(buffer, entry_offset + 4)
                element_type = self._read_bin_i16(buffer, entry_offset + 8)
                data_size = self._read_bin_i32(buffer, entry_offset + 16)
                data_offset = self._read_bin_i32(buffer, entry_offset + 20)
                if data_size < 0:
                    self._fail(filename, f"negative data size in {name}.{number}")
                    return None

                key = f"{name}.{number}"
                data_start = data_offset if data_size > 4 else entry_offset + 20
                data_end = data_start + data_size
                if data_start < 0 or data_end < data_start or data_end > len(buffer):
                    self._fail(filename, f"tag {key} points outside the file")
                    return None

                # Applied Biosystems writes PCON.2 with element type 2 (char)
                # even though the payload is a byte array.
                if name == "PCON":
                    element_type = 1

                if element_type == 2:
                    data_string = self._read_bin_str(buffer, data_start, data_size)
                    if key == "PBAS.2":
                        trace.basecalls1 = self._replace_non_dna(data_string)
                    elif key == "P2BA.1":
                        trace.basecalls2 = self._replace_non_dna(data_string)
                    elif key == "FWO_.1":
                        channel_order = data_string.upper()
                elif element_type == 4:
                    if data_size % 2:
                        self._fail(filename, f"odd byte count for 16-bit tag {key}")
                        return None
                    values = [
                        self._read_bin_i16(buffer, data_start + index * 2)
                        for index in range(data_size // 2)
                    ]
                    if key == "PLOC.2":
                        trace.basecallpos = values
                        have_ploc = True
                    elif key.startswith("DATA.") and number in raw_traces:
                        raw_traces[number] = values
                elif element_type == 1 and key == "PCON.2":
                    trace.qual = [
                        self._read_bin_ui8(buffer, data_start + index)
                        for index in range(data_size)
                    ]
                    have_pcon = True

            # --- FWO_ channel order: four distinct bases, never guessed -----
            if len(channel_order) != 4 or set(channel_order) != set("ACGT"):
                self._fail(
                    filename,
                    "missing or invalid FWO_ channel order",
                    fwo=channel_order,
                    hint="supply a valid FWO_.1 (four distinct A/C/G/T bases)",
                )
                return None
            trace.channel_order = channel_order

            for offset, base in enumerate(channel_order):
                trace.traceACGT[base] = np.asarray(raw_traces[9 + offset])

            if not trace.basecalls1:
                self._fail(filename, "missing PBAS.2 base calls")
                return None
            if not have_ploc or not trace.basecallpos:
                self._fail(filename, "missing PLOC.2 base positions")
                return None
            if any(trace.traceACGT[base].size == 0 for base in "ACGT"):
                self._fail(filename, "missing one or more DATA.9-12 channels")
                return None

            trace_length = min(trace.traceACGT[base].size for base in "ACGT")
            for base in "ACGT":
                trace.traceACGT[base] = trace.traceACGT[base][:trace_length]

            # --- PLOC: same length as PBAS, strictly increasing, in range ---
            if len(trace.basecallpos) != len(trace.basecalls1):
                self._fail(
                    filename, "PLOC.2 length differs from PBAS.2",
                    ploc_count=len(trace.basecallpos),
                    basecall_count=len(trace.basecalls1))
                return None
            positions = list(trace.basecallpos)
            if any(b <= a for a, b in zip(positions, positions[1:])):
                self._fail(filename, "PLOC.2 positions are not strictly increasing")
                return None
            if positions[0] < 0 or positions[-1] >= trace_length:
                self._fail(
                    filename, "PLOC.2 position outside the trace",
                    first=positions[0], last=positions[-1],
                    trace_length=trace_length)
                return None

            # --- PCON: full, usable quality track --------------------------
            if not have_pcon:
                self._fail(filename, "missing PCON.2 base-quality track")
                return None
            if len(trace.qual) < len(trace.basecalls1):
                self._fail(
                    filename, "PCON.2 quality track shorter than PBAS.2",
                    quality_count=len(trace.qual),
                    basecall_count=len(trace.basecalls1))
                return None
            trace.qual = [int(q) for q in trace.qual[:len(trace.basecalls1)]]

            self.last_qc.update({
                "status": "ok",
                "reason": "",
                "base_count": len(trace.basecalls1),
                "trace_length": trace_length,
                "channel_order": channel_order,
            })
            return trace
        except (OSError, struct.error, IndexError, TypeError, ValueError) as exc:
            self._fail(filename, f"parse error: {exc}")
            return None

    # ------------------------------------------------------------------
    # peak detection
    # ------------------------------------------------------------------
    def _find_peak(self, signal: np.ndarray, start: float, end: float) -> Tuple[int, int]:
        start_i = max(1, int(np.floor(start)))
        end_i = min(len(signal) - 1, int(np.floor(end)))

        if start_i >= end_i:
            return int(np.floor(start)), 0

        best_idx = start_i
        best_val = 0

        for i in range(start_i, end_i):
            if ((signal[i-1] <= signal[i] and signal[i] > signal[i+1]) or
                    (signal[i-1] < signal[i] and signal[i] >= signal[i+1])):
                if signal[i] > best_val:
                    best_val = signal[i]
                    best_idx = i

        # No fallback to the interval max: a monotonic stretch inside an
        # interval is spill-over from an adjacent base, not a real peak.
        return best_idx, best_val

    @staticmethod
    def _base_intervals(base_positions):
        """Return midpoint-bounded signal intervals for every called base."""
        if not base_positions:
            return [], []
        starts = []
        ends = []
        for index, position in enumerate(base_positions):
            if index == 0:
                left_spacing = (
                    base_positions[1] - position
                    if len(base_positions) > 1
                    else max(position, 1)
                )
            else:
                left_spacing = position - base_positions[index - 1]
            if index == len(base_positions) - 1:
                right_spacing = left_spacing
            else:
                right_spacing = base_positions[index + 1] - position
            starts.append(position - 0.5 * left_spacing)
            ends.append(position + 0.5 * right_spacing)
        return starts, ends

    def _peak_call_state(
        self,
        trace,
        base_index,
        interval_start,
        interval_end,
        signal_ratio,
        minimum_base_quality=5,
    ):
        """Classify one trace position using the authoritative peak rule."""
        quality = trace.qual[base_index] if base_index < len(trace.qual) else 0
        peaks = {}
        for base in CHANNEL_BASES:
            peak_index, peak_value = self._find_peak(
                trace.traceACGT[base], interval_start, interval_end
            )
            peaks[base] = {
                "position": peak_index,
                "intensity": max(float(peak_value), 0.0),
            }

        ordered = sorted(
            peaks.items(), key=lambda item: (-item[1]["intensity"], item[0])
        )
        maximum = ordered[0][1]["intensity"] if ordered else 0.0
        for _, peak in ordered:
            peak["ratio"] = peak["intensity"] / maximum if maximum > 0 else 0.0

        if quality < minimum_base_quality:
            status = "low_quality"
            valid = []
        elif maximum <= 0:
            status = "no_signal"
            valid = []
        else:
            # A zero-intensity channel can never be a valid peak, even when
            # signal_ratio == 0 (ratio >= 0 would otherwise admit all four
            # channels and turn an empty position into a 3+ peak ambiguity).
            valid = [
                item for item in ordered
                if item[1]["intensity"] > 0 and item[1]["ratio"] >= signal_ratio
            ]
            if not valid:
                status = "no_signal"
            elif len(valid) == 1:
                status = "homozygous"
            elif len(valid) == 2:
                status = "heterozygous"
            else:
                status = "ambiguous_3plus_peaks"

        return {
            "status": status,
            "quality": quality,
            "ordered_peaks": ordered,
            "valid_peaks": valid,
            "maximum_intensity": maximum,
        }

    @staticmethod
    def _filter_false_peaks(all_states, false_peak_threshold=0.2, neighbor_count=5):
        """Reclassify noise-only positions as ``false_peak``.

        Each position's maximum peak intensity is compared with the average of
        the *neighbor_count* positions immediately before and after.  If the
        ratio falls below *false_peak_threshold*, the position is reclassified
        as ``false_peak`` (no genuine base call).
        """
        n = len(all_states)
        for i in range(n):
            max_intensity = all_states[i].get("maximum_intensity", 0)
            if max_intensity <= 0:
                continue

            neighbors = []
            for j in range(max(0, i - neighbor_count),
                           min(n, i + neighbor_count + 1)):
                if j == i:
                    continue
                neighbor_max = all_states[j].get("maximum_intensity", 0)
                if neighbor_max > 0:
                    neighbors.append(neighbor_max)

            if len(neighbors) < 3:
                continue

            avg_neighbor = sum(neighbors) / len(neighbors)
            if avg_neighbor > 0 and max_intensity < avg_neighbor * false_peak_threshold:
                all_states[i]["status"] = "false_peak"
                all_states[i]["valid_peaks"] = []

        return all_states

    def _classify_all(self, tr, sigratio, minimum_base_quality):
        starts, ends = self._base_intervals(tr.basecallpos)
        states = [
            self._peak_call_state(tr, index, starts[index], ends[index],
                                  sigratio, minimum_base_quality)
            for index in range(len(starts))
        ]
        states = self._filter_false_peaks(states, false_peak_threshold=0.2,
                                          neighbor_count=5)
        return starts, ends, states

    def detect_heterozygotes(
        self,
        tr: Trace,
        sigratio: float = 0.3,
        trim_bp: int = 20,
        minimum_base_quality: int = 5,
    ) -> List[Dict]:
        """Detect two-peak heterozygotes and flag three-plus-peak ambiguity."""
        if not 0.0 <= sigratio <= 1.0:
            raise ValueError("sigratio must be between 0 and 1")
        if trim_bp < 0 or minimum_base_quality < 0:
            raise ValueError("trim_bp and minimum_base_quality must be non-negative")

        starts, ends, all_states = self._classify_all(
            tr, sigratio, minimum_base_quality)
        total_positions = len(starts)

        detections = []
        for index in range(total_positions):
            if index < trim_bp or index >= total_positions - trim_bp:
                continue
            state = all_states[index]
            if state["status"] not in {
                "heterozygous",
                "ambiguous_3plus_peaks",
            }:
                continue

            valid = state["valid_peaks"]
            bases = [base for base, _ in valid]
            detections.append(
                {
                    "position": index,
                    "peak_position": tr.basecallpos[index],
                    "bases": bases,
                    "intensities": [peak["intensity"] for _, peak in valid],
                    "ratios": [peak["ratio"] for _, peak in valid],
                    "iupac_code": _iupac_code(bases),
                    "is_heterozygote": state["status"] == "heterozygous",
                    "qc_status": (
                        "ok"
                        if state["status"] == "heterozygous"
                        else "ambiguous_3plus_peaks"
                    ),
                    "base_quality": state["quality"],
                    "primary_base": bases[0] if bases else "",
                    "secondary_base": bases[1] if len(bases) > 1 else "",
                }
            )
        return detections

    def rejected_positions(
        self,
        tr: Trace,
        sigratio: float = 0.3,
        minimum_base_quality: int = 5,
    ) -> List[Dict]:
        """Return every position classified as a rejected QC state.

        Uses the same authoritative classifier as ``basecall()`` and
        ``detect_heterozygotes()``.  Each entry records the 0-based sample
        position, its ``status``, the ``quality``, and the instrument base call
        that must be masked to ``N``.  This is the QC-report counterpart of the
        mask applied in ``generate_iupac_sequence()``.
        """
        starts, ends, all_states = self._classify_all(
            tr, sigratio, minimum_base_quality)
        rejected = []
        for index, state in enumerate(all_states):
            if state["status"] in REJECTED_QC_STATUSES:
                rejected.append({
                    "position": index,
                    "peak_position": tr.basecallpos[index],
                    "status": state["status"],
                    "quality": state["quality"],
                    "instrument_base": (
                        tr.basecalls1[index]
                        if index < len(tr.basecalls1) else ""
                    ),
                })
        return rejected

    def generate_iupac_sequence(
        self,
        tr: Trace,
        heterozygotes: List[Dict],
        trim_bp: int = 20,
        sigratio: float = 0.3,
        minimum_base_quality: int = 5,
    ) -> str:
        """Generate the IUPAC-coded sequence from base calls and detections.

        This is the production path that feeds the alignment and final genotype
        matrix.  To match ``basecall()`` and enforce a single, consistent QC
        policy, every position classified as ``low_quality``, ``no_signal``,
        ``false_peak`` or ``ambiguous_3plus_peaks`` by the authoritative peak
        classifier is masked to ``N`` (missing), so the instrument base call is
        never carried into the consensus or decoded as a homozygous genotype.
        ``trim_bp`` bases at each end are also masked to ``N``.
        """
        sequence = list(tr.basecalls1)
        total_positions = len(sequence)

        for i in range(trim_bp):
            if i < total_positions:
                sequence[i] = 'N'
        for i in range(total_positions - trim_bp, total_positions):
            if i >= 0:
                sequence[i] = 'N'

        # Enforce the rejected-state mask using the one authoritative classifier
        # (identical to basecall() and detect_heterozygotes()).  v1.1.2/v1.1.3
        # masked only trim_bp edges and ambiguous_3plus_peaks, leaving
        # low_quality/no_signal/false_peak positions as callable instrument
        # bases in the production matrix.
        for item in self.rejected_positions(tr, sigratio, minimum_base_quality):
            pos = item["position"]
            if pos < len(sequence):
                sequence[pos] = 'N'

        for het in heterozygotes:
            pos = het['position']
            if pos < len(sequence):
                qc = het.get('qc_status', 'ok')
                if qc == 'ambiguous_3plus_peaks':
                    sequence[pos] = 'N'
                    continue
                sequence[pos] = het['iupac_code']

        return ''.join(sequence)

    def basecall(
        self,
        tr: Trace,
        sigratio: float = 0.3,
        minimum_base_quality: int = 5,
        trim_bp: int = 20,
    ) -> BaseCalls:
        """Generate primary/secondary calls using the shared peak classifier."""
        if not 0.0 <= sigratio <= 1.0:
            raise ValueError("sigratio must be between 0 and 1")
        starts, ends, all_states = self._classify_all(
            tr, sigratio, minimum_base_quality)
        total_positions = len(starts)

        calls = BaseCalls()
        for index in range(total_positions):
            state = all_states[index]
            valid = state["valid_peaks"]
            selected_position = (
                valid[0][1]["position"]
                if valid
                else int((starts[index] + ends[index]) / 2)
            )

            if (index < trim_bp or index >= total_positions - trim_bp
                    or state["status"] == "false_peak"):
                calls.primary += "N"
                calls.secondary += "N"
                calls.consensus += "N"
                calls.heterozygote_info.append((selected_position, [], []))
            elif state["status"] == "homozygous":
                base = valid[0][0]
                calls.primary += base
                calls.secondary += base
                calls.consensus += base
                calls.heterozygote_info.append((selected_position, [base], [1.0]))
            elif state["status"] == "heterozygous":
                bases = [base for base, _ in valid]
                ratios = [peak["ratio"] for _, peak in valid]
                calls.primary += bases[0]
                calls.secondary += _iupac_code(bases)
                calls.consensus += "N"
                calls.heterozygote_info.append((selected_position, bases, ratios))
            else:
                calls.primary += "N"
                calls.secondary += "N"
                calls.consensus += "N"
                calls.heterozygote_info.append((selected_position, [], []))
            calls.bcPos.append(selected_position)

        calls.estQual = list(tr.qual[: len(calls.primary)])
        if len(calls.estQual) < len(calls.primary):
            calls.estQual.extend([0] * (len(calls.primary) - len(calls.estQual)))
        return calls

    def _estimate_qualities_simple(self, bc: BaseCalls, tr: Trace):
        bc.estQual = [30] * len(bc.primary)


# ---------- IUPAC utilities ----------

_IUPAC_MAP = {
    frozenset(['A', 'G']): 'R', frozenset(['C', 'T']): 'Y',
    frozenset(['C', 'G']): 'S', frozenset(['A', 'T']): 'W',
    frozenset(['G', 'T']): 'K', frozenset(['A', 'C']): 'M',
    frozenset(['A', 'C', 'G']): 'V', frozenset(['A', 'C', 'T']): 'H',
    frozenset(['A', 'G', 'T']): 'D', frozenset(['C', 'G', 'T']): 'B',
    frozenset(['A', 'C', 'G', 'T']): 'N',
}


def _iupac_code(bases: List[str]) -> str:
    return _IUPAC_MAP.get(frozenset(bases), 'N')


# IUPAC code to set of bases mapping (for decomposing heterozygous codes)
_IUPAC_TO_BASES = {
    'A': ['A'], 'C': ['C'], 'G': ['G'], 'T': ['T'],
    'R': ['A', 'G'], 'Y': ['C', 'T'], 'S': ['C', 'G'], 'W': ['A', 'T'],
    'K': ['G', 'T'], 'M': ['A', 'C'],
    'V': ['A', 'C', 'G'], 'H': ['A', 'C', 'T'],
    'D': ['A', 'G', 'T'], 'B': ['C', 'G', 'T'],
    'N': [], '-': []
}


def _is_reliable_diploid_iupac(code: str) -> bool:
    """True for single bases and the six two-allele IUPAC codes."""
    return code in {'A', 'C', 'G', 'T', 'R', 'Y', 'S', 'W', 'K', 'M'}


def _compute_allele_freqs_from_iupac(bases_list):
    """Per-allele frequencies by decomposing reliable diploid IUPAC codes."""
    counter = Counter()
    total = 0
    for b in bases_list:
        if _is_reliable_diploid_iupac(b):
            for a in _IUPAC_TO_BASES.get(b, []):
                counter[a] += 1
                total += 1
    if total == 0:
        return {}
    return {k: v / total for k, v in counter.items()}


def convert_iupac_to_diploid(iupac_code, allele_freqs=None):
    """Convert an IUPAC code to a diploid genotype string (``--`` if unclear)."""
    diploid_map = {
        'A': 'AA', 'C': 'CC', 'G': 'GG', 'T': 'TT',
        'R': 'AG', 'Y': 'CT', 'S': 'CG', 'W': 'AT',
        'K': 'GT', 'M': 'AC'
    }
    return diploid_map.get(iupac_code, '--')
