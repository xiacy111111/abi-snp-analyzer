# -*- coding: utf-8 -*-
"""Focused checks for Reviewer 1, Revision 2 (v1.1.4).

Two functional corrections requested by the reviewer, each demonstrated through
the *production* functions rather than a re-implementation:

1. Rejected QC states (``low_quality``, ``no_signal``, ``false_peak``) are
   recorded as missing (``N`` in the IUPAC consensus, ``--`` in the genotype
   matrix) and do not enter downstream population statistics.  The four-sample
   AA/AG/GG + rejected-A check follows a rejected position through
   ``generate_iupac_sequence()`` -> alignment -> ``create_genotype_matrix()``
   -> ``build_population_analysis_inputs()``.

2. D' normalization is corrected so that ``|D'| <= 1`` by construction and the
   phase-unambiguous ten-individual example gives D' = 0.375 (not 1.5 in
   v1.1.2 or the clipped 1.0 in v1.1.3).  The v1.1.3 corrected double-het EM
   weighting is retained.
"""

import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from _app_loader import load_app  # noqa: E402
import linkage_analysis as la  # noqa: E402

APP = load_app()
AbifParser = APP.AbifParser
Trace = APP.Trace


# ---------------------------------------------------------------------------
# Helper: build a synthetic Trace with one base per basecallpos slot
# ---------------------------------------------------------------------------

def _make_trace(basecalls, *, quality=30, peak_height=1000.0, spacing=10,
                channel_heights=None, qualities=None):
    """Create a Trace whose peak for base i sits at basecallpos[i].

    ``channel_heights`` optionally overrides ``{base: {index: height}}``;
    ``qualities`` optionally overrides ``{index: phred}``.
    """
    L = len(basecalls)
    tr = Trace()
    tr.basecalls1 = "".join(basecalls)
    tr.basecallpos = [i * spacing + spacing // 2 for i in range(L)]
    tr.qual = [int((qualities or {}).get(i, quality)) for i in range(L)]
    trace_len = (L + 1) * spacing
    signals = {b: np.zeros(trace_len, dtype=float) for b in "ACGT"}
    for i, base in enumerate(basecalls):
        pos = tr.basecallpos[i]
        signals[base][pos] = peak_height
    for base, overrides in (channel_heights or {}).items():
        for i, height in overrides.items():
            signals[base][tr.basecallpos[i]] = height
    tr.traceACGT = signals
    return tr


# ---------------------------------------------------------------------------
# 1. D' normalization (Q2)
# ---------------------------------------------------------------------------

def _reviewer_ten_individuals():
    """7 AA/CC, 1 AA/GG, 1 TT/CC, 1 TT/GG -> D=0.06, Dmax=0.16, D'=0.375."""
    genos = {}
    loci = ["A", "B"]
    combos = [("AA", "CC")] * 7 + [("AA", "GG"), ("TT", "CC"), ("TT", "GG")]
    for i, (g1, g2) in enumerate(combos):
        genos[f"S{i}"] = {"A": (g1[0], g1[1]), "B": (g2[0], g2[1])}
    return genos, loci, {f"S{i}": "P1" for i in range(10)}


def test_dprime_reviewer_ten_individual_example():
    genos, loci, pop = _reviewer_ten_individuals()
    pairs = la.compute_pairwise_ld(genos, loci, pop, n_permutations=1)
    assert pairs[0].d_prime == pytest.approx(0.375, abs=1e-9)
    assert pairs[0].r2 == pytest.approx(0.140625, abs=1e-9)


def test_dprime_from_haplotypes_known_expected_values():
    # reviewer's haplotype frequencies 0.7, 0.1, 0.1, 0.1
    r2, d_prime = la._ld_from_haplotypes(np.array([0.7, 0.1, 0.1, 0.1]))
    assert d_prime == pytest.approx(0.375, abs=1e-9)
    assert r2 == pytest.approx(0.140625, abs=1e-9)
    # perfect coupling (D>0 -> D'=+1): only A0B0 and A1B1 present
    _, d_pos = la._ld_from_haplotypes(np.array([0.5, 0.0, 0.0, 0.5]))
    assert d_pos == pytest.approx(1.0, abs=1e-9)
    # perfect repulsion (D<0 -> D'=-1): only A0B1 and A1B0 present
    _, d_neg = la._ld_from_haplotypes(np.array([0.0, 0.5, 0.5, 0.0]))
    assert d_neg == pytest.approx(-1.0, abs=1e-9)
    # linkage equilibrium (D=0 -> D'=0)
    _, d_eq = la._ld_from_haplotypes(np.array([0.36, 0.24, 0.24, 0.16]))
    assert d_eq == pytest.approx(0.0, abs=1e-9)


def test_dprime_example_workbook_all_within_bounds():
    """The public example workbook's 90 within-group D' stay in [-1, 1]."""
    import openpyxl
    import re
    wb = openpyxl.load_workbook(
        os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                     "examples", "genotype_matrix-2.xlsx"),
        data_only=True)
    rows = list(wb["Genotype_Matrix"].iter_rows(values_only=True))
    loci = list(rows[0][1:])
    genos, pop = {}, {}
    for row in rows[1:]:
        sid = row[0]
        if not sid:
            continue
        m = re.search(r"_(P\d+)", sid)
        pop[sid] = m.group(1) if m else "ALL"
        genos[sid] = {
            loc: ((str(val)[0], str(val)[1])
                  if val and len(str(val)) == 2 and str(val) != "--" else None)
            for loc, val in zip(loci, row[1:])
        }
    pairs = la.compute_pairwise_ld(genos, loci, pop, n_permutations=0)
    assert len(pairs) == 90
    for pair in pairs:
        assert -1.0 - 1e-9 <= pair.d_prime <= 1.0 + 1e-9
        assert 0.0 <= pair.r2 <= 1.0 + 1e-9


def test_dprime_em_double_het_weighting_retained():
    """v1.1.3 corrected double-het EM posterior remains in place."""
    codes_a = np.array([0] * 30 + [2] * 30)
    codes_b = np.array([0] * 30 + [2] * 30)
    freqs, n = la._em_haplotype_frequencies(codes_a, codes_b)
    assert n == 60
    assert freqs[0] > 0.45 and freqs[3] > 0.45
    _, d_prime = la._ld_from_haplotypes(freqs)
    assert d_prime == pytest.approx(1.0, abs=1e-6)


# ---------------------------------------------------------------------------
# 2. Rejected QC states -> missing (Q1)
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("reject_kind", ["low_quality", "no_signal", "false_peak"])
def test_rejected_state_masked_in_iupac_sequence(reject_kind):
    """A rejected position emits N in IUPAC, matching basecall().primary."""
    L = 60
    target = 30
    basecalls = ["A"] * L
    heights = None
    qualities = None
    if reject_kind == "low_quality":
        qualities = {target: 2}
    elif reject_kind == "no_signal":
        heights = {"A": {target: 0.0}}
    elif reject_kind == "false_peak":
        # tiny isolated peak surrounded by strong neighbours -> false_peak
        heights = {"A": {target: 10.0}}
    tr = _make_trace(basecalls, channel_heights=heights, qualities=qualities)
    parser = AbifParser()
    dets = parser.detect_heterozygotes(tr, sigratio=0.3, minimum_base_quality=5)
    seq = parser.generate_iupac_sequence(
        tr, dets, trim_bp=20, sigratio=0.3, minimum_base_quality=5)
    bc = parser.basecall(tr, sigratio=0.3, minimum_base_quality=5)
    rejected = parser.rejected_positions(tr, sigratio=0.3, minimum_base_quality=5)
    assert seq[target] == "N", f"{reject_kind} must be masked to N"
    assert bc.primary[target] == "N"
    hit = [r for r in rejected if r["position"] == target]
    assert hit and hit[0]["status"] == reject_kind
    assert hit[0]["instrument_base"] == "A"


def test_four_sample_aa_ag_gg_plus_rejected_a_through_matrix_and_stats(tmp_path):
    """Reviewer's controlled check, followed through the production pipeline.

    Three valid genotypes AA, AG, GG plus a fourth sample whose SNP position is
    rejected (low_quality) while carrying instrument base A.  The rejected
    position must become missing (``--``) in the genotype matrix and reduce the
    number of called samples at that locus from four to three.
    """
    L = 60
    target = 30
    # Sample 4 has an A peak with low quality at the target position.
    samples = {
        "S1_AA": _make_trace(["A"] * L),
        "S2_AG": _make_trace(["A"] * L,
                             channel_heights={"G": {target: 600.0}}),
        "S3_GG": _make_trace(["A"] * target + ["G"] + ["A"] * (L - target - 1)),
        "S4_rejected_A": _make_trace(["A"] * L,
                                     qualities={target: 2}),
    }
    parser = AbifParser()
    iupac_by_sample = {}
    for sid, tr in samples.items():
        dets = parser.detect_heterozygotes(
            tr, sigratio=0.3, minimum_base_quality=5)
        seq = parser.generate_iupac_sequence(
            tr, dets, trim_bp=20, sigratio=0.3, minimum_base_quality=5)
        iupac_by_sample[sid] = seq

    # Before decoding: A, R (A/G), G, N
    assert iupac_by_sample["S1_AA"][target] == "A"
    assert iupac_by_sample["S2_AG"][target] == "R"
    assert iupac_by_sample["S3_GG"][target] == "G"
    assert iupac_by_sample["S4_rejected_A"][target] == "N"

    # Build an alignment FASTA from the produced IUPAC sequences and run the
    # actual matrix-generation and statistical-input functions.
    aln = tmp_path / "four.aln"
    aln.write_text(
        "".join(f">{sid}\n{seq}\n" for sid, seq in iupac_by_sample.items()),
        encoding="utf-8")

    from Bio import AlignIO
    alignment = AlignIO.read(str(aln), "fasta")
    retained_ids = set(iupac_by_sample)
    col = APP._analyze_snp_column(alignment, retained_ids, target)
    # 3 called genotypes (AA, AG, GG), 1 missing (--) from the rejected state.
    assert col["call_rate"] == pytest.approx(0.75, abs=1e-9)
    assert col["missing_genotypes"] == 1
    assert col["sample_genotypes"]["S4_rejected_A"] == "--"
    assert col["sample_genotypes"]["S1_AA"] == "AA"
    assert col["sample_genotypes"]["S2_AG"] == "AG"
    assert col["sample_genotypes"]["S3_GG"] == "GG"

    # create_genotype_matrix(): the rejected sample is '--', not 'AA'.
    matrix_xlsx = tmp_path / "matrix.xlsx"
    APP.create_genotype_matrix(
        str(aln), str(matrix_xlsx), similarity_threshold=0.9,
        minor_allele_freq_threshold=0.0, min_observed_heterozygosity=0.0,
        minimum_call_rate=0.5, retained_ids=retained_ids)
    import openpyxl
    rows = list(openpyxl.load_workbook(str(matrix_xlsx),
                                       data_only=True)["Genotype_Matrix"].iter_rows(values_only=True))
    hdr = rows[0]
    snp_idx = hdr.index("SNP_31")  # consensus 1-based position = target + 1
    by_sample = {r[0]: r[snp_idx] for r in rows[1:]}
    assert by_sample["S4_rejected_A"] == "--"
    assert sum(v != "--" for v in by_sample.values()) == 3

    # build_population_analysis_inputs(): only three called samples enter.
    genotype_matrix_data = {f"SNP_{target + 1}": col["sample_genotypes"]}
    populations = {
        "P1": ["S1_AA", "S2_AG"],
        "P2": ["S3_GG", "S4_rejected_A"],
    }
    all_data, sample_genotypes, _mapping, _unassigned = \
        APP.build_population_analysis_inputs(
            genotype_matrix_data, [f"SNP_{target + 1}"], populations)
    called = [s for s, g in sample_genotypes.items()
              if g[f"SNP_{target + 1}"] is not None]
    assert len(called) == 3
    assert "S4_rejected_A" not in called
    assert all_data[f"SNP_{target + 1}"]["P1"] == [("A", "A"), ("A", "G")]
    assert all_data[f"SNP_{target + 1}"]["P2"] == [("G", "G")]


def test_qc_policy_matches_basecall_on_reported_example_traces():
    """On real example traces, generate_iupac_sequence() agrees with basecall()
    on every rejected QC state (both paths emit N)."""
    tilapia = os.path.join(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
        "examples", "tilapia")
    ab1s = sorted(f for f in os.listdir(tilapia) if f.lower().endswith(".ab1"))[:5]
    assert ab1s
    parser = AbifParser()
    for name in ab1s:
        tr = parser.read_abi(os.path.join(tilapia, name))
        assert tr is not None
        dets = parser.detect_heterozygotes(
            tr, sigratio=0.3, minimum_base_quality=5)
        seq = parser.generate_iupac_sequence(
            tr, dets, trim_bp=20, sigratio=0.3, minimum_base_quality=5)
        bc = parser.basecall(tr, sigratio=0.3, minimum_base_quality=5)
        for r in parser.rejected_positions(tr, sigratio=0.3,
                                           minimum_base_quality=5):
            pos = r["position"]
            assert seq[pos] == "N"
            assert bc.primary[pos] == "N"
