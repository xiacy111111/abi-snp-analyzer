# -*- coding: utf-8 -*-
"""Regression tests for the v1.1.3 genotype-call and VCF/CSV fixes.

Covers the failure modes reported against v1.1.2:

* a half-missing call ``A/None`` must never become the homozygote ``AA``;
* non-integral, out-of-range or ambiguous allele tokens must raise instead of
  being silently truncated into missing data;
* external numeric codes must not be guessed when no mapping exists;
* VCF REF must come from the consensus reference, never from ``observed[0]``;
* sample names/positions are validated;
* CSV exports are UTF-8 (BOM for Excel) and guarded against formula injection.
"""

import os
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import snp_format_io as snpio  # noqa: E402


# ---------------------------------------------------------------------------
# half-missing calls
# ---------------------------------------------------------------------------

def test_half_missing_is_not_duplicated():
    assert snpio._make_call("A", None) == "A-"
    assert snpio._make_call(None, "G") == "-G"
    assert snpio._make_call(None, None) == snpio.MISSING_CALL
    assert snpio._make_call("A", "G") == "AG"


def test_call_alleles_is_positional():
    assert snpio._call_alleles("A-") == ("A", None)
    assert snpio._call_alleles("-G") == (None, "G")
    assert snpio._call_alleles("AG") == ("A", "G")
    assert snpio._call_alleles("--") == (None, None)


def test_half_missing_survives_genepop_roundtrip(tmp_path):
    path = str(tmp_path / "half.txt")
    calls = {"L1": {"s1": "A-", "s2": "--", "s3": "AG"}}
    snpio.write_genepop(path, ["s1", "s2", "s3"], ["L1"], calls)
    data = snpio.read_genotype_file(path, "genepop")
    assert data.calls["L1"]["s1"] == "A-"
    assert data.calls["L1"]["s2"] == "--"
    assert data.calls["L1"]["s3"] == "AG"


# ---------------------------------------------------------------------------
# strict allele / genotype tokens
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("token", ["1.5", "inf", "-inf", "1 2", " 1"])
def test_non_integer_codes_are_rejected(token):
    with pytest.raises(snpio.SnpFormatError):
        snpio._decode_genotype(token, 2, snpio.DEFAULT_CODE_TO_BASE)


@pytest.mark.parametrize("token", ["nan", "NaN", "inf", "1.5"])
def test_non_finite_code_parser_rejects(token):
    with pytest.raises(snpio.SnpFormatError):
        snpio._parse_code_token(token)


def test_nan_token_is_treated_as_missing():
    assert snpio._decode_genotype("nan", 2, snpio.DEFAULT_CODE_TO_BASE) == "--"


def test_code_above_the_mapping_is_rejected():
    with pytest.raises(snpio.SnpFormatError):
        snpio._decode_genotype("05", 2, snpio.DEFAULT_CODE_TO_BASE)


def test_three_base_call_is_rejected(tmp_path):
    import pandas as pd

    path = str(tmp_path / "bad.xlsx")
    frame = pd.DataFrame({"Sample": ["s1"], "L1": ["A/C/G"]})
    frame.to_excel(path, sheet_name="Genotype_Matrix", index=False)
    with pytest.raises(snpio.SnpFormatError):
        snpio.read_genotype_matrix_xlsx(path)


def test_slash_separated_pair_is_accepted(tmp_path):
    import pandas as pd

    path = str(tmp_path / "pair.xlsx")
    frame = pd.DataFrame({"Sample": ["s1", "s2"], "L1": ["A/A", "A/G"]})
    frame.to_excel(path, sheet_name="Genotype_Matrix", index=False)
    data = snpio.read_genotype_matrix_xlsx(path)
    assert data.calls["L1"]["s1"] == "AA"
    assert data.calls["L1"]["s2"] == "AG"


def test_iupac_diploid_letter_is_expanded():
    assert snpio._decode_genotype("R", 1, snpio.DEFAULT_CODE_TO_BASE) == "AG"
    assert snpio._decode_genotype("Y", 1, snpio.DEFAULT_CODE_TO_BASE) == "CT"


def test_three_base_iupac_letter_is_rejected():
    with pytest.raises(snpio.SnpFormatError):
        snpio._decode_genotype("V", 1, snpio.DEFAULT_CODE_TO_BASE)


def test_unknown_numeric_code_requires_mapping():
    with pytest.raises(snpio.SnpFormatError):
        snpio._decode_allele("7", {1: "A", 2: "T", 3: "C", 4: "G"})


# ---------------------------------------------------------------------------
# VCF validation / reference handling
# ---------------------------------------------------------------------------

def _write_vcf(tmp_path, samples, loci, calls, **kwargs):
    path = str(tmp_path / "out.vcf")
    snpio.write_vcf(path, samples, loci, calls, **kwargs)
    with open(path, encoding="utf-8") as handle:
        return handle.read().splitlines()


@pytest.mark.parametrize("bad", ["", "a\tb", "a;b", "a,b", "a\nb"])
def test_vcf_rejects_invalid_sample_names(tmp_path, bad):
    with pytest.raises(snpio.SnpFormatError):
        _write_vcf(tmp_path, [bad], ["NC_0:9A>G"], {"NC_0:9A>G": {bad: "AA"}})


def test_vcf_rejects_duplicate_sample_names(tmp_path):
    with pytest.raises(snpio.SnpFormatError):
        _write_vcf(tmp_path, ["s1", "s1"], ["NC_0:9A>G"],
                   {"NC_0:9A>G": {"s1": "AA"}})


def test_vcf_rejects_zero_position(tmp_path):
    metadata = {"L1": {"chrom": "Chr1", "pos": 0, "ref": "A", "alts": ["G"]}}
    with pytest.raises(snpio.SnpFormatError):
        _write_vcf(tmp_path, ["s1"], ["L1"], {"L1": {"s1": "AG"}},
                   locus_metadata=metadata)


def test_vcf_rejects_non_base_reference(tmp_path):
    metadata = {"L1": {"chrom": "Chr1", "pos": 5, "ref": "N", "alts": ["G"]}}
    with pytest.raises(snpio.SnpFormatError):
        _write_vcf(tmp_path, ["s1"], ["L1"], {"L1": {"s1": "AG"}},
                   locus_metadata=metadata)


def test_vcf_all_missing_locus_is_skipped(tmp_path):
    lines = _write_vcf(tmp_path, ["s1"], ["SNP_3"], {"SNP_3": {"s1": "--"}})
    assert not [line for line in lines if not line.startswith("#")]


def test_vcf_special_ids_are_kept_verbatim(tmp_path):
    locus = "NC_031982.2:26437556C>T"
    lines = _write_vcf(tmp_path, ["Sample 01"], [locus],
                       {locus: {"Sample 01": "CC"}})
    header = [line for line in lines if line.startswith("#CHROM")][0]
    # A space is legal in a VCF sample column; tabs are not.
    assert header.split("\t")[9:] == ["Sample 01"]


# ---------------------------------------------------------------------------
# CSV / GenAlEx encoding and formula-injection guard
# ---------------------------------------------------------------------------

def test_csv_cell_blocks_formula_injection():
    assert snpio._csv_cell("=1+2") == "'=1+2"
    assert snpio._csv_cell("+1") == "'+1"
    assert snpio._csv_cell("-1") == "'-1"
    assert snpio._csv_cell("@cmd") == "'@cmd"
    guarded = snpio._csv_cell('=HYPERLINK("http://x")')
    assert guarded.startswith('"\'=')
    assert snpio._csv_unguard('=1+2'.rjust(0)) == "=1+2"
    assert snpio._csv_unguard("'=1+2") == "=1+2"


def test_genalex_uses_utf8_bom_and_roundtrips_guarded_ids(tmp_path):
    path = str(tmp_path / "中文 数据集.csv")
    sample = "=HYPERLINK(\"http://example\")"
    calls = {"位点1": {sample: "AG"}}
    snpio.write_genalex(path, [sample], ["位点1"], calls,
                        {"群体A": [sample]}, title="测试 | emoji 🧬")
    with open(path, "rb") as handle:
        raw = handle.read()
    assert raw.startswith(b"\xef\xbb\xbf")          # UTF-8 BOM

    data = snpio.read_genotype_file(path, "genalex")
    assert data.samples == [sample]
    assert data.loci == ["位点1"]
    assert data.calls["位点1"][sample] == "AG"
    assert list(data.populations) == ["群体A"]
