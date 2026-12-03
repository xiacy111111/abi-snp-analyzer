# -*- coding: utf-8 -*-
"""Pipeline-level regression tests for the v1.1.3 fixes.

Covers: explicit run-scoped FASTA merging, retained-only consensus/alignment,
deterministic consensus tie-breaking, MUSCLE lookup/version reporting, safe
output directories and the run-scoped reproducibility manifest.
"""

import json
import os
import subprocess
import sys
import time

import pytest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from _app_loader import load_app  # noqa: E402

APP = load_app()


# ---------------------------------------------------------------------------
# combine_iupac_fastas
# ---------------------------------------------------------------------------

def _write_fasta(path, seq_id, sequence):
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(f">{seq_id}\n{sequence}\n")
    return path


def test_combine_uses_only_this_runs_files(tmp_path):
    out = str(tmp_path)
    fresh = _write_fasta(str(tmp_path / "S1_sequence_with_iupac.fasta"),
                         "Forward_sequence_with_IUPAC_S1", "ACGT")
    stale = _write_fasta(str(tmp_path / "OLD_sequence_with_iupac.fasta"),
                         "Forward_sequence_with_IUPAC_OLD", "TTTT")
    combined = APP.combine_iupac_fastas(out, [fresh])
    with open(combined, encoding="utf-8") as handle:
        text = handle.read()
    assert "S1" in text
    assert "OLD" not in text, "stale FASTA must never be merged"
    assert os.path.exists(stale)


def test_combine_requires_explicit_file_list(tmp_path):
    with pytest.raises(ValueError):
        APP.combine_iupac_fastas(str(tmp_path))


def test_combine_rejects_duplicate_names(tmp_path):
    first = _write_fasta(str(tmp_path / "a" / "S1_sequence_with_iupac.fasta")
                         if os.path.isdir(tmp_path / "a") else
                         str(tmp_path / "S1_sequence_with_iupac.fasta"),
                         "id1", "ACGT")
    other_dir = tmp_path / "b"
    other_dir.mkdir()
    second = _write_fasta(str(other_dir / "S1_sequence_with_iupac.fasta"),
                          "id2", "ACGT")
    with pytest.raises(ValueError):
        APP.combine_iupac_fastas(str(tmp_path), [first, second])


def test_combine_rejects_missing_file(tmp_path):
    with pytest.raises(ValueError):
        APP.combine_iupac_fastas(str(tmp_path), [str(tmp_path / "nope.fasta")])


# ---------------------------------------------------------------------------
# retained-only alignment
# ---------------------------------------------------------------------------

def test_prepare_retained_alignment_drops_outlier(tmp_path):
    alignment = tmp_path / "all.aln"
    good = "ACGTACGTACGT"
    body = "".join(f">good{i}\n{good}\n" for i in range(1, 11))
    body += ">outlier\nTTTTTTTTTTTT\n"
    alignment.write_text(body, encoding="utf-8")
    out, retained_ids, retained, excluded = APP.prepare_retained_alignment(
        str(alignment), str(tmp_path / "kept.aln"), 0.9)
    assert retained_ids == {f"good{i}" for i in range(1, 11)}
    assert [item["id"] for item in excluded] == ["outlier"]
    kept = (tmp_path / "kept.aln").read_text(encoding="utf-8")
    assert "outlier" not in kept
    assert kept.count(">") == 10


# ---------------------------------------------------------------------------
# consensus determinism
# ---------------------------------------------------------------------------

def _two_way_alignment(tmp_path, name="tie.aln"):
    path = tmp_path / name
    path.write_text(">s1\nAG\n>s2\nAG\n>s3\nGA\n>s4\nGA\n", encoding="utf-8")
    return str(path)


def test_consensus_tie_prefers_fixed_acgt_order(tmp_path):
    path = _two_way_alignment(tmp_path)
    # Column 0: A, A, G, G -> tie 2:2 -> A (A < G).
    seq = APP.create_consensus_sequence(path, str(tmp_path / "c.fasta"), 0.1)
    assert seq[0] == "A"


def test_consensus_is_independent_of_pythonhashseed(tmp_path):
    path = _two_way_alignment(tmp_path)
    script = (
        "import sys, importlib.util\n"
        "sys.path.insert(0, r'{root}')\n"
        "spec = importlib.util.spec_from_file_location('app', r'{app}')\n"
        "mod = importlib.util.module_from_spec(spec)\n"
        "spec.loader.exec_module(mod)\n"
        "print(mod.create_consensus_sequence(r'{aln}', r'{out}', 0.1))\n"
    )
    outputs = []
    for seed in ("0", "1", "12345"):
        env = dict(os.environ, PYTHONHASHSEED=seed, MPLBACKEND="Agg")
        result = subprocess.run(
            [sys.executable, "-B", "-c", script.format(
                root=os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                app=os.path.abspath(APP.__file__),
                aln=path,
                out=str(tmp_path / f"c{seed}.fasta"))],
            capture_output=True, text=True, env=env, timeout=180)
        assert result.returncode == 0, result.stderr[-2000:]
        outputs.append(result.stdout.strip().splitlines()[-1])
    assert len(set(outputs)) == 1, outputs
    assert outputs[0][0] == "A"


def test_consensus_minimum_valid_fraction_is_a_coverage_test(tmp_path):
    path = tmp_path / "frac.aln"
    path.write_text(">s1\nA\n>s2\nN\n>s3\nN\n>s4\nN\n", encoding="utf-8")
    assert APP.create_consensus_sequence(
        str(path), str(tmp_path / "a.fasta"), 0.5) == "N"
    assert APP.create_consensus_sequence(
        str(path), str(tmp_path / "b.fasta"), 0.2) == "A"


def test_consensus_respects_retained_ids(tmp_path):
    path = tmp_path / "r.aln"
    path.write_text(">keep1\nA\n>keep2\nA\n>drop\nG\n", encoding="utf-8")
    seq = APP.create_consensus_sequence(
        str(path), str(tmp_path / "c.fasta"), 0.1, retained_ids={"keep1", "keep2"})
    assert seq == "A"


# ---------------------------------------------------------------------------
# external tool lookup / MUSCLE version reporting
# ---------------------------------------------------------------------------

def test_find_external_tool_in_space_and_chinese_directory(tmp_path):
    target_dir = tmp_path / "工具 目录" / "bin"
    target_dir.mkdir(parents=True)
    exe = target_dir / "muscle.exe"
    exe.write_bytes(b"")
    found = APP.find_external_tool("muscle.exe", str(tmp_path / "工具 目录"))
    assert os.path.abspath(str(exe)) == found


def test_find_external_tool_falls_back_to_path():
    found = APP.find_external_tool("cmd.exe", "C:/definitely/not/here")
    assert found and os.path.isfile(found)


def test_muscle_version_unknown_is_reported_not_assumed(tmp_path):
    fake = tmp_path / "fake_muscle.exe"
    fake.write_bytes(b"")
    major, description = APP._detect_muscle_version(str(fake))
    assert major is None
    assert "not recognised" in description


def test_muscle_alignment_reports_failure_without_crashing(tmp_path):
    fake = tmp_path / "fake_muscle.exe"
    fake.write_bytes(b"")
    ok = APP.run_muscle_alignment("in.fasta", str(tmp_path / "out.aln"), str(fake))
    assert ok is False


# ---------------------------------------------------------------------------
# safe output directory
# ---------------------------------------------------------------------------

def test_empty_output_directory_is_used_directly(tmp_path):
    target = tmp_path / "empty"
    result = APP.prepare_run_output_directory(str(target))
    assert os.path.abspath(result) == os.path.abspath(str(target))


def test_non_empty_output_directory_gets_run_subfolder(tmp_path):
    target = tmp_path / "used"
    target.mkdir()
    marker = target / "user_data.txt"
    marker.write_text("do not delete", encoding="utf-8")
    result = APP.prepare_run_output_directory(str(target), timestamp="20260101_000000")
    assert os.path.dirname(result) == os.path.abspath(str(target))
    assert os.path.basename(result).startswith("run_")
    assert marker.read_text(encoding="utf-8") == "do not delete"


# ---------------------------------------------------------------------------
# manifest scoping / scrubbing
# ---------------------------------------------------------------------------

def test_manifest_lists_only_files_from_this_run(tmp_path):
    old = tmp_path / "old_output.csv"
    old.write_text("stale", encoding="utf-8")
    time.sleep(0.05)
    started = time.time()
    time.sleep(0.05)
    fresh = tmp_path / "new_output.csv"
    fresh.write_text("fresh", encoding="utf-8")

    manifest_path = APP.write_analysis_metadata(
        str(tmp_path), {"software": {"version": "x"}}, since_epoch=started)
    manifest = json.loads(open(manifest_path, encoding="utf-8").read())
    names = {item["relative_path"] for item in manifest["generated_outputs"]}
    assert "new_output.csv" in names
    assert "old_output.csv" not in names


def test_manifest_scrubs_internal_keys_and_absolute_paths(tmp_path):
    secret = tmp_path / "sample.ab1"
    secret.write_text("x", encoding="utf-8")
    payload = {
        "inputs": [{"file_name": "sample.ab1", "_heterozygotes": [1, 2],
                    "_abi_file": str(secret), "path": str(secret)}],
        "run": {"output_directory": str(tmp_path)},
    }
    manifest_path = APP.write_analysis_metadata(str(tmp_path), payload)
    manifest = json.loads(open(manifest_path, encoding="utf-8").read())
    record = manifest["inputs"][0]
    assert "_heterozygotes" not in record
    assert "_abi_file" not in record
    assert "path" not in record
    assert record["file_name"] == "sample.ab1"
