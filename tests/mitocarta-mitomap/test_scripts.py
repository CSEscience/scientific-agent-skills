"""MitoCarta/MITOMAP helper tests on synthetic fixtures (no network, no real data)."""
from __future__ import annotations

import importlib.util
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest
import skill_contract

pd = pytest.importorskip("pandas")

SKILL_ROOT = Path(__file__).resolve().parents[2] / "skills" / "mitocarta-mitomap"
spec = importlib.util.spec_from_file_location("mito_data", SKILL_ROOT / "scripts" / "mito_data.py")
mito = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mito)

CliHelpTests = skill_contract.cli.help_test_case(SKILL_ROOT)

GMX = (
    "OXPHOS\tComplex_I\tTCA_cycle\n"
    "OXPHOS\tOXPHOS.Complex_I\tMetabolism.TCA_cycle\n"
    "MT-ND1\tMT-ND1\tSDHB\n"
    "NDUFS1\tNDUFS1\t\n"
    "SDHB\t\t\n"
)
DISEASE = (
    "id\tpos\tref\talt\taachange\thomoplasmy\theteroplasmy\tdisease\tstatus\tpubmed_ids\tgbcnt\tgbfreq\n"
    "205\t114\tC\tT\tnoncoding\t+\t-\tBD-associated\tReported\t19290059\t273\t0.4182\n"
    "1\t3243\tA\tG\ttRNA\t-\t+\tMELAS / Leigh Syndrome\tCfrm [P]\t1,2\t0\t0.0\n"
    "2\t14484\tT\tC\tM64V\t+\t+\tLHON\tCfrm [P]\t8680405\t80\t0.12\n"
)


def carta():
    return mito.normalize_mitocarta(pd.DataFrame({
        "Symbol": ["MT-ND1", " NDUFS1", "SDHB"],
        "MitoCarta3.0_SubMitoLocalization": ["MIM", "MIM", "MIM"],
        "MitoCarta3.0_MitoPathways": ["OXPHOS > Complex I | OXPHOS", "OXPHOS", None],
        "MitoCarta2.0_Evidence": ["x", "y", "z"],
    }))


def test_gmx_roundtrip_keeps_hierarchy_and_ragged_columns(tmp_path):
    src = tmp_path / "p.gmx"
    src.write_text(GMX)
    sets = mito.parse_gmx(src)
    assert list(sets) == ["OXPHOS", "Complex_I", "TCA_cycle"]
    assert sets["OXPHOS"]["genes"] == ["MT-ND1", "NDUFS1", "SDHB"]
    assert sets["TCA_cycle"] == {"hierarchy": "Metabolism.TCA_cycle", "genes": ["SDHB"]}
    out = tmp_path / "p.gmt"
    assert mito.write_gmt(sets, out) == 3
    assert out.read_text().splitlines()[1] == "Complex_I\tOXPHOS.Complex_I\tMT-ND1\tNDUFS1"


def test_gmx_rejects_empty_or_duplicate_sets(tmp_path):
    src = tmp_path / "bad.gmx"
    src.write_text("A\tB\nA\tB\nG1\t\n")
    with pytest.raises(ValueError, match="no genes"):
        mito.parse_gmx(src)
    src.write_text("A\tA\nA\tA\nG1\tG2\n")
    with pytest.raises(ValueError, match="duplicate"):
        mito.parse_gmx(src)


def test_normalize_and_annotate_keep_unmatched_genes_visible():
    table = carta()
    assert table["Symbol"].tolist() == ["MT-ND1", "NDUFS1", "SDHB"]
    assert table["is_mtdna"].tolist() == [True, False, False]
    assert table["pathway_list"].tolist() == [["OXPHOS > Complex I", "OXPHOS"], ["OXPHOS"], []]
    notes = mito.annotate_genes(["SDHB", "GAPDH", "ndufs1"], table)
    assert notes["in_mitocarta"].tolist() == [True, False, False]
    assert len(notes) == 3
    assert "MitoCarta2.0_Evidence" not in notes.columns
    with pytest.raises(ValueError, match="Symbol"):
        mito.normalize_mitocarta(pd.DataFrame({"gene": ["A"]}))


def test_mitomap_table_parses_types_and_gene_loci():
    table = mito.parse_mitomap_table(DISEASE)
    assert table["pos"].tolist() == [114, 3243, 14484]
    assert table["genes"].tolist() == ["noncoding/control", "MT-TL1", "MT-ND6"]
    assert table["gbfreq"].iloc[0] == pytest.approx(0.4182)
    assert table["pubmed_ids"].iloc[1] == "1,2"
    assert len(mito.filter_variants(table, gene="MT-ND6", status="cfrm")) == 1
    assert len(mito.filter_variants(table, disease="LHON", max_gbfreq=0.1)) == 0
    assert len(mito.filter_variants(table, pos=3243)) == 1
    with pytest.raises(ValueError, match="unknown mtDNA gene"):
        mito.filter_variants(table, gene="ND6")


@pytest.mark.parametrize("text,match", [
    ("<!DOCTYPE html><html>blocked</html>\n", "HTML"),
    ("id pos ref alt\n1 114 C T\n", "delimiter"),
    ("id\tposition\tref\talt\n1\t114\tC\tT\n", "missing columns"),
    ("pos\tref\talt\n99999\tC\tT\n", "outside rCRS"),
])
def test_mitomap_table_fails_closed_on_format_drift(text, match):
    with pytest.raises(ValueError, match=match):
        mito.parse_mitomap_table(text)


def test_gene_table_is_consistent_with_rcrs():
    assert len(mito.MT_GENES) == 37
    kinds = [g[4] for g in mito.MT_GENES]
    assert (kinds.count("protein"), kinds.count("tRNA"), kinds.count("rRNA")) == (13, 22, 2)
    assert all(1 <= s < e <= mito.RCRS_LENGTH for _, s, e, _, _ in mito.MT_GENES)
    assert mito.genes_at(8527) == ["MT-ATP8", "MT-ATP6"]
    assert mito.genes_at(11778) == ["MT-ND4"]
    assert mito.genes_at(100) == []
    with pytest.raises(ValueError):
        mito.genes_at(0)


def test_download_rejects_html_and_records_checksum(tmp_path):
    def fake(body, ctype):
        response = MagicMock(headers={"Content-Type": ctype})
        response.read.return_value = body
        response.__enter__.return_value = response
        return response
    with patch.object(mito, "urlopen", return_value=fake(b"<html>no</html>", "text/plain")):
        with pytest.raises(ValueError, match="HTML"):
            mito.download("https://example.org/x", tmp_path / "x")
    assert not (tmp_path / "x").exists()
    with patch.object(mito, "urlopen", return_value=fake(b"abc", "application/octet-stream")):
        record = mito.download("https://example.org/x", tmp_path / "x")
    assert record["sha256"].startswith("ba7816bf") and (tmp_path / "x").read_bytes() == b"abc"


def test_cli_variants_and_gmx2gmt(tmp_path, capsys):
    table = tmp_path / "d.tsv"
    table.write_text(DISEASE)
    assert mito.main(["variants", str(table), "--gene", "MT-TL1"]) == 0
    out = capsys.readouterr()
    assert "MELAS" in out.out and "1 of 3" in out.err
    gmx = tmp_path / "p.gmx"
    gmx.write_text(GMX)
    assert mito.main(["gmx2gmt", str(gmx), str(tmp_path / "p.gmt")]) == 0
    assert mito.main(["variants", str(tmp_path / "missing.tsv")]) == 1
