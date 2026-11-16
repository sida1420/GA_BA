import pytest


def test_enrichment_uses_eligible_background_and_keeps_zero_hits_in_adjustment():
    from scripts.analyze_kegg import pathway_tests

    background = set("abcdefgh")
    pathways = {"hit": set("abcx"), "zero": set("def"), "too_small": set("abz")}
    rows = pathway_tests({("study", "method", 1): set("ab")}, {"study": background}, pathways)
    by_pathway = {r["pathway"]: r for r in rows}
    assert set(by_pathway) == {"hit", "zero"}
    assert by_pathway["hit"]["pathway_genes"] == 3
    assert by_pathway["hit"]["expected_overlap"] == 0.75
    assert by_pathway["hit"]["fold_enrichment"] == pytest.approx(8 / 3)
    assert by_pathway["hit"]["p_value"] == pytest.approx(3 / 28)
    assert by_pathway["hit"]["adjusted_p"] == pytest.approx((3 / 28) * 3)
    assert by_pathway["zero"]["p_value"] == by_pathway["zero"]["adjusted_p"] == 1


def test_enrichment_rejects_selected_gene_outside_background():
    from scripts.analyze_kegg import pathway_tests

    with pytest.raises(ValueError, match="outside its eligible background"):
        pathway_tests(
            {("study", "method", 1): set("ax")}, {"study": set("abcd")}, {"a": set("abc")}
        )
