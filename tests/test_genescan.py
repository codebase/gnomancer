"""The gene scan: unclassified truncating variants and the --genes listing."""
import gzip
import json

import pandas as pd
import pytest

from gnomancer import genescan, wgstools

GFF = """##gff-version 3
7\tensembl\tgene\t1000\t5000\t.\t+\t.\tID=gene:G1;Name=AAA;biotype=protein_coding
7\tensembl\tmRNA\t1000\t5000\t.\t+\t.\tID=transcript:T1;Parent=gene:G1;biotype=protein_coding
7\tensembl\tCDS\t1100\t1200\t.\t+\t0\tID=CDS:P1;Parent=transcript:T1
7\tensembl\tmRNA\t1000\t4000\t.\t+\t.\tID=transcript:T2;Parent=gene:G1;biotype=protein_coding;tag=basic,Ensembl_canonical
7\tensembl\tCDS\t1100\t1150\t.\t+\t0\tID=CDS:P2;Parent=transcript:T2
7\tensembl\texon\t1000\t1200\t.\t+\t.\tParent=transcript:T2
MT\tensembl\tgene\t10\t900\t.\t+\t.\tID=gene:G2;Name=MTX;biotype=protein_coding
MT\tensembl\tmRNA\t10\t900\t.\t+\t.\tID=transcript:T3;Parent=gene:G2;biotype=protein_coding
MT\tensembl\tCDS\t10\t900\t.\t+\t0\tID=CDS:P3;Parent=transcript:T3
7\tensembl\tncRNA_gene\t9000\t9500\t.\t+\t.\tID=gene:G3;Name=LNC1;biotype=lncRNA
KI270302.1\tensembl\tgene\t1\t50\t.\t+\t.\tID=gene:G4;Name=OFF;biotype=protein_coding
"""


def test_annotation_keeps_one_transcript_per_gene(tmp_path):
    raw = tmp_path / "raw.gff3.gz"
    with gzip.open(raw, "wt") as f:
        f.write(GFF)
    gff, index = tmp_path / "g.gff3.gz", tmp_path / "g.json"
    genescan.build_annotation(raw, gff, index, "chr")
    idx = json.loads(index.read_text())
    assert idx == {"AAA": ["7", 1000, 4000, "T2"], "MTX": ["MT", 10, 900, "T3"]}     # canonical wins over the longer one; non-coding and off-primary dropped
    text = gzip.open(gff, "rt").read()
    assert "transcript:T1" not in text and "chr7\t" in text and "chrM\t" in text and "KI270302" not in text


def test_resolve_aliases_and_missing():
    found, missing = genescan.resolve(["hfe2", " HFE ", "NOPE", ""], {"HJV": ["1", 1, 2, "T"], "HFE": ["6", 1, 2, "T"]})
    assert sorted(found) == ["HFE", "HJV"] and missing == ["NOPE"]


@pytest.mark.parametrize("change,kinds,want", [("28R>28Q", ["missense"], "p.R28Q"), ("135E>135*", ["stop_gained"], "p.E135*"),
                                               ("3947GTFAHRDF*>3947EHLH*", ["frameshift"], "p.G3947fs"), ("12LALP>12P", ["inframe_deletion"], "p.LALP12>P"),
                                               ("", ["intron"], "")])
def test_protein_change_is_shortened(change, kinds, want):
    assert genescan.protein(change, kinds) == want


def test_gate_matches_the_main_reader():
    assert genescan._gate("PASS", "0/1", 30, 50, [15, 15])[0]
    ok, why, copies, ploidy, share = genescan._gate("PASS", "0/1", 30, 50, [27, 3])
    assert not ok and "outside the range" in why and copies == 1 and ploidy == 2 and share == 0.1
    assert not genescan._gate("RefCall", "0/1", 30, 50, [15, 15])[0]
    assert not genescan._gate(".", "1/1", 5, 50, [0, 5])[0]
    assert genescan._gate(".", "1", None, None, None)[:4] == (True, "", 1, 1)


def _row(**kw):
    base = dict(gene="BRCA2", chrom="13", pos=100, ref="C", alt="T", rsid="", zygosity="heterozygous", consequence="stop_gained", effect="x",
                protein_change="p.Q10*", dna_change="", truncating=True, protein_altering=True, clinvar="not in ClinVar", clinvar_sig="",
                clinvar_stars=None, clinvar_condition="", clinvar_id="", alt_af=None, depth=40, gq=60, allele_share=0.5, quality_ok=True,
                quality_note="", requested=False, actionable=True, two_alts=False)
    return {**base, **kw}


def test_candidates_drop_settled_and_common_and_grade_evidence():
    df = pd.DataFrame([_row(pos=1), _row(pos=2, clinvar_sig="Benign"), _row(pos=3, clinvar_sig="Pathogenic/Likely_pathogenic"),
                       _row(pos=4, clinvar_sig="Uncertain_significance", alt_af=0.2), _row(pos=5, allele_share=0.24),
                       _row(pos=6, clinvar_sig="Conflicting_classifications_of_pathogenicity", alt_af=0.0001), _row(pos=7, truncating=False)])
    acmg = {"BRCA2": dict(inheritance="AD", note="", condition="x")}
    got = genescan._candidates(df, acmg, {"BRCA2": 3})
    assert [c["variant"].split()[0] for c in got] == ["13:1", "13:6", "13:5"]          # solid ones first, borderline last
    assert got[0]["context"].startswith("ClinGen rates") and not got[0]["weak"] and "frequency unknown" in got[0]["flags"]
    assert got[2]["weak"] and "borderline" in got[2]["flags"]
    res = dict(available=True, candidates=got, genes_scanned=84)
    notable, good = genescan.bullets(res)
    assert len(notable) == 2 and "not a result" in notable[0] and not good
    notable, good = genescan.bullets(dict(available=True, candidates=[got[2]], genes_scanned=84))
    assert not notable and "weak or borderline" in good[0]
    assert genescan.bullets(dict(available=True, candidates=[], genes_scanned=84)) == ([], ["No unclassified protein-truncating variants in the 84 genes scanned."])


def test_context_by_gene_kind():
    acmg = {"MUTYH": dict(inheritance="AR", note=""), "TTN": dict(inheritance="AD", note="Only truncating variants count"), "MYH7": dict(inheritance="AD", note="")}
    assert "carrier" in genescan._context("MUTYH", acmg, {})
    assert "1 in 100" in genescan._context("TTN", acmg, {"TTN": 2})
    assert "may be harmless" in genescan._context("MYH7", acmg, {"MYH7": 0})
    assert "carrier" in genescan._context("XYZ", acmg, {"XYZ": 30})
    acmg["RYR1"] = dict(inheritance="AD", note="")          # ClinGen scores RYR1 as recessive for loss of function; the ACMG condition is dominant
    assert "may be harmless" in genescan._context("RYR1", acmg, {"RYR1": 30})


def test_scan_without_setup_says_how_to_enable(monkeypatch, tmp_path):
    monkeypatch.setattr(wgstools, "reference", lambda build: None)
    r = genescan.scan(tmp_path / "x.vcf.gz", None, 38, ["HFE"])
    assert not r["available"] and "setup --wgs" in r["error"]


needs_tools = pytest.mark.skipif(not (wgstools.reference(38) and wgstools.tool_bin("bcftools") and genescan.have_annotation(38)),
                                 reason="needs `gnomancer setup --wgs` (reference genome, bcftools, gene models)")


@needs_tools
def test_scan_end_to_end_on_a_planted_nonsense_variant(tmp_path, monkeypatch):
    """The factor XI Ashkenazi nonsense variant (F11 p.E135*, rs121965063) planted in a three-record VCF, chr-less names on purpose."""
    from gnomancer import seq
    vcf = tmp_path / "s.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n##contig=<ID=4,length=190214555>\n##contig=<ID=6,length=170805979>\n"
                   '##FORMAT=<ID=GT,Number=1,Type=String,Description="">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="">\n'
                   '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="">\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description="">\n'
                   "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
                   "4\t186274193\t.\tG\tT\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:40:60:20,20\n"
                   "4\t186274300\t.\tA\t<*>\t0\t.\t.\tGT:DP:GQ:AD\t0/0:40:60:40,0\n"
                   "6\t26092913\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ:AD\t1/1:40:60:0,40\n")
    sn = seq.sniff(str(vcf))
    r = genescan.scan(vcf, sn, 38, ["F11", "HFE"], tmp_path)
    assert r["available"], r["error"]
    df = r["variants"]
    f11 = df[df.gene == "F11"].iloc[0]
    assert f11.consequence == "stop_gained" and f11.protein_change == "p.E135*" and f11.zygosity == "heterozygous" and f11.quality_ok
    hfe = df[df.gene == "HFE"].iloc[0]
    assert hfe.protein_change == "p.C282Y" and hfe.zygosity == "homozygous"
    assert len(df) == 2 and (tmp_path / "gene-variants.tsv").exists()
    if r["clinvar"]:                       # ClinVar lists it as pathogenic, so it is not an *unclassified* candidate
        assert "athogenic" in f11.clinvar_sig and not r["candidates"]
    monkeypatch.setattr(genescan, "_clinvar_in", lambda regions, build: ({}, True))
    r = genescan.scan(vcf, sn, 38, ["F11"])
    assert [c["gene"] for c in r["candidates"]] == ["F11"] and not r["candidates"][0]["weak"]
    assert "F11" in genescan.bullets(r)[0][0]
    titles = [s["title"] for s in r["sections"]]
    assert titles == ["Unclassified truncating variants", "The genes you asked about"]
