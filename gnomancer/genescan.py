"""Variants ClinVar has not settled: a consequence scan of chosen genes.

The ClinVar scan reports only what somebody has already classified as pathogenic. A whole genome also holds
variants nobody has classified, and for one class of them the consequence is predictable from the sequence alone:
a variant that stops the protein early (nonsense, frameshift, a broken splice site, a lost start) usually disables
that copy of the gene. Where losing one copy is an established cause of disease, such a variant deserves a look
even though no database lists it. This module finds them.

Two uses, one mechanism:

- Every sequencing run scans the ACMG actionable genes for rare protein-truncating variants that ClinVar does not
  already call pathogenic or benign. Each result is a candidate for clinical review, never a finding.
- `--genes HFE,HJV,...` lists every variant the sample carries in those genes that changes the protein or that
  ClinVar has any non-benign record for, uncertain ones included, with the call evidence beside it.

Consequences come from `bcftools csq` (Danecek & McCarthy 2017) on Ensembl's gene models, one transcript per gene:
the Ensembl canonical / MANE Select transcript, or the longest coding one where the release does not mark it.
The idea of scanning for unclassified truncating variants follows wgs-report (github.com/cnrowley/wgs-report, MIT);
the code is independent.

What it cannot do: judge a missense variant, see a deletion of a whole exon, or tell a real truncating variant
from one in the last exon that leaves the protein working. Allele frequency is known only for variants ClinVar
lists; nothing is looked up online, because a lookup would send the sample's variants to someone else's server.
"""
from __future__ import annotations

import gzip
import json
import subprocess
import tempfile
from pathlib import Path

import pandas as pd

from . import clinvar as clinvar_mod
from . import wgstools
from .seqvcf import HET_AB, HOM_AB, MIN_DP, MIN_GQ, norm_chrom, trim

GFF_URL = {38: "https://ftp.ensembl.org/pub/release-113/gff3/homo_sapiens/Homo_sapiens.GRCh38.113.gff3.gz",
           37: "https://ftp.ensembl.org/pub/grch37/release-113/gff3/homo_sapiens/Homo_sapiens.GRCh37.87.gff3.gz"}
PAD = 2000                       # bases either side of the transcript, so ClinVar-listed promoter variants are seen
MAX_AF = 0.01
MAX_GENES = 200
BORDER_AB = (0.30, 0.70)         # stricter than the general gates, for variants no database vouches for
BORDER_GQ = 30
RUN = 6
PRIMARY = [str(i) for i in range(1, 23)] + ["X", "Y", "MT"]
TRUNCATING = ("stop_gained", "frameshift", "splice_acceptor", "splice_donor", "start_lost")
PROTEIN = TRUNCATING + ("missense", "inframe_deletion", "inframe_insertion", "inframe_altering", "stop_lost", "protein_altering")
SHOWN_CSQ = PROTEIN + ("splice_region",)
PLAIN = {"stop_gained": "stops the protein early (nonsense)", "frameshift": "shifts the reading frame", "splice_acceptor": "breaks a splice site",
         "splice_donor": "breaks a splice site", "start_lost": "removes the start codon", "missense": "changes one amino acid",
         "inframe_deletion": "removes amino acids, frame kept", "inframe_insertion": "adds amino acids, frame kept",
         "inframe_altering": "changes amino acids, frame kept", "stop_lost": "removes the stop codon", "protein_altering": "alters the protein",
         "splice_region": "near a splice site", "synonymous": "no amino-acid change", "intron": "in an intron", "5_prime_utr": "5' untranslated region",
         "3_prime_utr": "3' untranslated region", "non_coding": "non-coding", "stop_retained": "no amino-acid change", "start_retained": "no amino-acid change",
         "coding_sequence": "in the coding sequence"}
# Former or everyday names people type, mapped to the symbol Ensembl uses.
ALIAS = {"HFE2": "HJV", "FPN1": "SLC40A1", "FERROPORTIN": "SLC40A1", "HEPCIDIN": "HAMP", "GBA": "GBA1", "MUT": "MMUT"}


class ScanError(RuntimeError):
    pass


def _fai_style(fasta: Path) -> str:
    """'chr' if the reference names chromosomes chr1..chrM, 'plain' for 1..MT."""
    with open(str(fasta) + ".fai") as f:
        return "chr" if f.readline().startswith("chr") else "plain"


def _name(chrom: str, style: str) -> str:
    if style == "plain":
        return chrom
    return "chrM" if chrom == "MT" else "chr" + chrom


def annotation_paths(build: int, style: str) -> tuple[Path, Path]:
    return wgstools.REF_DIR / f"genes-GRCh{build}-{style}.gff3.gz", wgstools.REF_DIR / f"genes-GRCh{build}.json"


def have_annotation(build: int) -> bool:
    fa = wgstools.reference(build)
    return bool(fa) and all(p.exists() for p in annotation_paths(build, _fai_style(fa)))


def fetch_annotation(build: int = 38, quiet: bool = False) -> tuple[Path, Path]:
    """Download Ensembl's gene models once and keep one transcript per protein-coding gene, named like the reference."""
    fa = wgstools.reference(build)
    if not fa:
        raise ScanError(f"no GRCh{build} reference genome; run `gnomancer setup --wgs`")
    style = _fai_style(fa)
    gff, index = annotation_paths(build, style)
    if gff.exists() and index.exists():
        return gff, index
    wgstools.REF_DIR.mkdir(parents=True, exist_ok=True)
    raw = wgstools.REF_DIR / f"ensembl-raw-{build}.gff3.gz"
    if not raw.exists():
        if not quiet:
            print(f"  gene models GRCh{build}: downloading {GFF_URL[build]} (about 50 MB)")
        part = raw.with_suffix(".part")
        wgstools._download(GFF_URL[build], part)
        part.rename(raw)
    build_annotation(raw, gff, index, style)
    raw.unlink()
    return gff, index


def _attrs(s: str) -> dict:
    return dict(kv.split("=", 1) for kv in s.rstrip("\n").split(";") if "=" in kv)


def build_annotation(raw: Path, gff: Path, index: Path, style: str) -> None:
    """Two passes over the Ensembl GFF3: choose a transcript per gene, then write the gene, that transcript and its parts."""
    genes, tx, cds_len = {}, {}, {}
    with gzip.open(raw, "rt") as f:
        for line in f:
            if line[0] == "#":
                continue
            p = line.split("\t")
            if p[0] not in PRIMARY:
                continue
            if p[2] == "gene":
                a = _attrs(p[8])
                if a.get("biotype") == "protein_coding" and a.get("Name"):
                    genes[a["ID"]] = dict(name=a["Name"], chrom=p[0], start=int(p[3]), end=int(p[4]))
            elif p[2] == "mRNA":
                a = _attrs(p[8])
                if a.get("biotype") == "protein_coding":
                    tx[a["ID"]] = dict(gene=a.get("Parent"), canonical="Ensembl_canonical" in a.get("tag", ""), start=int(p[3]), end=int(p[4]))
            elif p[2] == "CDS":
                t = _attrs(p[8]).get("Parent")
                cds_len[t] = cds_len.get(t, 0) + int(p[4]) - int(p[3]) + 1
    chosen = {}
    for t, v in tx.items():
        if v["gene"] not in genes or not cds_len.get(t):
            continue
        rank = (v["canonical"], cds_len[t])
        if v["gene"] not in chosen or rank > chosen[v["gene"]][0]:
            chosen[v["gene"]] = (rank, t)
    keep_tx = {t: g for g, (_, t) in chosen.items()}
    tmp = gff.with_suffix(".part")
    with gzip.open(raw, "rt") as f, gzip.open(tmp, "wt", compresslevel=4) as o:
        o.write("##gff-version 3\n")
        for line in f:
            if line[0] == "#":
                continue
            p = line.split("\t", 9)
            if p[0] not in PRIMARY:
                continue
            a = _attrs(p[8])
            if p[2] == "gene":
                ok = a.get("ID") in chosen
            elif p[2] == "mRNA":
                ok = a.get("ID") in keep_tx
            else:
                ok = a.get("Parent") in keep_tx
            if ok:
                o.write(_name(p[0], style) + line[len(p[0]):])
    tmp.rename(gff)
    out = {}
    for g, (_, t) in chosen.items():
        v = genes[g]
        if v["name"] not in out:
            out[v["name"]] = [v["chrom"], tx[t]["start"], tx[t]["end"], t.split(":")[-1]]
    index.write_text(json.dumps(out))


def resolve(names: list, index: dict) -> tuple[dict, list]:
    """Requested symbols -> {symbol: [chrom, start, end, transcript]} and the ones not found."""
    found, missing = {}, []
    upper = {k.upper(): k for k in index}
    for raw in names:
        n = raw.strip()
        if not n:
            continue
        k = upper.get(ALIAS.get(n.upper(), n.upper()))
        if k:
            found[k] = index[k]
        else:
            missing.append(n)
    return found, missing


def _gate(filt: str, gt: str, dp, gq, ad) -> tuple[bool, str, int, int, float | None]:
    """The same quality gates as the main reader, on one split record: (ok, why, copies, ploidy, allele share)."""
    alleles = [x for x in gt.replace("|", "/").split("/")]
    ploidy = len(alleles)
    copies = alleles.count("1")
    share = None
    if ad and len(ad) >= 2 and sum(ad) > 0:
        share = ad[1] / sum(ad)
    why = []
    if filt not in ("PASS", ".", ""):
        why.append(f"caller filter {filt}")
    if dp is not None and dp < MIN_DP:
        why.append(f"depth {dp}")
    if gq is not None and gq < MIN_GQ:
        why.append(f"genotype quality {gq}")
    if share is not None:
        if copies < ploidy and not HET_AB[0] <= share <= HET_AB[1]:
            why.append(f"{share:.0%} of reads carry it, outside the range for one copy")
        elif copies == ploidy and share < HOM_AB:
            why.append(f"only {share:.0%} of reads carry it")
    return (not why), "; ".join(why), copies, ploidy, share


def _num(s):
    try:
        return int(float(s))
    except (TypeError, ValueError):
        return None


def _run_csq(vcf: Path, sn, regions: dict, fasta: Path, gff: Path, style: str) -> list:
    """bcftools view | norm | csq | query over the gene regions. Returns raw rows, one per carried alternate allele."""
    bcftools = wgstools.tool_bin("bcftools")
    if not bcftools:
        raise ScanError("bcftools is not installed; run `gnomancer setup --wgs`")
    low = str(vcf).lower()
    if low.endswith(".zip"):
        raise ScanError("the VCF is inside a .zip; unpack it to use the gene scan")
    vcf_style = "chr" if getattr(sn, "chr_prefix", None) else None
    if vcf_style is None:                # the sniff does not record the naming; look at the first record
        from .seqvcf import open_text
        with open_text(vcf) as f:
            for line in f:
                if line[0] != "#":
                    vcf_style = "chr" if line.startswith("chr") else "plain"
                    break
    vcf_style = vcf_style or "plain"
    fmts = set(getattr(sn, "formats", ()) or ())
    with tempfile.TemporaryDirectory() as td:
        reg = Path(td) / "regions.tsv"
        rows = sorted((PRIMARY.index(c), s, e) for c, s, e, _ in regions.values())
        reg.write_text("".join(f"{_name(PRIMARY[i], vcf_style)}\t{max(1, s - PAD)}\t{e + PAD}\n" for i, s, e in rows))
        indexed = any(Path(str(vcf) + x).exists() for x in (".tbi", ".csi"))
        view = [bcftools, "view", "-R" if indexed else "-T", str(reg), "-a", "-c", "1", "-Ou"]
        if getattr(sn, "n_samples", 1) > 1 and getattr(sn, "sample", ""):
            view += ["-s", sn.sample]
        view.append(str(vcf))
        steps = [view, [bcftools, "norm", "-m", "-any", "-Ou"]]
        if vcf_style != style:
            m = Path(td) / "rename.tsv"
            m.write_text("".join(f"{_name(c, vcf_style)}\t{_name(c, style)}\n" for c in PRIMARY))
            steps.append([bcftools, "annotate", "--rename-chrs", str(m), "-Ou"])
        steps.append([bcftools, "csq", "-f", str(fasta), "-g", str(gff), "-l", "-p", "a", "--force", "-Ou"])
        per = "\t[%GT]" + "".join(f"\t[%{t}]" if t in fmts else "\t." for t in ("DP", "GQ", "AD"))
        steps.append([bcftools, "query", "-f", "%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%INFO/BCSQ" + per + "\n"])
        procs, prev, errs = [], None, []
        for cmd in steps:
            err = open(Path(td) / f"err{len(procs)}", "w+")
            errs.append(err)
            pr = subprocess.Popen(cmd, stdin=prev, stdout=subprocess.PIPE, stderr=err, env=wgstools.env())
            if prev is not None:
                prev.close()
            prev = pr.stdout
            procs.append(pr)
        text = procs[-1].stdout.read().decode()
        codes = [pr.wait() for pr in procs]
        if any(codes):
            i = next(i for i, c in enumerate(codes) if c)
            errs[i].seek(0)
            raise ScanError(f"bcftools {steps[i][1]} failed: {errs[i].read().strip()[-300:]}")
    out = []
    for line in text.splitlines():
        c = line.split("\t")
        if len(c) < 10 or "1" not in c[6]:
            continue
        out.append(c)
    return out


def _clinvar_in(regions: dict, build: int) -> tuple[dict, bool]:
    """Every ClinVar record inside the regions: (chrom, pos, ref, alt) after trimming -> record."""
    vcf = clinvar_mod.vcf_for(build)
    if not vcf.exists():
        return {}, False
    spans = {}
    for c, s, e, _ in regions.values():
        spans.setdefault(c, []).append((s - PAD, e + PAD))
    out = {}
    with gzip.open(vcf, "rt") as f:
        for line in f:
            if line[0] == "#":
                continue
            tab = line.find("\t")
            sp = spans.get(line[:tab])
            if not sp:
                continue
            p = line.split("\t", 8)
            pos = int(p[1])
            if not any(s <= pos <= e for s, e in sp):
                continue
            info = clinvar_mod._info(p[7].rstrip("\n"))
            ref, alt = p[3], p[4]
            tpos = pos
            if len(ref) > 1 or len(alt) > 1:
                tpos, ref, alt = trim(pos, ref, alt)
            af = None
            for k in ("AF_EXAC", "AF_TGP", "AF_ESP"):
                if k in info:
                    try:
                        af = max(float(x) for x in info[k].split(","))
                    except ValueError:
                        pass
                    break
            rev = info.get("CLNREVSTAT", "")
            out[(p[0], tpos, ref, alt)] = dict(sig=info.get("CLNSIG", ""), stars=clinvar_mod.STAR.get(rev, 0), af=af, clinvar_id=p[2],
                                               condition=clinvar_mod._conditions(info.get("CLNDN", "")),
                                               rsid=("rs" + info["RS"].split("|")[0]) if info.get("RS") else "")
    return out, True


def _status(cv: dict | None) -> str:
    if cv is None:
        return "not in ClinVar"
    sig = cv["sig"].replace("_", " ") or "no classification"
    return f"{sig} ({cv['stars']}★)"


def _is(sig: str, kinds: tuple) -> bool:
    return any(sig == k or sig.startswith(k + "/") or sig.startswith(k + "|") or sig.startswith(k + ",") for k in kinds)


def _dosage() -> dict:
    """gene -> ClinGen haploinsufficiency score (3 sufficient evidence, 30 autosomal recessive, ...)."""
    out = {}
    try:
        with open(Path(__file__).resolve().parent / "data" / "dosage_genes.tsv") as f:
            for line in f:
                p = line.rstrip("\n").split("\t")
                if line[0] != "#" and len(p) >= 8 and p[1] == "gene" and p[7].isdigit():
                    out[p[0]] = int(p[7])
    except OSError:
        pass
    return out


def _context(gene: str, acmg: dict, hi: dict) -> str:
    a, h = acmg.get(gene), hi.get(gene)
    if (a["inheritance"] == "AR") if a else h == 30:      # for an actionable gene the ACMG list's inheritance mode is the one that applies
        return "recessive gene: one disabled copy would be a carrier state, two would be a finding"
    if a and "truncating" in (a.get("note") or "").lower():
        return ("truncating variants are the kind that count for this gene, but they are also found in roughly 1 in 100 healthy people, "
                "so position in the gene and family history decide what one means")
    if h == 3:
        return ("ClinGen rates loss of one copy of this gene as an established cause of a condition, which is not always the condition "
                "the gene is best known for")
    if a:
        return "actionable gene, but disease here is mostly caused by other kinds of change: a truncating variant may be harmless"
    return "no ClinGen ruling on whether losing one copy matters"


def scan(vcf: str | Path, sn, build: int, requested: list | None = None, outdir: Path | None = None) -> dict:
    """Run the scan. Returns dict(available, error, variants, candidates, sections, missing, genes_scanned)."""
    res = dict(available=False, error=None, variants=pd.DataFrame(), candidates=[], sections=[], missing=[], genes_scanned=0, requested=[])
    fasta = wgstools.reference(build)
    if not fasta:
        res["error"] = f"needs the GRCh{build} reference genome and bcftools: run `gnomancer setup --wgs`"
        return res
    style = _fai_style(fasta)
    gff, index_path = annotation_paths(build, style)
    if not (gff.exists() and index_path.exists()):
        res["error"] = "the gene models are not downloaded: run `gnomancer setup --wgs`"
        return res
    index = json.loads(index_path.read_text())
    acmg = clinvar_mod.acmg_genes()
    req, res["missing"] = resolve(requested or [], index)
    if len(req) > MAX_GENES:
        res["error"] = f"--genes takes at most {MAX_GENES} genes"
        return res
    default, _ = resolve(list(acmg), index)
    regions = {**default, **req}
    try:
        raw = _run_csq(Path(vcf), sn, regions, fasta, gff, style)
    except ScanError as e:
        res["error"] = str(e)
        return res
    cv, cv_ok = _clinvar_in(regions, build)
    hi = _dosage()
    tx_gene = {v[3]: g for g, v in regions.items()}
    rows = []
    for c in raw:
        chrom = norm_chrom(c[0])
        pos, ref, alt = int(c[1]), c[2], c[3]
        ad = [x for x in (_num(v) for v in c[9].split(","))] if c[9] not in (".", "") else None
        if ad and any(v is None for v in ad):
            ad = None
        ok, why, copies, ploidy, share = _gate(c[4], c[6], _num(c[7]), _num(c[8]), ad)
        tpos, tref, talt = trim(pos, ref, alt) if (len(ref) > 1 or len(alt) > 1) else (pos, ref, alt)
        rec = cv.get((chrom, tpos, tref, talt))
        # One transcript per gene, so at most one consequence per gene; a variant in two overlapping genes gives two rows.
        seen = {}
        for part in c[5].split(","):
            f = part.split("|")
            if part in (".", "") or part.startswith("@") or len(f) < 3:
                continue
            gene = tx_gene.get(f[2]) or (f[1] if f[1] in regions else None)
            if gene:
                seen[gene] = (f[0].lstrip("*"), f[5] if len(f) > 5 else "", f[6] if len(f) > 6 else "")
        if not seen:                     # no consequence on the transcript: keep only if inside a scanned gene's span
            for g, (gc, s, e, _) in regions.items():
                if gc == chrom and s - PAD <= pos <= e + PAD:
                    seen[g] = ("", "", "")
        for gene, (cons, prot, dna) in seen.items():
            kinds = [k for k in cons.replace("&", ",").split(",") if k]
            rows.append(dict(gene=gene, chrom=chrom, pos=pos, ref=ref, alt=alt, rsid=(rec or {}).get("rsid", ""),
                             zygosity=("hemizygous" if ploidy == 1 else "homozygous" if copies == ploidy else "heterozygous"),
                             consequence=cons or "outside the transcript", effect=_plain(kinds), protein_change=protein(prot, kinds), dna_change=dna,
                             truncating=any(k.startswith(t) for k in kinds for t in TRUNCATING),
                             protein_altering=any(k.startswith(t) for k in kinds for t in SHOWN_CSQ),
                             clinvar=_status(rec) if cv_ok else "ClinVar not available", clinvar_sig=(rec or {}).get("sig", ""),
                             clinvar_stars=(rec or {}).get("stars"), clinvar_condition=(rec or {}).get("condition", ""),
                             clinvar_id=(rec or {}).get("clinvar_id", ""), alt_af=(rec or {}).get("af"),
                             depth=_num(c[7]), gq=_num(c[8]), allele_share=(round(share, 2) if share is not None else None),
                             quality_ok=ok, quality_note=why, requested=gene in req, actionable=gene in acmg))
    df = pd.DataFrame(rows)
    if not df.empty:
        dup = df[df.zygosity == "heterozygous"].groupby(["gene", "chrom", "pos"]).alt.transform("nunique")
        df["two_alts"] = False
        df.loc[dup.index, "two_alts"] = dup > 1
        df = df.sort_values(["gene", "pos"]).reset_index(drop=True)
    res.update(available=True, variants=df, genes_scanned=len(regions), requested=sorted(req), clinvar=cv_ok)
    res["candidates"] = _candidates(df, acmg, hi, build)
    res["sections"] = [s for s in (_candidate_section(res, acmg), _requested_section(res, df, req, acmg, hi)) if s]
    if outdir is not None and not df.empty:
        df.to_csv(Path(outdir) / "gene-variants.tsv", sep="\t", index=False)
    return res


def protein(change: str, kinds: list) -> str:
    """bcftools writes '28R>28Q', and for a frameshift the whole altered tail; shorten to p.R28Q / p.G3947fs."""
    import re
    m = re.match(r"^(\d+)([A-Z*]+)(?:>(\d+)([A-Z*]+))?$", change or "")
    if not m:
        return (change or "")[:24]
    pos, old, _, new = m.groups()
    if any(k.startswith("frameshift") for k in kinds):
        return f"p.{old[0]}{pos}fs"
    if new is None:
        return f"p.{old[0]}{pos}"
    if len(old) == 1 and len(new) == 1:
        return f"p.{old}{pos}{new}"
    return f"p.{old[:6]}{pos}>{new[:6]}" + ("..." if max(len(old), len(new)) > 6 else "")


def _plain(kinds: list) -> str:
    for k in kinds:
        for key, text in PLAIN.items():
            if k.startswith(key):
                return text
    return kinds[0].replace("_", " ") if kinds else "outside the coding sequence"


def homopolymer(chrom: str, pos: int, ref: str, alt: str, build: int) -> int:
    """Length of the run of identical bases that an indel sits in (0 if it cannot be read)."""
    fasta, samtools = wgstools.reference(build), wgstools.tool_bin("samtools")
    if not fasta or not samtools:
        return 0
    start = max(1, pos - 20)
    try:
        out = subprocess.run([samtools, "faidx", str(fasta), f"{_name(chrom, _fai_style(fasta))}:{start}-{pos + 40}"], capture_output=True, text=True,
                             env=wgstools.env(), timeout=30).stdout
    except (OSError, subprocess.SubprocessError):
        return 0
    seq = "".join(out.splitlines()[1:]).upper()
    i = pos - start + 1                  # first base after the anchor
    if i >= len(seq):
        return 0
    b, n = seq[i], 1
    j = i + 1
    while j < len(seq) and seq[j] == b:
        n, j = n + 1, j + 1
    j = i - 1
    while j >= 0 and seq[j] == b:
        n, j = n + 1, j - 1
    return n


def _candidates(df: pd.DataFrame, acmg: dict, hi: dict, build: int = 38) -> list:
    """Rare truncating variants ClinVar does not already settle either way."""
    if df.empty:
        return []
    out = []
    for r in df[df.truncating].itertuples():
        sig = r.clinvar_sig
        if _is(sig, clinvar_mod.BENIGN) or _is(sig, clinvar_mod.PATHOGENIC):
            continue                     # benign: settled; pathogenic: already in the ClinVar section
        if pd.notna(r.alt_af) and r.alt_af >= MAX_AF:
            continue
        flags = []
        af = None if pd.isna(r.alt_af) else float(r.alt_af)
        border = bool(r.quality_ok and r.zygosity == "heterozygous" and ((pd.notna(r.allele_share) and not BORDER_AB[0] <= r.allele_share <= BORDER_AB[1])
                                                                         or (pd.notna(r.gq) and r.gq < BORDER_GQ)))
        if not r.quality_ok:
            flags.append(f"weak call ({r.quality_note})")
        if border:
            flags.append("borderline call: it passes the general quality gates, but with few supporting reads or low genotype quality, "
                         "which is not enough for a variant no database vouches for")
        run = homopolymer(r.chrom, r.pos, r.ref, r.alt, build) if len(r.ref) != len(r.alt) else 0
        if run >= RUN:
            flags.append(f"an insertion or deletion inside a run of {run} identical bases, where sequencing miscounts are common")
        if r.two_alts:
            flags.append("two different alternate alleles at this position, which is typical of an alignment artefact in a repeat")
        if af is None:
            flags.append("frequency unknown")
        out.append(dict(gene=r.gene, variant=f"{r.chrom}:{r.pos} {r.ref}>{r.alt}", protein_change=r.protein_change, effect=r.effect, zygosity=r.zygosity,
                        clinvar=r.clinvar, context=_context(r.gene, acmg, hi), flags="; ".join(flags),
                        weak=not r.quality_ok or bool(r.two_alts) or border or run >= RUN,
                        alt_af=af, depth=(None if pd.isna(r.depth) else int(r.depth)), allele_share=(None if pd.isna(r.allele_share) else float(r.allele_share)), requested=bool(r.requested), actionable=bool(r.actionable)))
    out.sort(key=lambda x: (x["weak"], not x["context"].startswith("ClinGen rates"), x["gene"]))
    return out


def _ev(r) -> str:
    bits = [f"{int(r['depth'])}x" if pd.notna(r.get("depth")) else "", f"{r['allele_share']:.0%} of reads" if pd.notna(r.get("allele_share")) else ""]
    return ", ".join(b for b in bits if b) or "not recorded"


def _candidate_section(res: dict, acmg: dict) -> dict:
    cands = res["candidates"]
    n_genes = res["genes_scanned"]
    lead = ("Variants that would stop a protein early, in genes where that can matter, and that ClinVar has not classified as pathogenic or benign. "
            "Predicted from the DNA sequence alone; no laboratory has assessed them.")
    if not cands:
        text = (f"No rare protein-truncating variant without a settled ClinVar classification was found in the {n_genes} genes scanned "
                f"(the {len(acmg)} ACMG actionable genes" + (f" and the {len(res['requested'])} you named" if res["requested"] else "") + "). "
                "This is the usual result. It does not cover missense variants, deletions of whole exons, or variants outside the main transcript.")
        return dict(id="unclassified", title="Unclassified truncating variants", nav="Unclassified variants", sensitive=True, lead=lead, text=text,
                    columns=None, rows=None, notes=[_METHOD])
    rows = [[c["gene"], c["variant"] + (f" ({c['protein_change']})" if c["protein_change"] else ""), c["effect"], c["zygosity"], c["clinvar"],
             _ev(c), c["context"] + (f". Note: {c['flags']}" if c["flags"] else "")] for c in cands]
    solid = [c for c in cands if not c["weak"]]
    text = (f"{len(cands)} candidate{'s' if len(cands) != 1 else ''} in {n_genes} genes scanned"
            + (f", {len(cands) - len(solid)} of them on weak or borderline calls" if len(solid) != len(cands) else "") + ". "
            "A candidate is a reason to ask a clinical geneticist whether the variant deserves a confirmatory test, not a result. Many turn out harmless: "
            "the variant may sit at the very end of the gene, the transcript used here may not be the one that matters in the relevant tissue, "
            "or the call may be an artefact.")
    return dict(id="unclassified", title="Unclassified truncating variants", nav="Unclassified variants", sensitive=True, lead=lead, text=text,
                columns=["Gene", "Variant", "Predicted effect", "Copies", "ClinVar", "Call evidence", "What it would mean"], rows=rows, notes=[_METHOD])


_METHOD = ("Method: bcftools csq on Ensembl gene models, one transcript per gene (Ensembl canonical / MANE Select). Kept: stop-gained, frameshift, "
           "splice donor or acceptor, start-lost; allele frequency under 1% where ClinVar records one; not classified benign or pathogenic in ClinVar. "
           "Frequency is unknown for variants ClinVar does not list, because nothing about the sample is looked up online.")


def _requested_section(res: dict, df: pd.DataFrame, req: dict, acmg: dict, hi: dict) -> dict | None:
    if not req and not res["missing"]:
        return None
    rows, quiet = [], []
    for gene in sorted(req):
        g = df[df.gene == gene] if not df.empty else df
        if g.empty:
            quiet.append(f"{gene}: no variants; both copies match the reference across the gene")
            continue
        benign = g.clinvar_sig.map(lambda s: _is(s, clinvar_mod.BENIGN))
        notable = g[~benign & (g.protein_altering | ~g.clinvar_sig.isin(["", "not_provided", "no_classification_provided"]))]
        n_benign_protein = int((benign & g.protein_altering).sum())
        rest = len(g) - len(notable) - n_benign_protein
        for r in notable.to_dict("records"):
            name = f"{r['chrom']}:{r['pos']} {r['ref']}>{r['alt']}" + (f" ({r['rsid']})" if r["rsid"] else "")
            cv = r["clinvar"] + (f": {r['clinvar_condition']}" if r["clinvar_condition"] and r["clinvar_sig"] and not _is(r["clinvar_sig"], clinvar_mod.BENIGN) else "")
            af = "not recorded" if pd.isna(r["alt_af"]) else f"{r['alt_af']:.2%}" if r["alt_af"] >= 0.0001 else "under 0.01%"
            rows.append([gene, name, r["effect"] + (f" ({r['protein_change']})" if r["protein_change"] else ""), r["zygosity"], cv, af,
                         _ev(r) + ("" if r["quality_ok"] else f"; weak call: {r['quality_note']}")])
        quiet.append(f"{gene}: {len(notable)} listed"
                     + (f", {n_benign_protein} protein-changing variant{'s' if n_benign_protein != 1 else ''} that ClinVar calls benign" if n_benign_protein else "")
                     + (f", {rest} that do not change the protein" if rest else ""))
    text = ("Every variant this sample carries in the genes you named that changes the protein, sits at a splice site, or has a ClinVar record, "
            "unless ClinVar calls it benign. Uncertain and unclassified ones are included. Most rows in a list like this are harmless: everyone carries missense variants, and 'uncertain significance' "
            "means the evidence is insufficient either way, not that the variant is suspected. A row is useful when it matches something a clinician is "
            "already investigating. Per gene: " + "; ".join(quiet) + "."
            + (f" Not found as gene symbols: {', '.join(res['missing'])} (use the current HGNC symbol)." if res["missing"] else ""))
    return dict(id="genes", title="The genes you asked about", nav="Your genes", sensitive=True,
                lead="A full listing for the genes passed with --genes, not filtered down to known disease variants.",
                text=text, columns=["Gene", "Variant", "Predicted effect", "Copies", "ClinVar", "Frequency (ClinVar's)", "Call evidence"] if rows else None,
                rows=rows or None,
                notes=["Every variant in these genes, including the ones not listed above, is in gene-variants.tsv. Not covered: deletions or duplications "
                       "of exons, variants far outside the gene that regulate it, and anything in a region the sequencing did not cover.",
                       "Method: bcftools csq on Ensembl gene models, one transcript per gene (Ensembl canonical / MANE Select), matched to ClinVar by exact "
                       "position and alleles. Frequencies are the ones ClinVar records; nothing about the sample is looked up online."])


def bullets(res: dict) -> tuple[list, list]:
    if not res.get("available"):
        return [], []
    solid = [c for c in res["candidates"] if not c["weak"]]
    notable = [f"Unclassified truncating variant in {c['gene']} ({c['variant']}, {c['zygosity']}): predicted to disable "
               f"{'that copy' if c['zygosity'] == 'heterozygous' else 'the only copy' if c['zygosity'] == 'hemizygous' else 'both copies'} of the gene. "
               f"{c['context'][0].upper() + c['context'][1:]}. No laboratory has assessed it; a candidate to raise with a clinical geneticist, not a result."
               for c in solid[:5]]
    weak = len(res["candidates"]) - len(solid)
    good = ([f"No well-supported unclassified truncating variants in the {res['genes_scanned']} genes scanned ({weak} on weak or borderline calls, "
             "listed in the report)."] if weak and not solid else []) if res["candidates"] else [f"No unclassified protein-truncating variants in the {res['genes_scanned']} genes scanned."]
    return notable, good
