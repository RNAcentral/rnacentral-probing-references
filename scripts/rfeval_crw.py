#!/usr/bin/env python3
# Replaces the Rfam rRNA structures in an organism's rf-eval sets with CRW comparative structures, mapped by alignment; run after the builders: rfeval_crw.py <organism> <release>
import csv, glob, os, sys
from Bio import Align

HERE = os.path.dirname(os.path.abspath(__file__))
CRW_DIR = os.path.join(HERE, "crw")
# (organism, rRNA) -> tiers of CRW files: the organism's own first, then its closest CRW relatives; the best of the first tier that passes is used; LSU files hold 5.8S and 25S/28S
OWN = lambda *f: [list(f)]
CRW = {("escherichia_coli", "16S"): OWN("d.16.b.E.coli"), ("escherichia_coli", "23S"): OWN("d.23.b.E.coli"), ("escherichia_coli", "5S"): OWN("d.5.b.E.coli"),
       ("saccharomyces_cerevisiae", "18S"): OWN("d.16.e.S.cerevisiae"), ("saccharomyces_cerevisiae", "25S"): OWN("d.23.e.S.cerevisiae"),
       ("saccharomyces_cerevisiae", "5.8S"): OWN("d.23.e.S.cerevisiae"), ("saccharomyces_cerevisiae", "5S"): OWN("d.5.e.S.cerevisiae"),
       ("homo_sapiens", "18S"): OWN("d.16.e.H.sapiens"), ("homo_sapiens", "28S"): OWN("b.23.e.H.sapiens"), ("homo_sapiens", "5.8S"): OWN("b.23.e.H.sapiens"),
       ("homo_sapiens", "5S"): OWN(*[f"d.5.e.H.sapiens.{k}" for k in range(1, 7)]),
       ("methanosarcina_acetivorans", "5S"): [[], ["d.5.a.M.barkeri"]],
       ("bacillus_subtilis", "16S"): OWN("d.16.b.B.subtilis.GEN", "d.16.b.B.subtilis"), ("bacillus_subtilis", "23S"): OWN("d.23.b.B.subtilis"),
       ("bacillus_subtilis", "5S"): OWN("d.5.b.B.subtilis"),
       ("listeria_monocytogenes", "16S"): OWN("d.16.b.L.monocytogenes"), ("listeria_monocytogenes", "23S"): OWN("d.23.b.L.monocytogenes.1", "d.23.b.L.monocytogenes.2"),
       ("pseudomonas_savastanoi", "16S"): [[], ["d.16.b.P.putida"]], ("pseudomonas_savastanoi", "23S"): [[], ["d.23.b.P.aeruginosa"]],
       ("pseudomonas_savastanoi", "5S"): [[], ["d.5.b.P.fluorescens"]],
       ("mus_musculus", "18S"): OWN("d.16.e.M.musculus"), ("mus_musculus", "5S"): [["d.5.e.M.musculus"], [f"d.5.e.R.norvegicus.{k}" for k in range(1, 4)]],
       ("danio_rerio", "5.8S"): [[], ["b.23.e.H.sapiens"]],
       ("arabidopsis_thaliana", "18S"): OWN("d.16.e.A.thaliana"), ("arabidopsis_thaliana", "25S"): OWN("d.23.e.A.thaliana"),
       ("arabidopsis_thaliana", "5.8S"): OWN("d.23.e.A.thaliana"), ("arabidopsis_thaliana", "5S"): [[], ["d.5.e.B.vulgaris", "d.5.e.B.napus", "d.5.e.L.luteus"]],
       ("oryza_sativa", "18S"): OWN("d.16.e.O.sativa"), ("oryza_sativa", "25S"): OWN("d.23.e.O.sativa"), ("oryza_sativa", "5.8S"): OWN("d.23.e.O.sativa"),
       ("oryza_sativa", "5S"): OWN("d.5.e.O.sativa.1", "d.5.e.O.sativa.2"),
       ("triticum_turgidum", "5S"): [[], ["d.5.e.T.monococcum", "d.5.e.O.sativa.1"]],
       ("triticum_turgidum", "chloroplast_16S"): [[], ["d.16.c.Z.mays"]], ("triticum_turgidum", "chloroplast_23S"): [[], ["d.23.c.Z.mays"]],
       ("plasmodium_falciparum", "18S"): OWN("d.16.e.P.falciparum.A", "d.16.e.P.falciparum.S"),
       ("plasmodium_falciparum", "28S"): OWN("d.23.e.P.falciparum.A", "d.23.e.P.falciparum.S"),
       ("plasmodium_falciparum", "5.8S"): OWN("d.23.e.P.falciparum.A", "d.23.e.P.falciparum.S"), ("plasmodium_falciparum", "5S"): OWN("d.5.e.P.falciparum")}
MIN_ALIGNED, MIN_IDENTITY = 0.95, 0.95
CANON = {"AU", "UA", "GC", "CG", "GU", "UG"}
BRACKETS = ["()", "[]", "{}", "<>"]


def read_bpseq(path):
    seq, pairs = [], {}
    for line in open(path):
        f = line.split()
        if len(f) == 3 and f[0].isdigit():
            i, j = int(f[0]) - 1, int(f[2]) - 1
            # some files hold several versions of the structure one after another; keep the first
            if i < len(seq):
                break
            seq.append(f[1].upper().replace("T", "U"))
            if j >= 0:
                pairs[i] = j
    return "".join(seq), pairs


def load_crw(cfile):
    # "a+b" joins the two halves CRW splits some LSU diagrams into (same sequence, pairs of one half each)
    seq, pairs = read_bpseq(os.path.join(CRW_DIR, cfile.split("+")[0] + ".bpseq.txt"))
    for part in cfile.split("+")[1:]:
        s2, p2 = read_bpseq(os.path.join(CRW_DIR, part + ".bpseq.txt"))
        assert s2 == seq, f"{cfile}: halves differ in sequence"
        pairs.update(p2)
    return seq, pairs


def layers(pairs, n):
    # longest helices first into the nested layer; crossing pairs go to the next bracket layer that fits
    pl = sorted({(i, j) for i, j in pairs.items() if i < j})
    stem, helix = set(pl), {}
    for i, j in pl:
        a, b = i, j
        while (a - 1, b + 1) in stem:
            a, b = a - 1, b + 1
        k = 0
        while (a + k, b - k) in stem:
            k += 1
        helix[(i, j)] = k
    placed, db, dropped = [[] for _ in BRACKETS], ["."] * n, 0
    for i, j in sorted(pl, key=lambda p: (-helix[p], p)):
        for L, acc in enumerate(placed):
            if all(not (a < i < b < j or i < a < j < b) for a, b in acc):
                acc.append((i, j))
                db[i], db[j] = BRACKETS[L]
                break
        else:
            dropped += 1
    return "".join(db), dropped


def map_crw(seq, aligner, cfile):
    # CRW pairs whose bases both align to the window and form a canonical pair; a partner outside the window leaves the base unpaired
    cseq, cpairs = load_crw(cfile)
    s = seq.upper().replace("T", "U")
    aln = aligner.align(s, cseq)[0]
    m = {}
    for (s0, s1), (c0, c1) in zip(*aln.aligned):
        for k in range(s1 - s0):
            m[c0 + k] = s0 + k
    mapped, noncanon = {}, 0
    for i, j in cpairs.items():
        if i < j and i in m and j in m:
            a, b = m[i], m[j]
            if s[a] + s[b] in CANON:
                mapped[a], mapped[b] = b, a
            else:
                noncanon += 1
    db, dropped = layers(mapped, len(s))
    return dict(crw=cfile, aligned=len(m) / len(s), identity=sum(s[v] == cseq[k] for k, v in m.items()) / max(len(m), 1),
                crw_pairs=sum(1 for i, j in cpairs.items() if i < j), mapped_pairs=len(mapped) // 2, noncanonical=noncanon,
                pseudoknot_pairs=sum(db.count(c) for c in "[{<"), dropped=dropped, structure=db)


def main(org, release):
    orgdir = os.path.join(os.path.dirname(HERE), f"release{release}", org)
    aligner = Align.PairwiseAligner(mode="global", match_score=2, mismatch_score=-3, open_gap_score=-5, extend_gap_score=-2)
    aligner.end_insertion_score = aligner.end_deletion_score = 0
    report = []
    for db_path in sorted(glob.glob(os.path.join(orgdir, "rfeval", "*.db"))):
        stem = os.path.basename(db_path)[:-3]
        lines = [l.rstrip("\n") for l in open(db_path) if l.strip()]
        recs = [[lines[i], lines[i + 1], lines[i + 2]] for i in range(0, len(lines), 3)]
        new_bp = {}
        for rec in recs:
            sid = rec[0][1:].split()[0]
            rna = sid.split("__")[-1]
            if not rna.endswith("_rRNA") or (org, rna[:-5]) not in CRW:
                continue
            best, ok = None, False
            for tier, files in enumerate(CRW[(org, rna[:-5])]):
                if not files:
                    continue
                top = max((map_crw(rec[1], aligner, c) for c in files), key=lambda r: (r["aligned"] * r["identity"], r["mapped_pairs"]))
                top["relative"] = "yes" if tier else "no"
                if best is None or top["aligned"] * top["identity"] > best["aligned"] * best["identity"]:
                    best = top
                if top["aligned"] >= MIN_ALIGNED and top["identity"] >= MIN_IDENTITY:
                    best, ok = top, True
                    break
            print(f"  {stem}: {sid} {best['crw']} aligned {best['aligned']:.3f} identity {best['identity']:.3f} pairs {best['mapped_pairs']}" + ("" if ok else ", kept Rfam"))
            if ok:
                rec[2] = best["structure"]
                new_bp[sid] = best["structure"].count("(")
            # every rRNA is listed, with the structure it keeps: CRW, or Rfam when no CRW file passes
            report.append(dict(set=stem, structure=sid, source="CRW" if ok else "Rfam", length=len(rec[1]), paired=round(2 * sum(c in "([{<" for c in rec[2]) / len(rec[1]), 3),
                               **{k: (round(v, 3) if isinstance(v, float) else v) for k, v in best.items() if k != "structure"}))
        if not new_bp:
            continue
        open(db_path, "w").writelines(f"{h}\n{s}\n{d}\n" for h, s, d in recs)
        # the set's manifest counts nested pairs per structure, as the builders do
        man = os.path.join(orgdir, "MANIFEST-rfeval.tsv" if stem == "rrna_common" else f"MANIFEST-rfeval-{stem}.tsv")
        if os.path.exists(man):
            rows = list(csv.DictReader(open(man), delimiter="\t"))
            for r in rows:
                if r["structure"] in new_bp:
                    r["base_pairs"] = new_bp[r["structure"]]
            with open(man, "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
                w.writeheader()
                w.writerows(rows)
    if report:
        with open(os.path.join(orgdir, "MANIFEST-rfeval-crw.tsv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(report[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(report)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("usage: rfeval_crw.py <organism> <release>")
    main(sys.argv[1], sys.argv[2])
