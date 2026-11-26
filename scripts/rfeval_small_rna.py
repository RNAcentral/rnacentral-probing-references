#!/usr/bin/env python3
# rf-eval set for a transcriptome route, every GA hit of each family (best only for rDNA units); from the repo root: rfeval_small_rna.py <organism> <release>
import os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from project_ss_cons import pair_columns, project, read_pfam_sto
from rfeval_rrna_common import CMS, IMG, MIN_BP_PER_NT, prune_set, read_fasta, unpair_orphans

ORGANISMS = {
    "homo_sapiens": {"RF00005": "tRNA", "RF00001": "5S_rRNA", "RF01960": "18S_rRNA", "RF00002": "5.8S_rRNA", "RF02543": "28S_rRNA",
                     "RF00003": "U1_snRNA", "RF00004": "U2_snRNA", "RF00015": "U4_snRNA", "RF00020": "U5_snRNA",
                     "RF00026": "U6_snRNA", "RF00017": "7SL_RNA", "RF00100": "7SK_RNA", "RF00009": "RNase_P_RNA",
                     "RF00030": "RNase_MRP_RNA", "RF00006": "vault_RNA", "RF00019": "Y_RNA"},
    # no vault, Y, 7SK or metazoan SRP RNA in yeast; U1 and U2 are over 500 nt, so not in the transcriptome; 5.8S and 25S for rRNA libraries
    "saccharomyces_cerevisiae": {"RF00005": "tRNA", "RF00001": "5S_rRNA", "RF01960": "18S_rRNA",
                                 "RF00002": "5.8S_rRNA", "RF02543": "25S_rRNA",
                                 "RF00015": "U4_snRNA", "RF00020": "U5_snRNA", "RF00026": "U6_snRNA",
                                 "RF00009": "RNase_P_RNA", "RF00030": "RNase_MRP_RNA"},
    # bacteria and archaea: the housekeeping ncRNAs with well-supported Rfam structures, added to rrna_common
    "escherichia_coli": {"RF00005": "tRNA", "RF00023": "tmRNA", "RF00010": "RNase_P_RNA", "RF00169": "4.5S_SRP_RNA", "RF00013": "6S_RNA"},
    "methanosarcina_acetivorans": {"RF00005": "tRNA", "RF00373": "RNase_P_RNA", "RF01857": "7S_SRP_RNA"},
}
# the 18S, 5.8S and 25S/28S hits are the rDNA units, which share one sequence, so only the best is scored
BEST_ONLY = {"RF01960", "RF00002", "RF02543"}
# organisms whose runs use their whole transcriptome: the set is written as ncrna_families, after the rrna_common structures
WHOLE = {"escherichia_coli": "ECOLI_MG1655.transcriptome.fa", "methanosarcina_acetivorans": "MACE_C2A.transcriptome.fa"}


def main():
    name, release = sys.argv[1], sys.argv[2]
    orgdir = os.path.join(f"release{release}", name)
    work, out = os.path.abspath(os.path.join(orgdir, "work", "rfeval_small_rna")), os.path.join(orgdir, "rfeval")
    os.makedirs(work, exist_ok=True)
    fa = os.path.join(orgdir, "reference", WHOLE.get(name, f"{name}.small_rna.transcriptome.fa"))
    stem = "ncrna_families" if name in WHOLE else "small_rna"
    seqs = read_fasta(fa)
    with open(os.path.join(work, "records.fa"), "w") as fh:
        fh.writelines(f">{k}\n{v}\n" for k, v in seqs.items())
    docker = lambda *cmd: subprocess.run(["docker", "run", "--rm", "-u", f"{os.getuid()}:{os.getgid()}", "-v", f"{work}:/w",
                                          "-v", f"{CMS}:/cm:ro", "-w", "/w", IMG, *cmd], check=True, capture_output=True)

    db, windows, manifest = [], [], []
    if name in WHOLE:
        db = [f">{b}" for b in open(os.path.join(out, "rrna_common.db")).read().split(">")[1:]]
        windows = [l for l in open(os.path.join(out, "rrna_common.windows.tsv")) if not l.startswith("#")]
    for acc, molecule in ORGANISMS[name].items():
        tbl = os.path.join(work, f"{acc}.tbl")
        if not os.path.exists(tbl):
            # --toponly: only sense-strand hits are measured on a transcript
            docker("cmsearch", "--cpu", "8", "--cut_ga", "--nohmmonly", "--toponly", "--tblout", f"{acc}.tbl", f"/cm/{acc}.cm", "records.fa")
        hits = [l.split() for l in open(tbl) if not l.startswith("#")]
        if not hits:
            print(f"  {molecule}: no GA hit"); continue
        # one hit per record (its best); ties go to the shorter record, then the ID
        best = {}
        for h in sorted(((float(h[14]), len(seqs[h[0]]), h[0], int(h[7]), int(h[8])) for h in hits), key=lambda h: (-h[0], h[1], h[2])):
            best.setdefault(h[2], h)
        # rDNA molecules: the unit rrna_common scores, so every route of the organism scores the same copy
        unit = {l.split()[3].split("__")[1]: l.split()[0].rsplit(".", 1)[0] for l in open(os.path.join(out, "rrna_common.windows.tsv")) if not l.startswith("#")}
        chosen = sorted(best.values(), key=lambda h: (h[2] != unit.get(molecule), -h[0], h[1], h[2]))[:1 if acc in BEST_ONLY else None]
        with open(os.path.join(work, f"{acc}.fa"), "w") as fh:
            fh.writelines(f">{rec}\n{seqs[rec][start - 1:end]}\n" for _, _, rec, start, end in chosen)
        docker("cmalign", "--cpu", "8", "--outformat", "Pfam", "-o", f"{acc}.sto", f"/cm/{acc}.cm", f"{acc}.fa")
        aligned, ss_cons = read_pfam_sto(os.path.join(work, f"{acc}.sto"))
        kept = 0
        for score, _, rec, start, end in chosen:
            seq, dot, lo, hi = project(aligned[rec], pair_columns(ss_cons))
            if lo is None:
                continue
            seq, dot = seq[lo:hi + 1], unpair_orphans(dot[lo:hi + 1])
            sid, bp = f"{rec}__{molecule}", dot.count("(")
            if bp / len(seq) < MIN_BP_PER_NT:
                continue
            kept += 1
            db.append(f">{sid}\n{seq}\n{dot}\n")
            windows.append(f"{rec}\t{start + lo}\t{start + hi}\t{sid}\n")
            manifest.append(f"{sid}\t{acc}\t{rec}\t{start + lo}\t{start + hi}\t{len(seq)}\t{bp}\t{score:.1f}\t{len(hits)}\n")
        print(f"  {molecule:14s} {len(hits)} GA hits on {len(best)} records, {kept} structures kept")

    open(os.path.join(out, f"{stem}.db"), "w").writelines(db)
    open(os.path.join(out, f"{stem}.windows.tsv"), "w").writelines(["# ref_seq_id\tstart\tend\tstructure_id\n"] + windows)
    print(f"{prune_set(os.path.join(out, f'{stem}.db'))} structures kept after pruning")
    open(os.path.join(orgdir, f"MANIFEST-rfeval-{stem}.tsv"), "w").writelines(
        ["structure\trfam\tref_seq_id\tstart\tend\tlength\tbase_pairs\tbits\tga_hits\n"] + manifest)


if __name__ == "__main__":
    main()
