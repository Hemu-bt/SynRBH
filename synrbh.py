#!/usr/bin/env python3
# Author: Dr. Himanshu Dubey, CSB-ISBR
# License: MIT (see LICENSE)
"""SynRBH: synteny-supported reciprocal best hits for ortholog identification between two genomes.

  python synrbh.py -a A.faa -b B.faa [--gff-a A.gff3|.gtf --gff-b B.gff3|.gtf] -o out

Needs DIAMOND (default) or NCBI BLAST+ (--engine blastp) on PATH; Python 3.8+ only.

Isoforms are reduced to the longest protein per gene using, in order of preference:
  1. GFF3/GTF, if given
  2. gene tags in FASTA headers (gene:X, gene=X, [locus_tag=X], GN=X ...)
  3. transcript suffixes in IDs (g1.t2, X-RA, X-mRNA-2, X_T002, X.2 ...), used only if
     proteins grouped this way really share sequence
  4. sequence: isoforms of one gene are identical over shared exons and differ in blocks,
     while paralogs carry scattered substitutions
Every grouping is written to A.isoforms.tsv / B.isoforms.tsv for checking.
LIMIT: sequence alone cannot tell isoforms from (near-)identical recent gene copies.

Steps: one longest protein per gene -> search A>B, B>A, A>A, B>B -> join collinear
alignment segments -> best hit by bit score -> reciprocity -> coverage/identity filter
-> synteny -> synteny rescue of ties and near-ties -> co-ortholog groups.
Coverage is tested AFTER the best hit is chosen, so a poor best hit drops the gene
instead of silently promoting its second-best hit (often a paralog).

Output (in -o):
  rbh.tsv          one-to-one pairs; tier 1_syntenic, 1b_rescued, 2_clear_RBH or 3_weak
  orthogroups.tsv  1:1, 1:many, many:1 and many:many co-ortholog groups
  dropped.tsv      every gene of either genome without a pair, and why
  A/B.isoforms.tsv isoform groupings
"""
import argparse, bisect, gzip, os, re, shutil, subprocess, sys
from collections import defaultdict

__version__ = "1.0.0"
__author__ = "Dr. Himanshu Dubey, CSB-ISBR"

# Header tags that name the gene, most specific first
TAGS = [r"\[locus_tag=([^\]]+)\]", r"\blocus_tag[=:](\S+)", r"\[gene=([^\]]+)\]", r"\bgene_id[=:](\S+)",
        r"\bgene[=:](\S+)", r"\blocus=(\S+)", r"\bGN=(\S+)"]
# ID endings that mark a transcript or protein of a gene
SUFFIXES = [r"_i\d+(\.p\d+)?$", r"-mRNA-\d+$", r"-[RP][A-Z]{1,2}$", r"[._-](?:mRNA|isoform|[tTpP])\.?\d+$", r"\.\d+$"]
COLS = "qseqid sseqid pident length evalue bitscore qstart qend qlen sstart send slen".split()


def opener(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def read_fasta(path):
    seqs, name, heads = {}, None, {}
    with opener(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name in seqs:
                    sys.exit(f"Duplicate sequence ID {name} in {path}")
                seqs[name], heads[name] = [], line[1:]
            elif line and name:
                seqs[name].append(line)
    if not seqs:
        sys.exit(f"No sequences in {path}")
    return {k: "".join(v).rstrip("*.").replace(".", "X").replace("*", "X") for k, v in seqs.items()}, heads


def read_gff(path):
    """Return {protein or transcript ID: gene ID} and {gene ID: (chrom, start)}."""
    parent, pos, alias, gtf = {}, {}, [], {}
    with opener(path) as fh:
        for line in fh:
            if line.startswith("##FASTA"):
                break
            f = line.rstrip("\n").split("\t")
            if line.startswith("#") or len(f) < 9:
                continue
            at = dict(x.strip().split("=", 1) for x in f[8].split(";") if "=" in x)
            if not at and "gene_id" in f[8]:                      # GTF
                at = dict(re.findall(r'(\w+) "([^"]*)"', f[8]))
                g, start = at.get("gene_id"), int(f[3])
                if g:
                    pos[g] = (f[0], min(start, pos.get(g, (0, start))[1]))
                    gtf.update({at[k]: g for k in ("protein_id", "transcript_id") if at.get(k)})
                continue
            fid, par = at.get("ID"), at.get("Parent", "").split(",")[0]
            if fid and par:
                parent[fid] = par
            if fid and f[2] != "CDS" and not par:
                pos[fid] = (f[0], int(f[3]))
            if f[2] in ("CDS", "mRNA", "transcript"):
                for key in ("protein_id", "ID", "Name", "transcript_id"):
                    if key in at:
                        alias.append((at[key], par or fid))
    gene_of = dict(gtf)
    for name, node in alias:
        seen = set()
        while node in parent and node not in seen:
            seen.add(node)
            node = parent[node]
        for n in (name, name.split(":", 1)[-1], name[4:] if name.startswith("cds-") else name):
            gene_of.setdefault(n, node)
    return gene_of, pos


def shared_exact(btop, run=10):
    """From a BLAST traceback: (residues in exact runs >= run, isolated substitutions between runs)."""
    good = subs = 0
    since = None                       # mismatch columns since the last long run; None = start or gap
    for tok in re.findall(r"\d+|\D\D", btop):
        if tok.isdigit():
            n = int(tok)
            if n >= run:
                good += n
                if since and since <= 3:
                    subs += 1
                since = 0
            elif since is not None:
                since += n
        elif "-" in tok:
            since = None
        elif since is not None:
            since += 1
    return good, subs


def self_links(seqs, a, label):
    """{(p, q): (shared fraction of the shorter protein, substitution rate)} from a self-search."""
    path, out = os.path.join(a.o, f"{label}.all.faa"), os.path.join(a.o, f"{label}.self.tsv")
    with open(path, "w") as fh:
        fh.writelines(f">{i}\n{s}\n" for i, s in seqs.items())
    cols = "qseqid sseqid bitscore qstart qend sstart send btop".split()
    if a.engine == "diamond":
        run(["diamond", "makedb", "--in", path, "-d", path])
        run(["diamond", "blastp", "-q", path, "-d", path + ".dmnd", "-o", out, "--sensitive", "--masking", "0",
             "--comp-based-stats", "0", "--id", "50", "-e", "1e-5", "-k", "200", "--max-hsps", "0",
             "-p", str(a.threads), "--outfmt", "6", *cols])
    else:
        run(["makeblastdb", "-in", path, "-dbtype", "prot"])
        run(["blastp", "-query", path, "-db", path, "-out", out, "-evalue", "1e-5", "-seg", "no",
             "-comp_based_stats", "0", "-max_target_seqs", "200", "-num_threads", str(a.threads),
             "-outfmt", "6 " + " ".join(cols)])
    hsps = defaultdict(list)
    with open(out) as fh:
        for line in fh:
            q, s, bits, qs, qe, ss, se, bt = line.rstrip("\n").split("\t")
            if q != s:
                hsps[q, s].append((-float(bits), int(qs), int(qe), int(ss), int(se), bt))
    links = {}
    for (q, s), rows in hsps.items():
        used, good, subs = [], 0, 0
        for _, qs, qe, ss, se, bt in sorted(rows):       # best first, no residue counted twice
            if any(qs <= y and x <= qe or ss <= v and u <= se for x, y, u, v in used):
                continue
            g, m = shared_exact(bt)
            used.append((qs, qe, ss, se)); good += g; subs += m
        if good:
            v = (good / min(len(seqs[q]), len(seqs[s])), subs / good)
            links[q, s] = links[s, q] = max(v, links.get((q, s), (0, 0)))
    return links


def group_by_sequence(names, seqs, links, a):
    """Greedy clustering, longest first; a protein joins the representative it shares most with."""
    near = defaultdict(list)
    for (p, q), (cov, rate) in links.items():
        if cov >= a.iso_cov and rate <= a.iso_subs:
            near[p].append((cov, q))
    rep, reps, same = {}, set(), {}
    for p in sorted(names, key=lambda p: (-len(seqs[p]), p)):
        hit = same.get(seqs[p]) or max(((c, r) for c, r in near[p] if r in reps), default=(0, None))[1]
        rep[p] = hit or p
        if not hit:
            reps.add(p)
        same.setdefault(seqs[p], rep[p])
    return rep


def genes_without_gff(seqs, heads, a, label):
    """Return {protein: gene} and {protein: method}."""
    if a.isoforms == "none":
        return {p: p for p in seqs}, {p: "none" for p in seqs}
    gene, how, rest = {}, {}, list(seqs)
    if a.gene_regex:
        for p in seqs:
            m = re.search(a.gene_regex, heads[p])
            if m:
                gene[p], how[p] = m.group(1), "regex"
    elif a.isoforms != "sequence":
        for tag in TAGS:
            found = {p: m.group(1) for p in seqs for m in [re.search(tag, heads[p])] if m}
            if len(found) >= 0.5 * len(seqs):
                gene, how = found, {p: "header_tag" for p in found}
                break
    rest = [p for p in seqs if p not in gene]
    if not rest:
        return gene, how
    links = self_links(seqs, a, label)
    if a.isoforms != "sequence" and not gene:
        best = None
        for rx in SUFFIXES:
            cut = {p: re.sub(rx, "", p) for p in seqs}
            if sum(cut[p] != p for p in seqs) < 0.8 * len(seqs):
                continue
            fam = defaultdict(list)
            for p, g in cut.items():
                fam[g].append(p)
            tests = []
            for m in fam.values():
                m.sort(key=lambda p: -len(seqs[p]))
                tests += [seqs[p] == seqs[m[0]] or links.get((p, m[0]), (0, 1))[0] >= 0.2 for p in m[1:]]
            if not tests:
                continue
            ok = sum(tests) / len(tests)
            print(f"[{label}] ID suffix {rx}: {100 * ok:.0f}% of grouped proteins share sequence -> "
                  + ("accepted" if ok >= 0.6 else "rejected"))
            if ok >= 0.6 and (best is None or len(tests) > best[0]):
                best = (len(tests), cut)
        if best:
            return best[1], {p: "id_suffix" for p in seqs}
    if a.isoforms == "header":
        links = {}
        rep = {p: p for p in rest}
    else:
        rep = group_by_sequence(rest, seqs, links, a)
    gene.update(rep)
    how.update({p: "sequence" if a.isoforms != "header" else "none" for p in rest})
    return gene, how


def one_per_gene(seqs, heads, gene_of, a, label):
    if gene_of:
        look = lambda p: gene_of.get(p) or gene_of.get(p.rsplit(".", 1)[0])
        hit = sum(look(p) is not None for p in seqs)
        if hit < 0.9 * len(seqs):
            sys.exit(f"[{label}] only {hit}/{len(seqs)} FASTA IDs match the GFF3/GTF; fix the IDs first")
        gene, how = {p: look(p) or p for p in seqs}, {p: "annotation" for p in seqs}
    else:
        gene, how = genes_without_gff(seqs, heads, a, label)
    best = {}
    for p in sorted(seqs, key=lambda p: (-len(seqs[p]), p)):
        best.setdefault(gene[p], p)
    with open(os.path.join(a.o, f"{label}.isoforms.tsv"), "w") as fh:
        print("gene", "representative", "protein", "length", "method", "identical_to_representative", sep="\t", file=fh)
        for p in sorted(seqs, key=lambda p: (gene[p], -len(seqs[p]), p)):
            r = best[gene[p]]
            print(gene[p], r, p, len(seqs[p]), how[p], "self" if p == r else "yes" if seqs[p] == seqs[r] else "no",
                  sep="\t", file=fh)
    used = ", ".join(sorted(set(how.values())))
    print(f"[{label}] {len(seqs)} proteins -> {len(best)} genes (longest isoform; grouped by {used})")
    return {p: seqs[p] for p in best.values()}, {p: g for g, p in best.items()}


def run(cmd):
    print("+", " ".join(cmd))
    r = subprocess.run(cmd, stderr=subprocess.PIPE, stdout=subprocess.DEVNULL, text=True)
    if r.returncode:
        sys.exit(r.stderr[-2000:])


def search(q, db, out, a):
    if a.engine == "diamond":
        run(["diamond", "makedb", "--in", db, "-d", db])
        run(["diamond", "blastp", "-q", q, "-d", db + ".dmnd", "-o", out, a.sensitivity,
             "-e", str(a.evalue), "-k", "25", "--max-hsps", "10", "-p", str(a.threads),
             "--outfmt", "6", *COLS])
    else:
        run(["makeblastdb", "-in", db, "-dbtype", "prot"])
        run(["blastp", "-query", q, "-db", db, "-out", out, "-evalue", str(a.evalue),
             "-seg", "yes", "-soft_masking", "true", "-use_sw_tback",
             "-max_target_seqs", "50", "-max_hsps", "10", "-num_threads", str(a.threads),
             "-outfmt", "6 " + " ".join(COLS)])


def covered(iv):
    n = end = 0
    for x, y in sorted(iv):
        n += max(0, y - max(x, end + 1) + 1)
        end = max(end, y)
    return n


def load_hits(path, slack=10):
    """{query: [hit, ...] best first}. Segments of one alignment (e.g. either side of a large
    insertion) are joined if they keep the same order in both proteins and overlap <= slack."""
    raw = defaultdict(lambda: defaultdict(list))
    with open(path) as fh:
        for line in fh:
            q, s, pid, ln, ev, bits, qs, qe, ql, ss, se, sl = line.rstrip("\n").split("\t")
            raw[q][s].append((float(bits), float(pid), int(ln), ev, int(qs), int(qe), int(ss), int(se), int(ql), int(sl)))
    hits = {}
    for q, d in raw.items():
        rows = []
        for s, hsps in d.items():
            hsps.sort(key=lambda h: -h[0])
            use = []
            for h in hsps:
                if all((h[4] > u[5] - slack and h[6] > u[7] - slack) or
                       (h[5] < u[4] + slack and h[7] < u[6] + slack) for u in use):
                    use.append(h)
            rows.append(dict(s=s, score=round(sum(h[0] for h in use), 1), evalue=use[0][3], segments=len(use),
                             pident=sum(h[1] * h[2] for h in use) / sum(h[2] for h in use),
                             qspan=100 * (max(h[5] for h in use) - min(h[4] for h in use) + 1) / use[0][8],
                             sspan=100 * (max(h[7] for h in use) - min(h[6] for h in use) + 1) / use[0][9],
                             qlen=use[0][8], slen=use[0][9],
                             qcov=100 * covered([h[4:6] for h in use]) / use[0][8],
                             scov=100 * covered([h[6:8] for h in use]) / use[0][9]))
        hits[q] = sorted(rows, key=lambda r: (-r["score"], r["s"]))
    return hits


def coverage_ok(r, cut):
    """Both proteins covered >= cut. A large insertion in the longer protein is allowed: then the
    alignment must span >= cut of both, with >= cut of the shorter protein actually aligned."""
    short = r["qcov"] if r["qlen"] <= r["slen"] else r["scov"]
    return min(r["qspan"], r["sspan"], short) >= cut


def mark_ok(fwd, rev, a):
    """Set r["ok"] on every hit: filters met in either search direction, so A/B order is irrelevant."""
    good = {(q, r["s"]) for q, rows in fwd.items() for r in rows if coverage_ok(r, a.min_cov) and r["pident"] >= a.min_id}
    good |= {(r["s"], q) for q, rows in rev.items() for r in rows if coverage_ok(r, a.min_cov) and r["pident"] >= a.min_id}
    for q, rows in fwd.items():
        for r in rows:
            r["ok"] = (q, r["s"]) in good


def near_best(hits, q, margin=0.0):
    """Hits of q scoring within `margin` of its best; margin 0 gives the best hit and exact ties."""
    rows = hits.get(q, [])
    return {r["s"]: r for r in rows if r["score"] >= (1 - margin) * rows[0]["score"]}


def lead(hits, q, s):
    """Relative score lead of hit s over the best other hit of q (negative if another scores higher)."""
    mine = next(r["score"] for r in hits[q] if r["s"] == s)
    return 1 - max((r["score"] for r in hits[q] if r["s"] != s), default=0) / mine


def ranks(genes, pos):
    by = defaultdict(list)
    for g in genes:
        if g in pos:
            by[pos[g][0]].append((pos[g][1], g))
    return {g: (c, i) for c, v in by.items() for i, (_, g) in enumerate(sorted(v))}


def neighbours(pairs, anchors, ra, rb, w):
    """For each pair, count anchor pairs within +/-w genes in BOTH genomes (None = no position)."""
    by = defaultdict(list)
    for ga, gb in anchors:
        if ga in ra and gb in rb:
            by[ra[ga][0]].append((ra[ga][1], rb[gb]))
    for v in by.values():
        v.sort()
    n = {}
    for ga, gb in pairs:
        if ga not in ra or gb not in rb:
            n[ga, gb] = None
            continue
        (ca, ia), (cb, ib) = ra[ga], rb[gb]
        v = by[ca]
        lo, hi = bisect.bisect_left(v, (ia - w,)), bisect.bisect_left(v, (ia + w + 1,))
        n[ga, gb] = sum(1 for i, (c, j) in v[lo:hi] if i != ia and j != ib and c == cb and abs(j - ib) <= w)
    return n


def rescue(AB, BA, pairs, gA, gB, ra, rb, passes, a):
    """Pair up still-unpaired genes that are (near-)best hits of each other when exactly one
    candidate is syntenic. If two candidates are both syntenic (tandem copies) nothing is
    chosen; they are reported as co-orthologs. Repeats, since new pairs support others."""
    cand = {}
    for q in AB:
        for s, r in near_best(AB, q, a.margin).items():
            if q in near_best(BA, s, a.margin) and passes(r):
                cand[q, s] = r
    done = dict(pairs)
    while True:
        usedA, usedB = {q for q, _ in done}, {s for _, s in done}
        n = neighbours([(gA[q], gB[s]) for q, s in cand], [(gA[q], gB[s]) for q, s in done], ra, rb, a.window)
        good = [(q, s) for q, s in cand if (n[gA[q], gB[s]] or 0) >= a.min_neighbours]
        cA, cB = defaultdict(int), defaultdict(int)
        for q, s in good:
            cA[q] += 1; cB[s] += 1
        new = {(q, s): cand[q, s] for q, s in good
               if q not in usedA and s not in usedB and cA[q] == 1 and cB[s] == 1}
        if not new:
            return {k: v for k, v in done.items() if k not in pairs}
        done.update(new)


def co_orthologs(AB, BA, AA, BB, pairs, passes):
    """Groups seeded by the RBH pairs and by mutual tied best hits, extended with in-paralogs:
    two genes of one genome that match each other better than EITHER matches the other genome,
    i.e. copies made after the species split."""
    up = {}
    def find(x):
        up.setdefault(x, x)
        while up[x] != x:
            up[x] = up[up[x]]
            x = up[x]
        return x
    for q, s in pairs:
        up[find(("A", q))] = find(("B", s))
    for q in AB:
        for s, r in near_best(AB, q).items():
            if q in near_best(BA, s) and passes(r):
                up[find(("A", q))] = find(("B", s))
    for side, own, other in (("A", AA, AB), ("B", BB, BA)):
        top = lambda p: other[p][0]["score"] if p in other else 0
        for q, rows in own.items():
            for r in rows:
                if r["s"] != q and r["score"] > max(top(q), top(r["s"])) and passes(r):
                    up[find((side, q))] = find((side, r["s"]))
    groups = defaultdict(lambda: {"A": [], "B": []})
    for x in list(up):
        groups[find(x)][x[0]].append(x[1])
    return sorted((sorted(g["A"]), sorted(g["B"])) for g in groups.values() if g["A"] and g["B"])


def why_dropped(p, fwd, rev, a):
    """(reason, best hit row, best hit's own best hit) for an unpaired gene."""
    if p not in fwd:
        return "no_hit", None, None
    top, r = near_best(fwd, p), fwd[p][0]
    back = near_best(rev, r["s"])
    first = rev[r["s"]][0]["s"] if back else None
    if len(top) > 1 or (p in back and len(back) > 1):
        return "tied_best_hit", r, first
    if p not in back:
        return "not_reciprocal", r, first
    return ("low_identity" if r["pident"] < a.min_id else "low_coverage"), r, first


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--version", action="version", version=f"SynRBH {__version__} ({__author__})")
    p.add_argument("-a", required=True); p.add_argument("-b", required=True)
    p.add_argument("--gff-a"); p.add_argument("--gff-b")
    p.add_argument("-o", default="synrbh_out")
    p.add_argument("--engine", choices=["diamond", "blastp"], default="diamond")
    p.add_argument("--sensitivity", default="--very-sensitive", help="DIAMOND mode, e.g. --sensitivity=--ultra-sensitive")
    p.add_argument("--evalue", type=float, default=1e-6)
    p.add_argument("--min-cov", type=float, default=50, help="%% coverage of BOTH proteins; a large insertion in the longer one is not held against it")
    p.add_argument("--min-id", type=float, default=0, help="%% identity floor (0 = off)")
    p.add_argument("--margin", type=float, default=0.05, help="bit-score lead that counts as clear")
    p.add_argument("--window", type=int, default=10); p.add_argument("--min-neighbours", type=int, default=3)
    p.add_argument("--no-rescue", action="store_true", help="do not use synteny to settle ties and near-ties")
    p.add_argument("--isoforms", choices=["auto", "header", "sequence", "none"], default="auto",
                   help="how to group isoforms when no GFF3/GTF is given")
    p.add_argument("--gene-regex", help="regex whose group 1 is the gene name in the FASTA header")
    p.add_argument("--iso-cov", type=float, default=0.5, help="shared fraction of the shorter isoform")
    p.add_argument("--iso-subs", type=float, default=0.005, help="max isolated substitutions per shared residue")
    p.add_argument("--threads", type=int, default=os.cpu_count() or 1)
    a = p.parse_args()
    for prog in ["diamond"] if a.engine == "diamond" else ["blastp", "makeblastdb"]:
        if not shutil.which(prog):
            sys.exit(f"{prog} not found: install it or add it to your PATH")
    os.makedirs(a.o, exist_ok=True)

    side = {}
    for k, fa, gff in (("A", a.a, a.gff_a), ("B", a.b, a.gff_b)):
        gene_of, pos = read_gff(gff) if gff else ({}, {})
        seqs, p2g = one_per_gene(*read_fasta(fa), gene_of, a, k)
        path = os.path.join(a.o, f"{k}.primary.faa")
        with open(path, "w") as fh:
            fh.writelines(f">{i}\n{s}\n" for i, s in seqs.items())
        side[k] = (path, p2g, pos)
    fA, gA, pA = side["A"]; fB, gB, pB = side["B"]
    H = {}
    for name, q, db in (("A_vs_B", fA, fB), ("B_vs_A", fB, fA), ("A_vs_A", fA, fA), ("B_vs_B", fB, fB)):
        path = os.path.join(a.o, name + ".tsv")
        search(q, db, path, a)
        H[name] = load_hits(path)
    AB, BA = H["A_vs_B"], H["B_vs_A"]
    for x, y in ((AB, BA), (BA, AB), (H["A_vs_A"],) * 2, (H["B_vs_B"],) * 2):
        mark_ok(x, y, a)
    passes = lambda r: r["ok"]

    pairs = {}
    for q in AB:
        top = near_best(AB, q)
        s, r = next(iter(top.items()))
        if len(top) == 1 and list(near_best(BA, s)) == [q] and passes(r):
            pairs[q, s] = r
    ra, rb = ranks(gA.values(), pA), ranks(gB.values(), pB)
    saved = {} if a.no_rescue or not (ra and rb) else rescue(AB, BA, pairs, gA, gB, ra, rb, passes, a)
    pairs.update(saved)

    genes = [(gA[q], gB[s]) for q, s in pairs]
    syn = neighbours(genes, genes, ra, rb, a.window)
    groups = co_orthologs(AB, BA, H["A_vs_A"], H["B_vs_B"], pairs, passes)
    group_of, count = {}, defaultdict(int)
    with open(os.path.join(a.o, "orthogroups.tsv"), "w") as fh:
        print("group", "type", "n_A", "n_B", "genes_A", "genes_B", sep="\t", file=fh)
        for i, (x, y) in enumerate(groups, 1):
            g = f"OG{i:06d}"
            group_of.update({("A", p): g for p in x}); group_of.update({("B", p): g for p in y})
            kind = f"{'1' if len(x) == 1 else 'many'}:{'1' if len(y) == 1 else 'many'}"
            count["group " + kind] += 1
            print(g, kind, len(x), len(y), ",".join(gA[p] for p in x), ",".join(gB[p] for p in y), sep="\t", file=fh)

    out = os.path.join(a.o, "rbh.tsv")
    with open(out, "w") as fh:
        print("gene_A", "gene_B", "protein_A", "protein_B", "pident", "cov_A", "cov_B", "evalue", "bitscore",
              "segments", "large_insertion", "margin", "syntenic_neighbours", "tier", "group", sep="\t", file=fh)
        for (q, s), r in pairs.items():
            n, m = syn[gA[q], gB[s]], min(lead(AB, q, s), lead(BA, s, q))
            tier = ("1b_rescued" if (q, s) in saved else "1_syntenic" if (n or 0) >= a.min_neighbours
                    else "2_clear_RBH" if m >= a.margin else "3_weak")
            count["tier " + tier] += 1
            print(gA[q], gB[s], q, s, f"{r['pident']:.1f}", f"{r['qcov']:.1f}", f"{r['scov']:.1f}", r["evalue"],
                  r["score"], r["segments"], "yes" if min(r["qcov"], r["scov"]) < a.min_cov else "no", f"{m:.3f}", "NA" if n is None else n, tier, group_of["A", q], sep="\t", file=fh)

    with open(os.path.join(a.o, "dropped.tsv"), "w") as fh:
        print("genome", "gene", "protein", "reason", "best_hit", "best_hit_of_best_hit", "bitscore", "pident",
              "own_cov", "hit_cov", "n_tied", "group", sep="\t", file=fh)
        for k, mine, theirs, fwd, rev, used in (("A", gA, gB, AB, BA, {q for q, _ in pairs}),
                                                ("B", gB, gA, BA, AB, {s for _, s in pairs})):
            for p in mine:
                if p in used:
                    continue
                why, r, first = why_dropped(p, fwd, rev, a)
                count[f"dropped {k}: {why}"] += 1
                row = [theirs[r["s"]], mine[first] if first else "-", r["score"], f"{r['pident']:.1f}",
                       f"{r['qcov']:.1f}", f"{r['scov']:.1f}", len(near_best(fwd, p))] if r else ["-"] * 7
                print(k, mine[p], p, why, *row, group_of.get((k, p), "-"), sep="\t", file=fh)

    print(f"\n{len(pairs)} RBH pairs from {len(gA)} A genes and {len(gB)} B genes -> {out}")
    for k in sorted(count):
        print(f"  {k}: {count[k]}")


if __name__ == "__main__":
    main()
