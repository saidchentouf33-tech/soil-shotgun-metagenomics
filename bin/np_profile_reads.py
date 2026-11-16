#!/usr/bin/env python3
"""
Read-level nitrogen / phosphorus cycling gene profile for ONE sample.

  np_profile_reads.py --sample S --hits-n S.ncyc.m8.gz --hits-p S.pcyc.m8.gz \
      --map-n NCyc_id2gene.map --map-p PCycDB_id2gene.map \
      --proc-n config/ncyc_gene_process.tsv --proc-p config/pcyc_gene_process.tsv \
      --kaiju S.kaiju.tsv --nodes nodes.dmp [--merged merged.dmp] \
      --min-id 30 --min-len 25 --out S.np_reads.tsv

Hits: DIAMOND blastx tabular, columns
  qseqid sseqid pident length evalue bitscore   (one or more lines per read; best bitscore kept)
* Both mates of a pair share one ID: a pair counts once per gene (best-scoring mate).
* Subjects not in the id2gene map are database HOMOLOGS (decoys added by NCycDB/PCycDB
  to absorb false positives): such reads are discarded, as the database authors intend.
* Domain of each read pair comes from its Kaiju classification (protein level, nr_euk),
  walked up the NCBI taxonomy to superkingdom: Bacteria / Archaea / Eukaryota / Viruses /
  unclassified.
Output (long): sample cycle process gene domain pairs
plus header lines '#total_pairs', '#bacterial_pairs' for normalisation.
"""
import argparse, csv, gzip, sys
from collections import defaultdict

DOMAINS = {2: 'Bacteria', 2157: 'Archaea', 2759: 'Eukaryota', 10239: 'Viruses'}


def opn(p):
    return gzip.open(p, 'rt') if p.endswith('.gz') else open(p)


def load_map(p):
    m = {}
    with opn(p) as fh:
        for line in fh:
            f = line.rstrip('\r\n').split('\t')
            if len(f) >= 2:
                m[f[0].strip()] = f[1].strip()
    return m


def load_proc(p):
    with open(p) as fh:
        return {r['gene']: r['process'] for r in csv.DictReader(fh, delimiter='\t')}


def load_taxonomy(nodes, merged=None):
    parent = {}
    with open(nodes) as fh:
        for line in fh:
            f = line.split('\t|\t')
            parent[int(f[0])] = int(f[1])
    alias = {}
    if merged:
        with open(merged) as fh:
            for line in fh:
                f = line.split('\t|\t')
                alias[int(f[0])] = int(f[1].split('\t')[0])
    cache = {}

    def domain(t):
        t = alias.get(t, t)
        if t in cache:
            return cache[t]
        seen, x = [], t
        while x not in DOMAINS and x in parent and parent[x] != x and len(seen) < 100:
            seen.append(x); x = parent[x]
        d = DOMAINS.get(x, 'unclassified')
        for s in seen + [t]:
            cache[s] = d
        return d
    return domain


def best_hits(path, idmap, min_id, min_len):
    best = {}  # read -> (bitscore, gene)
    with opn(path) as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if len(f) < 6:
                continue
            q = f[0].split()[0]
            q = q[:-2] if q.endswith(('/1', '/2')) else q
            pid, ln, bit = float(f[2]), int(f[3]), float(f[5])
            if pid < min_id or ln < min_len:
                continue
            if q not in best or bit > best[q][0]:
                best[q] = (bit, idmap.get(f[1]))   # None = homolog decoy
    return {q: g for q, (b, g) in best.items() if g is not None}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--sample', required=True)
    ap.add_argument('--hits-n', required=True); ap.add_argument('--hits-p', required=True)
    ap.add_argument('--map-n', required=True); ap.add_argument('--map-p', required=True)
    ap.add_argument('--proc-n', required=True); ap.add_argument('--proc-p', required=True)
    ap.add_argument('--kaiju', required=True, help='Kaiju per-read output (C/U, read, taxid, ...)')
    ap.add_argument('--nodes', required=True); ap.add_argument('--merged', default=None)
    ap.add_argument('--min-id', type=float, default=30); ap.add_argument('--min-len', type=int, default=25)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()

    domain_of = load_taxonomy(a.nodes, a.merged)
    read_dom, total, bact = {}, 0, 0
    with opn(a.kaiju) as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if len(f) < 3:
                continue
            total += 1
            d = domain_of(int(f[2])) if f[0] == 'C' and f[2].isdigit() and f[2] != '0' else 'unclassified'
            if d == 'Bacteria':
                bact += 1
            read_dom[f[1].split()[0]] = d
    if total == 0:
        sys.exit(f'ERROR: no reads in Kaiju file {a.kaiju}')

    counts = defaultdict(int)
    for cycle, hits, mp, pr in (('N', a.hits_n, a.map_n, a.proc_n), ('P', a.hits_p, a.map_p, a.proc_p)):
        proc = load_proc(pr)
        for read, gene in best_hits(hits, load_map(mp), a.min_id, a.min_len).items():
            counts[(cycle, proc.get(gene, 'Unassigned'), gene, read_dom.get(read, 'unclassified'))] += 1

    with open(a.out, 'w', newline='') as fh:
        fh.write(f'#total_pairs\t{total}\n#bacterial_pairs\t{bact}\n')
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['sample', 'cycle', 'process', 'gene', 'domain', 'pairs'])
        for (c, p, g, d), n in sorted(counts.items()):
            w.writerow([a.sample, c, p, g, d, n])
    print(f'{a.sample}: {total} pairs, {bact} bacterial, {sum(counts.values())} N/P gene hits')


if __name__ == '__main__':
    main()
