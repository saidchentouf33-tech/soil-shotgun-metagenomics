#!/usr/bin/env python3
"""
Helpers for step 9 (N/P cycling genes in MAGs).

  np_mags.py select   --mag-dir OUT/04_mag --min-comp 50 --max-cont 10 --out DIR
      -> DIR/genome_list.txt, DIR/genomeInfo.csv (dRep), DIR/mag_taxonomy.tsv
  np_mags.py rename   --in-dir DREP/dereplicated_genomes --out-dir DIR/catalogue
      -> copies with contigs renamed '<genome>|<contig>' (unique across samples)
  np_mags.py genes    --catalogue-dir DIR --ncyc ncyc.m8 --pcyc pcyc.m8 --kofam kofam.tsv
                      --map-n --map-p --proc-n --proc-p --gene-sets config/np_gene_sets.tsv
                      --min-id 50 --min-qcov 70 --out DIR/mag_np_genes.tsv
      -> long table: genome source cycle process gene copies
"""
import argparse, csv, glob, gzip, os, re, shutil, sys
from collections import defaultdict


def opn(p):
    return gzip.open(p, 'rt') if p.endswith('.gz') else open(p)


def find_col(cols, *must, avoid=()):
    for c in cols:
        lc = c.lower()
        if all(m in lc for m in must) and not any(a in lc for a in avoid):
            return c
    return None


def cmd_select(a):
    summ = os.path.join(a.mag_dir, 'GenomeBinning', 'bin_summary.tsv')
    if not os.path.exists(summ):
        sys.exit(f'ERROR: {summ} not found (run step 4 first)')
    rows = list(csv.DictReader(open(summ), delimiter='\t'))
    cols = rows[0].keys() if rows else []
    c_bin = find_col(cols, 'bin') or list(cols)[0]
    c_comp = find_col(cols, 'completeness', 'checkm2') or find_col(cols, 'completeness')
    c_cont = find_col(cols, 'contamination', 'checkm2') or find_col(cols, 'contamination')
    c_tax = find_col(cols, 'classification', avoid=('method',))
    if not (c_comp and c_cont):
        sys.exit('ERROR: no CheckM2 completeness/contamination columns in bin_summary.tsv')
    names = [r[c_bin] for r in rows]
    use_refined = any('Refined' in n for n in names)
    fasta = {}
    for f in glob.glob(os.path.join(a.mag_dir, 'GenomeBinning', '**', '*.fa*'), recursive=True):
        if '/unbinned/' in f.replace('\\', '/') or '/discarded/' in f.replace('\\', '/'):
            continue
        fasta[re.sub(r'\.(fa|fasta|fna)(\.gz)?$', '', os.path.basename(f))] = f
    os.makedirs(a.out, exist_ok=True)
    keep, info, tax = [], [], []
    for r in rows:
        name = re.sub(r'\.(fa|fasta|fna)(\.gz)?$', '', r[c_bin])
        if use_refined and 'Refined' not in name:
            continue
        try:
            comp, cont = float(r[c_comp]), float(r[c_cont])
        except (TypeError, ValueError):
            continue
        t = (r.get(c_tax) or '') if c_tax else ''
        if comp < a.min_comp or cont > a.max_cont or name not in fasta:
            continue
        if t and not (t.startswith('d__Bacteria') or t.startswith('d__Archaea')):
            continue
        keep.append(fasta[name])
        info.append([os.path.basename(fasta[name]), comp, cont])
        tax.append([name, comp, cont, t or 'unclassified'])
    if not keep:
        sys.exit('ERROR: no MAG passed the quality thresholds')
    open(os.path.join(a.out, 'genome_list.txt'), 'w').write('\n'.join(keep) + '\n')
    with open(os.path.join(a.out, 'genomeInfo.csv'), 'w', newline='') as fh:
        w = csv.writer(fh, lineterminator='\n'); w.writerow(['genome', 'completeness', 'contamination']); w.writerows(info)
    with open(os.path.join(a.out, 'mag_taxonomy.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(['genome', 'completeness', 'contamination', 'gtdb_classification']); w.writerows(tax)
    print(f'{len(keep)} prokaryotic MAGs selected (completeness >= {a.min_comp}, contamination <= {a.max_cont})')


def cmd_rename(a):
    os.makedirs(a.out_dir, exist_ok=True)
    n = 0
    for f in sorted(glob.glob(os.path.join(a.in_dir, '*.fa*'))):
        g = re.sub(r'\.(fa|fasta|fna)(\.gz)?$', '', os.path.basename(f))
        with opn(f) as fi, open(os.path.join(a.out_dir, g + '.fa'), 'w') as fo:
            for line in fi:
                fo.write('>' + g + '|' + line[1:].split()[0] + '\n' if line.startswith('>') else line)
        n += 1
    print(f'{n} genomes written to {a.out_dir}')


def cmd_genes(a):
    def load_map(p):
        return {l.split('\t')[0].strip(): l.rstrip('\r\n').split('\t')[1].strip() for l in opn(p) if '\t' in l}

    def load_proc(p):
        return {r['gene']: r['process'] for r in csv.DictReader(open(p), delimiter='\t')}

    counts = defaultdict(int)
    for cycle, hits, mp, pr in (('N', a.ncyc, a.map_n, a.proc_n), ('P', a.pcyc, a.map_p, a.proc_p)):
        idmap, proc, best = load_map(mp), load_proc(pr), {}
        with opn(hits) as fh:
            for line in fh:
                f = line.rstrip('\n').split('\t')   # qseqid sseqid pident length qcovhsp evalue bitscore
                if len(f) < 7 or float(f[2]) < a.min_id or float(f[4]) < a.min_qcov:
                    continue
                if f[0] not in best or float(f[6]) > best[f[0]][0]:
                    best[f[0]] = (float(f[6]), idmap.get(f[1]))
        for prot, (_, gene) in best.items():
            if gene:
                counts[(prot.split('|')[0], 'NCycDB' if cycle == 'N' else 'PCycDB', cycle, proc.get(gene, 'Unassigned'), gene)] += 1
    # KOfam detail-tsv: '*' marks hits above the KO-specific adaptive threshold
    sets = defaultdict(list)
    for r in csv.DictReader(open(a.gene_sets), delimiter='\t'):
        if r['ko'] != 'NA':
            sets[r['ko']].append((r['cycle'], r['process'], r['gene']))
    seen = set()
    with opn(a.kofam) as fh:
        for line in fh:
            if not line.startswith('*'):
                continue
            f = line.rstrip('\n').split('\t')
            prot, ko = f[1].strip(), f[2].strip()
            if ko in sets and (prot, ko) not in seen:
                seen.add((prot, ko))
                for cyc, pro, gene in sets[ko]:
                    counts[(prot.split('|')[0], 'KOfam', cyc, pro, gene)] += 1
    with open(a.out, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['genome', 'source', 'cycle', 'process', 'gene', 'copies'])
        for k, v in sorted(counts.items()):
            w.writerow(list(k) + [v])
    print(f'{len(counts)} genome x gene entries -> {a.out}')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest='cmd', required=True)
    s = sp.add_parser('select'); s.add_argument('--mag-dir', required=True); s.add_argument('--out', required=True)
    s.add_argument('--min-comp', type=float, default=50); s.add_argument('--max-cont', type=float, default=10)
    r = sp.add_parser('rename'); r.add_argument('--in-dir', required=True); r.add_argument('--out-dir', required=True)
    g = sp.add_parser('genes')
    for x in ('--ncyc', '--pcyc', '--kofam', '--map-n', '--map-p', '--proc-n', '--proc-p', '--gene-sets', '--out'):
        g.add_argument(x, required=True)
    g.add_argument('--catalogue-dir', default=None)
    g.add_argument('--min-id', type=float, default=50); g.add_argument('--min-qcov', type=float, default=70)
    a = ap.parse_args()
    {'select': cmd_select, 'rename': cmd_rename, 'genes': cmd_genes}[a.cmd](a)


if __name__ == '__main__':
    main()
