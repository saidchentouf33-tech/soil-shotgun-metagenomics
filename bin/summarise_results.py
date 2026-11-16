#!/usr/bin/env python3
"""
Collect the outputs of all workflow steps into tidy tables for statistics and figures.

  python bin/summarise_results.py --results OUT_DIR [--metadata config/metadata.csv]

Writes OUT_DIR/07_summary/tables/:
  fastq_check.tsv            integrity, md5, read pairs per raw run          (step 0)
  host_plant_mapping.tsv     % human and % wheat reads (competitive mapping)  (step 3)
  kraken2_domains.tsv        % reads per domain/kingdom from Kraken2 core_nt  (step 1)
  kraken2_species_long.tsv   every species-level Kraken2 hit (reads, %)       (step 1)
  kaiju_classified.tsv       % reads classified by Kaiju nr_euk                (step 1)
  sylph_known.tsv            % reads explained by sylph genomes per database   (step 2)
  classification_overview.tsv  one row per sample: how much each method identified
  mag_summary.tsv            every MAG with CheckM2 quality, MIMAG tier, GTDB taxonomy (step 4)
  virus_summary.tsv          geNomad viruses / plasmids per assembly          (step 4)
  nonpareil.tsv              Nonpareil coverage and diversity index           (step 1)
  np_reads_long.tsv          N/P cycling genes in reads by domain, per million (bacterial) pairs (step 8)
  np_mag_genes.tsv           N/P genes per bacterial MAG (NCycDB, PCycDB, KOfam)          (step 9)
  np_mag_community.tsv       abundance-weighted N/P gene copies of MAGs per sample          (step 9)
Only standard library: runs anywhere Python >= 3.8 is installed.
"""
import argparse, csv, glob, gzip, os, re, sys
from collections import defaultdict

# NCBI taxids reported at domain / kingdom level (+ the two genomes of interest)
TAXA = [
    ('Bacteria', 2), ('Archaea', 2157), ('Eukaryota', 2759), ('Viruses', 10239),
    ('Fungi', 4751), ('Viridiplantae', 33090), ('Metazoa', 33208),
    ('Triticum_aestivum', 4565), ('Triticum', 4564), ('Homo_sapiens', 9606),
]


def opn(p):
    return gzip.open(p, 'rt') if p.endswith('.gz') else open(p)


def write_tsv(path, header, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(header)
        w.writerows(rows)
    print(f'  wrote {os.path.relpath(path)} ({len(rows)} rows)')


def concat_tsvs(pattern, out):
    files = sorted(glob.glob(pattern))
    rows, header = [], None
    for f in files:
        with open(f) as fh:
            r = list(csv.reader(fh, delimiter='\t'))
        if not r:
            continue
        header = header or r[0]
        rows.extend(r[1:])
    if header:
        write_tsv(out, header, rows)
    return header, rows


def sample_from(path, suffixes):
    b = os.path.basename(path)
    for s in suffixes:
        if b.endswith(s):
            return b[: -len(s)]
    return b.split('.')[0]


def parse_kraken_report(path):
    """Standard Kraken2 report: pct, clade_reads, taxon_reads, [minimizers, distinct,] rank, taxid, name."""
    clade, rank, name, unclassified = {}, {}, {}, 0
    with opn(path) as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if len(f) < 6:
                continue
            taxid = int(f[-2]); rk = f[-3].strip(); nm = f[-1].strip()
            reads = int(f[1])
            if taxid == 0:
                unclassified = reads
                continue
            clade[taxid] = reads; rank[taxid] = rk; name[taxid] = nm
    total = unclassified + clade.get(1, 0)
    return total, unclassified, clade, rank, name


def kraken2(results, outdir, meta):
    pats = ['**/*.kraken2.report.txt', '**/*kraken2*report*.txt', '**/*.report.txt']
    files = set()
    for p in pats:
        files.update(glob.glob(os.path.join(results, '01_taxprofiler', p), recursive=True))
    files = sorted(f for f in files if 'kraken' in f.lower() and 'bracken' not in os.path.basename(f).lower())
    dom_rows, sp_rows, overview = [], [], {}
    for f in files:
        total, unc, clade, rank, name = parse_kraken_report(f)
        if not total:
            continue
        db = os.path.basename(os.path.dirname(f))
        s = sample_from(f, ['.kraken2.kraken2.report.txt', '.kraken2.report.txt', '_report.txt', '.report.txt'])
        s = re.sub(r'[_.-]?(' + re.escape(db) + r')$', '', s)
        row = [s, db, total, round(100 * (total - unc) / total, 4), round(100 * unc / total, 4)]
        for _, tid in TAXA:
            row.append(round(100 * clade.get(tid, 0) / total, 5))
        dom_rows.append(row)
        overview[(s, f'kraken2_{db}')] = row[3]
        for tid, r in clade.items():
            if rank[tid] == 'S':
                sp_rows.append([s, db, tid, name[tid], clade[tid], round(100 * clade[tid] / total, 6)])
    if dom_rows:
        write_tsv(os.path.join(outdir, 'kraken2_domains.tsv'),
                  ['sample', 'database', 'reads_total', 'pct_classified', 'pct_unclassified'] + ['pct_' + n for n, _ in TAXA], dom_rows)
        write_tsv(os.path.join(outdir, 'kraken2_species_long.tsv'),
                  ['sample', 'database', 'taxid', 'name', 'clade_reads', 'pct_reads'], sp_rows)
    else:
        print('  no Kraken2 reports found', file=sys.stderr)
    return overview


def kaiju(results, outdir):
    # kaiju2table summaries are *.txt (the *.tsv files are per-read classifications)
    files = sorted(glob.glob(os.path.join(results, '01_taxprofiler', 'kaiju', '**', '*.txt'), recursive=True))
    rows, overview = [], {}
    for f in files:
        per = defaultdict(lambda: [0, 0])  # sample -> [classified, unclassified]
        with open(f) as fh:
            rd = csv.DictReader(fh, delimiter='\t')
            if not rd.fieldnames or 'reads' not in rd.fieldnames:
                continue
            for r in rd:
                s = os.path.basename(r.get('file', f)).split('.')[0]
                n = int(float(r['reads']))
                if r.get('taxon_name', '').startswith('unclassified'):
                    per[s][1] += n
                else:
                    per[s][0] += n
        db = os.path.basename(os.path.dirname(f))
        per = {re.sub(r'[_.-]?' + re.escape(db) + r'$', '', s): v for s, v in per.items()}
        for s, (c, u) in per.items():
            if c + u:
                rows.append([s, db, c + u, round(100 * c / (c + u), 4)])
                overview[(s, f'kaiju_{db}')] = round(100 * c / (c + u), 4)
    if rows:
        write_tsv(os.path.join(outdir, 'kaiju_classified.tsv'), ['sample', 'database', 'reads_total', 'pct_classified'], rows)
    return overview


def sylph(results, outdir):
    f = os.path.join(results, '02_sylph', 'sylph_profile.tsv')
    overview = {}
    if not os.path.exists(f):
        return overview
    per = defaultdict(lambda: defaultdict(float))
    with open(f) as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            s = os.path.basename(r['Sample_file']).split('.')[0]
            g = r.get('Genome_file', '')
            db = ('IMGVR' if 'imgvr' in g.lower() or g.startswith('IMGVR') else
                  'SMAG' if 'smag' in g.lower() else
                  'GTDB' if re.match(r'^(GC[AF]_|RS_|GB_)', os.path.basename(g)) else 'other')
            per[s][db] += float(r.get('Sequence_abundance', 0) or 0)
    rows = []
    for s, d in per.items():
        tot = sum(d.values())
        rows.append([s, round(tot, 4)] + [round(d.get(k, 0), 4) for k in ('GTDB', 'SMAG', 'IMGVR', 'other')])
        overview[(s, 'sylph_all_dbs')] = round(tot, 4)
    write_tsv(os.path.join(outdir, 'sylph_known.tsv'),
              ['sample', 'pct_reads_known_genomes', 'pct_GTDB', 'pct_SMAG', 'pct_IMGVR', 'pct_other_fungi_euk'], rows)
    return overview


def mags(results, outdir):
    base = os.path.join(results, '04_mag')
    ck = glob.glob(os.path.join(base, 'GenomeBinning', 'QC', 'CheckM2', 'checkm2_summary.tsv'))
    if not ck:
        return
    tax = {}
    for g in glob.glob(os.path.join(base, 'Taxonomy', 'GTDB-Tk', '**', '*summary*.tsv'), recursive=True):
        with open(g) as fh:
            for r in csv.DictReader(fh, delimiter='\t'):
                if 'user_genome' in r:
                    tax[re.sub(r'\.(fa|fasta|fna)(\.gz)?$', '', r['user_genome'])] = r.get('classification', '')
    rows = []
    with open(ck[0]) as fh:
        rd = csv.DictReader(fh, delimiter='\t')
        for r in rd:
            name = r.get('Name') or r.get('Bin Id') or r.get('bin')
            comp = float(r.get('Completeness', r.get('Completeness_General', 0)) or 0)
            cont = float(r.get('Contamination', 0) or 0)
            tier = 'high' if comp >= 90 and cont < 5 else 'medium' if comp >= 50 and cont < 10 else 'low'
            key = re.sub(r'\.(fa|fasta|fna)(\.gz)?$', '', name)
            rows.append([key, comp, cont, tier, r.get('Genome_Size', ''), r.get('GC_Content', ''), tax.get(key, '')])
    write_tsv(os.path.join(outdir, 'mag_summary.tsv'),
              ['bin', 'completeness', 'contamination', 'mimag_tier', 'genome_size', 'gc', 'gtdb_classification'], rows)


def viruses(results, outdir):
    rows = []
    for f in glob.glob(os.path.join(results, '04_mag', 'VirusIdentification', 'geNomad', '*', '*_summary', '*_virus_summary.tsv')) + \
             glob.glob(os.path.join(results, '04_mag', 'VirusIdentification', 'geNomad', '*', '*_virus_summary.tsv')):
        asm = os.path.basename(f).replace('_virus_summary.tsv', '')
        with open(f) as fh:
            n = sum(1 for _ in fh) - 1
        pf = f.replace('_virus_summary.tsv', '_plasmid_summary.tsv')
        p = (sum(1 for _ in open(pf)) - 1) if os.path.exists(pf) else ''
        rows.append([asm, n, p])
    if rows:
        write_tsv(os.path.join(outdir, 'virus_summary.tsv'), ['assembly', 'virus_contigs', 'plasmid_contigs'], rows)


def np_reads(results, outdir):
    """Step 8: per-sample N/P gene counts by domain -> normalised long table."""
    rows = []
    for f in sorted(glob.glob(os.path.join(results, '08_np_reads', '*.np_reads.tsv'))):
        tot = bact = None
        with open(f) as fh:
            lines = fh.read().splitlines()
        for l in lines:
            if l.startswith('#total_pairs'):
                tot = int(l.split('\t')[1])
            elif l.startswith('#bacterial_pairs'):
                bact = int(l.split('\t')[1])
        body = [l for l in lines if not l.startswith('#')]
        for r in csv.DictReader(body, delimiter='\t'):
            n = int(r['pairs'])
            rpm = 1e6 * n / tot if tot else ''
            rpm_b = 1e6 * n / bact if (bact and r['domain'] == 'Bacteria') else ''
            rows.append([r['sample'], r['cycle'], r['process'], r['gene'], r['domain'], n, tot, bact,
                         round(rpm, 4) if rpm != '' else '', round(rpm_b, 4) if rpm_b != '' else ''])
    if rows:
        write_tsv(os.path.join(outdir, 'np_reads_long.tsv'),
                  ['sample', 'cycle', 'process', 'gene', 'domain', 'pairs', 'total_pairs', 'bacterial_pairs',
                   'per_million_pairs', 'per_million_bacterial_pairs'], rows)


def np_mags(results, outdir):
    """Step 9: community-weighted N/P gene potential of bacterial MAGs per sample."""
    base = os.path.join(results, '09_np_mags')
    gfile = os.path.join(base, 'mag_np_genes.tsv')
    if not os.path.exists(gfile):
        return
    tax = {}
    tf = os.path.join(base, 'mag_taxonomy.tsv')
    if os.path.exists(tf):
        for r in csv.DictReader(open(tf), delimiter='\t'):
            tax[r['genome']] = r['gtdb_classification']
    genes = list(csv.DictReader(open(gfile), delimiter='\t'))
    for g in genes:
        g['gtdb_classification'] = tax.get(g['genome'], '')
    write_tsv(os.path.join(outdir, 'np_mag_genes.tsv'), list(genes[0].keys()) if genes else [], [list(g.values()) for g in genes])
    ab = defaultdict(dict)  # sample -> genome -> rel. abundance (%)
    for f in glob.glob(os.path.join(base, 'coverm', '*.tsv')):
        with open(f) as fh:
            rd = csv.reader(fh, delimiter='\t')
            hdr = next(rd)
            ci = [i for i, h in enumerate(hdr) if h.endswith('Relative Abundance (%)')]
            if not ci:
                continue
            s = hdr[ci[0]].replace(' Relative Abundance (%)', '')
            for r in rd:
                if r[0] != 'unmapped':
                    ab[s][r[0]] = float(r[ci[0]])
    if not ab:
        return
    agg = defaultdict(float)
    for s, gab in ab.items():
        for g in genes:
            dom = 'Bacteria' if g['gtdb_classification'].startswith('d__Bacteria') else \
                  'Archaea' if g['gtdb_classification'].startswith('d__Archaea') else 'unclassified'
            a = gab.get(g['genome'], 0.0)
            if a:
                agg[(s, g['source'], g['cycle'], g['process'], g['gene'], dom)] += a * int(g['copies'])
    write_tsv(os.path.join(outdir, 'np_mag_community.tsv'),
              ['sample', 'source', 'cycle', 'process', 'gene', 'domain', 'abundance_weighted_copies'],
              [list(k) + [round(v, 5)] for k, v in sorted(agg.items())])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--results', required=True)
    ap.add_argument('--metadata', default=None)
    a = ap.parse_args()
    R = os.path.abspath(a.results)
    T = os.path.join(R, '07_summary', 'tables')
    os.makedirs(T, exist_ok=True)
    print('Summarising', R)
    concat_tsvs(os.path.join(R, '00_fastq_check', '*__*.tsv'), os.path.join(T, 'fastq_check.tsv'))
    concat_tsvs(os.path.join(R, '03_host_plant', '*__*.tsv'), os.path.join(T, 'host_plant_mapping.tsv'))
    ov = {}
    ov.update(kraken2(R, T, a.metadata))
    ov.update(kaiju(R, T))
    ov.update(sylph(R, T))
    mags(R, T)
    viruses(R, T)
    np_reads(R, T)
    np_mags(R, T)
    npl = glob.glob(os.path.join(R, '01_taxprofiler', 'nonpareil', '*all_samples*.tsv'))
    if npl:
        with open(npl[0]) as fh:
            r = list(csv.reader(fh, delimiter='\t'))
        write_tsv(os.path.join(T, 'nonpareil.tsv'), r[0], r[1:])
    if ov:
        methods = sorted({m for _, m in ov})
        samples = sorted({s for s, _ in ov})
        write_tsv(os.path.join(T, 'classification_overview.tsv'), ['sample'] + [f'pct_identified_{m}' for m in methods],
                  [[s] + [ov.get((s, m), '') for m in methods] for s in samples])


if __name__ == '__main__':
    main()
