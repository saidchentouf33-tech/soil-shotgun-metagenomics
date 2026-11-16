#!/usr/bin/env python3
"""
Discover paired FASTQ files and write the input sheets for every workflow step.

  python bin/make_samplesheets.py --raw-dir RAW --outdir sheets [--metadata config/metadata.csv]

Writes
  sheets/taxprofiler_samplesheet.csv   nf-core/taxprofiler
  sheets/mag_samplesheet.csv           nf-core/mag   (group = metadata 'treatment' column)
  sheets/samples.tsv                   one line per (sample, run) for the SLURM array steps
  sheets/fastq_inventory.tsv           every file with its flowcell / run / lane from the read header
  config/metadata_template.csv         if --metadata does not exist yet (fill in and rename)

Sample IDs come from SAMPLE_REGEX (group 1, applied to the R1 file name); files that share
a sample ID are separate sequencing runs of one library. The run label is read from the first
read header (instrument_run_flowcell_lane), so an original run and a rerun are told apart
automatically and merged after QC by the pipelines.
"""
import argparse, csv, gzip, os, re, sys
from collections import defaultdict

R1_PAT = re.compile(r'(_R?1)((?:_001)?\.f(?:ast)?q\.gz)$')


def header_run(path):
    """Return 'instrument_run_flowcell_lane' from the first Illumina read header."""
    try:
        with gzip.open(path, 'rt') as fh:
            h = fh.readline().strip()
    except (OSError, EOFError) as e:
        sys.exit(f'ERROR: cannot read {path}: {e}')
    if not h.startswith('@'):
        sys.exit(f'ERROR: {path} does not look like FASTQ (first line: {h[:40]!r})')
    parts = h[1:].split()[0].split(':')
    if len(parts) >= 4:
        return '_'.join(parts[:4])
    return 'run1'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--raw-dir', required=True)
    ap.add_argument('--outdir', required=True)
    ap.add_argument('--metadata', default=None, help='CSV with columns sample,treatment[,...]')
    ap.add_argument('--sample-regex', default=os.environ.get('SAMPLE_REGEX', r'^(.+?)_R?1(?:_001)?\.f(?:ast)?q\.gz$'))
    ap.add_argument('--exclude-regex', default=os.environ.get('EXCLUDE_REGEX', 'hostremoved'))
    ap.add_argument('--platform', default='ILLUMINA')
    a = ap.parse_args()

    raw = os.path.abspath(a.raw_dir)
    srx = re.compile(a.sample_regex)
    exc = re.compile(a.exclude_regex) if a.exclude_regex else None
    files = sorted(f for f in os.listdir(raw) if re.search(r'\.f(?:ast)?q\.gz$', f))
    if not files:
        sys.exit(f'ERROR: no *.fastq.gz / *.fq.gz files in {raw}')

    pairs, skipped, unpaired = defaultdict(list), [], []
    for f in files:
        if exc and exc.search(f):
            skipped.append(f); continue
        if not R1_PAT.search(f):
            continue
        r2 = R1_PAT.sub(lambda m: m.group(1)[:-1] + '2' + m.group(2), f)
        if r2 not in files:
            unpaired.append(f); continue
        m = srx.search(f)
        if not m:
            sys.exit(f'ERROR: SAMPLE_REGEX does not match {f}. Adjust SAMPLE_REGEX in config/project.env')
        sample = re.sub(r'[^A-Za-z0-9_]', '_', m.group(1))
        pairs[sample].append((os.path.join(raw, f), os.path.join(raw, r2)))
    if unpaired:
        sys.exit('ERROR: R1 without R2: ' + ', '.join(unpaired))
    if not pairs:
        sys.exit('ERROR: no read pairs found (check EXCLUDE_REGEX / file names)')

    meta = {}
    if a.metadata and os.path.exists(a.metadata):
        with open(a.metadata, newline='') as fh:
            for row in csv.DictReader(fh):
                meta[row['sample'].strip()] = row
        missing = sorted(set(pairs) - set(meta))
        if missing:
            print('WARNING: samples without metadata (group "unassigned"): ' + ', '.join(missing), file=sys.stderr)

    os.makedirs(a.outdir, exist_ok=True)
    inv, tp, mag, arr = [], [], [], []
    for sample in sorted(pairs):
        seen = defaultdict(int)
        for r1, r2 in pairs[sample]:
            run = header_run(r1)
            run2 = header_run(r2)
            if run != run2:
                sys.exit(f'ERROR: R1/R2 come from different runs for {r1} ({run} vs {run2})')
            seen[run] += 1
            run_id = run if seen[run] == 1 else f'{run}_{seen[run]}'
            group = (meta.get(sample, {}).get('treatment') or 'unassigned').strip() or 'unassigned'
            group = re.sub(r'[^A-Za-z0-9_]', '_', group)
            inv.append([sample, run_id, os.path.basename(r1), os.path.basename(r2)])
            tp.append([sample, run_id, a.platform, r1, r2, ''])
            mag.append([sample, run_id, group, r1, r2])
            arr.append([sample, run_id, r1, r2])

    def write(name, header, rows, delim=','):
        p = os.path.join(a.outdir, name)
        with open(p, 'w', newline='') as fh:
            w = csv.writer(fh, delimiter=delim, lineterminator='\n')
            w.writerow(header); w.writerows(rows)
        return p

    write('taxprofiler_samplesheet.csv', ['sample', 'run_accession', 'instrument_platform', 'fastq_1', 'fastq_2', 'fasta'], tp)
    write('mag_samplesheet.csv', ['sample', 'run', 'group', 'short_reads_1', 'short_reads_2'], mag)
    write('samples.tsv', ['sample', 'run', 'fastq_1', 'fastq_2'], arr, '\t')
    write('fastq_inventory.tsv', ['sample', 'run', 'fastq_1', 'fastq_2'], inv, '\t')

    if a.metadata and not os.path.exists(a.metadata):
        tpl = os.path.join(os.path.dirname(os.path.abspath(a.metadata)), 'metadata_template.csv')
        with open(tpl, 'w', newline='') as fh:
            w = csv.writer(fh, lineterminator='\n')
            w.writerow(['sample', 'treatment', 'replicate', 'block', 'sampling_date', 'depth_cm', 'notes'])
            for s in sorted(pairs):
                w.writerow([s, '', '', '', '', '', ''])
        print(f'Metadata template written to {tpl}: fill in "treatment" (and others), save as {a.metadata}, re-run.', file=sys.stderr)

    nruns = sum(len(v) for v in pairs.values())
    multi = {s: len(v) for s, v in pairs.items() if len(v) > 1}
    print(f'{len(pairs)} samples, {nruns} runs written to {a.outdir}')
    if multi:
        print('Samples with several runs (merged after QC): ' + ', '.join(f'{s}({n})' for s, n in multi.items()))
    if skipped:
        print(f'Ignored {len(skipped)} files matching EXCLUDE_REGEX (e.g. provider host-removed copies): ' + ', '.join(skipped[:4]) + (' ...' if len(skipped) > 4 else ''))


if __name__ == '__main__':
    main()
