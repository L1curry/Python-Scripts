#!/usr/bin/env python3
"""
bold_coi_dedup_parallel.py

Parallel pipeline to:
- read BOLD FASTA archives (.gz, .zip, .tar(.gz)/.tgz or plain files)
- stream FASTA entries, keep those whose header contains COI-5P
- parse header to extract ID, species, class, location, and an optional 'extra'
- normalize sequence, compute md5, deduplicate by sequence (md5)
- output deduplicated FASTA (header: ID species class location [extra], fields joined by spaces)
- output metadata TSV with counts and IDs

Parallel strategy:
- Main process builds a task list of (archive_path, member_name) items.
- Each worker (ProcessPoolExecutor) reopens its assigned archive/member, streams entries,
  filters COI-5P, normalizes sequences, computes md5, and writes rows into a per-worker temp gzipped TSV.
- After all workers finish, main process merges temp files and deduplicates either in-memory
  (fast, default) or by writing into SQLite (if --use-sqlite).
"""

import argparse
import gzip
import sys
import os
import io
import re
import hashlib
import sqlite3
import zipfile
import tarfile
import tempfile
import shutil
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
import multiprocessing

# ---------------- utility functions ----------------

def fasta_reader(handle):
    """Yield (header, sequence) from a file-like FASTA stream (header without leading '>')."""
    header = None
    seq_lines = []
    for line in handle:
        if not line:
            continue
        line = line.rstrip('\n')
        if not line:
            continue
        if line.startswith('>'):
            if header is not None:
                yield header, ''.join(seq_lines)
            header = line[1:].strip()
            seq_lines = []
        else:
            seq_lines.append(line.strip())
    if header is not None:
        yield header, ''.join(seq_lines)


def parse_header(header):
    """
    Parse header like:
    >AASFB555-10|COI-5P|Mexico|Animalia,Arthropoda,Arachnida,Araneae,Theridiidae,None,Tidarren,Tidarren mixtum,None
    Returns dict with keys: id, species, class, location, extra, original
    """
    parts = [p.strip() for p in header.split('|')]
    rec = {'id': 'Unknown', 'species': 'Unknown', 'class': 'Unknown', 'location': 'Unknown', 'extra': '', 'original': header}

    if len(parts) >= 1 and parts[0]:
        rec['id'] = parts[0]

    if len(parts) >= 3 and parts[2] and parts[2].lower() != 'none':
        rec['location'] = parts[2]

    tax_field = None
    for p in parts[3:]:
        if ',' in p:
            tax_field = p
            break
    if tax_field is None and len(parts) > 3:
        tax_field = parts[3]

    taxonomy_list = []
    if tax_field:
        taxonomy_list = [t.strip() for t in tax_field.split(',') if t is not None]

    # class (usually index 2)
    if len(taxonomy_list) > 2 and taxonomy_list[2].lower() != 'none' and taxonomy_list[2] != '':
        rec['class'] = taxonomy_list[2]
    else:
        for t in taxonomy_list:
            if t and t[0].isupper():
                rec['class'] = t
                break

    # species: prefer element containing a space (genus species), else last non-none element
    species_idx = None
    for idx, t in enumerate(taxonomy_list):
        if ' ' in t and not t.lower().startswith('none'):
            species_idx = idx
            rec['species'] = t
            break
    if species_idx is None:
        for idx in range(len(taxonomy_list) - 1, -1, -1):
            t = taxonomy_list[idx]
            if t and t.lower() != 'none':
                species_idx = idx
                rec['species'] = t
                break

    # extra: next taxonomy element after species, if present and not 'None'
    if species_idx is not None and species_idx + 1 < len(taxonomy_list):
        nxt = taxonomy_list[species_idx + 1]
        if nxt and nxt.lower() != 'none':
            rec['extra'] = nxt

    return rec


def normalize_seq(seq):
    """Uppercase, convert U->T, replace non-IUPAC characters with N, remove whitespace."""
    s = re.sub(r"\s+", '', seq).upper()
    s = s.replace('U', 'T')
    s = re.sub(r'[^ACGTURYKMSWBDHVN\-]', 'N', s)
    return s


def md5_hash(s):
    return hashlib.md5(s.encode('utf-8')).hexdigest()

# ---------------- worker ----------------

def worker_process(task, test=False, test_n=1000, tmpdir=None, verbose=False):
    """
    task: tuple (archive_path, member_name)
    Returns: dict {'tmpfile': path_or_None, 'total':int, 'coi':int, 'written':int}
    The worker re-opens the archive and writes a gzipped TSV with header:
      md5\tseq\tid\tspecies\tclass\tlocation\textra\toriginal\n
    """
    inf_path, member_name = task
    pid = multiprocessing.current_process().pid
    # safe filename for tmp
    base_hash = abs(hash(inf_path + '::' + member_name))
    out_path = os.path.join(tmpdir, f"worker_{pid}_{base_hash}.tsv.gz")
    total = 0
    coi = 0
    written = 0

    members = []
    lower = inf_path.lower()
    try:
        if lower.endswith('.zip'):
            z = zipfile.ZipFile(inf_path)
            target_members = [member_name] if not member_name.startswith('<') else [m for m in z.namelist() if m.lower().endswith(('.fa', '.fasta', '.fas', '.txt'))]
            for m in target_members:
                f = io.TextIOWrapper(z.open(m, 'r'), encoding='utf-8', errors='replace')
                members.append((m, f))
        elif lower.endswith('.tar') or lower.endswith('.tar.gz') or lower.endswith('.tgz'):
            t = tarfile.open(inf_path, 'r:*')
            if member_name.startswith('<'):
                t_members = [mem for mem in t.getmembers() if mem.isfile() and mem.name.lower().endswith(('.fa', '.fasta', '.fas', '.txt'))]
            else:
                t_members = [m for m in t.getmembers() if m.name == member_name]
            for mem in t_members:
                f = t.extractfile(mem)
                if f is not None:
                    members.append((mem.name, io.TextIOWrapper(f, encoding='utf-8', errors='replace')))
        elif lower.endswith('.gz') or lower.endswith('.bgz'):
            f = gzip.open(inf_path, 'rt', encoding='utf-8', errors='replace')
            members.append((member_name, f))
        else:
            f = open(inf_path, 'rt', encoding='utf-8', errors='replace')
            members.append((member_name, f))

        # write gzipped TSV
        with gzip.open(out_path, 'wt', encoding='utf-8') as outfh:
            writer = csv.writer(outfh, delimiter='\t', lineterminator='\n')
            writer.writerow(['md5', 'seq', 'id', 'species', 'class', 'location', 'extra', 'original'])
            for mname, fh in members:
                for header, seq in fasta_reader(fh):
                    total += 1
                    if 'coi-5p' not in header.lower():
                        continue
                    coi += 1
                    if test and coi > test_n:
                        break
                    meta = parse_header(header)
                    norm_seq = normalize_seq(seq)
                    h = md5_hash(norm_seq)
                    writer.writerow([h, norm_seq, meta['id'], meta['species'], meta['class'], meta['location'], meta['extra'], header])
                    written += 1
                try:
                    fh.close()
                except:
                    pass
                if test and coi > test_n:
                    break
    except Exception as e:
        if verbose:
            print(f"[worker {pid}] failed processing {inf_path}::{member_name} -> {e}", file=sys.stderr)
        # return partial stats and no tmpfile to indicate failure
        return {'tmpfile': None, 'total': total, 'coi': coi, 'written': written}

    return {'tmpfile': out_path, 'total': total, 'coi': coi, 'written': written}

# ---------------- merging ----------------

def ensure_sqlite(db_path):
    conn = sqlite3.connect(db_path)
    cur = conn.cursor()
    cur.execute('''
        CREATE TABLE IF NOT EXISTS hashes (
            h TEXT PRIMARY KEY,
            seq TEXT,
            count INTEGER,
            ids TEXT,
            species TEXT,
            class TEXT,
            location TEXT,
            extra TEXT,
            first_header TEXT
        )
    ''')
    conn.commit()
    return conn

def merge_temp_files(temp_files, out_fasta, out_tsv, use_sqlite=False, sqlite_db='hashes.db', verbose=False):
    """
    Merge gzipped TSV temp files and deduplicate:
     - if use_sqlite: insert/update into SQLite table (committing in batches)
     - else: aggregate into memory dict
    """
    if use_sqlite:
        conn = ensure_sqlite(sqlite_db)
        cur = conn.cursor()
        batch = 0
        for tf in temp_files:
            if not tf:
                continue
            with gzip.open(tf, 'rt', encoding='utf-8') as fh:
                reader = csv.DictReader(fh, delimiter='\t')
                for row in reader:
                    h = row['md5']
                    seq = row['seq']
                    ids = row['id']
                    species = row['species']
                    clazz = row['class']
                    location = row['location']
                    extra = row['extra']
                    header = row['original']
                    cur.execute('SELECT count, ids FROM hashes WHERE h=?', (h,))
                    r = cur.fetchone()
                    if r is None:
                        cur.execute('INSERT INTO hashes (h, seq, count, ids, species, class, location, extra, first_header) VALUES (?,?,?,?,?,?,?,?,?)',
                                    (h, seq, 1, ids, species, clazz, location, extra, header))
                    else:
                        cnt, existing_ids = r
                        new_ids = (existing_ids + ';' + ids) if existing_ids else ids
                        cur.execute('UPDATE hashes SET count=?, ids=? WHERE h=?', (cnt + 1, new_ids, h))
                    batch += 1
                    if batch >= 1000:
                        conn.commit()
                        batch = 0
        if batch > 0:
            conn.commit()

        # export
        cur.execute('SELECT h, seq, count, ids, species, class, location, extra, first_header FROM hashes')
        rows = cur.fetchall()
        with open(out_fasta, 'w', encoding='utf-8') as fo_fa, open(out_tsv, 'w', encoding='utf-8') as fo_tsv:
            fo_tsv.write('\t'.join(['hash','seq_length','count','ids','first_id','species','class','location','extra','first_header']) + '\n')
            for h, seq, count, ids, species, clazz, location, extra, first_header in rows:
                first_id = ids.split(';')[0] if ids else ''
                parts = [first_id, species, clazz, location]
                if extra:
                    parts.append(extra)
                new_header = ' '.join([p for p in parts if p])
                fo_fa.write(f'>{new_header}\n')
                fo_fa.write(seq + '\n')
                fo_tsv.write('\t'.join([h, str(len(seq)), str(count), ids or '', first_id, species, clazz, location, extra or '', first_header]) + '\n')
        conn.close()
    else:
        records = {}
        for tf in temp_files:
            if not tf:
                continue
            with gzip.open(tf, 'rt', encoding='utf-8') as fh:
                reader = csv.DictReader(fh, delimiter='\t')
                for row in reader:
                    h = row['md5']
                    if h in records:
                        records[h]['count'] += 1
                        records[h]['ids'].append(row['id'])
                    else:
                        records[h] = {
                            'seq': row['seq'],
                            'count': 1,
                            'ids': [row['id']],
                            'species': row['species'],
                            'class': row['class'],
                            'location': row['location'],
                            'extra': row['extra'],
                            'first_header': row['original']
                        }
        with open(out_fasta, 'w', encoding='utf-8') as fo_fa, open(out_tsv, 'w', encoding='utf-8') as fo_tsv:
            fo_tsv.write('\t'.join(['hash','seq_length','count','ids','first_id','species','class','location','extra','first_header']) + '\n')
            for h, rec in records.items():
                first_id = rec['ids'][0] if rec['ids'] else ''
                parts = [first_id, rec['species'], rec['class'], rec['location']]
                if rec['extra']:
                    parts.append(rec['extra'])
                new_header = ' '.join([p for p in parts if p])
                fo_fa.write(f'>{new_header}\n')
                fo_fa.write(rec['seq'] + '\n')
                fo_tsv.write('\t'.join([h, str(len(rec['seq'])), str(rec['count']), ';'.join(rec['ids']), first_id, rec['species'], rec['class'], rec['location'], rec['extra'] or '', rec['first_header']]) + '\n')

# ---------------- main ----------------

def main():
    p = argparse.ArgumentParser(description='Parallel COI-5P extraction + dedup from BOLD FASTA archives')
    p.add_argument('-i', '--input', nargs='+', required=True, help='input FASTA files or archives (.gz, .zip, .tar.gz/.tgz, plain)')
    p.add_argument('-o', '--output-fasta', default='deduped.fa', help='output deduplicated FASTA')
    p.add_argument('-t', '--output-tsv', default='deduped_meta.tsv', help='output metadata TSV')
    p.add_argument('--use-sqlite', action='store_true', help='use SQLite for dedup/aggregation (saves memory, slower)')
    p.add_argument('--sqlite-db', default='hashes.db', help='SQLite database path (used only if --use-sqlite)')
    p.add_argument('--test', action='store_true', help='test mode: only process first --test-n COI-5P hits per worker')
    p.add_argument('--test-n', type=int, default=1000, help='number of COI-5P records per worker in test mode (default 1000)')
    p.add_argument('--workers', type=int, default=max(1, multiprocessing.cpu_count() - 1), help='number of worker processes (default: CPU-1)')
    p.add_argument('--verbose', '-v', action='store_true', help='verbose logging')
    args = p.parse_args()

    # build tasks: for archives, each internal fasta/text member becomes a task; for plain files treat whole file as a task
    tasks = []
    for inf in args.input:
        lower = inf.lower()
        if lower.endswith('.zip'):
            with zipfile.ZipFile(inf) as z:
                for member in z.namelist():
                    if member.lower().endswith(('.fa', '.fasta', '.fas', '.txt')):
                        tasks.append((inf, member))
        elif lower.endswith('.tar') or lower.endswith('.tar.gz') or lower.endswith('.tgz'):
            with tarfile.open(inf, 'r:*') as t:
                for mem in t.getmembers():
                    if mem.isfile() and mem.name.lower().endswith(('.fa', '.fasta', '.fas', '.txt')):
                        tasks.append((inf, mem.name))
        else:
            # treat entire file as a single member task
            tasks.append((inf, os.path.basename(inf)))

    if args.verbose:
        print(f"Discovered {len(tasks)} member tasks; launching {args.workers} workers", file=sys.stderr)

    tmpdir = tempfile.mkdtemp(prefix='bold_coi_tmp_')
    if args.verbose:
        print(f"Temporary dir: {tmpdir}", file=sys.stderr)

    temp_files = []
    total_records = 0
    total_coi = 0
    total_written = 0

    # submit tasks
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futures = {ex.submit(worker_process, task, args.test, args.test_n, tmpdir, args.verbose): task for task in tasks}
        for fut in as_completed(futures):
            res = fut.result()
            total_records += res.get('total', 0)
            total_coi += res.get('coi', 0)
            total_written += res.get('written', 0)
            if res.get('tmpfile'):
                temp_files.append(res['tmpfile'])
            if args.verbose:
                print(f"Task done: coi={res.get('coi')} written={res.get('written')} tmpfile={res.get('tmpfile')}", file=sys.stderr)

    if args.verbose:
        print("Merging temp files and deduplicating...", file=sys.stderr)

    merge_temp_files(temp_files, args.output_fasta, args.output_tsv, use_sqlite=args.use_sqlite, sqlite_db=args.sqlite_db, verbose=args.verbose)

    # cleanup temp files
    try:
        shutil.rmtree(tmpdir)
    except Exception as e:
        if args.verbose:
            print(f"Failed to remove tmpdir {tmpdir}: {e}", file=sys.stderr)

    # print summary
    print(f"Total input records scanned (raw FASTA entries across tasks): {total_records}")
    print(f"COI-5P records encountered (across workers): {total_coi}")
    print(f"COI-5P rows written to temp files: {total_written}")
    print(f"Output FASTA: {os.path.abspath(args.output_fasta)}")
    print(f"Output TSV: {os.path.abspath(args.output_tsv)}")

if __name__ == '__main__':
    main()
