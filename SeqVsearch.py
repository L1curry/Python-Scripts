#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
species_db_pipeline_sorted.py

基于 SQLite 的物种分组 + vsearch 去冗余管道（含序列清理），输出按物种字母序排序的 FASTA 与 TSV。

主要特点：
 - 使用 SQLite 存储输入序列，支持 resume 与并行。
 - 在调用 vsearch 前自动 sanitize 序列（去掉 '-', '.', 空白等非法字符，仅保留 IUPAC 字母，U->T）。
 - parts 文件按物种分别生成，处理完成后在 DB 的 processed_species 表打标记。
 - **合并最终输出时按照物种名称字母序（不区分大小写）合并 parts 并重写 TSV，从而保证输出的顺序稳定、可复现。**

用法示例：
  python3 species_db_pipeline_sorted.py -i input.fasta -o prefix --workers 4 --threads-per-job 2 --id 0.98

作者：ChatGPT
日期：2025-09-21（sorted）
"""
from __future__ import annotations
import argparse
import os
import sys
import sqlite3
import time
import tempfile
import subprocess
import shutil
import re
from typing import List, Tuple, Dict, Optional
from concurrent.futures import ProcessPoolExecutor, as_completed

# ---------- 常量与工具函数 ----------
SQLITE_PRAGMAS = [
    ("journal_mode", "WAL"),
    ("synchronous", "NORMAL"),
    ("temp_store", "MEMORY")
]

def now_ts() -> str:
    return time.strftime("%Y-%m-%d %H:%M:%S")

def safe_species_name(s: str, maxlen: int = 200) -> str:
    s2 = re.sub(r"[^\w\-\.]", "_", s)
    return s2[:maxlen] if len(s2) > maxlen else s2

# ---------- sanitize 函数 ----------
IUPAC_ALLOWED = set(list("ACGTURYSWKMBDHVN"))
def clean_seq(seq: str) -> str:
    if seq is None:
        return ""
    s = seq.upper().replace("U", "T")
    s = re.sub(r"[\-\.\s\?]+", "", s)
    s = "".join([c for c in s if c in IUPAC_ALLOWED])
    return s

# ---------- FASTA helpers ----------
def fasta_reader(fp):
    raw_header = None
    seq_lines = []
    for line in fp:
        line = line.rstrip("\n")
        if not line:
            continue
        if line.startswith(">"):
            if raw_header is not None:
                yield raw_header, ''.join(seq_lines)
            raw_header = line[1:]
            seq_lines = []
        else:
            seq_lines.append(line.strip())
    if raw_header is not None:
        yield raw_header, ''.join(seq_lines)

def write_fasta_to_path(path: str, records: List[Tuple[str,str]], wrap: int = 70, sanitize: bool = True):
    with open(path, 'w', encoding='utf-8') as fh:
        for header, seq in records:
            s = clean_seq(seq) if sanitize else seq
            fh.write(">" + header + "\n")
            for i in range(0, len(s), wrap):
                fh.write(s[i:i+wrap] + "\n")

def count_fasta_seqs(fpath):
    c = 0
    try:
        with open(fpath, 'r', encoding='utf-8') as fh:
            for line in fh:
                if line and line.startswith('>'):
                    c += 1
    except Exception:
        c = -1
    return c

# ---------- vsearch / internal dedup ----------
def call_vsearch_cluster(input_fasta: str, centroids_out: str, vsearch_path: str, id_val: float, threads: int):
    id_str = str(id_val)
    cmd = [
        vsearch_path,
        "--cluster_fast", input_fasta,
        "--id", id_str,
        "--centroids", centroids_out,
        "--threads", str(int(threads))
    ]
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    combined = ""
    if proc.stdout:
        combined += "STDOUT:\n" + proc.stdout + "\n"
    if proc.stderr:
        combined += "STDERR:\n" + proc.stderr + "\n"
    return proc.returncode, combined, cmd

def internal_dedup(records: List[Tuple[str,str]]) -> List[Tuple[str,str]]:
    seen = set()
    kept = []
    for hdr, seq in records:
        s = clean_seq(seq)
        if s not in seen:
            seen.add(s)
            kept.append((hdr, seq))
    return kept

# ---------- SQLite DB 操作 ----------
def init_db(db_path: str):
    need_init = not os.path.exists(db_path)
    conn = sqlite3.connect(db_path, timeout=60)
    cur = conn.cursor()
    for k, v in SQLITE_PRAGMAS:
        try:
            cur.execute(f"PRAGMA {k}={v};")
        except Exception:
            pass
    if need_init:
        cur.executescript("""
        CREATE TABLE sequences (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            species TEXT NOT NULL,
            header TEXT NOT NULL,
            seq TEXT NOT NULL
        );
        CREATE INDEX idx_species ON sequences(species);
        CREATE TABLE processed_species (
            species TEXT PRIMARY KEY,
            orig_count INTEGER,
            kept_count INTEGER,
            part_path TEXT,
            processed_time TEXT
        );
        """)
        conn.commit()
    return conn

def db_count_sequences(conn) -> int:
    cur = conn.cursor()
    cur.execute("SELECT count(1) FROM sequences;")
    return cur.fetchone()[0]

def bulk_insert_sequences(conn, input_fasta: str, species_extractor):
    cur = conn.cursor()
    batch = []
    batch_size = 1000
    total = 0
    with open(input_fasta, 'r', encoding='utf-8') as fh:
        for header, seq in fasta_reader(fh):
            species = species_extractor(header)
            batch.append((species, header, seq))
            if len(batch) >= batch_size:
                cur.executemany("INSERT INTO sequences (species, header, seq) VALUES (?, ?, ?);", batch)
                conn.commit()
                total += len(batch)
                batch = []
        if batch:
            cur.executemany("INSERT INTO sequences (species, header, seq) VALUES (?, ?, ?);", batch)
            conn.commit()
            total += len(batch)
    return total

def get_species_list(conn) -> List[Tuple[str,int]]:
    cur = conn.cursor()
    cur.execute("SELECT species, COUNT(1) as cnt FROM sequences GROUP BY species ORDER BY species COLLATE NOCASE;")
    return cur.fetchall()

def mark_species_processed(conn, species: str, orig_count: int, kept_count: int, part_path: str):
    cur = conn.cursor()
    cur.execute("INSERT OR REPLACE INTO processed_species (species, orig_count, kept_count, part_path, processed_time) VALUES (?, ?, ?, ?, ?);",
                (species, orig_count, kept_count, part_path, now_ts()))
    conn.commit()

def get_processed_species_map(conn) -> Dict[str, Tuple[int,int,str]]:
    cur = conn.cursor()
    cur.execute("SELECT species, orig_count, kept_count, part_path FROM processed_species;")
    res = {}
    for sp, orig, kept, path in cur.fetchall():
        res[sp] = (orig, kept, path)
    return res

# ---------- per-species worker ----------
def process_species_worker(args_tuple) -> Tuple[str, int, int, str, str]:
    db_path, species, parts_dir, vsearch_path, id_val, threads_per_job, tmp_dir, min_to_cluster = args_tuple
    conn = sqlite3.connect(db_path, timeout=60)
    cur = conn.cursor()
    cur.execute("PRAGMA temp_store = MEMORY;")
    cur.execute("SELECT id, header, seq FROM sequences WHERE species = ? ORDER BY id;", (species,))
    rows = cur.fetchall()
    orig_count = len(rows)
    note = ""
    kept_count = 0
    part_safe = safe_species_name(species)
    part_path = os.path.join(parts_dir, f"{part_safe}.fasta")
    tmp_in = None
    tmp_centroid = None
    try:
        if orig_count == 0:
            with open(part_path, 'w', encoding='utf-8') as fh:
                pass
            return (species, 0, 0, part_path, "no_records")

        if orig_count < min_to_cluster:
            records = [(hdr, seq) for _, hdr, seq in rows]
            kept = internal_dedup(records)
            write_fasta_to_path(part_path, kept, sanitize=True)
            kept_count = len(kept)
            note = f"skipped_vsearch_min_to_cluster({min_to_cluster});internal_dedup"
            return (species, orig_count, kept_count, part_path, note)

        if orig_count == 1:
            _, header, seq = rows[0]
            write_fasta_to_path(part_path, [(header, seq)], sanitize=True)
            kept_count = 1
            note = "single_written"
            return (species, orig_count, kept_count, part_path, note)

        tmp_in_f = tempfile.NamedTemporaryFile(delete=False, dir=tmp_dir, suffix=".fasta", prefix="v_in_")
        tmp_cent_f = tempfile.NamedTemporaryFile(delete=False, dir=tmp_dir, suffix=".fasta", prefix="v_cent_")
        tmp_in = tmp_in_f.name
        tmp_centroid = tmp_cent_f.name
        tmp_in_f.close(); tmp_cent_f.close()

        id_map = {}
        with open(tmp_in, 'w', encoding='utf-8') as fh:
            for idx, (rid, header, seq) in enumerate(rows, start=1):
                sid = f"SID{idx:06d}"
                id_map[sid] = (header, seq)
                cleaned = clean_seq(seq)
                fh.write(">" + sid + "\n")
                for i in range(0, len(cleaned), 70):
                    fh.write(cleaned[i:i+70] + "\n")

        try:
            rc, combined_out, cmd = call_vsearch_cluster(tmp_in, tmp_centroid, vsearch_path, id_val, threads_per_job)
            note = f"vsearch_cmd={' '.join(cmd)}; rc={rc}"
            in_count = count_fasta_seqs(tmp_in)
            if rc == 0 and os.path.exists(tmp_centroid):
                cent_count = count_fasta_seqs(tmp_centroid)
                note += f"; input_count={in_count}; centroids_count={cent_count}"
            else:
                note += f"; input_count={in_count}; centroids_missing_or_rc_nonzero; snippet={repr(combined_out[:1000])}"

            if rc != 0:
                kept = internal_dedup([(hdr, seq) for _, hdr, seq in rows])
                write_fasta_to_path(part_path, kept, sanitize=True)
                kept_count = len(kept)
                note += "; fallback_internal"
            else:
                kept_sids = []
                with open(tmp_centroid, 'r', encoding='utf-8') as cf:
                    for h, s in fasta_reader(cf):
                        kept_sids.append(h.split(";", 1)[0])
                kept_records = []
                for sid in kept_sids:
                    if sid in id_map:
                        hdr, seq = id_map[sid]
                        kept_records.append((hdr, seq))
                write_fasta_to_path(part_path, kept_records, sanitize=True)
                kept_count = len(kept_records)
        except FileNotFoundError:
            kept = internal_dedup([(hdr, seq) for _, hdr, seq in rows])
            write_fasta_to_path(part_path, kept, sanitize=True)
            kept_count = len(kept)
            note = "vsearch_not_found;internal_dedup"
        except Exception as e:
            kept = internal_dedup([(hdr, seq) for _, hdr, seq in rows])
            write_fasta_to_path(part_path, kept, sanitize=True)
            kept_count = len(kept)
            note = f"vsearch_error_fallback:{e}; snippet={repr(combined_out[:1000]) if 'combined_out' in locals() else 'no_output'}"
        return (species, orig_count, kept_count, part_path, note)
    finally:
        for p in (tmp_in, tmp_centroid):
            try:
                if p and os.path.exists(p):
                    os.remove(p)
            except Exception:
                pass
        try:
            conn.close()
        except Exception:
            pass

# ---------- 主流程 ----------
def main():
    p = argparse.ArgumentParser(description="SQLite-based species clustering pipeline (sorted output).",
                                formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("-i", "--input", required=True, help="输入 fasta 文件")
    p.add_argument("-o", "--out-prefix", required=True, help="输出前缀")
    p.add_argument("--vsearch", default="vsearch", help="vsearch 可执行路径")
    p.add_argument("--id", type=float, default=1.0, help="vsearch 聚类相似度阈值")
    p.add_argument("--workers", type=int, default=1, help="并行 worker 数")
    p.add_argument("--threads-per-job", type=int, default=1, help="每个 vsearch 进程使用线程数")
    p.add_argument("--tmp-dir", default=None, help="临时目录")
    p.add_argument("--resume", action="store_true", help="从已有 db/tsv/parts 恢复")
    p.add_argument("--min-to-cluster", type=int, default=2, help="触发聚类的最小序列数")
    p.add_argument("--version", action="version", version="species_db_pipeline_sorted_v1.0")
    args = p.parse_args()

    input_fa = args.input
    prefix = args.out_prefix
    db_path = prefix + ".db"
    parts_dir = prefix + ".parts"
    out_tsv = prefix + ".tsv"
    out_fa = prefix + ".fasta"
    out_log = prefix + ".log"
    tmp_dir = args.tmp_dir if args.tmp_dir else None
    vsearch_path = args.vsearch
    id_val = args.id
    workers = max(1, int(args.workers))
    threads_per_job = max(1, int(args.threads_per_job))
    min_to_cluster = max(1, int(args.min_to_cluster))

    if not os.path.exists(input_fa):
        print(f"[ERROR] 输入文件不存在: {input_fa}", file=sys.stderr)
        sys.exit(2)
    os.makedirs(parts_dir, exist_ok=True)

    conn = init_db(db_path)

    seq_count = db_count_sequences(conn)
    if seq_count == 0:
        print(f"[{now_ts()}] DB {db_path} 中无序列，开始导入 {input_fa} ...")
        def extractor(header: str) -> str:
            if "|" in header:
                return header.split("|",1)[0].strip()
            parts = header.strip().split()
            if len(parts) >= 2:
                return " ".join(parts[:2])
            return header.strip()
        inserted = bulk_insert_sequences(conn, input_fa, extractor)
        print(f"[{now_ts()}] 已向 DB 插入 {inserted} 条序列。")
    else:
        print(f"[{now_ts()}] DB {db_path} 已存在 {seq_count} 条序列。")

    processed_from_db = set()
    try:
        processed_from_db = set(get_processed_species_map(conn).keys())
    except Exception:
        processed_from_db = set()

    processed_from_tsv = set()
    if args.resume and os.path.exists(out_tsv):
        try:
            with open(out_tsv, 'r', encoding='utf-8') as f:
                for line in f:
                    line = line.strip()
                    if not line:
                        continue
                    if line.lower().startswith("species\t"):
                        continue
                    sp = line.split("\t", 1)[0].strip()
                    if sp:
                        processed_from_tsv.add(sp)
            print(f"[{now_ts()}] resume: 从已有 {out_tsv} 读取到 {len(processed_from_tsv)} 个已处理物种（tsv）。")
        except Exception as e:
            print(f"[{now_ts()}] WARN: 无法读取 {out_tsv} 来恢复: {e}")

    processed_species = processed_from_db | processed_from_tsv
    if processed_species:
        print(f"[{now_ts()}] 已知已处理物种总计: {len(processed_species)}（DB+TSV 合并）")

    species_list = get_species_list(conn)
    total_species = len(species_list)
    print(f"[{now_ts()}] 物种总数: {total_species}")

    to_process = []
    for sp, cnt in species_list:
        if sp in processed_species:
            continue
        to_process.append((sp, cnt))
    remaining = len(to_process)
    print(f"[{now_ts()}] 需处理物种数（跳过已处理）: {remaining}")

    tsv_mode = 'a' if (args.resume and os.path.exists(out_tsv)) else 'w'
    tsv_fh = open(out_tsv, tsv_mode, encoding='utf-8')
    if tsv_mode == 'w':
        tsv_fh.write("species\toriginal_count\tkept_count\n")
        tsv_fh.flush()

    start_time = time.time()
    log_lines = []

    tasks = [(db_path, sp, parts_dir, vsearch_path, id_val, threads_per_job, tmp_dir, min_to_cluster) for sp, _ in to_process]

    if workers == 1:
        for idx, t in enumerate(tasks, start=1):
            sp = t[1]
            print(f"[{now_ts()}] ({idx}/{remaining}) 处理物种: {sp}")
            res = process_species_worker(t)
            species, orig_c, kept_c, part_path, note = res
            # 仍然实时写入 TSV/DB 标记以保持 resume 原则
            tsv_fh.write(f"{species}\t{orig_c}\t{kept_c}\n"); tsv_fh.flush()
            mark_species_processed(conn, species, orig_c, kept_c, part_path)
            log_lines.append(f"[{now_ts()}] DONE {species}: orig={orig_c} kept={kept_c} note={note}\n")
    else:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            future_to_task = {ex.submit(process_species_worker, t): t for t in tasks}
            completed = 0
            for fut in as_completed(future_to_task):
                t = future_to_task[fut]
                sp = t[1]
                try:
                    species, orig_c, kept_c, part_path, note = fut.result()
                except Exception as e:
                    log_lines.append(f"[{now_ts()}] ERROR processing {sp}: {e}\n")
                    continue
                tsv_fh.write(f"{species}\t{orig_c}\t{kept_c}\n"); tsv_fh.flush()
                mark_species_processed(conn, species, orig_c, kept_c, part_path)
                log_lines.append(f"[{now_ts()}] DONE {species}: orig={orig_c} kept={kept_c} note={note}\n")
                completed += 1
                print(f"[{now_ts()}] 完成 {completed}/{remaining}: {species} (kept {kept_c})")

    tsv_fh.close()

    # ---------- 重写 TSV（按字母序）并按字母序合并 parts ----------
    # 读取 processed_species map 并按字母序排序
    processed_map = get_processed_species_map(conn)
    processed_names_sorted = sorted(processed_map.keys(), key=lambda s: s.lower())

    # 重写 TSV（原子替换）
    tmp_tsv = tempfile.NamedTemporaryFile(delete=False, prefix="tsv_sorted_", suffix=".tsv", dir=(tmp_dir or "."))
    tmp_tsv_name = tmp_tsv.name
    tmp_tsv.close()
    try:
        with open(tmp_tsv_name, 'w', encoding='utf-8') as tf:
            tf.write("species\toriginal_count\tkept_count\n")
            for sp in processed_names_sorted:
                orig, kept, part_path = processed_map[sp]
                tf.write(f"{sp}\t{orig}\t{kept}\n")
        # 原子替换 out_tsv
        os.replace(tmp_tsv_name, out_tsv)
        print(f"[{now_ts()}] 已重写并排序 TSV: {out_tsv}")
    except Exception as e:
        print(f"[{now_ts()}] ERROR writing sorted TSV: {e}", file=sys.stderr)
        if os.path.exists(tmp_tsv_name):
            try:
                os.remove(tmp_tsv_name)
            except Exception:
                pass

    # 合并 parts（按 processed_names_sorted 顺序）
    print(f"[{now_ts()}] 合并 parts 到最终 fasta: {out_fa}（按物种字母序）")
    tmp_merge = tempfile.NamedTemporaryFile(delete=False, dir=(tmp_dir or "."), prefix="merge_", suffix=".fasta")
    tmp_merge_name = tmp_merge.name
    tmp_merge.close()
    try:
        with open(tmp_merge_name, 'w', encoding='utf-8') as outfh:
            for sp in processed_names_sorted:
                _, _, part_path = processed_map[sp]
                if part_path and os.path.exists(part_path):
                    with open(part_path, 'r', encoding='utf-8') as pf:
                        shutil.copyfileobj(pf, outfh)
                else:
                    # 若 part 缺失，记录 log 并跳过
                    log_lines.append(f"[{now_ts()}] WARN: missing part for {sp} at {part_path}\n")
        os.replace(tmp_merge_name, out_fa)
        print(f"[{now_ts()}] 已生成 {out_fa}")
    except Exception as e:
        print(f"[{now_ts()}] ERROR merging parts: {e}", file=sys.stderr)
        if os.path.exists(tmp_merge_name):
            try:
                os.remove(tmp_merge_name)
            except Exception:
                pass

    elapsed = time.time() - start_time
    try:
        with open(out_log, 'w', encoding='utf-8') as lf:
            lf.write(f"Run time: {now_ts()}\n")
            lf.write(f"Input: {input_fa}\nDB: {db_path}\nParts dir: {parts_dir}\nOutput fasta: {out_fa}\nOutput tsv: {out_tsv}\n")
            lf.write(f"vsearch: {vsearch_path}\nworkers: {workers}\nthreads_per_job: {threads_per_job}\nid: {id_val}\nmin_to_cluster: {min_to_cluster}\n")
            lf.write(f"Total species: {total_species}\nProcessed this run (new): {len(to_process)}\nElapsed seconds: {elapsed:.2f}\n\n")
            lf.write("Detail log lines:\n")
            for L in log_lines:
                lf.write(L)
    except Exception as e:
        print(f"[{now_ts()}] WARN: 无法写 log 文件 {out_log}: {e}", file=sys.stderr)

    conn.close()
    print(f"[{now_ts()}] 全部完成。输出：{out_fa}, {out_tsv}, db: {db_path}, parts_dir: {parts_dir}, log: {out_log}")

if __name__ == "__main__":
    main()
