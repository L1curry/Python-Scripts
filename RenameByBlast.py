#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
rename_by_blast_with_check.py

基于之前脚本的改进版：
 - 支持命令行参数名/文件名 tab 完成（使用 argcomplete，需在 shell 中激活）
 - 新增 --check 功能：生成一个 Excel（或 CSV 作为后备），包含原始三列、new_title、protein（若为失败序列则写入翻译后的蛋白序列，包含终止子）
 - 其余功能保持不变（身份阈值、覆盖度、lineage 限定、翻译检查、写出 fasta/log 等）

依赖：建议安装 biopython, pandas, openpyxl, argcomplete
  pip install biopython pandas openpyxl argcomplete

使用示例：
  python rename_by_blast_with_check.py -f seqs.fasta -b blast_lineage.txt -o myresults --include_extra_info --check

激活 tab 补全（bash）示例（需执行一次）：
  # 安装 argcomplete 后：
  eval "$(register-python-argcomplete rename_by_blast_with_check.py)"
  # 或全局注册（需管理员权限/根据系统）
  activate-global-python-argcomplete --dest=- | sudo tee /etc/bash_completion.d/python-argcomplete

Author: ChatGPT
Date: 2025-09
"""

import sys
import os
import argparse
import math
from collections import defaultdict, Counter

# optional dependencies
try:
    import argcomplete
    ARGCOMPLETE_AVAILABLE = True
except Exception:
    ARGCOMPLETE_AVAILABLE = False

try:
    from Bio.Seq import Seq
    from Bio import SeqIO
    BIOPYTHON_AVAILABLE = True
except Exception:
    BIOPYTHON_AVAILABLE = False

try:
    import pandas as pd
    PANDAS_AVAILABLE = True
except Exception:
    PANDAS_AVAILABLE = False

# ---------- FASTA 解析（不依赖 Biopython） ----------
def parse_fasta_to_dict(fasta_path):
    seqs = {}
    if not os.path.exists(fasta_path):
        raise FileNotFoundError(f"fasta 文件不存在: {fasta_path}")
    with open(fasta_path, 'r', encoding='utf-8') as fh:
        header = None
        seq_lines = []
        for line in fh:
            line = line.rstrip('\n\r')
            if not line:
                continue
            if line.startswith('>'):
                if header is not None:
                    seq = ''.join(seq_lines).replace(' ', '').replace('\r','').replace('\n','')
                    id_token = header.split()[0]
                    seqs[id_token] = (header, seq)
                header = line[1:].strip()
                seq_lines = []
            else:
                seq_lines.append(line.strip())
        if header is not None:
            seq = ''.join(seq_lines).replace(' ', '').replace('\r','').replace('\n','')
            id_token = header.split()[0]
            seqs[id_token] = (header, seq)
    return seqs

# ---------- 辅助：反向互补 ----------
def rev_comp(seq):
    comp = {'A':'T','T':'A','G':'C','C':'G','a':'t','t':'a','g':'c','c':'g','N':'N','n':'n'}
    return ''.join(comp.get(b, 'N') for b in reversed(seq))

# ---------- 翻译与内部终止子检查（改进：即使失败也返回最佳翻译） ----------
def simple_translate(seq, table=5):
    """
    当 Biopython 不可用时使用的简单翻译：
    - 仅识别常规三种终止子 TAA/TAG/TGA 为 '*'
    - 返回蛋白串（包含 '*'）
    注意：线粒体密码子表在某些位点的翻译不同，建议安装 Biopython 以保证准确性。
    """
    seq = seq.upper()
    prot = []
    for i in range(0, len(seq) - 2, 3):
        codon = seq[i:i+3]
        if len(codon) < 3:
            break
        if codon in ('TAA','TAG','TGA'):
            prot.append('*')
        else:
            # 用 X 占位（不做特异性转换）
            prot.append('X')
    return ''.join(prot)


def has_internal_stop_with_best_protein(seq, table=5):
    """
    检查所有 6 个翻译框（正向/反向，各 3 个移码）
    返回 (passed_bool, best_info)
    best_info 是 dict，包含：strand/frame, protein, internal_stops_count
    - 如果有任一 frame 没有内部停（可有末端停），则 passed=True
    - 无论是否通过，best_info 都会包含内部停最少的 frame 的翻译结果，方便写入 Excel
    """
    seq = seq.replace(' ', '').replace('\n','').replace('\r','')
    if len(seq) < 3:
        return (False, None)
    frames = []
    for f in (0,1,2):
        frames.append(('forward', f, seq[f:]))
    rc = rev_comp(seq)
    for f in (0,1,2):
        frames.append(('reverse', f, rc[f:]))

    best = None
    for strand, frame, s in frames:
        protein = None
        if BIOPYTHON_AVAILABLE:
            try:
                protein = str(Seq(s).translate(table=table, to_stop=False))
            except Exception:
                protein = simple_translate(s, table=table)
        else:
            protein = simple_translate(s, table=table)
        # count internal stops (exclude last aa)
        internal_stops = protein[:-1].count('*') if len(protein) >= 1 else 0
        # determine if this frame "passed" (no internal stops)
        passed_frame = ('*' not in protein[:-1])
        info = {'strand':strand, 'frame':frame, 'protein':protein, 'internal_stops':internal_stops, 'passed_frame':passed_frame}
        if best is None or info['internal_stops'] < best['internal_stops']:
            best = info
        # if any passed, return immediately as passed with this info
        if passed_frame:
            return (True, info)
    # no passed frames
    return (False, best)

# ---------- 解析 blast_lineage 文件 ----------
def parse_blast_line(line):
    line = line.strip()
    if not line:
        return None
    parts = line.split()
    if len(parts) < 3:
        parts = line.split('\t')
        if len(parts) < 3:
            raise ValueError(f"无法解析行（列数太少）: {line}")
    orig = parts[0].strip()
    lineage = parts[-1].strip()
    blast_mid = ' '.join(parts[1:-1]).strip()
    try:
        species_part, identity_str, cov_str = blast_mid.rsplit('/', 2)
    except Exception:
        segs = blast_mid.split('/')
        if len(segs) >= 3:
            species_part = '/'.join(segs[:-2])
            identity_str = segs[-2]
            cov_str = segs[-1]
        else:
            raise ValueError(f"无法解析 blast 字段: {blast_mid}")
    species_part = species_part.strip()
    try:
        identity = float(identity_str)
    except:
        identity = float(identity_str.replace('%',''))
    try:
        coverage = int(round(float(cov_str)))
    except:
        cov_num = ''.join([c for c in cov_str if c.isdigit()])
        coverage = int(cov_num) if cov_num else 0
    return orig, species_part, identity, coverage, lineage

# ---------- 命名规则核心函数 ----------
def decide_name(species_str, identity, coverage, lineage_str,
                thr_high=98.0, thr_mid=95.0, thr_low=85.0,
                cov_min=500, cov_max=700, tentative_tag='[tentative]'):
    lineage_parts = [p.strip() for p in lineage_str.split(';') if p.strip()]
    order_name = lineage_parts[1] if len(lineage_parts) >= 2 else None
    family_name = lineage_parts[-1] if lineage_parts else None
    if order_name and order_name.lower() in species_str.lower():
        return (f"{order_name} sp.", f"species contains order '{order_name}' -> use order")
    genus = species_str.split()[0] if species_str else ''
    if identity >= thr_high:
        return (species_str, f"identity >= {thr_high}% -> use species")
    elif identity >= thr_mid:
        return (f"{genus} sp.", f"{thr_mid}% <= identity < {thr_high}% -> genus sp.")
    elif identity >= thr_low:
        return (f"{genus} sp. {tentative_tag}", f"{thr_low}% <= identity < {thr_mid}% -> genus sp. tentative")
    else:
        if family_name:
            return (f"{family_name} sp.", f"identity < {thr_low}% -> use family '{family_name}'")
        else:
            return (f"{genus} sp.", f"identity < {thr_low}% but no family -> use genus sp.")

# ---------- 主流程 ----------
def main():
    parser = argparse.ArgumentParser(description="根据 blast 结果与 lineage 修改 fasta 序列 title，并支持检查表输出（Excel）。")
    parser.add_argument('-f', '--fasta', required=True, help='输入 fasta 文件（序列标题中包含 ID）')
    parser.add_argument('-b', '--blastfile', required=True, help='三列文本文件：origID  blastResult  Lineage（无表头）')
    parser.add_argument('-o', '--out_prefix', default='out', help='输出前缀（生成 {prefix}.renamed.fasta 和 {prefix}.log）')
    parser.add_argument('--thr_high', type=float, default=98.0, help='身份相似度高阈值（>= 使用 species），默认 98.0')
    parser.add_argument('--thr_mid', type=float, default=95.0, help='身份相似度中阈值（>= 使用 genus sp.），默认 95.0')
    parser.add_argument('--thr_low', type=float, default=85.0, help='身份相似度低阈值（>= 使用 genus sp. tentative），默认 85.0')
    parser.add_argument('--cov_min', type=int, default=500, help='覆盖度最小阈值，默认 500')
    parser.add_argument('--cov_max', type=int, default=700, help='覆盖度最大阈值，默认 700')
    parser.add_argument('--lineage1', default='', help='限制 lineage 第1项（例如 Insecta），可用 ; 分隔多个，默认不限制')
    parser.add_argument('--lineage2', default='', help='限制 lineage 第2项（例如 Coleoptera），可用 ; 分隔多个，默认不限制')
    parser.add_argument('--lineage3', default='', help='限制 lineage 第3项（例如 Staphylinidae），可用 ; 分隔多个，默认不限制')
    parser.add_argument('--no-translate', dest='translate', action='store_false', help='关闭翻译检查（默认开启）')
    parser.add_argument('--codon_table', type=int, default=5, help='密码子表编号（NCBI 表编号），默认 5（Invertebrate Mitochondrial）')
    parser.add_argument('--tentative_tag', default='[tentative]', help='用于低相似度时的暂定属标志文本，默认 "[tentative]"')
    parser.add_argument('--include_extra_info', action='store_true', help='在 fasta header 中包含 origID/identity/coverage/lineage 等额外信息')
    parser.add_argument('--force_overwrite', action='store_true', help='覆盖已存在输出文件（否则若存在会报错）')
    parser.add_argument('--check', action='store_true', help='开启检查并生成 Excel（包含原始 3 列 + new_title + protein（若失败则写入翻译蛋白））')

    if ARGCOMPLETE_AVAILABLE:
        argcomplete.autocomplete(parser)

    args = parser.parse_args()

    out_fasta = f"{args.out_prefix}.renamed.fasta"
    out_log = f"{args.out_prefix}.log"
    out_excel = f"{args.out_prefix}.check.xlsx"
    if (not args.force_overwrite) and (os.path.exists(out_fasta) or os.path.exists(out_log) or (args.check and os.path.exists(out_excel))):
        print(f"输出文件已存在。若要覆盖请使用 --force_overwrite", file=sys.stderr)
        sys.exit(1)

    def parse_allow(s):
        return set([t.strip().lower() for t in s.split(';') if t.strip()]) if s else None
    allowed1 = parse_allow(args.lineage1)
    allowed2 = parse_allow(args.lineage2)
    allowed3 = parse_allow(args.lineage3)

    print("开始解析 fasta 文件 ...")
    fasta_dict = parse_fasta_to_dict(args.fasta)
    print(f"Loaded {len(fasta_dict)} sequences from fasta.")

    stats = {
        'total_lines_in_blastfile': 0,
        'matched': 0,
        'not_found': 0,
        'skipped_lineage_mismatch': 0,
        'translation_failed': 0,
        'coverage_out_of_range': 0,
        'naming_counts': Counter(),
    }
    problems = {
        'not_found_ids': [],
        'translation_issues': [],
        'coverage_issues': [],
        'lineage_mismatch_ids': [],
        'parse_errors': []
    }

    out_records = []
    excel_rows = []  # store rows for check file

    print("开始读取 blast/lineage 文件并处理 ...")
    with open(args.blastfile, 'r', encoding='utf-8') as bf:
        for idx, raw in enumerate(bf, start=1):
            line = raw.rstrip('\n')
            if not line:
                continue
            stats['total_lines_in_blastfile'] += 1
            try:
                orig, species_part, identity, coverage, lineage = parse_blast_line(line)
            except Exception as e:
                stats['parse_errors'] = stats.get('parse_errors', 0) + 1
                problems['parse_errors'].append((idx, line, str(e)))
                print(f"[WARN] 行 {idx} 解析错误: {e}")
                # for excel keep a row with parse error
                if args.check:
                    excel_rows.append({'origID':None, 'blastResult':None, 'Lineage':None, 'new_title':None, 'protein':f'PARSE_ERROR: {e}'})
                continue

            lineage_parts = [p.strip() for p in lineage.split(';') if p.strip()]
            l1 = lineage_parts[0].lower() if len(lineage_parts) >=1 else ''
            l2 = lineage_parts[1].lower() if len(lineage_parts) >=2 else ''
            l3 = lineage_parts[2].lower() if len(lineage_parts) >=3 else ''
            if allowed1 and l1 not in allowed1:
                stats['skipped_lineage_mismatch'] += 1
                problems['lineage_mismatch_ids'].append((orig, lineage))
                if args.check:
                    excel_rows.append({'origID':orig, 'blastResult':f"{species_part}/{identity}/{coverage}", 'Lineage':lineage, 'new_title':None, 'protein':'LINEAGE_MISMATCH'})
                continue
            if allowed2 and l2 not in allowed2:
                stats['skipped_lineage_mismatch'] += 1
                problems['lineage_mismatch_ids'].append((orig, lineage))
                if args.check:
                    excel_rows.append({'origID':orig, 'blastResult':f"{species_part}/{identity}/{coverage}", 'Lineage':lineage, 'new_title':None, 'protein':'LINEAGE_MISMATCH'})
                continue
            if allowed3 and l3 not in allowed3:
                stats['skipped_lineage_mismatch'] += 1
                problems['lineage_mismatch_ids'].append((orig, lineage))
                if args.check:
                    excel_rows.append({'origID':orig, 'blastResult':f"{species_part}/{identity}/{coverage}", 'Lineage':lineage, 'new_title':None, 'protein':'LINEAGE_MISMATCH'})
                continue

            if orig not in fasta_dict:
                stats['not_found'] += 1
                problems['not_found_ids'].append(orig)
                print(f"[WARN] orig ID 未在 fasta 中找到: {orig}")
                if args.check:
                    excel_rows.append({'origID':orig, 'blastResult':f"{species_part}/{identity}/{coverage}", 'Lineage':lineage, 'new_title':None, 'protein':'NOT_FOUND_IN_FASTA'})
                continue

            stats['matched'] += 1
            header_orig, seq = fasta_dict[orig]

            cov_ok = True
            if coverage < args.cov_min or coverage > args.cov_max:
                cov_ok = False
                stats['coverage_out_of_range'] += 1
                problems['coverage_issues'].append((orig, coverage))
                print(f"[INFO] {orig}: coverage {coverage} 超出设定范围 [{args.cov_min}, {args.cov_max}]")

            translation_ok = True
            translation_info = None
            if args.translate:
                passed, info = has_internal_stop_with_best_protein(seq, table=args.codon_table)
                if not passed:
                    translation_ok = False
                    stats['translation_failed'] += 1
                    problems['translation_issues'].append((orig, 'internal_stop_or_no_frame'))
                    print(f"[WARN] 翻译检查未通过 (内部终止子或所有框均有 *): {orig}")
                translation_info = info

            new_name, reason = decide_name(species_part, identity, coverage, lineage,
                                           thr_high=args.thr_high, thr_mid=args.thr_mid, thr_low=args.thr_low,
                                           cov_min=args.cov_min, cov_max=args.cov_max,
                                           tentative_tag=args.tentative_tag)
            stats['naming_counts'][reason] += 1

            if args.include_extra_info:
                new_header = f"{new_name} | origID={orig} | identity={identity:.3f} | coverage={coverage} | lineage={lineage}"
            else:
                new_header = new_name

            tags = []
            if not cov_ok:
                tags.append('COV_OUT_OF_RANGE')
            if args.translate and (not translation_ok):
                tags.append('TRANSLATION_ISSUE')
            if tags:
                new_header = new_header + " | " + ";".join(tags)

            out_records.append((new_header, seq))

            # Excel row
            prot_to_write = ''
            if args.check:
                # If translation failed, write the best protein (包含终止子)
                if args.translate and translation_info is not None and (not translation_ok):
                    prot_to_write = translation_info.get('protein', '')
                excel_rows.append({'origID':orig, 'blastResult':f"{species_part}/{identity}/{coverage}", 'Lineage':lineage, 'new_title':new_header, 'protein':prot_to_write})

    print(f"写出结果 fasta 到: {out_fasta} ({len(out_records)} records)")
    with open(out_fasta, 'w', encoding='utf-8') as outfh:
        for header, seq in out_records:
            outfh.write(f">{header}\n")
            for i in range(0, len(seq), 60):
                outfh.write(seq[i:i+60] + "\n")

    print(f"写出日志文件到: {out_log}")
    with open(out_log, 'w', encoding='utf-8') as logfh:
        logfh.write("rename_by_blast_with_check.py log\n")
        logfh.write(f"Input fasta: {args.fasta}\n")
        logfh.write(f"Input blast/lineage file: {args.blastfile}\n")
        logfh.write(f"Output fasta: {out_fasta}\n")
        logfh.write(f"Check file (if enabled): {out_excel if args.check else 'N/A'}\n")
        logfh.write("\n=== parameters ===\n")
        for k, v in vars(args).items():
            logfh.write(f"{k}: {v}\n")
        logfh.write("\n=== statistics ===\n")
        for k, v in stats.items():
            logfh.write(f"{k}: {v}\n")
        logfh.write("\n=== naming counts (reasons) ===\n")
        for reason, c in stats['naming_counts'].items():
            logfh.write(f"{reason}: {c}\n")
        logfh.write("\n=== problems detail ===\n")
        logfh.write(f"not_found ({len(problems['not_found_ids'])}):\n")
        for pid in problems['not_found_ids']:
            logfh.write(f"  {pid}\n")
        logfh.write(f"\ntranslation_issues ({len(problems['translation_issues'])}):\n")
        for item in problems['translation_issues']:
            logfh.write(f"  {item}\n")
        logfh.write(f"\ncoverage_issues ({len(problems['coverage_issues'])}):\n")
        for item in problems['coverage_issues']:
            logfh.write(f"  {item}\n")
        logfh.write(f"\nlineage_mismatch_ids ({len(problems['lineage_mismatch_ids'])}):\n")
        for item in problems['lineage_mismatch_ids']:
            logfh.write(f"  {item}\n")
        if 'parse_errors' in problems and problems['parse_errors']:
            logfh.write("\nparse_errors:\n")
            for item in problems['parse_errors']:
                logfh.write(f"  {item}\n")
        logfh.write("\nEnd of log\n")

    # 写出 Excel/CSV（如果 --check）
    if args.check:
        print(f"--check 已开启，生成检查表: {out_excel} (或 CSV 作为后备)")
        df = pd.DataFrame(excel_rows) if PANDAS_AVAILABLE else None
        if PANDAS_AVAILABLE:
            try:
                df.to_excel(out_excel, index=False)
                print(f"已写入 Excel: {out_excel}")
            except Exception as e:
                csv_path = f"{args.out_prefix}.check.csv"
                df.to_csv(csv_path, index=False)
                print(f"写入 Excel 时出错（{e}），已退回写入 CSV: {csv_path}")
        else:
            csv_path = f"{args.out_prefix}.check.csv"
            # write simple csv
            with open(csv_path, 'w', encoding='utf-8') as cf:
                # header
                cf.write('origID,blastResult,Lineage,new_title,protein\n')
                for r in excel_rows:
                    vals = [r.get('origID',''), r.get('blastResult',''), r.get('Lineage',''), r.get('new_title',''), r.get('protein','')]
                    # rudimentary csv escape
                    row = ','.join('"{}"'.format(str(v).replace('"','""')) for v in vals)
                    cf.write(row + '\n')
            print(f"Environment 未安装 pandas，已写入 CSV: {csv_path}")

    print('\n=== Summary ===')
    print(f"Total blast lines read: {stats['total_lines_in_blastfile']}")
    print(f"Matched (found in fasta & processed): {stats['matched']}")
    print(f"Not found in fasta: {stats['not_found']}")
    print(f"Skipped due to lineage restriction: {stats['skipped_lineage_mismatch']}")
    print(f"Translation failed count (if enabled): {stats['translation_failed']}")
    print(f"Coverage out-of-range count: {stats['coverage_out_of_range']}")
    print(f"Output fasta records: {len(out_records)}")
    print(f"Log written to: {out_log}")
    if args.check:
        print(f"Check file written to: {out_excel if PANDAS_AVAILABLE else f'{args.out_prefix}.check.csv'}")

    if args.translate and (not BIOPYTHON_AVAILABLE):
        print("\n[NOTICE] 你启用了 --translate，但当前环境未安装 Biopython。脚本使用了简化的翻译检查，可能与线粒体密码子表（如表 5）不完全一致。建议安装 biopython（pip install biopython）以获得更准确的翻译结果。")

if __name__ == '__main__':
    main()
