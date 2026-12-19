#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
build_gene_tree.py —— 通用蛋白质基因家族最大似然进化树（独立流程）

在 phylo/ 目录下运行：
    python scripts/build_gene_tree.py

默认输入 data/gene_tree/PDI Tree.txt，默认结果 results/gene_tree/PDI/。
只需修改顶部参数，或使用 --input、--name 等可选命令行参数。
无需 Snakemake、OrthoFinder、严格 SCO 筛选或超矩阵拼接。
不按物种折叠、不自动删除家族成员；序列名称冲突时唯一化并记录。
需要 Python >=3.8、MAFFT、trimAl（未关闭裁剪时）及 IQ-TREE 3。
注意：全长树的生物学解释依赖真实同源关系、多序列比对质量和外群选择。

作者：ChatGPT（为 bioinfo/phylo 编写）
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import logging
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

# =========================== 用户参数区 ===========================
# 路径相对于 phylo/，也支持绝对路径；输入支持 .fa/.faa/.fasta/.txt。
INPUT_FASTA = "data/gene_tree/PDI Tree.txt"
OUTPUT_ROOT = "results/gene_tree"
RUN_NAME = "PDI"                  # 留空时由输入文件名自动生成
THREADS = 30

MAFFT_BIN = "mafft"
TRIMAL_BIN = "trimal"
IQTREE_BIN = "iqtree3"            # 如安装的是 IQ-TREE 2，需自行修改
MAFFT_STRATEGY = "einsi"          # einsi / linsi / ginsi / auto
TRIM_METHOD = "automated1"        # automated1 / gappyout / strict / none
IQTREE_MODEL = "MFP"              # 单一蛋白质比对，无分区合并
UFBOOT = 1000
SH_ALRT = 1000
BNNI = True                        # 对 UFBoot 树进一步 NNI 优化
SEED = 12345
OUTGROUP = ""                     # 默认不主动定根；可填某个原始或清洗后 ID

# 质控阈值仅用于警告，不自动删除任何序列。
WARN_SHORT_AA = 50
WARN_GAP_PERCENT = 70.0
WARN_TRIM_COLUMN_RETAIN_PERCENT = 30.0
WARN_TRIM_RESIDUE_RETAIN_PERCENT = 30.0
# 允许单独的末端终止符 '*'，去除并记录；内部终止符会报错。
STRIP_TERMINAL_STOP = True
# ===============================================================

PHYLO_ROOT = Path(__file__).resolve().parent.parent
AA_STANDARD = frozenset("ACDEFGHIKLMNPQRSTVWY")
AA_AMBIGUOUS = frozenset("BXZ")
AA_ALLOWED = AA_STANDARD | AA_AMBIGUOUS
SAFE_ID = re.compile(r"[^a-zA-Z0-9_.-]+")
LOG = logging.getLogger("build_gene_tree")


def abs_phylo(path):
    p = Path(path).expanduser()
    return (p if p.is_absolute() else PHYLO_ROOT / p).resolve()


def sanitize_id(value):
    value = SAFE_ID.sub("_", value).strip("_.-")
    return value or "sequence"


def sha256_file(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_fasta(path):
    """严格解析 FASTA；保留表头原文（不含 >、不含行尾换行）。"""
    records = []
    header = None
    seq = []
    with path.open("r", encoding="utf-8-sig") as f:
        for lineno, line in enumerate(f, 1):
            line = line.rstrip("\r\n")
            if not line.strip():
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(seq).upper()))
                header = line[1:]
                if not header.strip():
                    raise ValueError("FASTA 第 %d 行为空表头" % lineno)
                seq = []
            else:
                if header is None:
                    raise ValueError("FASTA 第 %d 行：序列出现在第一个 > 表头之前" % lineno)
                seq.append("".join(line.split()))
    if header is not None:
        records.append((header, "".join(seq).upper()))
    if not records:
        raise ValueError("FASTA 中没有任何序列：%s" % path)
    return records


def write_fasta(path, records):
    with path.open("w", encoding="utf-8", newline="\n") as f:
        for name, sequence in records:
            f.write(">" + name + "\n")
            for i in range(0, len(sequence), 60):
                f.write(sequence[i:i + 60] + "\n")


def write_tsv(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def write_json(path, obj):
    with path.open("w", encoding="utf-8") as f:
        json.dump(obj, f, ensure_ascii=False, indent=2)
        f.write("\n")


def pct(n, total):
    return 100.0 * n / total if total else 0.0


def log_setup(outdir):
    LOG.setLevel(logging.INFO)
    LOG.propagate = False
    for h in list(LOG.handlers):
        LOG.removeHandler(h)
        h.close()
    formatter = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s",
                                  datefmt="%Y-%m-%d %H:%M:%S")
    for handler in (logging.StreamHandler(sys.stdout),
                    logging.FileHandler(outdir / "logs" / "build_gene_tree.log", encoding="utf-8")):
        handler.setFormatter(formatter)
        LOG.addHandler(handler)


def clean_input(input_path, outdir, name):
    """不自动删序列；任何影响建树的非法输入都必须显式处理。"""
    raw = read_fasta(input_path)
    if len(raw) < 4:
        raise ValueError("至少需要 4 条蛋白质序列才能进行本脚本的树与节点支持率分析")
    names = set()
    records = []
    original = []
    flags_by_id = {}
    for i, (header, sequence) in enumerate(raw, 1):
        first_token = header.split()[0]
        base = sanitize_id(first_token)
        safe = base
        suffix = 2
        while safe in names:
            safe = "%s__%d" % (base, suffix)
            suffix += 1
        names.add(safe)
        flags = []
        if safe != first_token or header != first_token:
            flags.append("header_normalized")
        if safe != base:
            flags.append("id_collision_resolved")
        if sequence.endswith("*") and STRIP_TERMINAL_STOP:
            sequence = sequence[:-1]
            flags.append("terminal_stop_removed")
        if not sequence:
            raise ValueError("序列为空：%s" % header)
        invalid = sorted(set(sequence) - AA_ALLOWED)
        if invalid:
            raise ValueError("非法蛋白质字符（不接受预比对缺口、内部终止符等）："
                             "%s -> %s；请人工确认后修正" % (header, " ".join(invalid)))
        if len(sequence) < WARN_SHORT_AA:
            flags.append("short_sequence")
        if set(sequence) & AA_AMBIGUOUS:
            flags.append("ambiguous_aa")
        if not (set(sequence) & AA_STANDARD):
            raise ValueError("序列缺少可识别的标准氨基酸：%s" % header)
        records.append((safe, sequence))
        original.append((i, header, first_token, safe))
        flags_by_id[safe] = flags

    if all(set(s) <= set("ACGTN") for _, s in records):
        raise ValueError("输入看起来是核酸序列；本脚本仅接受蛋白质序列")

    seq_counts = Counter(s for _, s in records)
    repeated = sum(n for n in seq_counts.values() if n > 1)
    rows = []
    for safe, s in records:
        flags = flags_by_id[safe]
        if seq_counts[s] > 1:
            flags.append("identical_sequence_retained")
        rows.append((safe, len(s), sum(c in AA_AMBIGUOUS for c in s),
                     seq_counts[s], ";".join(flags) or "OK"))
    write_fasta(outdir / (name + ".clean.faa"), records)
    write_tsv(outdir / "header_map.tsv",
              ["record_no", "original_header", "original_id", "tree_id"], original)
    write_tsv(outdir / "sequence_qc.tsv",
              ["tree_id", "length_aa", "ambiguous_aa", "identical_sequence_group_size", "flags"], rows)

    LOG.info("输入质控：%d 条，长度 %d–%d aa；完全相同序列涉及 %d 条（全部保留）",
             len(records), min(map(lambda x: len(x[1]), records)),
             max(map(lambda x: len(x[1]), records)), repeated)
    for sid, flags in flags_by_id.items():
        serious = [x for x in flags if x not in ("header_normalized", "id_collision_resolved")]
        if serious:
            LOG.warning("序列 %s：%s", sid, "; ".join(serious))
    return records, original, repeated


def find_executable(value, label):
    """支持 PATH 中的命令，也支持显式可执行文件路径。"""
    value = os.path.expanduser(value)
    if "/" in value or os.sep in value:
        path = abs_phylo(value)
        result = str(path) if path.is_file() and os.access(path, os.X_OK) else None
    else:
        result = shutil.which(value)
    if not result:
        raise RuntimeError("未找到 %s 可执行文件：%s；请先激活 phylo 环境或修改顶部路径" %
                           (label, value))
    return str(Path(result).absolute())


def probe_version(binary, option="--version"):
    """版本检查仅用于追踪运行环境；不因软件不支持版本参数而终止。"""
    try:
        r = subprocess.run([binary, option], stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, text=True, errors="replace",
                           timeout=15, check=False)
        lines = [x.strip() for x in r.stdout.splitlines() if x.strip()]
        return " | ".join(lines[:3]) if lines else "unknown"
    except (OSError, subprocess.TimeoutExpired):
        return "unknown"


def run_cmd(cmd, command_log, stdout_path=None):
    """MAFFT 的 FASTA 写文件，进度/其余命令输出同时写屏幕与日志。"""
    cmd = [str(x) for x in cmd]
    command_log.append(cmd)
    LOG.info("[CMD] %s", shlex.join(cmd))
    opts = dict(stderr=subprocess.PIPE if stdout_path else subprocess.STDOUT,
                text=True, encoding="utf-8", errors="replace", bufsize=1)
    if stdout_path:
        # 二进制写入：保留程序的原始 FASTA 字节，stderr 单独流式记录。
        with stdout_path.open("wb") as out:
            with subprocess.Popen(cmd, stdout=out, **opts) as p:
                for line in p.stderr:
                    LOG.info("%s", line.rstrip())
                rc = p.wait()
    else:
        with subprocess.Popen(cmd, stdout=subprocess.PIPE, **opts) as p:
            for line in p.stdout:
                LOG.info("%s", line.rstrip())
            rc = p.wait()
    if rc:
        raise RuntimeError("命令运行失败（退出码 %d）：%s" % (rc, shlex.join(cmd)))


def alignment_records(path, expected_ids):
    raw = read_fasta(path)
    result = {}
    for header, seq in raw:
        name = header.strip()
        if name in result:
            raise ValueError("比对中出现重复 ID：%s" % name)
        if not seq or set(seq) - (AA_ALLOWED | {"-"}):
            raise ValueError("比对中发现空序列或非法字符：%s" % name)
        result[name] = seq
    missing = set(expected_ids) - set(result)
    extra = set(result) - set(expected_ids)
    if missing or extra:
        raise ValueError("比对 ID 不一致；缺失=%s，额外=%s" %
                         (sorted(missing)[:10], sorted(extra)[:10]))
    sizes = {len(x) for x in result.values()}
    if len(sizes) != 1 or not next(iter(sizes)):
        raise ValueError("比对各行长度不一致或为空：%s" % path)
    return result


def validate_mafft(clean, aligned):
    for name, sequence in clean:
        if aligned[name].replace("-", "") != sequence:
            raise ValueError("MAFFT 改变了原始蛋白质序列：%s；请检查输入与比对" % name)


def validate_trim(raw, trimmed, ids):
    """确认 trimAl 仅从 MSA 删除整列，未修改氨基酸或序列间同源位置。"""
    original_columns = iter(zip(*(raw[n] for n in ids)))
    for col in zip(*(trimmed[n] for n in ids)):
        for old_col in original_columns:
            if old_col == col:
                break
        else:
            raise ValueError("裁剪结果不是原始 MSA 的有序整列子集")


def alignment_qc(outdir, aln, trimmed, ids):
    aln_len = len(aln[ids[0]])
    trim_len = len(trimmed[ids[0]])
    keep_pct = pct(trim_len, aln_len)
    rows, unusable = [], []
    for n in ids:
        a = aln[n]
        t = trimmed[n]
        a_n = len(a) - a.count("-")
        t_n = len(t) - t.count("-")
        a_gap = pct(a.count("-"), aln_len)
        t_gap = pct(t.count("-"), trim_len)
        residue_keep = pct(t_n, a_n)
        informative = sum(c in AA_STANDARD for c in t)
        flags = []
        if t_gap >= WARN_GAP_PERCENT:
            flags.append("high_gap_percent")
        if residue_keep < WARN_TRIM_RESIDUE_RETAIN_PERCENT:
            flags.append("low_residue_retention")
        if not informative:
            flags.append("no_standard_aa_after_trim")
            unusable.append(n)
        rows.append((n, aln_len, a_n, "%.2f" % a_gap, trim_len, t_n,
                     "%.2f" % t_gap, "%.2f" % residue_keep,
                     informative, ";".join(flags) or "OK"))
        if flags:
            LOG.warning("比对质控 %s：%s", n, "; ".join(flags))
    write_tsv(outdir / "alignment_qc.tsv",
              ["tree_id", "aln_columns", "aln_nongap", "aln_gap_percent",
               "trim_columns", "trim_nongap", "trim_gap_percent",
               "residue_retained_percent", "trim_standard_aa", "flags"], rows)
    # 一个信息位点至少包含两种标准氨基酸，各出现至少两次。
    variable = informative_sites = 0
    for column in zip(*(trimmed[n] for n in ids)):
        counts = Counter(c for c in column if c in AA_STANDARD)
        variable += len(counts) > 1
        informative_sites += sum(v >= 2 for v in counts.values()) >= 2
    summary = dict(sequence_count=len(ids), alignment_columns=aln_len,
                   trimmed_columns=trim_len, column_retained_percent=round(keep_pct, 2),
                   variable_sites=variable, parsimony_informative_sites=informative_sites)
    write_tsv(outdir / "alignment_summary.tsv", ["metric", "value"], summary.items())
    LOG.info("比对列数 %d -> %d（保留 %.2f%%）；变异位点 %d，简约信息位点 %d",
             aln_len, trim_len, keep_pct, variable, informative_sites)
    if keep_pct < WARN_TRIM_COLUMN_RETAIN_PERCENT:
        LOG.warning("保留列比例较低；建议检查同源结构域，比对或使用 --trim none 对照")
    if not informative_sites:
        LOG.warning("未发现简约信息位点；树的拓扑可能缺乏可靠支持")
    if unusable:
        raise ValueError("裁剪后序列缺少可用氨基酸：%s；未自动删除，"
                         "可检查比对、改用温和策略或 --trim none" % ", ".join(unusable))
    if not variable:
        raise ValueError("裁剪后的比对没有标准氨基酸变异位点，停止建树")
    return summary


def resolve_outgroup(value, mapping):
    if not value.strip():
        return ""
    value = value.strip()
    matched = {safe for _, header, token, safe in mapping
               if value in (header.strip(), token, safe)}
    if len(matched) != 1:
        raise ValueError("外群 ID 未找到或存在歧义：%s；请查 header_map.tsv" % value)
    return next(iter(matched))


def verify_tree_tips(path, ids):
    """本脚本的安全 ID 只含字母、数字、点、下划线、连字符。"""
    tree = path.read_text(encoding="utf-8").strip()
    if not tree.startswith("(") or not tree.endswith(";"):
        raise ValueError("IQ-TREE 未产生有效的 Newick 文件")
    pattern = r"(?:\(|,)\s*(?:'([A-Za-z0-9_.-]+)'|([A-Za-z0-9_.-]+))(?=\s*[:,)])"
    names = [a or b for a, b in re.findall(pattern, tree)]
    expected = Counter(ids)
    obtained = Counter(names)
    if expected != obtained:
        raise ValueError("Newick 树叶与输入不一致；缺失=%s，额外/重复=%s" %
                         (list((expected - obtained).elements())[:10],
                          list((obtained - expected).elements())[:10]))


def parse_args():
    parser = argparse.ArgumentParser(description="从蛋白质 FASTA 构建基因家族 ML 树")
    parser.add_argument("--input", default=INPUT_FASTA, help="输入蛋白质 FASTA")
    parser.add_argument("--out-root", default=OUTPUT_ROOT, help="结果根目录")
    parser.add_argument("--name", default=RUN_NAME, help="本次分析名称")
    parser.add_argument("--threads", type=int, default=THREADS)
    parser.add_argument("--mafft", choices=("einsi", "linsi", "ginsi", "auto"),
                        default=MAFFT_STRATEGY, help="MAFFT 比对策略")
    parser.add_argument("--trim", choices=("automated1", "gappyout", "strict", "none"),
                        default=TRIM_METHOD, help="trimAl 裁剪策略")
    parser.add_argument("--outgroup", default=OUTGROUP, help="指定一个外群 ID（默认不指定）")
    parser.add_argument("--qc-only", action="store_true",
                        help="仅验证与规范化输入，生成独立的 <name>_qc 目录，不需要建树软件")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads 必须 >= 1")
    if UFBOOT < 1000 or SH_ALRT < 1000:
        parser.error("UFBOOT 和 SH_ALRT 须 >= 1000")
    if not args.qc_only and not IQTREE_MODEL.strip():
        parser.error("IQTREE_MODEL 不得为空")
    return args


def main():
    args = parse_args()
    input_path = abs_phylo(args.input)
    if not input_path.is_file():
        raise FileNotFoundError("未找到输入文件：%s；请放入 data/gene_tree/ 或修改 INPUT_FASTA" %
                                input_path)
    name = sanitize_id(args.name.strip() or input_path.stem)
    if args.qc_only:
        name += "_qc"
    outdir = abs_phylo(args.out_root) / name
    if outdir.exists():
        raise FileExistsError("结果目录已存在，出于安全考虑不覆盖：%s；"
                              "请用 --name %s_v2 或换输出目录" % (outdir, name))
    # 先做依赖预检；若缺工具，不创建空结果目录。
    bins = {}
    if not args.qc_only:
        bins["mafft"] = find_executable(MAFFT_BIN, "MAFFT")
        if args.trim != "none":
            bins["trimal"] = find_executable(TRIMAL_BIN, "trimAl")
        bins["iqtree"] = find_executable(IQTREE_BIN, "IQ-TREE")
    outdir.mkdir(parents=True, exist_ok=False)
    (outdir / "logs").mkdir()
    log_setup(outdir)
    start = time.monotonic()
    commands = []
    manifest = {
        "status": "running", "input": str(input_path), "input_sha256": sha256_file(input_path),
        "output": str(outdir), "python": sys.version.split()[0],
        "settings": dict(threads=args.threads, mafft=args.mafft, trim=args.trim,
                         model=IQTREE_MODEL, ufboot=UFBOOT, sh_alrt=SH_ALRT, bnni=BNNI,
                         seed=SEED, requested_outgroup=args.outgroup, qc_only=args.qc_only),
        "software": {k: {"path": p, "version": probe_version(p, "-version" if k == "trimal"
                      else "--version")} for k, p in bins.items()},
        "commands": commands
    }
    try:
        LOG.info("输入：%s", input_path)
        LOG.info("输出：%s", outdir)
        for key, value in manifest["software"].items():
            LOG.info("%s: %s", key, value)
        clean, mapping, repeated = clean_input(input_path, outdir, name)
        ids = [n for n, _ in clean]
        manifest["input_qc"] = dict(sequence_count=len(ids), identical_sequence_records=repeated,
                                    min_length=min(len(s) for _, s in clean),
                                    max_length=max(len(s) for _, s in clean))
        if args.qc_only:
            manifest["status"] = "qc_only_completed"
        else:
            outgroup = resolve_outgroup(args.outgroup, mapping)
            manifest["settings"]["resolved_outgroup"] = outgroup or None
            LOG.info("外群：%s", outgroup or "未指定；Newick 的显示方向不代表生物学定根")
            if len(ids) > 200 and args.mafft != "auto":
                LOG.warning("序列数超过 200，高精度 MAFFT 策略可能很慢；可考虑 --mafft auto")
            strategy_flags = {
                "einsi": ["--genafpair", "--maxiterate", "1000"],
                "linsi": ["--localpair", "--maxiterate", "1000"],
                "ginsi": ["--globalpair", "--maxiterate", "1000"],
                "auto": ["--auto"],
            }
            clean_path = outdir / (name + ".clean.faa")
            aln_path = outdir / (name + ".aln.faa")
            trim_path = outdir / (name + ".trim.faa")
            run_cmd([bins["mafft"], "--amino", "--thread", str(args.threads),
                     *strategy_flags[args.mafft], str(clean_path)], commands, aln_path)
            aln = alignment_records(aln_path, ids)
            validate_mafft(clean, aln)
            if args.trim == "none":
                shutil.copyfile(aln_path, trim_path)
                LOG.info("跳过裁剪（none）；trim.faa 为原始比对的副本")
            else:
                run_cmd([bins["trimal"], "-in", str(aln_path), "-out", str(trim_path),
                         "-fasta", "-" + args.trim], commands)
            trim = alignment_records(trim_path, ids)
            validate_trim(aln, trim, ids)
            manifest["alignment_qc"] = alignment_qc(outdir, aln, trim, ids)

            prefix = outdir / name
            command = [bins["iqtree"], "-s", str(trim_path), "-st", "AA",
                       "-m", IQTREE_MODEL, "-B", str(UFBOOT), "-alrt", str(SH_ALRT),
                       "-T", str(args.threads), "-seed", str(SEED),
                       "-keep-ident", "-pre", str(prefix)]
            if BNNI:
                command.append("-bnni")
            if outgroup:
                command.extend(["-o", outgroup])
            run_cmd(command, commands)
            treefile = outdir / (name + ".treefile")
            report = outdir / (name + ".iqtree")
            if not treefile.is_file() or not report.is_file() or report.stat().st_size == 0:
                raise RuntimeError("IQ-TREE 未生成完整 .treefile / .iqtree 结果")
            verify_tree_tips(treefile, ids)
            shutil.copyfile(treefile, outdir / (name + ".nwk"))
            manifest["tree"] = dict(tip_count=len(ids), newick=str(outdir / (name + ".nwk")))
            manifest["status"] = "completed"
        manifest["elapsed_seconds"] = round(time.monotonic() - start, 2)
        write_json(outdir / "manifest.json", manifest)
        (outdir / ".done").write_text(manifest["status"] + "\n", encoding="utf-8")
        LOG.info("[DONE] %s", outdir)
    except (Exception, KeyboardInterrupt) as exc:
        manifest["status"] = "failed"
        manifest["error"] = str(exc) or type(exc).__name__
        manifest["elapsed_seconds"] = round(time.monotonic() - start, 2)
        write_json(outdir / "manifest.json", manifest)
        LOG.error("流程失败；中间文件与日志已保留：%s", manifest["error"])
        if isinstance(exc, KeyboardInterrupt):
            return 130
        return 1
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, RuntimeError) as exc:
        print("[ERR] %s" % exc, file=sys.stderr)
        sys.exit(1)
