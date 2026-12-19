#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
12_build_gene_tree.py —— 通用蛋白质基因家族最大似然进化树（独立流程）

在 phylo/ 目录下运行：
    python scripts/12_build_gene_tree.py

默认输入 data/gene_tree/PDI_Tree.txt，默认结果 results/gene_tree/PDI_Tree/。
只允许在顶部修改参数；不接收任何脚本命令行参数。每次分析自动生成中文 README.md。
无需 Snakemake、OrthoFinder、严格 SCO 筛选或超矩阵拼接。
不按物种折叠、不自动删除家族成员；序列名称冲突时唯一化并记录。
需要 Python >=3.8、MAFFT、trimAl（未关闭裁剪时）及 IQ-TREE 3。
注意：全长树的生物学解释依赖真实同源关系、多序列比对质量和外群选择。

作者：ChatGPT（为 bioinfo/phylo 编写）
"""
from __future__ import annotations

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
from datetime import datetime
from pathlib import Path

# =========================== 用户参数区 ===========================
# 路径相对于 phylo/，也支持绝对路径；输入支持 .fa/.faa/.fasta/.txt。
INPUT_FASTA = "data/gene_tree/PDI_Tree.txt"  # 输入蛋白质 FASTA
OUTPUT_ROOT = "results/gene_tree"  # 结果根目录
RUN_NAME = "PDI_Tree"             # 留空时由输入文件名自动生成
MAFFT_THREADS = 30                 # MAFFT 计算线程数
MAFFT_ITER_THREADS = 0             # 迭代优化线程数；0 = 禁用该阶段多线程，提高可重复性
IQTREE_THREADS = 8                 # IQ-TREE 建树线程数
QC_ONLY = False                   # True = 仅检查输入，输出到 <RUN_NAME>_qc

MAFFT_BIN = "mafft"
TRIMAL_BIN = "trimal"
IQTREE_BIN = "iqtree3"            # 如安装的是 IQ-TREE 2，需自行修改
MAFFT_STRATEGY = "einsi"          # einsi / linsi / ginsi / auto
TRIM_METHOD = "automated1"        # automated1 / gappyout / strict / none
IQTREE_MODEL = "MFP"              # 单一蛋白质比对，无分区合并
UFBOOT = 1000                       # Ultrafast Bootstrap 重复次数
SH_ALRT = 1000                      # SH-aLRT 重复次数
BNNI = True                        # 对 UFBoot 树进一步 NNI 优化
SEED = 12345                        # IQ-TREE 随机种子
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
        LOG.warning("保留列比例较低；建议检查同源结构域，比对或设置 TRIM_METHOD = \"none\" 对照")
    if not informative_sites:
        LOG.warning("未发现简约信息位点；树的拓扑可能缺乏可靠支持")
    if unusable:
        raise ValueError("裁剪后序列缺少可用氨基酸：%s；未自动删除，"
                         "可检查比对、改用温和策略或设置 TRIM_METHOD = \"none\"" % ", ".join(unusable))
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


class ReadmeWarnings(logging.Handler):
    def __init__(self, messages):
        super().__init__(logging.WARNING)
        self.messages = messages

    def emit(self, record):
        self.messages.append(record.getMessage())


def md_cell(value):
    if value is None:
        return "未取得"
    return str(value).replace("|", "&#124;").replace("\r", " ").replace("\n", " ")


def write_readme(outdir, name, manifest):
    """从本次实际运行状态生成说明；不参与序列、比对或建树计算。"""
    lines = ["# 蛋白质基因家族进化树分析报告", "",
             "本文件由 12_build_gene_tree.py 自动生成，请勿将其当作参数配置文件。",
             "只允许修改脚本顶部参数区。运行：`python scripts/12_build_gene_tree.py`。", "",
             "## 1. 本次分析信息", ""]
    def table(rows, headings=("项目", "实际值")):
        lines.extend(["| " + " | ".join(headings) + " |",
                      "| " + " | ".join("---" for _ in headings) + " |"])
        lines.extend("| " + " | ".join(md_cell(x) for x in row) + " |" for row in rows)
        lines.append("")

    statuses = {"running": "运行中", "completed": "建树成功",
                "qc_only_completed": "仅输入质控成功（未建树）", "failed": "失败"}
    table([("运行名称", name), ("状态", statuses.get(manifest["status"], manifest["status"])),
           ("阶段", manifest.get("stage")), ("开始时间", manifest.get("started_at")),
           ("结束时间", manifest.get("finished_at")), ("耗时（秒）", manifest.get("elapsed_seconds")),
           ("输入 FASTA", manifest["input"]), ("输入 SHA256", manifest.get("input_sha256")),
           ("结果目录", outdir), ("Python 版本", manifest["python"]),
           ("失败原因", manifest.get("error", "无已记录错误"))])
    lines.extend(["## 2. 软件与分析参数", ""])
    table([(key, v["version"], v["path"]) for key, v in manifest["software"].items()],
          ("软件", "实际检测版本", "可执行文件"))
    lines.extend(["未列出的软件尚未检测或本次模式不需要；unknown 表示未能获取版本。", ""])
    descriptions = dict(mafft_threads="MAFFT 计算线程数",
        mafft_iter_threads="MAFFT 迭代优化线程数（0 = 禁用该阶段多线程）",
        iqtree_threads="IQ-TREE 建树线程数", mafft="MAFFT 比对策略", trim="trimAl 修剪策略",
        model="IQ-TREE 模型参数（MFP 表示自动选模，不是最终模型）",
        ufboot="UFBoot 重复次数", sh_alrt="SH-aLRT 重复次数", bnni="UFBoot NNI 优化",
        seed="IQ-TREE 随机种子", requested_outgroup="请求的外群（空表示未指定）",
        resolved_outgroup="解析后的外群 ID（空表示未指定）", qc_only="仅输入质控",
        warn_short_aa="短序列警告阈值（aa）", warn_gap_percent="修剪后缺口比例警告阈值（%）",
        warn_trim_column_retain_percent="比对列保留率警告阈值（%）",
        warn_trim_residue_retain_percent="序列残基保留率警告阈值（%）",
        strip_terminal_stop="是否去除单个末端终止符")
    table([(k, v if v not in ("", None) else "未设置", descriptions.get(k, ""))
           for k, v in manifest["settings"].items()], ("参数", "本次设置", "含义"))
    report = outdir / (name + ".iqtree")
    model = None
    if manifest["status"] == "completed" and report.is_file():
        match = re.search(r"^\s*Best-fit model[^:\n]*:\s*(\S+)", report.read_text(
            encoding="utf-8", errors="replace"), re.MULTILINE | re.IGNORECASE)
        if match:
            model = match.group(1)
    lines.extend(["- 最终选定模型：" + (md_cell(model) if model else "未自动提取；如已生成 .iqtree，请以其中的模型报告为准。"),
                  "- MAFFT_ITER_THREADS = 0 对应 MAFFT 的 --threadit 0，可提高比对可重复性；并不保证所有序列都能通过修剪质控或最终树一定可靠。",
                  "- 实际调用的外部软件命令保存在 manifest.json 与日志中（仅用于追溯，不是脚本参数入口）。", "",
                  "## 3. 分析过程与质控结果", "",
                  "蛋白质 FASTA 清洗 → MAFFT 多序列比对 → trimAl 修剪（none 时保留全长比对）→ "
                  "IQ-TREE 最大似然法建树与节点支持率计算 → 验证树叶 ID。QC_ONLY 为 True 时只执行输入质控。", ""])
    metrics = {"sequence_count": "序列数量", "identical_sequence_records": "涉及完全相同序列的记录数（全部保留）",
               "min_length": "最短序列（aa）", "max_length": "最长序列（aa）",
               "alignment_columns": "修剪前比对列数", "trimmed_columns": "修剪后比对列数",
               "column_retained_percent": "比对列保留率（%）", "variable_sites": "变异位点数",
               "parsimony_informative_sites": "简约信息位点数", "tip_count": "已验证的树叶数"}
    for section, key in [("输入质控", "input_qc"), ("比对质控", "alignment_qc"), ("建树验证", "tree")]:
        lines.extend(["### " + section, ""])
        values = manifest.get(key, {})
        # alignment_qc.tsv/summary 可能已写出，但质控未通过。
        if key == "alignment_qc" and not values and (outdir / "alignment_summary.tsv").is_file():
            with (outdir / "alignment_summary.tsv").open(encoding="utf-8", newline="") as f:
                values = {r["metric"]: r["value"] for r in csv.DictReader(f, delimiter="\t")}
            lines.extend(["以下数值来自已生成的中间表，不表示质控通过。", ""])
        if values:
            table([(metrics.get(k, k), v) for k, v in values.items()])
        else:
            lines.extend(["未获得该阶段结果（尚未运行、跳过或发生错误）。", ""])
    lines.extend(["### 警告记录", ""])
    warnings = manifest.get("warnings", [])
    lines.extend(["- " + md_cell(w) for w in warnings] if warnings else ["本次尚无已记录的质控警告；不代表数据必然可靠。"])
    lines.extend(["", "## 4. 文件说明与实际生成状态", ""])
    expected = {
        name + ".clean.faa": "清洗后的蛋白质 FASTA；统一大小写、规范并唯一化 ID，不自动删除重复序列。",
        name + ".aln.faa": "MAFFT 原始多序列比对，含缺口。",
        name + ".trim.faa": "修剪后用于 IQ-TREE 的比对；none 时为原比对副本。",
        name + ".treefile": "IQ-TREE 原生最大似然 Newick 树，保存枝长及支持率。",
        name + ".nwk": "经树叶 ID 验证后复制的 .treefile；供下一步绘图直接读取。",
        name + ".iqtree": "IQ-TREE 统计报告：选模、似然值、模型及支持率说明等。",
        "header_map.tsv": "原始 FASTA 表头和实际树叶 ID 的映射，绘图会自动寻找。",
        "sequence_qc.tsv": "逐条序列的输入质控。",
        "alignment_qc.tsv": "逐条序列的比对及修剪质控。",
        "alignment_summary.tsv": "整体比对列数及信息位点统计。",
        "manifest.json": "机器可读的实际设置、软件版本、命令及状态。",
        "logs/build_gene_tree.log": "运行日志、外部命令输出及警告。",
    }
    native = {".log": "IQ-TREE 原生日志", ".contree": "Bootstrap 共识树（若软件生成）",
              ".ckp.gz": "IQ-TREE 检查点，用于软件恢复", ".model.gz": "模型选择检查点",
              ".mldist": "最大似然距离矩阵", ".bionj": "初始 BioNJ 树",
              ".splits.nex": "分支/分裂支持信息", ".ufboot": "UFBoot 重采样树集合（若软件生成）"}
    rows = []
    qc_only_files = {name + ".clean.faa", "header_map.tsv", "sequence_qc.tsv", "manifest.json", "logs/build_gene_tree.log"}
    for path, description in expected.items():
        f = outdir / path
        status = "已生成" if f.is_file() and f.stat().st_size else (
            "不适用（仅质控）" if manifest["settings"]["qc_only"] and path not in qc_only_files else "尚未生成或为空")
        rows.append((path, status, description))
    for f in sorted(outdir.iterdir()):
        if f.is_file() and f.name not in expected and f.name not in ("README.md", ".done", ".README.tmp"):
            desc = native.get(f.name[len(name):], "本次外部软件额外输出；具体含义请结合软件报告。")
            rows.append((f.name, "已生成" if f.stat().st_size else "空文件", desc))
    rows.append(("README.md", "本文件", "中文分析报告。"))
    rows.append((".done", "成功后写入" if manifest["status"] in ("completed", "qc_only_completed") else "不会写入",
                 "隐藏的完成标记；需结合状态判断是否真正建树。"))
    table(rows, ("文件", "状态", "用途"))
    lines.extend(["失败时已存在的中间文件不等于有效的最终结果。", "", "## 5. TSV 字段详解", ""])
    schemas = {
        "header_map.tsv": [("record_no","原始 FASTA 记录顺序，从 1 开始"),("original_header","完整原始表头，不含 >"),("original_id","表头第一个空白分隔的字段"),("tree_id","唯一化后的实际树叶 ID")],
        "sequence_qc.tsv": [("tree_id","实际树叶 ID"),("length_aa","清洗后氨基酸长度"),("ambiguous_aa","B、X、Z 个数"),("identical_sequence_group_size","完全相同序列组大小，包含自身"),("flags","分号分隔的质控标志，OK 表示无标志")],
        "alignment_qc.tsv": [("tree_id","实际树叶 ID"),("aln_columns","修剪前比对总列数"),("aln_nongap","修剪前非缺口残基数"),("aln_gap_percent","修剪前缺口比例（%）"),("trim_columns","修剪后总列数"),("trim_nongap","修剪后非缺口残基数"),("trim_gap_percent","修剪后缺口比例（%）"),("residue_retained_percent","修剪后非缺口数 / 修剪前非缺口数 × 100"),("trim_standard_aa","修剪后 20 种标准氨基酸数"),("flags","逐条比对质控标志")],
        "alignment_summary.tsv": [("metric","指标名；指标含义见第 3 节"),("value","实际统计值")]
    }
    for filename, fields in schemas.items():
        lines.extend(["### " + filename, ""])
        table(fields, ("字段", "含义"))
    lines.extend(["- header_normalized：表头简化或规范化；id_collision_resolved：ID 冲突已解决；terminal_stop_removed：单个末端终止符已移除。",
                  "- short_sequence：短于阈值；ambiguous_aa：含 B/X/Z；identical_sequence_retained：相同序列仍保留。",
                  "- high_gap_percent：修剪后缺口比例达到阈值；low_residue_retention：残基保留率低；no_standard_aa_after_trim：修剪后无标准氨基酸，停止建树。",
                  "- 变异位点至少有两种标准氨基酸；简约信息位点至少有两种标准氨基酸且各出现不少于两次；缺口和 B/X/Z 不计入。",
                  "- 警告阈值是本流程的检查规则，不是普适的生物学合格标准。", "",
                  "## 6. 结果使用建议", "",
                  "- 建树成功后将 .nwk 路径填入 12_plot_gene_tree.R 的 TREE_FILE，直接运行 Rscript scripts/12_plot_gene_tree.R。",
                  "- 建议长期保留 .clean.faa、.aln.faa、.trim.faa、.nwk、.iqtree、header_map.tsv、质控表与 manifest.json，支撑复现和论文方法学。",
                  "- SH-aLRT 与 UFBoot 的实际节点标签顺序应以 .iqtree 报告为准；高支持率不是同源关系或功能的充分证据。",
                  "- 未指定外群时不要把 Newick 显示根解释为祖先或分化方向；枝长通常为每位点预期替换数，不是分化时间。",
                  "- 输入应为真正同源的蛋白质；结构域组成、比对质量和外群选择都影响解释。",
                  "- 如果结果目录已存在，请修改 RUN_NAME 或 OUTPUT_ROOT，避免覆盖此前结果。", ""])
    temp = outdir / ".README.tmp"
    temp.write_text("\n".join(lines), encoding="utf-8")
    temp.replace(outdir / "README.md")


def validate_config():
    if len(sys.argv) != 1:
        raise ValueError("不接受命令行参数；请直接修改脚本顶部参数区后运行 python scripts/12_build_gene_tree.py")
    if type(MAFFT_THREADS) is not int or MAFFT_THREADS < 1:
        raise ValueError("MAFFT_THREADS 必须为正整数")
    if type(MAFFT_ITER_THREADS) is not int or MAFFT_ITER_THREADS < 0:
        raise ValueError("MAFFT_ITER_THREADS 必须为非负整数（0 = 禁用迭代优化阶段的多线程）")
    if type(IQTREE_THREADS) is not int or IQTREE_THREADS < 1:
        raise ValueError("IQTREE_THREADS 必须为正整数")
    if MAFFT_STRATEGY not in ("einsi", "linsi", "ginsi", "auto"):
        raise ValueError("MAFFT_STRATEGY 不合法")
    if TRIM_METHOD not in ("automated1", "gappyout", "strict", "none"):
        raise ValueError("TRIM_METHOD 不合法")
    if UFBOOT < 1000 or SH_ALRT < 1000:
        raise ValueError("UFBOOT 和 SH_ALRT 须 >= 1000")
    if not QC_ONLY and not IQTREE_MODEL.strip():
        raise ValueError("IQTREE_MODEL 不得为空")


def main():
    validate_config()
    input_path = abs_phylo(INPUT_FASTA)
    if not input_path.is_file():
        raise FileNotFoundError("未找到输入文件：%s；请放入 data/gene_tree/ 或修改 INPUT_FASTA" %
                                input_path)
    name = sanitize_id(RUN_NAME.strip() or input_path.stem)
    if QC_ONLY:
        name += "_qc"
    outdir = abs_phylo(OUTPUT_ROOT) / name
    if outdir.exists():
        raise FileExistsError("结果目录已存在，出于安全考虑不覆盖：%s；"
                              "请修改 RUN_NAME 为 %s_v2 或修改 OUTPUT_ROOT" % (outdir, name))
    outdir.mkdir(parents=True, exist_ok=False)
    (outdir / "logs").mkdir()
    log_setup(outdir)
    start = time.monotonic()
    commands = []
    manifest = {
        "status": "running", "stage": "initialization",
        "started_at": datetime.now().astimezone().isoformat(timespec="seconds"),
        "input": str(input_path), "input_sha256": None,
        "output": str(outdir), "python": sys.version.split()[0],
        "settings": dict(mafft_threads=MAFFT_THREADS, mafft_iter_threads=MAFFT_ITER_THREADS,
                         iqtree_threads=IQTREE_THREADS, mafft=MAFFT_STRATEGY, trim=TRIM_METHOD,
                         model=IQTREE_MODEL, ufboot=UFBOOT, sh_alrt=SH_ALRT, bnni=BNNI,
                         seed=SEED, requested_outgroup=OUTGROUP, qc_only=QC_ONLY,
                         warn_short_aa=WARN_SHORT_AA, warn_gap_percent=WARN_GAP_PERCENT,
                         warn_trim_column_retain_percent=WARN_TRIM_COLUMN_RETAIN_PERCENT,
                         warn_trim_residue_retain_percent=WARN_TRIM_RESIDUE_RETAIN_PERCENT,
                         strip_terminal_stop=STRIP_TERMINAL_STOP),
        "software": {}, "warnings": [], "commands": commands
    }
    warning_handler = ReadmeWarnings(manifest["warnings"])
    LOG.addHandler(warning_handler)
    try:
        write_readme(outdir, name, manifest)
        manifest["stage"] = "input_hash_and_dependencies"
        manifest["input_sha256"] = sha256_file(input_path)
        bins = {}
        if not QC_ONLY:
            required = [("mafft", MAFFT_BIN, "MAFFT"), ("iqtree", IQTREE_BIN, "IQ-TREE")]
            if TRIM_METHOD != "none":
                required.insert(1, ("trimal", TRIMAL_BIN, "trimAl"))
            for key, binary, label in required:
                bins[key] = find_executable(binary, label)
                manifest["software"][key] = {"path": bins[key], "version": probe_version(
                    bins[key], "-version" if key == "trimal" else "--version")}
        manifest["stage"] = "input_qc"
        LOG.info("输入：%s", input_path)
        LOG.info("输出：%s", outdir)
        for key, value in manifest["software"].items():
            LOG.info("%s: %s", key, value)
        clean, mapping, repeated = clean_input(input_path, outdir, name)
        ids = [n for n, _ in clean]
        manifest["input_qc"] = dict(sequence_count=len(ids), identical_sequence_records=repeated,
                                    min_length=min(len(s) for _, s in clean),
                                    max_length=max(len(s) for _, s in clean))
        if QC_ONLY:
            manifest["status"] = "qc_only_completed"
        else:
            outgroup = resolve_outgroup(OUTGROUP, mapping)
            manifest["settings"]["resolved_outgroup"] = outgroup or None
            LOG.info("外群：%s", outgroup or "未指定；Newick 的显示方向不代表生物学定根")
            if len(ids) > 200 and MAFFT_STRATEGY != "auto":
                LOG.warning("序列数超过 200，高精度 MAFFT 策略可能很慢；可考虑设置 MAFFT_STRATEGY = \"auto\"")
            strategy_flags = {
                "einsi": ["--genafpair", "--maxiterate", "1000"],
                "linsi": ["--localpair", "--maxiterate", "1000"],
                "ginsi": ["--globalpair", "--maxiterate", "1000"],
                "auto": ["--auto"],
            }
            clean_path = outdir / (name + ".clean.faa")
            aln_path = outdir / (name + ".aln.faa")
            trim_path = outdir / (name + ".trim.faa")
            manifest["stage"] = "mafft"
            run_cmd([bins["mafft"], "--amino", "--thread", str(MAFFT_THREADS),
                     "--threadit", str(MAFFT_ITER_THREADS),
                     *strategy_flags[MAFFT_STRATEGY], str(clean_path)], commands, aln_path)
            aln = alignment_records(aln_path, ids)
            validate_mafft(clean, aln)
            manifest["stage"] = "trimming"
            if TRIM_METHOD == "none":
                shutil.copyfile(aln_path, trim_path)
                LOG.info("跳过裁剪（none）；trim.faa 为原始比对的副本")
            else:
                run_cmd([bins["trimal"], "-in", str(aln_path), "-out", str(trim_path),
                         "-fasta", "-" + TRIM_METHOD], commands)
            trim = alignment_records(trim_path, ids)
            validate_trim(aln, trim, ids)
            manifest["stage"] = "alignment_qc"
            manifest["alignment_qc"] = alignment_qc(outdir, aln, trim, ids)

            manifest["stage"] = "iqtree"
            prefix = outdir / name
            command = [bins["iqtree"], "-s", str(trim_path), "-st", "AA",
                       "-m", IQTREE_MODEL, "-B", str(UFBOOT), "-alrt", str(SH_ALRT),
                       "-T", str(IQTREE_THREADS), "-seed", str(SEED),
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
            manifest["stage"] = "tree_validation"
            verify_tree_tips(treefile, ids)
            shutil.copyfile(treefile, outdir / (name + ".nwk"))
            manifest["tree"] = dict(tip_count=len(ids), newick=str(outdir / (name + ".nwk")))
            manifest["status"] = "completed"
        manifest["stage"] = "finished"
        manifest["finished_at"] = datetime.now().astimezone().isoformat(timespec="seconds")
        manifest["elapsed_seconds"] = round(time.monotonic() - start, 2)
        write_json(outdir / "manifest.json", manifest)
        write_readme(outdir, name, manifest)
        (outdir / ".done").write_text(manifest["status"] + "\n", encoding="utf-8")
        LOG.info("[DONE] %s", outdir)
    except (Exception, KeyboardInterrupt) as exc:
        manifest["status"] = "failed"
        manifest["error"] = str(exc) or type(exc).__name__
        manifest["elapsed_seconds"] = round(time.monotonic() - start, 2)
        manifest["finished_at"] = datetime.now().astimezone().isoformat(timespec="seconds")
        write_json(outdir / "manifest.json", manifest)
        write_readme(outdir, name, manifest)
        LOG.error("流程失败；中间文件与日志已保留：%s", manifest["error"])
        if isinstance(exc, KeyboardInterrupt):
            return 130
        return 1
    finally:
        LOG.removeHandler(warning_handler)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, RuntimeError) as exc:
        print("[ERR] %s" % exc, file=sys.stderr)
        sys.exit(1)
