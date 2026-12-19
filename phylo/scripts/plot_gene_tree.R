#!/usr/bin/env Rscript
# =============================================================================
# plot_gene_tree.R —— 通用基因家族进化树绘图（ggtree | 独立运行 | Linux 无界面）
#
# 在 phylo/ 目录下运行：
#   Rscript scripts/plot_gene_tree.R
#
# 其他基因家族：
#   Rscript scripts/plot_gene_tree.R --tree results/gene_tree/ABC/ABC.nwk
#
# 可选注释表（TSV）：tree_id、species、family、display_label、highlight
# tree_id 必须对应 Newick 树叶。其余列任选；highlight 为 TRUE/FALSE。
# 脚本只读取树，不重新建树、不修改枝长、不自动定根。
# 拓扑版本仅在绘图时忽略枝长，不代表分化时间或距离。
# =============================================================================

# ============================= 用户参数区 ====================================
TREE_FILE <- "results/gene_tree/PDI/PDI.nwk"
HEADER_MAP <- ""                   # 空 = 自动寻找树文件同目录 header_map.tsv
GROUPS_TSV <- ""                   # 可选自定义注释表；family 模式需要 family 列
OUTPUT_DIR <- ""                   # 空 = 树文件同目录 plots/
COLOR_MODE <- "species"            # species / family / highlight
SIMPLIFY_LABELS <- TRUE
HIGHLIGHT_SPECIES <- "Sc"          # 目标物种前缀；空字符串 = 不按物种突出
COLOR_TEXT <- TRUE                 # 标签与外圈色点采用同一颜色
ALIGN_LABELS <- TRUE                # 标签、色点对齐到外圈
FONT_FAMILY <- "sans"              # Linux 自带通用无衬线字体，避免依赖 Arial
FONT_SIZE <- 0                      # 0 = 根据树叶数量自动计算；单位 mm
BRANCH_SIZE <- 0.4                  # ggtree 树枝线宽（mm）
BRANCH_COLOR <- "#424B57"
LABEL_PADDING <- 0.40               # 外圈预留空间 / 树的径向宽度
TIP_DOT_SIZE <- 1.7                 # 外圈物种/家族色点
OPEN_ANGLE <- 30                    # 扇形树开口角度
PLOT_WIDTH <- 16                    # 英寸
PLOT_HEIGHT <- 16
PNG_DPI <- 600
FORMATS <- c("pdf", "svg", "png")
# 四种图名；可删去不需要的版本以节省输出时间。
PLOT_VARIANTS <- c("circular_phylogram", "circular_cladogram",
                   "fan_phylogram", "fan_cladogram")
SUPPORT_MODE <- "dots"              # dots / values / filtered / none
SUPPORT_FORMAT <- "auto"            # auto / sh_alrt_ufboot / ufboot_sh_alrt /
                                    # ufboot / sh_alrt / bootstrap / raw
SH_ALRT_MIN <- 80
UFBOOT_MIN <- 95
BOOTSTRAP_MIN <- 70                 # 仅显式指定传统 bootstrap 时采用
SUPPORT_POINT_SIZE <- 1.15
SUPPORT_TEXT_SIZE <- 1.9
# auto 优先检查同目录 IQ-TREE 报告；未能确认格式时不擅自按双检验解释。
SHOW_FIGURE_CAPTION <- TRUE
# 按前缀识别当前 PDI 数据集物种；其他数据可调整这张表或用 GROUPS_TSV。
SPECIES_COLORS <- c(
  Sc = "#E76F51", Hs = "#457B9D", Cg = "#2A9D8F",
  Mm = "#B77E21", Ob = "#9678B6", Dr = "#BE6B99", My = "#78944C"
)
# 物种或家族显示名可自定义（不要猜测不明确的物种学名）。
GROUP_LABEL_MAP <- c(Unassigned = "Unassigned")
# 用于额外物种或家族的柔和 palette（来自仓库的常用配色风格）。
ROYAL_20 <- c(
  "#C96F65", "#658EBA", "#C28D46", "#5F9F90", "#C687B3",
  "#9171C4", "#CD8450", "#6BABC4", "#CF7899", "#7DA76B",
  "#B8A047", "#459EA3", "#D18D81", "#527FBE", "#BB9C48",
  "#58AA9B", "#C57AA0", "#A287CD", "#96AC72", "#8B7BBF"
)
# 顾及 PDF/SVG/PNG 的版面：默认不覆盖已有结果，调整参数后自动新建 plots_时间戳。
# ==============================================================================

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) != 1L) stop("请使用 Rscript scripts/plot_gene_tree.R 运行。")
PHYLO_ROOT <- dirname(dirname(normalizePath(sub("^--file=", "", script_arg),
                                            mustWork = TRUE)))

say <- function(...) message(...)
die <- function(...) stop(..., call. = FALSE)
norm_path <- function(path, must = TRUE) {
  path <- path.expand(path)
  if (!grepl("^/", path)) path <- file.path(PHYLO_ROOT, path)
  normalizePath(path, mustWork = must)
}
has_text <- function(x) !is.na(x) & nzchar(trimws(x))

help <- function() {
  cat(paste0(
    "Usage: Rscript scripts/plot_gene_tree.R [options]\n",
    "  --tree PATH            Newick 树文件\n",
    "  --header-map PATH      原始名称映射表\n",
    "  --groups PATH          可选的 tree_id 注释表\n",
    "  --outdir PATH          指定结果目录\n",
    "  --color-mode MODE      species / family / highlight\n",
    "  --highlight PREFIX     高亮物种标识\n",
    "  --support-mode MODE    dots / values / filtered / none\n",
    "  --support-format TYPE  auto / sh_alrt_ufboot / ufboot_sh_alrt / ufboot / sh_alrt / bootstrap / raw\n",
    "  --formats LIST         pdf,svg,png（逗号分隔）\n",
    "  --variants LIST        circular_phylogram,circular_cladogram,fan_phylogram,fan_cladogram\n",
    "  --full-labels           保留完整基因名称\n",
    "  --help                  显示本帮助\n",
    "路径以 phylo/ 为根目录。已有输出目录不会被覆盖。\n"
  ))
}
parse_args <- function() {
  cfg <- list(
    tree = TREE_FILE, header_map = HEADER_MAP, groups = GROUPS_TSV,
    outdir = OUTPUT_DIR, color_mode = COLOR_MODE,
    highlight = HIGHLIGHT_SPECIES, support_mode = SUPPORT_MODE,
    support_format = SUPPORT_FORMAT, formats = FORMATS,
    variants = PLOT_VARIANTS, simplify = SIMPLIFY_LABELS)
  args <- commandArgs(trailingOnly = TRUE)
  if (any(args %in% c("--help", "-h"))) { help(); quit(save = "no", status = 0L) }
  known <- c("--tree" = "tree", "--header-map" = "header_map", "--groups" = "groups",
             "--outdir" = "outdir", "--color-mode" = "color_mode",
             "--highlight" = "highlight", "--support-mode" = "support_mode",
             "--support-format" = "support_format", "--formats" = "formats",
             "--variants" = "variants")
  i <- 1L
  while (i <= length(args)) {
    a <- args[i]
    if (a == "--full-labels") { cfg$simplify <- FALSE; i <- i + 1L; next }
    if (!a %in% names(known) || i == length(args) || startsWith(args[i+1L], "--"))
      die("未知参数或缺少参数值：", a)
    key <- unname(known[a])
    val <- args[i+1L]
    if (key %in% c("formats", "variants")) val <- trimws(strsplit(val, ",", fixed = TRUE)[[1]])
    cfg[[key]] <- val
    i <- i + 2L
  }
  cfg$color_mode <- match.arg(cfg$color_mode, c("species", "family", "highlight"))
  cfg$support_mode <- match.arg(cfg$support_mode, c("dots", "values", "filtered", "none"))
  cfg$support_format <- match.arg(cfg$support_format,
    c("auto", "sh_alrt_ufboot", "ufboot_sh_alrt", "ufboot", "sh_alrt", "bootstrap", "raw"))
  cfg$formats <- unique(tolower(cfg$formats))
  cfg$variants <- unique(cfg$variants)
  if (!length(cfg$formats) || any(!cfg$formats %in% c("pdf", "svg", "png")))
    die("FORMATS 只能使用 pdf、svg、png。")
  allowed <- c("circular_phylogram", "circular_cladogram", "fan_phylogram", "fan_cladogram")
  if (!length(cfg$variants) || any(!cfg$variants %in% allowed))
    die("PLOT_VARIANTS 中存在未知树形。")
  cfg
}

read_tsv <- function(path, required) {
  d <- read.delim(path, header = TRUE, sep = "\t", quote = "\"",
                  colClasses = "character", check.names = FALSE,
                  comment.char = "", na.strings = character(), stringsAsFactors = FALSE)
  if (!all(required %in% names(d))) die("表格缺少必要列：", path, "；需要 ", paste(required, collapse = ", "))
  if (anyDuplicated(names(d))) die("表格含有重复列名：", path)
  if ("tree_id" %in% names(d)) {
    if (any(!has_text(d$tree_id)) || anyDuplicated(d$tree_id))
      die("表格 tree_id 不能为空或重复：", path)
  }
  d
}
write_tsv <- function(d, path) {
  # 保留空格/原始表头；标准 TSV/CSV 引号规则保证制表符和引号可正确回读。
  write.table(d, path, sep = "\t", quote = TRUE, row.names = FALSE,
              col.names = TRUE, na = "", qmethod = "double", fileEncoding = "UTF-8")
}

simplify_one <- function(id) {
  # 只删除明确可识别的数据库 accession；不随意截断基因名或 isoform。
  clean <- sub("(?:sp|tr)[|_]+[A-Za-z0-9]+[|_]*$", "", id, perl = TRUE)
  clean <- sub("[|_ -]?(?:XP|NP|YP|WP|AP|ZP)_[0-9]+(?:\\.[0-9]+)?$", "", clean, perl = TRUE)
  clean <- sub("[|_]+$", "", clean)
  if (!nzchar(clean)) id else clean
}
infer_species <- function(id) {
  # 长前缀优先，以免自定义 Sc 与 Sco 等发生冲突。
  keys <- names(SPECIES_COLORS)
  keys <- keys[order(nchar(keys), decreasing = TRUE)]
  matched <- keys[vapply(keys, function(x) startsWith(id, x), logical(1))]
  if (length(matched)) matched[1] else "Unassigned"
}

prepare_metadata <- function(tips, cfg, tree_path) {
  meta <- data.frame(tree_id = tips, original_id = tips, original_header = tips,
                     species = "", family = "Unassigned", display_label = tips,
                     highlight = FALSE, stringsAsFactors = FALSE)
  map_path <- if (nzchar(cfg$header_map)) norm_path(cfg$header_map) else
    file.path(dirname(tree_path), "header_map.tsv")
  if (file.exists(map_path)) {
    h <- read_tsv(map_path, c("tree_id", "original_id"))
    idx <- match(tips, h$tree_id)
    if (anyNA(idx)) {
      say("[WARN] header_map.tsv 缺少 ", sum(is.na(idx)), " 个树叶，缺失项使用 Newick 原始名称。")
    }
    for (nm in c("original_id", "original_header")) if (nm %in% names(h)) {
      val <- h[[nm]][idx]
      ok <- has_text(val)
      meta[[nm]][ok] <- val[ok]
    }
    say("[INFO] 名称映射：", map_path)
  } else say("[INFO] 无 header_map.tsv，直接使用 Newick 树叶标签。")
  meta$species <- vapply(meta$original_id, infer_species, character(1))
  meta$display_label <- if (isTRUE(cfg$simplify))
    vapply(meta$original_id, simplify_one, character(1)) else meta$original_id

  group_path <- if (nzchar(cfg$groups)) norm_path(cfg$groups) else
    file.path(dirname(tree_path), "groups.tsv")
  provided_highlight <- rep(NA, length(tips))
  if (file.exists(group_path)) {
    g <- read_tsv(group_path, "tree_id")
    extra <- setdiff(g$tree_id, tips)
    if (length(extra)) say("[WARN] 注释表有 ", length(extra), " 个非本树 ID，已忽略。")
    idx <- match(tips, g$tree_id)
    for (nm in c("species", "family", "display_label")) {
      if (nm %in% names(g)) {
        val <- g[[nm]][idx]
        ok <- has_text(val)
        meta[[nm]][ok] <- trimws(val[ok])
      }
    }
    if ("highlight" %in% names(g)) {
      val <- tolower(trimws(g$highlight[idx]))
      ok <- has_text(val)
      if (any(!val[ok] %in% c("true", "false", "1", "0", "yes", "no")))
        die("groups.tsv 的 highlight 必须为 TRUE/FALSE/1/0/yes/no 或留空。")
      provided_highlight[ok] <- val[ok] %in% c("true", "1", "yes")
    }
    say("[INFO] 用户注释：", group_path)
  }
  # 以显示名唯一化，不修改原树 tip.label。
  # 若删去 accession 后重复，恢复该组完整原始 ID。仍重名时才加序号。
  duplicates <- duplicated(meta$display_label) | duplicated(meta$display_label, fromLast = TRUE)
  meta$display_label[duplicates] <- meta$original_id[duplicates]
  meta$display_label <- make.unique(meta$display_label, sep = " #")
  if (nzchar(cfg$highlight)) meta$highlight <- meta$species == cfg$highlight
  explicit <- !is.na(provided_highlight)
  meta$highlight[explicit] <- provided_highlight[explicit]
  meta$fontface <- ifelse(meta$highlight, "bold", "plain")
  if (cfg$color_mode == "species") {
    meta$color_group <- meta$species
  } else if (cfg$color_mode == "family") {
    if (all(meta$family == "Unassigned")) die("family 模式需要 groups.tsv，且提供 family 列。")
    meta$color_group <- meta$family
  } else {
    meta$color_group <- ifelse(meta$highlight, "Highlighted", "Other")
    if (!any(meta$highlight)) say("[WARN] 未找到指定高亮的物种或基因。")
  }
  if (cfg$color_mode == "species" && any(meta$species == "Unassigned"))
    say("[WARN] ", sum(meta$species == "Unassigned"), " 个树叶物种未知；请按需配置 prefixes 或 groups.tsv。")
  meta
}

make_palette <- function(meta, cfg) {
  groups <- sort(unique(meta$color_group))
  fixed <- c(Unassigned = "#8F98A3", Other = "#9A9FA6", Highlighted = "#D95F49")
  if (cfg$color_mode == "species") fixed <- c(SPECIES_COLORS, fixed)
  pal <- fixed[intersect(names(fixed), groups)]
  rest <- setdiff(groups, names(pal))
  if (length(rest)) {
    used <- tolower(unname(pal))
    available <- ROYAL_20[!tolower(ROYAL_20) %in% used]
    if (length(rest) > length(available))
      available <- c(available, grDevices::hcl.colors(length(rest) - length(available), "Dark 3"))
    pal <- c(pal, setNames(available[seq_along(rest)], rest))
  }
  # PDI 的物种 legend 保持顶部配置顺序；未知项放末尾。
  pal <- pal[c(setdiff(names(pal), "Unassigned"), intersect("Unassigned", names(pal)))]
  pal
}

support_format <- function(cfg, tree_path) {
  if (cfg$support_format != "auto")
    return(list(type = cfg$support_format, source = "explicit setting"))
  report_path <- paste0(tools::file_path_sans_ext(tree_path), ".iqtree")
  if (file.exists(report_path)) {
    lines <- readLines(report_path, warn = FALSE)
    # IQ-TREE 报告中类似 Numbers in parentheses are SH-aLRT support (%)
    # / ultrafast bootstrap support (%) 的顺序说明。
    s <- tolower(grep("numbers in parentheses|support.*[/]", lines,
                     ignore.case = TRUE, value = TRUE))
    if (any(grepl("sh-alrt.*[/].*(ultrafast bootstrap|ufboot)", s)))
      return(list(type = "sh_alrt_ufboot", source = report_path))
    if (any(grepl("(ultrafast bootstrap|ufboot).*[/].*sh-alrt", s)))
      return(list(type = "ufboot_sh_alrt", source = report_path))
    if (any(grepl("numbers in parentheses.*ultrafast bootstrap", s)) &&
        !any(grepl("/", s, fixed = TRUE)))
      return(list(type = "ufboot", source = report_path))
  }
  # 我们的 build_gene_tree.py manifest 明确记录了两个检验，且仅有这两个。
  mf <- file.path(dirname(tree_path), "manifest.json")
  if (file.exists(mf) && requireNamespace("jsonlite", quietly = TRUE)) {
    m <- tryCatch(jsonlite::fromJSON(mf), error = function(e) NULL)
    if (!is.null(m) && identical(m$status, "completed") &&
        !is.null(m$tree$newick) && identical(basename(m$tree$newick), basename(tree_path)) &&
        isTRUE(m$settings$ufboot >= 1000) && isTRUE(m$settings$sh_alrt >= 1000))
      return(list(type = "sh_alrt_ufboot", source = mf))
  }
  # 不凭任意 slash 值推定检验类型；values 可以展示原始数值，但不能标为高支持。
  list(type = "raw", source = "unknown: no confirmed IQ-TREE support format")
}
node_support_table <- function(tree, fmt) {
  n <- length(tree$tip.label)
  labels <- if (is.null(tree$node.label)) rep("", tree$Nnode) else as.character(tree$node.label)
  if (length(labels) != tree$Nnode) die("Newick 内部节点标签数量与树不一致。")
  labels[is.na(labels)] <- ""
  d <- data.frame(node = n + seq_len(tree$Nnode), raw_support = labels,
                  sh_alrt = NA_real_, ufboot = NA_real_, bootstrap = NA_real_,
                  high_support = FALSE, value_available = FALSE, stringsAsFactors = FALSE)
  number <- "^[0-9]+(?:\\.[0-9]+)?$"
  for (i in seq_along(labels)) {
    parts <- trimws(strsplit(labels[i], "/", fixed = TRUE)[[1]])
    if (!length(parts) || any(!grepl(number, parts, perl = TRUE))) next
    v <- as.numeric(parts)
    if (any(v < 0 | v > 100)) next
    d$value_available[i] <- TRUE
    if (length(v) == 2L && fmt == "sh_alrt_ufboot") {
      d$sh_alrt[i] <- v[1]; d$ufboot[i] <- v[2]
    } else if (length(v) == 2L && fmt == "ufboot_sh_alrt") {
      d$ufboot[i] <- v[1]; d$sh_alrt[i] <- v[2]
    } else if (length(v) == 1L && fmt == "ufboot") {
      d$ufboot[i] <- v[1]
    } else if (length(v) == 1L && fmt == "sh_alrt") {
      d$sh_alrt[i] <- v[1]
    } else if (length(v) == 1L && fmt == "bootstrap") {
      d$bootstrap[i] <- v[1]
    }
    d$high_support[i] <- switch(fmt,
      sh_alrt_ufboot = isTRUE(d$sh_alrt[i] >= SH_ALRT_MIN && d$ufboot[i] >= UFBOOT_MIN),
      ufboot_sh_alrt = isTRUE(d$sh_alrt[i] >= SH_ALRT_MIN && d$ufboot[i] >= UFBOOT_MIN),
      ufboot = isTRUE(d$ufboot[i] >= UFBOOT_MIN),
      sh_alrt = isTRUE(d$sh_alrt[i] >= SH_ALRT_MIN),
      bootstrap = isTRUE(d$bootstrap[i] >= BOOTSTRAP_MIN), FALSE)
  }
  # 根节点没有对应的入枝，因此永远不将根标签当作高支持节点。
  root <- setdiff(unique(tree$edge[,1]), tree$edge[,2])
  d$high_support[d$node %in% root] <- FALSE
  d$value_available[d$node %in% root] <- FALSE
  d
}

support_note <- function(mode, fmt) {
  if (mode == "none") return(NULL)
  if (fmt == "raw") {
    if (mode == "values") return("Internal labels: raw numeric values (support type not verified).")
    return("Support markers omitted: support metric/order not verified.")
  }
  if (mode == "values") return(switch(fmt,
    sh_alrt_ufboot = "Internal values: SH-aLRT / UFBoot (%)",
    ufboot_sh_alrt = "Internal values: UFBoot / SH-aLRT (%)",
    ufboot = "Internal values: UFBoot (%)",
    sh_alrt = "Internal values: SH-aLRT (%)",
    bootstrap = "Internal values: bootstrap (%)"))
  criteria <- switch(fmt,
    sh_alrt_ufboot = paste0("SH-aLRT >= ", SH_ALRT_MIN, "% and UFBoot >= ", UFBOOT_MIN, "%"),
    ufboot_sh_alrt = paste0("SH-aLRT >= ", SH_ALRT_MIN, "% and UFBoot >= ", UFBOOT_MIN, "%"),
    ufboot = paste0("UFBoot >= ", UFBOOT_MIN, "%"),
    sh_alrt = paste0("SH-aLRT >= ", SH_ALRT_MIN, "%"),
    bootstrap = paste0("Bootstrap >= ", BOOTSTRAP_MIN, "%"))
  paste0(if (mode == "dots") "Dark markers: " else "Shown node values: ", criteria, ".")
}

make_plot <- function(tree, meta, support, cfg, palette, fmt, variant) {
  is_phylogram <- endsWith(variant, "_phylogram")
  layout <- if (startsWith(variant, "fan_")) "fan" else "circular"
  parameters <- list(tr = tree, layout = layout,
                     branch.length = if (is_phylogram) "branch.length" else "none",
                     color = BRANCH_COLOR, size = BRANCH_SIZE, ladderize = TRUE)
  if (layout == "fan") parameters$open.angle <- OPEN_ANGLE
  p <- do.call(ggtree::ggtree, parameters)
  d <- p$data
  if (!all(c("node", "parent", "x", "y", "isTip", "label") %in% names(d)))
    die("ggtree 返回的数据格式异常，无法安全添加标签。")
  if (anyDuplicated(d$node) || !setequal(as.character(d$label[d$isTip]), meta$tree_id))
    die("ggtree 树叶数量或名称不一致，已停止，避免丢失基因。")
  idx <- match(as.character(d$label), meta$tree_id)
  idx[!d$isTip] <- NA_integer_
  d$display_label <- meta$display_label[idx]
  d$color_group <- meta$color_group[idx]
  d$fontface <- meta$fontface[idx]
  d$highlight <- meta$highlight[idx]
  si <- match(d$node, support$node)
  d$raw_support <- support$raw_support[si]
  d$high_support <- support$high_support[si]
  d$value_available <- support$value_available[si]
  p$data <- d
  tips <- d[d$isTip, , drop = FALSE]
  nodes <- d[!d$isTip & d$parent != d$node, , drop = FALSE]
  if (any(!is.finite(tips$x)) || any(!is.finite(tips$y)))
    die("ggtree 生成非有限坐标，检查 Newick。")
  xmax <- max(d$x, na.rm = TRUE)
  xmin <- min(d$x, na.rm = TRUE)
  span <- xmax - xmin
  if (!is.finite(span) || span <= 0) die("绘图树的径向范围无效：", variant)
  n <- nrow(tips)
  # 124 tips 约 2.6 mm；更多 tips 缩小文字，但仍建议提高画布尺寸。
  label_size <- if (FONT_SIZE > 0) FONT_SIZE else max(1.55, min(3.4, 3.0 * sqrt(100/n)))
  dot_size <- min(TIP_DOT_SIZE, max(0.8, label_size * 0.65))
  ring_pad <- 0.018 * span
  label_offset <- 0.047 * span
  # 给最长标签更多径向空间；不会拉伸或变换枝长本身。
  pad <- max(LABEL_PADDING, max(nchar(tips$display_label), na.rm = TRUE) * 0.014 * label_size/2.5)
  tips$ring_x <- if (isTRUE(ALIGN_LABELS)) xmax + ring_pad else tips$x + ring_pad

  # 节点支持率图层：只标记实际有入枝的内部节点，不根据支持率修改/筛选树。
  if (cfg$support_mode == "dots") {
    ns <- nodes[!is.na(nodes$high_support) & nodes$high_support, , drop = FALSE]
    if (nrow(ns)) p <- p + ggplot2::geom_point(data = ns, ggplot2::aes(x = x, y = y),
      inherit.aes = FALSE, shape = 21, stroke = 0.18, size = SUPPORT_POINT_SIZE,
      color = "white", fill = "#344452", show.legend = FALSE)
  } else if (cfg$support_mode %in% c("values", "filtered")) {
    good <- if (cfg$support_mode == "filtered") nodes$high_support else nodes$value_available
    ns <- nodes[!is.na(good) & good, , drop = FALSE]
    if (nrow(ns)) p <- p + ggplot2::geom_text(data = ns,
      ggplot2::aes(x = x, y = y, label = raw_support), inherit.aes = FALSE,
      hjust = -0.10, vjust = -0.45, color = "#364451", family = FONT_FAMILY,
      size = SUPPORT_TEXT_SIZE, check_overlap = TRUE, show.legend = FALSE)
  }

  # geom_tiplab2 自动旋转圆形/扇形标签（包括左半圈可读方向修正）。
  labelmap <- if (isTRUE(COLOR_TEXT))
    ggplot2::aes(label = display_label, color = color_group, fontface = fontface) else
    ggplot2::aes(label = display_label, fontface = fontface)
  label_layer <- if (isTRUE(COLOR_TEXT))
    ggtree::geom_tiplab2(labelmap, align = ALIGN_LABELS, offset = label_offset,
      linetype = "dotted", linesize = 0.23, size = label_size, family = FONT_FAMILY,
      show.legend = FALSE) else
    ggtree::geom_tiplab2(labelmap, align = ALIGN_LABELS, offset = label_offset,
      linetype = "dotted", linesize = 0.23, size = label_size, family = FONT_FAMILY,
      color = "#283644", show.legend = FALSE)
  legend_labels <- names(palette)
  if (cfg$color_mode == "species") {
    map_idx <- match(legend_labels, names(GROUP_LABEL_MAP))
    has <- !is.na(map_idx)
    legend_labels[has] <- unname(GROUP_LABEL_MAP[map_idx[has]])
  }
  p <- p + label_layer +
    ggplot2::geom_point(data = tips, ggplot2::aes(x = ring_x, y = y, color = color_group),
                        inherit.aes = FALSE, size = dot_size, show.legend = TRUE) +
    ggplot2::scale_color_manual(values = palette, breaks = names(palette), labels = legend_labels,
      name = switch(cfg$color_mode, species = "Species", family = "Gene family", highlight = "Highlight"),
      na.translate = FALSE, drop = TRUE) +
    ggplot2::guides(color = ggplot2::guide_legend(nrow = max(1, ceiling(length(palette)/8)),
      byrow = TRUE, override.aes = list(size = 3.2))) +
    ggplot2::xlim(xmin - 0.005*span, xmax + (pad + 0.06)*span) +
    ggplot2::theme_void(base_family = FONT_FAMILY) +
    ggplot2::theme(legend.position = "bottom", legend.box = "horizontal",
      legend.title = ggplot2::element_text(size = 10, face = "bold"),
      legend.text = ggplot2::element_text(size = 9),
      legend.key = ggplot2::element_blank(),
      plot.background = ggplot2::element_rect(fill = "white", color = NA),
      plot.margin = ggplot2::margin(16, 16, 16, 16),
      plot.caption = ggplot2::element_text(size = 8, color = "#56626D", hjust = 0.5))
  if (isTRUE(SHOW_FIGURE_CAPTION)) {
    length_note <- if (is_phylogram)
      paste0("Branch lengths retained; max. display-root-to-tip distance = ",
        format(signif(span, 4), trim = TRUE), " input units. (No rerooting.)") else
      "Cladogram: branch lengths not to scale. (No rerooting.)"
    p <- p + ggplot2::labs(caption = paste(c(length_note, support_note(cfg$support_mode, fmt)), collapse = "\n"))
  }
  say("[INFO] ", variant, ": ", n, " tips; label size ", round(label_size, 2), " mm")
  p
}

device_available <- function(format) {
  if (format == "pdf") return(TRUE)
  if (format == "svg") return(requireNamespace("svglite", quietly = TRUE) || capabilities("cairo"))
  if (format == "png") return(requireNamespace("ragg", quietly = TRUE) || capabilities("cairo"))
  FALSE
}
save_plot <- function(p, path, format) {
  # 不使用 X11/Quartz 图形设备。输出完成前仅写临时文件。
  temp <- tempfile(pattern = ".plot_", tmpdir = dirname(path), fileext = paste0(".", format))
  on.exit(unlink(temp), add = TRUE)
  if (format == "pdf") {
    if (capabilities("cairo")) {
      grDevices::cairo_pdf(temp, width = PLOT_WIDTH, height = PLOT_HEIGHT,
        family = FONT_FAMILY, bg = "white")
    } else {
      grDevices::pdf(temp, width = PLOT_WIDTH, height = PLOT_HEIGHT,
        family = "Helvetica", useDingbats = FALSE, bg = "white")
    }
  } else if (format == "svg") {
    if (requireNamespace("svglite", quietly = TRUE)) {
      svglite::svglite(temp, width = PLOT_WIDTH, height = PLOT_HEIGHT, bg = "white")
    } else {
      grDevices::svg(temp, width = PLOT_WIDTH, height = PLOT_HEIGHT,
        family = FONT_FAMILY, bg = "white")
    }
  } else if (format == "png") {
    if (requireNamespace("ragg", quietly = TRUE)) {
      ragg::agg_png(temp, width = PLOT_WIDTH, height = PLOT_HEIGHT,
        units = "in", res = PNG_DPI, background = "white")
    } else {
      grDevices::png(temp, width = PLOT_WIDTH, height = PLOT_HEIGHT,
        units = "in", res = PNG_DPI, type = "cairo-png", bg = "white")
    }
  } else die("未知输出格式：", format)
  device_id <- grDevices::dev.cur()
  tryCatch(print(p), finally = grDevices::dev.off(device_id))
  if (!file.exists(temp) || is.na(file.info(temp)$size) || file.info(temp)$size <= 0)
    die("绘图文件没有成功生成：", path)
  if (file.exists(path) || !file.rename(temp, path)) die("无法安全保存：", path)
}

choose_output_dir <- function(base) {
  candidate <- base
  if (dir.exists(candidate)) {
    existing <- list.files(candidate, all.files = TRUE, no.. = TRUE)
    if (length(existing)) {
      stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
      candidate <- paste0(base, "_", stamp)
      i <- 2
      while (file.exists(candidate)) {
        candidate <- paste0(base, "_", stamp, "_", i)
        i <- i + 1
      }
    }
  }
  if (!dir.exists(candidate) && !dir.create(candidate, recursive = TRUE, showWarnings = FALSE))
    die("无法创建绘图输出目录：", candidate)
  normalizePath(candidate, mustWork = TRUE)
}

main <- function() {
  cfg <- parse_args()
  for (pkg in c("ape", "ggplot2", "ggtree"))
    if (!requireNamespace(pkg, quietly = TRUE)) die("缺少或无法加载 R 包：", pkg)
  # 加载绘图方法（不会安装或修改现有 R 环境）。
  suppressPackageStartupMessages({ library(ape); library(ggplot2); library(ggtree) })
  if (!is.finite(PLOT_WIDTH) || PLOT_WIDTH <= 0 || !is.finite(PLOT_HEIGHT) || PLOT_HEIGHT <= 0 ||
      !is.finite(PNG_DPI) || PNG_DPI <= 0 || !is.finite(OPEN_ANGLE) || OPEN_ANGLE <= 0 ||
      OPEN_ANGLE >= 180 || !is.finite(FONT_SIZE) || FONT_SIZE < 0 ||
      !is.finite(LABEL_PADDING) || LABEL_PADDING <= 0)
    die("绘图尺寸、分辨率、开口角度或标签参数不合法。")
  tree_path <- norm_path(cfg$tree)
  tree <- ape::read.tree(tree_path)
  if (is.null(tree) || inherits(tree, "multiPhylo") || !inherits(tree, "phylo"))
    die("输入必须包含一棵有效 Newick 树。")
  tips <- tree$tip.label
  if (length(tips) < 3 || any(!has_text(tips)) || anyDuplicated(tips))
    die("至少需要三个唯一且非空的树叶标签。")

  # 真实枝长必须有限且非负；无法验证时仅绘制拓扑版，绝不填造枝长。
  legitimate_lengths <- !is.null(tree$edge.length) && length(tree$edge.length) == nrow(tree$edge) &&
    all(is.finite(tree$edge.length)) && all(tree$edge.length >= 0) && any(tree$edge.length > 0)
  variants <- cfg$variants
  if (!legitimate_lengths) {
    removed <- variants[endsWith(variants, "_phylogram")]
    if (length(removed)) say("[WARN] 枝长缺失、全为零或不合法，跳过真实枝长图：", paste(removed, collapse=", "))
    variants <- variants[!endsWith(variants, "_phylogram")]
  }
  if (!length(variants)) die("没有可绘制的树形。")
  formats <- cfg$formats[vapply(cfg$formats, device_available, logical(1))]
  missed_formats <- setdiff(cfg$formats, formats)
  if (length(missed_formats)) say("[WARN] 缺少对应 Linux 无界面设备，跳过：",
    paste(missed_formats, collapse=", "), "；SVG 可安装 svglite；PNG 可安装 ragg。")
  if (!length(formats)) die("没有可用的图形输出设备。")
  meta <- prepare_metadata(tips, cfg, tree_path)
  palette <- make_palette(meta, cfg)
  sf <- support_format(cfg, tree_path)
  say("[INFO] Support format: ", sf$type, " (", sf$source, ")")
  if (sf$type == "raw" && cfg$support_mode %in% c("dots", "filtered"))
    say("[WARN] 无法确认支持率格式，跳过高支持标记；可通过 --support-format 明确指定。")
  st <- node_support_table(tree, sf$type)

  outbase <- if (nzchar(cfg$outdir)) norm_path(cfg$outdir, must = FALSE) else
    file.path(dirname(tree_path), "plots")
  outdir <- choose_output_dir(outbase)
  say("[INFO] 输出目录：", outdir)
  say("[INFO] 树叶：", length(tips), "；高亮：", sum(meta$highlight),
      "；高支持节点：", sum(st$high_support))
  log_path <- file.path(outdir, "plot.log")
  writeLines(c(paste("[INFO] Tree:", tree_path), paste("[INFO] Output:", outdir),
      paste("[INFO] Tip count:", length(tips)), paste("[INFO] Support:", sf$type, sf$source),
      paste("[INFO] Formats:", paste(formats, collapse = ",")),
      paste("[INFO] Skipped formats:", paste(missed_formats, collapse = ","))), log_path)
  write_tsv(meta, file.path(outdir, "plot_metadata.tsv"))
  write_tsv(st, file.path(outdir, "node_support.tsv"))
  write_tsv(data.frame(group = names(palette), color = unname(palette)),
            file.path(outdir, "palette.tsv"))
  settings <- c(tree_file = tree_path, input_md5 = unname(tools::md5sum(tree_path)),
    output = outdir, color_mode = cfg$color_mode, highlight = cfg$highlight,
    simplify_labels = cfg$simplify, support_mode = cfg$support_mode, support_format = sf$type,
    support_source = sf$source, high_support_nodes = sum(st$high_support),
    sh_alrt_min = SH_ALRT_MIN, ufboot_min = UFBOOT_MIN, bootstrap_min = BOOTSTRAP_MIN,
    n_tips = length(tips), branch_lengths_valid = legitimate_lengths,
    requested_variants = paste(cfg$variants, collapse = ","), variants = paste(variants, collapse = ","),
    requested_formats = paste(cfg$formats, collapse = ","), formats = paste(formats, collapse = ","),
    plot_width_in = PLOT_WIDTH, plot_height_in = PLOT_HEIGHT, png_dpi = PNG_DPI,
    open_angle = OPEN_ANGLE, font_family = FONT_FAMILY, font_size = FONT_SIZE,
    branch_size = BRANCH_SIZE, branch_color = BRANCH_COLOR, color_text = COLOR_TEXT,
    align_labels = ALIGN_LABELS, label_padding = LABEL_PADDING, tip_dot_size = TIP_DOT_SIZE,
    ggtree_version = as.character(utils::packageVersion("ggtree")),
    ggplot2_version = as.character(utils::packageVersion("ggplot2")),
    R_version = as.character(getRversion()), rerooted = FALSE)
  write_tsv(data.frame(parameter = names(settings), value = unname(settings)),
            file.path(outdir, "plot_settings.tsv"))
  writeLines(capture.output(sessionInfo()), file.path(outdir, "session_info.txt"))
  success <- character()
  errors <- character()
  for (v in variants) {
    p <- tryCatch(make_plot(tree, meta, st, cfg, palette, sf$type, v),
                  error = function(e) { errors <<- c(errors, paste(v, conditionMessage(e))); NULL })
    if (is.null(p)) next
    for (f in formats) {
      path <- file.path(outdir, paste0(v, ".", f))
      ok <- tryCatch({save_plot(p, path, f); TRUE}, error = function(e) {
        msg <- paste(basename(path), conditionMessage(e), sep = ": ")
        errors <<- c(errors, msg)
        say("[WARN] ", msg)
        FALSE
      })
      if (ok) {
        success <- c(success, basename(path))
        say("[OK] ", path)
      }
    }
    rm(p)
    invisible(gc())
  }
  write_tsv(data.frame(file = success), file.path(outdir, "outputs.tsv"))
  if (length(success)) cat(paste0("[OK] ", success), sep = "\n", file = log_path, append = TRUE)
  if (length(errors)) cat(paste0("[ERROR] ", errors), sep = "\n", file = log_path, append = TRUE)
  if (length(errors) || length(missed_formats)) {
    writeLines(c("partial", errors, paste0("skipped formats: ", paste(missed_formats, collapse = ","))),
               file.path(outdir, ".partial"))
    die("绘图未完全成功；已保留 ", length(success), " 个结果。查看 ", log_path)
  }
  if (!length(success)) die("没有成功输出任何图形。")
  # 若输入不支持真实枝长，允许拓扑图完成，但明确记录跳过项。
  writeLines(c("completed", paste0("files: ", length(success)),
    paste0("skipped variants: ", paste(setdiff(cfg$variants, variants), collapse = ","))),
    file.path(outdir, ".done"))
  say("[DONE] ", length(success), " 个图形：", outdir)
}

tryCatch(main(), error = function(e) {
  message("[ERR] ", conditionMessage(e))
  quit(save = "no", status = 1L)
})
