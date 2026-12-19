#!/usr/bin/env Rscript
# =============================================================================
# 12_plot_gene_tree.R —— 通用基因家族进化树绘图（ggtree | 独立运行 | Linux 无界面）
#
# 在 phylo/ 目录下运行：
#   Rscript scripts/12_plot_gene_tree.R
#
# 其他基因家族：修改顶部 TREE_FILE 后直接运行；不接受命令行参数。
# 每次在本次绘图目录自动生成中文 README.md。
#
# 可选注释表（TSV）：tree_id、species、family、display_label、highlight
# tree_id 必须对应 Newick 树叶。其余列任选；highlight 为 TRUE/FALSE。
# 脚本只读取树，不重新建树、不修改枝长、不自动定根。
# 拓扑版本仅在绘图时忽略枝长，不代表分化时间或距离。
# =============================================================================

# ============================= 用户参数区 ====================================
TREE_FILE <- "results/gene_tree/PDI/PDI.nwk"  # 输入 Newick 文件
HEADER_MAP <- ""                   # 空 = 自动寻找树文件同目录 header_map.tsv
GROUPS_TSV <- ""                   # 可选自定义注释表；family 模式需要 family 列
OUTPUT_DIR <- ""                   # 空 = 树文件同目录 plots/
COLOR_MODE <- "species"            # species / family / highlight
SIMPLIFY_LABELS <- TRUE             # 尝试去除可识别的数据库登录号后缀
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
PLOT_HEIGHT <- 16                   # 英寸
PNG_DPI <- 600                      # PNG 分辨率
FORMATS <- c("pdf", "svg", "png")    # 需要输出的图片格式
# 四种图名；可删去不需要的版本以节省输出时间。
PLOT_VARIANTS <- c("circular_phylogram", "circular_cladogram",
                   "fan_phylogram", "fan_cladogram")
SUPPORT_MODE <- "dots"              # dots / values / filtered / none
SUPPORT_FORMAT <- "auto"            # auto / sh_alrt_ufboot / ufboot_sh_alrt /
                                    # ufboot / sh_alrt / bootstrap / raw
SH_ALRT_MIN <- 80                   # SH-aLRT 高支持率阈值（%）
UFBOOT_MIN <- 95                    # UFBoot 高支持率阈值（%）
BOOTSTRAP_MIN <- 70                 # 仅显式指定传统 bootstrap 时采用
SUPPORT_POINT_SIZE <- 1.15          # 高支持节点色点大小
SUPPORT_TEXT_SIZE <- 1.9            # 节点支持率数值字号
# auto 优先检查同目录 IQ-TREE 报告；未能确认格式时不擅自按双检验解释。
SHOW_FIGURE_CAPTION <- TRUE         # 是否显示图注（枝长及支持率解释）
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
if (length(script_arg) != 1L) stop("请使用 Rscript scripts/12_plot_gene_tree.R 运行。")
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

read_config <- function() {
  if (length(commandArgs(trailingOnly = TRUE)))
    die("不接受命令行参数；请修改脚本顶部参数区后运行 Rscript scripts/12_plot_gene_tree.R。")
  cfg <- list(
    tree = TREE_FILE, header_map = HEADER_MAP, groups = GROUPS_TSV,
    outdir = OUTPUT_DIR, color_mode = COLOR_MODE,
    highlight = HIGHLIGHT_SPECIES, support_mode = SUPPORT_MODE,
    support_format = SUPPORT_FORMAT, formats = FORMATS,
    variants = PLOT_VARIANTS, simplify = SIMPLIFY_LABELS)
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
    say("[WARN] ", sum(meta$species == "Unassigned"), " 个树叶物种未知；请按需配置 SPECIES_COLORS 或 groups.tsv。")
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
  # 我们的 12_build_gene_tree.py manifest 明确记录了两个检验，且仅有这两个。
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

run_plot <- function(cfg, tree_path, outdir, report) {
  report$stage <- "dependencies"
  for (pkg in c("ape", "ggplot2", "ggtree"))
    if (!requireNamespace(pkg, quietly = TRUE)) die("缺少或无法加载 R 包：", pkg)
  # 加载绘图方法（不会安装或修改现有 R 环境）。
  suppressPackageStartupMessages({ library(ape); library(ggplot2); library(ggtree) })
  if (!is.finite(PLOT_WIDTH) || PLOT_WIDTH <= 0 || !is.finite(PLOT_HEIGHT) || PLOT_HEIGHT <= 0 ||
      !is.finite(PNG_DPI) || PNG_DPI <= 0 || !is.finite(OPEN_ANGLE) || OPEN_ANGLE <= 0 ||
      OPEN_ANGLE >= 180 || !is.finite(FONT_SIZE) || FONT_SIZE < 0 ||
      !is.finite(LABEL_PADDING) || LABEL_PADDING <= 0)
    die("绘图尺寸、分辨率、开口角度或标签参数不合法。")
  report$stage <- "tree_validation"
  tree <- ape::read.tree(tree_path)
  if (is.null(tree) || inherits(tree, "multiPhylo") || !inherits(tree, "phylo"))
    die("输入必须包含一棵有效 Newick 树。")
  tips <- tree$tip.label
  if (length(tips) < 3 || any(!has_text(tips)) || anyDuplicated(tips))
    die("至少需要三个唯一且非空的树叶标签。")

  report$n_tips <- length(tips)
  # 真实枝长必须有限且非负；无法验证时仅绘制拓扑版，绝不填造枝长。
  legitimate_lengths <- !is.null(tree$edge.length) && length(tree$edge.length) == nrow(tree$edge) &&
    all(is.finite(tree$edge.length)) && all(tree$edge.length >= 0) && any(tree$edge.length > 0)
  variants <- cfg$variants
  if (!legitimate_lengths) {
    removed <- variants[endsWith(variants, "_phylogram")]
    if (length(removed)) say("[WARN] 枝长缺失、全为零或不合法，跳过真实枝长图：", paste(removed, collapse=", "))
    variants <- variants[!endsWith(variants, "_phylogram")]
  }
  report$variants <- variants
  report$branch_lengths_valid <- legitimate_lengths
  if (!length(variants)) die("没有可绘制的树形。")
  formats <- cfg$formats[vapply(cfg$formats, device_available, logical(1))]
  missed_formats <- setdiff(cfg$formats, formats)
  if (length(missed_formats)) say("[WARN] 缺少对应 Linux 无界面设备，跳过：",
    paste(missed_formats, collapse=", "), "；SVG 可安装 svglite；PNG 可安装 ragg。")
  report$formats <- formats
  if (!length(formats)) die("没有可用的图形输出设备。")
  report$stage <- "metadata"
  meta <- prepare_metadata(tips, cfg, tree_path)
  palette <- make_palette(meta, cfg)
  sf <- support_format(cfg, tree_path)
  say("[INFO] Support format: ", sf$type, " (", sf$source, ")")
  if (sf$type == "raw" && cfg$support_mode %in% c("dots", "filtered"))
    say("[WARN] 无法确认支持率格式，跳过高支持标记；可修改顶部 SUPPORT_FORMAT 明确指定。")
  st <- node_support_table(tree, sf$type)
  report$meta <- meta
  report$palette <- palette
  report$support <- st
  report$support_format <- sf

  say("[INFO] 树叶：", length(tips), "；高亮：", sum(meta$highlight),
      "；高支持节点：", sum(st$high_support))
  log_path <- file.path(outdir, "plot.log")
  writeLines(c(paste("[INFO] Tree:", tree_path), paste("[INFO] Output:", outdir),
      paste("[INFO] Tip count:", length(tips)), paste("[INFO] Support:", sf$type, sf$source),
      paste("[INFO] Formats:", paste(formats, collapse = ",")),
      paste("[INFO] Skipped formats:", paste(missed_formats, collapse = ","))), log_path)
  report$stage <- "metadata_output"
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
    support_point_size = SUPPORT_POINT_SIZE, support_text_size = SUPPORT_TEXT_SIZE,
    show_figure_caption = SHOW_FIGURE_CAPTION,
    header_map = if (nzchar(cfg$header_map)) norm_path(cfg$header_map) else file.path(dirname(tree_path), "header_map.tsv"),
    groups_tsv = if (nzchar(cfg$groups)) norm_path(cfg$groups) else file.path(dirname(tree_path), "groups.tsv"),
    ape_version = as.character(utils::packageVersion("ape")),
    ggtree_version = as.character(utils::packageVersion("ggtree")),
    ggplot2_version = as.character(utils::packageVersion("ggplot2")),
    R_version = as.character(getRversion()), rerooted = FALSE)
  report$settings <- settings
  write_tsv(data.frame(parameter = names(settings), value = unname(settings)),
            file.path(outdir, "plot_settings.tsv"))
  writeLines(capture.output(sessionInfo()), file.path(outdir, "session_info.txt"))
  report$stage <- "rendering"
  success <- character()
  errors <- character()
  for (v in variants) {
    p <- tryCatch(make_plot(tree, meta, st, cfg, palette, sf$type, v),
                  error = function(e) {
                    errors <<- c(errors, paste(v, conditionMessage(e)))
                    report$errors <- errors; NULL })
    if (is.null(p)) next
    for (f in formats) {
      path <- file.path(outdir, paste0(v, ".", f))
      ok <- tryCatch({save_plot(p, path, f); TRUE}, error = function(e) {
        msg <- paste(basename(path), conditionMessage(e), sep = ": ")
        errors <<- c(errors, msg)
        report$errors <- errors
        say("[WARN] ", msg)
        FALSE
      })
      if (ok) {
        success <- c(success, basename(path))
        report$success <- success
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
    report$status <- "partial"
    die("绘图未完全成功；已保留 ", length(success), " 个结果。查看 ", log_path)
  }
  if (!length(success)) die("没有成功输出任何图形。")
  report$stage <- "finished"
  report$status <- "completed"
}


write_plot_readme <- function(outdir, tree_path, cfg, report) {
  # 不依赖额外 R 包；所有数值来自本次运行，缺失信息明确标注。
  md <- function(x) {
    x <- as.character(x)
    x[is.na(x)] <- "未取得"
    x <- gsub("|", "&#124;", x, fixed = TRUE)
    gsub("[\r\n]", " ", x)
  }
  shown <- function(x, missing = "未取得") {
    if (is.null(x) || !length(x) || all(is.na(x))) missing else paste(x, collapse = ", ")
  }
  lines <- c("# 基因家族进化树绘图报告", "",
    "由 12_plot_gene_tree.R 自动生成。只在脚本顶部修改参数；直接运行 Rscript scripts/12_plot_gene_tree.R。",
    "本脚本仅可视化输入树，不重新建树、不重估枝长、不会自动定根。", "",
    "## 1. 本次绘图信息", "")
  add <- function(...) lines <<- c(lines, ...)
  add_table <- function(headers, rows) {
    line <- function(x) paste0("| ", paste(md(x), collapse = " | "), " |")
    add(line(headers), line(rep("---", length(headers))),
        if (length(rows)) vapply(rows, line, character(1)) else character(), "")
  }
  status_text <- c(running = "运行中", completed = "绘图完成",
                   partial = "部分成功", failed = "失败")
  add_table(c("项目", "实际值"), list(
    c("状态", unname(status_text[report$status])), c("阶段", report$stage),
    c("开始时间", report$started_at), c("结束时间", shown(report$finished_at)),
    c("耗时（秒）", shown(report$elapsed_seconds)),
    c("输入 Newick", tree_path), c("输入 MD5", shown(report$input_md5)),
    c("本次目录", outdir), c("树叶数量", shown(report$n_tips)),
    c("真实枝长可用", shown(report$branch_lengths_valid)),
    c("成功图片数", length(report$success)), c("R 版本", as.character(getRversion()))))
  add("## 2. 本次设置与数据来源", "")
  settings <- c(tree_file = tree_path, header_map = cfg$header_map, groups_tsv = cfg$groups,
    output = outdir, color_mode = cfg$color_mode, highlight = cfg$highlight,
    simplify_labels = cfg$simplify, support_mode = cfg$support_mode,
    requested_support_format = cfg$support_format,
    requested_variants = paste(cfg$variants, collapse = ","),
    requested_formats = paste(cfg$formats, collapse = ","),
    sh_alrt_min = SH_ALRT_MIN, ufboot_min = UFBOOT_MIN, bootstrap_min = BOOTSTRAP_MIN,
    plot_width_in = PLOT_WIDTH, plot_height_in = PLOT_HEIGHT, png_dpi = PNG_DPI,
    open_angle = OPEN_ANGLE, font_family = FONT_FAMILY, font_size = FONT_SIZE,
    branch_size = BRANCH_SIZE, branch_color = BRANCH_COLOR, color_text = COLOR_TEXT,
    align_labels = ALIGN_LABELS, label_padding = LABEL_PADDING, tip_dot_size = TIP_DOT_SIZE,
    support_point_size = SUPPORT_POINT_SIZE, support_text_size = SUPPORT_TEXT_SIZE,
    show_figure_caption = SHOW_FIGURE_CAPTION, rerooted = FALSE)
  if (!is.null(report$settings)) settings[names(report$settings)] <- report$settings
  settings["species_colors"] <- paste(paste(names(SPECIES_COLORS), SPECIES_COLORS, sep = "="), collapse = "; ")
  settings["group_label_map"] <- paste(paste(names(GROUP_LABEL_MAP), GROUP_LABEL_MAP, sep = "="), collapse = "; ")
  add_table(c("参数", "本次设置"), lapply(names(settings), function(k)
    c(k, if (nzchar(settings[[k]])) settings[[k]] else "空（自动查找或未指定）")))
  add("- font_size 为 0 时按树叶数量自动计算；dpi 仅影响 PNG 像素数。",
      "- 输入路径相对于 phylo/；输出目录非空时使用 plots_时间戳（或自定义目录加时间戳），不覆盖历史结果。",
      "- header_map.tsv、groups.tsv 为空配置时自动查找输入树同目录的文件；groups.tsv 为可选输入，不是绘图输出。", "")
  add("### 实际分组与配色", "")
  if (!is.null(report$meta)) {
    add(paste0("高亮树叶：", sum(report$meta$highlight),
               "；未知物种：", sum(report$meta$species == "Unassigned"), "。"), "")
    actual_size <- if (FONT_SIZE > 0) FONT_SIZE else max(1.55, min(3.4, 3.0 * sqrt(100/nrow(report$meta))))
    add(paste0("本次树叶字号：", round(actual_size, 2), " mm（按树叶数量自动计算或使用显式设置）。"), "")
    counts <- table(report$meta$color_group)
    add_table(c("实际颜色组", "树叶数", "颜色"), lapply(names(counts), function(k)
      c(k, unname(counts[k]), unname(report$palette[k]))))
  } else add("尚未得到分组结果。", "")
  add("### 内部节点支持率", "")
  if (!is.null(report$support)) {
    add_table(c("项目", "结果"), list(
      c("确认的格式", report$support_format$type), c("识别来源", report$support_format$source),
      c("内部节点数（含显示根）", nrow(report$support)),
      c("可显示原始数值的节点数（不含根）", sum(report$support$value_available)),
      c("满足本次阈值的节点数（不含根）", sum(report$support$high_support))))
  } else add("尚未取得节点支持率。", "")
  add("- SH-aLRT 与 UFBoot 是不同的支持率检验；双检验的高支持节点需同时达到本次阈值。",
      "- auto 会检查同目录 IQ-TREE 报告，必要时参考匹配的建树 manifest；不能确认时标为 raw，不擅自解释斜线数值。",
      "- dots = 标记高支持节点；values = 显示可用原始数值；filtered = 仅显示高支持节点数值；none = 不显示。",
      "- 节点支持率为空不是 0；根节点没有入枝，不作为高支持节点；高支持率也不等于百分之百正确。", "")
  add("## 3. 四种树形与图片实际生成状态", "")
  variant_desc <- c(circular_phylogram = "完整圆形，保留输入枝长；用于查看相对进化距离",
    circular_cladogram = "完整圆形，枝长不按比例；突出分支拓扑",
    fan_phylogram = "带开口的扇形，保留输入枝长；兼顾枝长和标签布局",
    fan_cladogram = "带开口的扇形，枝长不按比例；突出分支关系与标签")
  add_table(c("树形", "用途"), lapply(names(variant_desc), function(k) c(k, variant_desc[[k]])))
  format_desc <- c(pdf = "矢量图，论文投稿与高清查看", svg = "矢量图，适合 Illustrator/Inkscape 编辑",
    png = "位图，适合 PPT、Word 和预览")
  add_table(c("格式", "用途"), lapply(names(format_desc), function(k) c(k, format_desc[[k]])))
  add(paste0("本次 PNG 设定：", PLOT_WIDTH, " × ", PLOT_HEIGHT,
    " 英寸，", PNG_DPI, " dpi；若生成成功，名义尺寸为 ",
    round(PLOT_WIDTH * PNG_DPI), " × ", round(PLOT_HEIGHT * PNG_DPI), " 像素。"), "")
  picture_rows <- list()
  for (v in cfg$variants) for (f in cfg$formats) {
    file <- paste0(v, ".", f)
    state <- if (file %in% report$success) "成功生成" else if (!is.null(report$variants) && !v %in% report$variants)
      "跳过（枝长不可用）" else if (!is.null(report$formats) && !f %in% report$formats)
      "跳过（无可用设备）" else if (report$status == "running") "尚未生成" else "未成功生成"
    picture_rows[[length(picture_rows) + 1L]] <- c(file, state, variant_desc[[v]], format_desc[[f]])
  }
  add_table(c("请求的文件", "实际状态", "树形", "格式用途"), picture_rows)
  add("- 未配置的变体或格式不会生成。枝长缺失时可只完成拓扑版；若缺少所请求的图形设备或绘制失败，运行会报告失败。",
      "- phylogram 保留枝长（IQ-TREE 蛋白树通常是每位点预期替换数）；cladogram 只体现拓扑，不可据此比较进化距离或分化时间。",
      "- 外圈引导线和标签对齐仅为美观，不改变原树；输入树未明确生物学定根时不要把显示根理解成祖先。", "")
  add("## 4. 辅助文件说明", "")
  support_files <- c("node_support.tsv" = "内部节点的原始支持率、解析值及高支持判定",
    "outputs.tsv" = "成功生成的图片文件名清单",
    "palette.tsv" = "实际分组与对应十六进制色值",
    "plot.log" = "绘图日志；包含成功记录、错误和警告",
    "plot_metadata.tsv" = "树叶名称映射、物种、家族、显示标签与高亮信息",
    "plot_settings.tsv" = "本次实际参数、软件版本、树文件校验信息",
    "session_info.txt" = "R 版本、操作系统和已加载软件包信息")
  add_table(c("文件", "实际状态", "用途"), c(lapply(names(support_files), function(k) {
    path <- file.path(outdir, k)
    c(k, if (file.exists(path) && isTRUE(file.info(path)$size > 0)) "已生成" else "尚未生成或为空",
      support_files[[k]])
  }), list(c("README.md", "本文件", "中文绘图报告"),
            c(".done", if (report$status == "completed") "报告完成后写入" else "不写入",
              "隐藏的完成标记，记录跳过的树形"),
            c(".partial", if (report$status %in% c("partial", "failed")) "报告完成后写入" else "不写入",
              "隐藏的失败/部分完成标记"))))
  add("## 5. TSV 字段详细说明", "")
  schemas <- list(
    "plot_metadata.tsv" = c(tree_id = "与 Newick 完全一致的树叶 ID", original_id = "FASTA 原始 ID",
      original_header = "完整原始表头；无映射表时回退至树叶名称", species = "物种前缀或自定义物种",
      family = "人工注释的基因家族，默认 Unassigned", display_label = "最终显示标签（不改变 tree_id）",
      highlight = "是否突出显示 TRUE/FALSE", fontface = "bold 或 plain",
      color_group = "实际用于着色的分组"),
    "node_support.tsv" = c(node = "ape 的内部节点编号，并非基因 ID", raw_support = "Newick 原始节点标签",
      sh_alrt = "确认格式后解析的 SH-aLRT (%)", ufboot = "确认格式后解析的 UFBoot (%)",
      bootstrap = "确认传统 Bootstrap 格式后解析的百分比", high_support = "是否满足本次阈值（根节点为 FALSE）",
      value_available = "是否存在 0–100 的可显示数值（根节点为 FALSE；不代表检验类型已确认）"),
    "palette.tsv" = c(group = "实际颜色组", color = "十六进制色值"),
    "outputs.tsv" = c(file = "成功完成的图片文件名"),
    "plot_settings.tsv" = c(parameter = "参数名（含实际支持率格式、版本与请求/实际输出等）", value = "本次记录值"))
  for (k in names(schemas)) {
    add(paste0("### ", k), "")
    fields <- schemas[[k]]
    add_table(c("字段", "含义"), lapply(names(fields), function(n) c(n, fields[[n]])))
  }
  add("## 6. 物种、序列名称及自定义分组", "",
      "- 优先按 header_map.tsv 的 tree_id 匹配原始 ID；缺失项用 Newick 树叶 ID。",
      "- 物种自动识别使用 SPECIES_COLORS 的前缀，最长匹配优先；不能识别为 Unassigned，不自动推断物种学名。",
      "- SIMPLIFY_LABELS 为 TRUE 时尝试去除明确识别的 UniProt 或 XP/NP/YP/WP/AP/ZP 登录号后缀；不覆盖所有数据库登录号。",
      "- 例如 DrPdia3NP_001186666.1 自动识别 Dr 为物种分组，显示名可简化为 DrPdia3；重名则恢复原 ID，必要时追加序号。",
      "- 自定义 groups.tsv 必须包含唯一且非空的 tree_id，精确对应 Newick；可选 species、family、display_label、highlight。",
      "- 非空自定义字段覆盖自动规则，未匹配的额外 ID 被忽略；highlight 接受 TRUE/FALSE、1/0、yes/no，空值保留自动高亮。",
      "- COLOR_MODE 可设为 species（物种）、family（需要有效家族注释）或 highlight（突出目标）。", "",
      "## 7. 警告、失败与使用建议", "")
  add(if (length(report$warnings)) paste0("- ", md(unique(report$warnings))) else "- 尚无已记录警告。")
  add(if (length(report$errors)) paste0("- 错误：", md(unique(report$errors))) else "- 尚无已记录错误。")
  add("", "- 论文中若需要展示枝长，优先使用 phylogram 的 PDF 或 SVG；仅展示拓扑和家族聚类时可选择 cladogram。",
      "- 需要更改字体、颜色、画布或支持率阈值时，修改脚本顶部参数重新运行；不要将生成的 TSV 当作配置文件。",
      "- README 与 outputs.tsv 仅记录本次目录的结果；保留原始树文件、plot_settings.tsv、plot_metadata.tsv 和 session_info.txt 便于复现。", "")
  temp <- file.path(outdir, ".README.tmp")
  on.exit(unlink(temp), add = TRUE)
  writeLines(enc2utf8(lines), temp, useBytes = TRUE)
  if (!file.rename(temp, file.path(outdir, "README.md"))) die("无法写入 README.md：", outdir)
}

main <- function() {
  cfg <- read_config()
  tree_path <- norm_path(cfg$tree)
  outbase <- if (nzchar(cfg$outdir)) norm_path(cfg$outdir, must = FALSE) else
    file.path(dirname(tree_path), "plots")
  outdir <- choose_output_dir(outbase)
  say("[INFO] 输出目录：", outdir)
  report <- new.env(parent = emptyenv())
  report$status <- "running"
  report$stage <- "initialization"
  report$started_at <- format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")
  report$input_md5 <- unname(tools::md5sum(tree_path))
  report$warnings <- report$errors <- report$success <- character()
  start <- Sys.time()
  log_path <- file.path(outdir, "plot.log")
  writeLines(c(paste("[INFO] Tree:", tree_path), paste("[INFO] Output:", outdir)), log_path)
  write_plot_readme(outdir, tree_path, cfg, report)
  problem <- tryCatch({
    withCallingHandlers(run_plot(cfg, tree_path, outdir, report),
      message = function(m) {
        msg <- conditionMessage(m)
        if (startsWith(msg, "[WARN]")) report$warnings <- c(report$warnings, trimws(msg))
      },
      warning = function(w) report$warnings <- c(report$warnings, conditionMessage(w)))
    NULL
  }, error = function(e) e, interrupt = function(e) e)
  if (!is.null(problem)) {
    report$status <- if (length(report$success)) "partial" else "failed"
    report$errors <- unique(c(report$errors, conditionMessage(problem)))
  }
  report$finished_at <- format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")
  report$elapsed_seconds <- round(as.numeric(difftime(Sys.time(), start, units = "secs")), 2)
  if (length(report$warnings)) cat(paste0("[WARN] ", unique(report$warnings)), sep = "\n", file = log_path, append = TRUE)
  if (length(report$errors)) cat(paste0("[ERROR] ", unique(report$errors)), sep = "\n", file = log_path, append = TRUE)
  # 即使遇到中途失败，也保留实际成功的文件清单；不宣称未完成的图已成功。
  write_tsv(data.frame(file = report$success), file.path(outdir, "outputs.tsv"))
  write_plot_readme(outdir, tree_path, cfg, report)
  if (report$status == "completed") {
    writeLines(c("completed", paste0("files: ", length(report$success)),
      paste0("skipped variants: ", paste(setdiff(cfg$variants, report$variants), collapse = ","))),
      file.path(outdir, ".done"))
    say("[DONE] ", length(report$success), " 个图形：", outdir)
  } else {
    writeLines(c(report$status, report$errors,
      paste0("skipped formats: ", paste(if (is.null(report$formats)) character() else setdiff(cfg$formats, report$formats), collapse = ","))),
      file.path(outdir, ".partial"))
    if (inherits(problem, "interrupt")) quit(save = "no", status = 130L)
    if (!is.null(problem)) die(conditionMessage(problem))
    die("绘图未完全成功，请检查 README.md 和 plot.log。")
  }
}

tryCatch(main(), error = function(e) {
  message("[ERR] ", conditionMessage(e))
  quit(save = "no", status = 1L)
})
