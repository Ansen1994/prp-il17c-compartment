# =============================================================================
# R/theme_nature.R — Nature 期刊标准绘图主题 + 项目配色
#
# 配色（用户指定，11 色柔和粉蓝灰系）：
#   #D9F0FA 极浅蓝    #EDE7F6 浅紫      #C7D6E6 浅蓝灰
#   #8FB7E3 中蓝      #FFD1E1 浅粉      #BDBDBD 中灰
#   #D0D0D0 浅灰      #E5E5E5 极浅灰    #F8BBD0 粉
#   #90A4AE 深蓝灰    #B3E5FC 浅青
#
# Nature 规范：
#   单栏 89 mm，1.5 栏 120 mm，双栏 183 mm
#   最小字号 5 pt（正文 7 pt），Arial/Helvetica
#   轴/刻度线 0.25–0.5 pt，数据线 0.5–1 pt
#   300 dpi 以上（照片 300，线图 600）
# =============================================================================

# ---- 调色板 ----------------------------------------------------------------
NATURE_PAL <- c(
  pale_blue   = "#D9F0FA",
  pale_purple = "#EDE7F6",
  blue_grey_l = "#C7D6E6",
  mid_blue    = "#8FB7E3",
  pale_pink   = "#FFD1E1",
  grey_mid    = "#BDBDBD",
  grey_light  = "#D0D0D0",
  grey_pale   = "#E5E5E5",
  pink        = "#F8BBD0",
  blue_grey_d = "#90A4AE",
  pale_cyan   = "#B3E5FC"
)

#' 取颜色（带默认回退，避免拼错名字时报错）
npal <- function(name, n = NULL) {
  if (!is.null(n)) {
    base <- unname(NATURE_PAL)
    if (n <= length(base)) return(base[seq_len(n)])
    return(grDevices::colorRampPalette(base)(n))
  }
  NATURE_PAL[[name]]
}

# ---- 项目语义色（固定映射，全图统一）--------------------------------------
PAL_TREATMENT <- c(
  "control"      = NATURE_PAL[["pale_cyan"]],    # 健康对照
  "responder"    = NATURE_PAL[["pink"]],         # 应答
  "nonresponder" = NATURE_PAL[["blue_grey_d"]]   # 不答
)

PAL_COHORT <- c(
  "Healthy" = NATURE_PAL[["pale_cyan"]],
  "PRP"     = NATURE_PAL[["pink"]]
)

PAL_COMPARTMENT <- c(
  "Epidermis" = NATURE_PAL[["mid_blue"]],
  "Dermis"    = NATURE_PAL[["blue_grey_d"]]
)

PAL_DEG <- c(
  "Up"   = NATURE_PAL[["pink"]],
  "Down" = NATURE_PAL[["mid_blue"]],
  "NS"   = NATURE_PAL[["grey_pale"]]
)

# ---- Nature 主题 ------------------------------------------------------------
#' @param base_size 基础字号（pt）。成图 7 pt，配合适当画布尺寸即可。
#' @param grid 是否保留网格线（Nature 通常不要；散点/箱线图用 FALSE）
theme_nature <- function(base_size = 7, grid = FALSE) {
  th <- ggplot2::theme_classic(base_size = base_size, base_family = "Arial") +
    ggplot2::theme(
      # 文本
      text             = ggplot2::element_text(colour = "black"),
      axis.text        = ggplot2::element_text(colour = "black", size = base_size),
      axis.title       = ggplot2::element_text(colour = "black", size = base_size + 0.5),
      plot.title       = ggplot2::element_text(face = "bold", size = base_size + 1,
                                               hjust = 0, margin = ggplot2::margin(b = 3)),
      plot.subtitle    = ggplot2::element_text(size = base_size - 0.5, colour = "grey25",
                                               hjust = 0, margin = ggplot2::margin(b = 4)),
      # 轴线：细、黑
      axis.line        = ggplot2::element_line(linewidth = 0.35, colour = "black"),
      axis.ticks       = ggplot2::element_line(linewidth = 0.35, colour = "black"),
      axis.ticks.length = ggplot2::unit(1.2, "pt"),
      # 图例：无边框、紧凑
      legend.title     = ggplot2::element_text(size = base_size, face = "plain"),
      legend.text      = ggplot2::element_text(size = base_size - 0.5),
      legend.key.size  = ggplot2::unit(7, "pt"),
      legend.key       = ggplot2::element_blank(),
      legend.background = ggplot2::element_blank(),
      legend.margin    = ggplot2::margin(0, 0, 0, 0),
      # 分面标题：Nature 风格用粗体小块
      strip.background = ggplot2::element_rect(fill = "white", colour = NA),
      strip.text       = ggplot2::element_text(face = "bold", size = base_size,
                                               margin = ggplot2::margin(1, 0, 1, 0)),
      plot.margin      = ggplot2::margin(4, 4, 2, 2),
      plot.background  = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA)
    )
  if (grid) {
    th <- th + ggplot2::theme(
      panel.grid.major = ggplot2::element_line(linewidth = 0.2, colour = "grey92"),
      panel.grid.minor = ggplot2::element_blank()
    )
  } else {
    th <- th + ggplot2::theme(
      panel.grid = ggplot2::element_blank()
    )
  }
  th
}

# ---- 发散色标（保持配色体系）------------------------------------------------
#' z-score / 相关系数用的双向色标：#8FB7E3 → 白 → #F8BBD0
scale_fill_nature_div <- function(midpoint = 0, limits = NULL, name = NULL) {
  ggplot2::scale_fill_gradient2(
    low = NATURE_PAL[["mid_blue"]], mid = "#FFFFFF", high = NATURE_PAL[["pink"]],
    midpoint = midpoint, limits = limits, name = name, space = "Lab"
  )
}

scale_colour_nature_div <- function(midpoint = 0, limits = NULL, name = NULL) {
  ggplot2::scale_colour_gradient2(
    low = NATURE_PAL[["mid_blue"]], mid = "#FFFFFF", high = NATURE_PAL[["pink"]],
    midpoint = midpoint, limits = limits, name = name, space = "Lab"
  )
}

# ---- 保存（按 Nature 尺寸，单位 mm）----------------------------------------
#' @param width_mm 89（单栏）/ 120（1.5 栏）/ 183（双栏）
save_nature <- function(plot, path, width_mm = 89, height_mm = 60, dpi = 600) {
  ensure_dir(dirname(path))
  ggplot2::ggsave(
    filename = path, plot = plot,
    width = width_mm, height = height_mm, units = "mm",
    dpi = dpi, bg = "white", limitsize = FALSE
  )
  gsub("\\\\", "/", normalizePath(path, winslash = "/", mustWork = TRUE))
}

# ---- 面板标签（a/b/c，粗体 8 pt）-------------------------------------------
#' 给 patchwork 组合图加 Nature 风格面板标签
add_panel_tags <- function(p, size = 8) {
  patchwork::plot_annotation(
    tag_levels = "a", tag_prefix = "", tag_suffix = "",
    theme = ggplot2::theme(
      plot.tag = ggplot2::element_text(face = "bold", size = size, family = "Arial"),
      plot.tag.position = c(0, 1)
    )
  ) & p
}
