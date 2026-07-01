#!/usr/bin/env Rscript
# plot_eRegulon_topic_venn.R
# 4-way Venn diagrams for Topics 3, 11, 19, 10:
#   (A) Unique TF names per topic — element names shown inside each region
#   (B) eRegulon names per topic   — counts + percentages only (too many for labels)
# Outputs: figures/scenicplus/topic_venn_TFs.pdf/png
#           figures/scenicplus/topic_venn_eRegulons.pdf/png

suppressPackageStartupMessages({
  library(ggVennDiagram)
  library(ggplot2)
  library(dplyr)
})

BASE   <- file.path(path.expand("~"), "Documents/Coding/BPTF_scDataset/pySCENIC")
DT_DIR <- file.path(BASE, "output/diff_topics")
FIG    <- file.path(BASE, "figures/scenicplus")
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

TOPICS <- c("Topic3", "Topic11", "Topic19", "Topic10")
SET_COLS <- c("Topic3"="#E41A1C", "Topic11"="#4DAF4A", "Topic19"="#984EA3", "Topic10"="#377EB8")

# ── Load data ─────────────────────────────────────────────────────────────────
er_tf <- read.csv(file.path(DT_DIR, "eRegulon_TF_per_topic.csv"),
                  stringsAsFactors = FALSE)
er_all <- read.csv(file.path(DT_DIR, "eRegulon_per_topic.csv"),
                   stringsAsFactors = FALSE)

tf_sets <- lapply(TOPICS, function(t) sort(unique(er_tf$TF[er_tf$Topic == t])))
names(tf_sets) <- TOPICS

er_sets <- lapply(TOPICS, function(t) sort(unique(er_all$eRegulon[er_all$Topic == t])))
names(er_sets) <- TOPICS

cat("TF set sizes:\n");    for(t in TOPICS) cat(sprintf("  %s: %d\n", t, length(tf_sets[[t]])))
cat("eRegulon set sizes:\n"); for(t in TOPICS) cat(sprintf("  %s: %d\n", t, length(er_sets[[t]])))

# ── A. TF Venn with element labels ────────────────────────────────────────────
make_tf_venn <- function(set_list, title_txt) {
  v  <- Venn(set_list)
  d  <- process_data(v)

  reg_poly  <- ggVennDiagram:::get_shape_regionedge(d)        # X,Y for polygons
  set_path  <- ggVennDiagram:::get_shape_setedge(d)           # X,Y for borders
  set_lbl   <- ggVennDiagram:::get_shape_setlabel(d)          # X,Y + name for set names
  reg_cnt   <- venn_region(d)                                 # id, item (list), count

  # Join region polygon coords with region items
  reg_poly2 <- dplyr::left_join(reg_poly, reg_cnt[, c("id","count")], by = "id")

  # Build label positions with text
  reg_lbl_pos <- ggVennDiagram:::get_shape_regionlabel(d)
  reg_lbl_pos <- dplyr::left_join(reg_lbl_pos[, c("id","X","Y")],
                                   reg_cnt[, c("id","item","count")], by = "id")
  reg_lbl_pos$label_txt <- sapply(seq_len(nrow(reg_lbl_pos)), function(i) {
    items <- sort(unlist(reg_lbl_pos$item[[i]]))
    n <- length(items)
    if (n == 0) return("")
    if (n <= 10) {
      chunks <- split(items, ceiling(seq_along(items) / 2))
      paste(sapply(chunks, paste, collapse = ", "), collapse = "\n")
    } else {
      paste0("n=", n)
    }
  })

  ggplot(mapping = aes(x = X, y = Y)) +
    geom_polygon(data = reg_poly2, aes(group = id, fill = count), color = NA, alpha = 0.75) +
    geom_path(data = set_path, aes(group = id), color = "grey35", linewidth = 0.7) +
    geom_text(data = set_lbl,     aes(label = name), size = 3.8, fontface = "bold") +
    geom_text(data = reg_lbl_pos, aes(label = label_txt),
              size = 2.5, lineheight = 0.85, color = "black") +
    scale_fill_gradient(low = "white", high = "steelblue3") +
    coord_equal() +
    labs(title = title_txt) +
    theme_void() +
    theme(
      plot.title      = element_text(hjust = 0.5, face = "bold", size = 11,
                                     margin = margin(b = 6)),
      legend.position = "none"
    )
}

p_tf <- make_tf_venn(tf_sets, "TFs per topic (Topics 3, 10, 11, 19)")
ggsave(file.path(FIG, "topic_venn_TFs.pdf"), p_tf, width = 9, height = 7.5, device = "pdf")
ggsave(file.path(FIG, "topic_venn_TFs.png"), p_tf, width = 9, height = 7.5, dpi = 300)
cat("Saved: topic_venn_TFs.pdf/png\n")

# ── B. eRegulon Venn (counts + percent) ──────────────────────────────────────
make_er_venn <- function(set_list, title_txt) {
  ggVennDiagram(set_list, label = "both", label_alpha = 0,
                set_size = 4, label_size = 3.5, edge_size = 0.7) +
    scale_fill_gradient(low = "white", high = "steelblue3") +
    labs(title = title_txt) +
    theme(
      plot.title      = element_text(hjust = 0.5, face = "bold", size = 11),
      legend.position = "none"
    )
}

p_er <- make_er_venn(er_sets, "eRegulons per topic (Topics 3, 10, 11, 19)")
ggsave(file.path(FIG, "topic_venn_eRegulons.pdf"), p_er, width = 8, height = 7, device = "pdf")
ggsave(file.path(FIG, "topic_venn_eRegulons.png"), p_er, width = 8, height = 7, dpi = 300)
cat("Saved: topic_venn_eRegulons.pdf/png\n")

# ── Print intersection tables ─────────────────────────────────────────────────
cat("\n=== TF intersections ===\n")
tf_union <- Reduce(union, tf_sets)
tf_mat   <- sapply(tf_sets, function(s) as.integer(tf_union %in% s))
rownames(tf_mat) <- tf_union

shared_all <- rownames(tf_mat)[rowSums(tf_mat) == 4]
cat("TFs shared by all 4 topics:\n  ", paste(shared_all, collapse = ", "), "\n\n")

pairs <- combn(TOPICS, 2, simplify = FALSE)
for (pr in pairs) {
  unique_shared <- setdiff(intersect(tf_sets[[pr[1]]], tf_sets[[pr[2]]]),
                           Reduce(union, tf_sets[setdiff(TOPICS, pr)]))
  all_shared    <- intersect(tf_sets[[pr[1]]], tf_sets[[pr[2]]])
  cat(sprintf("  %s ∩ %s (all): %s\n", pr[1], pr[2], paste(all_shared, collapse = ", ")))
}

cat("\n=== Topic-unique TFs ===\n")
for (t in TOPICS) {
  others <- Reduce(union, tf_sets[setdiff(TOPICS, t)])
  unique_tfs <- setdiff(tf_sets[[t]], others)
  cat(sprintf("  %s only: %s\n", t, if (length(unique_tfs) > 0) paste(unique_tfs, collapse = ", ") else "(none)"))
}

cat("\n=== eRegulon intersections ===\n")
shared_er_all <- Reduce(intersect, er_sets)
cat("eRegulons shared by all 4 topics:\n")
cat(paste(" ", sort(shared_er_all), collapse = "\n"), "\n")

cat("\n=== Topic-unique eRegulons ===\n")
for (t in TOPICS) {
  others <- Reduce(union, er_sets[setdiff(TOPICS, t)])
  uniq   <- setdiff(er_sets[[t]], others)
  cat(sprintf("  %s only (%d): %s\n", t, length(uniq),
              if (length(uniq) > 0) paste(sort(uniq), collapse = ", ") else "(none)"))
}

cat("\nDone.\n")
