library(dplyr)
library(ggplot2)
library(stringr)
library(reshape2)
library(GGally)
library(ggpubr)

# ================================
# INPUT AND OUTPUT DIRECTORIES
# ================================
## --------------------------------------------------------------- bootstrap --
## Find the repository root (the folder that holds data_required/) by walking
## up from wherever R happens to be, so this script runs from the root, from
## its own folder, or from RStudio's Source button, with no absolute path.
local({
  root <- "."
  for (i in 1:5) {
    if (dir.exists(file.path(root, "data_required"))) break
    root <- file.path(root, "..")
  }
  assign("ROOT", normalizePath(root, winslash = "/"), envir = globalenv())
})

data_dir <- file.path(ROOT, "data_required")
if (!dir.exists(data_dir)) {
  stop("Missing input folder: ", normalizePath(data_dir, mustWork = FALSE))
}

## Anchored to the repository root, not to the working directory. A relative
## path here writes wherever R happens to be, so running this after another
## figure script - which may have left R in that figure's folder - drops the
## heatmaps into the wrong output folder.
base_path <- file.path(ROOT, "output/figures_02_03/heatmaps")
dir.create(base_path, showWarnings = FALSE, recursive = TRUE)

# ================================
# LOAD DATA
# ================================
input_file <- file.path(data_dir, "polyQ_dataset.RData")
if (!file.exists(input_file)) {
  stop("Input file not found: ", normalizePath(input_file, mustWork = FALSE))
}
load(input_file)

if (!exists("polyQ_dataset")) {
  stop("The file must contain an object named 'polyQ_dataset'.")
}

# (filter sigma but keeping STOP codons just for illustration)

df_filtered <- polyQ_dataset %>%
  filter(sigma_norm_iqr < 0.35 | Mut == "*")

df_filtered <- df_filtered %>%
  filter(ID != "WT")

# ================================
# DEFINE PEPTIDE AND AA VECTOR
# ================================
wt_seq <- unlist(strsplit("ATLEKLMKAFESLKSF", ''))
peptide_seq_pos <- paste0(wt_seq, "\n", seq_along(wt_seq)+1)
positions <- seq_along(wt_seq)+1
vectorAA <- c("G","A","V","L","M","I","F","Y","W","K","R","D","E","S","T","C","N","Q","H","P","*")

# ================================
# FIXED HEATMAP LIMITS
# ================================
min_score <- -6
max_score <- 2
cols <- c(
  colorRampPalette(c("brown3", "grey95"))(round((-min_score/(max_score-min_score))*100)),
  "grey95",
  colorRampPalette(c("grey95","darkblue"))(round((max_score/(max_score-min_score))*100))
)

# ================================
# LOOP OVER POLYQ LENGTHS AND POLYP STATUS
# ================================

polyQ_lengths <- sort(unique(df_filtered$polyQ_length))

for(q_len in polyQ_lengths){
  
  df_q <- df_filtered %>% filter(polyQ_length == q_len)
  polyP_statuses <- unique(df_q$polyP_status)
  
  for(status in polyP_statuses){
    
    df_sub <- df_q %>% filter(polyP_status == status)
    if(nrow(df_sub) == 0) next
    
    # Define folder and library name
    folder_name <- paste0("polyQ_", q_len, "_polyP_", status)
    lib_name <- folder_name  # <-- fix missing lib_name
    dir.create(file.path(base_path, folder_name), showWarnings = FALSE)
    
    # ----------------------
    # ADD SYNONYMOUS ROW
    # ----------------------
    syn_df <- data.frame(
      aa_seq = paste(wt_seq, collapse=""),
      WT_AA = wt_seq,
      Mut = wt_seq,
      Pos = positions,
      sigma = 0,
      fitness_norm_to_each_own = 0,
      ID = "syn",
      mean_count = NA,
      p.adjust = 0,
      polyQ_length = q_len,
      polyP_status = status,
      stringsAsFactors = FALSE
    )
    
    heatmap_df <- bind_rows(df_sub, syn_df)
    heatmap_df$WT <- ifelse(heatmap_df$ID == "syn", "WT", "")
    heatmap_df$Comb_mut <- ""
    
    # ================================
    # 1. HEATMAP
    # ================================
    p_heatmap <- ggplot(heatmap_df) +
      geom_tile(aes(Pos, factor(Mut, levels = rev(vectorAA)), fill = fitness_norm_to_each_own),
                color = "white", size = 1) +
      geom_text(aes(Pos, Mut, label = WT), size = 3) +
      geom_text(aes(Pos, Mut, label = Comb_mut),
                color = "black", size = 3, nudge_x = 0.26, nudge_y = 0.32, angle = 45, fontface = "bold") +
      theme_minimal(base_size = 24) +
      labs(x = "", y = "Mutant amino acid\n", fill = "Nucleation\nScore") +
      theme(
        legend.title = element_text(size = 24, face = "bold"),
        legend.text  = element_text(size = 24),
        axis.title   = element_text(size = 36),
        axis.text    = element_text(size = 24),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.ticks.y = element_blank(),
        axis.ticks.length = unit(0, "cm"),
        axis.text.x = element_blank(),
        legend.position = "right",
        plot.margin = margin(5,5,5,5)
      ) +
      scale_y_discrete(expand = c(0,0)) +
      scale_x_continuous(expand = c(0,0)) +
      scale_fill_gradientn(colours = cols, limits = c(min_score, max_score), na.value = "grey60")
    
    ggsave(file.path(base_path, folder_name, paste0("p_heatmap_fitness_", q_len, "_", status, ".jpg")),
           plot = p_heatmap + theme(legend.position="none"), width = 15, height = 8, dpi = 300)
    
    p_heatmap <- p_heatmap +
      theme(
        legend.title = element_text(face = "plain"),
        legend.text  = element_text(face = "plain")
      )
    
    legend_only <- cowplot::get_legend(p_heatmap)
    ggsave(file.path(base_path, folder_name, paste0("legend_fitness_", q_len, "_", status, ".jpg")),
           plot = ggplot() + theme_void() + annotation_custom(legend_only),
           width = 4, height = 6, dpi = 300)
    
    # ================================
    # 2. VIOLIN PLOTS
    # ================================
    # Violin per position
    subsp_median_df <- df_sub %>% group_by(Pos) %>% summarise(median_p = median(fitness_norm_to_each_own, na.rm=TRUE))
    heatmap_df <- left_join(heatmap_df, subsp_median_df, by="Pos")
    
    p_violin_p <- ggplot(heatmap_df, aes(x = as.factor(Pos), y = fitness_norm_to_each_own)) +
      geom_hline(yintercept = 0, size = 0.1) +
      geom_violin(scale = "width", size = 0.2, aes(fill = median_p)) +
      geom_boxplot(width = 0.15, outlier.shape = NA, size = 0.2) +
      scale_x_discrete(
        breaks = positions,
        labels = peptide_seq_pos,
        expand = c(0,0)
      ) +
      scale_y_continuous(
        n.breaks = 3,
        labels = scales::label_number(accuracy = 1))+
      theme_bw() +
      labs(x = "", y = "Median\nNS", fill = "Median") +
      theme(axis.title.y = element_text(size = 24, margin = margin(r = 30)),
            axis.text.y  = element_text(size = 26, margin = margin(r = 15)),
            axis.text.x = element_text(size = 26),
            plot.margin  = margin(t = 5, r = 10, b = 5, l = 20),
            legend.position = "none") +
      scale_fill_gradientn(colours = cols, limits = c(min_score, max_score), na.value = "grey60")
    
    ggsave(file.path(base_path, folder_name, paste0("p_violin_position_", q_len, "_", status, ".jpg")),
           plot = p_violin_p, width = 15, height = 2, dpi = 300)
    
    # Violin per mutant
    subsm_median_df <- df_sub %>% group_by(Mut) %>% summarise(median_m = median(fitness_norm_to_each_own, na.rm=TRUE))
    heatmap_df <- left_join(heatmap_df, subsm_median_df, by="Mut")
    
    p_violin_m <- ggplot(heatmap_df, aes(x = factor(Mut, levels = rev(vectorAA)), y = fitness_norm_to_each_own)) +
      geom_hline(yintercept = 0, size = 0.1) +
      geom_violin(scale = "width", size = 0.2, aes(fill = median_m)) +
      geom_boxplot(width = 0.15, outlier.shape = NA, size = 0.2) +
      scale_x_discrete() +
      scale_y_continuous(
        n.breaks = 4,
        labels = scales::label_number(accuracy = 1)
      ) +
      theme_bw() +
      labs(x = "", y = "", fill = "Median") +
      theme(axis.title.x = element_text(size=20),
            axis.text.x = element_text(size=26),
            axis.text.y = element_blank(),
            legend.position = "none") +
      scale_fill_gradientn(colours = cols, limits = c(min_score, max_score), na.value = "grey60") +
      coord_flip()
    
    ggsave(file.path(base_path, folder_name, paste0("p_violin_mut_", q_len, "_", status, ".jpg")),
           plot = p_violin_m, width = 2, height = 8, dpi = 300)
    
    # ================================
    # 3. FDR CATEGORIZATION & HEATMAP
    # ================================
    heatmap_df$FDR_0.1_category <- "WT-like"
    heatmap_df$FDR_0.1_category[heatmap_df$p.adjust < 0.1 & heatmap_df$fitness_norm_to_each_own < 0] <- "NS- 10%"
    heatmap_df$FDR_0.1_category[heatmap_df$p.adjust < 0.1 & heatmap_df$fitness_norm_to_each_own > 0] <- "NS+ 10%"
    heatmap_df$FDR_0.1_category <- factor(heatmap_df$FDR_0.1_category,
                                          levels=c("NS- 10%", "WT-like", "NS+ 10%"))
    df_sub$FDR_0.1_category <- heatmap_df$FDR_0.1_category[1:nrow(df_sub)]
    
    colors_fdr <- c("NS- 10%"="#DF9292", "WT-like"="#F2F2F2", "NS+ 10%"="#7979BE")
    
    # Heatmap FDR
    
    p_heatmap_fdr <- ggplot(heatmap_df) +
      geom_tile(
        aes(Pos, factor(Mut, levels = rev(vectorAA)), fill = FDR_0.1_category),
        color = "white", size = 1
      ) +
      geom_text(
        aes(Pos, Mut, label = WT),
        size = 3
      ) +
      theme_minimal(base_size = 24) +
      labs(
        x = "",
        y = "Mutant amino acid\n"
      ) +
      theme(
        axis.title = element_text(size = 36),
        axis.text = element_text(size = 24),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.ticks.y = element_blank(),
        axis.ticks.length = unit(0, "cm"),
        plot.margin = margin(5,5,5,5),
        legend.position = "none"
      ) +
      scale_y_discrete(expand = c(0,0)) +
      scale_x_continuous(
        breaks = positions,
        labels = peptide_seq_pos,
        expand = c(0,0)
      ) +
      scale_fill_manual(values = colors_fdr)
    
    ggsave(
      file.path(
        base_path,
        folder_name,
        paste0("p_heatmap_FDR_", q_len, "_", status, ".jpg")
      ),
      plot = p_heatmap_fdr,
      width = 15,
      height = 8,
      dpi = 300
    )
    
    # --- Count per position ---
    categories_fdr <- heatmap_df %>%
      group_by(Pos, FDR_0.1_category) %>%
      summarise(Freq=n(), .groups="drop")
    
    p_categories_fdr <- ggplot(categories_fdr,
                               aes(x = factor(Pos),
                                   y = Freq,
                                   fill = FDR_0.1_category)) +
      
      geom_bar(stat = "identity",
               position = "stack",
               width = 0.8,
               alpha = 0.8) +
      
      scale_x_discrete(
        breaks = positions,
        labels = peptide_seq_pos,
        expand = c(0,0)
      ) +
      scale_y_continuous(breaks = seq(0, 20, by = 10)) +
      scale_fill_manual(values = colors_fdr) +
      
      theme_bw() +
      
      labs(
        x = "",
        y = "Counts\n",
        fill = "Nucleation FDR"
      ) +
      
      theme(
        legend.position = "none",
        axis.title.y = element_text(size = 24),
        axis.text.y = element_text(size = 26),
        axis.text.x = element_text(size = 26)
      )
    
    ggsave(
      file.path(base_path, folder_name,
                paste0("p_categories_FDR_", q_len, "_", status, ".jpg")),
      plot = p_categories_fdr,
      width = 15,
      height = 2,
      dpi = 300
    )
    
    # --- Count per mutant ---
    categories_fdr_mut <- heatmap_df %>%
      group_by(Mut, FDR_0.1_category) %>%
      summarise(Freq=n(), .groups="drop")
    
    p_categories_fdr_mut <- ggplot(categories_fdr_mut, aes(x=factor(Mut, levels=rev(vectorAA)), y=Freq, fill=FDR_0.1_category)) +
      geom_bar(stat="identity", position="stack", width=0.8, alpha=0.8) +
      scale_fill_manual(values=colors_fdr) +
      coord_flip() +
      theme_bw() +
      labs(x="", y=NULL, fill="Nucleation FDR") +
      theme(legend.position="none",
            axis.title.y = element_blank(),
            axis.text.y = element_blank(),
            axis.ticks.y = element_line(),
            axis.text.x=element_text(size=26))
    
    ggsave(file.path(base_path, folder_name, paste0("p_categories_FDR_byMut_counts_", q_len, "_", status, ".jpg")),
           plot = p_categories_fdr_mut, width = 2, height = 8, dpi = 300)
    
    # --- Overall stacked frequency plot ---
    freq_overall <- df_sub %>%
      group_by(FDR_0.1_category) %>%
      summarise(Count=n(), .groups="drop") %>%
      mutate(Percentage = 100*Count/sum(Count))
    
    p_stack_overall <- ggplot(freq_overall, aes(x=lib_name, y=Percentage, fill=FDR_0.1_category)) +
      geom_bar(stat="identity", width=0.5) +
      geom_text(aes(label=paste0(round(Percentage,1), "%")), position=position_stack(vjust=0.5), size=6) +
      scale_fill_manual(values=colors_fdr) +
      theme_bw() +
      labs(x="", y="Frequency (%)", fill="Category (FDR=0.1)") +
      theme(legend.position="none",
            axis.text.x=element_text(size=26),
            axis.text.y=element_text(size=24),
            axis.title.x=element_text(size=26),
            axis.title.y=element_text(size=24))
    
    ggsave(file.path(base_path, folder_name, paste0("p_overall_variant_freq_FDR_0.1_", lib_name, "_percent_vertical.jpg")),
           plot = p_stack_overall, width = 5, height = 6, dpi = 300)
    
    # --- Frequency by WT amino acid ---
    freq_by_WT <- df_sub %>%
      group_by(WT_AA, FDR_0.1_category) %>%
      summarise(Count=n(), .groups="drop") %>%
      group_by(WT_AA) %>%
      mutate(RelFreq = Count/sum(Count))
    
    freq_by_WT$FDR_0.1_category <- factor(freq_by_WT$FDR_0.1_category, levels=c("NS- 10%", "WT-like","NS+ 10%"))
    
    p_stack_WT <- ggplot(freq_by_WT, aes(x=WT_AA, y=RelFreq, fill=FDR_0.1_category)) +
      geom_bar(stat="identity", width=0.7) +
      scale_fill_manual(values=colors_fdr) +
      scale_y_continuous(limits=c(0,1), breaks=c(0,0.5,1)) +
      theme_bw() +
      labs(x=paste0("WT amino acid (", lib_name, ")"), y="Frequency", fill="Category (FDR=0.1)") +
      theme(legend.position="none",
            axis.text.x=element_text(size=26),
            axis.text.y=element_text(size=24),
            axis.title.x=element_text(size=26),
            axis.title.y=element_text(size=24))
    
    ggsave(file.path(base_path, folder_name, paste0("p_variant_freq_by_WT_FDR_0.1_", lib_name, "_relfreq.jpg")),
           plot = p_stack_WT, width = 10, height = 6, dpi = 300)
    
    # --- Legend only for FDR categories ---
    # Create the legend plot
    legend_plot <- ggplot(
      data.frame(
        Category = factor(
          c("NS- 10%", "WT-like", "NS+ 10%"),
          levels = c("NS- 10%", "WT-like", "NS+ 10%")
        ),
        x = 1:3,
        y = 1
      ),
      aes(x = x, y = y, fill = Category)
    ) +
      geom_point(
        shape = 22,
        size = 8,
        color = NA
      ) +
      scale_fill_manual(values = colors_fdr) +
      guides(
        fill = guide_legend(
          title = "Category (FDR=0.1)",
          override.aes = list(
            shape = 22,
            size = 8,
            color = NA
          )
        )
      ) +
      theme_void() +
      theme(
        legend.position = "right",
        legend.title = element_text(size = 30, face = "bold"),
        legend.text = element_text(size = 38),
        plot.margin = margin(0, 0, 0, 0)
      )
    
    # Extract ONLY the legend
    legend_grob <- cowplot::get_legend(legend_plot)
    
    legend_grob
    
    # Save ONLY the legend
    ggsave(
      file.path(base_path, "legend_FDR_0.1.jpg"),
      plot = legend_grob,
      width = 4.5,
      height = 4,
      dpi = 300,
      bg = "white"
    )
    
  }  # end polyP status
}  # end polyQ length

