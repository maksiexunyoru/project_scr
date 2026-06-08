#!/usr/bin/env Rscript
library(tidyverse)
library(data.table)
library(future.apply)
library(GenomicRanges)
library(susieR)
library(coloc)
library(argparse)
library(RColorBrewer)
library(ggrepel)

parser <- ArgumentParser()
parser$add_argument("--gwas", type = "character")
parser$add_argument("--eqtl", type = "character")
parser$add_argument("--out_prefix", type = "character")
parser$add_argument("--pvalue_threshold", type = "double", default = 1e-3)
parser$add_argument("--gwas_num", type = "double")
parser$add_argument("--eqtl_num", type = "double")
parser$add_argument("--bfile", type = "character")
args <- parser$parse_args()

gwas_file = args$gwas
eqtl_file = args$eqtl
out_prefix = args$out_prefix
pvalue_threshold = args$pvalue_threshold
bfile = args$bfile
setwd("/share/nas3/wanghj/project/zx-20240523-709_gwas_600poplar/susie_coloc")
# eqtl_file = "/share/nas3/wanghj/project/zx-20240523-709_gwas_600poplar/susie_coloc/eqtl/cis-eqtl.1e+06_0.01_modelLINEARM-Leaf.txt"
# gwas_file = "/share/nas3/wanghj/project/zx-20240523-709_gwas_600poplar/susie_coloc/GWAS_SNP/leaf/LP-LM.assoc.txt"
# out_prefix = "/share/nas3/wanghj/project/zx-20240523-709_gwas_600poplar/susie_coloc/M-Leaf_LP"
# args$gwas_num = 210
# args$eqtl_num = 106
# bfile = "/share/nas3/wanghj/project/zx-20240523-709_gwas_600poplar/susie_coloc/vcf/M-Leaf"



# 1. 加载 GWAS (保留完整数据以便提取局部区间)
gwas_full <- fread(gwas_file) |>
  mutate(snp_id = gsub("S", "", rs), chr = as.character(chr)) |>
  select(snp_id, chr, ps, beta, se, p_wald, af) |>
  dplyr::rename(pos = ps)
  
# 筛选显著位点用来定义 Locus (这里用 sig 只是为了定区间)
sig_gwas <- gwas_full[p_wald < 0.01] |> setDT()

# eqtl_all <- fread(eqtl_file, sep = "\t",select = c("variant_id", "phenotype_id", "beta", "beta_se", "p-value"))
# cols <- c("beta", "beta_se", "p-value")
# eqtl_all[, snp_id := gsub("Chr0|Chr", "", variant_id)]
# eqtl_all[, snp_id := gsub(":", "_", snp_id)]
# eqtl_all[, c("chr", "pos") := tstrsplit(snp_id, "_")]
# eqtl_all[, pos := as.integer(pos)]
# eqtl_all[, chr := as.character(chr)]

# eqtl_all[, (cols) := lapply(.SD, as.numeric), .SDcols = cols] 
# setnames(eqtl_all, c("phenotype_id", "beta_se", "p-value"), c("gene", "se", "p_value"))
# eqtl_all <- eqtl_all[, .(snp_id, chr, pos, gene, beta, se, p_value)]


eqtl_all <- fread(eqtl_file, sep = "\t")
eqtl_all[, snp_id := gsub("Chr0|Chr", "", SNP)]
eqtl_all[, snp_id := gsub(":", "_", snp_id)]
eqtl_all[, c("chr", "pos") := tstrsplit(snp_id, "_")]
eqtl_all[, pos := as.integer(pos)]
eqtl_all[, chr := as.character(chr)]
eqtl_all[, se := beta / `t-stat` ]

setnames(eqtl_all, "p-value","p_value")
eqtl_all <- eqtl_all[, .(snp_id, chr, pos, gene, beta, se, p_value)]

eqtl_sig <- eqtl_all[get('p_value') < pvalue_threshold]


setorder(sig_gwas, chr, pos)

sig_gwas[, locus_id := cumsum(
  c(TRUE, chr[-1] != chr[-.N] | pos[-1] - pos[-.N] > 1e5)
)]

locus_table <- sig_gwas[, .(
  chr    = chr[1],
  center = pos[which.min(p_wald)]
), by = locus_id]

window <- 1e5
locus_table[, `:=`(
  start = pmax(center - window, 1L),
  end   = center + window
)]

gwas_gr <- GRanges(
  seqnames = locus_table$chr,
  ranges   = IRanges(locus_table$start, locus_table$end)
)

eqtl_gr <- GRanges(
  seqnames = eqtl_sig$chr,
  ranges   = IRanges(eqtl_sig$pos, eqtl_sig$pos),
  gene     = eqtl_sig$gene
)

hits <- findOverlaps(gwas_gr, eqtl_gr)
job_queue <- data.table(
  chr   = as.character(seqnames(gwas_gr)[queryHits(hits)]),
  start = start(gwas_gr)[queryHits(hits)],
  end   = end(gwas_gr)[queryHits(hits)],
  gene  = eqtl_gr$gene[subjectHits(hits)]
)

job_queue <- unique(job_queue)
locus_tasks <- split(
  job_queue,
  paste(job_queue$chr, job_queue$start, job_queue$end)
)

screening_file = paste0(out_prefix, "_candidates_screen.txt")
if (!file.exists(screening_file)) {

  plan(multicore, workers = 12)

  screening_results <- future_lapply(locus_tasks, function(locus_df) {
      chr_i <- locus_df$chr[1]
      start <- locus_df$start[1]
      end   <- locus_df$end[1]

      g_local <- gwas_full[chr == chr_i & pos >= start & pos <= end]
      if (nrow(g_local) < 10) return(data.table())

      res_list <- list()

      for (target_gene in unique(locus_df$gene)) {

        e_local <- eqtl_sig[gene == target_gene & chr == chr_i & pos >= start & pos <= end]
        common  <- intersect(g_local$snp_id, e_local$snp_id)
        if (length(common) < 5) next

        g_sub <- g_local[match(common, snp_id)]
        e_sub <- e_local[match(common, snp_id)]

        maf  <- pmin(g_sub$af, 1 - g_sub$af)

        d1 <- list(snp = common, beta = g_sub$beta, varbeta = g_sub$se^2, MAF = maf, N = args$gwas_num, type = "quant")
        d2 <- list(snp = common, beta = e_sub$beta, varbeta = e_sub$se^2, MAF = maf, N = args$eqtl_num, type = "quant")

        res <- tryCatch(coloc.abf(d1, d2), error = function(e) NULL)
        
        if(!is.null(res)) {
        res_list[[target_gene]] <- as.list(c(
          chr = chr_i,
          start = start,
          end   = end,
          Gene  = target_gene,
          res$summary))
        }
      }
      
      return(rbindlist(res_list))
  },future.seed = TRUE, future.globals = FALSE, future.packages = "coloc")

  screening_df <- rbindlist(screening_results)
  candidates <- screening_df[PP.H4.abf > 0.3]
  write.table(candidates, screening_file, sep = "\t", row.names = FALSE, quote = FALSE)
} else {
  candidates <- fread(screening_file)
}


susie_file = paste0(out_prefix, "_candidates_susie.txt")
if(!dir.exists("ld")) dir.create("ld")
if (!file.exists(susie_file)) {
# 确保临时文件夹存在
  plan(multicore, workers = 10)
  refinement_results <- future_lapply(seq_len(nrow(candidates)), function(i) {
      row <- candidates[i, ]
      gene_id <- row$Gene
      pos_start <- row$start
      
      # 提取数据
      curr_gwas <- gwas_full[chr == row$chr & pos >= as.numeric(row$start) & pos <= as.numeric(row$end)]
      curr_eqtl <- eqtl_all[gene == gene_id & chr == row$chr & pos >= as.numeric(row$start) & pos <= as.numeric(row$end)]
      
      merged <- merge(curr_gwas, curr_eqtl, by = c("chr", "pos"), suffixes = c(".g", ".e"))
      if(nrow(merged) < 10) return(NULL)
      
      # 文件名唯一化
      temp_snps <- paste0("ld/temp_snps_", gene_id, "_",i , ".txt")
      temp_ld_prefix <- paste0("ld/temp_ld_", gene_id, "_", i)
      temp_ld_file <- paste0(temp_ld_prefix, ".ld")
      
      # 计算 LD
      # if(!file.exists(temp_ld_file)) {
      write.table(merged[, .(snp_id.g)], temp_snps, quote=FALSE, row.names=FALSE, col.names=FALSE)
      shell_cmd <- paste0("plink --bfile ", bfile, " --extract ", temp_snps, " --r square --out ", temp_ld_prefix, " --allow-extra-chr")
      system(shell_cmd, ignore.stdout = TRUE)
      # }
      
      ld_matrix <- as.matrix(fread(temp_ld_file))
      rownames(ld_matrix) <- colnames(ld_matrix) <- merged$snp_id.g
      ld_matrix[is.na(ld_matrix)] <- 0
      lambda <- 0.1
      ld_matrix <- (1 - lambda) * ld_matrix + lambda * diag(nrow(ld_matrix))

      result <- tryCatch({
          res_gwas <- susie_rss(bhat = merged$beta.g, shat = merged$se.g, R = ld_matrix, 
                                n = args$gwas_num, check_fullrank = FALSE)
          res_eqtl <- susie_rss(bhat = merged$beta.e, shat = merged$se.e, R = ld_matrix, 
                                n = args$eqtl_num, check_fullrank = FALSE)
          
          res_susie <- coloc.susie(res_gwas, res_eqtl)
          res_susie$summary
      }, error = function(e) return(NULL))
      
      return(result)
      
  }, future.seed = TRUE, future.globals = F, future.packages = c("coloc", "susieR", "data.table"))

  # --- 关键合并步骤 ---
  names(refinement_results) <- candidates$Gene # 必须给列表加上名字
  final_df <- rbindlist(lapply(refinement_results, as.data.table), idcol = "Gene", fill = TRUE)

  final_candidates <- final_df[PP.H4.abf > 0.5]

  setorder(final_candidates, -PP.H4.abf)
  write.table(final_candidates, susie_file, sep = "\t", row.names = FALSE, quote = FALSE)
} else {
  final_candidates <- fread(susie_file)
}




plot_dir = paste0(out_prefix, "_locus_plots")
if(!dir.exists(plot_dir)) dir.create(plot_dir)
target_genes <- unique(final_candidates[, Gene])

for (target_gene in target_genes) {  
  gene_eqtl_all <- eqtl_all[gene == target_gene, .(snp_id, p_value, chr, pos)]  

  target_chr <- gene_eqtl_all$chr[1]
  start_pos <- min(gene_eqtl_all$pos) - 1e5
  end_pos <- max(gene_eqtl_all$pos) + 1e5

  gene_gwas_all <- gwas_full[chr == target_chr & pos >= start_pos & pos <= end_pos, .(snp_id, p_value = p_wald, chr, pos)]  

  lead_snp <- final_candidates[Gene == target_gene][order(-PP.H4.abf)][1, hit1]

  merged_data <- merge(gene_gwas_all, gene_eqtl_all, by = "snp_id") |>
    dplyr::rename(p_value.g = p_value.x, p_value.e = p_value.y, chr = chr.x, pos = pos.x)  |>
    select(snp_id, p_value.g, p_value.e, chr, pos)

  plot_snps = paste0("ld/", target_gene, "_", start_pos,"_",end_pos,"_plot.snps")
  plot_ld = paste0("ld/", target_gene, "_", start_pos,"_",end_pos,"_plot")
  # if (!file.exists(paste0(plot_ld, ".ld"))) {
  write.table(merged_data$snp_id, plot_snps, quote=FALSE, row.names=FALSE, col.names=FALSE)
  shell_cmd = paste0("plink --bfile ", bfile, " --extract ", plot_snps, " --r2 square --out ", plot_ld, " --allow-extra-chr")
  system(shell_cmd, ignore.stdout = TRUE)
  # }
  ld_df = fread(paste0(plot_ld, ".ld"), header = F)
  colnames(ld_df) <- rownames(ld_df) <- merged_data$snp_id
  merged_data$r2_to_lead <- ld_df[[which(merged_data$snp_id == lead_snp)]]

  nature_colors <- rev(brewer.pal(11, "Spectral"))[2:11] # 移除最末端的深紫，防止与 Lead SNP 混淆

  p <- ggplot(merged_data, aes(x = -log10(p_value.g), y = -log10(p_value.e), color = r2_to_lead)) +

    geom_point(alpha = 0.8, size = 2) +
    # 3. 强制在顶层绘制 Lead SNP (紫色菱形)
    geom_point(data = merged_data[snp_id == lead_snp], 
              aes(x = -log10(p_value.g), y = -log10(p_value.e)), 
              color = "#800080", shape = 18, size = 5) +
    # 4. 优化 Lead SNP 标签 (避免遮挡)
    geom_text_repel(
        data = merged_data[snp_id == lead_snp],
        aes(label = snp_id),
        vjust = -1.2,               # 保留您的垂直偏移
        hjust = 0.5,                # 保留水平居中
        color = "black",
        size = 3.5,
        fontface = "italic",
        # 以下参数帮助控制边界和美观（可按需微调）
        box.padding = 0.6,          # 标签周围的空白（单位：行高）
        point.padding = 0.4,        # 点与标签起始段的距离
        min.segment.length = 0,     # 总是绘制连接线（即使很短）
        segment.color = "grey60",   # 连接线颜色（可选，淡化视觉干扰）
        segment.size = 0.25,        # 连接线粗细
        force = 2,                  # 排斥力度（值越大越远离重叠）
        direction = "both",         # 允许 x 和 y 方向同时调整
    ) +
    # 5. Nature 风格配色标尺
    scale_color_gradientn(colors = nature_colors, 
                          limits = c(0, 1), 
                          breaks = seq(0, 1, 0.2),
                          name = expression(LD~(italic(r)^2))) +
    # 6. 主题美化
    theme_bw() +
    labs(
      title = target_gene,
      x = expression(GWAS -log[10](italic(P))),
      y = expression(eQTL -log[10](italic(P)))
    ) +
    theme(
      text = element_text(family = "sans"), # Nature 常用 Arial/Helvetica
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10, color = "black"),
      panel.grid = element_blank(),
      panel.border = element_rect(size = 0.8, color = "black"), # 边框加粗
      legend.title = element_text(size = 10),
      legend.text = element_text(size = 9),
      aspect.ratio = 1 # 强制 1:1，这是 LocusCompare 的灵魂
    )

  ggsave(paste0(plot_dir, "/", target_gene, "_locus_plot.png"), p, width = 6, height = 6, dpi = 300)
  ggsave(paste0(plot_dir, "/", target_gene, "_locus_plot.pdf"), p, width = 6, height = 6)
}
