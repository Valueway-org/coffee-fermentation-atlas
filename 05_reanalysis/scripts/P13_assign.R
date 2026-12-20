# 名前付け（分類）。計画 v5（internal record, not included）により、審査役が S1 に印を付けた後だけ流す（P10 の --stage taxonomy が門を見る）。
# 入力：<out_dir>/seqtab_nochim.rds・asv.tsv。引数＝params.json（refs・threads・min_boot）
# 出力：taxonomy_<ref>.tsv（各階級の名と信頼の値）
suppressPackageStartupMessages({library(dada2); library(jsonlite)})
p <- fromJSON(commandArgs(trailingOnly = TRUE)[1])
set.seed(p$seed)
out <- p$out_dir
st <- readRDS(file.path(out, "seqtab_nochim.rds"))
ids <- sprintf("ASV%05d", seq_len(ncol(st)))
for (i in seq_along(p$refs$label)) {  # v1.8：jsonlite は refs を一覧で返す（nrow は NULL）
  lab <- p$refs$label[i]
  t0 <- Sys.time()
  tx <- assignTaxonomy(st, p$refs$trainset[i], multithread = p$threads, minBoot = p$min_boot,
                       outputBootstraps = TRUE, tryRC = FALSE, verbose = FALSE)
  tt <- as.data.frame(tx$tax, stringsAsFactors = FALSE)
  bb <- as.data.frame(tx$boot)
  colnames(bb) <- paste0("boot_", colnames(bb))
  tt[] <- lapply(tt, function(x) sub("^[a-z]__", "", x))  # UNITE の頭の印（k__ 等）を除く
  tax <- data.frame(asv = ids, tt, bb, stringsAsFactors = FALSE, check.names = FALSE)
  write.table(tax, file.path(out, paste0("taxonomy_", lab, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("分類した：%s（%.1f 分）\n", lab, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
