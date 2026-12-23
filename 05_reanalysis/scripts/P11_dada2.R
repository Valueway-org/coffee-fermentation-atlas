# DADA2 の本体（研究×領域を 1 回で通す）。呼び手＝P10_run_study.py。引数＝params.json
# 入力：プライマーを除いた fastq（または除く必要が無かった元の fastq）
# 出力：err.rds・seqtab_nochim.rds・asv.tsv・track.tsv・sessionInfo.txt（名前付けは P13_assign.R、属の表は P12_genus.py）
suppressPackageStartupMessages({
  library(dada2)
  library(jsonlite)
})
args <- commandArgs(trailingOnly = TRUE)
p <- fromJSON(args[1])
set.seed(p$seed)
out <- p$out_dir
dir.create(file.path(out, "filtered"), showWarnings = FALSE, recursive = TRUE)
thr <- p$threads
t0 <- Sys.time()
tm <- function(msg) cat(sprintf("[%s] %s（%.1f 分）\n", format(Sys.time(), "%H:%M:%S"), msg,
                               as.numeric(difftime(Sys.time(), t0, units = "mins"))))

runs <- p$runs
fnF <- p$in_r1
paired <- isTRUE(p$paired)
fnR <- if (paired) p$in_r2 else NULL
filtF <- file.path(out, "filtered", paste0(runs, "_F.fastq.gz"))
filtR <- if (paired) file.path(out, "filtered", paste0(runs, "_R.fastq.gz")) else NULL
names(filtF) <- runs
if (paired) names(filtR) <- runs

# 1) 質で切る
tl <- if (paired) c(p$trunc_f, p$trunc_r) else p$trunc_f
ee <- if (paired) c(p$max_ee, p$max_ee) else p$max_ee
if (paired) {
  ft <- filterAndTrim(fnF, filtF, fnR, filtR, truncLen = tl, maxN = 0, maxEE = ee, truncQ = 2,
                      minLen = p$min_len, rm.phix = TRUE, compress = TRUE, multithread = thr)
} else {
  ft <- filterAndTrim(fnF, filtF, truncLen = tl, maxN = 0, maxEE = ee, truncQ = 2,
                      minLen = p$min_len, rm.phix = TRUE, compress = TRUE, multithread = thr)
}
rownames(ft) <- runs
keep <- ft[, 2] >= p$min_reads_after_filter
tm(sprintf("質で切った：%d run のうち %d run が %d 本以上残った", length(runs), sum(keep), p$min_reads_after_filter))
filtF <- filtF[keep]
if (paired) filtR <- filtR[keep]

# 2) 誤りの型を学ぶ（研究×領域ごと＝同じ配列の機械の 1 回と見なす。機械の回が違っても分けていない）
errF <- learnErrors(filtF, multithread = thr, nbases = p$learn_nbases, randomize = TRUE, verbose = 0)
if (paired) errR <- learnErrors(filtR, multithread = thr, nbases = p$learn_nbases, randomize = TRUE, verbose = 0)
# 質の値が数段に丸められた機械（NovaSeq・HiSeq 3000/4000・NextSeq・MiniSeq）は、誤りの率が質に対して
# 単調に下がらず ASV を出し過ぎる事が知られる（DADA2 の issue #1307 等）。質が上がるほど誤りが減るように直す。
mono <- function(err) {
  e <- getErrors(err)
  nts <- c("A", "C", "G", "T")
  for (a in nts) {
    for (b in setdiff(nts, a)) {
      k <- paste0(a, "2", b)
      e[k, ] <- rev(cummax(rev(e[k, ])))
    }
    others <- paste0(a, "2", setdiff(nts, a))
    e[paste0(a, "2", a), ] <- 1 - colSums(e[others, , drop = FALSE])
  }
  e
}
if (isTRUE(p$binned_q)) {
  errF <- mono(errF)
  if (paired) errR <- mono(errR)
  tm("誤りの率を質に対して単調に直した（丸めた質の機械）")
}
tm("誤りの型を学んだ")
saveRDS(list(F = errF, R = if (paired) errR else NULL), file.path(out, "err.rds"))

# 3) ASV を出す
pool <- if (identical(p$pool, "pseudo")) "pseudo" else as.logical(p$pool)
ddF <- dada(filtF, err = errF, multithread = thr, pool = pool, verbose = 0)
if (paired) ddR <- dada(filtR, err = errR, multithread = thr, pool = pool, verbose = 0)
tm("ASV を出した")

getN <- function(x) sum(getUniques(x))
if (paired) {
  mg <- mergePairs(ddF, filtF, ddR, filtR, minOverlap = p$min_overlap, maxMismatch = 0, verbose = FALSE)
  seqtab <- makeSequenceTable(mg)
} else {
  seqtab <- makeSequenceTable(ddF)
}
tm(sprintf("表にした：ASV %d", ncol(seqtab)))

# 4) キメラを除く
st <- removeBimeraDenovo(seqtab, method = "consensus", multithread = thr, verbose = FALSE)
tm(sprintf("キメラを除いた：ASV %d → %d・読み %.3f を残した", ncol(seqtab), ncol(st), sum(st) / max(1, sum(seqtab))))

# 5) 長さの窓（16S だけ・研究の領域で決めた窓。ITS は長さが種で違うので窓を当てない）
len <- nchar(colnames(st))
if (!is.null(p$len_min) && p$len_min > 0) {
  inwin <- len >= p$len_min & len <= p$len_max
  tm(sprintf("長さの窓 %d-%d：ASV %d → %d・読み %.3f を残した", p$len_min, p$len_max, ncol(st), sum(inwin),
             sum(st[, inwin]) / max(1, sum(st))))
  st <- st[, inwin, drop = FALSE]
}
saveRDS(st, file.path(out, "seqtab_nochim.rds"))

# 追跡の表
trk <- data.frame(run = runs, input = ft[, 1], filtered = ft[, 2], stringsAsFactors = FALSE)
trk$denoisedF <- NA; trk$merged <- NA; trk$nonchim <- NA
trk[keep, "denoisedF"] <- sapply(ddF, getN)
if (paired) trk[keep, "merged"] <- sapply(mg, getN) else trk[keep, "merged"] <- sapply(ddF, getN)
nc <- rowSums(st)
trk$nonchim <- nc[match(trk$run, rownames(st))]

# ASV の表
ids <- sprintf("ASV%05d", seq_len(ncol(st)))
asv <- data.frame(asv = ids, seq = colnames(st), len = nchar(colnames(st)), t(st), check.names = FALSE)
write.table(asv, file.path(out, "asv.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# 分類（名前付け）はここではしない＝P13_assign.R（計画 v5：R の S1 の印の後だけ）
trk$time_min <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
write.table(trk, file.path(out, "track.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
tm("おわり")
