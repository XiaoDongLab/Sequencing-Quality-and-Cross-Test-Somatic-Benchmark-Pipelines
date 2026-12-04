suppressPackageStartupMessages(library(ggplot2))

a <- commandArgs(trailingOnly = TRUE)
xT <- a[1]
mT <- a[2]
out <- a[3]

dir.create(file.path(out, "plots"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(out, "tables"), showWarnings = FALSE, recursive = TRUE)

x <- read.table(xT, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
m <- read.table(mT, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

sid_x <- x$id[1]
sid_m <- m$id[1]

snv <- data.frame(
  id = x$id,
  FP = x$ct_snv_fp / x$cb,
  pseudoTP = x$ct_snv_tp / x$cb
)
write.table(
  snv,
  file.path(out, "tables", paste0(sid_x, ".snv_xy.tsv")),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
p1 <- ggplot(snv, aes(FP, pseudoTP)) +
  geom_point(size = 3) +
  labs(x = "Pseudo-FP SNV calls per callable base",
       y = "Pseudo-TP SNV calls per callable base") +
  theme_classic()
ggsave(
  file.path(out, "plots", paste0(sid_x, ".snv_tp_vs_fp.pdf")),
  p1,
  width = 6,
  height = 4,
  bg = "transparent"
)

ind <- data.frame(
  id = x$id,
  FP = x$ct_ind_fp / x$cb,
  pseudoTP = x$ct_ind_tp / x$cb
)
write.table(
  ind,
  file.path(out, "tables", paste0(sid_x, ".ind_xy.tsv")),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
p2 <- ggplot(ind, aes(FP, pseudoTP)) +
  geom_point(size = 3) +
  labs(x = "Pseudo-FP indel calls per callable base",
       y = "Pseudo-TP indel calls per callable base") +
  theme_classic()
ggsave(
  file.path(out, "plots", paste0(sid_x, ".ind_tp_vs_fp.pdf")),
  p2,
  width = 6,
  height = 4,
  bg = "transparent"
)

mix <- data.frame(
  id = m$id,
  hsnp = 2 * m$gHetSNV / m$cb,
  mixAdj = ifelse(m$pureS > 0, (2 * m$gHetSNV / m$cb) * m$refLen / m$pureS, NA_real_),
  pureS = m$pureS
)
write.table(
  mix,
  file.path(out, "tables", paste0(sid_m, ".mix.tsv")),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
p3 <- ggplot(mix, aes(hsnp, mixAdj)) +
  geom_point(size = 3, na.rm = TRUE) +
  theme_classic()
ggsave(
  file.path(out, "plots", paste0(sid_m, ".mix_inferred.pdf")),
  p3,
  width = 6,
  height = 4,
  bg = "transparent"
)

density <- data.frame(
  id = x$id,
  snv_per_callable_base = x$ct_snv_tot / x$cb,
  indel_per_callable_base = x$ct_ind_tot / x$cb
)
write.table(
  density,
  file.path(out, "tables", paste0(sid_x, ".cross_call_density.tsv")),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

p4 <- ggplot(density, aes(id, snv_per_callable_base)) +
  geom_point(size = 3) +
  labs(x = "Sample", y = "Cross-test SNV calls per callable base") +
  theme_classic()
ggsave(
  file.path(out, "plots", paste0(sid_x, ".cross_call_density_snv.pdf")),
  p4,
  width = 5,
  height = 3.5,
  bg = "transparent"
)

p5 <- ggplot(density, aes(id, indel_per_callable_base)) +
  geom_point(size = 3) +
  labs(x = "Sample", y = "Cross-test indel calls per callable base") +
  theme_classic()
ggsave(
  file.path(out, "plots", paste0(sid_x, ".cross_call_density_indel.pdf")),
  p5,
  width = 5,
  height = 3.5,
  bg = "transparent"
)

cat("OK\n")
