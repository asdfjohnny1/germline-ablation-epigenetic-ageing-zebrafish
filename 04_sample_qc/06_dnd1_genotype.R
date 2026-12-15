# Genotypes the dnd1 lesion from the read tables written by 05_dnd1_reads.sh.
# Deletions and insertions are taken from each read's CIGAR string; for every
# indel seen in at least two samples, the per-sample allele fraction is the
# number of reads carrying it divided by the reads spanning its position.
# Exon-level read depth is reported alongside, because a deletion that removes
# an MspI site removes RRBS coverage of the fragment rather than appearing as
# an indel. Results are compared with the recorded treatment labels and the
# inferred genetic individuals.
# Usage: Rscript 04_sample_qc/06_dnd1_genotype.R
# Output: data/qc/dnd1_indel_events.csv, data/qc/dnd1_genotypes.csv

suppressPackageStartupMessages({ library(data.table); library(readxl) })
dir_reads <- here::here("data", "qc", "dnd1_reads")
path_meta <- here::here("data", "metadata", "final_metadata_uniqueID_new.xlsx")
path_gid  <- here::here("data", "qc", "genetic_identity_groups.csv")
if (!dir.exists(dir_reads)) stop("Missing ", dir_reads, "; run 04_sample_qc/05_dnd1_reads.sh on the HPC first")

# The line carries a 5-bp deletion inside the genotyping amplicon
# chr14:7,402,216-7,402,426 (exon 3). RRBS covers the MspI fragment
# chr14:7,402,211-7,402,284 within it, which ends at the MspI site
# chr14:7,402,282-7,402,285. Samples without reads on this fragment carry no
# copy of it (fragment_call "absent"); every inferred individual receives the
# same call in all its samples.
amplicon <- c(7402216, 7402426)
fragment <- c(7402220, 7402275)
min_fragment_depth <- 15

# danRer11 dnd1 exons (minus strand), numbered 5' to 3'
exons <- data.table(exon = c("exon1", "exon2", "exon3", "exon4"),
                    start = c(7408916, 7408638, 7401972, 7397889),
                    end   = c(7409019, 7408743, 7402433, 7398979))

reads <- rbindlist(lapply(list.files(dir_reads, "_reads\\.tsv$", full.names = TRUE), fread,
                          header = FALSE, col.names = c("sample", "read", "flag", "pos", "mapq", "cigar")))
depth <- rbindlist(lapply(list.files(dir_reads, "_depth\\.tsv$", full.names = TRUE), fread,
                          header = FALSE, col.names = c("sample", "pos", "depth")))
reads <- reads[mapq >= 20 & !bitwAnd(flag, 1024L)]

# Reference span of a read and the reference positions of its indels.
parse_cigar <- function(pos, cigar) {
  ops <- regmatches(cigar, gregexpr("[0-9]+[MIDNSHP=X]", cigar))[[1]]
  len <- as.integer(sub("[A-Z=]$", "", ops)); op <- sub("^[0-9]+", "", ops)
  ref <- pos; ev <- list()
  for (k in seq_along(op)) {
    if (op[k] %in% c("M", "=", "X", "N")) ref <- ref + len[k]
    else if (op[k] == "D") { ev[[length(ev) + 1]] <- c(ref, -len[k]); ref <- ref + len[k] }
    else if (op[k] == "I") ev[[length(ev) + 1]] <- c(ref, len[k])
  }
  list(end = ref - 1, ev = ev)
}
parsed <- Map(parse_cigar, reads$pos, reads$cigar)
reads[, end := vapply(parsed, `[[`, numeric(1), "end")]
events <- rbindlist(Map(function(p, s, r) if (length(p$ev)) data.table(sample = s, read = r,
  ev_pos = sapply(p$ev, `[`, 1), ev_len = sapply(p$ev, `[`, 2)), parsed, reads$sample, reads$read))

if (nrow(events) > 0) {
  recurrent <- events[, .(n_samples = uniqueN(sample)), by = .(ev_pos, ev_len)][n_samples >= 2]
  af <- rbindlist(lapply(seq_len(nrow(recurrent)), function(k) {
    e <- recurrent[k]
    span <- reads[pos <= e$ev_pos & end >= e$ev_pos, .(spanning = .N), by = sample]
    alt <- events[ev_pos == e$ev_pos & ev_len == e$ev_len, .(alt = uniqueN(read)), by = sample]
    x <- merge(span, alt, by = "sample", all.x = TRUE)[is.na(alt), alt := 0L]
    x[, `:=`(ev_pos = e$ev_pos, ev_len = e$ev_len, allele_fraction = alt / spanning)]
  }))
  if (nrow(af) > 0) {
    af[, exon := exons$exon[match(TRUE, ev_pos >= exons$start & ev_pos <= exons$end)], by = .(ev_pos)]
    af[, in_amplicon_5bp_deletion := ev_len == -5 & ev_pos >= amplicon[1] & ev_pos <= amplicon[2]]
    fwrite(af, here::here("data", "qc", "dnd1_indel_events.csv"))
  }
} else af <- data.table()

exon_depth <- depth[exons, on = .(pos >= start, pos <= end), nomatch = 0L,
                    .(sample, exon = i.exon, depth = x.depth)][, .(mean_depth = mean(depth)), by = .(sample, exon)]
exon_depth <- dcast(exon_depth[!is.na(exon)], sample ~ exon, value.var = "mean_depth")

fragment_depth <- depth[pos >= fragment[1] & pos <= fragment[2], .(fragment_depth = mean(depth)), by = sample][
  , fragment_call := fifelse(fragment_depth < min_fragment_depth, "absent", "present")]
exon_depth <- merge(exon_depth, fragment_depth, by = "sample", all = TRUE)

meta <- as.data.table(read_excel(path_meta))[Clock == "longitudinal"][!duplicated(Sanger_new_ID)]
geno <- merge(meta[, .(sample = Sanger_new_ID, Treatment, Age, individual_fish_ID)], exon_depth, by = "sample", all.x = TRUE)
if (file.exists(path_gid)) geno <- merge(geno, fread(path_gid), by = "sample", all.x = TRUE)
if (nrow(af) > 0) {
  top <- af[, .(spanning = sum(spanning)), by = .(ev_pos, ev_len)][order(-spanning)]
  for (k in seq_len(min(5, nrow(top)))) {
    e <- top[k]; col <- paste0("af_", e$ev_pos, "_", ifelse(e$ev_len < 0, "del", "ins"), abs(e$ev_len))
    geno <- merge(geno, af[ev_pos == e$ev_pos & ev_len == e$ev_len, .(sample, tmp = allele_fraction)],
                  by = "sample", all.x = TRUE)
    setnames(geno, "tmp", col)
  }
}
fwrite(geno, here::here("data", "qc", "dnd1_genotypes.csv"))
print(geno[order(Treatment, Age)])
