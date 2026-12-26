# Data for the "Build a tree" page: one protein per gene in nine species, and each gene's closest relatives.
# The browser aligns the proteins and builds the tree. Sourced by build.R after tools.R.
MAXLEN <- 5000L; NSH <- 100L
get_file("faa_human.gz", paste0(SP5$base[SP5$k == "human"], "_protein.faa.gz")); get_file("faa_turkey.gz", paste0(SP5$base[SP5$k == "turkey"], "_protein.faa.gz"))
AP5 <- rbind(CP[, .(id, seq, k = "chicken")], rbindlist(lapply(c("human", "finch", "turkey", "duck"), function(k) longest(paste0("ft_", k, ".gz"), paste0("faa_", k, ".gz"), P[[k]]$id)[, .(id, seq, k = k)])))
AP5 <- unique(AP5, by = "id"); AP5[, seq := sub("[*]$", "", seq)]; AP5 <- AP5[nchar(seq) <= MAXLEN]
# four more animals, so that a tree can show when a gene was duplicated; only genes with a human ortholog are kept
OUT <- data.table(k = c("mouse", "alligator", "frog", "zebrafish"), tax = c(10090L, 8496L, 8364L, 7955L),
  path = c("vertebrate_mammalian/Mus_musculus", "vertebrate_other/Alligator_mississippiensis", "vertebrate_other/Xenopus_tropicalis", "vertebrate_other/Danio_rerio"))
OUT[, base := vapply(path, refdir, "")]
for (j in 1:4) { get_file(paste0("ft_", OUT$k[j], ".gz"), paste0(OUT$base[j], "_feature_table.txt.gz")); get_file(paste0("faa_", OUT$k[j], ".gz"), paste0(OUT$base[j], "_protein.faa.gz")) }
oo <- fread(cmd = sprintf("gzip -dc %s | awk -F'\\t' '$1==9606 && ($4==10090||$4==8496||$4==8364||$4==7955){print $4\"\\t\"$5\"\\t\"$2}'", f("orth.gz")), header = FALSE, col.names = c("tax", "id", "hid"))
XO <- rbindlist(lapply(OUT$k, function(z) { q <- place(paste0("ft_", z, ".gz"))[, .(id, sym)]; q <- merge(q, unique(oo[tax == OUT$tax[OUT$k == z], .(id, hid)], by = "id"), by = "id"); q[, k := z][] }))
AP5 <- rbind(AP5, rbindlist(lapply(OUT$k, function(z) longest(paste0("ft_", z, ".gz"), paste0("faa_", z, ".gz"), XO[k == z, id])[, .(id, seq, k = z)])))
AP5 <- unique(AP5, by = "id"); AP5[, seq := sub("[*]$", "", seq)]; AP5 <- AP5[nchar(seq) <= MAXLEN]
hof <- rbind(link[, .(id, hid)], P$human[, .(id, hid = id)], XO[, .(id, hid)]); AP5[, hid := hof$hid[match(id, hof$id)]]

# closest relatives: every chicken and human protein against all chicken and human proteins
X <- AP5[k %in% c("chicken", "human")]; writeLines(paste0(">", X$id, "\n", X$seq), f("r.fa"))
if (system(sprintf("diamond makedb --quiet --in %s -d %s && diamond blastp --quiet -k 40 --max-hsps 1 -e 1e-5 -q %s -d %s -o %s --outfmt 6 qseqid sseqid length qlen slen bitscore", f("r.fa"), f("r"), f("r.fa"), f("r"), f("rel.txt"))) != 0) stop("diamond failed")
rl <- fread(f("rel.txt"), header = FALSE, col.names = c("q", "t", "al", "ql", "sl", "bits"))[q != t & al >= 0.3 * pmin(ql, sl)]
# A readthrough gene joins two neighbors, such as HOXA10-HOXA9. Its protein is a piece of one of them, so it lands in odd places in a tree
# and takes the place of the real gene. They are never picked as relatives, though a reader can still add one by hand.
RT <- hs[grepl("readthrough|read-through", name, ignore.case = TRUE), id]; rl <- rl[!t %in% RT]
rl[, tk := X$k[match(t, X$id)]]; rl <- rl[order(q, -bits)][bits >= 40]; rl[, r := seq_len(.N), by = .(q, tk)]
rl <- rl[r <= ifelse(tk == "human", 5L, 6L)]
# keep relatives together in the same file, so that a tree needs only a few downloads: walk from group to closest group
AP5[, grp := fcoalesce(hid, rl[tk == "human"][!duplicated(q)][, t[match(AP5$id, q)]], id)]
gq <- AP5$grp[match(rl$q, AP5$id)]; gt <- AP5$grp[match(rl$t, AP5$id)]
ed <- unique(data.table(a = c(gq, gt), b = c(gt, gq), w = rep(rl$bits, 2))[a != b & !is.na(a) & !is.na(b)][order(a, -w)], by = c("a", "b"))[, head(.SD, 8), by = a]
nb2 <- split(ed$b, ed$a); all_g <- unique(AP5$grp); seen <- new.env(hash = TRUE, size = 60000L); ord <- integer(length(all_g)); m <- 0L
for (s0 in all_g) { stk <- s0
  while (length(stk)) { x <- stk[length(stk)]; stk <- stk[-length(stk)]; key <- as.character(x); if (!is.null(seen[[key]])) next
    assign(key, TRUE, envir = seen); m <- m + 1L; ord[m] <- x; stk <- c(stk, rev(nb2[[key]])) } }
AP5 <- AP5[order(match(grp, ord))]; AP5[, sh := pmin(NSH - 1L, as.integer(floor(cumsum(as.numeric(nchar(seq))) / (sum(nchar(seq)) + 1) * NSH)))]
AP5[, sh := sh[1], by = grp]
dir.create(file.path(out, "seq"), showWarnings = FALSE)
for (j in 0:(NSH - 1L)) { z <- AP5[sh == j]; wj(list(rows = z[, .(id, seq)]), sprintf("seq/%03d.json", j)) }
wj(list(shards = lapply(0:(NSH - 1L), function(j) I(AP5[sh == j, id])), extra = XO[id %in% AP5$id, .(id, k = match(k, OUT$k) - 1L, sym, hid)], extra_species = OUT$k, rel = rl[t %in% AP5$id, .(r = list(c(q[1], t))), by = q]$r), "tree.json")
cat("tree proteins", nrow(AP5), "| genes with relatives", uniqueN(rl$q), "| largest file MB", round(max(AP5[, sum(nchar(seq)), by = sh]$V1) / 1e6, 2), "\n")
