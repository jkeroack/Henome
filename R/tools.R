# Gene order, families, retired IDs and assembly comparison. Sourced by build.R, and uses its tables (g, bd, hs, cg, f, get_file).
# ---- a. gene positions in five species ---------------------------------------------------------------
refdir <- function(path) { u <- paste0(ncbi, "/genomes/refseq/", path, "/reference/")
  x <- paste(system2("curl", c("-sSfL", "--retry", "8", "--retry-delay", "30", "--retry-all-errors", "--connect-timeout", "60", shQuote(u)), stdout = TRUE), collapse = "")
  n <- regmatches(x, regexpr("GCF_[^\"/<]+", x)); if (!length(n)) stop("no reference genome listed at ", u); paste0(u, n, "/", n) }
SP5 <- data.table(k = c("chicken", "human", "finch", "turkey", "duck"), tax = c(CHICKEN, HUMAN, FINCH, 9103L, 8839L),
  name = c("Chicken", "Human", "Zebra finch", "Turkey", "Duck"),
  path = c("vertebrate_other/Gallus_gallus", "vertebrate_mammalian/Homo_sapiens", "vertebrate_other/Taeniopygia_guttata", "vertebrate_other/Meleagris_gallopavo", "vertebrate_other/Anas_platyrhynchos"))
SP5[, base := vapply(path, refdir, "")][, asm := basename(base)]
layer <- paste0(ncbi, "/genomes/all/GCF/016/700/215/GCF_016700215.2_bGalGal1.pat.whiteleghornlayer.GRCg7w/GCF_016700215.2_bGalGal1.pat.whiteleghornlayer.GRCg7w")
for (j in 1:5) get_file(paste0("ft_", SP5$k[j], ".gz"), paste0(SP5$base[j], "_feature_table.txt.gz"))
get_file("ft_layer.gz", paste0(layer, "_feature_table.txt.gz"))
place <- function(file) { x <- fread(cmd = sprintf("gzip -dc %s | awk -F'\\t' -v OFS='\\t' '$1==\"gene\" && $2==\"protein_coding\" && $4 !~ /ALT_|PATCHES/{print $16,$15,($6==\"\"?$7:$6),$8,$9,$10}'", f(file)),
    header = FALSE, col.names = c("id", "sym", "chr", "start", "end", "str"), sep = "\t", quote = "", na.strings = NULL)
  # position from the annotation, symbol from NCBI's current record; genes that NCBI has withdrawn since are left out
  x <- unique(x, by = "id"); x[, sym := NOW$sym[match(id, NOW$id)]]; if (anyNA(x$sym)) message(file, ": ", sum(is.na(x$sym)), " withdrawn genes left out")
  x <- x[!is.na(sym)][order(chr, start)]; x[, r := seq_len(.N), by = chr][] }
link <- rbind(g[!is.na(cid) & !is.na(hid), .(id = cid, hid)], bd[tax != CHICKEN & !is.na(hid), .(id, hid)])
P <- setNames(lapply(SP5$k, function(k) { x <- place(paste0("ft_", k, ".gz")); if (k == "human") x[, hid := id] else x[, hid := link$hid[match(id, link$id)]]; x[] }), SP5$k)

# ---- b. do the neighbors match? For each chicken gene, how many of the 5 genes on each side with a linked ortholog
#      also sit within 30 genes of the ortholog in the other species.
flank <- function(X, ids, w = 5L) { a <- X[match(ids, id), .(q = ids, chr, r0 = r)][!is.na(r0)]
  a <- a[, .(chr, r = r0 + setdiff(-w:w, 0L), d = setdiff(-w:w, 0L)), by = q]; X[, .(chr, r, nid = id, nh = hid)][a, on = .(chr, r), nomatch = NULL] }
syn <- function(k) { Y <- P[[k]]; z <- g[!is.na(cid) & !is.na(hid), .(q = cid, h = hid)]
  Yh <- unique(Y[!is.na(hid)], by = "hid"); z[, `:=`(yc = Yh$chr[match(h, Yh$hid)], yr = Yh$r[match(h, Yh$hid)])]; z <- z[!is.na(yc)]
  n <- flank(P$chicken, z$q)[!is.na(nh)]; n[, `:=`(nc = Yh$chr[match(nh, Yh$hid)], nr = Yh$r[match(nh, Yh$hid)])]; n <- n[!is.na(nc)][z, on = "q", nomatch = NULL]
  n[, .(hit = sum(nc == yc & abs(nr - yr) <= 30), of = .N), by = q] }
sh <- syn("human"); sb <- rbindlist(lapply(c("finch", "turkey", "duck"), syn))[order(-hit / of, -of)][!duplicated(q)]
g[, `:=`(syh = NA_character_, syb = NA_character_)]
g[sh, on = c(cid = "q"), syh := paste0(hit, "/", of)]; g[sb, on = c(cid = "q"), syb := paste0(hit, "/", of)]

# ---- c. where a missing gene should be: between the chicken genes that flank it in another species -----------
ms <- g[st %in% c("missing", "possible"), hid]; C0 <- P$chicken; CH <- unique(C0[!is.na(hid)], by = "hid")
locate <- function(k) { Y <- unique(P[[k]][!is.na(hid)], by = "hid"); ids <- Y[hid %in% ms, id]; n <- flank(P[[k]], ids, 6L)[!is.na(nh)]
  n[, h := Y$hid[match(q, Y$id)]]; n[, `:=`(cc = CH$chr[match(nh, CH$hid)], cr = CH$r[match(nh, CH$hid)])]; n <- n[!is.na(cc)]
  n[, m := .N, by = .(h, cc)]; n <- n[m >= 3][order(abs(d))]
  n[, { b <- cc[which.max(m)]; L <- cr[d < 0 & cc == b][1]; R <- cr[d > 0 & cc == b][1]
        if (is.na(L) || is.na(R) || abs(L - R) > 12) NULL else .(chr = b, a = min(L, R), z = max(L, R), sp = k, flank = m[1]) }, by = h] }
lo <- rbindlist(lapply(c("finch", "duck", "turkey", "human"), locate)); lo <- lo[!duplicated(h)]
lo[, `:=`(from = C0[.SD, on = .(chr, r = a), x.sym], to = C0[.SD, on = .(chr, r = z), x.sym])]
g[, `:=`(loc = NA_character_, cand = NA_character_)]
g[lo, on = c(hid = "h"), loc := paste0("chr ", i.chr, ", between ", i.from, " and ", i.to, " (from ", SP5$name[match(i.sp, SP5$k)], ")")]
g[!st %in% c("missing", "possible"), loc := NA]
# Is a "missing" gene in chicken under another name? Compare the other bird's protein with every chicken protein, then the
# best chicken protein back against that bird. Keep it only when each is the other's best match (DIAMOND, reciprocal best hit),
# at 40% identity or more over at least 40% of the shorter protein, and the chicken gene is not already linked to a human gene.
get_file("faa.gz", paste0(SP5$base[1], "_protein.faa.gz")); get_file("faa_layer.gz", paste0(layer, "_protein.faa.gz"))
for (k in c("finch", "duck")) get_file(paste0("faa_", k, ".gz"), paste0(SP5$base[SP5$k == k], "_protein.faa.gz"))
longest <- function(fts, faas, only = NULL) {   # one protein per gene, as a table
  x <- rbindlist(lapply(fts, function(z) fread(cmd = sprintf("gzip -dc %s | awk -F'\\t' -v OFS='\\t' '$1==\"CDS\" && $11!=\"\"{print $16,$11,$19}'", f(z)), header = FALSE, col.names = c("id", "acc", "len"), sep = "\t")), idcol = "a")
  x <- x[order(id, a, -len)][!duplicated(id)]; if (!is.null(only)) x <- x[id %in% only]
  fwrite(x[, .(acc)], f("acc.txt"), col.names = FALSE)
  s <- fread(cmd = sprintf("(%s) | awk 'NR==FNR{w[$1];next} /^>/{a=substr($1,2);k=(a in w)&&!(a in s);if(k){s[a];printf \"%%s%%s\\t\",(c++?\"\\n\":\"\"),a}next} k{printf \"%%s\",$0}END{print \"\"}' %s -", paste("gzip -dc", f(faas), collapse = "; "), f("acc.txt")), header = FALSE, col.names = c("acc", "seq"), sep = "\t")
  x[, seq := s$seq[match(acc, s$acc)]]; x[!is.na(seq)] }
CP <- longest(c("ft_chicken.gz", "ft_layer.gz"), c("faa.gz", "faa_layer.gz"))
best <- function(Q, D) { fa <- function(x, n) writeLines(paste0(">", x$id, "\n", x$seq), f(n)); fa(Q, "q.fa"); fa(D, "d.fa")
  if (system(sprintf("diamond makedb --quiet --in %s -d %s && diamond blastp --quiet --sensitive -k 1 -e 1e-5 -q %s -d %s -o %s --outfmt 6 qseqid sseqid pident length qlen slen bitscore", f("d.fa"), f("d"), f("q.fa"), f("d"), f("hits.txt"))) != 0) stop("diamond failed")
  fread(f("hits.txt"), header = FALSE, col.names = c("q", "t", "pid", "al", "ql", "sl", "bits"))[!duplicated(q)] }
ok_target <- g[!is.na(cid) & (is.na(hid) | st == "unlinked"), cid]; inlo <- C0[lo, on = .(chr, r > a, r < z), nomatch = NULL, .(h = i.h, id = x.id)]
hits <- rbindlist(lapply(c("finch", "duck"), function(k) { S <- longest(paste0("ft_", k, ".gz"), paste0("faa_", k, ".gz")); Y <- P[[k]][hid %in% ms, .(id, h = hid)]
  h1 <- best(S[id %in% Y$id], CP); hit_ids <- h1$t; h2 <- best(CP[id %in% hit_ids], S); h1[, back := h2$t[match(t, h2$q)]]
  h1[q == back & pid >= 40 & al >= 0.4 * pmin(ql, sl) & t %in% ok_target][, `:=`(h = Y$h[match(q, Y$id)], sp = k)][] }))
hits <- hits[order(-pid)][!duplicated(h)]; hits[, here := paste(h, t) %in% paste(inlo$h, inlo$id)]
hits[, sym := ck$sym[match(t, ck$id)]]
g[hits, on = c(hid = "h"), cand := paste0(i.sym, ":", round(i.pid), ":", pmin(100, round(100 * i.al / pmin(i.ql, i.sl))), ":", i.sp, ":", as.integer(i.here))]; g[!st %in% c("missing", "possible"), cand := NA]
# GC content of the coding sequence in zebra finch, else duck. GC-rich genes are the ones bird assemblies tend to miss.
for (k in c("finch", "duck", "chicken")) get_file(paste0("cds_", k, ".gz"), paste0(SP5$base[SP5$k == k], "_cds_from_genomic.fna.gz"))
gc_of <- function(k) { x <- fread(cmd = sprintf("gzip -dc %s | awk '/^>/{if(id)print id\"\\t\"n\"\\t\"s; id=\"\"; if(match($0,/GeneID:[0-9]+/))id=substr($0,RSTART+7,RLENGTH-7); n=0;s=0;next}{n+=length($0); s+=gsub(/[GCgc]/,\"\")}END{if(id)print id\"\\t\"n\"\\t\"s}'", f(paste0("cds_", k, ".gz"))),
    header = FALSE, col.names = c("id", "n", "s")); x[order(-n)][!duplicated(id), .(id, gc = round(100 * s / n))] }
gcb <- rbindlist(lapply(c("finch", "duck"), function(k) merge(gc_of(k), P[[k]][!is.na(hid), .(id, hid)], by = "id")))[!duplicated(hid)]
gcm <- median(gc_of("chicken")$gc); g[, gc := gcb$gc[match(hid, gcb$hid)]]; g[!st %in% c("missing", "possible"), gc := NA]

# ---- d. broiler, layer and Ensembl -------------------------------------------------------------------
Lr <- place("ft_layer.gz")
g[!is.na(cid), asm := paste0(fifelse(cid %in% P$chicken$id, "b", ""), fifelse(cid %in% Lr$id, "l", ""))]
xr <- fread(cmd = sprintf("gzip -dc %s | awk -F'\\t' '$1==9031 && $10==\"protein-coding\"{e=\"\"; if(match($6,/ENSGALG[0-9]+/))e=substr($6,RSTART,RLENGTH); print $2\"\\t\"e}'", f("nmv.gz")), header = FALSE, col.names = c("id", "ens"), sep = "\t", na.strings = NULL)
g[, `:=`(ens = xr$ens[match(cid, xr$id)], cens = cg$ens[match(cid, cg$id)])]
g[!is.na(cid) & is.na(ens), ens := ""]
mainc <- function(x) x[grepl("^([0-9]+|W|Z)$", chr), .N, by = chr]
asm <- list(broiler = nrow(P$chicken), layer = nrow(Lr), both = length(intersect(P$chicken$id, Lr$id)),
            chr = merge(mainc(P$chicken), mainc(Lr), by = "chr", all = TRUE)[is.na(N.x), N.x := 0L][is.na(N.y), N.y := 0L][])

# ---- e. papers per chicken gene (a reason to keep an old name) ------------------------------------------
get_file("g2p.gz", paste0(ncbi, "/gene/DATA/gene2pubmed.gz"))
pm <- fread(cmd = sprintf("gzip -dc %s | awk -F'\\t' '$1==9031{c[$2]++}END{for(k in c)print k\"\\t\"c[k]}'", f("g2p.gz")), header = FALSE, col.names = c("id", "n"))
g[!is.na(cid), pubs := pm$n[match(cid, pm$id)]]; g[!is.na(cid) & is.na(pubs), pubs := 0L]

# ---- f. retired gene IDs -------------------------------------------------------------------------------
get_file("hist.gz", paste0(ncbi, "/gene/DATA/gene_history.gz"))
rt <- fread(cmd = sprintf("gzip -dc %s | awk -F'\\t' -v OFS='\\t' '$1==9031{print $3,($2==\"-\"?0:$2),$4,$5}'", f("hist.gz")), header = FALSE, col.names = c("old", "new", "sym", "date"), sep = "\t", quote = "")
for (i in 1:10) { j <- match(rt$new, rt$old); go2 <- !is.na(j) & rt$new != 0; if (!any(go2)) break; rt$new[go2] <- rt$new[j[go2]] }   # follow chains of merges
wj(list(rows = rt[order(-date)]), "retired.json")

# ---- g. families of unnamed genes: longest protein per gene, MAFFT alignment, FastTree tree --------------
fam_of <- function(n) { n <- sub(" isoform .*", "", n); n <- trimws(sub("-like( .*)?$", "", n)); n <- sub("([0-9])[A-Z]+[0-9]*$", "\\1", n)
  n <- sub("^olfactory receptor.*", "olfactory receptor", n); n <- sub("^maestro heat.*", "maestro heat-like repeat-containing protein", n); sub("^(protocadherin (alpha|beta|gamma)).*", "\\1", n) }
u <- g[!is.na(cid) & is_loc(csym) & !grepl("uncharacterized", cname), .(id = cid, sym = csym, name = cname)][, fam := fam_of(name)]
u <- u[fam %in% u[, .N, by = fam][N >= 5, fam]]
nm <- g[!is.na(cid) & !is_loc(csym), .(id = cid, sym = csym, name = cname)][, fam := fam_of(name)][fam %in% u$fam]
u <- rbind(u, nm)
u[, `:=`(seq = CP$seq[match(id, CP$id)], acc = CP$acc[match(id, CP$id)])]
ent <- function(s) vapply(strsplit(s, ""), function(x) { p <- table(x) / length(x); -sum(p * log2(p)) }, 0)
u[!is.na(seq), `:=`(len = nchar(seq), ent = ent(seq))]
AP <- rbind(P$chicken[, .(id, chr, start, str, a = "broiler")], Lr[!id %in% P$chicken$id, .(id, chr, start, str, a = "layer only")])
u <- AP[u, on = "id"]
claimed <- fread("R/claimed.csv")
tree_of <- function(x) { x <- x[!is.na(seq)]; if (nrow(x) < 4) return(NULL); fn <- f("fam.fa"); al <- f("fam.aln")
  writeLines(paste0(">", x$id, "\n", x$seq), fn)
  if (system(sprintf("mafft --auto --quiet --thread 2 %s > %s", fn, al)) != 0) return(NULL)
  t <- suppressWarnings(system(sprintf("fasttree -quiet -nopr -lg %s 2>/dev/null", al), intern = TRUE)); if (length(t)) paste(t, collapse = "") else NULL }
fams <- lapply(split(u, u$fam), function(x) { x <- x[order(a, suppressWarnings(as.integer(chr)), chr, start)]; med <- median(x$len, na.rm = TRUE)
  c1 <- claimed[vapply(pattern, function(p) grepl(p, x$fam[1], ignore.case = TRUE), TRUE)]
  x[, note := trimws(paste(fifelse(is.na(len), "no protein found", ""), fifelse(!is.na(ent) & ent < 3.7, "repetitive sequence", ""), fifelse(!is.na(len) & len < med / 2, "much shorter than the rest", ""), sep = " "))]
  list(name = x$fam[1], unnamed = sum(is_loc(x$sym)), med = med, rep = mean(x$ent < 3.7, na.rm = TRUE), claim = if (nrow(c1)) paste0(c1$status[1], " (", c1$source[1], ")") else "", tree = tree_of(x),
       rows = x[, .(id, sym, name, chr, start, str, a, len, note)]) })
fams <- unname(fams[order(-vapply(fams, `[[`, 0L, "unnamed"))])
wj(fams, "families.json")

# ---- h. gene order for the neighborhood view; the layer genome is used only for genes that the broiler lacks
Lr[, hid := link$hid[match(id, link$id)]]
PO <- c(P, list(layer = Lr)); SPO <- rbind(SP5[, .(k, name, asm)], data.table(k = "layer", name = "Chicken (layer)", asm = basename(layer)))
# ---- -----------------------------------------------------------
wj(list(species = SPO, order = lapply(PO, function(x) { cs <- unique(x$chr); list(chr = cs, rows = x[, .(c = match(chr, cs) - 1L, id, sym, s = as.integer(str == "+"), h = fcoalesce(hid, 0L))]) })), "order.json")
wj(list(asm = asm, gc = gcm, noens = g[!is.na(cid), sum(ens == "")], cg_noens = sum(cg$ens == ""), cg_n = nrow(cg)), "tools.json")
cat("families", length(fams), "| synteny", nrow(sh), "| located", nrow(lo), "protein leads", nrow(hits), "at the expected place", sum(hits$here), "| median GC", gcm, "| retired", nrow(rt), "| broiler/layer/both", unlist(asm[1:3]), "\n")
