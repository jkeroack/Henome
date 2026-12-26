# Builds the data behind the chicken gene name tracker.
#   Rscript R/build.R
# Reads public files from NCBI, HGNC, HCOP and CGNC, and writes docs/data/*.json (the page's data)
# and state/*.csv (last run's snapshot, so that the next run can say what changed).
# Needs: data.table, jsonlite, and the command line tools curl, gzip, awk, tar, unzip.
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
options(timeout = 1800); invisible(Sys.setlocale("LC_CTYPE", "C.UTF-8"))

cache  <- Sys.getenv("CACHE", "cache")       # downloads
fresh  <- Sys.getenv("REUSE", "no") != "yes" # REUSE=yes keeps files already in the cache
out    <- "docs/data"
MIN_PC <- 10000   # a bird is listed when NCBI has at least this many protein-coding genes for it
for (d in c(cache, out, "state")) dir.create(d, showWarnings = FALSE, recursive = TRUE)

# ---- 1. download -------------------------------------------------------------------------------
ncbi <- "https://ftp.ncbi.nlm.nih.gov"
zf   <- paste0(ncbi, "/genomes/refseq/vertebrate_other/Taeniopygia_guttata/annotation_releases")
src <- c(
  hsa.gz    = paste0(ncbi, "/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz"),
  mus.gz    = paste0(ncbi, "/gene/DATA/GENE_INFO/Mammalia/Mus_musculus.gene_info.gz"),
  nmv.gz    = paste0(ncbi, "/gene/DATA/GENE_INFO/Non-mammalian_vertebrates/All_Non-mammalian_vertebrates.gene_info.gz"),
  orth.gz   = paste0(ncbi, "/gene/DATA/gene_orthologs.gz"),
  tax.tgz   = paste0(ncbi, "/pub/taxonomy/taxdump.tar.gz"),
  hgnc.txt  = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt",
  hcop.gz   = "https://storage.googleapis.com/public-download-files/hcop/human_chicken_hcop_fifteen_column.txt.gz",
  cgnc.txt  = "http://birdgenenames.org/downloads.jsp?file=standard",
  gencc.tsv = "https://search.thegencc.org/download/action/submissions-export-tsv",
  mondo.obo = "https://purl.obolibrary.org/obo/mondo.obo",
  go.obo    = "https://purl.obolibrary.org/obo/go/go-basic.obo",
  goa.gz    = "https://current.geneontology.org/annotations/goa_human.gaf.gz",
  gwas.zip  = "https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-associations_ontology-annotated-full.zip",
  zf_old.gz = paste0(zf, "/106/GCF_003957565.2_bTaeGut1.4.pri/GCF_003957565.2_bTaeGut1.4.pri_feature_table.txt.gz"),
  zf_new.gz = paste0(zf, "/GCF_048771995.1-RS_2025_04/GCF_048771995.1_bTaeGut7.mat_feature_table.txt.gz"))
f <- function(x) file.path(cache, x)
get_file <- function(n, url) if (fresh || !file.exists(f(n))) {
  message("download ", n)
  if (system2("curl", c("-sSfL", "--retry", "8", "--retry-delay", "30", "--retry-all-errors", "--connect-timeout", "60", "-D", f(paste0(n, ".hdr")), "-o", f(n), shQuote(url))) != 0) stop("download failed: ", url)
}
# CGNC's site is sometimes down. A copy no older than a month is kept in state/, so an outage there cannot stop the build.
cgz <- "state/cgnc.txt.gz"; cg_ok <- function(p) file.exists(p) && length(readLines(p, warn = FALSE)) > 20000
cg_live <- FALSE
for (n in names(src)) if (n != "cgnc.txt") get_file(n, src[[n]]) else {
  try(get_file(n, src[[n]])); cg_live <- cg_ok(f(n))
  if (!cg_live) { if (!file.exists(cgz)) stop("CGNC is down and there is no saved copy"); message("CGNC is down: using the saved copy"); writeLines(readLines(gzfile(cgz), warn = FALSE), f(n)) }
}
cgd <- "state/cgnc_date.txt"; today0 <- format(Sys.time(), "%Y-%m-%d", tz = "UTC")
if (cg_live && (!file.exists(cgz) || !file.exists(cgd) || as.Date(today0) - as.Date(readLines(cgd)[1]) > 28)) { k <- gzfile(cgz, "w"); writeLines(readLines(f("cgnc.txt"), warn = FALSE), k); close(k); writeLines(today0, cgd) }
cg_date <- if (cg_live) today0 else readLines(cgd)[1]

# ---- 2. which taxa are birds -------------------------------------------------------------------
untar(f("tax.tgz"), files = c("nodes.dmp", "names.dmp"), exdir = cache)
nodes <- fread(cmd = sprintf("awk -F'\\t[|]\\t' '{print $1\"\\t\"$2\"\\t\"$3}' %s", f("nodes.dmp")),
               header = FALSE, col.names = c("tax", "parent", "rank"), sep = "\t")
nm <- fread(cmd = sprintf("awk -F'\\t[|]\\t' '$4 ~ /^(scientific name|genbank common name)/ {print $1\"\\t\"$2\"\\t\"substr($4,1,3)}' %s", f("names.dmp")),
            header = FALSE, col.names = c("tax", "name", "kind"), sep = "\t", quote = "")
AVES <- 8782L; HUMAN <- 9606L; CHICKEN <- 9031L; FINCH <- 59729L
front <- AVES; aves <- AVES
while (length(front)) { front <- nodes[parent %in% front, tax]; aves <- c(aves, front) }
bn <- nodes[tax %in% aves]; parent <- setNames(bn$parent, bn$tax); rnk <- setNames(bn$rank, bn$tax)
order_of <- function(t) { while (!is.na(t) && t != AVES) { if (rnk[[as.character(t)]] == "order") return(t); t <- parent[[as.character(t)]] }; NA_integer_ }
sci <- nm[kind == "sci"]; sci <- setNames(sci$name, sci$tax)
com <- nm[kind == "gen"]; com <- setNames(com$name, com$tax)

# ---- 3. gene records ---------------------------------------------------------------------------
writeLines(as.character(aves), f("aves.txt"))
cols <- c("tax", "id", "sym", "syn", "chr", "name", "type")
gi <- function(file, keep = NULL) fread(cmd = if (is.null(keep))
    sprintf("gzip -dc %s | awk -F'\\t' -v OFS='\\t' 'FNR>1{print $1,$2,$3,$5,$7,$9,$10}'", f(file)) else
    sprintf("gzip -dc %s | awk -F'\\t' -v OFS='\\t' 'NR==FNR{b[$1];next} ($1 in b) && $10==\"protein-coding\"{print $1,$2,$3,$5,$7,$9,$10}' %s -", f(file), keep),
  header = FALSE, col.names = cols, sep = "\t", quote = "", na.strings = NULL)
hs <- gi("hsa.gz")[tax == HUMAN]
bd <- gi("nmv.gz", f("aves.txt"))
hs[syn == "-", syn := ""]; bd[syn == "-", syn := ""]
# THE symbol table. Every symbol on every page comes from NCBI's current gene records, by gene ID. Genome annotation files also carry symbols,
# but those are frozen when the annotation is released, so they are never shown. R/audit.js checks this at the end and stops the build if one slips through.
NOW <- fread(cmd = sprintf("(gzip -dc %s; gzip -dc %s; gzip -dc %s) | awk -F'\\t' -v OFS='\\t' '$1==9606||$1==10090||$1==9031||$1==59729||$1==9103||$1==8839||$1==8496||$1==8364||$1==7955{print $2,$3,$1}'", f("hsa.gz"), f("mus.gz"), f("nmv.gz")),
             header = FALSE, sep = "\t", quote = "", na.strings = NULL, col.names = c("id", "sym", "tax"))
stopifnot("gene records are missing for a species" = all(NOW[, .N, by = tax]$N > 10000), uniqueN(NOW$tax) == 9L)
fwrite(NOW, f("now.tsv"), sep = "\t", quote = FALSE)
is_loc <- function(s) grepl("^LOC[0-9]+$", s)
is_ph  <- function(s) grepl("^(C([0-9]+|X|Y)orf[0-9]+|KIAA[0-9]+|FAM[0-9]+[A-Z]*[0-9]*)$", s, ignore.case = TRUE)
is_bph <- function(s) is_ph(s) | grepl("^C[0-9A-Z]+H[0-9XY]+orf[0-9]+", s, ignore.case = TRUE)   # bird style, e.g. C8H1orf26

# ---- 4. orthology ------------------------------------------------------------------------------
# NCBI's file is one row per (human gene, other gene). Keep rows whose other gene is a bird's.
fwrite(bd[, .(id)], f("bird_ids.txt"), col.names = FALSE)
ort <- fread(cmd = sprintf("gzip -dc %s | awk -F'\\t' -v OFS='\\t' 'NR==FNR{b[$1];next} $1==9606 && ($5 in b){print $2,$5}' %s -", f("orth.gz"), f("bird_ids.txt")),
             header = FALSE, col.names = c("hid", "id"))
bd <- merge(bd, unique(ort, by = "id"), by = "id", all.x = TRUE)

hg <- fread(f("hgnc.txt"), quote = "", select = c("symbol", "name", "prev_symbol", "alias_symbol", "entrez_id", "hgnc_id", "ensembl_gene_id"), na.strings = NULL)
unq <- function(x) gsub('"', "", x)
hg[, `:=`(prev = unq(prev_symbol), alias = unq(alias_symbol))]
prev <- hg[prev != "", .(p = strsplit(prev, "|", fixed = TRUE)[[1]]), by = symbol]
prevkey <- paste(toupper(prev$p), prev$symbol)

hc <- fread(cmd = paste("gzip -dc", f("hcop.gz")), quote = "", select = c("human_symbol", "chicken_entrez_gene", "support"), na.strings = NULL)
hc <- hc[grepl("^[0-9]+$", chicken_entrez_gene)]
hc[, n := vapply(strsplit(support, ",", fixed = TRUE), uniqueN, 1L)]
hc <- hc[, .(n = max(n)), by = .(id = as.integer(chicken_entrez_gene), human_symbol)][order(id, -n, human_symbol)]
hc <- hc[, .(hcop = paste(head(paste0(human_symbol, ":", n), 3), collapse = "|")), by = id]

# CGNC's header is missing its Ensembl column name, so the names are given here.
cg <- fread(cmd = sprintf("awk -F'\\t' -v OFS='\\t' '$1 ~ /^[0-9]+$/{print $1,$2,$3,$4,$5,$6,$7,$8}' %s", f("cgnc.txt")), header = FALSE, sep = "\t", quote = "", na.strings = NULL)
setnames(cg, c("cgnc", "id", "ens", "cgsym", "cgname", "cgsyn", "cgst", "cgdate"))
cg[, id := suppressWarnings(as.integer(id))]
cg <- cg[!is.na(id) & grepl("^\\d{4}-\\d\\d-\\d\\d$", cgdate)]

# ---- 5. bird species -----------------------------------------------------------------------------
sp <- bd[, .(pc = .N, loc = sum(is_loc(sym)), able = sum(is_loc(sym) & !is.na(hid))), by = tax][pc >= MIN_PC & tax != CHICKEN]
sp[, ord := vapply(tax, order_of, 1L)]
sp[, `:=`(name = unname(sci[as.character(tax)]), common = unname(com[as.character(tax)]), order = unname(sci[as.character(ord)]))]
# no main common name at NCBI: use its second one, then the species' name for a subspecies, then the standard English name in bird_names.csv
alt <- fread(cmd = sprintf("awk -F'\\t[|]\\t' '$4 ~ /^common name/ {print $1\"\\t\"$2}' %s", f("names.dmp")), header = FALSE, sep = "\t", quote = "", col.names = c("tax", "n"))
sp[is.na(common), common := alt$n[match(tax, alt$tax)]]
sp[is.na(common) & lengths(strsplit(name, " ")) == 3L, common := unname(com[names(sci)[match(sub(" [^ ]+$", "", name), sci)]])]
own <- fread("R/bird_names.csv"); sp[is.na(common), common := own$common[match(name, own$name)]]
if (anyNA(sp$common)) message("birds with no common name, add them to R/bird_names.csv: ", paste(sp[is.na(common), name], collapse = ", "))
sp[is.na(common), common := ""]; sp[is.na(order), order := "Unplaced"]
sp[, k := fcase(order == "Galliformes", 0L, order == "Anseriformes", 1L, default = 2L)]
sp[, os := .N, by = order]
setorder(sp, k, -os, order, name); sp[, i := .I - 1L]

# ---- 6. one record per gene: every human protein-coding gene, and chicken genes with no human one ---
ck <- bd[tax == CHICKEN]
mem <- merge(bd[!is.na(hid) & tax %in% sp$tax, .(hid, id, sym, tax)], sp[, .(tax, i)], by = "tax")
mem <- unique(mem, by = c("hid", "i"))
nb <- mem[, .(nb = .N), by = hid]
h <- hs[type == "protein-coding" | id %in% ck$hid, .(hid = id, hsym = sym, hname = name)]
h <- merge(h, hg[, .(hid = suppressWarnings(as.integer(entrez_id)), prev, alias)][!is.na(hid)][!duplicated(hid)], by = "hid", all.x = TRUE)
g <- merge(h, unique(ck[!is.na(hid)], by = "hid")[, .(hid, cid = id, csym = sym, cname = name, csyn = syn, chr)], by = "hid", all.x = TRUE)
# Some human genes with no linked chicken gene do have one under the same symbol: join those by symbol and flag them.
free <- ck[is.na(hid) & !is_loc(sym)][, key := toupper(sym)][!duplicated(key) & !key %in% key[duplicated(key)]]
g[, linked := !is.na(cid)]
j <- g[, which(!linked & toupper(hsym) %in% free$key)]
m <- free[match(toupper(g$hsym[j]), key)]
g[j, `:=`(cid = m$id, csym = m$sym, cname = m$name, csyn = m$syn, chr = m$chr)]
solo <- ck[!id %in% g$cid, .(cid = id, csym = sym, cname = name, csyn = syn, chr)]
g <- rbind(g, solo, fill = TRUE)
g <- merge(g, nb, by = "hid", all.x = TRUE)
g <- merge(g, hc, by.x = "cid", by.y = "id", all.x = TRUE)
g <- merge(g, unique(cg, by = "id")[, .(cid = id, cgnc, cgsym, cgst, cgdate)], by = "cid", all.x = TRUE)
g[is.na(nb), nb := 0L]
g <- g[!(is.na(cid) & nb == 0)]                      # human genes that no bird has are left out
# every chicken symbol in use, non-coding genes included
all_ck <- fread(cmd = sprintf("gzip -dc %s | awk -F'\\t' -v OFS='\\t' '$1==9031{print $3,$2,$10}'", f("nmv.gz")), header = FALSE, sep = "\t", quote = "", na.strings = NULL)
used <- toupper(all_ck$V1)
# records that are not protein-coding but hold a symbol, so the pages can say which one is in the way
others <- all_ck[V3 != "protein-coding" & !is_loc(V1), .(sym = V1, id = V2, type = V3)]
g[, taken := !is.na(cid) & !is.na(hid) & toupper(csym) != toupper(hsym) & toupper(hsym) %in% used]
old  <- function(c, h) paste(toupper(c), h) %in% prevkey
g[, st := fcase(
  is.na(cid),                                                   "missing",  # human gene, in other birds, no chicken gene
  !is.na(hid) & !linked,                                        "unlinked", # same symbol in both, but NCBI has not linked them
  is.na(hid) & is_loc(csym),                                    "orphan",   # LOC, no NCBI ortholog group
  is.na(hid),                                                   "solo",     # named, no human ortholog
  is_loc(csym) & (is_ph(hsym) | is_loc(hsym)),                  "waiting",  # LOC, and human has only a placeholder
  is_loc(csym),                                                 "ready",    # LOC, human ortholog has a real name
  toupper(csym) == toupper(hsym),                               "match",
  old(csym, hsym) | (is_bph(csym) & !is_ph(hsym) & !is_loc(hsym)), "old",   # behind the current human symbol
  default =                                                     "differs")]
setorder(g, hsym, csym, na.last = TRUE)

# "missing" means no chicken gene by NCBI, by symbol or by HCOP. Where HCOP does point to a chicken gene, keep that as a hint.
hc_all <- fread(cmd = paste("gzip -dc", f("hcop.gz")), quote = "", select = c("human_symbol", "chicken_entrez_gene", "support"), na.strings = NULL)
hc_all <- hc_all[grepl("^[0-9]+$", chicken_entrez_gene)][, id := as.integer(chicken_entrez_gene)][ck[, .(id, csym2 = sym)], on = "id", nomatch = NULL]
hc_all[, n := vapply(strsplit(support, ",", fixed = TRUE), uniqueN, 1L)]
hint <- unique(hc_all[order(human_symbol, -n)], by = c("human_symbol", "csym2"))[, .(hint = paste(head(paste0(csym2, ":", n), 3), collapse = "|")), by = human_symbol]
g[st == "missing", hcop := hint$hint[match(hsym, hint$human_symbol)]]
g[st == "missing" & !is.na(hcop), st := "possible"]

# ---- 7. what each bird calls it ------------------------------------------------------------------
mem <- merge(mem, h[, .(hid, hsym)], by = "hid")
mem[, code := fcase(is_loc(sym), "L", toupper(sym) == toupper(hsym), "s", is_bph(sym), "p", default = "d")]
S <- nrow(sp)
strip <- mem[, { v <- rep(".", S); v[i + 1L] <- code
                 x <- code != "s"
                 .(s = paste(v, collapse = ""), x = paste(paste0(i[x], ":", fifelse(code[x] == "L", as.character(id[x]), sym[x])), collapse = "|")) }, by = hid]

# ---- 8. zebra finch: annotation 106 (2021 assembly) against the complete 2025 genome -------------------
ft <- function(file) {
  x <- fread(cmd = sprintf("gzip -dc %s | awk -F'\\t' -v OFS='\\t' '$1==\"gene\" && $2==\"protein_coding\"{print $16,$15,$6,$8,$9}'", f(file)),
             header = FALSE, col.names = c("id", "sym", "chr", "start", "end"), sep = "\t", quote = "", na.strings = NULL)
  x[chr == "", chr := "Unplaced"]; unique(x, by = "id") }
zo <- ft("zf_old.gz"); zn <- ft("zf_new.gz")
now <- bd[tax == FINCH, .(id, cur = sym, name, hid)]
zadd <- merge(zn[!id %in% zo$id], now, by = "id", all.x = TRUE)
zadd <- zadd[!is.na(cur)]                                             # NCBI has withdrawn these since the annotation
zdrop <- zo[!id %in% zn$id]
zadd[, renum := !is_loc(cur) & toupper(cur) %in% toupper(zdrop$sym)]   # same symbol under a retired ID: not really new
gk <- g[!is.na(hid), .(hid, hsym, csym, cid, st)]
zadd <- merge(zadd, gk, by = "hid", all.x = TRUE)[order(-(!is.na(hid)), cur)]
zf_out <- list(
  old = nrow(zo), new = nrow(zn), added = nrow(zadd), renumbered = sum(zadd$renum), dropped = nrow(zdrop),
  chr = merge(zo[, .(old = .N), by = chr], zn[, .(new = .N), by = chr], by = "chr", all = TRUE),
  rows = zadd[, .(id, cur, name = fifelse(is.na(name), "", name), chr, renum = as.integer(renum), hsym, csym, cid, st)])
zf_out$chr[is.na(old), old := 0L][is.na(new), new := 0L]

# ---- 8b. disease and biology areas -----------------------------------------------------------------
# Every area is defined on the human gene. Three sources:
#   mondo: GenCC gene-disease records (Definitive, Strong, Moderate or Supportive) under these MONDO terms, minus "not"
#   gwas : GWAS Catalog associations at p < 5e-8 with the variant inside the gene, for these diagnoses
#   go   : Gene Ontology biological processes under these terms
# MONDO's own "psychiatric disorder" branch is not used: in GenCC it is mostly ataxias and metabolic diseases.
AREAS <- list(
  list(k = "psychiatry", grp = "Human disease", t = "Psychiatry", mondo = c("MONDO:0005084", "MONDO:0005258", "MONDO:0005090"),
       gwas = c("schizophrenia", "schizoaffective disorder", "bipolar disorder", "bipolar I disorder", "bipolar II disorder", "major depressive disorder",
                "attention deficit-hyperactivity disorder", "autism spectrum disorder", "autism", "post-traumatic stress disorder", "anorexia nervosa",
                "obsessive-compulsive disorder", "Tourette syndrome", "anxiety disorder", "generalized anxiety disorder", "panic disorder",
                "alcohol dependence", "opioid use disorder", "cannabis dependence", "substance-related disorder")),
  list(k = "neurodevelopment", grp = "Human disease", t = "Neurodevelopmental disorders", mondo = "MONDO:0700092"),
  list(k = "neurology", grp = "Human disease", t = "Neurology", mondo = "MONDO:0005071", not = "MONDO:0700092",
       gwas = c("Alzheimer disease", "late-onset Alzheimers disease", "Parkinson disease", "multiple sclerosis", "migraine disorder", "migraine with aura",
                "migraine without aura", "restless legs syndrome", "amyotrophic lateral sclerosis", "epilepsy", "idiopathic generalized epilepsy", "Ischemic stroke",
                "stroke disorder", "Lewy body dementia", "frontotemporal dementia", "narcolepsy", "essential tremor")),
  list(k = "heart", grp = "Human disease", t = "Heart and blood vessels", mondo = "MONDO:0004995"),
  list(k = "immune-disease", grp = "Human disease", t = "Immune disorders", mondo = "MONDO:0005046"),
  list(k = "cancer", grp = "Human disease", t = "Cancer", mondo = "MONDO:0045024"),
  list(k = "eye-ear", grp = "Human disease", t = "Eye and hearing", mondo = c("MONDO:0005328", "MONDO:0005365")),
  list(k = "muscle-skeleton", grp = "Human disease", t = "Muscle and skeleton", mondo = "MONDO:0002081"),
  list(k = "metabolic", grp = "Human disease", t = "Metabolism", mondo = "MONDO:0005066"),
  list(k = "endocrinology", grp = "Human disease", t = "Endocrinology", mondo = "MONDO:0005151", go = c("GO:0009755", "GO:0042445", "GO:0046879")),   # plus hormone signaling, metabolism and secretion
  # The areas below were added because chicken is an established model for them. why: the paper that shows it (sentence, link text, DOI).
  list(k = "dermatology", grp = "Human disease", t = "Dermatology", mondo = "MONDO:0005093", go = c("GO:0043588", "GO:0008544"),
       why = c("Feather buds are a classic system for how skin layers signal to each other and make keratin.", "Haake and others 1984", "10.1016/0012-1606(84)90240-9")),
  list(k = "hematology", grp = "Human disease", t = "Hematology", mondo = "MONDO:0005570", go = "GO:0030097",
       why = c("The idea of the blood stem cell and other basics of blood formation came from work on chick embryos.", "Nagai and others 2018", "10.1387/ijdb.170291gs")),
  list(k = "aging", grp = "Human disease", t = "Aging", mondo = c("MONDO:0019303", "MONDO:0100137"), go = c("GO:0000723", "GO:0090398"), genage = TRUE,
       why = c("Chicken has been proposed as a model for aging through its telomeres.", "Swanberg and others 2010", "10.1016/j.exger.2010.04.002")),
  list(k = "kidney", grp = "Human disease", t = "Kidney", mondo = "MONDO:0005240", go = "GO:0072001",
       why = c("Chick embryos let researchers film the first kidney duct as it grows.", "Attia and others 2015", "10.1002/dvdy.24241")),
  list(k = "cilia", grp = "Human disease", t = "Cilia disorders", mondo = "MONDO:0005308", go = "GO:0044782",
       why = c("The talpid chicken lines carry cilia defects like those in human ciliopathies.", "Schock and others 2016", "10.1016/j.ydbio.2015.10.024")),
  list(k = "reproductive-disease", grp = "Human disease", t = "Reproductive disorders", mondo = "MONDO:0005039",
       why = c("The laying hen is the main animal that develops ovarian cancer on its own at a high rate.", "Johnson and Giles 2013", "10.1038/nrc3535")),
  list(k = "embryology", grp = "Embryology", t = "Embryo development", go = "GO:0009790"),
  list(k = "nervous-system", grp = "Embryology", t = "Nervous system formation", go = "GO:0007399"),
  list(k = "face-limb", grp = "Embryology", t = "Face and limb formation", go = c("GO:0060021", "GO:0060323", "GO:1904888", "GO:0060173"),
       why = c("Work on chick wing buds revealed the signals that pattern limbs.", "Davey and others 2018", "10.1387/ijdb.170315CT")),
  list(k = "growth", grp = "Farm-relevant biology", t = "Muscle and growth", go = c("GO:0061061", "GO:0040007")),
  list(k = "reproduction", grp = "Farm-relevant biology", t = "Reproduction", go = "GO:0022414"),
  list(k = "immune-response", grp = "Farm-relevant biology", t = "Immune response", go = "GO:0006955"),
  list(k = "virus", grp = "Farm-relevant biology", t = "Defense against viruses", go = "GO:0009615",
       why = c("Chickens appear to lack several antiviral genes, including RIG-I, so some genes listed here as missing may be truly absent.", "Magor and others 2013", "10.1016/j.dci.2013.04.010")),
  list(k = "bone", grp = "Farm-relevant biology", t = "Bone formation", go = "GO:0001503"),
  list(k = "fat", grp = "Farm-relevant biology", t = "Fat metabolism", go = "GO:0006629"))
obo <- function(file) {
  e <- fread(cmd = sprintf("awk '/^\\[/{t=($0==\"[Term]\");id=\"\"} t&&/^id: /{id=$2} t&&/^name: /{print id\"\\tname\\t\"substr($0,7)} t&&/^is_a: /{print id\"\\tup\\t\"$2} t&&/^relationship: part_of /{print id\"\\tup\\t\"$3}' %s", f(file)),
             header = FALSE, sep = "\t", quote = "", col.names = c("id", "rel", "val"))
  list(up = e[rel == "up"], name = e[rel == "name"][, setNames(val, id)]) }
below <- function(o, roots) { s <- roots; fr <- roots; while (length(fr)) { fr <- setdiff(o$up[val %in% fr, id], s); s <- c(s, fr) }; s }
mo <- obo("mondo.obo"); go <- obo("go.obo")
GN <- go$name; GU <- go
allr <- unlist(lapply(AREAS, function(a) c(a$mondo, a$not, a$go)))
stopifnot("an area's ontology term no longer exists" = all(allr %in% c(names(mo$name), names(go$name))))
hx <- hg[, .(hid = suppressWarnings(as.integer(entrez_id)), symbol, hgnc_id, ens = ensembl_gene_id)][!is.na(hid)]
gc <- fread(f("gencc.tsv"), quote = "\"", select = c("gene_curie", "disease_curie", "disease_title", "classification_title"))
gc <- gc[classification_title %in% c("Definitive", "Strong", "Moderate", "Supportive")]
gc[, `:=`(hid = hx$hid[match(gene_curie, hx$hgnc_id)], w = match(classification_title, c("Definitive", "Strong", "Moderate", "Supportive")))]
gc <- unique(gc[!is.na(hid)][order(w)], by = c("hid", "disease_curie"))
ga <- fread(cmd = sprintf("gzip -dc %s | awk -F'\\t' -v OFS='\\t' '$0 !~ /^!/ && $9==\"P\" && $4 !~ /NOT/{print $3,$5,$7}'", f("goa.gz")), header = FALSE, col.names = c("symbol", "go", "ev"), sep = "\t", quote = "")
ga[, hid := hx$hid[match(symbol, hx$symbol)]]; ga <- unique(ga[!is.na(hid)][order(ev == "IEA")], by = c("hid", "go"))
gw <- fread(cmd = sprintf("unzip -p %s | awk -F'\\t' -v OFS='\\t' 'NR>1 && $29>=7.30103 && $18!=\"\"{print $18,$35}'", f("gwas.zip")), header = FALSE, col.names = c("ens", "trait"), sep = "\t", quote = "")
traits <- unlist(lapply(AREAS, `[[`, "gwas"))
gw <- unique(gw)[, .(ens = trimws(strsplit(ens, ",", fixed = TRUE)[[1]])), by = .(i = seq_len(nrow(unique(gw))), trait)]
gw <- gw[, .(trait = strsplit(trait, ", ", fixed = TRUE)[[1]]), by = .(i, ens)]
gwall <- copy(gw)[, hid := hx$hid[match(ens, hx$ens)]][!is.na(hid)]      # every trait, for the disease search below
gw <- gw[trait %in% traits]
gw[, hid := hx$hid[match(ens, hx$ens)]]; gw <- gw[!is.na(hid), .N, by = .(hid, trait)]
# GenAge: human genes linked to ageing (genomics.senescence.info). A copy is kept in state/ in case the site is down.
gaf <- "state/genage_human.csv"; try(if (fresh || !file.exists(f("genage.zip"))) get_file("genage.zip", "https://genomics.senescence.info/genes/human_genes.zip"))
try({ z <- fread(cmd = sprintf("unzip -p %s genage_human.csv", f("genage.zip"))); if (nrow(z) > 200) fwrite(z[, .(symbol, entrez = `entrez gene id`)], gaf) })
AGE <- fread(gaf)$entrez
few <- function(x, n = 3) paste0(paste(head(x, n), collapse = "; "), if (length(x) > n) sprintf("; and %d more", length(x) - n) else "")
ar <- rbindlist(lapply(seq_along(AREAS), function(j) { a <- AREAS[[j]]; r <- list()
  if (!is.null(a$mondo)) { d <- below(mo, a$mondo); if (!is.null(a$not)) d <- setdiff(d, below(mo, a$not)); r$m <- gc[disease_curie %in% d, .(o = 1L, e = few(unique(disease_title))), by = hid] }
  if (!is.null(a$gwas)) r$g <- gw[trait %in% a$gwas][order(-N), .(o = 2L, e = paste("GWAS:", few(unique(trait), 99))), by = hid]
  if (!is.null(a$go)) { d <- below(GU, a$go); r$p <- ga[go %in% d, .(o = 3L, e = few(unname(GN[go]))), by = hid] }
  if (!is.null(a$genage)) r$a <- data.table(hid = unique(AGE), o = 2L, e = "GenAge ageing gene")
  rbindlist(r)[order(o), .(a = j - 1L, e = paste(e, collapse = " | ")), by = hid] }))
ar <- ar[hid %in% g$hid]
# Disease search: every MONDO disease with a gene, counting genes recorded for it or for any narrower disease.
# GWAS traits count when their name is a MONDO disease name or synonym.
sy <- fread(cmd = sprintf("awk '/^\\[/{t=($0==\"[Term]\")} t&&/^id: /{id=$2} t&&/^synonym: .* EXACT/{if(match($0,/\"[^\"]+\"/))print id\"\\t\"substr($0,RSTART+1,RLENGTH-2)}' %s", f("mondo.obo")), header = FALSE, sep = "\t", quote = "", col.names = c("id", "syn"))
key_of <- rbind(data.table(id = names(mo$name), k = tolower(mo$name)), sy[, .(id, k = tolower(syn))])[grepl("^MONDO:", id)][!duplicated(k)]
gwall[, id := key_of$id[match(tolower(iconv(trait, "UTF-8", "ASCII//TRANSLIT", sub = "")), key_of$k)]]
own <- unique(rbind(gc[, .(id = disease_curie, hid, src = "g")], gwall[!is.na(id), .(id, hid, src = "w")]))[hid %in% g$hid & id %in% names(mo$name)]
up <- mo$up[grepl("^MONDO:", id) & grepl("^MONDO:", val)]; all_d <- own; step <- own
repeat { step <- unique(up[step, on = "id", allow.cartesian = TRUE, nomatch = NULL][, .(id = val, hid, src)]); step <- fsetdiff(step, all_d); if (!nrow(step)) break; all_d <- rbind(all_d, step) }
dz <- all_d[, .(g = list(sort(unique(hid[src == "g"]))), w = list(sort(unique(hid[src == "w"]))), n = uniqueN(hid)), by = id][n <= 1500]
dz[, name := unname(mo$name[id])]; sy <- sy[id %in% dz$id & nchar(syn) <= 60][, head(.SD, 8), by = id][, .(syn = paste(syn, collapse = "|")), by = id]; dz[, syn := fcoalesce(sy$syn[match(id, sy$id)], "")]
dz <- dz[order(-n)][!duplicated(name)]
stopifnot("an area came out empty: a source changed its format?" = all(tabulate(ar$a + 1L, length(AREAS)) > 50))

wj <- function(x, name) write_json(x, file.path(out, name), auto_unbox = TRUE, na = "null", null = "null", dataframe = "values", digits = NA)
source("R/tools.R")
source("R/trees.R")

# ---- 9. history and what changed ---------------------------------------------------------------------
today <- format(Sys.time(), "%Y-%m-%d", tz = "UTC")
cnt <- function(s) sum(g$st == s)
ph_h <- g[!is.na(hid) & is_ph(hsym)]
sm <- data.table(date = today, chicken_pc = nrow(ck), chicken_loc = sum(is_loc(ck$sym)), ready = cnt("ready"), waiting = cnt("waiting"),
                 outdated = cnt("old"), orphan = cnt("orphan"), missing = cnt("missing"), possible = cnt("possible"), unlinked = cnt("unlinked"),
                 human_placeholder = sum(hs$type == "protein-coding" & is_ph(hs$sym)), finch_loc = bd[tax == FINCH, sum(is_loc(sym))])
stopifnot("chicken gene count collapsed: bad download?" = sm$chicken_pc > 15000,
          "ortholog groups collapsed: bad download?" = uniqueN(ort$hid) > 10000, "CGNC file looks empty" = nrow(cg) > 20000)
hf <- "state/history.csv"; hist <- if (file.exists(hf)) fread(hf, colClasses = list(character = "date")) else sm[0]
hist <- rbind(hist[date != today], sm, fill = TRUE); fwrite(hist, hf)

snap <- rbind(ck[, .(sp = "chicken", id, sym)], bd[tax == FINCH, .(sp = "zebra finch", id, sym)], hs[type == "protein-coding", .(sp = "human", id, sym)])
setorder(snap, sp, id)
sf <- "state/symbols.csv"; cf <- "state/changes.csv"
chg <- if (file.exists(cf)) fread(cf, colClasses = "character") else data.table(date = character(), sp = character(), id = character(), from = character(), to = character())
if (file.exists(sf)) {
  d <- merge(fread(sf), snap, by = c("sp", "id"), all = TRUE, suffixes = c(".a", ".b"))
  d <- d[is.na(sym.a) | is.na(sym.b) | sym.a != sym.b, .(date = today, sp, id = as.character(id), from = fcoalesce(sym.a, ""), to = fcoalesce(sym.b, ""))]
  chg <- rbind(d, chg)
}
fwrite(chg, cf); fwrite(snap, sf)
edits <- cg[cgdate >= format(as.Date(today) - 120, "%Y-%m-%d") & !is_loc(cgsym)][order(-cgdate, cgsym), .(id, cgsym, cgname, cgst, cgdate)]

# ---- 10. write ----------------------------------------------------------------------------------------
# protein domains (Pfam, from UniProt). Not essential, so a failed download only leaves the column empty.
pfam <- function(n, q) tryCatch({
  get_file(n, paste0("https://rest.uniprot.org/uniprotkb/stream?query=", q, "&fields=accession,xref_geneid,xref_pfam_full&format=tsv&compressed=true"))
  x <- fread(cmd = sprintf("gzip -dc %s", f(n)), sep = "\t", quote = "", header = TRUE, col.names = c("acc", "gene", "pf"))
  x <- x[gene != "", .(id = as.integer(unlist(strsplit(gene, ";")))), by = .(acc, pf)][!is.na(id)]
  dm <- x[, .(d = unlist(regmatches(pf, gregexpr("PF[0-9]+; [^;]+", pf)))), by = .(id, acc, pf)]
  dm[, d := sub("^PF[0-9]+; ", "", d)]
  merge(unique(x[, .(id)]), dm[, .(d = paste(sort(unique(d)), collapse = "|")), by = id], by = "id", all.x = TRUE)[is.na(d), d := ""][]
}, error = function(e) { message("no protein domains: ", conditionMessage(e)); data.table(id = integer(), d = character()) })
dc <- pfam("up_chicken.gz", "organism_id:9031+AND+database:geneid"); dh <- pfam("up_human.gz", "organism_id:9606+AND+reviewed:true+AND+database:geneid")
g[, `:=`(ty = as.integer(taken), dc = dc$d[match(cid, dc$id)], dh = dh$d[match(hid, dh$id)])]
cat("domains known for", sum(!is.na(g$dc)), "chicken and", sum(!is.na(g$dh)), "human genes\n")
# where each source stood when it was read: its own version if it states one, else the date on its server
hdr <- function(n, k) { p <- f(paste0(n, ".hdr")); if (!file.exists(p)) return(NA_character_); v <- grep(paste0("^", k, ":"), readLines(p, warn = FALSE), ignore.case = TRUE, value = TRUE); if (length(v)) trimws(sub("^[^:]*:", "", tail(v, 1))) else NA_character_ }
moddate <- function(n) { v <- hdr(n, "last-modified"); if (is.na(v)) NA_character_ else format(as.Date(sub("^[A-Za-z]+, ", "", v), "%d %b %Y")) }
obover <- function(n) { v <- grep("^data-version:", readLines(f(n), n = 60, warn = FALSE), value = TRUE); if (length(v)) sub("^data-version: *", "", v[1]) else NA_character_ }
SRC <- list(c("NCBI Gene, human", "hsa.gz"), c("NCBI Gene, mouse", "mus.gz"), c("NCBI Gene, other vertebrates", "nmv.gz"), c("NCBI gene orthologs", "orth.gz"), c("NCBI Taxonomy", "tax.tgz"), c("HGNC", "hgnc.txt"), c("HCOP", "hcop.gz"), c("CGNC", "cgnc.txt"), c("GenCC", "gencc.tsv"), c("MONDO", "mondo.obo"), c("Gene Ontology", "go.obo"), c("Gene Ontology human annotations", "goa.gz"), c("GWAS Catalog", "gwas.zip"), c("UniProt (Pfam domains)", "up_chicken.gz"))
SOURCES <- lapply(SRC, function(x) { n <- x[2]; v <- if (grepl("obo$", n)) obover(n) else if (n == "up_chicken.gz") { r <- hdr(n, "x-uniprot-release"); if (is.na(r)) r else paste("release", r) } else NA_character_
  list(x[1], if (is.na(v)) "" else v, { d <- moddate(n); if (is.na(d)) "" else d }, if (n == "cgnc.txt") cg_date else if (file.exists(f(n))) format(file.mtime(f(n)), "%Y-%m-%d", tz = "UTC") else "") })
ASM <- lapply(seq_len(nrow(SP5)), function(j) list(SP5$name[j], SP5$asm[j]))
# one dated copy of the main table for each month, so a result can be traced back to the data it came from
dir.create("state/snapshots", showWarnings = FALSE)
if (!length(list.files("state/snapshots", paste0("^henome-", substr(today, 1, 7))))) { k <- gzfile(sprintf("state/snapshots/henome-%s.csv.gz", today), "w")
  write.csv(g[!is.na(cid), .(ncbi_gene = cid, chicken_symbol = csym, chicken_name = cname, human_gene = hid, human_symbol = hsym, status = st, cgnc_id = cgnc, cgnc_symbol = cgsym, cgnc_status = cgst, birds_in_group = nb, hcop, neighbors_human = syh, neighbors_bird = syb)], k, row.names = FALSE, na = ""); close(k) }
unlink(file.path(out, "snapshots"), recursive = TRUE); dir.create(file.path(out, "snapshots")); invisible(file.copy(list.files("state/snapshots", full.names = TRUE), file.path(out, "snapshots")))
wj(list(cols = c("hid","hsym","hname","prev","alias","cid","csym","cname","csyn","chr","cgnc","cgsym","cgst","cgdate","st","taken","nb","hcop","syh","syb","loc","cand","gc","asm","ens","cens","pubs","dc","dh"),
        rows = g[, .(hid,hsym,hname,prev,alias,cid,csym,cname,csyn,chr,cgnc,cgsym,cgst,cgdate,st,ty,nb,hcop,syh,syb,loc,cand,gc,asm,ens,cens,pubs,dc,dh)], others = others), "genes.json")
wj(list(rows = strip[, .(hid, s, x)]), "birds.json")
wj(zf_out, "finch.json")
wj(list(areas = lapply(AREAS, function(a) list(k = a$k, grp = a$grp, t = a$t, src = c("GenCC", "GWAS Catalog", "GenAge", "Gene Ontology")[c(!is.null(a$mondo), !is.null(a$gwas), !is.null(a$genage), !is.null(a$go))], why = a$why)), rows = ar[, .(hid, a, e)]), "areas.json")
wj(list(rows = lapply(seq_len(nrow(dz)), function(j) list(dz$name[j], dz$syn[j], I(dz$g[[j]]), I(dz$w[[j]])))), "diseases.json"); cat("diseases", nrow(dz), "\n")
print(ar[, .N, by = a][, area := vapply(AREAS, `[[`, "", "t")[a + 1L]][])
wj(list(built = today, summary = as.list(sm), species = sp[, .(tax, name, common, order, pc, loc, able)],
        history = lapply(seq_len(nrow(hist)), function(j) as.list(hist[j])), changes = head(chg, 3000), edits = head(edits, 1500), edits_total = nrow(edits),
        sources = SOURCES, assemblies = ASM, cgnc_date = cg_date, snapshots = I(sort(list.files("state/snapshots"), decreasing = TRUE))), "meta.json")
print(t(sm)); print(g[, .N, by = st]); cat("species", S, "| finch", zf_out$old, zf_out$new, zf_out$added, zf_out$renumbered, zf_out$dropped, "| edits", nrow(edits), "\n")
if (system("node R/treecheck.js") != 0) stop("tree checks failed")
if (system(paste("node R/audit.js", shQuote(f("now.tsv")))) != 0) stop("some symbols do not match NCBI")
