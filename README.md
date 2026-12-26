# Henome

Chicken gene names, checked against human and other birds.

**Website: https://jkeroack.github.io/Henome/**

A website that tracks chicken gene symbols against human and other birds, and rebuilds itself every Monday.
It is independent of the Chicken Gene Nomenclature Consortium. Suggested names are candidates, not approved names.

## Links, snapshots and outages

`#gene/107055197` opens a gene by its NCBI ID (`#tree/` and `#neighbors/` work the same way), so links survive a change of symbol. `state/snapshots/` keeps one dated copy of the main table per month. `state/cgnc.txt.gz` is a copy of CGNC's download, refreshed monthly and used only when their site is down.

## Author and citation

Created by Jacob Keroack, independent researcher. ORCID [0000-0001-9523-6718](https://orcid.org/0000-0001-9523-6718), jacobkeroack@hotmail.com

To cite Henome, use the "Cite this repository" button on GitHub (it reads `CITATION.cff`) or this DOI, which always leads to the newest version: [10.5281/zenodo.25668930](https://doi.org/10.5281/zenodo.25668930). Each GitHub release gets its own DOI from Zenodo as well; version 1.0.0 is [10.5281/zenodo.25668931](https://doi.org/10.5281/zenodo.25668931).

Henome's own code is under the MIT License (`LICENSE`). FastTree, in `third_party/` and `docs/fasttree.js`, stays under the GNU GPL. The gene data keep the terms of their sources.

## Put it online (free)

You need a free GitHub account and a web browser. Nothing gets installed on your computer.

1. **Unzip** the download. Inside is a folder called `site`. Open it, so you can see `docs`, `R`, `state` and `.github`.
2. **Make a repository.** On GitHub choose **+ > New repository**. Name it `henome`, choose **Public**, turn on **Add a README**, and create it. The name becomes part of the web address.
3. **Turn on the website.** In the repository open **Settings > Pages**. Under "Build and deployment", set **Source** to **GitHub Actions**. Do this before uploading.
4. **Upload.** Go back to the repository's main page and choose **Add file > Upload files**. Select everything *inside* the `site` folder (not the folder itself), drag it in, wait for the list to finish, and commit to `main`.
5. **Check one file.** The repository must now have `.github/workflows/weekly.yml`. If it is missing, choose **Add file > Create new file**, type `.github/workflows/weekly.yml` as the name, paste in that file's contents, and commit.
6. **Wait.** Open the **Actions** tab. "Weekly rebuild" should be running, and the first run can take up to an hour or so. A green tick means it worked.
7. **Visit** `https://YOUR-USERNAME.github.io/henome/`. The address is also shown under Settings > Pages.

If a run shows a red cross, open it, open the failed step and read the last few lines. Often a source site was down, and **Re-run jobs** fixes it.

Editing only the pages in `docs/` republishes in a few minutes with the data from the last build. Changing anything in `R/` or `docs/treeworker.js` rebuilds the data.

To rebuild at any time: **Actions > Weekly rebuild > Run workflow**. If a run fails (for example because a source site is down), the last good version stays online.

## Files

| Path | What it is |
|---|---|
| `R/build.R` | Downloads the public files, matches genes, writes the page's data |
| `R/tools.R` | Gene families, neighborhoods, missing-gene leads, broiler and layer comparison, retired IDs |
| `R/audit.js` | Runs last. Compares every gene symbol in the site's data with NCBI's current gene records and stops the build if any differ |
| `R/bird_names.csv` | English names for birds that have none at NCBI |
| `R/trees.R`, `R/treecheck.js` | Protein files for the tree builder, and the quick tree check on every candidate |
| `R/claimed.csv` | Families CGNC has published or is working on. Edit this by hand |
| `docs/index.html`, `docs/app.js` | The website |
| `docs/treeworker.js`, `docs/fasttree.js` | Alignment and tree building in the browser. `fasttree.js` is FastTree 2.2.1 compiled for the web (GPL, source and build command in `third_party/`) |
| `docs/export.js` | Excel, PDF, text and picture downloads |
| `docs/logo.svg`, `docs/icon.svg` | Logo and small icon |
| `state/history.csv` | One row of counts per build |
| `state/symbols.csv` | Symbols at the last build, used to find changes |
| `state/changes.csv` | Every symbol change seen so far |
| `.github/workflows/weekly.yml` | The Monday schedule |

## Run it on your own computer

`R/build.R` needs R with `data.table` and `jsonlite`, plus `curl`, `gzip`, `awk`, `tar`, `unzip`, `mafft`, `fasttree`, `diamond` and `node`. On Windows, run it inside WSL.

    Rscript R/build.R                 # about 2 GB; allow half an hour of downloads
    REUSE=yes Rscript R/build.R       # reuse the files in cache/
    Rscript -e 'servr::httd("docs")'  # view it (needs the servr package)

## How each list is defined

- **Naming candidate** (`ready` in the data): chicken gene is a LOC number; its NCBI human ortholog has a non-placeholder symbol. The page grades each one from its tree, HCOP, neighbors, protein domains, CGNC status and symbol availability; the rules are in `ev()` in `docs/app.js` and on the About page.
- **Out of date**: chicken uses a previous HGNC symbol, or a placeholder where human now has an informative name.
- **Conflicting**: chicken is named, and differs from its NCBI human ortholog for any other reason.
- **Not linked**: same symbol in both species, but no NCBI ortholog link.
- **Missing in chicken**: other birds have the ortholog; no chicken gene by NCBI or by symbol. "Uncertain" means HCOP points to one.
- **No ortholog**: chicken LOC gene in no NCBI human ortholog group.
- **Disease and biology**: areas are set in the `AREAS` list in `R/build.R`. Add one by giving it MONDO, GWAS Catalog or Gene Ontology terms. Unnamed genes with no NCBI ortholog are placed by the human gene HCOP links them to, and marked "HCOP only". An area can carry a `why` line: a sentence, link text and DOI showing chicken is used as a model for it. Aging also uses GenAge, with a copy kept in `state/`.
- **Rule flags**: named genes whose symbol or name departs from the CGNC or human guidelines. The rules are in `docs/app.js` (`formRules` and `nameRules`).
- **Neighbors**: of the five genes each side that have an ortholog in the other species, how many sit within 30 genes of the same place there.

## Turning off the evidence sheet

In `docs/app.js`, change `const SHEET = true;` to `false`.
- **Quick tree**: MAFFT and FastTree on each candidate, its human match and their closest relatives in nine species, rooted where the fewest gene duplications are needed. "Agrees" means the smallest group holding the chicken gene and any human gene holds only the expected one, with at least 90% support, and no other chicken gene sits closer to it. 70 to 89% reads "leans".

## Changing the name

"Henome" appears in the `<title>`, the header and the About page in `docs/index.html`, in `docs/app.js` (`CITE` and `ABOUT`), which are printed on downloads, and in `CITATION.cff`.
