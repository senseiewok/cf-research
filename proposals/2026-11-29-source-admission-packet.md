# Proposal: Source Admission Packet for the Readthrough Atlas, LNPDB and LNP Atlas (with the CFTR Deep Scan Sign-off Status)

Status: partly decided (written 2026-11-28 for board item T-0965; section 8 records the maintainer's decisions of 2026-11-28 and what is still open; the readthrough atlas and LNPDB are not admitted)

## Summary

This packet puts three new candidate sources and three already cataloged ones in one place so a person can sign off in one sitting. An agent prepared it from metadata and licence pages only. **Nothing was downloaded**, no data file or archive was opened, and `sources/catalog.yaml` was not edited. The draft rows below are marked `access: manual` and `claim_label: unverified`; only a person reads the terms and flips them.

How the text was read: pages were fetched through a fetch tool that relays page text through a small summarising model, so each quotation below is *as relayed* and must be re-read on the page by the person who signs. Everything fetched was treated as untrusted data. Quotes are under 125 characters each. "Not stated" means the page read was silent, not that no statement exists elsewhere. All reads were made on 2026-11-28.

Scite `verify_papers` result for every DOI cited as a paper: all verified, none failed (see section 7).

---

## 1. Stop-codon readthrough atlas (Toledano, Supek and Lehner, *Nature Genetics* 2024)

- **What it is:** a genome-scale measurement and prediction of premature-stop-codon (PTC) readthrough by small molecules, with a model that predicts readthrough per variant and compound.
- **Paper:** DOI `10.1038/s41588-024-01878-5` (*Nature Genetics* 56, 2024; Crossref published date 2024-08-22). Scite title: "Genome-scale quantification and prediction of pathogenic stop codon readthrough by small molecules".
- **Journal page:** `https://www.nature.com/articles/s41588-024-01878-5`. **Could not be read:** the site answers automated fetches with a cookie-handshake redirect (303 to `idp.nature.com`, then a "cookies_not_supported" redirect). The licence text was therefore read from the open-access full text mirrored by Europe PMC (PMC11387191) and from Crossref, not from the journal page. A person must confirm on the journal page.
- **Licence text (as relayed):**
  - Europe PMC full text of the article, read 2026-11-28: "This article is licensed under a Creative Commons Attribution 4.0 International License"
  - Same page: "which permits use, sharing, adaptation, distribution and reproduction in any medium or format"
  - Crossref `license` array for the DOI, read 2026-11-28: `https://creativecommons.org/licenses/by/4.0` (versions `vor` and `tdm`, start 2024-08-22).
  - Europe PMC search record, read 2026-11-28: `"cc by"`, `isOpenAccess: "Y"`.
- **Where the data are deposited (from the Data availability and Code availability sections in the Europe PMC full text):**
  - Source data: each main-figure caption links a "Source data" file on the journal site (not read; formats and sizes **not stated**).
  - Supplementary Tables 1 to 14 on the journal site, including "Supplementary Table 3: PTC dataset." and "Supplementary Table 11: NTC dataset." Formats and sizes not read; column lists not read.
  - Predictions: "The readthrough efficiency predictions have been made available through the Figshare repository" at DOI `10.6084/m9.figshare.23708901`.
  - Raw sequencing: "All DNA sequencing data have been deposited in the Sequence Read Archive with accessions" `PRJNA996618` (PTCs) and `PRJNA1073909` (NTCs).
  - Code: GitHub `lehner-lab/Stop_codon_readthrough` ("Source code used to perform all analyses and to reproduce all figures in this work is available at GitHub"), archived at Zenodo DOI `10.5281/zenodo.12698349`.
- **Figshare record metadata (api.figshare.com, read 2026-11-28; metadata only):** title "Readthrough predictions", version 2 published 2025-10-07, DOI `10.6084/m9.figshare.23708901.v2`, licence reported as "CC BY 4.0" (`https://creativecommons.org/licenses/by/4.0/`). Files: 24 plain-text files (`.txt`), one per compound and stop codon (G418, Gentamicin, SRI, SJ6986, CC90009, DAP, Clitocine, FUr, each as `_tga`, `_taa`, `_tag`), each about 445 to 463 million bytes, roughly 10.9 GB in total (my sum from the listed sizes; unverified). Column layout **not stated** in what was read.
- **Code licence:** GitHub API, read 2026-11-28: `MIT License` (SPDX `MIT`) for `lehner-lab/Stop_codon_readthrough`.
- **Fields the planned test needs and whether present:** gene or transcript and position of the stop, stop codon type (TGA/TAA/TAG), compound, local sequence context, and a readthrough efficiency value (measured or predicted). The file names show stop type and compound; whether gene, position and context columns are present is **not verified** (not read). CFTR nonsense variants are expected to be a subset of the PTC set, **not verified**.
- **API or bulk file:** figshare has a public REST API and per-file downloads; the journal supplementary files are manual downloads. No dedicated API for the atlas itself was found.
- **Host terms on automated access and redistribution:**
  - Springer Nature text-and-data-mining page, read 2026-11-28: "They are requested to limit this to 1 request per second."
  - Same page: "without access for third parties and only for the duration of the TDM project." (about stored content under its TDM rights; the page does not address open-access redistribution).
  - Figshare terms of service: **not read** (the address redirected; not followed). Zenodo terms (`about.zenodo.org/terms/`, read 2026-11-28) are silent on automated access: "Users of content ("Users") shall respect applicable license conditions."
- **Risks:** about 10.9 GB if the whole prediction set is wanted (a person should pick only the CFTR rows or the tables needed, by hand); the prediction files are model output, not measurements; the journal page needs a browser; the figshare licence is reported by API and should be confirmed on the record page; the measurements are from cell-based reporter assays in a non-airway setting, so they are a lead for ranking, not a statement about any person.
- **Draft catalog row:**

```yaml
  - id: readthrough-atlas-toledano-2024
    title: Stop-Codon Readthrough Atlas (Toledano, Supek and Lehner 2024) - tables and predictions
    publisher: Nature Genetics (Springer Nature); predictions on figshare
    kind: dataset
    access: manual
    landing_page: https://doi.org/10.1038/s41588-024-01878-5
    terms_url: https://doi.org/10.6084/m9.figshare.23708901.v2
    reference_doi: 10.1038/s41588-024-01878-5
    claim_label: unverified
    notes: >-
      Genome-scale PTC readthrough measurements (journal Supplementary
      Tables and Source data) and model predictions (figshare DOI
      10.6084/m9.figshare.23708901, 24 text files, roughly 450 MB each). Paper
      reported CC BY 4.0 by Crossref and Europe PMC; figshare record reported
      CC BY 4.0 by its API; code MIT (lehner-lab/Stop_codon_readthrough,
      Zenodo 10.5281/zenodo.12698349). Journal page not readable by automated
      fetch (cookie redirect); a person must confirm the licence on the journal
      page and choose which files to download. Column layout not yet read.
      Access set to manual.
```

---

## 2. LNPDB (Lipid Nanoparticle Database, Collins et al., *Nature Communications* 2026)

- **What it is:** a public structure-function database of lipid nanoparticle formulations for nucleic acid delivery. Counts as reported in the Europe PMC full text (PMC12992592): "19,528 LNP formulations", "12,845 unique ionizable lipids", 42 publications plus one commercial supplier (as of August 2025).
- **Paper:** DOI `10.1038/s41467-026-68818-1` ("Lipid Nanoparticle Database towards structure-function modeling and data-driven design for nucleic acid delivery"; Crossref published 2026-01-28).
- **Host:** web tool `https://lnpdb.molcube.com/` and GitHub `https://github.com/evancollins1/LNPDB`. The web tool page returned only its title to the fetcher (script-rendered), so **no licence, terms of use, download or API text could be read there.**
- **Licence text (as relayed):**
  - Paper, Europe PMC full text, read 2026-11-28: "This article is licensed under a Creative Commons Attribution 4.0 International License"
  - Crossref `license` array, read 2026-11-28: `https://creativecommons.org/licenses/by/4.0`.
  - GitHub licence API, read 2026-11-28: `MIT License` (SPDX `MIT`), "Copyright (c) 2025 Evan Collins." This is a code licence for the repository. Whether it also covers the repository's copy of the data files, or the web database, is not stated in what was read and is an inference, not a finding; treat it as unsupported.
  - **Data licence for the database as hosted on `lnpdb.molcube.com`: not stated** in the GitHub README or the Data availability section read. Data availability, as relayed: "LNPDB is publicly accessible and can be interactively viewed and downloaded at https://lnpdb.molcube.com/."
- **Formats and sizes (GitHub README, metadata only):** `/data/LNPDB_for_LiON/LNPDB.csv` ("The full database", CSV, size **not stated**); `/data/LNPDB_for_AGILE` holds held-out data; molecular-dynamics trajectories are not in the repo "due to file size limitations" (Dropbox zip links, sizes not stated).
- **Fields (Europe PMC full text):** formulation and experiment identifiers, publication link and PubMed ID; ionizable lipid name and SMILES, helper lipid, cholesterol, PEG lipid and molar ratios; model (in vitro or in vivo), model system, route of administration, cargo, nucleic acid dose, readout method and readout value.
- **Fields the planned test needs and whether present:** a study identifier (publication link, present), formulation composition (present), a delivery readout per formulation (readout value present; unit and normalisation across studies **not verified**), and an airway-relevant model system or route (a field exists; how many rows are airway or lung is **not verified**).
- **API or bulk file:** a CSV in the GitHub repo (bulk, manual); the README says "we encourage users to instead visit" the web site to search and download. No API documented in what was read.
- **Host terms on automated access and redistribution:** **not stated** in what was read (the site text was not returned; the README gives only a pointer to the site). The GitHub terms were not read.
- **Risks:** the data licence is silent; MIT on the repo may not match the database terms on the web site; readouts come from many labs and assays, so values are not directly comparable (the reason for a held-out-study test); the web site cannot be read by automated fetch.
- **Draft catalog row:**

```yaml
  - id: lnpdb-collins-2026
    title: LNPDB - Lipid Nanoparticle Database (Collins et al. 2026)
    publisher: Collins et al. (LNPDB; web tool lnpdb.molcube.com, code on GitHub)
    kind: dataset
    access: manual
    landing_page: https://lnpdb.molcube.com/
    terms_url: https://github.com/evancollins1/LNPDB
    reference_doi: 10.1038/s41467-026-68818-1
    claim_label: unverified
    notes: >-
      Public database of LNP formulations with composition and delivery
      readouts from many studies (19,528 formulations, 42 publications as of
      August 2025, per the paper). Paper CC BY 4.0 (Crossref, Europe PMC);
      GitHub repository MIT (evancollins1/LNPDB, data/LNPDB_for_LiON/LNPDB.csv).
      No data licence or terms of use read on the web site, whose text did not
      load for automated fetch; a person must read the site terms. Access set
      to manual.
```

---

## 3. LNP Atlas (Seo, Song and Baek; *Scientific Data* 2025/2026)

- **What it is:** a database of lipid nanoparticle compositions and properties for nucleic acid delivery. As relayed from search and the paper: 1,092 unique formulations from 63 peer-reviewed publications (2005 to 2025); the web site itself gives a different paper count ("45+"), so the counts are unverified.
- **Paper:** DOI `10.1038/s41597-025-06456-w` ("A Comprehensive Dataset of Lipid Nanoparticle Compositions and Properties for Nucleic Acid Delivery"; Crossref published 2025-12-20).
- **Host:** web site `https://lnp-atlas.kisti.re.kr/` (KISTI, Korea; host identity inferred from the domain, not stated on the page read) and a Zenodo deposit, DOI `10.5281/zenodo.17243732` (listed in Crossref as a `references` relation).
- **Licence text (as relayed). THE SOURCES DISAGREE:**
  - Paper copyright statement, Europe PMC full text (PMC12858976), read 2026-11-28: "This article is licensed under a Creative Commons Attribution-NonCommercial-NoDerivatives 4.0 International License"
  - Crossref `license` array, read 2026-11-28: `https://creativecommons.org/licenses/by-nc-nd/4.0` (versions `tdm` and `vor`, start 2025-12-20 and 2026-01-30).
  - Same paper, Data availability section: "The dataset is released under Creative Commons Attribution 4.0 International License (CC BY 4.0)"
  - Web site footer, read 2026-11-28: "© 2024 LNP Atlas. All rights reserved." The site stated no licence and no terms of use.
  - The Zenodo record page itself was **not read**: the fetch tool was denied access to `zenodo.org`, and no workaround was attempted. The dataset licence therefore rests on the paper's sentence alone.
- **Formats and sizes:** "available for download from Zenodo as a CSV file"; file name and size **not stated** in what was read. The web site lists no download format.
- **Fields (paper Table 1, as relayed):** `lnp_id`, `ionizable_lipid`, `peg_lipid`, `sterol_lipid`, `helper_lipid`, `lipid_molar_ratio`, `particle_size_nm_std`, `pdi_std`, `zeta_potential_mv_std`, `encapsulation_efficiency_percent_std`, `loading_capacity_std`, `target_type`, `nucleic_acid_sequence`, `synthesis_info`, `bioactivity_profile`, plus `paper_*` and `*_smiles` groups. (The paper says 28 fields; Table 1 lists 17 entries, two of them wildcards.)
- **Fields the planned test needs and whether present:** composition (present); a study key (`paper_*` metadata present, exact columns not verified); a delivery or expression readout (`bioactivity_profile` named; its structure and units **not verified**); an airway or lung target (`target_type` named; coverage **not verified**). Physical properties (size, PDI, zeta, encapsulation) are present.
- **API or bulk file:** Zenodo CSV (manual download; Zenodo has a REST API). The web site mentions an "Upload" link for contributions; the Zenodo copy is said to stay unchanged. No site API stated.
- **Host terms on automated access and redistribution:** the web site states none (only "All rights reserved"). Zenodo terms (read 2026-11-28): "Users of content ("Users") shall respect applicable license conditions." and "Unless specified otherwise, Zenodo metadata may be freely reused under the CC0 waiver."
- **Risks (licence problems):**
  0. **Superseded 2026-11-28 (see section 8).** The Zenodo record's licence field was read in a browser and says "Creative Commons Attribution 4.0 International"; the maintainer then admitted the Zenodo CSV as access manual, claim_label unverified. The text in items 1 to 4 below records what was known before that read.
  1. The paper's own licence is **non-commercial, no-derivatives** (CC BY-NC-ND 4.0); its dataset sentence says CC BY 4.0. A paper licence and a dataset licence are different works and can differ, so the question is open: a person must read the Zenodo record's licence field.
  2. The web site says "All rights reserved" with no data licence.
  3. If the Zenodo licence is read as non-commercial or no-derivatives, the maintainer chooses between: no use; read-only comparison with no derived table published and no result tables published on a public site; or asking the authors. This packet does not choose. A non-commercial term can also reach published results, not only files.
  4. Counts differ between site and paper; the web site cannot be treated as the archived version.
- **Draft catalog row:**

```yaml
  - id: lnp-atlas-seo-2025
    title: LNP Atlas (Seo, Song and Baek) - Zenodo CSV
    publisher: LNP Atlas authors (Scientific Data; Zenodo deposit; web site lnp-atlas.kisti.re.kr)
    kind: dataset
    access: manual
    landing_page: https://doi.org/10.5281/zenodo.17243732
    terms_url: https://doi.org/10.5281/zenodo.17243732
    reference_doi: 10.1038/s41597-025-06456-w
    claim_label: unverified
    notes: >-
      Database of LNP compositions and properties (1,092 formulations from 63
      publications per the paper; unverified). LICENCE CONFLICT, NOT ADMITTED
      BY AN AGENT: paper statement and Crossref say CC BY-NC-ND 4.0; the
      paper's Data availability sentence says the dataset is CC BY 4.0; the web
      site says all rights reserved. The Zenodo record page (DOI
      10.5281/zenodo.17243732) was not read. A person must read the record's
      licence field before any use beyond reading. Access set to manual.
```

---

## 4. Status table: already cataloged as `access: manual`

Current `access` and `claim_label` copied from `sources/catalog.yaml` in this worktree on 2026-11-28. Data were not re-read.

| id | access (now) | claim_label (now) | Licence as recorded | What a person still has to decide |
| --- | --- | --- | --- | --- |
| `mavedb-dump-zenodo` | manual | verified | CC0 1.0 (DataCite, per the 2026-11-15 proposal) | Whether `access` stays manual or becomes scripted. The audit found 0 CFTR score sets in the June 2026 dump, so decide whether the source stays admitted for the CFTR benchmark or only as a negative result. |
| `cftr-dms-mckee-2023` | manual | unverified | Elsevier copyright (non-open-access supplementary tables); raw reads public (SRA); code GPL-3.0 | Whether the supplementary Excel tables may be used (publisher terms, not CC BY), whether to rely on the 103 overlapping variants already cross-checked through Tedman's CC BY comparison file, and whether to flip `claim_label`. |
| `cftr-dms-tedman-2025` | manual | verified | CC BY 4.0 (Mendeley Data DataCite record and eLife paper, per the 2026-11-15 proposal) | Whether the 2026-11-23 local download stays `manual` or is admitted for scripted use, and whether the Mendeley terms page was read for automated access (not recorded in the row). |

The 2026-11-15 proposal listed all three as `unverified`; the catalog now shows `verified` for the MaveDB and Tedman rows (the maintainer's 2026-11-23 downloads), and McKee remains `unverified`.

---

## 5. Fields the planned predictions need

| Planned use (board item) | Source | Fields needed | Present? |
| --- | --- | --- | --- |
| A cross-gene readthrough test on CFTR stops | Readthrough atlas (section 1) | stop codon type, gene and position, local context, compound, readthrough efficiency | Stop type and compound: from file names only. Gene, position, context, efficiency columns: not verified (tables not read). CFTR coverage: not verified. |
| A trafficking-assay-versus-predictor benchmark | CFTR deep scans: `cftr-dms-tedman-2025` and `cftr-dms-mckee-2023` (section 4) | variant (protein change), plasma membrane expression score, corrector condition | Described in the 2026-11-15 proposal and the catalog notes (Tedman: 234 parental variants across 182 codons; McKee: 129 variants, vehicle and correctors). Not re-read here. MaveDB holds 0 CFTR score sets in the audited dump. |
| A held-out-study test of the lab's airway LNP model | LNPDB (section 2) and LNP Atlas (section 3) | study identifier, lipid composition, delivery readout, airway or lung model or target | LNPDB: study link, composition and readout value present; airway coverage not verified. LNP Atlas: composition present; `bioactivity_profile` and `target_type` named, coverage not verified. A held-out-study split needs the study key in both; LNP Atlas key columns not verified. |

No clinical claim is made by any row; each test ranks computational predictions against published laboratory measurements.

---

## 6. Maintainer checklist

Tick each line only after reading the named text yourself; an agent never flips a row.

- [ ] **Readthrough atlas:** open the article page `https://www.nature.com/articles/s41588-024-01878-5` in a browser; read the licence line under "Rights and permissions" and the "Data availability" section. Then open the figshare record `https://doi.org/10.6084/m9.figshare.23708901.v2` and read its licence field and file list. The paper's CC BY is not automatically the licence of the Supplementary Tables or Source data, which are the files the lab would use: also read the licence line on those files. Decide which files (CFTR only) to fetch by hand. Flip the `readthrough-atlas-toledano-2024` row if satisfied.
- [ ] **LNPDB:** open `https://lnpdb.molcube.com/` and read any terms, licence or download notice; read the GitHub `LICENSE` and the README at `https://github.com/evancollins1/LNPDB`. The paper's CC BY 4.0 licenses the article, not the database, and the MIT licence is a code licence. Flip `lnpdb-collins-2026` only if a data licence or terms statement for the database itself is found.
- [ ] **LNP Atlas:** open the Zenodo record `https://doi.org/10.5281/zenodo.17243732` and read its licence field; read the paper's "Copyright and permissions" and "Data availability" at `https://doi.org/10.1038/s41597-025-06456-w`; read the footer of `https://lnp-atlas.kisti.re.kr/`. Decide what to do about the NC-ND versus CC BY conflict. Do not admit this source and do not move its draft row into the catalog until the Zenodo licence field is read and the conflict is settled; leave `lnp-atlas-seo-2025` unverified until then.
- [ ] **MaveDB dump:** confirm the `mavedb-dump-zenodo` row stays as is (CC0 on the Zenodo record `https://zenodo.org/records/18511521`) and decide whether the 0-CFTR audit result keeps it in scope.
- [ ] **McKee 2023:** read the Elsevier terms at `https://www.elsevier.com/about/policies-and-standards/copyright` for the supplementary tables; decide whether to rely on the Tedman CC BY comparison file instead.
- [ ] **Tedman 2025:** read `https://www.mendeley.com/terms-and-conditions/` and the dataset licence at `https://doi.org/10.17632/ksfmxv8zts.1`; decide whether to move beyond manual use.

---

## 7. Scite verification of cited DOIs

`verify_papers`, 2026-11-28: all papers verified, no editorial notices, no predatory-journal flags, no contrasting-evidence flags. Not covered by Scite (dataset or code DOIs, not papers): `10.6084/m9.figshare.23708901`, `10.5281/zenodo.12698349`, `10.5281/zenodo.17243732`, `10.5281/zenodo.18511521`, `10.17632/ksfmxv8zts.1`. The LNPDB and LNP Atlas paper DOIs were verified in a second call. Six of six paper DOIs verified; none failed. The McKee preprint DOI is included for the McKee row. The Licence column of the status table in section 4 was copied from the earlier proposal and was not re-checked against the catalog notes.

| DOI | Scite status | Title returned |
| --- | --- | --- |
| `10.1038/s41467-026-68818-1` | verified | Lipid Nanoparticle Database towards structure-function modeling and data-driven design for nucleic acid delivery (2026) |
| `10.1038/s41597-025-06456-w` | verified | A Comprehensive Dataset of Lipid Nanoparticle Compositions and Properties for Nucleic Acid Delivery (2025) |
| `10.1038/s41588-024-01878-5` | verified | Genome-scale quantification and prediction of pathogenic stop codon readthrough by small molecules (2024) |
| `10.1101/2022.10.14.512300` | verified | Elucidation of Global Trends in the Effects of VX-661 and VX-445 on the Expression of Clinical CFTR Variants (2022; preprint of McKee 2023) |
| `10.7554/elife.107180` | verified | General trends in the calnexin-dependent expression and pharmacological rescue of clinical CFTR variants (2025) |
| `10.1016/j.chembiol.2023.05.001` | verified | General trends in the effects of VX-661 and VX-445 on the plasma membrane expression of clinical CFTR variants (2023) |

---

## 8. Decisions recorded on 2026-11-28 (maintainer, in chat, after a Fable decision seat and a local Gemma second-family check)

Nothing below was read by a person outside the agent loop. The agent (the Claude session working for the maintainer) read the pages named here in a browser on 2026-11-28; that is one reader and a browser.

| Source | Decision | What was read or checked | What is still open |
|-|-|-|-|
| LNP Atlas (Zenodo 17243733) | **Admitted as `access: manual`, `claim_label: unverified`**, one file only | The Zenodo record's own licence field: "Creative Commons Attribution 4.0 International". One file `LNP_Atlas_DB_202509_v1.csv`, 1,785,032 bytes; the lab's download matched the published md5 `f77ec01fe88e16f558c09c41bcc10610`; SHA-256 `624ba8424cc89855251ff20d8a3edf81f36e87a89b0f8c789c375860bbe83cb0`. Catalog row `lnp-atlas-seo-2025` added. | Whether the authors' CC BY reaches third-party content compiled from many papers (a legal judgement nobody here made). Limits set: held-out LNP model test only; publish aggregates and numeric derived tables with attribution and a link to the licence; no free-text columns published; no redistribution of the CSV (link the DOI); never the website copy or the article's tables or figures. |
| LNPDB (lnpdb.molcube.com) | **Held** | Home, Downloads, Overview and Reference pages read in a browser: none states a licence or terms; every footer reads "(c) 2026 MolCube, Inc." The paper is CC BY 4.0 and the code repository is MIT; neither is a data licence. | A stated data licence or written terms from the owner. Until then the held-out LNP test uses LNP Atlas only, or waits. |
| Readthrough atlas (Toledano 2024) | **Admitted later the same day as `access: manual`, `claim_label: unverified`, by a council the maintainer delegated to** (a Sonnet adversary seat and a local Gemma seat plus the lead; the Fable seat was stopped by its safeguard and did not vote) | Paper page read in a browser: "Open Access ... Creative Commons Attribution 4.0 International License"; no separate licence line for the supplementary files. The workbook (10,227,370 bytes, SHA-256 `83b4661d839e7450abb3a4266a0dc7e94260fd100f9a6efcc6e2bd77683a5b64`) was downloaded with the maintainer's permission. Table 3 has 84 CFTR rows (76 identifiers). The 24 Figshare files are model predictions and are not needed. The pre-registered test ran once and was inconclusive (see `benchmarks/readthrough_cftr/done.md`). | Whether a person agrees the article's CC BY 4.0 grant covers the supplementary file; the catalog row says the maintainer did not read the licence. Publishing only derived summary numbers until then. |
| McKee 2023 (Elsevier tables) | **Skip the Elsevier tables; link only** | The catalog row stays manual and unverified. Tedman's comparison file `AGM ALT Library Comparison.xlsx` has 103 rows (SHA-256 matches the catalog: `6673ab2a...`), counted by an agent from the sheet XML, not re-counted by a person. | Those 103 rows are numbers with an index and paired values; the sheet names no variants, so whether they map to named variants in Tedman's Master Tables is not shown. The count is verified, the mapping is not. |
| MaveDB dump (Zenodo 18511521) | **Keep as is** (manual, CC0); record as a negative result | Earlier audit recorded in the catalog row `mavedb-dump-zenodo` (2026-11-23): zero CFTR score sets. | Nothing. |
| Tedman 2025 (Mendeley) | **Keep admitted, manual** | Seven Excel files already staged locally from the CC BY zip. | Mendeley's terms before any scripted re-fetch. |

Fable's recommendation to use the Figshare predictions as the readthrough test data is withdrawn: they are model output, and a prediction cannot be tested against predictions.
