# Dataset search, screening log and verified shortlist

**Files.**
- [`dataset_registry.csv`](dataset_registry.csv): 89 datasets, 41 standard fields, plus `screen` and `project_status`.
  Corrected on 2026-12-10 after an independent review:
  - The Weeds row had wrongly recorded persistent plant IDs. The article reports 60 plants, but
    the released files do not identify them.
  - Three fields were added:
    - `persistent_id_status` (controlled vocabulary): `persistent ID verified in files`,
      `reported, not verified in files`, `per-unit ID; no repeated measurement of the unit`,
      `composite key only`, `absent`, `unknown`.
    - `n_units_basis`: whether a unit count was counted in files or taken from the record or
      article.
    - `verification_detail`: the free-text evidence previously stored in `verification_status`.
  - `verification_status` now uses one vocabulary: `Discovered`, `Paper verified`,
    `Metadata verified`, `Sample data verified`, `Access blocked`, `Rejected`,
    `Used (audited in this repository)`.
  - For screened (unused) datasets, `persistent_id_status` was derived from the recorded
    evidence by fixed rules. It should be re-checked before any such dataset is modelled.
- [`search_log.csv`](search_log.csv): 133 logged queries with source, date, hits and notes.

**Method.** Three parallel screens were run on 2026-12-08 and 2026-12-09:

| Screen | Scope |
|---|---|
| A | Longitudinal hyperspectral plant stress; focused cotton and terahertz searches |
| B | High-throughput phenotyping and phenomics repositories |
| C | Omics and genomics with phenotyping |

**Sources:**
- literature and metadata indexes: Europe PMC, OpenAlex, Crossref, DataCite;
- general repository APIs: Zenodo, figshare, Dryad, Mendeley Data, Hugging Face;
- institutional repositories: INRAE Recherche Data Gouv, IPK e!DAL, GigaDB, osnaData, ETH Research Collection, USDA Ag Data Commons;
- omics archives: GEO, BioProject, MetaboLights, PRIDE;
- phenotyping-group pages: Danforth Center, Aarhus;
- targeted web searches.

**Rules.**
- Candidates were verified at the metadata level or better. Files under ~50 MB were downloaded and parsed in an isolated directory, and no downloaded code was run.
- Larger archives were inspected through ZIP listings or HTTP range requests.
- No dataset author was contacted.
- Dryad and Mendeley file endpoints that required login were not bypassed.

**Tiers.**

| Tier | Meaning |
|---|---|
| A | Spectral data, a stress treatment with control, repeated measurements and persistent plant IDs |
| B | The same design with non-hyperspectral phenotyping, or hyperspectral with a weaker unit structure |
| C | Partial: confounded, aggregated, single experiment or omics-only |
| D | Rejected, with the reason recorded |

**Tier counts:** A 14, B 20, C 30, D 25.

## Verified shortlist, ranked by value to this project

| # | Dataset | Laboratory | Why it matters | Status |
|---|---|---|---|---|
| 1 | Maize drought VNIR/SWIR, VIB-UGent PHENOVISION (Zenodo 10.5281/zenodo.7807989) | independent (Belgium) | 288 pots × 8 genotypes × control/drought, persistent pot IDs, staggered repeated imaging; per-plant spectra only 12.9 MB | **Used: E4** |
| 2 | Lettuce HSI + RNA-seq + metabolome, NASA KSC / USDA (Kandpal 2026, PMC13308413) | independent (USA) | Only open dataset with hyperspectral, transcriptome and metabolome on the same plants; 3 growouts | **Used: E3** |
| 3 | Potato drought, 2 cultivars, 5 sessions (Zenodo 10.5281/zenodo.7936850) | same group as Potato-NW | Independent experiment with the original session structure | **Used: E2** |
| 4 | Rice salinity side-view HSI, Texas Tech / UNL LemnaTec (files at Zenodo record 6515000; data DOI 10.5061/dryad.2jm63xsrm) | independent | 60 plants × 18 daily dates, balanced; 243 bands 550–1700 nm | Candidate. Single 39 GB ZIP with uncalibrated per-band PNGs; readable per plant-day by range requests |
| 5 | Sugar beet water deficit, ADA 2025 (Osnabrück/DFKI, 10.26249/FK2/PK9YDR) | independent | 216 plant IDs, imaged 5×/day, drought then recovery, RWC and turgor | Candidate. 205 GB; one control bed and two deficit beds (bed ≈ treatment) |
| 6 | IPK barley 1121KN / 1130KN / 1137KN (GigaDB 10.5524/100392; e!DAL) | independent | Three consecutive identical-design experiments, 18 genotypes, ~310 plants each; VIS / fluorescence / NIR | Candidate for held-out-experiment phenomics. Two daily tables were unavailable (e!DAL 503) |
| 7 | INRAE Phenoscope Arabidopsis water × nitrogen (10.57745/E8XYSG + 10.57745/G9JBEI) | independent | Three runs with true pot IDs, 23–24 daily RGB sessions | Candidate (RGB only) |
| 8 | Tomato canopy HSI + PAM drought/recovery (Zenodo 15915150) | independent | 80 plants × 16 sessions, plant-mean spectra | Candidate. Tray = treatment confound; README says 40 plants, data have 80 |

Other leads, recorded in the registry:
- Potato PlantEye three experiments (IPK 10.5447/ipk/2023/9). Access not verified.
- Arabidopsis fluctuating light, including a null run (IPK 10.5447/ipk/2024/1).
- LIFT durum wheat fluorescence (Zenodo 4305673).
- USDA Maricopa cotton irrigation 2002–2023 (10.15482/USDA.ADC/33213621).

**Recurring design problem.** Many otherwise suitable datasets assign each treatment to one bed,
tray, chamber bank or position block: tomato, sugar beet, basil, the lettuce banks (E3) and
TERRA-REF. In these designs, plant-grouped validation partly measures location. The lettuce
analysis (E3) shows that such a confound can survive even held-out-experiment validation when the
layout repeats across experiments.

## Focused searches

**Cotton.** Our search (December 2026; sources and queries in `search_log.csv`) found no public
cotton dataset that combines hyperspectral imaging, a controlled stress treatment, repeated
measurements and persistent plant IDs. Such a dataset may exist in sources we did not search or
under terms we did not use.
- The closest is the UNL LemnaTec cotton drought study (10.3389/fpls.2023.1003150): 20 plants, data
  on request.
- The best public resource is USDA-ARS Maricopa precision irrigation (CC0). It has 17
  experiment-years of plot-level NDVI, canopy temperature and soil water, which suits a
  held-out-year test at plot level but contains no hyperspectral imaging.
- Melandri 2021 (cotton leaf spectra + metabolome) releases only accession-level means, and
  treatment is confounded with time of day.

**Terahertz.** There is a laboratory literature on THz leaf water status (2013–2023), but our search
(December 2026) **found no public THz plant dataset** with treatments, repeated measures and IDs. Studies use 1–20
mostly detached leaves, and data are "on request" or figures only. THz (0.1–3 THz) responds to leaf
water and thickness by different physics from VNIR/SWIR reflectance, so THz and HSI data cannot be
pooled or used interchangeably. Our search found no THz + cotton stress work. Any THz direction would need
new measurements, not a reanalysis.

## Omics and genomics screen (decision input)

- **Same individual plant, with hyperspectral imaging.** Of the datasets found, only the lettuce dataset (used in E3).
- **Same plant, RGB/NIR or optical indices only:**
  - *B. napus*, Ricono 2025 (GSE261928);
  - sunflower, Heliaphen;
  - potato multi-omics at harvest (Zagorščak 2025, PXD052587).
- **Genotype-level genomics with imaging:** maize, Wu 2021 (figshare 10.6084/m9.figshare.14429003; HSI only as JPEG renderings) and wheat, Krause 2019 (correct DOI 10.1534/g3.118.200856).
- **None of the records we found joins omics to the potato spectra used here.**
- **Omics design limit:** omics are sampled destructively, once per plant, in every case we found. They therefore cannot follow a plant across sessions the way physiology does.
