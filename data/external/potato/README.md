# Potato external dataset — provenance and label mapping

Source: Lapajne, Susič, Vončina, Žibrat (2024), Zenodo doi:10.5281/zenodo.14267877,
CC-BY-4.0. `data.zip` 877,155 bytes, md5 `d58ff1f583201853e49f781d916d3e1a`
(verified against the Zenodo record on download). Raw files live in
`data/external/potato/` (git-ignored); fetch, MD5-check and extract with:

```bash
python scripts/06_run_external_validation.py --stage fetch
```

Code: `src/plant_stress/data/potato.py` (loading), `src/plant_stress/evaluation/potato.py` (protocols P0–P4f),
`src/plant_stress/analysis/potato_sanity.py`; results in `outputs/tables/potato/` and
`outputs/tables/external_validation.csv`.

## Structure found

| File | Content |
|---|---|
| `imaging{1,2,3}/labels.csv` | **headerless**, one plant ID (Pot number, sometimes zero-padded) per row |
| `imaging{k}/signatures_vnir.csv` | headerless, 160 VNIR bands, row-aligned with labels.csv |
| `imaging{k}/signatures_swir.csv` | headerless, 288 SWIR bands, row-aligned |
| `bands.json` | 448 wavelengths, 409.76–2509.55 nm |
| `measurements.xlsx` (sheet `Data`) | one row per pot: `Pot, Setup, Treatment_no, Plant_no, Treatment, Watering, Nematode, Inoculum`, heights, physiology |

imaging1/2/3 = DAI 10 / 40 / 70 (days after inoculation), per the record description.

## Integrity findings

* imaging1 has **73** signatures for 70 plants: plants **14, 15 and 19** each appear
  twice (max absolute VNIR reflectance difference between the pair: 0.018, 0.020,
  0.005, i.e. re-images of the same plant, not mislabelled other plants). They are
  **averaged** to one signature per plant–session. imaging2/3 have exactly 70.
* All 70 plants occur in all 3 sessions → 210 plant-session rows.
* Design verified from `measurements.xlsx`: Watering {WW, WD} × Nematode
  {Control, G. pallida L/H, G. rostochiensis L/H}, 7 plants per cell (fully crossed).

## Label mapping

| Field | Definition |
|---|---|
| `plant_id` | `Pot` (1–70) = integer of labels.csv entry — **true biological identity** |
| `water_binary` | `Watering`: WD (water deficient, watering withheld 3–5 days before each imaging) vs WW |
| `treatment10` | `Treatment` code, e.g. `WWGPL` (10 classes × 7 plants) |

`water_binary` is clean: it is balanced within every nematode cell, so no nematode
effect is merged into either class. Nematode classes were **not** collapsed (e.g.
infected vs control) because that would merge species and inoculum levels without
a validated biological rationale.

## Preprocessing

Per-row SNV (stateless). For VNIR+SWIR, SNV is applied separately to each sensor
block before concatenation. All fitted steps are inside training folds.
