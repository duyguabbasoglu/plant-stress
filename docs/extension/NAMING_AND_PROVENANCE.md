# Dataset names, years and provenance

Earlier drafts named the two potato datasets "potato 2024" and "potato 2021". Those labels mixed a
record-publication year with an experiment year. They are replaced in all prose by the neutral
names below. Code identifiers (`potato`, `potato2021`) and the frozen plans are historical and are
left unchanged, because the plan hashes must stay valid.

| Name used | Content | Data record (publication date) | Article | Experiment period | Laboratory |
|---|---|---|---|---|---|
| **Weeds** | annual sowthistle and little mallow, 5 treatments, handheld VNIR | Zenodo 10.5281/zenodo.17398082 | Brunnengraeber et al. 2026, *Data in Brief* 66:112858 | sessions dated 2025 (per acquisition folders) | see article |
| **Potato-NW** (nematode × water) | 70 plants × 3 sessions (DAI 10/40/70); VNIR + SWIR plant spectra; LI-6400XT gas exchange | Zenodo 10.5281/zenodo.14267877 (2024-12-03) | Lapajne et al. 2025, *Plant Phenomics* 7:100127 | early April to late June **2021** (record) | Agricultural Institute of Slovenia |
| **Potato-CV** (two cultivars, drought) | Krka / Savinja, 5 weekly sessions, 64 × 64 × 448 tiles | Zenodo 10.5281/zenodo.7936850 (2023-08-01) | Lapajne et al. 2024, *Plants* 13:1918 | **2022**: tile file names carry acquisition timestamps 2022-05-11, -18, -25, 06-01, 06-08 for sessions 1–5; the article says April–August 2022, while the Zenodo description's "2021" is an error in the record | Agricultural Institute of Slovenia |
| **Lettuce** | Dragoon; 3 omics growouts (files: experiments 7/8/9 = article experiments 4–6) | Europe PMC PMC13308413 supplement | Kandpal et al. 2026, *Plant Phenomics* 8:100223 | May, June–July and August 2024 (article) | NASA Kennedy Space Center / USDA-ARS |
| **Maize** | VIB-UGent PHENOVISION; TF (8 inbreds) and DR (B104) experiments | Zenodo 10.5281/zenodo.7807989 (2023-07-28) | Mertens et al. 2023, *Plant Methods* 19:132 | DR: January–March 2019; TF: March–June 2019 (image dates) | VIB-UGent Center for Plant Systems Biology |

## Consequences

- **Potato-NW (2021) and Potato-CV (2022) are a year apart.** This is verified from the
  acquisition timestamps embedded in the Potato-CV file names. E2 is therefore a separate
  experiment from the same laboratory in a different year, with a different cultivar set and
  water regime: an independent-experiment replication, not an independent-laboratory one.
- **The water treatments differ fundamentally between the two potato experiments.**
  - Potato-NW: watering was stopped 3–5 days before each assessment or imaging session. This is
    an acute pulse, re-imposed before each session (Lapajne 2025, §2.1).
  - Potato-CV: substrate held at up to 50 % of field capacity under tensiometer control (record
    description).
  - The two experiments therefore do not test the same stress state.
- **The Potato-NW physiology metadata is now documented.** It was previously unresolved because
  the article page returned HTTP 403; the full text is available via Europe PMC PMC13109338.
  - Instrument: LI-6400XT (LI-COR).
  - Leaf: the youngest fully developed, sun-exposed leaf.
  - Conditions: 1000 µmol m⁻² s⁻¹ internal LED; reference CO₂ 400 µmol mol⁻¹; ambient
    19.2–25.5 °C; RH 54.6–78.8 %.
  - Time of day: 09:30–13:00.
  - Timing: at plant evaluations that "coincided with" the imaging sessions.
  - Units: the LI-6400 conventions (gsw mol m⁻² s⁻¹; Photo µmol m⁻² s⁻¹).
  - Still unresolved: the exact time offset between imaging and measurement for each plant.
