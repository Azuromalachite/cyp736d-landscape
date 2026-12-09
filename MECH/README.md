# Package VII — Akashi et al. 2026 (`IgCYP736D1`) Biochemical Evidence Integration

**Source:** Akashi et al., *Functional Characterization of Isoflavonoid Synthase CYP736D1 Mediating Oxidative Aryl Migration in a Non-leguminous Plant, Iris germanica (Iridaceae)*, https://doi.org/10.1093/pcp/pcag151. Curated from the 34-page manuscript (main text, Figs 1–6, and Tables 1–3 visually inspected; PDF page references correspond to this version). Supplemental Data S1–S6 and Figs S1–S7 were not independently inspected, and no PDF is redistributed. All experimental observations are literature-curated (`E2` for direct recombinant assays of `IgCYP736D1`, `E2_in_vivo` for `IdIFS1` bioconversion, `E2_partner` for `LjCPR1`, and `H_function` for `It736`/`Ip736` pending explicit individual assay verification), not newly generated wet-lab measurements.

## Evidence and Limitations

- **Live INSDC accession verification (`2026-12-09 UTC`, [`retrieval_manifest.json`](retrieval_manifest.json)):** `MECH/fetch_accessions.py` was executed live against both ENA and NCBI E-utilities. **`AB433810` (`LjCPR1`, *Lotus japonicus* redox partner)** was retrieved and translation-/SHA-256-verified (`AB433810.1`, `BAG68945.1`, `706 aa`, `sha256=03d6ff10a952`). All **4 *Iris* accessions (`AB538229`, `LC177363`, `LC942400`, `LC942401`)** returned live HTTP `404` on ENA and HTTP `400` on NCBI (unreleased on INSDC as of `2026-12-09 UTC`). Consequently, *Iris* sequence bytes remain unrecovered, FASTA/HMM training panels are unchanged, and no alias collapse with Zhao/Su sequences or `BcIFS` (`WYV92565.1`) is assumed.
- **Reported `AB538229` metadata & evidence tiers:** Akashi et al. report an `1,834`-bp cDNA and `517`-aa protein (`33%` identity to `GeCYP93C2`, `37%` to `CYP93B1`, p7). `IdIFS1` (`LC177363`) is explicitly confirmed via bioconversion (`E2_in_vivo`); individual direct assays for `It736` (`LC942400`) and `Ip736` (`LC942401`) are not explicit in Results p10 despite broader abstract phrasing, so they remain conservatively tagged `H_function`.
- **Assays and apparent kinetics:** Standard assays used recombinant yeast microsomes co-expressing `IgCYP736D1` and `LjCPR1` (`0.1 mM` flavanone, `1 mM` NADPH, `30 °C`, `10 min`, pp18–19); chiral depletion used a separate `60 min` assay. Kinetics (`Table 3`) used `0.3–80 µM` pure `(2S)`-naringenin, `2 mM` NADPH, acid conversion, and total isoflavonoid readout. `Vmax` is normalized per mol total microsomal P450 (including endogenous yeast CYPs), not active-enzyme `kcat`, and `Km` is not an equilibrium `Kd`. Plus/minus values are transcribed as printed (Table 3 does not specify SD vs. SEM).
- **Published vs. derived kinetic ratios and activity retention:** From rounded Table 3 means (`MECH/calculate_rates.py`, live-verified against [`calculated_rates.tsv`](calculated_rates.tsv)): `Km` advantage `4.44-fold`, `Vmax` `3.896-fold`, `Vmax/Km` `17.2975-fold`; the paper reports `4.4`, `3.9`, and `17.5-fold` (`100 / 5.7 ≈ 17.54`). Published and derived values are retained separately. Activity half-life at `30 °C` is `21.4 h` (`IgCYP736D1`, activity retained up to `9 h` before decay) vs. `8.0 h` (`GeCYP93C2`, immediate decay); activity retention is not thermodynamic folding stability. Calculated rates are point evaluations from rounded parameters, not fitted uncertainty intervals.
- **Product selectivity and stereochemistry:** Racemic (`RS`) naringenin product fractions (`80%` 2-hydroxyisoflavanone / `12%` 3-hydroxyflavanone / `4%` genistein / `4%` apigenin; Fig 3a) reflect racemate incubation, not pure `(2S)` product fractions. `(2R)`-naringenin is not detectably consumed in the racemate, which does not establish zero binding or an isolated `(2R)` rate. `(2S)`-liquiritigenin (lacking `5-OH`) shifts product selectivity to flavone (`7,4'-dihydroxyflavone`, FNSII-like) without substantially reducing total specific activity (`~100%`). `ND` indicates below assay detection limit, not quantitative zero. Fig 4 products 1–4 are NMR-confirmed as reported; genistein detection does not establish direct P450-catalyzed dehydration.
- **Published residue correspondence (`Fig 2a`, pp14–15):** `GeCYP93C2` `S310`, `L371`, and `K375` align to `IgCYP736D1` `T314`, `L375`, and `I379`. This is a published sequence alignment (not newly computed 3D correspondence or `IgCYP736D1` mutagenesis). Replacing `Lys375` with hydrophobic `Ile379` cannot preserve a positively charged side-chain contact (note that in existing Boltz-2.1 `GeCYP93C2` models, `Lys375.O` is a backbone carbonyl interaction); alternative anchoring networks remain hypotheses. Resting-state structures do not prove elementary reaction mechanisms.
- **Bioconversion and transgenic controls (`Figs 5–6`):** Yeast (`72 h`, `~100-fold` vs. `GeCYP93C2`) and *E. coli* (`~50-fold` relative to an earlier `GeCYP93C2` study, not a matched contemporary comparison) yields are reported as printed. `ND` genistein in empty-vector transgenic *Arabidopsis* controls applies to this experiment only and is kept distinct from historical reports in `NEXT-I-III/`.
- **Modeling scope & Package VIII execution:** No paid co-folding or wet-lab assays were run in Package VII; `ACT-BENCH` qualification precedes any new paid co-folding (comparing matched `(2S)`-naringenin vs. `(2S)`-liquiritigenin first). The requested same-PR Package VIII follow-up ([`PACKAGE-VIII-request.md`](PACKAGE-VIII-request.md)) has been **executed on this PR in [`../CYP71F/`](../CYP71F/)** (see [`../CYP71F/README.md`](../CYP71F/README.md)).

## Glossary

- **2-OG:** 2-oxoglutarate (cosubstrate for soluble Fe(II)/2-OG-dependent dioxygenases; negative control in Table 1 confirming microsomal P450 dependence).
- **35S T3:** Third-generation (`T3`) transgenic *Arabidopsis thaliana* lines driven by the cauliflower mosaic virus `35S` promoter.
- **3HF:** 3-hydroxyflavanone (dihydroflavonol side product).
- **CO dark / CO light:** Carbon monoxide inhibition in darkness vs. photoreversal under light (classic diagnostic for heme-thiolate P450 catalysis).
- **CPR:** Cytochrome P450 reductase (`LjCPR1`, *Lotus japonicus* redox partner `AB433810`).
- **FNSII:** Flavone synthase II (P450-mediated C2–C3 desaturation of flavanones to flavones).
- **FW:** Fresh weight (plant tissue mass basis).
- **INSDC:** International Nucleotide Sequence Database Collaboration (DDBJ/ENA/GenBank).
- **MBR:** N-terminal membrane-binding region (truncated for *E. coli* expression).
- **ND:** Not detected under reported assay conditions.
- **RS:** Racemic mixture of `(2R)` and `(2S)` enantiomers.

## Reproduction and Files

Full inventory in [`manifest.tsv`](manifest.tsv). Data values are transcribed from main text and Tables 1–3; apparent rates in [`calculated_rates.tsv`](calculated_rates.tsv) are regenerated programmatically from [`kinetics.tsv`](kinetics.tsv). Both scripts carry PEP 723 inline dependencies:

```bash
uv run MECH/calculate_rates.py
uv run MECH/fetch_accessions.py --out results/mech-accessions
```

Raw retrieved records and candidate FASTAs remain outside the verified seed panel until INSDC release and exact alias/evidence review. Do not treat pending sequence entries as independent seeds.
