# Package B — `CYP736D` Profile Mining (`HMM-R01`–`HMM-R04`)

## Scope & Status
Executable HMMER, PSI-BLAST, and jackhmmer workflow plus a verified baseline audit ([`baseline_observed.json`](baseline_observed.json)) of the committed 300-row UniRef100 MMseqs2 excerpt (`MIN-R02/bcifs_mmseqs2.md`). No full 6,947-hit FASTA or database snapshot is tracked in Git. The repository currently supplies a single sequence-resolved `CYP736D` anchor (`BcIFS` / `WYV92565.1`, `MIN-R02/bcifs_wyv92565.fasta`); `D` therefore runs in **singleton mode** until additional verified `CYP736D` sequences are curated.

## Nomenclature Shorthand
- **`D` (`CYP736D`):** Isoflavone-synthase subfamily anchored by *Iris domestica* `BcIFS` (`WYV92565.1`).
- **`nonD` (default: `CYP736A`-only):** Four Pfam `PF00067`-validated `CYP736A` control sequences (`CYP736A107_Sorbus`, `CYP736A163_Malus`, `CYP736A167_Santalum`, `CYP736A61_Solanum`) selected from `MIN-R01/min_r01_curated_seeds.fasta`. Note that `CYP736A107_Sorbus` and `CYP736A163_Malus` are closely related Rosaceae paralogs; supply `--non-d-seeds` for balanced `CYP736A/B/C/E` controls. Legume `CYP93C` outgroups in `MIN-R01` are excluded from default training.

## Execution (Compute Workstation `WS2` / Linux CI)
Install `mafft`, `hmmer`, and `ncbi-blast+`, then run from repository root:
```bash
python3 -m unittest discover -s PROFILE-R01/tests -v
python3 PROFILE-R01/audit_baseline.py --input MIN-R02/bcifs_mmseqs2.md --out results/profile-baseline.json
```

Score a full-length protein FASTA (do not reconstruct full-length targets by degapping an A3M alignment, which omits unaligned termini/insertions):
```bash
python3 PROFILE-R01/run_profiles.py \
  --targets /path/to/full_length_hits.faa \
  --out results/profile-hits \
  --threads 16
```

With curated multi-seed `CYP736D` and balanced non-`D` `CYP736` FASTAs:
```bash
python3 PROFILE-R01/run_profiles.py \
  --targets /path/to/plant_proteomes.faa \
  --d-seeds /path/to/validated_cyp736d.faa \
  --non-d-seeds /path/to/curated_non_d_cyp736.faa \
  --out results/profile-plants \
  --threads 32 --iterations 3
```

## Outputs & Interpretation Caveats
- **Fixed models:** `D.hmm`, `nonD.hmm`, and pooled `family.hmm`, raw HMMER sequence/domain tables (`.tbl`, `.domtbl`), and `targets.scores.tsv` reporting raw bitscore, E-value, and exploratory `D_minus_nonD_bits_diagnostic = D_bits - nonD_bits` (blank if either hit is absent).
- **Iterative models:** PSI-BLAST (`psiblast.xml` + per-iteration ASCII PSSMs; uses `-in_msa D.aln.faa` when `--d-seeds` provides multiple sequences) and `jackhmmer` (recorded as `jackhmmer_mode: single_anchor_only` in `manifest.json`, always initialized from `anchor.faa`).
- **Interpretation:** In singleton `D` mode, `D_bits - nonD_bits` compares a 1-sequence profile against a 4-sequence `CYP736A`-only profile (with Rosaceae redundancy) and is exploratory only—not a calibrated classifier. Inspect `.domtbl` coverage and phylogenetic placement before assigning subfamily membership. Full HMMER/BLAST database searches have not yet been executed; local unit tests cover parsers, baseline audit, and seed-deduplication/leakage logic, while `.github/workflows/profile-smoke.yml` validates end-to-end tool plumbing in CI.

## Task Map
- **`HMM-R01`:** Build fixed singleton (or curated multi-seed) `CYP736D` profile (`D.hmm`).
- **`HMM-R02`:** Build competing non-`D` (`nonD.hmm`, default `CYP736A`-only) and pooled `CYP736` family (`family.hmm`) profiles with exact-sequence deduplication and train/control leakage guards.
- **`HMM-R03`:** Score supplied full-length UniRef/MMseqs2 or proteome FASTA targets against all three fixed profiles.
- **`HMM-R04`:** Run iterative `psiblast` and `jackhmmer` expansion baselines (`E = 1e-3`, inclusion `1e-5`, 3 iterations) with checkpoint/PSSM retention for drift auditing.
