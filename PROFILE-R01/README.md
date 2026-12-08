# Package B — CYP736D profile mining (HMM-R01–04)

## State (2026-12-08)
This is an executable workflow and a measured audit of the committed 300-hit excerpt, not a completed HMMER/PSI-BLAST search. No full hit FASTA/A3M or database snapshot is tracked, only a summary log. The current repository supplies one sequence-resolved D anchor (WYV92565.1), not a validated multi-seed D alignment. Package A PR #1 is independent; this branch starts from main so it can be reviewed separately.

## Run on WS2
From repository root, create an environment (or reuse an existing compatible one):
```bash
micromamba create -n cyp-profile -c conda-forge -c bioconda python=3.11 mafft hmmer blast
micromamba activate cyp-profile
python3 -m unittest discover -s PROFILE-R01/tests -v
python3 PROFILE-R01/audit_baseline.py --out results/profile-baseline.json
```

For the original MMseqs2 hits, provide a FASTA of actual full-length database sequences, preserving UniRef IDs where possible. Do not turn the A3M alignment into full-length FASTA by stripping gaps: insertions and unaligned regions may be missing. Keep database release, export method, ID mapping, original alignment output and target FASTA checksums. The 300-row markdown file cannot substitute for sequence bytes.

```bash
python3 PROFILE-R01/run_profiles.py \
  --targets /path/to/full_length_hits.faa \
  --out results/profile-hits \
  --threads 16
```

For an independent search against a larger plant proteome or UniRef snapshot, run with a new output directory and its FASTA. For a genuine curated multi-seed D alignment, specify a publication-supported FASTA containing the BcIFS anchor plus validated nonidentical homologs:
```bash
python3 PROFILE-R01/run_profiles.py \
  --targets /path/to/plant_proteomes.faa \
  --d-seeds /path/to/validated_cyp736d.faa \
  --non-d-seeds /path/to/curated_non_d_cyp736.faa \
  --out results/profile-plants \
  --threads 32 --iterations 3
```

Default control panel is seven records selected explicitly from MIN-R01's CYP736A entries (including an alias); exact duplicate sequences are grouped. It is **A-only**, not an ABC/E panel. The optional non-D FASTA should contain curated A/B/C/E sequences with a separate accession/evidence register; don't infer CYP classification from hit identity. Current MIN-R01 also includes CYP93C and other outgroups, which are excluded from training; the TaCYP71F53 and CtF6H headers conflict with the expected reaction annotations and require separate accession review.

## What gets produced
- D / nonD / family training FASTAs, exact-sequence alias register, MAFFT alignments, fixed HMMs, and raw HMMER sequence/domain outputs.
- Search against the supplied target FASTA plus separate training-reference scores (not independent validation). Each target has raw bitscore, E-value and a D-minus-nonD diagnostic if both are reported. Missing scores remain missing.
- PSI-BLAST initialized with the D anchor or the curated D alignment, XML report and per-iteration ASCII PSSM files; jackhmmer single-anchor iterative comparison with checkpoint models/alignments. Both are unconstrained expansion baselines, not classifiers. Preserve all rounds and inspect inclusion drift before using new seeds.
- Manifest: input hashes, tool versions, actual command lines and exit codes; no output-dir reuse to avoid mixing runs.

## Interpretation
D with one unique sequence is explicitly a singleton model. The family and nonD models are biased toward A until supplied with broader verified seeds. Raw bit-score differences are exploratory, not calibrated decision thresholds; no automatic positive labels. For a stronger study use held-out clades, leave-one-seed-out validation, length/coverage and domain QC, and phylogenetic placement. Equal identity or strong significance does not imply isoflavone synthase activity.
PSI-BLAST and jackhmmer inclusion thresholds (1e-5), report thresholds (1e-3) and 3 iterations are starting values, not optimized. Check profile drift with iteration XML, alignments and checkpoints. A fixed HMM is never updated automatically with unverified search hits.

## Task map
HMM-R01 singleton / multi-seed D model; HMM-R02 competing and pooled family models (A-only default); HMM-R03 score supplied full-length MMseqs2 targets; HMM-R04 iterative PSI-BLAST and jackhmmer. No real search has run in the authoring environment: binaries and outbound DNS unavailable. Unit tests cover parsers and seed logic, not external search integration. 
