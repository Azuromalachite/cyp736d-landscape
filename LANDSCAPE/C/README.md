# Workstream C — Targeted Monocot Sequence Resource Inventory & Local BLAST Workflow

## Live NCBI Resource Audit ([`resources_live_audit.json`](resources_live_audit.json))
Of the **13** literature-backed target resources in [`resources.tsv`](resources.tsv), all **12 / 12** NCBI-hosted records were verified live via [`audit_resources.py`](audit_resources.py) (NCBI E-utilities); **1** external non-NCBI archive is tracked separately:
- **Verified positive CDS crosswalk (1 / 1):** `OP413819` (*Iris domestica* `IFS` CDS) translates identically to `WYV92565.1` (`531 aa`, SHA-256 `584ee5aa4dda`).
- **Verified live NCBI TSA (Transcriptome Shotgun Assembly), Assembly, & BioProject records (11 / 11):**
  - *Iris pallida* TSAs: `GKDS00000000` (rhizome, uid `2474902311`) and `GKDR00000000` (leaf, uid `2474902310`); genome assembly `GCA_029216955.1` (uid `16183171`).
  - *Iris* RNA-seq / genome BioProjects: `PRJNA739545` (*I. germanica*), `PRJNA739549` (*I. tectorum*), `PRJNA690976` (resolved NCBI title: *Iris dichotoma* Pall.), `PRJDB38638` (*I. domestica*).
  - Non-Iridaceae Asparagales / monocot controls: `GCF_001876935.1` (*Asparagus officinalis*), `GCA_001263595.1` (*Phalaenopsis equestris*), `GCA_905187595.1` (*Allium cepa*), `PRJEB21674` (OneKP 1,000 Plant Transcriptomes monocots).
- **External non-NCBI archive (1):** `CRA025616` (CNCB GSA, China National Center for Bioinformation Genome Sequence Archive; tracked externally).

## Reproduction & Local BLAST+ Execution (Compute Workstation `WS2`)
Refresh the live NCBI metadata audit (Python 3.10+ stdlib only):
```bash
python3 LANDSCAPE/C/audit_resources.py --resources LANDSCAPE/C/resources.tsv --out LANDSCAPE/C/resources_live_audit.json
```

Local `blastp`/`tblastn` searches remain pending staging of uncompressed target FASTAs and BLAST+ on `WS2`. [`search_dataset.py`](search_dataset.py) streams FASTAs line-by-line (O(1) sequence memory for multi-gigabase assemblies) and bounds `-max_target_seqs` (default `5000`):
```bash
python3 LANDSCAPE/C/search_dataset.py --target /path/to/GKDS00000000.fsa_nt --kind nucleotide --dataset Iris_pallida_rhizome_TSA --out results/c_iris_pallida_rhizome --threads 16 --max-target-seqs 5000
```
