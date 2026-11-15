# SOX4 in glioblastoma – data processing and analysis scripts

Scripts that generate the processed data deposited with the manuscript and the downstream analyses, starting **after Cell Ranger**
(scRNA-seq: Cell Ranger 7.0.1, GRCh38-2020-A; scATAC-seq: Cell Ranger ATAC 2.1.0, refdata-cellranger-arc-GRCh38-2020-A-2.0.0)
and, for bulk RNA-seq, **from the raw count matrix**.

Edit the path block at the top of each script (`/path/to/...` are placeholders for the Cell Ranger outputs, count tables and other external inputs).
Run the scripts from the repository root; outputs go to `output/`. Seurat v4, Signac, ArchR (server, R 4.1.2), DESeq2, chromVAR.

> **Note on preparation of this repository.** The analyses were designed and performed by the authors. The scripts in this repository were
> consolidated, cleaned and re-organised from the original analysis scripts, and this repository was prepared and pushed, with the help of
> Claude (Anthropic) via Claude Code. The original scripts are not included; please contact the authors for questions on reproducibility.

## Layout

| Folder | Scripts (run in order) | Content |
|---|---|---|
| `01_patient_scrna/` | `01_preprocess_cluster_annotate.R`, `02_cnv_refine_malignant_and_state.R` | patient scRNA-seq (5 tumors, 16,323 cells): QC, doublets, clustering, major cell types, infercna-based malignant call, malignant states |
| `02_patient_scatac/` | `01_archr_qc_cluster_major.R`, `02_scatac_cnv_malignant_call.R`, `03_signac_object_and_annotation.R` | patient scATAC-seq (10 tumors, 18,014 cells): ArchR QC, CNV-based malignant call, Signac object, annotation |
| | `04_unclassified_state_annotation.R` | "unclassified" state labels used by all state-level analyses below |
| | `05_differential_peaks_and_sox4_locus.R` | differential peaks per cell type / state, peak annotation, SOX4 and SOX11 loci |
| | `06_chromvar_motif_deviation.R` → `07_tf_ranking_by_state.R`, `08_motif_activity_heatmap_clustering.R`, `09_motif_activity_vs_tf_expression.R`, `10_tf_rank_per_sample_state.R` | chromVAR motif activity, TF ranking, motif activity vs TF expression, per-sample reproducibility (`motif_helper_functions.R` is sourced) |
| `03_gliomasphere_scrna/` | `01_hashtag_assignment.R` (per hashed run) → `02_merge_all_samples.R` (hashed runs + MGG23 SOX4-KD runs: QC, doublets, merge) | gliomasphere scRNA-seq SOX4 OE / KD (16 samples, 40,692 cells) |
| | `03_nmf_input_preparation.R` → `04_nmf_run.R` → `05_meta_program_generation.R` → `06_state_scoring_and_composition.R` | NMF of the control samples, meta-programmes, state scoring, state composition and score shifts |
| `04_bulk_rnaseq/` | `01_assemble_count_matrix.R` → `02_deseq2_differential_expression.R` → `03_summary_deg_heatmap_gsea.R` | gliomasphere bulk RNA-seq: count matrix, DESeq2 per cell line, DEG summary, GSEA |
| `05_export_processed_data/` | `01_export_processed_data.R` | files for the data release |
| `R_functions/` | `sc_functions.R`, `scATAC_CNV_functions.R` | helper functions sourced by the scripts |
| `reference/` | `Signatures_GBM.rds`, `Ribosome_KEGG.csv`, `BioLegend_TotalA_Human_Barcode.csv` | GBM state signatures (AC, MES1, MES2, NPC1, NPC2, OPC = entries 1, 4-8), ribosomal genes, TotalSeq-A hashtag barcodes |

Released files: `GBM_scRNA_processed.rds`, `GBM_scATAC_processed.rds` (both the "unclassified" state version, consistent with the downstream analyses), `<sample>_expression_mat.csv` (8 gliomasphere samples),
`Gliomasphere_RNAseq_count_mat.csv`.

## Key analysis steps

**Patient scRNA-seq.** Per sample: genes > 1000 (MGH235: > 500), mitochondrial reads < 20 %, UMI count < 99th percentile; DoubletFinder (5.5 %);
merge, log-normalisation, 2000 variable genes, PCA, UMAP (30 PCs). Clusters (resolution 0.2) were assigned to macrophage, T cell,
oligodendrocyte or malignant by marker genes. Malignant calls were refined with infercna (reference: 500 cells each of macrophage / T cell /
oligodendrocyte; top 5000 expressed genes) followed by per-sample hierarchical clustering of the CNA correlation (ward.D2); malignant cells
without the tumor CNA pattern are `Others`. Malignant-cell states = highest module score (AddModuleScore) among AC, MES1, MES2, NPC1, NPC2, OPC.

**Patient scATAC-seq.** ArchR: doublet removal, TSS enrichment ≥ 7 and ≥ 5000 fragments, iterative LSI (tile matrix), clusters (resolution 0.8) annotated
by gene-score markers. Copy-number profiles from fragment counts in 10 Mb windows (`scCNA`; reference: macrophage, EC, oligodendrocyte), per-sample
hierarchical clustering → `cna_pass` / `malignant`. Signac object on the union peak set (peaks < 10 kb), gene activity scores, TF-IDF / SVD / UMAP.
Cell labels: gene-activity score of the GBM signatures (`Activity_anno`) and CCA label transfer from the patient scRNA-seq (`predicted.id`).
Downstream: unclassified state labels, differential peaks, chromVAR motif activity, TF ranking.

**Gliomasphere scRNA-seq.** Hashtag reads (15 bp, ≤ 1 mismatch) assigned to 10x barcodes; cells with > 2000 genes and < 10 % mitochondrial reads
and a hashtag assignment kept. MGG23 SOX4-KD (control / sg1 / sg2) were run separately (> 2000 genes, < 20 % mitochondrial reads, DoubletFinder) and merged.
Meta-programmes were derived from NMF (k = 6) of the control samples and refined by the top-correlated genes; all cells were scored and assigned to states.

**Bulk RNA-seq.** DESeq2 (SOX4 vs control) per cell line, DEG summary, GSEA (Neftel, Hallmark, C5, C2).

## Not included / to be aware of

* Cell Ranger / Cell Ranger ATAC / bcl2fastq job scripts and bulk RNA-seq alignment / quantification.
* `02_patient_scatac/02_scatac_cnv_malignant_call.R` needs the 10x multiome ATAC ArchR object (`multiome_proj`)
  (normal reference cells); the scripts that create it are not part of this repository yet.
* Cell down-sampling steps did not use a fixed seed in the original runs.
* infercnv on the patient scRNA-seq is a visualisation and does not change the released object (not included).
