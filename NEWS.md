# NetMoss2 0.3.0

## Correctness and input compatibility
* Accept named in-memory matrices/data frames, single text files, directories, and named study lists. Preserve exact taxon and sample identifiers; support TSV/CSV, gzip and UTF-8 BOM/CRLF.
* Validate inputs, network dimensions and matching labels, group/study consistency, and finite nonnegative abundances. Reject duplicate identifiers rather than silently averaging samples. Study manifests include sample counts and file checksums; avoid accidental use of stale networks.
* Correct all Pearson control inputs and file counts. Use a symmetric adjusted significance mask (Holm by default). Constant taxa are retained as isolated nodes where estimation is impossible.
* Correct multi-study network integration: use every matched study and its actual sample count. Perfect correlations have finite limiting weights. Zero-padding remains the default; available-pair integration is an explicit alternative.
* Fix singleton-module subsetting, exact module matching, empty score results, and plotting when markers or edges are sparse.
* Correct ROC metadata matching and replace test-AUC-based split selection with repeated stratified holdout. Pool held-out predictions per sample, with equal total study weight. This is internal validation, not external validation; markers discovered on all samples can still leak information. AUC values are not directly comparable to the previous procedure.
* Declared dependencies are limited to the packages actually used. Install rsparcc separately for the SparCC option. Use qualified package names in your own code instead of relying on packages to be attached by NetMoss2.

## Reproducibility warning
Users who previously used the affected Pearson builder or multi-study integration should check the version and network provenance and rerun those affected analyses if needed. Existing external networks and analysis scripts should be assessed by their actual method; no claim is made that any published paper was affected.
