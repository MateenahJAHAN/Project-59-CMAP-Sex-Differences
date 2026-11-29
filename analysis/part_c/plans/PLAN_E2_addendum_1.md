# E2, addendum 1: which rows of the Cell Model Passports file are used

Written 27 November 2026, 09:58 EST, after the download finished and its header was read, and before either implementation had reported any result. No expression outcome had been seen.

The Cell Model Passports file `rnaseq_latest.csv.gz` (sha256 b160cc09...a48d, equal to the hash recorded in the public repository) has one row per dataset, model and gene, with a `data_source` column (Sanger or Broad) and a `duplicate` flag. The plan did not say which rows to use.

Rule, for both implementations:

1. For each model, use its Sanger-sourced rows if it has any, otherwise its Broad-sourced rows. The `duplicate` flag is not used to drop rows.
2. Expression value: `rsem_tpm`. If, within the chosen source, a model has more than one row for a gene, take the mean of `rsem_tpm` over those rows, then log2(TPM + 1).
3. Report, for every analysis set that uses this file, the number of lines taken from each source.
4. G11 (same lines, other laboratory) uses only lines with Sanger-sourced rows, since Broad-sourced rows for a discovery line would be the same sequencing data processed again.
5. Replication A keeps lines of either source under rule 1. Its description must give the split by source, and must not say that all of its lines were sequenced by another institute unless they were.
