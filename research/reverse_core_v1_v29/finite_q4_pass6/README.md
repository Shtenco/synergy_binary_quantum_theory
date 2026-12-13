# Finite Q4 positivity, pass 6

The original local checkpoint SHA-256 is `1cd34687b3fc553337042f909afa97925da7dcb4f4626ad4ebefbbe7f381e5f0` (V1_V29_pass6_checkpoint.zip). It embeds previous compact checkpoints. The 20 large matrix hashes and byte sizes are in RAW_MATRIX_MANIFEST.json. All 20 raw hashes were checked against local files, and all compact SHA-256 checks passed. These large bytes are not in the Git tree. The historical archive, local source scripts and interval matrices must be preserved; a JSON report does not substitute for them.

See PROOF.md, STATUS.json, and the Lean module. The full exact rational scalar recheck gave 20/20, minimum 2.7854027637896493e-14. The formal module uses outward rational bounds and a common gap 139/5000000000000000. The new compilation status is determined by Actions. The mathematical result is conditional on the original covariance and interval enclosures, and not a physical HDA proof.
