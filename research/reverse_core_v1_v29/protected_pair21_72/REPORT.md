# Protected residual pair 21–72 — rank 2047

Original V1–V29 signed Q4 covariance and historical interval premises retained. No new physical coefficient.

The previous full orbit82 closure archive was reopened: 157 SHA256 checks and ZIP CRC pass; 94 historical protected Gram certificates rechecked. The closure is on main (7dcb5681faa312a5d98ff781b838bfa41ec75ca4). Lean CI 49560956108 succeeded, including both ProtectedRepair declarations (propext and Quot.sound only). 202 compiled declarations, not formal verification of all new amplitude arrays.

Four individual E-only diagonal Gram certificates that avoid orbit82 and rows0–5: orbit21 (1056 invariant dimensions, Gram lower >1.0213e-8), 37 (2112, >1.8477e-9), 41 (4096, >4.4248e-8), 57 (16384, >4.4248e-8). All independently integer-checked. These are not jointly closed rows.

Alternative protected reverse peeling avoiding 21,82 and 0–5 certifies 53 of 94 earlier stages, with 42 reused and 11 new exact-integer Gram checks. Independent enumeration of all 118 rows: 90 source classes, 29664 source sectors, 196 forward stage pairs, 301056 incidences, zero protected and backward hits. L^15=0. This partial inverse covers 310860 invariant coordinates and preserves the 41 unpeeled old rows and 82,21,0–5. Prior 94-stage plan unchanged.

Full-support class1125, invariant input dimension4096, has only E transitions to 21 and 72 among the protected rows (4 and 2 root preimages). No overlap with the partial repair domain. The 5120x4096 stacked matrix has strictly invertible 2047 minor; interval defect 1.7324078009979807e-9. Independent integer defect <=37611511013/35184372088832. Since old row72 has dimension2048, this does not yet prove additional joint rank. For a certified stacked rank k>2048, rank-nullity gives at least k-2048 independent row21 directions after preserving 72; full rank3104 suffices for full row21 extension conditional on prior joint surjectivity. Other E-only eligible classes449 and2282, and a selected repeated-square KKV579 pilot, did not yield certified nonzero entries. No exact vanishing theorem; repeated-square native replay unverified. KKV1757,455,2552 remain candidates.

Local archive BQG_PROTECTED_PAIR21_72_RANK2047.zip, 7003332 bytes, 227 SHA256 records plus manifest, CRC pass, SHA256 5f3bf8121dbcca066984629dc72a1215c0c9cc261a7051906ac553c09461118d. Contains exact witness arrays, protected plan, support and integer checks, replay scripts, previous archive hashes. This commit mirrors report and summary, not the binary archive. Local evaluator transcriptions have not been independently replayed using byte-identical GitHub originals.

Joint rank remains 398984/497800, 101/118 orbits, 98816 residual dimensions. No unconditional infinite regular projection or physical HDA theorem.
