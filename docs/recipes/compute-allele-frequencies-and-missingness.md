# Compute allele frequencies and missing-call rates

Use this as the first quality check of a genotype file.

## Install

```sql
INSTALL plinking_duck FROM community;
LOAD plinking_duck;
```

## Make the input

```bash
python3 - <<'PY'
rows = [('1', 1000, 'rs1', 'A', 'G', '0/0 0/0 0/1 0/1 0/1 1/1 1/1 1/1'),
        ('1', 2000, 'rs2', 'C', 'T', '0/0 0/1 0/0 0/1 ./. 0/0 0/1 0/0'),
        ('2', 1500, 'rs3', 'G', 'A', '1/1 0/1 0/1 0/0 0/0 0/1 ./. 0/0')]
head = '#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT'.split()
with open('cohort.vcf', 'w') as f:
    f.write('##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    f.write('##contig=<ID=1>\n##contig=<ID=2>\n')
    f.write('\t'.join(head + ['S%d' % i for i in range(1, 9)]) + '\n')
    for c, p, i, r, a, gts in rows:
        f.write('\t'.join([c, str(p), i, r, a, '.', 'PASS', '.', 'GT'] + gts.split()) + '\n')
PY
```

## Query

```sql
COPY (SELECT * FROM read_plink_vcf('cohort.vcf', genotypes := 'array'))
TO 'cohort' (FORMAT pfile, samples ['S1','S2','S3','S4','S5','S6','S7','S8']);

SELECT ID, REF, ALT, ALT_FREQ, OBS_CT FROM plink_freq('cohort.pgen');
SELECT ID, MISSING_CT, OBS_CT, F_MISS FROM plink_missing('cohort.pgen');
SELECT IID, MISSING_CT, F_MISS
FROM plink_missing('cohort.pgen', mode := 'sample')
WHERE MISSING_CT > 0;
```

## Output

```text
┌─────┬─────┬─────┬─────────────────────┬────────┐
│ ID  │ REF │ ALT │      ALT_FREQ       │ OBS_CT │
├─────┼─────┼─────┼─────────────────────┼────────┤
│ rs1 │ A   │ G   │ 0.5625              │ 16     │
│ rs2 │ C   │ T   │ 0.21428571428571427 │ 14     │
│ rs3 │ G   │ A   │ 0.35714285714285715 │ 14     │
└─────┴─────┴─────┴─────────────────────┴────────┘
┌─────┬────────────┬────────┬────────┐
│ ID  │ MISSING_CT │ OBS_CT │ F_MISS │
├─────┼────────────┼────────┼────────┤
│ rs1 │ 0          │ 8      │ 0.0    │
│ rs2 │ 1          │ 7      │ 0.125  │
│ rs3 │ 1          │ 7      │ 0.125  │
└─────┴────────────┴────────┴────────┘
┌─────┬────────────┬────────────────────┐
│ IID │ MISSING_CT │       F_MISS       │
├─────┼────────────┼────────────────────┤
│ S5  │ 1          │ 0.3333333333333333 │
│ S7  │ 1          │ 0.3333333333333333 │
└─────┴────────────┴────────────────────┘
```

## Notes and limits

- The `plink_*` functions read a PLINK 2 fileset. The `COPY` writes `cohort.pgen`, `cohort.pvar` and `cohort.psam` from the VCF.
- `plink_freq` and `plink_missing` take the `.pgen` path. `plink_glm` and `read_pfile` also accept the prefix `cohort`.
- `samples` names the sample IDs in the order of the VCF columns.
- `COPY` does not replace an existing fileset unless you add `force true`.
- `plink_missing` counts per variant by default, and per sample with `mode := 'sample'`.

Combines with: None.

Tested on DuckDB 2.0.1, plinking_duck 0.18.1 (community build).
