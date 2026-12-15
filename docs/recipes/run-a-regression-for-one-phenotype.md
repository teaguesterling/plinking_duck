# Run a regression for one phenotype

Use this for a small association test of each variant against a number that you measured per sample.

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

SELECT ID, A1, OBS_CT, round(BETA, 3) AS beta, round(SE, 3) AS se,
       round(P, 5) AS p
FROM plink_glm('cohort',
               phenotype := [4.2, 5.9, 5.4, 6.8, 5.1, 7.5, 6.1, 8.0],
               covariates := {'age': [31, 45, 38, 52, 29, 41, 36, 48]})
ORDER BY p;
```

## Output

```text
┌─────┬────┬────────┬────────┬───────┬─────────┐
│ ID  │ A1 │ OBS_CT │  beta  │  se   │    p    │
├─────┼────┼────────┼────────┼───────┼─────────┤
│ rs1 │ G  │ 8      │ 0.919  │ 0.201 │ 0.00595 │
│ rs2 │ T  │ 7      │ -0.717 │ 0.82  │ 0.43175 │
│ rs3 │ A  │ 7      │ -0.499 │ 0.599 │ 0.45178 │
└─────┴────┴────────┴────────┴───────┴─────────┘
```

## Notes and limits

- `phenotype` is a list with one value per sample, in the order of the samples in the fileset.
- Here every value is invented. Eight samples are far too few for a real study.
- A phenotype with only two values (0/1 or 1/2) selects logistic regression by default. That case is not run on this page.
- `covariates` is a struct of lists, each with one value per sample.
- `OBS_CT` shows that samples with a missing genotype are left out of that variant.

Combines with: None.

Tested on DuckDB 2.0.1, plinking_duck 0.18.1 (community build).
