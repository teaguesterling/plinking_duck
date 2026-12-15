# Read VCF genotypes into SQL

Use this to count or filter genotypes from a `.vcf` or `.vcf.gz` file.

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
SELECT CHROM, POS, ID, REF, ALT, genotypes
FROM read_plink_vcf('cohort.vcf', genotypes := 'array');

SELECT ID, S1, S2, S5, S8
FROM read_plink_vcf('cohort.vcf', genotypes := 'columns')
WHERE CHROM = '1';

SELECT ID,
       len(list_filter(genotypes::TINYINT[], lambda g: g = 1)) AS heterozygotes,
       len(list_filter(genotypes::TINYINT[], lambda g: g IS NULL)) AS missing
FROM read_plink_vcf('cohort.vcf', genotypes := 'array');
```

## Output

```text
┌───────┬──────┬─────┬─────┬─────┬─────────────────────────────┐
│ chrom │ pos  │ id  │ ref │ alt │          genotypes          │
├───────┼──────┼─────┼─────┼─────┼─────────────────────────────┤
│ 1     │ 1000 │ rs1 │ A   │ G   │ [0, 0, 1, 1, 1, 2, 2, 2]    │
│ 1     │ 2000 │ rs2 │ C   │ T   │ [0, 1, 0, 1, NULL, 0, 1, 0] │
│ 2     │ 1500 │ rs3 │ G   │ A   │ [2, 1, 1, 0, 0, 1, NULL, 0] │
└───────┴──────┴─────┴─────┴─────┴─────────────────────────────┘
┌─────┬────┬────┬──────┬────┐
│ id  │ S1 │ S2 │  S5  │ S8 │
├─────┼────┼────┼──────┼────┤
│ rs1 │ 0  │ 0  │ 1    │ 2  │
│ rs2 │ 0  │ 1  │ NULL │ 0  │
└─────┴────┴────┴──────┴────┘
┌─────┬───────────────┬─────────┐
│ id  │ heterozygotes │ missing │
├─────┼───────────────┼─────────┤
│ rs1 │ 3             │ 0       │
│ rs2 │ 3             │ 1       │
│ rs3 │ 3             │ 1       │
└─────┴───────────────┴─────────┘
```

## Notes and limits

- Each genotype is the count of alternate alleles: 0, 1 or 2. A missing call is `NULL`.
- `columns` gives one column per sample, named by the sample ID.
- The reader takes the `GT` field only, and it skips variants with more than one alternate allele. Neither skip is shown on this page.
- A `region` argument limits the read to one chromosome or range. It is not used on this page.

Combines with: None.

Tested on DuckDB 2.0.1, plinking_duck 0.18.1 (community build).
