# SC5314 reference

Both files are the NCBI RefSeq *Candida albicans* SC5314 assembly A22
(GCF_000182965.3, ASM18296v3) renamed to `calb.fa` and `calb.gff`:

- https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/182/965/GCF_000182965.3_ASM18296v3/GCF_000182965.3_ASM18296v3_genomic.fna.gz
- https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/182/965/GCF_000182965.3_ASM18296v3/GCF_000182965.3_ASM18296v3_genomic.gff.gz

SHA-256 of the decompressed files after renaming:

```text
9f067c1baa920a90179c8addc517bad246b55acac94701b08e13872bb1f65e91  calb.fa
18c30038a4bac1aec2af44c6889aaf538e8e783dc40a4e9e24b678850e72abac  calb.gff
```

`calb.dict` is a GATK sequence dictionary regenerated with:

```bash
gatk CreateSequenceDictionary -R data/reference/calb.fa \
  -O data/reference/calb.dict
```

The `.amb`, `.ann`, `.bwt`, `.fai`, `.pac` and `.sa` files are derived
indexes and are not tracked.
