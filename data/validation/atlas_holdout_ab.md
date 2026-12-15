# Frozen A/B study-held-out LOH-window replication

- Runs/studies: 90/90 assigned
- Split: kernel A discovery (42 usable studies);
  kernel B held out (39 usable studies)
- Rule: >= 3 assessed studies, with
  >= 2 LOH and
  >= 2 heterozygous observations
- Training polymorphic candidates: 814
- Candidates meeting the same rule in held-out studies: 590
- Descriptive replication fraction: 72.5%
- Assigned runs/studies: 45/45 in each fixed partition
- Usable runs after the 90% genome-coverage gate:
  42 discovery,
  39 validation
- Excluded for coverage: 3 discovery,
  6 validation
- Discovery atlas SHA-256: `405ed2df01edd19d24e962a1ea935acec0329c94eab13aeb138e909bbbdb3c13`
- Validation atlas SHA-256: `9feda1a2bffaa95c9611061614c00b481a873d57d54620819e7981cefb2c81d7`
- Discovery QC SHA-256: `338e729c9dec401a3c898d842426f0c21baba43d2cdc67592f3f328c003d513c`
- Validation QC SHA-256: `6cf6b83cf58d2786ace6659766523a9e8c826d2ce37a03c59a6233254dd43c57`
- Frozen partition manifest SHA-256: `c4cbbeeee39089c2825bf79a29111c3360f41ee8267fc4807d42a630a00f2bbc`

The study-selection seed was 20261212. Windows are
assessable when at least 80% of
their bases are covered. The same polymorphic-window rule is applied in
discovery and validation.

Held-out studies: PRJDB45586, PRJEB11905, PRJEB128936, PRJEB1755, PRJEB46537, PRJEB55985, PRJEB58197, PRJEB58302, PRJEB58307, PRJEB86013, PRJNA1118730, PRJNA1122128, PRJNA1147312, PRJNA1204910, PRJNA1264048, PRJNA1295941, PRJNA1295951, PRJNA1299409, PRJNA165021, PRJNA165027, PRJNA165039, PRJNA432884, PRJNA433858, PRJNA635460, PRJNA67723, PRJNA67729, PRJNA67739, PRJNA67741, PRJNA67767, PRJNA67777, PRJNA686496, PRJNA692229, PRJNA741683, PRJNA75223, PRJNA75241, PRJNA75247, PRJNA825548, PRJNA842202, PRJNA977487

The validation partition was fixed in the notebooks and kept unreviewed until
this analysis. The protocol was locked before kernel B results were inspected,
but was not prospectively preregistered. This is held-out replication within
the sampled public cohort, not external population-level validation.
