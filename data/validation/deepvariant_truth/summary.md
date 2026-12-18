# DeepVariant truth-case concordance (bcftools primary vs DeepVariant)

| run | shared | exact GT | exact rate | primary-only | DV-only | het primary/DV | AF rho |
|---|---:|---:|---:|---:|---:|---:|---:|
| SRR33436583 | 145145 | 130825 | 0.9013400392710738 | 20730 | 43673 | 104081/90909 | 0.971536893270045 |
| SRR33614964 | 91464 | 80355 | 0.8785423773287852 | 13505 | 26330 | 92120/80824 | 0.9393622166589203 |
| SRR33614966 | 92600 | 78842 | 0.8514254859611231 | 14946 | 27209 | 95744/80592 | 0.944622702796655 |
| SRR33614967 | 93489 | 81196 | 0.8685085945940164 | 13422 | 25950 | 95318/82855 | 0.9390916793541288 |

Aggregate: 4 runs, 422,698 shared sites, weighted exact-genotype rate 0.878, 62,603 primary-only, 123,162 DeepVariant-only.

Concordance, not accuracy: neither caller is ground truth. Sites seen by one caller alone are listed, never scored as errors.
