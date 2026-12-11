# uBMS CityHall BioIndexes

Annual biodiversity indices (collated indices) for butterflies functional grups from the urban Butterfly
Monitoring Scheme (uBMS) - BCN.
Computed using collated indexes from with the
[`rbms`](https://github.com/RetoSchmucki/rbms) R package (Schmucki, Harrower & Dennis). Butterfly funcional groups are based on  [`Pla-Narbona et al (2022)`](https://link-springer-com.sire.ub.edu/article/10.1007/s10980-021-01347-y) 

## Steps (`code/`, run in this order)

1. `collated_index_from_sindex.R`: annual index per species (rbms collated index, bootstrap 95% CI).
2. `sum_by_functional_group.R`: group abundance N = sum of the species indices per group and year.
3. `indices_grups.R`: population and community indices, tables and figures.
4. `community_traffic_light_table.R`: traffic-light table for indices 4–6.

## Indices

Population (N = group abundance, reference year 2018):

- **Index 1**, overall variation: N_2025 / N_2018 − 1
- **Index 2**, annual growth: log10(N_t / N_t−1) + 1
- **Index 3**, annual variation: N_t / N_2018
- **Trend**: lm(ln N ~ year), as in the CBMS; exp(slope) − 1 = change per year

Community (species-level taxa):

- **Index 4**: change in species richness (S_2025 / S_2018 − 1)
- **Index 5**: change in Shannon diversity (H)
- **Index 6**: change in Pielou evenness (J = H / ln S)
- 
