# Worked example: *Vibrio* in healthy foot

Detections: published atlas v5 (atlas/tables/detections_genus_long.tsv, detected == True).

## Clusters = location (k = 34)

| location_name | n_i | y_i | country_name | p_i |
|---|---|---|---|---|
| Aveiro | 23 | 16 | Portugal | 0.696 |
| Wales | 23 | 21 | United Kingdom | 0.913 |
| Nykobing Mors | 23 | 12 | Denmark | 0.522 |
| Roscoff | 22 | 21 | France | 0.955 |
| Ria Formosa (Algarve) | 21 | 14 | Portugal | 0.667 |
| Hjeltefjorden | 19 | 10 | Norway | 0.526 |
| Plymouth | 19 | 19 | United Kingdom | 1.000 |
| Arcachon | 18 | 14 | France | 0.778 |
| Oualidia | 18 | 16 | Morocco | 0.889 |
| Slikken van Viane | 18 | 9 | Netherlands | 0.500 |
| Wexford | 18 | 8 | Ireland | 0.444 |
| Sylt | 18 | 18 | Germany | 1.000 |
| Westport | 17 | 6 | Ireland | 0.353 |
| Dublin | 16 | 14 | Ireland | 0.875 |
| Noia | 15 | 14 | Spain | 0.933 |
| Rio Anllons | 15 | 1 | Spain | 0.067 |
| Cork | 15 | 14 | Ireland | 0.933 |
| Muros | 14 | 3 | Spain | 0.214 |
| Inc Beach | 13 | 12 | Ireland | 0.923 |
| Dalnye Zelentsy | 12 | 5 | Russia | 0.417 |
| Grove | 12 | 2 | Spain | 0.167 |
| Veno Limfjorden | 10 | 7 | Denmark | 0.700 |
| Pais Vasco | 9 | 4 | Spain | 0.444 |
| Camarinas | 9 | 5 | Spain | 0.556 |
| Moana | 9 | 8 | Spain | 0.889 |
| Combarro | 6 | 5 | Spain | 0.833 |
| Baiona | 5 | 0 | Spain | 0.000 |
| Placeres | 5 | 4 | Spain | 0.800 |
| Espasante | 5 | 2 | Spain | 0.400 |
| Bodo | 3 | 3 | Norway | 1.000 |
| Strollamus | 3 | 3 | United Kingdom | 1.000 |
| Loc Gair | 2 | 2 | United Kingdom | 1.000 |
| Trag Mor | 2 | 2 | United Kingdom | 1.000 |
| Carril | 1 | 1 | Spain | 1.000 |

- N = 438, Y = 295, p = Y/N = 0.6735
- sum(y_i^2/n_i) = 231.811
- MSB = (sum y_i^2/n_i - Y^2/N)/(k-1) = (231.811 - 198.687)/33 = 1.0038
- MSW = (Y - sum y_i^2/n_i)/(N-k) = (295 - 231.811)/404 = 0.1564
- n0 = (N - sum n_i^2/N)/(k-1) = 12.774
- ICC = (MSB - MSW)/(MSB + (n0-1)MSW) = **0.2978**
- size-weighted cluster size m_w = sum n_i^2/N = 16.46; DEFF = 1 + (m_w-1)ICC = **5.60**
- effective n = N/DEFF = 78.2
- naive Wilson 95%: 0.628-0.716 (atlas: 0.628-0.716)
- design-effect Wilson 95%: 0.564-0.767
- cluster bootstrap 95% (resample locations, B = 10,000): 0.575-0.769; bootstrap DEFF = 4.89
- width ratio vs naive: DEFF-Wilson 2.33x, bootstrap 2.22x

## Clusters = country (k = 11)

| country_name | n_i | y_i | p_i |
|---|---|---|---|
| Spain | 105 | 49 | 0.467 |
| Ireland | 79 | 54 | 0.684 |
| United Kingdom | 49 | 47 | 0.959 |
| Portugal | 44 | 30 | 0.682 |
| France | 40 | 35 | 0.875 |
| Denmark | 33 | 19 | 0.576 |
| Norway | 22 | 13 | 0.591 |
| Germany | 18 | 18 | 1.000 |
| Morocco | 18 | 16 | 0.889 |
| Netherlands | 18 | 9 | 0.500 |
| Russia | 12 | 5 | 0.417 |

- N = 438, Y = 295, p = Y/N = 0.6735
- sum(y_i^2/n_i) = 213.366
- MSB = (sum y_i^2/n_i - Y^2/N)/(k-1) = (213.366 - 198.687)/10 = 1.4679
- MSW = (Y - sum y_i^2/n_i)/(N-k) = (295 - 213.366)/427 = 0.1912
- n0 = (N - sum n_i^2/N)/(k-1) = 37.889
- ICC = (MSB - MSW)/(MSB + (n0-1)MSW) = **0.1498**
- size-weighted cluster size m_w = sum n_i^2/N = 59.11; DEFF = 1 + (m_w-1)ICC = **9.71**
- effective n = N/DEFF = 45.1
- naive Wilson 95%: 0.628-0.716 (atlas: 0.628-0.716)
- design-effect Wilson 95%: 0.528-0.792
- cluster bootstrap 95% (resample countrys, B = 10,000): 0.563-0.811; bootstrap DEFF = 8.37
- width ratio vs naive: DEFF-Wilson 3.02x, bootstrap 2.84x

