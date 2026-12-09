# Výpočetní časy ve WSL2

`casy.csv` obsahuje souhrn společného benchmarku pěti řešičů na jádře
`6.18.33.2-microsoft-standard-WSL2` pro `x86_64`. Celková doba zahrnuje
start řešiče, přípravu sítě a 50 000 explicitních kroků bez exportu snímků.

Sloupce `median_s`, `min_s` a `max_s` udávají dobu v sekundách. Hodnota
`ratio_to_sem` je podíl mediánu řešiče a mediánu SemPeridynamu zaokrouhlený
na dvě desetinná místa. Graf počítá poměry z mediánů uvedených v sekundách.
