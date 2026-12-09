# Porovnání peridynamických řešičů ve WSL2

Tah desky **100 × 50 × 1 mm** s kruhovým otvorem o poloměru **10 mm**.
Společná diskretizace obsahuje **4 841 bodů a 64 472 počátečních vazeb**.
Integrace Velocity Verlet má **50 000 explicitních kroků** s $\Delta t = 0{,}1\,\mathrm{\mu s}$.
[Vstupy a nastavení jednotlivých řešičů](nastaveni.md)

## Spuštění v Ubuntu ve WSL2

Rozbal složku do svého domovského adresáře v Ubuntu. První příkaz
předpokládá, že je archiv ve složce Stažené soubory uživatele `adamj`.

```bash
python3 -m zipfile -e "/mnt/c/Users/adamj/Downloads/porovnani-wsl.zip" "$HOME"
cd ~/porovnani-wsl
python3 porovnej.py --setup
```

Příkaz `python3 porovnej.py --setup` připraví závislosti a spustí tři
sériová opakování každého z pěti řešičů. Při prvním spuštění vyžaduje
internet a případně heslo k `sudo` pro APT. Po instalaci závislostí stačí
`python3 porovnej.py`.

V novém adresáři pod `vysledky/` vznikne `casy.csv` s jednotlivými běhy,
`porovnani.md` s mediány a rozsahem, `prostredi.json` s verzemi a příkazy,
protokoly a sloupcové grafy ve formátech PNG a PDF.

## Naměřené výsledky

Všech pět řešičů bylo měřeno ve WSL2 na jádře
`6.18.33.2-microsoft-standard-WSL2` pro `x86_64`. Celkový čas zahrnuje
start řešiče, přípravu sítě a 50 000 kroků při vypnutém exportu snímků.
PeriPy používá OpenCL na CPU přes PoCL. Čas Peridigm se měří uvnitř
spuštěného kontejneru.

| Řešič | Medián [s] | Minimum [s] | Maximum [s] | Poměr k SemPeridynamu [–] |
|---|---:|---:|---:|---:|
| SemPeridynam | 38,5 | 38,5 | 40,3 | 1,00 |
| LAMMPS | 14,8 | 14,8 | 15,0 | 0,38 |
| PeriPy | 67,1 | 66,8 | 67,6 | 1,74 |
| Peridynamics.jl | 39,0 | 38,9 | 39,0 | 1,01 |
| Peridigm | 96,8 | 96,6 | 97,4 | 2,52 |

![Sloupcové grafy mediánu celkové doby a poměru k SemPeridynamu ve WSL2](zmerene/porovnani.png)

**Graf 1.** Mediány výpočetních časů. **Graf 2.** Poměr mediánu každého
řešiče k mediánu SemPeridynamu.
[Číselná data](zmerene/casy.csv) · [Vektorové PDF v A4 na šířku](zmerene/porovnani.pdf)

Časová osa má rovnoměrné dělení a značení v sekundách. Popisky grafů
jsou pod obrázkem. [Pravidla pro tvorbu grafů FS ČVUT, str. 6](https://www.fs.cvut.cz/content/files/12102/2024metody-regrese.pdf#page=7) ·
[Vzorový protokol FS ČVUT, str. 2–3](https://www.fs.cvut.cz/content/files/12102/2024vzorovyprotokol.pdf#page=3)

## Překreslení grafů z uloženého souhrnu

```bash
python3 graf.py zmerene/casy.csv --out zmerene/porovnani
```

## Poznámky

Při přípravě porovnání bylo využito AI.
