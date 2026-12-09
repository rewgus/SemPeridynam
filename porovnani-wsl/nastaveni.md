# Nastavení řešičů

## Společná úloha

| Parametr | Hodnota |
|---|---|
| Geometrie | Deska 100 × 50 × 1 mm, střed otvoru (50, 25) mm, poloměr 10 mm |
| Diskretizace | Rozteč 1 mm, 4 841 bodů v rovině, 64 472 neorientovaných vazeb |
| Integrační objemy | Plný objem $1\,\mathrm{mm^3}$ uvnitř desky i u otvoru, poloviční na vnějším okraji a čtvrtinový v rozích |
| Horizont | 3 mm včetně vazeb na jeho hranici |
| Materiál | $E=210\ \mathrm{GPa}$, $\rho=7\,850\ \mathrm{kg/m^3}$, $G_c=12\,500\ \mathrm{J/m^2}$ |
| Diskrétní zákon | Bond-based PMB s nevratným přerušením při $s>s_0$ |
| Konstanty vazby | $c_0=2{,}2281692032865344\cdot10^{22}\ \mathrm{N/m^6}$, $s_0=0{,}0052634246380607475$ |
| Uložení | Vlevo pět pevných sloupců, vpravo pět sloupců s $u_x(t)=2t$ v SI a nulovým $u_y$ a $u_z$ |
| Integrace | Velocity Verlet, 50 000 kroků, $\Delta t=10^{-7}\ \mathrm{s}$, konec 5 ms |
| Měření | Tři sekvenční opakování, export vypnutý |

Referenční souřadnice a objemy jsou v [plate.txt](pripad/plate.txt),
uzly zatížených a pevných oblastí v [nodes-right.txt](pripad/nodes-right.txt)
a [nodes-left.txt](pripad/nodes-left.txt). PeriPy, LAMMPS a Peridynamics.jl
přebírají i seznam dvojic z části `Bonds` souboru
[plate-harmonic.data](pripad/plate-harmonic.data). Název souboru je
historický. Síly pro porušování se počítají podle PMB.

## SemPeridynam

- Zdrojový snímek revize `28d7f5d380c71d5bb140329a251aed2d3bde16eb`.
  [Parametry úlohy a zátěže](sem/sem_benchmark.cpp) ·
  [Výpočet $c_0$ a $s_0$](sem/solver.hpp)
- V režimu `timing` se vytvoří síť, spočítají se sousedé a vyřeší se
  celý průběh. Překlad používá GCC s `-O3 -std=gnu++17 -ffp-contract=off -static`.

## LAMMPS

- Sériová knihovna `stable_22Jul2025_update4` s balíkem PERI. LAMMPS
  integruje polohu přes `fix nve` a zadává posuv přes `fix move`.
  [Vstup LAMMPS](pripad/lammps-matched.in)
- `fix external` volá C++ rutinu, která na původním seznamu vazeb počítá
  shodnou hustotu sil PMB. Síly zahrnují objem sousedního bodu. Volba
  reprodukuje použitý zákon vazby bez kontaktní síly a bez korekce objemu
  u hranice horizontu.
  [Výpočetní rutina](pripad/run_lammps_matched.cpp) ·
  [Body, objemy a hustoty](pripad/plate-peri.data) ·
  [Dokumentace `fix external`](https://docs.lammps.org/fix_external.html)

## PeriPy

- Jádra `bond_force1` a `update_displacement` z PeriPy 1.0.0 pro OpenCL,
  nad stejným seznamem sousedů a s dvojitou přesností. Vstupy nastavuje
  [run_peripy.py](pripad/run_peripy.py).
- Ve WSL2 se vybere zařízení CPU z PoCL a nastaví se jedna výpočetní
  jednotka. [Původní OpenCL jádra](pripad/peripy-1.0.0/peripy/cl) ·
  [PeriPy](https://github.com/alan-turing-institute/PeriPy)

## Peridynamics.jl

- Výpočetní jádro Peridynamics.jl 0.5.4 z revize `0a75abf` ve verzi
  `BBMaterial` s `CriticalStretch` a `NoCorrection`. Integrátor
  Velocity Verlet používá jedno vlákno Julie 1.10.14.
  [Parametry výpočtu](pripad/run_julia.jl) ·
  [Adaptér se společnou sítí](pripad/julia_adapter.jl) ·
  [Zdroj Peridynamics.jl](https://github.com/kaipartmann/Peridynamics.jl/tree/0a75abf)

## Peridigm

- Model `Elastic Bond Based`, `Critical Stretch` a explicitní
  `Verlet` s parametrem `Fixed dt`. Koeficient
  `Bulk Modulus` je kalibrován na stejnou diskrétní hodnotu $c_0$
  přepočtem $c_0=18K/(\pi\delta^4)$. K horizontu je přičtena numerická
  tolerance $10^{-15}\ \mathrm{m}$ kvůli zahrnutí vazeb délky 3 mm.
  [Vstup Peridigm](pripad/plate-time.yaml)
- Použitý obraz je
  `docker.io/peridigm/peridigm@sha256:58b5acc40a4f2bc97dbffa783ed650953e6e65356cb0bf6706a3338eccc1a9b5`.
  Docker nebo Podman spustí jeden proces Peridigm. Čas se odečítá
  uvnitř kontejneru.
