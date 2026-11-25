# Energy budget across the EC-Earth4 interfaces

How every number of the energy-budget diagrams (`energy_budget.py`: `plot_budget_flow`, `budget_table`,
`budget_checks`; notebook `energy_budget.ipynb`) is computed: which model output is needed, and which formula
gives each box and arrow. The code names of the terms are in `monospace`; model output variables keep their
names in the files.

Conventions:

- **Units:** W m⁻². **Sign:** fluxes are positive downward (into the lower compartment); residuals are positive
  when energy is created.
- **Time:** all terms are annual means of the monthly output; the tables and diagrams average them over a window
  of years (default: years 2 to 10 of each run).
- **Areas:** the atmosphere terms are per unit **Earth** area; from the coupling downward they are per unit
  **NEMO ocean** area. The conversion is explicit (section 3).

---

## 1. Required data

### 1.1 Model output (monthly means)

"Standard": written by the default EC-Earth4 XIOS templates (`scripts/runtime/templates/xios/file_def_*.xml.j2`,
revision 8f19493). **Non-standard variables (⚠) must be added to the run's `file_def` template.**

| file | variable | standard | meaning (units) | used for |
|---|---|---|---|---|
| `<exp>_atm_cmip6_1m_<yyyy>-<yyyy>.nc` (OIFS) | `rsdt` | yes | TOA incident shortwave (W m⁻²) | TOA net |
| | `rsut` | yes | TOA outgoing shortwave (W m⁻²) | TOA net |
| | `rlut` | yes | TOA outgoing longwave (W m⁻²) | TOA net |
| | `rsns` | yes | surface net shortwave, downward (W m⁻²) | surface net |
| | `rlns` | yes | surface net longwave, downward (W m⁻²) | surface net |
| | `hfss` | yes | surface sensible heat flux, upward (W m⁻²) | surface net |
| | `hfls` | yes | surface latent heat flux, upward (W m⁻²) | surface net |
| | `prsn` | yes | snowfall (kg m⁻² s⁻¹) | snowfall melting |
| `<exp>_oce_1m_T_<yyyy>-<yyyy>.nc` (NEMO) | `heatc` | yes | vertically integrated heat content (J m⁻²) | OHC tendency |
| | `qt_oce` | yes | atmosphere → open water, with `qemp_oce` (W m⁻²) | open water / ice split |
| | `qemp_oce` | **⚠ no** | heat flux of E−P over open water (W m⁻²) | E−P heat |
| | `hflx_evap_cea` | **⚠ no** | heat content of evaporation (W m⁻²) | diagnostics |
| | `hflx_rain_cea` | **⚠ no** | heat content of rain (W m⁻²) | diagnostics |
| | `hflx_snow_cea` | **⚠ no** | heat flux of snowfall, with melting (W m⁻²) | snow over open water |
| | `hflx_rnf_cea` | **⚠ no** | heat content of runoff (W m⁻²) | runoff heat |
| | `hflx_cal_cea` | **⚠ no** | latent heat of calving (W m⁻²; not written if no calving field is coupled) | calving latent heat |
| | `hflx_icb_cea` | **⚠ no** | latent heat of icebergs (W m⁻²; not written without icebergs) | calving latent heat |
| `<exp>_ice_1m_<yyyy>-<yyyy>.nc` (SI³) | `qt_atm_oi` | yes | atmosphere → ice + ocean (W m⁻²) | what NEMO receives |
| | `qt_oce_ai` | yes | ice + atmosphere → liquid ocean (W m⁻²) | ocean input |
| | `qemp_ice` | yes | heat flux of snowfall over the ice (W m⁻²) | snow on ice |

The ⚠ fields are written in xax0 and ACX0, added to the `_1m_T` file of `templates/xios/file_def_nemo-oce.xml.j2`:

```xml
<field field_ref="qemp_oce"      name="qemp_oce"/>
<field field_ref="hflx_evap_cea" name="hflx_evap_cea"/>
<field field_ref="hflx_rain_cea" name="hflx_rain_cea"/>
<field field_ref="hflx_snow_cea" name="hflx_snow_cea"/>
<field field_ref="hflx_rnf_cea"  name="hflx_rnf_cea"/>
<field field_ref="hflx_cal_cea"  name="hflx_cal_cea"/>
<field field_ref="hflx_icb_cea"  name="hflx_icb_cea"/>
```

All NEMO and SI³ fields are per unit cell area. Runs without the ⚠ fields get the combined residuals only (section 4).

### 1.2 Run directory (`/ec/res4/scratch/<user>/ece4/<exp>/`)

| file | content | used for |
|---|---|---|
| `areas.nc`, `masks.nc` (OASIS) | `TL63-ocean.srf`, `TL63-land.srf` (OIFS cell areas); `TL63-ocean.msk`, `TL63-land.msk` (0 = active); `ORCA2-T.srf`, `ORCA2-T.msk` (NEMO T cells; PALEORCA2 has its own grid name) | OIFS ocean/land split; NEMO ocean area |
| `domain_cfg.nc` | `e1t`, `e2t`, `top_level`, `nav_lat`, `nav_lon` | NEMO areas and mask when the OASIS files are missing; positions for the geothermal map |
| `Goutorbe_ghflux.nc` | `gh_flux` (mW m⁻², 1°, covers land too): the map NEMO reads (`ln_trabbc`, `nn_geoflx = 2`) | geothermal flux. Fallback if missing: `ECE4-DATA-4.1.11/nemo/initial/Goutorbe_ghflux.nc` |

---

## 2. Averages and areas

OIFS ocean and land weights (per OIFS cell, from the OASIS files):

$$w_o = \texttt{TL63-ocean.srf}\,(1-\texttt{TL63-ocean.msk}),\qquad w_l = \texttt{TL63-land.srf}\,(1-\texttt{TL63-land.msk})$$

$$A_o = \sum w_o,\qquad A_l = \sum w_l,\qquad A_E = A_o + A_l,\qquad f_o = A_o / A_E$$

NEMO ocean area (T cells): $A_N = \sum \texttt{ORCA2-T.srf}\,(1-\texttt{ORCA2-T.msk})$ (or $e1t\,e2t$ where `top_level` > 0).
Values: $A_E$ = 510.1, $A_o$ = 364.7 ($f_o$ = 71.5 %), $A_l$ = 145.4, $A_N$ = 357.0 ×10¹² m² (ORCA2; PALEORCA2 357.1).

Means used below:

- $\langle X\rangle_E$: global mean of an OIFS field over the reduced Gaussian grid, cos(latitude) weights (`check_run.global_mean`).
- $\langle X\rangle_o = \sum w_o X / A_o$, $\langle X\rangle_l = \sum w_l X / A_l$: OIFS means over its ocean and land points.
- $\langle X\rangle_N = \sum \texttt{area}\cdot\texttt{mask}\cdot X / A_N$: NEMO/SI³ fields over the NEMO ocean. SI³ fields are integrated per hemisphere and summed (N + S).

---

## 3. Terms, box by box

$L_f$ = 334 000 J kg⁻¹ (latent heat of fusion); one year = 365.25 days.

### Column 1: atmosphere (per Earth area)

| quantity | term | formula |
|---|---|---|
| TOA net (arrow in) | `toa` | $\langle \texttt{rsdt} - \texttt{rlut} - \texttt{rsut}\rangle_E$ |
| surface net, without snowfall melting | `srf_net_nosn` | $\langle \texttt{rsns} + \texttt{rlns} - \texttt{hfss} - \texttt{hfls}\rangle_E$ |
| surface net (arrow out) | `srf_net` | $\langle \texttt{rsns} + \texttt{rlns} - \texttt{hfss} - \texttt{hfls} - L_f\,\texttt{prsn}\rangle_E$ |
| **atmosphere residual** | `atm_imb` | $\texttt{srf\_net} - \texttt{toa}$ |

The surface flux includes the snowfall melting: snow leaves the atmosphere with an energy deficit $L_f$ per kg
that the surface has to supply.

**Check (identity):** `toa` − `srf_net` + `atm_imb` = 0.

### Column 2: surface, ocean | land

| quantity | term | formula |
|---|---|---|
| ocean flux, per OIFS ocean area (box) | `srf_oce` | $\langle \texttt{rsns}+\texttt{rlns}-\texttt{hfss}-\texttt{hfls}-L_f\texttt{prsn}\rangle_o$ |
| land flux, per land area (box) | `srf_land` | same, $\langle\cdot\rangle_l$ |
| ocean share of the global mean (arrow) | `srf_oce_glob` | $\texttt{srf\_oce}\, f_o$ |
| land share (arrow, end point) | `srf_land_glob` | $\texttt{srf\_land}\,(1-f_o)$ |
| ocean flux per NEMO ocean area (arrow to OASIS) | `F_oifs` | $\texttt{srf\_oce}\; A_o/A_N = \texttt{srf\_oce\_glob}\;(1/f_o)\;(A_o/A_N)$ |

**Check (real, tolerance 0.005):** `srf_net` − `srf_oce_glob` − `srf_land_glob` = 0. The global mean uses cos-latitude
weights, the split the OASIS cell areas: −0.0003 W m⁻² in xax0 and ACX0.

### Column 3: OASIS

| quantity | term | formula |
|---|---|---|
| snowfall melting over the ocean (not sent) | `snow_melt` | $-L_f\langle\texttt{prsn}\rangle_o\,A_o/A_N = \texttt{F\_oifs} - \texttt{F\_oifs\_nosn}$ |
| sent through OASIS | `F_oifs_nosn` | $\langle \texttt{rsns}+\texttt{rlns}-\texttt{hfss}-\texttt{hfls}\rangle_o\; A_o/A_N$ |
| NEMO additions, total | `qemp` | $\langle\texttt{qemp\_oce}\rangle_N + \langle\texttt{qemp\_ice}\rangle_N$ |
| calving and iceberg latent heat | `cal_latent` | $\langle\texttt{hflx\_cal\_cea}\rangle_N + \langle\texttt{hflx\_icb\_cea}\rangle_N$ (0 if absent) |
| received from OASIS | `oasis_recv` | $\langle\texttt{qt\_atm\_oi}\rangle_N - \texttt{qemp} - \texttt{cal\_latent}$ |
| … over open water (arrow to the ocean) | `recv_ow` | $\langle\texttt{qt\_oce}\rangle_N - \langle\texttt{qemp\_oce}\rangle_N - \texttt{cal\_latent}$ |
| … over sea ice (arrow to the ice) | `recv_ice` | $\langle\texttt{qt\_atm\_oi}\rangle_N - \langle\texttt{qt\_oce}\rangle_N - \langle\texttt{qemp\_ice}\rangle_N$ |
| **OASIS residual** | `oasis_res` | $\texttt{oasis\_recv} - \texttt{F\_oifs\_nosn}$ |

Why: NEMO builds its surface heat flux as (`sbccpl.F90`, `sbc_cpl_ice_flx`, l. 1985–2061)
`qns_tot = received from OASIS − calving latent heat + qemp_oce + qemp_ice`, and SI³ outputs it, with the solar
part, as `qt_atm_oi` (`iceupdate.F90`). OASIS carries the net fluxes **without** snowfall melting; NEMO adds the
snowfall itself, inside `qemp`.

**Checks (identities):** `F_oifs` − `F_oifs_nosn` − `snow_melt` = 0 (snowfall taken out before OASIS);
`F_oifs_nosn` + `oasis_res` − `recv_ice` − `recv_ow` = 0 (OASIS box: sent + residual = received).

### Column 4: sea ice | liquid ocean (parallel), fed by what NEMO adds

| quantity | term | formula |
|---|---|---|
| atmosphere → open water, NEMO total | `qt_ow` | $\langle\texttt{qt\_oce}\rangle_N$ |
| atmosphere → sea ice, NEMO total | `qt_ai` | $\langle\texttt{qt\_atm\_oi}\rangle_N - \langle\texttt{qt\_oce}\rangle_N$ |
| **snow on ice (mass), feeds the ice** | `qemp_ice` | $\langle\texttt{qemp\_ice}\rangle_N$ |
| **E−P heat, feeds the ocean** | `qemp_oce` | $\langle\texttt{qemp\_oce}\rangle_N$ |
| … of which snow melting over open water | `snow_ow` | $\langle\texttt{hflx\_snow\_cea}\rangle_N - \langle\texttt{qemp\_ice}\rangle_N$ |
| … of which evaporation and rain | `evap_rain_ow` | $\langle\texttt{qemp\_oce}\rangle_N - \texttt{snow\_ow}$ |
| **calving, feeds the ocean** | `cal_latent` | as in column 3 |
| **runoff heat, feeds the ocean** | `runoff_heat` | $\langle\texttt{hflx\_rnf\_cea}\rangle_N$ (runoff enters at SST, `sbcrnf.F90`; it is not in `qt_oce_ai`) |
| **geothermal, feeds the ocean** | `F_geo` | Goutorbe map (mW m⁻²) bilinearly interpolated on the NEMO T points (`nav_lat`, `nav_lon`), $\langle\cdot\rangle_N/1000$; 0.0656 W m⁻² on ORCA2 and PALEORCA2 |
| ice → liquid ocean (melting, freezing, …) | `ice_to_oce` | $\langle\texttt{qt\_oce\_ai}\rangle_N - \langle\texttt{qt\_oce}\rangle_N$ |
| heat reaching the liquid ocean | `qt_oce_ai` | $\langle\texttt{qt\_oce\_ai}\rangle_N$ |
| sea-ice storage (arrow to column 5) | `ice_storage` | $\langle\texttt{qt\_atm\_oi}\rangle_N - \langle\texttt{qt\_oce\_ai}\rangle_N$ |
| OHC tendency (arrow to column 5) | `ohc_trend` | $\big(H_y - H_{y-1}\big)/(365.25\cdot86400\,\mathrm{s})/A_N$, with $H_y = \sum \texttt{area}\cdot\texttt{mask}\cdot\overline{\texttt{heatc}}^{\,y}$ (annual means; the first year has no value) |

The two reservoirs: what NEMO receives over the ice (`recv_ice` + `qemp_ice` = `qt_ai`) goes into the ice, which
gives `ice_to_oce` to the ocean and keeps `ice_storage`; the ocean gets `recv_ow` + `qemp_oce` + `cal_latent`
(= `qt_ow`) from the atmosphere, `ice_to_oce` from the ice, and `runoff_heat` and `F_geo` from NEMO.

**Checks (identities):**
- sea ice: `recv_ice` + `qemp_ice` − `ice_to_oce` − `ice_storage` = 0;
- E−P heat box: `qemp_oce` − `evap_rain_ow` − `snow_ow` = 0;
- liquid ocean: `recv_ow` + `qemp_oce` + `cal_latent` + `ice_to_oce` + `runoff_heat` + `F_geo` − `ohc_trend` + `oce_res` = 0
  (inputs − OHC tendency = −residual).

**Check (real, tolerance 0.05):** `snow_melt` − `qemp_ice` − `snow_ow` = 0: the snowfall melting computed from OIFS
(`prsn`) against the snow NEMO puts on the ice and melts on open water. They differ by the sensible heat of the
snow and the remapping: −0.02 W m⁻² in xax0 and ACX0.

### Column 5: heat content of ice + ocean

| quantity | term | formula |
|---|---|---|
| heat uptake | `heat_uptake` | $\texttt{ice\_storage} + \texttt{ohc\_trend}$ |
| **ice + ocean residual** | `oce_res` | $\texttt{heat\_uptake} - (\langle\texttt{qt\_atm\_oi}\rangle_N + \texttt{runoff\_heat} + \texttt{F\_geo}) = \texttt{ohc\_trend} - \texttt{qt\_oce\_ai} - \texttt{runoff\_heat} - \texttt{F\_geo}$ |

The ice storage is computed from the fluxes, so it drops out: the union residual equals the liquid-ocean
residual. An independent check of SI³ would need the ice and snow heat content in the output.

**Check (identity):** `ice_storage` + `ohc_trend` − `heat_uptake` = 0.

### Summary terms

| quantity | term | formula |
|---|---|---|
| water heat booked by NEMO (no snowfall melting) | `qemp_sens` | $\texttt{qemp} - \texttt{snow\_melt}$ |
| added by NEMO at the surface, not in OIFS | `nemo_added` | $\texttt{qemp\_sens} + \texttt{cal\_latent}$ |
| water cycle booked by NEMO only | `water_cycle` | $\texttt{nemo\_added} + \texttt{runoff\_heat}$ |
| coupling residual, all | `interface_imb` | $\langle\texttt{qt\_atm\_oi}\rangle_N - \texttt{F\_oifs} = \texttt{oasis\_res} + \texttt{nemo\_added}$ |
| ocean residual, with runoff heat | `oce_imb` | $\texttt{ohc\_trend} - \texttt{qt\_oce\_ai} - \texttt{F\_geo} = \texttt{oce\_res} + \texttt{runoff\_heat}$ |
| **end to end** (OIFS ocean flux → heat content) | `end_to_end` | $\texttt{interface\_imb} + \texttt{oce\_imb} = \texttt{oasis\_res} + \texttt{water\_cycle} + \texttt{oce\_res}$ |

**Checks (identities):**
- whole chain: `F_oifs` + `interface_imb` + `runoff_heat` + `F_geo` − `heat_uptake` + `oce_res` = 0;
- end to end: `end_to_end` − `oasis_res` − `water_cycle` − `oce_res` = 0.

### 3.1 All closure checks

Every box must close: inputs − outputs − storage = 0, or, for the boxes with a residual, = −residual (the residual is
then one of the terms of the check). In code: `energy_budget.CHECKS` and `budget_checks(table)`, shown in the notebook
after the budget table. Tolerance 10⁻⁶ W m⁻² means an identity by construction (it fails only if the code and this
document disagree, or if the terms are not averaged over the same years); a larger tolerance marks a real check
between independent estimates.

| box | check (= 0) | tolerance (W m⁻²) | xax0 | ACX0 |
|---|---|---|---|---|
| 1 Atmosphere | `toa` − `srf_net` + `atm_imb` | 10⁻⁶ | ok | ok |
| 2 Surface split | `srf_net` − `srf_oce_glob` − `srf_land_glob` | 0.005 (real) | −0.0003 | −0.0003 |
| 2 Snowfall taken out | `F_oifs` − `F_oifs_nosn` − `snow_melt` | 10⁻⁶ | ok | ok |
| 3 OASIS | `F_oifs_nosn` + `oasis_res` − `recv_ice` − `recv_ow` | 10⁻⁶ | ok | ok |
| 4 Sea ice | `recv_ice` + `qemp_ice` − `ice_to_oce` − `ice_storage` | 10⁻⁶ | ok | ok |
| 4 E−P heat box | `qemp_oce` − `evap_rain_ow` − `snow_ow` | 10⁻⁶ | ok | ok |
| 4 Liquid ocean | `recv_ow` + `qemp_oce` + `cal_latent` + `ice_to_oce` + `runoff_heat` + `F_geo` − `ohc_trend` + `oce_res` | 10⁻⁶ | ok | ok |
| 5 Ice + ocean | `ice_storage` + `ohc_trend` − `heat_uptake` | 10⁻⁶ | ok | ok |
| Snowfall, OIFS vs NEMO | `snow_melt` − `qemp_ice` − `snow_ow` | 0.05 (real) | −0.024 | −0.023 |
| Whole chain | `F_oifs` + `interface_imb` + `runoff_heat` + `F_geo` − `heat_uptake` + `oce_res` | 10⁻⁶ | ok | ok |
| End to end | `end_to_end` − `oasis_res` − `water_cycle` − `oce_res` | 10⁻⁶ | ok | ok |

Values for years 2–10 (xax0 1851–1859, ACX0 1951–1959).

---

## 4. Runs without the water heat terms

Without `qemp_oce`, `hflx_*_cea` (standard output), `qemp`, `cal_latent`, `runoff_heat`, `snow_ow`,
`evap_rain_ow`, `recv_ow`, `recv_ice`, `oasis_res`, `nemo_added`, `water_cycle` and `oce_res` are not available.
The diagrams then show the combined residuals, marked `*`: `interface_imb` in the OASIS box and `oce_imb` in
the heat-content box, with `qt_ow` and `qt_ai` (which include NEMO's additions) as the inputs to the ice and the
ocean. `qemp_ice` alone (standard SI³ output) is not used: it is not enough for the decomposition.
`atm_imb` and `end_to_end` need only the standard output plus `qt_atm_oi` and `qt_oce_ai`.

## 5. Caveats

- **Annual means weight all months equally** (`check_run._annual`: `groupby('time_counter.year').mean()`), so
  February counts as much as January. An independent recomputation from the raw output (a separate script, no code
  from `check_run.py` or `energy_budget.py`) gives exactly the same numbers with equal weights (AC01 1951–1959:
  `end_to_end` +0.0000; xc09 1851–1859: −0.0038) and, with weights proportional to the month length,
  `F_oifs`, `qt_atm_oi` and `qt_oce_ai` lower by ~0.05–0.06 W m⁻² and `ohc_trend` unchanged, so
  `end_to_end` = **+0.057 (AC01) and +0.056 (xc09)**. The closure is therefore 0 to within ~0.06 W m⁻², not exactly 0.
- **Sampling:** the yearly `end_to_end` varies by ±0.3 W m⁻² (−0.36 to +0.26 in AC01): the OHC tendency comes from
  consecutive annual means (mid-year to mid-year), the fluxes from calendar years. Over a window the differences
  telescope, but a 9-year mean is only good to a few 0.01 W m⁻².
- `end_to_end` uses only standard output (no water heat terms): runs with and without them give the same value
  (AC01 = ACX0, the same simulation), and the machinery does not force it to 0 (aI09, TL255–eORCA1: −0.40;
  AA05/AA06, PALEORCA2 OIFS 3600 / NEMO 3600 s: −0.07 to −0.12).

- All terms are averaged over the same years: `budget_terms` keeps only the years that every source (OIFS means,
  NEMO and SI³ means, water heat terms) has. The first version did not, and the water heat cache lagging one year
  behind broke the identities by up to 0.05 W m⁻²; the closure checks caught it.

- Annual means: `ohc_trend` is the difference of consecutive annual means (mid-year to mid-year); the fluxes are
  calendar-year means. The half-year offset cancels over a window of years.
- `snow_melt` comes from OIFS (`prsn`, OIFS ocean points), `qemp_ice` and `snow_ow` from NEMO: the sensible heat
  of the snow and the remapping make them differ by a few 0.01 W m⁻².
- `F_geo` uses a bilinear interpolation of the 1° map; NEMO uses its own weights file
  (`weights_Goutorbe1_2_<grid>_bilinear.nc`). The difference is expected to be below 0.001 W m⁻².
