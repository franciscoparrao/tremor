# tremor — Movimiento del suelo y mapas de sacudida (ShakeMap)

> **Estado:** SCAFFOLD / DISEÑO (semana 0, creado 2026-07-11). Carpeta + este CLAUDE.md; sin código aún.
> Sub-familia sísmica (4 motores): `omori`, `tremor`, `asperity`, `fragility`. Prioridad de construcción: **#2 de 4** (por sinergia — ver al final).
> Familia de motores Rust del autor: SurtGIS, Smelt, Forge, Nowcast, Hydroflux, Anvil, Cantus, Strandline, Criterium.
> Nombre provisional — verificar disponibilidad en crates.io antes de publicar.

## Qué es

Motor de campos de movimiento del suelo: dado un evento, calcula PGA/PGV/SA e intensidad en el espacio, con GMPEs + amplificación de sitio + correlación espacial + condicionamiento a estaciones. El 'USGS ShakeMap en Rust'.

## Motivación

Tras un sismo, el mapa de sacudida es el insumo de decisión inmediato (respuesta, seguros paramétricos, activación de protocolos). USGS ShakeMap es Python/Fortran pesado; un motor Rust liviano permite correrlo localmente y en segundos para escenarios y respuesta.

## Scope V1 (CONGELADO — resistir scope creep, como strandline)

1. **Librería de GMPEs** (Boore-Atkinson, Abrahamson-Silva-Kamai, Montalva subducción Chile) — ES EL KERNEL COMPARTIDO de la sub-familia.
2. Distancias fuente-sitio (Rjb, Rrup, Rx) desde geometría de ruptura.
3. Amplificación de sitio por Vs30 (proxy topográfico vía surtgis).
4. Campo espacial con correlación (modelos Jayaram-Baker) vía geostat-rs.
5. Condicionamiento/bias a estaciones observadas (ShakeMap-style).
6. Salida raster PGA/PGV/SA(T) + conversión a intensidad MMI (GMICE Worden).

**Fuera de V1:** Simulación de forma de onda física (broadband), efectos de directividad complejos (v2+).

## Reuso del ecosistema (no reinventar)

- `geostat-rs` — correlación e interpolación espacial del campo de movimiento.
- `surtgis` — Vs30 desde DEM (proxy topográfico Wald-Allen).
- `smelt` — opcional.

## Sinergia

Produce el campo de sacudida que `fragility` (riesgo) consume como escenario. Su **librería de GMPEs es reutilizada por `asperity` y `fragility`** vía path-dep.

## Validación numérica (objetivo)

Paridad contra: **USGS ShakeMap sobre eventos Chile reales (Illapel 2015, Maule 2010, Iquique 2014).**

## Software paper (objetivo)

Venue candidato: **Seismological Research Letters / Earthquake Spectra**

## Dependencias con los otros motores sísmicos

ES DUEÑO de la librería GMPE (`tremor::gmpe`). `asperity` y `fragility` dependen de ella vía path. Reusa geostat-rs + surtgis (motores maduros).

## Próximos pasos

1. Implementar el kernel GMPE (2-3 modelos corticales + 1 subducción Chile) + distancias.
2. Campo espacial con correlación vía geostat-rs + Vs30 vía surtgis.
3. Condicionar a estaciones; validar vs USGS ShakeMap en un evento Chile.

## Prioridad #2 — por qué

Reusa dos motores maduros (`geostat-rs`, `surtgis`) y establece el kernel GMPE que `asperity` y `fragility` necesitan. Producto útil e inmediato (mapas post-evento) con gold standard claro (USGS ShakeMap). Es el habilitador de la sub-familia.

## Convenciones

- Stack: `core` (sin I/O) + `cli` + PyO3 + (WASM si aplica), determinista, validado vs estándar de oro. Reuso de motores hermanos vía path-dep (patrón de `nowcast`).
- El desarrollo vive en este repo; este CLAUDE.md es el documento de diseño que lo guía.
- No cruzar contexto persistente con otros proyectos.

## Bitácora

- 2026-07-11: Scaffold creado. Alcance V1 congelado. Prioridad #2 asignada por sinergia con el ecosistema.
- 2026-07-12: V1 implementado y validado. GMPEs publicadas (BSSA14, ASK14, Montalva 2017 interfase+intraslab) con paridad 1e-8 vs OpenQuake hazardlib (`tests/gmpe_parity.rs`, referencia en `validation/reference/`). GMICE Worden 2012 completo (PGA+PGV, 3 tramos). Ruptura finita (Rjb/Rrup/Rx/Ry0). `condition_to_stations` real: bias de evento + kriging Jayaram-Baker vía `geostat-core` (path-dep activado). `tremor vs30`: DEM→pendiente (surtgis path-dep)→Vs30 Wald-Allen 2007. Validado vs USGS ShakeMap Atlas Illapel 2015: mediano factor 1.79 (inter-modelo), condicionado factor 1.07, MMI MAE 0.29 (`validation/illapel2015.py`). 42 tests.
- 2026-07-12 (cont.): Harness generalizado a `validation/shakemap_parity.py` (resuelve productos vía ComCat; presets illapel2015/maule2010/iquique2014; `illapel2015.py` queda como wrapper). Maule 2010: solo campo mediano (factor 1.87; el Atlas flageó sus 35 estaciones y condicionó con macrosísmica). Iquique 2014: mediano factor 1.74 vs grid pero **factor 0.98 vs observaciones de estación reales** — la mediana Chile-calibrada de Montalva calza con la realidad; el offset restante vs Atlas es inter-GMPE lejos de estaciones. Métrica "mediano vs observaciones" agregada al harness.
- 2026-07-12 (cont.): SA expuesto en el CLI. `shakemap::im_median_field` (nuevo, genérico sobre cualquier `Im`) calcula la mediana de SA sin pasar por MMI (Worden 2012 no la define desde SA). `tremor field --sa 0.3,1.0,3.0` agrega columnas SA(T) en g en tabla y CSV; solo mediana (sin conditioning de SA, fuera de scope V1). 37 tests.
- 2026-07-12 (cont.): Hanging-wall de ASK14 implementado (ecs. 10-15, tapers T1-T5 + coef. a13). Vía nuevo método default del trait `Gmpe::predict_geo(im, mag, r_km, vs30, rx, ry0)` (BSSA14/Montalva17 lo ignoran vía default; `predict()` de Ask14 sigue sin HW con rx=-1, preservando tests/comportamiento previo). `Source` en shakemap.rs expone `rx()`/`ry0()` (Point→-1/0, Finite→`Rupture::rx/ry0`); `median_field_from`, `im_median_field` y `condition_ln_im` ahora llaman `predict_geo`. CLI: con `--rupture` se pasan dip_deg/width_km reales a Ask14, activando HW automáticamente para sitios con rx>0. Bug encontrado y corregido: `sa_1180` (roca de referencia para el término no lineal de sitio) DEBE incluir también el hanging-wall — así lo hace `_get_sa_at_1180` en abrahamson_2014.py; si no, el sitio no-lineal queda mal calculado aunque el HW "directo" esté bien. Detectado por paridad exacta 1e-8 vs OpenQuake (3 escenarios nuevos en gmpe_reference.py: T3 rama baja, T3 anulado más allá de r2, T3 rama media + taper T5 por Ry0). 42 tests. Nota: ya NO es std-only (geostat-core/surtgis vía path-dep); sigue sin GDAL.
- 2026-07-16: Verificado en la fuente (abrahamson_2014.py de OpenQuake): **ASK14 no tiene término de réplicas**. `REQUIRES_RUPTURE_PARAMETERS` no incluye ningún flag de evento/clase; el coeficiente `a7` (0 en toda la tabla) es solo el término cuadrático de la rama `mag < M2`, ya cubierto en `basic_term`. La nota previa ("término de réplicas NO aplicado, evento clase 1") era una confusión mía — corregida en el código y el README. Pendiente eliminado.
- 2026-07-16 (cont.): Reducción de varianza del condicionamiento propagada. `SiteResult` gana `ln_sigma_pga: f64` y `ln_sigma_pgv: Option<f64>`. `median_field_from` los llena con `GmPrediction::sigma()` (φ,τ del modelo, sin condicionar). `condition_ln_im` ahora devuelve `ConditionedField { adjustment, ln_sigma }`: `ln_sigma[i] = sqrt(τ²_post + var_kriging(x_i))`, con `τ²_post = 1/(1/τ² + Σ 1/φᵢ²)` (varianza posterior del bias, global) y `var_kriging` la varianza de kriging simple por sitio (de `KrigingEstimate::variance`, ya calculada y antes descartada). Invariante probado: sigma condicionado ≤ sigma sin condicionar en TODO el campo, con mayor reducción cerca de estaciones. CLI: columna `σlnPGA` en tabla, `sigma_ln_pga,sigma_ln_pgv` en `--csv` (consumo aguas abajo por `fragility`). 42 tests.
- 2026-07-16 (cont.): Condicionamiento macrosísmico. `intensity.rs` gana la inversa oficial de WGRW12 (`getGMfromMI` de esi-shakelib/ShakeMap, `shakelib/gmice/wgrw12.py`, coeficientes verificados en la fuente vía fetch): `mmi_to_pga`/`mmi_to_pgv` (+ `_with_context` con distancia/magnitud). Los umbrales de la inversa (MMI=2.0 y `mmi_hi`=4.22 PGA/4.56 PGV) son DISTINTOS de los de la directa (log10-amplitud) — no es inversión algebraica, es su propia regresión (SPGM, tabla 4). `Station` gana campo `mmi: Option<f64>`; por IM, lectura instrumental directa tiene prioridad, si no existe se deriva de `mmi`. La derivada de MMI entra al mismo pipeline de `condition_ln_im` (bias de evento + kriging) pero con su propia incertidumbre (`SIGMA_LN_PGA_FROM_MMI`/`_PGV`, mayor que la instrumental): pesa menos en el bias (precisión 1/φ²) y, vía `geostat_core::Kriging::with_measurement_error` (nuevo — antes `Kriging::new`), se SUAVIZA en el kriging en vez de honrarse exacto (error de medición = exceso de φ² de la estación sobre el φ² promedio del campo, `max(0, φᵢ²−φ̄²)`). CLI: `--stations` acepta `lon,lat,vs30,pga_g,pgv_cms,mmi` con columnas opcionales (vacías = sin dato); fila macrosísmica pura = solo `mmi`. 59 tests (47 lib + 12 parity).
- 2026-07-16 (cont.): Bindings PyO3. Nuevo crate `crates/tremor-python` (pyo3 0.23 + numpy 0.23, `abi3-py39`, patrón exacto de `nowcast-python`/`geostat-python`), agregado a `members` pero excluido de `default-members` del workspace (el cdylib lo construye maturin, no el cargo gate — `cargo build/test/clippy` sin flags siguen sin necesitar Python de build). Expone `field(lon, lat, depth_km, mag, sites, gmpe=, rupture=, stations=, sa_periods=, clustered_vs30=)` — el equivalente en librería de `tremor field` — con `sites`/`stations` como arrays numpy 2-D de columnas fijas (mismo layout que las CSV del CLI: sites `(n,3)` lon/lat/vs30, stations `(n,6)` +pga_g/pgv_cms/mmi con NaN = sin observación) y devuelve un dict de arrays numpy 1-D. También expone el GMICE completo (`pga_to_mmi`/`pgv_to_mmi`/`mmi_to_pga`/`mmi_to_pgv` + `_with_context`) y `vs30_from_slope` (sin I/O de ráster — para eso sigue `tremor vs30` en el CLI). El cómputo corre monomorfizado por GMPE igual que `run_field` del CLI (sin `dyn Gmpe`), envuelto en `py.allow_threads` una vez que los arrays numpy ya se copiaron a `Vec` propios (nada de memoria de Python tocada sin GIL). Probado end-to-end con `maturin develop --release`: campo mediano, condicionamiento mixto instrumental+macrosísmico, ASK14+ruptura (hanging-wall), Montalva-slab (PGV→NaN), GMICE inverso vectorizado, validación de errores (GMPE desconocida, período SA no soportado, forma de `stations` inválida) — valores idénticos a los del CLI sobre el mismo caso. Sin tests unitarios en el crate (es una capa de traducción fina sobre `tremor-core`, ya cubierto por sus 59 tests); la cobertura de esta capa es el smoke-test manual de esta sesión.
- 2026-07-18: **fix de deriva de API con `surtgis` — `tremor-cli` no compilaba** (detectado al auditar el estado de los 4 motores sísmicos, no por un test propio: `tremor-core` y sus 66 tests estaban sanos, solo el binario CLI estaba roto; por eso `asperity`/`fragility`, que dependen del core, seguían funcionando sin avisar).
  - Causa: `surtgis::SlopeParams` pasó a ser `#[non_exhaustive]`, lo que prohíbe el literal de struct desde otro crate (`SlopeParams { units, z_factor }` en `vs30_cmd`). Fix: `SlopeParams::default()` + asignación de campos — el mismo patrón que ya usan `surtgis-gui` y `surtgis-python`, así que campos nuevos aguas arriba ya no vuelven a romper el build.
  - Revisado además el cambio de semántica que trajo esa versión de surtgis: los rásters con CRS geográfico ahora obtienen tamaño de celda métrico por fila automáticamente, y el `z_factor` dejó atrás las semánticas recíprocas pre-0.17 (el doc de surtgis advierte contra el viejo hack de `111320`). **No afecta a tremor**: nunca usó ese hack y su `--z-factor` por defecto es 1.0 — de hecho ahora el DEM geográfico queda mejor tratado que antes.
  - Verificado end-to-end (no solo compilando): `tremor vs30` sobre un DEM real EPSG:4326 de 637×570 → GeoTIFF válido con Vs30 en 180-760 m/s, exactamente los topes físicos de Wald-Allen para régimen activo. 66 tests en verde, clippy limpio (los warnings que quedan son de surtgis, no de tremor).
