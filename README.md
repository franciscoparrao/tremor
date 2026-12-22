# tremor

Campos de movimiento del suelo y mapas de sacudida (ShakeMap) en Rust.
Prioridad #2 de la sub-familia sísmica. **Dueño del kernel de GMPEs**
(`tremor-core::gmpe`) que reusan `asperity` (PSHA) y `fragility` (riesgo).

## Estado

Motor V1 funcional y validado contra USGS ShakeMap.

Implementado y testeado:
- **GMPEs publicadas** sobre el trait `Gmpe`, con paridad numérica 1e-8
  contra OpenQuake hazardlib (`tests/gmpe_parity.rs`):
  - `Bssa14` — Boore, Stewart, Seyhan & Atkinson 2014 (NGA-West2, Rjb).
  - `Ask14` — Abrahamson, Silva & Kamai 2014 (NGA-West2, Rrup), con
    hanging-wall completo vía `predict_geo`/ruptura finita. (No existe
    término de réplicas en este modelo — ver bitácora 2026-07-16.)
  - `Montalva17` — Montalva, Bastías & Rodríguez-Marek 2017, subducción
    Chile (interfase Rrup / intraslab Rhypo, forma BC Hydro). Sin PGV.
  - IMs: PGA, PGV, SA(0.3/1.0/3.0 s); predicción con φ/τ separados.
- **GMICE Worden et al. 2012** completo (PGA y PGV, tres tramos + términos
  opcionales de distancia/magnitud), coeficientes oficiales de USGS ShakeMap.
- **Distancias**: epicentral/hipocentral y ruptura finita (`Rupture`:
  plano strike/dip/L/W → Rjb, Rrup, Rx, Ry0).
- **Condicionamiento a estaciones** (`shakemap::condition_to_stations`):
  bias de evento (τ/φ) + kriging simple de residuos intra-evento con
  correlación Jayaram-Baker 2009, reusando `geostat-rs` (path-dep). Propaga
  la reducción de incertidumbre: `SiteResult::ln_sigma_pga/pgv` combina la
  varianza posterior del bias (τ²_post) con la varianza de kriging por
  sitio — siempre ≤ sigma del modelo sin condicionar, expuesta en el CLI
  (columna `σlnPGA` / `sigma_ln_pga,sigma_ln_pgv` en `--csv`) para consumo
  aguas abajo (p. ej. `fragility`).
- **Vs30 desde DEM** (`tremor vs30`): pendiente Horn vía `surtgis`
  (path-dep) + tabla Wald & Allen 2007 (activo/estable) con interpolación.
- **SA en el CLI** (`tremor field --sa 0.3,1.0,3.0`): columnas SA(T) en g,
  mediana pura — el GMICE no define MMI ni el condicionamiento observa SA en V1.
- **Hanging-wall de ASK14** (`Gmpe::predict_geo`, ecs. 10-15): activo
  automáticamente cuando se usa `--rupture` (plano con manteo/ancho reales);
  el pipeline genérico sin ruptura finita sigue sin hanging-wall (Rx=-1),
  preservando el comportamiento de fuente puntual documentado en V1.

`GenericAttenuation` queda solo para tests estructurales (placeholder).

## Validación

`validation/shakemap_parity.py --event <preset>` compara contra el ShakeMap
Atlas del USGS (resuelve grid/estaciones/ruptura vía ComCat y deriva el plano
del producto oficial). Los tres eventos chilenos del scope, ~800 puntos c/u:

| Evento | Mediano vs grid USGS | Condicionado vs grid | Mediano vs estaciones obs. | MMI MAE |
|---|---|---|---|---|
| Illapel 2015 M8.3 (30 est.) | factor 1.79 | **1.07** | 0.58 | 0.29 |
| Iquique 2014 M8.2 (23 est.) | factor 1.74 | 1.71 | **0.98** | 0.27 |
| Maule 2010 M8.8 (sin est.*) | factor 1.87 | — | — | 0.37 |

\* El Atlas flageó las 35 estaciones de Maule (orientación desconocida) y
condicionó con datos macrosísmicos; se reporta solo el campo mediano.

Lectura: el grid del Atlas usa una GMPE global y ya está condicionado. En
Illapel las observaciones quedan bajo la mediana de Montalva y el
condicionamiento de tremor absorbe el offset (1.79 → 1.07). En Iquique la
mediana Chile-calibrada de tremor ya calza con las observaciones reales
(factor 0.98); la diferencia restante con el grid es inter-GMPE lejos de las
estaciones.

## Uso

```sh
# Campo de sacudida (mediano o condicionado)
cargo run -p tremor-cli -- field <lon> <lat> <depth_km> <mag> sites.csv \
    [--gmpe bssa14|ask14|montalva-inter|montalva-slab] \
    [--rupture strike,dip,largo_km,ancho_km] \
    [--stations stations.csv] [--sa 0.3,1.0,3.0] [--csv] [--clustered-vs30]

# Vs30 desde un DEM GeoTIFF (proxy topográfico Wald-Allen)
cargo run -p tremor-cli -- vs30 dem.tif vs30.tif [--stable] [--epsg 4326]

cargo test
```

`sites.csv`: `lon,lat,vs30`. `stations.csv`: `lon,lat,vs30,pga_g[,pgv_cms]`.

## Referencias de implementación

Coeficientes transcritos de los suplementos oficiales vía OpenQuake hazardlib
(gsim/boore_2014, abrahamson_2014, abrahamson_2015, montalva_2017) y USGS
esi-shakelib (gmice/wgrw12). Valores de referencia de los tests generados con
`validation/reference/gmpe_reference.py`.

## Licencia

El código se distribuye bajo MIT o Apache-2.0, a elección de quien lo use (`LICENSE-MIT`, `LICENSE-APACHE`).

### Datos de terceros

- `validation/data/*/grid.xml` y coeficientes de ShakeMap: U.S. Geological Survey (dominio público).

## Citación

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25545542.svg)](https://doi.org/10.5281/zenodo.25545542)

Parra, F. (2026). tremor: ground-motion fields and shaking maps in Rust (v0.1.0). Zenodo. https://doi.org/10.5281/zenodo.25545542

GitHub muestra la cita en formato APA y BibTeX desde `CITATION.cff` («Cite this repository»).
