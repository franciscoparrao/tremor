Restaura el contexto de tremor.

tremor es el #2 de la sub-familia sísmica y el dueño del kernel de GMPEs. El esqueleto compila y testea; ahora hay que volverlo real. Antes de escribir, lee `CLAUDE.md` (scope V1 congelado) y `crates/tremor-core/src/gmpe.rs`, y corre `cargo test` para partir de verde.

⚠ Los coeficientes actuales de la GMPE (`GenericAttenuation`) y del GMICE (`intensity::pga_to_mmi`) son PLACEHOLDER ilustrativos, no un modelo validado. No los uses para nada real hasta reemplazarlos.

Plan:

1. Implementa GMPEs publicadas sobre el trait `Gmpe` existente: BSSA14 (Boore-Stewart-Seyhan-Atkinson 2014), Abrahamson-Silva-Kamai 2014, y Montalva et al. 2017 (subducción Chile). Coeficientes desde las tablas oficiales. Deja `GenericAttenuation` solo para tests estructurales.
2. Verifica e implementa los coeficientes reales del GMICE (Worden et al. 2012) para PGA y PGV.
3. Implementa `shakemap::condition_to_stations` (hoy `todo!()`): correlación espacial (Jayaram-Baker) + bias a estaciones, activando el path-dep a `geostat-rs`. No reimplementes el kriging.
4. Amplificación de sitio Vs30 desde DEM reusando `surtgis`.
5. Valida el campo contra USGS ShakeMap en un evento chileno real (Illapel 2015 o Maule 2010) con un harness en `validation/`.

Estilo de la familia: core sin I/O, tests deterministas. Al terminar, actualiza la bitácora del `CLAUDE.md` y guarda el contexto. Nombre provisional — no toca aún crates.io.
