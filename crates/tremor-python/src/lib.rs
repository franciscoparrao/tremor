//! Python bindings for tremor-core (PyO3 + numpy).
//!
//! Expone el pipeline completo del CLI (`tremor field`) como una función
//! ([`field`]), más el GMICE de Worden et al. 2012 en ambas direcciones
//! (`*_to_mmi`/`mmi_to_*`) y el proxy Vs30-desde-pendiente (Wald & Allen
//! 2007) para uso directo desde Python (p. ej. sobre un array ya leído con
//! rasterio/rioxarray — este binding no hace I/O de ráster, igual que
//! `tremor-core`).
//!
//! Sitios y estaciones cruzan el límite como arrays numpy 2-D de columnas
//! fijas (el mismo layout que las CSV del CLI):
//! - `sites`: `(n, 3)` = `lon, lat, vs30`.
//! - `stations`: `(n, 6)` = `lon, lat, vs30, pga_g, pgv_cms, mmi`; `NaN` en
//!   `pga_g`/`pgv_cms`/`mmi` significa "sin observación" (una fila
//!   macrosísmica pura, sin acelerógrafo, deja `pga_g`/`pgv_cms` en NaN).
//!
//! `field()` devuelve un dict de arrays numpy 1-D (`pga_g`, `pgv_cms`, `mmi`,
//! `sigma_ln_pga`, `sigma_ln_pgv`, más `sa_{T}_g` por cada período pedido);
//! `pgv_cms`/`sigma_ln_pgv` son NaN cuando la GMPE no define PGV (Montalva
//! 2017).

use numpy::{AllowTypeChange, IntoPyArray, PyArray1, PyArrayLike1, PyArrayLike2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;

use tremor_core::distance::Rupture;
use tremor_core::gmpe::ask14::Ask14;
use tremor_core::gmpe::bssa14::Bssa14;
use tremor_core::gmpe::montalva17::Montalva17;
use tremor_core::gmpe::{Gmpe, Im, SaPeriod};
use tremor_core::intensity;
use tremor_core::shakemap::{self, ConditioningConfig, DistanceMetric, Source, Station};
use tremor_core::site::{vs30_from_slope as core_vs30_from_slope, TectonicRegime};
use tremor_core::{Event, Site};

fn err(e: impl std::fmt::Display) -> PyErr {
    PyValueError::new_err(e.to_string())
}

fn nan_to_none(v: f64) -> Option<f64> {
    if v.is_nan() {
        None
    } else {
        Some(v)
    }
}

fn parse_sites(arr: &numpy::ndarray::ArrayView2<'_, f64>) -> PyResult<Vec<Site>> {
    if arr.shape()[1] != 3 {
        return Err(err(format!(
            "sites debe tener 3 columnas (lon,lat,vs30), tiene {}",
            arr.shape()[1]
        )));
    }
    Ok(arr.rows().into_iter().map(|r| Site::new(r[0], r[1], r[2])).collect())
}

fn parse_stations(arr: &numpy::ndarray::ArrayView2<'_, f64>) -> PyResult<Vec<Station>> {
    if arr.shape()[1] != 6 {
        return Err(err(format!(
            "stations debe tener 6 columnas (lon,lat,vs30,pga_g,pgv_cms,mmi), tiene {}",
            arr.shape()[1]
        )));
    }
    Ok(arr
        .rows()
        .into_iter()
        .map(|r| Station {
            site: Site::new(r[0], r[1], r[2]),
            pga_g: nan_to_none(r[3]),
            pgv_cms: nan_to_none(r[4]),
            mmi: nan_to_none(r[5]),
        })
        .collect())
}

fn parse_sa_periods(periods: &[f64]) -> PyResult<Vec<SaPeriod>> {
    periods
        .iter()
        .map(|&t| match t {
            t if (t - 0.3).abs() < 1e-9 => Ok(SaPeriod::T0_3),
            t if (t - 1.0).abs() < 1e-9 => Ok(SaPeriod::T1_0),
            t if (t - 3.0).abs() < 1e-9 => Ok(SaPeriod::T3_0),
            other => Err(err(format!("período SA no soportado: {other} (usar 0.3, 1.0 o 3.0)"))),
        })
        .collect()
}

/// `(campo por sitio, campos SA por período pedido, avisos de SA omitida)`.
type ComputeResult = (Vec<shakemap::SiteResult>, Vec<(SaPeriod, Vec<f64>)>, Vec<String>);

/// Campo mediano (+ condicionado si hay estaciones) para una GMPE concreta —
/// monomorfizado por variante en `field()`, igual que `run_field` en el CLI.
#[allow(clippy::too_many_arguments)]
fn compute<G: Gmpe>(
    gmpe: &G,
    metric: DistanceMetric,
    event: &Event,
    source: Source<'_>,
    sites: &[Site],
    stations: &[Station],
    sa_periods: &[SaPeriod],
    clustered_vs30: bool,
) -> ComputeResult {
    let mut field = shakemap::median_field_from(gmpe, event, source, metric, sites);
    if !stations.is_empty() {
        shakemap::condition_to_stations(
            gmpe,
            event,
            source,
            metric,
            sites,
            &mut field,
            stations,
            ConditioningConfig { clustered_vs30 },
        );
    }
    let mut warnings = Vec::new();
    let mut sa_fields = Vec::new();
    for &period in sa_periods {
        let im = Im::Sa(period);
        if !gmpe.supports(im) {
            warnings.push(format!("{} no define SA({:.1}s), se omite", gmpe.name(), period.seconds()));
            continue;
        }
        sa_fields.push((period, shakemap::im_median_field(gmpe, event, source, metric, im, sites)));
    }
    (field, sa_fields, warnings)
}

/// Campo de movimiento del suelo para un evento sobre una malla de sitios,
/// opcionalmente condicionado a estaciones observadas (instrumentales y/o
/// macrosísmicas) — el equivalente en librería de `tremor field`.
///
/// `gmpe`: `"bssa14"` | `"ask14"` | `"montalva-inter"` | `"montalva-slab"`.
/// `rupture`: `(strike_deg, dip_deg, length_km, width_km)`, plano centrado en
/// el hipocentro; con ASK14 activa el hanging-wall automáticamente. `None` =
/// fuente puntual. `sa_periods`: subconjunto de `[0.3, 1.0, 3.0]` (segundos);
/// se omite con aviso el período que la GMPE elegida no defina.
///
/// Devuelve un dict de arrays numpy float64 (ver el doc del módulo).
#[pyfunction]
#[pyo3(signature = (
    lon, lat, depth_km, mag,
    sites,
    gmpe="bssa14",
    rupture=None,
    stations=None,
    sa_periods=None,
    clustered_vs30=false,
))]
#[allow(clippy::too_many_arguments)]
fn field<'py>(
    py: Python<'py>,
    lon: f64,
    lat: f64,
    depth_km: f64,
    mag: f64,
    sites: PyArrayLike2<'_, f64, AllowTypeChange>,
    gmpe: &str,
    rupture: Option<(f64, f64, f64, f64)>,
    stations: Option<PyArrayLike2<'_, f64, AllowTypeChange>>,
    sa_periods: Option<Vec<f64>>,
    clustered_vs30: bool,
) -> PyResult<Bound<'py, PyDict>> {
    let event = Event::new(lon, lat, depth_km, mag);
    let sites_vec = parse_sites(&sites.as_array())?;
    if sites_vec.is_empty() {
        return Err(err("sites está vacío"));
    }
    let stations_vec = match &stations {
        Some(s) => parse_stations(&s.as_array())?,
        None => Vec::new(),
    };
    let sa_periods_vec = match sa_periods {
        Some(p) => parse_sa_periods(&p)?,
        None => Vec::new(),
    };
    let gmpe = gmpe.to_string();

    let rupture_obj =
        rupture.map(|(strike, dip, length, width)| Rupture::from_hypocenter(&event, strike, dip, length, width));

    // A partir de aquí todo lo capturado es propio (sin referencias a memoria
    // de Python) — se puede soltar el GIL mientras corre el cómputo.
    let (site_field, sa_fields, warnings) = py.allow_threads(|| {
        let source = match &rupture_obj {
            Some(r) => Source::Finite(r),
            None => Source::Point,
        };
        match gmpe.as_str() {
            "bssa14" => Ok(compute(
                &Bssa14::default(), DistanceMetric::Rjb, &event, source, &sites_vec, &stations_vec,
                &sa_periods_vec, clustered_vs30,
            )),
            "ask14" => {
                // Con ruptura finita se activa el hanging-wall (dip/width
                // reales); sin ella, Ztor ≈ profundidad hipocentral y
                // dip=90° lo anula — igual criterio que el CLI.
                let g = match &rupture_obj {
                    Some(r) => Ask14 { ztor_km: r.ztor_km, dip_deg: r.dip_deg, width_km: r.width_km, ..Ask14::default() },
                    None => Ask14 { ztor_km: event.depth.min(20.0), ..Ask14::default() },
                };
                Ok(compute(
                    &g, DistanceMetric::Rrup, &event, source, &sites_vec, &stations_vec,
                    &sa_periods_vec, clustered_vs30,
                ))
            }
            "montalva-inter" => Ok(compute(
                &Montalva17::interface(), DistanceMetric::Rrup, &event, source, &sites_vec, &stations_vec,
                &sa_periods_vec, clustered_vs30,
            )),
            "montalva-slab" => Ok(compute(
                &Montalva17::intraslab(event.depth), DistanceMetric::Rhypo, &event, source, &sites_vec,
                &stations_vec, &sa_periods_vec, clustered_vs30,
            )),
            other => Err(format!(
                "GMPE desconocida: {other} (usar bssa14|ask14|montalva-inter|montalva-slab)"
            )),
        }
    })
    .map_err(err)?;

    for w in &warnings {
        eprintln!("aviso: {w}");
    }

    let pga_g: Vec<f64> = site_field.iter().map(|r| r.pga_g).collect();
    let pgv_cms: Vec<f64> = site_field.iter().map(|r| r.pgv_cms.unwrap_or(f64::NAN)).collect();
    let mmi: Vec<f64> = site_field.iter().map(|r| r.mmi).collect();
    let sigma_ln_pga: Vec<f64> = site_field.iter().map(|r| r.ln_sigma_pga).collect();
    let sigma_ln_pgv: Vec<f64> = site_field.iter().map(|r| r.ln_sigma_pgv.unwrap_or(f64::NAN)).collect();

    let d = PyDict::new(py);
    d.set_item("pga_g", pga_g.into_pyarray(py))?;
    d.set_item("pgv_cms", pgv_cms.into_pyarray(py))?;
    d.set_item("mmi", mmi.into_pyarray(py))?;
    d.set_item("sigma_ln_pga", sigma_ln_pga.into_pyarray(py))?;
    d.set_item("sigma_ln_pgv", sigma_ln_pgv.into_pyarray(py))?;
    for (period, vals) in &sa_fields {
        d.set_item(format!("sa_{:.1}_g", period.seconds()), vals.clone().into_pyarray(py))?;
    }
    Ok(d)
}

fn require_same_len(a: usize, b: usize, what: &str) -> PyResult<()> {
    if a != b {
        return Err(err(format!("{what}: largos distintos ({a} vs {b})")));
    }
    Ok(())
}

/// PGA (g) → MMI, GMICE de Worden et al. 2012, sin términos de distancia/magnitud.
#[pyfunction]
fn pga_to_mmi<'py>(py: Python<'py>, pga_g: PyArrayLike1<'_, f64, AllowTypeChange>) -> Bound<'py, PyArray1<f64>> {
    let out: Vec<f64> = pga_g.as_array().iter().map(|&v| intensity::pga_to_mmi(v)).collect();
    out.into_pyarray(py)
}

/// PGA (g) → MMI con términos de distancia (km a la ruptura) y magnitud.
#[pyfunction]
fn pga_to_mmi_with_context<'py>(
    py: Python<'py>,
    pga_g: PyArrayLike1<'_, f64, AllowTypeChange>,
    dist_km: PyArrayLike1<'_, f64, AllowTypeChange>,
    mag: f64,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let pga_g = pga_g.as_array();
    let dist_km = dist_km.as_array();
    require_same_len(pga_g.len(), dist_km.len(), "pga_g/dist_km")?;
    let out: Vec<f64> = pga_g
        .iter()
        .zip(dist_km.iter())
        .map(|(&v, &d)| intensity::pga_to_mmi_with_context(v, d, mag))
        .collect();
    Ok(out.into_pyarray(py))
}

/// PGV (cm/s) → MMI, GMICE de Worden et al. 2012, sin términos de distancia/magnitud.
#[pyfunction]
fn pgv_to_mmi<'py>(py: Python<'py>, pgv_cms: PyArrayLike1<'_, f64, AllowTypeChange>) -> Bound<'py, PyArray1<f64>> {
    let out: Vec<f64> = pgv_cms.as_array().iter().map(|&v| intensity::pgv_to_mmi(v)).collect();
    out.into_pyarray(py)
}

/// PGV (cm/s) → MMI con términos de distancia (km) y magnitud.
#[pyfunction]
fn pgv_to_mmi_with_context<'py>(
    py: Python<'py>,
    pgv_cms: PyArrayLike1<'_, f64, AllowTypeChange>,
    dist_km: PyArrayLike1<'_, f64, AllowTypeChange>,
    mag: f64,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let pgv_cms = pgv_cms.as_array();
    let dist_km = dist_km.as_array();
    require_same_len(pgv_cms.len(), dist_km.len(), "pgv_cms/dist_km")?;
    let out: Vec<f64> = pgv_cms
        .iter()
        .zip(dist_km.iter())
        .map(|(&v, &d)| intensity::pgv_to_mmi_with_context(v, d, mag))
        .collect();
    Ok(out.into_pyarray(py))
}

/// MMI → PGA (g), inversa oficial WGRW12 (`getGMfromMI`), sin distancia/magnitud.
#[pyfunction]
fn mmi_to_pga<'py>(py: Python<'py>, mmi: PyArrayLike1<'_, f64, AllowTypeChange>) -> Bound<'py, PyArray1<f64>> {
    let out: Vec<f64> = mmi.as_array().iter().map(|&v| intensity::mmi_to_pga(v)).collect();
    out.into_pyarray(py)
}

/// MMI → PGA (g) con términos de distancia (km) y magnitud — la forma que usa
/// ShakeMap por defecto al condicionar con reportes macrosísmicos.
#[pyfunction]
fn mmi_to_pga_with_context<'py>(
    py: Python<'py>,
    mmi: PyArrayLike1<'_, f64, AllowTypeChange>,
    dist_km: PyArrayLike1<'_, f64, AllowTypeChange>,
    mag: f64,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let mmi = mmi.as_array();
    let dist_km = dist_km.as_array();
    require_same_len(mmi.len(), dist_km.len(), "mmi/dist_km")?;
    let out: Vec<f64> = mmi
        .iter()
        .zip(dist_km.iter())
        .map(|(&v, &d)| intensity::mmi_to_pga_with_context(v, d, mag))
        .collect();
    Ok(out.into_pyarray(py))
}

/// MMI → PGV (cm/s), inversa oficial WGRW12, sin distancia/magnitud.
#[pyfunction]
fn mmi_to_pgv<'py>(py: Python<'py>, mmi: PyArrayLike1<'_, f64, AllowTypeChange>) -> Bound<'py, PyArray1<f64>> {
    let out: Vec<f64> = mmi.as_array().iter().map(|&v| intensity::mmi_to_pgv(v)).collect();
    out.into_pyarray(py)
}

/// MMI → PGV (cm/s) con términos de distancia (km) y magnitud.
#[pyfunction]
fn mmi_to_pgv_with_context<'py>(
    py: Python<'py>,
    mmi: PyArrayLike1<'_, f64, AllowTypeChange>,
    dist_km: PyArrayLike1<'_, f64, AllowTypeChange>,
    mag: f64,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let mmi = mmi.as_array();
    let dist_km = dist_km.as_array();
    require_same_len(mmi.len(), dist_km.len(), "mmi/dist_km")?;
    let out: Vec<f64> = mmi
        .iter()
        .zip(dist_km.iter())
        .map(|(&v, &d)| intensity::mmi_to_pgv_with_context(v, d, mag))
        .collect();
    Ok(out.into_pyarray(py))
}

/// Proxy topográfico de Vs30 (Wald & Allen 2007): pendiente (m/m) → Vs30
/// (m/s). `regime`: `"active"` (default, p. ej. Chile) o `"stable"`. Sin I/O
/// de ráster — el llamador ya trae la pendiente como array (p. ej. leída con
/// rasterio/rioxarray); para DEM → pendiente → Vs30 en un solo paso usar
/// `tremor vs30` (CLI).
#[pyfunction]
#[pyo3(signature = (slope, regime="active"))]
fn vs30_from_slope<'py>(
    py: Python<'py>,
    slope: PyArrayLike1<'_, f64, AllowTypeChange>,
    regime: &str,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let regime = match regime {
        "active" => TectonicRegime::Active,
        "stable" => TectonicRegime::Stable,
        other => return Err(err(format!("regime debe ser 'active' o 'stable', no {other:?}"))),
    };
    let out: Vec<f64> = slope.as_array().iter().map(|&s| core_vs30_from_slope(s, regime)).collect();
    Ok(out.into_pyarray(py))
}

/// Campos de movimiento del suelo (ShakeMap) — GMPEs Chile/NGA-West2,
/// GMICE Worden 2012 (directo e inverso) y condicionamiento a estaciones.
#[pymodule]
fn tremor(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(field, m)?)?;
    m.add_function(wrap_pyfunction!(pga_to_mmi, m)?)?;
    m.add_function(wrap_pyfunction!(pga_to_mmi_with_context, m)?)?;
    m.add_function(wrap_pyfunction!(pgv_to_mmi, m)?)?;
    m.add_function(wrap_pyfunction!(pgv_to_mmi_with_context, m)?)?;
    m.add_function(wrap_pyfunction!(mmi_to_pga, m)?)?;
    m.add_function(wrap_pyfunction!(mmi_to_pga_with_context, m)?)?;
    m.add_function(wrap_pyfunction!(mmi_to_pgv, m)?)?;
    m.add_function(wrap_pyfunction!(mmi_to_pgv_with_context, m)?)?;
    m.add_function(wrap_pyfunction!(vs30_from_slope, m)?)?;
    m.add("SIGMA_LN_PGA_FROM_MMI", intensity::SIGMA_LN_PGA_FROM_MMI)?;
    m.add("SIGMA_LN_PGV_FROM_MMI", intensity::SIGMA_LN_PGV_FROM_MMI)?;
    m.add("SIGMA_MMI_FROM_PGA", intensity::SIGMA_MMI_FROM_PGA)?;
    m.add("SIGMA_MMI_FROM_PGV", intensity::SIGMA_MMI_FROM_PGV)?;
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    Ok(())
}
