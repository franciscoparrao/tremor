//! Orquestación del campo de movimiento: mediana de la GMPE + amplificación
//! por Vs30 (dentro de cada GMPE) + condicionamiento a estaciones observadas
//! (bias de evento + kriging de residuos intra-evento con correlación espacial
//! de Jayaram & Baker 2009), estilo USGS ShakeMap.
//!
//! El kriging reusa el motor hermano `geostat-core` (path-dep): el modelo
//! Jayaram-Baker ρ(h) = exp(−3h/b) es exactamente su covarianza exponencial
//! con `range = b/3`.
//!
//! Las estaciones (ver [`Station`]) pueden ser instrumentales (PGA/PGV) y/o
//! macrosísmicas (MMI reportada — DYFI/SSN Chile). Una observación de MMI se
//! convierte a PGA/PGV pseudo-observado vía la inversa oficial de Worden et
//! al. 2012 (`intensity::mmi_to_pga_with_context`/`mmi_to_pgv_with_context`),
//! con su propia incertidumbre (mayor que la instrumental); el kriging usa
//! `geostat-core::Kriging::with_measurement_error` para que esa incertidumbre
//! extra suavice el campo cerca de estaciones "sentidas" en vez de forzar una
//! interpolación exacta como con datos instrumentales.

use geostat_core::{
    Kriging, KrigingConfig, KrigingMethod, ModelKind, PointSet, Structure, VariogramModel,
};

use crate::distance::{self, Rupture};
use crate::event::Event;
use crate::gmpe::{Gmpe, Im};
use crate::intensity;
use crate::site::Site;

/// Métrica de distancia primaria que consume cada GMPE.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DistanceMetric {
    /// Joyner-Boore (proyección superficial). BSSA14.
    Rjb,
    /// Mínima a la ruptura. ASK14, Montalva interfase.
    Rrup,
    /// Hipocentral. Montalva intraslab.
    Rhypo,
}

/// Fuente sísmica efectiva: puntual (solo hipocentro) o con plano de ruptura.
#[derive(Debug, Clone, Copy)]
pub enum Source<'a> {
    Point,
    Finite(&'a Rupture),
}

impl Source<'_> {
    /// Distancia fuente-sitio según la métrica pedida (km).
    pub fn distance(&self, metric: DistanceMetric, e: &Event, s: &Site) -> f64 {
        match (self, metric) {
            (Source::Point, DistanceMetric::Rjb) => distance::rjb_point(e, s),
            (Source::Point, DistanceMetric::Rrup) | (Source::Point, DistanceMetric::Rhypo) => {
                distance::rrup_point(e, s)
            }
            (Source::Finite(r), DistanceMetric::Rjb) => r.rjb(s),
            (Source::Finite(r), DistanceMetric::Rrup) => r.rrup(s),
            (Source::Finite(_), DistanceMetric::Rhypo) => distance::hypocentral_km(e, s),
        }
    }

    /// Rx (distancia horizontal con signo a la traza superior, positiva
    /// hacia el bloque colgante), para el hanging-wall de ASK14. Sin plano
    /// de ruptura, `-1.0` (equivalente a bloque yacente: sin hanging-wall).
    pub fn rx(&self, s: &Site) -> f64 {
        match self {
            Source::Point => -1.0,
            Source::Finite(r) => r.rx(s),
        }
    }

    /// Ry0 (distancia a lo largo del rumbo más allá de los extremos del
    /// plano). Sin plano de ruptura, `0.0`.
    pub fn ry0(&self, s: &Site) -> f64 {
        match self {
            Source::Point => 0.0,
            Source::Finite(r) => r.ry0(s),
        }
    }
}

/// Resultado por sitio: PGA (g), PGV (cm/s, si la GMPE lo define) y MMI.
///
/// `ln_sigma_pga`/`ln_sigma_pgv` son la desviación estándar total en ln en
/// ese sitio: `sigma()` de la GMPE (φ,τ combinados) en el campo mediano, o la
/// incertidumbre posterior tras condicionar a estaciones (ver
/// [`condition_to_stations`]) — menor cerca de estaciones y en general menor
/// en todo el campo, nunca mayor que la del modelo sin condicionar.
#[derive(Debug, Clone, Copy)]
pub struct SiteResult {
    pub pga_g: f64,
    pub pgv_cms: Option<f64>,
    pub mmi: f64,
    pub ln_sigma_pga: f64,
    pub ln_sigma_pgv: Option<f64>,
}

/// Observación de una estación: acelerográfica (`pga_g`/`pgv_cms`) y/o
/// macrosísmica (`mmi`, p. ej. reportes "sentido" tipo DYFI/SSN Chile).
///
/// Por IM, si la estación tiene lectura instrumental directa se usa esa; si
/// no, pero tiene `mmi`, se deriva vía la inversa oficial WGRW12
/// (`intensity::mmi_to_pga_with_context`/`mmi_to_pgv_with_context`) con su
/// propia incertidumbre — mayor que la instrumental (WGRW12 tabla 4), así
/// que una estación "sentida" pesa menos en el bias de evento y se krigea
/// con suavizado (no interpolación exacta) en vez de honrarse al 100%.
#[derive(Debug, Clone, Copy)]
pub struct Station {
    pub site: Site,
    pub pga_g: Option<f64>,
    pub pgv_cms: Option<f64>,
    pub mmi: Option<f64>,
}

/// Rango de correlación `b` (km) de Jayaram & Baker (2009), ec. 17:
/// ρ(h) = exp(−3h/b). `period_s` = 0 para PGA. `clustered_vs30` = true si el
/// Vs30 del área muestra agrupamiento espacial (caso 2 del paper).
pub fn jayaram_baker_range_km(period_s: f64, clustered_vs30: bool) -> f64 {
    if period_s < 1.0 {
        if clustered_vs30 {
            40.7 - 15.0 * period_s
        } else {
            8.5 + 17.2 * period_s
        }
    } else {
        22.0 + 3.7 * period_s
    }
}

/// Período efectivo para el modelo de correlación de cada IM. PGV no está en
/// Jayaram-Baker 2009; se usa T = 1 s (práctica común, p. ej. ShakeMap).
fn correlation_period(im: Im) -> f64 {
    match im {
        Im::Pga => 0.0,
        Im::Pgv => 1.0,
        Im::Sa(p) => p.seconds(),
    }
}

/// Configuración del condicionamiento.
#[derive(Debug, Clone, Copy, Default)]
pub struct ConditioningConfig {
    /// Caso 2 de Jayaram-Baker (Vs30 agrupado espacialmente).
    pub clustered_vs30: bool,
}

/// Campo mediano de fuente puntual: distancia → GMPE → PGA/PGV → MMI.
pub fn median_field<G: Gmpe>(gmpe: &G, event: &Event, sites: &[Site]) -> Vec<SiteResult> {
    median_field_from(gmpe, event, Source::Point, DistanceMetric::Rjb, sites)
}

/// Campo mediano con fuente y métrica de distancia explícitas.
///
/// `metric` debe ser la métrica primaria de la GMPE usada (Rjb para BSSA14,
/// Rrup para ASK14/Montalva interfase, Rhypo para Montalva intraslab).
pub fn median_field_from<G: Gmpe>(
    gmpe: &G,
    event: &Event,
    source: Source<'_>,
    metric: DistanceMetric,
    sites: &[Site],
) -> Vec<SiteResult> {
    sites
        .iter()
        .map(|s| {
            let r = source.distance(metric, event, s);
            let (rx, ry0) = (source.rx(s), source.ry0(s));
            let pga_pred = gmpe.predict_geo(Im::Pga, event.mag, r, s.vs30, rx, ry0);
            let pgv_pred = gmpe
                .supports(Im::Pgv)
                .then(|| gmpe.predict_geo(Im::Pgv, event.mag, r, s.vs30, rx, ry0));
            let pga = pga_pred.median();
            let pgv = pgv_pred.as_ref().map(|p| p.median());
            SiteResult {
                pga_g: pga,
                pgv_cms: pgv,
                mmi: intensity::mmi_from_pga_pgv(Some(pga), pgv),
                ln_sigma_pga: pga_pred.sigma(),
                ln_sigma_pgv: pgv_pred.map(|p| p.sigma()),
            }
        })
        .collect()
}

/// Campo mediano de un IM arbitrario (sin MMI asociada): la vía genérica para
/// SA, que el GMICE de Worden et al. 2012 no define (solo cubre PGA y PGV).
///
/// # Panics
/// Si la GMPE no define `im` (ver [`Gmpe::supports`]).
pub fn im_median_field<G: Gmpe>(
    gmpe: &G,
    event: &Event,
    source: Source<'_>,
    metric: DistanceMetric,
    im: Im,
    sites: &[Site],
) -> Vec<f64> {
    assert!(gmpe.supports(im), "{} no define {:?}", gmpe.name(), im);
    sites
        .iter()
        .map(|s| {
            let r = source.distance(metric, event, s);
            gmpe.predict_geo(im, event.mag, r, s.vs30, source.rx(s), source.ry0(s)).median()
        })
        .collect()
}

/// Condiciona el campo a estaciones observadas, por IM:
///
/// 1. Residuos totales en ln en cada estación: `r_i = ln(obs_i) − ln(med_i)`.
/// 2. Bias de evento (término inter-evento, estimador normal-normal):
///    `b = Σ(r_i/φ_i²) / (1/τ² + Σ(1/φ_i²))`, con varianza posterior
///    `τ²_post = 1 / (1/τ² + Σ(1/φ_i²))`.
/// 3. Residuos intra-evento `δ_i = r_i − b` krigeados al resto del campo con
///    kriging simple (media 0) y covarianza exponencial Jayaram-Baker
///    (sill = φ̄², range = b_JB/3) vía `geostat-core`; la varianza de kriging
///    en cada sitio es la incertidumbre posterior del residuo intra-evento.
/// 4. Campo condicionado: `ln(med) + b + δ̂(x)`; sigma posterior por sitio
///    `sqrt(τ²_post + var_kriging(x))` (≤ sigma del modelo sin condicionar,
///    en todo el campo); la MMI se recalcula desde la mediana condicionada.
///
/// Estaciones sin el IM correspondiente (ni instrumental ni derivable de
/// `mmi`) se omiten para ese IM. Estaciones duplicadas en la misma
/// coordenada se colapsan (se conserva la primera).
#[allow(clippy::too_many_arguments)]
pub fn condition_to_stations<G: Gmpe>(
    gmpe: &G,
    event: &Event,
    source: Source<'_>,
    metric: DistanceMetric,
    sites: &[Site],
    field: &mut [SiteResult],
    stations: &[Station],
    config: ConditioningConfig,
) {
    assert_eq!(sites.len(), field.len(), "sites y field deben ser paralelos");

    let cond_pga =
        condition_ln_im(gmpe, event, source, metric, Im::Pga, sites, stations, config);
    let cond_pgv = if gmpe.supports(Im::Pgv) {
        condition_ln_im(gmpe, event, source, metric, Im::Pgv, sites, stations, config)
    } else {
        None
    };

    for (i, out) in field.iter_mut().enumerate() {
        if let Some(c) = &cond_pga {
            out.pga_g = (out.pga_g.ln() + c.adjustment[i]).exp();
            out.ln_sigma_pga = c.ln_sigma[i];
        }
        if let (Some(c), Some(pgv)) = (&cond_pgv, out.pgv_cms) {
            out.pgv_cms = Some((pgv.ln() + c.adjustment[i]).exp());
            out.ln_sigma_pgv = Some(c.ln_sigma[i]);
        }
        out.mmi = intensity::mmi_from_pga_pgv(Some(out.pga_g), out.pgv_cms);
    }
}

/// Observación extraída de una estación para un IM: sitio, ln(valor) y sigma
/// propio en ln si difiere del φ de la GMPE en ese sitio (`None` = usar el φ
/// de la GMPE, caso instrumental; `Some` = observación derivada de MMI, con
/// la incertidumbre WGRW12 de la inversión).
struct StationObs {
    site: Site,
    ln_val: f64,
    sigma_ln: Option<f64>,
}

/// Extrae la observación de cada estación para `im`: lectura instrumental
/// directa si existe, si no la deriva de `mmi` (con contexto distancia/mag,
/// vía la inversa WGRW12). Colapsa coordenadas duplicadas (kriging exige
/// puntos únicos; se conserva la primera).
fn station_obs(
    event: &Event,
    source: Source<'_>,
    metric: DistanceMetric,
    im: Im,
    stations: &[Station],
) -> Vec<StationObs> {
    let mut out: Vec<StationObs> = Vec::new();
    for st in stations {
        let direct = match im {
            Im::Pga => st.pga_g,
            Im::Pgv => st.pgv_cms,
            Im::Sa(_) => None,
        };
        let (val, sigma_ln) = match direct {
            Some(v) => (v, None),
            None => match (im, st.mmi) {
                (Im::Pga, Some(mmi)) => {
                    let r = source.distance(metric, event, &st.site);
                    (
                        intensity::mmi_to_pga_with_context(mmi, r, event.mag),
                        Some(intensity::SIGMA_LN_PGA_FROM_MMI),
                    )
                }
                (Im::Pgv, Some(mmi)) => {
                    let r = source.distance(metric, event, &st.site);
                    (
                        intensity::mmi_to_pgv_with_context(mmi, r, event.mag),
                        Some(intensity::SIGMA_LN_PGV_FROM_MMI),
                    )
                }
                _ => continue,
            },
        };
        if val <= 0.0 {
            continue;
        }
        let dup = out.iter().any(|o: &StationObs| {
            (o.site.lon - st.site.lon).abs() < 1e-9 && (o.site.lat - st.site.lat).abs() < 1e-9
        });
        if !dup {
            out.push(StationObs { site: st.site, ln_val: val.ln(), sigma_ln });
        }
    }
    out
}

/// Ajuste de un IM condicionado a estaciones: mediana (`adjustment`, aditivo
/// en ln) y sigma posterior en ln (`ln_sigma`), por sitio.
struct ConditionedField {
    adjustment: Vec<f64>,
    ln_sigma: Vec<f64>,
}

/// Condiciona un IM a estaciones observadas (instrumentales y/o derivadas de
/// MMI, ver [`station_obs`]). `None` si no hay estaciones utilizables o el
/// sistema de kriging falla.
#[allow(clippy::too_many_arguments)]
fn condition_ln_im<G: Gmpe>(
    gmpe: &G,
    event: &Event,
    source: Source<'_>,
    metric: DistanceMetric,
    im: Im,
    sites: &[Site],
    stations: &[Station],
    config: ConditioningConfig,
) -> Option<ConditionedField> {
    let obs = station_obs(event, source, metric, im, stations);
    if obs.is_empty() {
        return None;
    }

    // Residuos totales y phi por estación (el φ propio de la observación si
    // viene de MMI, si no el φ de la GMPE en ese sitio); tau del modelo
    // (constante o dependiente de M, evaluada por estación y promediada).
    let mut resid = Vec::with_capacity(obs.len());
    let mut phi2 = Vec::with_capacity(obs.len());
    let mut tau_acc = 0.0;
    for o in &obs {
        let r = source.distance(metric, event, &o.site);
        let p = gmpe.predict_geo(im, event.mag, r, o.site.vs30, source.rx(&o.site), source.ry0(&o.site));
        resid.push(o.ln_val - p.ln_median);
        phi2.push(o.sigma_ln.map_or(p.phi * p.phi, |s| s * s));
        tau_acc += p.tau;
    }
    let tau = tau_acc / obs.len() as f64;

    // Bias de evento (estimador normal-normal con precisiones 1/phi²) y su
    // varianza posterior — el término inter-evento residual, común a todo
    // el campo (no depende del sitio destino). Las observaciones derivadas
    // de MMI, con φ mayor, pesan menos aquí automáticamente.
    let sum_w: f64 = phi2.iter().map(|p| 1.0 / p).sum();
    let sum_wr: f64 = resid.iter().zip(&phi2).map(|(r, p)| r / p).sum();
    let precision = 1.0 / (tau * tau) + sum_w;
    let bias = sum_wr / precision;
    let tau_post2 = 1.0 / precision;

    // Kriging de los residuos intra-evento con error de medición
    // heterocedástico (`geostat-core::Kriging::with_measurement_error`):
    // cada estación aporta como "ruido" propio el exceso de su φ² sobre el
    // φ² promedio (que ya es el sill del campo espacial), así una estación
    // instrumental típica (φ ≈ φ̄) sigue interpolándose casi exactamente,
    // mientras una estación macrosísmica (φ ≫ φ̄, WGRW12) se suaviza en vez
    // de honrarse al 100% — coherente con que su lectura es más incierta.
    let phi_mean2 = phi2.iter().sum::<f64>() / phi2.len() as f64;
    let errors: Vec<f64> = phi2.iter().map(|p| (p - phi_mean2).max(0.0)).collect();
    let b_jb = jayaram_baker_range_km(correlation_period(im), config.clustered_vs30);
    let deltas: Vec<f64> = resid.iter().map(|r| r - bias).collect();
    let coords: Vec<[f64; 2]> = obs.iter().map(|o| enu_km(event, &o.site)).collect();

    let pts = PointSet::new(coords, deltas).ok()?;
    let model = VariogramModel::new(
        0.0,
        vec![Structure::new(ModelKind::Exponential, phi_mean2, b_jb / 3.0)],
    )
    .ok()?;
    let mut kcfg = KrigingConfig::default();
    kcfg.method = KrigingMethod::Simple { mean: 0.0 };
    let kriging = Kriging::with_measurement_error(&pts, &model, kcfg, errors).ok()?;

    let targets: Vec<[f64; 2]> = sites.iter().map(|s| enu_km(event, s)).collect();
    let estimates = kriging.predict_many(&targets);
    let adjustment = estimates.iter().map(|est| bias + est.value).collect();
    let ln_sigma = estimates.iter().map(|est| (tau_post2 + est.variance).sqrt()).collect();
    Some(ConditionedField { adjustment, ln_sigma })
}

/// Proyección equirectangular ENU (km) relativa al epicentro, consistente con
/// `distance::epicentral_km`.
fn enu_km(e: &Event, s: &Site) -> [f64; 2] {
    const R: f64 = 6371.0;
    let lat_m = ((e.lat + s.lat) * 0.5).to_radians();
    let dx = (s.lon - e.lon).to_radians() * lat_m.cos() * R;
    let dy = (s.lat - e.lat).to_radians() * R;
    [dx, dy]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gmpe::bssa14::Bssa14;
    use crate::gmpe::montalva17::Montalva17;
    use crate::gmpe::GenericAttenuation;

    #[test]
    fn closer_site_shakes_more() {
        let e = Event::new(-71.0, -33.0, 15.0, 6.5);
        let near = Site::new(-71.1, -33.0, 600.0);
        let far = Site::new(-73.0, -33.0, 600.0);
        let f = median_field(&GenericAttenuation, &e, &[near, far]);
        assert!(f[0].pga_g > f[1].pga_g);
        assert!(f[0].mmi >= f[1].mmi);
    }

    #[test]
    fn montalva_field_has_no_pgv() {
        let e = Event::new(-71.7, -31.6, 22.0, 8.3);
        let s = Site::new(-71.2, -30.6, 500.0);
        let f = median_field_from(
            &Montalva17::interface(), &e, Source::Point, DistanceMetric::Rrup, &[s],
        );
        assert!(f[0].pgv_cms.is_none());
        assert!(f[0].pga_g > 0.0);
    }

    #[test]
    fn im_median_field_sa_attenuates_with_distance() {
        use crate::gmpe::SaPeriod;
        let g = Bssa14::default();
        let e = Event::new(-71.0, -33.0, 15.0, 7.0);
        let near = Site::new(-71.1, -33.0, 500.0);
        let far = Site::new(-72.5, -33.0, 500.0);
        let f = im_median_field(
            &g, &e, Source::Point, DistanceMetric::Rjb, Im::Sa(SaPeriod::T1_0), &[near, far],
        );
        assert!(f[0] > f[1]);
    }

    #[test]
    #[should_panic(expected = "no define")]
    fn im_median_field_panics_on_unsupported_im() {
        let g = Montalva17::interface();
        let e = Event::new(-71.7, -31.6, 22.0, 8.3);
        let s = Site::new(-71.2, -30.6, 500.0);
        im_median_field(&g, &e, Source::Point, DistanceMetric::Rrup, Im::Pgv, &[s]);
    }

    #[test]
    fn conditioning_is_exact_in_the_limit_at_station() {
        // Con una estación que observa el doble de la mediana, el campo
        // condicionado EN la estación debe acercarse a la observación
        // (kriging exacto + bias; no llega al 100% porque el bias parcial
        // absorbe parte del residuo y el kriging el resto — juntos suman).
        let g = Bssa14::default();
        let e = Event::new(-71.0, -33.0, 15.0, 6.5);
        let st_site = Site::new(-71.3, -33.1, 450.0);
        let sites = vec![st_site, Site::new(-71.6, -33.3, 450.0)];
        let mut field = median_field_from(&g, &e, Source::Point, DistanceMetric::Rjb, &sites);
        let med_at_st = field[0].pga_g;
        let med_far = field[1].pga_g;

        let obs = med_at_st * 2.0;
        let stations =
            vec![Station { site: st_site, pga_g: Some(obs), pgv_cms: None, mmi: None }];
        condition_to_stations(
            &g, &e, Source::Point, DistanceMetric::Rjb, &sites, &mut field,
            &stations, ConditioningConfig::default(),
        );
        // En la estación: kriging simple sin nugget es exacto, así que
        // bias + delta reconstruyen el residuo total → campo == observación.
        assert!(
            (field[0].pga_g - obs).abs() / obs < 1e-6,
            "field={} obs={}",
            field[0].pga_g,
            obs
        );
        // Lejos de la estación el ajuste decae hacia solo-bias: queda sobre
        // la mediana original pero bajo el factor 2 completo.
        assert!(field[1].pga_g > med_far);
        assert!(field[1].pga_g < med_far * 2.0);
    }

    #[test]
    fn conditioning_decays_with_distance() {
        let g = Bssa14::default();
        let e = Event::new(-71.0, -33.0, 15.0, 6.5);
        let st_site = Site::new(-71.0, -33.2, 450.0);
        // Sitio pegado a la estación y sitio a ~150 km.
        let near = Site::new(-71.0, -33.21, 450.0);
        let far = Site::new(-71.0, -34.5, 450.0);
        let sites = vec![near, far];
        let mut field = median_field(&g, &e, &sites);
        let before: Vec<f64> = field.iter().map(|r| r.pga_g).collect();

        let med_st = median_field(&g, &e, &[st_site])[0].pga_g;
        let stations =
            vec![Station { site: st_site, pga_g: Some(med_st * 1.8), pgv_cms: None, mmi: None }];
        condition_to_stations(
            &g, &e, Source::Point, DistanceMetric::Rjb, &sites, &mut field,
            &stations, ConditioningConfig::default(),
        );
        let boost_near = field[0].pga_g / before[0];
        let boost_far = field[1].pga_g / before[1];
        assert!(boost_near > boost_far, "near={boost_near} far={boost_far}");
        assert!(boost_far > 1.0, "el bias es global: far={boost_far}");
    }

    #[test]
    fn conditioning_reduces_sigma_everywhere() {
        let g = Bssa14::default();
        let e = Event::new(-71.0, -33.0, 15.0, 6.5);
        let st_site = Site::new(-71.0, -33.2, 450.0);
        let near = Site::new(-71.0, -33.21, 450.0);
        let far = Site::new(-71.0, -34.5, 450.0);
        let sites = vec![near, far];
        let mut field = median_field(&g, &e, &sites);
        let sigma_before: Vec<f64> = field.iter().map(|r| r.ln_sigma_pga).collect();

        let med_st = median_field(&g, &e, &[st_site])[0].pga_g;
        let stations = vec![Station { site: st_site, pga_g: Some(med_st * 1.8), pgv_cms: None, mmi: None }];
        condition_to_stations(
            &g, &e, Source::Point, DistanceMetric::Rjb, &sites, &mut field,
            &stations, ConditioningConfig::default(),
        );

        for i in 0..sites.len() {
            assert!(
                field[i].ln_sigma_pga < sigma_before[i],
                "sitio {i}: post={} pre={}", field[i].ln_sigma_pga, sigma_before[i]
            );
            assert!(field[i].ln_sigma_pga > 0.0);
        }
        // Cerca de la estación (kriging casi exacto) la reducción es mayor
        // que lejos, donde solo actúa la reducción del bias posterior.
        let reduction_near = sigma_before[0] - field[0].ln_sigma_pga;
        let reduction_far = sigma_before[1] - field[1].ln_sigma_pga;
        assert!(reduction_near > reduction_far, "near={reduction_near} far={reduction_far}");
    }

    #[test]
    fn median_field_sigma_matches_gmpe_sigma() {
        let g = Bssa14::default();
        let e = Event::new(-71.0, -33.0, 15.0, 6.5);
        let s = Site::new(-71.2, -33.1, 500.0);
        let f = median_field(&g, &e, &[s]);
        let r = distance::rjb_point(&e, &s);
        let expect = g.predict(Im::Pga, e.mag, r, s.vs30).sigma();
        assert!((f[0].ln_sigma_pga - expect).abs() < 1e-12);
    }

    #[test]
    fn no_stations_leaves_field_unchanged() {
        let g = Bssa14::default();
        let e = Event::new(-71.0, -33.0, 15.0, 6.0);
        let sites = vec![Site::new(-71.2, -33.1, 500.0)];
        let mut field = median_field(&g, &e, &sites);
        let before = field[0].pga_g;
        let sigma_before = field[0].ln_sigma_pga;
        condition_to_stations(
            &g, &e, Source::Point, DistanceMetric::Rjb, &sites, &mut field,
            &[], ConditioningConfig::default(),
        );
        assert_eq!(field[0].pga_g, before);
        assert_eq!(field[0].ln_sigma_pga, sigma_before);
    }

    #[test]
    fn macroseismic_only_station_conditions_the_field() {
        let g = Bssa14::default();
        let e = Event::new(-71.0, -33.0, 15.0, 6.5);
        let st_site = Site::new(-71.0, -33.2, 450.0);
        let near = Site::new(-71.0, -33.21, 450.0);
        let far = Site::new(-71.0, -34.5, 450.0);
        let sites = vec![near, far];
        let mut field = median_field(&g, &e, &sites);
        let before: Vec<f64> = field.iter().map(|r| r.pga_g).collect();

        // Estación puramente macrosísmica (reporte "sentido" DYFI/SSN, sin
        // acelerógrafo): MMI claramente por sobre la mediana del modelo ahí.
        let st_med_mmi = median_field(&g, &e, &[st_site])[0].mmi;
        let stations =
            vec![Station { site: st_site, pga_g: None, pgv_cms: None, mmi: Some(st_med_mmi + 1.5) }];
        condition_to_stations(
            &g, &e, Source::Point, DistanceMetric::Rjb, &sites, &mut field,
            &stations, ConditioningConfig::default(),
        );

        let boost_near = field[0].pga_g / before[0];
        let boost_far = field[1].pga_g / before[1];
        assert!(boost_near > 1.0, "el reporte macrosísmico debería subir el campo cerca: {boost_near}");
        assert!(boost_near > boost_far, "near={boost_near} far={boost_far}");
    }

    #[test]
    fn instrumental_reading_wins_over_mmi_when_both_present() {
        let g = Bssa14::default();
        let e = Event::new(-71.0, -33.0, 15.0, 6.5);
        let st_site = Site::new(-71.0, -33.2, 450.0);
        let sites = vec![st_site];
        let med = median_field(&g, &e, &sites)[0].pga_g;
        let target = med * 1.8;

        // MMI deliberadamente inconsistente con `target` (baja vs. target
        // alto): si el condicionamiento usara MMI en vez de la lectura
        // directa, el campo NO reproduciría `target` en la estación.
        let stations =
            vec![Station { site: st_site, pga_g: Some(target), pgv_cms: None, mmi: Some(2.0) }];
        let mut field = median_field(&g, &e, &sites);
        condition_to_stations(
            &g, &e, Source::Point, DistanceMetric::Rjb, &sites, &mut field,
            &stations, ConditioningConfig::default(),
        );
        assert!(
            (field[0].pga_g - target).abs() / target < 1e-6,
            "field={} target={} (¿se usó mmi en vez de pga_g?)", field[0].pga_g, target
        );
    }

    #[test]
    fn macroseismic_station_is_smoothed_not_honored_when_mixed_with_instrumental() {
        let g = Bssa14::default();
        let e = Event::new(-71.0, -33.0, 15.0, 6.5);
        let instr_site = Site::new(-71.0, -33.0, 450.0);
        let macro_site = Site::new(-71.3, -33.3, 450.0);
        let sites = vec![instr_site, macro_site];

        let med = median_field(&g, &e, &sites);
        let instr_target = med[0].pga_g * 1.8;
        let macro_mmi = med[1].mmi + 1.5;

        let stations = vec![
            Station { site: instr_site, pga_g: Some(instr_target), pgv_cms: None, mmi: None },
            Station { site: macro_site, pga_g: None, pgv_cms: None, mmi: Some(macro_mmi) },
        ];
        let mut field = median_field(&g, &e, &sites);
        condition_to_stations(
            &g, &e, Source::Point, DistanceMetric::Rjb, &sites, &mut field,
            &stations, ConditioningConfig::default(),
        );

        // La estación instrumental se honra exactamente (error de medición
        // 0 en la diagonal del kriging); la macrosísmica no — su φ mayor
        // (WGRW12) la suaviza en vez de forzar interpolación exacta.
        assert!(
            (field[0].pga_g - instr_target).abs() / instr_target < 1e-6,
            "instrumental debería honrarse exacto: field={} target={}", field[0].pga_g, instr_target
        );
        let macro_pseudo_obs = intensity::mmi_to_pga_with_context(
            macro_mmi, distance::rjb_point(&e, &macro_site), e.mag,
        );
        assert!(
            (field[1].pga_g - macro_pseudo_obs).abs() / macro_pseudo_obs > 1e-3,
            "macrosísmica no debería honrarse exacto: field={} pseudo_obs={}",
            field[1].pga_g, macro_pseudo_obs
        );
    }
}
