//! Ground Motion Prediction Equations (GMPEs) — **kernel compartido** de la
//! sub-familia sísmica. `asperity` (PSHA) y `fragility` (riesgo) dependen de
//! este módulo vía path-dep.
//!
//! Modelos publicados implementados sobre el trait [`Gmpe`]:
//! - [`bssa14::Bssa14`] — Boore, Stewart, Seyhan & Atkinson (2014), cortical NGA-West2.
//! - [`ask14::Ask14`] — Abrahamson, Silva & Kamai (2014), cortical NGA-West2.
//! - [`montalva17::Montalva17`] — Montalva, Bastías & Rodríguez-Marek (2017),
//!   subducción Chile (interfase e intraslab), forma funcional BC Hydro.
//! - [`sadigh1997::Sadigh1997`] — Sadigh, Chang, Egan, Makdisi & Youngs
//!   (1997), cortical (roca solamente) — usada por los casos de verificación
//!   PEER (2010) Report 2010/106 Set 1.
//!
//! Coeficientes transcritos de los suplementos electrónicos oficiales, vía la
//! implementación de referencia de OpenQuake hazardlib (gsim/boore_2014.py,
//! gsim/abrahamson_2014.py, gsim/montalva_2017.py + gsim/abrahamson_2015.py,
//! gsim/sadigh_1997.py).
//!
//! ⚠ [`GenericAttenuation`] queda SOLO para tests estructurales — coeficientes
//! ilustrativos, NO validados.

pub mod ask14;
pub mod bssa14;
pub mod montalva17;
pub mod sadigh1997;

/// Estilo de falla (style of faulting) para modelos corticales.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum FaultMechanism {
    /// Mecanismo no especificado.
    Unspecified,
    /// Rumbo (strike-slip).
    StrikeSlip,
    /// Normal.
    Normal,
    /// Inversa (reverse/thrust).
    Reverse,
}

/// Período espectral soportado (discreto: el de las tablas de coeficientes).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SaPeriod {
    /// SA a 0.3 s.
    T0_3,
    /// SA a 1.0 s.
    T1_0,
    /// SA a 3.0 s.
    T3_0,
}

impl SaPeriod {
    /// Período en segundos.
    pub fn seconds(self) -> f64 {
        match self {
            SaPeriod::T0_3 => 0.3,
            SaPeriod::T1_0 => 1.0,
            SaPeriod::T3_0 => 3.0,
        }
    }
}

/// Medida de intensidad (Intensity Measure) soportada.
///
/// Unidades de la mediana: PGA y SA en g; PGV en cm/s.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Im {
    /// Aceleración pico del suelo (g).
    Pga,
    /// Velocidad pico del suelo (cm/s).
    Pgv,
    /// Aceleración espectral (g), 5% de amortiguamiento, al período dado.
    Sa(SaPeriod),
}

/// Predicción de una GMPE: media en ln y desviaciones estándar aleatorias
/// separadas en intra-evento (`phi`) e inter-evento (`tau`), ambas en ln.
/// La separación es la que exige el condicionamiento a estaciones
/// (bias de evento usa `tau`; el kriging de residuos usa `phi`).
#[derive(Debug, Clone, Copy)]
pub struct GmPrediction {
    pub ln_median: f64,
    /// Desviación estándar intra-evento (within-event), en ln.
    pub phi: f64,
    /// Desviación estándar inter-evento (between-event), en ln.
    pub tau: f64,
}

impl GmPrediction {
    /// Valor mediano (exponencia la media logarítmica).
    pub fn median(&self) -> f64 {
        self.ln_median.exp()
    }

    /// Desviación estándar total en ln: sqrt(phi² + tau²).
    pub fn sigma(&self) -> f64 {
        (self.phi * self.phi + self.tau * self.tau).sqrt()
    }
}

/// Trait común a todas las GMPEs. Implementarlo = enchufar un modelo nuevo.
///
/// `r_km` es la métrica de distancia PRIMARIA del modelo, documentada en cada
/// implementación: Rjb para BSSA14, Rrup para ASK14 y Montalva interfase,
/// Rhypo para Montalva intraslab.
pub trait Gmpe {
    fn name(&self) -> &str;
    /// `true` si el modelo define el IM pedido (p. ej. Montalva 2017 no
    /// define PGV). Consultar antes de `predict` en pipelines genéricos.
    fn supports(&self, im: Im) -> bool {
        let _ = im;
        true
    }
    /// Predicción para magnitud `mag`, distancia `r_km` y sitio `vs30` (m/s).
    fn predict(&self, im: Im, mag: f64, r_km: f64, vs30: f64) -> GmPrediction;

    /// Predicción con geometría adicional de ruptura: `rx` (distancia
    /// horizontal con signo a la traza superior, positiva hacia el bloque
    /// colgante) y `ry0` (distancia a lo largo del rumbo más allá de los
    /// extremos del plano). Solo ASK14 la usa (término de hanging-wall).
    ///
    /// Default: delega en `predict` ignorando la geometría — equivalente a
    /// un sitio en el bloque yacente (footwall), sin hanging-wall.
    fn predict_geo(&self, im: Im, mag: f64, r_km: f64, vs30: f64, rx: f64, ry0: f64) -> GmPrediction {
        let _ = (rx, ry0);
        self.predict(im, mag, r_km, vs30)
    }
}

/// GMPE de atenuación genérica con coeficientes ILUSTRATIVOS (placeholder).
/// Forma: ln(Y) = c1 + c2·M + c3·ln(R + c4) + cs·ln(Vs30/Vref).
/// Se conserva SOLO para tests estructurales — usar los modelos publicados.
#[derive(Debug, Clone, Copy, Default)]
pub struct GenericAttenuation;

impl Gmpe for GenericAttenuation {
    fn name(&self) -> &str {
        "GenericAttenuation (placeholder — no validado)"
    }
    fn predict(&self, im: Im, mag: f64, r_km: f64, vs30: f64) -> GmPrediction {
        // Coeficientes ilustrativos por IM (placeholder).
        let (c1, c2, c3, c4, cs, phi, tau) = match im {
            Im::Pga => (-3.5, 0.90, -1.10, 6.0, -0.40, 0.55, 0.35),
            Im::Sa(_) => (-3.2, 0.95, -1.05, 6.0, -0.50, 0.60, 0.36),
            Im::Pgv => (-5.0, 1.00, -1.00, 6.0, -0.60, 0.57, 0.37),
        };
        const VREF: f64 = 760.0;
        let ln_median = c1 + c2 * mag + c3 * (r_km + c4).ln() + cs * (vs30 / VREF).ln();
        GmPrediction { ln_median, phi, tau }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pga_decreases_with_distance() {
        let g = GenericAttenuation;
        let near = g.predict(Im::Pga, 6.0, 10.0, 760.0).median();
        let far = g.predict(Im::Pga, 6.0, 100.0, 760.0).median();
        assert!(near > far, "near={near} far={far}");
    }

    #[test]
    fn pga_increases_with_magnitude() {
        let g = GenericAttenuation;
        let small = g.predict(Im::Pga, 5.0, 30.0, 760.0).median();
        let big = g.predict(Im::Pga, 7.0, 30.0, 760.0).median();
        assert!(big > small);
    }

    #[test]
    fn soft_site_amplifies() {
        let g = GenericAttenuation;
        let rock = g.predict(Im::Pga, 6.0, 30.0, 760.0).median();
        let soil = g.predict(Im::Pga, 6.0, 30.0, 300.0).median();
        assert!(soil > rock, "soil={soil} rock={rock}");
    }

    #[test]
    fn sigma_combines_phi_tau() {
        let p = GmPrediction { ln_median: 0.0, phi: 0.6, tau: 0.45 };
        assert!((p.sigma() - 0.75).abs() < 1e-12);
    }
}
