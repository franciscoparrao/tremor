//! Montalva, Bastías & Rodríguez-Marek (2017) — subducción Chile.
//!
//! "Ground-Motion Prediction Equation for the Chilean Subduction Zone",
//! Bulletin of the Seismological Society of America 107(2), 901–911.
//!
//! Recalibración con datos chilenos de la forma funcional BC Hydro
//! (Abrahamson et al. 2015), con C1 = 7.2 y θ3/θ4/θ5 por período.
//!
//! Distancia primaria: **Rrup** para interfase, **Rhypo** para intraslab.
//! Coeficientes: suplemento electrónico oficial vía OpenQuake hazardlib
//! `gsim/montalva_2017.py` (+ forma funcional en `gsim/abrahamson_2015.py`).

use super::{GmPrediction, Gmpe, Im, SaPeriod};

const N: f64 = 1.18;
const C_NL: f64 = 1.88;
const THETA9: f64 = 0.4;
const C4: f64 = 10.0;
const C1: f64 = 7.2;
/// Ajuste de escala de magnitud para intraslab (BC Hydro, central).
const DC1_SLAB: f64 = -0.3;

/// Fila de coeficientes por IM (tabla oficial; θ13 = 0 en todos los períodos).
#[derive(Debug, Clone, Copy)]
struct C {
    vlin: f64,
    b: f64,
    t1: f64,
    t2: f64,
    t3: f64,
    t4: f64,
    t5: f64,
    t6: f64,
    t7: f64,
    t8: f64,
    t10: f64,
    t11: f64,
    t12: f64,
    t14: f64,
    t15: f64,
    t16: f64,
    phi: f64,
    tau: f64,
    /// Δc1 de interfase (tabla COEFFS_MAG_SCALE de Montalva 2017).
    dc1_inter: f64,
}

const PGA: C = C {
    vlin: 865.1, b: -1.186, t1: 5.87504394, t2: -1.75359772, t3: 0.13125248,
    t4: 0.80276784, t5: -0.33486952, t6: -0.00039095, t7: 1.0988, t8: -1.42,
    t10: 4.53143081, t11: 0.00567350, t12: 1.01494528, t14: -0.73080261,
    t15: 0.9969, t16: -1.00, phi: 0.69118080, tau: 0.47462209, dc1_inter: 0.2,
};

const SA0_3: C = C {
    vlin: 587.1, b: -2.518, t1: 4.57008643, t2: -1.24895678, t3: 0.03865827,
    t4: 1.34990775, t5: 0.15592549, t6: -0.00244847, t7: 0.8821, t8: -1.18,
    t10: 3.87633808, t11: 0.00212947, t12: 2.28338700, t14: -0.66280655,
    t15: 1.05, t16: -1.06, phi: 0.72093248, tau: 0.42549471, dc1_inter: 0.2,
};

const SA1_0: C = C {
    vlin: 400.0, b: -1.955, t1: 3.57339281, t2: -1.23082022, t3: 0.03605351,
    t4: 1.81217177, t5: 0.24372341, t6: 0.0, t7: 0.1746, t8: -0.34,
    t10: 4.56020155, t11: -0.00101097, t12: 1.63506217, t14: -0.87330858,
    t15: 0.33, t16: -0.14, phi: 0.63504015, tau: 0.50143305, dc1_inter: 0.0,
};

const SA3_0: C = C {
    vlin: 400.0, b: 0.0, t1: 1.66482796, t2: -1.12677535, t3: 0.09403648,
    t4: 1.90503920, t5: 0.13268085, t6: -0.00087595, t7: -0.4466, t8: 0.30,
    t10: 4.18978319, t11: 0.00072950, t12: -0.33269783, t14: -0.81689247,
    t15: 0.30, t16: 0.0, phi: 0.53658882, tau: 0.50365207, dc1_inter: -0.2,
};

fn coeffs(im: Im) -> Option<C> {
    match im {
        Im::Pga => Some(PGA),
        // El modelo no define PGV; ver `predict`.
        Im::Pgv => None,
        Im::Sa(SaPeriod::T0_3) => Some(SA0_3),
        Im::Sa(SaPeriod::T1_0) => Some(SA1_0),
        Im::Sa(SaPeriod::T3_0) => Some(SA3_0),
    }
}

/// Régimen de subducción del evento.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SubductionRegime {
    /// Evento de interfase (megathrust). Distancia primaria: Rrup.
    Interface,
    /// Evento intraslab (intraplaca de profundidad intermedia).
    /// Distancia primaria: Rhypo.
    Intraslab,
}

/// Montalva et al. 2017 para la zona de subducción chilena.
#[derive(Debug, Clone, Copy)]
pub struct Montalva17 {
    pub regime: SubductionRegime,
    /// Profundidad hipocentral (km). Solo afecta al régimen intraslab.
    pub hypo_depth_km: f64,
    /// `true` si el sitio está en el backarc (tras el arco volcánico).
    /// Los sitios chilenos costeros/valle central son forearc (`false`).
    pub backarc: bool,
}

impl Montalva17 {
    pub fn interface() -> Self {
        Self { regime: SubductionRegime::Interface, hypo_depth_km: 0.0, backarc: false }
    }

    pub fn intraslab(hypo_depth_km: f64) -> Self {
        Self { regime: SubductionRegime::Intraslab, hypo_depth_km, backarc: false }
    }

    fn dc1(&self, c: &C) -> f64 {
        match self.regime {
            SubductionRegime::Interface => c.dc1_inter,
            SubductionRegime::Intraslab => DC1_SLAB,
        }
    }

    /// Escalamiento por magnitud (ec. 2, variante montalva17: θ13 = 0).
    fn magnitude_term(&self, c: &C, mag: f64) -> f64 {
        let dc1 = self.dc1(c);
        let base = c.t1 + c.t4 * dc1;
        let dmag = C1 + dc1;
        let f_mag = if mag > dmag { c.t5 * (mag - dmag) } else { c.t4 * (mag - dmag) };
        base + f_mag
    }

    /// Escalamiento por distancia (ec. 1). Interfase: R = Rrup, sin θ10/θ14.
    /// Intraslab: R = Rhypo, con θ10 y θ14.
    fn distance_term(&self, c: &C, mag: f64, r_km: f64) -> f64 {
        let (t14, t10) = match self.regime {
            SubductionRegime::Interface => (0.0, 0.0),
            SubductionRegime::Intraslab => (c.t14, c.t10),
        };
        let part1 = c.t2 + t14 + c.t3 * (mag - C1);
        let part2 = (r_km + C4 * ((mag - 6.0) * THETA9).exp()).ln();
        part1 * part2 + c.t6 * r_km + t10
    }

    /// Término de profundidad focal (ec. 3): solo intraslab.
    fn depth_term(&self, c: &C) -> f64 {
        match self.regime {
            SubductionRegime::Interface => 0.0,
            SubductionRegime::Intraslab => c.t11 * (self.hypo_depth_km.min(120.0) - 60.0),
        }
    }

    /// Término forearc/backarc (ec. 4): cero para sitios forearc.
    fn faba_term(&self, c: &C, r_km: f64) -> f64 {
        if !self.backarc {
            return 0.0;
        }
        let (a, b, min_dist) = match self.regime {
            SubductionRegime::Interface => (c.t15, c.t16, 100.0),
            SubductionRegime::Intraslab => (c.t7, c.t8, 85.0),
        };
        a + b * (r_km.max(min_dist) / 40.0).ln()
    }

    /// PGA mediana en roca de referencia (Vs30 = 1000 m/s), en g.
    fn pga_1000(&self, mag: f64, r_km: f64) -> f64 {
        let c = &PGA;
        let rock_site = (c.t12 + c.b * N) * (1000.0 / c.vlin).ln();
        (self.magnitude_term(c, mag)
            + self.distance_term(c, mag, r_km)
            + self.depth_term(c)
            + self.faba_term(c, r_km)
            + rock_site)
        .exp()
    }

    /// Término de sitio (Walling et al. 2008, como en AS08/BC Hydro).
    fn site_term(&self, c: &C, vs30: f64, pga1000: f64) -> f64 {
        let vs_star = vs30.min(1000.0);
        let arg = vs_star / c.vlin;
        if vs30 >= c.vlin {
            (c.t12 + c.b * N) * arg.ln()
        } else {
            c.t12 * arg.ln() - c.b * (pga1000 + C_NL).ln()
                + c.b * (pga1000 + C_NL * arg.powf(N)).ln()
        }
    }
}

impl Gmpe for Montalva17 {
    fn name(&self) -> &str {
        match self.regime {
            SubductionRegime::Interface => "Montalva et al. 2017 (subducción Chile, interfase)",
            SubductionRegime::Intraslab => "Montalva et al. 2017 (subducción Chile, intraslab)",
        }
    }

    fn supports(&self, im: Im) -> bool {
        im != Im::Pgv
    }

    /// `r_km` = Rrup (interfase) o Rhypo (intraslab). Mediana en g.
    ///
    /// # Panics
    /// El modelo no define PGV; pedir `Im::Pgv` hace panic (ver `supports`).
    fn predict(&self, im: Im, mag: f64, r_km: f64, vs30: f64) -> GmPrediction {
        let c = coeffs(im)
            .expect("Montalva et al. 2017 no define PGV; usar PGA/SA");
        let pga1000 = self.pga_1000(mag, r_km);
        let ln_median = self.magnitude_term(&c, mag)
            + self.distance_term(&c, mag, r_km)
            + self.depth_term(&c)
            + self.faba_term(&c, r_km)
            + self.site_term(&c, vs30, pga1000);
        GmPrediction { ln_median, phi: c.phi, tau: c.tau }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn attenuates_and_scales() {
        let g = Montalva17::interface();
        let near = g.predict(Im::Pga, 8.3, 50.0, 500.0).median();
        let far = g.predict(Im::Pga, 8.3, 300.0, 500.0).median();
        assert!(near > far);
        let small = g.predict(Im::Pga, 6.0, 100.0, 500.0).median();
        let big = g.predict(Im::Pga, 8.5, 100.0, 500.0).median();
        assert!(big > small);
    }

    #[test]
    fn slab_depth_increases_motion() {
        let shallow = Montalva17::intraslab(70.0);
        let deep = Montalva17::intraslab(110.0);
        let a = shallow.predict(Im::Pga, 7.0, 100.0, 500.0).median();
        let b = deep.predict(Im::Pga, 7.0, 100.0, 500.0).median();
        assert!(b > a, "θ11 > 0 para PGA: más profundo, más fuerte");
    }

    #[test]
    fn backarc_attenuates_interface_far_field() {
        let fore = Montalva17::interface();
        let back = Montalva17 { backarc: true, ..Montalva17::interface() };
        let a = fore.predict(Im::Pga, 8.0, 200.0, 500.0).median();
        let b = back.predict(Im::Pga, 8.0, 200.0, 500.0).median();
        assert!(b < a, "θ16 < 0: backarc atenúa a distancia");
    }

    #[test]
    #[should_panic(expected = "no define PGV")]
    fn pgv_panics() {
        Montalva17::interface().predict(Im::Pgv, 8.0, 100.0, 500.0);
    }
}
