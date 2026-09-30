//! BSSA14 — Boore, Stewart, Seyhan & Atkinson (2014).
//!
//! "NGA-West2 Equations for Predicting PGA, PGV, and 5% Damped PSA for
//! Shallow Crustal Earthquakes", Earthquake Spectra 30(3), 1057–1085.
//!
//! Distancia primaria: **Rjb** (Joyner-Boore). Componente RotD50.
//! Región: global/California (Δc3 = 0). Término de cuenca (z1.0) apagado,
//! equivalente a z1.0 desconocido en la implementación de referencia.
//! Coeficientes: tabla oficial vía OpenQuake hazardlib `gsim/boore_2014.py`.

use super::{FaultMechanism, GmPrediction, Gmpe, Im, SaPeriod};

const MREF: f64 = 4.5;
const RREF: f64 = 1.0;
const VREF: f64 = 760.0;
const F1_NL: f64 = 0.0;
const F3_NL: f64 = 0.1;
const V1_PHI: f64 = 225.0;
const V2_PHI: f64 = 300.0;

/// Fila de coeficientes por IM. Nombres = columnas de la tabla oficial.
#[derive(Debug, Clone, Copy)]
struct C {
    e0: f64,
    e1: f64,
    e2: f64,
    e3: f64,
    e4: f64,
    e5: f64,
    e6: f64,
    mh: f64,
    c1: f64,
    c2: f64,
    c3: f64,
    h: f64,
    c: f64,
    vc: f64,
    f4: f64,
    f5: f64,
    r1: f64,
    r2: f64,
    dfr: f64,
    dfv: f64,
    f1: f64,
    f2: f64,
    tau1: f64,
    tau2: f64,
}

const PGA: C = C {
    e0: 0.4473, e1: 0.4856, e2: 0.2459, e3: 0.4539, e4: 1.431, e5: 0.05053,
    e6: -0.1662, mh: 5.5, c1: -1.134, c2: 0.1917, c3: -0.008088, h: 4.5,
    c: -0.6, vc: 1500.0, f4: -0.15, f5: -0.00701, r1: 110.0, r2: 270.0,
    dfr: 0.100, dfv: 0.070, f1: 0.695, f2: 0.495, tau1: 0.398, tau2: 0.348,
};

const PGV: C = C {
    e0: 5.037, e1: 5.078, e2: 4.849, e3: 5.033, e4: 1.073, e5: -0.1536,
    e6: 0.2252, mh: 6.2, c1: -1.243, c2: 0.1489, c3: -0.00344, h: 5.3,
    c: -0.84, vc: 1300.0, f4: -0.100, f5: -0.00844, r1: 105.0, r2: 272.0,
    dfr: 0.082, dfv: 0.080, f1: 0.644, f2: 0.552, tau1: 0.401, tau2: 0.346,
};

const SA0_3: C = C {
    e0: 1.2217, e1: 1.2401, e2: 1.0246, e3: 1.2653, e4: 0.95676, e5: -0.1959,
    e6: -0.092855, mh: 6.14, c1: -1.0948, c2: 0.13388, c3: -0.005475, h: 4.93,
    c: -0.84165, vc: 1308.47, f4: -0.21912, f5: -0.0067, r1: 103.15, r2: 268.59,
    dfr: 0.138, dfv: 0.050, f1: 0.675, f2: 0.561, tau1: 0.363, tau2: 0.229,
};

const SA1_0: C = C {
    e0: 0.3932, e1: 0.4218, e2: 0.2070, e3: 0.4124, e4: 1.5004, e5: -0.18983,
    e6: 0.17895, mh: 6.2, c1: -1.193, c2: 0.10248, c3: -0.00121, h: 5.74,
    c: -1.05, vc: 1109.95, f4: -0.10521, f5: -0.00844, r1: 116.39, r2: 270.0,
    dfr: 0.098, dfv: 0.020, f1: 0.553, f2: 0.625, tau1: 0.498, tau2: 0.298,
};

const SA3_0: C = C {
    e0: -1.1898, e1: -1.142, e2: -1.230, e3: -1.2664, e4: 2.1323, e5: -0.04332,
    e6: 0.62694, mh: 6.2, c1: -1.2179, c2: 0.097638, c3: 0.0, h: 6.93,
    c: -1.0112, vc: 922.43, f4: -0.013577, f5: -0.00183, r1: 130.36, r2: 195.0,
    dfr: 0.088, dfv: 0.0, f1: 0.534, f2: 0.619, tau1: 0.537, tau2: 0.344,
};

fn coeffs(im: Im) -> C {
    match im {
        Im::Pga => PGA,
        Im::Pgv => PGV,
        Im::Sa(SaPeriod::T0_3) => SA0_3,
        Im::Sa(SaPeriod::T1_0) => SA1_0,
        Im::Sa(SaPeriod::T3_0) => SA3_0,
    }
}

/// BSSA14 para corteza activa superficial. `mech` fija el estilo de falla.
#[derive(Debug, Clone, Copy)]
pub struct Bssa14 {
    pub mech: FaultMechanism,
}

impl Default for Bssa14 {
    fn default() -> Self {
        Self { mech: FaultMechanism::Unspecified }
    }
}

impl Bssa14 {
    /// Escalamiento por magnitud y estilo de falla, F_E (ec. 2).
    fn event_term(&self, c: &C, mag: f64) -> f64 {
        let e_mech = match self.mech {
            FaultMechanism::Unspecified => c.e0,
            FaultMechanism::StrikeSlip => c.e1,
            FaultMechanism::Normal => c.e2,
            FaultMechanism::Reverse => c.e3,
        };
        let dm = mag - c.mh;
        if mag <= c.mh {
            e_mech + c.e4 * dm + c.e5 * dm * dm
        } else {
            e_mech + c.e6 * dm
        }
    }

    /// Escalamiento por trayectoria, F_P (ec. 3-4).
    fn path_term(&self, c: &C, mag: f64, rjb: f64) -> f64 {
        let r = (rjb * rjb + c.h * c.h).sqrt();
        (c.c1 + c.c2 * (mag - MREF)) * (r / RREF).ln() + c.c3 * (r - RREF)
    }

    /// PGA mediana en roca (Vs30 = 760, sin término de sitio), para el
    /// término no lineal de sitio.
    fn pga_rock(&self, mag: f64, rjb: f64) -> f64 {
        (self.event_term(&PGA, mag) + self.path_term(&PGA, mag, rjb)).exp()
    }

    /// Término de sitio F_S = lineal (ec. 6) + no lineal (ec. 7-8).
    fn site_term(&self, c: &C, vs30: f64, pga_rock: f64) -> f64 {
        let flin = c.c * (vs30.min(c.vc) / VREF).ln();
        let vs = vs30.min(760.0);
        let f2 = c.f4 * ((c.f5 * (vs - 360.0)).exp() - (c.f5 * 400.0).exp());
        let fnl = F1_NL + f2 * ((pga_rock + F3_NL) / F3_NL).ln();
        flin + fnl
    }

    /// Tau inter-evento (ec. 14) y phi intra-evento (ec. 15-17).
    fn stddevs(&self, c: &C, mag: f64, rjb: f64, vs30: f64) -> (f64, f64) {
        let frac_m = (mag - 4.5).clamp(0.0, 1.0);
        let tau = c.tau1 + (c.tau2 - c.tau1) * frac_m;
        let mut phi = c.f1 + (c.f2 - c.f1) * frac_m;
        if rjb > c.r2 {
            phi += c.dfr;
        } else if rjb > c.r1 {
            phi += c.dfr * (rjb / c.r1).ln() / (c.r2 / c.r1).ln();
        }
        if vs30 <= V1_PHI {
            phi -= c.dfv;
        } else if vs30 <= V2_PHI {
            phi -= c.dfv * (V2_PHI / vs30).ln() / (V2_PHI / V1_PHI).ln();
        }
        (phi, tau)
    }
}

impl Gmpe for Bssa14 {
    fn name(&self) -> &str {
        "BSSA14 (Boore et al. 2014, NGA-West2)"
    }

    /// `r_km` = Rjb. Mediana en g (PGA/SA) o cm/s (PGV).
    fn predict(&self, im: Im, mag: f64, r_km: f64, vs30: f64) -> GmPrediction {
        let c = coeffs(im);
        let pga_rock = self.pga_rock(mag, r_km);
        let ln_median = self.event_term(&c, mag)
            + self.path_term(&c, mag, r_km)
            + self.site_term(&c, vs30, pga_rock);
        let (phi, tau) = self.stddevs(&c, mag, r_km, vs30);
        GmPrediction { ln_median, phi, tau }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // La paridad numérica contra OpenQuake vive en tests/gmpe_parity.rs.

    #[test]
    fn stddev_bounds() {
        let g = Bssa14::default();
        let p = g.predict(Im::Pga, 6.0, 50.0, 500.0);
        assert!(p.phi > 0.4 && p.phi < 0.8);
        assert!(p.tau > 0.3 && p.tau < 0.45);
    }

    #[test]
    fn soft_soil_amplifies_at_low_shaking() {
        let g = Bssa14::default();
        let rock = g.predict(Im::Pga, 5.5, 80.0, 760.0).median();
        let soil = g.predict(Im::Pga, 5.5, 80.0, 250.0).median();
        assert!(soil > rock);
    }

    #[test]
    fn attenuates_with_distance() {
        let g = Bssa14::default();
        for im in [Im::Pga, Im::Pgv, Im::Sa(SaPeriod::T1_0)] {
            let near = g.predict(im, 7.0, 10.0, 500.0).median();
            let far = g.predict(im, 7.0, 150.0, 500.0).median();
            assert!(near > far);
        }
    }
}
