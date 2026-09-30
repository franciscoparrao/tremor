//! ASK14 — Abrahamson, Silva & Kamai (2014).
//!
//! "Summary of the ASK14 Ground Motion Relation for Active Crustal Regions",
//! Earthquake Spectra 30(3), 1025–1055.
//!
//! Distancia primaria: **Rrup**. Componente RotD50. Región: California.
//!
//! Término de hanging-wall (ecs. 10-15) implementado vía `predict_geo`,
//! activo cuando `dip_deg < 90` y `width_km > 0` (geometría de un plano de
//! ruptura real) y el sitio tiene `rx > 0` (lado del bloque colgante). El
//! trait `predict` (usado por el pipeline genérico sin ruptura finita) sigue
//! sin hanging-wall (`rx = -1`), preservando el comportamiento de fuente
//! puntual documentado en V1.
//!
//! Alcance V1 restante: término de cuenca (z1.0) apagado (equivale a
//! z1.0 = referencia del modelo). ASK14 no define término de réplicas
//! (`REQUIRES_RUPTURE_PARAMETERS` no incluye ningún flag de evento; la única
//! dependencia extra de magnitud son los quiebres `m1`/`M2` del escalamiento
//! estándar, ya implementados en `basic_term`).
//! Coeficientes: tabla oficial vía OpenQuake hazardlib `gsim/abrahamson_2014.py`.

use super::{FaultMechanism, GmPrediction, Gmpe, Im, SaPeriod};

const N: f64 = 1.5;
const M2: f64 = 5.0;
const PHI_AMP: f64 = 0.4;

/// Fila de coeficientes por IM (columnas de la tabla oficial que usa V1).
#[derive(Debug, Clone, Copy)]
struct C {
    m1: f64,
    vlin: f64,
    b: f64,
    c: f64,
    c4: f64,
    a1: f64,
    a2: f64,
    a3: f64,
    a4: f64,
    a5: f64,
    a6: f64,
    a8: f64,
    a10: f64,
    a11: f64,
    a12: f64,
    a13: f64,
    a15: f64,
    a17: f64,
    s1e: f64,
    s2e: f64,
    s3: f64,
    s4: f64,
    s1m: f64,
    s2m: f64,
}

const PGA: C = C {
    m1: 6.75, vlin: 660.0, b: -1.47, c: 2.4, c4: 4.5, a1: 0.587, a2: -0.79,
    a3: 0.275, a4: -0.1, a5: -0.41, a6: 2.154, a8: -0.015, a10: 1.735,
    a11: 0.0, a12: -0.1, a13: 0.6, a15: 1.1, a17: -0.0072,
    s1e: 0.754, s2e: 0.52, s3: 0.47, s4: 0.36, s1m: 0.741, s2m: 0.501,
};

const PGV: C = C {
    m1: 6.75, vlin: 330.0, b: -2.02, c: 2400.0, c4: 4.5, a1: 5.975, a2: -0.919,
    a3: 0.275, a4: -0.1, a5: -0.41, a6: 2.366, a8: -0.094, a10: 2.36,
    a11: 0.0, a12: -0.1, a13: 0.25, a15: 0.3, a17: -0.0005,
    s1e: 0.662, s2e: 0.51, s3: 0.38, s4: 0.38, s1m: 0.66, s2m: 0.51,
};

const SA0_3: C = C {
    m1: 6.75, vlin: 430.0, b: -2.76, c: 2.4, c4: 4.5, a1: 1.712, a2: -0.79,
    a3: 0.275, a4: -0.1, a5: -0.41, a6: 2.338, a8: -0.045, a10: 3.25,
    a11: 0.0, a12: -0.1, a13: 0.6, a15: 1.03, a17: -0.0064,
    s1e: 0.74, s2e: 0.58, s3: 0.47, s4: 0.36, s1m: 0.693, s2m: 0.519,
};

const SA1_0: C = C {
    m1: 6.75, vlin: 330.0, b: -3.5, c: 2.4, c4: 4.5, a1: 1.043, a2: -0.79,
    a3: 0.275, a4: -0.1, a5: -0.41, a6: 2.763, a8: -0.11, a10: 4.3,
    a11: 0.0, a12: -0.1, a13: 0.5, a15: 0.57, a17: -0.0025,
    s1e: 0.609, s2e: 0.63, s3: 0.47, s4: 0.36, s1m: 0.541, s2m: 0.565,
};

const SA3_0: C = C {
    m1: 6.82, vlin: 330.0, b: 0.0, c: 2.4, c4: 4.5, a1: -0.060, a2: -0.79,
    a3: 0.275, a4: -0.1, a5: -0.41, a6: 2.906, a8: -0.172, a10: -0.95,
    a11: 0.0, a12: -0.1, a13: 0.2, a15: 0.16, a17: -0.0015,
    s1e: 0.548, s2e: 0.64, s3: 0.47, s4: 0.36, s1m: 0.472, s2m: 0.576,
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

/// v1 del término de sitio (ec. 9): tope del Vs30 efectivo, según período.
fn v1_for(im: Im) -> f64 {
    match im {
        Im::Pga | Im::Pgv => 1500.0,
        Im::Sa(p) => {
            let t = p.seconds();
            if t <= 0.5 {
                1500.0
            } else if t < 3.0 {
                (-0.35 * (t / 0.5).ln() + 1500.0_f64.ln()).exp()
            } else {
                800.0
            }
        }
    }
}

/// ASK14 para corteza activa superficial.
#[derive(Debug, Clone, Copy)]
pub struct Ask14 {
    pub mech: FaultMechanism,
    /// Profundidad al techo de la ruptura, Ztor (km).
    pub ztor_km: f64,
    /// `true` si el Vs30 del sitio fue medido (afecta phi).
    pub vs30_measured: bool,
    /// Manteo del plano (grados). Default 90° (vertical): el hanging-wall
    /// se anula automáticamente, consistente con una falla vertical real.
    pub dip_deg: f64,
    /// Ancho down-dip del plano (km), para el término de hanging-wall.
    /// Default 0.0: sin geometría de plano, hanging-wall inactivo.
    pub width_km: f64,
}

impl Default for Ask14 {
    fn default() -> Self {
        Self {
            mech: FaultMechanism::Unspecified,
            ztor_km: 0.0,
            vs30_measured: false,
            dip_deg: 90.0,
            width_km: 0.0,
        }
    }
}

impl Ask14 {
    /// Término base f1 (magnitud + distancia), ecs. 2-4.
    fn basic_term(&self, c: &C, mag: f64, rrup: f64) -> f64 {
        let c4m = if mag > 5.0 {
            c.c4
        } else if mag >= 4.0 {
            c.c4 - (c.c4 - 1.0) * (5.0 - mag)
        } else {
            1.0
        };
        let r = (rrup * rrup + c4m * c4m).sqrt();
        let base = c.a1 + c.a17 * rrup;
        if mag >= c.m1 {
            base + c.a5 * (mag - c.m1)
                + c.a8 * (8.5 - mag).powi(2)
                + (c.a2 + c.a3 * (mag - c.m1)) * r.ln()
        } else if mag >= M2 {
            base + c.a4 * (mag - c.m1)
                + c.a8 * (8.5 - mag).powi(2)
                + (c.a2 + c.a3 * (mag - c.m1)) * r.ln()
        } else {
            base + c.a4 * (M2 - c.m1)
                + c.a8 * (8.5 - M2).powi(2)
                + c.a6 * (mag - M2)
                // a7 = 0 en toda la tabla
                + (c.a2 + c.a3 * (M2 - c.m1)) * r.ln()
        }
    }

    /// Estilo de falla f7/f8 (ecs. 5-6), con taper en magnitud.
    fn faulting_style_term(&self, c: &C, mag: f64) -> f64 {
        let taper = (mag - 4.0).clamp(0.0, 1.0);
        match self.mech {
            FaultMechanism::Reverse => c.a11 * taper,
            FaultMechanism::Normal => c.a12 * taper,
            _ => 0.0,
        }
    }

    /// Término de profundidad al techo de ruptura (pág. 1042).
    fn ztor_term(&self, c: &C) -> f64 {
        c.a15 * (self.ztor_km / 20.0).min(1.0)
    }

    /// Término de hanging-wall (ecs. 10-15, pág. 1038-1040): cero fuera del
    /// bloque colgante (`rx <= 0`), en fallas verticales (`dip_deg >= 90`) o
    /// sin geometría de plano (`width_km <= 0`).
    fn hanging_wall_term(&self, c: &C, mag: f64, rx: f64, ry0: f64) -> f64 {
        if rx <= 0.0 || self.dip_deg >= 90.0 || self.width_km <= 0.0 {
            return 0.0;
        }
        let dip = self.dip_deg.to_radians();

        // T1 (taper por manteo).
        let t1 = if self.dip_deg <= 30.0 { 60.0 / 45.0 } else { (90.0 - self.dip_deg) / 45.0 };

        // T2 (taper por magnitud), a2hw = 0.2.
        const A2HW: f64 = 0.2;
        let t2 = if mag <= 5.5 {
            0.0
        } else if mag > 6.5 {
            1.0 + A2HW * (mag - 6.5)
        } else {
            1.0 + A2HW * (mag - 6.5) - (1.0 - A2HW) * (mag - 6.5).powi(2)
        };

        // T3 (taper por Rx a través del ancho down-dip proyectado).
        let r1 = self.width_km * dip.cos();
        let r2 = 3.0 * r1;
        let t3 = if rx < r1 {
            let ratio = rx / r1;
            0.25 + 1.5 * ratio - 0.75 * ratio * ratio
        } else if rx <= r2 {
            1.0 - (rx - r1) / (r2 - r1)
        } else {
            0.0
        };

        // T4 (taper por profundidad al techo de ruptura).
        let t4 = if self.ztor_km <= 10.0 { 1.0 - self.ztor_km * self.ztor_km / 100.0 } else { 0.0 };

        // T5 (taper por Ry0 más allá de los extremos del plano).
        let ry1 = rx * 20.0_f64.to_radians().tan();
        let t5 = if ry0 - ry1 <= 0.0 {
            1.0
        } else if ry0 - ry1 < 5.0 {
            1.0 - (ry0 - ry1) / 5.0
        } else {
            0.0
        };

        c.a13 * t1 * t2 * t3 * t4 * t5
    }

    /// Término de sitio (ecs. 7-9). `sa1180` = mediana en roca (Vs30=1180), g.
    fn site_term(&self, c: &C, im: Im, vs30: f64, sa1180: f64) -> f64 {
        let vs30_star = vs30.min(v1_for(im));
        let rat = vs30_star / c.vlin;
        if vs30 >= c.vlin {
            (c.a10 + c.b * N) * rat.ln()
        } else {
            c.a10 * rat.ln() - c.b * (sa1180 + c.c).ln()
                + c.b * (sa1180 + c.c * rat.powf(N)).ln()
        }
    }

    /// Mediana del IM en roca de referencia (Vs30 = 1180 m/s), en unidades
    /// naturales. El término de sitio usa amplitud de referencia 0. Incluye
    /// el hanging-wall: la referencia oficial lo suma aquí también (afecta
    /// el término no lineal de sitio vía `sa1180`).
    fn sa_1180(&self, c: &C, im: Im, mag: f64, rrup: f64, rx: f64, ry0: f64) -> f64 {
        (self.basic_term(c, mag, rrup)
            + self.faulting_style_term(c, mag)
            + self.site_term(c, im, 1180.0, 0.0)
            + self.ztor_term(c)
            + self.hanging_wall_term(c, mag, rx, ry0))
        .exp()
    }

    /// Derivada del término de sitio no lineal (ec. 30), para sigma.
    fn site_derivative(&self, c: &C, sa1180: f64, vs30: f64) -> f64 {
        if vs30 >= c.vlin {
            0.0
        } else {
            c.b * sa1180
                * (-1.0 / (sa1180 + c.c)
                    + 1.0 / (sa1180 + c.c * (vs30 / c.vlin).powf(N)))
        }
    }

    /// phi (ec. 24 + 29-30) y tau (ec. 25) con corrección no lineal de sitio.
    fn stddevs(&self, c: &C, mag: f64, sa1180: f64, vs30: f64) -> (f64, f64) {
        let (s1, s2) = if self.vs30_measured { (c.s1m, c.s2m) } else { (c.s1e, c.s2e) };
        let phi_al = s1 + (s2 - s1) / 2.0 * (mag - 4.0).clamp(0.0, 2.0);
        let tau_al = c.s3 + (c.s4 - c.s3) / 2.0 * (mag - 5.0).clamp(0.0, 2.0);
        let der = self.site_derivative(c, sa1180, vs30);
        let phi_amp = if phi_al < PHI_AMP { 0.99 * phi_al } else { PHI_AMP };
        let phi_b = (phi_al * phi_al - phi_amp * phi_amp).sqrt();
        let phi = (phi_b * phi_b * (1.0 + der) * (1.0 + der) + phi_amp * phi_amp).sqrt();
        let tau = tau_al * (1.0 + der);
        (phi, tau)
    }

    /// Núcleo compartido por `predict` y `predict_geo`: `rx`/`ry0` fijan si
    /// el hanging-wall participa (ver `hanging_wall_term`).
    fn predict_inner(&self, im: Im, mag: f64, r_km: f64, vs30: f64, rx: f64, ry0: f64) -> GmPrediction {
        let c = coeffs(im);
        let sa1180 = self.sa_1180(&c, im, mag, r_km, rx, ry0);
        let ln_median = self.basic_term(&c, mag, r_km)
            + self.faulting_style_term(&c, mag)
            + self.site_term(&c, im, vs30, sa1180)
            + self.ztor_term(&c)
            + self.hanging_wall_term(&c, mag, rx, ry0);
        let (phi, tau) = self.stddevs(&c, mag, sa1180, vs30);
        GmPrediction { ln_median, phi, tau }
    }
}

impl Gmpe for Ask14 {
    fn name(&self) -> &str {
        "ASK14 (Abrahamson, Silva & Kamai 2014, NGA-West2)"
    }

    /// `r_km` = Rrup. Mediana en g (PGA/SA) o cm/s (PGV). Sin hanging-wall
    /// (`rx = -1`): usar `predict_geo` con geometría real de ruptura.
    fn predict(&self, im: Im, mag: f64, r_km: f64, vs30: f64) -> GmPrediction {
        self.predict_inner(im, mag, r_km, vs30, -1.0, 0.0)
    }

    /// Como `predict`, con hanging-wall activo si `rx > 0` y el plano tiene
    /// manteo/ancho reales (`dip_deg`, `width_km`).
    fn predict_geo(&self, im: Im, mag: f64, r_km: f64, vs30: f64, rx: f64, ry0: f64) -> GmPrediction {
        self.predict_inner(im, mag, r_km, vs30, rx, ry0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn attenuates_and_scales() {
        let g = Ask14::default();
        let near = g.predict(Im::Pga, 6.5, 10.0, 500.0).median();
        let far = g.predict(Im::Pga, 6.5, 120.0, 500.0).median();
        assert!(near > far);
        let small = g.predict(Im::Pga, 5.0, 30.0, 500.0).median();
        let big = g.predict(Im::Pga, 7.5, 30.0, 500.0).median();
        assert!(big > small);
    }

    #[test]
    fn soft_soil_amplifies_weak_motion() {
        let g = Ask14::default();
        let rock = g.predict(Im::Sa(SaPeriod::T1_0), 6.0, 100.0, 760.0).median();
        let soil = g.predict(Im::Sa(SaPeriod::T1_0), 6.0, 100.0, 270.0).median();
        assert!(soil > rock);
    }

    #[test]
    fn default_has_no_hanging_wall_even_with_positive_rx() {
        // dip=90 (default) anula el término aunque rx>0.
        let g = Ask14::default();
        let base = g.predict(Im::Pga, 6.5, 30.0, 500.0).median();
        let geo = g.predict_geo(Im::Pga, 6.5, 30.0, 500.0, 10.0, 0.0).median();
        assert!((base - geo).abs() < 1e-12);
    }

    #[test]
    fn hanging_wall_increases_pga_over_footwall() {
        let g = Ask14 { dip_deg: 45.0, width_km: 15.0, ztor_km: 3.0, ..Ask14::default() };
        let footwall = g.predict_geo(Im::Pga, 6.8, 25.0, 400.0, -5.0, 0.0).median();
        let hanging = g.predict_geo(Im::Pga, 6.8, 25.0, 400.0, 8.0, 0.0).median();
        assert!(hanging > footwall, "hanging={hanging} footwall={footwall}");
    }

    #[test]
    fn hanging_wall_vanishes_far_beyond_r2() {
        let g = Ask14 { dip_deg: 45.0, width_km: 15.0, ztor_km: 3.0, ..Ask14::default() };
        // r1=15*cos(45)≈10.6, r2≈31.8: rx=50 está bien más allá de r2.
        let far = g.predict_geo(Im::Pga, 6.8, 40.0, 400.0, 50.0, 0.0).median();
        let none = g.predict(Im::Pga, 6.8, 40.0, 400.0).median();
        assert!((far - none).abs() / none < 1e-9);
    }
}
