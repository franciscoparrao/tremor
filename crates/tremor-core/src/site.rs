//! Sitio de estimación y proxy topográfico de Vs30.

/// Sitio donde se estima el movimiento. `vs30` en m/s.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Site {
    pub lon: f64,
    pub lat: f64,
    pub vs30: f64,
}

impl Site {
    pub fn new(lon: f64, lat: f64, vs30: f64) -> Self {
        Self { lon, lat, vs30 }
    }
}

/// Régimen tectónico para el proxy pendiente → Vs30.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TectonicRegime {
    /// Tectónica activa (Chile, California, Taiwán…).
    Active,
    /// Continente estable (cratones).
    Stable,
}

/// Bordes de clase de Vs30 (m/s) — subdivisión NEHRP de Allen & Wald.
const VS_BOUNDS: [f64; 9] = [180.0, 180.0, 240.0, 300.0, 360.0, 490.0, 620.0, 760.0, 760.0];

/// Bordes de pendiente (m/m) por régimen: `SLOPE[i]..SLOPE[i+1]` corresponde
/// a la clase `VS_BOUNDS[i]..VS_BOUNDS[i+1]`.
/// Tabla 2 de Allen & Wald, USGS OFR 2007-1357 (Wald & Allen 2007, BSSA).
const SLOPE_ACTIVE: [f64; 9] =
    [0.0, 1.0e-4, 2.2e-3, 6.3e-3, 0.018, 0.050, 0.10, 0.138, f64::INFINITY];
const SLOPE_STABLE: [f64; 9] =
    [0.0, 2.0e-5, 2.0e-3, 4.0e-3, 7.2e-3, 0.013, 0.018, 0.025, f64::INFINITY];

/// Proxy topográfico de Vs30 (Wald & Allen 2007): pendiente del DEM (m/m,
/// escala ~1 km tipo SRTM30) → Vs30 (m/s), interpolando linealmente dentro de
/// cada clase de la Tabla 2 (variante del OFR 2007-1357 revisado / PAGER).
/// Resultado acotado a [180, 760] m/s (las clases extremas son abiertas).
pub fn vs30_from_slope(slope_m_per_m: f64, regime: TectonicRegime) -> f64 {
    let slopes = match regime {
        TectonicRegime::Active => &SLOPE_ACTIVE,
        TectonicRegime::Stable => &SLOPE_STABLE,
    };
    let s = slope_m_per_m.max(0.0);
    for i in 0..8 {
        if s < slopes[i + 1] {
            let (s0, s1) = (slopes[i], slopes[i + 1]);
            let (v0, v1) = (VS_BOUNDS[i], VS_BOUNDS[i + 1]);
            if !s1.is_finite() || s1 == s0 {
                return v1;
            }
            return v0 + (v1 - v0) * (s - s0) / (s1 - s0);
        }
    }
    760.0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn class_boundaries_match_table() {
        // En los bordes de clase el Vs30 es el borde NEHRP correspondiente.
        assert_eq!(vs30_from_slope(1.0e-4, TectonicRegime::Active), 180.0);
        assert_eq!(vs30_from_slope(2.2e-3, TectonicRegime::Active), 240.0);
        assert_eq!(vs30_from_slope(6.3e-3, TectonicRegime::Active), 300.0);
        assert_eq!(vs30_from_slope(0.018, TectonicRegime::Active), 360.0);
        assert_eq!(vs30_from_slope(0.050, TectonicRegime::Active), 490.0);
        assert_eq!(vs30_from_slope(0.10, TectonicRegime::Active), 620.0);
        assert_eq!(vs30_from_slope(0.138, TectonicRegime::Active), 760.0);
        // Estable
        assert_eq!(vs30_from_slope(2.0e-5, TectonicRegime::Stable), 180.0);
        assert_eq!(vs30_from_slope(0.025, TectonicRegime::Stable), 760.0);
    }

    #[test]
    fn bounded_and_monotonic() {
        let mut prev = 0.0;
        for i in 0..2000 {
            let s = i as f64 * 1e-4;
            let v = vs30_from_slope(s, TectonicRegime::Active);
            assert!((180.0..=760.0).contains(&v));
            assert!(v >= prev);
            prev = v;
        }
        assert_eq!(vs30_from_slope(0.0, TectonicRegime::Active), 180.0);
        assert_eq!(vs30_from_slope(10.0, TectonicRegime::Active), 760.0);
    }

    #[test]
    fn stable_assigns_higher_vs30_for_same_slope() {
        // A igual pendiente, el régimen estable implica material más rígido.
        let s = 0.01;
        let active = vs30_from_slope(s, TectonicRegime::Active);
        let stable = vs30_from_slope(s, TectonicRegime::Stable);
        assert!(stable > active, "stable={stable} active={active}");
    }
}
