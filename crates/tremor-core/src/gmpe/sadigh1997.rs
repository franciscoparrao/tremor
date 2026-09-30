//! Sadigh et al. (1997) — corteza activa superficial, roca.
//!
//! Sadigh, K., C.-Y. Chang, J.A. Egan, F. Makdisi & R.R. Youngs (1997),
//! "Attenuation relationships for shallow crustal earthquakes based on
//! California strong motion data", Seismological Research Letters 68(1),
//! 180–189.
//!
//! Distancia primaria: **Rrup**. Sigma TOTAL (el modelo no separa
//! inter/intra-evento como los NGA-West2 — todo el sigma se guarda en
//! [`GmPrediction::phi`], con `tau = 0.0`; `sigma() = sqrt(phi²+tau²)` sigue
//! dando el total correcto). Solo distingue rumbo/normal (combinados en una
//! categoría) vs inversa (`rake` en [45°,135°] → inversa, media ×1.2).
//!
//! ⚠ Solo implementa el caso ROCA (Vs30 > 750 m/s, Table 2 del paper) — es
//! lo único que usan los casos PEER (2010) Set 1 que la necesitan
//! (`asperity-core/tests/peer_2010_106_set1_case5.rs`); el caso de suelo
//! profundo (Table 4) queda fuera a propósito, no hay uso real hoy.
//!
//! Coeficientes transcritos y verificados directamente contra el código
//! fuente de referencia de `openquake.hazardlib.gsim.sadigh_1997`
//! (`COEFFS_ROCK_LOWMAG`/`COEFFS_ROCK_HIMAG`/`COEFFS_ROCK_STDDERR`, incluida
//! la interpolación de sigma en SA(3.0) — sin fila propia en la tabla
//! original, verificada en tiempo de ejecución contra `CoeffsTable`, no
//! asumida).

use super::{FaultMechanism, GmPrediction, Gmpe, Im, SaPeriod};

/// Magnitud que separa las tablas de coeficientes por saturación de campo
/// cercano (p. 184 del paper): M≤6.5 usa `LOWMAG`, M>6.5 usa `HIMAG`.
const NEAR_FIELD_SATURATION_MAG: f64 = 6.5;

/// Fila de coeficientes de media (Table 2), roca.
#[derive(Debug, Clone, Copy)]
struct C {
    c1: f64,
    c2: f64,
    c3: f64,
    c4: f64,
    c5: f64,
    c6: f64,
    c7: f64,
}

/// Fila de coeficientes de sigma total (Table 3), roca.
#[derive(Debug, Clone, Copy)]
struct Std {
    sigma0: f64,
    magfactor: f64,
    maxsigma: f64,
    maxmag: f64,
}

const PGA_LOW: C = C { c1: -0.624, c2: 1.0, c3: 0.0, c4: -2.100, c5: 1.29649, c6: 0.250, c7: 0.0 };
const PGA_HI: C = C { c1: -1.274, c2: 1.1, c3: 0.0, c4: -2.100, c5: -0.48451, c6: 0.524, c7: 0.0 };
const PGA_STD: Std = Std { sigma0: 1.39, magfactor: -0.14, maxsigma: 0.38, maxmag: 7.21 };

const SA0_3_LOW: C = C { c1: -0.057, c2: 1.0, c3: -0.017, c4: -2.028, c5: 1.29649, c6: 0.250, c7: 0.0 };
const SA0_3_HI: C = C { c1: -0.707, c2: 1.1, c3: -0.017, c4: -2.028, c5: -0.48451, c6: 0.524, c7: 0.0 };
const SA0_3_STD: Std = Std { sigma0: 1.45, magfactor: -0.14, maxsigma: 0.44, maxmag: 7.21 };

const SA1_0_LOW: C = C { c1: -1.705, c2: 1.0, c3: -0.055, c4: -1.800, c5: 1.29649, c6: 0.250, c7: 0.0 };
const SA1_0_HI: C = C { c1: -2.355, c2: 1.1, c3: -0.055, c4: -1.800, c5: -0.48451, c6: 0.524, c7: 0.0 };
const SA1_0_STD: Std = Std { sigma0: 1.53, magfactor: -0.14, maxsigma: 0.52, maxmag: 7.21 };

const SA3_0_LOW: C = C { c1: -3.700, c2: 1.0, c3: -0.080, c4: -1.610, c5: 1.29649, c6: 0.250, c7: 0.0 };
const SA3_0_HI: C = C { c1: -4.350, c2: 1.1, c3: -0.080, c4: -1.610, c5: -0.48451, c6: 0.524, c7: 0.0 };
// Sin fila propia en Table 3 (solo hasta 1.0s y desde 4.0s, iguales entre
// sí) -- interpolación log-período de hazardlib da exactamente el mismo
// valor que 1.0s/4.0s en 3.0s, verificado contra `CoeffsTable` en tiempo de
// ejecución (no asumido por los extremos siendo iguales).
const SA3_0_STD: Std = Std { sigma0: 1.53, magfactor: -0.14, maxsigma: 0.52, maxmag: 7.21 };

fn coeffs(im: Im) -> Option<(C, C, Std)> {
    match im {
        Im::Pga => Some((PGA_LOW, PGA_HI, PGA_STD)),
        Im::Sa(SaPeriod::T0_3) => Some((SA0_3_LOW, SA0_3_HI, SA0_3_STD)),
        Im::Sa(SaPeriod::T1_0) => Some((SA1_0_LOW, SA1_0_HI, SA1_0_STD)),
        Im::Sa(SaPeriod::T3_0) => Some((SA3_0_LOW, SA3_0_HI, SA3_0_STD)),
        Im::Pgv => None, // el modelo no define PGV (Table 2 es solo PGA/SA).
    }
}

/// Sadigh et al. (1997), roca. `mech` distingue inversa
/// ([`FaultMechanism::Reverse`], rake en [45°,135°] en el paper) del resto
/// (rumbo y normal combinados en una sola categoría, p. 180).
#[derive(Debug, Clone, Copy)]
pub struct Sadigh1997 {
    pub mech: FaultMechanism,
}

impl Sadigh1997 {
    fn is_reverse(&self) -> bool {
        matches!(self.mech, FaultMechanism::Reverse)
    }
}

impl Gmpe for Sadigh1997 {
    fn name(&self) -> &str {
        "Sadigh et al. 1997 (corteza activa, roca)"
    }

    fn supports(&self, im: Im) -> bool {
        coeffs(im).is_some()
    }

    /// `r_km` = Rrup. Mediana en g.
    fn predict(&self, im: Im, mag: f64, r_km: f64, _vs30: f64) -> GmPrediction {
        let Some((low, hi, std)) = coeffs(im) else {
            return GmPrediction { ln_median: f64::NAN, phi: f64::NAN, tau: 0.0 };
        };
        // La media clampa M a 8.5 ANTES de elegir tabla y de calcular (evita
        // potencias fraccionarias de base negativa en (8.5-M)^2.5) -- el
        // sigma usa la M real, sin clampar (misma distinción del original).
        let mag_c = mag.min(8.5);
        let c = if mag_c <= NEAR_FIELD_SATURATION_MAG { low } else { hi };
        let mut ln_median = c.c1
            + c.c2 * mag_c
            + c.c3 * (8.5 - mag_c).powf(2.5)
            + c.c4 * (r_km + (c.c5 + c.c6 * mag_c).exp()).ln()
            + c.c7 * (r_km + 2.0).ln();
        if self.is_reverse() {
            ln_median += 1.2f64.ln(); // nota de Table 2: inversa multiplica la media por 1.2.
        }
        let sigma = if mag > std.maxmag { std.maxsigma } else { std.sigma0 + std.magfactor * mag };
        GmPrediction { ln_median, phi: sigma, tau: 0.0 }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // La paridad numérica contra OpenQuake vive en tests/gmpe_parity.rs.

    #[test]
    fn does_not_support_pgv() {
        let g = Sadigh1997 { mech: FaultMechanism::Unspecified };
        assert!(!g.supports(Im::Pgv));
        assert!(g.supports(Im::Pga));
    }

    #[test]
    fn reverse_amplifies_relative_to_strike_slip() {
        let ss = Sadigh1997 { mech: FaultMechanism::StrikeSlip };
        let rev = Sadigh1997 { mech: FaultMechanism::Reverse };
        let m_ss = ss.predict(Im::Pga, 6.5, 20.0, 760.0).median();
        let m_rev = rev.predict(Im::Pga, 6.5, 20.0, 760.0).median();
        assert!((m_rev / m_ss - 1.2).abs() < 1e-9, "ratio deberia ser exactamente 1.2: {}", m_rev / m_ss);
    }

    #[test]
    fn attenuates_with_distance() {
        let g = Sadigh1997 { mech: FaultMechanism::Unspecified };
        for im in [Im::Pga, Im::Sa(SaPeriod::T0_3), Im::Sa(SaPeriod::T1_0), Im::Sa(SaPeriod::T3_0)] {
            let near = g.predict(im, 7.0, 10.0, 760.0).median();
            let far = g.predict(im, 7.0, 150.0, 760.0).median();
            assert!(near > far);
        }
    }
}
