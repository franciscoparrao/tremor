//! GMICE (Ground Motion to Intensity Conversion): movimiento → intensidad MMI.
//!
//! Worden, Gerstenberger, Rhoades & Wald (2012), "Probabilistic relationships
//! between ground-motion parameters and modified Mercalli intensity in
//! California", BSSA 102(1), 204–221. Coeficientes oficiales según la
//! implementación de referencia de USGS ShakeMap (esi-shakelib, gmice/wgrw12.py).
//!
//! Tres tramos en log10(Y):
//! - `log10(Y) < t_lo`: rama de baja intensidad (MMI 1–2, discutida en el
//!   paper, implementada en ShakeMap).
//! - `t_lo ≤ log10(Y) < t_hi`: tramo inferior del ajuste bilineal.
//! - `log10(Y) ≥ t_hi`: tramo superior.
//!
//! Opcionalmente se agregan los términos de distancia y magnitud
//! (C5 + C6·log10(clip(D, 10, 300)) + C7·clip(M, 3.0, 7.3)).
//! Resultado acotado a [1, 10]. PGA en cm/s², PGV en cm/s (internamente).

/// Coeficientes WGRW12 de un IM: bilineal + rama baja + términos D/M + sigma.
#[derive(Debug, Clone, Copy)]
struct Wgrw12 {
    c1: f64,
    c2: f64,
    c3: f64,
    c4: f64,
    c5: f64,
    c6: f64,
    c7: f64,
    /// Quiebre bilineal, en log10 de la amplitud (dirección directa: GM → MMI).
    t_hi: f64,
    /// Coeficientes y quiebre de la rama de baja intensidad.
    lo_c1: f64,
    lo_c2: f64,
    t_lo: f64,
    /// Desviación estándar de la MMI predicha.
    sigma_mmi: f64,
    /// Quiebre alto de la inversa (`getGMfromMI`), en unidades de MMI — NO
    /// es el mismo quiebre que `t_hi` (ese está en log10 de la amplitud). El
    /// quiebre bajo de la inversa es fijo en MMI = 2.0 para todos los IM.
    mmi_hi: f64,
    /// Desviación estándar de log10(amplitud) al invertir MMI → GM (WGRW12,
    /// tabla 4, columna SPGM) — distinta de la propagación de `sigma_mmi`
    /// porque la inversa es su propia regresión, no la inversa algebraica
    /// de la directa.
    sigma_log10_pgm: f64,
}

/// PGA en cm/s².
const PGA: Wgrw12 = Wgrw12 {
    c1: 1.78, c2: 1.55, c3: -1.60, c4: 3.70, c5: -0.91, c6: 1.02, c7: -0.17,
    t_hi: 1.57, lo_c1: 1.71, lo_c2: 2.08, t_lo: 0.14, sigma_mmi: 0.66,
    mmi_hi: 4.22, sigma_log10_pgm: 0.35,
};

/// PGV en cm/s.
const PGV: Wgrw12 = Wgrw12 {
    c1: 3.78, c2: 1.47, c3: 2.89, c4: 3.16, c5: 0.90, c6: 0.00, c7: -0.18,
    t_hi: 0.53, lo_c1: 4.62, lo_c2: 2.17, t_lo: -1.21, sigma_mmi: 0.63,
    mmi_hi: 4.56, sigma_log10_pgm: 0.38,
};

/// Desviación estándar de la MMI derivada de PGA (WGRW12, tabla 4).
pub const SIGMA_MMI_FROM_PGA: f64 = PGA.sigma_mmi;
/// Desviación estándar de la MMI derivada de PGV (WGRW12, tabla 4).
pub const SIGMA_MMI_FROM_PGV: f64 = PGV.sigma_mmi;

/// Sigma en ln(PGA) al derivar PGA desde una observación macrosísmica (MMI):
/// `ln(10) · SPGM`, WGRW12 tabla 4. Mayor que la incertidumbre instrumental
/// típica — una estación "sentida" pesa menos que un acelerógrafo al
/// condicionar el campo (ver [`crate::shakemap::condition_to_stations`]).
pub const SIGMA_LN_PGA_FROM_MMI: f64 = std::f64::consts::LN_10 * PGA.sigma_log10_pgm;
/// Sigma en ln(PGV) al derivar PGV desde una observación macrosísmica (MMI).
pub const SIGMA_LN_PGV_FROM_MMI: f64 = std::f64::consts::LN_10 * PGV.sigma_log10_pgm;

impl Wgrw12 {
    fn mmi(&self, log10_y: f64, dist_mag: Option<(f64, f64)>) -> f64 {
        let mut mmi = if log10_y < self.t_lo {
            self.lo_c1 + self.lo_c2 * log10_y
        } else if log10_y < self.t_hi {
            self.c1 + self.c2 * log10_y
        } else {
            self.c3 + self.c4 * log10_y
        };
        if let Some((d_km, mag)) = dist_mag {
            let ld = d_km.clamp(10.0, 300.0).log10();
            let m = mag.clamp(3.0, 7.3);
            mmi += self.c5 + self.c6 * ld + self.c7 * m;
        }
        mmi.clamp(1.0, 10.0)
    }

    /// Inversa oficial de WGRW12 (`getGMfromMI` de esi-shakelib/ShakeMap,
    /// `shakelib/gmice/wgrw12.py`): MMI → log10(amplitud). Los umbrales de
    /// la inversa están en espacio MMI (2.0 y `mmi_hi`) y son DISTINTOS de
    /// `t_lo`/`t_hi` (espacio log10-amplitud) de la dirección directa — no
    /// es la inversión algebraica de `mmi()`, es su propia regresión.
    fn log10_gm_from_mmi(&self, mmi_in: f64, dist_mag: Option<(f64, f64)>) -> f64 {
        let mut mmi = mmi_in;
        if let Some((d_km, mag)) = dist_mag {
            let ld = d_km.clamp(10.0, 300.0).log10();
            let m = mag.clamp(3.0, 7.3);
            mmi -= self.c5 + self.c6 * ld + self.c7 * m;
        }
        if mmi < 2.0 {
            (mmi - self.lo_c1) / self.lo_c2
        } else if mmi < self.mmi_hi {
            (mmi - self.c1) / self.c2
        } else {
            (mmi - self.c3) / self.c4
        }
    }
}

/// PGA (en g) → MMI, forma base (sin términos de distancia/magnitud).
pub fn pga_to_mmi(pga_g: f64) -> f64 {
    let pga_cms2 = pga_g * 981.0;
    if pga_cms2 <= 0.0 {
        return 1.0;
    }
    PGA.mmi(pga_cms2.log10(), None)
}

/// PGA (en g) → MMI con términos de distancia (km a la ruptura) y magnitud.
pub fn pga_to_mmi_with_context(pga_g: f64, dist_km: f64, mag: f64) -> f64 {
    let pga_cms2 = pga_g * 981.0;
    if pga_cms2 <= 0.0 {
        return 1.0;
    }
    PGA.mmi(pga_cms2.log10(), Some((dist_km, mag)))
}

/// PGV (en cm/s) → MMI, forma base (sin términos de distancia/magnitud).
pub fn pgv_to_mmi(pgv_cms: f64) -> f64 {
    if pgv_cms <= 0.0 {
        return 1.0;
    }
    PGV.mmi(pgv_cms.log10(), None)
}

/// PGV (en cm/s) → MMI con términos de distancia (km) y magnitud.
pub fn pgv_to_mmi_with_context(pgv_cms: f64, dist_km: f64, mag: f64) -> f64 {
    if pgv_cms <= 0.0 {
        return 1.0;
    }
    PGV.mmi(pgv_cms.log10(), Some((dist_km, mag)))
}

/// MMI → PGA (g), inversa WGRW12 sin términos de distancia/magnitud.
pub fn mmi_to_pga(mmi: f64) -> f64 {
    10f64.powf(PGA.log10_gm_from_mmi(mmi, None)) / 981.0
}

/// MMI → PGA (g) con términos de distancia (km a la ruptura) y magnitud —
/// la forma que usa ShakeMap por defecto al condicionar con macrosísmica.
pub fn mmi_to_pga_with_context(mmi: f64, dist_km: f64, mag: f64) -> f64 {
    10f64.powf(PGA.log10_gm_from_mmi(mmi, Some((dist_km, mag)))) / 981.0
}

/// MMI → PGV (cm/s), inversa WGRW12 sin términos de distancia/magnitud.
pub fn mmi_to_pgv(mmi: f64) -> f64 {
    10f64.powf(PGV.log10_gm_from_mmi(mmi, None))
}

/// MMI → PGV (cm/s) con términos de distancia (km) y magnitud.
pub fn mmi_to_pgv_with_context(mmi: f64, dist_km: f64, mag: f64) -> f64 {
    10f64.powf(PGV.log10_gm_from_mmi(mmi, Some((dist_km, mag))))
}

/// Combinación PGA+PGV → MMI al estilo ShakeMap: si hay PGV se promedia con
/// pesos iguales; con uno solo se usa ese. La práctica de ShakeMap usa PGV
/// para intensidades altas y PGA para bajas; el promedio simple es una
/// aproximación razonable para V1.
pub fn mmi_from_pga_pgv(pga_g: Option<f64>, pgv_cms: Option<f64>) -> f64 {
    match (pga_g, pgv_cms) {
        (Some(a), Some(v)) => 0.5 * (pga_to_mmi(a) + pgv_to_mmi(v)),
        (Some(a), None) => pga_to_mmi(a),
        (None, Some(v)) => pgv_to_mmi(v),
        (None, None) => 1.0,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mmi_monotonic_and_bounded() {
        let low = pga_to_mmi(0.01);
        let high = pga_to_mmi(0.5);
        assert!(high > low);
        assert!((1.0..=10.0).contains(&low));
        assert!((1.0..=10.0).contains(&high));
    }

    #[test]
    fn zero_pga_is_min_intensity() {
        assert_eq!(pga_to_mmi(0.0), 1.0);
    }

    // Valores esperados calculados a mano con los coeficientes WGRW12
    // (idénticos a los de esi-shakelib/gmice/wgrw12.py).
    #[test]
    fn pga_matches_wgrw12_segments() {
        // Rama alta: PGA = 0.5 g = 490.5 cm/s² → log10 = 2.6906... ≥ 1.57
        let lp = (0.5_f64 * 981.0).log10();
        let expect = -1.60 + 3.70 * lp;
        assert!((pga_to_mmi(0.5) - expect).abs() < 1e-12);
        // Tramo inferior bilineal: PGA = 0.01 g = 9.81 → log10 = 0.99167
        let lp = (0.01_f64 * 981.0).log10();
        let expect = 1.78 + 1.55 * lp;
        assert!((pga_to_mmi(0.01) - expect).abs() < 1e-12);
        // Rama baja: PGA = 0.001 g = 0.981 → log10 = -0.00833 < 0.14
        let lp = (0.001_f64 * 981.0).log10();
        let expect = 1.71 + 2.08 * lp;
        assert!((pga_to_mmi(0.001) - expect).abs() < 1e-12);
    }

    #[test]
    fn pgv_matches_wgrw12_segments() {
        // Rama alta: PGV = 20 cm/s → log10 = 1.301 ≥ 0.53
        let expect = 2.89 + 3.16 * 20.0_f64.log10();
        assert!((pgv_to_mmi(20.0) - expect).abs() < 1e-12);
        // Tramo inferior: PGV = 1 cm/s → log10 = 0.0 ∈ [-1.21, 0.53)
        assert!((pgv_to_mmi(1.0) - 3.78).abs() < 1e-12);
        // Rama baja: PGV = 0.01 cm/s → log10 = -2 < -1.21
        let expect = (4.62 + 2.17 * (-2.0_f64)).clamp(1.0, 10.0);
        assert!((pgv_to_mmi(0.01) - expect).abs() < 1e-12);
    }

    #[test]
    fn distance_magnitude_terms_shift_mmi() {
        // C6 = 1.02 (PGA): a mayor distancia con igual PGA, mayor MMI.
        let near = pga_to_mmi_with_context(0.1, 10.0, 6.0);
        let far = pga_to_mmi_with_context(0.1, 200.0, 6.0);
        assert!(far > near);
        // C7 < 0: a mayor magnitud con igual PGA, menor MMI.
        let small = pga_to_mmi_with_context(0.1, 50.0, 4.0);
        let big = pga_to_mmi_with_context(0.1, 50.0, 7.3);
        assert!(big < small);
    }

    // Coeficientes de la inversa (getGMfromMI) y umbrales T2 idénticos a los
    // de esi-shakelib/gmice/wgrw12.py: constants[T2] = 4.22 (PGA) / 4.56
    // (PGV); constants2[T2] = 2.0 (fijo, ambos IM).
    #[test]
    fn pga_from_mmi_matches_wgrw12_inverse_segments() {
        // Segmento alto: MMI = 8.0 ≥ T2 = 4.22 → (MMI - C3) / C4.
        let expect = 10f64.powf((8.0 - (-1.60)) / 3.70) / 981.0;
        assert!((mmi_to_pga(8.0) - expect).abs() / expect < 1e-12);
        // Segmento medio: MMI = 3.0 ∈ [2.0, 4.22) → (MMI - C1) / C2.
        let expect = 10f64.powf((3.0 - 1.78) / 1.55) / 981.0;
        assert!((mmi_to_pga(3.0) - expect).abs() / expect < 1e-12);
        // Segmento bajo: MMI = 1.0 < 2.0 → coeficientes secundarios.
        let expect = 10f64.powf((1.0 - 1.71) / 2.08) / 981.0;
        assert!((mmi_to_pga(1.0) - expect).abs() / expect < 1e-12);
    }

    #[test]
    fn pgv_from_mmi_matches_wgrw12_inverse_segments() {
        // Segmento alto: MMI = 8.0 ≥ T2 = 4.56.
        let expect = 10f64.powf((8.0 - 2.89) / 3.16);
        assert!((mmi_to_pgv(8.0) - expect).abs() / expect < 1e-12);
        // Segmento medio: MMI = 3.0 ∈ [2.0, 4.56).
        let expect = 10f64.powf((3.0 - 3.78) / 1.47);
        assert!((mmi_to_pgv(3.0) - expect).abs() / expect < 1e-12);
        // Segmento bajo: MMI = 1.0 < 2.0.
        let expect = 10f64.powf((1.0 - 4.62) / 2.17);
        assert!((mmi_to_pgv(1.0) - expect).abs() / expect < 1e-12);
    }

    #[test]
    fn mmi_to_pga_monotonic() {
        // Incluye los quiebres de segmento (2.0 y mmi_hi = 4.22) para
        // confirmar que no hay salto hacia atrás en la unión de tramos.
        let mmis = [1.0, 1.9, 2.0, 2.1, 4.0, 4.22, 4.3, 6.0, 8.0, 9.0, 10.0];
        for w in mmis.windows(2) {
            let (a, b) = (mmi_to_pga(w[0]), mmi_to_pga(w[1]));
            assert!(b > a, "mmi_to_pga({}) = {a} debería ser < mmi_to_pga({}) = {b}", w[0], w[1]);
        }
    }

    #[test]
    fn mmi_to_pga_context_matches_forward_sign() {
        // C6 > 0 en la directa (mayor MMI a igual PGA cuando D crece) implica
        // que, a igual MMI observada, la inversa asigna MENOR PGA cuando D es
        // mayor (mmi -= C5+C6·ld+C7·m antes de invertir crece con D).
        let near = mmi_to_pga_with_context(7.0, 10.0, 6.0);
        let far = mmi_to_pga_with_context(7.0, 200.0, 6.0);
        assert!(far < near, "near={near} far={far}");
    }

    #[test]
    fn pga_pgv_combination() {
        let a = mmi_from_pga_pgv(Some(0.2), Some(15.0));
        let only_a = mmi_from_pga_pgv(Some(0.2), None);
        let only_v = mmi_from_pga_pgv(None, Some(15.0));
        assert!((a - 0.5 * (only_a + only_v)).abs() < 1e-12);
        assert_eq!(mmi_from_pga_pgv(None, None), 1.0);
    }
}
