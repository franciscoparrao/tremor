//! Distancias fuente-sitio.

use crate::event::Event;
use crate::site::Site;

/// Distancia epicentral (km), proyección equirectangular.
pub fn epicentral_km(e: &Event, s: &Site) -> f64 {
    const R: f64 = 6371.0;
    let lat_m = (e.lat + s.lat) * 0.5 * std::f64::consts::PI / 180.0;
    let dx = (s.lon - e.lon) * std::f64::consts::PI / 180.0 * lat_m.cos();
    let dy = (s.lat - e.lat) * std::f64::consts::PI / 180.0;
    R * (dx * dx + dy * dy).sqrt()
}

/// Distancia hipocentral (km): incluye la profundidad del evento.
pub fn hypocentral_km(e: &Event, s: &Site) -> f64 {
    let re = epicentral_km(e, s);
    (re * re + e.depth * e.depth).sqrt()
}

/// Rjb (Joyner-Boore) para una fuente puntual ≈ distancia epicentral.
/// Con geometría de ruptura finita usar [`Rupture::rjb`].
pub fn rjb_point(e: &Event, s: &Site) -> f64 {
    epicentral_km(e, s)
}

/// Rrup para una fuente puntual ≈ distancia hipocentral.
/// Con geometría de ruptura finita usar [`Rupture::rrup`].
pub fn rrup_point(e: &Event, s: &Site) -> f64 {
    hypocentral_km(e, s)
}

/// Plano de ruptura rectangular: borde superior centrado en
/// (`top_center_lon`, `top_center_lat`) a profundidad `ztor_km`, rumbo
/// `strike_deg` (azimut desde el norte, horario), manteo `dip_deg` hacia
/// strike+90°, largo `length_km` a lo largo del rumbo y ancho `width_km`
/// medido sobre el plano (down-dip).
#[derive(Debug, Clone, Copy)]
pub struct Rupture {
    pub top_center_lon: f64,
    pub top_center_lat: f64,
    pub strike_deg: f64,
    pub dip_deg: f64,
    pub length_km: f64,
    pub width_km: f64,
    pub ztor_km: f64,
}

impl Rupture {
    /// Construye el plano con el hipocentro del evento en su centro
    /// (mitad del largo y mitad del ancho). Si la mitad superior del plano
    /// aflora, `ztor` se trunca en 0 y el plano se ancla más arriba.
    pub fn from_hypocenter(
        e: &Event,
        strike_deg: f64,
        dip_deg: f64,
        length_km: f64,
        width_km: f64,
    ) -> Self {
        let dip = dip_deg.to_radians();
        let ztor = (e.depth - 0.5 * width_km * dip.sin()).max(0.0);
        // Distancia down-dip del borde superior al hipocentro, con ztor ya
        // truncado; su proyección horizontal corre el borde superior
        // respecto del epicentro en dirección -dip.
        let d_hypo = if dip.sin() > 1e-12 { (e.depth - ztor) / dip.sin() } else { 0.0 };
        let horiz = d_hypo * dip.cos();
        // Dirección de manteo (strike + 90°) en ENU (x=este, y=norte).
        let sk = strike_deg.to_radians();
        let (dip_e, dip_n) = (sk.cos(), -sk.sin());
        // km → grados alrededor de la latitud del epicentro.
        let km_per_deg = KM_PER_DEG_LAT;
        let lat = e.lat - horiz * dip_n / km_per_deg;
        let lon = e.lon - horiz * dip_e / (km_per_deg * e.lat.to_radians().cos());
        Self {
            top_center_lon: lon,
            top_center_lat: lat,
            strike_deg,
            dip_deg,
            length_km,
            width_km,
            ztor_km: ztor,
        }
    }

    /// Coordenadas locales del sitio respecto del centro del borde superior:
    /// (`along` a lo largo del rumbo, `perp` horizontal perpendicular,
    /// positiva hacia el lado del manteo / bloque colgante), en km.
    fn local_coords(&self, s: &Site) -> (f64, f64) {
        let lat_m = ((self.top_center_lat + s.lat) * 0.5).to_radians();
        let dx = (s.lon - self.top_center_lon).to_radians() * lat_m.cos() * EARTH_RADIUS_KM;
        let dy = (s.lat - self.top_center_lat).to_radians() * EARTH_RADIUS_KM;
        let sk = self.strike_deg.to_radians();
        let along = dx * sk.sin() + dy * sk.cos();
        let perp = dx * sk.cos() - dy * sk.sin();
        (along, perp)
    }

    /// Rjb: distancia horizontal mínima a la proyección superficial del plano.
    pub fn rjb(&self, s: &Site) -> f64 {
        let (along, perp) = self.local_coords(s);
        let half = 0.5 * self.length_km;
        let w_surf = self.width_km * self.dip_deg.to_radians().cos();
        let da = (along.abs() - half).max(0.0);
        let dp = if perp < 0.0 {
            -perp
        } else {
            (perp - w_surf).max(0.0)
        };
        (da * da + dp * dp).sqrt()
    }

    /// Rrup: distancia 3D mínima al plano de ruptura.
    pub fn rrup(&self, s: &Site) -> f64 {
        let (along, perp) = self.local_coords(s);
        let dip = self.dip_deg.to_radians();
        let half = 0.5 * self.length_km;
        let da = (along.abs() - half).max(0.0);
        // Punto del plano P(d) = (perp: d·cosδ, z: ztor + d·sinδ); el d que
        // minimiza la distancia es la proyección del sitio (perp, 0) sobre
        // la línea de máxima pendiente, truncado al ancho.
        let d_star = (perp * dip.cos() - self.ztor_km * dip.sin()).clamp(0.0, self.width_km);
        let dp = perp - d_star * dip.cos();
        let dz = self.ztor_km + d_star * dip.sin();
        (da * da + dp * dp + dz * dz).sqrt()
    }

    /// Rx: distancia horizontal con signo a la traza del borde superior,
    /// medida perpendicular al rumbo (positiva hacia el bloque colgante).
    pub fn rx(&self, s: &Site) -> f64 {
        self.local_coords(s).1
    }

    /// Ry0: distancia a lo largo del rumbo más allá de los extremos del plano.
    pub fn ry0(&self, s: &Site) -> f64 {
        let (along, _) = self.local_coords(s);
        (along.abs() - 0.5 * self.length_km).max(0.0)
    }
}

const EARTH_RADIUS_KM: f64 = 6371.0;
const KM_PER_DEG_LAT: f64 = EARTH_RADIUS_KM * std::f64::consts::PI / 180.0;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hypocentral_ge_epicentral() {
        let e = Event::new(-71.0, -33.0, 20.0, 6.0);
        let s = Site::new(-71.2, -33.1, 500.0);
        assert!(hypocentral_km(&e, &s) >= epicentral_km(&e, &s));
    }

    #[test]
    fn epicentral_zero_at_same_point() {
        let e = Event::new(-71.0, -33.0, 10.0, 5.0);
        let s = Site::new(-71.0, -33.0, 760.0);
        assert!(epicentral_km(&e, &s) < 1e-6);
    }

    #[test]
    fn degenerate_rupture_matches_point_source() {
        let e = Event::new(-71.0, -33.0, 20.0, 6.0);
        let r = Rupture::from_hypocenter(&e, 0.0, 90.0, 1e-6, 1e-6);
        let s = Site::new(-71.5, -33.3, 500.0);
        assert!((r.rjb(&s) - epicentral_km(&e, &s)).abs() < 0.01);
        assert!((r.rrup(&s) - hypocentral_km(&e, &s)).abs() < 0.01);
    }

    #[test]
    fn site_over_plane_has_zero_rjb() {
        // Plano con manteo 20° hacia el este, rumbo norte, que subyace al sitio.
        let e = Event::new(-71.0, -33.0, 30.0, 8.0);
        let r = Rupture::from_hypocenter(&e, 0.0, 20.0, 200.0, 100.0);
        // Sitio sobre la mitad este de la proyección superficial.
        let s = Site::new(-70.9, -33.0, 500.0);
        assert_eq!(r.rjb(&s), 0.0);
        assert!(r.rrup(&s) > 0.0);
        assert!(r.rrup(&s) <= hypocentral_km(&e, &s));
    }

    #[test]
    fn rjb_le_rrup_and_rx_sign() {
        let e = Event::new(-71.0, -33.0, 25.0, 7.5);
        let r = Rupture::from_hypocenter(&e, 30.0, 45.0, 80.0, 40.0);
        for (lon, lat) in [(-71.6, -33.4), (-70.6, -32.7), (-71.0, -32.4)] {
            let s = Site::new(lon, lat, 500.0);
            assert!(r.rjb(&s) <= r.rrup(&s) + 1e-9);
        }
        // Lado del bloque colgante (dirección de manteo strike+90 = 120°):
        // hacia el sureste del plano → rx > 0.
        let hw = Site::new(-70.7, -33.25, 500.0);
        let fw = Site::new(-71.3, -32.75, 500.0);
        assert!(r.rx(&hw) > 0.0);
        assert!(r.rx(&fw) < 0.0);
    }

    #[test]
    fn vertical_fault_rjb_is_segment_distance() {
        // Falla vertical de rumbo norte, largo 100 km, centrada en el evento.
        let e = Event::new(-71.0, -33.0, 10.0, 7.0);
        let r = Rupture::from_hypocenter(&e, 0.0, 90.0, 100.0, 20.0);
        // ztor truncado a 0 (10 - 0.5·20·1 = 0).
        assert!(r.ztor_km.abs() < 1e-9);
        // Sitio sobre la traza → Rjb 0, Rrup 0 (plano aflora).
        let on_trace = Site::new(-71.0, -33.2, 500.0);
        assert!(r.rjb(&on_trace) < 1e-9);
        assert!(r.rrup(&on_trace) < 1e-9);
        // Sitio a un lado: Rjb ≈ distancia perpendicular a la traza.
        let west = Site::new(-71.5, -33.0, 500.0);
        let expect = epicentral_km(&e, &west);
        assert!((r.rjb(&west) - expect).abs() < 0.5);
    }
}
