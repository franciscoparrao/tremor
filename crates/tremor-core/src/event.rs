//! Fuente sísmica (evento).

/// Evento sísmico como fuente puntual. `depth` en km, `mag` magnitud de momento.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Event {
    pub lon: f64,
    pub lat: f64,
    pub depth: f64,
    pub mag: f64,
}

impl Event {
    pub fn new(lon: f64, lat: f64, depth: f64, mag: f64) -> Self {
        Self { lon, lat, depth, mag }
    }
}
