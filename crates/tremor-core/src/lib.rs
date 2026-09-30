//! # tremor-core
//!
//! Campos de movimiento del suelo (ShakeMap): dado un evento, estima PGA/PGV/SA
//! e intensidad sobre una malla de sitios. `core` sin I/O.
//!
//! Módulos:
//! - [`gmpe`]: **kernel de GMPEs** (trait `Gmpe`; BSSA14, ASK14, Montalva 2017)
//!   — compartido con `asperity`/`fragility`.
//! - [`event`]: fuente sísmica.
//! - [`site`]: sitio y proxy topográfico de Vs30 (Wald & Allen 2007).
//! - [`distance`]: distancias fuente-sitio, puntuales y de ruptura finita.
//! - [`intensity`]: GMICE Worden et al. 2012 (movimiento → intensidad MMI).
//! - [`shakemap`]: campo mediano + condicionamiento a estaciones
//!   (bias + kriging Jayaram-Baker vía `geostat-rs`).

pub mod distance;
pub mod event;
pub mod gmpe;
pub mod intensity;
pub mod shakemap;
pub mod site;

pub use distance::Rupture;
pub use event::Event;
pub use gmpe::{FaultMechanism, GmPrediction, Gmpe, Im, SaPeriod};
pub use site::{Site, TectonicRegime};
