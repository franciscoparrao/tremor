//! CLI de tremor.
//!
//! Subcomandos:
//!
//! ```text
//! tremor field <lon> <lat> <depth_km> <mag> <sites.csv> [opciones]
//!     --gmpe <bssa14|ask14|montalva-inter|montalva-slab>   (default: bssa14)
//!     --stations <csv>     condiciona el campo (lon,lat,vs30,pga_g,pgv_cms,mmi;
//!                          pga_g/pgv_cms/mmi opcionales, columna vacía = sin dato;
//!                          fila macrosísmica pura: solo mmi, p. ej. "...,,,7.5")
//!     --rupture s,d,l,w    plano finito: strike,dip,largo_km,ancho_km
//!                          centrado en el hipocentro (Rjb/Rrup reales)
//!     --sa <periodos>      columnas SA(T) en g, p. ej. "0.3,1.0,3.0"
//!                          (mediana; el GMICE no define MMI desde SA)
//!     --csv                salida CSV (lon,lat,pga_g,pgv_cms,mmi[,sa_T...])
//!     --clustered-vs30     correlación Jayaram-Baker caso 2
//!
//! tremor vs30 <dem.tif> <salida.tif> [opciones]
//!     --stable             régimen continente estable (default: activo)
//!     --epsg <code>        fija el CRS del DEM (p. ej. 4326)
//!     --z-factor <f>       factor de escala vertical del DEM
//! ```
//!
//! `sites.csv`: columnas `lon,lat,vs30` (con o sin encabezado).
//! La forma antigua `tremor <lon> <lat> <depth> <mag> <sites.csv>` sigue
//! funcionando como alias de `field`.

use std::env;
use std::fs;
use std::process::ExitCode;

use surtgis_algorithms::terrain::{slope, SlopeParams, SlopeUnits};
use surtgis_core::crs::CRS;
use surtgis_core::io::{read_geotiff, write_geotiff};
use surtgis_core::Raster;
use tremor_core::gmpe::ask14::Ask14;
use tremor_core::gmpe::bssa14::Bssa14;
use tremor_core::gmpe::montalva17::Montalva17;
use tremor_core::distance::Rupture;
use tremor_core::gmpe::{Gmpe, Im, SaPeriod};
use tremor_core::shakemap::{
    self, ConditioningConfig, DistanceMetric, Source, Station,
};
use tremor_core::site::{vs30_from_slope, TectonicRegime};
use tremor_core::{Event, Site};

/// Parsea "0.3,1.0,3.0" a los períodos discretos que soporta el kernel
/// (los de las tablas de coeficientes: 0.3, 1.0, 3.0 s).
fn parse_sa_periods(spec: &str) -> Option<Vec<SaPeriod>> {
    spec.split(',')
        .map(|p| {
            let t: f64 = p.trim().parse().ok()?;
            match t {
                t if (t - 0.3).abs() < 1e-9 => Some(SaPeriod::T0_3),
                t if (t - 1.0).abs() < 1e-9 => Some(SaPeriod::T1_0),
                t if (t - 3.0).abs() < 1e-9 => Some(SaPeriod::T3_0),
                _ => None,
            }
        })
        .collect()
}

fn parse_sites(text: &str) -> Vec<Site> {
    let mut sites = Vec::new();
    for (i, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split(',').map(|s| s.trim()).collect();
        if cols.len() < 3 {
            continue;
        }
        let parsed: Option<Vec<f64>> = cols.iter().take(3).map(|c| c.parse::<f64>().ok()).collect();
        match parsed {
            Some(v) => sites.push(Site::new(v[0], v[1], v[2])),
            None => {
                if i != 0 {
                    eprintln!("aviso: fila {} ilegible, se omite", i + 1);
                }
            }
        }
    }
    sites
}

/// `lon,lat,vs30,pga_g,pgv_cms,mmi` — `pga_g`/`pgv_cms`/`mmi` opcionales
/// (columna vacía = sin observación). Una fila macrosísmica pura (reporte
/// "sentido" DYFI/SSN sin acelerógrafo) deja `pga_g`/`pgv_cms` vacíos y solo
/// completa `mmi`, p. ej. `-71.3,-33.4,400,,,7.5`.
fn parse_stations(text: &str) -> Vec<Station> {
    let mut stations = Vec::new();
    for (i, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split(',').map(|s| s.trim()).collect();
        if cols.len() < 4 {
            continue;
        }
        let (lon, lat, vs30) = match (cols[0].parse::<f64>(), cols[1].parse::<f64>(), cols[2].parse::<f64>()) {
            (Ok(lon), Ok(lat), Ok(vs30)) => (lon, lat, vs30),
            _ => {
                if i != 0 {
                    eprintln!("aviso: estación fila {} ilegible, se omite", i + 1);
                }
                continue;
            }
        };
        let opt = |c: Option<&&str>| c.filter(|s| !s.is_empty()).and_then(|s| s.parse::<f64>().ok());
        let pga_g = opt(cols.get(3));
        let pgv_cms = opt(cols.get(4));
        let mmi = opt(cols.get(5));
        if pga_g.is_none() && pgv_cms.is_none() && mmi.is_none() {
            eprintln!("aviso: estación fila {} sin observaciones (pga_g/pgv_cms/mmi), se omite", i + 1);
            continue;
        }
        stations.push(Station { site: Site::new(lon, lat, vs30), pga_g, pgv_cms, mmi });
    }
    stations
}

struct FieldArgs {
    event: Event,
    sites_path: String,
    gmpe: String,
    stations_path: Option<String>,
    clustered: bool,
    /// strike,dip,largo_km,ancho_km — plano centrado en el hipocentro.
    rupture: Option<[f64; 4]>,
    csv: bool,
    sa_periods: Vec<SaPeriod>,
}

fn field_cmd(args: FieldArgs) -> ExitCode {
    let text = match fs::read_to_string(&args.sites_path) {
        Ok(t) => t,
        Err(e) => {
            eprintln!("Error leyendo {}: {}", args.sites_path, e);
            return ExitCode::from(1);
        }
    };
    let sites = parse_sites(&text);
    if sites.is_empty() {
        eprintln!("Sin sitios legibles.");
        return ExitCode::from(1);
    }
    let stations = match &args.stations_path {
        Some(p) => match fs::read_to_string(p) {
            Ok(t) => parse_stations(&t),
            Err(e) => {
                eprintln!("Error leyendo {}: {}", p, e);
                return ExitCode::from(1);
            }
        },
        None => Vec::new(),
    };

    let ev = args.event;
    let rupture = args.rupture.map(|[strike, dip, length, width]| {
        Rupture::from_hypocenter(&ev, strike, dip, length, width)
    });
    let source = match &rupture {
        Some(r) => Source::Finite(r),
        None => Source::Point,
    };
    match args.gmpe.as_str() {
        "bssa14" => run_field(
            &Bssa14::default(), DistanceMetric::Rjb, &ev, source, &sites, &stations, &args,
        ),
        "ask14" => {
            // Con ruptura finita se activa el hanging-wall (dip/width reales);
            // sin ella, Ztor ≈ profundidad hipocentral y dip=90° lo anula.
            let g = match &rupture {
                Some(r) => Ask14 {
                    ztor_km: r.ztor_km,
                    dip_deg: r.dip_deg,
                    width_km: r.width_km,
                    ..Ask14::default()
                },
                None => Ask14 { ztor_km: ev.depth.min(20.0), ..Ask14::default() },
            };
            run_field(&g, DistanceMetric::Rrup, &ev, source, &sites, &stations, &args)
        }
        "montalva-inter" => run_field(
            &Montalva17::interface(), DistanceMetric::Rrup, &ev, source, &sites, &stations, &args,
        ),
        "montalva-slab" => run_field(
            &Montalva17::intraslab(ev.depth), DistanceMetric::Rhypo, &ev, source, &sites,
            &stations, &args,
        ),
        other => {
            eprintln!("GMPE desconocida: {other} (usar bssa14|ask14|montalva-inter|montalva-slab)");
            return ExitCode::from(2);
        }
    }
    ExitCode::SUCCESS
}

fn run_field<G: Gmpe>(
    gmpe: &G,
    metric: DistanceMetric,
    ev: &Event,
    source: Source<'_>,
    sites: &[Site],
    stations: &[Station],
    args: &FieldArgs,
) {
    let mut field = shakemap::median_field_from(gmpe, ev, source, metric, sites);
    let conditioned = !stations.is_empty();
    if conditioned {
        shakemap::condition_to_stations(
            gmpe, ev, source, metric, sites, &mut field, stations,
            ConditioningConfig { clustered_vs30: args.clustered },
        );
    }

    // SA es mediana pura: el GMICE de Worden 2012 no define MMI desde SA,
    // y el condicionamiento a estaciones no cubre observaciones de SA en V1.
    let mut sa_fields: Vec<(SaPeriod, Vec<f64>)> = Vec::new();
    for &period in &args.sa_periods {
        let im = Im::Sa(period);
        if !gmpe.supports(im) {
            eprintln!("aviso: {} no define SA({:.1}s), se omite", gmpe.name(), period.seconds());
            continue;
        }
        sa_fields.push((period, shakemap::im_median_field(gmpe, ev, source, metric, im, sites)));
    }

    if args.csv {
        print!("lon,lat,pga_g,pgv_cms,mmi,sigma_ln_pga,sigma_ln_pgv");
        for (period, _) in &sa_fields {
            print!(",sa_{:.1}_g", period.seconds());
        }
        println!();
        for (i, (s, r)) in sites.iter().zip(&field).enumerate() {
            let pgv = r.pgv_cms.map_or(String::new(), |v| format!("{v:.6}"));
            let sigma_pgv = r.ln_sigma_pgv.map_or(String::new(), |v| format!("{v:.6}"));
            print!(
                "{},{},{:.6},{},{:.3},{:.6},{}",
                s.lon, s.lat, r.pga_g, pgv, r.mmi, r.ln_sigma_pga, sigma_pgv
            );
            for (_, vals) in &sa_fields {
                print!(",{:.6}", vals[i]);
            }
            println!();
        }
        return;
    }
    println!(
        "tremor — {} ({})",
        gmpe.name(),
        if conditioned { "condicionado a estaciones" } else { "campo mediano" }
    );
    println!("evento: M{:.1} @ ({:.3}, {:.3}) prof {:.0} km", ev.mag, ev.lon, ev.lat, ev.depth);
    print!("{:>10} {:>10} {:>9} {:>10} {:>6} {:>7}", "lon", "lat", "PGA(g)", "PGV(cm/s)", "MMI", "σlnPGA");
    for (period, _) in &sa_fields {
        print!(" {:>9}", format!("SA{:.1}(g)", period.seconds()));
    }
    println!();
    for (i, (s, r)) in sites.iter().zip(&field).enumerate() {
        let pgv = r.pgv_cms.map_or("-".to_string(), |v| format!("{v:.2}"));
        print!(
            "{:>10.3} {:>10.3} {:>9.4} {:>10} {:>6.1} {:>7.3}",
            s.lon, s.lat, r.pga_g, pgv, r.mmi, r.ln_sigma_pga
        );
        for (_, vals) in &sa_fields {
            print!(" {:>9.4}", vals[i]);
        }
        println!();
    }
}

fn vs30_cmd(dem_path: &str, out_path: &str, regime: TectonicRegime, epsg: Option<u32>, z_factor: f64) -> ExitCode {
    let mut dem: Raster<f64> = match read_geotiff(dem_path, None) {
        Ok(r) => r,
        Err(e) => {
            eprintln!("Error leyendo DEM {}: {}", dem_path, e);
            return ExitCode::from(1);
        }
    };
    if let Some(code) = epsg {
        dem.set_crs(Some(CRS::from_epsg(code)));
    }
    // `SlopeParams` es `#[non_exhaustive]` en surtgis: se construye desde
    // `default()` y se asignan los campos (mismo patrón que surtgis-gui y
    // surtgis-python). Así, campos nuevos aguas arriba no rompen el build.
    let mut params = SlopeParams::default();
    params.units = SlopeUnits::Percent;
    params.z_factor = z_factor;
    let slope_r = match slope(&dem, params) {
        Ok(r) => r,
        Err(e) => {
            eprintln!("Error calculando pendiente: {}", e);
            return ExitCode::from(1);
        }
    };
    let mut vs30 = slope_r;
    for v in vs30.data_mut().iter_mut() {
        if v.is_nan() {
            continue; // nodata se propaga
        }
        *v = vs30_from_slope(*v / 100.0, regime);
    }
    if let Err(e) = write_geotiff(&vs30, out_path, None) {
        eprintln!("Error escribiendo {}: {}", out_path, e);
        return ExitCode::from(1);
    }
    let (rows, cols) = vs30.shape();
    println!("Vs30 escrito en {out_path} ({rows}x{cols}, régimen {:?})", regime);
    ExitCode::SUCCESS
}

fn usage() -> ExitCode {
    eprintln!(
        "Uso:\n  tremor field <lon> <lat> <depth_km> <mag> <sites.csv> \
         [--gmpe <nombre>] [--stations <csv>] [--rupture s,d,l,w] \
         [--sa 0.3,1.0,3.0] [--csv] [--clustered-vs30]\n  \
         tremor vs30 <dem.tif> <salida.tif> [--stable] [--epsg <code>] [--z-factor <f>]"
    );
    ExitCode::from(2)
}

fn main() -> ExitCode {
    let a: Vec<String> = env::args().collect();
    if a.len() < 2 {
        return usage();
    }

    // Alias retrocompatible: `tremor <lon> ...` == `tremor field <lon> ...`.
    let (cmd, rest): (&str, &[String]) = if a[1].parse::<f64>().is_ok() {
        ("field", &a[1..])
    } else {
        (a[1].as_str(), &a[2..])
    };

    match cmd {
        "field" => {
            if rest.len() < 5 {
                return usage();
            }
            let nums: Option<Vec<f64>> = rest[..4].iter().map(|x| x.parse::<f64>().ok()).collect();
            let Some(v) = nums else {
                eprintln!("Error: lon/lat/depth/mag deben ser números.");
                return ExitCode::from(2);
            };
            let mut args = FieldArgs {
                event: Event::new(v[0], v[1], v[2], v[3]),
                sites_path: rest[4].clone(),
                gmpe: "bssa14".to_string(),
                stations_path: None,
                clustered: false,
                rupture: None,
                csv: false,
                sa_periods: Vec::new(),
            };
            let mut i = 5;
            while i < rest.len() {
                match rest[i].as_str() {
                    "--gmpe" if i + 1 < rest.len() => {
                        args.gmpe = rest[i + 1].clone();
                        i += 2;
                    }
                    "--stations" if i + 1 < rest.len() => {
                        args.stations_path = Some(rest[i + 1].clone());
                        i += 2;
                    }
                    "--rupture" if i + 1 < rest.len() => {
                        let parts: Option<Vec<f64>> =
                            rest[i + 1].split(',').map(|p| p.trim().parse::<f64>().ok()).collect();
                        match parts.as_deref() {
                            Some([s, d, l, w]) => args.rupture = Some([*s, *d, *l, *w]),
                            _ => {
                                eprintln!("--rupture espera strike,dip,largo_km,ancho_km");
                                return ExitCode::from(2);
                            }
                        }
                        i += 2;
                    }
                    "--sa" if i + 1 < rest.len() => {
                        match parse_sa_periods(&rest[i + 1]) {
                            Some(periods) => args.sa_periods = periods,
                            None => {
                                eprintln!(
                                    "--sa espera períodos soportados separados por coma (0.3, 1.0, 3.0)"
                                );
                                return ExitCode::from(2);
                            }
                        }
                        i += 2;
                    }
                    "--csv" => {
                        args.csv = true;
                        i += 1;
                    }
                    "--clustered-vs30" => {
                        args.clustered = true;
                        i += 1;
                    }
                    other => {
                        eprintln!("Opción desconocida: {other}");
                        return usage();
                    }
                }
            }
            field_cmd(args)
        }
        "vs30" => {
            if rest.len() < 2 {
                return usage();
            }
            let mut regime = TectonicRegime::Active;
            let mut epsg = None;
            let mut z_factor = 1.0;
            let mut i = 2;
            while i < rest.len() {
                match rest[i].as_str() {
                    "--stable" => {
                        regime = TectonicRegime::Stable;
                        i += 1;
                    }
                    "--epsg" if i + 1 < rest.len() => {
                        epsg = rest[i + 1].parse::<u32>().ok();
                        if epsg.is_none() {
                            eprintln!("--epsg debe ser un código numérico");
                            return ExitCode::from(2);
                        }
                        i += 2;
                    }
                    "--z-factor" if i + 1 < rest.len() => {
                        match rest[i + 1].parse::<f64>() {
                            Ok(f) => z_factor = f,
                            Err(_) => {
                                eprintln!("--z-factor debe ser numérico");
                                return ExitCode::from(2);
                            }
                        }
                        i += 2;
                    }
                    other => {
                        eprintln!("Opción desconocida: {other}");
                        return usage();
                    }
                }
            }
            vs30_cmd(&rest[0], &rest[1], regime, epsg, z_factor)
        }
        _ => usage(),
    }
}
