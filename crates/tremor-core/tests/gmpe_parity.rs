//! Paridad numérica de las GMPEs contra OpenQuake hazardlib.
//!
//! Valores generados con `validation/reference/gmpe_reference.py`
//! (openquake-engine, gsim boore_2014 / abrahamson_2014 / montalva_2017).
//! Tolerancia: 1e-8 en ln(mediana), phi y tau.
//!
//! `sadigh1997_*`: valores generados ad hoc contra
//! `openquake.hazardlib.gsim.sadigh_1997.SadighEtAl1997` (no vía
//! `gmpe_reference.py`, que no lo cubre) — mismo criterio y tolerancia.
//! Sadigh es sigma TOTAL (no separa inter/intra-evento): se compara con
//! `tau=0.0` y `phi=sigma_total`, ver docstring de `sadigh1997.rs`.

use tremor_core::gmpe::ask14::Ask14;
use tremor_core::gmpe::bssa14::Bssa14;
use tremor_core::gmpe::montalva17::Montalva17;
use tremor_core::gmpe::sadigh1997::Sadigh1997;
use tremor_core::gmpe::{FaultMechanism, Gmpe, Im, SaPeriod};

const TOL: f64 = 1e-8;

#[allow(clippy::too_many_arguments)] // funcion de test, claridad > firma corta.
fn check(g: &dyn Gmpe, im: Im, mag: f64, r: f64, vs30: f64, ln_med: f64, phi: f64, tau: f64) {
    let p = g.predict(im, mag, r, vs30);
    assert!(
        (p.ln_median - ln_med).abs() < TOL,
        "{} {:?}: ln_median {} != {}",
        g.name(),
        im,
        p.ln_median,
        ln_med
    );
    assert!((p.phi - phi).abs() < TOL, "{} {:?}: phi {} != {}", g.name(), im, p.phi, phi);
    assert!((p.tau - tau).abs() < TOL, "{} {:?}: tau {} != {}", g.name(), im, p.tau, tau);
}

const SA03: Im = Im::Sa(SaPeriod::T0_3);
const SA10: Im = Im::Sa(SaPeriod::T1_0);
const SA30: Im = Im::Sa(SaPeriod::T3_0);

#[test]
fn bssa14_strike_slip_m6_5() {
    let g = Bssa14 { mech: FaultMechanism::StrikeSlip };
    // Rjb=20, vs30=400
    check(&g, Im::Pga, 6.5, 20.0, 400.0, -1.8033663760, 0.495, 0.348);
    check(&g, Im::Pgv, 6.5, 20.0, 400.0, 2.6992310286, 0.552, 0.346);
    check(&g, SA03, 6.5, 20.0, 400.0, -0.9839397012, 0.561, 0.229);
    check(&g, SA10, 6.5, 20.0, 400.0, -1.9304710758, 0.625, 0.298);
    check(&g, SA30, 6.5, 20.0, 400.0, -3.4312079873, 0.619, 0.344);
    // Rjb=80, vs30=760
    check(&g, Im::Pga, 6.5, 80.0, 760.0, -3.6109096190, 0.495, 0.348);
    check(&g, Im::Pgv, 6.5, 80.0, 760.0, 0.7292354190, 0.552, 0.346);
    check(&g, SA03, 6.5, 80.0, 760.0, -2.8523624291, 0.561, 0.229);
    check(&g, SA10, 6.5, 80.0, 760.0, -3.9525081643, 0.625, 0.298);
    check(&g, SA30, 6.5, 80.0, 760.0, -5.4389061106, 0.619, 0.344);
}

#[test]
fn bssa14_reverse_m7_5() {
    let g = Bssa14 { mech: FaultMechanism::Reverse };
    check(&g, Im::Pga, 7.5, 100.0, 600.0, -3.1187305991, 0.495, 0.348);
    check(&g, Im::Pgv, 7.5, 100.0, 600.0, 1.5118795528, 0.552, 0.346);
    check(&g, SA03, 7.5, 100.0, 600.0, -2.4070995339, 0.561, 0.229);
    check(&g, SA10, 7.5, 100.0, 600.0, -3.3097134924, 0.625, 0.298);
    check(&g, SA30, 7.5, 100.0, 600.0, -4.4750005396, 0.619, 0.344);
}

#[test]
fn bssa14_normal_m4_2_small() {
    // Magnitud bajo Mh y phi con corrección por vs30 (250 < 300).
    let g = Bssa14 { mech: FaultMechanism::Normal };
    check(&g, Im::Pga, 4.2, 15.0, 250.0, -4.2805622822, 0.6506367595, 0.398);
    check(&g, Im::Pgv, 4.2, 15.0, 250.0, -0.6090364766, 0.5932991537, 0.401);
    check(&g, SA03, 4.2, 15.0, 250.0, -3.8767622394, 0.6433119711, 0.363);
    check(&g, SA10, 4.2, 15.0, 250.0, -5.8198723287, 0.5403247884, 0.498);
    check(&g, SA30, 4.2, 15.0, 250.0, -8.0423749963, 0.534, 0.537);
}

#[test]
fn ask14_strike_slip_m6_5_ztor5() {
    let g = Ask14 { mech: FaultMechanism::StrikeSlip, ztor_km: 5.0, ..Ask14::default() };
    // Rrup=20, vs30=400
    check(&g, Im::Pga, 6.5, 20.0, 400.0, -1.7473845664, 0.5060491273, 0.3615069016);
    check(&g, Im::Pgv, 6.5, 20.0, 400.0, 2.5766861506, 0.51, 0.38);
    check(&g, SA03, 6.5, 20.0, 400.0, -0.8631195398, 0.5742984592, 0.3802027014);
    check(&g, SA10, 6.5, 20.0, 400.0, -2.0560431690, 0.63, 0.3875);
    check(&g, SA30, 6.5, 20.0, 400.0, -3.5406863480, 0.64, 0.3875);
    // Rrup=90, vs30=760
    check(&g, Im::Pga, 6.5, 90.0, 760.0, -3.7525905935, 0.52, 0.3875);
    check(&g, Im::Pgv, 6.5, 90.0, 760.0, 0.6491485796, 0.51, 0.38);
    check(&g, SA03, 6.5, 90.0, 760.0, -3.1336682222, 0.58, 0.3875);
    check(&g, SA10, 6.5, 90.0, 760.0, -4.1122981422, 0.63, 0.3875);
    check(&g, SA30, 6.5, 90.0, 760.0, -5.5554435108, 0.64, 0.3875);
}

#[test]
fn ask14_reverse_m7_8_vs30_measured() {
    let g = Ask14 { mech: FaultMechanism::Reverse, vs30_measured: true, ..Ask14::default() };
    check(&g, Im::Pga, 7.8, 60.0, 270.0, -2.0349084629, 0.4816773313, 0.3202469671);
    check(&g, Im::Pgv, 7.8, 60.0, 270.0, 3.0184130506, 0.5095607130, 0.3791489255);
    check(&g, SA03, 7.8, 60.0, 270.0, -0.8990545095, 0.4936517849, 0.3149295825);
    check(&g, SA10, 7.8, 60.0, 270.0, -1.4831848806, 0.5571828091, 0.3499426208);
    check(&g, SA30, 7.8, 60.0, 270.0, -2.5780089883, 0.576, 0.36);
}

#[test]
fn ask14_small_magnitude_m4_5() {
    let g = Ask14 { mech: FaultMechanism::StrikeSlip, ztor_km: 8.0, ..Ask14::default() };
    check(&g, Im::Pga, 4.5, 30.0, 500.0, -4.4757554281, 0.6943871242, 0.4688757991);
    check(&g, Im::Pgv, 4.5, 30.0, 500.0, -1.1262803968, 0.624, 0.38);
    check(&g, SA03, 4.5, 30.0, 500.0, -4.0765732442, 0.70, 0.47);
    check(&g, SA10, 4.5, 30.0, 500.0, -6.0818305441, 0.61425, 0.47);
    check(&g, SA30, 4.5, 30.0, 500.0, -8.2083841325, 0.571, 0.47);
}

#[allow(clippy::too_many_arguments)] // funcion de test, claridad > firma corta.
fn check_geo(
    g: &Ask14, im: Im, mag: f64, r: f64, vs30: f64, rx: f64, ry0: f64,
    ln_med: f64, phi: f64, tau: f64,
) {
    let p = g.predict_geo(im, mag, r, vs30, rx, ry0);
    assert!(
        (p.ln_median - ln_med).abs() < TOL,
        "{:?}: ln_median {} != {}",
        im,
        p.ln_median,
        ln_med
    );
    assert!((p.phi - phi).abs() < TOL, "{:?}: phi {} != {}", im, p.phi, phi);
    assert!((p.tau - tau).abs() < TOL, "{:?}: tau {} != {}", im, p.tau, tau);
}

#[test]
fn ask14_hanging_wall_low_t3_branch() {
    // dip=45, width=15, ztor=3, rx=8 (< r1≈10.6, rama T3 baja), ry0=0.
    let g = Ask14 { mech: FaultMechanism::Reverse, ztor_km: 3.0, dip_deg: 45.0, width_km: 15.0, ..Ask14::default() };
    check_geo(&g, Im::Pga, 6.8, 25.0, 400.0, 8.0, 0.0, -1.3246654759, 0.4997446536, 0.3344982295);
    check_geo(&g, Im::Pgv, 6.8, 25.0, 400.0, 8.0, 0.0, 2.8883579190, 0.51, 0.38);
    check_geo(&g, SA03, 6.8, 25.0, 400.0, 8.0, 0.0, -0.3702030967, 0.5713603156, 0.3603876702);
    check_geo(&g, SA10, 6.8, 25.0, 400.0, 8.0, 0.0, -1.5057276565, 0.63, 0.371);
    check_geo(&g, SA30, 6.8, 25.0, 400.0, 8.0, 0.0, -3.1404502173, 0.64, 0.371);
}

#[test]
fn ask14_hanging_wall_beyond_r2_vanishes() {
    // rx=50, muy más allá de r2≈31.8: T3=0, hanging-wall se anula.
    let g = Ask14 { mech: FaultMechanism::Reverse, ztor_km: 3.0, dip_deg: 45.0, width_km: 15.0, ..Ask14::default() };
    check_geo(&g, Im::Pga, 6.8, 40.0, 400.0, 50.0, 0.0, -2.2753002734, 0.5114567619, 0.3558857667);
    check_geo(&g, Im::Pgv, 6.8, 40.0, 400.0, 50.0, 0.0, 2.2339001188, 0.51, 0.38);
    check_geo(&g, SA03, 6.8, 40.0, 400.0, 50.0, 0.0, -1.3566281705, 0.5763483244, 0.3665326617);
    check_geo(&g, SA10, 6.8, 40.0, 400.0, 50.0, 0.0, -2.3610273561, 0.63, 0.371);
    check_geo(&g, SA30, 6.8, 40.0, 400.0, 50.0, 0.0, -3.7133393375, 0.64, 0.371);
}

#[test]
fn ask14_hanging_wall_mid_t3_with_ry0_taper() {
    // dip=50, width=20, rx=15 (rama T3 media, entre r1≈12.9 y r2≈38.6),
    // ry0=6 activa el taper T5.
    let g = Ask14 { mech: FaultMechanism::Reverse, ztor_km: 5.0, dip_deg: 50.0, width_km: 20.0, ..Ask14::default() };
    check_geo(&g, Im::Pga, 7.2, 35.0, 350.0, 15.0, 6.0, -1.4372560280, 0.4953807005, 0.3166300157);
    check_geo(&g, Im::Pgv, 7.2, 35.0, 350.0, 15.0, 6.0, 2.9711374914, 0.51, 0.38);
    check_geo(&g, SA03, 7.2, 35.0, 350.0, 15.0, 6.0, -0.4235491461, 0.5559587795, 0.3309616761);
    check_geo(&g, SA10, 7.2, 35.0, 350.0, 15.0, 6.0, -1.3918500203, 0.63, 0.36);
    check_geo(&g, SA30, 7.2, 35.0, 350.0, 15.0, 6.0, -2.8934247816, 0.64, 0.36);
}

#[test]
fn montalva17_interface_m8_3() {
    let g = Montalva17::interface();
    // (Rrup, vs30): (60, 500), (120, 400), (300, 760)
    check(&g, Im::Pga, 8.3, 60.0, 500.0, -1.3390352507, 0.69118080, 0.47462209);
    check(&g, Im::Pga, 8.3, 120.0, 400.0, -2.1057830186, 0.69118080, 0.47462209);
    check(&g, Im::Pga, 8.3, 300.0, 760.0, -3.6435948140, 0.69118080, 0.47462209);
    check(&g, SA03, 8.3, 60.0, 500.0, -0.4724517899, 0.72093248, 0.42549471);
    check(&g, SA03, 8.3, 120.0, 400.0, -1.1212195622, 0.72093248, 0.42549471);
    check(&g, SA03, 8.3, 300.0, 760.0, -2.9098314968, 0.72093248, 0.42549471);
    check(&g, SA10, 8.3, 60.0, 500.0, -1.6016434395, 0.63504015, 0.50143305);
    check(&g, SA10, 8.3, 120.0, 400.0, -2.0873673194, 0.63504015, 0.50143305);
    check(&g, SA10, 8.3, 300.0, 760.0, -3.4795426800, 0.63504015, 0.50143305);
    check(&g, SA30, 8.3, 60.0, 500.0, -3.2179305415, 0.53658882, 0.50365207);
    check(&g, SA30, 8.3, 120.0, 400.0, -3.7423311620, 0.53658882, 0.50365207);
    check(&g, SA30, 8.3, 300.0, 760.0, -4.9391076840, 0.53658882, 0.50365207);
}

#[test]
fn montalva17_interface_backarc() {
    let g = Montalva17 { backarc: true, ..Montalva17::interface() };
    check(&g, Im::Pga, 8.3, 200.0, 500.0, -3.4755943426, 0.69118080, 0.47462209);
    check(&g, SA03, 8.3, 200.0, 500.0, -2.5961160767, 0.72093248, 0.42549471);
    check(&g, SA10, 8.3, 200.0, 500.0, -2.6556902780, 0.63504015, 0.50143305);
    check(&g, SA30, 8.3, 200.0, 500.0, -4.0360329120, 0.53658882, 0.50365207);
}

#[test]
fn montalva17_intraslab_m7_0_depth100() {
    let g = Montalva17::intraslab(100.0);
    // (Rhypo, vs30): (110, 450), (200, 600)
    check(&g, Im::Pga, 7.0, 110.0, 450.0, -1.6541304606, 0.69118080, 0.47462209);
    check(&g, Im::Pga, 7.0, 200.0, 600.0, -3.0740033104, 0.69118080, 0.47462209);
    check(&g, SA03, 7.0, 110.0, 450.0, -1.2808332872, 0.72093248, 0.42549471);
    check(&g, SA03, 7.0, 200.0, 600.0, -2.6706033372, 0.72093248, 0.42549471);
    check(&g, SA10, 7.0, 110.0, 450.0, -2.6980829318, 0.63504015, 0.50143305);
    check(&g, SA10, 7.0, 200.0, 600.0, -4.0369676657, 0.63504015, 0.50143305);
    check(&g, SA30, 7.0, 110.0, 450.0, -4.2841548210, 0.53658882, 0.50365207);
    check(&g, SA30, 7.0, 200.0, 600.0, -5.5235370074, 0.53658882, 0.50365207);
}

#[test]
fn sadigh1997_lowmag_ss_m6_0_r20() {
    let g = Sadigh1997 { mech: FaultMechanism::StrikeSlip };
    check(&g, Im::Pga, 6.0, 20.0, 760.0, -2.1718458650, 0.55, 0.0);
    check(&g, SA03, 6.0, 20.0, 760.0, -1.5140585789, 0.61, 0.0);
    check(&g, SA10, 6.0, 20.0, 760.0, -2.7180986429, 0.69, 0.0);
    check(&g, SA30, 6.0, 20.0, 760.0, -4.2772512449, 0.69, 0.0);
}

#[test]
fn sadigh1997_himag_reverse_m7_0_r50() {
    let g = Sadigh1997 { mech: FaultMechanism::Reverse };
    check(&g, Im::Pga, 7.0, 50.0, 800.0, -2.4339244153, 0.41, 0.0);
    check(&g, SA03, 7.0, 50.0, 800.0, -1.6037510447, 0.47, 0.0);
    check(&g, SA10, 7.0, 50.0, 800.0, -2.3747371686, 0.55, 0.0);
    check(&g, SA30, 7.0, 50.0, 800.0, -3.6205210987, 0.55, 0.0);
}

#[test]
fn sadigh1997_boundary_m6_5_reverse_rake45_r10() {
    // rake=45 es el borde inclusive de "inversa" en el paper ([45,135]).
    let g = Sadigh1997 { mech: FaultMechanism::Reverse };
    check(&g, Im::Pga, 6.5, 10.0, 900.0, -0.9815502828, 0.48, 0.0);
    check(&g, SA03, 6.5, 10.0, 900.0, -0.2693497706, 0.54, 0.0);
    check(&g, SA10, 6.5, 10.0, 900.0, -1.3679812895, 0.62, 0.0);
    check(&g, SA30, 6.5, 10.0, 900.0, -2.8674618602, 0.62, 0.0);
}

#[test]
fn sadigh1997_himag_normal_m8_0_r100() {
    let g = Sadigh1997 { mech: FaultMechanism::Normal };
    check(&g, Im::Pga, 8.0, 100.0, 1000.0, -2.8626898302, 0.38, 0.0);
    check(&g, SA03, 8.0, 100.0, 1000.0, -1.9425113827, 0.44, 0.0);
    check(&g, SA10, 8.0, 100.0, 1000.0, -2.4693140013, 0.52, 0.0);
    check(&g, SA30, 8.0, 100.0, 1000.0, -3.5288043388, 0.52, 0.0);
}
