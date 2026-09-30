#!/usr/bin/env python3
"""Genera valores de referencia (ln de la mediana, phi, tau) con OpenQuake
hazardlib para los tests de paridad de tremor::gmpe.

Uso: python3 gmpe_reference.py   (requiere openquake-engine instalado)

Los escenarios y su salida están fijados en los tests de
crates/tremor-core/src/gmpe/{bssa14,ask14,montalva17}.rs — si se cambia este
script hay que regenerar esos valores.
"""
import numpy as np
from openquake.hazardlib import imt as imt_mod
from openquake.hazardlib.gsim.boore_2014 import BooreEtAl2014
from openquake.hazardlib.gsim.abrahamson_2014 import AbrahamsonEtAl2014
from openquake.hazardlib.gsim.montalva_2017 import (
    MontalvaEtAl2017SInter, MontalvaEtAl2017SSlab)

IMTS = [imt_mod.PGA(), imt_mod.PGV(), imt_mod.SA(0.3), imt_mod.SA(1.0),
        imt_mod.SA(3.0)]
IMTS_NOPGV = [imt_mod.PGA(), imt_mod.SA(0.3), imt_mod.SA(1.0), imt_mod.SA(3.0)]


def make_ctx(n, **fields):
    dtype = [(k, bool if k in ('vs30measured', 'backarc') else float)
             for k in fields]
    ctx = np.recarray(n, dtype=dtype)
    for k, v in fields.items():
        getattr(ctx, k)[:] = v
    return ctx


def run(gsim, ctx, imts, label):
    n = len(ctx)
    m = len(imts)
    mean = np.zeros((m, n))
    sig = np.zeros((m, n))
    tau = np.zeros((m, n))
    phi = np.zeros((m, n))
    gsim.compute(ctx, imts, mean, sig, tau, phi)
    print(f"# {label}")
    for i, imt in enumerate(imts):
        for j in range(n):
            print(f"{label} {imt} site{j} ln_median={mean[i, j]:.10f} "
                  f"phi={phi[i, j]:.10f} tau={tau[i, j]:.10f}")
    print()


# --- BSSA14: strike-slip (rake=0), M6.5, Rjb=20, vs30=400
#             unspecified no es alcanzable vía rake en OQ; los casos U se
#             cubren con el término e0 verificado aparte (no vía OQ).
ctx = make_ctx(2, mag=6.5, rake=0.0, rjb=[20.0, 80.0], vs30=[400.0, 760.0],
               z1pt0=-999.0)
run(BooreEtAl2014(), ctx, IMTS, "bssa14_ss_m6.5")

ctx = make_ctx(1, mag=7.5, rake=90.0, rjb=100.0, vs30=600.0, z1pt0=-999.0)
run(BooreEtAl2014(), ctx, IMTS, "bssa14_rev_m7.5")

ctx = make_ctx(1, mag=4.2, rake=-90.0, rjb=15.0, vs30=250.0, z1pt0=-999.0)
run(BooreEtAl2014(), ctx, IMTS, "bssa14_nor_m4.2")

# --- ASK14: rake=0 (SS), dip=90 y rx<0 anulan hanging wall; z1pt0=-999
#            deja el término de cuenca en cero (z1ref).
ctx = make_ctx(2, mag=6.5, rake=0.0, dip=90.0, ztor=5.0, width=12.0,
               rrup=[20.0, 90.0], rjb=[20.0, 90.0], rx=-1.0, ry0=0.0,
               vs30=[400.0, 760.0], vs30measured=False, z1pt0=-999.0)
run(AbrahamsonEtAl2014(), ctx, IMTS, "ask14_ss_m6.5_ztor5")

ctx = make_ctx(1, mag=7.8, rake=90.0, dip=90.0, ztor=0.0, width=20.0,
               rrup=60.0, rjb=60.0, rx=-1.0, ry0=0.0, vs30=270.0,
               vs30measured=True, z1pt0=-999.0)
run(AbrahamsonEtAl2014(), ctx, IMTS, "ask14_rev_m7.8_measured")

ctx = make_ctx(1, mag=4.5, rake=0.0, dip=90.0, ztor=8.0, width=8.0,
               rrup=30.0, rjb=30.0, rx=-1.0, ry0=0.0, vs30=500.0,
               vs30measured=False, z1pt0=-999.0)
run(AbrahamsonEtAl2014(), ctx, IMTS, "ask14_ss_m4.5")

# --- ASK14 hanging-wall: rx=8 < r1=15*cos(45)≈10.6 (rama T3 baja), ry0=0
ctx = make_ctx(1, mag=6.8, rake=90.0, dip=45.0, ztor=3.0, width=15.0,
               rrup=25.0, rjb=25.0, rx=8.0, ry0=0.0, vs30=400.0,
               vs30measured=False, z1pt0=-999.0)
run(AbrahamsonEtAl2014(), ctx, IMTS, "ask14_hw_low_t3")

# --- ASK14 hanging-wall: rx=50 muy más allá de r2≈31.8 (T3 se anula)
ctx = make_ctx(1, mag=6.8, rake=90.0, dip=45.0, ztor=3.0, width=15.0,
               rrup=40.0, rjb=40.0, rx=50.0, ry0=0.0, vs30=400.0,
               vs30measured=False, z1pt0=-999.0)
run(AbrahamsonEtAl2014(), ctx, IMTS, "ask14_hw_beyond_r2")

# --- ASK14 hanging-wall: rx=15 entre r1≈12.9 y r2≈38.6 (T3 rama media),
#     ry0=6 activa el taper T5.
ctx = make_ctx(1, mag=7.2, rake=90.0, dip=50.0, ztor=5.0, width=20.0,
               rrup=35.0, rjb=35.0, rx=15.0, ry0=6.0, vs30=350.0,
               vs30measured=False, z1pt0=-999.0)
run(AbrahamsonEtAl2014(), ctx, IMTS, "ask14_hw_mid_t3_ry0")

# --- Montalva 2017 interfase: forearc, M8.3 (Illapel-like)
ctx = make_ctx(3, mag=8.3, rrup=[60.0, 120.0, 300.0],
               vs30=[500.0, 400.0, 760.0], backarc=False)
run(MontalvaEtAl2017SInter(), ctx, IMTS_NOPGV, "montalva17_inter_m8.3")

ctx = make_ctx(1, mag=8.3, rrup=200.0, vs30=500.0, backarc=True)
run(MontalvaEtAl2017SInter(), ctx, IMTS_NOPGV, "montalva17_inter_backarc")

# --- Montalva 2017 intraslab: M7.0, prof. 100 km
ctx = make_ctx(2, mag=7.0, rhypo=[110.0, 200.0], hypo_depth=100.0,
               vs30=[450.0, 600.0], backarc=False)
run(MontalvaEtAl2017SSlab(), ctx, IMTS_NOPGV, "montalva17_slab_m7.0_z100")
