#!/usr/bin/env python3
"""Paridad de tremor contra un USGS ShakeMap (Atlas) arbitrario.

Flujo:
  1. Resuelve los productos del evento vía ComCat (grid.xml, stationlist.json,
     rupture.json), con caché en validation/data/<evento>/.
  2. Deriva el plano de ruptura (strike/dip/largo/ancho + centroide) desde
     rupture.json.
  3. Submuestrea la grilla USGS como sitios (lon,lat,vs30 del propio grid,
     para comparar sobre el mismo modelo de sitio).
  4. Extrae estaciones sísmicas observadas (PGA en %g → g, PGV cm/s).
  5. Corre `tremor field` (Montalva 2017 interfase, fuente finita) sin y con
     condicionamiento a estaciones.
  6. Reporta residuos ln(tremor/USGS) de PGA y diferencias de MMI.

Solo stdlib. Uso:
  python3 validation/shakemap_parity.py --event illapel2015|maule2010
  python3 validation/shakemap_parity.py --event-id <comcat_id> [--n-sites 800]
"""
import argparse
import csv
import io
import json
import math
import os
import subprocess
import sys
import urllib.request
import xml.etree.ElementTree as ET

PRESETS = {
    "illapel2015": "us20003k7a",
    "maule2010": "official20100227063411530_30",
    "iquique2014": "usc000nzvd",
}

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)


class EventProducts:
    """Resuelve y cachea los archivos del producto shakemap de un evento."""

    def __init__(self, event_id):
        self.event_id = event_id
        self.data_dir = os.path.join(HERE, "data", event_id)
        os.makedirs(self.data_dir, exist_ok=True)
        meta_path = os.path.join(self.data_dir, "comcat.json")
        if not os.path.exists(meta_path):
            url = ("https://earthquake.usgs.gov/fdsnws/event/1/query"
                   f"?eventid={event_id}&format=geojson")
            print(f"consultando ComCat para {event_id}…")
            urllib.request.urlretrieve(url, meta_path)
        with open(meta_path) as f:
            meta = json.load(f)
        self.mag = float(meta["properties"]["mag"])
        self.name = meta["properties"].get("title", event_id)
        sm = meta["properties"]["products"]["shakemap"][0]
        self.contents = {k: v["url"] for k, v in sm["contents"].items()}

    def fetch(self, name):
        path = os.path.join(self.data_dir, name)
        if not os.path.exists(path):
            url = self.contents[f"download/{name}"]
            print(f"descargando {name}…")
            urllib.request.urlretrieve(url, path)
        return path


def dist_km(lon1, lat1, lon2, lat2):
    latm = math.radians((lat1 + lat2) / 2)
    dx = math.radians(lon2 - lon1) * math.cos(latm) * 6371.0
    dy = math.radians(lat2 - lat1) * 6371.0
    return math.hypot(dx, dy)


def rupture_plane(ev):
    """Plano aproximado desde rupture.json: centroide, strike, dip, L, W."""
    with open(ev.fetch("rupture.json")) as f:
        rj = json.load(f)
    pts = []

    def walk(c):
        if isinstance(c[0], (int, float)):
            pts.append(tuple(c))
        else:
            for x in c:
                walk(x)

    for feat in rj["features"]:
        walk(feat["geometry"]["coordinates"])
    depths = [p[2] for p in pts]
    dmin, dmax = min(depths), max(depths)
    tol = max(2.0, 0.1 * (dmax - dmin))
    top = [p for p in pts if p[2] - dmin < tol]
    bot = [p for p in pts if dmax - p[2] < tol]
    # Extremos del borde superior = par de puntos top más separados.
    best = (0.0, top[0], top[0])
    for i, a in enumerate(top):
        for b in top[i + 1:]:
            d = dist_km(a[0], a[1], b[0], b[1])
            if d > best[0]:
                best = (d, a, b)
    length, a, b = best
    latm = math.radians((a[1] + b[1]) / 2)
    dx = math.radians(b[0] - a[0]) * math.cos(latm) * 6371.0
    dy = math.radians(b[1] - a[1]) * 6371.0
    strike = math.degrees(math.atan2(dx, dy)) % 360.0
    # Ancho y manteo desde el centro del borde superior al del inferior.
    tc = (sum(p[0] for p in top) / len(top), sum(p[1] for p in top) / len(top))
    bc = (sum(p[0] for p in bot) / len(bot), sum(p[1] for p in bot) / len(bot))
    horiz = dist_km(tc[0], tc[1], bc[0], bc[1])
    dz = dmax - dmin
    dip = math.degrees(math.atan2(dz, horiz))
    width = math.hypot(horiz, dz)
    # El manteo debe quedar a la derecha del rumbo; si no, invertir rumbo.
    dipdir_e = math.radians(bc[0] - tc[0]) * math.cos(latm) * 6371.0
    dipdir_n = math.radians(bc[1] - tc[1]) * 6371.0
    sk = math.radians(strike)
    cross = math.sin(sk) * dipdir_n - math.cos(sk) * dipdir_e
    if cross > 0:
        strike = (strike + 180.0) % 360.0
    clon = (tc[0] + bc[0]) / 2
    clat = (tc[1] + bc[1]) / 2
    cdepth = (dmin + dmax) / 2
    return dict(strike=strike, dip=dip, length=length, width=width,
                lon=clon, lat=clat, depth=cdepth)


def parse_grid(ev, n_sites):
    ns = {"sm": "http://earthquake.usgs.gov/eqcenter/shakemap"}
    root = ET.parse(ev.fetch("grid.xml")).getroot()
    fields = {}
    for gf in root.findall("sm:grid_field", ns):
        fields[gf.attrib["name"].upper()] = int(gf.attrib["index"]) - 1
    rows = [ln.split() for ln in
            root.find("sm:grid_data", ns).text.strip().splitlines()]
    idx_lon, idx_lat = fields["LON"], fields["LAT"]
    idx_pga, idx_mmi = fields["PGA"], fields["MMI"]
    idx_pgv = fields.get("PGV")
    idx_vs = fields.get("SVEL")
    step = max(1, len(rows) // n_sites)
    grid = []
    for r in rows[::step]:
        grid.append(dict(
            lon=float(r[idx_lon]), lat=float(r[idx_lat]),
            pga_g=float(r[idx_pga]) / 100.0,   # %g → g
            pgv=float(r[idx_pgv]) if idx_pgv is not None else None,
            mmi=float(r[idx_mmi]),
            vs30=float(r[idx_vs]) if idx_vs is not None else 760.0,
        ))
    return grid


def _peak_amplitude(props, name):
    """Amplitud pico no flageada de los canales (convención ShakeMap:
    flag '0' o vacío = dato bueno). Devuelve None si no hay dato limpio."""
    best = None
    for ch in props.get("channels", []):
        for amp in ch.get("amplitudes", []):
            if amp.get("name") != name:
                continue
            v = amp.get("value")
            if v in (None, "null"):
                continue
            if str(amp.get("flag") or "0") not in ("0", ""):
                continue
            v = float(v)
            best = v if best is None else max(best, v)
    return best


def parse_stations(ev, grid):
    with open(ev.fetch("stationlist.json")) as f:
        sl = json.load(f)
    stations = []
    for feat in sl["features"]:
        p = feat["properties"]
        if p.get("station_type") != "seismic":
            continue
        pga = p.get("pga")       # %g
        if pga in (None, "null"):
            pga = _peak_amplitude(p, "pga")
        pgv = p.get("pgv")       # cm/s
        if pgv in (None, "null"):
            pgv = _peak_amplitude(p, "pgv")
        if pga is None or float(pga) <= 0:
            continue
        lon, lat = feat["geometry"]["coordinates"][:2]
        vs30 = p.get("vs30")
        if not vs30:
            near = min(grid, key=lambda g: (g["lon"] - lon) ** 2 + (g["lat"] - lat) ** 2)
            vs30 = near["vs30"]
        stations.append(dict(
            lon=lon, lat=lat, vs30=float(vs30),
            pga_g=float(pga) / 100.0,
            pgv=float(pgv) if pgv is not None else None,
        ))
    return stations


def write_csvs(ev, grid, stations):
    sites_csv = os.path.join(ev.data_dir, "sites.csv")
    with open(sites_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["lon", "lat", "vs30"])
        for g in grid:
            w.writerow([g["lon"], g["lat"], g["vs30"]])
    st_csv = os.path.join(ev.data_dir, "stations.csv")
    with open(st_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["lon", "lat", "vs30", "pga_g", "pgv_cms"])
        for s in stations:
            w.writerow([s["lon"], s["lat"], s["vs30"], s["pga_g"],
                        s["pgv"] if s["pgv"] is not None else ""])
    return sites_csv, st_csv


def station_residuals(ev, plane, stations):
    """Bias del campo MEDIANO contra las observaciones de estación:
    mide la GMPE contra la realidad, independiente del grid del Atlas."""
    tmp = os.path.join(ev.data_dir, "st_sites.csv")
    with open(tmp, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["lon", "lat", "vs30"])
        for s in stations:
            w.writerow([s["lon"], s["lat"], s["vs30"]])
    preds = run_tremor(ev, plane, tmp)
    res = [math.log(s["pga_g"] / p["pga_g"]) for s, p in zip(stations, preds)]
    n = len(res)
    mu = sum(res) / n
    sd = math.sqrt(sum((x - mu) ** 2 for x in res) / n)
    print(f"\n== Mediano vs observaciones de estación (n={n})")
    print(f"  PGA  ln(obs/tremor): bias {mu:+.3f} (factor {math.exp(mu):.2f}), std {sd:.3f}")


def run_tremor(ev, plane, sites_csv, stations_csv=None):
    exe = os.path.join(REPO, "target", "release", "tremor")
    if not os.path.exists(exe):
        subprocess.run(["cargo", "build", "--release"], cwd=REPO, check=True)
    cmd = [exe, "field", f"{plane['lon']}", f"{plane['lat']}",
           f"{plane['depth']}", f"{ev.mag}", sites_csv,
           "--gmpe", "montalva-inter",
           "--rupture", f"{plane['strike']:.1f},{plane['dip']:.1f},"
                        f"{plane['length']:.0f},{plane['width']:.0f}",
           "--csv"]
    if stations_csv:
        cmd += ["--stations", stations_csv]
    out = subprocess.run(cmd, capture_output=True, text=True, check=True)
    return [dict(pga_g=float(r["pga_g"]), mmi=float(r["mmi"]))
            for r in csv.DictReader(io.StringIO(out.stdout))]


def stats(label, grid, results):
    ln_res = [math.log(r["pga_g"] / g["pga_g"])
              for g, r in zip(grid, results) if g["pga_g"] > 0]
    mmi_diff = [r["mmi"] - g["mmi"] for g, r in zip(grid, results)]
    n = len(ln_res)
    bias = sum(ln_res) / n
    std = math.sqrt(sum((x - bias) ** 2 for x in ln_res) / n)
    mae_mmi = sum(abs(d) for d in mmi_diff) / len(mmi_diff)
    bias_mmi = sum(mmi_diff) / len(mmi_diff)
    print(f"\n== {label} (n={n})")
    print(f"  PGA  ln(tremor/USGS): bias {bias:+.3f} (factor {math.exp(bias):.2f}), "
          f"std {std:.3f}")
    print(f"  MMI  bias {bias_mmi:+.2f}, MAE {mae_mmi:.2f}")
    return dict(bias=bias, std=std, mae_mmi=mae_mmi)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--event", choices=sorted(PRESETS), help="preset de evento")
    ap.add_argument("--event-id", help="ID ComCat arbitrario")
    ap.add_argument("--n-sites", type=int, default=800)
    args = ap.parse_args()
    if not args.event and not args.event_id:
        ap.error("indicar --event <preset> o --event-id <id>")
    event_id = args.event_id or PRESETS[args.event]

    ev = EventProducts(event_id)
    print(f"evento: {ev.name} (M{ev.mag})")
    plane = rupture_plane(ev)
    print(f"plano de ruptura ≈ strike {plane['strike']:.0f}°, dip {plane['dip']:.0f}°, "
          f"L {plane['length']:.0f} km, W {plane['width']:.0f} km, "
          f"centroide ({plane['lon']:.2f}, {plane['lat']:.2f}) z {plane['depth']:.0f} km")

    grid = parse_grid(ev, args.n_sites)
    stations = parse_stations(ev, grid)
    print(f"{len(grid)} sitios de grilla, {len(stations)} estaciones sísmicas con PGA")
    sites_csv, st_csv = write_csvs(ev, grid, stations)

    median = run_tremor(ev, plane, sites_csv)
    s1 = stats("Campo mediano (Montalva 2017 interfase)", grid, median)

    if not stations:
        print("\nSin estaciones instrumentales utilizables en este producto")
        print("(p. ej. Maule 2010: el Atlas flageó todas y condicionó con datos")
        print("macrosísmicos). Se reporta solo la paridad del campo mediano.")
        return 0

    station_residuals(ev, plane, stations)

    conditioned = run_tremor(ev, plane, sites_csv, st_csv)
    s2 = stats("Condicionado a estaciones", grid, conditioned)

    print("\nEl grid USGS está a su vez condicionado a estaciones; el campo")
    print("condicionado de tremor debería acercarse más que el mediano puro.")
    ok = s2["std"] <= s1["std"] + 0.05 and abs(s2["bias"]) <= abs(s1["bias"]) + 0.05
    print("RESULTADO:", "OK — el condicionamiento acerca tremor al ShakeMap USGS"
          if ok else "REVISAR — el condicionamiento no mejoró la paridad")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
