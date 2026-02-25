#!/usr/bin/env python3
import argparse
import math
from pathlib import Path
import cadquery as cq


def calculate_theoretical_pressure_drop(args):
    """
    Berechnet theoretische Kennzahlen basierend auf der Martin-Korrelation (1996).
    Dient als Reality-Check für SPH-Ergebnisse.
    """
    rho = 1000.0  # Dichte Wasser [kg/m3]
    mu = 0.001    # Dynamische Viskosität [Pa*s]
    
    # 1. Geometrische Kenngrößen
    # Der hydraulische Durchmesser für Plattenwärmetauscher ist ca. 2 * gap
    dh = 2 * args.gap
    beta = math.radians(args.angle_deg + args.angle_delta) # Chevron-Winkel
    
    # Wir nehmen eine Test-Geschwindigkeit von 0.1 m/s an (typisch für PHE)
    v_test = 0.1 
    re = (rho * v_test * dh) / mu
    
    # 2. Reibungsfaktor f nach Martin (vereinfacht für laminaren Trend)
    # Ein steilerer Chevron-Winkel erhöht den Widerstand deutlich.
    # factor_beta simuliert den Einfluss des Winkels auf die Umwegleitung
    factor_beta = math.exp(0.6 * math.sin(2 * beta)) 
    
    if re > 0:
        f_lit = (64 / re) * factor_beta # Laminarer Grundterm
        dp = f_lit * (args.L / dh) * (rho * v_test**2 / 2)
    else:
        f_lit, dp = 0, 0
    
    print("\n" + "="*45)
    print(" LITERATUR-CHECK (Martin Korrelation)")
    print(f" Reynolds-Zahl (bei {v_test} m/s): {re:.2f}")
    print(f" Hydraulischer Durchmesser Dh:   {dh*1000:.2f} mm")
    print(f" Theor. Reibungsfaktor f:       {f_lit:.4f}")
    print(f" Theor. Druckverlust dP:        {dp:.2f} Pa")
    print("="*45 + "\n")

# ---------- Geometrie-Hilfsfunktionen ----------

def _clip_line_to_rect_through_center(ang_rad, L, W, offset_n):
    dx, dy = math.cos(ang_rad), math.sin(ang_rad)
    nx, ny = -dy, dx
    x0, y0 = offset_n * nx, offset_n * ny
    t_hits = []
    if abs(dx) > 1e-12:
        for x_edge in (-L/2, L/2):
            t = (x_edge - x0) / dx
            y = y0 + t * dy
            if -W/2 - 1e-9 <= y <= W/2 + 1e-9: t_hits.append(t)
    if abs(dy) > 1e-12:
        for y_edge in (-W/2, W/2):
            t = (y_edge - y0) / dy
            x = x0 + t * dx
            if -L/2 - 1e-9 <= x <= L/2 + 1e-9: t_hits.append(t)
    if len(t_hits) < 2: return None, None
    t_hits.sort()
    return (x0 + t_hits[0] * dx, y0 + t_hits[0] * dy), (x0 + t_hits[-1] * dx, y0 + t_hits[-1] * dy)

def _make_single_rib_sweep(p1, p2, z0, rib_base, rib_h, invert):
    if p1 is None or p2 is None: return None
    path = cq.Workplane("XY").workplane(offset=z0).moveTo(p1[0], p1[1]).lineTo(p2[0], p2[1]).wire()
    vx, vy = (p2[0] - p1[0]), (p2[1] - p1[1])
    vlen = math.hypot(vx, vy)
    vx, vy = vx / vlen, vy / vlen
    nx, ny = -vy, vx
    origin = cq.Vector(p1[0], p1[1], z0)
    pl = cq.Plane(origin=origin, xDir=cq.Vector(nx, ny, 0), normal=cq.Vector(vx, vy, 0))
    
    top_w = rib_base * 0.2 
    sign = -1.0 if invert else 1.0
    prof = (
        cq.Workplane(pl)
        .moveTo(-rib_base / 2, 0)
        .lineTo(rib_base / 2, 0)
        .lineTo(top_w / 2, sign * rib_h)
        .lineTo(-top_w / 2, sign * rib_h)
        .close()
    )
    return prof.sweep(path, isFrenet=True).val()

def make_chevron_plate(L, W, t, rib_h, rib_base, rib_pitch, angle_deg, angle_delta=0.0, top_ribs=True, bottom_ribs=True):
    ang = math.radians(angle_deg + angle_delta)
    plate_base = cq.Workplane("XY").box(L, W, t)
    z_top, z_bot = t/2, -t/2
    
    needed_margin = (max(L, W))
    offsets = [(-needed_margin) + i * rib_pitch for i in range(int((2*needed_margin)/rib_pitch) + 2)]
    
    left_half = cq.Workplane("XY").box(L/2, W, t*20).translate((-L/4, 0, 0))
    right_half = cq.Workplane("XY").box(L/2, W, t*20).translate((L/4, 0, 0))
    
    ribs = []
    for off in offsets:
        p1L, p2L = _clip_line_to_rect_through_center(+ang, L, W, off)
        p1R, p2R = _clip_line_to_rect_through_center(-ang, L, W, off)
        
        if top_ribs:
            if p1L: ribs.append(cq.Workplane(obj=_make_single_rib_sweep(p1L, p2L, z_top, rib_base, rib_h, False)).intersect(left_half).val())
            if p1R: ribs.append(cq.Workplane(obj=_make_single_rib_sweep(p1R, p2R, z_top, rib_base, rib_h, False)).intersect(right_half).val())
        if bottom_ribs:
            if p1L: ribs.append(cq.Workplane(obj=_make_single_rib_sweep(p1L, p2L, z_bot, rib_base, rib_h, True)).intersect(left_half).val())
            if p1R: ribs.append(cq.Workplane(obj=_make_single_rib_sweep(p1R, p2R, z_bot, rib_base, rib_h, True)).intersect(right_half).val())
            
    ribs = [r for r in ribs if r is not None]
    combined_ribs = cq.Compound.makeCompound(ribs)
    return plate_base.union(cq.Workplane(obj=combined_ribs))

# ---------- Main Execution ----------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out_step", default="simulation_model_v7.step")
    ap.add_argument("--L", type=float, default=0.15)
    ap.add_argument("--W", type=float, default=0.30)
    ap.add_argument("--t", type=float, default=0.002)
    ap.add_argument("--rib_h", type=float, default=0.004)
    ap.add_argument("--rib_base", type=float, default=0.006)
    ap.add_argument("--rib_pitch", type=float, default=0.012)
    ap.add_argument("--angle_deg", type=float, default=35.0)
    ap.add_argument("--angle_delta", type=float, default=20.0)
    args = ap.parse_args()

    # --- SPH-Optimierung: Gap-Berechnung ---
    # Damit sich die Rippen berühren, muss der Abstand (Gap) zwischen 
    # den Plattenmitten genau t + 2*rib_h sein.
    # Wir ziehen 0.1mm ab (overlap), um eine stabile Verschmelzung zu garantieren.
    overlap = 0.0001 
    args.gap = (2 * args.rib_h) - overlap

    # 1. Platten generieren
    plateA = make_chevron_plate(args.L, args.W, args.t, args.rib_h, args.rib_base, args.rib_pitch, args.angle_deg, args.angle_delta, True, False)
    plateB = make_chevron_plate(args.L, args.W, args.t, args.rib_h, args.rib_base, args.rib_pitch, args.angle_deg, args.angle_delta, False, True).rotate((0,0,0),(0,0,1),180)
    
    # Verschiebung basierend auf der berechneten Gap
    dz = (args.t + args.gap) / 2.0
    plateA = plateA.translate((0, 0, -dz))
    plateB = plateB.translate((0, 0, +dz))

    # 2. Robustes Gehäuse
    wall_thick = 0.01
    port_len = 0.04
    
    # Höhe so bemessen, dass sie den gesamten Plattenstapel umschließt
    total_h = args.gap + 2 * args.t 
    outer_L = args.L + 2 * wall_thick
    outer_W = args.W + 2 * port_len
    
    casing = cq.Workplane("XY").box(outer_L, outer_W, total_h)
    
    # Innenraum ausschneiden (so breit wie die Platten, so hoch wie der Strömungskanal)
    # Die Höhe des Ausschnitts ist exakt der Gap zwischen den Plattenbasen
    inner_cutout = cq.Workplane("XY").box(args.L, outer_W + 0.01, args.gap)
    hollow_casing = casing.cut(inner_cutout)

    # 3. Finaler Zusammenbau per Union
    print(f"Berechneter Gap: {args.gap:.5f} m (Rippen-Kontakt garantiert)")
    print("Verschmelze Geometrie...")
    model = hollow_casing.union(plateA).union(plateB)

    # 4. Export
    out_step = Path(args.out_step)
    out_stl = out_step.with_suffix(".stl")
    
    cq.exporters.export(model, str(out_step))
    cq.exporters.export(model, str(out_stl), tolerance=0.001, angularTolerance=0.1)
    
    print(f"\n[ERFOLG]")
    print(f"STL: {out_stl}")
    print(f"Die Lücke wurde geschlossen. Die Rippen berühren sich jetzt.")

    # --- Literatur-Check aufrufen ---
    calculate_theoretical_pressure_drop(args)

if __name__ == "__main__":
    main()