"""Generate a sleek, Apple-grade multi-resolution Shinkou MathDesk icon (assets/shinkou_mathdesk.ico)."""
import math
from pathlib import Path
from PIL import Image, ImageFilter

OUT_DIR = Path(__file__).resolve().parent.parent / "assets"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def clamp(v, lo=0.0, hi=255.0):
    return int(max(lo, min(hi, round(v))))


def lerp(a, b, t):
    return a + (b - a) * t


def smoothstep(e0, e1, x):
    t = max(0.0, min(1.0, (x - e0) / (e1 - e0)))
    return t * t * (3.0 - 2.0 * t)


def cubic_bezier(p0, p1, p2, p3, t):
    u = 1.0 - t
    u2, t2 = u * u, t * t
    return (
        u2 * u * p0[0] + 3 * u2 * t * p1[0] + 3 * u * t2 * p2[0] + t2 * t * p3[0],
        u2 * u * p0[1] + 3 * u2 * t * p1[1] + 3 * u * t2 * p2[1] + t2 * t * p3[1],
    )


def build_integral_spine(n=360):
    """Build a classic, gracefully slanted calligraphic integral spine (normalized in [-1, 1]^2)
    with tapered width profile and round calligraphic terminals."""
    # Upper hook -> long graceful slanted stem -> lower hook
    segs = [
        # Upper hook curl (top-right terminal -> arch -> stem entry)
        ((0.26, -0.60), (0.24, -0.73), (0.07, -0.75), (0.02, -0.52)),
        # Main S-slanted stem (graceful subtle slant from top-right to bottom-left)
        ((0.02, -0.52), (-0.03, -0.18), (0.03, 0.18), (-0.02, 0.52)),
        # Lower hook curl (stem exit -> arch -> bottom-left terminal)
        ((-0.02, 0.52), (-0.07, 0.75), (-0.24, 0.73), (-0.26, 0.60)),
    ]
    pts = []
    # Width profile: thin at hooks, fuller in middle stem
    total = n
    per_seg = [total // 4, total // 2, total - total // 4 - total // 2]
    idx = 0
    for si, seg in enumerate(segs):
        cnt = per_seg[si]
        for j in range(cnt):
            t = j / float(cnt)
            x, y = cubic_bezier(*seg, t)
            # Global parameter s in [0, 1]
            s = idx / float(total - 1)
            # Calligraphic stroke half-width: sleek at ends, confident in stem
            mid = math.sin(math.pi * s)
            w = 0.034 + 0.044 * (mid ** 1.25)
            pts.append((x, y, w))
            idx += 1
    pts.append((segs[-1][3][0], segs[-1][3][1], 0.034))
    return pts


def curve_y_norm(nx):
    """Smooth analytical bell-wave curve y(nx) in normalized [-1, 1] icon coordinates."""
    u = (nx - 0.04) * 2.55
    return 0.34 - 0.46 * math.exp(-0.55 * u * u) * math.cos(1.15 * u - 0.25) - 0.07 * math.sin(1.8 * nx)


def render_icon(size=512):
    img = Image.new("RGBA", (size, size), (0, 0, 0, 0))
    px = img.load()

    cx = cy = (size - 1) / 2.0
    R = size * 0.445
    p_exp = 4.6
    inv_R = 1.0 / R

    # Pre-sample integral spine in normalized [-1, 1] coords
    spine = build_integral_spine(240)
    # Teardrop bulbs at top-right and bottom-left ends of the integral sign
    bulbs = [
        (0.255, -0.585, 0.074),
        (-0.255, 0.585, 0.074),
    ]
    # Small crisp 4-point star sparkle in upper-right quadrant
    star_cx, star_cy, star_r = 0.46, -0.44, 0.115

    # Precompute curve samples for exact analytical SDF distance
    c_samples = []
    for k in range(300):
        nx = -1.05 + 2.10 * (k / 299.0)
        c_samples.append((nx, curve_y_norm(nx)))

    # First pass: compute integral glyph mask + shadow mask separately for crisp shadow blur
    sym_alpha = Image.new("L", (size, size), 0)
    sa_px = sym_alpha.load()

    # Precompute pixel-space bounding box of integral symbol for speed
    px_scale = R
    aa_norm = 1.6 / R

    for y in range(size):
        ny = (y - cy) * inv_R
        ay = abs(ny) ** p_exp
        for x in range(size):
            nx = (x - cx) * inv_R
            d_sq = (abs(nx) ** p_exp + ay) ** (1.0 / p_exp)
            if d_sq > 1.0 + aa_norm * 2.0:
                continue

            # --- Integral symbol SDF (only check near symbol bbox) ---
            if -0.42 <= nx <= 0.42 and -0.84 <= ny <= 0.84:
                min_d = 99.0
                for sx, sy, sw in spine:
                    dx_s = nx - sx
                    dy_s = ny - sy
                    dd = math.hypot(dx_s, dy_s) - sw
                    if dd < min_d:
                        min_d = dd
                for bx, by, br in bulbs:
                    dd = math.hypot(nx - bx, ny - by) - br
                    if dd < min_d:
                        min_d = dd
                a_sym = 1.0 - smoothstep(-aa_norm, aa_norm, min_d)
                if a_sym > 0.0:
                    sa_px[x, y] = clamp(a_sym * 255.0)

            # --- Sparkle star SDF (4-point astroid star) ---
            sx_d = abs(nx - star_cx) / star_r
            sy_d = abs(ny - star_cy) / star_r
            if sx_d < 1.3 and sy_d < 1.3:
                d_star = (sx_d ** 0.58 + sy_d ** 0.58) ** (1.0 / 0.58)
                a_st = 1.0 - smoothstep(0.86, 1.06, d_star)
                if a_st > 0.0:
                    cur_a = sa_px[x, y]
                    sa_px[x, y] = max(cur_a, clamp(a_st * 235.0))

    # Blurred drop shadow from sym_alpha
    shadow_blur = sym_alpha.filter(ImageFilter.GaussianBlur(radius=size * 0.024))
    sh_px = shadow_blur.load()
    sh_off_y = int(round(size * 0.018))
    sh_off_x = int(round(size * 0.008))

    # Second pass: composite rich background, grid, smooth analytical curve, shadow, and gold-pearl ∫
    for y in range(size):
        ny = (y - cy) * inv_R
        ay = abs(ny) ** p_exp
        ty = (ny + 1.0) * 0.5
        for x in range(size):
            nx = (x - cx) * inv_R
            d_sq = (abs(nx) ** p_exp + ay) ** (1.0 / p_exp)
            aa_edge = 1.0 - smoothstep(1.0 - aa_norm, 1.0 + aa_norm * 0.6, d_sq)
            if aa_edge <= 0.0:
                continue
            tx = (nx + 1.0) * 0.5

            # 1. Deep royal-navy -> ocean-indigo -> rich emerald-teal studio gradient
            diag = max(0.0, min(1.0, 0.52 * tx + 0.48 * ty))
            r = lerp(11.0, 12.0, diag)
            g = lerp(22.0, 78.0, diag)
            b = lerp(48.0, 96.0, diag)

            # Warm-teal inner ambient glow centered near curve peak
            g1 = math.exp(-(((nx - 0.10) / 0.65) ** 2 + ((ny - 0.08) / 0.62) ** 2) * 1.5)
            r += 14.0 * g1
            g += 86.0 * g1
            b += 96.0 * g1

            # Soft top-left glass specular highlight
            sh1 = math.exp(-(((nx + 0.46) / 0.72) ** 2 + ((ny + 0.68) / 0.52) ** 2) * 1.8)
            r += 62.0 * sh1
            g += 82.0 * sh1
            b += 116.0 * sh1

            # 2. Subtle crisp mathematical grid lines (every 0.25 in normalized coords)
            gx_d = abs(((nx + 2.0) % 0.25) - 0.125)
            gy_d = abs(((ny + 2.0) % 0.25) - 0.125)
            # Lines at multiples of 0.25 -> distance to nearest 0.25
            gx_line = min(abs(nx - round(nx * 4.0) * 0.25), 1.0)
            gy_line = min(abs(ny - round(ny * 4.0) * 0.25), 1.0)
            grid_w = 1.2 / R
            ga = max(1.0 - smoothstep(0.0, grid_w, gx_line), 1.0 - smoothstep(0.0, grid_w, gy_line))
            if ga > 0.0:
                is_axis = (abs(nx) < grid_w * 2.0) or (abs(ny - 0.34) < grid_w * 2.0)
                strength = (0.16 if is_axis else 0.075) * ga * (1.0 - 0.45 * d_sq)
                r = lerp(r, 155.0, strength)
                g = lerp(g, 232.0, strength)
                b = lerp(b, 244.0, strength)

            # 3. Analytical smooth curve & silky gradient integral area fill under curve
            cy_val = curve_y_norm(nx)
            base_line = 0.36
            if cy_val < ny < base_line + 0.14:
                # Smooth horizontal window for shaded integral region [a, b]
                win = smoothstep(-0.62, -0.48, nx) * (1.0 - smoothstep(0.48, 0.64, nx))
                # Vertical fade from curve downward
                vfade = max(0.0, 1.0 - (ny - cy_val) / (base_line - cy_val + 0.16))
                fill_a = 0.34 * win * (vfade ** 1.15)
                r = lerp(r, 45.0, fill_a)
                g = lerp(g, 224.0, fill_a)
                b = lerp(b, 206.0, fill_a)

            # Exact curve distance via local derivative approximation |ny - f(nx)| / sqrt(1 + f'(nx)^2)
            eps = 0.004
            slope = (curve_y_norm(nx + eps) - curve_y_norm(nx - eps)) / (2.0 * eps)
            dist_c = abs(ny - cy_val) / math.hypot(1.0, slope)
            # Soft neon teal halo around curve
            if dist_c < 0.09:
                halo = math.exp(-(dist_c / 0.030) ** 2) * 0.55
                r = lerp(r, 56.0, halo)
                g = lerp(g, 238.0, halo)
                b = lerp(b, 220.0, halo)
            # Ultra-crisp bright cyan-mint curve core
            core = 1.0 - smoothstep(0.011, 0.011 + aa_norm * 1.4, dist_c)
            if core > 0.0:
                r = lerp(r, 142.0, core)
                g = lerp(g, 252.0, core)
                b = lerp(b, 238.0, core)

            # 4. Drop shadow under ∫
            sy_i = y - sh_off_y
            sx_i = x - sh_off_x
            if 0 <= sx_i < size and 0 <= sy_i < size:
                sha = (sh_px[sx_i, sy_i] / 255.0) * 0.62
                if sha > 0.0:
                    r = lerp(r, 4.0, sha)
                    g = lerp(g, 11.0, sha)
                    b = lerp(b, 22.0, sha)

            # 5. Sculpted warm ivory -> champagne gold ∫ glyph + sparkle
            sym_a = sa_px[x, y] / 255.0
            if sym_a > 0.0:
                gt = max(0.0, min(1.0, (ny + 0.72) / 1.44))
                # Champagne pearl top -> rich warm gold bottom
                sr = lerp(255.0, 244.0, gt)
                sg = lerp(253.0, 198.0, gt)
                sb = lerp(244.0, 108.0, gt)
                r = lerp(r, sr, sym_a)
                g = lerp(g, sg, sym_a)
                b = lerp(b, sb, sym_a)

            # 6. Refined inner bezel rim (subtle crisp light border)
            rim = max(0.0, 1.0 - abs(d_sq - 0.985) / 0.022)
            if rim > 0.0:
                rim_s = rim * (0.42 - 0.22 * ty)
                r = lerp(r, 178.0, rim_s)
                g = lerp(g, 236.0, rim_s)
                b = lerp(b, 246.0, rim_s)

            px[x, y] = (clamp(r), clamp(g), clamp(b), clamp(aa_edge * 255.0))

    return img


def main():
    icon_512 = render_icon(512)
    preview_path = OUT_DIR / "icon_preview.png"
    icon_512.save(preview_path)

    ico_path = OUT_DIR / "shinkou_mathdesk.ico"
    sizes = [(16, 16), (24, 24), (32, 32), (48, 48), (64, 64), (128, 128), (256, 256)]
    icon_512.save(ico_path, format="ICO", sizes=sizes)
    print(f"Generated {ico_path} and {preview_path}")


if __name__ == "__main__":
    main()
