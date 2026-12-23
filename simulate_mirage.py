"""Reproduce the plots and tables for the inferior-mirage project."""

import argparse
import csv
from dataclasses import dataclass
from functools import partial
from math import (
    atan2, cos, degrees, exp, log, radians, sin, sqrt, tan,
)
from os import environ
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


EARTH_RADIUS = 6_371_000.0
AMBIENT_T = 303.15
AMBIENT_REFRACTIVITY = 2.62e-4
REFRACTIVITY_CONSTANT = AMBIENT_T * AMBIENT_REFRACTIVITY
COLORS = ("#116D86", "#CA692C", "#637149", "#78558F", "#536479")
OUTCOME_LABELS = {"sky": "折回天空", "ground": "撞到路面", "range": "未確認離開近地層"}


@dataclass(frozen=True)
class Atmosphere:
    excess_k: float = 30.0
    scale_m: float = 0.25

    def temperature(self, height):
        return AMBIENT_T + self.excess_k * exp(-height / self.scale_m)

    def index(self, height):
        return 1.0 + REFRACTIVITY_CONSTANT / self.temperature(height)

    def relative_index_gradient(self, height):
        temperature = self.temperature(height)
        temperature_slope = -(temperature - AMBIENT_T) / self.scale_m
        return -REFRACTIVITY_CONSTANT * temperature_slope / (
            temperature * (temperature + REFRACTIVITY_CONSTANT)
        )


@dataclass
class Ray:
    points: list
    outcome: str
    turn: tuple | None
    invariant_drift: float


def ray_step(height, angle, dx, atmosphere, inverse_radius):
    def slope(z, theta):
        metric = 1.0 + inverse_radius * z
        return (
            metric * tan(theta),
            metric * atmosphere.relative_index_gradient(z) + inverse_radius,
        )

    k1z, k1a = slope(height, angle)
    k2z, k2a = slope(height + dx * k1z / 2, angle + dx * k1a / 2)
    k3z, k3a = slope(height + dx * k2z / 2, angle + dx * k2a / 2)
    k4z, k4a = slope(height + dx * k3z, angle + dx * k3a)
    return (
        height + dx * (k1z + 2 * k2z + 2 * k3z + k4z) / 6,
        angle + dx * (k1a + 2 * k2a + 2 * k3a + k4a) / 6,
    )


def trace_ray(atmosphere, eye_m, dip_rad, max_x, dx=0.5, radius=None):
    """Trace backwards from the eye in the plane or along a spherical road."""
    inverse_radius = 0.0 if radius is None else 1.0 / radius
    sky_boundary = max(eye_m + 0.25, 12 * atmosphere.scale_m)
    x, z, angle = 0.0, eye_m, -dip_rad
    start_invariant = atmosphere.index(z) * (1 + inverse_radius * z) * cos(angle)
    points = [(x, z)]
    turn = None
    drift = 0.0
    while x < max_x:
        step = min(dx, max_x - x)
        next_z, next_angle = ray_step(z, angle, step, atmosphere, inverse_radius)
        if next_z <= 0.0:
            fraction = z / (z - next_z)
            points.append((x + fraction * step, 0.0))
            return Ray(points, "ground", turn, drift)
        if turn is None and angle < 0.0 <= next_angle:
            fraction = -angle / (next_angle - angle)
            turn_step = fraction * step
            turn_z, _ = ray_step(z, angle, turn_step, atmosphere, inverse_radius)
            turn = (x + turn_step, turn_z)
        x, z, angle = x + step, next_z, next_angle
        points.append((x, z))
        invariant = atmosphere.index(z) * (1 + inverse_radius * z) * cos(angle)
        drift = max(drift, abs(invariant - start_invariant))
        if z >= sky_boundary and angle > 0 and turn is not None:
            return Ray(points, "sky", turn, drift)
    return Ray(points, "range", turn, drift)


def layer_turn(atmosphere, eye_m, dip_rad, thickness):
    """Apply Snell's law at each boundary on the descending flat-road branch."""
    invariant = atmosphere.index(eye_m) * cos(dip_rad)
    x, z, index = 0.0, eye_m, atmosphere.index(eye_m)
    level = 0
    while z > 0:
        boundary = max(0.0, eye_m - (level + 0.5) * thickness)
        vertical = sqrt((index - invariant) * (index + invariant))
        if vertical == 0:
            return None
        x += (z - boundary) * invariant / vertical
        if boundary == 0:
            return None
        lower_boundary = max(0.0, eye_m - (level + 1.5) * thickness)
        next_index = atmosphere.index((boundary + lower_boundary) / 2)
        if next_index < invariant:
            return x, boundary
        z, index = boundary, next_index
        level += 1


def exact_flat_turn(atmosphere, eye_m, dip_rad):
    invariant = atmosphere.index(eye_m) * cos(dip_rad)
    if not atmosphere.index(0) < invariant < atmosphere.index(eye_m):
        return None
    turn_t = REFRACTIVITY_CONSTANT / (invariant - 1)
    return -atmosphere.scale_m * log((turn_t - AMBIENT_T) / atmosphere.excess_k)


def apparent_dip(distance, eye_m, radius=None):
    """Angle below horizontal for a visible road point at the given distance."""
    if radius is None:
        return atan2(eye_m, distance)
    arc = distance / radius
    if arc >= atan2(sqrt(eye_m * (2 * radius + eye_m)), radius):
        return None
    return atan2(eye_m + 2 * radius * sin(arc / 2) ** 2, radius * sin(arc))


def apparent_distance(dip, eye_m, radius=None):
    if radius is None:
        return eye_m / tan(dip)
    eye_radius = radius + eye_m
    radial_component = eye_radius * sin(dip)
    product = eye_m * (2 * radius + eye_m)
    discriminant = radial_component ** 2 - product
    if discriminant < 0:
        return None
    sight_length = product / (radial_component + sqrt(discriminant))
    return radius * atan2(
        sight_length * cos(dip), eye_radius - sight_length * sin(dip)
    )


def distance_cases(atmosphere):
    specifications = (
        (100, 0.6, None), (1000, 1.6, None), (10000, 1.6, None),
        (100, 0.6, EARTH_RADIUS), (1000, 1.6, EARTH_RADIUS),
        (10000, 1.6, EARTH_RADIUS), (10000, 20.0, EARTH_RADIUS),
    )
    rows, rays = [], []
    for target, eye, radius in specifications:
        geometry = "flat" if radius is None else "sphere"
        dip = apparent_dip(target, eye, radius)
        row = dict(target_m=target, geometry=geometry, eye_m=eye,
                   dip_deg="", apparent_m="", residual_m="", turn_x_m="",
                   turn_height_m="", sky_boundary_x_m="", invariant_drift="",
                   result="below_geometric_horizon")
        if dip is not None:
            apparent = apparent_distance(dip, eye, radius)
            ray = trace_ray(atmosphere, eye, dip, max(1200, 6 * target), radius=radius)
            row.update(dip_deg=degrees(dip), apparent_m=apparent,
                       residual_m=apparent - target, result=ray.outcome,
                       invariant_drift=ray.invariant_drift)
            if ray.turn is not None:
                row.update(turn_x_m=ray.turn[0], turn_height_m=ray.turn[1])
            if ray.outcome == "sky":
                row["sky_boundary_x_m"] = ray.points[-1][0]
            rays.append((row, ray))
        rows.append(row)
    return rows, rays


def convergence_cases(atmosphere):
    eye, dip = 1.6, radians(0.30)
    exact = exact_flat_turn(atmosphere, eye, dip)
    benchmark = trace_ray(atmosphere, eye, dip, 1500, dx=0.125)
    finer = trace_ray(atmosphere, eye, dip, 1500, dx=0.0625)
    rows = []
    for thickness in (0.16, 0.08, 0.04, 0.02, 0.01, 0.005, 0.0025, 0.00125):
        x, z = layer_turn(atmosphere, eye, dip, thickness)
        rows.append(dict(
            layer_m=thickness, turn_x_m=x, turn_height_m=z,
            exact_turn_height_m=exact, height_error_m=abs(z - exact),
            height_error_bound_m=thickness / 2,
            reference_turn_x_m=finer.turn[0], x_error_m=abs(x - finer.turn[0]),
            reference_height_error_m=abs(finer.turn[1] - exact),
            reference_x_step_change_m=abs(finer.turn[0] - benchmark.turn[0]),
        ))
    return rows


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def plot_fonts(font_path=None):
    """Find a font with Traditional Chinese glyphs for the chart labels."""
    candidates = ((font_path, 0),) if font_path is not None else (
        (Path(environ.get("WINDIR", "C:/Windows")) / "Fonts" / "msjh.ttc", 0),
        ("NotoSansCJKtc-Regular.otf", 0),
        ("NotoSansTC-Regular.ttf", 0),
        ("NotoSansCJK-Regular.ttc", 3),
        ("/System/Library/Fonts/PingFang.ttc", 0),
        ("/System/Library/Fonts/STHeiti Medium.ttc", 0),
    )
    for filename, index in candidates:
        try:
            small = ImageFont.truetype(str(filename), size=23, index=index)
        except OSError:
            continue
        return small, small.font_variant(size=26), small.font_variant(size=33)
    raise OSError("找不到可用的繁體中文字型。請用 --font 指定 TTF、OTF 或 TTC 字型檔。")


def plot(title, xlabel, ylabel, xlim, ylim, series, x_ticks, y_ticks, *, fonts):
    """Render one labeled panel with Pillow so the script needs one package."""
    image = Image.new("RGB", (1000, 610), "#FFFFFF")
    draw = ImageDraw.Draw(image)
    small, label, large = fonts
    left, right, top, bottom = 124, 945, 72, 426
    ink, muted = "#183042", "#485B67"

    def pixel(x, y):
        return (
            left + (x - xlim[0]) / (xlim[1] - xlim[0]) * (right - left),
            bottom - (y - ylim[0]) / (ylim[1] - ylim[0]) * (bottom - top),
        )

    draw.text((left, 19), title, font=large, fill=ink)
    for tick, name in y_ticks:
        _, y = pixel(0, tick)
        draw.line((left, y, right, y), fill="#E1E8ED", width=2)
        draw.text((left - 13, y), name, anchor="rm", font=small, fill=muted)
    for tick, name in x_ticks:
        x, _ = pixel(tick, 0)
        draw.line((x, top, x, bottom), fill="#EDF0F2", width=2)
        draw.text((x, bottom + 10), name, anchor="mt", font=small, fill=muted)
    for _, color, points in series:
        visible = [pixel(x, y) for x, y in points
                   if xlim[0] <= x <= xlim[1] and ylim[0] <= y <= ylim[1]]
        if len(visible) > 1:
            draw.line(visible, fill=color, width=5)
        if len(visible) <= 9:
            for x, y in visible:
                draw.ellipse((x - 5, y - 5, x + 5, y + 5), fill=color)
    draw.line((left, top, left, bottom, right, bottom), fill=ink, width=2)
    draw.text(((left + right) / 2, bottom + 46), xlabel,
              anchor="mt", font=label, fill=ink)
    vertical = Image.new("RGBA", (bottom - top, 40))
    ImageDraw.Draw(vertical).text(((bottom - top) / 2, 20), ylabel,
                                 font=label, fill=ink, anchor="mm")
    vertical = vertical.rotate(90, expand=True)
    image.paste(vertical, (12, top), vertical)
    for index, (name, color, points) in enumerate(series):
        x, y = left + (index % 2) * 410, 532 + (index // 2) * 29
        if len(points) == 1:
            draw.ellipse((x + 7, y - 5, x + 17, y + 5), fill=color)
        else:
            draw.line((x, y, x + 24, y), fill=color, width=5)
        draw.text((x + 35, y), name, fill=ink, font=small, anchor="lm")
    return image


def ticks(values):
    return [(value, f"{value:g}") for value in values]


def combine(images, path, side_by_side=False):
    width, height = images[0].size
    size = (width * len(images), height) if side_by_side else (width, height * len(images))
    figure = Image.new("RGB", size, "white")
    for index, image in enumerate(images):
        position = (index * width, 0) if side_by_side else (0, index * height)
        figure.paste(image, position)
    figure.save(path, optimize=True)


def make_figures(directory, atmosphere, cases, convergence, fonts=None):
    draw_panel = partial(plot, fonts=fonts if fonts is not None else plot_fonts())
    elevations = [sample / 100 for sample in range(201)]
    profile = [
        draw_panel("近地空氣溫度剖面", "氣溫（攝氏度）", "離地高度（公尺）",
             (29, 61), (0, 2), [("模擬氣溫", COLORS[1],
              [(atmosphere.temperature(z) - 273.15, z) for z in elevations])],
             ticks((30, 40, 50, 60)), ticks((0, 0.5, 1, 1.5, 2))),
        draw_panel("近地乾空氣折射度剖面", "折射度（百萬分之一）", "離地高度（公尺）",
             (236, 264), (0, 2), [("定壓折射度模型", COLORS[0],
              [((atmosphere.index(z) - 1) * 1e6, z) for z in elevations])],
             ticks((240, 245, 250, 255, 260)), ticks((0, 0.5, 1, 1.5, 2))),
    ]
    combine(profile, directory / "profile.png", side_by_side=True)

    angles, gradients = [], []
    for angle, color in zip((0.12, 0.22, 0.34, 0.48), COLORS):
        ray = trace_ray(atmosphere, 1.6, radians(angle), 4200)
        angles.append((f"俯角 {angle:.2f}°｜{OUTCOME_LABELS[ray.outcome]}", color, ray.points))
    for excess, color in zip((0, 10, 20, 30, 45), COLORS):
        ray = trace_ray(Atmosphere(excess), 1.6, radians(0.30), 4200)
        gradients.append((f"溫差 {excess} K｜{OUTCOME_LABELS[ray.outcome]}", color, ray.points))
    combine([
        draw_panel("觀測俯角對光路的影響", "水平距離（公尺）", "離地高度（公尺）",
             (0, 850), (0, 3.25), angles, ticks((0, 200, 400, 600, 800)),
             ticks((0, 1, 2, 3))),
        draw_panel("近地溫差對光路的影響", "水平距離（公尺）", "離地高度（公尺）",
             (0, 850), (0, 3.25), gradients, ticks((0, 200, 400, 600, 800)),
             ticks((0, 1, 2, 3))),
    ], directory / "rays.png")

    panels = []
    for (row, ray), color in zip(
        [(row, ray) for row, ray in cases
         if row["geometry"] == "sphere" and ray.outcome == "sky"], COLORS
    ):
        target = row["target_m"]
        upper_height = max(4, row["eye_m"] + 2)
        upper_distance = max(ray.points[-1][0] * 1.04, target * 1.07)
        dip = radians(row["dip_deg"])
        sight_line = []
        for sample in range(101):
            x = target * sample / 100
            radius_at_x = (EARTH_RADIUS + row["eye_m"]) * cos(dip) / cos(x / EARTH_RADIUS - dip)
            sight_line.append((x / 1000, max(0.0, radius_at_x - EARTH_RADIUS)))
        distance_label = f"{target:g} 公尺" if target < 1000 else f"{target / 1000:g} 公里"
        panels.append(draw_panel(
            f"球形路面：表觀距離 {distance_label}",
            "沿路面距離（公里）", "離地高度（公尺）",
            (0, upper_distance / 1000), (0, upper_height),
            [
                ("視線直線延長", "#A6B2BD", sight_line),
                ("實際折射光路", color, [(x / 1000, z) for x, z in ray.points]),
                ("表觀積水位置", "#CA692C", [(target / 1000, 0)]),
                ("光線折返點", "#78558F", [(ray.turn[0] / 1000, ray.turn[1])]),
            ],
            [(upper_distance * i / 5000, f"{upper_distance * i / 5000:.2f}")
             for i in range(6)],
            [(upper_height * i / 4, f"{upper_height * i / 4:g}") for i in range(5)],
        ))
    if panels:
        combine(panels, directory / "distances.png")

    thickness = [row["layer_m"] for row in reversed(convergence)]
    rows = list(reversed(convergence))
    log_ticks = [(log(value), f"{value * 1000:g}") for value in thickness]
    figure = draw_panel(
        "折返高度誤差收斂", "分層厚度（毫米）", "高度誤差（毫米）",
        (log(thickness[0]), log(thickness[-1])), (log(0.005), log(100)),
        [
            ("高度絕對誤差", COLORS[0], [(log(row["layer_m"]),
              log(1000 * row["height_error_m"])) for row in rows]),
            ("半層厚上界", COLORS[1], [(log(row["layer_m"]),
              log(1000 * row["height_error_bound_m"])) for row in rows]),
        ],
        log_ticks, [(log(value), f"{value:g}") for value in (0.01, 0.1, 1, 10, 100)],
    )
    figure.save(directory / "convergence.png", optimize=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results"),
                        help="directory for generated PNG and CSV files")
    parser.add_argument("--font", type=Path, help="繁體中文圖表字型檔（TTF、OTF 或 TTC）")
    args = parser.parse_args()
    try:
        fonts = plot_fonts(args.font)
    except OSError as error:
        parser.error(str(error))
    args.output.mkdir(parents=True, exist_ok=True)
    atmosphere = Atmosphere()
    distances, cases = distance_cases(atmosphere)
    convergence = convergence_cases(atmosphere)
    write_csv(args.output / "distance_cases.csv", distances)
    write_csv(args.output / "convergence.csv", convergence)
    make_figures(args.output, atmosphere, cases, convergence, fonts=fonts)
    for row in distances:
        print(f"{row['target_m']:>5} m  {row['geometry']:<6}  "
              f"eye {row['eye_m']:>4g} m  {row['result']}")
    print(f"Figures and tables saved to {args.output}")


if __name__ == "__main__":
    main()
