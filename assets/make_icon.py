#!/usr/bin/env python3
# Иконка приложения PWE Field: радиоволны над рельефом.
#
# Рисуется кодом (PIL + numpy), чтобы её можно было поправить и пересобрать
# без графического редактора. Результат:
#   assets/pwe_field.png — предпросмотр 1024×1024;
#   assets/pwe_field.ico — многоразмерная иконка для exe и окна.
#
#   python assets/make_icon.py
#
# Требуются Pillow и numpy (только для сборки иконки, приложению не нужны).

from pathlib import Path

import numpy as np
from PIL import Image

SIZE = 1024
SS = 4  # суперсэмплинг: рисуем крупно и уменьшаем, чтобы края были гладкими
W = SIZE * SS

ASSETS = Path(__file__).resolve().parent


def smoothstep(edge0, edge1, x):
    t = np.clip((x - edge0) / (edge1 - edge0), 0.0, 1.0)
    return t * t * (3.0 - 2.0 * t)


def hex_rgb(s):
    s = s.lstrip("#")
    return np.array([int(s[i : i + 2], 16) / 255.0 for i in (0, 2, 4)], dtype=np.float64)


def over(rgb, alpha, src_rgb, src_alpha):
    """Наложение слоя «поверх» (straight alpha)."""
    a = src_alpha[..., None]
    out_a = src_alpha + alpha * (1.0 - src_alpha)
    safe = np.where(out_a > 1e-6, out_a, 1.0)
    out_rgb = (src_rgb * a + rgb * alpha[..., None] * (1.0 - a)) / safe[..., None]
    return out_rgb, out_a


def main():
    # Координаты пикселей, нормализованные в [0, 1].
    ys, xs = np.mgrid[0:W, 0:W].astype(np.float64)
    x = (xs + 0.5) / W
    y = (ys + 0.5) / W

    # --- Скруглённый квадрат ------------------------------------------------
    cx = cy = 0.5
    half = 0.47
    radius = 0.215
    qx = np.abs(x - cx) - (half - radius)
    qy = np.abs(y - cy) - (half - radius)
    dist = np.hypot(np.maximum(qx, 0.0), np.maximum(qy, 0.0)) + np.minimum(
        np.maximum(qx, qy), 0.0
    ) - radius
    tile_alpha = 1.0 - smoothstep(-0.0025, 0.0025, dist)

    # --- Фон: тёмный градиент с холодным свечением --------------------------
    top = hex_rgb("#0d1119")
    bottom = hex_rgb("#1a2433")
    rgb = top + (bottom - top) * y[..., None]

    # Мягкое свечение поля в верхней части плитки.
    gx, gy = 0.52, 0.40
    glow = np.exp(-(((x - gx) ** 2 + (y - gy) ** 2) / (2 * 0.24**2)))
    rgb = np.clip(rgb + hex_rgb("#1d4a73") * (0.55 * glow[..., None]), 0.0, 1.0)

    alpha = tile_alpha.copy()

    # --- Рельеф -------------------------------------------------------------
    # Гребень справа: сумма гауссовых холмов, как «Гребень под углом» в 3D.
    h = (
        0.815
        - 0.185 * np.exp(-(((x - 0.66) ** 2) / (2 * 0.19**2)))
        - 0.055 * np.exp(-(((x - 0.30) ** 2) / (2 * 0.13**2)))
        + 0.018 * np.sin(x * 7.0 + 0.6)
    )
    # Ниже линии — земля. Края кривой совпадают с нижней кромкой плитки.
    ground = smoothstep(h - 0.0015, h + 0.0015, y)
    # Заливка земли: тёмный сине-зелёный с более светлой кромкой.
    soil_top = hex_rgb("#12333a")
    soil_bottom = hex_rgb("#0a151c")
    depth = np.clip((y - h) / np.maximum(1.0 - h, 1e-6), 0.0, 1.0)
    soil = soil_top + (soil_bottom - soil_top) * depth[..., None]

    # Тонкая светлая кромка рельефа и её ореол.
    edge = np.exp(-(((y - h) / 0.006) ** 2))
    soil = np.clip(soil + hex_rgb("#4da3ff") * (0.35 * edge[..., None]), 0.0, 1.0)

    rgb, alpha = over(rgb, alpha, soil, ground * tile_alpha)

    # --- Антенна ------------------------------------------------------------
    ant_x = 0.245
    ant_base = 0.79
    ant_top = 0.50
    mast_w = 0.017

    # Стойка: вертикальный отрезок со скруглёнными концами.
    mast = 1.0 - smoothstep(
        mast_w * 0.5 - 0.004, mast_w * 0.5 + 0.004, np.abs(x - ant_x)
    )
    mast *= smoothstep(ant_top - 0.01, ant_top + 0.01, y)
    mast *= 1.0 - smoothstep(ant_base - 0.01, ant_base + 0.01, y)
    amber = hex_rgb("#ffb74d")
    # Лёгкий тёплый ореол вокруг стойки.
    halo = np.exp(-(((x - ant_x) / 0.035) ** 2)) * (
        smoothstep(ant_top - 0.03, ant_top + 0.02, y)
        * (1.0 - smoothstep(ant_base, ant_base + 0.03, y))
    )
    rgb = np.clip(rgb + amber * (0.20 * halo[..., None]), 0.0, 1.0)
    rgb, alpha = over(rgb, alpha, amber, mast * tile_alpha)

    # Фазовый центр — круг на вершине стойки.
    r_dot = 0.026
    dot = 1.0 - smoothstep(r_dot - 0.003, r_dot + 0.003, np.hypot(x - ant_x, y - ant_top))
    rgb, alpha = over(rgb, alpha, hex_rgb("#ffe1a8"), dot * tile_alpha)

    # --- Волны поля ---------------------------------------------------------
    # Дуги расходятся от фазового центра вправо-вверх, как диаграмма над
    # рельефом. Внешние — тоньше и прозрачнее.
    dx = x - ant_x
    dy = y - ant_top
    r = np.hypot(dx, dy)
    ang = np.arctan2(-dy, dx)  # вверх — положительный угол
    ang_min, ang_max = np.radians(-12.0), np.radians(58.0)
    # Плавные концы дуг, чтобы они не обрывались ножом.
    span = smoothstep(ang_min - 0.02, ang_min + 0.10, ang) * (
        1.0 - smoothstep(ang_max - 0.10, ang_max + 0.02, ang)
    )

    waves = [
        (0.150, 0.020, 0.95, "#8fd6ff"),
        (0.245, 0.017, 0.62, "#5db4ff"),
        (0.340, 0.014, 0.36, "#4da3ff"),
    ]
    for radius_w, thickness, strength, color in waves:
        ring = np.exp(-(((r - radius_w) / (thickness * 0.55)) ** 2))
        mask = ring * span * strength * tile_alpha
        # Дуги не должны светиться сквозь землю.
        mask = mask * (1.0 - ground)
        rgb, alpha = over(rgb, alpha, hex_rgb(color), mask)

    # --- Внешняя обводка плитки --------------------------------------------
    rim = np.exp(-(((dist + 0.006) / 0.006) ** 2)) * tile_alpha
    rgb = np.clip(rgb + hex_rgb("#6f8aa8") * (0.28 * rim[..., None]), 0.0, 1.0)

    # --- Сборка -------------------------------------------------------------
    out = np.dstack([np.clip(rgb, 0.0, 1.0), np.clip(alpha, 0.0, 1.0)])
    master = Image.fromarray((out * 255.0 + 0.5).astype(np.uint8))
    master = master.resize((SIZE, SIZE), Image.LANCZOS)

    master.save(ASSETS / "pwe_field.png")

    sizes = [16, 24, 32, 48, 64, 128, 256]
    frames = []
    for s in sizes:
        frames.append(
            (s, master.resize((s, s), Image.LANCZOS).convert("RGBA"))
        )
    write_ico(ASSETS / "pwe_field.ico", frames)
    print(f"Готово: {ASSETS / 'pwe_field.png'}, {ASSETS / 'pwe_field.ico'}")


def write_ico(path, frames):
    """ICO с PNG-кадрами: поддерживается Windows Vista+ и Qt (QICO)."""
    import struct
    from io import BytesIO

    payloads = []
    for s, img in frames:
        buf = BytesIO()
        img.save(buf, format="PNG", optimize=True)
        payloads.append((s, buf.getvalue()))

    header = struct.pack("<HHH", 0, 1, len(payloads))
    offset = 6 + 16 * len(payloads)
    entries = b""
    blobs = b""
    for s, data in payloads:
        w = 0 if s >= 256 else s
        entries += struct.pack(
            "<BBBBHHII", w, w, 0, 0, 1, 32, len(data), offset
        )
        blobs += data
        offset += len(data)

    path.write_bytes(header + entries + blobs)


if __name__ == "__main__":
    main()
