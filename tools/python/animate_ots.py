#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Вспомогательная анимация мгновенных схем ОТС.

Строит два графика вдоль пути:
  - сверху ток в рельсах (модуль и действительная часть) и токи ФОТ/ЭПС;
  - снизу напряжение рельс-земля (модуль и действительная часть).

Данные читаются из snapshots.csv и sources.csv, которые выгружает
HistoryProcessingCheckKt. Скрипт не входит в расчётный проект и нужен
только для визуальной проверки.

Пример:
    python tools/python/animate_ots.py
    python tools/python/animate_ots.py --input build/ac_movement/snapshots.csv \
        --output build/ac_movement/ac_movement.gif --fps 12
"""

import argparse
import csv
import os
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import numpy as np


def read_rows(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def group_frames(rows, track):
    """Возвращает {номер кадра: [(x, U, Ure, I, Ire), ...]}."""
    grouped = defaultdict(list)
    for row in rows:
        if track and row.get("track") not in (None, "", track):
            continue
        grouped[int(row["frame"])].append((
            float(row["x"]),
            float(row["U"]),
            float(row["Ure"]),
            float(row["I"]),
            float(row["Ire"]),
        ))
    return grouped


def group_sources(rows, track):
    """Возвращает {номер кадра: [(kind, x, I), ...]}."""
    grouped = defaultdict(list)
    for row in rows:
        if track and row.get("track") not in (None, "", track):
            continue
        grouped[int(row["frame"])].append((
            row["kind"],
            float(row["x"]),
            float(row["I"]),
        ))
    return grouped


def main():
    parser = argparse.ArgumentParser(description="Анимация тока и напряжения вдоль пути ОТС")
    parser.add_argument("--input", default="build/ac_movement/snapshots.csv",
                        help="CSV с кадрами (по умолчанию build/ac_movement/snapshots.csv)")
    parser.add_argument("--sources", default=None,
                        help="CSV с токами ЭПС и ФОТ (по умолчанию рядом с input)")
    parser.add_argument("--output", default=None,
                        help="выходной GIF/MP4 (по умолчанию рядом с input)")
    parser.add_argument("--track", default="RR", help="имя пути для анимации")
    parser.add_argument("--fps", type=int, default=12, help="кадров в секунду")
    parser.add_argument("--dpi", type=int, default=110, help="разрешение кадра")
    parser.add_argument("--stride", type=int, default=1,
                        help="показывать каждый N-й кадр")
    args = parser.parse_args()

    if not os.path.exists(args.input):
        raise SystemExit(
            "Нет файла %s. Сначала запустите HistoryProcessingCheckKt." % args.input
        )

    sources_path = args.sources or os.path.join(os.path.dirname(args.input), "sources.csv")
    output_path = args.output or os.path.join(os.path.dirname(args.input), "ac_movement.gif")

    rows = read_rows(args.input)
    data = group_frames(rows, args.track)
    if not data:
        raise SystemExit("В %s нет строк для пути %r" % (args.input, args.track))

    sources = group_sources(read_rows(sources_path), args.track) if os.path.exists(sources_path) else {}

    frames = sorted(data)
    if args.stride > 1:
        selected = frames[::args.stride]
        if selected[-1] != frames[-1]:
            selected.append(frames[-1])
        frames = selected

    first = data[frames[0]]
    x = np.array([p[0] for p in first])
    i_max = max(max(p[3] for p in data[f]) for f in frames)
    u_max = max(max(abs(p[2]) for p in data[f]) for f in frames)
    u_max = max(u_max, max(max(p[1] for p in data[f]) for f in frames))
    fot_max = 0.0
    for f in frames:
        for kind, _, value in sources.get(f, []):
            if kind == "fot":
                fot_max = max(fot_max, value)
    i_max = max(i_max, fot_max)

    fig, (ax_i, ax_u) = plt.subplots(2, 1, figsize=(11, 7.5), sharex=True)
    fig.subplots_adjust(left=0.08, right=0.98, top=0.92, bottom=0.08, hspace=0.12)

    color_i = "tab:blue"
    color_u = "tab:red"
    line_i, = ax_i.plot([], [], color=color_i, lw=1.9, label="|I| рельсов")
    line_i_re, = ax_i.plot([], [], color=color_i, lw=1.0, ls="--", alpha=0.55,
                           label="Re(I) рельсов")
    fot_lc = LineCollection([], colors="darkred", linewidths=2.4, label="ФОТ (отток)")
    ax_i.add_collection(fot_lc)
    train_i_line = Line2D([], [], color="tab:green", lw=2.6, label="ЭПС (источник)",
                          zorder=5)
    ax_i.add_line(train_i_line)

    line_u, = ax_u.plot([], [], color=color_u, lw=1.9, label="|U| рельс-земля")
    line_u_re, = ax_u.plot([], [], color=color_u, lw=1.0, ls="--", alpha=0.55,
                           label="Re(U) рельс-земля")
    train_vline = ax_u.axvline(0.0, color="tab:green", ls=":", lw=1.3, alpha=0.8)

    x_margin = 0.5
    ax_i.set_xlim(float(x.min()) - x_margin, float(x.max()) + x_margin)
    ax_i.set_ylim(-max(fot_max, 1.0) * 1.15, max(i_max, 1.0) * 1.12)
    ax_u.set_xlim(float(x.min()) - x_margin, float(x.max()) + x_margin)
    ax_u.set_ylim(min(0.0, u_max) * 1.12, max(u_max, 1.0) * 1.12)

    ax_i.set_ylabel("Ток, А")
    ax_u.set_ylabel("Напряжение, В")
    ax_u.set_xlabel("Координата вдоль пути, км")
    ax_i.grid(True, alpha=0.3)
    ax_u.grid(True, alpha=0.3)

    # Вертикальные линии ФОТ на нижнем графике (положения неизменны).
    fot_positions = sorted({p[1] for f in frames for p in sources.get(f, []) if p[0] == "fot"})
    for fx in fot_positions:
        ax_u.axvline(fx, color="darkred", ls=":", lw=1.0, alpha=0.5)

    handles = [
        line_i, line_i_re,
        Line2D([], [], color="darkred", lw=2.4, label="ФОТ (отток)"),
        Line2D([], [], color="tab:green", lw=2.6, label="ЭПС (источник)"),
        line_u, line_u_re,
    ]
    ax_i.legend(handles=handles[:4], loc="upper right", fontsize=8)
    ax_u.legend(handles=handles[4:], loc="upper right", fontsize=8)

    title = fig.suptitle("", fontsize=12)

    def update(frame):
        points = data[frame]
        xs = np.array([p[0] for p in points])
        u_mod = np.array([p[1] for p in points])
        u_re = np.array([p[2] for p in points])
        i_mod = np.array([p[3] for p in points])
        i_re = np.array([p[4] for p in points])
        line_i.set_data(xs, i_mod)
        line_i_re.set_data(xs, i_re)
        line_u.set_data(xs, u_mod)
        line_u_re.set_data(xs, u_re)

        src = sources.get(frame, [])
        fot = [(sx, si) for kind, sx, si in src if kind == "fot"]
        eps = [(sx, si) for kind, sx, si in src if kind == "eps"]
        fot_lc.set_segments([[(sx, 0.0), (sx, -si)] for sx, si in fot])

        if eps:
            train_x = eps[0][0]
            train_i = eps[0][1]
        else:
            train_x = points[0][0]
            train_i = 0.0
        train_i_line.set_data([train_x, train_x], [0.0, train_i])
        train_vline.set_xdata([train_x, train_x])

        fot_total = sum(si for _, si in fot)
        title.set_text(
            "Кадр %d/%d: ЭПС x = %.1f км, I = %.0f А; сумма ФОТ = %.0f А"
            % (frame, frames[-1], train_x, train_i, fot_total)
        )
        return line_i, line_i_re, line_u, line_u_re, train_i_line

    anim = FuncAnimation(
        fig, update, frames=frames, interval=1000.0 / max(args.fps, 1), blit=False
    )

    os.makedirs(os.path.dirname(output_path) or ".", exist_ok=True)
    if output_path.lower().endswith(".mp4"):
        from matplotlib.animation import FFMpegWriter
        if not FFMpegWriter.isAvailable():
            print("ffmpeg не найден, сохраняю GIF вместо MP4")
            output_path = os.path.splitext(output_path)[0] + ".gif"
    if output_path.lower().endswith(".gif"):
        anim.save(output_path, writer=PillowWriter(fps=args.fps), dpi=args.dpi)
    else:
        anim.save(output_path, writer="ffmpeg", fps=args.fps, dpi=args.dpi)

    plt.close(fig)
    print("Кадров: %d" % len(frames))
    print("Анимация сохранена: %s" % output_path)


if __name__ == "__main__":
    main()
