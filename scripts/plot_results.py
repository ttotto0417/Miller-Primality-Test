#!/usr/bin/env python3
"""
Zero-dependency SVG benchmark visualizer & verifier for Miller Primality Test (Phase 5).

Reads all Phase 4 CSV datasets from `results/` and emits up to six publication-grade
vector SVG figures into `docs/figures/`:
  1. track1_sieve_breakeven.svg          -- Sieve amortized crossover & K*(N) scaling
  2. track2_64bit_comparison.svg         -- 64-bit category latencies (7 algos, IQR) & 32..64b scaling
  3. track2_adversarial_oeis.svg         -- Log-scale Carmichael, Jaeschke & OEIS A014233 witness trace
  4. track3_bigint_comparison.svg        -- 128..1024-bit prime scaling (incl. AllInt) & 1024b inversion
  5. track4_scaling_ln4.svg              -- O((ln n)^4) log-log verification & 3-regime GMP crossover
  6. track5_deterministic_comparison.svg -- Deterministic 24..128b scaling (GRH, MR7, Trial Div, AKS)

Includes a strict automated XML + geometry/collision self-audit (`SvgCanvas.verify`)
covering text-text, marker-text, bar-text, bar-legend, callout-pill, whisker, and
polyline-annotation intersections as well as panel and canvas containment.
"""

from __future__ import annotations

import argparse
import csv
import html
import math
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence, Tuple

# Okabe-Ito colorblind-safe scientific palette
PALETTE = {
    "blue": "#0072B2",
    "sky": "#3898EC",
    "orange": "#E69F00",
    "vermilion": "#D55E00",
    "green": "#009E73",
    "purple": "#AA4499",
    "teal": "#0D9488",
    "indigo": "#4F46E5",
    "slate": "#475569",
    "dark": "#0F172A",
    "muted": "#64748B",
    "grid": "#E2E8F0",
    "grid_minor": "#F1F5F9",
    "border": "#CBD5E1",
    "bg": "#FFFFFF",
    "panel": "#F8FAFC",
}

FONT = "Segoe UI, Inter, -apple-system, Arial, sans-serif"


@dataclass(frozen=True)
class BBox:
    x0: float
    y0: float
    x1: float
    y1: float
    tag: str

    def intersects(self, other: "BBox", pad: float = 0.0) -> bool:
        return not (
            self.x1 + pad <= other.x0
            or other.x1 + pad <= self.x0
            or self.y1 + pad <= other.y0
            or other.y1 + pad <= self.y0
        )


def load_csv(path: Path) -> List[Dict[str, str]]:
    if not path.exists():
        raise FileNotFoundError(f"Required benchmark CSV not found: {path}")
    with path.open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        raise ValueError(f"Benchmark CSV is empty: {path}")
    return rows


def ols_log_log(xs: Sequence[float], ys: Sequence[float]) -> Tuple[float, float, float]:
    """Fits ln(y) = intercept + slope * ln(x); returns (slope, intercept, R^2)."""
    if len(xs) != len(ys) or len(xs) < 2:
        raise ValueError("ols_log_log requires >= 2 paired data points")
    if any(x <= 0.0 for x in xs) or any(y <= 0.0 for y in ys):
        raise ValueError("ols_log_log requires strictly positive xs and ys")
    lx = [math.log(x) for x in xs]
    ly = [math.log(y) for y in ys]
    n = len(lx)
    mx = sum(lx) / n
    my = sum(ly) / n
    sxx = sum((a - mx) ** 2 for a in lx)
    if sxx <= 0.0:
        raise ValueError("ols_log_log requires non-constant xs")
    sxy = sum((a - mx) * (b - my) for a, b in zip(lx, ly))
    syy = sum((b - my) ** 2 for b in ly)
    slope = sxy / sxx
    intercept = my - slope * mx
    r2 = (sxy * sxy) / (sxx * syy) if syy > 0 else 1.0
    return slope, intercept, r2


def fmt_si_pow10(exp: int) -> str:
    sup = str(exp).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"10{sup}"


def fmt_num(val: float) -> str:
    if val >= 1e6:
        return f"{val / 1e6:.2f}M"
    if val >= 1e4:
        return f"{val / 1e3:.1f}k"
    if val >= 100:
        return f"{val:.0f}"
    if val >= 10:
        return f"{val:.1f}"
    if val >= 1:
        return f"{val:.2f}"
    if val >= 0.01:
        return f"{val:.3f}"
    return f"{val:.2e}"


def fmt_int_count(val: float) -> str:
    """Formats an integer count (such as break-even query count K*) without spurious decimals."""
    if val >= 1e6:
        return f"{val / 1e6:.2f}M"
    if val >= 1e4:
        return f"{val / 1e3:.1f}k"
    iv = int(round(val))
    return f"{iv:,}" if iv >= 1000 else f"{iv}"


def fmt_ms_human(ms: float, with_ms_unit: bool = False) -> str:
    """Formats a duration in milliseconds with explicit 's' when >= 1,000 ms."""
    if ms >= 1000.0:
        sec = ms / 1000.0
        return f"{sec:.1f}s" if sec < 100 else f"{sec:.0f}s"
    suffix = "ms" if with_ms_unit else ""
    if ms >= 100.0:
        return f"{ms:.0f}{suffix}"
    if ms >= 10.0:
        return f"{ms:.1f}{suffix}"
    if ms >= 1.0:
        return f"{ms:.2f}{suffix}"
    return f"{ms:.3f}{suffix}"


class SvgCanvas:
    def __init__(self, width: int, height: int, title: str, subtitle: str = "") -> None:
        self.w = width
        self.h = height
        self.defs: List[str] = []
        self.els: List[str] = [
            f'<rect x="0" y="0" width="{width}" height="{height}" fill="{PALETTE["bg"]}"/>',
        ]
        self.text_boxes: List[BBox] = []
        self.legend_boxes: List[BBox] = []
        self.pill_boxes: List[BBox] = []
        self.bar_boxes: List[BBox] = []
        self.marker_boxes: List[BBox] = []
        self.data_points: List[Tuple[float, float, str]] = []
        self.segments: List[Tuple[float, float, float, float, str]] = []
        self.violations: List[str] = []

        self.add_text(
            width / 2,
            29,
            title,
            size=17.5,
            weight="700",
            fill=PALETTE["dark"],
            anchor="middle",
            tag="title",
        )
        if subtitle:
            self.add_text(
                width / 2,
                49,
                subtitle,
                size=12.0,
                fill=PALETTE["muted"],
                anchor="middle",
                tag="subtitle",
            )

    def add_def(self, snippet: str) -> None:
        self.defs.append(snippet)

    def add(self, snippet: str) -> None:
        self.els.append(snippet)

    def add_panel_clip(self, clip_id: str, x: float, y: float, w: float, h: float) -> None:
        self.add_def(
            f'<clipPath id="{clip_id}">'
            f'<rect x="{x - 1:.1f}" y="{y - 1:.1f}" width="{w + 2:.1f}" height="{h + 2:.1f}"/>'
            f"</clipPath>"
        )

    def record_point(
        self,
        px: float,
        py: float,
        panel_rect: Tuple[float, float, float, float],
        label: str,
        marker_radius: float = 4.2,
    ) -> None:
        x, y, w, h = panel_rect
        if not (x - 1.5 <= px <= x + w + 1.5 and y - 1.5 <= py <= y + h + 1.5):
            self.violations.append(
                f"Out-of-panel point {label} at ({px:.1f}, {py:.1f}) outside "
                f"[{x:.1f}..{x+w:.1f}, {y:.1f}..{y+h:.1f}]"
            )
        self.data_points.append((px, py, label))
        if marker_radius > 0.0:
            self.marker_boxes.append(
                BBox(
                    px - marker_radius,
                    py - marker_radius,
                    px + marker_radius,
                    py + marker_radius,
                    f"marker:{label}",
                )
            )

    def record_bar(
        self,
        x0: float,
        y0: float,
        w: float,
        h: float,
        panel_rect: Tuple[float, float, float, float],
        label: str,
    ) -> None:
        px, py, pw, ph = panel_rect
        x1, y1 = x0 + w, y0 + h
        if x0 < px - 1.5 or y0 < py - 1.5 or x1 > px + pw + 1.5 or y1 > py + ph + 1.5:
            self.violations.append(
                f"Out-of-panel bar {label} ({x0:.1f},{y0:.1f}..{x1:.1f},{y1:.1f})"
            )
        self.bar_boxes.append(BBox(x0, y0, x1, y1, f"bar:{label}"))

    def record_pill(
        self,
        x0: float,
        y0: float,
        w: float,
        h: float,
        panel_rect: Tuple[float, float, float, float],
        pill_id: str,
    ) -> None:
        px, py, pw, ph = panel_rect
        x1, y1 = x0 + w, y0 + h
        if x0 < px + 1.0 or y0 < py + 1.0 or x1 > px + pw - 1.0 or y1 > py + ph - 1.0:
            self.violations.append(
                f"Callout pill {pill_id} ({x0:.1f},{y0:.1f}..{x1:.1f},{y1:.1f}) "
                f"exits panel [{px:.1f}..{px+pw:.1f}, {py:.1f}..{py+ph:.1f}]"
            )
        self.pill_boxes.append(BBox(x0, y0, x1, y1, f"pill:{pill_id}"))

    def add_text(
        self,
        x: float,
        y: float,
        text: str,
        size: float = 11.0,
        weight: str = "400",
        fill: str = PALETTE["dark"],
        anchor: str = "start",
        rotate_deg: float = 0.0,
        tag: str = "text",
        check_collision: bool = True,
    ) -> BBox:
        weight_attr = f' font-weight="{weight}"' if weight != "400" else ""
        rot_attr = (
            f' transform="rotate({rotate_deg:.1f} {x:.1f} {y:.1f})"'
            if rotate_deg != 0.0
            else ""
        )
        self.els.append(
            f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" '
            f'font-size="{size}"{weight_attr} fill="{fill}"{rot_attr}>'
            f"{html.escape(text)}</text>"
        )
        # Conservative glyph width bounding box covering Segoe UI, Arial, and DejaVu/Liberation Sans
        est_w = len(text) * size * (0.57 if weight in ("600", "700") else 0.53)
        est_h = size * 1.05
        if rotate_deg == -90.0:
            bx0, bx1 = x - est_h * 0.78, x + est_h * 0.24
            by0, by1 = y - est_w / 2.0, y + est_w / 2.0
        else:
            if anchor == "middle":
                bx0, bx1 = x - est_w / 2.0, x + est_w / 2.0
            elif anchor == "end":
                bx0, bx1 = x - est_w, x
            else:
                bx0, bx1 = x, x + est_w
            by0, by1 = y - est_h * 0.84, y + est_h * 0.20

        box = BBox(bx0, by0, bx1, by1, f"{tag}:{text}")
        if bx0 < 1.0 or by0 < 1.0 or bx1 > self.w - 1.0 or by1 > self.h - 1.0:
            self.violations.append(
                f"Text out of canvas bounds: '{text}' bbox=({bx0:.1f},{by0:.1f},{bx1:.1f},{by1:.1f}) "
                f"canvas=(0,0,{self.w},{self.h})"
            )
        if check_collision:
            self.text_boxes.append(box)
        return box

    def render_xml(self) -> str:
        header = (
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{self.w}" height="{self.h}" '
            f'viewBox="0 0 {self.w} {self.h}" '
            f'style="background:{PALETTE["bg"]};font-family:{FONT};">'
        )
        parts = [header]
        if self.defs:
            parts.append("<defs>\n" + "\n".join(self.defs) + "\n</defs>")
        parts.extend(self.els)
        parts.append("</svg>")
        return "\n".join(parts)

    @staticmethod
    def _seg_hits_box(
        x0: float, y0: float, x1: float, y1: float, box: BBox
    ) -> bool:
        # Liang-Barsky segment-vs-AABB intersection test
        dx, dy = x1 - x0, y1 - y0
        p = [-dx, dx, -dy, dy]
        q = [x0 - box.x0, box.x1 - x0, y0 - box.y0, box.y1 - y0]
        u1, u2 = 0.0, 1.0
        for pi, qi in zip(p, q):
            if pi == 0.0:
                if qi < 0.0:
                    return False
            else:
                t = qi / pi
                if pi < 0.0:
                    if t > u2:
                        return False
                    if t > u1:
                        u1 = t
                else:
                    if t < u1:
                        return False
                    if t < u2:
                        u2 = t
        return u1 <= u2

    def verify(self, fig_name: str) -> List[str]:
        issues = list(self.violations)
        xml_str = self.render_xml()
        try:
            ET.fromstring(xml_str)
        except ET.ParseError as exc:
            issues.append(f"Invalid XML in {fig_name}: {exc}")

        # 1. Pairwise text-box collisions (zero negative-padding forgiveness)
        for i in range(len(self.text_boxes)):
            for j in range(i + 1, len(self.text_boxes)):
                a, b = self.text_boxes[i], self.text_boxes[j]
                if a.intersects(b, pad=0.0):
                    issues.append(
                        f"Text overlap in {fig_name}: [{a.tag}] vs [{b.tag}]"
                    )

        # 2. Data markers vs all text boxes (catches ref-line labels hitting curve markers)
        for mbox in self.marker_boxes:
            for tb in self.text_boxes:
                if mbox.intersects(tb, pad=0.5):
                    issues.append(
                        f"Marker [{mbox.tag}] overlaps text [{tb.tag}] in {fig_name}"
                    )

        # 3. Plotted bars vs other bars, all text boxes, and legend/pill boxes
        for i, bbox in enumerate(self.bar_boxes):
            for bbox2 in self.bar_boxes[i + 1 :]:
                if bbox.intersects(bbox2, pad=-0.2):
                    issues.append(
                        f"Bar [{bbox.tag}] overlaps bar [{bbox2.tag}] in {fig_name}"
                    )
            for tb in self.text_boxes:
                if bbox.intersects(tb, pad=0.5):
                    issues.append(
                        f"Bar [{bbox.tag}] overlaps text [{tb.tag}] in {fig_name}"
                    )
            for lbox in self.legend_boxes + self.pill_boxes:
                if bbox.intersects(lbox, pad=1.5):
                    issues.append(
                        f"Bar [{bbox.tag}] overlaps box [{lbox.tag}] in {fig_name}"
                    )

        # 4. Legend boxes vs markers, pills, and non-member text boxes
        for i, lbox in enumerate(self.legend_boxes):
            for px, py, plbl in self.data_points:
                if (lbox.x0 - 2.5 <= px <= lbox.x1 + 2.5) and (
                    lbox.y0 - 2.5 <= py <= lbox.y1 + 2.5
                ):
                    issues.append(
                        f"Legend [{lbox.tag}] occludes data point {plbl} at ({px:.1f},{py:.1f})"
                    )
            for mbox in self.marker_boxes:
                if lbox.intersects(mbox, pad=1.5):
                    issues.append(
                        f"Legend [{lbox.tag}] overlaps marker [{mbox.tag}] in {fig_name}"
                    )
            for pbox in self.pill_boxes:
                if lbox.intersects(pbox, pad=2.0):
                    issues.append(
                        f"Legend [{lbox.tag}] overlaps callout pill [{pbox.tag}] in {fig_name}"
                    )
            for lbox2 in self.legend_boxes[i + 1 :]:
                if lbox.intersects(lbox2, pad=2.0):
                    issues.append(
                        f"Legend [{lbox.tag}] overlaps legend [{lbox2.tag}] in {fig_name}"
                    )
            prefix = f"{lbox.tag}_item:"
            for tb in self.text_boxes:
                if not tb.tag.startswith(prefix) and lbox.intersects(tb, pad=2.0):
                    issues.append(
                        f"Legend [{lbox.tag}] overlaps text [{tb.tag}] in {fig_name}"
                    )

        # 5. Callout pills vs other callout pills, markers, and non-member text boxes
        for i, pbox in enumerate(self.pill_boxes):
            pill_id = pbox.tag.split(":", 1)[1]
            own_prefix = f"callout_{pill_id}:"
            for pbox2 in self.pill_boxes[i + 1 :]:
                if pbox.intersects(pbox2, pad=2.0):
                    issues.append(
                        f"Callout pill [{pbox.tag}] overlaps [{pbox2.tag}] in {fig_name}"
                    )
            for mbox in self.marker_boxes:
                if pbox.intersects(mbox, pad=1.5):
                    issues.append(
                        f"Callout pill [{pbox.tag}] overlaps marker [{mbox.tag}] in {fig_name}"
                    )
            for tb in self.text_boxes:
                if not tb.tag.startswith(own_prefix) and pbox.intersects(tb, pad=1.5):
                    issues.append(
                        f"Callout pill [{pbox.tag}] overlaps text [{tb.tag}] in {fig_name}"
                    )

        # 6. Segments (polylines, whiskers, leader lines) vs legends, pills, & protected labels
        protected_boxes = (
            list(self.legend_boxes)
            + list(self.pill_boxes)
            + [
                tb
                for tb in self.text_boxes
                if tb.tag.startswith(("callout_", "ref_line_lbl:", "mr32_note:", "bar_val:", "t3_gap"))
            ]
        )
        for sx0, sy0, sx1, sy1, slbl in self.segments:
            for pbox in protected_boxes:
                # Allow a callout's own leader line to terminate at its own pill center
                if slbl.startswith("leader:"):
                    lid = slbl.split(":", 1)[1]
                    if pbox.tag == f"pill:{lid}" or pbox.tag.startswith(f"callout_{lid}:"):
                        continue
                # Allow faint background reference polylines to pass behind ref_line_lbl / callouts if needed,
                # except NEVER through legends or pills!
                if slbl.startswith("ref_slope:") and pbox.tag.startswith("ref_line_lbl:"):
                    continue
                if self._seg_hits_box(sx0, sy0, sx1, sy1, pbox):
                    issues.append(
                        f"Segment [{slbl}] intersects [{pbox.tag}] in {fig_name}"
                    )
        return issues

    def save(self, path: Path, strict: bool = True) -> None:
        issues = self.verify(path.name)
        if issues and strict:
            msg = "\n  - ".join([f"Layout verification failed for {path.name}:"] + issues)
            raise RuntimeError(msg)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(self.render_xml(), encoding="utf-8")


def draw_panel_frame(
    svg: SvgCanvas, x: float, y: float, w: float, h: float, title: str, clip_id: str
) -> Tuple[float, float, float, float]:
    svg.add_panel_clip(clip_id, x, y, w, h)
    svg.add(
        f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" '
        f'fill="{PALETTE["panel"]}" stroke="{PALETTE["border"]}" stroke-width="1.1" rx="4"/>'
    )
    svg.add_text(
        x + w / 2,
        y - 11,
        title,
        size=13.2,
        weight="600",
        fill=PALETTE["dark"],
        anchor="middle",
        tag=f"panel_title:{clip_id}",
    )
    return (x, y, w, h)


def draw_axes(
    svg: SvgCanvas,
    rect: Tuple[float, float, float, float],
    x_min: float,
    x_max: float,
    y_min: float,
    y_max: float,
    x_label: str,
    y_label: str,
    x_ticks: Sequence[Tuple[float, str]],
    y_ticks: Sequence[Tuple[float, str]],
    x_log: bool = True,
    y_log: bool = True,
    y_label_offset: float = 56.0,
    x_minor_ticks: Sequence[float] = (),
) -> Tuple[Callable[[float], float], Callable[[float], float]]:
    x, y, w, h = rect
    lx0, lx1 = (math.log10(x_min), math.log10(x_max)) if x_log else (x_min, x_max)
    ly0, ly1 = (math.log10(y_min), math.log10(y_max)) if y_log else (y_min, y_max)

    def sx(v: float) -> float:
        lv = math.log10(v) if x_log else v
        return x + (lv - lx0) / (lx1 - lx0) * w

    def sy(v: float) -> float:
        lv = math.log10(v) if y_log else v
        return y + h - (lv - ly0) / (ly1 - ly0) * h

    for xm in x_minor_ticks:
        px = sx(xm)
        if x - 0.5 <= px <= x + w + 0.5:
            svg.add(
                f'<line x1="{px:.1f}" y1="{y:.1f}" x2="{px:.1f}" y2="{y+h:.1f}" '
                f'stroke="{PALETTE["grid_minor"]}" stroke-width="1" stroke-dasharray="2,2"/>'
            )

    for xv, lbl in x_ticks:
        px = sx(xv)
        if x - 0.5 <= px <= x + w + 0.5:
            svg.add(
                f'<line x1="{px:.1f}" y1="{y:.1f}" x2="{px:.1f}" y2="{y+h:.1f}" '
                f'stroke="{PALETTE["grid"]}" stroke-width="1"/>'
            )
            if lbl:
                svg.add_text(
                    px,
                    y + h + 17,
                    lbl,
                    size=10.8,
                    fill=PALETTE["slate"],
                    anchor="middle",
                    tag="xtick",
                )

    for yv, lbl in y_ticks:
        py = sy(yv)
        if y - 0.5 <= py <= y + h + 0.5:
            svg.add(
                f'<line x1="{x:.1f}" y1="{py:.1f}" x2="{x+w:.1f}" y2="{py:.1f}" '
                f'stroke="{PALETTE["grid"]}" stroke-width="1"/>'
            )
            if lbl:
                svg.add_text(
                    x - 8,
                    py + 3.8,
                    lbl,
                    size=10.8,
                    fill=PALETTE["slate"],
                    anchor="end",
                    tag="ytick",
                )

    svg.add_text(
        x + w / 2,
        y + h + 38,
        x_label,
        size=12.0,
        weight="600",
        fill=PALETTE["dark"],
        anchor="middle",
        tag="xlabel",
    )
    svg.add_text(
        x - y_label_offset,
        y + h / 2,
        y_label,
        size=12.0,
        weight="600",
        fill=PALETTE["dark"],
        anchor="middle",
        rotate_deg=-90.0,
        tag="ylabel",
    )
    return sx, sy


def draw_marker(svg: SvgCanvas, px: float, py: float, color: str, marker: str) -> None:
    if marker == "circle":
        svg.add(
            f'<circle cx="{px:.1f}" cy="{py:.1f}" r="3.6" fill="{color}" '
            f'stroke="#FFFFFF" stroke-width="1.2"/>'
        )
    elif marker == "square":
        svg.add(
            f'<rect x="{px-3.3:.1f}" y="{py-3.3:.1f}" width="6.6" height="6.6" '
            f'fill="{color}" stroke="#FFFFFF" stroke-width="1.1"/>'
        )
    elif marker == "diamond":
        svg.add(
            f'<polygon points="{px:.1f},{py-4.5:.1f} {px+4.5:.1f},{py:.1f} '
            f'{px:.1f},{py+4.5:.1f} {px-4.5:.1f},{py:.1f}" '
            f'fill="{color}" stroke="#FFFFFF" stroke-width="1.1"/>'
        )
    elif marker == "triangle":
        svg.add(
            f'<polygon points="{px:.1f},{py-4.4:.1f} {px+4.2:.1f},{py+3.5:.1f} '
            f'{px-4.2:.1f},{py+3.5:.1f}" fill="{color}" stroke="#FFFFFF" stroke-width="1.1"/>'
        )


def draw_polyline(
    svg: SvgCanvas,
    pts: Sequence[Tuple[float, float]],
    color: str,
    panel_rect: Tuple[float, float, float, float],
    clip_id: str,
    series_name: str,
    width: float = 2.3,
    dash: str = "",
    marker: str = "circle",
    record_markers: bool = True,
    record_segments: bool = True,
    opacity: float = 1.0,
) -> None:
    if not pts:
        return
    pstr = " ".join(f"{px:.1f},{py:.1f}" for px, py in pts)
    dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
    op_attr = f' opacity="{opacity:.2f}"' if opacity < 1.0 else ""
    svg.add(
        f'<polyline clip-path="url(#{clip_id})" fill="none" stroke="{color}" '
        f'stroke-width="{width}" stroke-linejoin="round" stroke-linecap="round"'
        f'{dash_attr}{op_attr} points="{pstr}"/>'
    )
    if record_segments:
        px0, py0, pw, ph = panel_rect
        for idx in range(len(pts) - 1):
            x0, y0 = pts[idx]
            x1, y1 = pts[idx + 1]
            # Only record visible in-panel segments
            if max(x0, x1) >= px0 and min(x0, x1) <= px0 + pw and max(y0, y1) >= py0 and min(y0, y1) <= py0 + ph:
                svg.segments.append((x0, y0, x1, y1, series_name))
    m_rad = 0.0 if marker == "none" else 4.3
    for idx, (px, py) in enumerate(pts):
        if record_markers:
            svg.record_point(px, py, panel_rect, f"{series_name}[{idx}]", marker_radius=m_rad)
        if marker != "none":
            draw_marker(svg, px, py, color, marker)


def draw_iqr_whisker(
    svg: SvgCanvas,
    px: float,
    py_lo: float,
    py_hi: float,
    color: str,
    cap: float = 3.0,
    record_seg: bool = False,
    label: str = "whisker",
) -> None:
    if abs(py_hi - py_lo) < 1.2:
        return
    svg.add(
        f'<line x1="{px:.1f}" y1="{py_lo:.1f}" x2="{px:.1f}" y2="{py_hi:.1f}" '
        f'stroke="{color}" stroke-width="1.2" opacity="0.85"/>'
    )
    svg.add(
        f'<line x1="{px-cap:.1f}" y1="{py_lo:.1f}" x2="{px+cap:.1f}" y2="{py_lo:.1f}" '
        f'stroke="{color}" stroke-width="1.2" opacity="0.85"/>'
    )
    svg.add(
        f'<line x1="{px-cap:.1f}" y1="{py_hi:.1f}" x2="{px+cap:.1f}" y2="{py_hi:.1f}" '
        f'stroke="{color}" stroke-width="1.2" opacity="0.85"/>'
    )
    if record_seg:
        svg.segments.append((px, py_lo, px, py_hi, label))
        svg.segments.append((px - cap, py_hi, px + cap, py_hi, label))


def draw_callout_pill(
    svg: SvgCanvas,
    target_x: float,
    target_y: float,
    box_cx: float,
    box_cy: float,
    text: str,
    color: str,
    panel_rect: Tuple[float, float, float, float],
    pill_id: str,
    font_size: float = 10.2,
    pad_x: float = 6.0,
) -> None:
    est_w = len(text) * font_size * 0.58 + 2 * pad_x
    est_h = font_size + 7.5
    px, py, pw, ph = panel_rect
    # Clamp pill horizontally and vertically inside the panel frame with 4 px safety margin
    half_w, half_h = est_w / 2.0, est_h / 2.0
    box_cx = min(max(box_cx, px + half_w + 4.0), px + pw - half_w - 4.0)
    box_cy = min(max(box_cy, py + half_h + 4.0), py + ph - half_h - 4.0)
    bx = box_cx - half_w
    by = box_cy - half_h

    svg.add(
        f'<line x1="{target_x:.1f}" y1="{target_y:.1f}" x2="{box_cx:.1f}" y2="{box_cy:.1f}" '
        f'stroke="{color}" stroke-width="1.15" stroke-dasharray="2.5,2"/>'
    )
    svg.segments.append((target_x, target_y, box_cx, box_cy, f"leader:{pill_id}"))
    svg.add(
        f'<circle cx="{target_x:.1f}" cy="{target_y:.1f}" r="4.8" fill="none" '
        f'stroke="{color}" stroke-width="1.9"/>'
    )
    svg.add(
        f'<rect x="{bx:.1f}" y="{by:.1f}" width="{est_w:.1f}" height="{est_h:.1f}" '
        f'fill="#FFFFFF" fill-opacity="0.96" stroke="{color}" stroke-width="1.1" rx="3.5"/>'
    )
    svg.record_pill(bx, by, est_w, est_h, panel_rect, pill_id)
    svg.add_text(
        box_cx,
        box_cy + font_size * 0.34,
        text,
        size=font_size,
        weight="700",
        fill=color,
        anchor="middle",
        tag=f"callout_{pill_id}",
    )


def draw_legend(
    svg: SvgCanvas,
    x: float,
    y: float,
    items: Sequence[Tuple[str, str, str, str]],
    box_w: float = 205.0,
    tag: str = "legend",
    is_bar: bool = False,
) -> None:
    row_h = 18.0
    box_h = 10.0 + row_h * len(items)
    svg.add(
        f'<rect x="{x:.1f}" y="{y:.1f}" width="{box_w:.1f}" height="{box_h:.1f}" '
        f'fill="#FFFFFF" fill-opacity="0.95" stroke="{PALETTE["border"]}" stroke-width="1" rx="4"/>'
    )
    svg.legend_boxes.append(BBox(x, y, x + box_w, y + box_h, tag))
    for idx, (label, color, dash, marker) in enumerate(items):
        cy = y + 14.0 + idx * row_h
        if is_bar:
            svg.add(
                f'<rect x="{x+11:.1f}" y="{cy-5.5:.1f}" width="14" height="10" '
                f'fill="{color}" rx="1.8"/>'
            )
        else:
            dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
            svg.add(
                f'<line x1="{x+9:.1f}" y1="{cy:.1f}" x2="{x+31:.1f}" y2="{cy:.1f}" '
                f'stroke="{color}" stroke-width="2.3"{dash_attr}/>'
            )
            if marker != "none":
                draw_marker(svg, x + 20.0, cy, color, marker)
        svg.add_text(
            x + 38.0,
            cy + 3.8,
            label,
            size=10.8,
            fill=PALETTE["dark"],
            tag=f"{tag}_item",
        )


def draw_bottom_legend_strip(
    svg: SvgCanvas,
    y: float,
    items: Sequence[Tuple[str, str]],
) -> None:
    """Draws a centered horizontal bar-legend strip safely below axis titles."""
    item_widths = [24.0 + len(lbl) * 6.3 + 20.0 for lbl, _ in items]
    total_w = sum(item_widths) - 20.0
    box_pad_x = 16.0
    box_x = (svg.w - total_w) / 2.0 - box_pad_x
    box_w = total_w + 2 * box_pad_x
    if box_x < 2.0 or box_x + box_w > svg.w - 2.0 or y + 12.0 > svg.h - 1.0:
        svg.violations.append(
            f"Bottom legend strip ({box_x:.1f}..{box_x+box_w:.1f}, {y-14:.1f}..{y+12:.1f}) exits canvas"
        )
    svg.add(
        f'<rect x="{box_x:.1f}" y="{y - 14:.1f}" width="{box_w:.1f}" height="26" '
        f'fill="{PALETTE["panel"]}" stroke="{PALETTE["border"]}" stroke-width="1" rx="4"/>'
    )
    svg.legend_boxes.append(BBox(box_x, y - 14.0, box_x + box_w, y + 12.0, "bottom_legend"))
    cur_x = box_x + box_pad_x
    for (lbl, col), iw in zip(items, item_widths):
        svg.add(
            f'<rect x="{cur_x:.1f}" y="{y - 7:.1f}" width="12" height="12" '
            f'fill="{col}" rx="2"/>'
        )
        svg.add_text(
            cur_x + 17.0,
            y + 3.2,
            lbl,
            size=11.0,
            weight="600",
            fill=PALETTE["dark"],
            tag="bottom_legend_item",
        )
        cur_x += iw


# ----------------------------------------------------------------------------
# Figure 1: Track 1 — Sieve Crossover & Break-Even K*(N)
# ----------------------------------------------------------------------------
def plot_track1(results_dir: Path, out_dir: Path, strict: bool = True) -> None:
    sieve_rows = load_csv(results_dir / "track1_sieve.csv")
    be_rows = load_csv(results_dir / "track1_breakeven.csv")

    avail_limits = sorted({int(r["limit_N"]) for r in sieve_rows})
    target_n = avail_limits[-1]
    exp_n = round(math.log10(target_n))
    n_label = fmt_si_pow10(exp_n) if 10**exp_n == target_n else f"{target_n:,}"
    ref_sieve = next(
        r for r in sieve_rows if int(r["limit_N"]) == target_n and r["algorithm"] == "Sieve_Bulk"
    )
    b_ms_disp = float(ref_sieve["build_ms"])
    mem_b = int(ref_sieve["memory_bytes"])
    mem_disp = (
        f"{mem_b / (1024 * 1024):.2f} MiB"
        if mem_b >= 1024 * 1024
        else f"{mem_b / 1024:.1f} KiB"
    )

    svg = SvgCanvas(
        1220,
        535,
        "Track 1: Sieve of Eratosthenes vs. Point Primality Tests (Preprocessing + Bulk Queries)",
        f"Segmented odd-only {{3,5,7}}-wheel Sieve ({b_ms_disp:.2f} ms / {mem_disp} at N={n_label}) vs. Montgomery64 MR and Miller-GRH",
    )

    target_k_vals = sorted(
        {float(r["query_count_K"]) for r in sieve_rows if int(r["limit_N"]) == target_n}
    )
    min_k, max_k = target_k_vals[0], target_k_vals[-1]
    max_t = max(
        float(r["total_median_ms"])
        for r in sieve_rows
        if int(r["limit_N"]) == target_n and r["query_dist"] == "primes"
    )
    target_be = {
        r["comparator"]: r
        for r in be_rows
        if int(r["limit_N"]) == target_n and r["query_dist"] == "primes"
    }
    min_k_star = min(
        (float(r["breakeven_K_star"]) for r in target_be.values() if float(r["breakeven_K_star"]) > 0),
        default=min_k,
    )
    x_min_l = 42.0 if min_k_star < min_k else 750.0
    y_min_l = 0.04 if min_k_star < min_k else 0.12

    # Left panel: Total time vs K at target_n, primes workload
    lrect = draw_panel_frame(
        svg,
        92,
        94,
        490,
        360,
        f"Total Latency vs. Query Count K (N = {n_label}, Primes Workload)",
        "clip_t1_left",
    )
    min_exp_x = math.ceil(math.log10(x_min_l))
    max_exp_x = round(math.log10(max_k))
    sx, sy = draw_axes(
        svg,
        lrect,
        x_min=x_min_l,
        x_max=max_k * 1.35,
        y_min=y_min_l,
        y_max=max(1.6e4, max_t * 2.1),
        x_label="Number of Queries K (log scale)",
        y_label="Total Time: Build + Queries (log scale)",
        x_ticks=[(10.0**e, fmt_si_pow10(e)) for e in range(min_exp_x, max_exp_x + 1)],
        y_ticks=[
            (0.2, "0.2 ms"),
            (1, "1 ms"),
            (10, "10 ms"),
            (100, "100 ms"),
            (1000, "1 s"),
            (10000, "10 s"),
        ],
        y_label_offset=62.0,
    )

    algos = [
        ("Sieve_Bulk", "Sieve (Build + Query)", PALETTE["dark"], "", "circle"),
        ("MR_u32", "MR_u32 (3 bases)", PALETTE["blue"], "", "square"),
        ("MR_Sinclair7", "MR_Sinclair7 (7 bases)", PALETTE["sky"], "", "diamond"),
        ("MillerGRH_LLS_Table", "Miller-GRH LLS (Table)", PALETTE["orange"], "", "triangle"),
        ("MillerGRH_Bach_Table", "Miller-GRH Bach (Table)", PALETTE["vermilion"], "6,3", "circle"),
    ]
    for key, lbl, col, dash, mkr in algos:
        sub = sorted(
            (
                float(r["query_count_K"]),
                float(r["total_median_ms"]),
                float(r["query_iqr_ms"]),
            )
            for r in sieve_rows
            if int(r["limit_N"]) == target_n
            and r["query_dist"] == "primes"
            and r["algorithm"] == key
        )
        # When K* < min_k (e.g. --quick mode at N=10^6), draw faint linear-model extension down to x_min_l
        # so the crossover circles visually sit on the true intersection of Sieve and each point test.
        if min_k_star < min_k and sub:
            k0, med0, _ = sub[0]
            if key == "Sieve_Bulk":
                s_row = next(iter(target_be.values()))
                s_build = float(s_row["sieve_build_ms"])
                s_ns = float(s_row["sieve_ns_per_query"])
                ext_pts = [
                    (sx(xv), sy(s_build + xv * s_ns * 1e-6))
                    for xv in [x_min_l * 1.05, min_k]
                ]
            elif key in target_be:
                a_ns = float(target_be[key]["algo_ns_per_query"])
                k_ext = max(x_min_l * 1.05, (y_min_l * 1.05 * 1e6) / a_ns)
                ext_pts = [(sx(k_ext), sy(k_ext * a_ns * 1e-6)), (sx(k0), sy(med0))]
            else:
                ext_pts = []
            if ext_pts:
                draw_polyline(
                    svg,
                    ext_pts,
                    col,
                    lrect,
                    "clip_t1_left",
                    f"ext_{key}",
                    1.4,
                    "2,2.5",
                    marker="none",
                    record_markers=False,
                    record_segments=False,
                    opacity=0.55,
                )

        for k_v, med_v, iqr_v in sub:
            lo_v = max(y_min_l * 1.08, med_v - 0.5 * iqr_v)
            hi_v = med_v + 0.5 * iqr_v
            draw_iqr_whisker(
                svg,
                sx(k_v),
                sy(lo_v),
                sy(hi_v),
                col,
                record_seg=True,
                label=f"whisker:t1_{key}[{k_v}]",
            )
        draw_polyline(
            svg,
            [(sx(k_v), sy(med_v)) for k_v, med_v, _ in sub],
            col,
            lrect,
            "clip_t1_left",
            lbl,
            2.4,
            dash,
            mkr,
        )

    # Annotate crossover points K* at target_n (primes) safely inside panel bounds
    if min_k_star < min_k:
        callouts = [
            ("MillerGRH_Bach_Table", PALETTE["vermilion"], 18.0, -44.0),
            ("MillerGRH_LLS_Table", PALETTE["orange"], 20.0, 32.0),
            ("MR_Sinclair7", PALETTE["sky"], -10.0, -34.0),
            ("MR_u32", PALETTE["blue"], 38.0, 30.0),
        ]
    else:
        callouts = [
            ("MillerGRH_Bach_Table", PALETTE["vermilion"], -36.0, -34.0),
            ("MillerGRH_LLS_Table", PALETTE["orange"], 2.0, 26.0),
            ("MR_Sinclair7", PALETTE["sky"], -22.0, -32.0),
            ("MR_u32", PALETTE["blue"], 32.0, 32.0),
        ]
    for comp, col, dx_off, dy_off in callouts:
        row = target_be.get(comp)
        if row is None:
            continue
        k_star = float(row["breakeven_K_star"])
        if k_star < x_min_l * 1.05 or k_star > max_k * 1.3:
            continue
        t_cross = float(row["sieve_build_ms"]) + k_star * float(row["sieve_ns_per_query"]) * 1e-6
        px, py = sx(k_star), sy(t_cross)
        draw_callout_pill(
            svg,
            px,
            py,
            px + dx_off,
            py + dy_off,
            f"K*={fmt_int_count(k_star)}",
            col,
            lrect,
            f"t1_{comp}",
        )

    draw_legend(
        svg,
        lrect[0] + 12,
        lrect[1] + 10,
        [(lbl, col, dash, mkr) for _, lbl, col, dash, mkr in algos],
        box_w=194,
        tag="leg_t1_left",
    )

    # Right panel: Break-even K*(N) vs N across workloads
    rrect = draw_panel_frame(
        svg,
        675,
        94,
        495,
        360,
        "Break-Even Query Count K*(N) vs. Range N",
        "clip_t1_right",
    )
    min_n = min(avail_limits)
    sx2, sy2 = draw_axes(
        svg,
        rrect,
        x_min=min_n * 0.7,
        x_max=target_n * 1.5,
        y_min=4.5,
        y_max=4.5e6,
        x_label="Sieve Range Upper Bound N (log scale)",
        y_label="Break-Even Query Count K*(N)",
        x_ticks=[
            (float(lim), fmt_si_pow10(round(math.log10(lim))))
            for lim in avail_limits
        ],
        y_ticks=[
            (10, "10"),
            (100, "10²"),
            (1e3, "10³"),
            (1e4, "10⁴"),
            (1e5, "10⁵"),
            (1e6, "10⁶"),
        ],
        y_label_offset=54.0,
    )

    be_series = [
        ("MR_u32", "uniform", "vs MR_u32 (uniform)", PALETTE["blue"], "", "square"),
        ("MR_u32", "odd", "vs MR_u32 (odd, ≈½ uniform)", PALETTE["indigo"], "2.5,2.5", "triangle"),
        ("MR_u32", "primes", "vs MR_u32 (primes)", PALETTE["blue"], "6,3", "square"),
        ("MR_Sinclair7", "primes", "vs MR_Sinclair7 (primes)", PALETTE["sky"], "", "diamond"),
        ("MillerGRH_LLS_Table", "uniform", "vs GRH-LLS (uniform)", PALETTE["orange"], "", "circle"),
        ("MillerGRH_LLS_Table", "primes", "vs GRH-LLS (primes)", PALETTE["orange"], "6,3", "circle"),
        ("MillerGRH_Bach_Table", "primes", "vs GRH-Bach (primes)", PALETTE["vermilion"], "6,3", "triangle"),
    ]
    for comp, dist, lbl, col, dash, mkr in be_series:
        pts = sorted(
            (float(r["limit_N"]), float(r["breakeven_K_star"]))
            for r in be_rows
            if r["comparator"] == comp and r["query_dist"] == dist
        )
        draw_polyline(
            svg,
            [(sx2(n), sy2(k)) for n, k in pts],
            col,
            rrect,
            "clip_t1_right",
            lbl,
            2.2,
            dash,
            mkr,
        )

    draw_legend(
        svg,
        rrect[0] + 12,
        rrect[1] + 10,
        [(lbl, col, dash, mkr) for _, _, lbl, col, dash, mkr in be_series],
        box_w=220,
        tag="leg_t1_right",
    )
    svg.save(out_dir / "track1_sieve_breakeven.svg", strict=strict)


# ----------------------------------------------------------------------------
# Figure 2: Track 2 — 64-bit Comparison Across Categories & Bit-Widths
# ----------------------------------------------------------------------------
def plot_track2(results_dir: Path, out_dir: Path, strict: bool = True) -> None:
    rows = load_csv(results_dir / "track2_64bit.csv")

    rows64 = [r for r in rows if int(r["bits"]) == 64]
    n_p_main = max(int(r["dataset_size"]) for r in rows64 if r["category"] == "primes")
    n_p_min = min(int(r["dataset_size"]) for r in rows64 if r["category"] == "primes")
    n_comp = max(int(r["dataset_size"]) for r in rows64 if r["category"] == "composites")
    n_adv = max(int(r["dataset_size"]) for r in rows64 if r["category"] == "adversarial")
    p_n_str = (
        f"n={n_p_main:,} ({n_p_min:,} AllInt/M1976)"
        if n_p_min != n_p_main
        else f"n={n_p_main:,}"
    )

    import csv as _csv

    _t2_csv = results_dir / "track2_64bit.csv"
    with _t2_csv.open("r", encoding="utf-8", newline="") as _fh:
        _prime_iqr_pct = sorted(
            100.0 * float(r["iqr_ms"]) / float(r["median_ms"])
            for r in _csv.DictReader(_fh)
            if r.get("category") == "primes" and float(r.get("median_ms") or 0.0) > 0.0
        )
    if _prime_iqr_pct:
        _mid = len(_prime_iqr_pct) // 2
        _p_iqr_med = (
            _prime_iqr_pct[_mid]
            if len(_prime_iqr_pct) % 2 == 1
            else 0.5 * (_prime_iqr_pct[_mid - 1] + _prime_iqr_pct[_mid])
        )
        _p_iqr_str = f"IQR med {_p_iqr_med:.2f}%, max {_prime_iqr_pct[-1]:.2f}%"
    else:
        _p_iqr_str = "IQR n/a"

    svg = SvgCanvas(
        1240,
        568,
        "Track 2: 64-bit Primality Algorithms Across Input Categories & Bit-Widths",
        f"Shared Montgomery64 kernel; Primes ({p_n_str}, {_p_iqr_str}) vs. Semiprimes, Composites (n={n_comp:,}), & Adversarial (n={n_adv:,})",
    )

    # 7 algorithms including PerCallSieve (demonstrating ~5.8x per-call sieve overhead on composites)
    bar_algos = [
        ("MR_Sinclair7", "MR Sinclair-7", PALETTE["blue"], "square"),
        ("MR_Primes12", "MR Primes-12", PALETTE["sky"], "diamond"),
        ("MillerGRH_LLS_Table", "GRH LLS (Table)", PALETTE["orange"], "circle"),
        ("MillerGRH_LLS_PerCallSieve", "GRH LLS (PerCall)", PALETTE["teal"], "triangle"),
        ("MillerGRH_Bach_Table", "GRH Bach (Table)", PALETTE["vermilion"], "circle"),
        ("MillerGRH_LLS_AllIntegers", "GRH LLS (AllInt)", PALETTE["purple"], "square"),
        ("Miller_1976_Original_LLS", "Miller 1976 Orig.", PALETTE["green"], "diamond"),
    ]

    # Left panel: Grouped log-bar chart at 64-bit
    lrect = draw_panel_frame(
        svg,
        92,
        94,
        530,
        350,
        "Per-Item Median Latency at 64-bit by Category (µs, Log Scale)",
        "clip_t2_left",
    )
    lx, ly, lw, lh = lrect
    cats = ["primes", "semiprimes", "composites", "adversarial"]
    cat_labels = [
        ("Primes", "(worst case)"),
        ("Semiprimes", "(balanced p·q)"),
        ("Odd Composites", "(random odd)"),
        ("Adversarial", f"({n_adv} SPRP/Carm.)"),
    ]

    y_min, y_max = 0.08, 1200.0
    ly0, ly1 = math.log10(y_min), math.log10(y_max)

    def sy(v: float) -> float:
        return ly + lh - (math.log10(v) - ly0) / (ly1 - ly0) * lh

    for yv, lbl in [
        (0.1, "0.1 µs"),
        (1, "1 µs"),
        (10, "10 µs"),
        (100, "100 µs"),
        (1000, "1 ms"),
    ]:
        py = sy(yv)
        svg.add(
            f'<line x1="{lx:.1f}" y1="{py:.1f}" x2="{lx+lw:.1f}" y2="{py:.1f}" '
            f'stroke="{PALETTE["grid"]}" stroke-width="1"/>'
        )
        svg.add_text(
            lx - 8, py + 3.8, lbl, size=10.8, fill=PALETTE["slate"], anchor="end", tag="ytick"
        )

    lookup64 = {
        (r["category"], r["algorithm"]): (
            float(r["us_per_item"]),
            float(r["iqr_ms"]) * 1000.0 / float(r["dataset_size"]),
        )
        for r in rows64
    }

    group_w = lw / len(cats)
    bar_w = (group_w - 20.0) / len(bar_algos)
    # Selected non-overlapping bars to annotate per category
    label_bars = {
        "primes": {
            "MR_Sinclair7",
            "MillerGRH_LLS_Table",
            "MillerGRH_Bach_Table",
            "MillerGRH_LLS_AllIntegers",
            "Miller_1976_Original_LLS",
        },
        "semiprimes": {
            "MR_Sinclair7",
            "MillerGRH_LLS_PerCallSieve",
            "Miller_1976_Original_LLS",
        },
        "composites": {
            "MR_Sinclair7",
            "MillerGRH_LLS_PerCallSieve",
            "Miller_1976_Original_LLS",
        },
        "adversarial": {
            "MR_Sinclair7",
            "MillerGRH_LLS_PerCallSieve",
            "Miller_1976_Original_LLS",
        },
    }

    for ci, (cat, (cl0, cl1)) in enumerate(zip(cats, cat_labels)):
        gx = lx + ci * group_w + 10.0
        cat_tops: List[float] = []
        for ai, (akey, _, _, _) in enumerate(bar_algos):
            v_a, q_a = lookup64[(cat, akey)]
            cat_tops.append(min(sy(v_a), sy(v_a + 0.5 * q_a)))

        for ai, (akey, _, col, _) in enumerate(bar_algos):
            val, iqr_us = lookup64[(cat, akey)]
            bx = gx + ai * bar_w
            by = sy(val)
            bh = (ly + lh) - by
            svg.record_bar(bx, by, bar_w - 2.0, bh, lrect, f"64b_{cat}_{akey}")
            svg.add(
                f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w - 2.0:.1f}" '
                f'height="{bh:.1f}" fill="{col}" rx="1.5"/>'
            )
            lo_us = max(y_min * 1.05, val - 0.5 * iqr_us)
            hi_us = val + 0.5 * iqr_us
            py_hi = sy(hi_us)
            draw_iqr_whisker(
                svg,
                bx + (bar_w - 2.0) / 2.0,
                sy(lo_us),
                py_hi,
                PALETTE["dark"],
                cap=2.2,
                record_seg=True,
                label=f"whisker:64b_{cat}_{akey}",
            )
            if akey in label_bars[cat]:
                top_y = cat_tops[ai]
                dx_lbl = 0.0
                dy_lbl = -5.5
                if akey == "MR_Sinclair7":
                    if cat == "primes":
                        dx_lbl = -4.2
                    elif cat == "adversarial":
                        # Lift above adjacent MR_Primes12 (~3.6 px taller) and shift slightly left
                        top_y = min(top_y, cat_tops[ai + 1])
                        dx_lbl = -2.5
                        dy_lbl = -5.0
                elif cat == "primes" and akey == "MillerGRH_LLS_Table":
                    top_y = min(top_y, cat_tops[ai + 1])
                    dx_lbl = -2.0
                elif cat == "primes" and akey == "MillerGRH_Bach_Table":
                    # Shift away from taller adjacent AllIntegers bar on the right
                    dx_lbl = -4.5
                    dy_lbl = -6.0
                elif cat == "primes" and akey == "Miller_1976_Original_LLS":
                    # Shift into open inter-group margin away from AllIntegers bar on the left
                    dx_lbl = 4.5
                    dy_lbl = -5.5
                svg.add_text(
                    bx + (bar_w - 2.0) / 2.0 + dx_lbl,
                    top_y + dy_lbl,
                    fmt_num(val),
                    size=8.2,
                    weight="700",
                    fill=PALETTE["dark"],
                    anchor="middle",
                    tag="bar_val",
                )
        cx = lx + (ci + 0.5) * group_w
        svg.add_text(
            cx, ly + lh + 17, cl0, size=11.0, weight="600", fill=PALETTE["dark"], anchor="middle"
        )
        svg.add_text(
            cx, ly + lh + 31, cl1, size=10.0, fill=PALETTE["muted"], anchor="middle"
        )

    svg.add_text(
        lx - 56,
        ly + lh / 2,
        "Latency per Number (µs, log scale)",
        size=12.0,
        weight="600",
        fill=PALETTE["dark"],
        anchor="middle",
        rotate_deg=-90.0,
    )

    # Right panel: 32..64-bit prime latency scaling
    rrect = draw_panel_frame(
        svg,
        706,
        94,
        486,
        350,
        "Worst-Case Prime Latency Scaling (32 → 64 bits)",
        "clip_t2_right",
    )
    sx2, sy2 = draw_axes(
        svg,
        rrect,
        x_min=30.5,
        x_max=65.5,
        y_min=0.22,
        y_max=1000.0,
        x_label="Bit-Length b",
        y_label="Prime Latency (µs, log scale)",
        # Place major labeled ticks at 32, 48, 60, 64 and minor gridline at 63 to prevent "6364" overlap
        x_ticks=[(32, "32"), (48, "48"), (60, "60"), (64, "64")],
        y_ticks=[
            (0.3, "0.3 µs"),
            (1, "1 µs"),
            (10, "10 µs"),
            (100, "100 µs"),
            (1000, "1 ms"),
        ],
        x_log=False,
        y_log=True,
        y_label_offset=58.0,
        x_minor_ticks=[63.0],
    )

    for akey, albl, col, mkr in bar_algos:
        dash = "4,3" if akey == "MillerGRH_LLS_PerCallSieve" else ""
        pts = sorted(
            (float(r["bits"]), float(r["us_per_item"]))
            for r in rows
            if r["category"] == "primes" and r["algorithm"] == akey
        )
        draw_polyline(
            svg,
            [(sx2(b), sy2(u)) for b, u in pts],
            col,
            rrect,
            "clip_t2_right",
            albl,
            2.2,
            dash,
            mkr,
        )

    # Also plot 32-bit specialist MR_u32 (3 bases: {2, 7, 61}) point at 32-bit!
    mr32_us = next(
        float(r["us_per_item"])
        for r in rows
        if int(r["bits"]) == 32 and r["category"] == "primes" and r["algorithm"] == "MR_u32"
    )
    px32, py32 = sx2(32.0), sy2(mr32_us)
    svg.record_point(px32, py32, rrect, "MR_u32_32b")
    draw_marker(svg, px32, py32, PALETTE["indigo"], "diamond")
    svg.add_text(
        px32 + 9,
        py32 + 4,
        f"MR_u32 (3 bases): {mr32_us:.2f} µs",
        size=10.0,
        weight="700",
        fill=PALETTE["indigo"],
        tag="mr32_note",
    )

    # Dedicated bottom legend strip well clear of x-axis labels
    draw_bottom_legend_strip(
        svg,
        y=530,
        items=[(lbl, col) for _, lbl, col, _ in bar_algos],
    )

    svg.save(out_dir / "track2_64bit_comparison.svg", strict=strict)


# ----------------------------------------------------------------------------
# Figure 3: Track 2 — Curated Carmichael, Jaeschke & OEIS A014233 Trace
# ----------------------------------------------------------------------------
def plot_track2_adversarial(results_dir: Path, out_dir: Path, strict: bool = True) -> None:
    rows = load_csv(results_dir / "track2_adversarial_detail.csv")
    n = len(rows)
    w, row_step = 1180, 36
    h = 152 + n * row_step
    svg = SvgCanvas(
        w,
        h,
        "Track 2 Detail: Curated Carmichael Numbers, Jaeschke Pseudoprime & OEIS A014233",
        "Log-scale per-call latency (ns, 5,000× anti-LICM barrier) with exact witness base index for Sinclair-7 vs. Miller-GRH (LLS)",
    )

    px, py, pw, ph = 235, 82, 620, n * row_step
    prect = (float(px), float(py), float(pw), float(ph))
    svg.add_panel_clip("clip_t2_adv", px, py, pw, ph)
    svg.add(
        f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" '
        f'fill="{PALETTE["panel"]}" stroke="{PALETTE["border"]}" stroke-width="1.1" rx="4"/>'
    )

    x_min, x_max = 15.0, 2600.0
    lx0, lx1 = math.log10(x_min), math.log10(x_max)

    def sx(v: float) -> float:
        return px + (math.log10(v) - lx0) / (lx1 - lx0) * pw

    for tick in [20, 50, 100, 200, 500, 1000, 2000]:
        tx = sx(float(tick))
        svg.add(
            f'<line x1="{tx:.1f}" y1="{py}" x2="{tx:.1f}" y2="{py+ph}" '
            f'stroke="{PALETTE["grid"]}" stroke-width="1"/>'
        )
        svg.add_text(
            tx, py + ph + 17, f"{tick} ns", size=10.8, fill=PALETTE["slate"], anchor="middle"
        )

    svg.add_text(
        px + pw / 2,
        py + ph + 39,
        "Per-Call Median Latency (ns, log₁₀ scale)",
        size=12.0,
        weight="600",
        fill=PALETTE["dark"],
        anchor="middle",
    )

    # Precompute Sinclair witness base index for exact algebraic comparison
    sinclair_bases = [2, 325, 9375, 28178, 450775, 9780504, 1795265022]

    def sinclair_steps(val: int) -> int:
        d, s = val - 1, 0
        while d % 2 == 0:
            d //= 2
            s += 1
        for idx_b, a in enumerate(sinclair_bases, start=1):
            a_mod = a % val
            if a_mod == 0:
                continue
            x = pow(a_mod, d, val)
            if x == 1 or x == val - 1:
                continue
            ok = False
            for _ in range(s - 1):
                x = (x * x) % val
                if x == val - 1:
                    ok = True
                    break
            if not ok:
                return idx_b
        return len(sinclair_bases)

    bar_h = 8.4
    for idx, r in enumerate(rows):
        y0 = py + idx * row_step + 5.5
        is_jaeschke = "Jaeschke" in r["label"]
        if idx > 0:
            svg.add(
                f'<line x1="{px}" y1="{py + idx * row_step:.1f}" '
                f'x2="{px + pw}" y2="{py + idx * row_step:.1f}" '
                f'stroke="{PALETTE["grid_minor"]}" stroke-width="1"/>'
            )
        if is_jaeschke:
            svg.add(
                f'<rect x="{px+1}" y="{py + idx * row_step + 1:.1f}" '
                f'width="{pw-2}" height="{row_step-2}" fill="#FEF3C7" fill-opacity="0.45"/>'
            )

        lbl = f'{r["label"]} ({r["bits"]}b)'
        svg.add_text(
            px - 10,
            y0 + 16.5,
            lbl,
            size=10.8,
            weight="700" if is_jaeschke else "600",
            fill=PALETTE["vermilion"] if is_jaeschke else PALETTE["dark"],
            anchor="end",
        )
        for off, col_key, col in [
            (0.0, "mr_sinclair_ns", PALETTE["blue"]),
            (bar_h + 1.6, "mr_primes12_ns", PALETTE["sky"]),
            (2.0 * (bar_h + 1.6), "grh_lls_ns", PALETTE["orange"]),
        ]:
            val = float(r[col_key])
            bx1 = sx(val)
            bw = max(2.0, bx1 - px)
            svg.record_bar(px, y0 + off, bw, bar_h, prect, f"{r['label']}_{col_key}")
            svg.add(
                f'<rect x="{px:.1f}" y="{y0+off:.1f}" width="{bw:.1f}" '
                f'height="{bar_h:.1f}" fill="{col}" rx="1.5"/>'
            )

        s_cnt = sinclair_steps(int(r["value"]))
        s_ns = float(r["mr_sinclair_ns"])
        g_ns = float(r["grh_lls_ns"])
        note = (
            f'MR7 #{s_cnt} ({s_ns:.0f} ns) | '
            f'LLS p={r["witness_or_factor"]} (#{r["lls_bases_tested"]}, {g_ns:.0f} ns)'
        )
        svg.add_text(
            px + pw + 12,
            y0 + 16.5,
            note,
            size=10.2,
            weight="600" if is_jaeschke else "400",
            fill=PALETTE["vermilion"] if is_jaeschke else PALETTE["slate"],
        )

    draw_legend(
        svg,
        px + pw - 186,
        py + 12,
        [
            ("MR_Sinclair7 (7 bases)", PALETTE["blue"], "", "none"),
            ("MR_Primes12 (12 primes)", PALETTE["sky"], "", "none"),
            ("MillerGRH_LLS (Table)", PALETTE["orange"], "", "none"),
        ],
        box_w=174,
        tag="leg_t2_adv",
        is_bar=True,
    )
    svg.save(out_dir / "track2_adversarial_oeis.svg", strict=strict)


# ----------------------------------------------------------------------------
# Figure 4: Track 3 — 128..1024-bit GMP Comparison & Category Inversion
# ----------------------------------------------------------------------------
def plot_track3(results_dir: Path, out_dir: Path, strict: bool = True) -> None:
    rows = load_csv(results_dir / "track3_bigint.csv")

    svg = SvgCanvas(
        1240,
        558,
        "Track 3: Multi-Precision GMP Comparison (128 → 1024 bits)",
        "GMP BPSW & Probabilistic Miller-Rabin (k=20, 40) vs. Deterministic Miller-GRH (LLS, PreFilter, Bach, & AllInt)",
    )

    # Left panel: Prime latency vs bit-width (log-log)
    lrect = draw_panel_frame(
        svg,
        92,
        94,
        490,
        355,
        "Worst-Case Prime Latency (128 → 1024 bits, Log-Log)",
        "clip_t3_left",
    )
    sx, sy = draw_axes(
        svg,
        lrect,
        x_min=112,
        x_max=1160,
        y_min=0.01,
        y_max=120000.0,
        x_label="Bit-Length b (log scale)",
        y_label="Latency per Prime (log scale)",
        x_ticks=[(128, "128"), (256, "256"), (512, "512"), (1024, "1024")],
        y_ticks=[
            (0.01, "10 µs"),
            (0.1, "0.1 ms"),
            (1, "1 ms"),
            (10, "10 ms"),
            (100, "100 ms"),
            (1000, "1 s"),
            (10000, "10 s"),
        ],
        y_label_offset=60.0,
    )

    series = [
        ("GMP_BPSW", "GMP BPSW (reps=25)", PALETTE["green"], "", "triangle"),
        ("MR_Prob_k20", "MR Prob (k=20)", PALETTE["sky"], "", "square"),
        ("MR_Prob_k40", "MR Prob (k=40)", PALETTE["blue"], "", "diamond"),
        ("MillerGRH_LLS_Table", "Miller-GRH LLS (Primes)", PALETTE["orange"], "", "circle"),
        ("MillerGRH_Bach_Table", "Miller-GRH Bach (Primes)", PALETTE["vermilion"], "6,3", "triangle"),
        ("MillerGRH_LLS_AllIntegers", "Miller-GRH LLS (AllInt)", PALETTE["purple"], "3,3", "square"),
    ]
    for akey, lbl, col, dash, mkr in series:
        pts = sorted(
            (float(r["bits"]), float(r["ms_per_item"]))
            for r in rows
            if r["category"] == "primes" and r["algorithm"] == akey
        )
        draw_polyline(
            svg,
            [(sx(b), sy(m)) for b, m in pts],
            col,
            lrect,
            "clip_t3_left",
            lbl,
            2.35,
            dash,
            mkr,
        )

    # Annotate Corollary 2.9 prime-base reduction directly on the 256-bit vertical axis
    p256_all = next(
        float(r["ms_per_item"])
        for r in rows
        if int(r["bits"]) == 256 and r["category"] == "primes" and r["algorithm"] == "MillerGRH_LLS_AllIntegers"
    )
    p256_lls = next(
        float(r["ms_per_item"])
        for r in rows
        if int(r["bits"]) == 256 and r["category"] == "primes" and r["algorithm"] == "MillerGRH_LLS_Table"
    )
    x256 = sx(256.0)
    y256_top = sy(p256_all) + 5.0
    y256_bot = sy(p256_lls) - 5.0
    svg.add(
        f'<line x1="{x256:.1f}" y1="{y256_top:.1f}" x2="{x256:.1f}" '
        f'y2="{y256_bot:.1f}" stroke="{PALETTE["purple"]}" stroke-width="1.3" stroke-dasharray="2.5,2"/>'
    )
    svg.segments.append((x256, y256_top, x256, y256_bot, "bracket:t3_cor29"))
    # Place callout pill in the wide open chasm just below the 256-bit LLS point
    draw_callout_pill(
        svg,
        x256,
        sy(p256_lls),
        x256 + 18.0,
        sy(p256_lls) + 34.0,
        f"{p256_all/p256_lls:.1f}× Cor. 2.9",
        PALETTE["purple"],
        lrect,
        "t3_cor29",
        font_size=9.8,
    )

    # Annotate 1024-bit deterministic-vs-probabilistic gap directly between the 1024-bit markers
    p_mr40 = next(
        float(r["ms_per_item"])
        for r in rows
        if int(r["bits"]) == 1024 and r["category"] == "primes" and r["algorithm"] == "MR_Prob_k40"
    )
    p_lls = next(
        float(r["ms_per_item"])
        for r in rows
        if int(r["bits"]) == 1024 and r["category"] == "primes" and r["algorithm"] == "MillerGRH_LLS_Table"
    )
    x1024 = sx(1024.0)
    y1024_top = sy(p_lls) + 5.5
    y1024_bot = sy(p_mr40) - 5.5
    svg.add(
        f'<line x1="{x1024:.1f}" y1="{y1024_top:.1f}" x2="{x1024:.1f}" '
        f'y2="{y1024_bot:.1f}" stroke="{PALETTE["dark"]}" stroke-width="1.3" stroke-dasharray="3,2"/>'
    )
    svg.segments.append((x1024, y1024_top, x1024, y1024_bot, "bracket:t3_gap"))
    svg.add_text(
        x1024 - 10,
        (sy(p_mr40) + sy(p_lls)) / 2 + 4,
        f"{p_lls/p_mr40:,.0f}× gap",
        size=11.0,
        weight="700",
        fill=PALETTE["dark"],
        anchor="end",
        tag="t3_gap",
    )

    draw_legend(
        svg,
        lrect[0] + 12,
        lrect[1] + 7,
        [(lbl, col, dash, mkr) for _, lbl, col, dash, mkr in series],
        box_w=204,
        tag="leg_t3_left",
    )

    # Right panel: 1024-bit per-category comparison (log bar chart)
    rrect = draw_panel_frame(
        svg,
        675,
        94,
        520,
        355,
        "1024-bit Latency by Category: Early-Exit Inversion vs. Arnault Trap",
        "clip_t3_right",
    )
    rx, ry, rw, rh = rrect
    rows1024 = [r for r in rows if int(r["bits"]) == 1024]
    lookup1024 = {
        (r["category"], r["algorithm"]): (
            float(r["ms_per_item"]),
            float(r["iqr_ms"]) / float(r["dataset_size"]),
        )
        for r in rows1024
    }
    pi_1024 = max(int(r["lls_max_bases"]) for r in rows1024 if r["category"] == "primes")

    def pct_diff_label(cat_key: str) -> str:
        v_mr = lookup1024[(cat_key, "MR_Prob_k40")][0]
        v_grh = lookup1024[(cat_key, "MillerGRH_LLS_Table")][0]
        pct = (v_grh - v_mr) / v_mr * 100.0
        sign = "−" if pct < 0 else "+"
        return f"({sign}{abs(pct):.0f}% GRH)"

    arn_ratio = (
        lookup1024[("arnault_sprp", "MillerGRH_LLS_Table")][0]
        / lookup1024[("arnault_sprp", "MR_Prob_k40")][0]
    )

    cats = ["primes", "semiprimes", "composites", "carmichael", "arnault_sprp"]
    clabels = [
        ("Primes", f"({fmt_int_count(pi_1024)} bases)"),
        ("Semiprimes", pct_diff_label("semiprimes")),
        ("Odd Comp.", pct_diff_label("composites")),
        ("Carmichael", pct_diff_label("carmichael")),
        ("Arnault", f"(10-SPRP, {arn_ratio:.1f}×)"),
    ]
    calgos = [
        ("GMP_BPSW", "GMP BPSW", PALETTE["green"]),
        ("MR_Prob_k20", "MR Prob (k=20)", PALETTE["sky"]),
        ("MR_Prob_k40", "MR Prob (k=40)", PALETTE["blue"]),
        ("MillerGRH_LLS_Table", "Miller-GRH LLS", PALETTE["orange"]),
        ("MillerGRH_Bach_Table", "Miller-GRH Bach", PALETTE["vermilion"]),
    ]
    if ("composites", "MillerGRH_LLS_PreFilter") in lookup1024:
        calgos.append(("MillerGRH_LLS_PreFilter", "GRH LLS (PreFilter)", PALETTE["teal"]))

    y2_min, y2_max = 0.01, 45000.0
    ly0, ly1 = math.log10(y2_min), math.log10(y2_max)

    def sy2(v: float) -> float:
        return ry + rh - (math.log10(v) - ly0) / (ly1 - ly0) * rh

    for yv, lbl in [
        (0.01, "10 µs"),
        (0.1, "0.1 ms"),
        (1, "1 ms"),
        (10, "10 ms"),
        (100, "100 ms"),
        (1000, "1 s"),
        (10000, "10 s"),
    ]:
        py = sy2(yv)
        svg.add(
            f'<line x1="{rx:.1f}" y1="{py:.1f}" x2="{rx+rw:.1f}" y2="{py:.1f}" '
            f'stroke="{PALETTE["grid"]}" stroke-width="1"/>'
        )
        svg.add_text(
            rx - 8, py + 3.8, lbl, size=10.6, fill=PALETTE["slate"], anchor="end", tag="ytick2"
        )

    gw = rw / len(cats)
    bw = (gw - 14.0) / len(calgos)
    for ci, (cat, (cl0, cl1)) in enumerate(zip(cats, clabels)):
        gx = rx + ci * gw + 7.0
        cat_tops: List[float] = []
        for akey, _, _ in calgos:
            v_a, q_a = lookup1024[(cat, akey)]
            cat_tops.append(min(sy2(v_a), sy2(v_a + 0.5 * q_a)))

        for ai, (akey, _, col) in enumerate(calgos):
            val, iqr_ms = lookup1024[(cat, akey)]
            bx = gx + ai * bw
            by = sy2(val)
            bh = (ry + rh) - by
            svg.record_bar(bx, by, bw - 2.0, bh, rrect, f"1024_{cat}_{akey}")
            svg.add(
                f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw - 2.0:.1f}" '
                f'height="{bh:.1f}" fill="{col}" rx="1.5"/>'
            )
            lo_m = max(y2_min * 1.04, val - 0.5 * iqr_ms)
            hi_m = val + 0.5 * iqr_ms
            py_hi = sy2(hi_m)
            draw_iqr_whisker(
                svg,
                bx + (bw - 2.0) / 2.0,
                sy2(lo_m),
                py_hi,
                PALETTE["dark"],
                cap=2.5,
                record_seg=True,
                label=f"whisker:1024_{cat}_{akey}",
            )
            top_y = cat_tops[ai]
            bar_cx = bx + (bw - 2.0) / 2.0
            if akey == "GMP_BPSW":
                if cat in ("primes", "composites"):
                    svg.add_text(
                        bx + bw - 3.0,
                        top_y - 4.8,
                        fmt_ms_human(val),
                        size=7.6,
                        weight="700",
                        fill=PALETTE["green"],
                        anchor="end",
                        tag="bar_val",
                    )
                elif cat == "arnault_sprp":
                    svg.add_text(
                        bar_cx + 2.0,
                        top_y - 4.8,
                        fmt_ms_human(val),
                        size=7.6,
                        weight="700",
                        fill=PALETTE["green"],
                        anchor="middle",
                        tag="bar_val",
                    )
            elif akey == "MR_Prob_k40":
                if cat == "primes":
                    svg.add_text(
                        gx + 3.0 * bw - 3.0,
                        min(cat_tops[1], top_y) - 4.8,
                        fmt_ms_human(val, with_ms_unit=True),
                        size=7.6,
                        weight="700",
                        fill=PALETTE["blue"],
                        anchor="end",
                        tag="bar_val",
                    )
                elif cat == "arnault_sprp":
                    svg.add_text(
                        gx + 1.5 * bw + 8.0,
                        min(cat_tops[1], top_y) - 4.8,
                        fmt_ms_human(val),
                        size=7.6,
                        weight="700",
                        fill=PALETTE["blue"],
                        anchor="middle",
                        tag="bar_val",
                    )
                else:
                    svg.add_text(
                        gx + 1.5 * bw + 8.0,
                        min(cat_tops[0], cat_tops[1], top_y) - 4.8,
                        fmt_ms_human(val),
                        size=7.6,
                        weight="700",
                        fill=PALETTE["blue"],
                        anchor="middle",
                        tag="bar_val",
                    )
            elif akey == "MillerGRH_LLS_Table":
                if cat == "primes":
                    svg.add_text(
                        gx + 4.0 * bw - 2.5,
                        top_y - 4.8,
                        fmt_ms_human(val),
                        size=7.6,
                        weight="700",
                        fill=PALETTE["vermilion"],
                        anchor="end",
                        tag="bar_val",
                    )
                elif cat in ("semiprimes", "composites", "carmichael"):
                    pair_top = min(top_y, cat_tops[ai + 1])
                    svg.add_text(
                        gx + 3.5 * bw + 11.0,
                        pair_top - 4.8,
                        fmt_ms_human(val),
                        size=7.6,
                        weight="700",
                        fill=PALETTE["dark"],
                        anchor="middle",
                        tag="bar_val",
                    )
                else:
                    pair_top = min(top_y, cat_tops[ai + 1])
                    svg.add_text(
                        gx + 3.5 * bw + 8.0,
                        pair_top - 4.8,
                        fmt_ms_human(val),
                        size=7.6,
                        weight="700",
                        fill=PALETTE["dark"],
                        anchor="middle",
                        tag="bar_val",
                    )
            elif cat == "primes" and akey == "MillerGRH_Bach_Table":
                svg.add_text(
                    bar_cx - 2.0,
                    top_y - 4.8,
                    fmt_ms_human(val),
                    size=7.4,
                    weight="700",
                    fill=PALETTE["vermilion"],
                    anchor="middle",
                    tag="bar_val",
                )
            elif cat == "composites" and akey == "MillerGRH_LLS_PreFilter":
                svg.add_text(
                    bx - 1.0,
                    top_y - 4.8,
                    fmt_ms_human(val),
                    size=7.4,
                    weight="700",
                    fill=PALETTE["teal"],
                    anchor="start",
                    tag="bar_val",
                )
        cx = rx + (ci + 0.5) * gw
        svg.add_text(
            cx, ry + rh + 17, cl0, size=11.0, weight="600", fill=PALETTE["dark"], anchor="middle"
        )
        svg.add_text(
            cx, ry + rh + 31, cl1, size=9.8, fill=PALETTE["muted"], anchor="middle"
        )

    svg.add_text(
        rx - 56,
        ry + rh / 2,
        "Latency per Number (ms / s, log scale)",
        size=12.0,
        weight="600",
        fill=PALETTE["dark"],
        anchor="middle",
        rotate_deg=-90.0,
    )

    # Dedicated legend inside right panel's open upper-right quadrant
    draw_legend(
        svg,
        rx + rw - 190,
        ry + 8,
        [(lbl, col, "", "none") for _, lbl, col in calgos],
        box_w=180,
        tag="leg_t3_right",
        is_bar=True,
    )

    svg.save(out_dir / "track3_bigint_comparison.svg", strict=strict)


# ----------------------------------------------------------------------------
# Figure 5: Track 4 — O((ln n)^4) Scaling Verification & GMP Regime Crossover
# ----------------------------------------------------------------------------
def plot_track4(
    results_dir: Path, out_dir: Path, strict: bool = True
) -> Tuple[float, float, float, float, float, float, int, int]:
    scale_rows = sorted(
        load_csv(results_dir / "track4_scaling.csv"), key=lambda r: int(r["bits"])
    )
    vl_rows = load_csv(results_dir / "track4_very_large.csv")
    vl_proj_rows = sorted(
        (
            r
            for r in vl_rows
            if r["category"] == "primes" and r["algorithm"] == "MillerGRH_LLS_Projected"
        ),
        key=lambda r: int(r["bits"]),
    )

    # Dynamic bit-range bounds from CSV (supports both Full and --quick modes accurately,
    # and guards against duplicate bit-width if track4_scaling.csv includes an optional 2048b run)
    min_b_meas = int(scale_rows[0]["bits"])
    max_b_meas = int(scale_rows[-1]["bits"])
    vl_proj_rows = [r for r in vl_proj_rows if int(r["bits"]) > max_b_meas]
    fit_rows = [r for r in scale_rows if int(r["bits"]) >= 128]
    min_b_fit = int(fit_rows[0]["bits"])
    max_b_fit = int(fit_rows[-1]["bits"])
    min_b_vl = int(vl_proj_rows[0]["bits"]) if vl_proj_rows else max_b_meas
    max_b_vl = int(vl_proj_rows[-1]["bits"]) if vl_proj_rows else max_b_meas

    ln_fit = [float(r["mean_ln_n"]) for r in fit_rows]
    grh_fit = [float(r["grh_lls_median_ms"]) for r in fit_rows]
    mr_fit = [float(r["mr40_median_ms"]) for r in fit_rows]
    pi_fit = [float(r["prime_bases_piB"]) for r in fit_rows]
    perbase_fit = [float(r["grh_us_per_base"]) for r in fit_rows]

    alpha_grh, _, r2_grh = ols_log_log(ln_fit, grh_fit)
    alpha_mr, _, r2_mr = ols_log_log(ln_fit, mr_fit)
    alpha_pi, _, _ = ols_log_log(ln_fit, pi_fit)
    alpha_base, _, _ = ols_log_log(ln_fit, perbase_fit)

    svg = SvgCanvas(
        1240,
        555,
        f"Track 4: Empirical Verification of O((ln n)⁴) Scaling & Very-Large Numbers ({min_b_meas} → {max_b_vl:,} bits)",
        f"Measured {min_b_fit}–{max_b_fit}b OLS: Miller-GRH α = {alpha_grh:.2f} (R²={r2_grh:.4f}) = π(B) {alpha_pi:.2f} + per-base {alpha_base:.2f}; MR-40 α = {alpha_mr:.2f} (R²={r2_mr:.4f})",
    )

    # Left panel: Log-log scaling across full measured + projected bit range
    proj_hdr = f" & Projected ({min_b_vl}–{max_b_vl}b)" if vl_proj_rows else ""
    lrect = draw_panel_frame(
        svg,
        94,
        94,
        500,
        365,
        f"Runtime vs. Bit-Length / ln(n): Measured ({min_b_meas}–{max_b_meas}b){proj_hdr}",
        "clip_t4_left",
    )
    sx, sy = draw_axes(
        svg,
        lrect,
        x_min=36.0,
        x_max=14500.0,
        y_min=1e-2,
        y_max=1e10,
        x_label="Bit-Length b  [with ln(n) ≈ b · ln 2, log scale]",
        y_label="Prime / Semiprime Latency (log scale)",
        x_ticks=[
            (44.36, "64b (44)"),
            (177.45, "256b (177)"),
            (709.78, "1024b (710)"),
            (2839.1, "4096b (2839)"),
            (11356.5, "16384b (11.4k)"),
        ],
        y_ticks=[
            (1e-2, "10 µs"),
            (1.0, "1 ms"),
            (1e2, "100 ms"),
            (1e4, "10 s"),
            (1e6, "10³ s"),
            (1e8, "10⁵ s"),
            (1e10, "10⁷ s"),
        ],
        y_label_offset=62.0,
    )

    # Reference power-law slopes anchored at 256-bit measured GRH
    anchor_row = next(
        (r for r in scale_rows if int(r["bits"]) == 256), scale_rows[len(scale_rows) // 2]
    )
    ref_x0 = float(anchor_row["mean_ln_n"])
    ref_y0 = float(anchor_row["grh_lls_median_ms"])
    ref4_pts = [(x, ref_y0 * (x / ref_x0) ** 4.0) for x in [44.0, 177.21, 1064.0, 11356.5]]
    ref5_pts = [
        (
            x,
            ref_y0 * ((x / ref_x0) ** 5.0) * (math.log(ref_x0) / math.log(x)),
        )
        for x in [44.0, 177.21, 532.0, 1064.0, 2839.1, 11356.5]
    ]
    draw_polyline(
        svg,
        [(sx(x), sy(y)) for x, y in ref5_pts],
        PALETTE["purple"],
        lrect,
        "clip_t4_left",
        "ref_slope:ln5_lnln",
        1.5,
        "2.5,3",
        marker="none",
        record_markers=False,
        record_segments=True,
    )
    draw_polyline(
        svg,
        [(sx(x), sy(y)) for x, y in ref4_pts],
        PALETTE["muted"],
        lrect,
        "clip_t4_left",
        "ref_slope:ln4",
        1.7,
        "5,4",
        marker="none",
        record_markers=False,
        record_segments=True,
    )

    # Measured Miller-GRH with IQR whiskers
    grh_meas = [
        (
            float(r["mean_ln_n"]),
            float(r["grh_lls_median_ms"]),
            float(r["grh_lls_iqr_ms"]),
        )
        for r in scale_rows
    ]
    for x_v, m_v, q_v in grh_meas:
        draw_iqr_whisker(
            svg,
            sx(x_v),
            sy(max(1.1e-2, m_v - 0.5 * q_v)),
            sy(m_v + 0.5 * q_v),
            PALETTE["orange"],
            record_seg=True,
            label=f"whisker:t4_grh_{x_v:.2f}",
        )
    draw_polyline(
        svg,
        [(sx(x), sy(y)) for x, y, _ in grh_meas],
        PALETTE["orange"],
        lrect,
        "clip_t4_left",
        "GRH_Meas",
        2.5,
        "",
        "circle",
    )

    # Projected Miller-GRH (max_b_meas anchor -> vl_proj_rows)
    if vl_proj_rows:
        vl_grh = [(grh_meas[-1][0], grh_meas[-1][1])] + [
            (
                float(r["mean_ln_n"])
                if (r.get("mean_ln_n") or "").strip()
                else float(r["bits"]) * math.log(2.0),
                float(r["ms_per_item"]),
            )
            for r in vl_proj_rows
        ]
        draw_polyline(
            svg,
            [(sx(x), sy(y)) for x, y in vl_grh],
            PALETTE["vermilion"],
            lrect,
            "clip_t4_left",
            "GRH_Proj",
            2.35,
            "6,3",
            "diamond",
        )

    # Measured MR-40 across full measured + very-large range
    mr_all = [(float(r["mean_ln_n"]), float(r["mr40_median_ms"])) for r in scale_rows] + sorted(
        (
            (
                float(r["mean_ln_n"])
                if (r.get("mean_ln_n") or "").strip()
                else float(r["bits"]) * math.log(2.0),
                float(r["ms_per_item"]),
            )
            for r in vl_rows
            if r["category"] == "primes" and r["algorithm"] == "MR_Prob_k40"
        ),
        key=lambda t: t[0],
    )
    draw_polyline(
        svg,
        [(sx(x), sy(y)) for x, y in mr_all],
        PALETTE["blue"],
        lrect,
        "clip_t4_left",
        "MR40_All",
        2.35,
        "",
        "square",
    )

    # Measured live GRH composite rejection across very-large range
    grh_comp = sorted(
        (
            (
                float(r["mean_ln_n"])
                if (r.get("mean_ln_n") or "").strip()
                else float(r["bits"]) * math.log(2.0),
                float(r["ms_per_item"]),
            )
            for r in vl_rows
            if r["category"] == "semiprimes" and r["algorithm"] == "MillerGRH_LLS_Table"
        ),
        key=lambda t: t[0],
    )
    draw_polyline(
        svg,
        [(sx(x), sy(y)) for x, y in grh_comp],
        PALETTE["green"],
        lrect,
        "clip_t4_left",
        "GRH_Comp",
        2.25,
        "",
        "triangle",
    )

    left_leg_items = [
        (f"GRH-LLS Primes (meas., α={alpha_grh:.2f})", PALETTE["orange"], "", "circle"),
    ]
    if vl_proj_rows:
        left_leg_items.append(
            (f"GRH-LLS Primes ({min_b_vl}–{max_b_vl}b proj.)", PALETTE["vermilion"], "6,3", "diamond")
        )
    left_leg_items.extend(
        [
            ("Ref. O(ln⁵n / ln ln n) [schoolbook]", PALETTE["purple"], "2.5,3", "none"),
            ("Ref. O((ln n)⁴) [asymptotic floor]", PALETTE["muted"], "5,4", "none"),
            (f"MR-Prob40 Primes (meas., α={alpha_mr:.2f})", PALETTE["blue"], "", "square"),
            ("GRH-LLS Semiprimes (live, 1 base)", PALETTE["green"], "", "triangle"),
        ]
    )
    draw_legend(
        svg,
        lrect[0] + 10,
        lrect[1] + 10,
        left_leg_items,
        box_w=248,
        tag="leg_t4_left",
    )

    # Right panel: Local empirical exponent alpha(b) & effective modular-mul exponent gamma_eff(b)
    rrect = draw_panel_frame(
        svg,
        682,
        94,
        510,
        365,
        "Local Scaling Exponents α(b) & Effective Modular-Mul Exponent γ_eff(b)",
        "clip_t4_right",
    )
    rx, ry, rw, rh = rrect
    sx2, sy2 = draw_axes(
        svg,
        rrect,
        x_min=105.0,
        x_max=19500.0,
        y_min=0.40,
        y_max=5.20,
        x_label="Bit-Length b (log scale)",
        y_label="Local Log-Log Exponent",
        x_ticks=[
            (128, "128"),
            (256, "256"),
            (512, "512"),
            (1024, "1024"),
            (2048, "2048"),
            (4096, "4096"),
            (8192, "8192"),
            (16384, "16384"),
        ],
        y_ticks=[
            (0.5, "0.5"),
            (1.0, "1.0"),
            (1.5, "1.5"),
            (2.0, "2.0"),
            (2.5, "2.5"),
            (3.0, "3.0"),
            (3.5, "3.5"),
            (4.0, "4.0"),
            (4.5, "4.5"),
            (5.0, "5.0"),
        ],
        x_log=True,
        y_log=False,
        y_label_offset=50.0,
    )

    # Horizontal theory reference lines (concise Karatsuba label stays left of b=320, >=40 px clear of b=512)
    for yref, rlbl, col, dy_txt, anchor_x in [
        (4.0, "Asymptotic GRH O((ln n)⁴) limit (α = 4.0)", PALETTE["vermilion"], -5.5, rx + rw - 8),
        (2.0, "Schoolbook mul (γ = 2.0)", PALETTE["slate"], -5.5, rx + rw - 8),
        (1.585, "Karatsuba (γ ≈ 1.585)", PALETTE["purple"], -5.5, rx + 6),
        (1.0, "Information-theoretic linear floor (γ = 1.0)", PALETTE["muted"], 12.5, rx + rw - 8),
    ]:
        py = sy2(yref)
        svg.add(
            f'<line x1="{rx:.1f}" y1="{py:.1f}" x2="{rx+rw:.1f}" y2="{py:.1f}" '
            f'stroke="{col}" stroke-width="1.15" stroke-dasharray="4,3"/>'
        )
        svg.add_text(
            anchor_x,
            py + dy_txt,
            rlbl,
            size=9.6,
            fill=col,
            anchor="end" if anchor_x > rx + rw / 2 else "start",
            tag="ref_line_lbl",
        )

    # Local GRH alpha & gamma_eff: multi-limb steps only (b_prev >= 96 excludes 1-limb -> 2-limb jump),
    # computed consistently with respect to mean_ln_n (matching track4_scaling.csv & benchmark_report.md).
    alpha_pts_meas: List[Tuple[float, float]] = []
    gamma_pts: List[Tuple[float, float]] = []
    for i in range(1, len(scale_rows)):
        b0, b1 = int(scale_rows[i - 1]["bits"]), int(scale_rows[i]["bits"])
        if b1 < 128 or b0 < 96:
            continue
        alpha_pts_meas.append((float(b1), float(scale_rows[i]["local_alpha_grh"])))
        t0 = float(scale_rows[i - 1]["grh_us_per_base"])
        t1 = float(scale_rows[i]["grh_us_per_base"])
        ln0 = float(scale_rows[i - 1]["mean_ln_n"])
        ln1 = float(scale_rows[i]["mean_ln_n"])
        g = math.log(t1 / t0) / math.log(ln1 / ln0) - 1.0
        gamma_pts.append((float(b1), g))

    r_last_meas = scale_rows[-1]
    alpha_pts_proj: List[Tuple[float, float]] = (
        [alpha_pts_meas[-1]] if alpha_pts_meas else []
    )

    if vl_proj_rows:
        r_first_vl = vl_proj_rows[0]
        b_first = float(r_first_vl["bits"])
        ln_last_m = float(r_last_meas["mean_ln_n"])
        raw_ln_v = (r_first_vl.get("mean_ln_n") or "").strip()
        ln_first_v = float(raw_ln_v) if raw_ln_v else b_first * math.log(2.0)
        alpha_bridge = math.log(
            float(r_first_vl["ms_per_item"]) / float(r_last_meas["grh_lls_median_ms"])
        ) / math.log(ln_first_v / ln_last_m)
        gamma_bridge = (
            math.log(
                float(r_first_vl["per_base_us"]) / float(r_last_meas["grh_us_per_base"])
            )
            / math.log(ln_first_v / ln_last_m)
            - 1.0
        )
        alpha_pts_proj.append((b_first, alpha_bridge))
        gamma_pts.append((b_first, gamma_bridge))
        for r in vl_proj_rows[1:]:
            alpha_pts_proj.append((float(r["bits"]), float(r["local_projected_grh_alpha"])))
            gamma_pts.append((float(r["bits"]), float(r["local_mul_gamma"])))

    draw_polyline(
        svg,
        [(sx2(b), sy2(a)) for b, a in alpha_pts_meas],
        PALETTE["orange"],
        rrect,
        "clip_t4_right",
        "Local_Alpha_Meas",
        2.4,
        "",
        "circle",
    )
    if len(alpha_pts_proj) >= 2:
        draw_polyline(
            svg,
            [(sx2(b), sy2(a)) for b, a in alpha_pts_proj],
            PALETTE["vermilion"],
            rrect,
            "clip_t4_right",
            "Local_Alpha_Proj",
            2.25,
            "6,3",
            "diamond",
        )
    draw_polyline(
        svg,
        [(sx2(b), sy2(g)) for b, g in gamma_pts],
        PALETTE["blue"],
        rrect,
        "clip_t4_right",
        "Gamma_Eff",
        2.3,
        "",
        "square",
    )

    # Callout 1: 96->128b 2->2 limb quantization (when 96->128b step exists)
    if gamma_pts and int(gamma_pts[0][0]) == 128 and gamma_pts[0][1] < 0.9:
        g128 = gamma_pts[0][1]
        draw_callout_pill(
            svg,
            sx2(gamma_pts[0][0]),
            sy2(g128),
            sx2(760.0),
            sy2(0.60),
            f"2→2 limbs quantization (γ_eff={g128:.2f})",
            PALETTE["slate"],
            rrect,
            "t4_limb2",
            font_size=9.5,
        )

    # Callout 2: 8192b REDC_N + Karatsuba/Toom crossover derived directly from CSV (when present)
    r8192 = next((r for r in vl_proj_rows if int(r["bits"]) == 8192), None)
    if r8192 is not None:
        g8 = float(r8192["local_mul_gamma"])
        a8 = float(r8192["local_projected_grh_alpha"])
        draw_callout_pill(
            svg,
            sx2(8192.0),
            sy2(g8),
            sx2(4300.0),
            sy2(1.20),
            f"8192b REDC_N/Toom crossover (γ={g8:.2f}, α={a8:.2f})",
            PALETTE["green"],
            rrect,
            "t4_redcn",
            font_size=9.5,
        )

    min_alpha_b = int(alpha_pts_meas[0][0]) if alpha_pts_meas else min_b_fit
    right_leg_items = [
        (f"Local GRH α ({min_alpha_b}–{max_b_meas}b meas.)", PALETTE["orange"], "", "circle"),
    ]
    if vl_proj_rows:
        right_leg_items.append(
            (f"Local GRH α ({min_b_vl}–{max_b_vl}b proj.)", PALETTE["vermilion"], "6,3", "diamond")
        )
    right_leg_items.append(("Effective mod-mul γ_eff(b)", PALETTE["blue"], "", "square"))

    # Place legend in the completely empty middle band y in [2.35, 3.45] at x >= 1200b
    draw_legend(
        svg,
        rx + rw - 246,
        sy2(3.45),
        right_leg_items,
        box_w=234,
        tag="leg_t4_right",
    )

    svg.save(out_dir / "track4_scaling_ln4.svg", strict=strict)
    return alpha_grh, r2_grh, alpha_pi, alpha_base, alpha_mr, r2_mr, min_b_fit, max_b_fit


# ----------------------------------------------------------------------------
# Figure 6: Track 5 — Deterministic Primality Comparison (24..1024 bits)
# ----------------------------------------------------------------------------


def plot_track5(
    results_dir: Path,
    out_dir: Path,
    strict: bool = True,
) -> Optional[Tuple[float, float, float, float]]:
    csv_path = results_dir / "track5_deterministic.csv"
    if not csv_path.exists():
        return None

    rows = load_csv(csv_path)
    by_algo: Dict[str, List[Dict[str, str]]] = {}
    for r in rows:
        by_algo.setdefault(r["algorithm"], []).append(r)
    for lst in by_algo.values():
        lst.sort(key=lambda d: int(d["bits"]))

    aks_rows = by_algo.get("AKS", [])
    aks_ln_n = [int(r["bits"]) * math.log(2.0) for r in aks_rows if float(r["aks_r"]) > 0]
    aks_r_vals = [float(r["aks_r"]) for r in aks_rows if float(r["aks_r"]) > 0]
    aks_ms_vals = [float(r["median_ms"]) for r in aks_rows if float(r["aks_r"]) > 0]
    alpha_r, _, _ = ols_log_log(aks_ln_n, aks_r_vals)
    alpha_aks, _, r2_aks = ols_log_log(aks_ln_n, aks_ms_vals)

    all_bits = sorted({int(r["bits"]) for r in rows})
    max_b = max(all_bits)
    has_aprcl = "APR_CL" in by_algo

    # Dynamically compute APR-CL vs Miller-GRH crossover bit-width & speedups from CSV
    cross_bits: Optional[float] = None
    apr_sp128 = 0.0
    apr_sp_max = 0.0
    if has_aprcl:
        grh_map = {int(r["bits"]): float(r["median_ms"]) for r in by_algo["MillerGRH_LLS_Table"]}
        apr_map = {int(r["bits"]): float(r["median_ms"]) for r in by_algo["APR_CL"]}
        common_b = sorted(set(grh_map) & set(apr_map))
        for b0, b1 in zip(common_b, common_b[1:]):
            d0 = math.log(apr_map[b0] / grh_map[b0])
            d1 = math.log(apr_map[b1] / grh_map[b1])
            if d0 > 0.0 and d1 <= 0.0:
                frac = d0 / (d0 - d1)
                cross_bits = b0 + frac * (b1 - b0)
                break
        if 128 in grh_map and 128 in apr_map:
            apr_sp128 = grh_map[128] / apr_map[128]
        apr_sp_max = float(by_algo["APR_CL"][-1]["speedup_vs_grh"])

    svg = SvgCanvas(
        1360,
        620,
        f"Track 5: Deterministic Primality Testing (24–{max_b} bits) — Miller-GRH vs APR-CL, Sinclair-7, Trial Div & AKS",
    )

    cross_str = f"~{round(cross_bits)} bits" if cross_bits is not None else "high bits"
    svg.add_text(
        680.0,
        50.0,
        (
            f"24–{max_b}-bit primes (log₂ bit-axis): unconditional APR-CL overtakes GRH-conditional Miller test "
            f"past {cross_str} ({apr_sp_max:.2f}× faster at {max_b}-bit)"
            if has_aprcl
            else f"24–{max_b}-bit primes (log₂ bit-axis): deterministic Miller-GRH vs Sinclair-7, Trial Division & AKS"
        ),
        size=11.3,
        fill=PALETTE["muted"],
        anchor="middle",
        tag="t5_subtitle",
    )

    major_ticks = [b for b in [24, 32, 48, 64, 96, 128, 256, 512, 1024] if b <= max_b]
    minor_ticks = [b for b in [40, 56] if b <= max_b]
    lb_min, lb_max = math.log2(24.0), math.log2(float(max_b))

    algo_styles = [
        ("AKS", PALETTE["vermilion"], "diamond"),
        ("Trial_Division", PALETTE["orange"], "triangle"),
        ("MillerGRH_LLS_Table", PALETTE["blue"], "circle"),
        ("APR_CL", PALETTE["purple"], "square"),
        ("MR_Sinclair7", PALETTE["green"], "diamond"),
    ]

    # ------------------------------------------------------------------
    # Panel A: Absolute Wall-Clock Latency (log10 ms vs log2 bit-length)
    # ------------------------------------------------------------------
    lx, ly, lw, lh = 84.0, 106.0, 556.0, 424.0
    svg.add_text(
        lx,
        86.0,
        f"A. Deterministic Wall-Clock Latency (24–{max_b} bits, log₁₀ ms)",
        size=13.0,
        weight="700",
        fill=PALETTE["dark"],
        tag="t5_pa_title",
    )
    svg.add(
        f'<rect x="{lx:.1f}" y="{ly:.1f}" width="{lw:.1f}" height="{lh:.1f}" '
        f'fill="{PALETTE["panel"]}" stroke="{PALETTE["border"]}" stroke-width="1.2"/>'
    )

    y1_min, y1_max = -4.0, 10.5

    def sx1(b: float) -> float:
        return lx + 22.0 + (math.log2(b) - lb_min) / (lb_max - lb_min) * (lw - 44.0)

    def sy1(log_ms: float) -> float:
        return ly + lh - (log_ms - y1_min) / (y1_max - y1_min) * lh

    for exp in range(-4, 11, 2):
        ty = sy1(float(exp))
        svg.add(
            f'<line x1="{lx:.1f}" y1="{ty:.1f}" x2="{lx + lw:.1f}" y2="{ty:.1f}" '
            f'stroke="{PALETTE["grid"]}" stroke-width="1"/>'
        )
        svg.add_text(
            lx - 8.0,
            ty + 3.8,
            fmt_si_pow10(exp),
            size=10.5,
            fill=PALETTE["muted"],
            anchor="end",
            tag=f"t5_y1_{exp}",
        )
    svg.add_text(
        lx - 8.0,
        ly - 8.0,
        "ms",
        size=10.5,
        weight="600",
        fill=PALETTE["muted"],
        anchor="end",
        tag="t5_y1_unit",
    )

    for mb in minor_ticks:
        tx = sx1(float(mb))
        svg.add(
            f'<line x1="{tx:.1f}" y1="{ly:.1f}" x2="{tx:.1f}" y2="{ly + lh:.1f}" '
            f'stroke="{PALETTE["grid_minor"]}" stroke-width="0.9"/>'
        )

    for b in major_ticks:
        tx = sx1(float(b))
        svg.add(
            f'<line x1="{tx:.1f}" y1="{ly:.1f}" x2="{tx:.1f}" y2="{ly + lh:.1f}" '
            f'stroke="{PALETTE["grid_minor"]}" stroke-width="1"/>'
        )
        svg.add(
            f'<line x1="{tx:.1f}" y1="{ly + lh:.1f}" x2="{tx:.1f}" y2="{ly + lh + 5:.1f}" '
            f'stroke="{PALETTE["slate"]}" stroke-width="1.1"/>'
        )
        svg.add_text(
            tx,
            ly + lh + 19.0,
            str(b),
            size=10.2,
            fill=PALETTE["muted"],
            anchor="middle",
            tag=f"t5_x1_{b}",
        )

    svg.add_text(
        lx + lw / 2.0,
        ly + lh + 42.0,
        "Prime Bit-Length b (log₂ scale)",
        size=11.6,
        weight="600",
        fill=PALETTE["dark"],
        anchor="middle",
        tag="t5_x1_title",
    )

    x64_a = sx1(64.0)
    svg.add(
        f'<line x1="{x64_a:.1f}" y1="{ly:.1f}" x2="{x64_a:.1f}" y2="{ly + lh:.1f}" '
        f'stroke="{PALETTE["border"]}" stroke-width="1.1" stroke-dasharray="4,4"/>'
    )

    lrect = (lx, ly, lw, lh)
    svg.add(
        f'<defs><clipPath id="clip_t5a_plot">'
        f'<rect x="{lx:.1f}" y="{ly:.1f}" width="{lw:.1f}" height="{lh:.1f}"/>'
        f'</clipPath></defs>'
    )
    svg.add('<g clip-path="url(#clip_t5a_plot)">')
    for algo, color, marker in algo_styles:
        pts = by_algo.get(algo, [])
        for i in range(len(pts) - 1):
            r0, r1 = pts[i], pts[i + 1]
            x0, y0 = sx1(float(r0["bits"])), sy1(math.log10(float(r0["median_ms"])))
            x1, y1 = sx1(float(r1["bits"])), sy1(math.log10(float(r1["median_ms"])))
            is_proj = r1["mode"] != "measured"
            dash = ' stroke-dasharray="6,3.5"' if is_proj else ""
            svg.add(
                f'<line x1="{x0:.1f}" y1="{y0:.1f}" x2="{x1:.1f}" y2="{y1:.1f}" '
                f'stroke="{color}" stroke-width="2.3"{dash}/>'
            )
            svg.segments.append((x0, y0, x1, y1, f"t5a:{algo}"))
        for idx_r, r in enumerate(pts):
            med = float(r["median_ms"])
            iqr = float(r["iqr_ms"])
            px, py = sx1(float(r["bits"])), sy1(math.log10(med))
            if iqr > 0.0 and med > 0.0:
                lo = max(med * 0.25, med - 0.5 * iqr)
                hi = med + 0.5 * iqr
                ylo, yhi = sy1(math.log10(lo)), sy1(math.log10(hi))
                if abs(ylo - yhi) >= 2.0:
                    svg.add(
                        f'<line x1="{px:.1f}" y1="{yhi:.1f}" x2="{px:.1f}" y2="{ylo:.1f}" '
                        f'stroke="{color}" stroke-width="1.2"/>'
                    )
                    svg.segments.append((px, yhi, px, ylo, f"whisker:t5a_{algo}[{idx_r}]"))
            svg.record_point(px, py, lrect, f"t5a:{algo}[{idx_r}]")
            draw_marker(svg, px, py, color, marker)
    svg.add('</g>')

    td_last = by_algo["Trial_Division"][-1]
    td_last_b = int(td_last["bits"])
    td_last_ms = float(td_last["median_ms"])
    mr_last = by_algo["MR_Sinclair7"][-1]
    mr_last_b = int(mr_last["bits"])
    mr_last_ms = float(mr_last["median_ms"])

    aks_last_ms = float(aks_rows[-1]["median_ms"])
    aks_last_days = aks_last_ms / 86_400_000.0
    svg.add_text(
        sx1(float(aks_rows[-1]["bits"])) + 10.0,
        sy1(math.log10(aks_last_ms)) + 4.0,
        f"AKS {aks_rows[-1]['bits']}b: {aks_last_days:.1f} d (proj.)",
        size=10.0,
        weight="600",
        fill=PALETTE["vermilion"],
        tag="callout_t5_pa_aks128",
    )
    svg.add_text(
        sx1(float(td_last_b)) + 8.0,
        sy1(math.log10(td_last_ms)) + 4.0,
        f"TD {td_last_b}b: {td_last_ms / 1000.0:.2f} s",
        size=9.8,
        weight="600",
        fill=PALETTE["orange"],
        tag="callout_t5_pa_td64",
    )
    if has_aprcl and max_b >= 1024:
        grh_last_ms = float(by_algo["MillerGRH_LLS_Table"][-1]["median_ms"])
        apr_last_ms = float(by_algo["APR_CL"][-1]["median_ms"])
        svg.add_text(
            sx1(float(max_b)) - 8.0,
            sy1(math.log10(grh_last_ms)) - 11.0,
            f"GRH {max_b}b: {grh_last_ms / 1000.0:.2f} s",
            size=9.8,
            weight="600",
            fill=PALETTE["blue"],
            anchor="end",
            tag="callout_t5_pa_grh1024",
        )
        draw_callout_pill(
            svg,
            sx1(float(max_b)),
            sy1(math.log10(apr_last_ms)),
            sx1(float(max_b)) - 68.0,
            sy1(math.log10(apr_last_ms)) + 78.0,
            f"APR-CL {max_b}b: {apr_last_ms / 1000.0:.2f} s",
            PALETTE["purple"],
            lrect,
            "t5_pa_apr1024",
            font_size=9.6,
        )
    svg.add_text(
        sx1(float(mr_last_b)) + 8.0,
        sy1(math.log10(mr_last_ms)) + 4.0,
        f"Sinclair7 {mr_last_b}b: {mr_last_ms * 1000.0:.2f} µs (< 2⁶⁴)",
        size=9.8,
        weight="600",
        fill=PALETTE["green"],
        tag="callout_t5_pa_mr64",
    )

    left_leg = [
        ("AKS schoolbook (uncond.)", PALETTE["vermilion"], "", "diamond"),
        ("Trial Division O(n¹/²)", PALETTE["orange"], "", "triangle"),
        ("Miller-GRH LLS (cond.)", PALETTE["blue"], "", "circle"),
        ("APR-CL Jacobi sum (uncond.)", PALETTE["purple"], "", "square"),
        ("MR-Sinclair7 (< 2⁶⁴ uncond.)", PALETTE["green"], "", "diamond"),
        ("Projected (dashed)", PALETTE["slate"], "6,3.5", "none"),
    ]
    draw_legend(svg, 386.0, 148.0, left_leg, box_w=240.0, tag="leg_t5_left")

    # ------------------------------------------------------------------
    # Panel B: Slowdown Factor Relative to Miller-GRH (T_algo / T_GRH)
    # ------------------------------------------------------------------
    rx, ry, rw, rh = 736.0, 106.0, 584.0, 424.0
    svg.add_text(
        rx,
        86.0,
        f"B. Runtime Ratio vs Miller-GRH (T_algo / T_GRH, log₁₀ scale)",
        size=13.0,
        weight="700",
        fill=PALETTE["dark"],
        tag="t5_pb_title",
    )
    svg.add(
        f'<rect x="{rx:.1f}" y="{ry:.1f}" width="{rw:.1f}" height="{rh:.1f}" '
        f'fill="{PALETTE["panel"]}" stroke="{PALETTE["border"]}" stroke-width="1.2"/>'
    )

    y2_min, y2_max = -2.5, 10.5

    def sx2(b: float) -> float:
        return rx + 22.0 + (math.log2(b) - lb_min) / (lb_max - lb_min) * (rw - 44.0)

    def sy2(log_ratio: float) -> float:
        return ry + rh - (log_ratio - y2_min) / (y2_max - y2_min) * rh

    for exp in range(-2, 11, 2):
        ty = sy2(float(exp))
        stroke_col = PALETTE["slate"] if exp == 0 else PALETTE["grid"]
        stroke_w = "1.3" if exp == 0 else "1"
        svg.add(
            f'<line x1="{rx:.1f}" y1="{ty:.1f}" x2="{rx + rw:.1f}" y2="{ty:.1f}" '
            f'stroke="{stroke_col}" stroke-width="{stroke_w}"/>'
        )
        svg.add_text(
            rx - 8.0,
            ty + 3.8,
            f"{fmt_si_pow10(exp)}x",
            size=10.5,
            fill=PALETTE["muted"],
            anchor="end",
            tag=f"t5_y2_{exp}",
        )
    svg.add_text(
        rx - 8.0,
        ry - 8.0,
        "x GRH",
        size=10.5,
        weight="600",
        fill=PALETTE["muted"],
        anchor="end",
        tag="t5_y2_unit",
    )

    for mb in minor_ticks:
        tx = sx2(float(mb))
        svg.add(
            f'<line x1="{tx:.1f}" y1="{ry:.1f}" x2="{tx:.1f}" y2="{ry + rh:.1f}" '
            f'stroke="{PALETTE["grid_minor"]}" stroke-width="0.9"/>'
        )

    for b in major_ticks:
        tx = sx2(float(b))
        svg.add(
            f'<line x1="{tx:.1f}" y1="{ry:.1f}" x2="{tx:.1f}" y2="{ry + rh:.1f}" '
            f'stroke="{PALETTE["grid_minor"]}" stroke-width="1"/>'
        )
        svg.add(
            f'<line x1="{tx:.1f}" y1="{ry + rh:.1f}" x2="{tx:.1f}" y2="{ry + rh + 5:.1f}" '
            f'stroke="{PALETTE["slate"]}" stroke-width="1.1"/>'
        )
        svg.add_text(
            tx,
            ry + rh + 19.0,
            str(b),
            size=10.2,
            fill=PALETTE["muted"],
            anchor="middle",
            tag=f"t5_x2_{b}",
        )

    svg.add_text(
        rx + rw / 2.0,
        ry + rh + 42.0,
        "Prime Bit-Length b (log₂ scale)",
        size=11.6,
        weight="600",
        fill=PALETTE["dark"],
        anchor="middle",
        tag="t5_x2_title",
    )

    x64_b = sx2(64.0)
    svg.add(
        f'<line x1="{x64_b:.1f}" y1="{ry:.1f}" x2="{x64_b:.1f}" y2="{ry + rh:.1f}" '
        f'stroke="{PALETTE["border"]}" stroke-width="1.1" stroke-dasharray="4,4"/>'
    )

    rrect = (rx, ry, rw, rh)
    svg.add(
        f'<defs><clipPath id="clip_t5b_plot">'
        f'<rect x="{rx:.1f}" y="{ry:.1f}" width="{rw:.1f}" height="{rh:.1f}"/>'
        f'</clipPath></defs>'
    )
    svg.add('<g clip-path="url(#clip_t5b_plot)">')
    for algo, color, marker in algo_styles:
        pts = by_algo.get(algo, [])
        for i in range(len(pts) - 1):
            r0, r1 = pts[i], pts[i + 1]
            rat0 = 1.0 / float(r0["speedup_vs_grh"])
            rat1 = 1.0 / float(r1["speedup_vs_grh"])
            x0, y0 = sx2(float(r0["bits"])), sy2(math.log10(rat0))
            x1, y1 = sx2(float(r1["bits"])), sy2(math.log10(rat1))
            is_proj = r1["mode"] != "measured"
            dash = ' stroke-dasharray="6,3.5"' if is_proj else ""
            svg.add(
                f'<line x1="{x0:.1f}" y1="{y0:.1f}" x2="{x1:.1f}" y2="{y1:.1f}" '
                f'stroke="{color}" stroke-width="2.3"{dash}/>'
            )
            svg.segments.append((x0, y0, x1, y1, f"t5b:{algo}"))
        for idx_r, r in enumerate(pts):
            rat = 1.0 / float(r["speedup_vs_grh"])
            px, py = sx2(float(r["bits"])), sy2(math.log10(rat))
            svg.record_point(px, py, rrect, f"t5b:{algo}[{idx_r}]")
            draw_marker(svg, px, py, color, marker)
    svg.add("</g>")

    aks128_slowdown = 1.0 / float(aks_rows[-1]["speedup_vs_grh"]) if aks_rows else 0.0
    td_last_slowdown = 1.0 / float(td_last["speedup_vs_grh"])
    mr_last_speedup = float(mr_last["speedup_vs_grh"])
    svg.add_text(
        sx2(float(aks_rows[-1]["bits"])) + 10.0,
        sy2(math.log10(aks128_slowdown)) + 4.0,
        f"AKS {aks_rows[-1]['bits']}b: {aks128_slowdown:.2e}× slower",
        size=10.0,
        weight="600",
        fill=PALETTE["vermilion"],
        tag="callout_t5_pb_aks128",
    )
    svg.add_text(
        sx2(float(td_last_b)) + 8.0,
        sy2(math.log10(td_last_slowdown)) + 4.0,
        f"TD {td_last_b}b: {td_last_slowdown:.2e}×",
        size=9.8,
        weight="600",
        fill=PALETTE["orange"],
        tag="callout_t5_pb_td64",
    )
    if has_aprcl and max_b >= 1024:
        svg.add_text(
            sx2(float(max_b)) - 8.0,
            sy2(math.log10(1.0 / apr_sp_max)) + 17.0,
            f"APR-CL {max_b}b: {apr_sp_max:.2f}× faster than GRH",
            size=9.8,
            weight="600",
            fill=PALETTE["purple"],
            anchor="end",
            tag="callout_t5_pb_apr1024",
        )
    svg.add_text(
        sx2(float(mr_last_b)) + 8.0,
        sy2(math.log10(1.0 / mr_last_speedup)) + 4.0,
        f"Sinclair7 {mr_last_b}b: {mr_last_speedup:.1f}× faster",
        size=9.8,
        weight="600",
        fill=PALETTE["green"],
        tag="callout_t5_pb_mr64",
    )

    # Summary box in Panel B's open upper-right quadrant (x >= 256b, below AKS 128b label)
    bx, by, bw, bh = 1024.0, 174.0, 282.0, 92.0
    svg.add(
        f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" '
        f'fill="#FFFFFF" fill-opacity="0.95" stroke="{PALETTE["border"]}" stroke-width="1" rx="4"/>'
    )
    svg.legend_boxes.append(BBox(bx, by, bx + bw, by + bh, "t5_aks_box"))
    svg.add_text(
        bx + 12.0,
        by + 19.0,
        "AKS & APR-CL Scaling Summary",
        size=10.5,
        weight="700",
        fill=PALETTE["dark"],
        tag="t5_aks_box_item",
    )
    r_first_aks = int(aks_rows[0]["aks_r"])
    r_last_aks = int(aks_rows[-1]["aks_r"])
    svg.add_text(
        bx + 12.0,
        by + 39.0,
        f"AKS order r: {r_first_aks:,} → {r_last_aks:,} (α = {alpha_r:.2f})",
        size=9.8,
        fill=PALETTE["slate"],
        tag="t5_aks_box_item",
    )
    svg.add_text(
        bx + 12.0,
        by + 59.0,
        f"AKS OLS ({aks_rows[0]['bits']}–{aks_rows[-1]['bits']}b): α = {alpha_aks:.2f} (R² = {r2_aks:.3f})",
        size=9.8,
        fill=PALETTE["slate"],
        tag="t5_aks_box_item",
    )
    cross_lbl = (
        f"APR-CL vs GRH crossover: ~{round(cross_bits)}b ({apr_sp128:.2f}× at 128b)"
        if cross_bits is not None
        else "APR-CL vs GRH comparison"
    )
    svg.add_text(
        bx + 12.0,
        by + 79.0,
        cross_lbl,
        size=9.8,
        fill=PALETTE["purple"],
        tag="t5_aks_box_item",
    )

    right_leg = [
        ("AKS / Miller-GRH", PALETTE["vermilion"], "", "diamond"),
        ("Trial Div / Miller-GRH", PALETTE["orange"], "", "triangle"),
        ("Miller-GRH (1× baseline)", PALETTE["blue"], "", "circle"),
        ("APR-CL / Miller-GRH", PALETTE["purple"], "", "square"),
        ("MR-Sinclair7 / Miller-GRH", PALETTE["green"], "", "diamond"),
    ]
    draw_legend(svg, 1050.0, 280.0, right_leg, box_w=256.0, tag="leg_t5_right")

    svg.add_text(
        680.0,
        604.0,
        "Solid: measured median latency (with IQR whiskers)  |  Dashed: polynomial-round projection (AKS ≥ 40b) & √n projection (Trial Div 64b)",
        size=10.2,
        fill=PALETTE["muted"],
        anchor="middle",
        tag="t5_footer",
    )

    svg.save(out_dir / "track5_deterministic_comparison.svg", strict=strict)
    return alpha_r, alpha_aks, r2_aks, aks128_slowdown


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate and verify Phase 5 SVG benchmark figures.")
    parser.add_argument("--results-dir", type=Path, default=Path("results"))
    parser.add_argument("--out-dir", type=Path, default=Path("docs/figures"))
    parser.add_argument(
        "--no-strict",
        action="store_true",
        help="Emit SVGs even if automated layout/collision verification warns.",
    )
    args = parser.parse_args()
    strict = not args.no_strict

    plot_track1(args.results_dir, args.out_dir, strict=strict)
    plot_track2(args.results_dir, args.out_dir, strict=strict)
    plot_track2_adversarial(args.results_dir, args.out_dir, strict=strict)
    plot_track3(args.results_dir, args.out_dir, strict=strict)
    ag, r2g, api, abase, amr, r2mr, b_lo, b_hi = plot_track4(
        args.results_dir, args.out_dir, strict=strict
    )
    t5_res = plot_track5(args.results_dir, args.out_dir, strict=strict)
    n_figs = 6 if t5_res is not None else 5

    print(f"[OK] Generated and verified {n_figs} collision-free SVG figures in {args.out_dir.resolve()}")
    print(
        f"     Track 4 OLS ({b_lo}..{b_hi}b): GRH alpha={ag:.4f} (R^2={r2g:.4f}) "
        f"= pi(B) {api:.4f} + per-base {abase:.4f}; MR40 alpha={amr:.4f} (R^2={r2mr:.4f})"
    )
    if t5_res is not None:
        ar, aaks, r2aks, slow128 = t5_res
        print(
            f"     Track 5 OLS (24..128b): AKS r alpha={ar:.4f}, total alpha={aaks:.4f} "
            f"(R^2={r2aks:.4f}); 128b AKS/GRH={slow128:.2e}x"
        )


if __name__ == "__main__":
    main()
