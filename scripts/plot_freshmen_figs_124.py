#!/usr/bin/env python3
"""
Reproducible PNG generator for the Korean freshmen guide figures
(`fig1_freshmen.png`, `fig2_freshmen.png`, and `fig4_freshmen.png`), driven
directly from `results/track1_sieve.csv` and `results/track4_scaling.csv` with
zero third-party Python dependencies.

On Windows, rendering is performed via built-in .NET `System.Drawing`
(`Malgun Gothic`), matching the helper conventions of `scripts/plot_freshmen_figs.py`.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any, Dict, List, Tuple

PS_RENDERER = r"""
param(
    [Parameter(Mandatory = $true)][string]$SpecPath,
    [Parameter(Mandatory = $true)][string]$OutDir
)

Add-Type -AssemblyName System.Drawing
$ErrorActionPreference = "Stop"

$specJson = [System.IO.File]::ReadAllText($SpecPath, [System.Text.Encoding]::UTF8)
$spec = $specJson | ConvertFrom-Json

function Convert-HexColor([string]$hex, [int]$alpha = 255) {
    $c = [System.Drawing.ColorTranslator]::FromHtml($hex)
    return [System.Drawing.Color]::FromArgb($alpha, $c.R, $c.G, $c.B)
}

function New-RoundedRectPath([float]$x, [float]$y, [float]$w, [float]$h, [float]$r) {
    $path = New-Object System.Drawing.Drawing2D.GraphicsPath
    $d = $r * 2
    if ($d -gt $w) { $d = $w }
    if ($d -gt $h) { $d = $h }
    $path.AddArc($x, $y, $d, $d, 180, 90)
    $path.AddArc($x + $w - $d, $y, $d, $d, 270, 90)
    $path.AddArc($x + $w - $d, $y + $h - $d, $d, $d, 0, 90)
    $path.AddArc($x, $y + $h - $d, $d, $d, 90, 90)
    $path.CloseFigure()
    return $path
}

function Draw-TextAligned($g, [string]$text, $font, $brush, [float]$x, [float]$y, [string]$halign = "center", [string]$valign = "center") {
    $sf = New-Object System.Drawing.StringFormat([System.Drawing.StringFormat]::GenericTypographic)
    $sf.FormatFlags = $sf.FormatFlags -bor [System.Drawing.StringFormatFlags]::MeasureTrailingSpaces
    $sf.Alignment = switch ($halign) {
        "left"  { [System.Drawing.StringAlignment]::Near }
        "right" { [System.Drawing.StringAlignment]::Far }
        default { [System.Drawing.StringAlignment]::Center }
    }
    $sf.LineAlignment = switch ($valign) {
        "top"    { [System.Drawing.StringAlignment]::Near }
        "bottom" { [System.Drawing.StringAlignment]::Far }
        default  { [System.Drawing.StringAlignment]::Center }
    }
    $g.DrawString($text, $font, $brush, [float]$x, [float]$y, $sf)
    $sf.Dispose()
}

function Draw-RotatedYLabel($g, [string]$text, $font, $brush, [float]$cx, [float]$cy) {
    $state = $g.Save()
    $g.TranslateTransform($cx, $cy)
    $g.RotateTransform(-90)
    Draw-TextAligned $g $text $font $brush 0 0 "center" "center"
    $g.Restore($state)
}

function Draw-Pow10Tick($g, [int]$exp, $font, $brush, [float]$x, [float]$y, [string]$halign = "center", [string]$valign = "center") {
    $subSize = [float]($font.Size * 0.72)
    $supFont = New-Object System.Drawing.Font($font.FontFamily, $subSize, $font.Style, $font.Unit)
    $sf = New-Object System.Drawing.StringFormat([System.Drawing.StringFormat]::GenericTypographic)
    $baseStr = "10"
    $expStr = [string]$exp
    $expStr = $expStr.Replace("-", ([string][char]0x2212))

    $baseSz = $g.MeasureString($baseStr, $font, 1000, $sf)
    $expSz = $g.MeasureString($expStr, $supFont, 1000, $sf)
    $totalW = [float]($baseSz.Width + $expSz.Width + 1.0)
    $totalH = [float]$baseSz.Height

    $startX = switch ($halign) {
        "left"  { $x }
        "right" { $x - $totalW }
        default { $x - $totalW / 2.0 }
    }
    $startY = switch ($valign) {
        "top"    { $y }
        "bottom" { $y - $totalH }
        default  { $y - $totalH / 2.0 }
    }

    $g.DrawString($baseStr, $font, $brush, [float]$startX, [float]$startY, $sf)
    $g.DrawString($expStr, $supFont, $brush, [float]($startX + $baseSz.Width + 0.5), [float]($startY - $font.Size * 0.28), $sf)
    $sf.Dispose()
    $supFont.Dispose()
}

function Draw-Marker($g, [float]$px, [float]$py, [string]$shape, $fillBrush, $strokePen, [float]$size = 6.5) {
    $d = $size * 2.0
    if ($shape -eq "circle") {
        $g.FillEllipse($fillBrush, $px - $size, $py - $size, $d, $d)
        $g.DrawEllipse($strokePen, $px - $size, $py - $size, $d, $d)
    } elseif ($shape -eq "hollow_circle") {
        $white = New-Object System.Drawing.SolidBrush([System.Drawing.Color]::White)
        $g.FillEllipse($white, $px - $size, $py - $size, $d, $d)
        $g.DrawEllipse($strokePen, $px - $size, $py - $size, $d, $d)
        $white.Dispose()
    } elseif ($shape -eq "square") {
        $s = $size * 0.94
        $g.FillRectangle($fillBrush, $px - $s, $py - $s, $s * 2.0, $s * 2.0)
        $g.DrawRectangle($strokePen, $px - $s, $py - $s, $s * 2.0, $s * 2.0)
    } elseif ($shape -eq "hollow_square") {
        $s = $size * 0.94
        $white = New-Object System.Drawing.SolidBrush([System.Drawing.Color]::White)
        $g.FillRectangle($white, $px - $s, $py - $s, $s * 2.0, $s * 2.0)
        $g.DrawRectangle($strokePen, $px - $s, $py - $s, $s * 2.0, $s * 2.0)
        $white.Dispose()
    } elseif ($shape -eq "diamond") {
        $r = $size * 1.25
        $pts = [System.Drawing.PointF[]]@(
            (New-Object System.Drawing.PointF($px, ($py - $r))),
            (New-Object System.Drawing.PointF(($px + $r), $py)),
            (New-Object System.Drawing.PointF($px, ($py + $r))),
            (New-Object System.Drawing.PointF(($px - $r), $py))
        )
        $g.FillPolygon($fillBrush, $pts)
        $g.DrawPolygon($strokePen, $pts)
    } elseif ($shape -eq "triangle") {
        $r = $size * 1.20
        $pts = [System.Drawing.PointF[]]@(
            (New-Object System.Drawing.PointF($px, ($py - $r))),
            (New-Object System.Drawing.PointF(($px + $r * 0.95), ($py + $r * 0.80))),
            (New-Object System.Drawing.PointF(($px - $r * 0.95), ($py + $r * 0.80)))
        )
        $g.FillPolygon($fillBrush, $pts)
        $g.DrawPolygon($strokePen, $pts)
    } elseif ($shape -eq "inv_triangle") {
        $r = $size * 1.20
        $pts = [System.Drawing.PointF[]]@(
            (New-Object System.Drawing.PointF($px, ($py + $r))),
            (New-Object System.Drawing.PointF(($px + $r * 0.95), ($py - $r * 0.80))),
            (New-Object System.Drawing.PointF(($px - $r * 0.95), ($py - $r * 0.80)))
        )
        $g.FillPolygon($fillBrush, $pts)
        $g.DrawPolygon($strokePen, $pts)
    }
}

function Set-PenDash($pen, [string]$style) {
    switch ($style) {
        "dash" {
            $pen.DashStyle = [System.Drawing.Drawing2D.DashStyle]::Custom
            $pen.DashPattern = [float[]]@(5.0, 2.8)
        }
        "dot" {
            $pen.DashStyle = [System.Drawing.Drawing2D.DashStyle]::Custom
            $pen.DashPattern = [float[]]@(1.2, 2.2)
        }
        "dashdot" {
            $pen.DashStyle = [System.Drawing.Drawing2D.DashStyle]::Custom
            $pen.DashPattern = [float[]]@(5.5, 2.4, 1.3, 2.4)
        }
        default {
            $pen.DashStyle = [System.Drawing.Drawing2D.DashStyle]::Solid
        }
    }
}

function Draw-Arrow($g, [float]$x1, [float]$y1, [float]$x2, [float]$y2, [string]$hexColor, [float]$width = 2.6, [float]$headLen = 13.0, [float]$headHalf = 5.5) {
    $color = Convert-HexColor $hexColor
    $dx = $x2 - $x1
    $dy = $y2 - $y1
    $len = [Math]::Sqrt($dx * $dx + $dy * $dy)
    if ($len -lt 1.0) { return }
    $ux = $dx / $len
    $uy = $dy / $len

    $lineEndX = $x2 - $ux * ($headLen * 0.72)
    $lineEndY = $y2 - $uy * ($headLen * 0.72)

    $pen = New-Object System.Drawing.Pen($color, $width)
    $pen.StartCap = [System.Drawing.Drawing2D.LineCap]::Round
    $pen.EndCap = [System.Drawing.Drawing2D.LineCap]::Flat
    $g.DrawLine($pen, $x1, $y1, $lineEndX, $lineEndY)
    $pen.Dispose()

    $px = -$uy
    $py = $ux
    $pts = [System.Drawing.PointF[]]@(
        (New-Object System.Drawing.PointF($x2, $y2)),
        (New-Object System.Drawing.PointF(($x2 - $ux * $headLen + $px * $headHalf), ($y2 - $uy * $headLen + $py * $headHalf))),
        (New-Object System.Drawing.PointF(($x2 - $ux * $headLen - $px * $headHalf), ($y2 - $uy * $headLen - $py * $headHalf)))
    )
    $brush = New-Object System.Drawing.SolidBrush($color)
    $g.FillPolygon($brush, $pts)
    $brush.Dispose()
}

function Draw-Badge($g, [float]$cx, [float]$cy, [string]$text, $font, $textBrush, $bgColor, $borderColor, [float]$padX = 14.0, [float]$padY = 9.0, [float]$borderW = 1.8) {
    $sf = New-Object System.Drawing.StringFormat([System.Drawing.StringFormat]::GenericTypographic)
    $sf.FormatFlags = $sf.FormatFlags -bor [System.Drawing.StringFormatFlags]::MeasureTrailingSpaces
    $sf.Alignment = [System.Drawing.StringAlignment]::Center
    $sf.LineAlignment = [System.Drawing.StringAlignment]::Center
    $sz = $g.MeasureString($text, $font, 2000, $sf)
    $w = [float]($sz.Width + $padX * 2.0)
    $h = [float]($sz.Height + $padY * 2.0)
    $rx = [float]($cx - $w / 2.0)
    $ry = [float]($cy - $h / 2.0)

    $path = New-RoundedRectPath $rx $ry $w $h 8
    $bg = New-Object System.Drawing.SolidBrush($bgColor)
    $pen = New-Object System.Drawing.Pen($borderColor, $borderW)
    $g.FillPath($bg, $path)
    $g.DrawPath($pen, $path)
    $g.DrawString($text, $font, $textBrush, [float]$cx, [float]$cy, $sf)

    $path.Dispose(); $bg.Dispose(); $pen.Dispose(); $sf.Dispose()
    return @{ x = $rx; y = $ry; w = $w; h = $h }
}

function Format-Pow10([int]$exp) {
    $map = @{
        '-' = [char]0x207B; '0' = [char]0x2070; '1' = [char]0x00B9; '2' = [char]0x00B2
        '3' = [char]0x00B3; '4' = [char]0x2074; '5' = [char]0x2075; '6' = [char]0x2076
        '7' = [char]0x2077; '8' = [char]0x2078; '9' = [char]0x2079
    }
    $s = "10"
    foreach ($ch in ([string]$exp).ToCharArray()) {
        $s += $map[[string]$ch]
    }
    return $s
}

function Map-X($val, $panel) {
    $v = if ($panel.x_log) { [Math]::Log10([double]$val) } else { [double]$val }
    $lo = if ($panel.x_log) { [Math]::Log10([double]$panel.x_min) } else { [double]$panel.x_min }
    $hi = if ($panel.x_log) { [Math]::Log10([double]$panel.x_max) } else { [double]$panel.x_max }
    return [float]($panel.box.x + ($v - $lo) / ($hi - $lo) * $panel.box.w)
}

function Map-Y($val, $panel) {
    $v = if ($panel.y_log) { [Math]::Log10([double]$val) } else { [double]$val }
    $lo = if ($panel.y_log) { [Math]::Log10([double]$panel.y_min) } else { [double]$panel.y_min }
    $hi = if ($panel.y_log) { [Math]::Log10([double]$panel.y_max) } else { [double]$panel.y_max }
    return [float]($panel.box.y + $panel.box.h - ($v - $lo) / ($hi - $lo) * $panel.box.h)
}

function Draw-Panel($g, $panel, $fonts) {
    $bx = [float]$panel.box.x
    $by = [float]$panel.box.y
    $bw = [float]$panel.box.w
    $bh = [float]$panel.box.h

    # Grid pens
    $majorGridPen = New-Object System.Drawing.Pen((Convert-HexColor "#E2E8F0"), 1.15)
    $majorGridPen.DashStyle = [System.Drawing.Drawing2D.DashStyle]::Custom
    $majorGridPen.DashPattern = [float[]]@(4.0, 3.0)
    $minorGridPen = New-Object System.Drawing.Pen((Convert-HexColor "#F1F5F9"), 0.85)
    $axisPen = New-Object System.Drawing.Pen((Convert-HexColor "#CBD5E1"), 1.6)
    $tickPen = New-Object System.Drawing.Pen((Convert-HexColor "#94A3B8"), 1.4)
    $tickBrush = New-Object System.Drawing.SolidBrush((Convert-HexColor "#1E293B"))
    $titleBrush = New-Object System.Drawing.SolidBrush((Convert-HexColor "#0F172A"))

    # Title
    Draw-TextAligned $g $panel.title $fonts.title $titleBrush ($bx + $bw / 2.0) ($by - 28.0) "center" "center"

    # Minor log gridlines
    if ($panel.x_log) {
        $eMin = [int][Math]::Floor([Math]::Log10([double]$panel.x_min))
        $eMax = [int][Math]::Ceiling([Math]::Log10([double]$panel.x_max))
        for ($e = $eMin; $e -le $eMax; $e++) {
            for ($m = 2; $m -le 9; $m++) {
                $vx = [double]$m * [Math]::Pow(10, $e)
                if ($vx -gt [double]$panel.x_min -and $vx -lt [double]$panel.x_max) {
                    $px = Map-X $vx $panel
                    $g.DrawLine($minorGridPen, $px, $by, $px, $by + $bh)
                    $g.DrawLine($tickPen, $px, $by + $bh, $px, $by + $bh + 3.5)
                }
            }
        }
    }
    if ($panel.y_log) {
        $eMin = [int][Math]::Floor([Math]::Log10([double]$panel.y_min))
        $eMax = [int][Math]::Ceiling([Math]::Log10([double]$panel.y_max))
        for ($e = $eMin; $e -le $eMax; $e++) {
            for ($m = 2; $m -le 9; $m++) {
                $vy = [double]$m * [Math]::Pow(10, $e)
                if ($vy -gt [double]$panel.y_min -and $vy -lt [double]$panel.y_max) {
                    $py = Map-Y $vy $panel
                    $g.DrawLine($minorGridPen, $bx, $py, $bx + $bw, $py)
                    $g.DrawLine($tickPen, $bx - 3.5, $py, $bx, $py)
                }
            }
        }
    }

    # Major gridlines & ticks
    foreach ($tk in $panel.x_ticks) {
        $px = Map-X $tk.value $panel
        if ($px -ge $bx - 1 -and $px -le $bx + $bw + 1) {
            $g.DrawLine($majorGridPen, $px, $by, $px, $by + $bh)
            $g.DrawLine($tickPen, $px, $by + $bh, $px, $by + $bh + 6.5)
            if ($null -ne $tk.pow10) {
                Draw-Pow10Tick $g ([int]$tk.pow10) $fonts.tick $tickBrush $px ($by + $bh + 13.0) "center" "top"
            } else {
                Draw-TextAligned $g $tk.label $fonts.tick $tickBrush $px ($by + $bh + 12.0) "center" "top"
            }
        }
    }
    foreach ($tk in $panel.y_ticks) {
        $py = Map-Y $tk.value $panel
        if ($py -ge $by - 1 -and $py -le $by + $bh + 1) {
            $g.DrawLine($majorGridPen, $bx, $py, $bx + $bw, $py)
            $g.DrawLine($tickPen, $bx - 6.5, $py, $bx, $py)
            if ($null -ne $tk.pow10) {
                Draw-Pow10Tick $g ([int]$tk.pow10) $fonts.tick $tickBrush ($bx - 11.0) $py "right" "center"
            } else {
                Draw-TextAligned $g $tk.label $fonts.tick $tickBrush ($bx - 11.0) $py "right" "center"
            }
        }
    }

    # Axis labels
    Draw-TextAligned $g $panel.x_label $fonts.axis $titleBrush ($bx + $bw / 2.0) ($by + $bh + 62.0) "center" "center"
    Draw-RotatedYLabel $g $panel.y_label $fonts.axis $titleBrush ($bx - 80.0) ($by + $bh / 2.0)

    # Clip to plot region for reference lines & data series
    $clipState = $g.Save()
    $clipRect = New-Object System.Drawing.RectangleF($bx, $by, $bw, $bh)
    $g.SetClip($clipRect)

    # Horizontal reference lines
    if ($null -ne $panel.hlines) {
        foreach ($hl in $panel.hlines) {
            $py = Map-Y $hl.y $panel
            $pen = New-Object System.Drawing.Pen((Convert-HexColor $hl.color), [float]$hl.width)
            Set-PenDash $pen $hl.style
            $g.DrawLine($pen, $bx, $py, $bx + $bw, $py)
            $pen.Dispose()
            if ($hl.label) {
                $lb = New-Object System.Drawing.SolidBrush((Convert-HexColor $hl.label_color))
                $lx = if ($null -ne $hl.label_x) { Map-X $hl.label_x $panel } else { $bx + 16.0 }
                $ly = $py - 8.0
                Draw-TextAligned $g $hl.label $fonts.ref $lb $lx $ly "left" "bottom"
                $lb.Dispose()
            }
        }
    }

    # Vertical reference lines
    if ($null -ne $panel.vlines) {
        foreach ($vl in $panel.vlines) {
            $px = Map-X $vl.x $panel
            $pen = New-Object System.Drawing.Pen((Convert-HexColor $vl.color), [float]$vl.width)
            Set-PenDash $pen $vl.style
            $g.DrawLine($pen, $px, $by, $px, $by + $bh)
            $pen.Dispose()
        }
    }

    # Data lines
    foreach ($s in $panel.series) {
        if ($s.xs.Count -ge 2) {
            $pts = New-Object 'System.Collections.Generic.List[System.Drawing.PointF]'
            for ($i = 0; $i -lt $s.xs.Count; $i++) {
                $pts.Add((New-Object System.Drawing.PointF((Map-X $s.xs[$i] $panel), (Map-Y $s.ys[$i] $panel))))
            }
            $pen = New-Object System.Drawing.Pen((Convert-HexColor $s.color), [float]$s.width)
            $pen.LineJoin = [System.Drawing.Drawing2D.LineJoin]::Round
            Set-PenDash $pen $s.style
            $g.DrawLines($pen, $pts.ToArray())
            $pen.Dispose()
        }
    }

    $g.Restore($clipState)

    # Frame (left & bottom spines crisp, top & right subtle/open matching original)
    $g.DrawLine($axisPen, $bx, $by, $bx, $by + $bh)
    $g.DrawLine($axisPen, $bx, $by + $bh, $bx + $bw, $by + $bh)

    # Data markers drawn above frame (so edge markers are not clipped awkwardly)
    foreach ($s in $panel.series) {
        if ($s.marker -and $s.marker -ne "none") {
            $mIndices = if ($null -ne $s.marker_indices) { $s.marker_indices } else { 0..($s.xs.Count - 1) }
            $fillBrush = New-Object System.Drawing.SolidBrush((Convert-HexColor $s.color))
            $strokeColor = if ($s.marker -like "hollow_*") { Convert-HexColor $s.color } else { [System.Drawing.Color]::White }
            $strokeWidth = if ($s.marker -like "hollow_*") { 2.6 } else { 1.4 }
            $strokePen = New-Object System.Drawing.Pen($strokeColor, [float]$strokeWidth)
            $msize = if ($null -ne $s.marker_size) { [float]$s.marker_size } else { 6.5 }
            foreach ($idx in $mIndices) {
                $px = Map-X $s.xs[$idx] $panel
                $py = Map-Y $s.ys[$idx] $panel
                if ($px -ge $bx - 4 -and $px -le $bx + $bw + 4 -and $py -ge $by - 4 -and $py -le $by + $bh + 4) {
                    Draw-Marker $g $px $py $s.marker $fillBrush $strokePen $msize
                }
            }
            $fillBrush.Dispose(); $strokePen.Dispose()
        }
    }

    # End-of-line numeric labels (e.g. Panel 2B)
    if ($null -ne $panel.end_labels) {
        foreach ($el in $panel.end_labels) {
            $px = (Map-X $el.x $panel) + [float]$el.dx
            $py = (Map-Y $el.y $panel) + [float]$el.dy
            $eb = New-Object System.Drawing.SolidBrush((Convert-HexColor $el.color))
            Draw-TextAligned $g $el.text $fonts.endlabel $eb $px $py $el.halign "center"
            $eb.Dispose()
        }
    }

    # Callout boxes with optional arrows
    if ($null -ne $panel.callouts) {
        foreach ($co in $panel.callouts) {
            $cx = Map-X $co.box_x $panel
            $cy = Map-Y $co.box_y $panel
            if ($null -ne $co.dx) { $cx += [float]$co.dx }
            if ($null -ne $co.dy) { $cy += [float]$co.dy }

            $cfont = if ($co.bold) { $fonts.callout_bold } else { $fonts.callout }
            $textBrush = New-Object System.Drawing.SolidBrush((Convert-HexColor $co.text_color))
            $bgColor = Convert-HexColor $co.bg_color 245
            $borderColor = Convert-HexColor $co.border_color

            # Measure box first so arrow starts cleanly from box border
            $sf = New-Object System.Drawing.StringFormat([System.Drawing.StringFormat]::GenericTypographic)
            $sf.FormatFlags = $sf.FormatFlags -bor [System.Drawing.StringFormatFlags]::MeasureTrailingSpaces
            $sz = $g.MeasureString($co.text, $cfont, 2000, $sf)
            $sf.Dispose()
            $padX = if ($null -ne $co.pad_x) { [float]$co.pad_x } else { 14.0 }
            $padY = if ($null -ne $co.pad_y) { [float]$co.pad_y } else { 8.0 }
            $hw = [float]($sz.Width / 2.0 + $padX)
            $hh = [float]($sz.Height / 2.0 + $padY)

            if ($null -ne $co.target_x -and $null -ne $co.target_y) {
                $tx = Map-X $co.target_x $panel
                $ty = Map-Y $co.target_y $panel
                if ($null -ne $co.target_dx) { $tx += [float]$co.target_dx }
                if ($null -ne $co.target_dy) { $ty += [float]$co.target_dy }

                # Ray from box center to target; intersect with padded box edge
                $vx = $tx - $cx
                $vy = $ty - $cy
                $sx = if ([Math]::Abs($vx) -gt 1e-4) { $hw / [Math]::Abs($vx) } else { 1e9 }
                $sy = if ([Math]::Abs($vy) -gt 1e-4) { $hh / [Math]::Abs($vy) } else { 1e9 }
                $tEdge = [Math]::Min($sx, $sy)
                $ax = $cx + $vx * $tEdge
                $ay = $cy + $vy * $tEdge
                Draw-Arrow $g $ax $ay $tx $ty $co.arrow_color 2.7 13.5 5.5
            }

            [void](Draw-Badge $g $cx $cy $co.text $cfont $textBrush $bgColor $borderColor $padX $padY 1.8)
            $textBrush.Dispose()
        }
    }

    # Legend
    if ($null -ne $panel.legend -and $panel.legend.items.Count -gt 0) {
        $items = $panel.legend.items
        $lfont = $fonts.legend
        $sf = New-Object System.Drawing.StringFormat([System.Drawing.StringFormat]::GenericTypographic)
        $sf.FormatFlags = $sf.FormatFlags -bor [System.Drawing.StringFormatFlags]::MeasureTrailingSpaces
        $maxW = [float]0.0
        $lineH = [float]27.0
        foreach ($it in $items) {
            $sz = $g.MeasureString($it.label, $lfont, 2000, $sf)
            if ($sz.Width -gt $maxW) { $maxW = [float]$sz.Width }
        }
        $sf.Dispose()

        $swatchW = [float]44.0
        $gap = [float]11.0
        $padX = [float]15.0
        $padY = [float]10.0
        $lw = [float]($padX * 2.0 + $swatchW + $gap + $maxW)
        $lh = [float]($padY * 2.0 + $items.Count * $lineH - 2.0)

        $pos = $panel.legend.pos
        $margin = [float]18.0
        $lx = if ($pos -like "*right*") { $bx + $bw - $lw - $margin } else { $bx + $margin }
        $ly = if ($pos -like "*bottom*") { $by + $bh - $lh - $margin } else { $by + $margin }

        $lpath = New-RoundedRectPath $lx $ly $lw $lh 8
        $lbg = New-Object System.Drawing.SolidBrush([System.Drawing.Color]::FromArgb(242, 255, 255, 255))
        $lpen = New-Object System.Drawing.Pen((Convert-HexColor "#CBD5E1"), 1.5)
        $g.FillPath($lbg, $lpath)
        $g.DrawPath($lpen, $lpath)
        $lpath.Dispose(); $lbg.Dispose(); $lpen.Dispose()

        $lBrush = New-Object System.Drawing.SolidBrush((Convert-HexColor "#0F172A"))
        for ($i = 0; $i -lt $items.Count; $i++) {
            $it = $items[$i]
            $iy = [float]($ly + $padY + $i * $lineH + 12.5)
            $sx1 = [float]($lx + $padX)
            $sx2 = [float]($sx1 + $swatchW)
            $spen = New-Object System.Drawing.Pen((Convert-HexColor $it.color), [float]($it.width))
            Set-PenDash $spen $it.style
            $g.DrawLine($spen, $sx1, $iy, $sx2, $iy)
            $spen.Dispose()

            if ($it.marker -and $it.marker -ne "none") {
                $fb = New-Object System.Drawing.SolidBrush((Convert-HexColor $it.color))
                $sc = if ($it.marker -like "hollow_*") { Convert-HexColor $it.color } else { [System.Drawing.Color]::White }
                $sw = if ($it.marker -like "hollow_*") { 2.3 } else { 1.2 }
                $mp = New-Object System.Drawing.Pen($sc, [float]$sw)
                Draw-Marker $g (($sx1 + $sx2) / 2.0) $iy $it.marker $fb $mp 5.8
                $fb.Dispose(); $mp.Dispose()
            }
            Draw-TextAligned $g $it.label $lfont $lBrush ($sx2 + $gap) $iy "left" "center"
        }
        $lBrush.Dispose()
    }

    $majorGridPen.Dispose()
    $minorGridPen.Dispose()
    $axisPen.Dispose()
    $tickPen.Dispose()
    $tickBrush.Dispose()
    $titleBrush.Dispose()
}

foreach ($fig in $spec.figures) {
    $bmp = New-Object System.Drawing.Bitmap([int]$fig.width, [int]$fig.height)
    $bmp.SetResolution(150, 150)
    $g = [System.Drawing.Graphics]::FromImage($bmp)
    $g.SmoothingMode = [System.Drawing.Drawing2D.SmoothingMode]::AntiAlias
    $g.TextRenderingHint = [System.Drawing.Text.TextRenderingHint]::AntiAliasGridFit
    $g.PixelOffsetMode = [System.Drawing.Drawing2D.PixelOffsetMode]::HighQuality
    $g.Clear([System.Drawing.Color]::White)

    $fontName = "Malgun Gothic"
    $fonts = @{
        title        = New-Object System.Drawing.Font($fontName, 16.5, [System.Drawing.FontStyle]::Bold, [System.Drawing.GraphicsUnit]::Pixel)
        axis         = New-Object System.Drawing.Font($fontName, 15.0, [System.Drawing.FontStyle]::Bold, [System.Drawing.GraphicsUnit]::Pixel)
        tick         = New-Object System.Drawing.Font($fontName, 13.0, [System.Drawing.FontStyle]::Regular, [System.Drawing.GraphicsUnit]::Pixel)
        legend       = New-Object System.Drawing.Font($fontName, 12.6, [System.Drawing.FontStyle]::Regular, [System.Drawing.GraphicsUnit]::Pixel)
        callout      = New-Object System.Drawing.Font($fontName, 12.8, [System.Drawing.FontStyle]::Regular, [System.Drawing.GraphicsUnit]::Pixel)
        callout_bold = New-Object System.Drawing.Font($fontName, 12.8, [System.Drawing.FontStyle]::Bold, [System.Drawing.GraphicsUnit]::Pixel)
        endlabel     = New-Object System.Drawing.Font($fontName, 13.5, [System.Drawing.FontStyle]::Bold, [System.Drawing.GraphicsUnit]::Pixel)
        ref          = New-Object System.Drawing.Font($fontName, 12.2, [System.Drawing.FontStyle]::Regular, [System.Drawing.GraphicsUnit]::Pixel)
    }

    foreach ($panel in $fig.panels) {
        Draw-Panel $g $panel $fonts
    }

    $outPath = Join-Path $OutDir $fig.filename
    $bmp.Save($outPath, [System.Drawing.Imaging.ImageFormat]::Png)

    foreach ($k in $fonts.Keys) { $fonts[$k].Dispose() }
    $g.Dispose()
    $bmp.Dispose()
}
"""


def li(x: float) -> float:
    """Numerical logarithmic integral Li(x) = int_2^x dt / ln(t) via Simpson's rule."""
    if x <= 2.0:
        return 0.0
    n = 4000
    u0 = math.log(2.0)
    u1 = math.log(x)
    h = (u1 - u0) / n
    total = math.exp(u0) / u0 + math.exp(u1) / u1
    for i in range(1, n):
        u = u0 + i * h
        total += (4.0 if (i % 2 == 1) else 2.0) * (math.exp(u) / u)
    return total * h / 3.0


def sieve_pi(limit: int) -> int:
    """Exact prime-counting function pi(limit) for moderate bounds."""
    if limit < 2:
        return 0
    is_prime = bytearray(b"\x01") * (limit + 1)
    is_prime[0:2] = b"\x00\x00"
    r = int(math.isqrt(limit))
    for p in range(2, r + 1):
        if is_prime[p]:
            start = p * p
            is_prime[start : limit + 1 : p] = b"\x00" * ((limit - start) // p + 1)
    return sum(is_prime)


def pi_estimate(bound: int) -> int:
    """Exact sieve up to 2.5e6, Riemann second-order Li correction above."""
    if bound <= 2_500_000:
        return sieve_pi(bound)
    return int(round(li(bound) - 0.5 * li(math.sqrt(bound))))


def round_half_up(value: float) -> int:
    return int(math.floor(value + 0.5))


def load_csv(path: Path) -> List[Dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def ols_fit(xs: List[float], ys: List[float]) -> Tuple[float, float, float]:
    """Return (slope, intercept, R^2) for ordinary least squares."""
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    slope = sxy / sxx
    intercept = my - slope * mx
    ss_res = sum((y - (slope * x + intercept)) ** 2 for x, y in zip(xs, ys))
    ss_tot = sum((y - my) ** 2 for y in ys)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return slope, intercept, r2


def build_fig1(track4_rows: List[Dict[str, str]]) -> Dict[str, Any]:
    ln2 = math.log(2.0)

    # Panel 1A: theoretical growth curves
    b_td = [float(b) for b in range(16, 121, 1)]
    y_td = [2.0 ** (b / 2.0) for b in b_td]
    b_poly = [float(b) for b in range(16, 1025, 8)]
    y_aks = [(b * ln2) ** 6 for b in b_poly]
    y_grh = [(b * ln2) ** 4 for b in b_poly]
    y_mr40 = [40.0 * ((b * ln2) ** 3) for b in b_poly]

    panel_1a = {
        "title": "1A. Exponential vs. Polynomial Time 성장 비교",
        "box": {"x": 122, "y": 58, "w": 946, "h": 698},
        "x_log": False,
        "y_log": True,
        "x_min": -24,
        "x_max": 1072,
        "y_min": 10.0 ** 1.35,
        "y_max": 10.0 ** 20.25,
        "x_ticks": [{"value": v, "label": str(v)} for v in [0, 200, 400, 600, 800, 1000]],
        "y_ticks": [{"value": 10.0 ** e, "pow10": e} for e in [2, 5, 8, 11, 14, 17, 20]],
        "x_label": "입력 정수 크기: Bit-Length b = log₂ n",
        "y_label": "이론적 연산량 (Operations, Log Scale)",
        "series": [
            {"xs": b_td, "ys": y_td, "color": "#DC2626", "width": 4.2, "style": "solid", "marker": "none"},
            {"xs": b_poly, "ys": y_aks, "color": "#7C3AED", "width": 3.8, "style": "dash", "marker": "none"},
            {"xs": b_poly, "ys": y_grh, "color": "#2563EB", "width": 4.0, "style": "solid", "marker": "none"},
            {"xs": b_poly, "ys": y_mr40, "color": "#059669", "width": 3.8, "style": "dashdot", "marker": "none"},
        ],
        "callouts": [
            {
                "text": "120-bit만 되어도\n2⁶⁰ ≈ 10¹⁸ 폭발!",
                "box_x": 325.0,
                "box_y": 10.0 ** 17.25,
                "target_x": 124.0,
                "target_y": 2.0 ** 60.0,
                "bg_color": "#FEF2F2",
                "border_color": "#FCA5A5",
                "text_color": "#DC2626",
                "arrow_color": "#DC2626",
                "bold": True,
                "pad_x": 14,
                "pad_y": 9,
            }
        ],
        "legend": {
            "pos": "bottom_right",
            "items": [
                {"label": "Trial Division O(√n) = 2^(b/2)", "color": "#DC2626", "width": 4.0, "style": "solid", "marker": "none"},
                {"label": "AKS Deterministic O((ln n)⁶)", "color": "#7C3AED", "width": 3.5, "style": "dash", "marker": "none"},
                {"label": "Miller–GRH O((ln n)⁴)", "color": "#2563EB", "width": 3.8, "style": "solid", "marker": "none"},
                {"label": "Miller–Rabin (k = 40) O(k(ln n)³)", "color": "#059669", "width": 3.5, "style": "dashdot", "marker": "none"},
            ],
        },
    }

    # Panel 1B: GRH witness base counts from Track 4 CSV (64..1536b) + analytic extension (2048..16384b)
    csv_by_bits = {int(r["bits"]): r for r in track4_rows}
    meas_bits = sorted(csv_by_bits.keys())
    ext_bits = [2048, 3072, 4096, 8192, 16384]
    all_bits = meas_bits + ext_bits

    bach_all = [float(int(2.0 * ((b * ln2) ** 2))) for b in all_bits]
    bach_primes = [float(pi_estimate(int(2.0 * ((b * ln2) ** 2)))) for b in all_bits]

    lls_meas_x = [float(b) for b in meas_bits]
    lls_meas_y = [float(csv_by_bits[b]["prime_bases_piB"]) for b in meas_bits]
    lls_ext_x = [float(meas_bits[-1])] + [float(b) for b in ext_bits]
    lls_ext_y = [lls_meas_y[-1]] + [float(pi_estimate(int((b * ln2) ** 2))) for b in ext_bits]

    pi_1024 = int(csv_by_bits[1024]["prime_bases_piB"])
    ratio_1024 = round_half_up(pi_1024 / 40.0)

    panel_1b = {
        "title": "1B. GRH Bound별 검사해야 하는 Witness Base 수",
        "box": {"x": 1228, "y": 58, "w": 946, "h": 698},
        "x_log": True,
        "y_log": True,
        "x_min": 48.0,
        "x_max": 22500.0,
        "y_min": 18.0,
        "y_max": 6.5e8,
        "x_ticks": [{"value": 10.0 ** e, "pow10": e} for e in [2, 3, 4]],
        "y_ticks": [{"value": 10.0 ** e, "pow10": e} for e in [2, 3, 4, 5, 6, 7, 8]],
        "x_label": "입력 정수 크기: Bit-Length b (Log Scale)",
        "y_label": "Prime 판별 시 검사하는 Base 수 (Log Scale)",
        "hlines": [
            {"y": 40.0, "color": "#059669", "width": 3.6, "style": "dashdot", "label": ""}
        ],
        "series": [
            {
                "xs": [float(b) for b in all_bits],
                "ys": bach_all,
                "color": "#D97706",
                "width": 3.8,
                "style": "dash",
                "marker": "square",
                "marker_size": 6.2,
            },
            {
                "xs": [float(b) for b in all_bits],
                "ys": bach_primes,
                "color": "#7C3AED",
                "width": 3.2,
                "style": "dot",
                "marker": "triangle",
                "marker_size": 6.6,
            },
            {
                "xs": lls_meas_x,
                "ys": lls_meas_y,
                "color": "#2563EB",
                "width": 3.8,
                "style": "solid",
                "marker": "circle",
                "marker_size": 6.5,
            },
            {
                "xs": lls_ext_x,
                "ys": lls_ext_y,
                "color": "#2563EB",
                "width": 3.4,
                "style": "dash",
                "marker": "hollow_circle",
                "marker_indices": list(range(1, len(lls_ext_x))),
                "marker_size": 6.5,
            },
        ],
        "callouts": [
            {
                "text": f"1024-bit: {pi_1024:,}개\n(MR 40개의 {ratio_1024:,}배)",
                "box_x": 470.0,
                "box_y": 2600.0,
                "target_x": 1024.0,
                "target_y": float(pi_1024),
                "target_dx": -4.0,
                "target_dy": 7.0,
                "bg_color": "#EFF6FF",
                "border_color": "#93C5FD",
                "text_color": "#1D4ED8",
                "arrow_color": "#2563EB",
                "bold": True,
                "pad_x": 13,
                "pad_y": 8,
            }
        ],
        "legend": {
            "pos": "top_left",
            "items": [
                {"label": "Bach Bound 전체 정수 ⌊2(ln n)²⌋", "color": "#D97706", "width": 3.6, "style": "dash", "marker": "square"},
                {"label": "Bach Bound Prime Base π(2(ln n)²)", "color": "#7C3AED", "width": 3.1, "style": "dot", "marker": "triangle"},
                {"label": "LLS (2015) Prime Base π((ln n)²) [실측 64~1536b]", "color": "#2563EB", "width": 3.6, "style": "solid", "marker": "circle"},
                {"label": "LLS (2015) Prime Base π((ln n)²) [근사 2048~16384b]", "color": "#2563EB", "width": 3.2, "style": "dash", "marker": "hollow_circle"},
                {"label": "Miller–Rabin (k = 40 고정)", "color": "#059669", "width": 3.5, "style": "dashdot", "marker": "none"},
            ],
        },
    }

    return {"filename": "fig1_freshmen.png", "width": 2204, "height": 853, "panels": [panel_1a, panel_1b]}


def compute_breakeven_k(rows: List[Dict[str, str]], limit_n: int, dist: str, ref_k: int = 1_000_000) -> Tuple[float, float]:
    """Return (K*, total_ms_at_K*) from track1_sieve.csv rows at query_count_K == ref_k."""
    sub = [
        r for r in rows
        if int(r["limit_N"]) == limit_n and r["query_dist"] == dist and int(r["query_count_K"]) == ref_k
    ]
    sieve = next(r for r in sub if r["algorithm"] == "Sieve_Bulk")
    grh = next(r for r in sub if r["algorithm"] == "MillerGRH_LLS_Table")
    build_ms = float(sieve["build_ms"])
    s_per_k = float(sieve["query_median_ms"]) / float(ref_k)
    g_per_k = float(grh["query_median_ms"]) / float(ref_k)
    k_star = build_ms / (g_per_k - s_per_k)
    y_star = build_ms + s_per_k * k_star
    return k_star, y_star


def build_fig2(track1_rows: List[Dict[str, str]]) -> Dict[str, Any]:
    # Panel 2A: N = 10^8, primes query cumulative time vs K
    target_n = 100_000_000
    ks = [1000, 10000, 100000, 1000000]

    def series_for(alg: str) -> List[float]:
        lookup = {
            int(r["query_count_K"]): float(r["total_median_ms"])
            for r in track1_rows
            if int(r["limit_N"]) == target_n and r["query_dist"] == "primes" and r["algorithm"] == alg
        }
        return [lookup[k] for k in ks]

    k_star_primes, y_star_primes = compute_breakeven_k(track1_rows, target_n, "primes")
    k_star_label = math.ceil(k_star_primes)

    panel_2a = {
        "title": "2A. N = 10⁸ (Primes Query) 누적 시간 교차점",
        "box": {"x": 122, "y": 58, "w": 946, "h": 698},
        "x_log": True,
        "y_log": True,
        "x_min": 650.0,
        "x_max": 1.6e6,
        "y_min": 0.085,
        "y_max": 15000.0,
        "x_ticks": [{"value": 10.0 ** e, "pow10": e} for e in [3, 4, 5, 6]],
        "y_ticks": [{"value": 10.0 ** e, "pow10": e} for e in [0, 1, 2, 3, 4]],
        "x_label": "Query 횟수 K (Log Scale)",
        "y_label": "총 실행 시간 Total Time (ms, Log Scale)",
        "vlines": [
            {"x": k_star_primes, "color": "#475569", "width": 2.1, "style": "dot"}
        ],
        "series": [
            {"xs": [float(k) for k in ks], "ys": series_for("Sieve_Bulk"), "color": "#DC2626", "width": 3.8, "style": "solid", "marker": "circle", "marker_size": 6.4},
            {"xs": [float(k) for k in ks], "ys": series_for("MillerGRH_LLS_Table"), "color": "#2563EB", "width": 3.8, "style": "solid", "marker": "square", "marker_size": 6.4},
            {"xs": [float(k) for k in ks], "ys": series_for("MillerGRH_Bach_Table"), "color": "#D97706", "width": 3.6, "style": "dash", "marker": "triangle", "marker_size": 6.8},
            {"xs": [float(k) for k in ks], "ys": series_for("MR_Sinclair7"), "color": "#7C3AED", "width": 3.4, "style": "dashdot", "marker": "diamond", "marker_size": 6.6},
            {"xs": [float(k) for k in ks], "ys": series_for("MR_u32"), "color": "#059669", "width": 3.4, "style": "dot", "marker": "inv_triangle", "marker_size": 6.8},
        ],
        "callouts": [
            {
                "text": f"교차점 K* ≈ {k_star_label:,}\n(LLS vs. Sieve)",
                "box_x": 38000.0,
                "box_y": 2.45,
                "target_x": k_star_primes,
                "target_y": y_star_primes,
                "target_dx": 4.0,
                "target_dy": 4.0,
                "bg_color": "#F8FAFC",
                "border_color": "#94A3B8",
                "text_color": "#0F172A",
                "arrow_color": "#0F172A",
                "bold": True,
                "pad_x": 13,
                "pad_y": 8,
            }
        ],
        "legend": {
            "pos": "top_left",
            "items": [
                {"label": "Sieve of Eratosthenes (Build + Lookup)", "color": "#DC2626", "width": 3.6, "style": "solid", "marker": "circle"},
                {"label": "Miller–GRH (LLS Table)", "color": "#2563EB", "width": 3.6, "style": "solid", "marker": "square"},
                {"label": "Miller–GRH (Bach Table)", "color": "#D97706", "width": 3.5, "style": "dash", "marker": "triangle"},
                {"label": "Deterministic MR (7 bases)", "color": "#7C3AED", "width": 3.3, "style": "dashdot", "marker": "diamond"},
                {"label": "Deterministic MR (3 bases, 32-bit)", "color": "#059669", "width": 3.3, "style": "dot", "marker": "inv_triangle"},
            ],
        },
    }

    # Panel 2B: Break-even K*(N) by query distribution
    ns = [100_000, 1_000_000, 10_000_000, 100_000_000]
    k_uniform = [compute_breakeven_k(track1_rows, n, "uniform")[0] for n in ns]
    k_odd = [compute_breakeven_k(track1_rows, n, "odd")[0] for n in ns]
    k_primes = [compute_breakeven_k(track1_rows, n, "primes")[0] for n in ns]

    panel_2b = {
        "title": "2B. Query 분포에 따른 Sieve vs. Miller–GRH 손익분기점",
        "box": {"x": 1228, "y": 58, "w": 946, "h": 698},
        "x_log": True,
        "y_log": True,
        "x_min": 5.5e4,
        "x_max": 3.2e8,
        "y_min": 6.8,
        "y_max": 1.6e5,
        "x_ticks": [{"value": 10.0 ** e, "pow10": e} for e in [5, 6, 7, 8]],
        "y_ticks": [{"value": 10.0 ** e, "pow10": e} for e in [1, 2, 3, 4, 5]],
        "x_label": "탐색 상한 N (Log Scale)",
        "y_label": "손익분기 Query 수 K*(N) (Log Scale)",
        "series": [
            {"xs": [float(n) for n in ns], "ys": k_uniform, "color": "#059669", "width": 3.8, "style": "solid", "marker": "circle", "marker_size": 6.6},
            {"xs": [float(n) for n in ns], "ys": k_odd, "color": "#D97706", "width": 3.8, "style": "dash", "marker": "square", "marker_size": 6.6},
            {"xs": [float(n) for n in ns], "ys": k_primes, "color": "#2563EB", "width": 3.8, "style": "solid", "marker": "triangle", "marker_size": 7.0},
        ],
        "end_labels": [
            {"x": float(ns[-1]), "y": k_uniform[-1], "dx": 14, "dy": 0, "text": f"{math.ceil(k_uniform[-1]):,}", "color": "#059669", "halign": "left"},
            {"x": float(ns[-1]), "y": k_odd[-1], "dx": 14, "dy": 0, "text": f"{math.ceil(k_odd[-1]):,}", "color": "#D97706", "halign": "left"},
            {"x": float(ns[-1]), "y": k_primes[-1], "dx": 14, "dy": 0, "text": f"{math.ceil(k_primes[-1]):,}", "color": "#2563EB", "halign": "left"},
        ],
        "callouts": [
            {
                "text": "선 위쪽: Sieve 유리\n선 아래쪽: Miller–GRH 유리",
                "box_x": 1.0e8,
                "box_y": 21.0,
                "dx": 28,
                "dy": 0,
                "bg_color": "#F8FAFC",
                "border_color": "#CBD5E1",
                "text_color": "#1E293B",
                "arrow_color": "#1E293B",
                "bold": False,
                "pad_x": 14,
                "pad_y": 9,
            }
        ],
        "legend": {
            "pos": "top_left",
            "items": [
                {"label": "Uniform Random (짝수 포함)", "color": "#059669", "width": 3.6, "style": "solid", "marker": "circle"},
                {"label": "Odd Random (홀수만)", "color": "#D97706", "width": 3.6, "style": "dash", "marker": "square"},
                {"label": "Primes Only (최악의 경우)", "color": "#2563EB", "width": 3.6, "style": "solid", "marker": "triangle"},
            ],
        },
    }

    return {"filename": "fig2_freshmen.png", "width": 2204, "height": 853, "panels": [panel_2a, panel_2b]}


def build_fig4(track4_rows: List[Dict[str, str]]) -> Dict[str, Any]:
    ln2 = math.log(2.0)
    rows = sorted(track4_rows, key=lambda r: int(r["bits"]))

    # Panel 4A: Log-Log Plot + OLS Regression (128..1536b) + extrapolation (2048..16384b)
    meas_ln = [float(r["mean_ln_n"]) for r in rows]
    meas_grh = [float(r["grh_lls_median_ms"]) for r in rows]
    meas_mr = [float(r["mr40_median_ms"]) for r in rows]

    fit_rows = [r for r in rows if int(r["bits"]) >= 128]
    fit_x = [math.log(float(r["mean_ln_n"])) for r in fit_rows]
    fit_y = [math.log(float(r["grh_lls_median_ms"])) for r in fit_rows]
    alpha, intercept, r2 = ols_fit(fit_x, fit_y)

    # Power-law extrapolation of per-base cost from measured 1024->1536b slope
    r1024 = next(r for r in rows if int(r["bits"]) == 1024)
    r1536 = next(r for r in rows if int(r["bits"]) == 1536)
    p_last = math.log(float(r1536["mr40_us_per_base"]) / float(r1024["mr40_us_per_base"])) / math.log(
        float(r1536["mean_ln_n"]) / float(r1024["mean_ln_n"])
    )
    ext_bits = [2048, 3072, 4096, 8192, 16384]
    ext_ln = [meas_ln[-1]]
    ext_grh = [meas_grh[-1]]
    ext_mr = [meas_mr[-1]]
    for b in ext_bits:
        ln_n = b * ln2
        pi_b = pi_estimate(int(ln_n ** 2))
        us_per_base = float(r1536["mr40_us_per_base"]) * ((ln_n / float(r1536["mean_ln_n"])) ** p_last)
        ext_ln.append(ln_n)
        ext_mr.append(40.0 * us_per_base / 1000.0)
        ext_grh.append(pi_b * us_per_base / 1000.0)

    ols_ln = [float(fit_rows[0]["mean_ln_n"]), ext_ln[-1]]
    ols_y = [math.exp(alpha * math.log(x) + intercept) for x in ols_ln]

    panel_4a = {
        "title": "4A. Log-Log Plot과 OLS Regression 기울기 분석",
        "box": {"x": 122, "y": 58, "w": 946, "h": 714},
        "x_log": True,
        "y_log": True,
        "x_min": 32.0,
        "x_max": 16500.0,
        "y_min": 0.004,
        "y_max": 3.5e10,
        "x_ticks": [{"value": 10.0 ** e, "pow10": e} for e in [2, 3, 4]],
        "y_ticks": [{"value": 10.0 ** e, "pow10": e} for e in [-1, 1, 3, 5, 7, 9]],
        "x_label": "입력 크기 ln n (Log Scale)",
        "y_label": "Prime 1개 판별 시간 T(n) (ms, Log Scale)",
        "hlines": [
            {"y": 1000.0, "color": "#94A3B8", "width": 1.8, "style": "dashdot", "label": "1초 (1,000 ms)", "label_color": "#64748B", "label_x": 38.0},
            {"y": 3_600_000.0, "color": "#94A3B8", "width": 1.8, "style": "dashdot", "label": "1시간", "label_color": "#64748B", "label_x": 38.0},
        ],
        "series": [
            {"xs": meas_ln, "ys": meas_grh, "color": "#2563EB", "width": 3.8, "style": "solid", "marker": "circle", "marker_size": 6.4},
            {"xs": ext_ln, "ys": ext_grh, "color": "#2563EB", "width": 3.4, "style": "dash", "marker": "hollow_circle", "marker_indices": list(range(1, len(ext_ln))), "marker_size": 6.4},
            {"xs": ols_ln, "ys": ols_y, "color": "#DC2626", "width": 3.2, "style": "dot", "marker": "none"},
            {"xs": meas_ln, "ys": meas_mr, "color": "#059669", "width": 3.8, "style": "solid", "marker": "square", "marker_size": 6.1},
            {"xs": ext_ln, "ys": ext_mr, "color": "#059669", "width": 3.2, "style": "dash", "marker": "hollow_square", "marker_indices": list(range(1, len(ext_ln))), "marker_size": 6.1},
        ],
        "legend": {
            "pos": "top_left",
            "items": [
                {"label": "Miller–GRH LLS (실측 64~1536-bit)", "color": "#2563EB", "width": 3.6, "style": "solid", "marker": "circle"},
                {"label": "Miller–GRH LLS (추정 2048~16384-bit)", "color": "#2563EB", "width": 3.2, "style": "dash", "marker": "hollow_circle"},
                {"label": f"OLS Fit (128~1536b): 기울기 α = {alpha:.2f} (R² = {r2:.4f})", "color": "#DC2626", "width": 3.1, "style": "dot", "marker": "none"},
                {"label": "Miller–Rabin k = 40 (실측 64~1536-bit)", "color": "#059669", "width": 3.6, "style": "solid", "marker": "square"},
                {"label": "Miller–Rabin k = 40 (추정 2048~16384-bit)", "color": "#059669", "width": 3.2, "style": "dash", "marker": "hollow_square"},
            ],
        },
    }

    # Panel 4B: Dual-normalized verification (256-bit = 1.0)
    b256 = next(r for r in fit_rows if int(r["bits"]) == 256)
    base_ln4 = float(b256["grh_ns_div_ln4"])
    base_ln5 = float(b256["grh_ns_div_ln5_over_lnln"])

    bits_4b = [float(r["bits"]) for r in fit_rows]
    norm_ln4 = [float(r["grh_ns_div_ln4"]) / base_ln4 for r in fit_rows]
    norm_ln5 = [float(r["grh_ns_div_ln5_over_lnln"]) / base_ln5 for r in fit_rows]

    ratio_1536 = norm_ln4[-1]  # 2.09674 -> 2.10배
    ratio_1536_ln5 = norm_ln5[-1]  # 0.46968

    panel_4b = {
        "title": "4B. 이중 정규화 검증: O((ln n)⁴)는 정말 도달했는가?",
        "box": {"x": 1228, "y": 58, "w": 946, "h": 714},
        "x_log": False,
        "y_log": False,
        "x_min": 80.0,
        "x_max": 1620.0,
        "y_min": 0.36,
        "y_max": 2.46,
        "x_ticks": [{"value": float(v), "label": str(v)} for v in [200, 400, 600, 800, 1000, 1200, 1400, 1600]],
        "y_ticks": [{"value": v, "label": f"{v:.2f}"} for v in [0.50, 0.75, 1.00, 1.25, 1.50, 1.75, 2.00, 2.25]],
        "x_label": "입력 정수 크기: Bit-Length b",
        "y_label": "정규화 비율 (256-bit = 1.0 기준)",
        "hlines": [
            {"y": 1.0, "color": "#64748B", "width": 2.0, "style": "dash", "label": ""}
        ],
        "series": [
            {"xs": bits_4b, "ys": norm_ln4, "color": "#DC2626", "width": 4.0, "style": "solid", "marker": "circle", "marker_size": 6.6},
            {"xs": bits_4b, "ys": norm_ln5, "color": "#2563EB", "width": 4.0, "style": "solid", "marker": "square", "marker_size": 6.4},
        ],
        "callouts": [
            {
                "text": f"256b 대비 {ratio_1536:.2f}배 상승!\n(아직 FFT 구간 미진입)",
                "box_x": 1000.0,
                "box_y": 2.03,
                "target_x": 1536.0,
                "target_y": ratio_1536,
                "target_dx": -9.0,
                "target_dy": 0.0,
                "bg_color": "#FEF2F2",
                "border_color": "#FCA5A5",
                "text_color": "#DC2626",
                "arrow_color": "#DC2626",
                "bold": True,
                "pad_x": 13,
                "pad_y": 8,
            },
            {
                # Moved upward/right into open region below y=1.00 line so b=1024 square marker is unobstructed.
                "text": "꾸준히 하락\n(Karatsuba/Toom 효과)",
                "box_x": 1085.0,
                "box_y": 0.80,
                "target_x": 1536.0,
                "target_y": ratio_1536_ln5,
                "target_dx": -9.0,
                "target_dy": -6.0,
                "bg_color": "#EFF6FF",
                "border_color": "#93C5FD",
                "text_color": "#1D4ED8",
                "arrow_color": "#2563EB",
                "bold": True,
                "pad_x": 13,
                "pad_y": 8,
            },
        ],
        "legend": {
            "pos": "top_left",
            "items": [
                {"label": "T(n)/(ln n)⁴ [상승 ⇒ 아직 O((ln n)⁴) 미도달]", "color": "#DC2626", "width": 3.8, "style": "solid", "marker": "circle"},
                {"label": "T(n)/((ln n)⁵/ln ln n) [하락 ⇒ Schoolbook보다 빠름]", "color": "#2563EB", "width": 3.8, "style": "solid", "marker": "square"},
            ],
        },
    }

    return {"filename": "fig4_freshmen.png", "width": 2204, "height": 871, "panels": [panel_4a, panel_4b]}


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate fig1/fig2/fig4 freshmen PNG figures from benchmark CSVs.")
    repo_root = Path(__file__).resolve().parent.parent
    parser.add_argument("--results-dir", type=Path, default=repo_root / "results")
    parser.add_argument("--out-dir", type=Path, default=repo_root / "docs" / "figures")
    args = parser.parse_args()

    track1_rows = load_csv(args.results_dir / "track1_sieve.csv")
    track4_rows = load_csv(args.results_dir / "track4_scaling.csv")

    figures = [
        build_fig1(track4_rows),
        build_fig2(track1_rows),
        build_fig4(track4_rows),
    ]

    args.out_dir.mkdir(parents=True, exist_ok=True)
    spec = {"figures": figures}

    with tempfile.TemporaryDirectory(prefix="freshmen_figs_124_") as tmp:
        tmp_path = Path(tmp)
        spec_path = tmp_path / "spec.json"
        ps_path = tmp_path / "render.ps1"
        spec_path.write_text(json.dumps(spec, ensure_ascii=False), encoding="utf-8")
        ps_path.write_text(PS_RENDERER, encoding="utf-8-sig")

        proc = subprocess.run(
            [
                "powershell.exe",
                "-NoProfile",
                "-ExecutionPolicy",
                "Bypass",
                "-File",
                str(ps_path),
                "-SpecPath",
                str(spec_path),
                "-OutDir",
                str(args.out_dir),
            ],
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0:
            sys.stderr.write(proc.stdout)
            sys.stderr.write(proc.stderr)
            return proc.returncode

    for fig in figures:
        print(f"Generated {args.out_dir / fig['filename']} ({fig['width']}x{fig['height']})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
