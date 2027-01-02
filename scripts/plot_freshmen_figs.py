#!/usr/bin/env python3
"""
Reproducible PNG generator for the Korean freshmen guide figures (`fig3_freshmen.png`
and `fig5_freshmen.png`), driven directly from `results/track3_bigint.csv` and
`results/track5_deterministic.csv` with zero third-party Python dependencies.

On Windows, rendering is performed via built-in .NET `System.Drawing` (`Malgun Gothic`).
Note: `fig1_freshmen.png`, `fig2_freshmen.png`, and `fig4_freshmen.png` are split out
into `scripts/plot_freshmen_figs_124.py` for reproducible generation from the datasets.
"""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any, Dict, List

PS_RENDERER = r"""
param(
    [Parameter(Mandatory = $true)][string]$SpecPath,
    [Parameter(Mandatory = $true)][string]$OutDir
)

Add-Type -AssemblyName System.Drawing
$ErrorActionPreference = "Stop"

$specJson = [System.IO.File]::ReadAllText($SpecPath, [System.Text.Encoding]::UTF8)
$spec = $specJson | ConvertFrom-Json

function New-RoundedRectPath([float]$x, [float]$y, [float]$w, [float]$h, [float]$r) {
    $path = New-Object System.Drawing.Drawing2D.GraphicsPath
    $d = $r * 2
    $path.AddArc($x, $y, $d, $d, 180, 90)
    $path.AddArc($x + $w - $d, $y, $d, $d, 270, 90)
    $path.AddArc($x + $w - $d, $y + $h - $d, $d, $d, 0, 90)
    $path.AddArc($x, $y + $h - $d, $d, $d, 90, 90)
    $path.CloseFigure()
    return $path
}

function Draw-TextAligned($g, [string]$text, $font, $brush, [float]$x, [float]$y, [string]$halign = "center", [string]$valign = "center") {
    $sf = New-Object System.Drawing.StringFormat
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

function Draw-Marker($g, [float]$px, [float]$py, [string]$shape, $fillBrush, $whitePen) {
    if ($shape -eq "circle") {
        $g.FillEllipse($fillBrush, $px - 7, $py - 7, 14, 14)
        $g.DrawEllipse($whitePen, $px - 7, $py - 7, 14, 14)
    } elseif ($shape -eq "square") {
        $g.FillRectangle($fillBrush, $px - 6.5, $py - 6.5, 13, 13)
        $g.DrawRectangle($whitePen, $px - 6.5, $py - 6.5, 13, 13)
    } elseif ($shape -eq "diamond") {
        $pts = [System.Drawing.PointF[]]@(
            (New-Object System.Drawing.PointF($px, ($py - 9))),
            (New-Object System.Drawing.PointF(($px + 9), $py)),
            (New-Object System.Drawing.PointF($px, ($py + 9))),
            (New-Object System.Drawing.PointF(($px - 9), $py))
        )
        $g.FillPolygon($fillBrush, $pts)
        $g.DrawPolygon($whitePen, $pts)
    } elseif ($shape -eq "triangle") {
        $pts = [System.Drawing.PointF[]]@(
            (New-Object System.Drawing.PointF($px, ($py - 9))),
            (New-Object System.Drawing.PointF(($px + 8.5), ($py + 7.5))),
            (New-Object System.Drawing.PointF(($px - 8.5), ($py + 7.5)))
        )
        $g.FillPolygon($fillBrush, $pts)
        $g.DrawPolygon($whitePen, $pts)
    }
}

function Draw-Badge($g, [float]$cx, [float]$cy, [string]$text, $font, $textBrush, $bgColor, $borderColor) {
    $sz = $g.MeasureString($text, $font)
    $w = [float]($sz.Width + 20)
    $h = [float]($sz.Height + 10)
    $path = New-RoundedRectPath ($cx - $w / 2) ($cy - $h / 2) $w $h 7
    $bg = New-Object System.Drawing.SolidBrush($bgColor)
    $pen = New-Object System.Drawing.Pen($borderColor, 1.8)
    $g.FillPath($bg, $path)
    $g.DrawPath($pen, $path)
    $path.Dispose(); $bg.Dispose(); $pen.Dispose()
    Draw-TextAligned $g $text $font $textBrush $cx $cy "center" "center"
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

# Okabe-Ito colorblind-safe palette (high contrast between green #009E73, blue #2563EB, and orange #E69F00)
$cBg       = [System.Drawing.Color]::White
$cDark     = [System.Drawing.Color]::FromArgb(15, 23, 42)
$cSlate    = [System.Drawing.Color]::FromArgb(51, 65, 85)
$cMuted    = [System.Drawing.Color]::FromArgb(100, 116, 139)
$cBorder   = [System.Drawing.Color]::FromArgb(186, 198, 214)
$cGrid     = [System.Drawing.Color]::FromArgb(222, 229, 238)
$cGreen    = [System.Drawing.Color]::FromArgb(0, 158, 115)     # #009E73 (MR k=40 / Sinclair7)
$cBlue     = [System.Drawing.Color]::FromArgb(37, 99, 235)     # #2563EB (Miller-GRH LLS)
$cAmberBar = [System.Drawing.Color]::FromArgb(230, 159, 0)     # #E69F00 (Miller-GRH LLS + PreFilter)
$cAmberTxt = [System.Drawing.Color]::FromArgb(180, 83, 9)      # #B45309 (high-contrast text on white)
$cPurple   = [System.Drawing.Color]::FromArgb(139, 53, 214)    # #8B35D6 (APR-CL)
$cRed      = [System.Drawing.Color]::FromArgb(220, 38, 38)     # #DC2626 (AKS / warnings)
$cOrange   = [System.Drawing.Color]::FromArgb(217, 119, 6)     # #D97706 (Trial Division)
$cDarkBlue = [System.Drawing.Color]::FromArgb(29, 78, 216)

$fTitle    = New-Object System.Drawing.Font("Malgun Gothic", 20, [System.Drawing.FontStyle]::Bold)
$fSub      = New-Object System.Drawing.Font("Malgun Gothic", 16.5, [System.Drawing.FontStyle]::Bold)
$fAxis     = New-Object System.Drawing.Font("Malgun Gothic", 14.5, [System.Drawing.FontStyle]::Bold)
$fTick     = New-Object System.Drawing.Font("Malgun Gothic", 12, [System.Drawing.FontStyle]::Regular)
$fCat      = New-Object System.Drawing.Font("Malgun Gothic", 12.5, [System.Drawing.FontStyle]::Regular)
$fLeg      = New-Object System.Drawing.Font("Malgun Gothic", 11.5, [System.Drawing.FontStyle]::Regular)
$fNote     = New-Object System.Drawing.Font("Malgun Gothic", 11, [System.Drawing.FontStyle]::Bold)
$fNoteSm   = New-Object System.Drawing.Font("Malgun Gothic", 9.8, [System.Drawing.FontStyle]::Bold)

$bDark     = New-Object System.Drawing.SolidBrush($cDark)
$bSlate    = New-Object System.Drawing.SolidBrush($cSlate)
$bMuted    = New-Object System.Drawing.SolidBrush($cMuted)
$bWhiteBox = New-Object System.Drawing.SolidBrush([System.Drawing.Color]::FromArgb(245, 255, 255, 255))
$bGreen    = New-Object System.Drawing.SolidBrush($cGreen)
$bBlue     = New-Object System.Drawing.SolidBrush($cBlue)
$bAmberBar = New-Object System.Drawing.SolidBrush($cAmberBar)
$bAmberTxt = New-Object System.Drawing.SolidBrush($cAmberTxt)
$bPurple   = New-Object System.Drawing.SolidBrush($cPurple)
$bRed      = New-Object System.Drawing.SolidBrush($cRed)
$bDarkBlue = New-Object System.Drawing.SolidBrush($cDarkBlue)
$bOrange   = New-Object System.Drawing.SolidBrush($cOrange)

$pBorder   = New-Object System.Drawing.Pen($cBorder, 1.8)
$pGrid     = New-Object System.Drawing.Pen($cGrid, 1.3)
$pGrid.DashPattern = [float[]]@(4, 3)
$pWhite    = New-Object System.Drawing.Pen([System.Drawing.Color]::White, 2.0)

# ============================================================================
# FIGURE 3: 1024-bit Track 3 comparison (incl. high-contrast PreFilter bar)
# ============================================================================
$W3 = 2204; $H3 = 871
$bmp3 = New-Object System.Drawing.Bitmap($W3, $H3)
$g3 = [System.Drawing.Graphics]::FromImage($bmp3)
$g3.SmoothingMode = [System.Drawing.Drawing2D.SmoothingMode]::AntiAlias
$g3.TextRenderingHint = [System.Drawing.Text.TextRenderingHint]::AntiAliasGridFit
$g3.Clear($cBg)

$pxA = 148; $pyA = 78; $pwA = 928; $phA = 678
Draw-TextAligned $g3 $spec.fig3.titleA $fSub $bDark ($pxA + $pwA / 2) 38
Draw-RotatedYLabel $g3 $spec.fig3.ylabelA $fAxis $bDark 42 ($pyA + $phA / 2)

$yMinA = -1.7; $yMaxA = 5.0
function sy3A([double]$v) { return [float]($pyA + $phA - ([Math]::Log10($v) - $yMinA) / ($yMaxA - $yMinA) * $phA) }

$g3.DrawRectangle($pBorder, $pxA, $pyA, $pwA, $phA)
for ($e = -1; $e -le 5; $e++) {
    $yy = sy3A ([Math]::Pow(10, $e))
    $g3.DrawLine($pGrid, $pxA, $yy, $pxA + $pwA, $yy)
    Draw-TextAligned $g3 (Format-Pow10 $e) $fTick $bSlate ($pxA - 12) $yy "right" "center"
}

$gw3 = $pwA / 5.0
$bw3 = 44.0
for ($i = 0; $i -lt 5; $i++) {
    $c = $spec.fig3.cats[$i]
    $cx = [float]($pxA + ($i + 0.5) * $gw3)
    $x0 = [float]($cx - 1.5 * $bw3)
    $x1 = [float]($cx - 0.5 * $bw3)
    $x2 = [float]($cx + 0.5 * $bw3)

    $y0 = sy3A ([double]$c.mr_ms)
    $y1 = sy3A ([double]$c.grh_ms)
    $y2 = sy3A ([double]$c.pf_ms)
    $g3.FillRectangle($bGreen,    $x0, $y0, $bw3 - 2, ($pyA + $phA) - $y0)
    $g3.FillRectangle($bBlue,     $x1, $y1, $bw3 - 2, ($pyA + $phA) - $y1)
    $g3.FillRectangle($bAmberBar, $x2, $y2, $bw3 - 2, ($pyA + $phA) - $y2)

    $topY = [Math]::Min($y0, [Math]::Min($y1, $y2))
    $noteBrush = if ($c.note_red) { $bRed } else { $bDarkBlue }
    Draw-TextAligned $g3 $c.note $fNote $noteBrush $cx ($topY - 22)
    if ($c.note2) {
        $ny = if ($c.note2_below) { $y2 - 20 } else { $topY - 46 }
        $nx = if ($c.note2_below) { $x2 + $bw3 / 2 } else { $cx }
        $nb = if ($c.note2_amber) { $bAmberTxt } else { $bRed }
        Draw-TextAligned $g3 $c.note2 $fNoteSm $nb $nx $ny
    }
    Draw-TextAligned $g3 $c.l1 $fCat $bDark $cx ($pyA + $phA + 28)
    Draw-TextAligned $g3 $c.l2 $fCat $bMuted $cx ($pyA + $phA + 54)
}

$lxA = $pxA + $pwA - 388; $lyA = $pyA + 16; $lwA = 372; $lhA = 104
$lpA = New-RoundedRectPath $lxA $lyA $lwA $lhA 6
$g3.FillPath($bWhiteBox, $lpA); $g3.DrawPath($pBorder, $lpA); $lpA.Dispose()
$g3.FillRectangle($bGreen, $lxA + 16, $lyA + 16, 26, 14)
Draw-TextAligned $g3 $spec.fig3.leg_mr $fLeg $bDark ($lxA + 50) ($lyA + 23) "left" "center"
$g3.FillRectangle($bBlue, $lxA + 16, $lyA + 45, 26, 14)
Draw-TextAligned $g3 $spec.fig3.leg_grh $fLeg $bDark ($lxA + 50) ($lyA + 52) "left" "center"
$g3.FillRectangle($bAmberBar, $lxA + 16, $lyA + 74, 26, 14)
Draw-TextAligned $g3 $spec.fig3.leg_pf $fLeg $bDark ($lxA + 50) ($lyA + 81) "left" "center"

# Panel 3B
$pxB = 1236; $pyB = 78; $pwB = 928; $phB = 678
Draw-TextAligned $g3 $spec.fig3.titleB $fSub $bDark ($pxB + $pwB / 2) 38
Draw-RotatedYLabel $g3 $spec.fig3.ylabelB $fAxis $bDark 1126 ($pyB + $phB / 2)

$yMinB = [Math]::Log10(0.5); $yMaxB = [Math]::Log10(200000)
function sy3B([double]$v) { return [float]($pyB + $phB - ([Math]::Log10($v) - $yMinB) / ($yMaxB - $yMinB) * $phB) }

$g3.DrawRectangle($pBorder, $pxB, $pyB, $pwB, $phB)
for ($e = 0; $e -le 5; $e++) {
    $yy = sy3B ([Math]::Pow(10, $e))
    $g3.DrawLine($pGrid, $pxB, $yy, $pxB + $pwB, $yy)
    Draw-TextAligned $g3 (Format-Pow10 $e) $fTick $bSlate ($pxB - 12) $yy "right" "center"
}

$gwB = $pwB / 5.0
$bwB = 64.0
for ($i = 0; $i -lt 5; $i++) {
    $c = $spec.fig3.cats[$i]
    $cx = [float]($pxB + ($i + 0.5) * $gwB)
    $x0 = [float]($cx - $bwB)
    $x1 = [float]$cx
    $y0 = sy3B ([double]$c.mr_bases)
    $y1 = sy3B ([double]$c.grh_bases)
    $g3.FillRectangle($bGreen, $x0, $y0, $bwB - 2, ($pyB + $phB) - $y0)
    $g3.FillRectangle($bBlue,  $x1, $y1, $bwB - 2, ($pyB + $phB) - $y1)
    Draw-TextAligned $g3 $c.mr_bases_lbl $fNoteSm $bGreen ($x0 + $bwB / 2) ($y0 - 20)
    Draw-TextAligned $g3 $c.bases_lbl $fNote $bDarkBlue ($x1 + $bwB / 2) ($y1 - 20)
    Draw-TextAligned $g3 $c.l1 $fCat $bDark $cx ($pyB + $phB + 28)
    Draw-TextAligned $g3 $c.l2 $fCat $bMuted $cx ($pyB + $phB + 54)
}

$lxB = $pxB + $pwB - 432; $lyB = $pyB + 16; $lwB = 416; $lhB = 76
$lpB = New-RoundedRectPath $lxB $lyB $lwB $lhB 6
$g3.FillPath($bWhiteBox, $lpB); $g3.DrawPath($pBorder, $lpB); $lpB.Dispose()
$g3.FillRectangle($bGreen, $lxB + 16, $lyB + 16, 26, 14)
Draw-TextAligned $g3 $spec.fig3.leg_mr_b $fLeg $bDark ($lxB + 50) ($lyB + 23) "left" "center"
$g3.FillRectangle($bBlue, $lxB + 16, $lyB + 45, 26, 14)
Draw-TextAligned $g3 $spec.fig3.leg_grh_b $fLeg $bDark ($lxB + 50) ($lyB + 52) "left" "center"

$out3 = Join-Path $OutDir "fig3_freshmen.png"
$bmp3.Save($out3, [System.Drawing.Imaging.ImageFormat]::Png)
$g3.Dispose(); $bmp3.Dispose()
Write-Output "Saved $out3"

# ============================================================================
# FIGURE 5: Track 5 Deterministic comparison (24..1024-bit, incl. APR-CL)
# ============================================================================
$W5 = 2340; $H5 = 972
$bmp5 = New-Object System.Drawing.Bitmap($W5, $H5)
$g5 = [System.Drawing.Graphics]::FromImage($bmp5)
$g5.SmoothingMode = [System.Drawing.Drawing2D.SmoothingMode]::AntiAlias
$g5.TextRenderingHint = [System.Drawing.Text.TextRenderingHint]::AntiAliasGridFit
$g5.Clear($cBg)

Draw-TextAligned $g5 $spec.fig5.main_title $fTitle $bDark ($W5 / 2) 40

$lbMin = [Math]::Log(24.0, 2.0); $lbMax = [Math]::Log(1024.0, 2.0)

# Panel 5A (left): Wall-clock latency 24..1024b
$ax = 148; $ay = 144; $aw = 980; $ah = 720
Draw-TextAligned $g5 $spec.fig5.titleA $fSub $bDark ($ax + $aw / 2) 104
Draw-RotatedYLabel $g5 $spec.fig5.ylabelA $fAxis $bDark 42 ($ay + $ah / 2)

$y5MinA = -4.0; $y5MaxA = 10.6
function sx5A([double]$b) { return [float]($ax + 34 + ([Math]::Log($b, 2.0) - $lbMin) / ($lbMax - $lbMin) * ($aw - 68)) }
function sy5A([double]$ms) { return [float]($ay + $ah - ([Math]::Log10($ms) - $y5MinA) / ($y5MaxA - $y5MinA) * $ah) }

$g5.DrawRectangle($pBorder, $ax, $ay, $aw, $ah)
for ($e = -4; $e -le 10; $e += 2) {
    $yy = sy5A ([Math]::Pow(10, $e))
    $g5.DrawLine($pGrid, $ax, $yy, $ax + $aw, $yy)
    Draw-TextAligned $g5 (Format-Pow10 $e) $fTick $bSlate ($ax - 12) $yy "right" "center"
}

$pTime = New-Object System.Drawing.Pen([System.Drawing.Color]::FromArgb(148, 163, 184), 1.4)
$pTime.DashPattern = [float[]]@(6, 4)
foreach ($tg in $spec.fig5.time_guides) {
    $yy = sy5A ([double]$tg.ms)
    $g5.DrawLine($pTime, $ax, $yy, $ax + $aw, $yy)
    $tOff = if ([double]$tg.ms -eq 1000.0) { 14 } else { -14 }
    Draw-TextAligned $g5 $tg.label $fNoteSm $bMuted ($ax + 12) ($yy + $tOff) "left" "center"
}

$pV64 = New-Object System.Drawing.Pen($cGreen, 1.5)
$pV64.DashPattern = [float[]]@(3, 4)
$x64A = sx5A 64.0
$g5.DrawLine($pV64, $x64A, $ay, $x64A, $ay + $ah)

foreach ($tb in @(24, 32, 48, 64, 96, 128, 256, 512, 1024)) {
    $tx = sx5A ([double]$tb)
    $g5.DrawLine($pGrid, $tx, $ay, $tx, $ay + $ah)
    Draw-TextAligned $g5 ([string]$tb) $fTick $bSlate $tx ($ay + $ah + 22)
}
Draw-TextAligned $g5 $spec.fig5.xlabel $fAxis $bDark ($ax + $aw / 2) ($ay + $ah + 58)

$seriesColors = @{
    "AKS"                 = $cRed
    "Trial_Division"      = $cOrange
    "MillerGRH_LLS_Table" = $cBlue
    "APR_CL"              = $cPurple
    "MR_Sinclair7"        = $cGreen
}
$seriesShapes = @{
    "AKS"                 = "diamond"
    "Trial_Division"      = "triangle"
    "MillerGRH_LLS_Table" = "circle"
    "APR_CL"              = "square"
    "MR_Sinclair7"        = "diamond"
}

foreach ($s in $spec.fig5.series) {
    $col = $seriesColors[$s.name]
    $shp = $seriesShapes[$s.name]
    $pSolid = New-Object System.Drawing.Pen($col, 3.6)
    $pDash = New-Object System.Drawing.Pen($col, 3.4)
    $pDash.DashPattern = [float[]]@(6, 4)
    $brush = New-Object System.Drawing.SolidBrush($col)
    for ($i = 0; $i -lt $s.points.Count - 1; $i++) {
        $p0 = $s.points[$i]; $p1 = $s.points[$i + 1]
        $pen = if ($p1.proj) { $pDash } else { $pSolid }
        $g5.DrawLine($pen, (sx5A ([double]$p0.b)), (sy5A ([double]$p0.ms)), (sx5A ([double]$p1.b)), (sy5A ([double]$p1.ms)))
    }
    foreach ($pt in $s.points) {
        Draw-Marker $g5 (sx5A ([double]$pt.b)) (sy5A ([double]$pt.ms)) $shp $brush $pWhite
    }
    $pSolid.Dispose(); $pDash.Dispose(); $brush.Dispose()
}

$cAksX = sx5A 128.0; $cAksY = sy5A ([double]$spec.fig5.aks128_ms)
$pArrRed = New-Object System.Drawing.Pen($cRed, 2.2)
$pArrRed.CustomEndCap = New-Object System.Drawing.Drawing2D.AdjustableArrowCap(5, 5)
$g5.DrawLine($pArrRed, ($cAksX + 120), ($cAksY - 4), ($cAksX + 14), $cAksY)
Draw-Badge $g5 ($cAksX + 275) ($cAksY - 4) $spec.fig5.badge_aks $fNote $bRed ([System.Drawing.Color]::FromArgb(254, 242, 242)) $cRed

$cCrX = sx5A ([double]$spec.fig5.cross_b); $cCrY = sy5A ([double]$spec.fig5.cross_ms)
$pArrP = New-Object System.Drawing.Pen($cPurple, 2.2)
$pArrP.CustomEndCap = New-Object System.Drawing.Drawing2D.AdjustableArrowCap(5, 5)
$g5.DrawLine($pArrP, ($cCrX + 48), ($cCrY + 46), ($cCrX + 5), ($cCrY + 9))
Draw-Badge $g5 ($cCrX + 165) ($cCrY + 62) $spec.fig5.badge_cross $fNote $bPurple ([System.Drawing.Color]::FromArgb(250, 245, 255)) $cPurple

$cG1024X = sx5A 1024.0; $cG1024Y = sy5A ([double]$spec.fig5.grh1024_ms)
$cA1024Y = sy5A ([double]$spec.fig5.apr1024_ms)
Draw-TextAligned $g5 $spec.fig5.lbl_grh1024 $fNoteSm $bDarkBlue ($cG1024X - 10) ($cG1024Y - 22) "right" "center"
Draw-TextAligned $g5 $spec.fig5.lbl_apr1024 $fNoteSm $bPurple ($cG1024X - 8) ($cA1024Y + 62) "right" "center"
$pLeadP = New-Object System.Drawing.Pen($cPurple, 1.5); $pLeadP.DashPattern = [float[]]@(2, 2)
$g5.DrawLine($pLeadP, $cG1024X, ($cA1024Y + 9), ($cG1024X - 26), ($cA1024Y + 50))
Draw-TextAligned $g5 $spec.fig5.lbl_mr64 $fNoteSm $bGreen ($x64A + 12) (sy5A ([double]$spec.fig5.mr64_ms)) "left" "center"

$laX = $ax + $aw - 348; $laY = $ay + 96; $laW = 332; $lhA5 = 176
$lp5A = New-RoundedRectPath $laX $laY $laW $lhA5 7
$g5.FillPath($bWhiteBox, $lp5A); $g5.DrawPath($pBorder, $lp5A); $lp5A.Dispose()
$legIdx = 0
foreach ($item in $spec.fig5.legA) {
    $ly = $laY + 22 + $legIdx * 27
    $col = $seriesColors[$item.key]
    if (-not $col) { $col = $cSlate }
    $pL = New-Object System.Drawing.Pen($col, 3.0)
    if ($item.dash) { $pL.DashPattern = [float[]]@(5, 3) }
    $g5.DrawLine($pL, ($laX + 16), $ly, ($laX + 52), $ly)
    $pL.Dispose()
    if ($item.shape -ne "none") {
        $brL = New-Object System.Drawing.SolidBrush($col)
        Draw-Marker $g5 ($laX + 34) $ly $item.shape $brL $pWhite
        $brL.Dispose()
    }
    Draw-TextAligned $g5 $item.label $fLeg $bDark ($laX + 62) $ly "left" "center"
    $legIdx++
}

# Panel 5B (right): Ratio vs Miller-GRH (24..1024b)
$bx = 1288; $by = 144; $bw = 996; $bh = 720
Draw-TextAligned $g5 $spec.fig5.titleB $fSub $bDark ($bx + $bw / 2) 104
Draw-RotatedYLabel $g5 $spec.fig5.ylabelB $fAxis $bDark 1184 ($by + $bh / 2)

$y5MinB = -2.4; $y5MaxB = 10.6
function sx5B([double]$b) { return [float]($bx + 34 + ([Math]::Log($b, 2.0) - $lbMin) / ($lbMax - $lbMin) * ($bw - 68)) }
function sy5B([double]$ratio) { return [float]($by + $bh - ([Math]::Log10($ratio) - $y5MinB) / ($y5MaxB - $y5MinB) * $bh) }

$g5.DrawRectangle($pBorder, $bx, $by, $bw, $bh)
for ($e = -2; $e -le 10; $e += 2) {
    $yy = sy5B ([Math]::Pow(10, $e))
    $pG = if ($e -eq 0) { New-Object System.Drawing.Pen($cDarkBlue, 2.0) } else { $pGrid }
    if ($e -eq 0) { $pG.DashPattern = [float[]]@(5, 4) }
    $g5.DrawLine($pG, $bx, $yy, $bx + $bw, $yy)
    if ($e -eq 0) { $pG.Dispose() }
    Draw-TextAligned $g5 ("$(Format-Pow10 $e)" + [char]0x00D7) $fTick $bSlate ($bx - 12) $yy "right" "center"
}

$x64B = sx5B 64.0
$g5.DrawLine($pV64, $x64B, $by, $x64B, $by + $bh)
foreach ($tb in @(24, 32, 48, 64, 96, 128, 256, 512, 1024)) {
    $tx = sx5B ([double]$tb)
    $g5.DrawLine($pGrid, $tx, $by, $tx, $by + $bh)
    Draw-TextAligned $g5 ([string]$tb) $fTick $bSlate $tx ($by + $bh + 22)
}
Draw-TextAligned $g5 $spec.fig5.xlabel $fAxis $bDark ($bx + $bw / 2) ($by + $bh + 58)

foreach ($s in $spec.fig5.series) {
    if ($s.name -eq "MillerGRH_LLS_Table") { continue }
    $col = $seriesColors[$s.name]
    $shp = $seriesShapes[$s.name]
    $pSolid = New-Object System.Drawing.Pen($col, 3.6)
    $pDash = New-Object System.Drawing.Pen($col, 3.4)
    $pDash.DashPattern = [float[]]@(6, 4)
    $brush = New-Object System.Drawing.SolidBrush($col)
    for ($i = 0; $i -lt $s.points.Count - 1; $i++) {
        $p0 = $s.points[$i]; $p1 = $s.points[$i + 1]
        $pen = if ($p1.proj) { $pDash } else { $pSolid }
        $g5.DrawLine($pen, (sx5B ([double]$p0.b)), (sy5B ([double]$p0.ratio)), (sx5B ([double]$p1.b)), (sy5B ([double]$p1.ratio)))
    }
    foreach ($pt in $s.points) {
        Draw-Marker $g5 (sx5B ([double]$pt.b)) (sy5B ([double]$pt.ratio)) $shp $brush $pWhite
    }
    $pSolid.Dispose(); $pDash.Dispose(); $brush.Dispose()
}

$aksR128 = [double]$spec.fig5.aks128_ratio
Draw-TextAligned $g5 $spec.fig5.lbl_aks128_r $fNote $bRed (sx5B 128.0 + 20) (sy5B $aksR128) "left" "center"
Draw-TextAligned $g5 $spec.fig5.lbl_td64_r $fNoteSm $bOrange ($x64B + 12) (sy5B ([double]$spec.fig5.td64_ratio)) "left" "center"
Draw-TextAligned $g5 $spec.fig5.lbl_mr64_r $fNoteSm $bGreen ($x64B + 12) (sy5B ([double]$spec.fig5.mr64_ratio)) "left" "center"
Draw-Badge $g5 (sx5B 620.0) (sy5B 0.03) $spec.fig5.badge_apr1024 $fNote $bPurple ([System.Drawing.Color]::FromArgb(250, 245, 255)) $cPurple
$bAprSz = $g5.MeasureString($spec.fig5.badge_apr1024, $fNote)
$bAprRight = (sx5B 620.0) + ($bAprSz.Width / 2.0) + 14.0
$g5.DrawLine($pArrP, $bAprRight, (sy5B 0.03), (sx5B 1024.0 - 10), (sy5B ([double]$spec.fig5.apr1024_ratio) + 8))

$lbX = $bx + $bw - 344; $lbY = $by + 160; $lbW = 328; $lbH = 160
$lp5B = New-RoundedRectPath $lbX $lbY $lbW $lbH 7
$g5.FillPath($bWhiteBox, $lp5B); $g5.DrawPath($pBorder, $lp5B); $lp5B.Dispose()
$legIdx = 0
foreach ($item in $spec.fig5.legB) {
    $ly = $lbY + 24 + $legIdx * 29
    $col = $seriesColors[$item.key]
    if (-not $col) { $col = $cDarkBlue }
    $pL = New-Object System.Drawing.Pen($col, 3.0)
    if ($item.dash) { $pL.DashPattern = [float[]]@(5, 3) }
    $g5.DrawLine($pL, ($lbX + 16), $ly, ($lbX + 52), $ly)
    $pL.Dispose()
    if ($item.shape -ne "none") {
        $brL = New-Object System.Drawing.SolidBrush($col)
        Draw-Marker $g5 ($lbX + 34) $ly $item.shape $brL $pWhite
        $brL.Dispose()
    }
    Draw-TextAligned $g5 $item.label $fLeg $bDark ($lbX + 62) $ly "left" "center"
    $legIdx++
}

$pTime.Dispose(); $pV64.Dispose(); $pArrRed.Dispose(); $pArrP.Dispose(); $pLeadP.Dispose()
Draw-TextAligned $g5 $spec.fig5.footer $fTick $bMuted ($W5 / 2) ($H5 - 24)

$out5 = Join-Path $OutDir "fig5_freshmen.png"
$bmp5.Save($out5, [System.Drawing.Imaging.ImageFormat]::Png)
$g5.Dispose(); $bmp5.Dispose()
Write-Output "Saved $out5"
"""


def build_spec(results_dir: Path) -> Dict[str, Any]:
    import math

    with (results_dir / "track3_bigint.csv").open(encoding="utf-8", newline="") as f:
        t3 = {
            (r["category"], r["algorithm"]): r
            for r in csv.DictReader(f)
            if int(r["bits"]) == 1024
        }

    cats_meta = [
        ("primes", "Primes", "(소수)"),
        ("semiprimes", "Semiprimes", "(p×q)"),
        ("composites", "Composites", "(일반 합성수)"),
        ("carmichael", "Carmichael", "(카마이클 수)"),
        ("arnault_sprp", "Arnault", "(10-SPRP 함정)"),
    ]
    f3_cats: List[Dict[str, Any]] = []
    for key, l1, l2 in cats_meta:
        mr_ms = float(t3[(key, "MR_Prob_k40")]["ms_per_item"])
        grh_ms = float(t3[(key, "MillerGRH_LLS_Table")]["ms_per_item"])
        pf_ms = float(t3[(key, "MillerGRH_LLS_PreFilter")]["ms_per_item"])
        grh_b = float(t3[(key, "MillerGRH_LLS_Table")]["lls_mean_bases"])
        if key == "primes":
            mr_bases, mr_bases_lbl = 40.0, "40"
        elif key in ("semiprimes", "composites"):
            mr_bases, mr_bases_lbl = 1.00, "≈1.00"
        elif key == "carmichael":
            mr_bases, mr_bases_lbl = 1.10, "≈1.1"
        else:  # arnault_sprp: random-base MR worst-case expected bound <= 4/3
            mr_bases, mr_bases_lbl = 4.0 / 3.0, "≤1.33"
        item: Dict[str, Any] = {
            "key": key,
            "l1": l1,
            "l2": l2,
            "mr_ms": mr_ms,
            "grh_ms": grh_ms,
            "pf_ms": pf_ms,
            "mr_bases": mr_bases,
            "mr_bases_lbl": mr_bases_lbl,
            "grh_bases": grh_b,
            "bases_lbl": f"{grh_b:,.0f}" if grh_b >= 100 else f"{grh_b:.1f}",
            "note2": "",
            "note2_below": False,
            "note2_amber": False,
        }
        if key == "primes":
            item["note"] = f"{grh_ms / mr_ms:,.0f}× 느림!"
            item["note_red"] = True
        elif key == "arnault_sprp":
            item["note"] = "(함정)"
            item["note_red"] = True
            item["note2"] = f"{grh_ms / mr_ms:.1f}× 느림!"
            item["note2_below"] = False
            item["note2_amber"] = False
        else:
            pct = (mr_ms - grh_ms) / mr_ms * 100.0
            item["note"] = f"{pct:.0f}% 빠름"
            item["note_red"] = False
            if key == "composites":
                item["note2"] = f"{grh_ms / pf_ms:.2f}×"
                item["note2_below"] = True
                item["note2_amber"] = True
        f3_cats.append(item)

    with (results_dir / "track5_deterministic.csv").open(encoding="utf-8", newline="") as f:
        t5 = list(csv.DictReader(f))
    by_algo: Dict[str, List[Dict[str, str]]] = {}
    for r in t5:
        by_algo.setdefault(r["algorithm"], []).append(r)
    for lst in by_algo.values():
        lst.sort(key=lambda d: int(d["bits"]))

    grh_map = {int(r["bits"]): float(r["median_ms"]) for r in by_algo["MillerGRH_LLS_Table"]}
    apr_map = {int(r["bits"]): float(r["median_ms"]) for r in by_algo["APR_CL"]}
    common_b = sorted(set(grh_map) & set(apr_map))
    cross_b = 104.0
    cross_ms = 1.05
    for b0, b1 in zip(common_b, common_b[1:]):
        d0 = math.log(apr_map[b0] / grh_map[b0])
        d1 = math.log(apr_map[b1] / grh_map[b1])
        if d0 > 0.0 and d1 <= 0.0:
            frac = d0 / (d0 - d1)
            cross_b = b0 + frac * (b1 - b0)
            cross_ms = math.exp(math.log(grh_map[b0]) + frac * (math.log(grh_map[b1]) - math.log(grh_map[b0])))
            break

    order = ["AKS", "Trial_Division", "MillerGRH_LLS_Table", "APR_CL", "MR_Sinclair7"]
    f5_series = [
        {
            "name": name,
            "points": [
                {
                    "b": int(r["bits"]),
                    "ms": float(r["median_ms"]),
                    "ratio": 1.0 / float(r["speedup_vs_grh"]),
                    "proj": r["mode"] != "measured",
                }
                for r in by_algo[name]
            ],
        }
        for name in order
    ]

    aks128 = by_algo["AKS"][-1]
    aks128_ms = float(aks128["median_ms"])
    aks128_grh = grh_map[int(aks128["bits"])]
    aks128_ratio = 1.0 / float(aks128["speedup_vs_grh"])
    td64 = by_algo["Trial_Division"][-1]
    mr64 = by_algo["MR_Sinclair7"][-1]
    grh1024_ms = float(by_algo["MillerGRH_LLS_Table"][-1]["median_ms"])
    apr1024 = by_algo["APR_CL"][-1]
    apr1024_ms = float(apr1024["median_ms"])
    apr1024_sp = float(apr1024["speedup_vs_grh"])

    return {
        "fig3": {
            "titleA": "3A. 1024-bit 입력 유형별 판별 속도 비교",
            "ylabelA": "정수 1개당 판별 시간 (ms/item, Log Scale)",
            "titleB": "3B. 속도 차이의 원인: 검사한 Base 수의 비대칭성",
            "ylabelB": "결정까지 검사한 평균/이론 기대 Base 수 (Log Scale)",
            "leg_mr": "Miller–Rabin (k = 40, 랜덤 Base)",
            "leg_grh": "Miller–GRH (LLS, 순차 Base)",
            "leg_pf": "Miller–GRH (LLS + PreFilter)",
            "leg_mr_b": "Miller–Rabin (k=40, 이론 기대; 상한 ≤4/3)",
            "leg_grh_b": "Miller–GRH (LLS, 실측 평균 Base 수)",
            "cats": f3_cats,
        },
        "fig5": {
            "main_title": "Track 5: Deterministic 소수 판별 알고리즘 정면 비교 (24–1024 bit 실측 및 투영)",
            "titleA": "5A. Deterministic 알고리즘별 실행 시간 (24–1024 bit)",
            "ylabelA": "소수 1건 판별 시간 (ms, Log Scale)",
            "titleB": "5B. Miller–GRH 대비 실행 시간 비율 (T_algo / T_GRH)",
            "ylabelB": "Miller–GRH 대비 배수 (Log Scale)",
            "xlabel": "입력 Prime 크기: Bit-Length b (log₂ scale)",
            "time_guides": [
                {"ms": 1000.0, "label": "1초"},
                {"ms": 3600000.0, "label": "1시간"},
                {"ms": 86400000.0, "label": "1일"},
            ],
            "series": f5_series,
            "cross_b": cross_b,
            "cross_ms": cross_ms,
            "aks128_ms": aks128_ms,
            "aks128_ratio": aks128_ratio,
            "grh1024_ms": grh1024_ms,
            "apr1024_ms": apr1024_ms,
            "apr1024_ratio": 1.0 / apr1024_sp,
            "td64_ratio": 1.0 / float(td64["speedup_vs_grh"]),
            "mr64_ms": float(mr64["median_ms"]),
            "mr64_ratio": 1.0 / float(mr64["speedup_vs_grh"]),
            "badge_aks": f"AKS 128-bit: {aks128_ms / 86400000:.1f}일 (GRH {aks128_grh:.2f} ms)",
            "badge_cross": f"약 {round(cross_b)}-bit 교차 (APR-CL 역전)",
            "lbl_grh1024": f"GRH 1024b: {grh1024_ms / 1000:.2f}초",
            "lbl_apr1024": f"APR-CL 1024b: {apr1024_ms / 1000:.2f}초",
            "lbl_mr64": f"Sinclair7 64b: {float(mr64['median_ms']) * 1000:.2f} µs (< 2⁶⁴)",
            "lbl_aks128_r": f"AKS 128b: {aks128_ratio / 1e8:.2f}억× 느림",
            "lbl_td64_r": f"TD 64b: {(1.0 / float(td64['speedup_vs_grh'])) / 1e4:.2f}만×",
            "lbl_mr64_r": f"Sinclair7 64b: {float(mr64['speedup_vs_grh']):.1f}× 빠름",
            "badge_apr1024": f"APR-CL 1024b: {apr1024_sp:.2f}× 빠름",
            "legA": [
                {"key": "AKS", "shape": "diamond", "dash": False, "label": "AKS (무조건적 다항식 링)"},
                {"key": "Trial_Division", "shape": "triangle", "dash": False, "label": "Trial Division O(√n)"},
                {"key": "MillerGRH_LLS_Table", "shape": "circle", "dash": False, "label": "Miller–GRH LLS (GRH 조건부)"},
                {"key": "APR_CL", "shape": "square", "dash": False, "label": "APR-CL (무조건적 Jacobi Sum)"},
                {"key": "MR_Sinclair7", "shape": "diamond", "dash": False, "label": "MR_Sinclair7 (< 2⁶⁴ 고정 Base)"},
                {"key": "PROJ", "shape": "none", "dash": True, "label": "투영치 (AKS ≥40b, TD 64b)"},
            ],
            "legB": [
                {"key": "AKS", "shape": "diamond", "dash": False, "label": "AKS / Miller–GRH"},
                {"key": "Trial_Division", "shape": "triangle", "dash": False, "label": "Trial Div / Miller–GRH"},
                {"key": "BASE", "shape": "none", "dash": True, "label": "Miller–GRH (1× 기준선)"},
                {"key": "APR_CL", "shape": "square", "dash": False, "label": "APR-CL / Miller–GRH"},
                {"key": "MR_Sinclair7", "shape": "diamond", "dash": False, "label": "MR_Sinclair7 / Miller–GRH"},
            ],
            "footer": "실선: 실측 중앙값  |  점선: 다항식 1라운드 투영 (AKS ≥ 40-bit) 및 √n 투영 (Trial Division 64-bit)  |  데이터: results/track5_deterministic.csv",
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Regenerate fig3_freshmen.png and fig5_freshmen.png from benchmark CSVs."
    )
    parser.add_argument("--results-dir", type=Path, default=Path("results"))
    parser.add_argument("--out-dir", type=Path, default=Path("docs/figures"))
    args = parser.parse_args()

    # Windows-only renderer: relies on PowerShell and .NET System.Drawing (Malgun Gothic).
    if sys.platform != "win32":
        raise SystemExit(
            "plot_freshmen_figs.py requires Windows (PowerShell + .NET System.Drawing + Malgun Gothic). "
            "Use scripts/plot_results.py for cross-platform SVG output."
        )

    args.out_dir.mkdir(parents=True, exist_ok=True)
    spec = build_spec(args.results_dir)

    with tempfile.TemporaryDirectory(prefix="miller_freshmen_") as tmp_dir:
        tmp = Path(tmp_dir)
        spec_path = tmp / "spec.json"
        ps_path = tmp / "render.ps1"
        spec_path.write_text(json.dumps(spec, ensure_ascii=False, indent=2), encoding="utf-8")
        ps_path.write_text(PS_RENDERER, encoding="utf-8")
        subprocess.run(
            [
                "powershell",
                "-NoProfile",
                "-ExecutionPolicy",
                "Bypass",
                "-File",
                str(ps_path),
                "-SpecPath",
                str(spec_path),
                "-OutDir",
                str(args.out_dir.resolve()),
            ],
            check=True,
        )


if __name__ == "__main__":
    main()
