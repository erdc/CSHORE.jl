# =============================================================================
# cshore_gui.ps1 -- Simple WinForms GUI for the cshore-julia.exe binary.
#
# Lets a non-technical user pick a profile preset, dial in a few wave / sediment
# parameters, and run a simulation without having to write a .cshore TOML file
# by hand. The GUI writes a temporary config + bathy.csv + waves.csv, invokes
# the bundled cshore-julia.exe, and shows the binary's stdout/stderr in a
# status pane.
#
# Layout expected on the user's machine:
#   <anywhere>\windows_gui\cshore_gui.ps1            (this file)
#   <anywhere>\windows_gui\run_gui.bat               (double-click launcher)
#   <anywhere>\cshore-julia-windows-x86_64\bin\cshore-julia.exe
# The script auto-detects the exe in the sibling cshore-julia-windows-* dir;
# if it's somewhere else, the user can browse for it.
# =============================================================================

Add-Type -AssemblyName System.Windows.Forms
Add-Type -AssemblyName System.Drawing
[System.Windows.Forms.Application]::EnableVisualStyles()

# ---------------------------------------------------------------------------
# Locate the cshore-julia.exe binary
# ---------------------------------------------------------------------------
$ScriptDir = Split-Path -Parent $MyInvocation.MyCommand.Path
$RepoDir   = Split-Path -Parent $ScriptDir

function Find-CshoreExe {
    # Look in sibling cshore-julia-* directories first
    $candidates = @(
        (Join-Path $RepoDir "cshore-julia-windows-x86_64\bin\cshore-julia.exe"),
        (Join-Path $RepoDir "compile\build\cshore-julia-windows-x86_64\bin\cshore-julia.exe"),
        (Join-Path $ScriptDir "cshore-julia.exe")
    )
    # Plus any cshore-julia-* dir at the same level
    Get-ChildItem -Path $RepoDir -Directory -Filter "cshore-julia-*" -ErrorAction SilentlyContinue |
        ForEach-Object {
            $candidates += (Join-Path $_.FullName "bin\cshore-julia.exe")
        }
    foreach ($p in $candidates) {
        if (Test-Path $p) { return (Resolve-Path $p).Path }
    }
    return $null
}

$ExePath = Find-CshoreExe

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

# Write a planar-beach bathymetry CSV (x, z).
# Slope is positive (rise/run) -- bed rises shoreward; offshore datum at z=-depth.
function Write-PlanarBeach {
    param([string]$path, [double]$length, [double]$slope, [double]$depth, [double]$dx)
    $sb = New-Object System.Text.StringBuilder
    [void]$sb.AppendLine("x,z")
    $n = [int]([math]::Floor($length / $dx)) + 1
    for ($i = 0; $i -lt $n; $i++) {
        $x = $i * $dx
        $z = -$depth + $slope * $x
        [void]$sb.AppendLine(("{0},{1}" -f $x, $z))
    }
    [System.IO.File]::WriteAllText($path, $sb.ToString())
}

# Write a beach + dune bathymetry CSV: planar slope offshore, then a dune crest.
function Write-BeachDune {
    param([string]$path, [double]$length, [double]$slope, [double]$depth,
          [double]$duneHeight, [double]$dx)
    $sb = New-Object System.Text.StringBuilder
    [void]$sb.AppendLine("x,z")
    # Beach extends until z = 1 m above SWL; dune adds a Gaussian bump landward
    $n = [int]([math]::Floor($length / $dx)) + 1
    $beachEndX = $depth / $slope
    $duneCenterX = $beachEndX + 30.0
    $duneSigma = 15.0
    for ($i = 0; $i -lt $n; $i++) {
        $x = $i * $dx
        $z = -$depth + $slope * $x
        $bump = $duneHeight * [math]::Exp(-(($x - $duneCenterX) * ($x - $duneCenterX)) /
                                          (2 * $duneSigma * $duneSigma))
        $z += $bump
        [void]$sb.AppendLine(("{0},{1}" -f $x, $z))
    }
    [System.IO.File]::WriteAllText($path, $sb.ToString())
}

# Write a constant-forcing waves CSV (time, hrms, tp, swl).
# Two rows: t=0 and t=duration_seconds.
function Write-ConstantWaves {
    param([string]$path, [double]$hrms, [double]$tp, [double]$swl,
          [double]$durationHours)
    $tEnd = $durationHours * 3600.0
    $sb = New-Object System.Text.StringBuilder
    [void]$sb.AppendLine("time,hrms,tp,swl")
    [void]$sb.AppendLine(("0,{0},{1},{2}" -f $hrms, $tp, $swl))
    [void]$sb.AppendLine(("{0},{1},{2},{3}" -f $tEnd, $hrms, $tp, $swl))
    [System.IO.File]::WriteAllText($path, $sb.ToString())
}

# Write the .cshore TOML config that points at the two CSVs.
function Write-CshoreToml {
    param([string]$path, [double]$dx, [double]$d50_m,
          [string]$bathyFile, [string]$wavesFile)
    $toml = @"
[grid]
dx = $dx

[bathymetry]
file = "$bathyFile"

[boundary]
bc_file = "$wavesFile"

[sediment]
d50 = $d50_m
"@
    [System.IO.File]::WriteAllText($path, $toml)
}

# Try to parse a string as a positive double; null on failure.
function Try-ParseDouble {
    param([string]$s)
    $v = 0.0
    if ([double]::TryParse($s, [ref]$v)) { return $v }
    return $null
}

# ---------------------------------------------------------------------------
# Build the form
# ---------------------------------------------------------------------------

$form = New-Object System.Windows.Forms.Form
$form.Text = "CSHORE.jl - Quick Run"
$form.Size = New-Object System.Drawing.Size(640, 660)
$form.StartPosition = "CenterScreen"
$form.FormBorderStyle = "FixedDialog"
$form.MaximizeBox = $false

# Helper to make labeled rows quickly.
$rowY = 15
function Add-Row {
    param([string]$label, [string]$default, [int]$width = 200)
    $lbl = New-Object System.Windows.Forms.Label
    $lbl.Text = $label
    $lbl.Location = New-Object System.Drawing.Point(15, ($script:rowY + 4))
    $lbl.Size = New-Object System.Drawing.Size(220, 20)
    $form.Controls.Add($lbl)

    $tb = New-Object System.Windows.Forms.TextBox
    $tb.Text = $default
    $tb.Location = New-Object System.Drawing.Point(245, $script:rowY)
    $tb.Size = New-Object System.Drawing.Size($width, 22)
    $form.Controls.Add($tb)

    $script:rowY += 30
    return $tb
}

# --- Case + binary -----------------------------------------------------------

$tbCase = Add-Row "Case name" "quickrun"

# Profile preset dropdown
$lblProf = New-Object System.Windows.Forms.Label
$lblProf.Text = "Bathymetry profile"
$lblProf.Location = New-Object System.Drawing.Point(15, ($rowY + 4))
$lblProf.Size = New-Object System.Drawing.Size(220, 20)
$form.Controls.Add($lblProf)
$cbProfile = New-Object System.Windows.Forms.ComboBox
$cbProfile.Location = New-Object System.Drawing.Point(245, $rowY)
$cbProfile.Size = New-Object System.Drawing.Size(200, 22)
$cbProfile.DropDownStyle = "DropDownList"
[void]$cbProfile.Items.AddRange(@("Planar beach", "Beach + dune", "Custom CSV"))
$cbProfile.SelectedIndex = 0
$form.Controls.Add($cbProfile)
$rowY += 30

# Custom-CSV browse row (initially hidden)
$btnBrowseBathy = New-Object System.Windows.Forms.Button
$btnBrowseBathy.Text = "Browse bathy CSV..."
$btnBrowseBathy.Location = New-Object System.Drawing.Point(245, $rowY)
$btnBrowseBathy.Size = New-Object System.Drawing.Size(200, 24)
$btnBrowseBathy.Enabled = $false
$form.Controls.Add($btnBrowseBathy)
$lblBathyPath = New-Object System.Windows.Forms.Label
$lblBathyPath.Text = "(no file selected)"
$lblBathyPath.Location = New-Object System.Drawing.Point(15, ($rowY + 4))
$lblBathyPath.Size = New-Object System.Drawing.Size(220, 20)
$form.Controls.Add($lblBathyPath)
$rowY += 30

$customBathyFile = $null
$btnBrowseBathy.Add_Click({
    $ofd = New-Object System.Windows.Forms.OpenFileDialog
    $ofd.Filter = "CSV (*.csv)|*.csv|All files (*.*)|*.*"
    $ofd.Title = "Select bathymetry CSV (columns: x, z)"
    if ($ofd.ShowDialog() -eq [System.Windows.Forms.DialogResult]::OK) {
        $script:customBathyFile = $ofd.FileName
        $lblBathyPath.Text = (Split-Path -Leaf $ofd.FileName)
    }
})

$cbProfile.Add_SelectedIndexChanged({
    $btnBrowseBathy.Enabled = ($cbProfile.SelectedItem -eq "Custom CSV")
})

# --- Geometry --------------------------------------------------------------
$tbDx           = Add-Row "Grid spacing dx (m)"             "1.0"
$tbProfileLen   = Add-Row "Profile length (m)"              "300"
$tbBeachSlope   = Add-Row "Beach slope (rise/run)"          "0.05"
$tbOffshoreDep  = Add-Row "Offshore depth (m)"              "8.0"
$tbDuneHeight   = Add-Row "Dune height (m, beach+dune)"     "4.0"

# --- Forcing ---------------------------------------------------------------
$tbHrms = Add-Row "Wave Hrms (m)"               "1.0"
$tbTp   = Add-Row "Wave period Tp (s)"          "8.0"
$tbSwl  = Add-Row "Still water level SWL (m)"   "0.5"
$tbDur  = Add-Row "Duration (hours)"            "12"

# --- Sediment -------------------------------------------------------------
$tbD50 = Add-Row "Median grain size d50 (mm)"  "0.30"

# --- Output ---------------------------------------------------------------
$lblOut = New-Object System.Windows.Forms.Label
$lblOut.Text = "Output directory"
$lblOut.Location = New-Object System.Drawing.Point(15, ($rowY + 4))
$lblOut.Size = New-Object System.Drawing.Size(220, 20)
$form.Controls.Add($lblOut)
$tbOut = New-Object System.Windows.Forms.TextBox
$tbOut.Text = (Join-Path $RepoDir "runs")
$tbOut.Location = New-Object System.Drawing.Point(245, $rowY)
$tbOut.Size = New-Object System.Drawing.Size(280, 22)
$form.Controls.Add($tbOut)
$btnBrowseOut = New-Object System.Windows.Forms.Button
$btnBrowseOut.Text = "..."
$btnBrowseOut.Location = New-Object System.Drawing.Point(530, ($rowY - 1))
$btnBrowseOut.Size = New-Object System.Drawing.Size(30, 24)
$form.Controls.Add($btnBrowseOut)
$btnBrowseOut.Add_Click({
    $fbd = New-Object System.Windows.Forms.FolderBrowserDialog
    $fbd.SelectedPath = $tbOut.Text
    if ($fbd.ShowDialog() -eq [System.Windows.Forms.DialogResult]::OK) {
        $tbOut.Text = $fbd.SelectedPath
    }
})
$rowY += 30

# --- Run / status ---------------------------------------------------------

$btnRun = New-Object System.Windows.Forms.Button
$btnRun.Text = "Run simulation"
$btnRun.Location = New-Object System.Drawing.Point(245, $rowY)
$btnRun.Size = New-Object System.Drawing.Size(150, 30)
$form.Controls.Add($btnRun)

$btnExe = New-Object System.Windows.Forms.Button
$btnExe.Text = if ($ExePath) { "Exe: " + (Split-Path -Leaf $ExePath) } else { "Browse for exe..." }
$btnExe.Location = New-Object System.Drawing.Point(405, $rowY)
$btnExe.Size = New-Object System.Drawing.Size(190, 30)
$form.Controls.Add($btnExe)
$btnExe.Add_Click({
    $ofd = New-Object System.Windows.Forms.OpenFileDialog
    $ofd.Filter = "cshore-julia.exe|cshore-julia.exe|Executable (*.exe)|*.exe"
    $ofd.Title = "Locate cshore-julia.exe"
    if ($ofd.ShowDialog() -eq [System.Windows.Forms.DialogResult]::OK) {
        $script:ExePath = $ofd.FileName
        $btnExe.Text = "Exe: " + (Split-Path -Leaf $ExePath)
    }
})
$rowY += 40

$tbStatus = New-Object System.Windows.Forms.TextBox
$tbStatus.Multiline = $true
$tbStatus.ScrollBars = "Vertical"
$tbStatus.ReadOnly = $true
$tbStatus.Location = New-Object System.Drawing.Point(15, $rowY)
$tbStatus.Size = New-Object System.Drawing.Size(595, 130)
$tbStatus.Font = New-Object System.Drawing.Font("Consolas", 9)
$form.Controls.Add($tbStatus)

function Append-Status {
    param([string]$msg)
    $tbStatus.AppendText($msg + [Environment]::NewLine)
    $tbStatus.SelectionStart = $tbStatus.Text.Length
    $tbStatus.ScrollToCaret()
    [System.Windows.Forms.Application]::DoEvents()
}

# ---------------------------------------------------------------------------
# Run handler
# ---------------------------------------------------------------------------
$btnRun.Add_Click({
    if (-not $ExePath -or -not (Test-Path $ExePath)) {
        [System.Windows.Forms.MessageBox]::Show(
            "cshore-julia.exe not located. Use the 'Browse for exe...' button.",
            "Missing binary", "OK", "Warning") | Out-Null
        return
    }

    # Parse + validate
    $caseName = $tbCase.Text.Trim()
    if (-not $caseName) { $caseName = "quickrun" }
    $dx          = Try-ParseDouble $tbDx.Text
    $profileLen  = Try-ParseDouble $tbProfileLen.Text
    $beachSlope  = Try-ParseDouble $tbBeachSlope.Text
    $offshoreDep = Try-ParseDouble $tbOffshoreDep.Text
    $duneHeight  = Try-ParseDouble $tbDuneHeight.Text
    $hrms = Try-ParseDouble $tbHrms.Text
    $tp   = Try-ParseDouble $tbTp.Text
    $swl  = Try-ParseDouble $tbSwl.Text
    $dur  = Try-ParseDouble $tbDur.Text
    $d50_mm = Try-ParseDouble $tbD50.Text

    if ($null -eq $dx -or $null -eq $hrms -or $null -eq $tp -or $null -eq $dur -or $null -eq $d50_mm) {
        [System.Windows.Forms.MessageBox]::Show(
            "One or more numeric fields could not be parsed. Check inputs.",
            "Bad input", "OK", "Warning") | Out-Null
        return
    }

    $outDir = $tbOut.Text.Trim()
    if (-not $outDir) { $outDir = Join-Path $RepoDir "runs" }
    if (-not (Test-Path $outDir)) {
        New-Item -ItemType Directory -Force -Path $outDir | Out-Null
    }

    # Stage a per-case workdir so we don't trip over files between runs.
    $stamp = (Get-Date).ToString("yyyyMMdd_HHmmss")
    $workDir = Join-Path $outDir ("{0}_{1}" -f $caseName, $stamp)
    New-Item -ItemType Directory -Force -Path $workDir | Out-Null

    $bathyCsv = Join-Path $workDir "bathy.csv"
    $wavesCsv = Join-Path $workDir "waves.csv"
    $cshoreToml = Join-Path $workDir ($caseName + ".cshore")
    $ncOutFile = $caseName + ".nc"

    Append-Status "[Stage] Writing config + CSVs to: $workDir"

    # Bathymetry
    switch ($cbProfile.SelectedItem) {
        "Planar beach" {
            Write-PlanarBeach $bathyCsv $profileLen $beachSlope $offshoreDep $dx
        }
        "Beach + dune" {
            Write-BeachDune $bathyCsv $profileLen $beachSlope $offshoreDep $duneHeight $dx
        }
        "Custom CSV" {
            if (-not $customBathyFile) {
                Append-Status "[Error] No custom bathymetry CSV selected."
                return
            }
            Copy-Item $customBathyFile $bathyCsv -Force
        }
    }

    # Waves + TOML
    Write-ConstantWaves $wavesCsv $hrms $tp $swl $dur
    $d50_m = $d50_mm * 1e-3
    Write-CshoreToml $cshoreToml $dx $d50_m "bathy.csv" "waves.csv"

    # Disable Run while running
    $btnRun.Enabled = $false
    $btnRun.Text = "Running..."
    $form.Refresh()

    # Build args. Use --interval matching duration/24 so we get ~24 outputs;
    # interval of 600 s is also fine for short runs.
    $intervalS = [math]::Max(60.0, ($dur * 3600.0) / 24.0)
    Append-Status "[Run] $ExePath ""$cshoreToml"" --outdir ""$workDir"" --outfile $ncOutFile --interval $intervalS"

    $psi = New-Object System.Diagnostics.ProcessStartInfo
    $psi.FileName  = $ExePath
    $psi.Arguments = '"' + $cshoreToml + '" --outdir "' + $workDir + '" --outfile ' + $ncOutFile + ' --interval ' + $intervalS
    $psi.UseShellExecute = $false
    $psi.RedirectStandardOutput = $true
    $psi.RedirectStandardError  = $true
    $psi.CreateNoWindow = $true

    $proc = New-Object System.Diagnostics.Process
    $proc.StartInfo = $psi
    $proc.EnableRaisingEvents = $true

    # Stream stdout / stderr live to the status pane
    $proc.add_OutputDataReceived({
        param($s, $e)
        if ($e.Data) {
            $tbStatus.BeginInvoke([Action]{
                $tbStatus.AppendText($e.Data + [Environment]::NewLine)
                $tbStatus.SelectionStart = $tbStatus.Text.Length
                $tbStatus.ScrollToCaret()
            }) | Out-Null
        }
    })
    $proc.add_ErrorDataReceived({
        param($s, $e)
        if ($e.Data) {
            $tbStatus.BeginInvoke([Action]{
                $tbStatus.AppendText("[stderr] " + $e.Data + [Environment]::NewLine)
                $tbStatus.SelectionStart = $tbStatus.Text.Length
                $tbStatus.ScrollToCaret()
            }) | Out-Null
        }
    })

    try {
        [void]$proc.Start()
        $proc.BeginOutputReadLine()
        $proc.BeginErrorReadLine()
        $proc.WaitForExit()
        if ($proc.ExitCode -eq 0) {
            Append-Status ""
            Append-Status "[Done] Simulation finished. Output: $(Join-Path $workDir $ncOutFile)"
        } else {
            Append-Status ""
            Append-Status "[Error] Exit code: $($proc.ExitCode)"
        }
    } catch {
        Append-Status "[Error] Failed to launch: $($_.Exception.Message)"
    } finally {
        $btnRun.Enabled = $true
        $btnRun.Text = "Run simulation"
    }
})

# ---------------------------------------------------------------------------
# Show form
# ---------------------------------------------------------------------------
[void]$form.ShowDialog()
