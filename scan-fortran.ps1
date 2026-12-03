<#
  scan-fortran.ps1
  Scans Fortran sources under the script folder (or a provided -Root).
  The script reports all uses of modules and common blocks.
  The script will default to scanning all subfolders.
  To limit to a single subfolder, move to the desired subfolder and run:
      PS> .\scan-fortran.ps1 -Root '.'
#>

param(
  [string]$Root = $PSScriptRoot   # default to the folder where this script lives
)

# Resolve the root to an absolute path
$Root = (Resolve-Path -Path $Root).Path

# Create timestamped output file
$timestamp  = Get-Date -Format "yyyyMMdd_HHmmss"
$OutputFile = Join-Path $PSScriptRoot "scan-output_$timestamp.txt"

# Run the scan in a script block and tee output to file + console
& {
    Push-Location $Root

    Write-Host "Scanning Fortran sources under $Root" -ForegroundColor Cyan
	Write-Output "Scanning Fortran sources under $Root"
    ""

# File search pattern
    $patterns        = @("*.f90", "*.for", "*.f")
    $skipFolders     = @("out", "x64",".git",".vs",".vscode","Input","Output","Python","tests")
    $excludeFileMasks = @("*genmod.f90","*.txt")

# Helper to get files (handles spaces and long paths, while skipping excluded folders)
    $dirsToVisit = [System.Collections.Generic.Queue[string]]::new()
    $dirsToVisit.Enqueue((Resolve-Path -LiteralPath $Root).Path)

    $files = [System.Collections.Generic.List[System.IO.FileInfo]]::new()

    while ($dirsToVisit.Count -gt 0) {
      $currentDir = $dirsToVisit.Dequeue()

    # Queue subdirectories unless their folder name matches $skipFolders
      $subDirs = Get-ChildItem -LiteralPath $currentDir -Directory -ErrorAction SilentlyContinue
      foreach ($dir in $subDirs) {
        $isSkippedDir = $false
        foreach ($skip in $skipFolders) {
            if ($dir.Name -like $skip) {
                $isSkippedDir = $true
                break
            }
        }
        if (-not $isSkippedDir) {
            $dirsToVisit.Enqueue($dir.FullName)
        }
      }

    # Collect matching files in the current directory, excluding *genmod.f90
      $matchedFiles = Get-ChildItem -LiteralPath $currentDir -File -Include $patterns -ErrorAction SilentlyContinue |
      Where-Object {
        $fileName = $_.Name
        -not ($excludeFileMasks | Where-Object { $fileName -like $_ })
      }

      foreach ($file in $matchedFiles) {
        $files.Add($file)
      }
    }
	
    if (-not $files) {
        Write-Host "No Fortran files found under $Root" -ForegroundColor Red
		Write-Output "No Fortran files found under $Root"
        Pop-Location
        return
    }

    # Module definitions (case-insensitive)
    Write-Host "`nModule definitions (file : line):" -ForegroundColor Yellow
	Write-Output "`nModule definitions (file : line):"
    $files |
        Select-String -Pattern '(?i)^\s*module\b' |
        Format-Table Path, LineNumber, Line -AutoSize

    # Module uses
    Write-Host "`nModule uses (file : line):" -ForegroundColor Yellow
	Write-Output "`nModule uses (file : line):"
    $files |
        Select-String -Pattern '(?i)^\s*use\b' |
        Format-Table Path, LineNumber, Line -AutoSize

    # COMMON blocks (case-insensitive)
    Write-Host "`nCOMMON blocks (file : line):" -ForegroundColor Yellow
	Write-Output "`nCOMMON blocks (file : line):"
    $files |
        Select-String -Pattern '(?i)common\s*/' |
        Format-Table Path, LineNumber, Line -AutoSize

    # Unique file lists (leaf names)
    Write-Host "`nUnique files that define modules:" -ForegroundColor Yellow
	Write-Output "`nUnique files that define modules:"
    $files |
        Select-String -Pattern '(?i)^\s*module\b' |
        Select-Object -ExpandProperty Path |
        Sort-Object -Unique |
        ForEach-Object { Split-Path $_ -Leaf }

    Write-Host "`nUnique files that contain COMMON blocks:" -ForegroundColor Yellow
	Write-Output "`nUnique files that contain COMMON blocks:"
    $files |
        Select-String -Pattern '(?i)common\s*/' |
        Select-Object -ExpandProperty Path |
        Sort-Object -Unique |
        ForEach-Object { Split-Path $_ -Leaf }

    Pop-Location

} | Tee-Object -FilePath $OutputFile
