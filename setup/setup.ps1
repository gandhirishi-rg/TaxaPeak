# =============================================================================
#  TaxaPeak - one-time setup on Windows. Started by Setup_TaxaPeak.bat.
#
#  What it does, in order:
#    1. looks for R (4.1 or newer). If there is no R on this computer, it
#       downloads the current R for Windows from cran.r-project.org and
#       installs it for the current user (no administrator rights needed);
#    2. installs the R packages that are missing into TaxaPeak\library
#       (the R installation itself is not changed);
#    3. checks that TaxaPeak works (setup\verify.R);
#    4. gets BLAST+ (NCBI's own BLAST program) and NCBI's 16S type-strain
#       database, so that BLAST runs on this computer in seconds instead of
#       waiting in NCBI's queue (setup\get_blast.R). Optional: if it fails, the
#       setup goes on; TaxaPeak can then BLAST at NCBI, or get BLAST+ later
#       from step 2 of the app;
#    5. puts a TaxaPeak shortcut with the TaxaPeak logo on the Desktop and in the
#       Start menu (setup\shortcut.ps1).
#  Everything it prints is also written to setup\setup_log.txt.
#  It reads none of your sequencing data.
#
#  R in an unusual place? Put the full path of Rscript.exe into the file
#  setup\r_path.txt (one line), or set the environment variable TAXAPEAK_R.
# =============================================================================

$ErrorActionPreference = 'Stop'
$ProgressPreference = 'SilentlyContinue'
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$root = Split-Path -Parent $here
$log = Join-Path $here 'setup_log.txt'
$rPathFile = Join-Path $here 'r_path.txt'
Set-Content -Path $log -Value ('TaxaPeak setup started ' + (Get-Date -Format 'yyyy-MM-dd HH:mm:ss')) -Encoding UTF8

function Say([string]$text) {
  $line = '[{0}] {1}' -f (Get-Date -Format 'HH:mm:ss'), $text
  Write-Host $line
  Add-Content -Path $log -Value $line -Encoding UTF8
}

# Version of an R installation as text ("4.6.2"), or $null if it does not run
function Get-RVersion([string]$rscript) {
  try {
    $old = $ErrorActionPreference
    $ErrorActionPreference = 'Continue'
    $out = & $rscript --vanilla -e "cat(as.character(getRversion()))" 2>$null
    $ErrorActionPreference = $old
    $text = ("$out").Trim()
    if ($text -match '^\d+\.\d+\.\d+$') { return $text }
  } catch { }
  return $null
}

function Test-ROk([string]$rscript) {
  if (-not $rscript) { return $false }
  if (-not (Test-Path $rscript)) { return $false }
  $v = Get-RVersion $rscript
  if (-not $v) { return $false }
  return ([version]$v -ge [version]'4.1.0')
}

# All places where Rscript.exe could be, most likely first
function Find-RscriptCandidates {
  $c = @()
  if ($env:TAXAPEAK_R) { $c += $env:TAXAPEAK_R }
  if (Test-Path $rPathFile) {
    $saved = (Get-Content -Path $rPathFile -TotalCount 1)
    if ($saved) { $c += $saved.Trim() }
  }
  $cmd = Get-Command Rscript.exe -ErrorAction SilentlyContinue
  if ($cmd) { $c += $cmd.Source }
  foreach ($key in 'HKCU:\SOFTWARE\R-core\R', 'HKLM:\SOFTWARE\R-core\R', 'HKLM:\SOFTWARE\WOW6432Node\R-core\R') {
    try {
      $p = (Get-ItemProperty -Path $key -ErrorAction Stop).InstallPath
      if ($p) { $c += (Join-Path $p 'bin\Rscript.exe') }
    } catch { }
  }
  $bases = @()
  if ($env:LOCALAPPDATA) { $bases += (Join-Path $env:LOCALAPPDATA 'Programs\R') }
  if ($env:ProgramFiles) { $bases += (Join-Path $env:ProgramFiles 'R') }
  $bases += (Split-Path -Parent $root)            # an R-x.y.z folder next to the TaxaPeak folder
  foreach ($base in $bases) {
    if ($base -and (Test-Path $base)) {
      Get-ChildItem -Path $base -Directory -Filter 'R-*' -ErrorAction SilentlyContinue | Sort-Object Name -Descending |
        ForEach-Object { $c += (Join-Path $_.FullName 'bin\Rscript.exe') }
    }
  }
  # the top of every fixed drive: X:\R-4.x.y, X:\<folder>\R-4.x.y, X:\<folder>\R\R-4.x.y
  try {
    foreach ($d in [System.IO.DriveInfo]::GetDrives()) {
      if ($d.DriveType -ne 'Fixed' -or -not $d.IsReady) { continue }
      $top = $d.RootDirectory.FullName
      foreach ($pattern in @('R-*\bin\Rscript.exe', '*\R-*\bin\Rscript.exe', '*\R\R-*\bin\Rscript.exe')) {
        Get-ChildItem -Path (Join-Path $top $pattern) -ErrorAction SilentlyContinue | Sort-Object FullName -Descending |
          ForEach-Object { $c += $_.FullName }
      }
    }
  } catch { }
  return $c
}

function Find-Rscript {
  foreach ($p in (Find-RscriptCandidates)) {
    if (Test-ROk $p) { return $p }
  }
  return $null
}

function Run-R([string]$file, [string[]]$more = @()) {
  # Rscript writes progress to stderr; that must not stop this script.
  $old = $ErrorActionPreference
  $ErrorActionPreference = 'Continue'
  & $script:rscript $file @more 2>&1 | ForEach-Object {
    $line = "$_"
    if ($line -ne 'System.Management.Automation.RemoteException') {
      Write-Host $line
      Add-Content -Path $log -Value $line -Encoding UTF8
    }
  }
  $code = $LASTEXITCODE
  $ErrorActionPreference = $old
  return $code
}

try {
  Say "TaxaPeak folder: $root"
  if ($root.Length -gt 150) { Say 'Note: this folder path is very long. If the setup fails, move the TaxaPeak folder nearer to the top of the drive (for example D:\TaxaPeak).' }

  Say '---- Step 1 of 5: looking for R ----'
  $script:rscript = Find-Rscript
  if (-not $script:rscript) {
    Say 'No R (4.1 or newer) was found. Downloading R for Windows from cran.r-project.org ...'
    [Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12
    $base = 'https://cran.r-project.org/bin/windows/base'
    $page = (Invoke-WebRequest -UseBasicParsing "$base/release.html").Content
    if ($page -match 'R-\d+\.\d+\.\d+-win\.exe') { $exe = $Matches[0] } else { throw 'The name of the current R installer could not be read from cran.r-project.org.' }
    $installer = Join-Path $env:TEMP $exe
    Invoke-WebRequest -UseBasicParsing "$base/$exe" -OutFile $installer
    Say ("Downloaded $exe, " + [math]::Round((Get-Item $installer).Length / 1MB) + ' MB.')
    try {
      # CRAN publishes the checksum of the installer next to it
      $sums = (Invoke-WebRequest -UseBasicParsing "$base/md5sum.txt").Content
      if ($sums -is [byte[]]) { $sums = [Text.Encoding]::ASCII.GetString($sums) }
      $want = ($sums -split "`n" | Where-Object { $_ -match [regex]::Escape($exe) } | Select-Object -First 1) -replace '\s.*$', ''
      $got = (Get-FileHash -Path $installer -Algorithm MD5).Hash.ToLower()
      if ($want -and ($want.Trim().ToLower() -ne $got)) { throw "The downloaded installer does not match CRAN's checksum ($got, expected $want)." }
      if ($want) { Say 'The checksum matches the one published by CRAN.' }
    } catch [System.Net.WebException] { Say 'The checksum file could not be fetched; continuing.' }
    try {
      # who signed the installer? (written to the log so that it can be checked)
      $sig = Get-AuthenticodeSignature -FilePath $installer
      $signer = ''
      if ($sig.SignerCertificate) { $signer = ', signed by ' + $sig.SignerCertificate.Subject }
      Say ('Digital signature of the installer: ' + $sig.Status + $signer)
      if ($sig.Status -eq 'HashMismatch') { throw 'The digital signature of the R installer does not fit the file. It was not started.' }
    } catch [System.Management.Automation.CommandNotFoundException] { Say 'The digital signature could not be read on this Windows; continuing.' }
    Say 'Installing R for the current user (this takes a few minutes) ...'
    $p = Start-Process -FilePath $installer -ArgumentList '/VERYSILENT', '/SUPPRESSMSGBOXES', '/NORESTART', '/CURRENTUSER' -Wait -PassThru
    Say ('The R installer finished with code ' + $p.ExitCode + '.')
    $script:rscript = Find-Rscript
    if (-not $script:rscript) { throw 'R was installed but Rscript.exe was not found. Install R by hand from https://cran.r-project.org/bin/windows/base/ and run this setup again.' }
  }
  Say ("R " + (Get-RVersion $script:rscript) + " found: $script:rscript")
  # one line, no byte-order mark: Start_TaxaPeak.bat reads this file
  [System.IO.File]::WriteAllText($rPathFile, $script:rscript, [System.Text.Encoding]::Default)

  Say '---- Step 2 of 5: R packages (needs the internet if any are missing) ----'
  $code = Run-R (Join-Path $here 'install_packages.R')
  if ($code -ne 0) { throw "The packages could not be installed (code $code). See the lines above." }

  Say '---- Step 3 of 5: checking that TaxaPeak works ----'
  $code = Run-R (Join-Path $here 'verify.R')
  if ($code -ne 0) { throw "The check found a problem (code $code). See the lines above." }

  Say '---- Step 4 of 5: BLAST on this computer (BLAST+ and the NCBI 16S database, once) ----'
  # Optional. Without it every BLAST search waits in NCBI's public queue (at busy times hours).
  $code = Run-R (Join-Path $here 'get_blast.R') '--if-missing'
  if ($code -eq 0) { Say 'BLAST+ and the 16S type-strain database are on this computer: BLAST takes seconds.' }
  else { Say 'BLAST+ could not be set up now (the reason is above). TaxaPeak works anyway: in step 2 of the app choose "At NCBI", or press "Get BLAST+ and the 16S database" there later.' }

  Say '---- Step 5 of 5: Desktop shortcut with the TaxaPeak logo ----'
  # setup\shortcut.ps1 does it (TaxaPeak also runs it at every start, to keep the logo up to date)
  try {
    & (Join-Path $here 'shortcut.ps1') -Log $log
  } catch {
    Say ('The Desktop shortcut could not be made (' + $_.Exception.Message + '). Use Start_TaxaPeak.bat in the TaxaPeak folder instead.')
  }

  Say 'SETUP FINISHED. Start TaxaPeak with the Desktop shortcut or with Start_TaxaPeak.bat.'
  exit 0
} catch {
  Say ('SETUP FAILED: ' + $_.Exception.Message)
  Say "The full log is in $log"
  exit 1
}
