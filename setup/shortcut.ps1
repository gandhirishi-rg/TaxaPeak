# =============================================================================
#  TaxaPeak - the shortcut with the TaxaPeak logo, on the Desktop and in the
#  Start menu. Run by setup.ps1 (step 5), and with -Repair each time TaxaPeak
#  starts (setup\launch.R), so that a shortcut made by an earlier version gets
#  the logo too.
#
#  Why the shortcut points to a copy of the logo:
#  Windows keeps a picture of every icon it has drawn, filed under the path of
#  the icon file. When the logo file at that path is replaced (a new version of
#  TaxaPeak, a folder copied again), Windows can go on showing the old picture,
#  or an empty one, even after it was asked to refresh its icons. So the
#  shortcut points to a copy of the logo whose name holds a fingerprint of its
#  content (taxapeak-<8 characters>.ico) in your own profile:
#      %LOCALAPPDATA%\TaxaPeak\icons
#  A logo that Windows has not drawn before always has a path it has never
#  seen, so Windows reads the file. The copy is written as a new file, on the
#  drive of your profile, so it carries no "downloaded from the internet" mark.
#
#  -Repair  only shortcuts called TaxaPeak.lnk that start THIS TaxaPeak folder
#           are brought up to date, and only their logo. No shortcut is made.
#  -Log     a log file to add to (setup.ps1 passes its own); without it the
#           lines go to setup\shortcut_log.txt.
#  -Places  other folders instead of the Desktop and the Start menu (for the
#           tests in tests\test_shortcut.ps1).
#  It deletes nothing and changes no Windows setting.
# =============================================================================
param([switch]$Repair, [string]$Log = '', [string[]]$Places = @())

$ErrorActionPreference = 'Stop'
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$root = Split-Path -Parent $here
if (-not $Log) {
  $Log = Join-Path $here 'shortcut_log.txt'
  try { Set-Content -Path $Log -Value ('TaxaPeak shortcut check ' + (Get-Date -Format 'yyyy-MM-dd HH:mm:ss')) -Encoding UTF8 } catch { }
}

function Say([string]$text) {
  $line = '[{0}] {1}' -f (Get-Date -Format 'HH:mm:ss'), $text
  if (-not $Repair) { Write-Host $line }
  try { Add-Content -Path $Log -Value $line -Encoding UTF8 } catch { }
}

function Get-Sha256([string]$path) { (Get-FileHash -Path $path -Algorithm SHA256).Hash.ToLower() }

# A copy of the logo under a name that holds its fingerprint. Returns its path, or '' when there is none.
function Get-LogoCopy([string]$logo) {
  if (-not (Test-Path $logo)) { return '' }
  $hash = Get-Sha256 $logo
  $name = 'taxapeak-' + $hash.Substring(0, 8) + '.ico'
  $places = @()
  if ($env:LOCALAPPDATA) { $places += (Join-Path $env:LOCALAPPDATA 'TaxaPeak\icons') }
  $places += (Join-Path $root 'app\www\icons')           # if the profile cannot be written to
  foreach ($dir in $places) {
    try {
      $copy = Join-Path $dir $name
      if ((Test-Path $copy) -and ((Get-Sha256 $copy) -eq $hash)) { return $copy }
      New-Item -ItemType Directory -Path $dir -Force | Out-Null
      [System.IO.File]::WriteAllBytes($copy, [System.IO.File]::ReadAllBytes($logo))
      if ((Get-Sha256 $copy) -eq $hash) { return $copy }
    } catch { }
  }
  return $logo
}

# Tell Windows that these shortcuts changed and that icons must be drawn again
function Send-IconNews([string[]]$files) {
  try {
    if (-not ('TaxaPeakShell.Notify' -as [type])) {
      Add-Type -Namespace TaxaPeakShell -Name Notify -MemberDefinition @'
[DllImport("shell32.dll", CharSet = CharSet.Unicode, EntryPoint = "SHChangeNotify")]
public static extern void ForPath(int eventId, uint flags, string path, IntPtr unused);
[DllImport("shell32.dll", EntryPoint = "SHChangeNotify")]
public static extern void ForAll(int eventId, uint flags, IntPtr unused1, IntPtr unused2);
'@
    }
    foreach ($f in $files) { [TaxaPeakShell.Notify]::ForPath(0x00002000, 0x0005, $f, [IntPtr]::Zero) }   # SHCNE_UPDATEITEM, by path
    [TaxaPeakShell.Notify]::ForAll(0x08000000, 0x0000, [IntPtr]::Zero, [IntPtr]::Zero)                    # SHCNE_ASSOCCHANGED: icons changed
    Say 'Windows was told that the shortcut changed, so it draws its icon again.'
  } catch {
    Say ('Windows could not be told directly that the icon changed (' + $_.Exception.Message + ').')
  }
}

try {
  $target = Join-Path $root 'Start_TaxaPeak.bat'
  $icon = Get-LogoCopy (Join-Path $root 'app\www\taxapeak.ico')
  if ($icon) { Say "Logo for the shortcut: $icon" } else { Say 'The logo file app\www\taxapeak.ico is missing; the shortcut gets the standard icon.' }
  $want = ''
  if ($icon) { $want = "$icon,0" }

  $shell = New-Object -ComObject WScript.Shell
  $changed = @()
  # the Desktop, and the Start menu (so TaxaPeak can also be found by typing its name)
  $where = $Places
  if (-not $where.Count) { $where = @([Environment]::GetFolderPath('Desktop'), [Environment]::GetFolderPath('Programs')) }
  foreach ($place in $where) {
    if (-not $place) { continue }
    $file = Join-Path $place 'TaxaPeak.lnk'
    if ($Repair) {
      if (-not (Test-Path $file)) { continue }
      $link = $shell.CreateShortcut($file)
      if ($link.TargetPath -ne $target) { continue }     # a shortcut to another TaxaPeak folder is left alone
      if ((-not $want) -or ($link.IconLocation -eq $want)) { continue }
      $link.IconLocation = $want
      $link.Save()
    } else {
      $link = $shell.CreateShortcut($file)
      $link.TargetPath = $target
      $link.WorkingDirectory = $root
      $link.Description = 'TaxaPeak - from chromatogram peaks to the name of your bacterium'
      if ($want) { $link.IconLocation = $want }
      $link.WindowStyle = 7
      $link.Save()
    }
    $changed += $file
  }

  if ($changed.Count -gt 0) {
    Send-IconNews $changed
    if (-not $Repair) {
      # Windows 10 and 11 also refresh their stored icon pictures with this
      try {
        $ie4 = Join-Path $env:SystemRoot 'System32\ie4uinit.exe'
        if (Test-Path $ie4) {
          Start-Process -FilePath $ie4 -ArgumentList '-show' -WindowStyle Hidden -Wait -ErrorAction Stop
          Say 'Windows was asked to refresh its icon pictures.'
        }
      } catch { Say 'Windows could not be asked to refresh its icon pictures; if the Desktop still shows an old icon, sign out and in again.' }
      Say ("Shortcut 'TaxaPeak' made in: " + (($changed | ForEach-Object { Split-Path -Parent $_ }) -join ' and '))
    } else {
      Say ('The logo of this shortcut was brought up to date: ' + ($changed -join ' and '))
    }
  } elseif ($Repair) {
    Say 'The TaxaPeak shortcuts already show the logo (or start another TaxaPeak folder); nothing changed.'
  }
  exit 0
} catch {
  Say ('The shortcut could not be made (' + $_.Exception.Message + '). Use Start_TaxaPeak.bat in the TaxaPeak folder instead.')
  exit 1
}
